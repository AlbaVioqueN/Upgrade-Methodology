# Workspace ---------------------------------------------------------------
source("/Volumes/Seagate/ST_Paper/workflow/src/Theme.R")
require("ggplot2");require("dplyr");require("tibble");require("writexl")
require("SummarizedExperiment");require("GWENA");require("ConsensusClusterPlus")
require("SpatialExperiment");require("SingleCellExperiment");require("readxl")
require("edgeR");require("limma");require("grepl");require("ggrepel");require("dplyr")

# Directory
setwd("/Volumes/Seagate/Thesis/Chapter3/Pseudobulk/PrePost/DGE")
meta<-read_xlsx("/Volumes/Seagate/Jan170125/materials/Final_Tissue_Metadata_August25.xlsx")
eSet.list<-list(tumour.eSet = readRDS("/Volumes/Seagate/Thesis/Chapter3/Pseudobulk/Out/tumour_pseudobulk.RData"),
                immune.eSet = readRDS("/Volumes/Seagate/Thesis/Chapter3/Pseudobulk/Out/immune_pseudobulk.RData"),
                stroma.eSet = readRDS("/Volumes/Seagate/Thesis/Chapter3/Pseudobulk/Out/stroma_pseudobulk.RData"))
names(eSet.list)<-c("Tumour", "Immune", "Stroma")
# Remove ribosomal genes & negative probes - done in pseudobulking
# ribosomal<-as.data.frame(read_xlsx("/Volumes/Seagate/Jan170125/materials/RibosomalGenes.xlsx"))
# eSet.list <- lapply(eSet.list, function(eSet) {
#   eSet <- eSet[
#     !rownames(eSet) %in% ribosomal$Approved_symbol &
#       rowData(eSet)$Negative != TRUE,
#   ]
#   return(eSet)
# })
patients_to_exclude<-c("GST47765", "GST47661", # no NACT
                       "GST48798", "GST48495", # ER-positive path report
                       "GST15102", # had tamoxifen
                       "GST48134" # had trastuzumab
)
dge_list<-list()
for(set in names(eSet.list)){
  eSet<-eSet.list[[set]]
  colData(eSet)$ECT_Carbo<-meta$ECT_Carbo[match(colData(eSet)$LEAP_ID, meta$LEAP_ID)]
  eSet<-eSet[,colData(eSet)$ECT_Carbo == "YES" & 
               colData(eSet)$Sample_Type %in% c("DIAGNOSTIC", "RESECTION") &
               colData(eSet)$Response == "Non-Responder" &
               !colData(eSet)$LEAP_ID %in% c("LEAP151", "LEAP152") &
               !colData(eSet)$Patient_ID %in% patients_to_exclude]
  
  tmp.df<-as.data.frame(colData(eSet))
  paired<-tmp.df %>% group_by(Patient_ID) %>%  # Replace 'Patient_ID' with your actual patient identifier column
    filter(n_distinct(Sample_Type) == 2) %>%
    ungroup() %>%
    dplyr::select(Patient_ID)
  
  eSet<-eSet[,colData(eSet)$Patient_ID %in% paired$Patient_ID]
  
  
  ### eSet up data for DGE ###
  colData(eSet)$Sample_Type<-droplevels(colData(eSet)$Sample_Type)
  colData(eSet)$Sample_Type<-gsub("DIAGNOSTIC", "Pre", colData(eSet)$Sample_Type)
  colData(eSet)$Sample_Type<-gsub("RESECTION", "Post", colData(eSet)$Sample_Type)
  
  
  dge<-SE2DGEList(eSet)
  design <- model.matrix(~0 + Sample_Type, data = colData(eSet))
  
  colnames(design) <- gsub("^Sample_Type","",colnames(design))
  colnames(design)
  contr.matrix <- makeContrasts(
    Sample_Type = Post - Pre,
    levels = colnames(design))
  
  keep <- filterByExpr(dge, design)
  table(keep)
  rownames(dge)[!keep]
  
  v <- voom(dge, design, plot = TRUE)
  fit<-lmFit(v,design)
  fit_contrast <- contrasts.fit(fit, contrasts = contr.matrix)
  efit<-eBayes(fit_contrast, robust = TRUE)
  
  results_efit<- decideTests(efit, p.value = 0.05)
  summary_efit <- summary(results_efit)
  results_efit<-as.data.frame(results_efit)
  
  de_results <- topTable(efit, coef = 1, sort.by = "P", n = Inf)
  dge_list[[set]]<-de_results
  
  # Categorize Results based on P-value & FDR for plotting
  results<-de_results
  colnames(results)[colnames(results)=="adj.P.Val"]<-"FDR"
  
  results$Color <- "NS or FC < 0.5"
  results$Color[results$P.Value<0.05] <- "P < 0.05"
  results$Color[results$FDR < 0.05] <- "FDR < 0.05"
  results$Color[results$FDR < 0.001] <- "FDR < 0.001"
  results$Color[abs(results$logFC) < 0.5] <- "NS or FC < 0.5"
  results$Color <- factor(results$Color,
                          levels = c("NS or FC < 0.5", "P < 0.05",
                                     "FDR < 0.05", "FDR < 0.001"))
  
  # pick top genes for either side of volcano to label
  # order genes for convenience:
  # results<-results %>% arrange(logFC,P.Value)
  results$Gene<-rownames(results)
  top_R<-results %>% arrange(desc(logFC), P.Value) %>% head(25)
  top_NR<-results %>% arrange(logFC, P.Value) %>% head(25)
  fdr<-results %>% filter(FDR< 0.05)
  top_genes<-rbind(top_R, top_NR, fdr)
  top_g<-c(top_genes$Gene) 
  
  
  # Graph results
  filename<-paste0(levels(eSet$Segment), "_Pseudobulk_DEGs_v3.pdf")
  p1<-ggplot(results,
             aes(x = logFC, y = -log10(P.Value),
                 color = Color,
                 label = Gene)) +
    geom_point() +
    ggtitle(paste0("DE Genes In Invasive ", levels(eSet$Segment), " Pseudobulk\n Non-Responders Paired: Pre-NACT vs Post-NACT")) +
    labs(x = "Pre-NACT <- log2(FC) -> Post-NACT",
         y = "Significance, -log10(P)",
         color = "Significance"
    ) +
    scale_color_manual(values = c(`FDR < 0.001` = "dodgerblue",
                                  `FDR < 0.05` = "lightblue",
                                  `P < 0.05` = "orange2",
                                  `NS or FC < 0.5` = "gray"),
                       guide = guide_legend(override.aes = list(size = 4))) +
    # scale_y_continuous(expand = expansion(mult = c(0,0.05))) +
    geom_text_repel(data = subset(results, Gene %in% top_g),
                    size = 4, point.padding = 0.15, color = "black",
                    min.segment.length = .1, box.padding = .2, lwd = 2,
                    max.overlaps = 50) +
    theme_Thesis(base_size = 16) +
    theme(legend.position = "bottom", legend.title = element_text(face = "plain")) +
    guides(colour = guide_legend(nrow = 2))
  pdf(filename, onefile = FALSE)
  print(p1)
  dev.off()
  
}

addGeneNames<-function(data){
  data$Gene<-rownames(data)
  return(data)
}

dge_list<-lapply(dge_list, addGeneNames)

write_xlsx(dge_list, "dge_Pre_v_Post_v3.xlsx")

# Get the names of all sheets in the file
sheet_names <- excel_sheets("dge_Pre_v_Post_v3.xlsx")

# Read each sheet into a list of data frames
sheet_list <- lapply(sheet_names, function(sheet) {
  read_excel(path = "dge_Pre_v_Post_v3.xlsx", sheet = sheet)
})

# Optionally, name each list element with the sheet name
names(sheet_list) <- c("tumour", "immune", "stroma")

dge_summaries <- lapply(sheet_list, function(dge) {
  dge_signif <- dge %>% filter(P.Value < 0.05)
  
  dge_summary <- dge_signif %>%
    mutate(TimePoint = case_when(
      logFC > 0 ~ "Post-NACT",
      logFC < 0 ~ "Pre-NACT"
    )) %>%
    group_by(TimePoint) %>%
    summarise(
      n_genes = n(),
      avg_logFC = mean(logFC),
      .groups = 'drop'
    )
  
  return(dge_summary)
})

# TUMOUR
results<-sheet_list$tumour
colnames(results)[colnames(results)=="adj.P.Val"]<-"FDR"

results$Color <- "NS or FC < 0.3"
results$Color[results$P.Value<0.05] <- "P < 0.05"
results$Color[results$FDR < 0.05] <- "FDR < 0.05"
results$Color[results$FDR < 0.001] <- "FDR < 0.001"
results$Color[abs(results$logFC) < 0.3] <- "NS or FC < 0.3"
results$Color <- factor(results$Color,
                        levels = c("NS or FC < 0.3", "P < 0.05",
                                   "FDR < 0.05", "FDR < 0.001"))
goi<-c("CCN1", "FOS", "DUSP1", "SERPINE1", "SNAI2", "MET", "FAT1", "JUN", "THBS2", "PDGFC", "SIRT6", "ATRX", "CCL2", "IFI44", "LTF")

# Graph results
pdf("tumour_final.pdf")
ggplot(results,
       aes(x = logFC, y = -log10(P.Value),
           color = Color,
           label = Gene)) +
  geom_point() +
  ggtitle("DE Genes In Invasive Tumour Pseudobulk\n Non-Responders Paired: Pre-NACT vs Post-NACT") +
  labs(x = "Pre-NACT <- log2(FC) -> Post-NACT",
       y = "Significance, -log10(P)",
       color = "Significance"
  ) +
  scale_color_manual(values = c(`FDR < 0.001` = "dodgerblue",
                                `FDR < 0.05` = "lightblue",
                                `P < 0.05` = "orange2",
                                `NS or FC < 0.3` = "gray"),
                     guide = guide_legend(override.aes = list(size = 4))) +
  # scale_y_continuous(expand = expansion(mult = c(0,0.05))) +
  geom_text_repel(data = subset(results, Gene %in% goi),
                  size = 5, point.padding = 0.15, color = "black",
                  min.segment.length = .1, box.padding = .2, lwd = 2,
                  max.overlaps = 50, bg.colour = "white", fontface = "bold") +
  theme_Thesis(base_size = 16) +
  theme(legend.position = "bottom", legend.title = element_text(face = "plain"))
dev.off()

# IMMUNE
results<-sheet_list$immune
colnames(results)[colnames(results)=="adj.P.Val"]<-"FDR"

results$Color <- "NS or FC < 0.3"
results$Color[results$P.Value<0.05] <- "P < 0.05"
results$Color[results$FDR < 0.05] <- "FDR < 0.05"
results$Color[results$FDR < 0.001] <- "FDR < 0.001"
results$Color[abs(results$logFC) < 0.3] <- "NS or FC < 0.3"
results$Color <- factor(results$Color,
                        levels = c("NS or FC < 0.3", "P < 0.05",
                                   "FDR < 0.05", "FDR < 0.001"))
goi<-c("SIGLEC7", "CD69", "TIMD4", "SIGLEC6", "IL23R", "TSC22D3", "IRF9", "TLR4", "CD14", "XBP1")

# Graph results
pdf("immune_final.pdf")
ggplot(results,
       aes(x = logFC, y = -log10(P.Value),
           color = Color,
           label = Gene)) +
  geom_point() +
  ggtitle("DE Genes In Invasive Immune Pseudobulk\n Non-Responders Paired: Pre-NACT vs Post-NACT") +
  labs(x = "Pre-NACT <- log2(FC) -> Post-NACT",
       y = "Significance, -log10(P)",
       color = "Significance"
  ) +
  scale_color_manual(values = c(`FDR < 0.001` = "dodgerblue",
                                `FDR < 0.05` = "lightblue",
                                `P < 0.05` = "orange2",
                                `NS or FC < 0.3` = "gray"),
                     guide = guide_legend(override.aes = list(size = 4))) +
  # scale_y_continuous(expand = expansion(mult = c(0,0.05))) +
  geom_text_repel(data = subset(results, Gene %in% goi),
                  size = 5, point.padding = 0.15, color = "black",
                  min.segment.length = .1, box.padding = .2, lwd = 2,
                  max.overlaps = 50, bg.colour = "white", fontface = "bold") +
  theme_Thesis(base_size = 16) +
  theme(legend.position = "bottom", legend.title = element_text(face = "plain"))
dev.off()

# STROMA
results<-sheet_list$stroma
colnames(results)[colnames(results)=="adj.P.Val"]<-"FDR"

results$Color <- "NS or FC < 0.3"
results$Color[results$P.Value<0.05] <- "P < 0.05"
results$Color[results$FDR < 0.05] <- "FDR < 0.05"
results$Color[results$FDR < 0.001] <- "FDR < 0.001"
results$Color[abs(results$logFC) < 0.3] <- "NS or FC < 0.3"
results$Color <- factor(results$Color,
                        levels = c("NS or FC < 0.3", "P < 0.05",
                                   "FDR < 0.05", "FDR < 0.001"))
goi<-c("SERPINE1", "CCN1", "CCN2", "MMP11", "POSTN", "TSC22D3", "TLR2", "TNFAIP3", "RGS1", "ALDH1A3", "PGF", "SPINT2", "S100A9", "S100A6", "CLEC9A", "RAD54L", "RIF1", "TPPP2")

# Graph results
pdf("stroma_final.pdf")
ggplot(results,
       aes(x = logFC, y = -log10(P.Value),
           color = Color,
           label = Gene)) +
  geom_point() +
  ggtitle("DE Genes In Invasive Stroma Pseudobulk\n Non-Responders Paired: Pre-NACT vs Post-NACT") +
  labs(x = "Pre-NACT <- log2(FC) -> Post-NACT",
       y = "Significance, -log10(P)",
       color = "Significance"
  ) +
  scale_color_manual(values = c(`FDR < 0.001` = "dodgerblue",
                                `FDR < 0.05` = "lightblue",
                                `P < 0.05` = "orange2",
                                `NS or FC < 0.3` = "gray"),
                     guide = guide_legend(override.aes = list(size = 4))) +
  # scale_y_continuous(expand = expansion(mult = c(0,0.05))) +
  geom_text_repel(data = subset(results, Gene %in% goi),
                  size = 5, point.padding = 0.15, color = "black",
                  min.segment.length = .1, box.padding = .2, lwd = 2,
                  max.overlaps = 50, bg.colour = "white", fontface = "bold") +
  theme_Thesis(base_size = 16) +
  theme(legend.position = "bottom", legend.title = element_text(face = "plain"))
dev.off()