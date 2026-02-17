# Workspace ---------------------------------------------------------------
source("/Volumes/Seagate/ST_Paper/workflow/src/Theme.R")
require("ggplot2");require("dplyr");require("tibble");require("writexl")
require("SummarizedExperiment");require("GWENA");require("ConsensusClusterPlus")
require("SpatialExperiment");require("SingleCellExperiment");require("readxl")
require("edgeR");require("limma");require("grepl");require("ggrepel")

# Directory
setwd("/Volumes/Seagate/Thesis/Chapter3/Pseudobulk/RvNR/DGE/")
meta<-read_xlsx("/Volumes/Seagate/Jan170125/materials/Final_Tissue_Metadata_August25.xlsx")
eSet.list<-list(tumour.eSet = readRDS("/Volumes/Seagate/Thesis/Chapter3/Pseudobulk/Out/tumour_pseudobulk.RData"),
                immune.eSet = readRDS("/Volumes/Seagate/Thesis/Chapter3/Pseudobulk/Out/immune_pseudobulk.RData"),
                stroma.eSet = readRDS("/Volumes/Seagate/Thesis/Chapter3/Pseudobulk/Out/stroma_pseudobulk.RData"))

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
               colData(eSet)$Sample_Type == "DIAGNOSTIC" &
               !colData(eSet)$LEAP_ID %in% c("LEAP151", "LEAP152") &
               !colData(eSet)$Patient_ID %in% patients_to_exclude]
  
  
  ### eSet up data for DGE ###
  colData(eSet)$Response<-droplevels(colData(eSet)$Response)
  colData(eSet)$Response<-gsub("-", "_", colData(eSet)$Response)
  colData(eSet)$Response<-factor(colData(eSet)$Response, levels = c("Responder", "Non_Responder"))
  
  dge<-SE2DGEList(eSet)
  design <- model.matrix(~0 + Response, data = colData(eSet))
  
  colnames(design) <- gsub("^Response","",colnames(design))
  colnames(design)
  contr.matrix <- makeContrasts(
    Response = Responder - Non_Responder,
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
  
  results$Color <- "NS or FC < 0.3"
  results$Color[results$P.Value<0.05] <- "P < 0.05"
  results$Color[results$FDR < 0.05] <- "FDR < 0.05"
  results$Color[results$FDR < 0.001] <- "FDR < 0.001"
  results$Color[abs(results$logFC) < 0.5] <- "NS or FC < 0.3"
  results$Color <- factor(results$Color,
                          levels = c("NS or FC < 0.3", "P < 0.05",
                                     "FDR < 0.05", "FDR < 0.001"))
  
  # pick top genes for either side of volcano to label
  # order genes for convenience:
  # results<-results %>% arrange(logFC,P.Value)
  results$Gene<-rownames(results)
  top_R<-results %>% arrange(desc(logFC), P.Value) %>% head(10)
  top_NR<-results %>% arrange(logFC, P.Value) %>% head(10)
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
    ggtitle(paste0("DE Genes In Invasive ", levels(eSet$Segment), " Pseudobulk\n Responder vs Non-Responder")) +
    labs(x = "Non-Responders <- log2(FC) -> Responders",
         y = "Significance, -log10(P)",
         color = "Significance"
    ) +
    scale_color_manual(values = c(`FDR < 0.001` = "dodgerblue",
                                  `FDR < 0.05` = "lightblue",
                                  `P < 0.05` = "orange2",
                                  `NS or FC < 0.3` = "gray"),
                       guide = guide_legend(override.aes = list(size = 4))) +
    # scale_y_continuous(expand = expansion(mult = c(0,0.05))) +
    geom_text_repel(data = subset(results, Gene %in% top_g),
                    size = 4, point.padding = 0.15, color = "black",
                    min.segment.length = .1, box.padding = .2, lwd = 2,
                    max.overlaps = 50) +
    theme_Thesis(base_size = 16) +
    theme(legend.position = "bottom", legend.title = element_text(face = "plain"))
  pdf(filename, onefile = FALSE)
  print(p1)
  dev.off()
  
}

addGeneNames<-function(data){
  data$Gene<-rownames(data)
  return(data)
}

dge_list<-lapply(dge_list, addGeneNames)

write_xlsx(dge_list, "dge_RvNR_v3.xlsx")

# Get the names of all sheets in the file
sheet_names <- excel_sheets("dge_RvNR_v3.xlsx")

# Read each sheet into a list of data frames
sheet_list <- lapply(sheet_names, function(sheet) {
  read_excel(path = "dge_RvNR_v3.xlsx", sheet = sheet)
})

# Optionally, name each list element with the sheet name
names(sheet_list) <- c("tumour", "immune", "stroma")

dge_summaries <- lapply(sheet_list, function(dge) {
  dge_signif <- dge %>% filter(P.Value < 0.05)
  
  dge_summary <- dge_signif %>%
    mutate(Response = case_when(
      logFC > 0 ~ "Responders",
      logFC < 0 ~ "Non-Responders"
    )) %>%
    group_by(Response) %>%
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
goi<-c("STAT3", "MAPK3", "AKT3", "CDKN1B", "SMARCA2", "TP53BPT", "LGALS1", "TNFS13B", "DROSHA", "MYC", "BIRC5", "AKT2", "H2AX", "PARP12", "ATRX", "IFNGR2", "PDCD5", "NFKBID")
goi<-c("ADAM15", "SPATA2", "SLC22A23", "CLDN7")
# Graph results
pdf("tumour_RvNR_final.pdf")
ggplot(results,
           aes(x = logFC, y = -log10(P.Value),
               color = Color,
               label = Gene)) +
  geom_point() +
  ggtitle("DE Genes In Invasive Tumour Pseudobulk\n Responder vs Non-Responder") +
  labs(x = "Non-Responders <- log2(FC) -> Responders",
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
goi<-c("CCL19", "CCL17", "CCL18", "IL17D", "IL37", "IL17REL", "IL17B", "IL6", "IL22", "CXCL13", "CXCR5", "TNFAIP8L3", "TNFRSF18", "TNFSF18", "TNFRSF17", "MFSD6L", "MAPKBP1", "IL4I1", "HES4", "MIF", "IFNGR2")

# Graph results
pdf("immune_RvNR_final.pdf")
ggplot(results,
       aes(x = logFC, y = -log10(P.Value),
           color = Color,
           label = Gene)) +
  geom_point() +
  ggtitle("DE Genes In Invasive Immune Pseudobulk\n Responder vs Non-Responder") +
  labs(x = "Non-Responders <- log2(FC) -> Responders",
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
goi<-c("CCL5", "CCL19", "CCL21", "GPNMB", "AIF1L", "CIITA", "HLA-DQA1", "HLA-DQB1", "HLA-DPB1", "SLIT2", "TGFBR3", "MUC1", "CAPG", "SLAMF7", "VEGFA", "FN1", "LOXL2", "ACTA2", "THBS2", "MMP14", "COL1A1", "COL1A2", "COL5A1", "COL5A2", "COL6A1", "COL6A2"
)

# Graph results
pdf("stroma_RvNR_final.pdf")
ggplot(results,
       aes(x = logFC, y = -log10(P.Value),
           color = Color,
           label = Gene)) +
  geom_point() +
  ggtitle("DE Genes In Invasive Stroma Pseudobulk\n Responder vs Non-Responder") +
  labs(x = "Non-Responders <- log2(FC) -> Responders",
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
