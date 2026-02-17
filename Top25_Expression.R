library(readxl)
library(dplyr)
setwd("/Volumes/One Touch/Organoid_Project/")
load("/Volumes/One Touch/ST_Paper/workflow/Out/postQC_Aug25.RData")
eSet<-eSet.RUV
rm(eSet.RUV)

eSet<-eSet[,colData(eSet)$Segment == "PanCK+"]
exprs<-assay(eSet, "logcounts")
exprs_filter<-exprs[c("ADAM15", "SLC22A23", "CCN1", "CCN2", "DUSP1", "NR4A1", "FAT1"), ]

exprs_list <- list()

for (gene in rownames(exprs_filter)) {
  
  df <- data.frame(
    t(exprs_filter[gene, ]),
    Tissue_ID = colData(eSet)$Tissue_ID,
    LEAP_ID = colData(eSet)$LEAP_ID,
    Sample_Type = colData(eSet)$Sample_Type,
    Patient_ID = colData(eSet)$Patient_ID,
    Histology = colData(eSet)$Epithelial_E
  )
  
  # Rank samples by expression (highest first)
  top_df <- df %>% 
    arrange(desc(gene)) %>% 
    slice_head(prop = 0.25)
  
  # Store in list (name by gene)
  exprs_list[[gene]] <- top_df
}

# ---------------------------------------------------
# Get samples common across all gene-specific lists
# (using LEAP_ID as sample identifier — change if needed)

common_samples <- Reduce(
  intersect,
  lapply(exprs_list, function(x) rownames(x))
)

final_df<-as.data.frame(t(exprs_filter[,common_samples]))
final_df$DCC_ID<-rownames(final_df)
meta <- data.frame(
  DCC_ID = rownames(colData(eSet)),
  Tissue_ID = colData(eSet)$Tissue_ID,
  LEAP_ID = colData(eSet)$LEAP_ID,
  Sample_Type = colData(eSet)$Sample_Type,
  Patient_ID = colData(eSet)$Patient_ID,
  Histology = colData(eSet)$Epithelial_E
)

final_df<-left_join(final_df, meta, by = "DCC_ID")

cellstates<-read.csv2("/Volumes/One Touch/ST_Paper/workflow/Out/CellStates_Oct25.csv")
final_df$EpithelialArchetype<-gsub("EpithelialArchetype", "EA", cellstates$CellState[match(final_df$DCC_ID, cellstates$X)])

final_df<-final_df[!final_df$Histology == "Pellet",]

write.csv(final_df, "top_PanCK_ROIs.csv")