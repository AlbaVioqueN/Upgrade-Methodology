library(GeomxTools)
library(scales)
library(robustbase)
library(mclust)
library(reshape)
library(dMod)
library(NanoStringNCTools)
library(GeoMxWorkflows)
library(ggplot2)
library(ggpubr)
library(reshape2)
library(RColorBrewer)
library(robustarima);
library(standR)
library(SpatialExperiment)
library(scater)
library(dMod)
library(preprocessCore)
library(fitdistrplus)
library(readxl)
source("/Volumes/Seagate/ST_Paper/workflow/src/CalculateNegativeProbe.R")
source("/Volumes/Seagate/ST_Paper/workflow/src/createPseudobulk.R")
source("/Volumes/Seagate/ST_Paper/workflow/src/FilterNegativeProbes.R")
source("/Volumes/Seagate/ST_Paper/workflow/src/PlotNegativeProbes.R")
source("/Volumes/Seagate/ST_Paper/workflow/src/Theme.R")

################################################################################
####  Pseudobulk                                                            ####
################################################################################
# Working directory
setwd("/Volumes/Seagate/Thesis/Chapter3/Pseudobulk/Out/")
# Load raw data, no QC
load("/Volumes/Seagate/ST_Paper/workflow/Out/ReadIn.RData")
# Load QC data for selected the good ROI
load("/Volumes/Seagate/ST_Paper/workflow/Out/postQC.RData")
eSet_qc <- eSet.RUV
rm(eSet.RUV)

# Filter segments - no need for Segment QC
eSet <- eSet[,rownames(pData(eSet)) %in% rownames(colData(eSet_qc))]
pData(eSet)$Patient_ID<-as.factor(colData(eSet_qc)$Patient_ID[match(rownames(pData(eSet)), rownames(colData(eSet_qc)))])
pData(eSet)$LEAP_ID<-as.factor(colData(eSet_qc)$LEAP_ID[match(rownames(pData(eSet)), rownames(colData(eSet_qc)))])
pData(eSet)$Tissue_ID<-as.factor(colData(eSet_qc)$Tissue_ID[match(rownames(pData(eSet)), rownames(colData(eSet_qc)))])
pData(eSet)$Sample_Type<-as.factor(colData(eSet_qc)$Sample_Type[match(rownames(pData(eSet)), rownames(colData(eSet_qc)))])
pData(eSet)$Response<-as.factor(colData(eSet_qc)$Response[match(rownames(pData(eSet)), rownames(colData(eSet_qc)))])
pData(eSet)$Nuclei<-as.numeric(pData(eSet)$Nuclei)
pData(eSet)$Area<-as.numeric(pData(eSet)$Area)
pData(eSet)$Epithelial_E<-as.factor(colData(eSet_qc)$Epithelial_E[match(rownames(pData(eSet)), rownames(colData(eSet_qc)))])
eSet<-eSet[,!pData(eSet)$Sample_Type == "PELLET" &
             pData(eSet)$Segment == "PanCK+" & 
             grepl("Invasive", pData(eSet)$Epithelial_E)]
dim(eSet)
# Features  Samples 
# 18815     2381 

# Filter genes based on previous QC
eSet<-eSet[rownames(fData(eSet)) %in% rowData(eSet_qc)$RTS_ID,]
dim(eSet)
# Features  Samples 
# 18501     2110

# Remove ribosomal genes and IGGs
ribosomal<-as.data.frame(read_xlsx("/Volumes/Seagate/Jan170125/materials/RibosomalGenes.xlsx"))
iggs<-fData(eSet)$TargetName[startsWith(fData(eSet)$TargetName, "IG")]
eSet<-eSet[!fData(eSet)$TargetName %in% ribosomal$Approved_symbol &
             !fData(eSet)$TargetName %in% iggs,]

# Creation of th pseudobulk associated to each LEAP_ID 
eSet_pseudobulk <- createPseudobulk(eSet, id.vars = "LEAP_ID") # This version of the function allows for calculateNegativeProbe function needed later
eSet_pseudobulk <- eSet_pseudobulk[,pData(eSet_pseudobulk)$Segment != "NTC"]
dim(eSet_pseudobulk)
# Features  Samples 
# 18519      128

pData(eSet_pseudobulk)$Segment <- factor(pData(eSet_pseudobulk)$Segment, levels = c("Tumour"))


# Processing --------------------------------------------------------------
eSet_pseudobulk <- shiftCountsOne(eSet_pseudobulk)
eSet_pseudobulk <- calculateNegativeProbe(eSet_pseudobulk) # Calculate negative probes at pseudobulk level, includes LOQ,NegGeoMean, GDR  calculations

# # #  Prepare data for spatial experiment
# fData(eSet_pseudobulk)$TargetName[fData(eSet_pseudobulk)$Negative == TRUE]
# fData(eSet_pseudobulk)$TargetName[fData(eSet_pseudobulk)$Negative == TRUE] <- fData(eSet_pseudobulk)$RTS_ID[fData(eSet_pseudobulk)$Negative == TRUE]
# fData(eSet_pseudobulk)$TargetName[fData(eSet_pseudobulk)$Negative == TRUE]

exprs.countdata <- data.frame(TargetName = fData(eSet_pseudobulk)$TargetName, exprs(eSet_pseudobulk))
colnames(exprs.countdata) <- c("TargetName", colnames(exprs(eSet_pseudobulk)))
exprs.countdata[is.na(exprs.countdata)] <- 1

##  PREPARE SAMPLE META
exprs.samplemeta <- data.frame(SegmentDisplayName = rownames(pData(eSet_pseudobulk)),
                               pData(eSet_pseudobulk))
colnames(exprs.samplemeta)[colnames(exprs.samplemeta) %in% c("ROI.Coordinate.X", "ROI.Coordinate.Y")] <- c("ROICoordinateX", "ROICoordinateY")
exprs.samplemeta$ROICoordinateX<-as.numeric(exprs.samplemeta$ROICoordinateX)
exprs.samplemeta$ROICoordinateY<-as.numeric(exprs.samplemeta$ROICoordinateY)

##  Prepare gene metadata 
exprs.genemeta <- data.frame(RTS_ID = fData(eSet_pseudobulk)$RTS_ID,
                             TargetName = fData(eSet_pseudobulk)$TargetName,
                             Negative = ifelse(fData(eSet_pseudobulk)$CodeClass == "Negative", TRUE, FALSE))

eSet <- readGeoMx(exprs.countdata, exprs.samplemeta, exprs.genemeta, rmNegProbe = TRUE)
rm(list=c("exprs.countdata", "exprs.samplemeta", "exprs.genemeta", "eSet_pseudobulk"))

# Normalise according to optimal method as previously found
eSet.CPM<-geomxNorm(eSet, "CPM")
eSet.CPM<-eSet.CPM[,!colData(eSet)$Slide.Name %in% c("LEAP Slide 16", "LEAP Slide 17")]
saveRDS(eSet.CPM, "tumour_pseudobulk.RData", version = 2)

