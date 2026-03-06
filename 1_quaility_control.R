#############################################
# This code is for Supp table 2.
# 1. to get original cell count no
# 2. to estimate cut-off % mt
# 3. to estimate cut-off % ribo
# 4. to get expected count of doublets (nExp)
# 5. to get pKa value
# 6. And get QC Seurat object; sdj
############################################

# SET-UP Codes
rm(list = ls()); gc(); library(Seurat); library(DoubletFinder)

# Parallel computing
# library("future")
# plan(multisession, workers = 4)

# Memory swap
# memory.limit(819200) # 100 Gib

# LIST SET-UP, read METADATA
metadata <- read.csv('./data/metadata.csv')
rawdata.dir <- "./rawdata/"

for(i in c(1:10,13:15)){#metadata$NO
process.dir <- paste0('./data/',metadata$SAMPLE_ID[i],"/")
dir.create(process.dir,showWarnings = F)
### Part A. Quality Control
## 1. Get dataset and apply default detection-based filtering
data.rdt <- Read10X(data.dir =paste0(rawdata.dir,metadata$SUBDIRECTORY[i],metadata$DIR_FILTERED[i]))

Raw_cells<- ncol(data.rdt)
Raw_RNA <- nrow(data.rdt)

data.sbj <- CreateSeuratObject(data.rdt, project = metadata$PROJECT_ID[i], min.cells = 3, min.features = 200); rm(data.rdt)
data.sbj <- RenameCells(data.sbj, add.cell.id = metadata$PROJECT_ID[i])

Detect_based_QC_cells<- ncol(data.sbj)
Detect_based_QC_RNA <- nrow(data.sbj)

## 2. Preprocessing of QC
# 2.1 Get mito percentage
data.sbj[["percent_mt"]] <- PercentageFeatureSet(data.sbj, "^MT-")
Percent_mito_Q <- paste0(
  sprintf("%.3f",round(quantile(data.sbj$percent_mt, 0.5),3)),
  " [",
  sprintf("%.3f",round(quantile(data.sbj$percent_mt, 0.25),3)),
  "\U2013",
  sprintf("%.3f",round(quantile(data.sbj$percent_mt, 0.75),3)),
  "]")

# 2.2 Get ribosomal protein percentage
data.sbj[["percent_ribo"]] <- PercentageFeatureSet(data.sbj, "^RP[SL]")
Percent_ribo_Q <- paste0(
  sprintf("%.3f",round(quantile(data.sbj$percent_ribo, 0.5),3)),
  " [",
  sprintf("%.3f",round(quantile(data.sbj$percent_ribo, 0.25),3)),
  "\U2013",
  sprintf("%.3f",round(quantile(data.sbj$percent_ribo, 0.75),3)),
  "]")

# 2.3 Get hemoglobin genes percentage
data.sbj[["percent_hb"]] <- PercentageFeatureSet(data.sbj, "^HB[^(P)]")
Percent_hb_Q <- paste0(
  sprintf("%.3f",round(quantile(data.sbj$percent_hb, 0.5),3)),
  " [",
  sprintf("%.3f",round(quantile(data.sbj$percent_hb, 0.25),3)),
  "\U2013",
  sprintf("%.3f",round(quantile(data.sbj$percent_hb, 0.75),3)),
  "]")
# 2.4 Get platelet genes percentage
data.sbj[["percent_plat"]] <- PercentageFeatureSet(data.sbj, "PECAM1|PF4")
Percent_plat_Q <- paste0(
  sprintf("%.3f",round(quantile(data.sbj$percent_plat, 0.5),3)),
  " [",
  sprintf("%.3f",round(quantile(data.sbj$percent_plat, 0.25),3)),
  "\U2013",
  sprintf("%.3f",round(quantile(data.sbj$percent_plat, 0.75),3)),
  "]")

# 2.5 Plot before_QC
# feats <- c("nFeature_RNA", "nCount_RNA", "percent_mt", "percent_ribo", "percent_hb", "percent_plat")
# VlnPlot(data.sbj, features = feats, pt.size = 0.1, ncol = 3)

# FeatureScatter(data.sbj, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
# 2.6 Save important parameter
# plot 1
jpeg(paste0(process.dir,"Bef_QC_nFeature_percent_mt.jpeg"), width = 4000, height=3000, res = 600)
print(
  VlnPlot(data.sbj, features = c("nFeature_RNA", "nCount_RNA", "percent_mt"), pt.size = 0.1, ncol = 3)
)
dev.off()

# plot 2
jpeg(paste0(process.dir, "Bef_QC_FeatureScatter.jpeg"), width = 4000, height=3000, res = 600)
print(FeatureScatter(data.sbj, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
)
dev.off()

## 3. Apply basic QC parameter (percent_mt <= 10 & percent_ribo > 5)
data.sqj <- subset(data.sbj, subset = (percent_mt <= 10) & (percent_ribo >= 5))
                   # & nFeature_RNA<4500); rm(data.sbj) # PBMC (PMID 34521850)

# 3.1 Plot after_QC
# VlnPlot(data.sqj, features = feats, pt.size = 0.1, ncol = 3)
# FeatureScatter(data.sqj, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
# 3.2 Remove unnecessary ^MT and ^RP genes
data.sqj <- data.sqj[!grepl("MALAT1", rownames(data.sqj)), ]
data.sqj <- data.sqj[!grepl("^MT-", rownames(data.sqj)), ]

## 4. Dimension reduction
# 4.1 Normalization
data.snj  = NormalizeData(data.sqj , normalization.method = "LogNormalize", scale.factor = 10000); rm(data.sqj)
# 4.2 Feature selection & Plot
data.snj <- FindVariableFeatures(data.snj , selection.method = "vst", nfeatures = 2000); v.genes <- VariableFeatures(data.snj)
LabelPoints(plot = VariableFeaturePlot(data.snj), points = v.genes[1:15],repel = T)

# 4.3 Scaling
data.ssj <- ScaleData(data.snj, features = v.genes, vars.to.regress = c("nFeature_RNA", "percent_mt")); rm(data.snj)

# 4.4 Linear Dimensional Reduction by PCA
data.spj  <- RunPCA(object = data.ssj , features = v.genes, npcs = 20); rm(data.ssj)
# 4.5 Determine distance
data.suj  <- RunUMAP(data.spj , dims = 1:10);rm(data.spj)

# 4.6 Visualize
jpeg(paste0(process.dir, "Bef_QC_DimPlot.jpeg"), width = 4000, height=3000, res = 600)
print(DimPlot(data.suj, reduction = "umap", label = T))
dev.off()

# 4.7 Count recovered cells
Mito_Ribo_QC_cells <- ncol(data.suj)
Mito_Ribo_QC_RNA <- nrow(data.suj)
Recoverd_cell_count <- ncol(data.suj)

## 5. DoubletFinder
# 5.1 pK Parameter adjustment
sweep.res <- paramSweep_v3(data.suj, PCs = 1:10, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)

# 5.2 visualization by linear curve
jpeg(paste0(process.dir,  "Optimal_pK.jpeg"), width = 4000, height=3000, res = 600)
bcmvn <- find.pK(sweep.stats)
pK=as.numeric(as.character(bcmvn$pK))
BCmetric=bcmvn$BCmetric
pK_choose = pK[which(BCmetric %in% max(BCmetric))]
par(mar=c(5,4,4,8)+1,cex.main=1.2,font.main=2)
plot(x = pK, y = BCmetric, pch = 16,type="b", col = "blue",lty=1)
abline(v=pK_choose,lwd=2,col='red',lty=2)
title("The BCmvn distributions")
text(pK_choose,max(BCmetric),as.character(pK_choose),pos = 4,col = "red")
dev.off()

# 5.4 define the expected number of doublet cells: nExp = No_recovered_cells X 0.0007589 + 0.0527214
Multiplet_rate <- (Recoverd_cell_count*0.0007589 + 0.0527214)/100
nExp <- round(Recoverd_cell_count * Multiplet_rate)
data.suj <- doubletFinder_v3(data.suj, pN = 0.25, pK = pK_choose, nExp = nExp, PCs = 1:10)

# 5.5 Extract the correct column name and visualize
DF.name = colnames(data.suj@meta.data)[grepl("DF.classification", colnames(data.suj@meta.data))]

# Plot 1
jpeg(paste0(process.dir, "Localization_doublet.jpeg"), width = 4000, height=3000, res = 600)
print(
  cowplot::plot_grid(ncol = 2, DimPlot(data.suj, group.by = "orig.ident") + NoAxes(), DimPlot(data.suj, group.by = DF.name) + NoAxes())
)
dev.off()

# Plot 2
VlnPlot(data.suj, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)

## 6. get final product and save
data.sdj = data.suj[, data.suj@meta.data[, DF.name] == "Singlet"]
Singlet_cell_count <- ncol(data.sdj)
Doublet_cell_count <- ncol(data.suj)-ncol(data.sdj)

# Plot 1
jpeg(paste0(process.dir, "Aft_QC_FeatureScatter.jpeg"), width = 4000, height=3000, res = 600)
print(
  FeatureScatter(data.sdj, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
)
dev.off()

# Plot 2
jpeg(paste0(process.dir, "Aft_QC_DimPlot.jpeg"), width = 4000, height=3000, res = 600)
print(
DimPlot(data.sdj, group.by = "orig.ident")
)
dev.off()

# Save final product
saveRDS(data.sdj, paste0(process.dir,metadata$PROJECT_ID[i],".sdj"))

# Table
if(i==1){ 
Result <- cbind(Raw_cells,Raw_RNA,Detect_based_QC_cells,Detect_based_QC_RNA,Percent_mito_Q,Percent_ribo_Q,Percent_hb_Q,Percent_plat_Q,Mito_Ribo_QC_cells,Mito_Ribo_QC_RNA,pK_choose,Multiplet_rate,nExp,Doublet_cell_count,Singlet_cell_count)
rownames(Result) <- metadata$SAMPLE_ID[i]
}else{
  B <- cbind(Raw_cells,Raw_RNA,Detect_based_QC_cells,Detect_based_QC_RNA,Percent_mito_Q,Percent_ribo_Q,Percent_hb_Q,Percent_plat_Q,Mito_Ribo_QC_cells,Mito_Ribo_QC_RNA,pK_choose,Multiplet_rate,nExp,Doublet_cell_count,Singlet_cell_count)
  rownames(B) <- metadata$SAMPLE_ID[i]
  Result <- rbind(Result,B)
  }
}

# Save table
write.csv(Result,"./output/table/qc_profile.csv",row.names = T)







# SET-UP Codes
rm(list = ls()); gc(); library(Seurat); library(DoubletFinder)

# Parallel computing
# library("future")
# plan(multisession, workers = 4)

# Memory swap
# memory.limit(819200) # 100 Gib

# LIST SET-UP, read METADATA
metadata <- read.csv('./data/metadata.csv')
rawdata.dir <- "./rawdata/"





############# parallelization
library(foreach)
library(doParallel)
core_number <- 15
cl <- makeCluster(core_number)
registerDoParallel(cl)

foreach(i = 1:length(metadata$NO), .packages = c("Seurat", "cowplot","DoubletFinder"), .combine = rbind) %dopar% {
  options(Seurat.object.assay.version = "v5")
  metadata <- read.csv('./data/metadata.csv')
  rawdata.dir <- "./rawdata/"
  process.dir <- paste0('./data/',metadata$SAMPLE_ID[i],"/")
  dir.create(process.dir,showWarnings = F)
  ### Part A. Quality Control
  ## 1. Get dataset and apply default detection-based filtering
  data.rdt <- Read10X(data.dir =paste0(rawdata.dir,metadata$SUBDIRECTORY[i],metadata$DIR_FILTERED[i]))
  
  Raw_cells<- ncol(data.rdt)
  Raw_RNA <- nrow(data.rdt)
  
  data.sbj <- CreateSeuratObject(data.rdt, project = metadata$PROJECT_ID[i], min.cells = 3, min.features = 200); rm(data.rdt)
  data.sbj <- RenameCells(data.sbj, add.cell.id = metadata$PROJECT_ID[i])
  
  Detect_based_QC_cells<- ncol(data.sbj)
  Detect_based_QC_RNA <- nrow(data.sbj)
  
  ## 2. Preprocessing of QC
  # 2.1 Get mito percentage
  data.sbj[["percent_mt"]] <- PercentageFeatureSet(data.sbj, "^MT-")
  Percent_mito_Q <- paste0(
    sprintf("%.3f",round(quantile(data.sbj$percent_mt, 0.5),3)),
    " [",
    sprintf("%.3f",round(quantile(data.sbj$percent_mt, 0.25),3)),
    "\U2013",
    sprintf("%.3f",round(quantile(data.sbj$percent_mt, 0.75),3)),
    "]")
  
  # 2.2 Get ribosomal protein percentage
  data.sbj[["percent_ribo"]] <- PercentageFeatureSet(data.sbj, "^RP[SL]")
  Percent_ribo_Q <- paste0(
    sprintf("%.3f",round(quantile(data.sbj$percent_ribo, 0.5),3)),
    " [",
    sprintf("%.3f",round(quantile(data.sbj$percent_ribo, 0.25),3)),
    "\U2013",
    sprintf("%.3f",round(quantile(data.sbj$percent_ribo, 0.75),3)),
    "]")
  
  # 2.3 Get hemoglobin genes percentage
  data.sbj[["percent_hb"]] <- PercentageFeatureSet(data.sbj, "^HB[^(P)]")
  Percent_hb_Q <- paste0(
    sprintf("%.3f",round(quantile(data.sbj$percent_hb, 0.5),3)),
    " [",
    sprintf("%.3f",round(quantile(data.sbj$percent_hb, 0.25),3)),
    "\U2013",
    sprintf("%.3f",round(quantile(data.sbj$percent_hb, 0.75),3)),
    "]")
  # 2.4 Get platelet genes percentage
  data.sbj[["percent_plat"]] <- PercentageFeatureSet(data.sbj, "PECAM1|PF4")
  Percent_plat_Q <- paste0(
    sprintf("%.3f",round(quantile(data.sbj$percent_plat, 0.5),3)),
    " [",
    sprintf("%.3f",round(quantile(data.sbj$percent_plat, 0.25),3)),
    "\U2013",
    sprintf("%.3f",round(quantile(data.sbj$percent_plat, 0.75),3)),
    "]")
  
  # 2.5 Plot before_QC
  # feats <- c("nFeature_RNA", "nCount_RNA", "percent_mt", "percent_ribo", "percent_hb", "percent_plat")
  # VlnPlot(data.sbj, features = feats, pt.size = 0.1, ncol = 3)
  
  # FeatureScatter(data.sbj, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
  # 2.6 Save important parameter
  # plot 1
  jpeg(paste0(process.dir,"Bef_QC_nFeature_percent_mt.jpeg"), width = 4000, height=3000, res = 600)
  print(
    VlnPlot(data.sbj, features = c("nFeature_RNA", "nCount_RNA", "percent_mt"), pt.size = 0.1, ncol = 3)
  )
  dev.off()
  
  # plot 2
  jpeg(paste0(process.dir, "Bef_QC_FeatureScatter.jpeg"), width = 4000, height=3000, res = 600)
  print(FeatureScatter(data.sbj, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
  )
  dev.off()
  
  ## 3. Apply basic QC parameter (percent_mt <= 10 & percent_ribo > 5)
  data.sqj <- subset(data.sbj, subset = percent_mt <= 10 & percent_ribo >= 5); rm(data.sbj) #= 이 붙는게 맞는지
  
  # 3.1 Plot after_QC
  # VlnPlot(data.sqj, features = feats, pt.size = 0.1, ncol = 3)
  # FeatureScatter(data.sqj, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
  # 3.2 Remove unnecessary ^MT and ^RP genes
  data.sqj <- data.sqj[!grepl("MALAT1", rownames(data.sqj)), ]
  data.sqj <- data.sqj[!grepl("^MT-", rownames(data.sqj)), ]
  
  ## 4. Dimension reduction
  # 4.1 Normalization
  data.snj  = NormalizeData(data.sqj , normalization.method = "LogNormalize", scale.factor = 10000); rm(data.sqj)
  # 4.2 Feature selection & Plot
  data.snj <- FindVariableFeatures(data.snj , selection.method = "vst", nfeatures = 2000); v.genes <- VariableFeatures(data.snj)
  LabelPoints(plot = VariableFeaturePlot(data.snj), points = v.genes[1:15],repel = T)
  
  # 4.3 Scaling
  data.ssj <- ScaleData(data.snj, features = v.genes, vars.to.regress = c("nFeature_RNA", "percent_mt")); rm(data.snj)
  
  # 4.4 Linear Dimensional Reduction by PCA
  data.spj  <- RunPCA(object = data.ssj , features = v.genes, npcs = 20); rm(data.ssj)
  # 4.5 Determine distance
  data.suj  <- RunUMAP(data.spj , dims = 1:10);rm(data.spj)
  
  # 4.6 Visualize
  jpeg(paste0(process.dir, "Bef_QC_DimPlot.jpeg"), width = 4000, height=3000, res = 600)
  print(DimPlot(data.suj, reduction = "umap", label = T))
  dev.off()
  
  # 4.7 Count recovered cells
  Mito_Ribo_QC_cells <- ncol(data.suj)
  Mito_Ribo_QC_RNA <- nrow(data.suj)
  Recoverd_cell_count <- ncol(data.suj)
  
  ## 5. DoubletFinder
  # 5.1 pK Parameter adjustment
  sweep.res <- paramSweep(data.suj, PCs = 1:10, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
  
  # 5.2 visualization by linear curve
  jpeg(paste0(process.dir,  "Optimal_pK.jpeg"), width = 4000, height=3000, res = 600)
  bcmvn <- find.pK(sweep.stats)
  pK=as.numeric(as.character(bcmvn$pK))
  BCmetric=bcmvn$BCmetric
  pK_choose = pK[which(BCmetric %in% max(BCmetric))]
  par(mar=c(5,4,4,8)+1,cex.main=1.2,font.main=2)
  plot(x = pK, y = BCmetric, pch = 16,type="b", col = "blue",lty=1)
  abline(v=pK_choose,lwd=2,col='red',lty=2)
  title("The BCmvn distributions")
  text(pK_choose,max(BCmetric),as.character(pK_choose),pos = 4,col = "red")
  dev.off()
  
  # 5.4 define the expected number of doublet cells: nExp = No_recovered_cells X 0.0007589 + 0.0527214
  Multiplet_rate <- (Recoverd_cell_count*0.0007589 + 0.0527214)/100
  nExp <- round(Recoverd_cell_count * Multiplet_rate)
  data.suj <- doubletFinder(data.suj, pN = 0.25, pK = pK_choose, nExp = nExp, PCs = 1:10)
  
  # 5.5 Extract the correct column name and visualize
  DF.name = colnames(data.suj@meta.data)[grepl("DF.classification", colnames(data.suj@meta.data))]
  
  # Plot 1
  jpeg(paste0(process.dir, "Localization_doublet.jpeg"), width = 4000, height=3000, res = 600)
  print(
    cowplot::plot_grid(ncol = 2, DimPlot(data.suj, group.by = "orig.ident") + NoAxes(), DimPlot(data.suj, group.by = DF.name) + NoAxes())
  )
  dev.off()
  
  # Plot 2
  VlnPlot(data.suj, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)
  
  ## 6. get final product and save
  data.sdj = data.suj[, data.suj@meta.data[, DF.name] == "Singlet"]
  Singlet_cell_count <- ncol(data.sdj)
  Doublet_cell_count <- ncol(data.suj)-ncol(data.sdj)
  
  # Plot 1
  jpeg(paste0(process.dir, "Aft_QC_FeatureScatter.jpeg"), width = 4000, height=3000, res = 600)
  print(
    FeatureScatter(data.sdj, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
  )
  dev.off()
  
  # Plot 2
  jpeg(paste0(process.dir, "Aft_QC_DimPlot.jpeg"), width = 4000, height=3000, res = 600)
  print(
    DimPlot(data.sdj, group.by = "orig.ident")
  )
  dev.off()
  
  # Save final product
  saveRDS(data.sdj, paste0(process.dir,metadata$PROJECT_ID[i],".sdj"))
  
  Result <- data.frame(SAMPLE_ID=metadata$SAMPLE_ID[i],Raw_cells,Raw_RNA,Detect_based_QC_cells,Detect_based_QC_RNA,Percent_mito_Q,Percent_ribo_Q,Percent_hb_Q,Percent_plat_Q,Mito_Ribo_QC_cells,Mito_Ribo_QC_RNA,pK_choose,Multiplet_rate,nExp,Doublet_cell_count,Singlet_cell_count)
  write.csv(Result,paste0("./output/table/qc_profile_",i,".csv"),row.names = F )
}
stopCluster(cl)
