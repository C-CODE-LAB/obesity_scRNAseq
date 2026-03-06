# SET-UP Codes
rm(list = ls()); gc(); library(Seurat); library(dplyr)
gc()

### 1. Call datasets
# Metadata and directory setting
metadata <- read.csv('./data/metadata.csv')
process.dir <- paste0('./data/',metadata$SAMPLE_ID[i],"/")
outdir <- './data/'
# dataset combination (GS data and library data)

#1. Simple obesity data (1:6) / Morbid obesity data (7:12) / Control (13:15) : metadata$NO
for(i in c(1:15)){
  assign(paste0(metadata$PROJECT_ID[i],".sdj"),readRDS(paste0('./data/',metadata$SAMPLE_ID[i],"/",metadata$PROJECT_ID[i],".sdj")))
}


### 2. Merge
BK_Combi.sdj <- merge(MOB01.sdj, c(MOB02.sdj, MOB03.sdj, MOB04.sdj,MOB05.sdj,MOB06.sdj,SOB02.sdj, SOB03.sdj, SOB04.sdj, SOB05.sdj, SOB06.sdj, SOB07.sdj,CON1.sdj, CON2.sdj, CON3.sdj))
rm(MOB01.sdj, MOB02.sdj, MOB03.sdj, MOB04.sdj,MOB05.sdj,MOB06.sdj,SOB02.sdj, SOB03.sdj, SOB04.sdj, SOB05.sdj, SOB06.sdj, SOB07.sdj,CON1.sdj, CON2.sdj, CON3.sdj)
gc()

#######################################################################################################################
### 3. Add metadata
# # gender.id
# gender <- unique(Metadata$gender.id)
# for (idx in gender){
#   a <- WhichCells(YS_Combi.sdj, idents = row.names(Metadata %>% filter(gender.id == idx))); Idents(YS_Combi.sdj, cells = a) <- idx
# }
# Idents(YS_Combi.sdj); rm(a, idx, gender)
# YS_Combi.sdj$gender.id <- Idents(YS_Combi.sdj)
# Idents(YS_Combi.sdj) <- YS_Combi.sdj$orig.ident
# 
# # patient.id
# patient <- unique(Metadata$patient.id)
# for (idx in patient){
#   a <- WhichCells(YS_Combi.sdj, idents = row.names(Metadata %>% filter(patient.id == idx))); Idents(YS_Combi.sdj, cells = a) <- idx
# }
# unique(Idents(YS_Combi.sdj)); rm(a, idx, patient)
# YS_Combi.sdj$patient.id <- Idents(YS_Combi.sdj)
# Idents(YS_Combi.sdj) <- YS_Combi.sdj$orig.ident
# 
# # tissue.id
# tissue <- unique(Metadata$tissue.id)
# for (idx in tissue){
#   a <- WhichCells(YS_Combi.sdj, idents = row.names(Metadata %>% filter(tissue.id == idx))); Idents(YS_Combi.sdj, cells = a) <- idx
# }
# unique(Idents(YS_Combi.sdj)); rm(a, idx, tissue)
# YS_Combi.sdj$tissue.id <- Idents(YS_Combi.sdj)
# Idents(YS_Combi.sdj) <- YS_Combi.sdj$orig.ident
# 
# # pathology.id
# pathology <- unique(Metadata$pathology.id)
# for (idx in pathology){
#   a <- WhichCells(YS_Combi.sdj, idents = row.names(Metadata %>% filter(pathology.id == idx))); Idents(YS_Combi.sdj, cells = a) <- idx
# }
# unique(Idents(YS_Combi.sdj)); rm(a, idx, pathology)
# YS_Combi.sdj$pathology.id <- Idents(YS_Combi.sdj)
# Idents(YS_Combi.sdj) <- YS_Combi.sdj$orig.ident
# 
# # smoking.id
# smoking <- unique(Metadata$smoking.id)
# for (idx in smoking){
#   a <- WhichCells(YS_Combi.sdj, idents = row.names(Metadata %>% filter(smoking.id == idx))); Idents(YS_Combi.sdj, cells = a) <- idx
# }
# unique(Idents(YS_Combi.sdj)); rm(a, idx, smoking)
# YS_Combi.sdj$smoking.id <- Idents(YS_Combi.sdj)
# Idents(YS_Combi.sdj) <- YS_Combi.sdj$orig.ident
# 
# # EGFR.id
# EGFR <- unique(Metadata$EGFR.id)
# for (idx in EGFR){
#   a <- WhichCells(YS_Combi.sdj, idents = row.names(Metadata %>% filter(EGFR.id == idx))); Idents(YS_Combi.sdj, cells = a) <- idx
# }
# unique(Idents(YS_Combi.sdj)); rm(a, idx, EGFR)
# YS_Combi.sdj$EGFR.id <- Idents(YS_Combi.sdj)
# Idents(YS_Combi.sdj) <- YS_Combi.sdj$orig.ident
# 
# # stage.id
# stage <- unique(Metadata$stage.id)
# for (idx in stage){
#   a <- WhichCells(YS_Combi.sdj, idents = row.names(Metadata %>% filter(stage.id == idx))); Idents(YS_Combi.sdj, cells = a) <- idx
# }
# unique(Idents(YS_Combi.sdj)); rm(a, idx, stage)
# YS_Combi.sdj$stage.id <- Idents(YS_Combi.sdj)
# Idents(YS_Combi.sdj) <- YS_Combi.sdj$orig.ident


### metadata insertion
BK_Combi.sdj@meta.data[,(8:length(colnames(BK_Combi.sdj@meta.data)))] <- NULL #removal information about doublet
metadata <- read.csv("./data/metadata.csv")
BK_Combi.sdj@meta.data$rowname <- rownames(BK_Combi.sdj@meta.data)
BK_Combi.sdj@meta.data <- merge(BK_Combi.sdj@meta.data,metadata[,c("PROJECT_ID","SAMPLE_ID","OBESITY","T2DM"
                                                                   # ,"NAFLD"
                                                                   )],by.x="orig.ident",by.y = "PROJECT_ID",all.x = T)
rownames(BK_Combi.sdj@meta.data) <- BK_Combi.sdj@meta.data$rowname 
BK_Combi.sdj@meta.data %>% View()
dir.create(paste0(outdir,"BK_Combi/"))
Idents(BK_Combi.sdj) <- "rowname" 
BK_Combi.sdj[["RNA"]] <- JoinLayers(BK_Combi.sdj[["RNA"]])
saveRDS(BK_Combi.sdj, paste0(outdir,"BK_Combi/", 'BK_Combi.sdj'))

############################################################################################################


### 4. QC check
VlnPlot(BK_Combi.sdj, features = c("nFeature_RNA", "nCount_RNA", "percent_mt"),group.by = "orig.ident", ncol = 3) 
plot1 <- FeatureScatter(BK_Combi.sdj, feature1 = "nCount_RNA", feature2 = "percent_mt")
plot2 <- FeatureScatter(BK_Combi.sdj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots=list(plot1, plot2))
# BK_Combi.sdj_QC <- subset(BK_Combi.sdj, , subset = nCount_RNA<60000 & nCount_RNA>2000 )
# VlnPlot(BK_Combi.sdj_QC, features = c("nFeature_RNA", "nCount_RNA", "percent_mt"),group.by = "orig.ident", ncol = 3) 
# plot1_QC <- FeatureScatter(BK_Combi.sdj_QC, feature1 = "nCount_RNA", feature2 = "percent_mt")
# plot2_QC <- FeatureScatter(BK_Combi.sdj_QC, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
# CombinePlots(plots=list(plot2_QC))

### 5. Normalization and scaling
## 5.1 Normalization
BK_Combi.snj = NormalizeData(object = BK_Combi.sdj, normalization.method = "LogNormalize", scale.factor = 10000); rm(BK_Combi.sdj) 

## 5.2 Variable feature selection and visualize
BK_Combi.snj <- FindVariableFeatures(BK_Combi.snj, selection.method = "vst", nfeatures = 2000)
v.genes <- VariableFeatures(BK_Combi.snj)
# Visualize
LabelPoints(plot = VariableFeaturePlot(BK_Combi.snj), points = v.genes[1:15],repel = T)

## 5.3 Scaling
BK_Combi.ssj <- ScaleData(object = BK_Combi.snj, features = rownames(BK_Combi.snj)); rm(BK_Combi.snj)

### 6. Linear Dimensional Reduction by PCA. 
BK_Combi.spj <- RunPCA(BK_Combi.ssj, features = v.genes); rm(BK_Combi.ssj)
# Print PCA components
print(BK_Combi.spj[["pca"]], dims = 1:5, nfeatures=5) 
# Visualize data
VizDimLoadings(BK_Combi.spj, dims = 1:2, reduction ="pca")
DimPlot(BK_Combi.spj, reduction = 'pca')
DimHeatmap(BK_Combi.spj, dims = 1, cells = 500, balanced =TRUE)
DimHeatmap(BK_Combi.spj, dims = 1:15, cells = 500, balanced =TRUE)

### 7. NON-LINEAR DIMENSION REDUCTION 
ElbowPlot(BK_Combi.spj)
BK_Combi.spj <- JackStraw(BK_Combi.spj, num.replicate = 100)
BK_Combi.spj <- ScoreJackStraw(BK_Combi.spj, dims = 1:20)
JackStrawPlot(BK_Combi.spj, dims = 1:20)

## 8. Clustering analysis
### 8.1 Determine the number of cluster
BK_Combi.spj <- FindNeighbors(BK_Combi.spj, dims = 1:10)
BK_Combi.spj <- FindClusters(BK_Combi.spj, resolution = 0.2)

### 8.2 Determine distance between cluster
BK_Combi.suj <- RunUMAP(BK_Combi.spj, dims = 1:10)

rm(BK_Combi.spj)
## 9. Visualize and save
dir.create(paste0(outdir,"BK_Combi/"))
# plot1
jpeg(filename = paste0(outdir,"BK_Combi/","UMAP_Combi.jpeg"), width = 4000, height=3000, res = 600)
DimPlot(BK_Combi.suj, reduction = "umap", label = T)
dev.off()

# plot2
jpeg(filename = paste0(outdir,"BK_Combi/", "UMAP_Combi_by_origin.jpeg"), width = 4000, height=3000, res = 600)
DimPlot(BK_Combi.suj, group.by= 'orig.ident', label = T)
dev.off()

# plot3
jpeg(filename = paste0(outdir,"BK_Combi/","PCA_Plot_Combi.jpeg"), width = 4000, height=3000, res = 600)
DimPlot(BK_Combi.suj, reduction = 'pca')
dev.off()

# save
saveRDS(BK_Combi.suj, paste0(outdir,"BK_Combi/", 'BK_Combi.suj'))
