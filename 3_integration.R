# SET-UP Codes
library(Seurat)
library(SeuratData)
library(SeuratWrappers)
library(Azimuth)
library(ggplot2)
library(patchwork)
library(Seurat)
library(patchwork)
rm(list = ls()); gc(); library(Seurat)
library(future)
options(future.globals.maxSize = Inf)
options(Seurat.object.assay.version = "v5")
outdir = "./data/BK_Combi/"
BK_dataset.list <- readRDS('./data/BK_Combi/BK_Combi.sdj')
BK_dataset.list <- RunAzimuth(BK_dataset.list, reference = "pbmcref")
gc()
### 1. Dataset Preprocessing 
# BK_dataset.list <- NormalizeData(BK_Combi.sdj)
# BK_dataset.list <- FindVariableFeatures(BK_dataset.list)
# BK_dataset.list <- ScaleData(BK_dataset.list)
# BK_dataset.list <- RunPCA(BK_dataset.list)
# BK_dataset.list <- FindNeighbors(BK_dataset.list, dims = 1:30, reduction = "pca")
# BK_dataset.list <- FindClusters(BK_dataset.list, resolution = 2, cluster.name = "unintegrated_clusters")
# BK_dataset.list <- RunUMAP(BK_dataset.list, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")
BK_dataset.list[["RNA"]] <- split(BK_dataset.list[["RNA"]], f = BK_dataset.list$orig.ident) 
BK_dataset.list <- NormalizeData(BK_dataset.list)
BK_dataset.list <- FindVariableFeatures(BK_dataset.list)
BK_dataset.list <- ScaleData(BK_dataset.list)
BK_dataset.list <- RunPCA(BK_dataset.list)
BK_dataset.list <- FindNeighbors(BK_dataset.list, dims = 1:30, reduction = "pca")
BK_dataset.list <- FindClusters(BK_dataset.list, resolution = 2, cluster.name = "unintegrated_clusters")
BK_dataset.list <- RunUMAP(BK_dataset.list, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")

BK_dataset.itg.CCAI<- IntegrateLayers(object = BK_dataset.list, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca",verbose = FALSE)
dir.create("./data/BK_Itg/",showWarnings = F)
saveRDS(BK_dataset.list,"./data/BK_Itg/BK_dataset.list")
saveRDS(BK_dataset.itg.CCAI,"./data/BK_Itg/BK_dataset.itg.CCAI")


##################################################################################
BK_dataset.list<- readRDS("./data/BK_Itg/BK_dataset.list")

BK_dataset.itg.HARMONY <-IntegrateLayers(object = BK_dataset.list, method = HarmonyIntegration, orig.reduction = "pca",new.reduction = 'harmony', verbose = FALSE)


saveRDS(BK_dataset.itg.HARMONY,"./data/BK_Itg/BK_dataset.itg.HARMONY")




















##################################################################################
BK_dataset.list<- readRDS("./data/BK_Itg/BK_dataset.list")
Idents(BK_dataset.list) <- "rowname" 
BK_dataset.list[["RNA"]] <- JoinLayers(BK_dataset.list[["RNA"]])

BK_dataset.itg.SCVI <- IntegrateLayers(
  object = BK_dataset.list, method = scVIIntegration,
  new.reduction = "integrated.scvi",
  conda_env = "~/anaconda3/envs/scvi-env/", 
  verbose = FALSE
)

saveRDS(BK_dataset.itg.SCVI,"./data/BK_Itg/BK_dataset.itg.SCVI")

#################################################

### 3. Scaling: .sbj starting point
BK_Itg.ssj <- ScaleData(object = BK_Itg.sbj, features = rownames(BK_Itg.sbj))

### 4. Linear dimensional Reduction
BK_Itg.spj <- RunPCA(object = BK_Itg.ssj, npcs = 30, verbose = FALSE); rm(object = BK_Itg.ssj); print(BK_Itg.spj[["pca"]], dims = 1:5, nfeatures=5)
# Visualize data
VizDimLoadings(BK_Itg.spj, dims = 1:2, reduction ="pca"); DimPlot(BK_Itg.spj, reduction = 'pca'); DimHeatmap(BK_Itg.spj, dims = 1, cells = 500, balanced =TRUE); DimHeatmap(BK_Itg.spj, dims = 1:15, cells = 500, balanced =TRUE)

### 5.  NON-LINEAR DIMENSION REDUCTION
ElbowPlot(object = BK_Itg.spj)
BK_Itg.spj <- JackStraw(object = BK_Itg.spj, num.replicate = 100)
BK_Itg.spj <- ScoreJackStraw(object = BK_Itg.spj, dims = 1:20)
JackStrawPlot(object = BK_Itg.spj, dims = 1:20)

### 6. Determine the number of cluster
BK_Itg.spj <- FindNeighbors(object = BK_Itg.spj, dims = 1:10) 
BK_Itg.spj <- FindClusters(object = BK_Itg.spj, resolution = 0.2)

### 7. Determine distance between clusters using UMAP
BK_Itg.suj <- RunUMAP(object = BK_Itg.spj, reduction = 'pca',  dims = 1:10)



### 8. Visualize
# plot 1
jpeg(filename = paste0(outdir, "UMAP_Itg_origin.jpeg"), width = 4000, height=3000, res = 600)
DimPlot(BK_Itg.suj, group.by= 'orig.ident', label = T)
dev.off()

# plot 2
jpeg(filename = paste0(outdir, "PCA_Plot_Itg.jpeg"), width = 4000, height=3000, res = 600)
DimPlot(BK_Itg.suj, reduction = 'pca')
dev.off()

### 9. save
dir.create("./data/BK_Itg/")
saveRDS(BK_Itg.suj,"./data/BK_Itg/BK_Itg.suj")
 
### 10. metadata insertion
# metadata <- read.csv("./data/metadata.csv")
# BK_Itg.suj@meta.data <- merge(BK_Itg.suj@meta.data,metadata[,c("SAMPLE_ID","SMOKING_HX","SAMPLE_ORIGIN","STAGE","PROJECT_ID")],by.x="orig.ident",by.y = "PROJECT_ID",all.x = T)
# BK_Itg.suj@meta.data %>% View()
BK_Combi.sdj <- JoinLayers(BK_Combi.sdj)
obj[["RNA"]] <- split(BK_Combi.sdj[["RNA"]], f = BK_Combi.sdj$Method)
obj

obj <- IntegrateLayers(
  object = BK.anchors, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = FALSE
)
