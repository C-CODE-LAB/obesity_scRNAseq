### Cluster exploration #######
rm(list = ls()); gc();library(Seurat); library(dplyr); library(ggplot2); library(tidyr)
#set directory
outdir = "./data/BK_Itg/"
outdir.fig = "./data/BK_Itg/figure/"
outdir.tab = "./data/BK_Itg/table/"
dir.create(outdir)
dir.create(outdir.fig)
dir.create(outdir.tab)

#################### For Parallel analysis ################################
library(foreach); library(doParallel)
# threads setting
# n.cores <- parallel::detectCores() - 8
# Initializing clusters
# slave.cluster <- parallel::makeCluster(20)
# doParallel::registerDoParallel(slave.cluster)
# library(future)
# plan("multiprocess", workers = 1)
options(future.globals.maxSize = Inf)

#0. read integrated final data
BK_Itg.suj <- readRDS("./data/BK_Itg/BK_dataset.itg.HARMONY")
# BK_Itg.suj <- readRDS("./data/BK_Itg/BK_dataset.itg.CCAI")


# Marker gene mapping for exploration
DefaultAssay(BK_Itg.suj) <- "RNA"
marker.gene.major <- c("TRAC","CD3G","CD3E","CD3D","KLRK1","KLRD1","NKG7","GNLY","IGHA2","IGHG3","IGHM","CD79A","FCGR3A","CD68","MARCO","LYZ","CD4","CD8A","CD8B")

# Optimizing UMAP dimension

for(i in 5:30){
  BK_Itg.suj <- RunUMAP(BK_Itg.suj, reduction = "integrated.cca", dims = 1:i, reduction.name = "umap.cca")
  DefaultAssay(BK_Itg.suj) <- "RNA"
  jpeg(paste0(outdir.fig,"UMAP_DIM_",print(i),"Marker_gene_expression.jpeg"), width = 6000, height =6000,res=300)
  print(FeaturePlot(BK_Itg.suj, features=marker.gene.major, pt.size=1, ncol = 4,reduction ="umap.cca"))
  dev.off()
  }

for(i in 5:30){
  BK_Itg.suj <- RunUMAP(BK_Itg.suj, reduction = "harmony", dims = 1:i, reduction.name = "umap.harmony")
  DefaultAssay(BK_Itg.suj) <- "RNA"
  jpeg(paste0(outdir.fig,"UMAP_DIM_HARMONY_",print(i),"Marker_gene_expression.jpeg"), width = 6000, height =6000,res=300)
  print(FeaturePlot(BK_Itg.suj, features=marker.gene.major, pt.size=1, ncol = 4,reduction = "umap.harmony"))
  dev.off()
}


BK_Itg.suj <- RunUMAP(BK_Itg.suj, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")

jpeg(paste0(outdir.fig,"AZIMUTH_HARMONY_DIM30_L1_CLUSTER.jpeg"), width = 1500, height =1500,res=300)
DimPlot(BK_Itg.suj,group.by = "predicted.celltype.l1", reduction = "umap.harmony",  label = TRUE, label.size = 3, pt.size = 0.8)+NoLegend()
dev.off()

jpeg(paste0(outdir.fig,"AZIMUTH_HARMONY_DIM30_L2_CLUSTER.jpeg"), width = 1500, height =1500,res=300)
DimPlot(BK_Itg.suj,group.by = "predicted.celltype.l2", reduction = "umap.harmony",  label = TRUE, label.size = 3, pt.size = 0.8)+NoLegend()
dev.off()
jpeg(paste0(outdir.fig,"AZIMUTH_HARMONY_DIM30_L3_CLUSTER.jpeg"), width = 1500, height =1500,res=300)
DimPlot(BK_Itg.suj,group.by = "predicted.celltype.l3", reduction = "umap.harmony",  label = TRUE, label.size = 3, pt.size = 0.8)+NoLegend()
dev.off()

BK_Itg.suj[["RNA"]] <- JoinLayers(BK_Itg.suj[["RNA"]])

BK_Itg.suj <- FindNeighbors(BK_Itg.suj, reduction = "harmony", dims = 1:30)
BK_Itg.suj <- FindClusters(BK_Itg.suj, resolution = 1)

###Para
library(foreach)
library(doParallel)
num_cores <- 10
cl <- makeCluster(num_cores)
registerDoParallel(cl)
# BK_Itg.suj <- readRDS("./data/BK_Itg/BK_Itg.sfj")
foreach(i = 21:30, .packages=c("Seurat","dplyr","ggplot2","tidyr"),
        .inorder = FALSE) %dopar% {

  BK_Itg.suj <- Seurat::FindNeighbors(BK_Itg.suj, dims=1:i, reduction = "harmony")
  for(j in seq(0.1, 1.5, 0.1)){
    BK_Itg.suj <- Seurat::FindClusters(BK_Itg.suj, resolution = j)
    jpeg(filename = paste0(outdir.fig,"Harmony_major_clustering_dim_",print(i),"_res_",print(j),".jpeg"), width = 1500, height =1500,res=300)
    print(Seurat::DimPlot(BK_Itg.suj, reduction ='umap.harmony',  label = TRUE, label.size = 3, pt.size = 0.8)+Seurat::NoLegend())
    dev.off()
    write.table(Seurat::FindAllMarkers(BK_Itg.suj, only.pos = F, min.pct = 0.25, logfc.threshold = 0.25,assay="RNA"), paste0(outdir.tab,"major_clustering_dim_",print(i),"_res_",print(j),".csv"),quote = F, sep = ",")
  }
}

# Stop the parallel backend
stopCluster(cl)


######################
# DIM=13 / RES = 0.1


for(i in 3:20){
  DefaultAssay(BK_Itg.suj) <- "integrated"
  }

FeaturePlot(BK_Itg.suj,features = "MYOM2",split.by = "OBESITY", reduction = "umap.harmony")

# Analysis - interesting genes
marker_suj <-BK_Itg.suj
Idents(marker_suj) <- "rowname" 
marker_suj[["RNA"]] <- JoinLayers(marker_suj[["RNA"]])
Markers <- FindMarkers(marker_suj,group.by = "OBESITY",ident.1 = c("Morbid","Simple"), ident.2 = "Control", assay = "RNA",logfc.threshold = 0.25,only.pos = F)

interesting_genes <- row.names(Markers%>% filter(p_val_adj<0.05) %>% arrange(desc(avg_log2FC)))

Markers$gene <- row.names(Markers)
write.csv(Markers,"./data/BK_Itg/table/Markers_all_cell_obesity.csv")


for(i in 1:length(interesting_genes)){
  gene <- interesting_genes[i]
  jpeg(paste0(outdir.fig,i,"FEATURE_",gene,"Marker_gene_expression.jpeg"), width = 4500, height =1500,res=300)
  print(FeaturePlot(BK_Itg.suj, features=gene, pt.size=0.1, ncol = 4,reduction ="umap.harmony",split.by = "OBESITY"))
  dev.off()
  print(paste0(i,"/",length(interesting_genes)))
}



###Para
library(foreach)
library(doParallel)

# Set the number of cores/workers you want to use
num_cores <- 30  # Change this to the number of cores you want to use

# Register parallel backend with doParallel
cl <- makeCluster(num_cores)
registerDoParallel(cl)

# Your original code
foreach(i = 1:length(interesting_genes), .packages = c("Seurat")) %dopar% {
  gene <- interesting_genes[i]
  jpeg(paste0(outdir.fig, i, "FEATURE_", gene, "Marker_gene_expression.jpeg"), width = 4500, height = 1500, res = 300)
  print(FeaturePlot(BK_Itg.suj, features = gene, pt.size = 0.1, ncol = 4, reduction = "umap.harmony", split.by = "OBESITY"))
  dev.off()
  print(paste0(i, "/", length(interesting_genes)))
}

# Stop the parallel backend
stopCluster(cl)




# UMAP dimension setting
DefaultAssay(BK_Itg.suj) <- "integrated"
BK_Itg.suj <- RunUMAP(object = BK_Itg.suj, reduction = 'pca',  dims = 1:25)

S_OBEISTY_MARKER <- FindMarkers(BK_Itg.suj,group.by = "OBESITY",only.pos = F,ident.1 = "Simple", ident.2 = "Control",assay="RNA")
M_OBEISTY_MARKER <- FindMarkers(BK_Itg.suj,group.by = "OBESITY",only.pos = F,ident.1 = "Morbid", ident.2 = "Control",assay="RNA")

S_M_GENE_MARKER <- intersect(row.names(S_OBEISTY_MARKER),row.names(M_OBEISTY_MARKER))

BK_Itg.suj

for(i in S_M_GENE_MARKER){
  DefaultAssay(BK_Itg.suj) <- "RNA"
    jpeg(paste0(outdir.fig,"UMAP_DIM_",print(i),"Marker_gene_expression.jpeg"), width = 3000, height =1000,res=300)
  print(FeaturePlot(BK_Itg.suj, features=i, pt.size=0.1, ncol = 3,split.by = "OBESITY"))
  dev.off()
}


# Exploration 
slave.cluster <- parallel::makeCluster(20)
doParallel::registerDoParallel(slave.cluster)
foreach::foreach(i = 3:20,
                 .packages = c("Seurat","dplyr","ggplot2","tidyr"),
                 .inorder = FALSE) %dopar% {
                   DefaultAssay(BK_Itg.suj) <- "integrated"
                   BK_Itg.suj <- FindNeighbors(BK_Itg.suj, dims=1:i)
                   for(j in seq(0.1, 1.5, 0.1)){
                     BK_Itg.suj <- FindClusters(BK_Itg.suj, resolution = j)
                     jpeg(filename = paste0(outdir.fig,"major_clustering_dim_",print(i),"_res_",print(j),".jpeg"), width = 600, height =600)
                     print(DimPlot(BK_Itg.suj, reduction ='umap',  label = TRUE, label.size = 4, pt.size = 0.5))
                     dev.off()
                     # write.table(FindAllMarkers(BK_Itg.suj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,assay="RNA"), paste0(outdir.tab,"major_clustering_dim_",print(i),"_res_",print(j),".csv"),quote = F, sep = ",")
                   }
                 }

# terminating cluster
parallel::stopCluster(slave.cluster)

##############################################################################################################################

# code for non-parallel analysis

for(i in 3:20){
  DefaultAssay(BK_Itg.suj) <- "integrated"
  BK_Itg.suj <- FindNeighbors(BK_Itg.suj, dims=1:i)
  for(j in seq(0.1, 1.5, 0.1)){
  BK_Itg.suj <- FindClusters(BK_Itg.suj, resolution = j)
  jpeg(filename = paste0(outdir.fig,"major_clustering_dim_",print(i),"_res_",print(j),".jpeg"), width = 600, height =600)
  print(DimPlot(BK_Itg.suj, reduction ='umap',  label = TRUE, label.size = 4, pt.size = 0.5))
  dev.off()
  write.table(FindAllMarkers(BK_Itg.suj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,assay="RNA"), paste0(outdir.tab,"major_clustering_dim_",print(i),"_res_",print(j),".csv"),quote = F, sep = ",")
  }}
    