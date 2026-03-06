### ANALYSIS #######

rm(list = ls()); gc();library(Seurat); library(dplyr); library(ggplot2); library(tidyr)

source("./base_script/0_gene_to_mark.R")
# source("./base_script/0_base_library_setting.R")
source("./base_script/0_palettes.R")

#set directory
outdir = "./data/BK_Itg/"
outdir.fig = "./data/BK_Itg/figure/"
outdir.tab = "./data/BK_Itg/table/"
dir.create(outdir.fig)
dir.create(outdir.tab)

########### change the current plan to access parallelization
# Don't load FOREACH library!!######
library(future)
plan(multisession, workers = 10)
options(future.globals.maxSize = Inf)


#0. read integrated final data (UMAP (dim 1:10))
BK_Itg.suj <- readRDS("./data/BK_Itg/BK_dataset.itg.HARMONY")


#1. UMAP dimension setting (dim 1:30)
#2. CLUSTERING (FindNeighbors/dim=1:13; FindClusters/resolution = 0.1)
BK_Itg.suj <- RunUMAP(BK_Itg.suj, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
BK_Itg.suj[["RNA"]] <- JoinLayers(BK_Itg.suj[["RNA"]])
BK_Itg.suj <- FindNeighbors(BK_Itg.suj, reduction = "harmony", dims = 1:26)
BK_Itg.sfj <- FindClusters(BK_Itg.suj, resolution = 0.7)

p1 <- DimPlot(BK_Itg.sfj, reduction = "umap.harmony", split.by = "orig.ident", pt.size=0.5,raster = F)
p2 <- DimPlot(BK_Itg.sfj, reduction = "umap.harmony", split.by = "OBESITY", pt.size=0.5)

jpeg(paste0(outdir.fig,"PCA_orig_ident.jpeg"), width = 3000, height =2400,res=300)
print(p1)
dev.off()

jpeg(paste0(outdir.fig,"PCA_data_smoking_split.jpeg"), width = 6000, height =2000,res=300)
print(p2)
dev.off()

# #3. INitial cluster similarity confirmation
# Idents(BK_Itg.sfj) <- BK_Itg.sfj$integrated_snn_res.0.1
BK_Itg.sfj.nonannotated.marker <- FindAllMarkers(BK_Itg.sfj,only.pos = F,assay = "RNA")
write.csv(BK_Itg.sfj.nonannotated.marker, paste0(outdir.tab,"non_annotated_major_clustering_dim_26_res_0.4.csv"),row.names = F)






# saveRDS(BK_Itg.sfj, paste0(outdir,"BK_Itg.sfj"))
BK_Itg.sfj <- readRDS(paste0(outdir,"BK_Itg.sfj"))
DefaultAssay(BK_Itg.sfj) <- 'integrated'















# load function #1) JACCARD INDEX function
# JACCARD INDEX
# BK_Itg.sfj.nonannotated.marker <- read.csv(paste0(outdir.tab,"non_annotated_major_clustering_dim_8_res_0.1.csv") ,sep = ",")
# JACMATRIX <- JacMatrix(BK_Itg.sfj.nonannotated.marker)

# library(pheatmap)
# jpeg(filename = paste0(outdir.fig,"Jaccard_MAJOR_CLUSTER_NUMBER.jpeg"), width = 600, height =600, res = 200)
# print(pheatmap(JACMATRIX,cluster_rows = F,cluster_cols = F, main = 'Jaccard index'))
# dev.off() 

# For visualization
# Switching level by annotation (perform after annotation step)
# Order of major cells =c('T/NK cells', 'B lymphocytes', 'Fibroblasts', 'Endothelial cells','Myeloid cells','Mast cells','Epithelial cells')
# 
# JACMATRIX_VIS <- JACMATRIX[c("0","3","10","12","7","11","4","5","13","8","9","1","2","6"),c("0","3","10","12","7","11","4","5","13","8","9","1","2","6")]

# jpeg(filename = paste0(outdir.fig,"Jaccard_MAJOR_CLUSTER_CLUSTERING.jpeg"), width = 600, height =600, res = 200)
# print(pheatmap(JACMATRIX_VIS,cluster_rows = F,cluster_cols = F,  main = 'Jaccard index'))
# dev.off()

# Check Trascript and RNA by sample
library(gghalves)
temp_labels <- BK_Itg.sfj@meta.data %>%
  group_by(orig.ident) %>%
  tally()
p1 <- ggplot() +
  geom_half_violin(
                     data = BK_Itg.sfj@meta.data, aes(orig.ident, nCount_RNA, fill = orig.ident),
                   side = 'l', show.legend = FALSE, trim = FALSE
  ) +
  geom_half_boxplot(
    data = BK_Itg.sfj@meta.data, aes(orig.ident, nCount_RNA, fill = orig.ident),
    side = 'r', outlier.color = NA, width = 0.4, show.legend = FALSE
  ) +
  geom_text(
    data = temp_labels,
    aes(x = orig.ident, y = -Inf, label = paste0('n = ', format(n, big.mark = ',', trim = TRUE)), vjust = -1),
    color = 'black', size = 2.8
  ) +
  scale_color_manual(values = custom_colors$discrete) +
  scale_fill_manual(values = custom_colors$discrete) +
  scale_y_continuous(name = 'Number of transcripts', labels = scales::comma, expand = c(0.08, 0)) +
  theme_bw() +
  theme(
    panel.grid.major.x = element_blank(),
    axis.title.x = element_blank()
  )
p2 <- ggplot() +
  geom_half_violin(
    data = BK_Itg.sfj@meta.data, aes(orig.ident, nFeature_RNA, fill = orig.ident),
    side = 'l', show.legend = FALSE, trim = FALSE
  ) +
  geom_half_boxplot(
    data = BK_Itg.sfj@meta.data, aes(orig.ident, nFeature_RNA, fill = orig.ident),
    side = 'r', outlier.color = NA, width = 0.4, show.legend = FALSE
  ) +
  geom_text(
    data = temp_labels,
    aes(x = orig.ident, y = -Inf, label = paste0('n = ', format(n, big.mark = ',', trim = TRUE)), vjust = -1),
    color = 'black', size = 2.8
  ) +
  scale_color_manual(values = custom_colors$discrete) +
  scale_fill_manual(values = custom_colors$discrete) +
  scale_y_continuous(name = 'Number of expressed genes', labels = scales::comma, expand = c(0.08, 0)) +
  theme_bw() +
  theme(
    panel.grid.major.x = element_blank(),
    axis.title.x = element_blank()
  )

library(patchwork)
ggsave(
  paste0(outdir.fig,"Transcripts_by_samples.jpeg"),
  p1 + p2 + plot_layout(ncol = 1),
  height = 5, width = 10
)


# UMAP for non-annotated clusters
Idents(BK_Itg.sfj) <- BK_Itg.sfj@meta.data$integrated_snn_res.0.1 #initializing as clustering number
p3_1 <- DimPlot(BK_Itg.sfj, reduction = "umap", pt.size=0.2,label = T,label.size = 6,cols = custom_colors$discrete)+NoLegend()
jpeg(paste0(outdir.fig,"PCA_data_cluster_non_annotation.jpeg"), width = 3000, height =3000,res=400)
print(p3_1)
dev.off()

# Marker gene expression by feature plot 
DefaultAssay(BK_Itg.sfj) <- "RNA"
p4 <- FeaturePlot(BK_Itg.sfj, features=gene_marking$marker_gene_major, pt.size=0.1, ncol = 4)
jpeg(paste0(outdir.fig,"PCA_markers_FEA_20.jpeg"), width = 3000, height =6000,res=300)
print(p4)
dev.off()

p5 <- VlnPlot(BK_Itg.sfj, features = gene_marking$marker_gene_major, pt.size=0.1, ncol = 4)
jpeg(paste0(outdir.fig,"PCA_markers_VLN_20.jpeg"), width = 1200, height =2400)
print(p5)
dev.off()
Idents(BK_Itg.sfj)

# Marker gene expression in non-annotated clusters
p6 <- DotPlot(BK_Itg.sfj, features = rev(gene_marking$marker_gene_major_non_name), cols=c("lightgray", "hotpink4"),
             col.min = -3,col.max = 3,dot.scale = 5) + coord_flip() +  theme(axis.title=element_blank(), axis.text.x = element_text(size=10, angle=90, vjust=0.5, hjust=1.0, family = 'arial'), axis.text.y = element_text(size =10, family = 'Arial')) + labs(x = 'Marker genes',title = 'All cells')

jpeg(filename = paste0(outdir.fig,"Markers_non_annotated.jpeg"), width = 3000, height =5000, res = 600)
print(p6)
dev.off()

# Save RDS
saveRDS(BK_Itg.sfj, paste0(outdir,"BK_Itg.sfj"))
