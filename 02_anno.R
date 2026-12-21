library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(tidyverse)
library(ggrepel)
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')

# 每个组织分群
# Colon
Colon <- subset(sc_harm, tissue == 'Colon')
Colon <- Colon %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Colon, label = T)
markers_colon <- FindAllMarkers(Colon, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Colon, features = c('Epcam'))
FeaturePlot(Colon, features=c('nFeature_RNA','percent.mt'))

sub18 <- subset(Colon, seurat_clusters == 18)
sub18_umap <- as.data.frame(Embeddings(sub18, reduction = 'umap'))
sort(sub18_umap$umap_1)
sub21_cell <- rownames(filter(sub18_umap, umap_1 < 5))
sub20 <- subset(Colon, seurat_clusters == 20)
sub20_umap <- as.data.frame(Embeddings(sub20, reduction = 'umap'))
sort(sub20_umap$umap_2)
sub22_cell <- rownames(filter(sub20_umap, umap_2 < 0))
new_clusters <- as.character(Colon$seurat_clusters)
logic_idx21 <- colnames(Colon) %in% sub21_cell
new_clusters[logic_idx21] <- '21'
logic_idx22 <- colnames(Colon) %in% sub22_cell
new_clusters[logic_idx22] <- '22'
Colon$seurat_clusters <- factor(new_clusters, levels = 0:22)
Idents(Colon) <- 'seurat_clusters'

cell_type <- c('Enterocyte','Enterocyte','Goblet cell','Stem cell','Enterocyte','Enterocyte','Transient-amplifying cell','Progenitor cell','Enterocyte','Enterocyte','Goblet cell',
  'T cell','Enterocyte','Enteroendocrine cell','Progenitor cell','Stem cell','Tuft cell','Enterocyte','B cell','Fibroblast','Macrophage','Plasma cell','Dendritic cell')
Colon$celltype <- as.numeric(Colon$seurat_clusters) 
Colon@meta.data <- mutate(Colon@meta.data, celltype = cell_type[celltype])
Colon$celltype <- factor(Colon$celltype, levels = unique(cell_type))
DimPlot(Colon, group.by = 'celltype', label = T)
saveRDS(Colon, 'sub_tissues/Colon.rds')
saveRDS(markers_colon, 'anno/Colon_markers.rds')


# Kidney
Kidney <- subset(sc_harm, tissue == 'Kidney')
Kidney <- Kidney %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Kidney, label = T)
markers_kidney <- FindAllMarkers(Kidney, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Kidney, features = c('Epcam','Krt18','Cdh1','Dsp'))
cell_type <- c('Proximal tubule cell','Proximal tubule cell','Proximal tubule cell','Proximal tubule cell','Proximal tubule cell','Proximal tubule cell','Proximal tubule cell','Proximal tubule cell','Proximal tubule cell','Distal tubule cell','T cell',
  'Macrophage','Distal tubule cell','Endothelial cell','Podocyte','Collecting duct principal cell','Dendritic cell','Neutrophil','Macrophage','Stroma cell','Proximal tubule cell','B cell','Plasma cell','Proliferating cell')
Kidney$celltype <- as.numeric(Kidney$seurat_clusters) 
Kidney@meta.data <- mutate(Kidney@meta.data, celltype = cell_type[celltype])
Kidney$celltype <- factor(Kidney$celltype, levels = unique(cell_type))
DimPlot(Kidney, group.by = 'celltype', label = T)
saveRDS(Kidney, 'sub_tissues/Kidney.rds')
saveRDS(markers_kidney, 'anno/Kidney_markers.rds')

# Lung
Lung <- subset(sc_harm, tissue == 'Lung')
Lung <- Lung %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Lung, label = T)
markers_lung <- FindAllMarkers(Lung, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Lung, features = c('Epcam'))
FeaturePlot(Lung, features = c('Cd4', 'Cd8a'))

cell_type <- c('B cell','Alveolar macrophage','Neutrophil','Endothlial cell','T cell','T cell','Monocyte','Alveolar macrophage','Fibroblast','T cell','NK cell','Alveolar cell','Dendritic cell','Macrophage','Monocyte','Alveolar macrophage','Alveolar macrophage',
  'Neutrophil','Endothlial cell','B cell','Neutrophil','Neutrophil','Proliferating cell','Neutrophil','Monocyte','Endothlial cell','Ciliated cell','Plasma cell','Endothlial cell','Lipofibroblast')
Lung$celltype <- as.numeric(Lung$seurat_clusters) 
Lung@meta.data <- mutate(Lung@meta.data, celltype = cell_type[celltype])
Lung$celltype <- factor(Lung$celltype, levels = unique(cell_type))
DimPlot(Lung, group.by = 'celltype', label = T)
saveRDS(Lung, 'sub_tissues/Lung.rds')
saveRDS(markers_lung, 'anno/Lung_markers.rds')

# Spleen
Spleen <- subset(sc_harm, tissue == 'Spleen')
Spleen <- Spleen %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Spleen, label = T)
markers_spleen <- FindAllMarkers(Spleen, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Spleen, features = c('Cd74','Cst3','Lsp1'))

sub_proliferating <- subset(Spleen, seurat_clusters==9 | seurat_clusters==8 | seurat_clusters==17 | seurat_clusters==18)
DimPlot(sub_proliferating, label = T)
sub9 <- subset(sub_proliferating, seurat_clusters == 9)
sub9_umap <- as.data.frame(Embeddings(sub9, reduction = 'umap'))
sub25_cell <- rownames(filter(sub9_umap, umap_1 < -2.4))
new_clusters <- as.character(sub_proliferating$seurat_clusters)
logic_idx <- colnames(sub_proliferating) %in% sub25_cell
new_clusters[logic_idx] <- '25'
sub_proliferating$seurat_clusters <- factor(new_clusters, levels = 0:25)
Idents(sub_proliferating) <- 'seurat_clusters' 
markers_sub <- FindAllMarkers(sub_proliferating, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(sub_proliferating, features = c("C1qbp","Rpl38","Ddx21","Cct3","Hspa5"))

sub9 <- subset(Spleen, seurat_clusters == 9)
sub9_umap <- as.data.frame(Embeddings(sub9, reduction = 'umap'))
sub25_cell <- rownames(filter(sub9_umap, umap_1 < -2.4))
new_clusters <- as.character(Spleen$seurat_clusters)
logic_idx <- colnames(Spleen) %in% sub25_cell
new_clusters[logic_idx] <- '25'
Spleen$seurat_clusters <- factor(new_clusters, levels = 0:25)
Idents(Spleen) <- 'seurat_clusters'

cell_type <- c('B cell','T cell','B cell','Neutrophil','T cell','Neutrophil','Dendritic cell','Plasma cell','Proliferating neutrophil precursor','Proliferating B cell','Monocyte',
  'B cell','B cell','Macrophage','NK cell','T cell','B cell','Myeloblast','Proliferating monocyte precursor','Neutrophil','Neutrophil','Erythroid cell','Dendritic cell','Endothelial cell',
  'Neutrophil','Proliferating erythroid progenitor')
Spleen$celltype <- as.numeric(Spleen$seurat_clusters) 
Spleen@meta.data <- mutate(Spleen@meta.data, celltype = cell_type[celltype])
Spleen$celltype <- factor(Spleen$celltype, levels = unique(cell_type))
DimPlot(Spleen, group.by = 'celltype', label = T)
saveRDS(Spleen, 'sub_tissues/Spleen.rds')
saveRDS(markers_spleen, 'anno/Spleen_markers.rds')

# Stomach
Stomach <- subset(sc_harm, tissue == 'Stomach')
Stomach <- Stomach %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Stomach, label = T)
markers_stomach <- FindAllMarkers(Stomach, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Stomach, features = c('Epcam'))
marker14 <- FindMarkers(Stomach, ident.1 = 14, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)

cell_type <- c('Parietal cell','Parietal cell','Neck cell','Foveolar cell','Foveolar cell','Chief cell','Foveolar cell','Chief cell','Fibroblast','Proliferating isthmus cell','Endocrine cell','Endocrine cell','Chief cell',
  'Neck cell','Unknown','Neck cell','Macrophage','ILC','Parietal cell','Mast cell','Endothelial cell','Neck cell','Parietal cell','Plasma cell','B cell','Neutrophil')
Stomach$celltype <- as.numeric(Stomach$seurat_clusters) 
Stomach@meta.data <- mutate(Stomach@meta.data, celltype = cell_type[celltype])
Stomach$celltype <- factor(Stomach$celltype, levels = unique(cell_type))
DimPlot(Stomach, group.by = 'celltype', label = T)
saveRDS(Stomach, 'sub_tissues/Stomach.rds')
saveRDS(markers_stomach, 'anno/Stomach_markers.rds')

# Testis
Testis <- subset(sc_harm, tissue == 'Testis')
Testis <- Testis %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Testis, label = T)
markers_testis <- FindAllMarkers(Testis, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
marker13 <- FindMarkers(Testis, ident.1 = 13, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
marker24 <- FindMarkers(Testis, ident.1 = 24, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
marker21 <- FindMarkers(Testis, ident.1 = 21, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
VlnPlot(Testis, features = c('Amh','Cyp11a1','Acta2','Igf1'))
cell_type <- c('Spermatocyte','Spermatocyte','Elongating spermatid','Round spermatid','Round spermatid','Round spermatid','Round spermatid','Spermatocyte','Round spermatid','Round spermatid','Round spermatid','Round spermatid', 
  'Spermatogonia','Spermatocyte','Round spermatid','Round spermatid','Spermatocyte','Sertoli cell','Spermatocyte','Elongating spermatid','Spermatocyte','Unknown','Spermatocyte','Stroma cell','Round spermatid','Macrophage','T cell')
Testis$celltype <- as.numeric(Testis$seurat_clusters) 
Testis@meta.data <- mutate(Testis@meta.data, celltype = cell_type[celltype])
Testis$celltype <- factor(Testis$celltype, levels = unique(cell_type))
DimPlot(Testis, group.by = 'celltype', label = T)
saveRDS(Testis, 'sub_tissues/Testis.rds')
saveRDS(markers_testis, 'anno/Testis_markers.rds')

# Thymus
Thymus <- subset(sc_harm, tissue == 'Thymus')
Thymus <- Thymus %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Thymus, label = T)
markers_thymus <- FindAllMarkers(Thymus, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Thymus, features = c('Myb','Bcl11b','Rag1','Rag2'))
FeaturePlot(Thymus, features = c('Trdc', 'Trgc','Trac','Trbc'))
cell_type <- c('Thymocyte','T cell','Thymocyte','Thymocyte','T cell','T cell','T cell','Proliferating thymocyte','Thymocyte','Proliferating T cell','NKT cell',
  'Proliferating thymocyte','Proliferating thymocyte','Thymocyte','Dendritic cell','B cell','Proliferating T cell','Macrophage','Plasma cell','T cell',
  'Proliferating thymocyte','Fibroblast')
Thymus$celltype <- as.numeric(Thymus$seurat_clusters) 
Thymus@meta.data <- mutate(Thymus@meta.data, celltype = cell_type[celltype])
Thymus$celltype <- factor(Thymus$celltype, levels = unique(cell_type))
DimPlot(Thymus, group.by = 'celltype', label = T)
saveRDS(Thymus, 'sub_tissues/Thymus.rds')
saveRDS(markers_thymus, 'anno/Thymus_markers.rds')


# Fat
Fat <- subset(sn_harm, tissue == 'Fat')
Fat <- Fat %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Fat, label = T)
markers_fat <- FindAllMarkers(Fat, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Fat, features = c('Pla2g2a','Prg4','Negr1','Znf385b'))
FeaturePlot(Fat, features = c('Agt', 'Gja1', "Gfap", "Slc1a3", "Atp1a2"))
cell_type <- c('B cell','B cell','T cell','T cell','Plasma cell','T cell','T cell','B cell','Proliferating B cell','Fibroblast','Macrophage','Adipocyte','B cell','Dendritic cell','Dendritic cell','Plasma cell',
  'Endothelial cell','T cell','Neuron-associated cell','Plasma cell','Adipocyte','Plasma cell')
Fat$celltype <- as.numeric(Fat$seurat_clusters) 
Fat@meta.data <- mutate(Fat@meta.data, celltype = cell_type[celltype])
Fat$celltype <- factor(Fat$celltype, levels = unique(cell_type))
DimPlot(Fat, group.by = 'celltype', label = T)
saveRDS(Fat, 'sub_tissues/Fat.rds')
saveRDS(markers_fat, 'anno/Fat_markers.rds')

# Heart
Heart <- subset(sn_harm, tissue == 'Heart')
Heart <- Heart %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Heart, label = T)
markers_heart <- FindAllMarkers(Heart, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Heart, features = c('C1qa'))
cell_type <- c('Macrophage','Endothelial cell','Fibroblast','Endothelial cell','Fibroblast','Fibroblast','Endocardial cell','Pericyte','Cardiomyocyte','Fibroblast','Cardiomyocyte','Cardiomyocyte','Endothelial cell',
  'Macrophage','Fibroblast','Epicardial cell','Macrophage','Fibroblast','T cell','Cardiomyocyte','B cell','Pericyte','Proliferating cell','Pericyte','Cardiomyocyte')
Heart$celltype <- as.numeric(Heart$seurat_clusters) 
Heart@meta.data <- mutate(Heart@meta.data, celltype = cell_type[celltype])
Heart$celltype <- factor(Heart$celltype, levels = unique(cell_type))
DimPlot(Heart, group.by = 'celltype', label = T)
saveRDS(Heart, 'sub_tissues/Heart.rds')
saveRDS(markers_heart, 'anno/Heart_markers.rds')

# Hippocampus
Hippocampus <- subset(sn_harm, tissue == 'Hippocampus')
Hippocampus <- Hippocampus %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Hippocampus, label = T)
markers_hippo <- FindAllMarkers(Hippocampus, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Hippocampus, features = c('Rbfox3', 'Syt1'))

sub17 <- subset(Hippocampus, seurat_clusters == 17)
sub17_umap <- as.data.frame(Embeddings(sub17, reduction = 'umap'))
sub24_cell <- rownames(filter(sub17_umap, umap_1 < -8))
new_clusters <- as.character(Hippocampus$seurat_clusters)
logic_idx <- colnames(Hippocampus) %in% sub24_cell
new_clusters[logic_idx] <- '24'
Hippocampus$seurat_clusters <- factor(new_clusters, levels = 0:24)
Idents(Hippocampus) <- 'seurat_clusters'

cell_type <- c('Excitatory/inhibitory neuron','Oligodendrocyte','CA neuron','DG neuron','DG neuron','Excitatory/inhibitory neuron','Interneuron','CA neuron','Astrocyte',
  'CA neuron','CA neuron','Interneuron','Microglia','OPC','CA neuron','CA neuron','Oligodendrocyte','Stroma cell','Interneuron','Microglia','DG neuron','Interneuron',
  'DG neuron','Astrocyte','Endothelial cell')
Hippocampus$celltype <- as.numeric(Hippocampus$seurat_clusters) 
Hippocampus@meta.data <- mutate(Hippocampus@meta.data, celltype = cell_type[celltype])
Hippocampus$celltype <- factor(Hippocampus$celltype, levels = unique(cell_type))
DimPlot(Hippocampus, group.by = 'celltype', label = T)
saveRDS(Hippocampus, 'sub_tissues/Hippocampus.rds')
saveRDS(markers_hippo, 'anno/Hippo_markers.rds')

# Liver
Liver <- subset(sn_harm, tissue == 'Liver')
Liver <- Liver %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Liver, label = T)
markers_liver <- FindAllMarkers(Liver, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Liver, features = c('Epcam'))
FeaturePlot(Liver, features = c('Dcn','Clec4f','Col14a1'))
cell_type <- c('Endothelial cell','Hepatic stellate cell','Hepatocyte','Kupffer cell','Hepatocyte','Hepatocyte','Kupffer cell','Hepatic stellate cell','Hepatocyte','T cell','Hepatocyte',
  'Hepatocyte','Monocyte-derived macrophage','B cell','Hepatocyte','Kupffer cell','Hepatic stellate cell','Kupffer cell','Endothelial cell','Hepatocyte','Stroma cell','Hepatic stellate cell',
  'Hepatic stellate cell','Hepatocyte','Endothelial cell','Hepatic stellate cell','Kupffer cell','Plasma cell')
Liver$celltype <- as.numeric(Liver$seurat_clusters) 
Liver@meta.data <- mutate(Liver@meta.data, celltype = cell_type[celltype])
Liver$celltype <- factor(Liver$celltype, levels = unique(cell_type))
DimPlot(Liver, group.by = 'celltype', label = T)
saveRDS(Liver, 'sub_tissues/Liver.rds')
saveRDS(markers_liver, 'anno/Liver_markers.rds')

# Muscle
Muscle <- subset(sn_harm, tissue == 'Muscle')
Muscle <- Muscle %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Muscle, label = T)
markers_muscle <- FindAllMarkers(Muscle, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Muscle, features = c('Acta2'))
cell_type <- c('Myofiber','Myofiber','Myofiber','Myofiber','Myofiber','Fibro-adipogenic progenitor/Fibroblast','Myofiber','Fibro-adipogenic progenitor/Fibroblast',
  'Endothelial cell','Myofiber','Fibro-adipogenic progenitor/Fibroblast','Macrophage','Smooth muscle cell','Myofiber','Fibro-adipogenic progenitor/Fibroblast','Endothelial cell','Adipocyte')
Muscle$celltype <- as.numeric(Muscle$seurat_clusters) 
Muscle@meta.data <- mutate(Muscle@meta.data, celltype = cell_type[celltype])
Muscle$celltype <- factor(Muscle$celltype, levels = unique(cell_type))
DimPlot(Muscle, group.by = 'celltype', label = T)
saveRDS(Muscle, 'sub_tissues/Muscle.rds')
saveRDS(markers_muscle, 'anno/Muscle_markers.rds')

# Skin
Skin <- subset(sn_harm, tissue == 'Skin')
Skin <- Skin %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 1)
DimPlot(Skin, label = T)
markers_skin <- FindAllMarkers(Skin, logfc.threshold = 1, min.pct = 0.5, only.pos = TRUE)
VlnPlot(Skin, features = c('Mpz','Mbp'))
cell_type <- c('Skin')
Skin$celltype <- as.numeric(Skin$seurat_clusters) 
Skin@meta.data <- mutate(Skin@meta.data, celltype = cell_type[celltype])
Skin$celltype <- factor(Skin$celltype, levels = unique(cell_type))
DimPlot(Kidney, group.by = 'celltype', label = T)
saveRDS(Skin, 'sub_tissues/Skin.rds')
saveRDS(markers_skin, 'anno/Skin_markers.rds')


## 合并所有注释
sc_tissues <- c('Colon', 'Kidney', 'Lung', 'Spleen', 'Stomach', 'Testis', 'Thymus')
scRNAlist <- list()
for (t in sc_tissues) {scRNAlist[[t]] <- readRDS(paste0('sub_tissues/', t, '.rds'))}
sc_merge <- Reduce(merge, scRNAlist)
sc_merge@meta.data <- mutate(sc_merge@meta.data, celltype = paste0(tissue, '_', celltype)) 
sc_harm <- readRDS('sc_harm.rds')
sc_harm@meta.data$celltype <- sc_merge@meta.data$celltype
ct <- unique(sc_harm$celltype)
sc_harm@meta.data <- sc_harm@meta.data %>% mutate(index = match(celltype, ct)) %>% mutate(celltype = paste0(index, ' ', celltype))
sc_harm$celltype <- factor(sc_harm$celltype, levels = unique(sc_harm$celltype))
sc_harm$index <- factor(sc_harm$index, levels = unique(sc_harm$index))

sc_harm@meta.data$celltype <- as.character(sc_harm@meta.data$celltype)
sc_harm@meta.data <- sc_harm@meta.data %>% mutate(cluster = sapply(strsplit(celltype, '_'), function(x) x[2])) %>%
  mutate(cluster = case_when(cluster == 'Stroma cell' ~ 'Stromal cell', cluster == 'Endothlial cell' ~ 'Endothelial cell', TRUE ~ cluster)) %>% 
  mutate(celltype = paste0(index, ' ', tissue, '_', cluster))
sc_harm$celltype <- factor(sc_harm$celltype, levels = unique(sc_harm$celltype))
sc_harm$cluster <- factor(sc_harm$cluster, levels = unique(sc_harm$cluster))
saveRDS(sc_harm, 'sc_harm.rds')

library(Polychrome)
set.seed(20250930)
base_colors <- createPalette(36, c("#FF0000", "#00FF00", "#0000FF"))
set.seed(20250930)
sc_ctcol <- sample(colorRampPalette(base_colors)(90))
ct_sc <- unique(sc_harm$celltype)
names(sc_ctcol) <- ct_sc
sc_ctcol <- as.list(sc_ctcol)

umap_celltype <- function(seu_obj) {
  umapdf <- as.data.frame(Embeddings(seu_obj, reduction = 'umap'))
  umapdf$celltype <- seu_obj$celltype
  umapdf$index <- seu_obj$index
  set.seed(42)
  umapdf <- umapdf[sample(nrow(umapdf)), ]
  ggplot(umapdf, aes(x = umap_1, y = umap_2, color = celltype)) +
    geom_point(size = 0.05, alpha = 0.5) + scale_color_manual(values = sc_ctcol) +
    geom_text_repel(data = umapdf %>% group_by(index) %>% summarize(umap_1 = median(umap_1), umap_2 = median(umap_2)), aes(label = index), color = 'black', box.padding = 0.1, point.padding = 0.1, max.overlaps = Inf, min.segment.length = Inf, size = 3) +
    theme_classic() + theme(legend.position = 'bottom', legend.key.height = unit(0.3, "cm")) +
    guides(color = guide_legend(
      ncol = 5,
      override.aes = list(size = 3, alpha = 1, shape = 16)
    ))
}
pdf('anno/fig/scumap_small.pdf', width = 8, height = 8)
umap_celltype(sc_harm) + theme(legend.position = 'None')
dev.off()
pdf('anno/fig/scumap_big.pdf', width = 15, height = 15)
umap_celltype(sc_harm)
dev.off()

umap_group <- function(seu_obj) {
  umapdf <- as.data.frame(Embeddings(seu_obj, reduction = 'umap'))
  umapdf$group <- seu_obj$group
  umapdf$index <- seu_obj$index
  set.seed(42)
  umapdf <- umapdf[sample(nrow(umapdf)), ]
  ggplot(umapdf, aes(x = umap_1, y = umap_2, color = group)) +
    geom_point(size = 0.05, alpha = 0.5) +
    labs(color = 'Group') + 
    geom_text_repel(data = umapdf %>% group_by(index) %>% summarize(umap_1 = median(umap_1), umap_2 = median(umap_2)), aes(label = index), color = 'black', box.padding = 0.1, point.padding = 0.1, max.overlaps = Inf, min.segment.length = Inf, size = 3) +
    theme_classic() + theme(legend.position = 'bottom') + guides(color = guide_legend(override.aes = list(size = 3, alpha = 1, shape = 16)))
}
pdf('anno/fig/sc_groupumap.pdf', width = 8, height = 8)
umap_group(sc_harm)
dev.off()

sc_tscol <- c("#F7C78C","#F59CD9","#71AAA7","#2953B2","#E60F86","#D2B9A7","#BD25FB")
names(sc_tscol) <- unique(sc_harm$tissue)
sc_tscol <- as.list(sc_tscol)

umap_tissue <- function(seu_obj) {
  umapdf <- as.data.frame(Embeddings(seu_obj, reduction = 'umap'))
  umapdf$tissue <- seu_obj$tissue
  umapdf$index <- seu_obj$index
  set.seed(42)
  umapdf <- umapdf[sample(nrow(umapdf)), ]
  ggplot(umapdf, aes(x = umap_1, y = umap_2, color = tissue)) +
    geom_point(size = 0.05, alpha = 0.5) + scale_color_manual(values = sc_tscol) +
    labs(color = 'Tissue') +
    geom_text_repel(data = umapdf %>% group_by(index) %>% summarize(umap_1 = median(umap_1), umap_2 = median(umap_2)), aes(label = index), color = 'black', box.padding = 0.1, point.padding = 0.1, max.overlaps = Inf, min.segment.length = Inf, size = 3) +
    theme_classic() + theme(legend.position = 'bottom') +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1, shape = 16)))
}
pdf('anno/fig/sc_tissueumap.pdf', width = 8, height = 8)
umap_tissue(sc_harm)
dev.off()


## 合并所有注释
sn_tissues <- c('Fat', 'Heart', 'Hippocampus', 'Liver', 'Muscle', 'Skin')
snRNAlist <- list()
for (t in sn_tissues) {snRNAlist[[t]] <- readRDS(paste0('sub_tissues/', t, '.rds'))}
sn_merge <- Reduce(merge, snRNAlist)
sn_merge@meta.data <- mutate(sn_merge@meta.data, celltype = paste0(tissue, '_', celltype)) 
sn_harm <- readRDS('sn_harm.rds')
sn_harm@meta.data$celltype <- sn_merge@meta.data$celltype
ct <- unique(sn_harm$celltype)
sn_harm@meta.data <- sn_harm@meta.data %>% mutate(index = match(celltype, ct)) %>% mutate(celltype = paste0(index, ' ', celltype))
sn_harm$celltype <- factor(sn_harm$celltype, levels = unique(sn_harm$celltype))
sn_harm$index <- factor(sn_harm$index, levels = unique(sn_harm$index))

sn_harm@meta.data$celltype <- as.character(sn_harm@meta.data$celltype)
sn_harm@meta.data <- sn_harm@meta.data %>% mutate(cluster = sapply(strsplit(celltype, '_'), function(x) x[2])) %>%
  mutate(cluster = case_when(cluster == 'Stroma cell' ~ 'Stromal cell', cluster == 'Fibro-adipogenic progenitor/Fibroblast' ~ 'FAP/Fibroblast', 
    (cluster=='Fibroblast' & tissue=='Fat') ~ 'FAP', TRUE ~ cluster)) %>% 
  mutate(celltype = paste0(index, ' ', tissue, '_', cluster))
sn_harm$celltype <- factor(sn_harm$celltype, levels = unique(sn_harm$celltype))
sn_harm$cluster <- factor(sn_harm$cluster, levels = unique(sn_harm$cluster))
saveRDS(sn_harm, 'sn_harm.rds')

library(Polychrome)
set.seed(20251010)
base_colors <- createPalette(36, c("#FF0000", "#00FF00", "#0000FF"))
set.seed(20251010)
sn_ctcol <- sample(colorRampPalette(base_colors)(45))
ct_sn <- unique(sn_harm$celltype)
names(sn_ctcol) <- ct_sn
sn_ctcol <- as.list(sn_ctcol)

umap_celltype <- function(seu_obj) {
  umapdf <- as.data.frame(Embeddings(seu_obj, reduction = 'umap'))
  umapdf$celltype <- seu_obj$celltype
  umapdf$index <- seu_obj$index
  set.seed(42)
  umapdf <- umapdf[sample(nrow(umapdf)), ]
  ggplot(umapdf, aes(x = umap_1, y = umap_2, color = celltype)) +
    geom_point(size = 0.05, alpha = 0.5) + scale_color_manual(values = sn_ctcol) +
    geom_text_repel(data = umapdf %>% group_by(index) %>% summarize(umap_1 = median(umap_1), umap_2 = median(umap_2)), aes(label = index), color = 'black', box.padding = 0.1, point.padding = 0.1, max.overlaps = Inf, min.segment.length = Inf, size = 3) +
    theme_classic() + theme(legend.position = 'bottom', legend.key.height = unit(0.3, "cm")) +
    guides(color = guide_legend(
      ncol = 5,
      override.aes = list(size = 3, alpha = 1, shape = 16)
    ))
}
pdf('anno/fig/snumap_small.pdf', width = 8, height = 8)
umap_celltype(sn_harm) + theme(legend.position = 'None')
dev.off()
pdf('anno/fig/snumap_big.pdf', width = 15, height = 15)
umap_celltype(sn_harm)
dev.off()

pdf('anno/fig/sn_groupumap.pdf', width = 8, height = 8)
umap_group(sn_harm)
dev.off()

sn_tscol <- c("#F7C78C","#F59CD9","#71AAA7","#2953B2","#E60F86","#D2B9A7")
names(sn_tscol) <- unique(sn_harm$tissue)
sn_tscol <- as.list(sn_tscol)

umap_tissue <- function(seu_obj) {
  umapdf <- as.data.frame(Embeddings(seu_obj, reduction = 'umap'))
  umapdf$tissue <- seu_obj$tissue
  umapdf$index <- seu_obj$index
  set.seed(42)
  umapdf <- umapdf[sample(nrow(umapdf)), ]
  ggplot(umapdf, aes(x = umap_1, y = umap_2, color = tissue)) +
    geom_point(size = 0.05, alpha = 0.5) + scale_color_manual(values = sn_tscol) +
    labs(color = 'Tissue') +
    geom_text_repel(data = umapdf %>% group_by(index) %>% summarize(umap_1 = median(umap_1), umap_2 = median(umap_2)), aes(label = index), color = 'black', box.padding = 0.1, point.padding = 0.1, max.overlaps = Inf, min.segment.length = Inf, size = 3) +
    theme_classic() + theme(legend.position = 'bottom') +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1, shape = 16)))
}
pdf('anno/fig/sn_tissueumap.pdf', width = 8, height = 8)
umap_tissue(sn_harm)
dev.off()


## 细分
# T细胞
subT <- subset(sc_harm, cluster %in% c('T cell'))
subT <- subT %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 0.5)
DimPlot(subT, label = T, group.by = 'celltype') + DimPlot(subT, label = T)
markersT <- FindAllMarkers(subT, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
saveRDS(markersT, 'anno/T_markers.rds')
saveRDS(subT, 'anno/subT.rds')
FeaturePlot(subT, c('Cd4', 'Cd8a'))
VlnPlot(subT, c('Trdc','Ctla4','Foxp3'))