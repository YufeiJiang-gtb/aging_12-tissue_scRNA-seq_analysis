library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(tidyverse)
library(ggrepel)

sc_harm <- readRDS('sc_harm.rds')
sc_harm@meta.data <- sc_harm@meta.data %>% mutate(group = ifelse(group == 'Exo', 'sEV', group))
sc_harm$group <- factor(sc_harm$group, levels = c('Young', 'Aged', 'sEV'))
saveRDS(sc_harm, 'sc_harm.rds')

# 去掉sn_harm里皮肤的
sn_harm <- readRDS('sn_harm.rds')
sn_harm@meta.data <- sn_harm@meta.data %>% mutate(group = ifelse(group == 'Exo', 'sEV', group))
sn_harm$group <- factor(sn_harm$group, levels = c('Young', 'Aged', 'sEV'))
sn_harm <- subset(sn_harm, tissue != 'Skin') 
# 去掉皮肤独有的基因
gene_expressed <- Matrix::rowSums(GetAssayData(sn_harm, layer = 'counts') > 0)
gene_tokeep <- names(gene_expressed[gene_expressed > 0])
sn_harm <- sn_harm[gene_tokeep, ]
sn_harm <- sn_harm %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
saveRDS(sn_harm, 'sn_harm.rds')


## 质控图
# 三组的颜色
library(Polychrome)
set.seed(20250930)
base_colors <- createPalette(36, c("#FF0000", "#00FF00", "#0000FF"))
set.seed(20250930)
col_choice <- sample(colorRampPalette(base_colors)(90))
###
group_col <- list('Young' = '#B4E5E1', 'Aged' = '#FD9796', 'sEV' = '#A9DF99')
###

# 每个样细胞数
sc_cellnum <- as.data.frame(table(sc_harm$tissue, sc_harm$group))
colnames(sc_cellnum) <- c('tissue', 'group', 'number')
#sc_cellnum$lognum <- log2(sc_cellnum$number)
sc_cellnum$sample <- paste0(sc_cellnum$group, '_', sc_cellnum$tissue)

sn_cellnum <- as.data.frame(table(sn_harm$tissue, sn_harm$group))
colnames(sn_cellnum) <- c('tissue', 'group', 'number')
#sn_cellnum$lognum <- log2(sn_cellnum$number)
sn_cellnum$sample <- paste0(sn_cellnum$group, '_', sn_cellnum$tissue)

cellnum <- rbind(sc_cellnum, sn_cellnum)
cellnum$sample <- factor(cellnum$sample, levels = cellnum$sample)

ggplot(cellnum, aes(x = sample, y = number, fill = group)) +
  geom_col(width = 0.8) + scale_fill_manual(values = group_col) + 
  #scale_y_continuous(breaks=seq(0,15, 3)) +
  labs(y = 'Cell / Nucleus number', x = '') + theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave('figs/figs1/cellnum.pdf', height = 4, width = 7)

#绘制每个样本的UMI数与Gene数
Count_df_sc <- data.frame(sc_harm$tissue, sc_harm$group, sc_harm$nCount_RNA, sc_harm$nFeature_RNA)
colnames(Count_df_sc) <- c('tissue', 'group', 'UMI', 'Gene')
Count_df_sc$sample <- paste0(Count_df_sc$group, '_', Count_df_sc$tissue)
Count_df_sc$sample <- factor(Count_df_sc$sample, levels = cellnum$sample)
Count_df_sn <- data.frame(sn_harm$tissue, sn_harm$group, sn_harm$nCount_RNA, sn_harm$nFeature_RNA)
colnames(Count_df_sn) <- c('tissue', 'group', 'UMI', 'Gene')
Count_df_sn$sample <- paste0(Count_df_sn$group, '_', Count_df_sn$tissue)
Count_df_sn$sample <- factor(Count_df_sn$sample, levels = cellnum$sample)
Count_df <- rbind(Count_df_sc, Count_df_sn)


ggplot(Count_df, aes(x = sample, y = Gene, fill = group)) +
  geom_boxplot(width = 0.8, outliers = F) + scale_fill_manual(values = group_col) +
  labs(y = "Gene number per cell / nucleus", x = '') + theme_classic() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank())
ggsave('figs/figs1/genenum.pdf', height = 4, width = 7)

ggplot(Count_df_sc, aes(x = sample, y = UMI, fill = group)) +
  geom_boxplot(width = 0.8, outliers = F) + scale_fill_manual(values = group_col) +
  labs(y = "UMI number per cell", x = '') + theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave('figs/figs1/UMIsc.pdf', height = 4, width = 6)

ggplot(Count_df_sn, aes(x = sample, y = UMI, fill = group)) +
  geom_boxplot(width = 0.8, outliers = F) + scale_fill_manual(values = group_col) +
  labs(y = "UMI number per nucleus", x = '') + theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave('figs/figs1/UMIsn.pdf', height = 4, width = 5)


## UMAP
library(Polychrome)
set.seed(20250930)
base_colors <- createPalette(36, c("#FF0000", "#00FF00", "#0000FF"))
set.seed(20250930)
col_choice <- sample(colorRampPalette(base_colors)(90))
group_col <- list('Young' = "#509BF5", 'Aged' = '#FD9796', 'sEV' = "#81DA7D")

# 按组别
umap_group <- function(seu_obj) {
  umapdf <- as.data.frame(Embeddings(seu_obj, reduction = 'umap'))
  umapdf$group <- seu_obj$group
  set.seed(20251117)
  umapdf <- umapdf[sample(nrow(umapdf)), ]
  ggplot(umapdf, aes(x = umap_1, y = umap_2, color = group)) +
    geom_point(size = 0.01, alpha = 1) + scale_color_manual(values = group_col) +
    labs(color = 'Group') + 
    theme_classic() + guides(color = guide_legend(override.aes = list(size = 2, alpha = 1, shape = 16)))
}
pdf('figs/figs1/sc_groupumap.pdf', width = 5, height = 4.5)
umap_group(sc_harm) + NoLegend()
ggsave('figs/figs1/sc_groupumap.png', width = 5, height = 5)
dev.off()
pdf('figs/figs1/sn_groupumap.pdf', width = 5, height = 4.5)
umap_group(sn_harm) + NoLegend()
ggsave('figs/figs1/sn_groupumap.png', width = 5, height = 5)
dev.off()

# 按细胞类型
celltypes <- union(sc_harm$cluster, sn_harm$cluster)
set.seed(20250930)
base_colors <- createPalette(36, c("#FF0000", "#00FF00", "#0000FF"))
set.seed(20250930)
col_choice <- sample(colorRampPalette(base_colors)(90))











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
