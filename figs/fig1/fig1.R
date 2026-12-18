library(ggplot2)
library(Seurat)
library(ggrepel)
library(dplyr)
library(tidyverse)

##### 细胞类型umap #####
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')
celltypes <- union(sc_harm$cluster, sn_harm$cluster)
celltypes <- celltypes[celltypes != 'Fibroblast' & celltypes !='FAP']
celltypes_df <- data.frame(celltype = celltypes, index = 1:71) %>% mutate(id_ct = ifelse(celltype=='Stem cell', paste0(index, '. Stem cell (Colon)'), ifelse(celltype=='Monocyte-derived macrophage', paste0(index, '. Monocyte-derived macrophage (Liver)'), ifelse(celltype=='Endocrine cell', paste0(index, '. Endocrine cell (Stomach)'), paste0(index, '. ', celltype)))))

library(Polychrome)
set.seed(20250930)
base_colors <- createPalette(36, c("#FF0000", "#00FF00", "#0000FF"))
set.seed(20250930)
col_choice <- sample(colorRampPalette(base_colors)(71))
temp <- col_choice[10]
col_choice[10] <- col_choice[43]
col_choice[43] <- temp
celltypes_df$col <- col_choice
write.csv(celltypes_df, 'figs/fig1/celltype_colors.csv', row.names=F)

umap_celltype <- function(seu_obj) {
  umapdf <- as.data.frame(Embeddings(seu_obj, reduction = 'umap'))
  umapdf$cluster <- as.character(seu_obj$cluster)
  umapdf$celltype <- ifelse(umapdf$cluster == 'FAP' | umapdf$cluster == 'Fibroblast', 
                           'FAP/Fibroblast', 
                           umapdf$cluster)
  umapdf <- merge(umapdf, celltypes_df[, c("celltype", "index", "id_ct", "col")], 
                  by = "celltype", all.x = T)
  set.seed(42)
  umapdf <- umapdf[sample(nrow(umapdf)), ]
  color_mapping <- setNames(celltypes_df$col, celltypes_df$id_ct)
  ggplot(umapdf, aes(x = umap_1, y = umap_2, color = id_ct)) +
    geom_point(size = 0.05, alpha = 0.5) + scale_color_manual(values = color_mapping) +
    geom_text_repel(data = umapdf %>% group_by(index) %>% summarize(umap_1 = median(umap_1), umap_2 = median(umap_2)), aes(label = index), color = 'black', box.padding = 0, point.padding = 0, max.overlaps = Inf, min.segment.length = Inf, size = 5, fontface = 'bold') +
    theme_classic()
}
pdf('figs/fig1/scumap_small.pdf', width = 8, height = 8)
umap_celltype(sc_harm) + theme(legend.position = 'None') + theme(axis.text = element_text(size = 15), axis.title = element_text(size = 15))
dev.off()
ggsave('figs/fig1/scumap_small.png', width = 8, height = 8)
pdf('figs/fig1/snumap_small.pdf', width = 8, height = 8)
umap_celltype(sn_harm) + theme(legend.position = 'None') + theme(axis.text = element_text(size = 15), axis.title = element_text(size = 15))
dev.off()
ggsave('figs/fig1/snumap_small.png', width = 8, height = 8)


# 画图例
jian <- list("Stem cell"='Stem', 'Goblet cell'='Goblet', 'Transient-amplifying cell'='TA', 'Enterocyte'='Entero', 'Progenitor cell'='Progenitor', 'Enteroendocrine cell'='EEC', 'Tuft cell'='Tuft',
  'Proximal tubule cell'='PT', 'Distal tubule cell'='DT', 'Podocyte'='Podo', 'Collecting duct principal cell'='CD-PC', 
  'Alveolar macrophage'='AM', 'Alveolar cell'='Alveolar', 'Ciliated cell'='Ciliated', 'Lipofibroblast'='LipoFib',
  'Proliferating monocyte precursor'='P-Mono', 'Myeloblast'='Myeloblast', 'Erythroid cell'='Erythroid', 'Proliferating neutrophil precursor'='P-Neutro', 'Proliferating erythroid progenitor'='P-Ery',
  'Parietal cell'='Parietal', 'Neck cell'='Neck', 'Chief cell'='Chief', 'Proliferating isthmus cell'='Isthmus', 'Endocrine cell'='Endocrine', 'Foveolar cell'='Foveolar', 'Mast cell'='Mast', 'ILC'='ILC',
  'Round spermatid'='RS', 'Spermatocyte'='SPC', 'Spermatogonia'='SPG', 'Elongating spermatid'='ES', 'Sertoli cell'='Sertoli',
  'Thymocyte'='Thymo', 'Proliferating thymocyte'='P-Thymo', 'NKT cell'='NKT', 'Proliferating T cell'='P-TC', 'Neuron-associated cell'='NAC',
  'Endocardial cell'='Endocardial', 'Cardiomyocyte'='Cardiomyo', 'Pericyte'='Peri', 'Epicardial cell'='Epicardial',
  'DG neuron'='DG', 'CA neuron'='CA', 'Microglia'='Microglia', 'Excitatory/inhibitory neuron'='E/I-Neuron', 'Interneuron'='Interneuron', 'Astrocyte'='Astro', 'Oligodendrocyte'='Oligo', 'OPC'='OPC',
  'Hepatocyte'='Hepato', 'Hepatic stellate cell'='HSC', 'Kupffer cell'='Kupffer', 'Monocyte-derived macrophage'='MD-Macro',
  'Myofiber'='Myofib', 'Smooth muscle cell'='SMC', 'T cell'='TC', 'Macrophage'='Macro', 'Plasma cell'='Plasma', 'Dendritic cell'='DC', 'B cell'='BC', 'Endothelial cell'='Endo', 'Stromal cell'='Stromal',
  'Neutrophil'='Neutro', 'Proliferating cell'='PC', 'Monocyte'='Mono', 'NK cell'='NK', 'Proliferating B cell'='P-BC', 'Adipocyte'='Adipo', 'FAP/Fibroblast'='FAP/Fib', 'Unknown'='Unknown')
celltypes_df <- celltypes_df %>% mutate(abb = sapply(celltype, function(x) jian[[x]]))
celltypes_df <- celltypes_df %>% mutate(id_abb = paste0(index, '. ', abb))
# 创建一个只包含图例的函数
plot_legend_only <- function() {
  id_ct_factor <- factor(celltypes_df$id_abb, levels = celltypes_df$id_abb)
  # 创建颜色映射
  color_mapping <- setNames(celltypes_df$col, id_ct_factor)
  # 创建一个空的ggplot，只显示图例
  p <- ggplot() +
    geom_point(data = data.frame(x = 0, y = 0, id_ct = id_ct_factor),
               aes(x = x, y = y, color = id_ct),
               size = 0, alpha = 0) +
    scale_color_manual(
      name = "Cell types",
      values = color_mapping,
      breaks = levels(id_ct_factor)
    ) +
    theme_void() +
    theme(
      legend.position = "left",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.4, "cm"),
    ) +
    guides(
      color = guide_legend(
        ncol = 9,  # 设置列数
        override.aes = list(size = 2.5, alpha = 1, shape = 16)
      )
    )
  
  return(p)
}
# 绘制图例
pdf('figs/fig1/celltype_legend.pdf', width = 14, height = 4)
plot_legend_only()
dev.off()


# 分组织UMAP
tscol <- c("#F7C78C","#8572EF","#D2B9A7","#FD8FDD","#FB9200","#71AAA7","#BD25FB",'#0DD0FD','#B4E5E1','#88C86C','#CBC5FE','#D6EAA5')
names(tscol) <- c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')
tscol <- as.list(tscol)

umap_tissue <- function(seu_obj) {
  umapdf <- as.data.frame(Embeddings(seu_obj, reduction = 'umap'))
  umapdf$tissue <- seu_obj$tissue
  set.seed(42)
  umapdf <- umapdf[sample(nrow(umapdf)), ]
  ggplot(umapdf, aes(x = umap_1, y = umap_2, color = tissue)) +
    geom_point(size = 0.01, alpha = 0.5) + scale_color_manual(values = tscol) +
    labs(color = 'Tissue/Organ') +
    theme_classic() + theme(legend.position = 'right') +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1, shape = 16)))
}
pdf('figs/fig1/sc_tissueumap.pdf', width = 5, height = 4.5)
umap_tissue(sc_harm) + NoLegend()
dev.off()
ggsave('figs/fig1/sc_tissueumap.png', width = 4.5, height = 4.5)
pdf('figs/fig1/sn_tissueumap.pdf', width = 5, height = 4.5)
umap_tissue(sn_harm) + NoLegend()
dev.off()
ggsave('figs/fig1/sn_tissueumap.png', width = 4.5, height = 4.5)

#### 细胞所在的组织柱形图
sc_harm$abbreviation <- as.factor(sc_harm$abbreviation)
sn_harm$abbreviation <- as.factor(sn_harm$abbreviation)
sc_ct_df <- as.data.frame(table(sc_harm$tissue, sc_harm$abbreviation))
colnames(sc_ct_df) <- c('tissue', 'cluster', 'freq')
sn_ct_df <- as.data.frame(table(sn_harm$tissue, sn_harm$abbreviation))
colnames(sn_ct_df) <- c('tissue', 'cluster', 'freq')
celltype_df <- rbind(sc_ct_df, sn_ct_df)
celltype_df$tissue <- as.character(celltype_df$tissue)
celltype_df$cluster <- as.character(celltype_df$cluster)
celltype_df <- celltype_df %>% mutate(celltype = cluster) %>% 
  group_by(tissue, celltype) %>%
  summarise(freq = sum(freq), .groups = "drop")
celltype_df <- celltype_df %>% filter(celltype != 'Unknown')
celltype_wide <- celltype_df %>% pivot_wider(id_cols = celltype, names_from = tissue, values_from = freq, values_fill = 0)

celltype_wide <- celltype_wide %>% rowwise() %>% mutate(total_cells = sum(c_across(-c(celltype))))
celltype_prop <- celltype_wide %>% mutate(across(-c(celltype, total_cells), ~ ifelse(total_cells > 0, ./total_cells * 100, 0)))
prop_long <- celltype_prop %>% pivot_longer(cols = -c(celltype, total_cells), names_to = 'tissue', values_to = 'prop')
all_celltypes <- union(sc_harm$abbreviation, sn_harm$abbreviation)
all_celltypes <- all_celltypes[all_celltypes != 'Unknown']
# 将多组织共享的细胞放后面
shared <- c('TC','Macro','Plasma','DC','BC','Endo','Stromal','Neutro','PC','Mono','NK','P-BC','Adipo','FAP/Fib')
one <- setdiff(all_celltypes, shared)
all_celltypes <- c(one, shared)
prop_long$celltype <- factor(prop_long$celltype, levels = all_celltypes)
prop_long <- prop_long[order(prop_long$celltype), ]
prop_long$tissue <- factor(prop_long$tissue, level = c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle'))
prop_long <- prop_long %>% filter(prop>0)

ggplot(prop_long, aes(x = celltype, y = prop, fill = tissue)) +
  geom_bar(stat = 'identity', width = 0.9) + scale_fill_manual(values = tscol) +
  labs(x = '', y = 'Tissue/Organ proportions (%)', fill = 'Tissue/Organ') + theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + theme(axis.title.y = element_text(size = 9)) +
  guides(fill = guide_legend(ncol = 2))

ggsave('figs/fig1/celltype_prop.pdf', height = 2.8, width = 12)

# 每种细胞类型的简称
jian <- list("Stem cell"='Stem', 'Goblet cell'='Goblet', 'Transient-amplifying cell'='TA', 'Enterocyte'='Entero', 'Progenitor cell'='Progenitor', 'Enteroendocrine cell'='EEC', 'Tuft cell'='Tuft',
  'Proximal tubule cell'='PT', 'Distal tubule cell'='DT', 'Podocyte'='Podo', 'Collecting duct principal cell'='CD-PC', 
  'Alveolar macrophage'='AM', 'Alveolar cell'='Alveolar', 'Ciliated cell'='Ciliated', 'Lipofibroblast'='LipoFib',
  'Proliferating monocyte precursor'='P-Mono', 'Myeloblast'='Myeloblast', 'Erythroid cell'='Erythroid', 'Proliferating neutrophil precursor'='P-Neutro', 'Proliferating erythroid progenitor'='P-Ery',
  'Parietal cell'='Parietal', 'Neck cell'='Neck', 'Chief cell'='Chief', 'Proliferating isthmus cell'='Isthmus', 'Endocrine cell'='Endocrine', 'Foveolar cell'='Foveolar', 'Mast cell'='Mast', 'ILC'='ILC',
  'Round spermatid'='RS', 'Spermatocyte'='SPC', 'Spermatogonia'='SPG', 'Elongating spermatid'='ES', 'Sertoli cell'='Sertoli',
  'Thymocyte'='Thymo', 'Proliferating thymocyte'='P-Thymo', 'NKT cell'='NKT', 'Proliferating T cell'='P-TC', 'Neuron-associated cell'='NAC',
  'Endocardial cell'='Endocardial', 'Cardiomyocyte'='Cardiomyo', 'Pericyte'='Peri', 'Epicardial cell'='Epicardial',
  'DG neuron'='DG', 'CA neuron'='CA', 'Microglia'='Microglia', 'Excitatory/inhibitory neuron'='E/I-Neuron', 'Interneuron'='Interneuron', 'Astrocyte'='Astro', 'Oligodendrocyte'='Oligo', 'OPC'='OPC',
  'Hepatocyte'='Hepato', 'Hepatic stellate cell'='HSC', 'Kupffer cell'='Kupffer', 'Monocyte-derived macrophage'='MD-Macro',
  'Myofiber'='Myofib', 'Smooth muscle cell'='SMC', 'T cell'='TC', 'Macrophage'='Macro', 'Plasma cell'='Plasma', 'Dendritic cell'='DC', 'B cell'='BC', 'Endothelial cell'='Endo', 'Stromal cell'='Stromal',
  'Neutrophil'='Neutro', 'Proliferating cell'='PC', 'Monocyte'='Mono', 'NK cell'='NK', 'Proliferating B cell'='P-BC', 'Adipocyte'='Adipo', 'FAP/Fibroblast'='FAP/Fib', 'Unknown'='Unknown')
sc_harm@meta.data <- sc_harm@meta.data %>% mutate(abbreviation = ifelse(cluster %in% c('FAP','Fibroblast'), 'FAP/Fib', sapply(as.character(cluster), function(x) jian[[x]]))) 
sn_harm@meta.data <- sn_harm@meta.data %>% mutate(abbreviation = ifelse(cluster %in% c('FAP','Fibroblast'), 'FAP/Fib', sapply(as.character(cluster), function(x) jian[[x]]))) 
saveRDS(sc_harm, 'sc_harm.rds')
saveRDS(sn_harm, 'sn_harm.rds')
