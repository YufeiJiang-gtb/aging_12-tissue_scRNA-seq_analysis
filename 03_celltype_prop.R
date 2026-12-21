library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(tidyverse)
library(ggrepel)
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')

library(randomcoloR)
for (t in unique(sc_harm$tissue)){
  sub <- subset(sc_harm, tissue == t)
  meta <- sub@meta.data
  set.seed(20251002)
  color_mapping <- distinctColorPalette(length(unique(meta$cluster)))
  names(color_mapping) <- unique(meta$cluster)
  
  pdf(paste0('anno/fig/prop/', t, '_prop.pdf'), height = 3, width = 15)
  par(mfrow = c(1, 3))  # 1行3列的布局
  a <- data.frame(color_mapping)
  a$cluster <- row.names(a)
  Aged <- meta %>% subset(group=="Aged") %>% group_by(cluster) %>% summarize(Count = n())
  # 计算总细胞数
  total_cells <- sum(Aged$Count)
  # 计算每种细胞类型的占比
  Aged <- Aged %>% mutate(Proportion = Count / total_cells)
  Aged <- merge(Aged,a,by.x="cluster",by.y="cluster")
  # 创建数据
  Aged$Proportion<- sprintf("%.2f%%", Aged$Proportion * 100)
  Aged$label<- paste0(Aged$cluster,"(",Aged$Proportion,")")
  pie(Aged[,c("Count")], border="white", col=Aged[,c("color_mapping")], 
      label=Aged[,c("label")], main = "Aged", cex = 1.3)
  
  Exo <- meta %>% subset(group=="Exo") %>% group_by(cluster) %>% summarize(Count = n())
  # 计算总细胞数
  total_cells <- sum(Exo$Count)
  # 计算每种细胞类型的占比
  Exo <- Exo %>% mutate(Proportion = Count / total_cells)
  Exo <- merge(Exo,a,by.x="cluster",by.y="cluster")
  # 创建数据
  Exo$Proportion<- sprintf("%.2f%%", Exo$Proportion * 100)
  Exo$label<- paste0(Exo$cluster,"(",Exo$Proportion,")")
  pie(Exo[,c("Count")], border="white", col=Exo[,c("color_mapping")], 
      label=Exo[,c("label")], main = "Exo", cex = 1.3)
  
  Young <- meta %>% subset(group=="Young") %>% group_by(cluster) %>% summarize(Count = n())
  # 计算总细胞数
  total_cells <- sum(Young$Count)
  # 计算每种细胞类型的占比
  Young <- Young %>% mutate(Proportion = Count / total_cells)
  Young <- merge(Young,a,by.x="cluster",by.y="cluster")
  # 创建数据
  Young$Proportion<- sprintf("%.2f%%", Young$Proportion * 100)
  Young$label<- paste0(Young$cluster,"(",Young$Proportion,")")
  pie(Young[,c("Count")], border="white", col=Young[,c("color_mapping")], 
      label=Young[,c("label")], main = "Young", cex =1.3)
dev.off()
}

# 按细胞大类画饼图
sc_harm$cluster <- as.character(sc_harm$cluster)
sc_harm@meta.data <- sc_harm@meta.data %>% mutate(
  cell_class = case_when(
    cluster %in% c('Enterocyte','Goblet cell','Enteroendocrine cell','Tuft cell','Distal tubule cell','Collecting duct principal cell','Proximal tubule cell','Podocyte','Parietal cell','Neck cell','Foveolar cell','Chief cell','Endocrine cell') ~ 'Epithelial cell',
    cluster %in% c('Stem cell','Progenitor cell') ~ 'Stem/Progenitor cell',
    cluster %in% c('Lipofibroblast') ~ 'Fibroblast',
    cluster %in% c('Proliferating neutrophil precursor','Proliferating B cell','Proliferating monocyte precursor','Proliferating erythroid progenitor','Myeloblast') ~ 'Proliferating cell',
    TRUE ~ cluster
  )) 
saveRDS(sc_harm, 'sc_harm.rds')

library(randomcoloR)
for (t in unique(sc_harm$tissue)){
  sub <- subset(sc_harm, tissue == t)
  meta <- sub@meta.data
  set.seed(20251002)
  color_mapping <- distinctColorPalette(length(unique(meta$cell_class)))
  names(color_mapping) <- unique(meta$cell_class)
  
  pdf(paste0('anno/fig/class_prop/', t, '_classprop.pdf'), height = 3, width = 15)
  par(mfrow = c(1, 3))  # 1行3列的布局
  a <- data.frame(color_mapping)
  a$cell_class <- row.names(a)
  Aged <- meta %>% subset(group=="Aged") %>% group_by(cell_class) %>% summarize(Count = n())
  # 计算总细胞数
  total_cells <- sum(Aged$Count)
  # 计算每种细胞类型的占比
  Aged <- Aged %>% mutate(Proportion = Count / total_cells)
  Aged <- merge(Aged,a,by.x="cell_class",by.y="cell_class")
  # 创建数据
  Aged$Proportion<- sprintf("%.2f%%", Aged$Proportion * 100)
  Aged$label<- paste0(Aged$cell_class,"(",Aged$Proportion,")")
  pie(Aged[,c("Count")], border="white", col=Aged[,c("color_mapping")], 
      label=Aged[,c("label")], main = "Aged", cex = 1.3)
  
  Exo <- meta %>% subset(group=="Exo") %>% group_by(cell_class) %>% summarize(Count = n())
  # 计算总细胞数
  total_cells <- sum(Exo$Count)
  # 计算每种细胞类型的占比
  Exo <- Exo %>% mutate(Proportion = Count / total_cells)
  Exo <- merge(Exo,a,by.x="cell_class",by.y="cell_class")
  # 创建数据
  Exo$Proportion<- sprintf("%.2f%%", Exo$Proportion * 100)
  Exo$label<- paste0(Exo$cell_class,"(",Exo$Proportion,")")
  pie(Exo[,c("Count")], border="white", col=Exo[,c("color_mapping")], 
      label=Exo[,c("label")], main = "Exo", cex = 1.3)
  
  Young <- meta %>% subset(group=="Young") %>% group_by(cell_class) %>% summarize(Count = n())
  # 计算总细胞数
  total_cells <- sum(Young$Count)
  # 计算每种细胞类型的占比
  Young <- Young %>% mutate(Proportion = Count / total_cells)
  Young <- merge(Young,a,by.x="cell_class",by.y="cell_class")
  # 创建数据
  Young$Proportion<- sprintf("%.2f%%", Young$Proportion * 100)
  Young$label<- paste0(Young$cell_class,"(",Young$Proportion,")")
  pie(Young[,c("Count")], border="white", col=Young[,c("color_mapping")], 
      label=Young[,c("label")], main = "Young", cex =1.3)
dev.off()
}

## 画点图
cell_count <- sc_harm@meta.data %>% count(tissue, group, cluster, name = 'cellcount')
cell_total <- sc_harm@meta.data %>% count(tissue, group, name = 'totalcount') 
cell_prop <- cell_count %>% left_join(cell_total, by = c('tissue', 'group')) %>% mutate(prop = cellcount / totalcount)

draws <- list()
for (t in unique(sc_harm$tissue)) {
  part <- filter(cell_prop, tissue == t)
  complete <- part[c('tissue', 'group', 'cluster', 'prop')] %>% complete(tissue, group, cluster, fill = list(prop = 0)) %>% as.data.frame() %>% pivot_wider(names_from = group, values_from = prop) %>% as.data.frame() %>% 
    mutate(Aged_Young = log2(Aged/Young)) %>% mutate(Exo_Aged = log2(Exo/Aged)) %>% mutate(color = ifelse(Aged_Young>0.5 & Exo_Aged<(-0.5), 'red', ifelse(Aged_Young<(-0.5) & Exo_Aged>0.5, 'blue', 'grey'))) %>% mutate(change = abs(Aged_Young)>0.5) %>% filter(change == TRUE) %>% filter(cluster != 'Unknown')
  draw <- complete %>% mutate(cluster_total = Aged + Exo + Young) %>% mutate(Aged = Aged / cluster_total) %>% mutate(Young = Young / cluster_total) %>% mutate(Exo = Exo / cluster_total)
  draws[[t]] <- draw 
}
Draw <- Reduce(rbind, draws) %>% pivot_longer(cols = c(Aged, Exo, Young), names_to = 'group', values_to = 'Percentage') %>% as.data.frame()
Draw$group <- factor(Draw$group, levels = c('Young', 'Aged', 'Exo'))
Draw$color <- factor(Draw$color, levels = c('red', 'blue', 'grey'))
label_mapping <- list('red' = 'Up-rescue', 'blue' = 'Down-rescue', 'grey' = 'No rescue')
color_mapping <- list('red' = 'red', 'blue' = 'blue', 'grey' = 'grey')

ggplot(Draw, aes(x = group, y = cluster, color = color)) +
  geom_point(aes(size = Percentage)) + scale_color_manual(
    values = color_mapping,  # 颜色映射
    labels = label_mapping,  # 标签映射
    guide = guide_legend(
      title = NULL,
      override.aes = list(size = 4)
    )) + scale_size(range = c(0, 8)) +
  labs(x = '', y = '') + facet_grid(tissue ~ ., scales = 'free_y', space = "free_y") + theme_classic() 
ggsave('anno/fig/sc_celltype_propchange.pdf', width = 6, height = 15)


## 画点图
cell_count <- sn_harm@meta.data %>% count(tissue, group, cluster, name = 'cellcount')
cell_total <- sn_harm@meta.data %>% count(tissue, group, name = 'totalcount') 
cell_prop <- cell_count %>% left_join(cell_total, by = c('tissue', 'group')) %>% mutate(prop = cellcount / totalcount)

draws <- list()
for (t in c('Fat','Heart','Hippocampus','Liver','Muscle')) {
  part <- filter(cell_prop, tissue == t)
  complete <- part[c('tissue', 'group', 'cluster', 'prop')] %>% complete(tissue, group, cluster, fill = list(prop = 0)) %>% as.data.frame() %>% pivot_wider(names_from = group, values_from = prop) %>% as.data.frame() %>% 
    mutate(Aged_Young = log2(Aged/Young)) %>% mutate(Exo_Aged = log2(Exo/Aged)) %>% mutate(color = ifelse(Aged_Young>0.5 & Exo_Aged<(-0.5), 'red', ifelse(Aged_Young<(-0.5) & Exo_Aged>0.5, 'blue', 'grey'))) %>% mutate(change = abs(Aged_Young)>0.5) %>% filter(change == TRUE) %>% filter(cluster != 'Unknown')
  draw <- complete %>% mutate(cluster_total = Aged + Exo + Young) %>% mutate(Aged = Aged / cluster_total) %>% mutate(Young = Young / cluster_total) %>% mutate(Exo = Exo / cluster_total)
  draws[[t]] <- draw 
}
Draw <- Reduce(rbind, draws) %>% pivot_longer(cols = c(Aged, Exo, Young), names_to = 'group', values_to = 'Percentage') %>% as.data.frame()
Draw$group <- factor(Draw$group, levels = c('Young', 'Aged', 'Exo'))
Draw$color <- factor(Draw$color, levels = c('red', 'blue', 'grey'))
label_mapping <- list('red' = 'Up-rescue', 'blue' = 'Down-rescue', 'grey' = 'No rescue')
color_mapping <- list('red' = 'red', 'blue' = 'blue', 'grey' = 'grey')

ggplot(Draw, aes(x = group, y = cluster, color = color)) +
  geom_point(aes(size = Percentage)) + scale_color_manual(
    values = color_mapping,  # 颜色映射
    labels = label_mapping,  # 标签映射
    guide = guide_legend(
      title = NULL,
      override.aes = list(size = 4)
    )) + scale_size(range = c(0, 8)) +
  labs(x = '', y = '') + facet_grid(tissue ~ ., scales = 'free_y', space = "free_y") + theme_classic() 
ggsave('anno/fig/sn_celltype_propchange.pdf', width = 6, height = 7.5)

library(randomcoloR)
for (t in c('Fat','Heart','Hippocampus','Liver','Muscle')){
  sub <- subset(sn_harm, tissue == t)
  meta <- sub@meta.data
  set.seed(20251002)
  color_mapping <- distinctColorPalette(length(unique(meta$cluster)))
  names(color_mapping) <- unique(meta$cluster)
  
  pdf(paste0('anno/fig/prop/', t, '_prop.pdf'), height = 3, width = 15)
  par(mfrow = c(1, 3))  # 1行3列的布局
  a <- data.frame(color_mapping)
  a$cluster <- row.names(a)
  Aged <- meta %>% subset(group=="Aged") %>% group_by(cluster) %>% summarize(Count = n())
  # 计算总细胞数
  total_cells <- sum(Aged$Count)
  # 计算每种细胞类型的占比
  Aged <- Aged %>% mutate(Proportion = Count / total_cells)
  Aged <- merge(Aged,a,by.x="cluster",by.y="cluster")
  # 创建数据
  Aged$Proportion<- sprintf("%.2f%%", Aged$Proportion * 100)
  Aged$label<- paste0(Aged$cluster,"(",Aged$Proportion,")")
  pie(Aged[,c("Count")], border="white", col=Aged[,c("color_mapping")], 
      label=Aged[,c("label")], main = "Aged", cex = 1.3)
  
  Exo <- meta %>% subset(group=="Exo") %>% group_by(cluster) %>% summarize(Count = n())
  # 计算总细胞数
  total_cells <- sum(Exo$Count)
  # 计算每种细胞类型的占比
  Exo <- Exo %>% mutate(Proportion = Count / total_cells)
  Exo <- merge(Exo,a,by.x="cluster",by.y="cluster")
  # 创建数据
  Exo$Proportion<- sprintf("%.2f%%", Exo$Proportion * 100)
  Exo$label<- paste0(Exo$cluster,"(",Exo$Proportion,")")
  pie(Exo[,c("Count")], border="white", col=Exo[,c("color_mapping")], 
      label=Exo[,c("label")], main = "Exo", cex = 1.3)
  
  Young <- meta %>% subset(group=="Young") %>% group_by(cluster) %>% summarize(Count = n())
  # 计算总细胞数
  total_cells <- sum(Young$Count)
  # 计算每种细胞类型的占比
  Young <- Young %>% mutate(Proportion = Count / total_cells)
  Young <- merge(Young,a,by.x="cluster",by.y="cluster")
  # 创建数据
  Young$Proportion<- sprintf("%.2f%%", Young$Proportion * 100)
  Young$label<- paste0(Young$cluster,"(",Young$Proportion,")")
  pie(Young[,c("Count")], border="white", col=Young[,c("color_mapping")], 
      label=Young[,c("label")], main = "Young", cex =1.3)
dev.off()
}

################################### 分亚群 ############################################
ct <- 'Stem cell'
subct <- subset(sc_harm, cluster==ct)
subct <- subct %>% ScaleData() %>% FindNeighbors(reduction = 'harmony', dims = 1:30) %>% FindClusters(resolution = 0.5)
DimPlot(subct, split.by='group')
table(subct$group, subct$seurat_clusters)
