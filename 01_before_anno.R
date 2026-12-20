library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(tidyverse)

scRNAlist <- list()
for (method in c('scRNA_seq', 'snRNA_seq')) {
    path1 <- paste0('data/', method)   # data/scRNA_seq
    data_paths <- paste(path1, dir(path1), sep = '/')
    for (i in 1:length(data_paths)) {
        data <- Read10X(data_paths[i])
        obj <- CreateSeuratObject(data, project = dir(path1)[i], min.cells = 3, min.features = 200)
        scRNAlist[[dir(path1)[i]]] <- obj
    }
} 
for (i in 1:length(scRNAlist)) {
  scRNAlist[[i]][["percent.mt"]] <- PercentageFeatureSet(scRNAlist[[i]], pattern = "^mt-")
  meta <- scRNAlist[[i]]@meta.data %>% separate(col = orig.ident, into = c('tissue', 'group_num'), sep = '[_]')
  scRNAlist[[i]]@meta.data <- meta
}
for (i in 1:length(scRNAlist)) {
    meta <- scRNAlist[[i]]@meta.data %>% mutate(orig.ident = paste(tissue, group_num, sep = '_')) %>%
        mutate(group = ifelse(group_num=='1', 'Exo', ifelse(group_num=='2', 'Aged', 'Young')))
    scRNAlist[[i]]@meta.data <- meta
}

tissues <- c('Colon', 'Kidney', 'Lung', 'Spleen', 'Stomach', 'Testis', 'Thymus', 'Fat', 'Heart', 'Hippocampus', 'Liver', 'Muscle', 'Skin')

plot_scatters <- function(obj_name) {
    p1 <- FeatureScatter(scRNAlist[[obj_name]], feature1 = "nCount_RNA", feature2 = "percent.mt") + ggtitle(obj_name)
    p2 <- FeatureScatter(scRNAlist[[obj_name]], feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + ggtitle(obj_name)
    return(p1 + p2)
}
for (t in tissues) {
    obj_names <- paste(t, 1:3, sep = '_')
    plots <- lapply(obj_names, plot_scatters)    
    pdf(paste0('before_anno/qc_scatter_plots/', t, 'scatter_plot.pdf'))
    for (p in plots) print(p)
    dev.off()
}
plot_violins <- function(obj_name) {
    p <- VlnPlot(scRNAlist[[obj_name]], features = "percent.mt") + ggtitle(obj_name)
    return(p)
}
for (t in tissues) {
    obj_names <- paste(t, 1:3, sep = '_')
    plots <- lapply(obj_names, plot_violins)    
    pdf(paste0('before_anno/mt_vln/', t, '_vlnplot.pdf'))
    for (p in plots) print(p)
    dev.off()
}

# 尝试不同的线粒体基因阈值
mt_df <- data.frame(obj = names(scRNAlist), percent_100 = unlist(lapply(names(scRNAlist), function(name) ncol(scRNAlist[[name]]))))
for (perc in c(50, 40, 30, 25, 20, 15, 10)) {
    ls <- unlist(lapply(names(scRNAlist), function(name) {
        sub <- subset(scRNAlist[[name]], percent.mt < perc)
        return(ncol(sub))
    }))
    mt_df[[paste0('percent_', as.character(perc))]] <- ls
}
mt_df1 <- mt_df %>% column_to_rownames('obj') %>% apply(1, function(x) {x/x['percent_100']}) 
saveRDS(mt_df1, 'before_anno/mt_percent_df.rds')

# 肾脏50%，结肠和胃25%，其他组织10%
for (name in names(scRNAlist)) {
    if (name %in% c('Kidney_1', 'Kidney_2', 'Kidney_3')) {
       scRNAlist[[name]] <- subset(scRNAlist[[name]], subset = percent.mt < 50)
    }
    else if (name %in% c('Colon_1', 'Colon_2', 'Colon_3', 'Stomach_1', 'Stomach_2', 'Stomach_3')) {
       scRNAlist[[name]] <- subset(scRNAlist[[name]], subset = percent.mt < 25)
    }
    else {scRNAlist[[name]] <- subset(scRNAlist[[name]], subset = percent.mt < 10)}
}

RNAlist <- scRNAlist
rm(scRNAlist)
scRNAlist <- list()
snRNAlist <- list()
for (name in names(RNAlist)) {
    if (name %in% dir('data/scRNA_seq')) {scRNAlist[[name]] <- RNAlist[[name]]}
    else {snRNAlist[[name]] <- RNAlist[[name]]}
}

saveRDS(scRNAlist, 'scRNAlist.rds')
saveRDS(snRNAlist, 'snRNAlist.rds')

# harmony
sc_harm <- Reduce(merge, scRNAlist) %>% NormalizeData() %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA() 
ElbowPlot(sc_harm, ndims = 50)
sc_harm <- IntegrateLayers(
  object = sc_harm, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = TRUE
)
sc_harm <- JoinLayers(sc_harm, assay = "RNA")
sc_harm <- sc_harm %>% ScaleData() %>% RunUMAP(reduction = 'harmony', dims = 1:30)
DimPlot(sc_harm, group.by = c('tissue', 'group'))
saveRDS(sc_harm, 'sc_harm.rds')

sn_harm <- Reduce(merge, snRNAlist) %>% NormalizeData() %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA() 
ElbowPlot(sn_harm, ndims = 50)
sn_harm <- IntegrateLayers(
  object = sn_harm, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = TRUE
)
sn_harm <- JoinLayers(sn_harm, assay = "RNA")
sn_harm <- sn_harm %>% ScaleData() %>% RunUMAP(reduction = 'harmony', dims = 1:30)
DimPlot(sn_harm, group.by = c('tissue', 'group'))
saveRDS(sn_harm, 'sn_harm.rds')

# 统计细胞数量
scdf <- table(sc_harm$tissue, sc_harm$group)
sndf <- table(sn_harm$tissue, sn_harm$group)
numtb <- rbind(scdf, sndf)
numdf <- numtb %>% as.data.frame() %>% rownames_to_column('tissue') %>% pivot_longer(cols = !tissue, names_to = 'group', values_to = 'cellnum')
percentdf <- as.data.frame(numtb / rowSums(numtb)) %>% rownames_to_column('tissue') %>% pivot_longer(cols = !tissue, names_to = 'group', values_to = 'freq')
ggplot(numdf, aes(x = tissue, y = cellnum, fill = group)) +
  geom_bar(stat = "identity", width = 0.7) + labs(title = 'Cell numbers of each tissue', x = '', y = '') +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
ggsave('before_anno/Cell numbers of each tissue.pdf', width = 8, height = 5)

ggplot(percentdf, aes(x = tissue, y = freq, fill = group)) +
  geom_bar(stat = 'identity', width = 0.7) + labs(title = 'Cell percentages of each tissue', x = '', y = '') +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
ggsave('before_anno/Cell percentages of each tissue.pdf', width = 8, height = 5)

