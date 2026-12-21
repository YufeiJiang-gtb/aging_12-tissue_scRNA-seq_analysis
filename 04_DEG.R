library(Seurat)
library(dplyr)
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')

# 把sub_tissues下的重新保存一遍
for (t in unique(sc_harm$tissue)) {
    print(t)
    subt <- subset(sc_harm, tissue == t)
    saveRDS(subt, paste0('sub_tissues/', t, '.rds'))
}
for (t in unique(sn_harm$tissue)) {
    print(t)
    subt <- subset(sn_harm, tissue == t)
    saveRDS(subt, paste0('sub_tissues/', t, '.rds'))
}

# 分组织找差异基因，去237

deg_tissues_AY <- readRDS('tissue/deg_tissues_AY.rds') #老年/年轻
deg_tissues_EA <- readRDS('tissue/deg_tissues_EA.rds')

# 找各组织在老年组上调的基因，分成在sEV中下调/不下调的
tissues <- c("Colon", "Fat", "Heart", "Hippocampus", "Kidney", "Liver", "Lung", "Muscle", "Spleen", "Stomach", "Testis", "Thymus")
aged_up_rescued <- list()
aged_up_norescued <- list()
for (t in tissues) {
    deg_AY <- deg_tissues_AY[[t]]
    aged_up <- rownames(deg_AY %>% filter(p_val_adj<0.05 & avg_log2FC>0.1))
    deg_EA <- deg_tissues_EA[[t]]
    sev_down <- rownames(deg_EA %>% filter(p_val_adj<0.05 & avg_log2FC<(-0.1)))
    aged_up_rescued[[t]] <- intersect(aged_up, sev_down)
    aged_up_norescued[[t]] <- setdiff(aged_up, sev_down)
    print(paste0(t, ' ', length(aged_up_rescued[[t]]), ' ', length(aged_up_norescued[[t]])))
}

# 与靶基因的交集
young_targets_higher <- readRDS('/home/MF21300020/single_cell/aging/miRNA/predict/汇总/young_targets_higher.rds')
intersection_df <- data.frame()
for (t in tissues) {
  rescued <- aged_up_rescued[[t]]
  rescued_intersect <- intersect(rescued, young_targets_higher)
  norescued <- aged_up_norescued[[t]]
  norescued_intersect <- intersect(norescued, young_targets_higher)
  sub_df <- data.frame(tissue = t, Aged_up_rescued = length(rescued), target_prop_rescued = length(rescued_intersect) / length(rescued),
    Aged_up_norescued = length(norescued), target_prop_norescued = length(norescued_intersect) / length(norescued))
  intersection_df <- rbind(intersection_df, sub_df)
}
# fisher 精确检验
fisher_result <- c()
for (t in tissues) {
    sub_df <- subset(intersection_df, tissue == t)
    cont_table <- matrix(c(sub_df[['Aged_up_rescued']]*sub_df[['target_prop_rescued']], sub_df[['Aged_up_rescued']]*(1-sub_df[['target_prop_rescued']]),
      sub_df[['Aged_up_norescued']]*sub_df[['target_prop_norescued']], sub_df[['Aged_up_norescued']]*(1-sub_df[['target_prop_norescued']])), nrow = 2, byrow = TRUE)
    result <- fisher.test(cont_table, alternative = 'greater')
    fisher_result <- c(fisher_result, result$p.value)
}
intersection_df$fisher_pval <- fisher_result
saveRDS(intersection_df, 'tissue/aged_up_target_intersection_df.rds')

# 看有交集的靶基因具体是哪些
intersection_list_tissues <- list()
for (t in tissues) {
  rescued_genes <- aged_up_rescued[[t]]
  intersection_list_tissues[[t]] <- intersect(rescued_genes, young_targets_higher)
}
table(unlist(intersection_list_tissues, use.name = F))[table(unlist(intersection_list_tissues, use.name = F))>2]

# 组织 rescued genes 的GO富集 237


### 蛋白组 ##### 先在本地分析
deg_protein_df <- readRDS('/home/MF21300020/single_cell/aging/protein/deg_protein_df.rds')
intersection_df_protein <- data.frame() # 在sEV组中下调
for (tis in unique(deg_protein_df$tissue)) {
  tis_df <- deg_protein_df %>% filter(tissue == tis)
  down_prot_df <- tis_df %>% filter(logFC > 0)
  notdown_prot_df <- tis_df %>% filter(logFC < 0)
  down_target_num <- length(intersect(young_targets_higher, down_prot_df$gene_symbol))
  down_nottarget_num <- length(unique(down_prot_df$gene_symbol)) - down_target_num
  notdown_target_num <- length(intersect(young_targets_higher, notdown_prot_df$gene_symbol))
  notdown_nottarget_num <- length(unique(notdown_prot_df$gene_symbol)) - notdown_target_num
  
  cont_table <- matrix(c(down_target_num, down_nottarget_num, notdown_target_num, notdown_nottarget_num), nrow = 2)
  fisher_result <- fisher.test(cont_table, alternative = 'greater')
  
  down_num = down_target_num + down_nottarget_num
  down_target_prop = down_target_num / down_num
  up_num = notdown_target_num + notdown_nottarget_num
  up_target_prop = notdown_target_num / up_num
  ratio <- down_target_prop / up_target_prop

  intersection_sub_df <- data.frame(tissue = tis, down_num = down_num, down_target_prop = down_target_prop,
    up_num = up_num, up_target_prop = up_target_prop, ratio = ratio, fisher_pval = fisher_result$p.value)
  intersection_df_protein <- rbind(intersection_df_protein, intersection_sub_df)
}
saveRDS(intersection_df_protein, 'tissue/aged_up_target_intersection_protein_df.rds')

## 找蛋白质组中下调但转录组中不下调的
target_rna_df <- readRDS('/home/MF21300020/single_cell/aging/miRNA/predict/汇总/target_rna_df.rds')
young_targets <- target_rna_df$target[target_rna_df$group == 'Young']
potential <- list()
for (tis in unique(deg_protein_df$tissue)) {
  tis_aged_up_norescued <- aged_up_norescued[[tis]]
  down_prot_df <- deg_protein_df %>% filter(tissue == tis & logFC > 0.1)
  potential[[tis]] <- intersect(intersect(down_prot_df$gene_symbol, tis_aged_up_norescued), young_targets)
}
View(target_rna_df %>% filter(target %in% unlist(potential, use.name = F)))
saveRDS(potential, '/home/MF21300020/single_cell/aging/miRNA/predict/汇总/young_potential_by_protein.rds')


