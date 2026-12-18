library(dplyr)
library(tidyverse)
library(Seurat)
library(SCopeLoomR)
library(Matrix)
mouse2human <- read.delim("~/mouse2human.txt", 
                   header = TRUE, 
                   stringsAsFactors = FALSE,
                   na.strings = "")  # 将空字符串转为NA
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')

for (tis in c(unique(sc_harm$tissue), unique(sn_harm$tissue))) {
  if (tis %in% unique(sc_harm$tissue)) {
    sub <- subset(sc_harm, tissue==tis)
    add <- '_sc'
  } else {
    sub <- subset(sn_harm, tissue==tis)
    add <- '_sn'
  }
  meta <- sub@meta.data[, c('tissue','orig.ident','group','abbreviation')]
  meta$abbreviation <- sapply(meta$abbreviation, function(x) x[[1]])
  rownames(meta) <- paste0(rownames(meta), add)
  write.csv(meta, paste0('cellfm/mouse2human/meta/', tis, '_meta.csv'), quote=F)

  expr_mat <- LayerData(sub, assay= "RNA", layer = 'counts')
  colnames(expr_mat) <- paste0(colnames(expr_mat), add)
  mouse2human1 <- mouse2human %>% filter(Gene_name %in% rownames(expr_mat)) %>% filter(!is.na(Human_gene_name)) 
  mouse2human1 <- mouse2human1 %>% dplyr::select(c(Gene_name, Human_gene_name))
  mouse2human1 <- mouse2human1 %>% group_by(Gene_name) %>% dplyr::slice(1) %>% ungroup() %>% as.data.frame() 
  length(unique(mouse2human1$Human_gene_name)) # 16329
  # 找出多个小鼠ID对应一个人类ID的情况
  countdf <- mouse2human1 %>% group_by(Human_gene_name) %>% summarise(count=n(), .groups='drop')
  countdf1 <- countdf %>% filter(count>=2)
  dup_genes <- countdf1$Human_gene_name #355
  
  exp1 <- as.data.frame(expr_mat[mouse2human1$Gene_name, ]) 
  exp1$Human_gene_names <- mouse2human1$Human_gene_name
  exp_part1 <- exp1 %>% filter(!(Human_gene_names %in% dup_genes))
  rownames(exp_part1) <- exp_part1$Human_gene_names
  exp_part1 <- exp_part1[, 1:(ncol(exp_part1)-1)]
  exp_part2 <- exp1 %>% filter(Human_gene_names %in% dup_genes) %>% group_by(Human_gene_names) %>% summarise(across(where(is.numeric), sum, na.rm = TRUE), .groups = 'drop')
  exp_part2 <- as.data.frame(exp_part2)
  exp_part2 <- exp_part2 %>% column_to_rownames('Human_gene_names')
  all(colnames(exp_part1)==colnames(exp_part2))
  exp_human <- rbind(exp_part1, exp_part2)
  all(colnames(exp_human)==colnames(exp))

  build_loom(paste0('cellfm/mouse2human/loom/', tis, '.loom'), dgem = exp_human)
}






