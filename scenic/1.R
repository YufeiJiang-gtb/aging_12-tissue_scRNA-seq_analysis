library(dplyr)
library(tidyverse)
library(Seurat)
library(Matrix)
library(SCopeLoomR)
library(AUCell)
sc_harm <- readRDS('/home/MF21300020/single_cell/aging/sc_harm.rds')
sn_harm <- readRDS('/home/MF21300020/single_cell/aging/sn_harm.rds')

seurat_to_loom <- function(seu, loom_folder, file_name) {
    expr_mat <- LayerData(seu, assay= "RNA", layer = 'count')
    build_loom(paste0(loom_folder, file_name, '.loom'), dgem = expr_mat)
    loom <- open_loom(paste0(loom_folder, file_name, '.loom'), mode = "r+")
    add_col_attr(loom = loom, key = "cluster", value = seu@meta.data$cluster)
    close_loom(loom)
}
for (tis in unique(sn_harm$tissue)) {
  sub <- subset(sn_harm, tissue==tis & cluster != 'Unknown') 
  cell_num <- ncol(sub)
  expr_mat <- LayerData(sub, assay='RNA', layer='counts')
  if (cell_num > 30000) {
    prop <- 30000/cell_num
    selected_cells <- c()
    cell_groups <- split(colnames(sub), sub@meta.data$cluster)
    for (ct in names(cell_groups)) {
      cells <- sample(cell_groups[[ct]], size=round(prop*length(cell_groups[[ct]])))
      selected_cells <- c(selected_cells, cells)
    }
    expr_mat <- expr_mat[, selected_cells]
    cell_num <- length(selected_cells)
  }
  expr_mat <- expr_mat[Matrix::rowSums(expr_mat>0) > round(0.001*cell_num),]
  sub <- sub[rownames(expr_mat), colnames(expr_mat)]
  seurat_to_loom(sub, 'scenic/loom_files/', tis)
}

#cd single_cell/aging/scenic
tis <- 'Liver'
pyscenic_loom <- open_loom(paste0("aucell_loom/", tis, '_1.loom'), mode = "r+")
regulonsAUC <- get_col_attr_by_key(pyscenic_loom, 'RegulonsAUC')
cellID <- get_col_attr_by_key(pyscenic_loom, "CellID")
rownames(regulonsAUC) <- cellID
colnames(regulonsAUC) <- gsub("\\(\\+\\)", "", colnames(regulonsAUC))  # 去除 "(+)" 后缀
close_loom(pyscenic_loom)

# 找除0外的最小值，作为后面计算log2时加的小正数的参考
min_non_zero <- min(regulonsAUC[regulonsAUC>0]) # 5.377848e-06

# 计算阈值并标记激活细胞
cells_AUCellThresholds <- AUCell_exploreThresholds(
  t(regulonsAUC),                # AUC矩阵
  assignCells = TRUE,        # 返回二值化标记
  plotHist = F,          # 禁用直方图（批量分析时提速）
  nCores = 20                # 并行计算
)
saveRDS(cells_AUCellThresholds, paste0('cells_AUCellThresholds/', tis, '_cells_AUCellThresholds.rds'))
cells_AUCellThresholds <- readRDS(paste0('cells_AUCellThresholds/', tis, '_cells_AUCellThresholds.rds'))
# 二值化
regulonsCells <- getAssignments(cells_AUCellThresholds) # 被标记激活的细胞
library(reshape2)
regulonActivity <- melt(regulonsCells)  # 转换为长格式数据框
binaryRegulonActivity <- table(regulonActivity[,1], regulonActivity[,2])
class(binaryRegulonActivity) <- "matrix"  # 确保类型为矩阵

# 先比较两组的激活比例是否有显著差异，再看激活强度差异
sub_seu <- subset(sc_harm, tissue==tis)
young <- subset(sub_seu, group=='Young')
aged <- subset(sub_seu, group=='Aged')
sev <- subset(sub_seu, group=='sEV')
celltypes <- intersect(intersect(unique(young$cluster), unique(aged$cluster)), unique(sev$cluster))
tissue_result <- list()
for (ct in celltypes) {
  cat(ct, '\n') 
  subct <- subset(sub_seu, cluster==ct)
  cells <- intersect(colnames(subct), rownames(binaryRegulonActivity))
  if (length(cells)==0) {next}
  subct <- subct[, cells]
  regulonsAUC1 <- regulonsAUC[cells, ]
  binaryRegulonActivity1 <- binaryRegulonActivity[cells, ]
  
  cell_info <- data.frame(cell = colnames(subct), group = subct$group) # 提取细胞名和分组
  # 计算每个组中每个TF的激活比例
  groups <- unique(cell_info$group)
  activation_proportions <- list()
  for (group in groups) {
    cells_in_group <- cell_info$cell[cell_info$group == group]
    group_binary <- binaryRegulonActivity1[cells_in_group, , drop = FALSE]
    proportions <- colMeans(group_binary)
    activation_proportions[[group]] <- proportions
  }
  # 找出至少在1组中激活比例>0.1的TF
  proportions_matrix <- do.call(cbind, activation_proportions)
  colnames(proportions_matrix) <- groups
  group_pairs <- list(c('Aged','Young'), c('sEV','Aged'))  # 所有两两组合
  all_results <- list() # 创建一个空列表来存储所有比较结果
  for (pair in group_pairs) {
    group1 <- pair[1]
    group2 <- pair[2]    
    cells_group1 <- cell_info$cell[cell_info$group == group1]
    cells_group2 <- cell_info$cell[cell_info$group == group2]
    proportions_matrix1 <- proportions_matrix[, c(group1, group2)]
    tf_to_keep <- apply(proportions_matrix1, 1, function(x) any(x > 0.1))
    auc_group1 <- regulonsAUC1[cells_group1, names(tf_to_keep[tf_to_keep==T]), drop = FALSE]
    auc_group2 <- regulonsAUC1[cells_group2, names(tf_to_keep[tf_to_keep==T]), drop = FALSE]
    bi_group1 <- as.data.frame(binaryRegulonActivity1[cells_group1, tf_to_keep, drop = FALSE])
    bi_group2 <- as.data.frame(binaryRegulonActivity1[cells_group2, tf_to_keep, drop = FALSE])
    # 对每个TF进行fisher、Wilcoxon检验
    results <- data.frame(TF = colnames(auc_group1), pct1 = NA, pct2 = NA, pcFC = NA, pc_p = NA, pc_padj = NA, 
      avg_auc1 = NA, #激活的细胞的平均AUC
      avg_auc2 = NA, auc_log2FC = NA, auc_p = NA, auc_padj = NA, stringsAsFactors = FALSE)
    for (i in 1:ncol(auc_group1)) {
        tf_name <- colnames(auc_group1)[i]
        subprop <- proportions_matrix1[tf_name, ]
        results$pct1[i] <- subprop[[group1]]
        results$pct2[i] <- subprop[[group2]]
        results$pcFC[i] <- (results$pct1[i]+1e-6)/(results$pct2[i]+1e-6)
        values1 <- bi_group1[, i]
        values2 <- bi_group2[, i]
        a <- sum(values1==1)
        b <- sum(values1==0)
        c <- sum(values2==1)
        d <- sum(values2==0)
        contingency_table <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)
        test_result <- fisher.test(contingency_table)
        results$pc_p[[i]] <- test_result$p.value
        # 找出激活的细胞
        active_group1 <- rownames(bi_group1)[which(values1==1)]
        active_group2 <- rownames(bi_group2)[which(values2==1)]
        values1 <- auc_group1[active_group1, i]
        values2 <- auc_group2[active_group2, i]
        results$avg_auc1[[i]] <- ifelse(length(active_group1)>0, mean(values1), 0)
        results$avg_auc2[[i]] <- ifelse(length(active_group2)>0, mean(values2), 0)
        if (length(active_group1)>0 & length(active_group2)>0) {
          test_result <- wilcox.test(values1, values2)
          results$auc_p[i] <- test_result$p.value
          results$auc_log2FC[i] <- log2(mean(values1) / mean(values2))
        } else {
          results$auc_p[i] <- NA
          results$auc_log2FC[i] <- log2((mean(values1)+1e-6) / (mean(values2)+1e-6))}
    }
    results$pc_padj <- p.adjust(results$pc_p, method = "BH")
    results$auc_padj <- p.adjust(results$auc_p, method = "BH")
    results <- results[order(results$pc_p), ] # 按p值排序
    comparison_name <- paste0(group1, "_vs_", group2)
    all_results[[comparison_name]] <- results # 保存结果
  }
  tissue_result[[ct]] <- all_results
}
saveRDS(tissue_result, paste0('tissue_result/', tis, '_scenic_table.rds'))

tissue_all <- list() # 太长了，手动依次执行
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  pyscenic_loom <- open_loom(paste0("aucell_loom/", tis, '_1.loom'), mode = "r+")
  regulonsAUC <- get_col_attr_by_key(pyscenic_loom, 'RegulonsAUC')
  cellID <- get_col_attr_by_key(pyscenic_loom, "CellID")
  rownames(regulonsAUC) <- cellID
  colnames(regulonsAUC) <- gsub("\\(\\+\\)", "", colnames(regulonsAUC))  # 去除 "(+)" 后缀
  close_loom(pyscenic_loom)

  cells_AUCellThresholds <- readRDS(paste0('/home/MF21300020/single_cell/aging/scenic/cells_AUCellThresholds/', tis, '_cells_AUCellThresholds.rds'))
  # 二值化
  regulonsCells <- getAssignments(cells_AUCellThresholds) # 被标记激活的细胞
  library(reshape2)
  regulonActivity <- melt(regulonsCells)  # 转换为长格式数据框
  binaryRegulonActivity <- table(regulonActivity[,1], regulonActivity[,2])
  class(binaryRegulonActivity) <- "matrix"  # 确保类型为矩阵
  
  # 先比较两组的激活比例是否有显著差异，再看激活强度差异
  if (tis %in% c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus')) {sub_seu <- subset(sc_harm, tissue==tis)} else {sub_seu <- subset(sn_harm, tissue==tis)}
  young <- subset(sub_seu, group=='Young')
  aged <- subset(sub_seu, group=='Aged')
  sev <- subset(sub_seu, group=='sEV')

  cells <- intersect(colnames(sub_seu), rownames(binaryRegulonActivity))
  sub_seu <- sub_seu[, cells]
  regulonsAUC1 <- regulonsAUC[cells, ]
  binaryRegulonActivity1 <- binaryRegulonActivity[cells, ]
  
  cell_info <- data.frame(cell = colnames(sub_seu), group = sub_seu$group) # 提取细胞名和分组
  # 计算每个组中每个TF的激活比例
  groups <- unique(cell_info$group)
  activation_proportions <- list()
  for (group in groups) {
    cells_in_group <- cell_info$cell[cell_info$group == group]
    group_binary <- binaryRegulonActivity1[cells_in_group, , drop = FALSE]
    proportions <- colMeans(group_binary)
    activation_proportions[[group]] <- proportions
  }
  # 找出至少在1组中激活比例>0.05的TF
  proportions_matrix <- do.call(cbind, activation_proportions)
  colnames(proportions_matrix) <- groups
  group_pairs <- list(c('Aged','Young'), c('sEV','Aged'))  # 所有两两组合
  all_results <- list() # 创建一个空列表来存储所有比较结果
  for (pair in group_pairs) {
    group1 <- pair[1]
    group2 <- pair[2]    
    cells_group1 <- cell_info$cell[cell_info$group == group1]
    cells_group2 <- cell_info$cell[cell_info$group == group2]
    proportions_matrix1 <- proportions_matrix[, c(group1, group2)]
    tf_to_keep <- apply(proportions_matrix1, 1, function(x) any(x > 0.05))
    auc_group1 <- regulonsAUC1[cells_group1, names(tf_to_keep[tf_to_keep==T]), drop = FALSE]
    auc_group2 <- regulonsAUC1[cells_group2, names(tf_to_keep[tf_to_keep==T]), drop = FALSE]
    bi_group1 <- as.data.frame(binaryRegulonActivity1[cells_group1, tf_to_keep, drop = FALSE])
    bi_group2 <- as.data.frame(binaryRegulonActivity1[cells_group2, tf_to_keep, drop = FALSE])
    # 对每个TF进行fisher、Wilcoxon检验
    results <- data.frame(TF = colnames(auc_group1), pct1 = NA, pct2 = NA, pcFC = NA, pc_p = NA, pc_padj = NA, 
      avg_auc1 = NA, #激活的细胞的平均AUC
      avg_auc2 = NA, auc_log2FC = NA, auc_p = NA, auc_padj = NA, stringsAsFactors = FALSE)
    for (i in 1:ncol(auc_group1)) {
        tf_name <- colnames(auc_group1)[i]
        subprop <- proportions_matrix1[tf_name, ]
        results$pct1[i] <- subprop[[group1]]
        results$pct2[i] <- subprop[[group2]]
        results$pcFC[i] <- (results$pct1[i]+1e-6)/(results$pct2[i]+1e-6)
        values1 <- bi_group1[, i]
        values2 <- bi_group2[, i]
        a <- sum(values1==1)
        b <- sum(values1==0)
        c <- sum(values2==1)
        d <- sum(values2==0)
        contingency_table <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)
        test_result <- fisher.test(contingency_table)
        results$pc_p[[i]] <- test_result$p.value
        # 找出激活的细胞
        active_group1 <- rownames(bi_group1)[which(values1==1)]
        active_group2 <- rownames(bi_group2)[which(values2==1)]
        values1 <- auc_group1[active_group1, i]
        values2 <- auc_group2[active_group2, i]
        results$avg_auc1[[i]] <- ifelse(length(active_group1)>0, mean(values1), 0)
        results$avg_auc2[[i]] <- ifelse(length(active_group2)>0, mean(values2), 0)
        if (length(active_group1)>0 & length(active_group2)>0) {
          test_result <- wilcox.test(values1, values2)
          results$auc_p[i] <- test_result$p.value
          results$auc_log2FC[i] <- log2(mean(values1) / mean(values2))
        } else {
          results$auc_p[i] <- NA
          results$auc_log2FC[i] <- log2((mean(values1)+1e-6) / (mean(values2)+1e-6))}
    }
    results$pc_padj <- p.adjust(results$pc_p, method = "BH")
    results$auc_padj <- p.adjust(results$auc_p, method = "BH")
    results <- results[order(results$pc_p), ] # 按p值排序
    comparison_name <- paste0(group1, "_vs_", group2)
    all_results[[comparison_name]] <- results # 保存结果
  }
  tissue_all[[tis]] <- all_results
}
saveRDS(tissue_all, 'tissue_result/tissue_all.rds')
