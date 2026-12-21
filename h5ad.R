library(Seurat)
library(SCopeLoomR)
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')

for (tis in c(unique(sc_harm$tissue), unique(sn_harm$tissue))) {
  if (tis %in% unique(sc_harm$tissue)) {sub <- subset(sc_harm, tissue==tis)} else {sub <- subset(sn_harm, tissue==tis)}
  meta <- sub@meta.data[, c('tissue','nCount_RNA','nFeature_RNA','percent.mt','orig.ident','group','cluster','abbreviation')]
  meta$abbreviation <- sapply(meta$abbreviation, function(x) x[[1]])
  write.csv(meta, paste0('h5ad/meta_', tis, '.csv'), quote=F)
  expr_mat <- LayerData(sub, assay= "RNA", layer = 'count')
  expr_mat <- expr_mat[rowSums(expr_mat)>0, ]
  print(nrow(expr_mat))
  build_loom(paste0('h5ad/', tis, '.loom'), dgem = expr_mat)
}
