library(dplyr)

############## 取交集
# 这里将targetscan_output_mouse.tsv的header删了
targetscan <- read.table('汇总/targetscan_output_mouse.tsv', header = F)
targetscan1 <- data.frame(targetscan$V1, targetscan$V2)
colnames(targetscan1) <- c('gene', 'miRNA')
targetscan1 <- distinct(targetscan1)
length(unique(targetscan1$gene)) # 20305

miranda <- read.table('汇总/miranda_output_sort.tsv', header = F)
miranda1 <- data.frame(miranda$V2, miranda$V1)
colnames(miranda1) <- c('gene', 'miRNA')
miranda1 <- distinct(miranda1)
length(unique(miranda1$gene)) # 17072

rnahybrid <- read.table('汇总/rnahybrid_output_sort.tsv', header = F)
colnames(rnahybrid) <- c('gene', 'miRNA', 'mfe')
# 保留mfe最大的
rnahybrid1 <- rnahybrid %>% group_by(gene, miRNA) %>% summarise(mfe = max(mfe), .groups='drop') 
length(unique(rnahybrid1$gene)) # 20141

intersect_df <- inner_join(targetscan1, rnahybrid1, by = c('gene', 'miRNA'))
intersect_df <- inner_join(miranda1, intersect_df, by = c('gene', 'miRNA'))
saveRDS(intersect_df, '汇总/20251217/ensembl-miRNA-mfe.rds')
length(unique(intersect_df$gene)) # 14483
length(unique(intersect_df$miRNA)) # 59
