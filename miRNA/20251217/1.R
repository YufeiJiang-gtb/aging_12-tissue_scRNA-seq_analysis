library(dplyr)
library(tidyverse)
library(Seurat)

# 计算importance 的变化
tis <- 'Liver'
aged_adj <- read.csv(paste0('20251217/loom_files_tissues_downsampled/', tis, '/Aged_adj.csv'))
young_adj <- read.csv(paste0('20251217/loom_files_tissues_downsampled/', tis, '/Young_adj.csv'))
colnames(aged_adj) <- c('target', 'gene', 'aged_importance')
colnames(young_adj) <- c('target', 'gene', 'young_importance')
# 计算每个target的总重要性值
aged_total_im <- aged_adj %>% filter(aged_importance>=2.5) %>% group_by(target) %>% summarise(aged_total_importance = sum(aged_importance), .groups='drop') %>%
  arrange(desc(aged_total_importance))
young_total_im <- young_adj %>% filter(young_importance>=2.5) %>% group_by(target) %>% summarise(young_total_importance = sum(young_importance), .groups='drop') %>%
  arrange(desc(young_total_importance))
total_im <- full_join(young_total_im, aged_total_im, by = 'target')
total_im[is.na(total_im)] <- 0
total_im <- total_im %>% filter(young_total_importance>=10 | aged_total_importance>=10)

ggplot(total_im, aes(x = aged_total_importance)) +
  geom_density(fill = "#69b3a2", color = "#369c83", alpha = 0.7, linewidth = 0.8) +
  geom_rug(color = "#369c83", length = unit(0.05, "npc")) + # 添加数据点地毯线
  labs(title = "Importance Score Density Distribution",
       x = "Importance Score",
       y = "Density") +
  theme_minimal(base_size = 12)

total_im1 <- total_im
total_im1$young_total_importance <- total_im1$young_total_importance + 0.25
total_im1$aged_total_importance <- total_im1$aged_total_importance + 0.25
total_im1 <- total_im1 %>% mutate(log2FC = log2((aged_total_importance)/(young_total_importance)))

# 统计基因对应的miRNA
mirdb_pred <- read.csv('20251217/mirdb_pred.csv')
df_scaled <- read.csv('20251217/df_scaled.csv')
change_df <- df_scaled %>% select(c(miRNA, change)) %>% distinct()
mirdb_pred <- full_join(mirdb_pred, change_df, by = 'miRNA')
write.csv(mirdb_pred, '20251217/mirdb_pred.csv', row.names=F)

merged_data <- total_im1 %>%
  left_join(
    mirdb_pred %>%
      group_by(gene) %>% # 按基因分组，一个基因可能对应多个miRNA
      summarise(
        miRNAs = paste(miRNA, collapse = ", "),    # 合并多个miRNA
        changes = paste(change, collapse = ", ")   # 合并对应的change值
      ),
    by = c("target" = "gene") # 指定连接键：total_im1的target列对应mirdb_pred的gene列
  )

a <- nrow(merged_data %>% filter(log2FC>=2 & !grepl('down',changes))) # 106
b <- nrow(merged_data %>% filter(log2FC>=2)) # 213
c <- nrow(merged_data %>% filter(log2FC<=-2 & !grepl('down',changes))) # 149
d <- nrow(merged_data %>% filter(log2FC<=-2)) # 328


