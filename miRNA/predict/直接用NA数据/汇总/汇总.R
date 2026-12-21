library(dplyr)
library(ggplot2)

# 这里将targetscan_output_mouse.tsv的header删了
targetscan <- read.table('汇总/targetscan_output_mouse.tsv', header = F)
targetscan1 <- data.frame(targetscan$V1, targetscan$V2)
colnames(targetscan1) <- c('gene', 'miRNA')
targetscan1 <- distinct(targetscan1)
nrow(targetscan1) # 406815

miranda <- read.table('汇总/miranda_output_sort.tsv', header = F)
miranda1 <- data.frame(miranda$V2, miranda$V1)
colnames(miranda1) <- c('gene', 'miRNA')
miranda1 <- distinct(miranda1)
nrow(miranda1) # 99194

rnahybrid1 <- read.table('汇总/rnahybrid_output_sort.tsv', header = F)
colnames(rnahybrid1) <- c('gene', 'miRNA')
rnahybrid1 <- distinct(rnahybrid1)
nrow(rnahybrid1) # 491290

# 取交集
all_targets <- list()
for (rna in unique(targetscan1$miRNA)){
    ts_targets <- targetscan1[['gene']][targetscan1$miRNA == rna]
    mr_targets <- miranda1[['gene']][miranda1$miRNA == rna]
    rh_targets <- rnahybrid1[['gene']][rnahybrid1$miRNA == rna]
    targets <- intersect(intersect(ts_targets, mr_targets), rh_targets)
    print(paste0(rna, ' ', length(targets), ' targets'))
    all_targets[[rna]] <- targets
}
saveRDS(all_targets, '汇总/all_targets_ensembl.rds')

# 转ID (本地)

# 汇总靶基因次数
targets_list <- readRDS('汇总/targets_list.rds')
age_mirna <- c('mmu-miR-6953-3p',
'mmu-miR-7658-3p',
'mmu-miR-29a-5p',
'mmu-miR-7649-3p',
'mmu-miR-351-3p',
'mmu-miR-138-2-3p',
'mmu-miR-5107-5p',
'mmu-miR-3535',
'mmu-miR-1968-5p',
'mmu-miR-7036b-3p',
'mmu-miR-6395',
'mmu-miR-3473d',
'mmu-miR-466g',
'mmu-miR-702-3p',
'mmu-miR-330-3p',
'mmu-miR-1941-5p',
'mmu-miR-6948-3p',
'mmu-miR-338-5p',
'mmu-miR-490-5p',
'mmu-miR-101b-3p',
'mmu-miR-672-5p',
'mmu-miR-1843a-5p',
'mmu-miR-28a-5p',
'mmu-miR-29c-3p',
'mmu-miR-196b-5p',
'mmu-miR-3473e',
'mmu-miR-3473b',
'mmu-miR-23b-3p',
'mmu-miR-29a-3p',
'mmu-miR-34a-5p',
'mmu-miR-326-3p',
'mmu-miR-27b-3p')
age_rna_target_list <- list()
for (rna in age_mirna) {
  targets <- targets_list[[rna]]
  for (target in targets) {
    if (!target %in% names(age_rna_target_list)) {age_rna_target_list[[target]] <- character(0)}
    age_rna_target_list[[target]] <- c(age_rna_target_list[[target]], rna)
  }
} 
age_rna_target_df <- data.frame(target = names(age_rna_target_list),
  miRNA_count = sapply(age_rna_target_list, length), miRNA = sapply(age_rna_target_list, function(x) paste(x, collapse = ', ')),
  stringsAsFactors = FALSE)
age_rna_target_df$group <- 'Aged'

young_mirna <- c('mmu-miR-7a-5p',
'mmu-let-7f-5p',
'mmu-miR-149-5p',
'mmu-let-7e-5p',
'mmu-miR-144-3p',
'mmu-miR-486a-3p',
'mmu-miR-1983',
'mmu-miR-615-3p',
'mmu-miR-211-5p',
'mmu-miR-199a-3p',
'mmu-miR-135b-5p',
'mmu-miR-8114',
'mmu-miR-127-3p',
'mmu-miR-195a-5p',
'mmu-miR-455-3p',
'mmu-miR-379-5p',
'mmu-miR-26b-3p',
'mmu-miR-5106',
'mmu-miR-296-5p',
'mmu-miR-431-5p',
'mmu-miR-8109',
'mmu-miR-214-3p',
'mmu-miR-5119',
'mmu-miR-409-3p',
'mmu-miR-5134-5p',
'mmu-miR-30c-1-3p',
'mmu-miR-329-3p',
'mmu-miR-294-5p',
'mmu-miR-298-5p',
'mmu-miR-455-5p',
'mmu-miR-668-3p',
'mmu-miR-295-5p',
'mmu-miR-293-5p',
'mmu-miR-290a-3p',
'mmu-miR-124-3p',
'mmu-miR-291a-5p',
'mmu-miR-291a-3p',
'mmu-miR-290a-5p',
'mmu-miR-292a-5p',
'mmu-miR-294-3p',
'mmu-miR-295-3p',
'mmu-miR-293-3p',
'mmu-miR-292a-3p')
young_rna_target_list <- list()
for (rna in young_mirna) {
  targets <- targets_list[[rna]]
  for (target in targets) {
    if (!target %in% names(young_rna_target_list)) {young_rna_target_list[[target]] <- character(0)}
    young_rna_target_list[[target]] <- c(young_rna_target_list[[target]], rna)
  }
} 
young_rna_target_df <- data.frame(target = names(young_rna_target_list),
  miRNA_count = sapply(young_rna_target_list, length), miRNA = sapply(young_rna_target_list, function(x) paste(x, collapse = ', ')),
  stringsAsFactors = FALSE)
young_rna_target_df$group <- 'Young'

target_rna_df <- rbind(age_rna_target_df, young_rna_target_df)
saveRDS(target_rna_df, '汇总/target_rna_df.rds')

# young 相对于 aged 独有的 targets
target_rna_df <- readRDS('汇总/target_rna_df.rds')
young_target_rna_df <- target_rna_df %>% filter(group == 'Young')
aged_target_rna_df <- target_rna_df %>% filter(group == 'Aged')
young_specific <- setdiff(young_target_rna_df$target, aged_target_rna_df$target) # 1782个
length(young_target_rna_df$target) # 13133

# 找拐点 拐点：> 10，但不好用
young_freq <- as.data.frame(table(young_target_rna_df$miRNA_count))
colnames(young_freq) <- c('freq', 'counts')
ggplot(young_freq, aes(x = freq, y = counts)) + geom_col(fill = '#A9DF99') +
  labs(x = 'miRNA number', y = 'Target counts') + theme_classic()
ggsave('汇总/figs/young_freq.pdf', width = 6, height = 4)

aged_freq <- as.data.frame(table(aged_target_rna_df$miRNA_count))
colnames(aged_freq) <- c('freq', 'counts')
ggplot(aged_freq, aes(x = freq, y = counts)) + geom_col(fill = '#FD9796') +
  labs(x = 'miRNA number', y = 'Target counts') + theme_classic()
ggsave('汇总/figs/aged_freq.pdf', width = 6, height = 4)

Freq <- as.data.frame(table(target_rna_df$miRNA_count))
colnames(Freq) <- c('freq', 'counts')
ggplot(Freq, aes(x = freq, y = counts)) + geom_col(fill = "#3D82D1") +
  labs(x = 'miRNA number', y = 'Target counts') + theme_classic()
ggsave('汇总/figs/all_freq.pdf', width = 6, height = 4)

# 对于Young和Aged共有的靶基因，选Young至少是Aged 5倍的靶基因
young_higher <- c()
for (gene in intersect(young_target_rna_df$target, aged_target_rna_df$target)) {
  young_rna_num <- young_target_rna_df[['miRNA_count']][young_target_rna_df$target == gene]
  aged_rna_num <- aged_target_rna_df[['miRNA_count']][aged_target_rna_df$target == gene]
  if (young_rna_num >= aged_rna_num*5) {young_higher <- c(young_higher, gene)}
}
length(young_higher) # 81
young_targets_higher <- c(young_specific, young_higher)
saveRDS(young_targets_higher, '汇总/young_targets_higher.rds')
