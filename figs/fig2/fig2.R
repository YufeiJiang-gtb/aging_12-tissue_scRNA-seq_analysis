library(ggplot2)
library(Seurat)
library(tidyverse)
library(dplyr)
library(ggplot2)
library(Matrix)
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')

## 画点图
cell_count <- sc_harm@meta.data %>% count(tissue, group, abbreviation, name = 'cellcount')
cell_total <- sc_harm@meta.data %>% count(tissue, group, name = 'totalcount') 
cell_prop <- cell_count %>% left_join(cell_total, by = c('tissue', 'group')) %>% mutate(prop = cellcount / totalcount)
cell_count1 <- sn_harm@meta.data %>% count(tissue, group, abbreviation, name = 'cellcount')
cell_total1 <- sn_harm@meta.data %>% count(tissue, group, name = 'totalcount') 
cell_prop1 <- cell_count1 %>% left_join(cell_total1, by = c('tissue', 'group')) %>% mutate(prop = cellcount / totalcount)
cell_prop <- rbind(cell_prop, cell_prop1)

draws <- list()
for (t in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')) {
  part <- filter(cell_prop, tissue == t)
  complete <- part[c('tissue', 'group', 'abbreviation', 'prop')] %>% complete(tissue, group, abbreviation, fill = list(prop = 0)) %>% as.data.frame() %>% pivot_wider(names_from = group, values_from = prop) %>% as.data.frame() %>% 
    mutate(Aged_Young = log2(Aged/Young)) %>% mutate(sEV_Aged = log2(sEV/Aged)) %>% mutate(color = ifelse(Aged_Young>0.5 & sEV_Aged<(-0.5), "#3D82D1", ifelse(Aged_Young<(-0.5) & sEV_Aged>0.5, "#A11D64", 'grey'))) %>% mutate(change = abs(Aged_Young)>0.5) %>% filter(change == TRUE) %>% filter(abbreviation != 'Unknown')
  draw <- complete %>% mutate(cluster_total = Aged + sEV + Young) %>% mutate(Aged = Aged / cluster_total) %>% mutate(Young = Young / cluster_total) %>% mutate(sEV = sEV / cluster_total)
  draws[[t]] <- draw 
}
Draw <- Reduce(rbind, draws) %>% pivot_longer(cols = c(Aged, sEV, Young), names_to = 'group', values_to = 'Percentage') %>% as.data.frame() %>% mutate(tissue_cluster=paste0(tissue, '-',abbreviation))
Draw$tissue <- factor(Draw$tissue, levels=unique(Draw$tissue))
Draw$group <- factor(Draw$group, levels = c('Young', 'Aged', 'sEV'))
Draw$color <- factor(Draw$color, levels = c('grey', "#3D82D1", "#A11D64"))
Draw$Ratio <- Draw$Percentage*100
Draw <- Draw %>% arrange(tissue) %>% group_by(tissue) %>% arrange(
    factor(color, levels = c('grey',"#3D82D1", "#A11D64")),
    .by_group = TRUE
  ) %>% ungroup()
Draw$tissue_cluster <- factor(Draw$tissue_cluster, levels=unique(Draw$tissue_cluster))

label_mapping <- list("#3D82D1" = 'Rescued', "#A11D64" = 'Rescued', 'grey' = 'Unrescued')
color_mapping <- list("#3D82D1" = "#3D82D1", "#A11D64" = "#A11D64", 'grey' = 'grey')

ggplot(Draw, aes(x = group, y = tissue_cluster, color = color)) +
  geom_point(aes(size = Ratio)) + scale_color_manual(
    values = color_mapping,  # 颜色映射
    labels = label_mapping,  # 标签映射
    guide = guide_legend(
      title = NULL,
      override.aes = list(size = 4)
    )) + scale_size(range = c(0, 8)) +
  labs(x = '', y = '', size = 'Ratio (%)') + facet_grid(tissue ~ ., scales = 'free_y', space = "free_y") + theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) 
ggsave('figs/fig2/celltype_propchange1.pdf', width = 4, height = 20)

### Neutrophil
neu1 <- subset(sc_harm, abbreviation=='Neutro')
df1 <- as.data.frame(table(neu1$group, neu1$tissue))
colnames(df1) <- c('group','tissue','num')
df11 <- as.data.frame(table(sc_harm$group, sc_harm$tissue))
colnames(df11) <- c('group','tissue','total_num')
df1 <- left_join(df1, df11, by=c('group','tissue'))
min_df <- df1 %>% group_by(tissue) %>% summarise(min=min(total_num), .groups='drop') 
df <- df1 %>% left_join(min_df, by='tissue') %>% mutate(num_draw=round(num*min/total_num))

cellinfo <- data.frame(cell=colnames(neu1), tissue=neu1$tissue, group=neu1$group)
cells1 <- c()
for (tis in c('Kidney','Lung','Spleen','Stomach')) {
  for (grp in c('Young','Aged','sEV')) {
    group_cells <- cellinfo$cell[cellinfo$tissue==tis & cellinfo$group==grp]
    number <- df$num_draw[df$group==grp & df$tissue==tis]
    set.seed(42)
    cells1 <- c(cells1, sample(group_cells, number))
  }
}
neu1 <- neu1[, cells1]
DimPlot(neu1, group.by='tissue', split.by='group', alpha=0.5, pt.size=0.1, shuffle = T, cols=c("#8572EF","#D2B9A7","#FD8FDD","#FB9200")) + theme_void()
ggsave('figs/fig2/Neutrophil.pdf', width=12, height=6)
"table(neu1$group,neu1$tissue)
        Kidney Lung Spleen Stomach
  Young      8  530    292       3
  Aged     198  867   1804      23
  sEV       31  330    206       0"

### Spleen
spleen_sub <- subset(sc_harm, tissue=='Spleen' & cluster %in% c('Proliferating erythroid progenitor', 'Proliferating neutrophil precursor', 'Myeloblast', 'Proliferating monocyte precursor'))
table(spleen_sub$group)
Spleen <- subset(sc_harm, tissue=='Spleen')
table(Spleen$group) # Young最少
set.seed(42)
young_cells <- colnames(subset(spleen_sub, group=='Young'))
aged_cells <- sample(colnames(subset(spleen_sub, group=='Aged')), round(6378/12111 * 1827))
sev_cells <- sample(colnames(subset(spleen_sub, group=='sEV')), round(6378/10482 * 167))
cells <- c(young_cells, aged_cells, sev_cells)
spleen_sub <- spleen_sub[, cells]
DimPlot(spleen_sub, group.by='cluster', split.by='group', alpha=0.5, pt.size=0.1, shuffle = T, cols=c("#98920D","#0DA68D","#80AB15","#80DA7E")) + theme_void()
ggsave('figs/fig2/spleen.pdf', width=12, height=6)
table(spleen_sub$cluster, spleen_sub$group)
"                                   
                                     Young Aged sEV
  Proliferating monocyte precursor      28  179  21
  Myeloblast                            62  184  39
  Proliferating neutrophil precursor    32  443  13
  Proliferating erythroid progenitor    94  156  29"

# Endo
endo1 <- subset(sc_harm, abbreviation=='Endo')
endo2 <- subset(sn_harm, abbreviation=='Endo')
df1 <- as.data.frame(table(endo1$group, endo1$tissue))
colnames(df1) <- c('group','tissue','num')
df11 <- as.data.frame(table(sc_harm$group, sc_harm$tissue))
colnames(df11) <- c('group','tissue','total_num')
df2 <- as.data.frame(table(endo2$group, endo2$tissue))
colnames(df2) <- c('group','tissue','num')
df21 <- as.data.frame(table(sn_harm$group, sn_harm$tissue))
colnames(df21) <- c('group','tissue','total_num')
df1 <- left_join(df1, df11, by=c('group','tissue'))
df2 <- left_join(df2, df21, by=c('group','tissue'))
min_df <- rbind(df1,df2) %>% group_by(tissue) %>% summarise(min=min(total_num), .groups='drop') 
df <- rbind(df1, df2) %>% left_join(min_df, by='tissue') %>% mutate(num_draw=round(num*min/total_num))

cellinfo1 <- data.frame(cell=colnames(endo1), tissue=endo1$tissue, group=endo1$group)
cellinfo2 <- data.frame(cell=colnames(endo2), tissue=endo2$tissue, group=endo2$group)
cellinfo <- rbind(cellinfo1, cellinfo2)
cells1 <- c()
for (tis in c('Lung','Spleen')) {
  for (grp in c('Young','Aged','sEV')) {
    group_cells <- cellinfo$cell[cellinfo$tissue==tis & cellinfo$group==grp]
    number <- df$num_draw[df$group==grp & df$tissue==tis]
    set.seed(42)
    cells1 <- c(cells1, sample(group_cells, number))
  }
}
cells2 <- c()
for (tis in c('Fat','Liver')) {
  for (grp in c('Young','Aged','sEV')) {
    group_cells <- cellinfo$cell[cellinfo$tissue==tis & cellinfo$group==grp]
    number <- df$num_draw[df$group==grp & df$tissue==tis]
    set.seed(42)
    cells2 <- c(cells2, sample(group_cells, number))
  }
}
endo1 <- endo1[, cells1]
endo2 <- endo2[, cells2]
DimPlot(endo1, group.by='tissue', split.by='group', alpha=0.5, pt.size=0.1, shuffle = T, cols=c("#D2B9A7","#FD8FDD")) + theme_void()
ggsave('figs/fig2/endo_sc.png', width=12, height=6)
table(endo1$group, endo1$tissue)
'''Lung Spleen
  Young  645     47
  Aged   348      9
  sEV    550     20'''
DimPlot(endo2, group.by='tissue', split.by='group', alpha=0.5, pt.size=0.1, shuffle = T, cols=c("#0DD0FD","#CBC5FE")) + theme_void()
ggsave('figs/fig2/endo_sn.png', width=12, height=6)
table(endo2$group, endo2$tissue)
'''    Fat Liver
  Young   99  1612
  Aged    12   620
  sEV     64  1071'''

############ 细胞比例Upset
library(UpSetR)
Draw$abbreviation <- as.character(Draw$abbreviation)
up <- as.data.frame(Draw) %>% filter(color=="#A11D64") %>% select(c(tissue, abbreviation)) %>% distinct()
ls <- list()
for (tis in unique(up$tissue)) {
  ls[[tis]] <- up$abbreviation[up$tissue==tis]
}
pdf('figs/fig2/up_upset.pdf', width=4, height=4)
upset(fromList(ls), order.by = "degree", decreasing=F, nsets=length(ls), matrix.color='#A11D64', main.bar.color='#A11D64', sets.bar.color=c('#0DD0FD',"#FD8FDD","#D2B9A7",'#CBC5FE','#88C86C'),
  mainbar.y.label = "Frequency", sets.x.label = "Rescued cell type number")
dev.off()

down <- as.data.frame(Draw) %>% filter(color=="#3D82D1") %>% select(c(tissue, abbreviation)) %>% distinct()
ls <- list()
for (tis in unique(down$tissue)) {
  ls[[tis]] <- down$abbreviation[down$tissue==tis]
}
pdf('figs/fig2/down_upset.pdf', width=4, height=5)
upset(fromList(ls), order.by = "degree", decreasing=F, nsets=length(ls), matrix.color="#3D82D1", main.bar.color="#3D82D1",
  mainbar.y.label = "Frequency", sets.x.label = "Rescued cell type number",
  sets.bar.color=c("#FD8FDD","#BD25FB","#8572EF",'#CBC5FE','#B4E5E1','#0DD0FD',"#F7C78C",'#D6EAA5',"#FB9200","#D2B9A7")
)
dev.off()