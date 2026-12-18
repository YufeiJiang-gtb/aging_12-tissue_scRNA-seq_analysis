library(tidyverse)
library(dplyr)
library(ggrepel)

tf_all <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  tissue_result <- readRDS(paste0('scenic/tissue_result/', tis, '_scenic_table.rds'))
  for(ct in names(tissue_result)) {
    ct_result <- tissue_result[[ct]]
    for (pair in names(ct_result)) {
        sub <- ct_result[[pair]] %>% mutate(tissue=tis, celltype=ct, comparison=pair)
        tf_all <- rbind(tf_all, sub)
    }
  }
}
tf_all <- tf_all %>% filter(pc_padj<0.05 & (pcFC<0.84 | pcFC>1.19)) %>% mutate(tis_ct=paste0(tissue, '_', celltype))

tf_rescue <- data.frame()
for (tf in unique(tf_all$TF)) {
  subtfAY <- tf_all %>% filter(TF==tf & comparison=='Aged_vs_Young')
  subtfEA <- tf_all %>% filter(TF==tf & comparison=='sEV_vs_Aged')
  AYup <- subtfAY %>% filter(pcFC>1)
  AYdown <- subtfAY %>% filter(pcFC<1)
  EAup <- subtfEA %>% filter(pcFC>1)
  EAdown <- subtfEA %>% filter(pcFC<1)
  rescue_down <- subtfAY %>% filter(tis_ct %in% intersect(AYup$tis_ct, EAdown$tis_ct)) %>% select(c(TF, tissue, celltype)) %>% mutate(direction='down')
  rescue_up <- subtfAY %>% filter(tis_ct %in% intersect(AYdown$tis_ct, EAup$tis_ct)) %>% select(c(TF, tissue, celltype)) %>% mutate(direction='up')
  tf_rescue <- rbind(tf_rescue, rescue_up, rescue_down)
} # Proliferating cell只有Lung的

jian <- list("Stem cell"='Stem', 'Goblet cell'='Goblet', 'Transient-amplifying cell'='TA', 'Enterocyte'='Entero', 'Progenitor cell'='Progenitor', 'Enteroendocrine cell'='EEC', 'Tuft cell'='Tuft',
  'Proximal tubule cell'='PT', 'Distal tubule cell'='DT', 'Podocyte'='Podo', 'Collecting duct principal cell'='CD-PC', 
  'Alveolar macrophage'='AM', 'Alveolar cell'='Alveolar', 'Ciliated cell'='Ciliated', 'Lipofibroblast'='LipoFib',
  'Proliferating monocyte precursor'='P-Mono', 'Myeloblast'='Myeloblast', 'Erythroid cell'='Erythroid', 'Proliferating neutrophil precursor'='P-Neutro', 'Proliferating erythroid progenitor'='P-Ery',
  'Parietal cell'='Parietal', 'Neck cell'='Neck', 'Chief cell'='Chief', 'Proliferating isthmus cell'='Isthmus', 'Endocrine cell'='Endocrine', 'Foveolar cell'='Foveolar', 'Mast cell'='Mast', 'ILC'='ILC',
  'Round spermatid'='RS', 'Spermatocyte'='SPC', 'Spermatogonia'='SPG', 'Elongating spermatid'='ES', 'Sertoli cell'='Sertoli',
  'Thymocyte'='Thymo', 'Proliferating thymocyte'='P-Thymo', 'NKT cell'='NKT', 'Proliferating T cell'='P-TC', 'Neuron-associated cell'='NAC',
  'Endocardial cell'='Endocardial', 'Cardiomyocyte'='Cardiomyo', 'Pericyte'='Peri', 'Epicardial cell'='Epicardial',
  'DG neuron'='DG', 'CA neuron'='CA', 'Microglia'='Microglia', 'Excitatory/inhibitory neuron'='E/I-Neuron', 'Interneuron'='Interneuron', 'Astrocyte'='Astro', 'Oligodendrocyte'='Oligo', 'OPC'='OPC',
  'Hepatocyte'='Hepato', 'Hepatic stellate cell'='HSC', 'Kupffer cell'='Kupffer', 'Monocyte-derived macrophage'='MD-Macro',
  'Myofiber'='Myofib', 'Smooth muscle cell'='SMC', 'T cell'='TC', 'Macrophage'='Macro', 'Plasma cell'='Plasma', 'Dendritic cell'='DC', 'B cell'='BC', 'Endothelial cell'='Endo', 'Stromal cell'='Stromal',
  'Neutrophil'='Neutro', 'Proliferating cell'='PC', 'Monocyte'='Mono', 'NK cell'='NK', 'Proliferating B cell'='P-BC', 'Adipocyte'='Adipo', 'FAP/Fibroblast'='FAP/Fib', 'Unknown'='Unknown', 'Fibroblast'='FAP/Fib', 'FAP'='FAP/Fib')
tf_rescue <- tf_rescue %>% mutate(abb = sapply(celltype, function(x) jian[[x]]))

library(stringr)
# 定义函数：传入 TF 和 TargetGenes 字符串，返回包含 TF、Gene 和 Score 的数据框
parse_target_info <- function(tf, s) {
  # 正则表达式解释：  # \\( 匹配左括号 #'([^']+)' 捕获单引号内的基因名称 # ,\\s* 匹配逗号及其后可能的空格  # ([0-9\\.eE+-]+) 捕获数字（支持小数和科学计数法） # \\) 匹配右括号  
  pattern <- "\\('([^']+)',\\s*([0-9\\.eE+-]+)\\)"
  matches <- str_match_all(s, pattern)[[1]]
  if(nrow(matches) == 0) return(data.frame(TF = character(), Gene = character(), Score = numeric()))
  # 构造数据框，每个匹配对应一行  
  data.frame(TF = rep(tf, nrow(matches)), Gene = matches[,2], Score = as.numeric(matches[,3]), stringsAsFactors = FALSE)
}

tf_genes_score <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  reg <- read.csv(paste0('scenic/reg/', tis, '_reg.csv'))
  row1 <- as.character(reg[1, ])
  row2 <- as.character(reg[2, ])
  new_names <- ifelse(nchar(row1) > 0, row1, row2)
  # 将新的列名赋值给数据框
  colnames(reg) <- new_names
  # 删除前两行
  reg <- reg[-c(1,2), ]
  # 对 reg 数据框的每一行进行解析，并合并所有结果
  TF_Genes_score <- do.call(rbind, lapply(seq_len(nrow(reg)), function(i) {parse_target_info(reg$TF[i], reg$TargetGenes[i])})) %>% filter(TF %in% tf_rescue_num$TF)
  TF_Genes_score = unique(TF_Genes_score) %>% mutate(tissue=tis) # 删除重复行
  tf_genes_score <- rbind(tf_genes_score, TF_Genes_score)
}
write.csv(tf_genes_score, 'figs/fig4/tf_genes_score.csv', row.names=F)
tf_genes_score <- read.csv('figs/fig4/tf_genes_score.csv')

# 看一下同一TF在同一组织中是否在不同细胞类型中有不同变化方向
df <- tf_rescue %>% group_by(TF,tissue) %>% summarise(direction_num = length(unique(direction)), .groups='drop') #有
deg_celltypes_AY <- readRDS('DEG/celltype/deg_celltypes_AY.rds') %>% filter(abs(avg_log2FC)>0.25 & p_val_adj<0.05)
deg_celltypes_EA <- readRDS('DEG/celltype/deg_celltypes_EA.rds') %>% filter(abs(avg_log2FC)>0.25 & p_val_adj<0.05)
get_DEG <- function(tf, tis, ct, direc) {
  targets <- tf_genes_score$Gene[tf_genes_score$TF==tf & tf_genes_score$tissue==tis]
  if (direc=='up') {
    AYdown <- (deg_celltypes_AY %>% filter(avg_log2FC<0 & tissue==tis & celltype==ct))$gene
    EAup <- (deg_celltypes_EA %>% filter(avg_log2FC>0 & tissue==tis & celltype==ct))$gene
    rescued_up_genes <- intersect(AYdown, EAup)
    return(intersect(rescued_up_genes, targets))
  }
  else {
    AYup <- (deg_celltypes_AY %>% filter(avg_log2FC>0 & tissue==tis & celltype==ct))$gene
    EAdown <- (deg_celltypes_EA %>% filter(avg_log2FC<0 & tissue==tis & celltype==ct))$gene
    rescued_down_genes <- intersect(AYup, EAdown)
    return(intersect(rescued_down_genes, targets))
  }
}
tf_rescue$DEG <- sapply(1:nrow(tf_rescue), function(i) get_DEG(tf_rescue$TF[i], tf_rescue$tissue[i], tf_rescue$celltype[i], tf_rescue$direction[i]))
tf_rescue$DEGnum <- sapply(1:nrow(tf_rescue), function(i) length(tf_rescue$DEG[i][[1]]))
saveRDS(tf_rescue, 'figs/fig4/tf_rescue.rds')
tf_rescue <- readRDS('figs/fig4/tf_rescue.rds')

tf_rescue <- tf_rescue %>% mutate(lineage=case_when(abb %in% c("Stem","Goblet","TA","Entero","Progenitor",'EEC','Tuft','PT','DT','Podo','CD-PC','Alveolar','Ciliated',
  'Parietal','Neck','Chief','Isthmus','Endocrine','Foveolar','Hepato','Sertoli','Epicardial') ~ 'Epithelial',
  abb %in% c('TC','Macro','Plasma','DC','BC','Neutro','Mono','AM','NK','P-BC','P-Mono','Myeloblast','P-Neutro','Mast','ILC','Thymo','P-Thymo','NKT','P-TC','Kupffer','MD-Macro','PC') ~ 'Immune',
  abb %in% c('FAP/Fib','Stromal','LipoFib','Adipo','Cardiomyo','Peri','HSC','Myofib','SMC') ~ 'Mesenchymal',
  abb %in% c('RS','SPC','SPG','ES') ~ 'Germ',
  abb %in% c('DG','CA','E/I-Neuron','Interneuron') ~ 'Neural',
  abb %in% c('Microglia','Astro','Oligo','OPC') ~ 'Glia',
  abb %in% c('Endo','Erythroid','P-Ery','NAC','Endocardial') ~ 'Endothelial',
  TRUE ~ 'Unknown')) # 这里的PC只有Lung中显著，故划到immune里；本来是在other里;由于Other里只有Endo故改为endothelial
tf_rescue_num <- tf_rescue %>% filter(DEGnum>0) %>% group_by(TF, lineage, direction) %>% summarise(celltype_num=n(), DEGnum=sum(DEGnum), .groups='drop')
tf_rescue_num_wide <- tf_rescue_num %>%
  group_by(TF, direction) %>%
  mutate(
    total_celltype_num = sum(celltype_num),
    total_DEGnum = sum(DEGnum)
  ) %>%
  ungroup() %>%
  pivot_wider(
    id_cols = c(TF, direction, total_celltype_num, total_DEGnum),
    names_from = lineage,
    values_from = celltype_num,
    values_fill = 0,
    values_fn = sum  # 如果同一个TF+direction+tissue有多行，则求和
  )
library(PieGlyph)
# 准备数据：将down方向的target_num转换为负值
tf_rescue_num_wide <- tf_rescue_num_wide %>% mutate(total_celltype_num_plot = ifelse(direction=='up', total_celltype_num, -total_celltype_num))
tf_to_label_up <- c('Fos','Hes1','Klf4','Thrb','Zfp462') 
tf_to_label_down <- c('Ltf','Cebpb','Jun','Spi1','Cebpd','E2f8','Fli1')
label_df <- tf_rescue_num_wide %>% filter((TF %in% tf_to_label_up & direction=='up') | (TF %in% tf_to_label_down & direction=='down'))

# 绘制图形
lncols <- c("#E48FB9","#EF8522","#B0C30C","#A06098","#EADF00")
names(lncols) <- c('Immune','Epithelial','Mesenchymal','Neural','Endothelial')
ggplot(tf_rescue_num_wide, aes(x = total_celltype_num_plot, y = total_DEGnum)) +
  # 添加垂直线在x=0处
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", size = 0.5) +
  # 添加点，大小映射到celltype_num，颜色映射到target_num_abs
  geom_pie_glyph(slices = c('Immune','Epithelial','Mesenchymal','Neural','Endothelial'), aes(radius=total_celltype_num), color='grey90') +
  scale_fill_manual(name='Cell type cluster', values=lncols) +
  # 设置点的尺寸范围
  scale_radius_continuous(
    name = "Number of celltypes", range=(c(0.15,0.45)), breaks=seq(1,10,2)
  ) +
  scale_y_continuous(
    name = "Number of rescued target genes", breaks=seq(0,600,100), sec.axis = sec_axis(~., breaks=seq(0,600,100))
  ) +
  scale_x_continuous(
    name = "Number of cell types", breaks=seq(-10, 10, 2), limits=(c(-10,10))
  ) +
  geom_text_repel(label_df, mapping=aes(label=TF), fontface='italic') +
  theme_classic()
ggsave('figs/fig4/TF_num.pdf', height=4, width=6)

# network
up_genes <- c('Sltm','Cat','Sod1','Cd36','Lmna','Gstp1','Rps27rt','Map7','Rpl35')
down_genes <- c('Fkbp5','Gda','Lyz2','S100a8','Ighg1','Wfdc17','Ngp','Retnlg','S100a9')
tf_rescue1 <- tf_rescue %>% filter(DEGnum>0)
upnodes <- data.frame()
for (gene in up_genes) {
  sub <- tf_rescue1[sapply(tf_rescue1$DEG, function(x) gene %in% x), ] %>% filter(direction=='up')
  df <- data.frame(TF=unique(sub$TF), gene=rep(gene, length(unique(sub$TF))))
  upnodes <- rbind(upnodes, df)
}
downnodes <- data.frame()
for (gene in down_genes) {
  sub <- tf_rescue1[sapply(tf_rescue1$DEG, function(x) gene %in% x), ] %>% filter(direction=='down')
  df <- data.frame(TF=unique(sub$TF), gene=rep(gene, length(unique(sub$TF))))
  downnodes <- rbind(downnodes, df)
}
write.csv(upnodes, 'figs/fig4/upedges.csv', row.names=F, quote=F)
write.csv(downnodes, 'figs/fig4/downedges.csv', row.names=F, quote=F)

# GO
library(AnnotationDbi)
library(org.Mm.eg.db)
library(clusterProfiler) 
tfGO <- data.frame()
for (tf in c('Fos','Hes1','Klf4','Thrb')) {
  targets <- unlist(tf_rescue$DEG[tf_rescue$TF==tf & tf_rescue$direction=='up'], use.names=F)
  entr <- mapIds(org.Mm.eg.db, keys = targets, column = "ENTREZID", keytype = "SYMBOL")
  GO <- enrichGO(unlist(entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
  GO <- as.data.frame(GO) %>% mutate(TF = tf)
  tfGO <- rbind(tfGO, GO)
}
for (tf in c('Ltf','Cebpb','Jun','Spi1','Cebpd','E2f8','Fli1')) {
  targets <- unlist(tf_rescue$DEG[tf_rescue$TF==tf & tf_rescue$direction=='down'], use.names=F)
  entr <- mapIds(org.Mm.eg.db, keys = targets, column = "ENTREZID", keytype = "SYMBOL")
  GO <- enrichGO(unlist(entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
  GO <- as.data.frame(GO) %>% mutate(TF = tf)
  tfGO <- rbind(tfGO, GO)
}
write.csv(tfGO, 'figs/fig4/tfGO.csv')
tfGO <- read.csv('figs/fig4/tfGO.csv')

tfGO1 <- mutate(tfGO, tf_Des=paste0(TF, '_', Description))
"
tfGO1 <- tfGO1 %>% filter(tf_Des %in% c('Klf4_actin filament organization','Klf4_response to transforming growth factor beta','Klf4_wound healing','Klf4_regeneration',
  'Fos_response to steroid hormone','Fos_cellular response to metal ion','Fos_fat cell differentiation','Fos_cellular response to transforming growth factor beta stimulus',
  'Hes1_cytoplasmic translation','Hes1_mitochondrial genome maintenance','Hes1_negative regulation of ubiquitin protein ligase activity','Hes1_DNA unwinding involved in DNA replication',
  'Thrb_glycogen catabolic process','Thrb_regulation of vascular wound healing','Thrb_negative regulation of tyrosine phosphorylation of STAT protein','Thrb_RNA splicing, via transesterification reactions',
  'Ltf_myeloid leukocyte migration','Ltf_superoxide anion generation','Ltf_myeloid leukocyte activation','Ltf_regulation of inflammatory response',
  'Spi1_leukocyte activation involved in immune response','Spi1_regulation of innate immune response','Spi1_cell chemotaxis','Spi1_positive regulation of response to biotic stimulus',
  'Cebpb_myeloid leukocyte migration','Cebpb_positive regulation of inflammatory response','Cebpb_defense response to bacterium','Cebpb_regulation of tumor necrosis factor production',
  'Jun_p38MAPK cascade','Jun_response to steroid hormone','Jun_regulation of mRNA stability','Jun_response to mechanical stimulus',
  'Cebpd_regulation of inflammatory response','Cebpd_myeloid leukocyte migration','Cebpd_regulation of innate immune response','Cebpd_superoxide anion generation',
  'E2f8_sulfur compound metabolic process','E2f8_response to molecule of bacterial origin','E2f8_pattern recognition receptor signaling pathway','E2f8_glutathione metabolic process',
  'Fli1_phagocytosis','Fli1_tumor necrosis factor superfamily cytokine production','Fli1_leukocyte migration','Fli1_positive regulation of cell activation'
))"
tfGO1 <- tfGO1 %>% filter(tf_Des %in% c('Klf4_actin filament organization','Klf4_myeloid leukocyte differentiation','Klf4_regulation of muscle system process','Klf4_regulation of hemopoiesis',
  'Fos_regulation of hemopoiesis','Fos_response to steroid hormone','Fos_cellular response to metal ion','Fos_cellular response to tumor necrosis factor',
  'Hes1_cytoplasmic translation','Hes1_ribosome biogenesis','Hes1_mitochondrial DNA metabolic process','Hes1_mitochondrial genome maintenance',
  'Thrb_glycogen catabolic process','Thrb_regulation of vascular wound healing','Thrb_regulation of stress granule assembly','Thrb_regulation of organelle assembly',
  'Ltf_myeloid leukocyte migration','Ltf_superoxide anion generation','Ltf_myeloid leukocyte activation','Ltf_neutrophil activation',
  'Spi1_phagocytosis','Spi1_leukocyte migration','Spi1_myeloid leukocyte activation','Spi1_cell activation involved in immune response',
  'Cebpb_positive regulation of inflammatory response','Cebpb_regulation of immune effector process','Cebpb_leukocyte migration','Cebpb_defense response to bacterium',
  'Jun_p38MAPK cascade','Jun_response to steroid hormone','Jun_regulation of hemopoiesis','Jun_regulation of mRNA stability',
  'Cebpd_regulation of inflammatory response','Cebpd_myeloid leukocyte migration','Cebpd_regulation of innate immune response','Cebpd_superoxide anion generation',
  'E2f8_sulfur compound metabolic process','E2f8_maintenance of location','E2f8_glucose 6-phosphate metabolic process','E2f8_response to molecule of bacterial origin',
  'Fli1_phagocytosis','Fli1_tumor necrosis factor superfamily cytokine production','Fli1_positive regulation of endocytosis','Fli1_leukocyte migration'
))
tfGO1$TF <- factor(tfGO1$TF, levels=c('Klf4','Fos','Hes1','Thrb','Ltf','Spi1','Cebpb','Jun','Cebpd','E2f8','Fli1'))
tfGO1$tf_Des <- factor(tfGO1$tf_Des, levels=rev(tfGO1$tf_Des))
tfGO1$logp <- -log10(tfGO1$pvalue)
colors <- c("#9DDA46", "#E48FB9","#CBC8F5","#EFC98F", "#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796", "#2ADB85","#D0D6D3")
names(colors) <- c('Klf4','Fos','Hes1','Thrb','Ltf','Spi1','Cebpb','Jun','Cebpd','E2f8','Fli1')
ggplot(tfGO, aes(x=logp, y=tf_Des, fill=TF)) + geom_col(width=0.8) + scale_fill_manual(values=colors) + labs(x='-log10P', y='') +
  facet_grid(TF ~ ., scales = 'free_y', space = "free_y") + theme_bw() + scale_y_discrete(position = "right") +          # 关键：将y轴移到右侧
  theme(axis.ticks.y = element_blank())
ggsave('figs/fig4/tfGO.pdf', width=8, height=10)


################### 组织层面
tissue_all <- readRDS('scenic/tissue_result/tissue_all.rds')
tf_all <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  tis_result <- tissue_all[[tis]]
  for (pair in names(tis_result)) {
    sub <- tis_result[[pair]] %>% mutate(tissue=tis, comparison=pair)
    tf_all <- rbind(tf_all, sub)
  }
}
tf_all <- tf_all %>% filter(pc_padj<0.05 & (pcFC<0.84 | pcFC>1.19))

# 看多组织共享的
up <- tf_all %>% filter(pcFC>1 & comparison=='Aged_vs_Young')
tbup <- table(up$TF)
tbup <- tbup[order(-tbup)]
up1 <- tf_all %>% filter(pcFC<1 & comparison=='sEV_vs_Aged')
tbup1 <- table(up1$TF)
tbup1 <- tbup1[order(-tbup1)]
down <- tf_all %>% filter(pcFC<1 & comparison=='Aged_vs_Young')
tbdown <- table(down$TF)
tbdown <- tbdown[order(-tbdown)]
down1 <- tf_all %>% filter(pcFC>1 & comparison=='sEV_vs_Aged')
tbdown1 <- table(down1$TF)
tbdown1 <- tbdown1[order(-tbdown1)]

tf_rescue <- data.frame()
for (tf in unique(tf_all$TF)) {
  subtfAY <- tf_all %>% filter(TF==tf & comparison=='Aged_vs_Young')
  subtfEA <- tf_all %>% filter(TF==tf & comparison=='sEV_vs_Aged')
  AYup <- subtfAY %>% filter(pcFC>1)
  AYdown <- subtfAY %>% filter(pcFC<1)
  EAup <- subtfEA %>% filter(pcFC>1)
  EAdown <- subtfEA %>% filter(pcFC<1)
  rescue_down <- subtfAY %>% filter(tissue %in% intersect(AYup$tissue, EAdown$tissue)) %>% select(c(TF, tissue)) %>% mutate(direction='down')
  rescue_up <- subtfAY %>% filter(tissue %in% intersect(AYdown$tissue, EAup$tissue)) %>% select(c(TF, tissue)) %>% mutate(direction='up')
  tf_rescue <- rbind(tf_rescue, rescue_up, rescue_down)
}
tf_rescue_freq <- tf_rescue %>% group_by(TF, direction) %>% mutate(freq=n()) %>% ungroup() 

deg_tissues_AY <- readRDS('DEG/tissue/deg_tissues_AY.rds')
deg_tissues_EA <- readRDS('DEG/tissue/deg_tissues_EA.rds')
get_DEG <- function(tf, tis, direc) {
  degAY <- deg_tissues_AY[[tis]] %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
  degEA <- deg_tissues_EA[[tis]] %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
  targets <- tf_genes_score$Gene[tf_genes_score$TF==tf & tf_genes_score$tissue==tis]
  if (direc=='up') {
    AYdown <- rownames(degAY %>% filter(avg_log2FC<0))
    EAup <- rownames(degEA %>% filter(avg_log2FC>0))
    rescued_up_genes <- intersect(AYdown, EAup)
    return(intersect(rescued_up_genes, targets))
  }
  else {
    AYup <- rownames(degAY %>% filter(avg_log2FC>0))
    EAdown <- rownames(degEA %>% filter(avg_log2FC<0))
    rescued_down_genes <- intersect(AYup, EAdown)
    return(intersect(rescued_down_genes, targets))
  }
}
tf_rescue_freq$DEG <- sapply(1:nrow(tf_rescue_freq), function(i) get_DEG(tf_rescue_freq$TF[i], tf_rescue_freq$tissue[i], tf_rescue_freq$direction[i]))
saveRDS(tf_rescue_freq, 'figs/fig4/tf_rescue_freq_alltissues.rds')
tf_rescue_freq <- readRDS('figs/fig4/tf_rescue_freq_alltissues.rds')

# 雷达图
propdf <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  degAY <- deg_tissues_AY[[tis]] %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
  degEA <- deg_tissues_EA[[tis]] %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
  AYdown <- rownames(degAY %>% filter(avg_log2FC<0))
  EAup <- rownames(degEA %>% filter(avg_log2FC>0))
  AYup <- rownames(degAY %>% filter(avg_log2FC>0))
  EAdown <- rownames(degEA %>% filter(avg_log2FC<0))
  uptargets <- unique(unlist(tf_rescue_freq$DEG[tf_rescue_freq$tissue==tis & tf_rescue_freq$direction=='up']))
  downtargets <- unique(unlist(tf_rescue_freq$DEG[tf_rescue_freq$tissue==tis & tf_rescue_freq$direction=='down']))
  upprop <- length(uptargets) / length(intersect(AYdown, EAup))
  downprop <- length(downtargets) / length(intersect(AYup, EAdown))
  propdf <- rbind(propdf, data.frame(tissue=tis, upprop=upprop, downprop=downprop))
}
proptb <- as.data.frame(t(propdf %>% column_to_rownames('tissue')))
proptb <- rbind(rep(1, ncol(proptb)), rep(0, ncol(proptb)), proptb)

library(fmsb)
pdf('figs/fig4/radar_tissues.pdf')
radarchart(
  proptb, axistype = 1,
  # Customize the polygon
  pcol = c('#A11D64', "#3D82D1"), pfcol = scales::alpha(c('#A11D64', "#3D82D1"),0.5), plwd = 2, plty = 1,
  # Customize the grid
  cglcol = "grey", cglty = 1, cglwd = 0.8,
  # Customize the axis
  axislabcol = "grey", 
  # Variable labels
  vlcex = 1, vlabels = colnames(proptb),
  caxislabels = c(0, 0.25, 0.5, 0.75, 1))
# Add an horizontal legend
legend(
  x = "bottom", legend = c('Upregulated rescued targets proportion','Downregulated rescued targets proportion'), horiz = F,
  bty = "n", pch = 20 , col = c('#A11D64', "#3D82D1"),
  text.col = "black", cex = 1, pt.cex = 1.5
)
dev.off()

# 高频TF
tf_rescue_freq$DEGnum <- sapply(1:nrow(tf_rescue_freq), function(i) length(tf_rescue_freq$DEG[[i]]))
tf_rescue_freq1 <- tf_rescue_freq %>% filter(DEGnum>=30) %>% group_by(TF,direction) %>% mutate(freq1=n()) %>% ungroup()
tf3 <- tf_rescue_freq1 %>% filter(freq1>=2)
tf3 <- tf_rescue_freq1 %>% filter(TF %in% tf3$TF)
tf3 <- tf3 %>% mutate(DEGnum_to_plot = ifelse(direction=='up', log2(DEGnum), -log2(DEGnum)))
tf3 <- tf3 %>% complete(TF,tissue, fill = list(direction = NA_character_, DEGnum = NA_integer_, DEGnum_to_plot = NA_integer_))
tf3$tissue <- factor(tf3$tissue, levels=c('Kidney','Lung','Spleen','Stomach','Fat','Liver'))
tf_sorted <- tf3 %>%
  group_by(TF) %>%
  summarise(
    up_count = sum(direction == "up", na.rm = TRUE),
    down_count = sum(direction == "down", na.rm = TRUE),
  ) %>%
  arrange(desc(up_count), down_count) %>%
  pull(TF)
tf3$TF <- factor(tf3$TF, levels=rev(tf_sorted))

ggplot(tf3, aes(x=tissue, y=TF, fill=DEGnum_to_plot)) + geom_tile() +
  scale_fill_gradient2(
    low = "#3D82D1",           # 负值颜色
    mid = "white",             # 中间值（0）颜色
    high = "#A11D64",          # 正值颜色
    midpoint = 0,              # 中间点设为0
    na.value = "grey70",       # NA值颜色
    name = "Number of rescued\ntargets (log2)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(x='',y='')
ggsave('figs/fig4/tissue_heatmap.pdf', height=5, width=4)

upterms <- c('connective tissue development','response to TGF-β','T cell receptor signaling pathway','maintenance of cell polarity','cellular component disassembly','regulation of angiogenesis','mesenchyme development','developmental cell growth','vasculogenesis','B cell activation','wound healing')
downterms <- c('phagocytosis','lymphocyte differentiation','leukocyte cell-cell adhesion','exocytosis','lymphocyte differentiation','blood vessel endothelialcell migration','B cell activation','leukocyte migration','myeloid leukocyte activation','myeloid leukocyte migration','DNA replication','chromosome segregation','positive regulation of leukocyte migration',
  'chromosome segregation','positive regulation of proteolysis','cellular response to molecule of bacterial origin','leukocyte cell-cell adhesion','cell chemotaxis','B cell activation','leukocyte cell-cell adhesion','leukocyte chemotaxis','myeloid leukocyte activation','regulated exocytosis','positive regulation of angiogenesis')

# 找GO交集
library(AnnotationDbi)
library(org.Mm.eg.db)
library(clusterProfiler) 
tf31 <- tf3 %>% filter(DEGnum>=30)
tfGO_tissues <- data.frame()
for (i in 1:nrow(tf31)) {
  TF <- tf31$TF[i]
  tissue <- tf31$tissue[i]
  dir <- tf31$direction[i]
  genes <- tf31$DEG[[i]]
  entr <- mapIds(org.Mm.eg.db, keys = genes, column = "ENTREZID", keytype = "SYMBOL")
  GO <- enrichGO(unlist(entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
  GO <- as.data.frame(GO) %>% mutate(TF = TF, tissue=tissue, direction=dir)
  tfGO_tissues <- rbind(tfGO_tissues, GO)
}
write.csv(tfGO_tissues, 'figs/fig4/tfGO_tissues.csv')

intersect_terms <- data.frame()
for (tf in unique(tf31$TF)) {
  tis_num_up <- length(unique(tf31$tissue[tf31$TF==tf & tf31$direction=='up']))
  if (tis_num_up>1) {
    subgoup <- subset(tfGO_tissues, p.adjust<0.05 & TF==tf & direction=='up')
    tb <- table(subgoup$Description)
    intersection <- names(tb[tb==tis_num_up])
    if (length(intersection>0)) {
      intersect_terms <- rbind(intersect_terms, data.frame(TF=rep(tf, length(intersection)), direction=rep('up', length(intersection)), shared_terms=intersection))
    } else {intersect_terms <- rbind(intersect_terms, data.frame(TF=tf, direction='up', shared_terms=NA))}
  } 
  tis_num_down <- length(unique(tf31$tissue[tf31$TF==tf & tf31$direction=='down']))
  if (tis_num_down>1) {
    subgodown <- subset(tfGO_tissues, p.adjust<0.05 & TF==tf & direction=='down')
    tb <- table(subgodown$Description)
    intersection <- names(tb[tb==tis_num_down])
    if (length(intersection>0)) {
      intersect_terms <- rbind(intersect_terms, data.frame(TF=rep(tf, length(intersection)), direction=rep('down', length(intersection)), shared_terms=intersection))
    } else {intersect_terms <- rbind(intersect_terms, data.frame(TF=tf, direction='down', shared_terms=NA))}
  }
}

shared_termsGO <- data.frame()
for (tf in unique(intersect_terms$TF)) {
  sub_intersect <- subset(intersect_terms, TF==tf)
  for (dir in unique(sub_intersect$direction)) {
    terms <- sub_intersect$shared_terms[sub_intersect$direction==dir]
    subgo <- subset(tfGO_tissues, TF==tf & direction==dir & Description %in% terms)
    subgo <- subgo %>% arrange(p.adjust)
    shared_termsGO <- rbind(shared_termsGO, subgo)
  }
} 

tfGO_12tissues <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  uptargets <- unique(unlist(tf_rescue_freq$DEG[tf_rescue_freq$tissue==tis & tf_rescue_freq$direction=='up']))
  downtargets <- unique(unlist(tf_rescue_freq$DEG[tf_rescue_freq$tissue==tis & tf_rescue_freq$direction=='down']))
  if (length(uptargets)>0) {
    up_entr <- mapIds(org.Mm.eg.db, keys = uptargets, column = "ENTREZID", keytype = "SYMBOL")
    upGO <- enrichGO(unlist(up_entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
    upGO <- as.data.frame(upGO) %>% mutate(tissue=tis, direction='up')
  } else {upGO <- data.frame()}
  if (length(downtargets)>0) {
    down_entr <- mapIds(org.Mm.eg.db, keys = downtargets, column = "ENTREZID", keytype = "SYMBOL")
    downGO <- enrichGO(unlist(down_entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
    downGO <- as.data.frame(downGO) %>% mutate(tissue=tis, direction='down')
  } else {downGO <- data.frame()}
  tfGO_12tissues <- rbind(tfGO_12tissues, upGO, downGO)
}
write.csv(tfGO_12tissues, 'figs/fig4/tfGO_12tissues.csv')

subgo <- tfGO_12tissues %>% filter(p.adjust<0.05)
duplicated <- subgo %>% group_by(tissue, Description) %>% summarize(count=n(), .groups='drop') %>% filter(count==2)
subgo1 <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')) {
  sub <- subgo %>% filter(tissue==tis)
  sub_dup <- duplicated %>% filter(tissue==tis)
  sub <- sub %>% filter(!(Description %in% sub_dup$Description))
  subgo1 <- rbind(subgo1, sub)
}
subup <- subset(subgo1, direction=='up' & p.adjust<0.05)
tbup <- table(subup$Description)
tbup <- as.data.frame(tbup[order(-tbup)])
subdown <- subset(subgo1, direction=='down' & p.adjust<0.05)
tbdown <- table(subdown$Description)
tbdown <- as.data.frame(tbdown[order(-tbdown)])

subup1 <- subup %>% filter(Description %in% c('maintenance of cell number', #缺colon/hippo/liver/heart
  'organ growth', # 缺Heart
  'regulation of stem cell differentiation','stem cell population maintenance','regulation of cell junction assembly','canonical Wnt signaling pathway',
  'actin filament-based movement','blood vessel endothelial cell migration','cellular response to BMP stimulus','cellular response to steroid hormone stimulus'))
subdown1 <- subdown %>% filter(Description %in% c('interleukin-8 production', #缺stomach/fat
  'lipopolysaccharide-mediated signaling pathway', #stomach
  'reactive oxygen species metabolic process','signal transduction in response to DNA damage','regulation of intracellular protein transport','cellular response to biotic stimulus','B cell activation','defense response to fungus','intrinsic apoptotic signaling pathway','negative regulation of cell cycle'))

tissues_go <- readRDS('figs/fig3/tissues_go.rds')
subup1 <- left_join(subup1, tissues_go, by=c('Description','tissue','direction'))
subdown1 <- left_join(subdown1, tissues_go, by=c('Description','tissue','direction'))
subup1 <- subup1 %>% mutate(prop=Count.x/Count.y)
subdown1 <- subdown1 %>% mutate(prop=Count.x/Count.y)

tf_rescue_long <- tf_rescue_freq %>% unnest(DEG)
subup1$TF <- sapply(1:nrow(subup1), function(i) {
  genes <- str_split(subup1$geneID.x[i], '/')[[1]]
  return(tf_rescue_long$TF[tf_rescue_long$tissue==subup1$tissue[i] & tf_rescue_long$direction=='up' & tf_rescue_long$DEG %in% genes])
})
subdown1$TF <- sapply(1:nrow(subdown1), function(i) {
  genes <- str_split(subdown1$geneID.x[i], '/')[[1]]
  return(unique(tf_rescue_long$TF[tf_rescue_long$tissue==subdown1$tissue[i] & tf_rescue_long$direction=='down' & tf_rescue_long$DEG %in% genes]))
})

subup1$tissue <- factor(subup1$tissue, levels=c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle'))
ggplot(subup1) + geom_point(aes(x=tissue, y=Description), fill='white', color='black', size=9, shape=22, stroke=0.75) +
  geom_point(aes(x=tissue, y=Description, color=p.adjust.x, size=prop), shape=15) + scale_color_gradient(name='p.adjust', low="#A11D64", high='grey', limits = c(0, 0.05), breaks=c(0.01,0.02,0.03,0.04,0.05)) +labs(x='', y='') +theme_classic() +
  scale_size(name='proportion', range=c(0,8), limits=c(0,1)) + theme(axis.text.x=element_text(angle=90, vjust=0.5, hjust=1))
ggsave('figs/fig4/TFpropGOup.pdf', width=6.3, height=4)  

subdown1$tissue <- factor(subdown1$tissue, levels=c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle'))
ggplot(subdown1) + geom_point(aes(x=tissue, y=Description), fill='white', color='black', size=9, shape=22, stroke=0.75) +
  geom_point(aes(x=tissue, y=Description, color=p.adjust.x, size=prop), shape=15) + scale_color_gradient(name='p.adjust', low="#3D82D1", high='grey', limits = c(0, 0.05), breaks=c(0.01,0.02,0.03,0.04,0.05)) +labs(x='', y='') +theme_classic() +
  scale_size(name='proportion', range=c(0,8), limits=c(0,1)) + theme(axis.text.x=element_text(angle=90, vjust=0.5, hjust=1))
ggsave('figs/fig4/TFpropGOdown.pdf', width=6.3, height=3.8)
