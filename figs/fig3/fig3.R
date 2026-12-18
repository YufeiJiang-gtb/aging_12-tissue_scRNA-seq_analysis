library(tidyverse)
library(dplyr)
library(ggplot2)
library(scales)
library(AnnotationDbi)
library(org.Mm.eg.db)
library(clusterProfiler)
library(Seurat)
library(ggrepel)
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')

## 组织 DEG
deg_tissues_AY <- readRDS('DEG/tissue/deg_tissues_AY.rds')
deg_tissues_EA <- readRDS('DEG/tissue/deg_tissues_EA.rds')
tissue_rescued <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')) {
    deg_AY <- deg_tissues_AY[[tis]] %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
    deg_EA <- deg_tissues_EA[[tis]] %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
    AY_up <- rownames(deg_AY %>% filter(avg_log2FC>0))
    AY_down <- rownames(deg_AY %>% filter(avg_log2FC<0))
    EA_up <- rownames(deg_EA %>% filter(avg_log2FC>0))
    EA_down <- rownames(deg_EA %>% filter(avg_log2FC<0))
    rescue <- c(intersect(AY_up, EA_down), intersect(AY_down, EA_up))
    rescued <- data.frame(changed=nrow(deg_AY), rescued=length(rescue), tissue=tis)
    tissue_rescued <- rbind(tissue_rescued, rescued)
}
tissue_rescued <- tissue_rescued %>% mutate(norescued=changed-rescued, rescue_rate=rescued/changed) %>% mutate(norescue_rate=1-rescue_rate)
tissue_rescued_long <- tissue_rescued %>% pivot_longer(c(rescued, norescued), names_to='legend', values_to='value')
tissue_rescued_long$tissue <- factor(tissue_rescued_long$tissue, levels=unique(tissue_rescued_long$tissue))
tissue_rescued_long$legend <- factor(tissue_rescued_long$legend, levels=c('rescued', 'norescued'))
colors <- list('norescued'="grey", 'rescued'="#82C822")
ggplot(tissue_rescued_long, aes(x=tissue, y=value, fill=legend)) +
  geom_col(width=0.9) + scale_fill_manual(values=colors) + labs(x='', y='DEG number', fill='') + theme_classic() +
  theme(axis.text.x=element_text(angle=90, vjust=0.5, hjust=1))
ggsave('figs/fig3/tissue_DEG_number.pdf', width=4, height=3)

tissue_rescued_long1 <- tissue_rescued %>% pivot_longer(c(rescue_rate, norescue_rate), names_to='legend', values_to='value')
tissue_rescued_long1 <- tissue_rescued_long1 %>% mutate(legend = ifelse(legend=='rescue_rate', 'rescued', 'norescued'))
tissue_rescued_long1$tissue <- factor(tissue_rescued_long1$tissue, levels=unique(tissue_rescued_long1$tissue))
tissue_rescued_long1$legend <- factor(tissue_rescued_long1$legend, levels=c('rescued', 'norescued'))
colors <- list('norescued'="grey", 'rescued'="#82C822")
ggplot(tissue_rescued_long1, aes(x=tissue, y=value, fill=legend)) +
  geom_col(width=0.9) + scale_fill_manual(values=colors) + labs(x='', y='DEG ratio', fill='') + scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_classic() + theme(axis.text.x=element_text(angle=90, vjust=0.5, hjust=1))
ggsave('figs/fig3/tissue_DEG_ratio.pdf', width=4, height=2.5)

# 细胞类型DEG
deg_celltypes_AY <- readRDS('DEG/celltype/deg_celltypes_AY.rds')
deg_celltypes_EA <- readRDS('DEG/celltype/deg_celltypes_EA.rds')
summarize_deg <- function(df_AY, df_EA, log2FC_threshold, tissue, celltype) {
    deg_AY <- df_AY %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>log2FC_threshold)
    deg_EA <- df_EA %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>log2FC_threshold)
    AY_up <- rownames(deg_AY %>% filter(avg_log2FC>0))
    AY_down <- rownames(deg_AY %>% filter(avg_log2FC<0))
    EA_up <- rownames(deg_EA %>% filter(avg_log2FC>0))
    EA_down <- rownames(deg_EA %>% filter(avg_log2FC<0))
    rescue <- c(intersect(AY_up, EA_down), intersect(AY_down, EA_up))
    rescued <- data.frame(changed=nrow(deg_AY), rescued=length(rescue), tissue=tissue, celltype=celltype)
    return(rescued)
}

celltype_rescued <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')) {
    sub_AY <- deg_celltypes_AY %>% filter(tissue==tis)
    sub_EA <- deg_celltypes_EA %>% filter(tissue==tis)
    celltypes1 <- unique(sub_AY$celltype)
    celltypes2 <- unique(sub_EA$celltype)
    celltypes <- intersect(celltypes1, celltypes2)
    
    for (ct in celltypes) {
        sub_sub_AY <- sub_AY %>% filter(celltype==ct)
        sub_sub_EA <- sub_EA %>% filter(celltype==ct)
        celltype_rescued <- rbind(celltype_rescued, summarize_deg(sub_sub_AY, sub_sub_EA, 0.25, tis, ct))
    } 
}

celltype_rescued1 <- celltype_rescued %>% filter(changed>=10)
celltype_rescued1$tissue <- factor(celltype_rescued1$tissue, level=unique(celltype_rescued1$tissue))
celltype_rescued1 <- celltype_rescued1 %>% mutate(rescue_rate=rescued/changed) %>% group_by(tissue) %>%
  arrange(desc(rescue_rate), .by_group=T) %>% ungroup()
celltype_rescued1 <- celltype_rescued1 %>% mutate(norescued=changed-rescued, rescue_rate=rescued/changed) %>% mutate(norescue_rate=1-rescue_rate)

squash_axis <- function(from, to, factor) { 
    # Args:
    #   from: left end of the axis
    #   to: right end of the axis
    #   factor: the compression factor of the range [from, to]
  trans <- function(x) {    
      # get indices for the relevant regions
      isq <- x > from & x < to
      ito <- x >= to
      # apply transformation
      x[isq] <- from + (x[isq] - from)/factor
      x[ito] <- from + (to - from)/factor + (x[ito] - to)
      return(x)
  }
  inv <- function(x) {
      # get indices for the relevant regions
      isq <- x > from & x < from + (to - from)/factor
      ito <- x >= from + (to - from)/factor
      # apply transformation
      x[isq] <- from + (x[isq] - from) * factor
      x[ito] <- to + (x[ito] - (from + (to - from)/factor))
      return(x)
  }
# return the transformation
  return(trans_new("squash_axis", trans, inv))
}

# 细胞谱系颜色
ln_col <- list('Immune'="#FD22E1", 'Epithelial'="#7A2955", 'Mesenchymal'="#287C95", 'Neural'="#A06098", 'Glia'="#55961C", 'Germ'="#958B0A",'Other'="#45468F")
lineage <- data.frame(abb=unique(c(sc_harm$abbreviation,sn_harm$abbreviation)))
lineage <- lineage %>% mutate(lineage=case_when(abb %in% c("Stem","Goblet","TA","Entero","Progenitor",'EEC','Tuft','PT','DT','Podo','CD-PC','Alveolar','Ciliated',
  'Parietal','Neck','Chief','Isthmus','Endocrine','Foveolar','Hepato','Sertoli','Epicardial') ~ 'Epithelial',
  abb %in% c('TC','Macro','Plasma','DC','BC','Neutro','Mono','AM','NK','P-BC','P-Mono','Myeloblast','P-Neutro','Mast','ILC','Thymo','P-Thymo','NKT','P-TC','Kupffer','MD-Macro') ~ 'Immune',
  abb %in% c('FAP/Fib','Stromal','LipoFib','Adipo','Cardiomyo','Peri','HSC','Myofib','SMC') ~ 'Mesenchymal',
  abb %in% c('RS','SPC','SPG','ES') ~ 'Germ',
  abb %in% c('DG','CA','E/I-Neuron','Interneuron') ~ 'Neural',
  abb %in% c('Microglia','Astro','Oligo','OPC') ~ 'Glia',
  abb %in% c('Endo','PC','Erythroid','P-Ery','NAC','Endocardial') ~ 'Other',
  TRUE ~ 'Unknown'))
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
celltype_rescued1 <- celltype_rescued1 %>% mutate(abb = sapply(celltype, function(x) jian[[x]]))
celltype_rescued1 <- left_join(celltype_rescued1, lineage, by='abb')
celltype_rescued1 <- celltype_rescued1 %>% mutate(lin_col=sapply(lineage, function(x) ln_col[[x]]))

celltype_rescued1_long <- celltype_rescued1 %>% pivot_longer(c(rescued, norescued), names_to='legend', values_to='value') %>% mutate(cluster=paste0(tissue,'-',abb))
celltype_rescued1_long$cluster <- factor(celltype_rescued1_long$cluster, levels=unique(celltype_rescued1_long$cluster))
celltype_rescued1_long$legend <- factor(celltype_rescued1_long$legend, levels=c('rescued', 'norescued'))
colors <- list('norescued'="grey", 'rescued'="#82C822")
ggplot(celltype_rescued1_long, aes(x=cluster, y=value, fill=legend)) +
  geom_col(width=0.9) + scale_fill_manual(values=colors) + labs(x='', y='DEG number', fill='') +
  coord_trans(y = squash_axis(100, max(celltype_rescued1_long$changed), 10)) + 
  scale_y_continuous(breaks=c(0,50,100,300,500,1000,1500,2000,2500,3000)) +
  theme_classic() + theme(axis.text.x=element_text(angle=90, vjust=0.5, hjust=1))
ggsave('figs/fig3/celltype_DEG_number_0.25.pdf', width=15, height=5.5)

celltype_rescued1_long1 <- celltype_rescued1 %>% pivot_longer(c(rescue_rate, norescue_rate), names_to='legend', values_to='value') %>% mutate(cluster=paste0(tissue,'-',abb)) %>%
  mutate(legend = ifelse(legend=='rescue_rate', 'rescued', 'norescued'))
celltype_rescued1_long1$cluster <- factor(celltype_rescued1_long1$cluster, levels=unique(celltype_rescued1_long1$cluster))
celltype_rescued1_long1$legend <- factor(celltype_rescued1_long1$legend, levels=c('rescued', 'norescued'))
colors <- list('norescued'="grey", 'rescued'="#82C822")
ggplot(celltype_rescued1_long1, aes(x=cluster, y=value, fill=legend)) +
  geom_col(width=0.9) + scale_fill_manual(values=colors) + labs(x='', y='DEG ratio', fill='') + 
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_classic() + theme(axis.text.x=element_text(angle=90, vjust=0.5, hjust=1, color=celltype_rescued1$lin_col))
ggsave('figs/fig3/celltype_DEG_ratio_0.25.pdf', width=15, height=3)

## 组织DEG数量统计
tissue_degnum <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')) {
    deg_AY <- deg_tissues_AY[[tis]] %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
    deg_EA <- deg_tissues_EA[[tis]] %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
    AY_up <- rownames(deg_AY %>% filter(avg_log2FC>0))
    AY_down <- rownames(deg_AY %>% filter(avg_log2FC<0))
    EA_up <- rownames(deg_EA %>% filter(avg_log2FC>0))
    EA_down <- rownames(deg_EA %>% filter(avg_log2FC<0))
    rescue_down <- intersect(AY_up, EA_down)
    rescue_up <- intersect(AY_down, EA_up)
    side_effect_down <- intersect(AY_down, EA_down)
    side_effect_up <- intersect(AY_up, EA_up)
    df <- data.frame(AY_up=length(AY_up), AY_down=length(AY_down), EA_up=length(EA_up), EA_down=length(EA_down),
      rescue_down=length(rescue_down), rescue_up=length(rescue_up), side_effect_down=length(side_effect_down), side_effect_up=length(side_effect_up), tissue=tis)
    tissue_degnum <- rbind(tissue_degnum, df)
}

### 组织GO富集
tissue_rescued_up <- list()
tissue_rescued_down <- list()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')) {
    deg_AY <- deg_tissues_AY[[tis]] %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
    deg_EA <- deg_tissues_EA[[tis]] %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
    AY_up <- rownames(deg_AY %>% filter(avg_log2FC>0))
    AY_down <- rownames(deg_AY %>% filter(avg_log2FC<0))
    EA_up <- rownames(deg_EA %>% filter(avg_log2FC>0))
    EA_down <- rownames(deg_EA %>% filter(avg_log2FC<0))
    rescue_up <- intersect(AY_down, EA_up)
    rescue_down <- intersect(AY_up, EA_down)
    tissue_rescued_up[[tis]] <- rescue_up
    tissue_rescued_down[[tis]] <- rescue_down
}
lapply(tissue_rescued_down, length)

tissues_go <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')) {
  rescue_up <- tissue_rescued_up[[tis]]
  rescue_down <- tissue_rescued_down[[tis]]
  up_entr <- mapIds(org.Mm.eg.db, keys = rescue_up, column = "ENTREZID", keytype = "SYMBOL")
  down_entr <- mapIds(org.Mm.eg.db, keys = rescue_down, column = "ENTREZID", keytype = "SYMBOL")
  up_GO <- enrichGO(unlist(up_entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
  down_GO <- enrichGO(unlist(down_entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
  up_GO <- as.data.frame(up_GO) %>% mutate(tissue = tis, direction='up')
  down_GO <- as.data.frame(down_GO) %>% mutate(tissue = tis, direction='down')
  tissues_go <- rbind(tissues_go, up_GO, down_GO)
}
saveRDS(tissues_go, 'figs/fig3/tissues_go.rds')
tissues_go <- readRDS('figs/fig3/tissues_go.rds')

up_terms <- c('small molecule catabolic process', 'vascular transport', 'response to nutrient','hormone metabolic process', # Colon
  'aerobic respiration','mitochondrial respirasome assembly','tricarboxylic acid cycle','iron-sulfur cluster assembly', # Kidney
  'extracellular matrix organization', 'response to transforming growth factor beta', 'cell-matrix adhesion','artery development', # Lung
  'cytoplasmic translation', 'mitochondrial gene expression', 'antigen receptor-mediated signaling pathway','tRNA metabolic process', # Spleen
  'ribosome biogenesis','response to endoplasmic reticulum stress','positive regulation of cell cycle','establishment of organelle localization', # Stomach
  'cell fate specification','stem cell proliferation', # Testis
  'gamma-delta T cell differentiation','hematopoietic or lymphoid organ development','T cell proliferation', # Thymus
  'cytoplasmic translation', 'fat cell differentiation', 'cell-matrix adhesion','regulation of lipid metabolic process', # Fat
  'regulation of leukocyte migration', 'actin filament organization','regulation of cell junction assembly','regulation of angiogenesis', # Heart
  'regulation of synapse organization','learning or memory','dendrite development','potassium ion transmembrane transport', # Hippo
  'epithelial tube morphogenesis','sprouting angiogenesis','extracellular matrix organization','proteinogenic amino acid metabolic process', # Liver
  'RNA splicing','regulation of mRNA metabolic process','ribosome biogenesis','regulation of RNA stability' # Muscle
  )

# 网络图数据准备
subgo <- tissues_go %>% filter(Description %in% up_terms & p.adjust<0.05)
# 去掉双向的行
duplicated <- subgo %>% group_by(tissue, Description) %>% summarize(count=n(), .groups='drop') %>% filter(count==2)
subgo_up1 <- subgo %>% filter(direction=='up')
subgo_up <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')) {
  sub <- subgo_up1 %>% filter(tissue==tis)
  sub_dup <- duplicated %>% filter(tissue==tis)
  sub <- sub %>% filter(!(Description %in% sub_dup$Description))
  subgo_up <- rbind(subgo_up, sub)
}
# 去掉一些不符合实际的记录
subgo_up <- subgo_up %>% filter(!(Description=='fat cell differentiation' & tissue !='Fat'))
subgo_up <- subgo_up %>% filter(!(Description=='learning or memory' & tissue !='Hippocampus'))
subgo_up <- subgo_up %>% filter(!(Description=='dendrite development' & tissue !='Hippocampus'))
subgo_up <- subgo_up %>% filter(!(Description=='regulation of synapse organization' & tissue !='Hippocampus'))
subgo_up <- subgo_up %>% filter(!(Description=='epithelial tube morphogenesis' & tissue %in% c('Fat', 'Hippocampus')))

#节点文件
subgo_up_node <- subgo_up %>% select(c(Description, Count, tissue)) %>% pivot_wider(names_from=tissue, values_from=Count)
subgo_up_node[is.na(subgo_up_node)] <- 0
subgo_up_node <- subgo_up_node %>% mutate(total_count=Colon+Kidney+Lung+Spleen+Stomach+Testis+Thymus+Fat+Heart+Hippocampus+Liver+Muscle)
write.table(subgo_up_node, 'figs/fig3/upgo_tissues_node.txt', sep = "\t", row.names=F, quote = FALSE)

#边文件
go_data <- subgo_up[, c("Description", "geneID")]
# 3. 将geneID字符串拆分为基因列表
go_data$gene_list <- strsplit(go_data$geneID, "/")
go_data <- go_data %>% group_by(Description) %>% summarize(union_genes=list(unique(unlist(gene_list))), .groups='drop')
# 4. 创建所有可能的GO条目对
n <- nrow(go_data)
edges <- data.frame()
# 5. 计算每对GO条目的共享基因数
for(i in 1:(n-1)) {
  for(j in (i+1):n) {
    genes_i <- go_data$union_genes[[i]]
    genes_j <- go_data$union_genes[[j]]
    # 计算交集（共享基因）
    shared_genes <- intersect(genes_i, genes_j)
    shared_count <- length(shared_genes)
    # 计算Jaccard相似性系数
    union_count <- length(union(genes_i, genes_j))
    jaccard_index <- ifelse(union_count > 0, shared_count / union_count, 0)
    # 只保留有共享基因的边（可选）
    edges <- rbind(edges, data.frame(
        GO_Term_A = go_data$Description[i],
        GO_Term_B = go_data$Description[j],
        Shared_Genes = shared_count,
        Jaccard_Index = jaccard_index,
        stringsAsFactors = FALSE
      ))
  }
}
edges$GO_Term_A <- factor(edges$GO_Term_A, levels=subgo_up_node$Description)
edges <- edges[order(edges$GO_Term_A), ]
write.table(edges, 'figs/fig3/upgo_tissues_edge.txt', sep = "\t", row.names = FALSE, quote = FALSE)

down_terms <- c('DNA replication','recombinational repair','ribosome biogenesis','positive regulation of cell cycle', # Colon
  'chemotaxis','positive regulation of leukocyte activation','regulation of inflammatory response','response to lipopolysaccharide', # Kidney
  'leukocyte chemotaxis','defense response to bacterium','acute inflammatory response','regulation of leukocyte apoptotic process', # Lung
  'phagocytosis',"chromosome segregation",'myeloid leukocyte mediated immunity','nuclear division', # Spleen
  'zymogen activation','regulation of systemic arterial blood pressure', # Testis
  'antigen processing and presentation of exogenous antigen','complement activation','humoral immune response','positive regulation of endocytosis', # Thymus
  'DNA replication','double-strand break repair','B cell activation','response to endoplasmic reticulum stress', # Fat
  'aerobic respiration','striated muscle contraction','ATP biosynthetic process','mitochondrial respirasome assembly', # Heart
  'aerobic respiration','positive regulation of gliogenesis','ATP metabolic process', 'protein refolding', # Hippo
  'positive regulation of leukocyte activation','regulation of innate immune response','leukocyte proliferation','response to virus', # Liver
  'muscle cell proliferation','fat cell differentiation','reactive oxygen species metabolic process','muscle cell migration' # Muscle
  )

# 网络图数据准备
subgo <- tissues_go %>% filter(Description %in% down_terms & p.adjust<0.05)
# 去掉双向的行
duplicated <- subgo %>% group_by(tissue, Description) %>% summarize(count=n(), .groups='drop') %>% filter(count==2)
subgo_down1 <- subgo %>% filter(direction=='down')
subgo_down <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')) {
  sub <- subgo_down1 %>% filter(tissue==tis)
  sub_dup <- duplicated %>% filter(tissue==tis)
  sub <- sub %>% filter(!(Description %in% sub_dup$Description))
  subgo_down <- rbind(subgo_down, sub)
}
# 去掉一些不符合实际的记录
subgo_down <- subgo_down %>% filter(!(Description=='striated muscle contraction' & tissue =='Spleen'))
subgo_down <- subgo_down %>% filter(!(Description=='positive regulation of gliogenesis' & tissue !='Hippocampus'))
subgo_down <- subgo_down %>% filter(!(Description=='muscle cell proliferation' & tissue !='Muscle'))
subgo_down <- subgo_down %>% filter(!(Description=='fat cell differentiation' & tissue !='Muscle'))
subgo_down <- subgo_down %>% filter(!(Description=='muscle cell migration' & tissue !='Muscle'))

#节点文件
subgo_down_node <- subgo_down %>% select(c(Description, Count, tissue)) %>% pivot_wider(names_from=tissue, values_from=Count)
subgo_down_node[is.na(subgo_down_node)] <- 0
subgo_down_node <- subgo_down_node %>% mutate(total_count=Colon+Kidney+Lung+Spleen+Testis+Thymus+Fat+Heart+Hippocampus+Liver+Muscle)
write.table(subgo_down_node, 'figs/fig3/downgo_tissues_node.txt', sep = "\t", row.names=F, quote = FALSE)

#边文件
go_data <- subgo_down[, c("Description", "geneID")]
# 3. 将geneID字符串拆分为基因列表
go_data$gene_list <- strsplit(go_data$geneID, "/")
go_data <- go_data %>% group_by(Description) %>% summarize(union_genes=list(unique(unlist(gene_list))), .groups='drop')
# 4. 创建所有可能的GO条目对
n <- nrow(go_data)
edges <- data.frame()
# 5. 计算每对GO条目的共享基因数
for(i in 1:(n-1)) {
  for(j in (i+1):n) {
    genes_i <- go_data$union_genes[[i]]
    genes_j <- go_data$union_genes[[j]]
    # 计算交集（共享基因）
    shared_genes <- intersect(genes_i, genes_j)
    shared_count <- length(shared_genes)
    # 计算Jaccard相似性系数
    union_count <- length(union(genes_i, genes_j))
    jaccard_index <- ifelse(union_count > 0, shared_count / union_count, 0)
    # 只保留有共享基因的边（可选）
    edges <- rbind(edges, data.frame(
        GO_Term_A = go_data$Description[i],
        GO_Term_B = go_data$Description[j],
        Shared_Genes = shared_count,
        Jaccard_Index = jaccard_index,
        stringsAsFactors = FALSE
      ))
  }
}
edges$GO_Term_A <- factor(edges$GO_Term_A, levels=subgo_down_node$Description)
edges <- edges[order(edges$GO_Term_A), ]
write.table(edges, 'figs/fig3/downgo_tissues_edge.txt', sep = "\t", row.names = FALSE, quote = FALSE)

## 共享组织最多的条目
# 去掉双向的行
subgo <- tissues_go %>% filter(p.adjust<0.05)
duplicated <- subgo %>% group_by(tissue, Description) %>% summarize(count=n(), .groups='drop') %>% filter(count==2)
subgo1 <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus', 'Fat','Heart','Hippocampus','Liver','Muscle')) {
  sub <- subgo %>% filter(tissue==tis)
  sub_dup <- duplicated %>% filter(tissue==tis)
  sub <- sub %>% filter(!(Description %in% sub_dup$Description))
  subgo1 <- rbind(subgo1, sub)
}
subgo_up <- subgo1 %>% filter(direction=='up')
tbup <- table(subgo_up$Description)
tbup <- tbup[order(-tbup)]
subgo_down <- subgo1 %>% filter(direction=='down')
tbdown <- table(subgo_down$Description)
tbdown <- tbdown[order(-tbdown)]
up_terms <- c('regulation of cell junction assembly', #lung,testis,fat,heart,hippo,liver
  'regulation of stem cell proliferation', # stom
  'sulfur compound metabolic process', #colon,kidney
  'actin filament bundle assembly', 'canonical Wnt signaling pathway',
  'cell fate commitment', #thymus
  'hormone-mediated signaling pathway', # spleen
  'maintenance of cell number' # muscle
  )
down_terms <- c('humoral immune response', #kidney,lung,spleen,thymus,heart,liver,muscle
  'nucleoside triphosphate metabolic process', # colon,hippo
  'acute inflammatory response to antigenic stimulus', #fat
  'B cell mediated immunity', 'cellular response to metal ion', 'complement activation, classical pathway','lipopolysaccharide-mediated signaling pathway',
  'macrophage activation')
up <- subgo_up %>% filter(Description %in% up_terms)
down <- subgo_down %>% filter(Description %in% down_terms)
up$tissue <- factor(up$tissue, levels=c('Colon','Fat','Heart','Hippocampus','Kidney','Liver','Lung','Muscle','Spleen','Stomach','Testis','Thymus'))
down$tissue <- factor(down$tissue, levels=c('Colon','Fat','Heart','Hippocampus','Kidney','Liver','Lung','Muscle','Spleen','Stomach','Testis','Thymus'))

ggplot(up, aes(x=tissue, y=Description, size=Count, color=p.adjust)) +
  geom_point() + scale_color_gradient(low="#A11D64", high='grey', limits = c(0, 0.05), breaks=c(0.01,0.02,0.03,0.04,0.05)) +labs(x='', y='') +theme_classic() +
  theme(axis.text.x=element_text(angle=90, vjust=0.5, hjust=1))
ggsave('figs/fig3/tissues_upGO.pdf', height=4, width=5.5)

ggplot(down, aes(x=tissue, y=Description, size=Count, color=p.adjust)) +
  geom_point() + scale_color_gradient(low="#3D82D1", high='grey', limits = c(0, 0.05), breaks=c(0.01,0.02,0.03,0.04,0.05)) +labs(x='', y='') +theme_classic() +
  theme(axis.text.x=element_text(angle=90, vjust=0.5, hjust=1))
ggsave('figs/fig3/tissues_downGO.pdf', height=4, width=6)

## 被rescue频率最高的基因
rescued_up <- unlist(tissue_rescued_up, use.names=F)
tbup <- table(rescued_up)
tbup <- tbup[order(-tbup)] %>% as.data.frame() %>% group_by(Freq) %>% summarize(number=n(), genes=paste0(rescued_up, collapse=', '))
rescued_down <- unlist(tissue_rescued_down, use.names=F)
tbdown <- table(rescued_down)
tbdown <- tbdown[order(-tbdown)] %>% as.data.frame() %>% group_by(Freq) %>% summarize(number=n(), genes=paste0(rescued_down, collapse=', '))

ggplot(tbup, aes(x=Freq, y=number)) +
  geom_col(fill="#A11D64", width=0.7) + labs(x='Number of shared tissues/organs', y='Gene number') +
  geom_text(aes(label = number), vjust = - 0.2) + theme_classic()
ggsave('figs/fig3/tissuesDEGup_bar.pdf', width=4, height=4)

ggplot(tbdown, aes(x=Freq, y=number)) +
  geom_col(fill="#3D82D1", width=0.7) + labs(x='Number of shared tissues/organs', y='Gene number') +
  geom_text(aes(label = number), vjust = - 0.2) + theme_classic() + scale_x_continuous(breaks=seq(1,6))
ggsave('figs/fig3/tissuesDEGdown_bar.pdf', width=4, height=4)

## hUSI
source('HUSI/sc/hUSI.R')
# 转ID
mouse2human <- read.delim("~/mouse2human.txt", 
                   header = TRUE, 
                   stringsAsFactors = FALSE,
                   na.strings = "")  # 将空字符串转为NA

sc_harm <- readRDS('sc_harm.rds')
mouse2human1 <- mouse2human %>% filter(Gene_name %in% rownames(sc_harm)) %>% filter(!is.na(Human_gene_name)) 
mouse2human1 <- mouse2human1 %>% dplyr::select(c(Gene_name, Human_gene_name))
mouse2human1 <- mouse2human1 %>% group_by(Gene_name) %>% dplyr::slice(1) %>% ungroup() %>% as.data.frame() # 17018
length(unique(mouse2human1$Human_gene_name)) # 16116
# 找出多个小鼠ID对应一个人类ID的情况
countdf <- mouse2human1 %>% group_by(Human_gene_name) %>% summarise(count=n(), .groups='drop')
countdf1 <- countdf %>% filter(count>=2)
dup_genes <- countdf1$Human_gene_name

exp <- GetAssayData(sc_harm, assay='RNA', layer='data')
exp1 <- as.data.frame(exp[mouse2human1$Gene_name, ]) 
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
husi <- cal_hUSI(exp_human)
sc_harm$husi <- husi
SenClass = GMM_hUSI(husi)
sc_harm$senclass <- SenClass
saveRDS(sc_harm, 'sc_harm.rds')

sn_harm <- readRDS('sn_harm.rds')
mouse2human1 <- mouse2human %>% filter(Gene_name %in% rownames(sn_harm)) %>% filter(!is.na(Human_gene_name)) 
mouse2human1 <- mouse2human1 %>% dplyr::select(c(Gene_name, Human_gene_name))
mouse2human1 <- mouse2human1 %>% group_by(Gene_name) %>% dplyr::slice(1) %>% ungroup() %>% as.data.frame() # 17018
length(unique(mouse2human1$Human_gene_name)) # 16116
# 找出多个小鼠ID对应一个人类ID的情况
countdf <- mouse2human1 %>% group_by(Human_gene_name) %>% summarise(count=n(), .groups='drop')
countdf1 <- countdf %>% filter(count>=2)
dup_genes <- countdf1$Human_gene_name

exp <- GetAssayData(sn_harm, assay='RNA', layer='data')
exp1 <- as.data.frame(exp[mouse2human1$Gene_name, ]) 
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
husi <- cal_hUSI(exp_human)
sn_harm$husi <- husi
SenClass = GMM_hUSI(husi)
sn_harm$senclass <- SenClass
saveRDS(sn_harm, 'sn_harm.rds')

for (tis in unique(sn_harm$tissue)) {
  subt <- subset(sn_harm, tissue==tis)
  VlnPlot(subt, 'husi', group.by='group')
  ggsave(paste0('figs/fig3/husi/', tis, '.pdf'))
}

########################## 细胞层面
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')
# 找多组织共有的细胞
tb1 <- table(sc_harm$tissue, sc_harm$cluster)
tb2 <- table(sn_harm$tissue, sn_harm$cluster)
tb1 <- tb1[, colSums(tb1>0)>=2]
tb2 <- tb2[, colSums(tb2>0)>=2]

deg_clusters_AY <- data.frame()
deg_clusters_EA <- data.frame()
for (ct in c('T cell','Macrophage','Fibroblast','Plasma cell','Dendritic cell','B cell','Endothelial cell','Stromal cell','Neutrophil','Monocyte','NK cell','Proliferating B cell')) {
  sub <- subset(sc_harm, cluster==ct)
  Idents(sub) <- 'group'
  degAY <- FindMarkers(sub, ident.1 = 'Aged', ident.2 = 'Young', verbose = T, test.use = "MAST", only.pos = FALSE, logfc.threshold = 0, latent.vars = c("nCount_RNA"), min.pct = 0.01)
  degEA <- FindMarkers(sub, ident.1 = 'sEV', ident.2 = 'Aged', verbose = T, test.use = "MAST", only.pos = FALSE, logfc.threshold = 0, latent.vars = c("nCount_RNA"), min.pct = 0.01)
  degAY <- degAY %>% mutate(cluster=ct, method='scRNA-seq') %>% rownames_to_column('gene')
  degEA <- degEA %>% mutate(cluster=ct, method='scRNA-seq') %>% rownames_to_column('gene')
  deg_clusters_AY <- rbind(deg_clusters_AY, degAY)
  deg_clusters_EA <- rbind(deg_clusters_EA, degEA)
}
saveRDS(deg_clusters_AY, 'figs/fig3/deg_clusters_AY.rds')
saveRDS(deg_clusters_EA, 'figs/fig3/deg_clusters_EA.rds')

for (ct in c('T cell','Macrophage','Fibroblast','Plasma cell','Dendritic cell','B cell','Endothelial cell','Stromal cell','Adipocyte','Proliferating B cell')) {
  if (ct=='Macrophage') {sub <- subset(sn_harm, cluster %in% c('Macrophage', 'Monocyte-derived macrophage'))}
  else if (ct=='Fibroblast') {sub <- subset(sn_harm, cluster %in% c('Fibroblast', 'FAP', 'FAP/Fibroblast'))}
  else {sub <- subset(sn_harm, cluster==ct)}
  Idents(sub) <- 'group'
  degAY <- FindMarkers(sub, ident.1 = 'Aged', ident.2 = 'Young', verbose = T, test.use = "MAST", only.pos = FALSE, logfc.threshold = 0, latent.vars = c("nCount_RNA"), min.pct = 0.01)
  degEA <- FindMarkers(sub, ident.1 = 'sEV', ident.2 = 'Aged', verbose = T, test.use = "MAST", only.pos = FALSE, logfc.threshold = 0, latent.vars = c("nCount_RNA"), min.pct = 0.01)
  degAY <- degAY %>% mutate(cluster=ct, method='snRNA-seq') %>% rownames_to_column('gene')
  degEA <- degEA %>% mutate(cluster=ct, method='snRNA-seq') %>% rownames_to_column('gene')
  deg_clusters_AY <- rbind(deg_clusters_AY, degAY)
  deg_clusters_EA <- rbind(deg_clusters_EA, degEA)
}
saveRDS(deg_clusters_AY, 'figs/fig3/deg_clusters_AY.rds')
saveRDS(deg_clusters_EA, 'figs/fig3/deg_clusters_EA.rds')

## 整合
celltypeGO <- data.frame()
deg_clusters_AY <- readRDS('figs/fig3/deg_clusters_AY.rds')
deg_clusters_EA <- readRDS('figs/fig3/deg_clusters_EA.rds')
deg_clusters_AY <- deg_clusters_AY %>% filter(abs(avg_log2FC)>0.25 & p_val_adj<0.05)
deg_clusters_EA <- deg_clusters_EA %>% filter(abs(avg_log2FC)>0.25 & p_val_adj<0.05)
for (ct in unique(deg_clusters_AY$cluster)) {
  scAY <- deg_clusters_AY %>% filter(cluster==ct & method=='scRNA-seq')
  scEA <- deg_clusters_EA %>% filter(cluster==ct & method=='scRNA-seq')
  AYup <- (scAY %>% filter(avg_log2FC>0))$gene
  AYdown <- (scAY %>% filter(avg_log2FC<0))$gene
  EAup <- (scEA %>% filter(avg_log2FC>0))$gene
  EAdown <- (scEA %>% filter(avg_log2FC<0))$gene
  scup_rescue <- intersect(AYdown, EAup)
  scdown_rescue <- intersect(AYup, EAdown)

  snAY <- deg_clusters_AY %>% filter(cluster==ct & method=='snRNA-seq')
  snEA <- deg_clusters_EA %>% filter(cluster==ct & method=='snRNA-seq')
  AYup <- (snAY %>% filter(avg_log2FC>0))$gene
  AYdown <- (snAY %>% filter(avg_log2FC<0))$gene
  EAup <- (snEA %>% filter(avg_log2FC>0))$gene
  EAdown <- (snEA %>% filter(avg_log2FC<0))$gene
  snup_rescue <- intersect(AYdown, EAup)
  sndown_rescue <- intersect(AYup, EAdown)

  # 去掉在sc和sn中方向不一致的基因
  diffgenes <- c(intersect(scup_rescue, sndown_rescue), intersect(scdown_rescue, snup_rescue))
  scup_rescue <- scup_rescue[!(scup_rescue %in% diffgenes)]
  scdown_rescue <- scdown_rescue[!(scdown_rescue %in% diffgenes)]
  snup_rescue <- snup_rescue[!(snup_rescue %in% diffgenes)]
  sndown_rescue <- sndown_rescue[!(sndown_rescue %in% diffgenes)]

  rescue_up <- unique(c(scup_rescue, snup_rescue))
  rescue_down <- unique(c(scdown_rescue, sndown_rescue))
  if (length(rescue_up)>0) {
    up_entr <- mapIds(org.Mm.eg.db, keys = rescue_up, column = "ENTREZID", keytype = "SYMBOL")
    up_GO <- enrichGO(unlist(up_entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
    up_GO <- as.data.frame(up_GO) %>% mutate(celltype=ct, direction='up')
  } else {up_GO <- data.frame()}
  if (length(rescue_down)>0) {
    down_entr <- mapIds(org.Mm.eg.db, keys = rescue_down, column = "ENTREZID", keytype = "SYMBOL")
    down_GO <- enrichGO(unlist(down_entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
    down_GO <- as.data.frame(down_GO) %>% mutate(celltype=ct, direction='down')
  } else {down_GO <- data.frame()}
  
  celltypeGO <- rbind(celltypeGO, up_GO, down_GO)
}

deg_celltypes_AY <- readRDS('DEG/celltype/deg_celltypes_AY.rds') %>% filter(abs(avg_log2FC)>0.25 & p_val_adj<0.05)
deg_celltypes_EA <- readRDS('DEG/celltype/deg_celltypes_EA.rds') %>% filter(abs(avg_log2FC)>0.25 & p_val_adj<0.05)
celltype_do_go <- function(cell_type, dfAY=deg_celltypes_AY, dfEA=deg_celltypes_EA) {
  AY <- dfAY %>% filter(celltype==cell_type)
  EA <- dfEA %>% filter(celltype==cell_type)
  AYup <- (AY %>% filter(avg_log2FC>0))$gene
  AYdown <- (AY %>% filter(avg_log2FC<0))$gene
  EAup <- (EA %>% filter(avg_log2FC>0))$gene
  EAdown <- (EA %>% filter(avg_log2FC<0))$gene
  rescue_up <- intersect(AYdown, EAup)
  rescue_down <- intersect(AYup, EAdown)

  if (length(rescue_up)>0) {
    up_entr <- mapIds(org.Mm.eg.db, keys = rescue_up, column = "ENTREZID", keytype = "SYMBOL")
    up_GO <- enrichGO(unlist(up_entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
    up_GO <- as.data.frame(up_GO) %>% mutate(celltype=cell_type, direction='up')
  } else {up_GO <- data.frame()}
  if (length(rescue_down)>0) {
    down_entr <- mapIds(org.Mm.eg.db, keys = rescue_down, column = "ENTREZID", keytype = "SYMBOL")
    down_GO <- enrichGO(unlist(down_entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
    down_GO <- as.data.frame(down_GO) %>% mutate(celltype=cell_type, direction='down')
  } else {down_GO <- data.frame()}
  
  return(rbind(up_GO, down_GO))
}

for (ct in intersect(unique(deg_celltypes_AY$celltype), unique(deg_celltypes_EA$celltype))) {
  if (ct %in% c('Unknown','T cell','Macrophage','Fibroblast','Plasma cell','Dendritic cell','B cell','Endothelial cell','Stromal cell','Neutrophil','Monocyte','NK cell','Proliferating B cell',
    'Adipocyte','Monocyte-derived macrophage','FAP','FAP/Fibroblast','Proliferating cell')) {next}
  else {
    celltypeGO <- rbind(celltypeGO, celltype_do_go(ct))
  }
}  # 报错的细胞单独处理

sub_celltypes_AY <- deg_celltypes_AY %>% filter(celltype=='Proliferating cell')
sub_celltypes_EA <- deg_celltypes_EA %>% filter(celltype=='Proliferating cell')
for (tis in intersect(unique(sub_celltypes_AY$tissue), unique(sub_celltypes_EA$tissue))) {
  celltypeGO <- rbind(celltypeGO, celltype_do_go('Proliferating cell', dfAY=sub_celltypes_AY %>% filter(tissue==tis), dfEA=sub_celltypes_EA %>% filter(tissue==tis)))
  celltypeGO <- celltypeGO %>% mutate(celltype = ifelse(celltype=='Proliferating cell', paste0('Proliferating cell', ' (', tis, ')'), celltype))
}
saveRDS(celltypeGO, 'figs/fig3/celltypeGO.rds')

# 组织中双向增殖条目的解释sankey
terms <- c('positive regulation of cell cycle', 'DNA replication','nuclear division', "chromosome segregation")
tissues <- c('Lung','Stomach','Fat','Liver','Colon','Spleen','Muscle')
celltype_do_go <- function(cell_type, tis, dfAY=deg_celltypes_AY, dfEA=deg_celltypes_EA) {
  AY <- dfAY %>% filter(celltype==cell_type & tissue==tis)
  EA <- dfEA %>% filter(celltype==cell_type & tissue==tis)
  AYup <- (AY %>% filter(avg_log2FC>0))$gene
  AYdown <- (AY %>% filter(avg_log2FC<0))$gene
  EAup <- (EA %>% filter(avg_log2FC>0))$gene
  EAdown <- (EA %>% filter(avg_log2FC<0))$gene
  rescue_up <- intersect(AYdown, EAup)
  rescue_down <- intersect(AYup, EAdown)

  if (length(rescue_up)>0) {
    up_entr <- mapIds(org.Mm.eg.db, keys = rescue_up, column = "ENTREZID", keytype = "SYMBOL")
    up_GO <- enrichGO(unlist(up_entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
    up_GO <- as.data.frame(up_GO) %>% mutate(celltype=cell_type, tissue=tis, direction='up')
  } else {up_GO <- data.frame()}
  if (length(rescue_down)>0) {
    down_entr <- mapIds(org.Mm.eg.db, keys = rescue_down, column = "ENTREZID", keytype = "SYMBOL")
    down_GO <- enrichGO(unlist(down_entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = T)
    down_GO <- as.data.frame(down_GO) %>% mutate(celltype=cell_type, tissue=tis, direction='down')
  } else {down_GO <- data.frame()}
  
  return(rbind(up_GO, down_GO))
}

celltypeGO1 <- data.frame()
for (tis in tissues) {
  if (tis %in% c('Lung','Stomach','Colon','Spleen','Testis')) {sub <- subset(sc_harm, tissue==tis)} else {sub <- subset(sn_harm, tissue==tis)}
  cts <- unique(sub$cluster)
  for (ct in cts) {
    celltypeGO1 <- rbind(celltypeGO1, celltype_do_go(ct, tis))
  }
}
write.csv(celltypeGO1, 'figs/fig3/celltypeGO1.csv')
celltypeGO1 <- read.csv('figs/fig3/celltypeGO1.csv')
subGO <- subset(celltypeGO1, Description %in% terms & (tissue=='Lung' & direction=='up' | tissue=='Stomach' & direction=='up' | tissue=='Fat' & direction=='down' | tissue=='Spleen' & direction=='down' | tissue=='Muscle' & direction=='down' | tissue=='Colon' & direction=='down' | tissue=='Liver' & direction=='down'))
subGO <- subGO %>% filter(pvalue<0.01)

library(ggsankey)
subGO <- subGO %>% mutate(abb = sapply(celltype, function(ct) jian[[ct]]))
subGO1 <- subGO %>% select(tissue, abb, Description, direction)
nodedf <- subGO1 %>% make_long(tissue, abb, Description) 
nodedf$node <- factor(nodedf$node, levels = unique(rev(nodedf$node)))
nodedf$next_node <- factor(nodedf$next_node, levels = c(NA, rev(unique(subGO1$Description)), rev(unique(subGO1$abb))))
ggplot(nodedf, aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = node, label = node)) +
  geom_sankey(flow.alpha = 0.5, #条带不透明度
                  smooth = 7, #条带弯曲度
                  width = 0.18, #节点宽度
              ) + 
  geom_sankey_text(size = 3.2, color = 'black') +
  theme_void() +
  theme(legend.position = 'none') #隐藏图例
ggsave('figs/fig3/cellcycle_sankey.pdf', width=7, height=4)

## 分lineage
celltypeGO <- readRDS('figs/fig3/celltypeGO.rds')
immune <- c("Alveolar macrophage","Kupffer cell","Proliferating monocyte precursor","Myeloblast","Proliferating neutrophil precursor","Thymocyte","Proliferating thymocyte","NKT cell","Proliferating T cell",
  "T cell","Macrophage","Plasma cell","Dendritic cell","B cell","Neutrophil","Monocyte","NK cell","Proliferating B cell")
epi <- c("Enteroendocrine cell","Stem cell","Goblet cell","Transient-amplifying cell","Enterocyte","Progenitor cell","Alveolar cell","Proximal tubule cell","Distal tubule cell","Podocyte","Hepatocyte")
neuron <- c("DG neuron","CA neuron","Excitatory/inhibitory neuron","Interneuron")
glia <- c("Microglia","Astrocyte","Oligodendrocyte","OPC")
mesenchymal <- c("Hepatic stellate cell","Myofiber","Fibroblast","Stromal cell","Adipocyte")
other <- c("Erythroid cell","Proliferating erythroid progenitor","Endothelial cell","Proliferating cell (Lung)")

# 网络图数据准备
make_edges <- function(df) {
  #边文件
  go_data <- df[, c("Description", "geneID")]
  # 3. 将geneID字符串拆分为基因列表
  go_data$gene_list <- strsplit(go_data$geneID, "/")
  go_data <- go_data %>% group_by(Description) %>% summarize(union_genes=list(unique(unlist(gene_list))), .groups='drop')
  # 4. 创建所有可能的GO条目对
  n <- nrow(go_data)
  edges <- data.frame()
  # 5. 计算每对GO条目的共享基因数
  for(i in 1:(n-1)) {
    for(j in (i+1):n) {
      genes_i <- go_data$union_genes[[i]]
      genes_j <- go_data$union_genes[[j]]
      # 计算交集（共享基因）
      shared_genes <- intersect(genes_i, genes_j)
      shared_count <- length(shared_genes)
      # 计算Jaccard相似性系数
      union_count <- length(union(genes_i, genes_j))
      jaccard_index <- ifelse(union_count > 0, shared_count / union_count, 0)
      # 只保留有共享基因的边（可选）
      edges <- rbind(edges, data.frame(
          GO_Term_A = go_data$Description[i],
          GO_Term_B = go_data$Description[j],
          Shared_Genes = shared_count,
          Jaccard_Index = jaccard_index,
          stringsAsFactors = FALSE
        ))
    }
  }
  return(edges)
}
preparing_for_network <- function(up_terms, down_terms, godf, lineage) {
  goup <- godf %>% filter(direction=='up' & Description %in% up_terms)
  godown <- godf %>% filter(direction=='down' & Description %in% down_terms)
  
  #节点文件
  up_node <- goup %>% select(c(Description, Count, celltype)) %>% pivot_wider(names_from=celltype, values_from=Count)
  up_node[is.na(up_node)] <- 0
  up_node$total_count <- rowSums(up_node[, 2:ncol(up_node)])
  write.table(up_node, paste0('figs/fig3/celltypes/', lineage, '/up_nodes.txt'), sep = "\t", row.names=F, quote = FALSE)
  down_node <- godown %>% select(c(Description, Count, celltype)) %>% pivot_wider(names_from=celltype, values_from=Count)
  down_node[is.na(down_node)] <- 0
  down_node$total_count <- rowSums(down_node[, 2:ncol(down_node)])
  write.table(down_node, paste0('figs/fig3/celltypes/', lineage, '/down_nodes.txt'), sep = "\t", row.names=F, quote = FALSE)
  
  edges_up <- make_edges(goup)
  edges_down <- make_edges(godown)
  write.table(edges_up, paste0('figs/fig3/celltypes/', lineage, '/up_edges.txt'), sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(edges_down, paste0('figs/fig3/celltypes/', lineage, '/down_edges.txt'), sep = "\t", row.names = FALSE, quote = FALSE)
}
# 去掉双向的行
remove_duplicated <- function(subgo) {
  duplicated <- subgo %>% group_by(celltype, Description) %>% summarize(count=n(), .groups='drop') %>% filter(count==2)
  subgo1 <- data.frame()
  for (ct in unique(subgo$celltype)) {
    sub <- subgo %>% filter(celltype==ct)
    sub_dup <- duplicated %>% filter(celltype==ct)
    sub <- sub %>% filter(!(Description %in% sub_dup$Description))
    subgo1 <- rbind(subgo1, sub)
  }
  return(subgo1)
}
celltypeGO <- remove_duplicated(celltypeGO)

immuneGO <- celltypeGO %>% filter(celltype %in% immune & p.adjust<0.05)
df <- immuneGO %>% group_by(Description) %>% summarise(up_num=sum(direction=='up'), down_num=sum(direction=='down'), .groups='drop')
up_terms <- c('MHC class II protein complex assembly', # T/Pla/neutr/mono/proB/AvMac/Promono/Myebla/Proneutr
  'regulation of antigen processing and presentation', 
  'ribosomal small subunit biogenesis',
  'sequestering of actin monomers', # B
  'T cell differentiation' # Thymo
)
down_terms <- c('type II hypersensitivity',
  'killing by host of symbiont cells',
  'chronic inflammatory response',
  'acute inflammatory response to antigenic stimulus',
  'collagen catabolic process')
preparing_for_network(up_terms, down_terms, immuneGO, 'immune')
unique(immuneGO$celltype)
colors <- c('Alveolar macrophage'='#792A55', 'B cell'='#D98CC9', 'Dendritic cell'='#6595DD', 'Kupffer cell'='#E9BCC1', 'Macrophage'='#9B809B', 'Monocyte'='#4A9E65',
  'Myeloblast'='#B66146', 'Neutrophil'='#F4E500', 'NK cell'='#2A8D84', 'Plasma cell'='#FA00AA', 'Proliferating B cell'='#FBC480', 'Proliferating monocyte precursor'='#98920D',
  'Proliferating neutrophil precursor'='#5F4440', 'T cell'='#FF260D', 'Thymocyte'='#B681FD', 'NKT cell'='#0066BE', 'Proliferating T cell'='#F99167', 'Proliferating thymocyte'='#D7D4B0')

epiGO <- celltypeGO %>% filter(celltype %in% epi & p.adjust<0.05)
df <- epiGO %>% group_by(Description) %>% summarise(up_num=sum(direction=='up'), down_num=sum(direction=='down'), .groups='drop')
up_terms <- c('ribosome assembly', # stem,goblet,TA 
'lipid transport', # progen/distal
'organic hydroxy compound catabolic process', # enterocyte
'aromatic amino acid family catabolic process', # Hepa
'iron-sulfur cluster assembly' # proximal
)
down_terms <- c('response to muscle stretch', # stem,glob,TA,enterocyte,prox,hepa
'chaperone-mediated protein folding',
'hydrogen peroxide catabolic process', # Alv
'miRNA transcription','regulation of monocyte differentiation')
preparing_for_network(up_terms, down_terms, epiGO, 'epi')
unique(epiGO$celltype)
colors <- c('Distal tubule cell'='#BC416F', 'Enterocyte'='#221CFB', 'Goblet cell'='#D0D7D1', 'Hepatocyte'='#CBC5FE', 'Proximal tubule cell'='#8572EF', 'Stem cell'='#958C00',
  'Transient-amplifying cell'='#0DD0FD', 'Alveolar cell'='#00E982', 'Progenitor cell'='#912471')

neuronGO <- celltypeGO %>% filter(celltype %in% neuron & p.adjust<0.05)
df <- neuronGO %>% group_by(Description) %>% summarise(up_num=sum(direction=='up'), down_num=sum(direction=='down'), .groups='drop')
up_terms <- c('cognition', # CA,inter 
'learning or memory', 
'positive regulation of cell projection organization', # DG
'regulation of organ growth' # E/I
)
down_terms <- c('cellular response to metal ion', #E/I, INTER
'chaperone-mediated autophagy', # CA
'aerobic electron transport chain', # DG
'regulation of mRNA splicing, via spliceosome'
)
preparing_for_network(up_terms, down_terms, neuronGO, 'neuron')
unique(neuronGO$celltype)
colors <- c('DG neuron'="#FE74DB", 'CA neuron'="#FD16E2", 'Excitatory/inhibitory neuron'="#1C5C6D", 'Interneuron'="#732DB5")

gliaGO <- celltypeGO %>% filter(celltype %in% glia & p.adjust<0.05)
df <- gliaGO %>% group_by(Description) %>% summarise(up_num=sum(direction=='up'), down_num=sum(direction=='down'), .groups='drop')
up_terms <- c('regulation of mRNA processing', # microglia 
'unsaturated fatty acid biosynthetic process' # Olig
)
down_terms <- c('chaperone-mediated autophagy', # Astr
'response to steroid hormone','synaptic signaling via neuropeptide', # olig
'regulation of mRNA splicing, via spliceosome' #OPC
)
preparing_for_network(up_terms, down_terms, gliaGO, 'glia')
unique(gliaGO$celltype)
colors <- c('Microglia'="#B9147F", 'Oligodendrocyte'="#FD9796", 'Astrocyte'="#88C86C", 'OPC'="#9B207F")

mesenGO <- celltypeGO %>% filter(celltype %in% mesenchymal & p.adjust<0.05)
df <- mesenGO %>% group_by(Description) %>% summarise(up_num=sum(direction=='up'), down_num=sum(direction=='down'), .groups='drop')
up_terms <- c('glucose catabolic process', # fib,myo 
'regulation of receptor clustering', # stromal
'amino acid biosynthetic process', # Hep
'spliceosomal complex assembly', #Myo
'response to transforming growth factor beta' #fib
)
down_terms <- c('complement activation', # fib,adi,hep
'positive regulation of inflammatory response',
'aerobic electron transport chain', # myo
'cellular oxidant detoxification' 
)
preparing_for_network(up_terms, down_terms, mesenGO, 'mesenchymal')
unique(mesenGO$celltype)
colors <- c('Fibroblast'="#81836A", 'Hepatic stellate cell'="#B4E5E1", 'Myofiber'="#D6EAA5", 'Stromal cell'="#F82F7C", 'Adipocyte'='#32FF0D')

otherGO <- celltypeGO %>% filter(celltype %in% other & p.adjust<0.05)
df <- otherGO %>% group_by(Description) %>% summarise(up_num=sum(direction=='up'), down_num=sum(direction=='down'), .groups='drop')
up_terms <- c('regulation of endothelial cell development', 
'antigen processing and presentation of exogenous peptide antigen',
'regulation of interleukin-13 production'
)
down_terms <- c('humoral immune response', 
'leukocyte aggregation',
'defense response to bacterium'
)
preparing_for_network(up_terms, down_terms, otherGO, 'other')
unique(otherGO$celltype)
colors <- c('Endothelial cell'="#8C75A5", 'Proliferating cell (Lung)'="#C03DC8", 'Proliferating erythroid progenitor'="#80DA7E", "Erythroid cell"="#3C896B")

# 画图例
# 创建一个只包含图例的函数
plot_legend_only <- function(colors, lineage) {
  # 创建一个空的ggplot，只显示图例
  p <- ggplot() +
    geom_point(data = data.frame(x = 0, y = 0, id_ct = names(colors)),
               aes(x = x, y = y, color = id_ct),
               size = 0, alpha = 0) +
    scale_color_manual(
      values = colors,
      breaks = levels(as.factor(names(colors)))
    ) +
    theme_void() +
    theme(
      legend.position = "right",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.4, "cm"),
    ) +
    guides(
      color = guide_legend(
        ncol = 6,  # 设置列数
        override.aes = list(size = 2.5, alpha = 1, shape = 16)
      )
    )
  ggsave(paste0('figs/fig3/celltypes/', lineage, '/legend.pdf'), width=15, height=7)
}
plot_legend_only(colors, 'immune')
plot_legend_only(colors, 'epi')
plot_legend_only(colors, 'neuron')
plot_legend_only(colors, 'glia')
plot_legend_only(colors, 'mesenchymal')
plot_legend_only(colors, 'other')

# 方块图例
colorls <- list('Alveolar macrophage'='#792A55', 'B cell'='#D98CC9', 'Dendritic cell'='#6595DD', 'Kupffer cell'='#E9BCC1', 'Macrophage'='#9B809B', 'Monocyte'='#4A9E65',
  'Myeloblast'='#B66146', 'Neutrophil'='#F4E500', 'NK cell'='#2A8D84', 'Plasma cell'='#FA00AA', 'Proliferating B cell'='#FBC480', 'Proliferating monocyte precursor'='#98920D',
  'Proliferating neutrophil precursor'='#5F4440', 'T cell'='#FF260D', 'Thymocyte'='#B681FD', 'NKT cell'='#0066BE', 'Proliferating T cell'='#F99167', 'Proliferating thymocyte'='#D7D4B0',
  'Distal tubule cell'='#BC416F', 'Enterocyte'='#221CFB', 'Goblet cell'='#D0D7D1', 'Hepatocyte'='#CBC5FE', 'Proximal tubule cell'='#8572EF', 'Stem cell'='#958C00',
  'Transient-amplifying cell'='#0DD0FD', 'Alveolar cell'='#00E982', 'Progenitor cell'='#912471',
  'Fibroblast'="#81836A", 'Hepatic stellate cell'="#B4E5E1", 'Myofiber'="#D6EAA5", 'Stromal cell'="#F82F7C", 'Adipocyte'='#32FF0D',
  'DG neuron'="#FE74DB", 'CA neuron'="#FD16E2", 'Excitatory/inhibitory neuron'="#1C5C6D", 'Interneuron'="#732DB5",
  'Microglia'="#B9147F", 'Oligodendrocyte'="#FD9796", 'Astrocyte'="#88C86C", 'OPC'="#9B207F",
  'Endothelial cell'="#8C75A5", 'Proliferating cell (Lung)'="#C03DC8", 'Proliferating erythroid progenitor'="#80DA7E", "Erythroid cell"="#3C896B")
colordf <- data.frame(cluster=names(colorls))
colordf <- colordf %>% mutate(color=sapply(cluster, function(ct) colorls[[ct]]))
colordf <- colordf %>% mutate(abb=sapply(cluster, function(ct) jian[[ct]]))
colordf$abb[colordf$cluster=='Proliferating cell (Lung)'] <- 'PC (Lung)'
ggplot(colordf, aes(x = seq_along(abb), y = 0, fill = color)) +
  geom_tile(width = 0.8, height = 0.1) +
  scale_fill_identity() +
  scale_x_continuous(breaks = 1:length(colordf$abb), 
                     labels = colordf$abb) + coord_cartesian(ylim = c(-0.01, 1.4)) +
  theme_void() +
  theme(legend.position = "none", 
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size=8), 
        axis.ticks = element_blank(), 
        axis.text.y = element_blank(), 
        axis.title = element_blank())
ggsave('figs/fig3/legend_rect.pdf', height=3, width=7)

## 被rescue频率最高的基因
celltype_rescued_up <- list()
celltype_rescued_down <- list()
deg_clusters_AY <- readRDS('figs/fig3/deg_clusters_AY.rds')
deg_clusters_EA <- readRDS('figs/fig3/deg_clusters_EA.rds')
deg_clusters_AY <- deg_clusters_AY %>% filter(abs(avg_log2FC)>0.25 & p_val_adj<0.05)
deg_clusters_EA <- deg_clusters_EA %>% filter(abs(avg_log2FC)>0.25 & p_val_adj<0.05)
for (ct in unique(deg_clusters_AY$cluster)) {
  scAY <- deg_clusters_AY %>% filter(cluster==ct & method=='scRNA-seq')
  scEA <- deg_clusters_EA %>% filter(cluster==ct & method=='scRNA-seq')
  AYup <- (scAY %>% filter(avg_log2FC>0))$gene
  AYdown <- (scAY %>% filter(avg_log2FC<0))$gene
  EAup <- (scEA %>% filter(avg_log2FC>0))$gene
  EAdown <- (scEA %>% filter(avg_log2FC<0))$gene
  scup_rescue <- intersect(AYdown, EAup)
  scdown_rescue <- intersect(AYup, EAdown)

  snAY <- deg_clusters_AY %>% filter(cluster==ct & method=='snRNA-seq')
  snEA <- deg_clusters_EA %>% filter(cluster==ct & method=='snRNA-seq')
  AYup <- (snAY %>% filter(avg_log2FC>0))$gene
  AYdown <- (snAY %>% filter(avg_log2FC<0))$gene
  EAup <- (snEA %>% filter(avg_log2FC>0))$gene
  EAdown <- (snEA %>% filter(avg_log2FC<0))$gene
  snup_rescue <- intersect(AYdown, EAup)
  sndown_rescue <- intersect(AYup, EAdown)

  # 去掉在sc和sn中方向不一致的基因
  diffgenes <- c(intersect(scup_rescue, sndown_rescue), intersect(scdown_rescue, snup_rescue))
  scup_rescue <- scup_rescue[!(scup_rescue %in% diffgenes)]
  scdown_rescue <- scdown_rescue[!(scdown_rescue %in% diffgenes)]
  snup_rescue <- snup_rescue[!(snup_rescue %in% diffgenes)]
  sndown_rescue <- sndown_rescue[!(sndown_rescue %in% diffgenes)]

  rescue_up <- unique(c(scup_rescue, snup_rescue))
  rescue_down <- unique(c(scdown_rescue, sndown_rescue))
  if (length(rescue_up)>0) {
    celltype_rescued_up[[ct]] <- rescue_up
  } 
  if (length(rescue_down)>0) {
    celltype_rescued_down[[ct]] <- rescue_down
  }
}

deg_celltypes_AY <- readRDS('DEG/celltype/deg_celltypes_AY.rds') %>% filter(abs(avg_log2FC)>0.25 & p_val_adj<0.05)
deg_celltypes_EA <- readRDS('DEG/celltype/deg_celltypes_EA.rds') %>% filter(abs(avg_log2FC)>0.25 & p_val_adj<0.05)
get_deg <- function(cell_type, dfAY=deg_celltypes_AY, dfEA=deg_celltypes_EA) {
  AY <- dfAY %>% filter(celltype==cell_type)
  EA <- dfEA %>% filter(celltype==cell_type)
  AYup <- (AY %>% filter(avg_log2FC>0))$gene
  AYdown <- (AY %>% filter(avg_log2FC<0))$gene
  EAup <- (EA %>% filter(avg_log2FC>0))$gene
  EAdown <- (EA %>% filter(avg_log2FC<0))$gene
  rescue_up <- intersect(AYdown, EAup)
  rescue_down <- intersect(AYup, EAdown)

  return(list(rescue_up, rescue_down))
}

for (ct in intersect(unique(deg_celltypes_AY$celltype), unique(deg_celltypes_EA$celltype))) {
  if (ct %in% c('Unknown','T cell','Macrophage','Fibroblast','Plasma cell','Dendritic cell','B cell','Endothelial cell','Stromal cell','Neutrophil','Monocyte','NK cell','Proliferating B cell',
    'Adipocyte','Monocyte-derived macrophage','FAP','FAP/Fibroblast','Proliferating cell')) {next}
  else {
    rescue_up <- get_deg(ct)[[1]]
    rescue_down <- get_deg(ct)[[2]]
    if (length(rescue_up)>0) {
      celltype_rescued_up[[ct]] <- rescue_up
    } 
    if (length(rescue_down)>0) {
      celltype_rescued_down[[ct]] <- rescue_down
    }
  }
}  

sub_celltypes_AY <- deg_celltypes_AY %>% filter(celltype=='Proliferating cell')
sub_celltypes_EA <- deg_celltypes_EA %>% filter(celltype=='Proliferating cell')
for (tis in intersect(unique(sub_celltypes_AY$tissue), unique(sub_celltypes_EA$tissue))) {
  rescue_up <- get_deg('Proliferating cell', dfAY=sub_celltypes_AY %>% filter(tissue==tis), dfEA=sub_celltypes_EA %>% filter(tissue==tis))[[1]]
  rescue_down <- get_deg('Proliferating cell', dfAY=sub_celltypes_AY %>% filter(tissue==tis), dfEA=sub_celltypes_EA %>% filter(tissue==tis))[[2]]
  if (length(rescue_up)>0) {
    celltype_rescued_up[[paste0('Proliferating cell', ' (', tis, ')')]] <- rescue_up
  } 
  if (length(rescue_down)>0) {
    celltype_rescued_down[[paste0('Proliferating cell', ' (', tis, ')')]] <- rescue_down
  }
}

rescued_up <- unlist(celltype_rescued_up, use.names=F)
tbup <- table(rescued_up)
tbup <- tbup[order(-tbup)] %>% as.data.frame() %>% group_by(Freq) %>% summarize(number=n(), genes=paste0(rescued_up, collapse=', '))
rescued_down <- unlist(celltype_rescued_down, use.names=F)
tbdown <- table(rescued_down)
tbdown <- tbdown[order(-tbdown)] %>% as.data.frame() %>% group_by(Freq) %>% summarize(number=n(), genes=paste0(rescued_down, collapse=', '))

ggplot(tbup, aes(x=Freq, y=number)) +
  geom_col(fill="#A11D64", width=0.7) + labs(x='Number of shared celltypes', y='Gene number') +
  geom_text(aes(label = number), vjust = - 0.2) + theme_classic() + scale_x_continuous(breaks=seq(1,17))
ggsave('figs/fig3/celltypesDEGup_bar.pdf', width=6, height=4)

ggplot(tbdown, aes(x=Freq, y=number)) +
  geom_col(fill="#3D82D1", width=0.7) + labs(x='Number of shared celltypes', y='Gene number') +
  geom_text(aes(label = number), vjust = - 0.2) + theme_classic() + scale_x_continuous(breaks=seq(1,21))
ggsave('figs/fig3/celltypesDEGdown_bar.pdf', width=6, height=4)

# DEG 频率点图
# 组织
rescued_up <- unlist(tissue_rescued_up, use.names=F)
tis_tbup <- as.data.frame(table(rescued_up))
colnames(tis_tbup) <- c('gene','tis_freq')
rescued_down <- unlist(tissue_rescued_down, use.names=F)
tis_tbdown <- as.data.frame(table(rescued_down))
colnames(tis_tbdown) <- c('gene','tis_freq') 
# 细胞
rescued_up <- unlist(celltype_rescued_up, use.names=F)
ct_tbup <- as.data.frame(table(rescued_up))
colnames(ct_tbup) <- c('gene','ct_freq')
rescued_down <- unlist(celltype_rescued_down, use.names=F)
ct_tbdown <- as.data.frame(table(rescued_down))
colnames(ct_tbdown) <- c('gene','ct_freq')

up <- inner_join(tis_tbup, ct_tbup, by='gene')
down <- inner_join(tis_tbdown, ct_tbdown, by='gene')
uplabel <- up %>% filter(gene %in% c('Sltm','Rps27rt','Rpl35','Sod1','Cat','Cd36','Lmna','mt-Cytb','Gstp1','Rpl34','Gm2000','Map7','Cd74'))
downlabel <- down %>% filter(gene %in% c('Fkbp5','Gda','Lyz2','C1qb','S100a8','Ighg1','Wfdc17','S100a6','Ngp','Retnlg','S100a9','Camp','Ltf'))
ggplot(up, aes(x=tis_freq, y=ct_freq)) + geom_point(color="#A11D64", alpha=0.3, size=6) + labs(x='Tissue/Organ frequency', y='Cell type frequency', title='Upregulated rescued DEGs') + 
  geom_text_repel(uplabel, mapping=aes(label=gene), fontface='italic') + theme_classic() +
  scale_y_continuous(limits=c(0,17), breaks=seq(0,15,5)) + scale_x_continuous(limits=c(0.5,5), breaks=seq(1,5))
ggsave('figs/fig3/DEGfreq_up.pdf', height=3, width=3)
ggplot(down, aes(x=tis_freq, y=ct_freq)) + geom_point(color='#3D82D1', alpha=0.3, size=6) + theme_classic() + labs(x='Tissue/Organ frequency', y='Cell type frequency', title='Downregulated rescued DEGs') +
  geom_text_repel(downlabel, mapping=aes(label=gene), fontface='italic') + theme_classic() +
  scale_y_continuous(limits=c(0,21), breaks=seq(0,20,5)) + scale_x_continuous(limits=c(0.5,6), breaks=seq(1,6))
ggsave('figs/fig3/DEGfreq_down.pdf', height=3, width=3)

# 看 Sltm 
deg_celltypes_AY <- readRDS('DEG/celltype/deg_celltypes_AY.rds') %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
deg_celltypes_EA <- readRDS('DEG/celltype/deg_celltypes_EA.rds') %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
deg_clusters_AY <- readRDS('figs/fig3/deg_clusters_AY.rds') %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
deg_clusters_EA <- readRDS('figs/fig3/deg_clusters_EA.rds') %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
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

sltmAY_ct <- deg_celltypes_AY %>% filter(gene=='Sltm' & !celltype %in% c('Unknown','T cell','Macrophage','Fibroblast','Plasma cell','Dendritic cell','B cell','Endothelial cell','Stromal cell','Neutrophil','Monocyte','NK cell','Proliferating B cell',
  'Adipocyte','Monocyte-derived macrophage','FAP','FAP/Fibroblast','Proliferating cell'))
sltmEA_ct <- deg_celltypes_EA %>% filter(gene=='Sltm' & !celltype %in% c('Unknown','T cell','Macrophage','Fibroblast','Plasma cell','Dendritic cell','B cell','Endothelial cell','Stromal cell','Neutrophil','Monocyte','NK cell','Proliferating B cell',
  'Adipocyte','Monocyte-derived macrophage','FAP','FAP/Fibroblast','Proliferating cell'))
sltmAY_ct1 <- sltmAY_ct[, c('celltype','avg_log2FC')] 
sltmEA_ct1 <- sltmEA_ct[, c('celltype','avg_log2FC')]
colnames(sltmAY_ct1) <- c('celltype','AYlog2FC')
colnames(sltmEA_ct1) <- c('celltype','EAlog2FC')
sltm_ct <- left_join(sltmAY_ct1, sltmEA_ct1, by='celltype')
sltm_ct <- sltm_ct %>% mutate(abb=sapply(celltype, function(x) jian[[x]]))
sltm_ct <- sltm_ct[, c('abb','AYlog2FC','EAlog2FC')]

sltmAY_clu <- deg_clusters_AY %>% filter(gene=='Sltm') %>% mutate(abb=sapply(cluster, function(x) jian[[x]])) %>% mutate(abb=paste0(abb,' (',method,')'))
sltmEA_clu <- deg_clusters_EA %>% filter(gene=='Sltm') %>% mutate(abb=sapply(cluster, function(x) jian[[x]])) %>% mutate(abb=paste0(abb,' (',method,')'))
sltmAY_clu1 <- sltmAY_clu[, c('abb','avg_log2FC')] 
sltmEA_clu1 <- sltmEA_clu[, c('abb','avg_log2FC')]
colnames(sltmAY_clu1) <- c('abb','AYlog2FC')
colnames(sltmEA_clu1) <- c('abb','EAlog2FC')
sltm_clu <- left_join(sltmAY_clu1, sltmEA_clu1, by='abb')

sltm_celltype <- rbind(sltm_clu, sltm_ct)
sltm_celltype[is.na(sltm_celltype)] <- 0
sltm_celltype <- sltm_celltype %>% mutate(rescued=(AYlog2FC<0 & EAlog2FC>0))
sltm_celltype$abb <- as.character(sltm_celltype$abb)
#sltm_celltype$abb[sltm_celltype$rescued==F]
sltm_celltype$abb <- factor(sltm_celltype$abb, levels=c("Plasma (scRNA-seq)", "DC (scRNA-seq)","BC (scRNA-seq)", "Mono (scRNA-seq)", "Stem","Goblet","Entero","PT","AM","Alveolar","Parietal","Neck","Isthmus","Foveolar","P-Mono","Thymo","DT",
  "TC (snRNA-seq)",'Microglia',"Macro (snRNA-seq)","FAP/Fib (snRNA-seq)", "Plasma (snRNA-seq)","DC (snRNA-seq)","BC (snRNA-seq)","Endo (snRNA-seq)","Adipo (snRNA-seq)", "P-BC (snRNA-seq)","Endocardial","Kupffer","Hepato","Myofib"))
write.csv(sltm_celltype, 'figs/fig3/sltm.csv', row.names=F)
ggplot(sltm_celltype, aes(x=abb, y=AYlog2FC)) + geom_col(width=0.8, fill='#FD9796', alpha=0.5) +
  labs(x='',y='log2FC', title='Sltm expression change in different cell types') + theme_classic() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + scale_y_continuous(limits=c(-2,3))
ggsave('figs/fig3/sltm_change_aged.pdf', width=5, height=3.5)
ggplot(sltm_celltype, aes(x=abb, y=EAlog2FC)) + geom_col(width=0.8, fill='#81DA7D', alpha=0.5) +
  labs(x='',y='log2FC', title='Sltm expression change in different cell types') + theme_classic() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + scale_y_continuous(limits=c(-2,3))
ggsave('figs/fig3/sltm_change_sev.pdf', width=5, height=3.5)

deg_tissues_AY <- readRDS('DEG/tissue/deg_tissues_AY.rds')
deg_tissues_EA <- readRDS('DEG/tissue/deg_tissues_EA.rds')
deg_tissues_AYdf <- data.frame()
deg_tissues_EAdf <- data.frame()
for (tis in names(deg_tissues_AY)) {
  subAY <- deg_tissues_AY[[tis]] %>% mutate(tissue=tis) %>% rownames_to_column('gene')
  subEA <- deg_tissues_EA[[tis]] %>% mutate(tissue=tis) %>% rownames_to_column('gene')
  deg_tissues_AYdf <- rbind(deg_tissues_AYdf, subAY)
  deg_tissues_EAdf <- rbind(deg_tissues_EAdf, subEA)
}
deg_tissues_AYdf <- deg_tissues_AYdf %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
deg_tissues_EAdf <- deg_tissues_EAdf %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25)
sltmAY_tis <- deg_tissues_AYdf %>% filter(gene=='Sltm')
sltmEA_tis <- deg_tissues_EAdf %>% filter(gene=='Sltm')
sltmAY_tis1 <- sltmAY_tis[, c('tissue','avg_log2FC')] 
sltmEA_tis1 <- sltmEA_tis[, c('tissue','avg_log2FC')]
colnames(sltmAY_tis1) <- c('tissue','AYlog2FC')
colnames(sltmEA_tis1) <- c('tissue','EAlog2FC')
sltm_tis <- left_join(sltmAY_tis1, sltmEA_tis1, by='tissue')

sltm_tis[is.na(sltm_tis)] <- 0
sltm_tis <- sltm_tis %>% mutate(rescued=(AYlog2FC<0 & EAlog2FC>0))
#sltm_tis$tissue[sltm_tis$rescued==T]
sltm_tis$tissue <- factor(sltm_tis$tissue, levels=c('Colon','Lung','Spleen','Stomach','Thymus','Fat','Heart','Muscle'))
ggplot(sltm_tis, aes(x=tissue, y=AYlog2FC)) + geom_col(width=0.8, fill='#FD9796', alpha=0.5) +
  labs(x='',y='log2FC', title='Sltm expression change in different tissues') + theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) + scale_y_continuous(limits=c(-2,3))
ggsave('figs/fig3/sltm_change_aged_tis.pdf', width=3, height=3)
ggplot(sltm_tis, aes(x=tissue, y=EAlog2FC)) + geom_col(width=0.8, fill='#81DA7D', alpha=0.5) +
  labs(x='',y='log2FC', title='Sltm expression change in different tissues') + theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) + scale_y_continuous(limits=c(-2,3))
ggsave('figs/fig3/sltm_change_sev_tissue.pdf', width=3, height=3)

# 看Fkbp5/Gda
AY_ct <- deg_celltypes_AY %>% filter(gene=='Fkbp5' & !celltype %in% c('Unknown','T cell','Macrophage','Fibroblast','Plasma cell','Dendritic cell','B cell','Endothelial cell','Stromal cell','Neutrophil','Monocyte','NK cell','Proliferating B cell',
  'Adipocyte','Monocyte-derived macrophage','FAP','FAP/Fibroblast','Proliferating cell'))
EA_ct <- deg_celltypes_EA %>% filter(gene=='Fkbp5' & !celltype %in% c('Unknown','T cell','Macrophage','Fibroblast','Plasma cell','Dendritic cell','B cell','Endothelial cell','Stromal cell','Neutrophil','Monocyte','NK cell','Proliferating B cell',
  'Adipocyte','Monocyte-derived macrophage','FAP','FAP/Fibroblast','Proliferating cell'))
AY_ct1 <- AY_ct[, c('celltype','avg_log2FC')] 
EA_ct1 <- EA_ct[, c('celltype','avg_log2FC')]
colnames(AY_ct1) <- c('celltype','AYlog2FC')
colnames(EA_ct1) <- c('celltype','EAlog2FC')
ct <- left_join(AY_ct1, EA_ct1, by='celltype')
ct <- ct %>% mutate(abb=sapply(celltype, function(x) jian[[x]]))
ct <- ct[, c('abb','AYlog2FC','EAlog2FC')]

AY_clu <- deg_clusters_AY %>% filter(gene=='Fkbp5') %>% mutate(abb=sapply(cluster, function(x) jian[[x]])) %>% mutate(abb=paste0(abb,' (',method,')'))
EA_clu <- deg_clusters_EA %>% filter(gene=='Fkbp5') %>% mutate(abb=sapply(cluster, function(x) jian[[x]])) %>% mutate(abb=paste0(abb,' (',method,')'))
AY_clu1 <- AY_clu[, c('abb','avg_log2FC')] 
EA_clu1 <- EA_clu[, c('abb','avg_log2FC')]
colnames(AY_clu1) <- c('abb','AYlog2FC')
colnames(EA_clu1) <- c('abb','EAlog2FC')
clu <- left_join(AY_clu1, EA_clu1, by='abb')

celltype <- rbind(clu, ct)
celltype[is.na(celltype)] <- 0
celltype <- celltype %>% mutate(rescued=(AYlog2FC>0 & EAlog2FC<0))
celltype$abb <- as.character(celltype$abb)
write.csv(celltype, 'figs/fig3/gda.csv', row.names=F)
celltype$abb <- factor(celltype$abb, levels=c("TC (scRNA-seq)",'Macro (scRNA-seq)',"DC (scRNA-seq)","BC (scRNA-seq)", 'Endo (scRNA-seq)',"Mono (scRNA-seq)",'Stem',"Entero",'PT','AM','Parietal','Neck','Chief','Isthmus','Endocrine','Foveolar','Thymo','P-Thymo','Progenitor',
  'BC (snRNA-seq)','Endocardial','Kupffer','Macro (snRNA-seq)','FAP/Fib (snRNA-seq)','Myofib'))
ggplot(celltype, aes(x=abb, y=AYlog2FC)) + geom_col(width=0.8, fill='#FD9796', alpha=0.5) +
  labs(x='',y='log2FC', title='Fkbp5 expression change in different cell types') + theme_classic() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + scale_y_continuous(limits=c(-3.5,3), breaks=c(seq(-3, 2, 1)))
ggsave('figs/fig3/Fkbp5_change_aged.pdf', width=5, height=3.5)
ggplot(celltype, aes(x=abb, y=EAlog2FC)) + geom_col(width=0.8, fill='#81DA7D', alpha=0.5) +
  labs(x='',y='log2FC', title='Fkbp5 expression change in different cell types') + theme_classic() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + scale_y_continuous(limits=c(-3.5,3), breaks=c(seq(-3, 2, 1)))
ggsave('figs/fig3/Fkbp5_change_sev.pdf', width=5, height=3.5)

# downregulated 的sankey
library(ggsankey)

tissueGO <- readRDS('figs/fig3/tissues_go.rds')
deg_celltypes_AY <- readRDS('DEG/celltype/deg_celltypes_AY.rds')
deg_celltypes_EA <- readRDS('DEG/celltype/deg_celltypes_EA.rds')
genes <- c('Fkbp5','Gda','Lyz2','S100a8','Ighg1','Wfdc17','Ngp','Retnlg','S100a9')

ctdf <- data.frame()
for (ct in names(celltype_rescued_down)) {
  g <- intersect(celltype_rescued_down[[ct]], genes)
  subdf <- data.frame(celltype=rep(ct, length(g)), gene=g)
  ctdf <- rbind(ctdf, subdf)
}
unique(ctdf$celltype)
ctdf <- ctdf %>% mutate(lineage = case_when(celltype %in% c("T cell","Macrophage","Plasma cell","Dendritic cell","B cell","Neutrophil","Monocyte","NK cell","Proliferating B cell","Alveolar macrophage","Kupffer cell","Proliferating monocyte precursor","Myeloblast",
  "Proliferating neutrophil precursor","Thymocyte","Proliferating thymocyte","NKT cell","Proliferating T cell") ~ 'Immune',
  celltype %in% c("Fibroblast","Adipocyte","Hepatic stellate cell") ~ 'Mesenchymal',
  celltype %in% c("Endothelial cell","Endocardial cell") ~ 'Endothelial',
  celltype %in% c("Erythroid cell","Proliferating erythroid progenitor") ~ 'Erythroid',
  TRUE ~ 'Epithelial'))

GO <- tissueGO %>% filter(p.adjust<0.05 & grepl(paste(genes, collapse='|'), geneID)) 
GO <- mutate(GO, geneID1 = str_split(geneID, '/')) 
GO <- mutate(GO, intersection=lapply(geneID1, function(x) intersect(x, genes))) %>% mutate(intersect_num=lapply(intersection, length))
terms <- c('leukocyte migration','defense response to bacterium','regulation of peptidase activity','protein folding','response to alcohol','purine nucleotide catabolic process','protein polymerization','regulation of inflammatory response')
GO1 <- GO %>% filter(Description %in% terms) %>% select(c(intersection, Description)) %>% distinct()
GO1 <- GO1 %>% mutate(intersection1 = lapply(intersection, function(x) paste(x, collapse=', '))) %>% select(-intersection) %>% separate_rows(intersection1, sep = ", ") %>% distinct()
colnames(GO1) <- c('Description','gene')
ctdf <- ctdf[, c('lineage','gene')] %>% left_join(GO1, by='gene')

nodedf <- ctdf %>% make_long(lineage, gene, Description)
nodedf$node <- factor(nodedf$node, levels = c(rev(unique(ctdf$Description)), rev(unique(ctdf$gene)), c('Erythroid','Endothelial','Mesenchymal','Epithelial','Immune')))
nodedf$next_node <- factor(nodedf$next_node, levels = c(NA, c(rev(unique(ctdf$Description)), rev(unique(ctdf$gene)), c('Erythroid','Endothelial','Mesenchymal','Epithelial','Immune'))))
library(Polychrome)
set.seed(20260316)
base_colors <- createPalette(36, c("#FF0000", "#00FF00", "#0000FF"))
set.seed(20260316)
col_choice <- as.vector(sample(base_colors,22))
col_choice[12] <- "#B0C30C"
col_choice[13] <- "#38B180"
col_choice[14] <- "#82C822"
col_choice[15] <- "#E48FB9"
col_choice[16] <- "#D0D6D3"
col_choice[21] <- "#8DA8EA"
set.seed(20260420)
col_choice <- sample(col_choice)
# col_choice = c("#FF0D84","#ABE9C7","#F69392","#82C822","#26FF0D","#8DA8EA","#A8F176","#BFC07D","#FDC469","#D0D6D3","#E48FB9","#B0C30C","#EF8522","#EADF00","#B980DF","#C75DF7","#16CDFE","#F60D0D","#38B180","#16FDAA","#FD35B4","#FFD4D8")
ggplot(nodedf, aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = node, label = node)) +
  scale_fill_manual(values=col_choice) +
  geom_sankey(flow.alpha = 0.5, #条带不透明度
                  smooth = 7, #条带弯曲度
                  width = 0.18, #节点宽度
              ) + 
  geom_sankey_text(size = 3.2, color = 'black') +
  theme_void() +
  theme(legend.position = 'none') #隐藏图例
ggsave('figs/fig3/down_sankey.pdf', width=8, height=4)

## wgcna
library(ggvenn)
sltm <- read.csv('figs/fig3/sltm.csv')
fkbp5 <- read.csv('figs/fig3/fkbp5.csv')
gda <- read.csv('figs/fig3/gda.csv')
ggvenn(data=list("Sltm rescued"=sltm$abb[sltm$rescued==T], "Fkbp5 rescued"=fkbp5$abb[fkbp5$rescued==T], "Gda rescued"=gda$abb[gda$rescued==T]),
  fill_alpha=0.5, fill_color=c("#F83774","#509BF5","#0DA68D"), show_counts=T, show_percentage = F, set_name_size=5,
  stroke_size = 0.5,        # 边缘粗细
  stroke_linetype = 4, # 边缘线条 # 实线：solid  虚线：twodash longdash 点：dotdash dotted dashed  无：blank
)
ggsave('figs/fig3/DEGvenn.pdf')
intersect(intersect(sltm$abb[sltm$rescued==T], fkbp5$abb[fkbp5$rescued==T]), gda$abb[gda$rescued==T])
intersect(sltm$abb[sltm$rescued==T], fkbp5$abb[fkbp5$rescued==T])
intersect(sltm$abb[sltm$rescued==T], gda$abb[gda$rescued==T])
intersect(gda$abb[gda$rescued==T], fkbp5$abb[fkbp5$rescued==T])

library(hdWGCNA)
library(WGCNA)
library(cowplot)
library(patchwork)
library(harmony)
theme_set(theme_cowplot())
# set random seed for reproducibility
set.seed(12345)
# optionally enable multithreading
enableWGCNAThreads(nThreads = 12)
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')

sub_harm1 <- subset(sc_harm, abbreviation %in% c('DC','BC','Mono','TC','Stem','Entero','PT','AM','Parietal','Neck','Isthmus','Foveolar','P-Mono'))
sub_harm2 <- subset(sn_harm, abbreviation %in% c('Kupffer'))
cells_sampled <- c()
for (abb in unique(sub_harm1$abbreviation)) {
  sub <- subset(sub_harm1, abbreviation==abb)
  if (ncol(sub)<=5000) {cells_sampled <- c(cells_sampled, colnames(sub))}
  else if (ncol(sub)>5000 & ncol(sub)<=10000) {
    set.seed(42)
    cells_sampled <- c(cells_sampled, sample(colnames(sub), 5000))
  }
  else {
    set.seed(42)
    cells_sampled <- c(cells_sampled, sample(colnames(sub), 10000))
  }
}
sub_harm1 <- sub_harm1[, cells_sampled]
set.seed(42)
sub_harm2 <- subset(sub_harm2, cells=sample(colnames(sub_harm2), 5000))
meta1 <- sub_harm1@meta.data[, c('tissue','group','abbreviation', 'orig.ident')]
counts1 <- GetAssayData(sub_harm1, assay='RNA', layer='counts')
sub_harm1 <- CreateSeuratObject(counts=counts1, min.cells=5, min.features=200)
colnames(sub_harm1) <- paste0(colnames(sub_harm1), '_sc')
meta2 <- sub_harm2@meta.data[, c('tissue','group','abbreviation', 'orig.ident')]
counts2 <- GetAssayData(sub_harm2, assay='RNA', layer='counts')
sub_harm2 <- CreateSeuratObject(counts=counts2, min.cells=5, min.features=200)
colnames(sub_harm2) <- paste0(colnames(sub_harm2), '_sn')
sub_harm <- merge(sub_harm1, sub_harm2)
rownames(meta1) <- paste0(rownames(meta1), '_sc')
rownames(meta2) <- paste0(rownames(meta2), '_sn')
meta <- rbind(meta1, meta2)
all(rownames(meta) == colnames(sub_harm))
sub_harm <- sub_harm %>% NormalizeData() %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA() 
sub_harm@meta.data <- meta
sub_harm <- JoinLayers(sub_harm)
sub_harm <- RunHarmony(sub_harm, 'orig.ident')
sub_harm <- RunUMAP(sub_harm, reduction = 'harmony', dims = 1:30)
sub_harm$abbreviation <- as.factor(sub_harm$abbreviation)
DimPlot(sub_harm, label=T, group.by='abbreviation', split.by='group')
table(sub_harm$group, sub_harm$abbreviation)

# 看表达比例
expr_mat <- GetAssayData(sub_harm, assay='RNA', layer='counts')
expr_mat <- expr_mat[c('Sltm','Fkbp5','Gda'), ]
mean(expr_mat['Sltm', ]>0) # 0.7053643
mean(expr_mat['Fkbp5', ]>0) # 0.1866684
mean(expr_mat['Gda', ]>0) # 0.1248132
seurat_obj <- SeuratObject::UpdateSeuratObject(sub_harm)
seurat_obj <- SetupForWGCNA(
  seurat_obj,
  gene_select = "fraction", # the gene selection approach
  fraction = 0.01, # fraction of cells that a gene needs to be expressed in order to be included
  wgcna_name = "DEG" # the name of the hdWGCNA experiment
)
# construct metacells  in each group
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("abbreviation", 'group'), # specify the columns in seurat_obj@meta.data to group by
  reduction = 'harmony', # select the dimensionality reduction to perform KNN on
  k = 40, # nearest-neighbors parameter
  max_shared = 17, # maximum number of shared cells between two metacells
  min_cells = 40,
  ident.group = 'group' # set the Idents of the metacell seurat object
)
# normalize metacell expression matrix:
seurat_obj <- NormalizeMetacells(seurat_obj)
seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = c('Young','Aged','sEV'), # the name of the group of interest in the group.by column
  group.by='group', # the metadata column containing the cell type info. This same column should have also been used in MetacellsByGroups
  assay = 'RNA', # using RNA assay
  layer = 'data' # using normalized data
)
# Test different soft powers:
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = 'signed' # you can also use "unsigned" or "signed hybrid"
)
# plot the results:
plot_list <- PlotSoftPowers(seurat_obj)
# assemble with patchwork
wrap_plots(plot_list, ncol=2)

seurat_obj <- ConstructNetwork(
  seurat_obj, soft_power = 13,
  tom_outdir = "wgcna", tom_name = 'TOM', # name of the topoligical overlap matrix written to disk
  overwrite_tom = TRUE # 允许覆盖已存在的同名文件
)
PlotDendrogram(seurat_obj, main='hdWGCNA Dendrogram')

# need to run ScaleData first or else harmony throws an error:
seurat_obj <- ScaleData(seurat_obj, features=VariableFeatures(seurat_obj))
# compute all MEs in the full single-cell dataset
seurat_obj <- ModuleEigengenes(seurat_obj, group.by.vars="orig.ident")
hMEs <- GetMEs(seurat_obj)
# compute eigengene-based connectivity (kME):
seurat_obj <- ModuleConnectivity(seurat_obj)
# rename the modules
seurat_obj <- ResetModuleNames(seurat_obj, new_name = "M")
PlotKMEs(seurat_obj, ncol=5)
modules <- GetModules(seurat_obj)
saveRDS(seurat_obj, file='wgcna/hdWGCNA_object.rds')

# GRNBoost
library(Matrix)
library(SCopeLoomR)
seurat_to_loom <- function(seu, loom_folder, file_name) {
    expr_mat <- LayerData(seu, assay= "RNA", layer = 'count')
    build_loom(paste0(loom_folder, file_name, '.loom'), dgem = expr_mat)
    loom <- open_loom(paste0(loom_folder, file_name, '.loom'), mode = "r+")
    # add_col_attr(loom = loom, key = "cluster", value = seu@meta.data$cluster)
    close_loom(loom)
}
seurat_to_loom(sub_harm, 'wgcna/', 'sub_harm')
for (grp in c('Young','Aged','sEV')) {
  sub <- subset(sub_harm, group==grp)
  seurat_to_loom(sub, 'wgcna/', grp)
}

adj <- read.csv('wgcna/adjacencies_with_correlations.csv')
adj <- adj %>% filter(rho>=0.1 | rho<=(-1))
adj_top <- adj %>% group_by(TF) %>% arrange(desc(importance)) %>% slice_max(importance, n=200) %>% ungroup()
GO_3genes <- data.frame() 
for (gene in c('Sltm', 'Fkbp5', 'Gda')) {
  entr <- mapIds(org.Mm.eg.db, keys = adj_top$target[adj_top$TF==gene], column = "ENTREZID", keytype = "SYMBOL")
  GO <- enrichGO(unlist(entr, use.name = F), OrgDb = 'org.Mm.eg.db', keyType = "ENTREZID", ont = "BP", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = T)
  GO <- as.data.frame(GO) %>% mutate(gene=gene)
  GO_3genes <- rbind(GO_3genes, GO)
}
write.csv(GO_3genes, 'wgcna/GO_3genes.csv', row.names=F)
GO_3genes <- read.csv('wgcna/GO_3genes.csv')

GO_3genes$position <- sapply(1:nrow(GO_3genes), function(i) {
  gene <- GO_3genes$gene[i]
  gene_list1 <- adj_top$target[adj_top$TF==gene]
  gene_list2 <- str_split(GO_3genes$geneID[i], '/')[[1]]
  position <- paste(match(gene_list2, gene_list1), collapse='/')
  return(position)
})
GO_3genes$rho <- sapply(1:nrow(GO_3genes), function(i) {
  gene <- GO_3genes$gene[i]
  position_list <- as.numeric(str_split(GO_3genes$position[i], '/')[[1]])
  rhos <- adj_top$rho[adj_top$TF==gene]
  rhos <- paste(rhos[position_list], collapse='/')
  return(rhos)
})

adj_y <- read.csv('wgcna/Young_adjacencies_with_correlations.csv')
tf_genes_score <- read.csv('figs/fig4/tf_genes_score.csv')
sub_harm <- readRDS('wgcna/hdWGCNA_object.rds')
FeaturePlot(sub_harm, 'Gda', split.by='group')
DimPlot(sub_harm, label=T, group.by='abbreviation')

# Gda
deg_celltypes_AY <- readRDS('DEG/celltype/deg_celltypes_AY.rds') %>% filter(p_val_adj<0.05 & abs(avg_log2FC)>0.25 & gene=='Gda' & pct.1>=0.1)
