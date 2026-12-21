library(CellChat)
library(tidyverse)

dfall <- data.frame()
erase_detail <- data.frame()
rescue_detail <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  cellChatA <- readRDS(paste0('cellchat/cellchat_objs/', tis, '/cellchatA.rds'))
  cellChatY <- readRDS(paste0('cellchat/cellchat_objs/', tis, '/cellchatY.rds'))
  cellChatE <- readRDS(paste0('cellchat/cellchat_objs/', tis, '/cellchatE.rds'))
  netA <- subsetCommunication(cellChatA) %>% mutate(group='Aged')
  netY <- subsetCommunication(cellChatY) %>% mutate(group='Young')
  netE <- subsetCommunication(cellChatE) %>% mutate(group='sEV')
  
  netAY <- rbind(netA, netY)
  dfAY <- netAY %>% distinct(source, target, ligand, receptor, interaction_name_2, pathway_name, group) %>% group_by(source, target, interaction_name_2) %>%
    mutate(
      category = case_when(
        n()==2 ~ "Unchanged",
        n()==1 & group=='Young' ~ "Disappear",
        n()==1 & group=='Aged' ~ "Appear"
      )
    ) %>% ungroup() %>% mutate(pair='AY', tissue=tis)
  netEA <- rbind(netE, netA)
  dfEA <- netEA %>% distinct(source, target, ligand, receptor, interaction_name_2, pathway_name, group) %>% group_by(source, target, interaction_name_2) %>%
    mutate(
      category = case_when(
        n()==2 ~ "Unchanged",
        n()==1 & group=='Aged' ~ "Disappear",
        n()==1 & group=='sEV' ~ "Appear"
      )
    ) %>% ungroup() %>% mutate(pair='EA', tissue=tis)
  dfall <- rbind(dfall, dfAY, dfEA)

  appear_sig <- dfAY %>% filter(category=='Appear')
  disappear_sig1 <- dfEA %>% filter(category=='Disappear')
  erase <- left_join(appear_sig, disappear_sig1, by=c('source','target','interaction_name_2'))
  erase_detail <- rbind(erase_detail, erase)
  disappear_sig <- dfAY %>% filter(category=='Disappear')
  appear_sig1 <- dfEA %>% filter(category=='Appear')
  rescue <- left_join(disappear_sig, appear_sig1, by=c('source','target','interaction_name_2'))
  rescue_detail <- rbind(rescue_detail, rescue)
}

chorddf <- data.frame()
coldf <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  subdf <- dfall %>% filter(tissue==tis & pair=='AY')
  tb <- as.data.frame.matrix(table(subdf$interaction_name_2, subdf$category))
  tb <- tb %>% mutate(increase = Appear - Disappear) %>% arrange(desc(abs(increase)))
  tb1 <- tb %>% filter(increase !=0) %>% slice_head(n=8) %>% rownames_to_column('interaction')
  df <- data.frame()
  for (i in 1:nrow(tb1)) {
    inter <- tb1$interaction[i]
    if (tb1$increase[i]>0) {
      erase_num <- nrow(erase_detail %>% filter(tissue.y==tis & interaction_name_2==inter))
      df <- rbind(df, data.frame(from=c(inter, inter), to=c('Unchanged','Erased'), value=c(max(tb1$increase[i]-erase_num, 0), erase_num)) %>% mutate(tissue=tis))
      coldf <- rbind(coldf, data.frame(interaction=inter, color="#b2182b", tissue=tis))
    } else {
      rescue_num <- nrow(rescue_detail %>% filter(tissue.y==tis & interaction_name_2==inter))
      df <- rbind(df, data.frame(from=c(inter, inter), to=c('Unchanged','Rescued'), value=c(max(-tb1$increase[i]-rescue_num, 0), rescue_num)) %>% mutate(tissue=tis))
      coldf <- rbind(coldf, data.frame(interaction=inter, color="#2166ac", tissue=tis))
    }
  }   
  chorddf <- rbind(chorddf, df) 
}
chorddf <- chorddf %>% mutate(from = gsub("\\s*-\\s*", "-\n", from))
for (tis in c('Colon','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  subdf <- chorddf %>% filter(tissue==tis)
  subcoldf <- coldf %>% filter(tissue==tis)
  pdf(paste0('figs/fig5/chord/', tis, '_chord.pdf'), width=5, height=5)
  circlize::chordDiagram(x = subdf, grid.col = c(subcoldf$color, 'grey',"#82C822"), 
    annotationTrackHeight = c(0.05, 0.1),#外面一圈的宽度
  )
  dev.off()
}

erase_num <- data.frame()
rescue_num <- data.frame()
for (tis in c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  subdf <- dfall %>% filter(tissue==tis & pair=='AY')
  tb <- as.data.frame.matrix(table(subdf$interaction_name_2, subdf$category))
  tb <- tb %>% mutate(increase = Appear - Disappear) %>% arrange(desc(abs(increase)))
  tb1 <- tb %>% rownames_to_column('interaction')
  
  sub_erase <- subset(erase_detail, tissue.y==tis)
  if (nrow(sub_erase)>0) {
    tb2 <- as.data.frame(table(sub_erase$interaction_name_2))
    colnames(tb2) <- c('interaction','freq')
    tb2 <- tb2 %>% left_join(tb1, by='interaction')
    tb2 <- tb2 %>% mutate(freq1 = ifelse(freq>abs(increase), abs(increase), freq)) %>% mutate(tissue=tis) %>% filter(increase>0)
    erase_num <- rbind(erase_num, tb2)
  }
  
  sub_rescue <- subset(rescue_detail, tissue.y==tis)
  if (nrow(sub_rescue)>0) {
    tb2 <- as.data.frame(table(sub_rescue$interaction_name_2))
    colnames(tb2) <- c('interaction','freq')
    tb2 <- tb2 %>% left_join(tb1, by='interaction')
    tb2 <- tb2 %>% mutate(freq1 = ifelse(freq>abs(increase), abs(increase), freq)) %>% mutate(tissue=tis) %>% filter(increase<0)
    rescue_num <- rbind(rescue_num, tb2)
  }
}
erase_num1 <- erase_num %>% group_by(tissue) %>% arrange(desc(freq1)) %>% slice_head(n=4) %>% ungroup() 
rescue_num1 <- rescue_num %>% group_by(tissue) %>% arrange(desc(freq1)) %>% slice_head(n=4) %>% ungroup() 
erase_num2 <- erase_num %>% filter(interaction %in% erase_num1$interaction)
rescue_num2 <- rescue_num %>% filter(interaction %in% rescue_num1$interaction)
erase_num2$tissue <- factor(erase_num2$tissue, levels=c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle'))
rescue_num2$tissue <- factor(rescue_num2$tissue, levels=c('Colon','Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle'))
erase_num2 <- erase_num2[order(erase_num2$tissue), ]
rescue_num2 <- rescue_num2[order(rescue_num2$tissue), ]
erase_num2$interaction <- factor(erase_num2$interaction, levels=unique(rev(erase_num1$interaction)))
rescue_num2$interaction <- factor(rescue_num2$interaction, levels=unique(rev(rescue_num1$interaction)))

library(ggthemes)
library(viridis)
ggplot(erase_num2, aes(x=tissue, y=interaction, size=freq1, color=freq1)) + geom_point() + labs(x='',y='',title='Top erased interactions of tissues', size='Frequency', color='') + scale_color_viridis() +
  theme_calc() + theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle=90, vjust=0.5, hjust=1))
ggsave('figs/fig5/top_erased.pdf', width=4, height=6)
ggplot(rescue_num2, aes(x=tissue, y=interaction, size=freq1, color=freq1)) + geom_point() + labs(x='',y='',title='Top rescued interactions of tissues', size='Frequency', color='') + scale_color_viridis() +
  theme_calc() + theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle=90, vjust=0.5, hjust=1))
ggsave('figs/fig5/top_rescued.pdf', width=4, height=6.5)

erase_freq_tb <- as.data.frame(table(erase_num$interaction))
rescue_freq_tb <- as.data.frame(table(rescue_num$interaction))
colnames(erase_freq_tb) <- c('interaction','freq')
erase_freq_tb1 <- erase_freq_tb %>% group_by(freq) %>% summarise(number=n(), .groups='drop')
erase_freq_tb1$freq <- factor(erase_freq_tb1$freq, levels=erase_freq_tb1$freq)
ggplot(erase_freq_tb1, aes(x=freq, y=number)) + geom_col(width=0.7, fill="#3D82D1") + labs(x='Number of shared tissues/organs', y='Frequency', title='Erased interactions') + theme_classic()
ggsave('figs/fig5/erased_freq.pdf', height=4, width=4)

# 看高频改变的通讯是在哪些细胞间发生
library(PieGlyph)
erase_detail1 <- erase_detail %>% filter(!is.na(tissue.y) & interaction_name_2 %in% c('App - Tnfrsf21','Lgals9 - P4hb','Tgfb1 - (Tgfbr1+Tgfbr2)','Thy1 - Adgre5','Angptl4  - Sdc2','Ccl6  - Ccr1','H2-d1  - Cd8a','Lgals9  - Cd44','Lgals9  - Ighm','Sirpb1b - Cd47')) 
clusters <- list('Colon Epi'=c('Stem','Goblet','TA','Entero','Progenitor','Tuft','EEC'),
  'Stomach Epi'=c('Parietal','Neck','Chief','Isthmus','Endocrine','Foveolar'), 'Kidney Epi'=c('PT','DT','Podo','CD-PC'), 'Stromal cells'=c('FAP/Fib','Stromal'),
  'Lymphocytes'=c('TC','Plasma','BC','NK','P-BC','ILC','NKT','P-TC','P-Thymo','Thymo'), 'Myelocytes'=c('Macro','DC','Neutro','Mono','AM','P-Mono','Myeloblast','P-Neutro','Kupffer','MD-Macro'), 
  'Endo'='Endo', 'PC'='PC', 'Erythroid'=c('Erythroid','P-Ery'), 'Adipo'='Adipo','Hepato'='Hepato', 'HSC'='HSC','Alveolar'='Alveolar')
cluster_df <- clusters %>% enframe(name = "source_group", value = "cell_type") %>% unnest(cols = c(cell_type))
erase_detail1 <- erase_detail1 %>% left_join(cluster_df, by = c("source" = "cell_type")) %>% rename(source1 = source_group)
erase_detail1 <- erase_detail1 %>% left_join(cluster_df, by = c("target" = "cell_type")) %>% rename(target1 = source_group)
erase_detail2 <- erase_detail1 %>% group_by(source1,target1,interaction_name_2) %>% summarise(num=n(), .groups='drop')
erase_detail2$interaction_name_2 <- factor(erase_detail2$interaction_name_2, levels=c('App - Tnfrsf21','Lgals9 - P4hb','Tgfb1 - (Tgfbr1+Tgfbr2)','Thy1 - Adgre5','Angptl4  - Sdc2','Ccl6  - Ccr1','H2-d1  - Cd8a','Lgals9  - Cd44','Lgals9  - Ighm','Sirpb1b - Cd47'))
erase_detail3 <- erase_detail2 %>% pivot_wider(names_from=interaction_name_2, values_from=num, values_fill=0)
erase_detail3$num <- rowSums(erase_detail3[, 3:ncol(erase_detail3)])
erase_detail3$source1 <- factor(erase_detail3$source1, levels=rev(c('Colon Epi','Stomach Epi','Kidney Epi','Alveolar','Hepato','Stromal cells','Adipo','HSC','Endo','PC','Erythroid','Lymphocytes','Myelocytes')))
erase_detail3$target1 <- factor(erase_detail3$target1, levels=c('Colon Epi','Stomach Epi','Kidney Epi','Alveolar','Hepato','Stromal cells','Adipo','HSC','Endo','PC','Erythroid','Lymphocytes','Myelocytes'))
cols <- c("#2223F2","#A23029","#FD22E1","#26D2E0","#E48FB9","#9DDA46", "#CBC8F5","#FAAC74","#DCE219","#F83774")
cols <- c('#E41A1C','#377EB8','#4DAF4A','#984EA3','#F29403','#F781BF','#BC9DCC','#A65628',"#DCE219","#FD22E1")
names(cols) <- c('App - Tnfrsf21','Lgals9 - P4hb','Tgfb1 - (Tgfbr1+Tgfbr2)','Thy1 - Adgre5','Angptl4  - Sdc2','Ccl6  - Ccr1','H2-d1  - Cd8a','Lgals9  - Cd44','Lgals9  - Ighm','Sirpb1b - Cd47')
ggplot(erase_detail3, aes(x=target1, y=source1)) + geom_pie_glyph(aes(radius=sqrt(num)), color='grey70',slices = c('App - Tnfrsf21','Lgals9 - P4hb','Tgfb1 - (Tgfbr1+Tgfbr2)','Thy1 - Adgre5','Angptl4  - Sdc2','Ccl6  - Ccr1','H2-d1  - Cd8a','Lgals9  - Cd44','Lgals9  - Ighm','Sirpb1b - Cd47')) +
  scale_fill_manual(values=cols) + scale_radius_continuous(name = "Number of erased\ninteractions", range=c(0.12,0.96), breaks=seq(1,10, 3)) + 
  labs(x='Target', y='Source') + 
  theme_bw() + theme(axis.text.x = element_text(angle=90, vjust=0.5, hjust=1))
ggsave('figs/fig5/source_target.pdf', width=6, height=4)
