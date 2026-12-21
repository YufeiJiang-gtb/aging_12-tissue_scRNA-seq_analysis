library(Seurat)
library(ggplot2)
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')
cellmarkers <- data.frame()
cellmarkers <- readRDS('figs/figs_tissues/cellmarkers.rds')

t <- 'Colon'
subt <- subset(sc_harm, tissue==t)
#subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=unique(subt$abbreviation))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Slc12a2','Npm1', 'Tspan13','Atoh1', 'Stmn1','Mki67', 'Mall','Mep1a', 'Mecom','Tox', 'Cd3e','Trbc2', 'Chga','Cpe', 'Dclk1','Hck', 'C1qa','Csf1r', 'Dcn','Col3a1', 'Jchain','Iglc2', 'Lsp1','Flt3', 'Cd79a','Ighm')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 6, height = 5)
Idents(subt) <- 'abbreviation'
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2.5)

t <- 'Fat'
#subt <- subset(sc_harm, tissue==t)
subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('DC','TC','Adipo','FAP/Fib','BC','Macro','NAC','Plasma','Endo','P-BC'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Flt3','Cst3', 'Skap1','Itk', 'Cfd','Lipe', 'Dcn','Col3a1', 'Bank1','Ighm', 'C1qb','Csf1r', 'Tenm2','Chl1', 'Jchain','Ighg1', 'Cldn5','Stab2', 'Mki67','Top2a')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 5.5, height = 2.5)
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2.5)


t <- 'Heart'
#subt <- subset(sc_harm, tissue==t)
subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('TC','BC','Macro','Endo','Endocardial','Cardiomyo','Peri','FAP/Fib','Epicardial','PC'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Skap1','Itk', 'Bank1','Ighm', 'C1qa','Csf1r', 'Adgrl4','Flt1', 'Vwf','Pcdh7', 'Ryr2','Ttn', 'Rgs5','Abcc9', 'Dcn','Col3a1', 'Gpm6a','Slc39a8', 'Mki67','Top2a')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 5.5, height = 2.5)
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2.5)


t <- 'Hippocampus'
#subt <- subset(sc_harm, tissue==t)
subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('DG','CA','Microglia','E/I-Neuron','Interneuron','Astro','Oligo','OPC','Stromal'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Prox1','Slc17a7', 'Mpped1','Sv2b', 'C1qc','P2ry12', 'Neurod6','Syt1', 'Gad1','Slc6a1', 'Gja1','Aqp4', 'Mal','Plp1', 'Olig1','Pdgfra', 'Rgs5','Itga1')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 5.5, height = 2.5)
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2.5)


t <- 'Kidney'
subt <- subset(sc_harm, tissue==t)
#subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('TC','Macro','Plasma','DC','BC','PT','DT','Podo','CD-PC','Endo','Stromal','Neutro','PC'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Trbc2','Cd3g', 'C1qb','Csf1r', 'Jchain','Iglc2', 'Lsp1','Tyrobp', 'Cd79a','Ighm', 'Spp2','Lrp2', 'Slc12a1','Calb1', 'Nphs2','Nupr1', 'Hsd11b2','Aqp2', 'Pecam1','Flt1', 'Rgs5','Tagln', 'S100a9','Retnlg', 'Mki67','Top2a')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 6, height = 3)
Idents(subt) <- 'abbreviation'
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D")) +theme_void() + NoLegend() # Distal 是黄色
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D")) +theme_void() + NoLegend() # Distal 是黄色
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2.5)


t <- 'Liver'
#subt <- subset(sc_harm, tissue==t)
subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('TC','BC','Plasma','Endo','Stromal','Hepato','HSC','Kupffer','MD-Macro'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Skap1','Itk', 'Bank1','Ighm', 'Jchain','Iglc2', 'Stab2','Adgrl4', 'Gpm6a','Sulf1', 'Abcc2','Ptprd', 'Reln','Ank3', 'Vsig4','Clec4f', 'Lyz2','Ccr2')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 5.5, height = 2.5)
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796")) +theme_void() + NoLegend() 
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796")) +theme_void() + NoLegend() 
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#CBC8F5","#EFC98F","#26D2E0","#FAAC74","#DCE219","#D4E5B0","#FD9796")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2.5)


t <- 'Lung'
subt <- subset(sc_harm, tissue==t)
#subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('TC','Macro','FAP/Fib','Plasma','DC','BC','Endo','Neutro','PC','Mono','AM','NK','Alveolar','Ciliated','LipoFib'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Cd3e','Trbc2', 'C1qb','Csf1r', 'Bgn','Serping1', 'Jchain','Iglv3', 'Flt3','Cst3', 'Cd79a','Ms4a1', 'Cldn5','Pecam1', 'Cxcr2','Mmp9', 'Mki67','Top2a', 'Ms4a6c','Ifitm3', 'Ltc4s','Mrc1', 'Gzma','Nkg7', 'Cbr2','Sftpd', 'Tmem212','Fam183b', 'Pdgfra','Itga8')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 6.3, height = 3)
Idents(subt) <- 'abbreviation'
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D","#F83774","#D0D6D3")) +theme_void() + NoLegend() 
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D","#F83774","#D0D6D3")) +theme_void() + NoLegend() 
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D","#F83774","#D0D6D3")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2.5)


t <- 'Muscle'
#subt <- subset(sc_harm, tissue==t)
subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('Adipo','Macro','Endo','Myofib','FAP/Fib','SMC'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Plin1','Cfd', 'Mrc1','Csf1r', 'Pecam1','Flt1', 'Rbfox1','Mybpc2', 'Dcn','Col3a1', 'Myh11','Tagln')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 4.5, height = 2)
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74")) +theme_void() + NoLegend() 
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74")) +theme_void() + NoLegend() 
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2.5)


t <- 'Spleen'
subt <- subset(sc_harm, tissue==t)
#subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('TC','Macro','Plasma','DC','BC','Endo','Neutro','Mono','NK','P-BC','P-Mono','Myeloblast','Erythroid','P-Neutro','P-Ery'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Trbc2','Cd3e', 'C1qc','Mrc1', 'Jchain','Iglv1', 'Flt3','S100a4', 'Ms4a1','Cd79a', 'Stab2','Cldn5', 'Cxcr2','Mmp9', 'Ccr2','Csf1r', 'Gzma','Klrk1', 'Top2a', 'Stmn1','Ly6c2', 'Mki67', 'Alas2','Gypa')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 6, height = 3)
Idents(subt) <- 'abbreviation'
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D","#F83774","#D0D6D3")) +theme_void() + NoLegend() 
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D","#F83774","#D0D6D3")) +theme_void() + NoLegend() 
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D","#F83774","#D0D6D3")) +theme_void() 
ggsave(paste0('figs/figs_tissues/', t, 'label_umap.pdf'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D","#F83774","#D0D6D3")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2.5)


t <- 'Stomach'
subt <- subset(sc_harm, tissue==t)
#subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('Macro','FAP/Fib','Plasma','BC','Endo','Neutro','Parietal','Neck','Chief','Isthmus','Endocrine','Foveolar','Mast','ILC','Unknown'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('C1qb','Csf1r', 'Dcn','Col3a1', 'Jchain','Iglv1', 'Cd79a','Ighm', 'Flt1','Pecam1', 'S100a8','Clec4d', 'Tnni3','Fabp3', 'Muc6','A4gnt', 'Furin','Try4', 'Top2a','Crip1', 'Chgb','Cpe', 'Muc5ac','Sptssb', 'Cpa3','Alox5', 'Il7r','Id2')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 6, height = 3)
Idents(subt) <- 'abbreviation'
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D","#F83774","#D0D6D3")) +theme_void() + NoLegend() # 绿色是Mast
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D","#F83774","#D0D6D3")) +theme_void() + NoLegend() # 绿色是Mast
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#DCE219","#EFC98F","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED","#0DA68D","#F83774","#D0D6D3")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2.5)


t <- 'Testis'
subt <- subset(sc_harm, tissue==t)
#subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('TC','Macro','Stromal','RS','SPC','SPG','ES','Sertoli','Unknown'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Cd3g','Trac', 'C1qc','Ctss', 'Serping1','Sparc', 'Cylc2','Izumo2', 'Zmynd10','Nek2', 'Ncl','Hells', 'Ppp2r2b','Reep6', 'Defb19','Aard')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 5, height = 2.5)
Idents(subt) <- 'abbreviation'
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#DCE219","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#D0D6D3")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#DCE219","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#D0D6D3")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#DCE219","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#D0D6D3")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2)


t <- 'Thymus'
subt <- subset(sc_harm, tissue==t)
#subt <- subset(sn_harm, tissue==t)
Idents(subt) <- 'cluster'
levels(subt$cluster)
subt$abbreviation <- factor(subt$abbreviation, levels=c('TC','Macro','FAP/Fib','Plasma','DC','BC','Thymo','P-Thymo','NKT','P-TC'))
cellmarker <- FindAllMarkers(subt, logfc.threshold = 0.25, min.pct = 0.25, only.pos = TRUE)
cellmarker$tissue <- t
cellmarkers <- rbind(cellmarkers, cellmarker)
saveRDS(cellmarkers, 'figs/figs_tissues/cellmarkers.rds')
levels(subt$abbreviation)
markers <- c('Cd3e','Trbc2', 'C1qb','Ctss', 'Serping1','Dcn', 'Iglv1','Jchain', 'Flt3','Cd74', 'Cd79a','Ms4a1', 'Bcl11b','Themis', 'Rag2','Mki67', 'Nkg7','Klrd1', 'Lig1','Stmn1')
dotplot_data <- DotPlot(subt, features = markers, group.by = "abbreviation")$data
ggplot(dotplot_data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) + scale_color_gradient2(low = 'lightgrey', high = "#D83CB5") + scale_size(range = c(0, 3.5)) +
  labs(x = '', y = '', size = 'Percent Expressed', color = 'Average Expression') + theme_classic() +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
ggsave(paste0('figs/figs_tissues/', t, '_markers.pdf'), width = 5.5, height = 2.5)
Idents(subt) <- 'abbreviation'
DimPlot(subt, label = T, cols = c("#9DDA46","#E48FB9","#DCE219","#0DA68D","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.pdf'), width = 6, height = 5)
DimPlot(subt, label = F, cols = c("#9DDA46","#E48FB9","#DCE219","#0DA68D","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED")) +theme_void() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_umap.png'), width = 6, height = 5)
cellnum <- as.data.frame(table(subt$abbreviation))
colnames(cellnum) <- c('abb', 'num')
color_ls <- c("#9DDA46","#E48FB9","#DCE219","#0DA68D","#26D2E0","#FAAC74","#CBC8F5","#D4E5B0","#FD9796","#3D82D1","#AE7B0D","#715DED")
names(color_ls) <- cellnum$abb
cellnum <- cellnum[order(cellnum$num), ]
cellnum$abb <- factor(cellnum$abb, levels=rev(as.character(cellnum$abb)))
ggplot(cellnum, aes(x=num, y=abb, fill=abb)) + geom_col(width=0.8) + scale_fill_manual(values=color_ls) + labs(x='', y='') + theme_classic() + NoLegend()
ggsave(paste0('figs/figs_tissues/', t, '_cellnum.pdf'), width = 3.5, height = 2)
