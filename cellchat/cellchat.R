library(CellChat)
library(igraph)
library(scales)
library(ggplot2)
library(dplyr)
library(tidyverse)
sc_harm <- readRDS('sc_harm.rds')
sn_harm <- readRDS('sn_harm.rds')

sc_harm@meta.data$abbreviation <- unlist(sc_harm@meta.data$abbreviation)
sc_harm@meta.data$abbreviation <- factor(sc_harm@meta.data$abbreviation, levels=unique(sc_harm@meta.data$abbreviation))
sn_harm@meta.data$abbreviation <- unlist(sn_harm@meta.data$abbreviation)
sn_harm@meta.data$abbreviation <- factor(sn_harm@meta.data$abbreviation, levels=unique(sn_harm@meta.data$abbreviation))

options(future.globals.maxSize = 1024 * 1024 * 1024)  # 1 GB
identifyOE <- function(cellchat) {
  cellchat@DB <- CellChatDB.use
  # subset the expression data of signaling genes for saving computation cost
  cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
  future::plan('sequential') # do parallel
  cellchat <- identifyOverExpressedGenes(cellchat, do.fast = FALSE)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  return(cellchat)
} # 如果报错，使用plan(sequential)
communication <- function(cellchat) {
  cellchat@idents <- droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))
  future::plan('sequential')
  cellchat <- computeCommunProb(cellchat, type = "triMean")
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  return(cellchat)
}
CellChatDB <- CellChatDB.mouse # use CellChatDB.mouse if running on mouse data
#showDatabaseCategory(CellChatDB)
#dplyr::glimpse(CellChatDB$interaction)
# use all CellChatDB except for "Non-protein Signaling" for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB)

for (tis in c('Kidney','Lung','Spleen','Stomach','Testis','Thymus','Fat','Heart','Hippocampus','Liver','Muscle')) {
  if (tis %in% c('Kidney','Lung','Spleen','Stomach','Testis','Thymus')) {
    subtY <- subset(sc_harm, tissue==tis & group=='Young')
    subtA <- subset(sc_harm, tissue==tis & group=='Aged')
    subtE <- subset(sc_harm, tissue==tis & group=='sEV')
  } else {
    subtY <- subset(sn_harm, tissue==tis & group=='Young')
    subtA <- subset(sn_harm, tissue==tis & group=='Aged')
    subtE <- subset(sn_harm, tissue==tis & group=='sEV')
  }
  cellChatA <- createCellChat(object = subtA, group.by = "abbreviation", assay = "RNA")
  cellChatY <- createCellChat(object = subtY, group.by = "abbreviation", assay = "RNA")
  cellChatE <- createCellChat(object = subtE, group.by = "abbreviation", assay = "RNA")
  cellChatA <- identifyOE(cellChatA)
  cellChatY <- identifyOE(cellChatY)
  cellChatE <- identifyOE(cellChatE)
  cellChatA <- communication(cellChatA)
  cellChatY <- communication(cellChatY)
  cellChatE <- communication(cellChatE)

  celltypes <- union(subtA$abbreviation, subtY$abbreviation)
  if (!all(celltypes %in% subtA$abbreviation)) {cellChatA <- liftCellChat(cellChatA, as.character(celltypes))}
  if (!all(celltypes %in% subtY$abbreviation)) {cellChatY <- liftCellChat(cellChatY, as.character(celltypes))}
  if (!all(celltypes %in% subtE$abbreviation)) {cellChatE <- liftCellChat(cellChatE, as.character(celltypes))}
  dir.create(paste0('cellchat/cellchat_objs/', tis))
  saveRDS(cellChatA, paste0('cellchat/cellchat_objs/', tis, '/cellchatA.rds'))
  saveRDS(cellChatY, paste0('cellchat/cellchat_objs/', tis, '/cellchatY.rds'))
  saveRDS(cellChatE, paste0('cellchat/cellchat_objs/', tis, '/cellchatE.rds'))
  object.list <- list(Young = cellChatY, Aged = cellChatA)
  cellchatAY <- mergeCellChat(object.list, add.names = names(object.list))
  object.list <- list(Aged = cellChatA, sEV = cellChatE)
  cellchatEA <- mergeCellChat(object.list, add.names = names(object.list))
  par(mfrow = c(2,2))
  netVisual_diffInteraction(cellchatAY, weight.scale = T)
  netVisual_diffInteraction(cellchatAY, weight.scale = T, measure = "weight")
  netVisual_diffInteraction(cellchatEA, weight.scale = T)
  netVisual_diffInteraction(cellchatEA, weight.scale = T, measure = "weight")
}

colorSpace <- c('#E41A1C','#377EB8','#4DAF4A','#984EA3','#F29403','#F781BF','#BC9DCC','#A65628','#54B0E4','#1B9E77','#B2DF8A',
  '#E3BE00','#FB9A99','#E7298A','#00CDD1','#A6CEE3','#CE1261','#8CA77B','#DEDC00','#DCF0B9','#8DD3C7','#999999')

network_diff1 <- function(netdf, vertex_size_factor=0.25, edge_size_factor=0.6) {
  edges_df <- netdf %>%
  mutate(
    edge_color = case_when(
      category == "Appear"    ~ "#b2182b80",  # 红色 + 50%透明度
      category == "Disappear" ~ "#2166ac80",  # 蓝色 + 50%透明度
    )
  )
  
  g <- graph_from_data_frame(d = edges_df,
    directed = TRUE  # 有向图，带箭头
  )
  # ==================== 获取圆形布局坐标 ====================
  coords <- layout_in_circle(g)
  if (nrow(coords) != 1) {coords_scale <- scale(coords)} else {coords_scale <- coords}
  # ==================== 计算自环角度 ====================
  loop.angle <- ifelse(
    coords_scale[V(g), 1] > 0,
    -atan(coords_scale[V(g), 2] / coords_scale[V(g), 1]),
    pi - atan(coords_scale[V(g), 2] / coords_scale[V(g), 1])
  )
  # 初始化所有边的 loop.angle 为 0
  E(g)$loop.angle <- rep(0, length(E(g)))
  # 只为自环设置计算好的角度
  edge.start <- igraph::ends(g, es = E(g), names = FALSE)
  self_loop_indices <- which(edge.start[, 2] == edge.start[, 1])
  if (length(self_loop_indices) > 0) {
    # 自环的 source 顶点索引
    source_vertices <- edge.start[self_loop_indices, 1]
    E(g)$loop.angle[self_loop_indices] <- loop.angle[source_vertices]
  }
  # ==================== 2. 计算顶点大小 ====================
  # 获取所有顶点名称
  vertices <- V(g)$name
  # 计算每个细胞类型的总通讯量（发出 + 接收）
  out_strength <- netdf %>% group_by(source) %>% summarise(out_total = sum(number))
  in_strength <- netdf %>% group_by(target) %>% summarise(in_total = sum(number))
  vertex_strength <- data.frame(celltype = vertices, stringsAsFactors = FALSE) %>%
    left_join(out_strength, by = c("celltype" = "source")) %>% left_join(in_strength, by = c("celltype" = "target")) %>%
    mutate(
      out_total = ifelse(is.na(out_total), 0, out_total),
      in_total  = ifelse(is.na(in_total), 0, in_total),
      total = out_total + in_total
    )
  # 将 total 映射到顶点大小（调整缩放因子可以让点更大或更小）
  V(g)$size <- vertex_strength$total * vertex_size_factor
  # 确保最小点也有一定大小
  V(g)$size[V(g)$size < 3] <- 3
  # ==================== 3. 设置顶点颜色（模仿 CellChat） ====================
  cell_colors <- colorSpace[1:length(vertices)]
  names(cell_colors) <- vertices
  V(g)$color <- cell_colors[V(g)$name]
  # ==================== 4. 设置边的属性 ====================
  # 边宽度与 number 成正比
  E(g)$width <- E(g)$number * edge_size_factor  # 调整缩放因子
  E(g)$curved <- 0.2  # 统一弧度，0 为直线，越大越弯
  # ==================== 5. 绘制环形网络图 ====================
  plot(g, layout = coords_scale, margin = c(0.3, 0.3, 0.3, 0.3),
    vertex.size = V(g)$size, vertex.color = V(g)$color, vertex.label = V(g)$name, vertex.label.cex = 0.8, vertex.label.color = "black", vertex.label.family = "sans", vertex.frame.color = "white",  # 顶点边框
    vertex.frame.width = 0.5,
    edge.color = E(g)$edge_color, edge.width = E(g)$width, edge.arrow.size = 0.5, edge.arrow.width = 0.5, edge.curved = E(g)$curved, edge.loop.angle = E(g)$loop.angle
  )
}

network_diff2 <- function(tis, vertex_size_factor=0.2, edge_size_factor=0.6) {
  cellChatA <- readRDS(paste0('cellchat/cellchat_objs/', tis, '/cellchatA.rds'))
  cellChatY <- readRDS(paste0('cellchat/cellchat_objs/', tis, '/cellchatY.rds'))
  cellChatE <- readRDS(paste0('cellchat/cellchat_objs/', tis, '/cellchatE.rds'))
  netA <- subsetCommunication(cellChatA) %>% mutate(group='Aged')
  netY <- subsetCommunication(cellChatY) %>% mutate(group='Young')
  netE <- subsetCommunication(cellChatE) %>% mutate(group='sEV')

  # AY
  netAY <- rbind(netA, netY)
  df1 <- netAY %>% distinct(source, target, interaction_name_2, group) %>% group_by(source, target, interaction_name_2) %>%
    mutate(
      category = case_when(
        n()==2 ~ "Unchanged",
        n()==1 & group=='Young' ~ "Disappear",
        n()==1 & group=='Aged' ~ "Appear"
      )
    ) %>% ungroup()
  dfAY <- df1 %>% group_by(source,target,category) %>% summarise(number = n(), .groups='drop') %>% filter(category != 'Unchanged')
  # EA
  netEA <- rbind(netE, netA)
  df1 <- netEA %>% distinct(source, target, interaction_name_2, group) %>% group_by(source, target, interaction_name_2) %>%
    mutate(
      category = case_when(
        n()==2 ~ "Unchanged",
        n()==1 & group=='Aged' ~ "Disappear",
        n()==1 & group=='sEV' ~ "Appear"
      )
    ) %>% ungroup()
  dfEA <- df1 %>% group_by(source,target,category) %>% summarise(number = n(), .groups='drop') %>% filter(category != 'Unchanged')
  
  pdf(paste0('figs/fig5/circle/', tis, '.pdf'), width=16, height=8)
  par(mfrow=c(1,2))
  network_diff1(dfAY, vertex_size_factor=vertex_size_factor, edge_size_factor=edge_size_factor)
  network_diff1(dfEA, vertex_size_factor=vertex_size_factor, edge_size_factor=edge_size_factor)
  # ==================== 6. 添加图例 ====================
  # 图例1：边的类型（颜色）
  legend(x = "bottomleft", legend = c("Appear", "Disappear"), col = c("#b2182b80", "#2166ac80"),
    lty = 1, lwd = 3, bty = "n", title = "Interaction type", cex = 0.7)
  
  out_strength <- dfAY %>% group_by(source) %>% summarise(out_total = sum(number))
  in_strength <- dfAY %>% group_by(target) %>% summarise(in_total = sum(number))
  vertex_strength1 <- data.frame(celltype = c(unique(dfAY$source), unique(dfAY$target)), stringsAsFactors = FALSE) %>%
    left_join(out_strength, by = c("celltype" = "source")) %>% left_join(in_strength, by = c("celltype" = "target")) %>%
    mutate(
      out_total = ifelse(is.na(out_total), 0, out_total),
      in_total  = ifelse(is.na(in_total), 0, in_total),
      total = out_total + in_total
    )
  out_strength <- dfEA %>% group_by(source) %>% summarise(out_total = sum(number))
  in_strength <- dfEA %>% group_by(target) %>% summarise(in_total = sum(number))
  vertex_strength2 <- data.frame(celltype = c(unique(dfEA$source), unique(dfEA$target)), stringsAsFactors = FALSE) %>%
    left_join(out_strength, by = c("celltype" = "source")) %>% left_join(in_strength, by = c("celltype" = "target")) %>%
    mutate(
      out_total = ifelse(is.na(out_total), 0, out_total),
      in_total  = ifelse(is.na(in_total), 0, in_total),
      total = out_total + in_total
    )
  legend_sizes <- round(seq(min(vertex_strength1$total, vertex_strength2$total), max(vertex_strength1$total, vertex_strength2$total), length.out = 4))
  # 添加顶点大小的图例
  legend(x = "topleft",legend = legend_sizes,
    pch = 21,                    # 实心圆（带边框的圆点）
    pt.cex = legend_sizes * vertex_size_factor / 5,  # 关键！pt.cex 控制点的大小, 除以5是为了让图例大小适中
    pt.bg = "gray50",            # 填充颜色
    col = "gray50",              # 边框颜色
    bty = "n", title = "Interaction number",
    title.adj = 0, cex = 0.7,  y.intersp = 4             # 图例项的垂直间距
  )
  dev.off()
}
network_diff2('Colon', vertex_size_factor=0.25)
network_diff2('Kidney', vertex_size_factor=0.3)
network_diff2('Lung', vertex_size_factor=0.15)
network_diff2('Spleen', vertex_size_factor=0.085)
network_diff2('Stomach', vertex_size_factor=0.25)
network_diff2('Testis', vertex_size_factor=4)
network_diff2('Thymus', vertex_size_factor=0.35)
network_diff2('Fat', vertex_size_factor=0.25)
network_diff2('Heart', vertex_size_factor=1)
network_diff2('Hippocampus', vertex_size_factor=0.2)
network_diff2('Liver', vertex_size_factor=1)
network_diff2('Muscle', vertex_size_factor=2)


# 玫瑰图
erase_df <- data.frame()
rescue_df <- data.frame()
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
  dfAY <- netAY %>% distinct(source, target, interaction_name_2, group) %>% group_by(source, target, interaction_name_2) %>%
    mutate(
      category = case_when(
        n()==2 ~ "Unchanged",
        n()==1 & group=='Young' ~ "Disappear",
        n()==1 & group=='Aged' ~ "Appear"
      )
    ) %>% ungroup() %>% mutate(pair='AY', tissue=tis)
  netEA <- rbind(netE, netA)
  dfEA <- netEA %>% distinct(source, target, interaction_name_2, group) %>% group_by(source, target, interaction_name_2) %>%
    mutate(
      category = case_when(
        n()==2 ~ "Unchanged",
        n()==1 & group=='Aged' ~ "Disappear",
        n()==1 & group=='sEV' ~ "Appear"
      )
    ) %>% ungroup() %>% mutate(pair='EA', tissue=tis)
  appear_sig <- dfAY %>% filter(category=='Appear')
  disappear_sig1 <- dfEA %>% filter(category=='Disappear')
  erase <- left_join(appear_sig, disappear_sig1, by=c('source','target','interaction_name_2'))
  erase_detail <- rbind(erase_detail, erase)
  erase_df <- rbind(erase_df, data.frame(tissue=tis, erased=length(erase$group.y[!is.na(erase$group.y)]), noerased=nrow(erase)-length(erase$group.y[!is.na(erase$group.y)])))
  disappear_sig <- dfAY %>% filter(category=='Disappear')
  appear_sig1 <- dfEA %>% filter(category=='Appear')
  rescue <- left_join(disappear_sig, appear_sig1, by=c('source','target','interaction_name_2'))
  rescue_detail <- rbind(rescue_detail, rescue)
  rescue_df <- rbind(rescue_df, data.frame(tissue=tis, rescued=length(rescue$group.y[!is.na(rescue$group.y)]), norescued=nrow(rescue)-length(rescue$group.y[!is.na(rescue$group.y)])))
}
erase_df <- erase_df %>% pivot_longer(cols=!tissue, names_to='class', values_to='number')
erase_df$tissue <- factor(erase_df$tissue, levels=unique(erase_df$tissue))
erase_df <- erase_df %>% mutate(class=ifelse(class=='erased', 'Erased', 'Unerased'))
ggplot(erase_df, aes(x=tissue, y=number, fill=class)) + geom_col(width=0.9) + scale_fill_manual(values=c('Erased'="#82C822", 'Unerased'="#b2182b80")) + coord_polar() +
  labs(x='',y='',fill='') 
ggsave('figs/fig5/erase_rose.pdf', width=4, height=3)  
rescue_df <- rescue_df %>% pivot_longer(cols=!tissue, names_to='class', values_to='number')
rescue_df$tissue <- factor(rescue_df$tissue, levels=unique(rescue_df$tissue))
rescue_df <- rescue_df %>% mutate(class=ifelse(class=='rescued', 'Rescued', 'Unrescued'))
ggplot(rescue_df, aes(x=tissue, y=number, fill=class)) + geom_col(width=0.9) + scale_fill_manual(values=c('Rescued'="#82C822", 'Unrescued'="#2166ac80")) + coord_polar() +
  labs(x='',y='',fill='') 
ggsave('figs/fig5/rescue_rose.pdf', width=4, height=3) 

# 看成纤维细胞与其他细胞的通讯
erase_detail1 <- erase_detail %>% filter(source %in% c('FAP/Fib','Stromal','Peri','SMC') | target %in% c('FAP/Fib','Stromal','Peri','SMC')) %>% filter(!is.na(group.y))
rescue_detail1 <- rescue_detail %>% filter(source %in% c('FAP/Fib','Stromal','Peri','SMC') | target %in% c('FAP/Fib','Stromal','Peri','SMC')) %>% filter(!is.na(group.y))
library(UpSetR)
ls <- list()
for (tis in unique(erase_detail1$tissue.x)) {
  ls[[tis]] <- unique(erase_detail1$interaction_name_2[erase_detail1$tissue.x==tis])
}
pdf('figs/fig5/fib_erase_upset.pdf', width=8, height=6)
upset(fromList(ls), order.by = "degree", decreasing=F, nsets=length(ls), matrix.color="#3D82D1", main.bar.color="#3D82D1", sets.bar.color=rev(c("#71AAA7","#D6EAA5","#B4E5E1",'#88C86C','#FB9200','#D2B9A7','#CBC5FE','#F7C78C',"#8572EF","#71AAA7",'#0DD0FD')),
  mainbar.y.label = "Frequency", sets.x.label = "Erased signaling pair number", nintersects = NA)
dev.off()

ls <- list()
for (tis in unique(rescue_detail1$tissue.x)) {
  ls[[tis]] <- unique(rescue_detail1$interaction_name_2[rescue_detail1$tissue.x==tis])
}
pdf('figs/fig5/fib_rescue_upset.pdf', width=4, height=4)
upset(fromList(ls), order.by = "degree", decreasing=F, nsets=length(ls), matrix.color='#A11D64', main.bar.color='#A11D64', sets.bar.color=rev(c("#71AAA7",'#88C86C',"#F7C78C",'#D6EAA5',"#D2B9A7")),
  mainbar.y.label = "Frequency", sets.x.label = "Rescued signaling pair number")
dev.off()
