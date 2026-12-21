library(dplyr)

gene_ls <- list('ENSMUSG00000029167' = 'PGC1A', 'ENSMUSG00000020063' = 'SIRT1','ENSMUSG00000036023' = 'PARP2', 'ENSMUSG00000036450' = 'HIF1an', 'ENSMUSG00000022892' = 'APP')

ts_input <- read.table('/home/MF21300020/single_cell/aging/miRNA/3utr_mouse.txt')

selected <- ts_input[ts_input$V1=='ENSMUSG00000029167' | ts_input$V1=='ENSMUSG00000020063' |
  ts_input$V1=='ENSMUSG00000036023' | ts_input$V1=='ENSMUSG00000036450' | ts_input$V1=='ENSMUSG00000022892', ]

# targetscan 将同一基因的3utr合并
utr_ls <- list()
for (gene in unique(selected$V1)) {
    sub <- selected[selected$V1==gene, ]
    utr <- ''
    for (seq in sub$V3) {
      utr <- paste0(utr, 'NNNNNNNNNN', seq)
    }
    gene_sym <- gene_ls[[gene]]
    utr_ls[[gene_sym]] <- utr
}

ts_utr <- data.frame(gene = names(utr_ls), species = '10090', utr = unlist(utr_ls, use.names = F))
write.table(ts_utr, '3utr_mouse.txt', quote = F, sep = '\t', row.names = F, col.names = F)

# miranda
genes <- selected$V1
utrs <- selected$V3
lines <- c()
for (i in 1:nrow(selected)) {
    gene <- genes[i]
    gene_sym <- gene_ls[[gene]]
    utr <- utrs[i]
    lines <- c(lines, paste0('>', gene_sym, '\n', utr))
}
writeLines(lines, '3utr_mouse_clean.fa')
