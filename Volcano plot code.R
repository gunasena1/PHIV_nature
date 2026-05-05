

#--------------------------------
if (!requireNamespace('BiocManager', quietly = TRUE))
  install.packages('BiocManager')

BiocManager::install('EnhancedVolcano')

res <- read.csv("HIV Vs HIV CAC.csv")

# Extract gene names from the "Gene.name" column
gene_names <- res$GeneSymbol

# Specify genes to highlight using selectLab
genes_to_highlight <- c('VCAM1')  # Modify as needed









# Filter gene names to include only those in genes_to_highlight
selected_genes <- intersect(genes_to_highlight, gene_names)

keyvals <- ifelse(
  res$log2FoldChange < -2 & res$pvalue < 0.05, 'red',
  ifelse(res$log2FoldChange > 2 & res$pvalue < 0.05, 'blue',
         'black'))
keyvals[is.na(keyvals)] <- 'black'
names(keyvals)[keyvals == 'blue'] <- 'Up'
names(keyvals)[keyvals == 'black'] <- 'Nonsig'
names(keyvals)[keyvals == 'red'] <- 'Down'


volcano_plot <- EnhancedVolcano(res,
                                lab = gene_names,  # Use gene_names instead of rownames(res)
                                x = 'log2FoldChange',
                                y = 'pvalue',
                                selectLab = selected_genes,
                                xlab = bquote(~Log[2]~ 'fold change'),
                                pCutoff = 0.05,
                                FCcutoff = 0.3,
                                pointSize = 4.0,
                                labSize = 6.0,
                                #col=c('black', 'black', 'black', 'red3'),
                                labCol = 'black',
                                labFace = 'bold',
                                boxedLabels = TRUE,
                                colCustom = keyvals,
                                colAlpha = 4/5,
                                legendPosition = 'right',
                                legendLabSize = 14,
                                legendIconSize = 4.0,
                                drawConnectors = TRUE,
                                widthConnectors = 1.0,
                                colConnectors = 'black',
                                ylim = c(0, 8),
                                xlim = c(-6, 6))

tiff("volcano_plot HIV  v HIV testing OCt.tiff", width = 20, height = 12, units = "in", res = 300)
print(volcano_plot)
dev.off()










