topG_filtered <- read.csv("HIV.csv", header = TRUE, sep = ",")

gene_list <- topG_filtered$gene

enrich_result <- enrichGO(gene = gene_list, 
                          OrgDb = org.Hs.eg.db, 
                          keyType = "ENSEMBL",
                          ont = "BP",  # Choose the ontology you are interested in, e.g., "BP" for Biological Process, "MF" for Molecular Function, or "CC" for Cellular Component.
                          pvalueCutoff = 0.05,
                          pAdjustMethod = "BH",
                          qvalueCutoff = 0.05,
                          universe = NULL,
                          minGSSize = 10,
                          maxGSSize = 500,
                          readable = TRUE)


# Sort the 'enrich_result' data frame by 'p.adjust' values
enrich_result_sorted <- enrich_result[order(enrich_result$p.adjust), ]

# Specify the file path where you want to save the CSV file
csv_file_path <- "enrich_result_sorted.csv"

# Save the sorted data frame as a CSV file
write.csv(enrich_result_sorted, file = csv_file_path, row.names = FALSE)

# Create the bar plot
ggplot(enrich_result_sorted, aes(x = reorder(Description, p.adjust), y = Count, fill = p.adjust)) +
  geom_bar(stat = "identity", color = "black") +
  scale_fill_gradient(low = "blue", high = "red") +
  labs(title = "Enriched GO Terms",
       x = "GO Terms",
       y = "Count",
       fill = "Adjusted p-value") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
        legend.position = "right") +
  scale_y_continuous(labels = comma)



ggsave("HIV.png", width = 20, height = 10, units = "in")

