

library(factoextra) 

#PCA vis 

pca_log_counts <- prcomp(t(log_counts))
fviz_screeplot(pca_log_counts)
fviz_pca_ind(pca_log_counts)

nrow(pca_log_counts$x)
## ctrl vs mdd with colors
fviz_pca_ind(pca_log_counts,
             habillage = metadata_AnCg$diagnosis,
             addEllipses = FALSE,
             palette = c("#E64B35", "#4DBBD5"),
             legend.title = "Diagnosis")


## Multiple testing 

# no need to create a test statistic because we are using DESeq2
# Moreover, DESeq2 uses a binomial model, more suited for RNA Seq
  #counts
dds <- DESeq(dds)
DE_results <- results(dds)


# extract raw p-values 
pv1 <- DE_results$pvalue

# distribution of p-values 
hist(pv1,
     main = "Distribution of raw p-values",
     xlab = "P-values",
     col = "lightblue")

# extract adjusted p-values 
padj1 <- DE_results$padj

# distribution of adjusted p-values 
hist(padj1,
     main = "Distribution of adjusted p-values using BH",
     xlab = "Adjusted p-values",
     col = "lightblue")

#-> all the adjusted p values are the same, this preshots that
  #nothing is significant for the FDR of 0.05 

# lfc 
l2fc1<- DE_results$log2FoldChange
hist(l2fc1)


## volcano plot 

plot(DE_results$log2FoldChange, -log10(DE_results$padj)) %>% 
  abline(v = c(-1, 1), col = "red") %>% 
  abline(h = -log10(0.05), col = "green")

#with title and legends

plot(DE_results$log2FoldChange, -log10(DE_results$padj),
     main = "Differential gene expression in MDD vs Control",
     xlab = "Log2 Fold Change (MDD vs CTRL)",
     ylab = "-Log10 Adjusted p-value") %>% 
  abline(v = c(-1, 1), col = "red") %>% 
  abline(h = -log10(0.05), col = "green")

## not possible to obtain a heatmap with these results 




