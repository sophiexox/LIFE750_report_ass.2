install.packages("BiocManager")
BiocManager::install("DESeq2")
install.packages(c("tidyverse", "gplots", "RColorBrewer"))
BiocManager::install(c("airway"))
library(DESeq2)
library(tidyverse)
library(RColorBrewer)
library(gplots)

getwd()

list.files()

counts_data <- read.delim("gene_counts.tsv",
                          row.names = 1,
                          check.names = FALSE)

colData <- read.delim("sample_metadata.tsv",
                      row.names = 1)
head(counts_data)
colData

colData <- colData[colnames(counts_data), , drop = FALSE]

all(colnames(counts_data) == rownames(colData))

all(colnames(counts_data) %in% rownames(colData))

dds <- DESeqDataSetFromMatrix(countData = counts_data,
                              colData = colData,
                              design = ~ condition)

dds

keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]

dds


dds$condition <- relevel(dds$condition, ref = "normal")

dds <- DESeq(dds)

res <- results(dds)

res <- res[order(res$padj), ]

summary(res)


#######################
##### plots ##########


### MA plot
plotMA(res)


### histogram
hist(res$padj,
     breaks = 50,
     col = "grey",
     main = "Adjusted p-value distribution",
     xlab = "Adjusted p-value")



### histogram log2 fold changes
hist(res$log2FoldChange,
     breaks = 50,
     col = "steelblue",
     main = "Log2 Fold Change Distribution",
     xlab = "Log2 Fold Change")



### r-log transformation
rld <- rlogTransformation(dds)



### PCA plot
pcaData <- plotPCA(rld, intgroup = "condition", returnData = TRUE)

percentVar <- round(100 * attr(pcaData, "percentVar"))

library(ggplot2)

ggplot(pcaData, aes(x = PC1, y = PC2, colour = condition)) +
  geom_point(size = 5) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA of RNA-seq samples") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5),
    text = element_text(size = 13)
  )




### sample distance heatmap 
library(RColorBrewer)
library(gplots)

mycols <- brewer.pal(8,"Dark2")[1:length(unique(colData$condition))]

sampleDists <- as.matrix(dist(t(assay(rld))))

heatmap.2(as.matrix(sampleDists),
          key = FALSE,
          trace = "none",
          col = colorpanel(100, "black", "white"), #### <- specifically suggested by chatgpt for colourblind acessability
          ColSideColors = mycols[colData$condition],
          RowSideColors = mycols[colData$condition],
          margin = c(10,10),
          main = "Sample Distance Matrix")


########## export DE genes
res_df <- as.data.frame(res)

write.csv(res_df,
          file = "DESeq2_all_results.csv")
sig_res <- subset(res_df, padj < 0.1)

write.csv(sig_res,
          file = "DESeq2_significant_genes.csv")



library(ggplot2)

res_df <- as.data.frame(res)

res_df$significant <- ifelse(res_df$padj < 0.1,
                             "Significant",
                             "Not Significant")
##### USE COLOUR BLIND-FRIENDLY COLOURS:

ggplot(res_df,
       aes(x = log2FoldChange,
           y = -log10(padj),
           color = significant)) +
  geom_point(alpha = 0.7, size = 2) +
  scale_color_manual(values = c("black", "purple")) +
  theme_bw() +
  labs(title = "Volcano Plot",
       x = "Log2 Fold Change",
       y = "-Log10 Adjusted p-value") +
  theme(plot.title = element_text(hjust = 0.5))
