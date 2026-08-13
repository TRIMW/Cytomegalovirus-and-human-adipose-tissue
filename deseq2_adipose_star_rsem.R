library(tximport)
library(DESeq2)
library(ggplot2)


# samples_fp <- '/n/groups/kirschner/Will/HCMV/AdiposeTissue/deseq2/samples_star_rsem_tximport.csv'
samples_fp <- '/Users/willtrim/Documents/data/HCMV/adipose/samples_star_rsem_tximport.csv'
samples <- read.csv(samples_fp, sep=",")


rownames(samples) <- samples$participant_id
samples <- samples[-which(rownames(samples) %in% c("Y11")),]
files <- samples$filepath
names(files) <- samples$participant_id
# remove an outlier-looking sample (with low RIN number)
# samples <- samples[!(samples$patient %in% c("I2")),]

# body_characteristics_fp <- '/n/groups/kirschner/Will/HCMV/CMV_body_characteristics.csv'
body_characteristics_fp <- '/Users/willtrim/Documents/projs/HCMV/CMV_body_characteristics.csv'
virus_load <- read.csv(body_characteristics_fp, sep=",")
rownames(virus_load) <- virus_load$participant_id
virus_load[virus_load$CMV == "<< Y range", "CMV"] = 0
virus_load$CMV <- as.numeric(virus_load$CMV)
samples$age <- factor(samples$age)
samples$virus <- factor(samples$virus)
samples$virus_load <- virus_load[samples$participant_id, "CMV"]
levels(samples$age) <- c("Y", "O")
levels(samples$virus) <- c("neg", "pos")
samples$group <- paste(samples$age, samples$virus, sep="_")
samples$group <- factor(samples$group)

# tx2gene_fp <- '/n/groups/kirschner/Will/HCMV/AdiposeTissue/nfcore_rnaseq_3.14.0/kallisto/tx2gene.tsv'
tx2gene_fp <- '/Users/willtrim/Documents/data/HCMV/adipose/nfcore_rnaseq_3.14.0/tx2gene.tsv'
tx2gene <- read.csv(tx2gene_fp, sep="\t", header=FALSE)

txi <- tximport(files, type = "rsem", tx2gene = tx2gene)


# design_matrix <- model.matrix(~ group + tmp + patient  + tmp:group, data = samples)
# print(design_matrix)
# design_matrix <- design_matrix[,-which(colnames(design_matrix) %in% c("patientA2"))]
# library(limma)
# is.fullrank(design_matrix)
# model.matrix(design(dds), data=as.data.frame(colData(dds)))

dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ age + virus + age:virus)
# dds <- DESeqDataSetFromTximport(txi, colData = samples, design = design_matrix)

# filter low counts
keep <- rowSums(counts(dds) >= 5) >= 3
dds <- dds[keep,]

dds <- DESeq(dds)


# PCA
rld <- rlog(dds, blind=TRUE)
# plot(assay(rld)[,1:2], cex=.1)
plotPCA(rld, intgroup="age")
plotPCA(rld, intgroup="virus")

pcaData <- plotPCA(rld, intgroup=c("age", "virus"), returnData=TRUE, ntop=1000)
levels(pcaData$virus) <- c("CMV-", "CMV+")
levels(pcaData$age) <- c("Young", "Old")
pcaData$group <- factor(pcaData$group, levels = c("Y:neg", "Y:pos", "O:neg", "O:pos"))
levels(pcaData$group) <- c("CMV- Young", "CMV+ Young", "CMV- Old", "CMV+ Old")

percentVar <- round(100 * attr(pcaData, "percentVar"))
p <- ggplot(pcaData, aes(PC1, PC2, color=virus, shape=age)) +
  geom_point(size=6) +
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +
  coord_fixed(ratio = 2.2) +
  stat_ellipse(geom = "polygon",
               aes(fill = virus, group=virus),
               alpha = 0.1) +
  scale_color_manual(values = c("CMV-" = "#999797", "CMV+" = "#a73bf5"), name = "sero-status") +
  scale_fill_manual(values = c("CMV-" = "#ACACAC", "CMV+" = "#BE6FF7"), name = "sero-status") +
  theme_minimal(base_size=38) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        legend.title = element_text(size = 36), #, face = "bold"), # Change legend title font size and style
        legend.text = element_text(size = 32) # Change legend text (labels) font size
  ) + guides(fill = guide_legend(override.aes = list(size = 6, shape = 15, linetype = 0, fill=NA)))
p
setwd("/Users/willtrim/Documents/projs/HCMV/figures")
ggsave("PCA.png", plot = p, dpi = 300)

# PC1
p <- ggplot(pcaData, aes(y=PC1, x=group, color=group, fill=group)) + geom_boxplot(alpha = 0.3) +
  coord_flip() +
  theme_minimal(base_size=38) +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_text(),
        axis.text.x = element_text(),
        legend.position = "none",
        # legend.title = element_text(size = 36), #, face = "bold"), # Change legend title font size and style
        # legend.text = element_text(size = 32) # Change legend text (labels) font size
  ) +
  scale_color_manual(values = c("CMV- Old" = "black", "CMV+ Old" = "purple", "CMV- Young" = "black", "CMV+ Young" = "purple")) +
  scale_fill_manual(values = c("CMV- Old" = "black", "CMV+ Old" = "purple", "CMV- Young" = "black", "CMV+ Young" = "purple"))
p
# + guides(fill = guide_legend(override.aes = list(size = 6, shape = 15, linetype = 0, fill=NA)))
# setwd("/n/groups/kirschner/Will/HCMV/AdiposeTissue/deseq2")
ggsave("PC1.png", plot = p, dpi = 300)

# PC2
ggplot(pcaData, aes(y=PC2, x=group, color=group)) + geom_boxplot() + 
  theme_minimal(base_size=38) +
  theme(axis.title.x = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        # legend.title = element_text(size = 36), #, face = "bold"), # Change legend title font size and style
        # legend.text = element_text(size = 32) # Change legend text (labels) font size
  ) 

# PC loadings:
# calculate the variance for each gene
rv <- rowVars(assay(rld))

ntop = 10000
# select the ntop genes by variance
select <- order(rv, decreasing=TRUE)[seq_len(min(ntop, length(rv)))]

# perform a PCA on the data in assay(x) for the selected genes
pca <- prcomp(t(assay(rld)[select,]))
loadings <- as.data.frame(pca$rotation)


library(org.Hs.eg.db)
library(clusterProfiler)
library(dplyr)

res_ids <- sapply(strsplit(rownames(loadings), "\\."), head, 1)
res_ids_df = data.frame(gene_version=rownames(loadings), gene_id=res_ids, row.names = res_ids)


res_names <- bitr(res_ids, fromType="ENSEMBL", 
                  toType="SYMBOL", 
                  OrgDb="org.Hs.eg.db") #NA values drop by default

res_names <- res_names %>%
  distinct(ENSEMBL, .keep_all = TRUE)

# res_names <- res_names %>%
  # distinct(SYMBOL, .keep_all = TRUE)

res_names$gene_version <- res_ids_df[res_names$ENSEMBL, "gene_version"]
rownames(res_names) <- res_names$gene_version

PC1 <- loadings[order(loadings$PC1),]
n_top = 30
PC1_down <- res_names[rownames(head(PC1,n_top)), "SYMBOL"]
PC1_down
PC1_up <- res_names[rownames(tail(PC1,n_top)), "SYMBOL"]
PC1_up

loadings$gene_name <- res_names[rownames(loadings), "SYMBOL"]

# panel.grid.major = element_blank(),
# panel.grid.minor = element_blank()
# + ggtitle("PCA") 

setwd("/n/groups/kirschner/Will/HCMV/AdiposeTissue/deseq2")
write.csv(loadings, "star_rsem_rlog_PC_loadings.csv", row.names = TRUE)


resultsNames(dds)


res <- results(dds, name="ageO.viruspos", alpha=0.05)
summary(res)
resSort <- res[order(res$padj),]
head(resSort)

res <- results(dds, name="virus_pos_vs_neg", alpha=0.05)
summary(res)
resSort <- res[order(res$padj),]
head(resSort)

res <- results(dds, name="age_1_vs_0", alpha=0.05)
summary(res)
resSort <- res[order(res$padj),]
head(resSort)

res <- results(dds, name="virus_load", alpha=0.05)
summary(res)
resSort <- res[order(res$padj),]
head(resSort)

res <- results(dds, contrast=c("group", "Y_pos", "Y_neg"), alpha=0.05)
summary(res)
resSort <- res[order(res$padj),]
head(resSort)

res <- results(dds, contrast=c("group", "O_neg", "Y_neg"), alpha=0.05)
summary(res)
resSort <- res[order(res$padj),]
head(resSort)

res <- results(dds, contrast=c("group", "O_pos", "O_neg"), alpha=0.05)
summary(res)
resSort <- res[order(res$padj),]
head(resSort)

res <- results(dds, name="age_O_vs_Y", alpha=0.05)
summary(res)
resSort <- res[order(res$padj),]
head(resSort)

# virus effect within Young (what you already have):
res <- results(dds, name = "virus_pos_vs_neg")

# virus effect within Old = virus_pos_vs_neg + ageO.viruspos
res <- results(dds, contrast = list(c("virus_pos_vs_neg", "ageO.viruspos")))

# age effect within neg (what you already have):
res <- results(dds, name = "age_O_vs_Y")

# age effect within pos = age_O_vs_Y + ageO.viruspos
res <- results(dds, contrast = list(c("age_O_vs_Y", "ageO.viruspos")))


# is Old/CMV− expression different from Young/CMV+ expression
res <- results(dds, contrast = list(c("age_O_vs_Y"), c("virus_pos_vs_neg")))

# ageing and virus interaction
res <- results(dds, name="ageO.viruspos")


# age effect within pos = age_O_vs_Y + ageO.viruspos
res <- results(dds, contrast = list(c("age_O_vs_Y", "ageO.viruspos", "virus_pos_vs_neg")))


summary(res)
resSort <- res[order(res$padj),]
head(resSort)

setwd("/Users/willtrim/Documents/projs/HCMV/intermediate_files")
write.csv(resSort, "star_rsem_ageing_and_virus.csv", row.names = TRUE)


# Volcano plot
library(EnhancedVolcano)
library(org.Hs.eg.db)
library(clusterProfiler)
library(dplyr)

res_ids <- sapply(strsplit(rownames(resSort), "\\."), head, 1)

res_names <- bitr(res_ids, fromType="ENSEMBL", 
                  toType="SYMBOL", 
                  OrgDb="org.Hs.eg.db") #NA values drop by default

res_names <- res_names %>%
  distinct(ENSEMBL, .keep_all = TRUE)

rownames(res_names) <- res_names$ENSEMBL

resSort$symbol <- res_names[res_ids, "SYMBOL"]
resSort_ <- resSort[abs(resSort$log2FoldChange) > 1,]

keyvals <- ifelse(
  (resSort$pvalue < 0.01) & (resSort$log2FoldChange > 0), 'red',
  ifelse((resSort$pvalue < 0.01) & (resSort$log2FoldChange < 0), 'royalblue',
         '#4d4c4c'))
keyvals[is.na(keyvals)] <- '#4d4c4c'
names(keyvals)[keyvals == 'red'] <- 'Upregulated (P < 0.01)'
names(keyvals)[keyvals == '#4d4c4c'] <- 'Non-DEGs'
names(keyvals)[keyvals == 'royalblue'] <- 'Downregulated (P < 0.01)'


p <- EnhancedVolcano(
  resSort,
  lab=resSort$symbol,
  x="log2FoldChange",
  y="pvalue",
  pCutoff=0.01,
  FCcutoff=0,
  title="",
  subtitle="",
  drawConnectors=TRUE,
  widthConnectors = 0.5,
  colConnectors = 'black',
  arrowheads = FALSE,
  pointSize = 1.2,
  labSize=7,
  selectLab=c("PTCHD3", "B3GAT1", "PEAK3", "GZMH", "TRGV4", "SIGLEC15", "SHCBP1"),
  # colAlpha = 1,
  colCustom = keyvals,
  cutoffLineType = 'blank',
  ylim = c(0,7),
  # xlim = c(-6, 6),
  hline = c(0.01),
  hlineCol = c('#333232'),
  hlineType = c('longdash'),
  hlineWidth = c(0.5),
  # gridlines.major = FALSE,
  gridlines.minor = FALSE,
  border = 'partial',
  borderWidth = 1,
  borderColour = 'black',
  legendPosition = 'right',
  legendLabSize = 15,
  legendIconSize = 5.0,
  caption=NULL,
  # min.segment.length=0.5
) + 
  labs(color = NULL) +
  theme_minimal(base_size=28) +
  theme(legend.title = element_text(size = 26), #, face = "bold"), # Change legend title font size and style
        legend.text = element_text(size = 18) # Change legend text (labels) font size
  ) #+ guides(fill = guide_legend(override.aes = list(size = 6, shape = 15, linetype = 0, fill=NA)))


p
# setwd("/n/groups/kirschner/Will/HCMV/AdiposeTissue/deseq2")
ggsave("volcano.png", plot = p, dpi = 300)

# plot gene counts split by group
plotit <- function(d, title) {
  ggplot(d, aes(x=virus, y=count, group=age)) + 
    geom_jitter(size=1.5, position = position_jitter(width=.15)) +
    facet_wrap(~ age) + 
    stat_summary(fun.y=mean, geom="line", colour="red", size=0.8) + 
    xlab("age") + ylab("counts") + ggtitle(title)
}


library(org.Hs.eg.db)
library(clusterProfiler)
library(dplyr)

res_ids <- sapply(strsplit(rownames(resSort), "\\."), head, 1)
res_ids_df = data.frame(gene_version=rownames(resSort), gene_id=res_ids, row.names = res_ids)


res_names <- bitr(res_ids, fromType="ENSEMBL", 
                  toType="SYMBOL", 
                  OrgDb="org.Hs.eg.db") #NA values drop by default

res_names <- res_names %>%
  distinct(ENSEMBL, .keep_all = TRUE)

res_names <- res_names %>%
  distinct(SYMBOL, .keep_all = TRUE)

rownames(res_names) <- res_names$SYMBOL

gene_name <- "RYR3"
gene_id <- res_names[gene_name, "ENSEMBL"]
gene_version_id <- res_ids_df[gene_id, "gene_version"]
  
data <- plotCounts(dds, gene=gene_version_id, intgroup=c("age","virus"), returnData=TRUE, normalized=TRUE)
levels(data$age) <- c("Y", "O")
levels(data$virus) <- c("HCMV-", "HCMV+")
plotit(data, gene_name) #+ ylim(7,13)



setwd("/n/groups/kirschner/Will/HCMV/AdiposeTissue/deseq2")
write.csv(resSort, "star_rsem_O_virus_1_vs_0.csv", row.names = TRUE)


normalized_counts <- counts(dds, normalized=TRUE)
write.csv(normalized_counts, "star_rsem_normalized_counts.csv", row.names = TRUE)

rlog_matrix <- assay(rld)
write.csv(rlog_matrix, "star_rsem_rlog_counts.csv", row.names = TRUE)

write.csv(pcaData, "star_rsem_pcaData.csv", row.names = TRUE)
