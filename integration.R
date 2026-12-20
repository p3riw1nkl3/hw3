
  library(tidyverse)
  library(DESeq2)
  library(tximport)
  library(pheatmap)
  library(ggrepel)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(msigdbr)
  library(clusterProfiler)
  library(txdbmaker)
  library(GenomicFeatures)
  library(apeglm)

set.seed(123)
select <- dplyr::select

# =====================================================
# 1.1 Count matrix
# =====================================================
provided <- read.delim("data/DEG_data_lung_V1.tsv", row.names = "GeneID", check.names = FALSE)  # TODO: failo pavadinimas
dim(provided)
head(provided[, 1:16])
colnames(provided)

rownames(provided) <- sub("\\..*$", "", rownames(provided))
stopifnot(!any(duplicated(rownames(provided))))


sample_info <- tribble(
  ~sample_id, ~patient, ~treatment,
  "GSM1275862", "N61311", "untreated",
  "GSM1275863", "N61311", "Dex",
  "GSM1275864", "N61311", "Alb",
  "GSM1275865", "N61311", "Dex_Alb",
  "GSM1275866", "N052611", "untreated",
  "GSM1275867", "N052611", "Dex",
  "GSM1275868", "N052611", "Alb",
  "GSM1275869", "N052611", "Dex_Alb",
  "GSM1275870", "N080611", "untreated",
  "GSM1275871", "N080611", "Dex",
  "GSM1275872", "N080611", "Alb",
  "GSM1275873", "N080611", "Dex_Alb",
  "GSM1275874", "N061011", "untreated",
  "GSM1275875", "N061011", "Dex",
  "GSM1275876", "N061011", "Alb",
  "GSM1275877", "N061011", "Dex_Alb",
)

stopifnot(nrow(sample_info) == 16,
          all(colnames(provided) %in% sample_info$sample_id))

meta_provided <- sample_info[match(colnames(provided), sample_info$sample_id), ] %>%
  mutate(method = "provided", biosample = sample_id)

stopifnot(!anyNA(meta_provided$patient), !anyNA(meta_provided$treatment))
table(meta_provided$patient, meta_provided$treatment)

# =====================================================
# 1.2 FeatureCounts and Kallisto
# =====================================================

my_samples <- tribble(
  ~kallisto_dir, ~fc_col,        ~biosample,
  "SRR1039508",     "results/aligned/SRR1039508.bam", "GSM1275862",
  "SRR1039517",     "results/aligned/SRR1039517.bam", "GSM1275871",
  "SRR1039520",     "results/aligned/SRR1039520.bam", "GSM1275874",
  "SRR1039522",     "results/aligned/SRR1039522.bam", "GSM1275876"
)
stopifnot(all(my_samples$biosample %in% colnames(provided)))

# tx2gene 
txdb <- makeTxDbFromGFF("data/annotation.gtf", format = "gtf")
k <- keys(txdb, keytype = "TXNAME")
tx2gene <- AnnotationDbi::select(txdb, k, "GENEID", "TXNAME")
write.csv(tx2gene, "data/tx2gene.csv", row.names = FALSE)


# featureCounts
featurecounts_table <- read.table("counts/featureCounts.txt", header = TRUE, sep = "\t",
                     comment.char = "#", row.names = 1, check.names = FALSE)
colnames(featurecounts_table)
fc_counts <- as.matrix(featurecounts_table[, my_samples$fc_col])
rownames(fc_counts) <- sub("\\..*$", "", rownames(featurecounts_table))
colnames(fc_counts) <- paste0(my_samples$biosample, "_featureCounts")

# Kallisto through tximport
tx2gene <- read.csv("data/tx2gene.csv")
tx2gene[] <- lapply(tx2gene, function(x) sub("\\..*$", "", x))

files <- file.path("kallisto", my_samples$kallisto_dir, "abundance.tsv")
names(files) <- my_samples$biosample
stopifnot(all(file.exists(files)))

kallisto_txi <- tximport(files, type = "kallisto", tx2gene = tx2gene, ignoreTxVersion = TRUE, dropInfReps = TRUE)
kallisto_counts <- round(kallisto_txi$counts)
colnames(kallisto_counts) <- paste0(my_samples$biosample, "_kallisto")

head(rownames(provided)); head(rownames(fc_counts)); head(rownames(kallisto_counts))
colSums(all_counts)
length(common_genes)
head(rownames(provided)); head(rownames(fc_counts)); head(rownames(kallisto_counts))



ensembl_to_entrez <- function(top_degs_vst) {
  map <- AnnotationDbi::select(org.Hs.eg.db, keys = rownames(top_degs_vst),
                               keytype = "ENSEMBL", columns = "ENTREZID")
  map <- map[!is.na(map$ENTREZID), ]
  map <- map[!(duplicated(map$ENSEMBL) | duplicated(map$ENSEMBL, fromLast = TRUE)), ]
  m <- top_degs_vst[map$ENSEMBL, , drop = FALSE]
  rowsum(m, group = map$ENTREZID)
}

fc_counts       <- ensembl_to_entrez(fc_counts)
kallisto_counts <- ensembl_to_entrez(kallisto_counts)

nrow(fc_counts); nrow(kallisto_counts)    # amount of genes left

head(rownames(fc_counts))
nrow(fc_counts)
nrow(kallisto_counts)

# Connecting by common genes
common_genes <- Reduce(intersect, list(rownames(provided),
                                       rownames(fc_counts),
                                       rownames(kallisto_counts)))
length(common_genes) 
all_counts <- cbind(provided[common_genes, ],
                    fc_counts[common_genes, ],
                    kallisto_counts[common_genes, ])
stopifnot(ncol(all_counts) == 24)

# Metadata
meta_own <- bind_rows(
  my_samples %>% mutate(method = "featureCounts",
                        sample_id = paste0(biosample, "_featureCounts")),
  my_samples %>% mutate(method = "kallisto",
                        sample_id = paste0(biosample, "_kallisto"))
) %>%
  left_join(meta_provided %>% select(biosample, patient, treatment), by = "biosample") %>%
  select(sample_id, patient, treatment, method, biosample)

meta_all <- bind_rows(meta_provided, meta_own) %>%
  mutate(method    = factor(method, levels = c("provided", "featureCounts", "kallisto")),
         patient   = factor(patient),
         treatment = factor(treatment)) %>%
  as.data.frame()
rownames(meta_all) <- meta_all$sample_id
stopifnot(identical(meta_all$sample_id, colnames(all_counts)))

dir.create("metadata", showWarnings = FALSE)
write.csv(meta_all, "metadata/sample_metadata.csv", row.names = FALSE)

# =====================================================
# 1.3 Agreement between quantification methods
# =====================================================
qc_metrics <- meta_all %>%
  mutate(lib_size  = colSums(all_counts),
         n_expr_10 = colSums(all_counts >= 10))

# Library size
ggplot(qc_metrics, aes(sample_id, lib_size / 1e6, fill = method)) +
  geom_col() +
  labs(title = "Library size by sample and quantification method",
       x = "Sample", y = "Total gene-level counts (millions)", fill = "Method") +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1))

# Expressed gene count
ggplot(qc_metrics, aes(sample_id, n_expr_10, fill = method)) +
  geom_col() +
  labs(title = "Number of genes with >= 10 counts",
       x = "Sample", y = "Number of genes", fill = "Method") +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1))

# Comparison between same samples and given. Korelation and 100 gene match
log_counts <- log2(all_counts + 1)

pair_stats <- map_dfr(my_samples$biosample, function(b) {
  ref <- b                                    # given sample colname
  map_dfr(c("featureCounts", "kallisto"), function(m) {
    s <- paste0(b, "_", m)
    top_ref <- names(sort(all_counts[, ref], decreasing = TRUE))[1:100]
    top_s   <- names(sort(all_counts[, s],   decreasing = TRUE))[1:100]
    tibble(biosample = b, method = m,
           pearson_log  = cor(log_counts[, ref], log_counts[, s]),
           spearman     = cor(all_counts[, ref], all_counts[, s], method = "spearman"),
           top100_overlap = length(intersect(top_ref, top_s)))
  })
})
pair_stats

# Scatter
scatter_data <- map_dfr(my_samples$biosample, function(b) {
  map_dfr(c("featureCounts", "kallisto"), function(m) {
    tibble(biosample = b, method = m,
           provided = log_counts[, b], mine = log_counts[, paste0(b, "_", m)])
  })
})
ggplot(scatter_data, aes(provided, mine)) +
  geom_point(alpha = 0.15, size = 0.4) +
  geom_abline(colour = "red") +
  facet_grid(method ~ biosample) +
  labs(title = "Provided vs own quantification (same biological samples)",
       x = "log2(provided count + 1)", y = "log2(own count + 1)") +
  theme_bw()

# =====================================================
# 1.4 Normalization, sample correlations and pca_result
# =====================================================
genes_kept <- rowSums(all_counts) >= 10
dds_all_samples <- DESeqDataSetFromMatrix(countData = all_counts[genes_kept, ],
                                  colData   = meta_all,
                                  design    = ~ 1)
vsd_all_samples <- vst(dds_all_samples, blind = TRUE)
vst_mat <- assay(vsd_all_samples)

# Correlation
cor_mat <- cor(vst_mat, method = "pearson")
annot <- meta_all[, c("treatment", "patient", "method")]
pheatmap(cor_mat, annotation_col = annot, annotation_row = annot,
         show_rownames = FALSE,
         main = "Sample-to-sample Pearson correlation (VST)")

# pca_result
pca_result <- prcomp(t(vst_mat), center = TRUE, scale. = FALSE)
percent_var <- round(100 * pca_result$sdev^2 / sum(pca_result$sdev^2), 1)
pca_df <- bind_cols(meta_all, as.data.frame(pca_result$x[, 1:4]))

ggplot(pca_df, aes(PC1, PC2, colour = treatment, shape = method, label = sample_id)) +
  geom_point(size = 3) +
  geom_text_repel(size = 2.5, show.legend = FALSE) +
  labs(title = "pca_result of VST-normalised counts, coloured by treatment",
       x = paste0("PC1 (", percent_var[1], "% variance)"),
       y = paste0("PC2 (", percent_var[2], "% variance)")) +
  theme_bw()

ggplot(pca_df, aes(PC1, PC2, colour = patient, shape = method)) +
  geom_point(size = 3) +
  labs(title = "pca_result of VST-normalised counts, coloured by patient",
       x = paste0("PC1 (", percent_var[1], "% variance)"),
       y = paste0("PC2 (", percent_var[2], "% variance)")) +
  theme_bw()

data.frame(PC = factor(1:10), var = percent_var[1:10]) %>%
  ggplot(aes(PC, var)) + geom_col() +
  labs(title = "Variance explained by principal components",
       x = "Principal component", y = "% variance") +
  theme_bw()

