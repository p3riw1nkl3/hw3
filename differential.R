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
# 2.1 Data preparation, untreated and Dexamethazone
# =====================================================
dex_label <- "Dex" 

meta_dex <- meta_provided %>%
  filter(treatment %in% c("untreated", dex_label)) %>%
  as.data.frame()
rownames(meta_dex) <- meta_dex$sample_id
meta_dex$treatment <- factor(meta_dex$treatment, levels = c("untreated", dex_label))
meta_dex$patient   <- factor(meta_dex$patient)

counts_dex <- as.matrix(provided[, meta_dex$sample_id])
stopifnot(ncol(counts_dex) == 8, identical(colnames(counts_dex), rownames(meta_dex)))
table(meta_dex$treatment)

# =====================================================
# 2.2 DESeq2
# =====================================================
dds <- DESeqDataSetFromMatrix(countData = counts_dex,
                              colData   = meta_dex,
                              design    = ~ treatment)

# Išankstinis filtras: genai su >= 10 skaitymų bent 4 mėginiuose (pusė mėginių)
# Filter: genes with >= counts in atleast 4 samples
genes_kept <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[genes_kept, ]
nrow(dds)          # how many genes left for analysis

dds <- DESeq(dds)
resultsNames(dds)


# Results: dex against untreated
res <- results(dds, contrast = c("treatment", dex_label, "untreated"), alpha = 0.05)
summary(res)

# Shrunken log2FC
res_shr <- lfcShrink(dds, coef = resultsNames(dds)[2], type = "apeglm")

# =====================================================
# 2.3 Result table
# =====================================================
res_df <- as.data.frame(res) %>%
  rownames_to_column("entrez") %>%
  mutate(log2FC_shrunk = res_shr$log2FoldChange[match(entrez, rownames(res_shr))],
         symbol = AnnotationDbi::mapIds(org.Hs.eg.db, keys = entrez, keytype = "ENTREZID",
                                        column = "SYMBOL", multiVals = "first"))

# DEG criteria: padj < 0.05 and |shrunken log2FC| > 1
padj_cut <- 0.05
lfc_cut  <- 1
res_df <- res_df %>%
  mutate(significant = !is.na(padj) & padj < padj_cut & abs(log2FC_shrunk) > lfc_cut,
         direction = case_when(significant & log2FC_shrunk > 0 ~ "Up",
                               significant & log2FC_shrunk < 0 ~ "Down",
                               TRUE ~ "NS"))
table(res_df$direction)       # how many up and down DEG

dir.create("results", showWarnings = FALSE)
write.csv(res_df, "results/DESeq2_dex_vs_control.csv", row.names = FALSE)

# =====================================================
# 2.4 Visualizations
# =====================================================

# log2FC spread
ggplot(res_df, aes(log2FC_shrunk)) +
  geom_histogram(bins = 60, fill = "grey60", colour = "white") +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "red") +
  labs(title = "Distribution of shrunken log2 fold changes (dex vs control)",
       x = "Shrunken log2 fold change", y = "Number of genes") +
  theme_bw()

# MA plot
plotMA(res_shr, ylim = c(-4, 4), main = "MA plot: dex vs control (apeglm shrinkage)")

# Volcano plot
top_lab <- res_df %>% filter(significant) %>% arrange(padj) %>% slice_head(n = 15)
ggplot(res_df %>% filter(!is.na(padj)),
       aes(log2FC_shrunk, -log10(padj), colour = direction)) +
  geom_point(alpha = 0.5, size = 1) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed") +
  geom_text_repel(data = top_lab, aes(label = symbol), size = 3, max.overlaps = 30,
                  show.legend = FALSE) +
  scale_colour_manual(values = c(Down = "steelblue", NS = "grey70", Up = "firebrick")) +
  labs(title = "Volcano plot: dexamethasone vs control",
       x = "Shrunken log2 fold change", y = "-log10(adjusted p-value)", colour = "Direction") +
  theme_bw()

# Heatmap: top 40 DEG by padj
vsd_dex <- vst(dds, blind = FALSE)
top_genes <- res_df %>% filter(significant) %>% arrange(padj) %>% slice_head(n = 40)
top_degs_vst <- assay(vsd_all_samples)[top_genes$entrez, ]
rownames(top_degs_vst) <- ifelse(is.na(top_genes$symbol), top_genes$entrez, top_genes$symbol)
pheatmap(top_degs_vst, scale = "row",
         annotation_col = as.data.frame(colData(dds)[, c("treatment", "patient")]),
         main = "Top 40 DEGs (VST, row-scaled)")

# Boxplot / violin for chosen genes
genes_of_interest <- c("DUSP1", "KLF15", "PER1")
genes_of_interest <- res_df %>% filter(symbol %in% genes_of_interest)
norm_counts <- counts(dds, normalized = TRUE)

plot_df <- map_dfr(seq_len(nrow(genes_of_interest)), function(i) {
  tibble(symbol = genes_of_interest$symbol[i],
         expression = norm_counts[genes_of_interest$entrez[i], ],
         sample_id = colnames(norm_counts)) %>%
    left_join(meta_dex %>% select(sample_id, treatment, patient), by = "sample_id")
})
ggplot(plot_df, aes(treatment, expression, fill = treatment)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA) +
  geom_point(aes(shape = patient), size = 2.5, position = position_jitter(width = 0.08, height = 0)) +
  facet_wrap(~ symbol, scales = "free_y") +
  scale_y_log10() +
  labs(title = "Expression of selected genes",
       x = "Treatment", y = "Normalised counts (log10)", fill = "Treatment", shape = "Patient") +
  theme_bw()



