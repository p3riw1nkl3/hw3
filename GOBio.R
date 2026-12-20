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
# 3.1 ORA: GO Biological Process
# =====================================================

# Background. all genes, which were analysed DESeq2
universe <- res_df %>% filter(!is.na(padj)) %>% pull(entrez)
length(universe)

# DEG list
deg_up   <- res_df %>% filter(direction == "Up")   %>% pull(entrez)
deg_down <- res_df %>% filter(direction == "Down") %>% pull(entrez)
length(deg_up); length(deg_down)

run_go <- function(genes) {
  ego <- enrichGO(gene          = genes,
                  universe      = universe,
                  OrgDb         = org.Hs.eg.db,
                  keyType       = "ENTREZID",
                  ont           = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff  = 0.05,
                  qvalueCutoff  = 0.05,
                  minGSSize     = 10,
                  maxGSSize     = 500,
                  readable      = TRUE)
  simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
}
ego_up   <- run_go(deg_up)
ego_down <- run_go(deg_down)

nrow(as.data.frame(ego_up)); nrow(as.data.frame(ego_down))

# Visualization 1: dotplot, up vs down
ego_cmp <- compareCluster(geneClusters = list(Up = deg_up, Down = deg_down),
                          fun = "enrichGO", universe = universe,
                          OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                          pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05,
                          readable = TRUE)
ego_cmp <- simplify(ego_cmp, cutoff = 0.7)
dotplot(ego_cmp, showCategory = 10) +
  labs(title = "GO BP enrichment: upregulated vs downregulated DEGs")

# Visualization 2: barplot upregulated
barplot(ego_up, showCategory = 15) +
  labs(title = "GO BP enrichment of upregulated DEGs")

# Visualization 3: emapplot downreguliuotiems
if (nrow(as.data.frame(ego_down)) > 2) {
  emapplot(pairwise_termsim(ego_down), showCategory = 20) +
    labs(title = "GO BP term network, downregulated DEGs")
}

dir.create("results", showWarnings = FALSE)
write.csv(as.data.frame(ego_up),   "results/ORA_GOBP_up.csv",   row.names = FALSE)
write.csv(as.data.frame(ego_down), "results/ORA_GOBP_down.csv", row.names = FALSE)

# =====================================================
# 3.2 GSEA: MSigDB Hallmark
# =====================================================
# Rating metric. DESeq2 Wald statistics (log2FC / SE). Uses all analysed genes
ranks <- res_df %>% filter(!is.na(stat)) %>% select(entrez, stat)
gene_list <- setNames(ranks$stat, ranks$entrez)
gene_list <- sort(gene_list, decreasing = TRUE)
stopifnot(!any(duplicated(names(gene_list))))

# Hallmark gene sets (Entrez)
hallmark <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
                     error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
id_col <- intersect(c("ncbi_gene", "entrez_gene"), colnames(hallmark))[1]
term2gene <- hallmark %>%
  transmute(term = gs_name, gene = as.character(.data[[id_col]])) %>%
  distinct()

gsea_res <- GSEA(geneList      = gene_list,
                 TERM2GENE     = term2gene,
                 minGSSize     = 15,
                 maxGSSize     = 500,
                 pvalueCutoff  = 0.05,
                 pAdjustMethod = "BH",
                 eps           = 0,
                 seed          = TRUE,
                 verbose       = FALSE)

gsea_df <- as.data.frame(gsea_res)
gsea_df %>% select(ID, NES, pvalue, p.adjust, setSize) %>% arrange(desc(NES))

write.csv(gsea_df, "results/GSEA_hallmark.csv", row.names = FALSE)

# Visualization 1: dotplot, positive and negative separate
dotplot(gsea_res, showCategory = 15, split = ".sign") +
  facet_grid(. ~ .sign) +
  labs(title = "GSEA (Hallmark): positively vs negatively enriched sets")

# Visualization 2: enrichment graph for two sets
top_pos <- gsea_df %>% filter(NES > 0) %>% slice_max(NES, n = 1) %>% pull(ID)
top_neg <- gsea_df %>% filter(NES < 0) %>% slice_min(NES, n = 1) %>% pull(ID)
# TODO: arba nurodykite pats įdomius rinkinius, pvz. c("HALLMARK_TNFA_SIGNALING_VIA_NFKB", ...)
gseaplot2(gsea_res, geneSetID = c(top_pos, top_neg), pvalue_table = TRUE,
          title = "GSEA enrichment curves: top positive and negative sets")

# Visualization 3: ridgeplot
ridgeplot(gsea_res, showCategory = 15) +
  labs(title = "Distribution of ranking statistic in enriched Hallmark sets")

# =====================================================
# 3.3 ORA ir GSEA comparison 
# =====================================================
ora_hall <- function(genes) {
  enricher(gene = genes, universe = universe, TERM2GENE = term2gene,
           pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05,
           minGSSize = 10, maxGSSize = 500)
}
ora_hall_up   <- ora_hall(deg_up)
ora_hall_down <- ora_hall(deg_down)

sets_gsea_pos <- gsea_df %>% filter(NES > 0) %>% pull(ID)
sets_gsea_neg <- gsea_df %>% filter(NES < 0) %>% pull(ID)
sets_ora_up   <- as.data.frame(ora_hall_up)$ID
sets_ora_down <- as.data.frame(ora_hall_down)$ID

compare_tbl <- tibble(
  comparison = c("Up DEGs (ORA) vs positive NES (GSEA)",
                 "Down DEGs (ORA) vs negative NES (GSEA)"),
  n_ORA   = c(length(sets_ora_up), length(sets_ora_down)),
  n_GSEA  = c(length(sets_gsea_pos), length(sets_gsea_neg)),
  shared  = c(length(intersect(sets_ora_up, sets_gsea_pos)),
              length(intersect(sets_ora_down, sets_gsea_neg)))
)
compare_tbl
intersect(sets_ora_up, sets_gsea_pos)
setdiff(sets_gsea_pos, sets_ora_up)      # GSEA
setdiff(sets_ora_up, sets_gsea_pos)      # ORA

