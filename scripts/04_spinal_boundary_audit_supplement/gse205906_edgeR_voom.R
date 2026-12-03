.libPaths(c("C:/R/Library", .libPaths()))

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("SHAOYAO_DATA_ROOT", unset = "."), "phase1c/data/gse205906")

hisat2_path <- file.path(data_dir, "GSE205906_fixed9_gene_fragments_s0.tsv.gz")
star_path   <- file.path(data_dir, "GSE205906_STAR_fixed9_gene_fragments_s0.tsv.gz")

run_aligner <- function(tsv_path, aligner_name) {
  df <- read.delim(gzfile(tsv_path), check.names = FALSE, stringsAsFactors = FALSE)
  gene_ids <- df[[1]]
  sample_cols <- c("JA1", "JA2", "JA3", "SNI1", "SNI2", "SNI3", "PLM1", "PLM2", "PLM3")
  mat <- as.matrix(df[, sample_cols])
  rownames(mat) <- gene_ids
  storage.mode(mat) <- "numeric"

  grp <- factor(c("JA", "JA", "JA", "SNI", "SNI", "SNI", "PLM", "PLM", "PLM"),
                levels = c("JA", "SNI", "PLM"))
  design <- model.matrix(~ 0 + grp)
  colnames(design) <- c("JA", "SNI", "PLM")

  d_raw <- DGEList(counts = mat, group = grp)
  keep <- filterByExpr(d_raw, design = design) & (rowSums(cpm(d_raw) >= 1) >= 3L)
  d <- calcNormFactors(d_raw[keep, , keep.lib.sizes = FALSE], method = "TMM")

  contr <- makeContrasts(
    local_disease = SNI - JA,
    intervention  = PLM - SNI,
    levels = design
  )

  # edgeR QL robust
  d_disp <- estimateDisp(d, design, robust = TRUE)
  ql_fit <- glmQLFit(d_disp, design, robust = TRUE)

  # limma-voom robust eBayes
  v <- voom(d, design, plot = FALSE)
  v_fit <- lmFit(v, design)
  v_fit <- contrasts.fit(v_fit, contr)
  v_fit <- eBayes(v_fit, robust = TRUE)

  out_rows <- list()
  tables <- list()
  for (cname in colnames(contr)) {
    qlf <- glmQLFTest(ql_fit, contrast = contr[, cname])
    tt_edger <- topTags(qlf, n = Inf, sort.by = "none")$table
    tt_edger$gene_id <- rownames(tt_edger)

    tt_voom <- topTable(v_fit, coef = cname, number = Inf, sort.by = "none")
    tt_voom$gene_id <- rownames(tt_voom)

    out_rows[[paste0("edgeR_", cname)]] <- data.frame(
      aligner = aligner_name,
      method = "edgeR_QL_robust",
      contrast = cname,
      n_total_genes = nrow(mat),
      n_tested_genes = nrow(tt_edger),
      n_fdr_lt_05 = sum(tt_edger$FDR < 0.05, na.rm = TRUE),
      n_up_fdr_lt_05 = sum(tt_edger$FDR < 0.05 & tt_edger$logFC > 0, na.rm = TRUE),
      n_down_fdr_lt_05 = sum(tt_edger$FDR < 0.05 & tt_edger$logFC < 0, na.rm = TRUE),
      min_p = min(tt_edger$PValue, na.rm = TRUE),
      min_fdr = min(tt_edger$FDR, na.rm = TRUE),
      stringsAsFactors = FALSE
    )

    out_rows[[paste0("voom_", cname)]] <- data.frame(
      aligner = aligner_name,
      method = "limma_voom_robust",
      contrast = cname,
      n_total_genes = nrow(mat),
      n_tested_genes = nrow(tt_voom),
      n_fdr_lt_05 = sum(tt_voom$adj.P.Val < 0.05, na.rm = TRUE),
      n_up_fdr_lt_05 = sum(tt_voom$adj.P.Val < 0.05 & tt_voom$logFC > 0, na.rm = TRUE),
      n_down_fdr_lt_05 = sum(tt_voom$adj.P.Val < 0.05 & tt_voom$logFC < 0, na.rm = TRUE),
      min_p = min(tt_voom$P.Value, na.rm = TRUE),
      min_fdr = min(tt_voom$adj.P.Val, na.rm = TRUE),
      stringsAsFactors = FALSE
    )

    tables[[cname]] <- list(edger = tt_edger, voom = tt_voom)
  }

  list(summary = do.call(rbind, out_rows), tables = tables, tested_genes = rownames(d))
}

res_h <- run_aligner(hisat2_path, "HISAT2_s0")
res_s <- run_aligner(star_path, "STAR_s0")

summary_df <- rbind(res_h$summary, res_s$summary)
rownames(summary_df) <- NULL
write.table(summary_df, file.path(data_dir, "cold_hisat2_vs_star_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Cross-aligner correlations and DEG overlaps
corrs <- list()
for (cname in c("local_disease", "intervention")) {
  eh <- res_h$tables[[cname]]$edger
  es <- res_s$tables[[cname]]$edger
  common_e <- intersect(eh$gene_id, es$gene_id)
  eh_c <- eh[match(common_e, eh$gene_id), ]
  es_c <- es[match(common_e, es$gene_id), ]
  sig_eh <- eh$gene_id[eh$FDR < 0.05]
  sig_es <- es$gene_id[es$FDR < 0.05]

  vh <- res_h$tables[[cname]]$voom
  vs <- res_s$tables[[cname]]$voom
  common_v <- intersect(vh$gene_id, vs$gene_id)
  vh_c <- vh[match(common_v, vh$gene_id), ]
  vs_c <- vs[match(common_v, vs$gene_id), ]
  sig_vh <- vh$gene_id[vh$adj.P.Val < 0.05]
  sig_vs <- vs$gene_id[vs$adj.P.Val < 0.05]

  corrs[[cname]] <- list(
    edger_common_genes = length(common_e),
    edger_logfc_spearman = unname(cor(eh_c$logFC, es_c$logFC, method = "spearman")),
    edger_sig_hisat2 = length(sig_eh),
    edger_sig_star = length(sig_es),
    edger_sig_intersection = length(intersect(sig_eh, sig_es)),
    edger_sig_union = length(union(sig_eh, sig_es)),
    voom_common_genes = length(common_v),
    voom_logfc_spearman = unname(cor(vh_c$logFC, vs_c$logFC, method = "spearman")),
    voom_sig_hisat2 = length(sig_vh),
    voom_sig_star = length(sig_vs),
    voom_sig_intersection = length(intersect(sig_vh, sig_vs)),
    voom_sig_union = length(union(sig_vh, sig_vs))
  )
}

write_json(corrs, file.path(data_dir, "cold_hisat2_vs_star_corrs.json"), auto_unbox = TRUE, pretty = TRUE)
cat("GSE205906 cold edgeR/voom completed successfully.\n")
