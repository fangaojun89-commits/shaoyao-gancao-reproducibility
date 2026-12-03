.libPaths(c("C:/R/Library", .libPaths()))

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(jsonlite)
})

base_dir <- file.path(Sys.getenv("SHAOYAO_DATA_ROOT", unset = "."), "phase1c")
d277     <- file.path(base_dir, "data", "gse277064")
d128     <- file.path(base_dir, "data", "gse128623")
d167_v49 <- file.path(base_dir, "data", "gse16710_v49")
out_dir  <- file.path(base_dir, "outputs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

rows <- list()
add_row <- function(dataset, compartment_or_cohort, cell_type_or_tissue, domain,
                    n_libraries, n_unique_samples, excluded_sample, contrast,
                    feature_type, feature_id, estimate_or_count, ci_low, ci_high,
                    p_value, q_value, boundary_classification, note) {
  rows[[length(rows) + 1L]] <<- data.frame(
    dataset = dataset,
    compartment_or_cohort = compartment_or_cohort,
    cell_type_or_tissue = cell_type_or_tissue,
    domain = domain,
    n_libraries = as.integer(n_libraries),
    n_unique_samples = as.integer(n_unique_samples),
    excluded_sample = excluded_sample,
    contrast = contrast,
    feature_type = feature_type,
    feature_id = feature_id,
    estimate_or_count = as.numeric(estimate_or_count),
    ci_low = as.numeric(ci_low),
    ci_high = as.numeric(ci_high),
    p_value = as.numeric(p_value),
    q_value = as.numeric(q_value),
    boundary_classification = boundary_classification,
    note = note,
    stringsAsFactors = FALSE
  )
}

cat("[M3-C3] Verifying GSE277064 raw RiboTag matrices and RDS checkpoints...\n")
# 1. Verify raw physical library count from .txt.gz files (24 + 24 + 15 = 63)
raw_aldh <- read.delim(gzfile(file.path(d277, "GSE277064_Aldh1l1.txt.gz")), nrows = 2, check.names = FALSE)
raw_chx  <- read.delim(gzfile(file.path(d277, "GSE277064_Chx10.txt.gz")), nrows = 2, check.names = FALSE)
raw_cx3  <- read.delim(gzfile(file.path(d277, "GSE277064_Cx3cr1.txt.gz")), nrows = 2, check.names = FALSE)
n_phys_aldh <- ncol(raw_aldh) - 1L
n_phys_chx  <- ncol(raw_chx) - 1L
n_phys_cx3  <- ncol(raw_cx3) - 1L
n_phys_total <- n_phys_aldh + n_phys_chx + n_phys_cx3
stopifnot(n_phys_aldh == 24L, n_phys_chx == 24L, n_phys_cx3 == 15L, n_phys_total == 63L)

# 2. Natural course RDS edgeR verification
nat_files <- list(
  v2a = "v2a_natural_course.rds",
  astrocyte = "astrocyte_natural_course.rds",
  microglia = "microglia_natural_course.rds"
)
nat_degs <- list()
for (ct in names(nat_files)) {
  obj <- readRDS(file.path(d277, nat_files[[ct]]))
  d <- DGEList(counts = obj$counts)
  d <- calcNormFactors(d, method = "TMM")
  d <- estimateDisp(d, obj$design, robust = TRUE)
  ql <- glmQLFit(d, obj$design, robust = TRUE)
  qt <- topTags(glmQLFTest(ql, contrast = obj$contrasts[, "chronic_combined"]), n = Inf)$table
  n_sig <- sum(qt$FDR <= 0.05)
  n_up  <- sum(qt$FDR <= 0.05 & qt$logFC > 0)
  n_dn  <- sum(qt$FDR <= 0.05 & qt$logFC < 0)
  nat_degs[[ct]] <- n_sig
  add_row(
    "GSE277064", "natural_course", ct, "natural_course_C4_C7_RiboTag",
    ncol(obj$counts), ncol(obj$counts), "none", "chronic_combined",
    "DEG_summary", paste0(ct, "_edgeR_chronic_DEGs"), n_sig, NA_real_, NA_real_,
    min(qt$PValue), min(qt$FDR), "cell_type_divergent",
    sprintf("df.residual=%d; tested=%d; Up=%d, Down=%d", ncol(obj$counts) - ncol(obj$design), nrow(qt), n_up, n_dn)
  )
}

# 3. Rotarod boundary RDS edgeR verification + shared D14 control check
rot_files <- list(
  v2a = "v2a_rotarod_boundary.rds",
  astrocyte = "astrocyte_rotarod_boundary.rds"
)
shared_d14_ids <- character(0)
rot_trained_libs <- 0L
for (ct in names(rot_files)) {
  obj <- readRDS(file.path(d277, rot_files[[ct]]))
  sm <- obj$sample_metadata
  d14_ids <- sm$sample_id[sm$group == "D14_untrained"]
  shared_d14_ids <- c(shared_d14_ids, d14_ids)
  rot_trained_libs <- rot_trained_libs + sum(sm$group != "D14_untrained")

  d <- DGEList(counts = obj$counts)
  d <- calcNormFactors(d, method = "TMM")
  d <- estimateDisp(d, obj$design, robust = TRUE)
  ql <- glmQLFit(d, obj$design, robust = TRUE)
  for (cn in colnames(obj$contrasts)) {
    qt <- topTags(glmQLFTest(ql, contrast = obj$contrasts[, cn]), n = Inf)$table
    n_sig <- sum(qt$FDR <= 0.05)
    n_up  <- sum(qt$FDR <= 0.05 & qt$logFC > 0)
    n_dn  <- sum(qt$FDR <= 0.05 & qt$logFC < 0)
    add_row(
      "GSE277064", "rotarod_boundary", ct, "rotarod_D14_recovery_boundary",
      ncol(obj$counts), sum(sm$group != "D14_untrained"),
      paste0("reuses_", paste(d14_ids, collapse = ",")), cn,
      "DEG_summary", paste0(ct, "_edgeR_", cn), n_sig, NA_real_, NA_real_,
      min(qt$PValue), min(qt$FDR), "shared_D14_control_rotarod",
      sprintf("18 trained libs across V2a+Astrocyte only (no microglia branch); reuses 3 natural D14 controls (%s); Up=%d, Down=%d",
              paste(d14_ids, collapse = ","), n_up, n_dn)
    )
  }
}
shared_d14_ids <- sort(unique(shared_d14_ids))
stopifnot(length(shared_d14_ids) == 6L, rot_trained_libs == 18L)

# 4. Figure_3_spinal.tsv divergent PROGENy trajectories
fig3 <- read.delim(file.path(d277, "Figure_3_spinal.tsv"), stringsAsFactors = FALSE)
for (i in seq_len(nrow(fig3))) {
  r <- fig3[i, ]
  cls <- if (r$program_id %in% c("MAPK", "NFkB", "TNFa", "JAK-STAT", "Estrogen", "TGFb", "Androgen", "Hypoxia", "EGFR")) {
    "cell_type_divergent"
  } else {
    "cell_type_divergent"
  }
  add_row(
    "GSE277064", "natural_course", r$cell_type, "natural_course_C4_C7_RiboTag",
    15L, 15L, "none", "chronic_combined",
    "PROGENy", r$program_id, r$effect_chronic_combined,
    r$ci_low_chronic_combined, r$ci_high_chronic_combined,
    NA_real_, r$q_global_chronic_all_locked_precompute_chronic_combined,
    cls,
    sprintf("D14=%.4f; D28=%.4f; glial preps excluded dorsal column", r$effect_D14_vs_control, r$effect_D28_vs_control)
  )
}

# 5. Astrocyte RiboTag synaptic/K+ RNA capture caveat from S15
s15_top20 <- read.delim(file.path(d277, "S15_20_exploratory_top20_Reactome_p.tsv"), stringsAsFactors = FALSE)
astro_top20 <- s15_top20[s15_top20$cell_type == "astrocyte", ]
synaptic_pattern <- "Neurotransmitter|Potassium|Synap|Neuronal System|Neurexin|Long-term potentiation"
is_syn <- grepl(synaptic_pattern, astro_top20$term_name, ignore.case = TRUE)
n_syn_top20 <- sum(is_syn)
for (i in which(is_syn)) {
  r <- astro_top20[i, ]
  add_row(
    "GSE277064", "natural_course", "astrocyte", "S15_top20_Reactome_caveat",
    15L, 15L, "none", "chronic_combined",
    "Reactome_caveat", r$program_id, r$effect_chronic_combined,
    r$ci_low_chronic_combined, r$ci_high_chronic_combined,
    r$p_value_chronic_combined, r$q_global_chronic_all_locked_precompute_chronic_combined,
    "ribotag_synaptic_capture_caveat",
    sprintf("%s (synaptic/K+ term %d/20 in astrocyte RiboTag pull-down: perisynaptic local translation or ambient neuronal RNA)",
            r$term_name, n_syn_top20)
  )
}

cat("[M3-C3] Verifying GSE128623 GSM3681230 QC outlier, edgeR DEGs (all30 vs complete29), and PROGENy masking...\n")
ledger128 <- read.delim(gzfile(file.path(d128, "sample_identity_design_ledger.tsv.gz")), stringsAsFactors = FALSE)
feat128   <- read.delim(gzfile(file.path(d128, "feature_annotation_from_existing_counts.tsv.gz")), stringsAsFactors = FALSE)
comp128   <- read.delim(file.path(d128, "complete_program_comparisons.tsv"), stringsAsFactors = FALSE)
progeny_net <- read.delim(file.path(d167_v49, "S7_04_progeny_rat_network_used.tsv"), stringsAsFactors = FALSE)

# Load raw_all30 for GSM3681230 QC metrics
raw30_df <- read.delim(gzfile(file.path(d128, "raw_all30_selected.tsv.gz")), check.names = FALSE, stringsAsFactors = FALSE)
raw30_mat <- as.matrix(raw30_df[, -1])
rownames(raw30_mat) <- raw30_df[[1]]
storage.mode(raw30_mat) <- "numeric"
lib_sizes <- colSums(raw30_mat)
gsm30_lib <- unname(lib_sizes["GSM3681230"])

d4_samples <- ledger128$sample_id[ledger128$group == "D4"]
d4_other <- setdiff(d4_samples, "GSM3681230")
cpm_log2 <- log2(cpm(DGEList(counts = raw30_mat[, d4_samples])) + 1)
cmat_d4 <- cor(cpm_log2, method = "pearson")
gsm30_corrs <- cmat_d4["GSM3681230", d4_other]
other_d4_corrs <- cmat_d4[d4_other, d4_other]
other_d4_vals <- other_d4_corrs[upper.tri(other_d4_corrs)]

add_row(
  "GSE128623", "raw_primary_all30", "bulk_spinal_cord", "QC_outlier_D4",
  30L, 30L, "GSM3681230", "D4_replicate_QC",
  "QC_outlier", "GSM3681230_SRR8757507", gsm30_lib,
  min(gsm30_corrs), max(gsm30_corrs), NA_real_, NA_real_,
  "sensitive_to_D4_outlier",
  sprintf("Lowest depth (%d vs other D4 %.2fM-%.2fM); D4 log2CPM Pearson r=%.4f-%.4f (vs %.4f-%.4f among other 4 D4 libs)",
          as.integer(gsm30_lib), min(lib_sizes[d4_other]) / 1e6, max(lib_sizes[d4_other]) / 1e6,
          min(gsm30_corrs), max(gsm30_corrs), min(other_d4_vals), max(other_d4_vals))
)

run_g128_cohort <- function(tsv_gz_name, proc_label, cohort_label, min_grp_n) {
  df <- read.delim(gzfile(file.path(d128, tsv_gz_name)), check.names = FALSE, stringsAsFactors = FALSE)
  mat <- as.matrix(df[, -1])
  rownames(mat) <- df[[1]]
  storage.mode(mat) <- "numeric"
  m <- ledger128[match(colnames(mat), ledger128$sample_id), ]
  grp <- factor(m$group, levels = c("control", "D4", "D7", "D14", "D28", "D42"))
  design <- model.matrix(~ 0 + grp)
  colnames(design) <- levels(grp)

  d0 <- DGEList(counts = mat, group = grp)
  keep <- filterByExpr(d0, design = design) & (rowSums(cpm(d0, log = FALSE) >= 1) >= min_grp_n)
  d <- calcNormFactors(d0[keep, , keep.lib.sizes = FALSE], method = "TMM")
  d <- estimateDisp(d, design, robust = TRUE)
  ql <- glmQLFit(d, design, robust = TRUE)
  contr <- makeContrasts(
    chronic_combined = (D28 + D42) / 2 - control,
    D4_vs_control    = D4 - control,
    levels = design
  )
  qt_chr <- topTags(glmQLFTest(ql, contrast = contr[, "chronic_combined"]), n = Inf)$table
  qt_chr$gene_id <- rownames(qt_chr)
  qt_d4  <- topTags(glmQLFTest(ql, contrast = contr[, "D4_vs_control"]), n = Inf)$table
  qt_d4$gene_id <- rownames(qt_d4)

  # Standalone PROGENy weighted voom-standardized limma check
  v <- voom(d, design, plot = FALSE)
  sym_map <- feat128$gene[match(rownames(v$E), feat128$GeneID)]
  valid_sym <- !is.na(sym_map) & nzchar(sym_map)
  sym_E <- rowsum(v$E[valid_sym, , drop = FALSE], sym_map[valid_sym], reorder = FALSE)
  counts_sym <- as.numeric(table(sym_map[valid_sym])[rownames(sym_E)])
  sym_E <- sweep(sym_E, 1, counts_sym, "/")
  # Row-z-score across samples
  rmu <- rowMeans(sym_E)
  rsd <- apply(sym_E, 1, sd)
  keep_z <- is.finite(rsd) & rsd > 0
  z_sym <- sweep(sweep(sym_E[keep_z, , drop = FALSE], 1, rmu[keep_z], "-"), 1, rsd[keep_z], "/")
  rownames(z_sym) <- tolower(rownames(z_sym))

  pathways <- sort(unique(progeny_net$source))
  prog_mat <- matrix(NA_real_, nrow = length(pathways), ncol = ncol(z_sym),
                     dimnames = list(pathways, colnames(z_sym)))
  for (p in pathways) {
    sub <- progeny_net[progeny_net$source == p, ]
    sub$target_lc <- tolower(sub$target)
    common <- intersect(sub$target_lc, rownames(z_sym))
    sub <- sub[match(common, sub$target_lc), ]
    if (length(common) < 5) next
    w <- sub$mor / sqrt(sum(sub$mor^2))
    prog_mat[p, ] <- as.numeric(crossprod(w, z_sym[common, , drop = FALSE]))
  }
  p_fit <- eBayes(contrasts.fit(lmFit(prog_mat, design), contr), robust = TRUE)
  p_tt  <- topTable(p_fit, coef = "chronic_combined", number = Inf, confint = TRUE, sort.by = "none")
  p_tt$program_id <- rownames(p_tt)

  list(n_libs = ncol(mat), tested = nrow(qt_chr), qt_chr = qt_chr, qt_d4 = qt_d4, prog_tt = p_tt)
}

res_raw30 <- run_g128_cohort("raw_all30_selected.tsv.gz", "raw", "primary_all30", 5L)
res_raw29 <- run_g128_cohort("raw_complete29_selected.tsv.gz", "raw", "complete29_sensitivity", 4L)
res_adp30 <- run_g128_cohort("adapter_all30_selected.tsv.gz", "adapter", "primary_all30", 5L)
res_adp29 <- run_g128_cohort("adapter_complete29_selected.tsv.gz", "adapter", "complete29_sensitivity", 4L)

# Compute Spearman logFC concordance (raw_all30 vs raw_complete29)
mg_chr <- merge(res_raw30$qt_chr[, c("gene_id", "logFC")], res_raw29$qt_chr[, c("gene_id", "logFC")], by = "gene_id")
spearman_chr <- unname(cor(mg_chr$logFC.x, mg_chr$logFC.y, method = "spearman"))
mg_d4 <- merge(res_raw30$qt_d4[, c("gene_id", "logFC")], res_raw29$qt_d4[, c("gene_id", "logFC")], by = "gene_id")
spearman_d4 <- unname(cor(mg_d4$logFC.x, mg_d4$logFC.y, method = "spearman"))

for (lbl in list(
  list("raw_primary_all30", res_raw30, "none", spearman_chr),
  list("raw_complete29_sensitivity", res_raw29, "GSM3681230", spearman_chr),
  list("adapter_primary_all30", res_adp30, "none", NA_real_),
  list("adapter_complete29_sensitivity", res_adp29, "GSM3681230", NA_real_)
)) {
  coh <- lbl[[1]]; r_obj <- lbl[[2]]; excl <- lbl[[3]]; rho <- lbl[[4]]
  qt <- r_obj$qt_chr
  n_sig <- sum(qt$FDR <= 0.05)
  n_up  <- sum(qt$FDR <= 0.05 & qt$logFC > 0)
  n_dn  <- sum(qt$FDR <= 0.05 & qt$logFC < 0)
  add_row(
    "GSE128623", coh, "bulk_spinal_cord", "bulk_SCI_timecourse",
    r_obj$n_libs, r_obj$n_libs, excl, "chronic_combined",
    "DEG_summary", paste0(coh, "_edgeR_chronic_DEGs"), n_sig, NA_real_, NA_real_,
    min(qt$PValue), min(qt$FDR), "sensitive_to_D4_outlier",
    sprintf("cold edgeR QL robust: tested=%d, FDR<=0.05=%d (Up=%d, Down=%d)%s",
            r_obj$tested, n_sig, n_up, n_dn,
            if (!is.na(rho)) sprintf("; raw all30 vs complete29 chronic logFC Spearman=%.6f (D4=%.6f)", rho, spearman_d4) else "")
  )
}

# Add v49 4-collection joint-moderated PROGENy values + standalone limma cross-check note
comp_map <- list(
  list("G128_raw_primary_all30_chronic", "raw_primary_all30", 30L, "none", res_raw30$prog_tt),
  list("G128_raw_complete29_sensitivity_chronic", "raw_complete29_sensitivity", 29L, "GSM3681230", res_raw29$prog_tt),
  list("G128_adapter_primary_all30_chronic", "adapter_primary_all30", 30L, "none", res_adp30$prog_tt),
  list("G128_adapter_complete29_sensitivity_chronic", "adapter_complete29_sensitivity", 29L, "GSM3681230", res_adp29$prog_tt)
)
key_progs <- c("MAPK", "Estrogen", "NFkB", "TNFa", "JAK-STAT")
for (cm in comp_map) {
  cid <- cm[[1]]; coh <- cm[[2]]; nlib <- cm[[3]]; excl <- cm[[4]]; ptt <- cm[[5]]
  sub_c <- comp128[comp128$comparator_id == cid & comp128$program_id %in% key_progs, ]
  for (i in seq_len(nrow(sub_c))) {
    r <- sub_c[i, ]
    sr <- ptt[ptt$program_id == r$program_id, ]
    b_cls <- if (r$program_id %in% c("NFkB", "TNFa", "JAK-STAT")) "composition_masked_in_bulk" else "sensitive_to_D4_outlier"
    add_row(
      "GSE128623", coh, "bulk_spinal_cord", "bulk_SCI_timecourse",
      nlib, nlib, excl, "chronic_combined",
      "PROGENy", r$program_id, r$effect, r$ci_low, r$ci_high,
      NA_real_, r$source_q, b_cls,
      sprintf("v49 4-collection joint limma q=%.6f (no standalone p_value in complete_program_comparisons.tsv); standalone 14-pathway limma est=%.4f p=%.4g q=%.4f",
              r$source_q, sr$logFC[1], sr$P.Value[1], sr$adj.P.Val[1])
    )
  }
}

out_df <- do.call(rbind, rows)
out_tsv <- file.path(out_dir, "gse277064_vs_gse128623_boundary.tsv")
write.table(out_df, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

# Build JSON summary for 06_build_phase1c_gate_metrics.py
get_comp_q <- function(cid, pid) {
  val <- comp128$source_q[comp128$comparator_id == cid & comp128$program_id == pid]
  round(val[1], 6)
}
get_fig3_eff <- function(ct, pid) {
  val <- fig3$effect_chronic_combined[fig3$cell_type == ct & fig3$program_id == pid]
  round(val[1], 6)
}

summary_obj <- list(
  gse277064 = list(
    n_physical_libraries = n_phys_total,
    n_natural_course = 45L,
    n_rotarod_trained = rot_trained_libs,
    rotarod_shared_d14_controls = shared_d14_ids,
    rotarod_microglia_absent = TRUE,
    astrocyte_top20_synaptic_k_pathway_count = n_syn_top20,
    natural_course_chronic_edgeR_degs = list(
      v2a = nat_degs$v2a,
      astrocyte = nat_degs$astrocyte,
      microglia = nat_degs$microglia
    ),
    chronic_progeny_divergent = list(
      v2a_MAPK = get_fig3_eff("v2a", "MAPK"),
      astrocyte_MAPK = get_fig3_eff("astrocyte", "MAPK"),
      microglia_NFkB = get_fig3_eff("microglia", "NFkB"),
      microglia_TNFa = get_fig3_eff("microglia", "TNFa"),
      microglia_JAK_STAT = get_fig3_eff("microglia", "JAK-STAT")
    )
  ),
  gse128623 = list(
    n_primary_all30 = 30L,
    n_complete29 = 29L,
    excluded_outlier_sample = "GSM3681230",
    excluded_outlier_run = "SRR8757507",
    excluded_outlier_group = "D4",
    excluded_outlier_lib_size = as.integer(gsm30_lib),
    excluded_outlier_d4_corr_range = c(round(min(gsm30_corrs), 4), round(max(gsm30_corrs), 4)),
    raw_chronic_edgeR_degs = list(
      all30 = sum(res_raw30$qt_chr$FDR <= 0.05),
      complete29 = sum(res_raw29$qt_chr$FDR <= 0.05)
    ),
    adapter_chronic_edgeR_degs = list(
      all30 = sum(res_adp30$qt_chr$FDR <= 0.05),
      complete29 = sum(res_adp29$qt_chr$FDR <= 0.05)
    ),
    chronic_spearman_logFC_all30_vs_complete29 = round(spearman_chr, 6),
    bulk_progeny_masking = list(
      MAPK_all30_q = get_comp_q("G128_raw_primary_all30_chronic", "MAPK"),
      MAPK_complete29_q = get_comp_q("G128_raw_complete29_sensitivity_chronic", "MAPK"),
      Estrogen_all30_q = get_comp_q("G128_raw_primary_all30_chronic", "Estrogen"),
      Estrogen_complete29_q = get_comp_q("G128_raw_complete29_sensitivity_chronic", "Estrogen"),
      NFkB_all30_q = get_comp_q("G128_raw_primary_all30_chronic", "NFkB"),
      TNFa_all30_q = get_comp_q("G128_raw_primary_all30_chronic", "TNFa")
    )
  )
)
write_json(summary_obj, file.path(d128, "g277_g128_summary.json"), auto_unbox = TRUE, pretty = TRUE)

cat(sprintf("Wrote %s (%d rows). GSE277064 DEGs=%d/%d/%d; GSE128623 raw=%d vs %d, adapter=%d vs %d, rho=%.6f\n",
            out_tsv, nrow(out_df),
            nat_degs$v2a, nat_degs$astrocyte, nat_degs$microglia,
            summary_obj$gse128623$raw_chronic_edgeR_degs$all30,
            summary_obj$gse128623$raw_chronic_edgeR_degs$complete29,
            summary_obj$gse128623$adapter_chronic_edgeR_degs$all30,
            summary_obj$gse128623$adapter_chronic_edgeR_degs$complete29,
            spearman_chr))
