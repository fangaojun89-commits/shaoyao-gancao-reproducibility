.libPaths(c("C:/R/Library", .libPaths()))

suppressPackageStartupMessages({
  library(limma)
  library(jsonlite)
})

base_dir   <- file.path(Sys.getenv("SHAOYAO_DATA_ROOT", unset = "."), "phase1c")
data_geo   <- file.path(base_dir, "data", "gse16710")
data_v49   <- file.path(base_dir, "data", "gse16710_v49")
out_dir    <- file.path(base_dir, "outputs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Parse GSE16710_series_matrix.txt.gz
parse_series_matrix <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  beg <- which(startsWith(lines, "!series_matrix_table_begin"))[1]
  end <- which(startsWith(lines, "!series_matrix_table_end"))[1]
  stopifnot(!is.na(beg), !is.na(end), end > beg + 1)
  tbl_lines <- lines[(beg + 1):(end - 1)]
  df <- read.delim(textConnection(tbl_lines), check.names = FALSE, stringsAsFactors = FALSE)
  probe_ids <- as.character(df[[1]])
  mat <- as.matrix(df[, -1, drop = FALSE])
  rownames(mat) <- probe_ids
  storage.mode(mat) <- "numeric"
  mat
}

# 2. Parse GPL1355.annot.gz
parse_gpl1355 <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  beg <- which(startsWith(lines, "!platform_table_begin"))[1]
  end <- which(startsWith(lines, "!platform_table_end"))[1]
  stopifnot(!is.na(beg), !is.na(end), end > beg + 1)
  tbl_lines <- lines[(beg + 1):(end - 1)]
  gpl <- read.delim(textConnection(tbl_lines), check.names = FALSE, stringsAsFactors = FALSE, quote = "")
  sym_raw <- as.character(gpl[["Gene symbol"]])
  sym_first <- vapply(strsplit(sym_raw, "///", fixed = TRUE), function(parts) {
    parts <- trimws(parts)
    parts <- parts[nzchar(parts) & parts != "---"]
    if (length(parts) >= 1) parts[1] else ""
  }, character(1))
  data.frame(
    probe_id = trimws(as.character(gpl[["ID"]])),
    gene_symbol = sym_first,
    stringsAsFactors = FALSE
  )
}

cat("[GSE16710] Loading series_matrix, GPL1355, and v49 metadata...\n")
expr_all <- parse_series_matrix(file.path(data_geo, "GSE16710_series_matrix.txt.gz"))
gpl_map  <- parse_gpl1355(file.path(data_geo, "GPL1355.annot.gz"))
ledger   <- read.delim(file.path(data_v49, "sample_ledger_verified.tsv"), stringsAsFactors = FALSE)
qc_dec   <- read.delim(file.path(data_v49, "qc_inclusion_decision.tsv"), stringsAsFactors = FALSE)

# Align sample metadata to expression matrix columns
meta <- merge(
  data.frame(sample_id = colnames(expr_all), order_idx = seq_len(ncol(expr_all)), stringsAsFactors = FALSE),
  ledger[, c("sample_id", "experimental_arm", "time_day")],
  by = "sample_id", all.x = TRUE
)
meta <- merge(meta, qc_dec[, c("sample_id", "primary_analysis_decision")], by = "sample_id", all.x = TRUE)
meta <- meta[order(meta$order_idx), ]
stopifnot(nrow(meta) == 27, all(meta$sample_id == colnames(expr_all)))

# Representative probe mapping by highest mean expression across samples
probe_means <- rowMeans(expr_all, na.rm = TRUE)
probe_df <- data.frame(
  probe_id = rownames(expr_all),
  mean_expr = probe_means,
  stringsAsFactors = FALSE
)
probe_df <- merge(probe_df, gpl_map, by = "probe_id", all.x = TRUE)
probe_valid <- probe_df[!is.na(probe_df$gene_symbol) & nzchar(probe_df$gene_symbol), ]
probe_valid <- probe_valid[order(probe_valid$gene_symbol, -probe_valid$mean_expr, probe_valid$probe_id), ]
rep_probes  <- probe_valid[!duplicated(probe_valid$gene_symbol), ]
expr_rep    <- expr_all[rep_probes$probe_id, , drop = FALSE]
rownames(expr_rep) <- rep_probes$gene_symbol

# Load v49 PROGENy rat network (5,212 edges)
progeny_net <- read.delim(file.path(data_v49, "S7_04_progeny_rat_network_used.tsv"), stringsAsFactors = FALSE)
stopifnot(nrow(progeny_net) == 5212)

compute_progeny_ulm <- function(gene_expr_mat, net_df) {
  # Row-z-score each gene across samples in the cohort
  rmu <- rowMeans(gene_expr_mat, na.rm = TRUE)
  rsd <- apply(gene_expr_mat, 1, sd, na.rm = TRUE)
  keep <- is.finite(rsd) & rsd > 0
  z_mat <- sweep(gene_expr_mat[keep, , drop = FALSE], 1, rmu[keep], "-")
  z_mat <- sweep(z_mat, 1, rsd[keep], "/")

  pathways <- sort(unique(net_df$source))
  score_mat <- matrix(NA_real_, nrow = length(pathways), ncol = ncol(z_mat),
                      dimnames = list(pathways, colnames(z_mat)))

  for (p in pathways) {
    sub <- net_df[net_df$source == p, ]
    common <- intersect(sub$target, rownames(z_mat))
    sub <- sub[match(common, sub$target), ]
    if (length(common) < 5) next
    mor_full <- numeric(nrow(z_mat))
    names(mor_full) <- rownames(z_mat)
    mor_full[common] <- sub$mor
    for (j in seq_len(ncol(z_mat))) {
      fit <- lm(z_mat[, j] ~ mor_full)
      cf <- summary(fit)$coefficients
      if (nrow(cf) >= 2 && is.finite(cf[2, "t value"])) {
        score_mat[p, j] <- cf[2, "t value"]
      }
    }
  }
  score_mat
}

fit_limma_5contrasts <- function(mat, meta_sub) {
  injury <- factor(meta_sub$experimental_arm, levels = c("Sham", "Spi"))
  time_f <- factor(as.character(meta_sub$time_day), levels = c("21", "60"))
  design <- model.matrix(~ injury * time_f)
  colnames(design) <- c("Intercept", "injurySpi", "time_f60", "interaction")

  contr <- makeContrasts(
    spasticity_progression_interaction = interaction,
    injury_at_day21                    = injurySpi,
    injury_at_day60                    = injurySpi + interaction,
    progression_within_spi             = time_f60 + interaction,
    time_within_sham                   = time_f60,
    levels = design
  )

  fit <- lmFit(mat, design)
  fit <- contrasts.fit(fit, contr)
  fit <- eBayes(fit, robust = TRUE)
  list(fit = fit, contrasts = colnames(contr))
}

extract_limma_rows <- function(fit_obj, source_pipeline, cohort_name, level_name, contrast_names) {
  out <- list()
  for (cname in contrast_names) {
    tt <- topTable(fit_obj, coef = cname, number = Inf, confint = TRUE, sort.by = "none")
    tt$feature_id <- rownames(tt)
    n_tot <- nrow(tt)
    n_sig <- sum(tt$adj.P.Val <= 0.05, na.rm = TRUE)
    n_up  <- sum(tt$adj.P.Val <= 0.05 & tt$logFC > 0, na.rm = TRUE)
    n_dn  <- sum(tt$adj.P.Val <= 0.05 & tt$logFC < 0, na.rm = TRUE)

    if (level_name %in% c("probe_summary", "gene_summary")) {
      out[[cname]] <- data.frame(
        source_pipeline = source_pipeline,
        cohort = cohort_name,
        level = level_name,
        feature_id = paste0(level_name, "_", cname),
        feature_name = sprintf("Up=%d;Down=%d;min_q=%.6g", n_up, n_dn, min(tt$adj.P.Val, na.rm = TRUE)),
        contrast = cname,
        estimate = median(tt$logFC, na.rm = TRUE),
        ci_low = NA_real_,
        ci_high = NA_real_,
        moderated_t = tt$t[which.min(tt$P.Value)],
        p_value = min(tt$P.Value, na.rm = TRUE),
        q_value_BH = min(tt$adj.P.Val, na.rm = TRUE),
        n_tested = n_tot,
        n_sig_q05 = n_sig,
        sig_flag = n_sig > 0,
        concordance_note = sprintf("limma robust eBayes on series_matrix (%s): %d/%d BH q<=0.05", cohort_name, n_sig, n_tot),
        stringsAsFactors = FALSE
      )
    } else {
      out[[cname]] <- data.frame(
        source_pipeline = source_pipeline,
        cohort = cohort_name,
        level = level_name,
        feature_id = tt$feature_id,
        feature_name = tt$feature_id,
        contrast = cname,
        estimate = tt$logFC,
        ci_low = tt$CI.L,
        ci_high = tt$CI.R,
        moderated_t = tt$t,
        p_value = tt$P.Value,
        q_value_BH = tt$adj.P.Val,
        n_tested = n_tot,
        n_sig_q05 = n_sig,
        sig_flag = tt$adj.P.Val <= 0.05,
        concordance_note = sprintf("recomputed PROGENy ULM (5212-edge S7 rat network) + limma robust (%s)", cohort_name),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out)
}

rows_list <- list()
cohorts <- list(
  primary26 = meta$primary_analysis_decision == "retain",
  all27     = rep(TRUE, nrow(meta))
)

recomp_rep_fits <- list()
for (cname_cohort in names(cohorts)) {
  idx <- cohorts[[cname_cohort]]
  meta_sub <- meta[idx, ]
  mat_probe <- expr_all[, meta_sub$sample_id, drop = FALSE]
  mat_rep   <- expr_rep[, meta_sub$sample_id, drop = FALSE]
  mat_prog  <- compute_progeny_ulm(mat_rep, progeny_net)

  res_probe <- fit_limma_5contrasts(mat_probe, meta_sub)
  res_rep   <- fit_limma_5contrasts(mat_rep, meta_sub)
  res_prog  <- fit_limma_5contrasts(mat_prog, meta_sub)

  recomp_rep_fits[[cname_cohort]] <- res_rep

  rows_list[[paste0(cname_cohort, "_probe")]] <- extract_limma_rows(
    res_probe$fit, "series_matrix_recomputed", cname_cohort, "probe_summary", res_probe$contrasts
  )
  rows_list[[paste0(cname_cohort, "_rep")]] <- extract_limma_rows(
    res_rep$fit, "series_matrix_recomputed", cname_cohort, "gene_summary", res_rep$contrasts
  )
  rows_list[[paste0(cname_cohort, "_prog")]] <- extract_limma_rows(
    res_prog$fit, "series_matrix_recomputed", cname_cohort, "PROGENy_ULM", res_prog$contrasts
  )
}

# Cross-check against v49 raw-CEL RMA saved outputs
s5_rep <- read.delim(file.path(data_v49, "S5_02_limma_gene_statistics_repres.tsv"), stringsAsFactors = FALSE)
s7_prog <- read.delim(file.path(data_v49, "S7_05_progeny_ulm_activity_all_con.tsv"), stringsAsFactors = FALSE)
s7_doro <- read.delim(file.path(data_v49, "S7_10_dorothea_ulm_activity_all_co.tsv"), stringsAsFactors = FALSE)
react_cam <- read.delim(file.path(data_v49, "reactome_camera_primary_all_contrasts.tsv"), stringsAsFactors = FALSE)
prog_27 <- read.delim(file.path(data_v49, "progeny_all27_sensitivity.tsv"), stringsAsFactors = FALSE)
doro_27 <- read.delim(file.path(data_v49, "dorothea_all27_sensitivity.tsv"), stringsAsFactors = FALSE)

# Compute series_matrix rep-gene vs v49 S5_02 logFC correlation for primary26
concordance_corrs <- list()
for (cn in c("injury_at_day60", "injury_at_day21", "spasticity_progression_interaction")) {
  tt_sm <- topTable(recomp_rep_fits$primary26$fit, coef = cn, number = Inf, sort.by = "none")
  tt_sm$gene_symbol <- rownames(tt_sm)
  sub_v49 <- s5_rep[s5_rep$contrast == cn, c("gene_symbol", "estimate", "q_value_BH")]
  mg <- merge(tt_sm[, c("gene_symbol", "logFC", "adj.P.Val")], sub_v49, by = "gene_symbol")
  concordance_corrs[[cn]] <- list(
    n_common_genes = nrow(mg),
    pearson_r = unname(cor(mg$logFC, mg$estimate, method = "pearson")),
    spearman_rho = unname(cor(mg$logFC, mg$estimate, method = "spearman"))
  )
}

# Add v49 S5 rep gene summaries
v49_gene_rows <- list()
for (cn in unique(s5_rep$contrast)) {
  sub <- s5_rep[s5_rep$contrast == cn, ]
  n_tot <- nrow(sub)
  n_sig <- sum(sub$q_value_BH <= 0.05, na.rm = TRUE)
  n_up  <- sum(sub$q_value_BH <= 0.05 & sub$estimate > 0, na.rm = TRUE)
  n_dn  <- sum(sub$q_value_BH <= 0.05 & sub$estimate < 0, na.rm = TRUE)
  cc <- concordance_corrs[[cn]]
  note_extra <- if (!is.null(cc)) sprintf("; series_matrix vs v49 r=%.4f (n=%d)", cc$pearson_r, cc$n_common_genes) else ""
  v49_gene_rows[[cn]] <- data.frame(
    source_pipeline = "v49_raw_cel_rma",
    cohort = "primary26",
    level = "gene_summary",
    feature_id = paste0("v49_rep_gene_", cn),
    feature_name = sprintf("Up=%d;Down=%d;min_q=%.6g", n_up, n_dn, min(sub$q_value_BH, na.rm = TRUE)),
    contrast = cn,
    estimate = median(sub$estimate, na.rm = TRUE),
    ci_low = NA_real_,
    ci_high = NA_real_,
    moderated_t = sub$moderated_t[which.min(sub$p_value)],
    p_value = min(sub$p_value, na.rm = TRUE),
    q_value_BH = min(sub$q_value_BH, na.rm = TRUE),
    n_tested = n_tot,
    n_sig_q05 = n_sig,
    sig_flag = n_sig > 0,
    concordance_note = paste0("v49 31099-probe CEL RMA -> 15375 rep genes", note_extra),
    stringsAsFactors = FALSE
  )
}
rows_list[["v49_gene"]] <- do.call(rbind, v49_gene_rows)

# Add v49 Reactome CAMERA summaries
v49_react_rows <- list()
for (cn in unique(react_cam$contrast)) {
  sub <- react_cam[react_cam$contrast == cn, ]
  n_tot <- nrow(sub)
  n_sig <- sum(sub$q_value_BH <= 0.05, na.rm = TRUE)
  n_up  <- sum(sub$q_value_BH <= 0.05 & sub$direction == "Up", na.rm = TRUE)
  n_dn  <- sum(sub$q_value_BH <= 0.05 & sub$direction == "Down", na.rm = TRUE)
  v49_react_rows[[cn]] <- data.frame(
    source_pipeline = "v49_raw_cel_rma",
    cohort = "primary26",
    level = "Reactome_CAMERA",
    feature_id = paste0("v49_Reactome_CAMERA_", cn),
    feature_name = sprintf("Up=%d;Down=%d;min_q=%.6g", n_up, n_dn, min(sub$q_value_BH, na.rm = TRUE)),
    contrast = cn,
    estimate = NA_real_,
    ci_low = NA_real_,
    ci_high = NA_real_,
    moderated_t = NA_real_,
    p_value = min(sub$p_value, na.rm = TRUE),
    q_value_BH = min(sub$q_value_BH, na.rm = TRUE),
    n_tested = n_tot,
    n_sig_q05 = n_sig,
    sig_flag = n_sig > 0,
    concordance_note = sprintf("v49 Reactome v97 CAMERA (%d/%d q<=0.05)", n_sig, n_tot),
    stringsAsFactors = FALSE
  )
}
rows_list[["v49_react"]] <- do.call(rbind, v49_react_rows)

# Add v49 PROGENy ULM (primary26 & all27)
add_v49_ulm_rows <- function(df, cohort_name, level_name) {
  out <- list()
  for (cn in unique(df$contrast)) {
    sub <- df[df$contrast == cn, ]
    n_tot <- nrow(sub)
    n_sig <- sum(sub$q_value_BH <= 0.05, na.rm = TRUE)
    # Keep all 14 PROGENy rows; for DoRothEA keep sig or top 5 + summary
    if (level_name == "DoRothEA_ULM") {
      keep_sub <- sub[sub$q_value_BH <= 0.05 | sub$feature_id %in% c("Zfp263", "Prdm14", "Rest", "E2f4", "Sox9"), ]
      if (nrow(keep_sub) == 0) {
        keep_sub <- sub[order(sub$p_value), ][1:min(3, nrow(sub)), ]
      }
      sub_use <- keep_sub
    } else {
      sub_use <- sub
    }
    out[[cn]] <- data.frame(
      source_pipeline = "v49_raw_cel_rma",
      cohort = cohort_name,
      level = level_name,
      feature_id = sub_use$feature_id,
      feature_name = sub_use$feature_id,
      contrast = sub_use$contrast,
      estimate = sub_use$estimate,
      ci_low = sub_use$ci_low,
      ci_high = sub_use$ci_high,
      moderated_t = sub_use$moderated_t,
      p_value = sub_use$p_value,
      q_value_BH = sub_use$q_value_BH,
      n_tested = n_tot,
      n_sig_q05 = n_sig,
      sig_flag = sub_use$q_value_BH <= 0.05,
      concordance_note = sprintf("v49 saved %s (%s): %d/%d q<=0.05", level_name, cohort_name, n_sig, n_tot),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out)
}

rows_list[["v49_prog26"]] <- add_v49_ulm_rows(s7_prog, "primary26", "PROGENy_ULM")
rows_list[["v49_prog27"]] <- add_v49_ulm_rows(prog_27, "all27", "PROGENy_ULM")
rows_list[["v49_doro26"]] <- add_v49_ulm_rows(s7_doro, "primary26", "DoRothEA_ULM")
rows_list[["v49_doro27"]] <- add_v49_ulm_rows(doro_27, "all27", "DoRothEA_ULM")

final_df <- do.call(rbind, rows_list)
rownames(final_df) <- NULL
out_tsv <- file.path(out_dir, "gse16710_dual_estimators.tsv")
write.table(final_df, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

# Build JSON summary for 06_build_phase1c_gate_metrics.py
sm_p26_probe <- final_df[final_df$source_pipeline == "series_matrix_recomputed" &
                         final_df$cohort == "primary26" & final_df$level == "probe_summary", ]
sm_p26_prog  <- final_df[final_df$source_pipeline == "series_matrix_recomputed" &
                         final_df$cohort == "primary26" & final_df$level == "PROGENy_ULM", ]
v49_p26_prog <- final_df[final_df$source_pipeline == "v49_raw_cel_rma" &
                         final_df$cohort == "primary26" & final_df$level == "PROGENy_ULM", ]

# PROGENy estimate correlation at injury_at_day60 between series_matrix and v49
m_prog60 <- merge(
  sm_p26_prog[sm_p26_prog$contrast == "injury_at_day60", c("feature_id", "estimate")],
  v49_p26_prog[v49_p26_prog$contrast == "injury_at_day60", c("feature_id", "estimate")],
  by = "feature_id"
)
prog60_r <- unname(cor(m_prog60$estimate.x, m_prog60$estimate.y, method = "pearson"))

e2f4_60 <- s7_doro[s7_doro$contrast == "injury_at_day60" & s7_doro$feature_id == "E2f4", ]
pi3k_60 <- s7_prog[s7_prog$contrast == "injury_at_day60" & s7_prog$feature_id == "PI3K", ]

summary_obj <- list(
  n_total_arrays = 27L,
  n_primary_arrays = 26L,
  excluded_qc_sample = "GSM418682",
  series_matrix_n_probes = nrow(expr_all),
  series_matrix_n_rep_genes = nrow(expr_rep),
  v49_n_rep_genes = length(unique(s5_rep$gene_symbol)),
  interaction_hits = list(
    gene_rep_v49 = sum(s5_rep$contrast == "spasticity_progression_interaction" & s5_rep$q_value_BH <= 0.05),
    gene_series_matrix_probe = sm_p26_probe$n_sig_q05[sm_p26_probe$contrast == "spasticity_progression_interaction"][1],
    reactome_camera = sum(react_cam$contrast == "spasticity_progression_interaction" & react_cam$q_value_BH <= 0.05),
    progeny_v49 = sum(s7_prog$contrast == "spasticity_progression_interaction" & s7_prog$q_value_BH <= 0.05),
    progeny_series_matrix = sm_p26_prog$n_sig_q05[sm_p26_prog$contrast == "spasticity_progression_interaction"][1],
    dorothea_v49 = sum(s7_doro$contrast == "spasticity_progression_interaction" & s7_doro$q_value_BH <= 0.05)
  ),
  injury_at_day60_hits = list(
    gene_rep_v49 = sum(s5_rep$contrast == "injury_at_day60" & s5_rep$q_value_BH <= 0.05),
    gene_series_matrix_recomputed = sm_p26_probe$n_sig_q05[sm_p26_probe$contrast == "injury_at_day60"][1],
    reactome_camera = sum(react_cam$contrast == "injury_at_day60" & react_cam$q_value_BH <= 0.05),
    progeny_v49 = sum(s7_prog$contrast == "injury_at_day60" & s7_prog$q_value_BH <= 0.05),
    progeny_series_matrix = sm_p26_prog$n_sig_q05[sm_p26_prog$contrast == "injury_at_day60"][1],
    dorothea_v49 = sum(s7_doro$contrast == "injury_at_day60" & s7_doro$q_value_BH <= 0.05)
  ),
  injury_at_day21_hits = list(
    gene_rep_v49 = sum(s5_rep$contrast == "injury_at_day21" & s5_rep$q_value_BH <= 0.05),
    gene_series_matrix_recomputed = sm_p26_probe$n_sig_q05[sm_p26_probe$contrast == "injury_at_day21"][1],
    reactome_camera = sum(react_cam$contrast == "injury_at_day21" & react_cam$q_value_BH <= 0.05),
    progeny_v49 = sum(s7_prog$contrast == "injury_at_day21" & s7_prog$q_value_BH <= 0.05),
    dorothea_v49 = sum(s7_doro$contrast == "injury_at_day21" & s7_doro$q_value_BH <= 0.05)
  ),
  series_matrix_vs_v49_concordance_r = round(concordance_corrs$injury_at_day60$pearson_r, 6),
  series_matrix_vs_v49_day60_progeny_r = round(prog60_r, 6),
  spi60_e2f4_ulm_est = round(e2f4_60$estimate[1], 6),
  spi60_e2f4_ulm_fdr = signif(e2f4_60$q_value_BH[1], 6),
  spi60_pi3k_ulm_est = round(pi3k_60$estimate[1], 6),
  spi60_pi3k_ulm_fdr = signif(pi3k_60$q_value_BH[1], 6)
)
write_json(summary_obj, file.path(data_geo, "gse16710_summary.json"), auto_unbox = TRUE, pretty = TRUE)

cat(sprintf("Wrote %s (%d rows). Day60 probe DEGs=%d, interaction=%d, series_matrix vs v49 gene r=%.4f, PROGENy r=%.4f\n",
            out_tsv, nrow(final_df),
            summary_obj$injury_at_day60_hits$gene_series_matrix_recomputed,
            summary_obj$interaction_hits$gene_series_matrix_probe,
            summary_obj$series_matrix_vs_v49_concordance_r,
            summary_obj$series_matrix_vs_v49_day60_progeny_r))
