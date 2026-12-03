#!/usr/bin/env Rscript
# Phase 1B Step 02: GSE31243 Paired Human CP Muscle & Strict Axis Separation
# Models 20 paired human subjects (40 GPL571 arrays: GR & ST) on log2(RMA)
# with duplicateCorrelation(block = subject_id), age+gender sensitivity, and
# GCRMA sensitivity, strictly separating ECM_Fibrosis, Atrophy_Ubiquitin,
# GR_Targets, and Mito_OXPHOS. Documents GPL571 absence of TRIM63 & FBXO32
# and records PMC3431909 qRT-PCR values with explicit provenance tags.

suppressPackageStartupMessages({
  library(limma)
  library(data.table)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = FALSE)
script_flag <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(script_flag) > 0) {
  dirname(normalizePath(sub("^--file=", "", script_flag[1])))
} else {
  file.path(Sys.getenv("SHAOYAO_DATA_ROOT", unset = "."), "phase1b/scripts")
}
phase1b_root <- dirname(script_dir)
data_dir <- file.path(phase1b_root, "data")
outputs_dir <- file.path(phase1b_root, "outputs")
dir.create(outputs_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load GSE31243 series matrix metadata
sm_path <- file.path(data_dir, "GSE31243_series_matrix.txt.gz")
rma_path <- file.path(data_dir, "GSE31243_RMA.txt.gz")
gcrma_path <- file.path(data_dir, "GSE31243_GCRMA.txt.gz")
gpl_path <- file.path(data_dir, "GPL571.annot.gz")

stopifnot(file.exists(sm_path), file.exists(rma_path), file.exists(gcrma_path), file.exists(gpl_path))

sm_lines <- readLines(gzfile(sm_path), warn = FALSE)
parse_tab_row <- function(prefix) {
  idx <- which(startsWith(sm_lines, prefix))
  if (length(idx) == 0) return(NULL)
  lapply(idx, function(i) {
    vals <- strsplit(sm_lines[i], "\t", fixed = TRUE)[[1]][-1]
    gsub('^"|"$', "", vals)
  })
}

gsms <- parse_tab_row("!Sample_geo_accession")[[1]]
titles <- parse_tab_row("!Sample_title")[[1]]
chars_list <- parse_tab_row("!Sample_characteristics_ch1")

extract_char <- function(key) {
  out <- rep(NA_character_, length(gsms))
  for (row_vals in chars_list) {
    hit <- startsWith(tolower(row_vals), paste0(tolower(key), ":"))
    if (any(hit)) {
      out[hit] <- trimws(sub("^[^:]+:", "", row_vals[hit]))
    }
  }
  out
}

subject_id <- extract_char("subject")
disease <- extract_char("disease")
muscle <- extract_char("muscle")
gender <- extract_char("gender")
age_str <- extract_char("age")
gmfcs_str <- extract_char("gmfcs")
pop_str <- extract_char("popliteal angle")

# Standardize muscle code GR (gracilis) / ST (semitendinosus)
muscle_code <- ifelse(grepl("gracilis", tolower(muscle)) | muscle == "GR", "GR",
                      ifelse(grepl("semitendinosus", tolower(muscle)) | muscle == "ST", "ST", muscle))
disease_code <- ifelse(grepl("typical|td|normal", tolower(disease)), "TD",
                       ifelse(grepl("cerebral|cp", tolower(disease)), "CP", disease))

expected_col <- paste0(ifelse(disease_code == "TD", "N", "C"), subject_id, muscle_code)

meta <- data.frame(
  gsm = gsms,
  title = titles,
  sample_col = expected_col,
  subject_id = factor(subject_id),
  disease = factor(disease_code, levels = c("TD", "CP")),
  muscle = factor(muscle_code, levels = c("GR", "ST")),
  gender = factor(gender),
  age = suppressWarnings(as.numeric(age_str)),
  gmfcs = suppressWarnings(as.numeric(gmfcs_str)),
  popliteal_angle = suppressWarnings(as.numeric(pop_str)),
  stringsAsFactors = FALSE
)
meta$grp <- factor(paste0(meta$disease, "_", meta$muscle),
                   levels = c("TD_GR", "TD_ST", "CP_GR", "CP_ST"))
meta$age_c <- meta$age - mean(meta$age, na.rm = TRUE)
meta$gender_f <- factor(meta$gender)

stopifnot(nrow(meta) == 40, length(unique(meta$subject_id)) == 20)

# 2. Load RMA and GCRMA matrices and verify exact alignment & scale
rma_dt <- fread(rma_path, data.table = FALSE, check.names = FALSE)
gcrma_dt <- fread(gcrma_path, data.table = FALSE, check.names = FALSE)

stopifnot(nrow(rma_dt) == 22277, ncol(rma_dt) == 41)
stopifnot(identical(colnames(rma_dt), colnames(gcrma_dt)))
stopifnot(identical(rma_dt[[1]], gcrma_dt[[1]]))
stopifnot(identical(colnames(rma_dt)[-1], meta$sample_col))

probe_ids <- as.character(rma_dt[[1]])
rma_lin <- as.matrix(rma_dt[, -1])
gcrma_lin <- as.matrix(gcrma_dt[, -1])
rownames(rma_lin) <- probe_ids
rownames(gcrma_lin) <- probe_ids

stopifnot(min(rma_lin) > 0, min(gcrma_lin) > 0)
expr_rma <- log2(rma_lin)
expr_gcrma <- log2(gcrma_lin)

# 3. Parse GPL571.annot.gz by ID, check TRIM63/FBXO32 absence, standardize symbols
gpl_lines <- readLines(gzfile(gpl_path), warn = FALSE)
b_idx <- which(startsWith(gpl_lines, "!platform_table_begin"))[1]
e_idx <- which(startsWith(gpl_lines, "!platform_table_end"))[1]
stopifnot(!is.na(b_idx), !is.na(e_idx), e_idx > b_idx)

gpl_df <- fread(
  text = paste(gpl_lines[(b_idx + 1):(e_idx - 1)], collapse = "\n"),
  sep = "\t",
  quote = "",
  data.table = FALSE,
  check.names = FALSE
)
stopifnot(nrow(gpl_df) == 22277, setequal(gpl_df$ID, probe_ids))

# Programmatic verification of TRIM63 & FBXO32 absence on GPL571
trim63_hits <- sum(grepl("(^|///)TRIM63($|///)|(^|///)MURF1($|///)", gpl_df$`Gene symbol`, ignore.case = TRUE) |
                     grepl("(^|///)84676($|///)", gpl_df$`Gene ID`))
fbxo32_hits <- sum(grepl("(^|///)FBXO32($|///)|(^|///)MAFBX($|///)", gpl_df$`Gene symbol`, ignore.case = TRUE) |
                     grepl("(^|///)114907($|///)", gpl_df$`Gene ID`))
stopifnot(trim63_hits == 0, fbxo32_hits == 0)

# Match GPL571 rows to probe_ids order
gpl_df <- gpl_df[match(probe_ids, gpl_df$ID), ]
stopifnot(identical(gpl_df$ID, probe_ids))

raw_sym <- trimws(as.character(gpl_df$`Gene symbol`))
is_empty <- is.na(raw_sym) | raw_sym == "" | raw_sym == "---"
is_multi <- grepl("///", raw_sym, fixed = TRUE)
keep_single <- !is_empty & !is_multi

alias_map <- c(
  "CTGF" = "CCN2",
  "ATP5A1" = "ATP5F1A",
  "ATP5B" = "ATP5F1B"
)

probe_tbl <- data.frame(
  probe_id = probe_ids[keep_single],
  gpl571_symbol_alias = raw_sym[keep_single],
  entrez_id = trimws(as.character(gpl_df$`Gene ID`[keep_single])),
  ave_expr_rma = rowMeans(expr_rma[keep_single, , drop = FALSE]),
  ave_expr_gcrma = rowMeans(expr_gcrma[keep_single, , drop = FALSE]),
  stringsAsFactors = FALSE
)
probe_tbl$gene_symbol <- ifelse(
  probe_tbl$gpl571_symbol_alias %in% names(alias_map),
  unname(alias_map[probe_tbl$gpl571_symbol_alias]),
  probe_tbl$gpl571_symbol_alias
)

# Count single-gene probes per standardized symbol
probe_counts <- as.data.frame(table(probe_tbl$gene_symbol), stringsAsFactors = FALSE)
colnames(probe_counts) <- c("gene_symbol", "n_probes_single_gene")

# Collapse by highest AveExpr across all 40 arrays (phenotype-blind)
probe_tbl <- probe_tbl[order(probe_tbl$gene_symbol, -probe_tbl$ave_expr_rma), ]
best_probes <- probe_tbl[!duplicated(probe_tbl$gene_symbol), ]
best_probes <- merge(best_probes, probe_counts, by = "gene_symbol", sort = FALSE)
best_probes <- best_probes[order(best_probes$gene_symbol), ]

mat_rma <- expr_rma[best_probes$probe_id, , drop = FALSE]
rownames(mat_rma) <- best_probes$gene_symbol
mat_gcrma <- expr_gcrma[best_probes$probe_id, , drop = FALSE]
rownames(mat_gcrma) <- best_probes$gene_symbol

cat(sprintf("[GSE31243] Probes total=%d, empty=%d, multi=%d, single=%d, unique_genes=%d\n",
            length(probe_ids), sum(is_empty), sum(is_multi), sum(keep_single), nrow(best_probes)))

# 4. Define strictly separated 4 biological axes
axes <- list(
  ECM_Fibrosis = c(
    "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL5A1", "COL6A1", "COL6A2", "COL6A3",
    "FN1", "LOX", "LOXL1", "LOXL2", "POSTN", "CCN2", "SPARC", "TIMP1", "MMP2",
    "TGFB1", "TGFBR2"
  ),
  Atrophy_Ubiquitin = c(
    "FOXO1", "FOXO3", "CAPN3", "CTSL", "USP19", "MSTN", "UBE2I", "UBE2D1",
    "UBE2D2", "UBE2D3", "UBE2B", "FBXO31", "PSMA1", "PSMB1", "PSMC1", "PSMD1"
  ),
  GR_Targets = c("FKBP5", "TSC22D3", "DDIT4"),
  Mito_OXPHOS = c(
    "PPARGC1A", "NDUFB8", "NDUFS1", "NDUFV1", "SDHA", "SDHB", "UQCRC1", "UQCRC2",
    "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "CS", "AK2"
  )
)

axis_mapping_rule <- c(
  ECM_Fibrosis = "Concordant_target_if_JGT_suppresses_ECM",
  Atrophy_Ubiquitin = "Opposite_baseline_to_DEX_do_not_collapse",
  GR_Targets = "GR_QC_boundary_check_CP_down_vs_DEX_up",
  Mito_OXPHOS = "Concordant_target_if_JGT_restores_OXPHOS"
)

# 5. Fit limma + duplicateCorrelation across 3 models
run_limma_model <- function(mat, design, block_vec, model_name, provenance) {
  corfit <- duplicateCorrelation(mat, design, block = block_vec)
  corr <- corfit$consensus.correlation
  fit <- lmFit(mat, design, block = block_vec, correlation = corr)
  cm <- makeContrasts(
    CP_vs_TD_pooled = 0.5 * (CP_GR + CP_ST) - 0.5 * (TD_GR + TD_ST),
    CP_vs_TD_GR = CP_GR - TD_GR,
    CP_vs_TD_ST = CP_ST - TD_ST,
    ST_vs_GR_in_TD = TD_ST - TD_GR,
    ST_vs_GR_in_CP = CP_ST - CP_GR,
    Interaction_CP_x_Muscle = (CP_ST - CP_GR) - (TD_ST - TD_GR),
    levels = design
  )
  fit2 <- eBayes(contrasts.fit(fit, cm))

  target_contrasts <- c("CP_vs_TD_pooled", "CP_vs_TD_GR", "CP_vs_TD_ST", "Interaction_CP_x_Muscle")
  all_tt <- list()
  for (cname in colnames(cm)) {
    tt <- topTable(fit2, coef = cname, number = Inf, sort.by = "none")
    tt$gene_symbol <- rownames(tt)
    tt$contrast <- cname
    tt$model <- model_name
    tt$consensus_corr <- corr
    all_tt[[cname]] <- tt
  }
  all_df <- rbindlist(all_tt)

  # Run limma::fry across 4 strictly separated axes
  idx_list <- lapply(axes, function(gs) {
    m <- match(gs, rownames(mat))
    m[!is.na(m)]
  })

  axis_rows <- list()
  gene_rows <- list()

  for (cname in target_contrasts) {
    fry_res <- limma::fry(
      y = mat,
      index = idx_list,
      design = design,
      contrast = cm[, cname],
      block = block_vec,
      correlation = corr
    )
    fry_res$axis <- rownames(fry_res)
    tt_c <- all_df[all_df$contrast == cname, ]

    for (ax in names(axes)) {
      fr <- fry_res[fry_res$axis == ax, , drop = FALSE]
      gs_present <- axes[[ax]][axes[[ax]] %in% rownames(mat)]
      tt_ax <- tt_c[match(gs_present, tt_c$gene_symbol), ]
      mean_lfc <- mean(tt_ax$logFC, na.rm = TRUE)
      mean_ave <- mean(tt_ax$AveExpr, na.rm = TRUE)
      dir_label <- if (fr$FDR < 0.05) fr$Direction else if (fr$FDR.Mixed < 0.05) "Mixed" else "NS"

      axis_rows[[length(axis_rows) + 1]] <- data.frame(
        record_type = "axis_summary",
        axis = ax,
        gene_symbol = "AXIS_SET",
        gpl571_symbol_alias = "AXIS_SET",
        probe_id = "NA",
        n_probes_single_gene = length(gs_present),
        contrast = cname,
        model = model_name,
        consensus_corr = round(corr, 6),
        ave_expr_log2 = round(mean_ave, 4),
        logFC = round(mean_lfc, 6),
        t_stat = NA_real_,
        p_value = fr$PValue,
        bh_fdr = fr$FDR,
        fry_p_mixed = fr$PValue.Mixed,
        fry_fdr_mixed = fr$FDR.Mixed,
        direction = dir_label,
        gse227495_mapping_rule = unname(axis_mapping_rule[ax]),
        provenance_note = paste0(provenance, "; limma::fry 4-axis"),
        stringsAsFactors = FALSE
      )

      if (cname == "CP_vs_TD_pooled" || model_name == "RMA_unadj_paired") {
        for (i in seq_len(nrow(tt_ax))) {
          g <- tt_ax$gene_symbol[i]
          bp <- best_probes[best_probes$gene_symbol == g, ]
          g_dir <- if (tt_ax$adj.P.Val[i] < 0.05) ifelse(tt_ax$logFC[i] > 0, "Up", "Down") else "NS"
          gene_rows[[length(gene_rows) + 1]] <- data.frame(
            record_type = "gene_member",
            axis = ax,
            gene_symbol = g,
            gpl571_symbol_alias = bp$gpl571_symbol_alias[1],
            probe_id = bp$probe_id[1],
            n_probes_single_gene = bp$n_probes_single_gene[1],
            contrast = cname,
            model = model_name,
            consensus_corr = round(corr, 6),
            ave_expr_log2 = round(tt_ax$AveExpr[i], 4),
            logFC = round(tt_ax$logFC[i], 6),
            t_stat = round(tt_ax$t[i], 6),
            p_value = tt_ax$P.Value[i],
            bh_fdr = tt_ax$adj.P.Val[i],
            fry_p_mixed = NA_real_,
            fry_fdr_mixed = NA_real_,
            direction = g_dir,
            gse227495_mapping_rule = unname(axis_mapping_rule[ax]),
            provenance_note = provenance,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  list(
    corr = corr,
    cm = cm,
    fit2 = fit2,
    all_df = as.data.frame(all_df),
    axis_df = rbindlist(axis_rows),
    gene_df = rbindlist(gene_rows)
  )
}

design_unadj <- model.matrix(~ 0 + grp, data = meta)
colnames(design_unadj) <- sub("^grp", "", colnames(design_unadj))

design_adj <- model.matrix(~ 0 + grp + age_c + gender_f, data = meta)
colnames(design_adj) <- sub("^grp", "", colnames(design_adj))

res_rma_unadj <- run_limma_model(mat_rma, design_unadj, meta$subject_id, "RMA_unadj_paired", "GPL571_log2_RMA")
res_rma_adj   <- run_limma_model(mat_rma, design_adj, meta$subject_id, "RMA_age_gender_paired", "GPL571_log2_RMA_age_sex_adj")
res_gcrma     <- run_limma_model(mat_gcrma, design_unadj, meta$subject_id, "GCRMA_unadj_paired", "GPL571_log2_GCRMA")

# 6. Append PMC3431909 qRT-PCR rows for TRIM63 and FBXO32 (explicitly tagged absent on GPL571)
lit_rows <- data.frame(
  record_type = c("literature_qpcr", "literature_qpcr"),
  axis = c("Atrophy_Ubiquitin", "Atrophy_Ubiquitin"),
  gene_symbol = c("TRIM63", "FBXO32"),
  gpl571_symbol_alias = c("ABSENT_ON_GPL571", "ABSENT_ON_GPL571"),
  probe_id = c("NA", "NA"),
  n_probes_single_gene = c(0L, 0L),
  contrast = c("CP_vs_TD_pooled", "CP_vs_TD_pooled"),
  model = c("PMC3431909_qRT_PCR", "PMC3431909_qRT_PCR"),
  consensus_corr = c(NA_real_, NA_real_),
  ave_expr_log2 = c(NA_real_, NA_real_),
  logFC = c(round(log2(0.48), 6), round(log2(0.79), 6)),
  t_stat = c(NA_real_, NA_real_),
  p_value = c(0.01, NA_real_),
  bh_fdr = c(NA_real_, NA_real_),
  fry_p_mixed = c(NA_real_, NA_real_),
  fry_fdr_mixed = c(NA_real_, NA_real_),
  direction = c("Down", "NS"),
  gse227495_mapping_rule = c(
    "Opposite_baseline_to_DEX_do_not_collapse",
    "Opposite_baseline_to_DEX_do_not_collapse"
  ),
  provenance_note = c(
    "Smith_2012_PMC3431909_Fig2GH_qPCR_ratio_0.48_p_lt_0.01",
    "Smith_2012_PMC3431909_Fig2GH_qPCR_ratio_0.79_NS"
  ),
  stringsAsFactors = FALSE
)

out_axis_df <- rbindlist(list(
  res_rma_unadj$axis_df,
  res_rma_adj$axis_df,
  res_gcrma$axis_df,
  res_rma_unadj$gene_df,
  res_rma_adj$gene_df,
  res_gcrma$gene_df,
  lit_rows
), use.names = TRUE)

out_axis_path <- file.path(outputs_dir, "gse31243_axis_separated.tsv")
fwrite(out_axis_df, out_axis_path, sep = "\t", na = "NA")

# 7. Save companion full 12,502-gene limma table (wide summary across primary & sensitivity models)
p_unadj <- res_rma_unadj$all_df[res_rma_unadj$all_df$contrast == "CP_vs_TD_pooled", ]
p_gr    <- res_rma_unadj$all_df[res_rma_unadj$all_df$contrast == "CP_vs_TD_GR", ]
p_st    <- res_rma_unadj$all_df[res_rma_unadj$all_df$contrast == "CP_vs_TD_ST", ]
p_int   <- res_rma_unadj$all_df[res_rma_unadj$all_df$contrast == "Interaction_CP_x_Muscle", ]
p_adj   <- res_rma_adj$all_df[res_rma_adj$all_df$contrast == "CP_vs_TD_pooled", ]
p_gcrma <- res_gcrma$all_df[res_gcrma$all_df$contrast == "CP_vs_TD_pooled", ]

all_genes_df <- data.frame(
  gene_symbol = best_probes$gene_symbol,
  gpl571_symbol_alias = best_probes$gpl571_symbol_alias,
  probe_id = best_probes$probe_id,
  entrez_id = best_probes$entrez_id,
  n_probes_single_gene = best_probes$n_probes_single_gene,
  ave_expr_log2 = best_probes$ave_expr_rma,
  cp_vs_td_pooled_logfc = p_unadj$logFC[match(best_probes$gene_symbol, p_unadj$gene_symbol)],
  cp_vs_td_pooled_t = p_unadj$t[match(best_probes$gene_symbol, p_unadj$gene_symbol)],
  cp_vs_td_pooled_p = p_unadj$P.Value[match(best_probes$gene_symbol, p_unadj$gene_symbol)],
  cp_vs_td_pooled_fdr = p_unadj$adj.P.Val[match(best_probes$gene_symbol, p_unadj$gene_symbol)],
  cp_vs_td_gr_logfc = p_gr$logFC[match(best_probes$gene_symbol, p_gr$gene_symbol)],
  cp_vs_td_gr_fdr = p_gr$adj.P.Val[match(best_probes$gene_symbol, p_gr$gene_symbol)],
  cp_vs_td_st_logfc = p_st$logFC[match(best_probes$gene_symbol, p_st$gene_symbol)],
  cp_vs_td_st_fdr = p_st$adj.P.Val[match(best_probes$gene_symbol, p_st$gene_symbol)],
  interaction_cp_x_muscle_logfc = p_int$logFC[match(best_probes$gene_symbol, p_int$gene_symbol)],
  interaction_cp_x_muscle_fdr = p_int$adj.P.Val[match(best_probes$gene_symbol, p_int$gene_symbol)],
  cp_vs_td_adj_agesex_logfc = p_adj$logFC[match(best_probes$gene_symbol, p_adj$gene_symbol)],
  cp_vs_td_adj_agesex_t = p_adj$t[match(best_probes$gene_symbol, p_adj$gene_symbol)],
  cp_vs_td_adj_agesex_fdr = p_adj$adj.P.Val[match(best_probes$gene_symbol, p_adj$gene_symbol)],
  cp_vs_td_gcrma_logfc = p_gcrma$logFC[match(best_probes$gene_symbol, p_gcrma$gene_symbol)],
  cp_vs_td_gcrma_fdr = p_gcrma$adj.P.Val[match(best_probes$gene_symbol, p_gcrma$gene_symbol)],
  stringsAsFactors = FALSE
)
fwrite(all_genes_df, file.path(outputs_dir, "gse31243_all_genes_limma.tsv"), sep = "\t", na = "NA")

# 8. Exploratory within-CP clinical severity correlations (n = 10 CP subjects)
cp_meta <- meta[meta$disease == "CP", ]
cp_subjects <- unique(as.character(cp_meta$subject_id))
cp_sev <- list()
for (ax in names(axes)) {
  gs <- axes[[ax]][axes[[ax]] %in% rownames(mat_rma)]
  z_mat <- t(scale(t(mat_rma[gs, , drop = FALSE])))
  sample_score <- colMeans(z_mat, na.rm = TRUE)
  subj_score <- sapply(cp_subjects, function(s) mean(sample_score[meta$subject_id == s]))
  subj_pop <- sapply(cp_subjects, function(s) cp_meta$popliteal_angle[cp_meta$subject_id == s][1])
  subj_gmfcs <- sapply(cp_subjects, function(s) cp_meta$gmfcs[cp_meta$subject_id == s][1])
  ct_pop <- suppressWarnings(cor.test(subj_score, subj_pop, method = "spearman"))
  ct_gmfcs <- suppressWarnings(cor.test(subj_score, subj_gmfcs, method = "spearman"))
  cp_sev[[ax]] <- list(
    n_subjects = length(cp_subjects),
    spearman_popliteal_rho = unname(ct_pop$estimate),
    spearman_popliteal_p = ct_pop$p.value,
    spearman_gmfcs_rho = unname(ct_gmfcs$estimate),
    spearman_gmfcs_p = ct_gmfcs$p.value
  )
}

# 9. Summary QC JSON for downstream gate script
subj_meta <- meta[!duplicated(meta$subject_id), ]
td_ages <- subj_meta$age[subj_meta$disease == "TD"]
cp_ages <- subj_meta$age[subj_meta$disease == "CP"]
age_ttest_p <- t.test(cp_ages, td_ages)$p.value
gender_fisher_p <- fisher.test(table(subj_meta$disease, subj_meta$gender))$p.value

qc_summary <- list(
  n_arrays = nrow(meta),
  n_subjects = length(unique(meta$subject_id)),
  n_td = length(unique(meta$subject_id[meta$disease == "TD"])),
  n_cp = length(unique(meta$subject_id[meta$disease == "CP"])),
  td_age_mean_sd = c(mean(td_ages), sd(td_ages)),
  cp_age_mean_sd = c(mean(cp_ages), sd(cp_ages)),
  age_confounding_ttest_p = age_ttest_p,
  gender_fisher_p = gender_fisher_p,
  n_probes_total = length(probe_ids),
  n_probes_empty = sum(is_empty),
  n_probes_multi = sum(is_multi),
  n_probes_single = sum(keep_single),
  n_unique_genes = nrow(best_probes),
  trim63_probes_on_gpl571 = trim63_hits,
  fbxo32_probes_on_gpl571 = fbxo32_hits,
  consensus_corr = list(
    rma_unadj = res_rma_unadj$corr,
    rma_age_gender = res_rma_adj$corr,
    gcrma_unadj = res_gcrma$corr
  ),
  cross_model_concordance = list(
    rma_vs_gcrma_logfc_r = cor(all_genes_df$cp_vs_td_pooled_logfc, all_genes_df$cp_vs_td_gcrma_logfc),
    rma_unadj_vs_agesex_logfc_r = cor(all_genes_df$cp_vs_td_pooled_logfc, all_genes_df$cp_vs_td_adj_agesex_logfc),
    gr_vs_st_logfc_r = cor(all_genes_df$cp_vs_td_gr_logfc, all_genes_df$cp_vs_td_st_logfc)
  ),
  within_cp_severity_exploratory = cp_sev
)
write_json(qc_summary, file.path(outputs_dir, "gse31243_qc_summary.json"), auto_unbox = TRUE, pretty = TRUE)

cat(sprintf("[GSE31243 DONE] consensus_corr(RMA)=%.4f, RMA_vs_GCRMA r=%.4f, wrote %d rows to %s\n",
            res_rma_unadj$corr, qc_summary$cross_model_concordance$rma_vs_gcrma_logfc_r,
            nrow(out_axis_df), out_axis_path))
