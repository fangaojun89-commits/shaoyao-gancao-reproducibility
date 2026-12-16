#!/usr/bin/env Rscript
# 01a_gse227495_qc_circadian_batch_ecm19.R
# Comprehensive empirical audit of GSE227495 (86 paired GA+SO libraries, 43 mice, 9 arms):
#   1) Full 86-library QC & outlier audit (PCA PC1/PC2 variance shares + diagnostic markers
#      for G3-1, S3-5 necrosis/regeneration, S4-1 fast-twitch mislabeling, S2-4 macrophage infiltration)
#   2) Sequential-sacrifice circadian drift (Spearman rho & exact t-approx p across all 9 arms n=43
#      and DEX-treated G2-G9 n=38, plus QC-clean subsets) & S4-4 soleus-only batch step (Lars2, Rplp2,
#      Rn7s2 [Gm26191], Rn7s1 [Gm22405], Rpph1, Rmrp, Cebpb)
#   3) G8 (JGT04_400) vs G9 (Resv_200) overlap on naive 381 interaction genes & Cebpb across all 9 arms
#   4) Unified 19-gene ECM score cross-arm sensitivity across all 9 arms, 4 outlier-exclusion sets,
#      and both TMM-normalized and unadjusted (libsize-only) log2-CPM (+ clock/batch-adjusted check)
#
# Outputs (under gate_report/v1_1_reanalysis/omics/outputs/):
#   - gse227495_sample_qc_all86.tsv
#   - gse227495_circadian_batch_audit.tsv
#   - gse227495_cebpb_all9arms.tsv
#   - gse227495_ecm19_sensitivity.tsv
#   - gse227495_qc_circadian_ecm19_summary.json

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(data.table)
  library(jsonlite)
})

root_dir <- Sys.getenv("SHAOYAO_DATA_ROOT", unset = ".")
p1b_data <- file.path(root_dir, "phase1b", "data")
ver_dir  <- file.path(root_dir, "gate_report", "manuscript", "verification_data")
out_dir  <- file.path(root_dir, "gate_report", "v1_1_reanalysis", "omics", "outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# 1. Load raw GSE227495 counts & series_matrix metadata (matching phase1b 100%)
# -------------------------------------------------------------------------
rcm_path <- file.path(p1b_data, "GSE227495_JGT_RCM_mouse.txt.gz")
sm_path  <- file.path(p1b_data, "GSE227495_series_matrix.txt.gz")
stopifnot(file.exists(rcm_path), file.exists(sm_path))

raw_df <- read.table(
  gzfile(rcm_path), header = TRUE, sep = "", check.names = FALSE,
  stringsAsFactors = FALSE, row.names = 1, quote = ""
)
raw_mat <- as.matrix(raw_df)
storage.mode(raw_mat) <- "double"
stopifnot(nrow(raw_mat) == 42807L, ncol(raw_mat) == 86L)

sm_lines <- readLines(gzfile(sm_path), warn = FALSE)
parse_sm <- function(prefix) {
  idx <- which(startsWith(sm_lines, prefix))[1]
  vals <- strsplit(sm_lines[idx], "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", vals)
}
gsms    <- parse_sm("!Sample_geo_accession")
titles  <- parse_sm("!Sample_title")
sources <- parse_sm("!Sample_source_name_ch1")

col_ids <- colnames(raw_mat)
stopifnot(identical(substring(col_ids[1:43], 2), substring(col_ids[44:86], 2)))

g_names <- c("NonTreat", "DEX", "JGT02_100", "JGT02_400", "JGT03_100", "JGT03_400", "JGT04_100", "JGT04_400", "Resv_200")
ratio_map <- c(NonTreat = "NonTreat", DEX = "DEX", JGT02_100 = "2:1", JGT02_400 = "2:1",
               JGT03_100 = "1:1", JGT03_400 = "1:1", JGT04_100 = "1:2", JGT04_400 = "1:2", Resv_200 = "Resv_200")
dose_map  <- c(NonTreat = NA_real_, DEX = NA_real_, JGT02_100 = 100, JGT02_400 = 400,
               JGT03_100 = 100, JGT03_400 = 400, JGT04_100 = 100, JGT04_400 = 400, Resv_200 = 200)

arm_num <- as.integer(sub("^[GS]([0-9]+)-.*$", "\\1", col_ids))
grp_vec <- factor(g_names[arm_num], levels = g_names)
mus_vec <- factor(ifelse(startsWith(col_ids, "G"), "GA", "SO"), levels = c("GA", "SO"))
mouse_code <- substring(col_ids, 2)
mouse_id   <- paste0("M_", mouse_code)
mouse_seq  <- rep(1:43, 2)

coldata <- data.frame(
  sample_id = col_ids,
  gsm = gsms,
  title = titles,
  mouse_id = mouse_id,
  mouse_code = mouse_code,
  mouse_seq = mouse_seq,
  arm_num = arm_num,
  group = grp_vec,
  ratio = unname(ratio_map[as.character(grp_vec)]),
  dose_mg_kg = unname(dose_map[as.character(grp_vec)]),
  muscle = mus_vec,
  group_muscle = factor(paste0(grp_vec, "_", mus_vec)),
  post_s44_era = as.integer(mouse_seq >= 18L),
  so_batch_s44 = as.integer(mus_vec == "SO" & mouse_seq >= 18L),
  stringsAsFactors = FALSE
)

# Exact baseline filterByExpr (15,328 genes) & both TMM and Unadjusted (libsize-only) log2-CPM
design0 <- model.matrix(~ 0 + group_muscle, data = coldata)
dge_raw <- DGEList(counts = raw_mat, group = coldata$group_muscle)
keep <- filterByExpr(dge_raw, design = design0)
dge_unadj <- dge_raw[keep, , keep.lib.sizes = FALSE]
dge_tmm   <- calcNormFactors(dge_unadj, method = "TMM")

lcpm_tmm   <- cpm(dge_tmm, log = TRUE, prior.count = 2)
lcpm_unadj <- cpm(dge_unadj, log = TRUE, prior.count = 2)
stopifnot(nrow(lcpm_tmm) == 15328L)

coldata$lib_size_raw     <- as.numeric(colSums(raw_mat))
coldata$lib_size_kept    <- as.numeric(dge_tmm$samples$lib.size)
coldata$tmm_norm_factor  <- as.numeric(dge_tmm$samples$norm.factors)

# Outlier annotations
outlier_class <- rep("clean", 86)
outlier_class[col_ids == "G3-1"] <- "necrosis_regeneration_GA"
outlier_class[col_ids == "S3-5"] <- "necrosis_regeneration_SO"
outlier_class[col_ids == "S4-1"] <- "fast_twitch_mislabeling_SO"
outlier_class[col_ids == "S2-4"] <- "macrophage_infiltration_DEX_SO"
coldata$is_outlier_sample     <- outlier_class != "clean"
coldata$outlier_class         <- outlier_class
coldata$is_outlier_mouse_jgt3 <- coldata$mouse_code %in% c("3-1", "3-5", "4-1")
coldata$is_outlier_mouse_all4 <- coldata$mouse_code %in% c("2-4", "3-1", "3-5", "4-1")

# -------------------------------------------------------------------------
# 2. PCA Audits (Within-GA, Within-SO, Pooled 86, All 15,328 & Top 500 var)
# -------------------------------------------------------------------------
ga_mat <- lcpm_tmm[, 1:43]
so_mat <- lcpm_tmm[, 44:86]

pca_ga     <- prcomp(t(ga_mat), scale. = FALSE)
pca_so     <- prcomp(t(so_mat), scale. = FALSE)
pca_ga500  <- prcomp(t(ga_mat[order(apply(ga_mat, 1, var), decreasing = TRUE)[1:500], ]), scale. = FALSE)
pca_so500  <- prcomp(t(so_mat[order(apply(so_mat, 1, var), decreasing = TRUE)[1:500], ]), scale. = FALSE)
pca_pool86 <- prcomp(t(lcpm_tmm), scale. = FALSE)

ve_fn <- function(p) 100 * (p$sdev^2) / sum(p$sdev^2)
ve_ga     <- ve_fn(pca_ga)
ve_so     <- ve_fn(pca_so)
ve_ga500  <- ve_fn(pca_ga500)
ve_so500  <- ve_fn(pca_so500)
ve_pool86 <- ve_fn(pca_pool86)

# Also compute clean PCA after excluding outlier samples per muscle
pca_ga_clean <- prcomp(t(ga_mat[, setdiff(colnames(ga_mat), "G3-1")]), scale. = FALSE)
pca_so_clean <- prcomp(t(so_mat[, setdiff(colnames(so_mat), c("S2-4", "S3-5", "S4-1"))]), scale. = FALSE)
ve_ga_clean <- ve_fn(pca_ga_clean)
ve_so_clean <- ve_fn(pca_so_clean)

coldata$within_muscle_PC1 <- c(pca_ga$x[, 1], pca_so$x[, 1])
coldata$within_muscle_PC2 <- c(pca_ga$x[, 2], pca_so$x[, 2])
coldata$within_muscle_PC3 <- c(pca_ga$x[, 3], pca_so$x[, 3])
coldata$within_muscle_PC1_var_pct <- ifelse(coldata$muscle == "GA", ve_ga[1], ve_so[1])
coldata$within_muscle_PC2_var_pct <- ifelse(coldata$muscle == "GA", ve_ga[2], ve_so[2])
coldata$within_muscle_top500_PC1_var_pct <- ifelse(coldata$muscle == "GA", ve_ga500[1], ve_so500[1])
coldata$pooled86_PC1 <- pca_pool86$x[, 1]
coldata$pooled86_PC2 <- pca_pool86$x[, 2]
coldata$pooled86_PC1_var_pct <- ve_pool86[1]
coldata$pooled86_PC2_var_pct <- ve_pool86[2]

# Core clock PC1 (6 canonical clock genes: Arntl, Clock, Per2, Per3, Tef, Hlf)
clock6 <- c("Arntl", "Clock", "Per2", "Per3", "Tef", "Hlf")
stopifnot(all(clock6 %in% rownames(lcpm_tmm)))
z_clk_ga <- scale(t(ga_mat[clock6, ]))
z_clk_so <- scale(t(so_mat[clock6, ]))
pca_clk_ga <- prcomp(z_clk_ga, center = FALSE, scale. = FALSE)
pca_clk_so <- prcomp(z_clk_so, center = FALSE, scale. = FALSE)
pc1_clk_ga <- as.numeric(pca_clk_ga$x[, 1]); if (cor(pc1_clk_ga, 1:43) < 0) pc1_clk_ga <- -pc1_clk_ga
pc1_clk_so <- as.numeric(pca_clk_so$x[, 1]); if (cor(pc1_clk_so, 1:43) < 0) pc1_clk_so <- -pc1_clk_so
pc1_clk_avg <- 0.5 * (pc1_clk_ga + pc1_clk_so)

coldata$clock6_pc1_within_muscle <- c(pc1_clk_ga, pc1_clk_so)
coldata$clock6_pc1_mouse_avg     <- rep(pc1_clk_avg, 2)

# Diagnostic markers (note: Ctgf=Ccn2, Gm26191=Rn7s2, Gm22405=Rn7s1 in GRCm38.86 raw matrix)
marker_map <- c(
  Myh3 = "Myh3", Myh8 = "Myh8", Tmem8c = "Tmem8c", Postn = "Postn", Spp1 = "Spp1",
  Myh4 = "Myh4", Myh7 = "Myh7", Tnni1 = "Tnni1", Myh1 = "Myh1", Myh2 = "Myh2", Tnni2 = "Tnni2",
  Lyz2 = "Lyz2", Ctss = "Ctss", Mpeg1 = "Mpeg1", Fn1 = "Fn1", Cd68 = "Cd68",
  Arntl = "Arntl", Clock = "Clock", Per2 = "Per2", Per3 = "Per3", Tef = "Tef", Hlf = "Hlf",
  Fkbp5 = "Fkbp5", Tsc22d3 = "Tsc22d3", Ddit4 = "Ddit4", Cebpb = "Cebpb",
  Lars2 = "Lars2", Rplp2 = "Rplp2", Rn7s2 = "Gm26191", Rn7s1 = "Gm22405", Rpph1 = "Rpph1", Rmrp = "Rmrp"
)
for (nm in names(marker_map)) {
  rid <- marker_map[[nm]]
  stopifnot(rid %in% rownames(lcpm_tmm))
  coldata[[paste0("log2cpm_", nm)]] <- as.numeric(lcpm_tmm[rid, ])
}

# 19-gene ECM score per library (TMM and Unadjusted libsize-only)
ecm19_raw_ids <- c(
  "Ctgf", "Col1a1", "Col1a2", "Col3a1", "Col4a1", "Col5a1", "Col6a1", "Col6a2", "Col6a3",
  "Fn1", "Lox", "Loxl1", "Loxl2", "Mmp2", "Postn", "Sparc", "Tgfb1", "Tgfbr2", "Timp1"
)
stopifnot(length(ecm19_raw_ids) == 19L, all(ecm19_raw_ids %in% rownames(lcpm_tmm)))
coldata$ecm19_score_tmm   <- as.numeric(colMeans(lcpm_tmm[ecm19_raw_ids, ]))
coldata$ecm19_score_unadj <- as.numeric(colMeans(lcpm_unadj[ecm19_raw_ids, ]))

qc_tsv <- file.path(out_dir, "gse227495_sample_qc_all86.tsv")
fwrite(coldata, qc_tsv, sep = "\t", na = "NA")
cat(sprintf("[01a] Wrote %d rows to %s\n", nrow(coldata), qc_tsv))

# -------------------------------------------------------------------------
# 3. Sequential-Sacrifice Circadian Drift & S4-4 Soleus Batch Step Audit
# -------------------------------------------------------------------------
spearman_exact_p <- function(x, y) {
  n <- length(x)
  rho <- suppressWarnings(cor(x, y, method = "spearman"))
  # Use t-approximation for smooth non-underflowing p-values (matches scipy.stats.spearmanr)
  if (abs(rho) >= 1.0) return(list(rho = rho, t = Inf, p = 0.0))
  t_stat <- rho * sqrt((n - 2) / (1 - rho^2))
  p_val <- 2 * pt(-abs(t_stat), df = n - 2)
  list(rho = as.numeric(rho), t = as.numeric(t_stat), p = as.numeric(p_val))
}

audit_rows <- list()
add_audit <- function(row_list) {
  audit_rows[[length(audit_rows) + 1L]] <<- as.data.frame(row_list, stringsAsFactors = FALSE)
}

drift_features <- c(
  "Arntl", "Clock", "Per2", "Per3", "Tef", "Hlf", "Clock6_PC1",
  "Fkbp5", "Tsc22d3", "Ddit4", "Cebpb",
  "Lars2", "Rplp2", "Rn7s2", "Rn7s1", "Rpph1", "Rmrp"
)
drift_scopes <- list(
  All_9_arms_G1_G9_n43      = 1:43,
  DEX_arms_G2_G9_n38        = 6:43,
  JGT_arms_G3_G8_n29        = 10:38,
  All_9_arms_QC_clean_n39   = which(!(coldata$mouse_code[1:43] %in% c("2-4", "3-1", "3-5", "4-1"))),
  DEX_arms_G2_G9_QC_clean_n34 = intersect(6:43, which(!(coldata$mouse_code[1:43] %in% c("2-4", "3-1", "3-5", "4-1"))))
)

for (sname in names(drift_scopes)) {
  idx_m <- drift_scopes[[sname]]
  seq_x <- idx_m
  for (feat in drift_features) {
    if (feat == "Clock6_PC1") {
      v_ga <- pc1_clk_ga[idx_m]
      v_so <- pc1_clk_so[idx_m]
    } else {
      rid <- marker_map[[feat]]
      v_ga <- as.numeric(ga_mat[rid, idx_m])
      v_so <- as.numeric(so_mat[rid, idx_m])
    }
    v_diff <- v_ga - v_so
    for (mus_lbl in c("GA", "SO", "GA_minus_SO")) {
      yv <- if (mus_lbl == "GA") v_ga else if (mus_lbl == "SO") v_so else v_diff
      sp <- spearman_exact_p(seq_x, yv)
      lm_s <- summary(lm(yv ~ seq_x))$coefficients[2, ]
      add_audit(list(
        audit_section = "circadian_drift_spearman",
        scope = sname,
        muscle = mus_lbl,
        feature = feat,
        raw_gene_id = if (feat %in% names(marker_map)) marker_map[[feat]] else feat,
        n_total = length(idx_m),
        n_group1 = NA_integer_,
        n_group2 = NA_integer_,
        metric_name = "spearman_rho_vs_seq_index",
        estimate = sp$rho,
        secondary_estimate = as.numeric(lm_s["Estimate"]),
        group1_mean = mean(yv[1:min(5, length(yv))]),
        group2_mean = mean(yv[max(1, length(yv) - 4):length(yv)]),
        stat_value = sp$t,
        df = as.numeric(length(idx_m) - 2L),
        p_val = sp$p,
        wilcox_p = NA_real_,
        notes = sprintf("slope_per_mouse=%+.4f;lm_p=%.3e", lm_s["Estimate"], lm_s["Pr(>|t|)"])
      ))
    }
  }
}

# Section B: S4-4 Soleus-only batch step (S1-1..S4-3 [seq 1..17] vs S4-4..S9-5 [seq 18..43])
step_features <- c(
  "Lars2", "Rplp2", "Rn7s2", "Rn7s1", "Rpph1", "Rmrp", "Cebpb",
  "Supt4a", "1110008F13Rik", "Psma2", "Capns1", "Sec61g",
  "Arntl", "Clock", "Per2", "Per3", "Tef", "Hlf", "Fkbp5"
)
step_scopes <- list(
  All_43_mice_pre17_vs_post26 = list(pre = 1:17, post = 18:43),
  QC_clean_39_pre13_vs_post26 = list(
    pre = setdiff(1:17, which(coldata$mouse_code[1:43] %in% c("2-4", "3-1", "3-5", "4-1"))),
    post = 18:43
  ),
  DEX_G2_G9_pre12_vs_post26   = list(pre = 6:17, post = 18:43),
  JGT_G3_G8_pre8_vs_post21    = list(pre = 10:17, post = 18:38),
  Within_G4_JGT02_400_pre3_vs_post2 = list(pre = 15:17, post = 18:19)
)

for (sname in names(step_scopes)) {
  pre_i  <- step_scopes[[sname]]$pre
  post_i <- step_scopes[[sname]]$post
  for (feat in step_features) {
    rid <- if (feat %in% names(marker_map)) marker_map[[feat]] else feat
    if (!(rid %in% rownames(lcpm_tmm))) next
    for (mus_lbl in c("SO", "GA", "GA_minus_SO")) {
      mat_use <- if (mus_lbl == "SO") so_mat else if (mus_lbl == "GA") ga_mat else (ga_mat - so_mat)
      x1 <- as.numeric(mat_use[rid, pre_i])
      x2 <- as.numeric(mat_use[rid, post_i])
      tt <- t.test(x2, x1, var.equal = FALSE)
      wt <- suppressWarnings(wilcox.test(x2, x1, exact = FALSE))
      sp_pool <- sqrt(((length(x1) - 1) * var(x1) + (length(x2) - 1) * var(x2)) / (length(x1) + length(x2) - 2))
      cohen_d <- (mean(x2) - mean(x1)) / sp_pool
      add_audit(list(
        audit_section = "s44_soleus_batch_step",
        scope = sname,
        muscle = mus_lbl,
        feature = feat,
        raw_gene_id = rid,
        n_total = length(x1) + length(x2),
        n_group1 = length(x1),
        n_group2 = length(x2),
        metric_name = "post_S4_4_minus_pre_S4_3_log2cpm",
        estimate = mean(x2) - mean(x1),
        secondary_estimate = cohen_d,
        group1_mean = mean(x1),
        group2_mean = mean(x2),
        stat_value = as.numeric(tt$statistic),
        df = as.numeric(tt$parameter),
        p_val = as.numeric(tt$p.value),
        wilcox_p = as.numeric(wt$p.value),
        notes = sprintf("cohen_d=%+.2f;pre_sd=%.3f;post_sd=%.3f", cohen_d, sd(x1), sd(x2))
      ))
    }
  }
}

# Section C: G8 (JGT04_400) vs G9 (Resv_200) overlap on the naive 381 (and 479) interaction genes
dual_df <- fread(file.path(ver_dir, "gse227495_dual_model_interaction.tsv"))
genes_381 <- dual_df[sig_class == "Both", raw_gene_id]
genes_479 <- dual_df[fdr_voom_paired < 0.05, raw_gene_id]
stopifnot(length(genes_381) == 381L, length(genes_479) == 479L)

diff_mat <- ga_mat - so_mat # 15328 x 43
arm_means_diff <- sapply(g_names, function(g) rowMeans(diff_mat[, coldata$group[1:43] == g, drop = FALSE]))
arm_means_so   <- sapply(g_names, function(g) rowMeans(so_mat[, coldata$group[1:43] == g, drop = FALSE]))
arm_means_ga   <- sapply(g_names, function(g) rowMeans(ga_mat[, coldata$group[1:43] == g, drop = FALSE]))

jgt02_avg_diff <- 0.5 * (arm_means_diff[, "JGT02_100"] + arm_means_diff[, "JGT02_400"])
jgt04_avg_diff <- 0.5 * (arm_means_diff[, "JGT04_100"] + arm_means_diff[, "JGT04_400"])

overlap_specs <- list(
  list(name = "G8_vs_JGT02Avg__vs__G9_Resv_vs_JGT02Avg", x = arm_means_diff[, "JGT04_400"] - jgt02_avg_diff, y = arm_means_diff[, "Resv_200"] - jgt02_avg_diff),
  list(name = "G8_vs_DEX__vs__G9_Resv_vs_DEX",           x = arm_means_diff[, "JGT04_400"] - arm_means_diff[, "DEX"], y = arm_means_diff[, "Resv_200"] - arm_means_diff[, "DEX"]),
  list(name = "G8_vs_NonTreat__vs__G9_Resv_vs_NonTreat", x = arm_means_diff[, "JGT04_400"] - arm_means_diff[, "NonTreat"], y = arm_means_diff[, "Resv_200"] - arm_means_diff[, "NonTreat"]),
  list(name = "JGT04Avg_vs_JGT02Avg__vs__G9_Resv_vs_JGT02Avg", x = jgt04_avg_diff - jgt02_avg_diff, y = arm_means_diff[, "Resv_200"] - jgt02_avg_diff),
  list(name = "G8_SO_vs_DEX__vs__G9_Resv_SO_vs_DEX",     x = arm_means_so[, "JGT04_400"] - arm_means_so[, "DEX"], y = arm_means_so[, "Resv_200"] - arm_means_so[, "DEX"]),
  list(name = "G8_GA_vs_DEX__vs__G9_Resv_GA_vs_DEX",     x = arm_means_ga[, "JGT04_400"] - arm_means_ga[, "DEX"], y = arm_means_ga[, "Resv_200"] - arm_means_ga[, "DEX"])
)

for (gset_name in c("naive_381_both", "naive_479_voom", "all_15328_expressed")) {
  gvec <- if (gset_name == "naive_381_both") genes_381 else if (gset_name == "naive_479_voom") genes_479 else rownames(diff_mat)
  for (sp in overlap_specs) {
    xv <- sp$x[gvec]; yv <- sp$y[gvec]
    pr <- cor.test(xv, yv, method = "pearson")
    sr <- spearman_exact_p(xv, yv)
    same_sign <- sum(sign(xv) == sign(yv))
    sign_pct <- 100 * same_sign / length(gvec)
    # Also compute G9 vs G8 direct difference across this gene set
    g9_minus_g8_abs <- median(abs(arm_means_diff[gvec, "Resv_200"] - arm_means_diff[gvec, "JGT04_400"]))
    g8_minus_j2_abs <- median(abs(xv))
    g9_minus_j2_abs <- median(abs(yv))
    add_audit(list(
      audit_section = "g8_vs_g9_resv_overlap",
      scope = gset_name,
      muscle = if (grepl("_SO_", sp$name)) "SO" else if (grepl("_GA_", sp$name)) "GA" else "GA_minus_SO",
      feature = sp$name,
      raw_gene_id = gset_name,
      n_total = length(gvec),
      n_group1 = same_sign,
      n_group2 = length(gvec) - same_sign,
      metric_name = "pearson_r_and_sign_concordance",
      estimate = as.numeric(pr$estimate),
      secondary_estimate = sr$rho,
      group1_mean = g8_minus_j2_abs,
      group2_mean = g9_minus_j2_abs,
      stat_value = as.numeric(pr$statistic),
      df = as.numeric(pr$parameter),
      p_val = as.numeric(pr$p.value),
      wilcox_p = sr$p,
      notes = sprintf("sign_conc=%d/%d (%.1f%%);spearman_rho=%.4f;med_abs_G9_minus_G8=%.3f",
                      same_sign, length(gvec), sign_pct, sr$rho, g9_minus_g8_abs)
    ))
  }
}

# Also test formal limma-trend G9_Resv vs G8_JGT04_400 on GA-SO across the 381 naive genes
des_9 <- model.matrix(~ 0 + group, data = coldata[1:43, ])
colnames(des_9) <- sub("^group", "", colnames(des_9))
fit_d9 <- lmFit(diff_mat, des_9)
cm_g9g8 <- makeContrasts(
  Resv_vs_JGT04_400 = Resv_200 - JGT04_400,
  Resv_vs_JGT02_Avg = Resv_200 - 0.5 * (JGT02_100 + JGT02_400),
  JGT04_400_vs_JGT02_Avg = JGT04_400 - 0.5 * (JGT02_100 + JGT02_400),
  Resv_vs_DEX = Resv_200 - DEX,
  JGT04_400_vs_DEX = JGT04_400 - DEX,
  levels = des_9
)
fit_d9c <- eBayes(contrasts.fit(fit_d9, cm_g9g8), trend = TRUE, robust = TRUE)
tt_r_vs_g8 <- topTable(fit_d9c, coef = "Resv_vs_JGT04_400", number = Inf, sort.by = "none")
tt_r_vs_j2 <- topTable(fit_d9c, coef = "Resv_vs_JGT02_Avg", number = Inf, sort.by = "none")
tt_g8_vs_j2 <- topTable(fit_d9c, coef = "JGT04_400_vs_JGT02_Avg", number = Inf, sort.by = "none")

n_381_sig_resv_vs_j2 <- sum(tt_r_vs_j2[genes_381, "adj.P.Val"] < 0.05)
n_381_sig_resv_vs_g8 <- sum(tt_r_vs_g8[genes_381, "adj.P.Val"] < 0.05)
n_381_nom_resv_vs_g8 <- sum(tt_r_vs_g8[genes_381, "P.Value"] < 0.05)
n_all_sig_resv_vs_g8 <- sum(tt_r_vs_g8$adj.P.Val < 0.05)
add_audit(list(
  audit_section = "g8_vs_g9_resv_overlap",
  scope = "naive_381_both",
  muscle = "GA_minus_SO",
  feature = "limma_trend_G9_Resv_vs_G8_JGT04_400_and_vs_JGT02",
  raw_gene_id = "381_naive_genes",
  n_total = 381L,
  n_group1 = n_381_sig_resv_vs_j2,
  n_group2 = n_381_sig_resv_vs_g8,
  metric_name = "fdr05_counts_Resv_vs_JGT02_and_Resv_vs_G8",
  estimate = n_381_sig_resv_vs_j2 / 381.0,
  secondary_estimate = n_381_sig_resv_vs_g8 / 381.0,
  group1_mean = tt_r_vs_j2["Cebpb", "logFC"],
  group2_mean = tt_r_vs_g8["Cebpb", "logFC"],
  stat_value = tt_r_vs_g8["Cebpb", "t"],
  df = NA_real_,
  p_val = tt_r_vs_g8["Cebpb", "P.Value"],
  wilcox_p = tt_r_vs_g8["Cebpb", "adj.P.Val"],
  notes = sprintf("381_genes_sig_Resv_vs_JGT02=%d/381;sig_Resv_vs_G8_FDR05=%d/381 (nom_p05=%d/381);genome_Resv_vs_G8_FDR05=%d/15328;Cebpb_Resv_vs_G8_logFC=%+.3f(p=%.3f)",
                  n_381_sig_resv_vs_j2, n_381_sig_resv_vs_g8, n_381_nom_resv_vs_g8, n_all_sig_resv_vs_g8,
                  tt_r_vs_g8["Cebpb", "logFC"], tt_r_vs_g8["Cebpb", "P.Value"])
))

audit_df <- do.call(rbind, audit_rows)
audit_tsv <- file.path(out_dir, "gse227495_circadian_batch_audit.tsv")
fwrite(audit_df, audit_tsv, sep = "\t", na = "NA")
cat(sprintf("[01a] Wrote %d rows to %s\n", nrow(audit_df), audit_tsv))

# -------------------------------------------------------------------------
# 4. Cebpb All-9-Arms Per-Mouse & Arm Summary Table
# -------------------------------------------------------------------------
ga_cd <- coldata[1:43, ]
so_cd <- coldata[44:86, ]
cebpb_df <- data.frame(
  mouse_id = ga_cd$mouse_id,
  mouse_code = ga_cd$mouse_code,
  mouse_seq = ga_cd$mouse_seq,
  arm_num = ga_cd$arm_num,
  arm = as.character(ga_cd$group),
  ratio = ga_cd$ratio,
  dose_mg_kg = ga_cd$dose_mg_kg,
  post_s44_era = ga_cd$post_s44_era,
  outlier_mouse_all4 = ga_cd$is_outlier_mouse_all4,
  outlier_sample_note = ifelse(ga_cd$is_outlier_sample, ga_cd$outlier_class,
                               ifelse(so_cd$is_outlier_sample, so_cd$outlier_class, "clean")),
  clock6_pc1_ga = ga_cd$clock6_pc1_within_muscle,
  clock6_pc1_so = so_cd$clock6_pc1_within_muscle,
  clock6_pc1_avg = ga_cd$clock6_pc1_mouse_avg,
  cebpb_ga_log2cpm = ga_cd$log2cpm_Cebpb,
  cebpb_so_log2cpm = so_cd$log2cpm_Cebpb,
  cebpb_ga_minus_so = ga_cd$log2cpm_Cebpb - so_cd$log2cpm_Cebpb,
  lars2_so_log2cpm = so_cd$log2cpm_Lars2,
  rplp2_so_log2cpm = so_cd$log2cpm_Rplp2,
  rn7s2_so_log2cpm = so_cd$log2cpm_Rn7s2,
  fkbp5_ga_log2cpm = ga_cd$log2cpm_Fkbp5,
  fkbp5_so_log2cpm = so_cd$log2cpm_Fkbp5,
  ecm19_ga_tmm = ga_cd$ecm19_score_tmm,
  ecm19_so_tmm = so_cd$ecm19_score_tmm,
  ecm19_so_minus_ga_tmm = so_cd$ecm19_score_tmm - ga_cd$ecm19_score_tmm,
  ecm19_ga_unadj = ga_cd$ecm19_score_unadj,
  ecm19_so_unadj = so_cd$ecm19_score_unadj,
  ecm19_so_minus_ga_unadj = so_cd$ecm19_score_unadj - ga_cd$ecm19_score_unadj,
  stringsAsFactors = FALSE
)
# Cross-verify Cebpb GA-SO against verification_data/gse227495_cebpb_mouse_diffs.tsv
ref_ceb <- fread(file.path(ver_dir, "gse227495_cebpb_mouse_diffs.tsv"))
max_ceb_diff <- max(abs(cebpb_df$cebpb_ga_minus_so - ref_ceb$ga_minus_so_log2cpm))
cat(sprintf("[01a] Cebpb GA-SO max abs diff vs v1.0 verification_data = %.2e\n", max_ceb_diff))
stopifnot(max_ceb_diff < 1e-10)

ceb_tsv <- file.path(out_dir, "gse227495_cebpb_all9arms.tsv")
fwrite(cebpb_df, ceb_tsv, sep = "\t", na = "NA")

# Arm-level summary of Cebpb (all 9 arms)
ceb_arm_rows <- lapply(g_names, function(g) {
  s_all <- cebpb_df[cebpb_df$arm == g, ]
  s_cln <- s_all[!s_all$outlier_mouse_all4, ]
  data.frame(
    arm = g,
    arm_num = s_all$arm_num[1],
    n_all = nrow(s_all),
    n_clean = nrow(s_cln),
    n_post_s44 = sum(s_all$post_s44_era),
    cebpb_ga_mean = mean(s_all$cebpb_ga_log2cpm),
    cebpb_so_mean = mean(s_all$cebpb_so_log2cpm),
    cebpb_diff_mean_all = mean(s_all$cebpb_ga_minus_so),
    cebpb_diff_sd_all = sd(s_all$cebpb_ga_minus_so),
    cebpb_diff_mean_clean = mean(s_cln$cebpb_ga_minus_so),
    cebpb_diff_sd_clean = sd(s_cln$cebpb_ga_minus_so),
    clock6_pc1_avg_mean = mean(s_all$clock6_pc1_avg),
    lars2_so_mean = mean(s_all$lars2_so_log2cpm),
    rn7s2_so_mean = mean(s_all$rn7s2_so_log2cpm),
    stringsAsFactors = FALSE
  )
})
ceb_arm_df <- do.call(rbind, ceb_arm_rows)
print(ceb_arm_df[, c("arm", "n_all", "n_post_s44", "cebpb_ga_mean", "cebpb_so_mean", "cebpb_diff_mean_all", "clock6_pc1_avg_mean")], digits = 3, row.names = FALSE)

# -------------------------------------------------------------------------
# 5. Unified 19-Gene ECM Score Cross-Arm Sensitivity (All 9 Arms, 4 QC Sets, TMM & Unadjusted)
# -------------------------------------------------------------------------
ecm_subsets <- list(
  all43_inclusive   = rep(TRUE, 43),
  excl_S3_5_n42     = cebpb_df$mouse_code != "3-5",
  excl_3jgt_n40     = !(cebpb_df$mouse_code %in% c("3-1", "3-5", "4-1")),
  excl_all4_n39     = !(cebpb_df$mouse_code %in% c("2-4", "3-1", "3-5", "4-1"))
)

ecm_contrasts <- list(
  JGT_All_vs_DEX    = c(JGT02_100 = 1/6, JGT02_400 = 1/6, JGT03_100 = 1/6, JGT03_400 = 1/6, JGT04_100 = 1/6, JGT04_400 = 1/6, DEX = -1),
  JGT02_100_vs_DEX  = c(JGT02_100 = 1, DEX = -1),
  JGT02_400_vs_DEX  = c(JGT02_400 = 1, DEX = -1),
  JGT03_100_vs_DEX  = c(JGT03_100 = 1, DEX = -1),
  JGT03_400_vs_DEX  = c(JGT03_400 = 1, DEX = -1),
  JGT04_100_vs_DEX  = c(JGT04_100 = 1, DEX = -1),
  JGT04_400_vs_DEX  = c(JGT04_400 = 1, DEX = -1),
  JGT02_Avg_vs_DEX  = c(JGT02_100 = 0.5, JGT02_400 = 0.5, DEX = -1),
  JGT03_Avg_vs_DEX  = c(JGT03_100 = 0.5, JGT03_400 = 0.5, DEX = -1),
  JGT04_Avg_vs_DEX  = c(JGT04_100 = 0.5, JGT04_400 = 0.5, DEX = -1),
  DEX_vs_NonTreat   = c(DEX = 1, NonTreat = -1),
  Resv_200_vs_DEX   = c(Resv_200 = 1, DEX = -1),
  JGT_All_vs_NonTreat = c(JGT02_100 = 1/6, JGT02_400 = 1/6, JGT03_100 = 1/6, JGT03_400 = 1/6, JGT04_100 = 1/6, JGT04_400 = 1/6, NonTreat = -1),
  Resv_200_vs_NonTreat = c(Resv_200 = 1, NonTreat = -1)
)

ecm_rows <- list()
for (norm_mode in c("TMM_log2CPM", "Unadjusted_libsize_log2CPM", "TMM_log2CPM_adj_Clock_S44")) {
  for (sub_name in names(ecm_subsets)) {
    keep_m <- ecm_subsets[[sub_name]]
    df_s <- cebpb_df[keep_m, ]
    df_s$arm_f <- factor(df_s$arm, levels = g_names)

    for (mus_key in c("SO", "GA", "SO_minus_GA")) {
      y_col <- if (norm_mode == "Unadjusted_libsize_log2CPM") {
        if (mus_key == "SO") "ecm19_so_unadj" else if (mus_key == "GA") "ecm19_ga_unadj" else "ecm19_so_minus_ga_unadj"
      } else {
        if (mus_key == "SO") "ecm19_so_tmm" else if (mus_key == "GA") "ecm19_ga_tmm" else "ecm19_so_minus_ga_tmm"
      }
      yv <- df_s[[y_col]]

      if (norm_mode == "TMM_log2CPM_adj_Clock_S44") {
        if (mus_key == "SO") {
          mod <- lm(yv ~ 0 + arm_f + clock6_pc1_so + post_s44_era, data = df_s)
        } else if (mus_key == "GA") {
          mod <- lm(yv ~ 0 + arm_f + clock6_pc1_ga, data = df_s)
        } else {
          mod <- lm(yv ~ 0 + arm_f + clock6_pc1_so + clock6_pc1_ga + post_s44_era, data = df_s)
        }
      } else {
        mod <- lm(yv ~ 0 + arm_f, data = df_s)
      }
      coefs <- coef(mod)
      vc <- vcov(mod)
      df_res <- df.residual(mod)

      # Arm-level descriptive means/SDs (only for non-covariate models)
      arm_means <- tapply(yv, df_s$arm_f, mean)
      arm_vars  <- tapply(yv, df_s$arm_f, var)
      arm_ns    <- tapply(yv, df_s$arm_f, length)

      # 2-df ratio F-test on SO_minus_GA / SO / GA across 3 JGT ratios
      W_rat <- matrix(0, nrow = 2, ncol = length(coefs), dimnames = list(c("R21v11", "R11v12"), names(coefs)))
      W_rat[1, c("arm_fJGT02_100", "arm_fJGT02_400", "arm_fJGT03_100", "arm_fJGT03_400")] <- c(0.5, 0.5, -0.5, -0.5)
      W_rat[2, c("arm_fJGT03_100", "arm_fJGT03_400", "arm_fJGT04_100", "arm_fJGT04_400")] <- c(0.5, 0.5, -0.5, -0.5)
      d_rat <- as.numeric(W_rat %*% coefs)
      v_rat <- W_rat %*% vc %*% t(W_rat)
      f_rat <- as.numeric(t(d_rat) %*% solve(v_rat) %*% d_rat) / 2.0
      p_rat <- pf(f_rat, df1 = 2, df2 = df_res, lower.tail = FALSE)

      for (cname in names(ecm_contrasts)) {
        cw <- ecm_contrasts[[cname]]
        w <- rep(0, length(coefs)); names(w) <- names(coefs)
        w[paste0("arm_f", names(cw))] <- cw
        est <- sum(w * coefs)
        se_p <- sqrt(as.numeric(t(w) %*% vc %*% w))
        t_v <- est / se_p
        p_v <- 2 * pt(-abs(t_v), df = df_res)
        t_crit <- qt(0.975, df = df_res)
        ci_lo <- est - t_crit * se_p
        ci_hi <- est + t_crit * se_p

        # Heteroscedastic arm-specific variance CI (Welch-Satterthwaite, for unadjusted models)
        if (norm_mode != "TMM_log2CPM_adj_Clock_S44") {
          terms_v <- (cw^2) * as.numeric(arm_vars[names(cw)]) / as.numeric(arm_ns[names(cw)])
          se_h <- sqrt(sum(terms_v))
          df_h <- (sum(terms_v)^2) / sum((terms_v^2) / (as.numeric(arm_ns[names(cw)]) - 1))
          t_ch <- qt(0.975, df = df_h)
          het_lo <- est - t_ch * se_h
          het_hi <- est + t_ch * se_h
          het_p  <- 2 * pt(-abs(est / se_h), df = df_h)
        } else {
          se_h <- NA_real_; df_h <- NA_real_; het_lo <- NA_real_; het_hi <- NA_real_; het_p <- NA_real_
        }

        ecm_rows[[length(ecm_rows) + 1L]] <- data.frame(
          row_type = "contrast",
          normalization = norm_mode,
          sample_subset = sub_name,
          n_mice = nrow(df_s),
          muscle = mus_key,
          contrast_or_arm = cname,
          estimate = est,
          se_pooled = se_p,
          df_pooled = df_res,
          t_stat = t_v,
          p_val = p_v,
          ci95_lo = ci_lo,
          ci95_hi = ci_hi,
          se_het = se_h,
          df_het = df_h,
          het_p_val = het_p,
          het_ci95_lo = het_lo,
          het_ci95_hi = het_hi,
          ratio_F_2df = f_rat,
          ratio_p_2df = p_rat,
          stringsAsFactors = FALSE
        )
      }

      # Also append per-arm means for non-adjusted modes
      if (norm_mode != "TMM_log2CPM_adj_Clock_S44") {
        for (a in g_names) {
          n_a <- as.integer(arm_ns[a])
          m_a <- as.numeric(arm_means[a])
          sd_a <- sqrt(as.numeric(arm_vars[a]))
          se_a <- sd_a / sqrt(n_a)
          ecm_rows[[length(ecm_rows) + 1L]] <- data.frame(
            row_type = "arm_mean",
            normalization = norm_mode,
            sample_subset = sub_name,
            n_mice = n_a,
            muscle = mus_key,
            contrast_or_arm = a,
            estimate = m_a,
            se_pooled = se_a,
            df_pooled = as.numeric(n_a - 1L),
            t_stat = NA_real_,
            p_val = NA_real_,
            ci95_lo = m_a - qt(0.975, n_a - 1L) * se_a,
            ci95_hi = m_a + qt(0.975, n_a - 1L) * se_a,
            se_het = sd_a,
            df_het = NA_real_,
            het_p_val = NA_real_,
            het_ci95_lo = NA_real_,
            het_ci95_hi = NA_real_,
            ratio_F_2df = f_rat,
            ratio_p_2df = p_rat,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
}

ecm_df <- do.call(rbind, ecm_rows)

# Verify exact match to v1.0 dual_model_and_19gene_mouse_verified.json (-0.4696, SE 0.3622, p 0.2035)
v1_so <- ecm_df[ecm_df$row_type == "contrast" & ecm_df$normalization == "TMM_log2CPM" &
                  ecm_df$sample_subset == "all43_inclusive" & ecm_df$muscle == "SO" &
                  ecm_df$contrast_or_arm == "JGT_All_vs_DEX", ]
cat(sprintf("[01a] 19-gene ECM v1.0 verify (TMM, all43, SO JGT-DEX): est=%.4f (ref -0.4696), se=%.4f (ref 0.3622), p=%.4f (ref 0.2035)\n",
            v1_so$estimate, v1_so$se_pooled, v1_so$p_val))
stopifnot(abs(v1_so$estimate - (-0.4696)) < 1e-3, abs(v1_so$se_pooled - 0.3622) < 1e-3)

ecm_tsv <- file.path(out_dir, "gse227495_ecm19_sensitivity.tsv")
fwrite(ecm_df, ecm_tsv, sep = "\t", na = "NA")
cat(sprintf("[01a] Wrote %d rows to %s\n", nrow(ecm_df), ecm_tsv))

# Print key ECM19 contrasts across inclusion sets & normalizations!
cat("\n=== 19-GENE ECM CROSS-ARM SENSITIVITY (KEY CONTRASTS) ===\n")
key_c <- ecm_df[ecm_df$row_type == "contrast" & ecm_df$contrast_or_arm %in% c("JGT_All_vs_DEX", "DEX_vs_NonTreat", "Resv_200_vs_DEX"), ]
for (nm in unique(key_c$normalization)) {
  cat(sprintf("\n--- %s ---\n", nm))
  sub <- key_c[key_c$normalization == nm & key_c$muscle %in% c("SO", "GA", "SO_minus_GA"), ]
  for (i in seq_len(nrow(sub))) {
    r <- sub[i, ]
    cat(sprintf("  %-18s %-11s %-16s | est=%+7.4f (95%% CI %+7.4f to %+7.4f) SE=%.4f df=%2.0f p=%.4f\n",
                r$sample_subset, r$muscle, r$contrast_or_arm, r$estimate, r$ci95_lo, r$ci95_hi, r$se_pooled, r$df_pooled, r$p_val))
  }
}

# Export compact JSON summary
summary_json <- list(
  pca_variance_pct = list(
    GA_all15328_PC1 = round(ve_ga[1], 3),
    GA_all15328_PC2 = round(ve_ga[2], 3),
    GA_top500_PC1 = round(ve_ga500[1], 3),
    GA_clean42_all15328_PC1 = round(ve_ga_clean[1], 3),
    SO_all15328_PC1 = round(ve_so[1], 3),
    SO_all15328_PC2 = round(ve_so[2], 3),
    SO_top500_PC1 = round(ve_so500[1], 3),
    SO_clean40_all15328_PC1 = round(ve_so_clean[1], 3),
    Pooled86_all15328_PC1 = round(ve_pool86[1], 3),
    Pooled86_all15328_PC2 = round(ve_pool86[2], 3)
  ),
  clock6_pc1_var_pct = list(
    GA = round(100 * pca_clk_ga$sdev[1]^2 / sum(pca_clk_ga$sdev^2), 2),
    SO = round(100 * pca_clk_so$sdev[1]^2 / sum(pca_clk_so$sdev^2), 2),
    cor_ga_so = round(cor(pc1_clk_ga, pc1_clk_so), 4)
  ),
  g8_vs_g9_resv_on_naive381 = list(
    n_381_sig_Resv_vs_JGT02_fdr05 = n_381_sig_resv_vs_j2,
    n_381_sig_Resv_vs_G8_fdr05 = n_381_sig_resv_vs_g8,
    n_381_nom_Resv_vs_G8_p05 = n_381_nom_resv_vs_g8,
    n_genome_sig_Resv_vs_G8_fdr05 = n_all_sig_resv_vs_g8
  )
)
write_json(summary_json, file.path(out_dir, "gse227495_qc_circadian_ecm19_summary.json"),
           auto_unbox = TRUE, pretty = TRUE, na = "null")
cat("[01a] Done.\n")
