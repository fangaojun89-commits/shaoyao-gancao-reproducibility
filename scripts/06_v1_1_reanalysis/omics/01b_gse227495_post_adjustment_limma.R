#!/usr/bin/env Rscript
# 01b_gse227495_post_adjustment_limma.R
# Post-adjustment limma/voom (+ duplicateCorrelation) AND direct within-mouse (GA - SO)
# limma-trend Ratio x Muscle 2-df F-test sensitivity analysis on GSE227495 (15,328 expressed genes).
#
# Evaluates both:
#   (A) Full 9-arm design (43 mice -> 40 excl 3 JGT outliers -> 39 excl all 4 outliers)
#   (B) 6-JGT-arm restricted design (G3-G8: 29 mice -> 26 excl 3 JGT outliers M_3-1, M_3-5, M_4-1)
#
# Models:
#   - Model 0 (Naive baseline): reproduces v1.0 479 paired voom / 452 mouse-diff / 381 overlap
#   - Model 1 (QC-cleaned): excludes outlier mice while preserving paired GA+SO design
#   - Model 2 (QC + Circadian phase PC1 + S4-4 soleus batch step):
#       * Primary M2: mouse-level core clock PC1 (Arntl, Clock, Per2, Per3, Tef, Hlf) interacted
#         with muscle + S4-4 soleus-only batch indicator (muscle == "SO" & mouse_seq >= 18)
#       * Sensitivity M2_GAclock: strictly GA-derived core clock PC1 (immune to SO batch step)
#         interacted with muscle + S4-4 soleus batch indicator
#       * Component ablations (S4-4 only, Clock only) + library-level clock sensitivity
#
# Outputs (under gate_report/v1_1_reanalysis/omics/outputs/):
#   - gse227495_post_adjustment_limma_summary.json
#   - gse227495_post_adjustment_top_genes.tsv

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(statmod)
  library(data.table)
  library(jsonlite)
})

root_dir <- Sys.getenv("SHAOYAO_DATA_ROOT", unset = ".")
p1b_data <- file.path(root_dir, "phase1b", "data")
p1b_out  <- file.path(root_dir, "phase1b", "outputs")
ver_dir  <- file.path(root_dir, "gate_report", "manuscript", "verification_data")
out_dir  <- file.path(root_dir, "gate_report", "v1_1_reanalysis", "omics", "outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# 1. Load raw counts, ortholog map, and baseline 15,328 expressed genes
# -------------------------------------------------------------------------
raw_df <- read.table(
  gzfile(file.path(p1b_data, "GSE227495_JGT_RCM_mouse.txt.gz")),
  header = TRUE, sep = "", check.names = FALSE,
  stringsAsFactors = FALSE, row.names = 1, quote = ""
)
raw_mat <- as.matrix(raw_df)
storage.mode(raw_mat) <- "double"
stopifnot(nrow(raw_mat) == 42807L, ncol(raw_mat) == 86L)

ortho_map <- fread(file.path(p1b_out, "mouse_human_ortholog_map.tsv"))
mgi_lookup <- setNames(ortho_map$mgi_symbol, ortho_map$raw_gene_id)

col_ids <- colnames(raw_mat)
arm_num <- as.integer(sub("^[GS]([0-9]+)-.*$", "\\1", col_ids))
g_names <- c("NonTreat", "DEX", "JGT02_100", "JGT02_400", "JGT03_100", "JGT03_400", "JGT04_100", "JGT04_400", "Resv_200")
grp_vec <- factor(g_names[arm_num], levels = g_names)
mus_vec <- factor(ifelse(startsWith(col_ids, "G"), "GA", "SO"), levels = c("GA", "SO"))
mouse_code <- substring(col_ids, 2)
mouse_id   <- factor(paste0("M_", mouse_code))
mouse_seq  <- rep(1:43, 2)

coldata <- data.frame(
  sample_id = col_ids,
  mouse_id = mouse_id,
  mouse_code = mouse_code,
  mouse_seq = mouse_seq,
  group = grp_vec,
  muscle = mus_vec,
  group_muscle = factor(paste0(grp_vec, "_", mus_vec)),
  post_s44 = as.numeric(mouse_seq >= 18L),
  so_batch_s44 = as.numeric(mus_vec == "SO" & mouse_seq >= 18L),
  stringsAsFactors = FALSE
)

design0 <- model.matrix(~ 0 + group_muscle, data = coldata)
dge_base <- DGEList(counts = raw_mat, group = coldata$group_muscle)
keep_15328 <- filterByExpr(dge_base, design = design0)
dge_base <- calcNormFactors(dge_base[keep_15328, , keep.lib.sizes = FALSE], method = "TMM")
lcpm_base <- cpm(dge_base, log = TRUE, prior.count = 2)
stopifnot(nrow(lcpm_base) == 15328L)

# Derive circadian core clock PC1 from Arntl, Clock, Per2, Per3, Tef, Hlf
clock6 <- c("Arntl", "Clock", "Per2", "Per3", "Tef", "Hlf")
ga_mat <- lcpm_base[, 1:43]
so_mat <- lcpm_base[, 44:86]
diff_mat <- ga_mat - so_mat

pca_clk_ga <- prcomp(scale(t(ga_mat[clock6, ])), center = FALSE, scale. = FALSE)
pca_clk_so <- prcomp(scale(t(so_mat[clock6, ])), center = FALSE, scale. = FALSE)
pc1_ga <- as.numeric(pca_clk_ga$x[, 1]); if (cor(pc1_ga, 1:43) < 0) pc1_ga <- -pc1_ga
pc1_so <- as.numeric(pca_clk_so$x[, 1]); if (cor(pc1_so, 1:43) < 0) pc1_so <- -pc1_so
pc1_mouse_avg <- 0.5 * (pc1_ga + pc1_so)

# Continuous S4-4 soleus ncRNA/rRNA batch intensity PC1 (for extra sensitivity)
tech5 <- c("Lars2", "Rplp2", "Gm26191", "Rpph1", "Rmrp")
pca_tech <- prcomp(scale(t(so_mat[tech5, ])), center = FALSE, scale. = FALSE)
so_tech_pc1 <- as.numeric(pca_tech$x[, 1]); if (cor(so_tech_pc1, as.numeric((1:43) >= 18L)) < 0) so_tech_pc1 <- -so_tech_pc1

# Attach covariates to 86-row coldata
coldata$clock_m_GA   <- ifelse(coldata$muscle == "GA", rep(pc1_mouse_avg, 2), 0)
coldata$clock_m_SO   <- ifelse(coldata$muscle == "SO", rep(pc1_mouse_avg, 2), 0)
coldata$clock_ga_GA  <- ifelse(coldata$muscle == "GA", rep(pc1_ga, 2), 0)
coldata$clock_ga_SO  <- ifelse(coldata$muscle == "SO", rep(pc1_ga, 2), 0)
coldata$clock_lib_GA <- ifelse(coldata$muscle == "GA", c(pc1_ga, pc1_so), 0)
coldata$clock_lib_SO <- ifelse(coldata$muscle == "SO", c(pc1_ga, pc1_so), 0)
coldata$so_tech_only <- ifelse(coldata$muscle == "SO", rep(so_tech_pc1, 2), 0)

# Attach covariates to 43-row mouse metadata
mmeta <- data.frame(
  mouse_id = coldata$mouse_id[1:43],
  mouse_code = coldata$mouse_code[1:43],
  mouse_seq = 1:43,
  group = coldata$group[1:43],
  post_s44 = as.numeric((1:43) >= 18L),
  clock_mouse_avg = pc1_mouse_avg,
  clock_ga = pc1_ga,
  so_tech_pc1 = so_tech_pc1,
  stringsAsFactors = FALSE
)

# -------------------------------------------------------------------------
# 2. Runners: Paired limma/voom + duplicateCorrelation AND Mouse-Diff limma-trend
# -------------------------------------------------------------------------
run_voom_model <- function(model_id, scope_label, sub_idx, extra_rhs = "", robust_eb = TRUE) {
  cd <- droplevels(coldata[sub_idx, ])
  dge <- DGEList(counts = raw_mat[keep_15328, sub_idx], group = cd$group_muscle)
  dge <- calcNormFactors(dge, method = "TMM")
  f_str <- if (nzchar(extra_rhs)) paste("~ 0 + group_muscle +", extra_rhs) else "~ 0 + group_muscle"
  des <- model.matrix(as.formula(f_str), data = cd)
  colnames(des) <- sub("^group_muscle", "", colnames(des))

  v1 <- voom(dge, des, plot = FALSE)
  c1 <- duplicateCorrelation(v1, des, block = cd$mouse_id)
  v2 <- voom(dge, des, plot = FALSE, block = cd$mouse_id, correlation = c1$consensus.correlation)
  c2 <- duplicateCorrelation(v2, des, block = cd$mouse_id)
  fit <- lmFit(v2, des, block = cd$mouse_id, correlation = c2$consensus.correlation)

  cm <- makeContrasts(
    R21_vs_11 = (0.5 * (JGT02_100_GA + JGT02_400_GA) - 0.5 * (JGT02_100_SO + JGT02_400_SO)) -
                (0.5 * (JGT03_100_GA + JGT03_400_GA) - 0.5 * (JGT03_100_SO + JGT03_400_SO)),
    R11_vs_12 = (0.5 * (JGT03_100_GA + JGT03_400_GA) - 0.5 * (JGT03_100_SO + JGT03_400_SO)) -
                (0.5 * (JGT04_100_GA + JGT04_400_GA) - 0.5 * (JGT04_100_SO + JGT04_400_SO)),
    levels = des
  )
  fit_c <- eBayes(contrasts.fit(fit, cm), robust = robust_eb)
  tt <- topTable(fit_c, coef = c(1, 2), number = Inf, sort.by = "none")
  tt$raw_gene_id <- rownames(tt)
  tt$mgi_symbol  <- unname(mgi_lookup[tt$raw_gene_id])
  ceb <- tt["Cebpb", ]
  n05 <- sum(tt$adj.P.Val < 0.05)
  n10 <- sum(tt$adj.P.Val < 0.10)
  sig_genes <- tt$mgi_symbol[tt$adj.P.Val < 0.05]

  cat(sprintf("[voom] %-38s | mice=%2d | corr=%+.4f | FDR<.05=%4d (<.10=%4d) | Cebpb F=%6.2f p=%.2e FDR=%.4g (21v11=%+.3f, 11v12=%+.3f)\n",
              model_id, length(unique(cd$mouse_id)), c2$consensus.correlation, n05, n10,
              ceb$F, ceb$P.Value, ceb$adj.P.Val, ceb$R21_vs_11, ceb$R11_vs_12))

  list(
    meta = list(
      model_id = model_id,
      framework = "paired_voom_duplicateCorrelation",
      scope = scope_label,
      formula = f_str,
      n_mice = as.integer(length(unique(cd$mouse_id))),
      n_libraries = as.integer(nrow(cd)),
      n_genes = as.integer(nrow(tt)),
      consensus_correlation = round(as.numeric(c2$consensus.correlation), 4),
      n_fdr05 = as.integer(n05),
      n_fdr10 = as.integer(n10),
      min_fdr = as.numeric(min(tt$adj.P.Val)),
      cebpb = list(
        F_stat = round(as.numeric(ceb$F), 4),
        p_val = as.numeric(ceb$P.Value),
        bh_fdr = as.numeric(ceb$adj.P.Val),
        logFC_21_vs_11 = round(as.numeric(ceb$R21_vs_11), 4),
        logFC_11_vs_12 = round(as.numeric(ceb$R11_vs_12), 4)
      ),
      top5_genes = head(tt$mgi_symbol[order(tt$P.Value)], 5),
      surviving_fdr05_genes = if (n05 <= 30) sig_genes[order(tt$P.Value[tt$adj.P.Val < 0.05])] else head(sig_genes[order(tt$P.Value[tt$adj.P.Val < 0.05])], 20)
    ),
    table = tt
  )
}

run_diff_model <- function(model_id, scope_label, m_idx, extra_rhs = "", robust_eb = FALSE) {
  md <- droplevels(mmeta[m_idx, ])
  f_str <- if (nzchar(extra_rhs)) paste("~ 0 + group +", extra_rhs) else "~ 0 + group"
  des <- model.matrix(as.formula(f_str), data = md)
  colnames(des) <- sub("^group", "", colnames(des))

  fit <- lmFit(diff_mat[, m_idx, drop = FALSE], des)
  cm <- makeContrasts(
    R21_vs_11 = 0.5 * (JGT02_100 + JGT02_400) - 0.5 * (JGT03_100 + JGT03_400),
    R11_vs_12 = 0.5 * (JGT03_100 + JGT03_400) - 0.5 * (JGT04_100 + JGT04_400),
    levels = des
  )
  fit_c <- eBayes(contrasts.fit(fit, cm), trend = TRUE, robust = robust_eb)
  tt <- topTable(fit_c, coef = c(1, 2), number = Inf, sort.by = "none")
  tt$raw_gene_id <- rownames(tt)
  tt$mgi_symbol  <- unname(mgi_lookup[tt$raw_gene_id])
  ceb <- tt["Cebpb", ]
  n05 <- sum(tt$adj.P.Val < 0.05)
  n10 <- sum(tt$adj.P.Val < 0.10)
  sig_genes <- tt$mgi_symbol[tt$adj.P.Val < 0.05]

  cat(sprintf("[diff] %-38s | mice=%2d |              | FDR<.05=%4d (<.10=%4d) | Cebpb F=%6.2f p=%.2e FDR=%.4g (21v11=%+.3f, 11v12=%+.3f)\n",
              model_id, length(m_idx), n05, n10,
              ceb$F, ceb$P.Value, ceb$adj.P.Val, ceb$R21_vs_11, ceb$R11_vs_12))

  list(
    meta = list(
      model_id = model_id,
      framework = "within_mouse_GA_minus_SO_limma_trend",
      scope = scope_label,
      formula = f_str,
      n_mice = as.integer(length(m_idx)),
      n_libraries = as.integer(2L * length(m_idx)),
      n_genes = as.integer(nrow(tt)),
      consensus_correlation = NULL,
      n_fdr05 = as.integer(n05),
      n_fdr10 = as.integer(n10),
      min_fdr = as.numeric(min(tt$adj.P.Val)),
      cebpb = list(
        F_stat = round(as.numeric(ceb$F), 4),
        p_val = as.numeric(ceb$P.Value),
        bh_fdr = as.numeric(ceb$adj.P.Val),
        logFC_21_vs_11 = round(as.numeric(ceb$R21_vs_11), 4),
        logFC_11_vs_12 = round(as.numeric(ceb$R11_vs_12), 4)
      ),
      top5_genes = head(tt$mgi_symbol[order(tt$P.Value)], 5),
      surviving_fdr05_genes = if (n05 <= 30) sig_genes[order(tt$P.Value[tt$adj.P.Val < 0.05])] else head(sig_genes[order(tt$P.Value[tt$adj.P.Val < 0.05])], 20)
    ),
    table = tt
  )
}

# Index sets
jgt_arms <- c("JGT02_100", "JGT02_400", "JGT03_100", "JGT03_400", "JGT04_100", "JGT04_400")
lib_all9     <- 1:86
lib_all9_qc3 <- which(!(coldata$mouse_code %in% c("3-1", "3-5", "4-1")))
lib_all9_qc4 <- which(!(coldata$mouse_code %in% c("2-4", "3-1", "3-5", "4-1")))
lib_6jgt     <- which(coldata$group %in% jgt_arms)
lib_6jgt_qc3 <- which(coldata$group %in% jgt_arms & !(coldata$mouse_code %in% c("3-1", "3-5", "4-1")))

m_all9     <- 1:43
m_all9_qc3 <- which(!(mmeta$mouse_code %in% c("3-1", "3-5", "4-1")))
m_all9_qc4 <- which(!(mmeta$mouse_code %in% c("2-4", "3-1", "3-5", "4-1")))
m_6jgt     <- which(mmeta$group %in% jgt_arms)
m_6jgt_qc3 <- which(mmeta$group %in% jgt_arms & !(mmeta$mouse_code %in% c("3-1", "3-5", "4-1")))

cat("\n================ PAIRED VOOM + DUPLICATECORRELATION MODELS ================\n")
v_res <- list()
v_res[["voom_9arm_M0_naive"]]               <- run_voom_model("voom_9arm_M0_naive", "all_9_arms", lib_all9, "")
v_res[["voom_9arm_M1_QC3"]]                 <- run_voom_model("voom_9arm_M1_QC3", "all_9_arms", lib_all9_qc3, "")
v_res[["voom_9arm_M1_QC4"]]                 <- run_voom_model("voom_9arm_M1_QC4", "all_9_arms", lib_all9_qc4, "")
v_res[["voom_9arm_M2_QC4_ClockMouse_S44"]]  <- run_voom_model("voom_9arm_M2_QC4_ClockMouse_S44", "all_9_arms", lib_all9_qc4, "clock_m_GA + clock_m_SO + so_batch_s44")
v_res[["voom_9arm_M2_QC4_ClockGA_S44"]]     <- run_voom_model("voom_9arm_M2_QC4_ClockGA_S44", "all_9_arms", lib_all9_qc4, "clock_ga_GA + clock_ga_SO + so_batch_s44")
v_res[["voom_9arm_M2_QC3_ClockMouse_S44"]]  <- run_voom_model("voom_9arm_M2_QC3_ClockMouse_S44", "all_9_arms", lib_all9_qc3, "clock_m_GA + clock_m_SO + so_batch_s44")

v_res[["voom_6jgt_M0_naive"]]               <- run_voom_model("voom_6jgt_M0_naive", "6_JGT_arms_G3_G8", lib_6jgt, "")
v_res[["voom_6jgt_M1_QC3"]]                 <- run_voom_model("voom_6jgt_M1_QC3", "6_JGT_arms_G3_G8", lib_6jgt_qc3, "")
v_res[["voom_6jgt_M2a_QC3_S44_only"]]       <- run_voom_model("voom_6jgt_M2a_QC3_S44_only", "6_JGT_arms_G3_G8", lib_6jgt_qc3, "so_batch_s44")
v_res[["voom_6jgt_M2b_QC3_ClockMouse_only"]]<- run_voom_model("voom_6jgt_M2b_QC3_ClockMouse_only", "6_JGT_arms_G3_G8", lib_6jgt_qc3, "clock_m_GA + clock_m_SO")
v_res[["voom_6jgt_M2_QC3_ClockMouse_S44"]]  <- run_voom_model("voom_6jgt_M2_QC3_ClockMouse_S44", "6_JGT_arms_G3_G8", lib_6jgt_qc3, "clock_m_GA + clock_m_SO + so_batch_s44")
v_res[["voom_6jgt_M2_QC3_ClockGA_S44"]]     <- run_voom_model("voom_6jgt_M2_QC3_ClockGA_S44", "6_JGT_arms_G3_G8", lib_6jgt_qc3, "clock_ga_GA + clock_ga_SO + so_batch_s44")

cat("\n================ WITHIN-MOUSE GA-SO LIMMA-TREND MODELS ================\n")
d_res <- list()
d_res[["diff_9arm_M0_naive"]]               <- run_diff_model("diff_9arm_M0_naive", "all_9_arms", m_all9, "")
d_res[["diff_9arm_M1_QC3"]]                 <- run_diff_model("diff_9arm_M1_QC3", "all_9_arms", m_all9_qc3, "")
d_res[["diff_9arm_M1_QC4"]]                 <- run_diff_model("diff_9arm_M1_QC4", "all_9_arms", m_all9_qc4, "")
d_res[["diff_9arm_M2a_QC4_S44_only"]]       <- run_diff_model("diff_9arm_M2a_QC4_S44_only", "all_9_arms", m_all9_qc4, "post_s44")
d_res[["diff_9arm_M2b_QC4_ClockMouse_only"]]<- run_diff_model("diff_9arm_M2b_QC4_ClockMouse_only", "all_9_arms", m_all9_qc4, "clock_mouse_avg")
d_res[["diff_9arm_M2_QC4_ClockMouse_S44"]]  <- run_diff_model("diff_9arm_M2_QC4_ClockMouse_S44", "all_9_arms", m_all9_qc4, "clock_mouse_avg + post_s44")
d_res[["diff_9arm_M2_QC4_ClockGA_S44"]]     <- run_diff_model("diff_9arm_M2_QC4_ClockGA_S44", "all_9_arms", m_all9_qc4, "clock_ga + post_s44")
d_res[["diff_9arm_M2_QC3_ClockMouse_S44"]]  <- run_diff_model("diff_9arm_M2_QC3_ClockMouse_S44", "all_9_arms", m_all9_qc3, "clock_mouse_avg + post_s44")

d_res[["diff_6jgt_M0_naive"]]               <- run_diff_model("diff_6jgt_M0_naive", "6_JGT_arms_G3_G8", m_6jgt, "")
d_res[["diff_6jgt_M1_QC3"]]                 <- run_diff_model("diff_6jgt_M1_QC3", "6_JGT_arms_G3_G8", m_6jgt_qc3, "")
d_res[["diff_6jgt_M2a_QC3_S44_only"]]       <- run_diff_model("diff_6jgt_M2a_QC3_S44_only", "6_JGT_arms_G3_G8", m_6jgt_qc3, "post_s44")
d_res[["diff_6jgt_M2b_QC3_ClockMouse_only"]]<- run_diff_model("diff_6jgt_M2b_QC3_ClockMouse_only", "6_JGT_arms_G3_G8", m_6jgt_qc3, "clock_mouse_avg")
d_res[["diff_6jgt_M2_QC3_ClockMouse_S44"]]  <- run_diff_model("diff_6jgt_M2_QC3_ClockMouse_S44", "6_JGT_arms_G3_G8", m_6jgt_qc3, "clock_mouse_avg + post_s44")
d_res[["diff_6jgt_M2_QC3_ClockGA_S44"]]     <- run_diff_model("diff_6jgt_M2_QC3_ClockGA_S44", "6_JGT_arms_G3_G8", m_6jgt_qc3, "clock_ga + post_s44")
d_res[["diff_6jgt_M2_QC3_ClockMouse_S44_TechPC1"]] <- run_diff_model("diff_6jgt_M2_QC3_ClockMouse_S44_TechPC1", "6_JGT_arms_G3_G8", m_6jgt_qc3, "clock_mouse_avg + post_s44 + so_tech_pc1")

# Verify M0 exact reproduction of v1.0 479 / 452 / 381!
v0_sig <- v_res[["voom_9arm_M0_naive"]]$table$adj.P.Val < 0.05
d0_sig <- d_res[["diff_9arm_M0_naive"]]$table$adj.P.Val < 0.05
ov_m0  <- sum(v0_sig & d0_sig)
rho_m0 <- cor(v_res[["voom_9arm_M0_naive"]]$table$F, d_res[["diff_9arm_M0_naive"]]$table$F, method = "spearman")
cat(sprintf("\n[01b] M0 Exact v1.0 Verification: voom=%d (ref 479), diff=%d (ref 452), overlap=%d (ref 381), F_rho=%.4f (ref 0.9747)\n",
            sum(v0_sig), sum(d0_sig), ov_m0, rho_m0))
stopifnot(sum(v0_sig) == 479L, sum(d0_sig) == 452L, ov_m0 == 381L)

# Check dual-model overlap after adjustment!
ov_9arm_m2 <- sum(v_res[["voom_9arm_M2_QC4_ClockMouse_S44"]]$table$adj.P.Val < 0.05 &
                  d_res[["diff_9arm_M2_QC4_ClockMouse_S44"]]$table$adj.P.Val < 0.05)
ov_6jgt_m2 <- sum(v_res[["voom_6jgt_M2_QC3_ClockMouse_S44"]]$table$adj.P.Val < 0.05 &
                  d_res[["diff_6jgt_M2_QC3_ClockMouse_S44"]]$table$adj.P.Val < 0.05)
ov_6jgt_m2_ga <- sum(v_res[["voom_6jgt_M2_QC3_ClockGA_S44"]]$table$adj.P.Val < 0.05 &
                     d_res[["diff_6jgt_M2_QC3_ClockGA_S44"]]$table$adj.P.Val < 0.05)

# Build combined gene-level table tracking all 381 naive genes + all post-adjustment top 50 genes
v0_t <- v_res[["voom_9arm_M0_naive"]]$table
d0_t <- d_res[["diff_9arm_M0_naive"]]$table
v1_9 <- v_res[["voom_9arm_M1_QC4"]]$table
v2_9 <- v_res[["voom_9arm_M2_QC4_ClockMouse_S44"]]$table
d2_9 <- d_res[["diff_9arm_M2_QC4_ClockMouse_S44"]]$table
v0_6 <- v_res[["voom_6jgt_M0_naive"]]$table
v1_6 <- v_res[["voom_6jgt_M1_QC3"]]$table
v2_6 <- v_res[["voom_6jgt_M2_QC3_ClockMouse_S44"]]$table
v2_6_ga <- v_res[["voom_6jgt_M2_QC3_ClockGA_S44"]]$table
d2_6 <- d_res[["diff_6jgt_M2_QC3_ClockMouse_S44"]]$table

genes_union <- unique(c(
  "Cebpb",
  v0_t$raw_gene_id[v0_sig & d0_sig],
  head(v2_9$raw_gene_id[order(v2_9$P.Value)], 50),
  head(v2_6$raw_gene_id[order(v2_6$P.Value)], 50),
  head(d2_6$raw_gene_id[order(d2_6$P.Value)], 50)
))

top_df <- data.frame(
  raw_gene_id = genes_union,
  mgi_symbol = unname(mgi_lookup[genes_union]),
  in_naive_381 = (v0_t[genes_union, "adj.P.Val"] < 0.05) & (d0_t[genes_union, "adj.P.Val"] < 0.05),
  voom9_M0_F = v0_t[genes_union, "F"],
  voom9_M0_p = v0_t[genes_union, "P.Value"],
  voom9_M0_fdr = v0_t[genes_union, "adj.P.Val"],
  voom9_M0_21v11 = v0_t[genes_union, "R21_vs_11"],
  voom9_M0_11v12 = v0_t[genes_union, "R11_vs_12"],
  voom9_M1_QC4_F = v1_9[genes_union, "F"],
  voom9_M1_QC4_fdr = v1_9[genes_union, "adj.P.Val"],
  voom9_M2_ClockMouse_S44_F = v2_9[genes_union, "F"],
  voom9_M2_ClockMouse_S44_p = v2_9[genes_union, "P.Value"],
  voom9_M2_ClockMouse_S44_fdr = v2_9[genes_union, "adj.P.Val"],
  voom9_M2_ClockMouse_S44_21v11 = v2_9[genes_union, "R21_vs_11"],
  voom9_M2_ClockMouse_S44_11v12 = v2_9[genes_union, "R11_vs_12"],
  diff9_M2_ClockMouse_S44_F = d2_9[genes_union, "F"],
  diff9_M2_ClockMouse_S44_fdr = d2_9[genes_union, "adj.P.Val"],
  voom6_M0_F = v0_6[genes_union, "F"],
  voom6_M0_fdr = v0_6[genes_union, "adj.P.Val"],
  voom6_M1_QC3_F = v1_6[genes_union, "F"],
  voom6_M1_QC3_fdr = v1_6[genes_union, "adj.P.Val"],
  voom6_M2_ClockMouse_S44_F = v2_6[genes_union, "F"],
  voom6_M2_ClockMouse_S44_p = v2_6[genes_union, "P.Value"],
  voom6_M2_ClockMouse_S44_fdr = v2_6[genes_union, "adj.P.Val"],
  voom6_M2_ClockMouse_S44_21v11 = v2_6[genes_union, "R21_vs_11"],
  voom6_M2_ClockMouse_S44_11v12 = v2_6[genes_union, "R11_vs_12"],
  voom6_M2_ClockGA_S44_F = v2_6_ga[genes_union, "F"],
  voom6_M2_ClockGA_S44_fdr = v2_6_ga[genes_union, "adj.P.Val"],
  diff6_M2_ClockMouse_S44_F = d2_6[genes_union, "F"],
  diff6_M2_ClockMouse_S44_p = d2_6[genes_union, "P.Value"],
  diff6_M2_ClockMouse_S44_fdr = d2_6[genes_union, "adj.P.Val"],
  stringsAsFactors = FALSE
)
top_df <- top_df[order(top_df$voom6_M2_ClockMouse_S44_p), ]

out_tsv <- file.path(out_dir, "gse227495_post_adjustment_top_genes.tsv")
fwrite(top_df, out_tsv, sep = "\t", na = "NA")
cat(sprintf("[01b] Wrote %d tracked genes to %s\n", nrow(top_df), out_tsv))

summary_out <- list(
  dataset = "GSE227495",
  n_expressed_genes = 15328L,
  clock6_genes = clock6,
  clock6_pc1_var_pct = list(
    GA = round(100 * pca_clk_ga$sdev[1]^2 / sum(pca_clk_ga$sdev^2), 2),
    SO = round(100 * pca_clk_so$sdev[1]^2 / sum(pca_clk_so$sdev^2), 2)
  ),
  s44_soleus_batch_definition = "muscle == SO & mouse_seq >= 18 (S4-4..S9-5, n=26 vs S1-1..S4-3, n=17)",
  excluded_outliers = list(
    jgt3_mice = c("M_3-1 (G3-1 necrosis)", "M_3-5 (S3-5 necrosis)", "M_4-1 (S4-1 fast-twitch mislabeling)"),
    all4_mice = c("M_2-4 (S2-4 DEX macrophage infiltration)", "M_3-1 (G3-1 necrosis)", "M_3-5 (S3-5 necrosis)", "M_4-1 (S4-1 fast-twitch mislabeling)")
  ),
  dual_model_overlap_counts = list(
    naive_9arm_M0_overlap = as.integer(ov_m0),
    naive_9arm_M0_F_spearman_rho = round(as.numeric(rho_m0), 4),
    post_adj_9arm_M2_ClockMouse_S44_overlap = as.integer(ov_9arm_m2),
    post_adj_6jgt_M2_ClockMouse_S44_overlap = as.integer(ov_6jgt_m2),
    post_adj_6jgt_M2_ClockGA_S44_overlap = as.integer(ov_6jgt_m2_ga)
  ),
  paired_voom_models = lapply(v_res, `[[`, "meta"),
  within_mouse_diff_models = lapply(d_res, `[[`, "meta")
)

out_json <- file.path(out_dir, "gse227495_post_adjustment_limma_summary.json")
write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE, na = "null")
cat(sprintf("[01b] Wrote summary JSON to %s\n", out_json))
