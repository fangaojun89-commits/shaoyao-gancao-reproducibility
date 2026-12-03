#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(jsonlite)
})

root <- Sys.getenv("SHAOYAO_DATA_ROOT", unset = ".")
out_dir <- file.path(root, "gate_report/manuscript/verification_data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load GSE227495 exactly as in 01_gse227495_mixed_model.R
rcm_path <- file.path(root, "phase1b/data/GSE227495_JGT_RCM_mouse.txt.gz")
sm_path  <- file.path(root, "phase1b/data/GSE227495_series_matrix.txt.gz")
all_limma <- read.delim(file.path(root, "phase1b/outputs/gse227495_all_genes_limma.tsv"), check.names = FALSE)
ecm19_tab <- read.delim(file.path(root, "figures_tables/Fig3_backing_ecm_ortholog_reversal.tsv"), check.names = FALSE)
ecm19_human <- ecm19_tab$gene_symbol
ecm19_mouse <- ecm19_tab$mgi_symbol

raw_df <- read.table(gzfile(rcm_path), header = TRUE, sep = "", check.names = FALSE, stringsAsFactors = FALSE, row.names = 1, quote = "")
raw_mat <- as.matrix(raw_df); storage.mode(raw_mat) <- "double"

sm_lines <- readLines(gzfile(sm_path), warn = FALSE)
parse_sm_row <- function(prefix) {
  idx <- which(startsWith(sm_lines, prefix))
  lapply(idx, function(i) gsub('^"|"$', "", strsplit(sm_lines[i], "\t", fixed = TRUE)[[1]][-1]))
}
titles <- parse_sm_row("!Sample_title")[[1]]
map_group <- function(t_str) {
  if (grepl("non-treat", t_str, fixed = TRUE)) return("NonTreat")
  if (grepl("vehicle\\(DEX\\)", t_str)) return("DEX")
  if (grepl("JGT02_100", t_str, fixed = TRUE)) return("JGT02_100")
  if (grepl("JGT02_400", t_str, fixed = TRUE)) return("JGT02_400")
  if (grepl("JGT03_100", t_str, fixed = TRUE)) return("JGT03_100")
  if (grepl("JGT03_400", t_str, fixed = TRUE)) return("JGT03_400")
  if (grepl("JGT04_100", t_str, fixed = TRUE)) return("JGT04_100")
  if (grepl("JGT04_400", t_str, fixed = TRUE)) return("JGT04_400")
  if (grepl("resveratrol_200", t_str, fixed = TRUE)) return("Resv_200")
  stop(paste("Unknown group:", t_str))
}

meta <- data.frame(
  col_id = colnames(raw_mat),
  title = titles,
  tissue = ifelse(startsWith(colnames(raw_mat), "G"), "GA", "SO"),
  mouse_id = paste0("M_", substring(colnames(raw_mat), 2)),
  arm = vapply(titles, map_group, character(1)),
  stringsAsFactors = FALSE
)
print(table(meta$arm, meta$tissue))

y <- DGEList(counts = raw_mat)
keep <- rownames(y) %in% all_limma$raw_gene_id
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")

# Model 1: Paired voom + duplicateCorrelation (2 rounds)
meta$gm <- factor(paste0(meta$arm, "_", meta$tissue))
design1 <- model.matrix(~ 0 + gm, data = meta)
colnames(design1) <- sub("^gm", "", colnames(design1))
v1 <- voom(y, design1, plot = FALSE)
cor1 <- duplicateCorrelation(v1, design1, block = meta$mouse_id)$consensus.correlation
v1 <- voom(y, design1, plot = FALSE, block = meta$mouse_id, correlation = cor1)
cor1 <- duplicateCorrelation(v1, design1, block = meta$mouse_id)$consensus.correlation
fit1 <- lmFit(v1, design1, block = meta$mouse_id, correlation = cor1)
cm1 <- makeContrasts(
  R21_vs_11 = 0.5*((JGT02_100_GA - JGT02_100_SO) + (JGT02_400_GA - JGT02_400_SO)) -
              0.5*((JGT03_100_GA - JGT03_100_SO) + (JGT03_400_GA - JGT03_400_SO)),
  R11_vs_12 = 0.5*((JGT03_100_GA - JGT03_100_SO) + (JGT03_400_GA - JGT03_400_SO)) -
              0.5*((JGT04_100_GA - JGT04_100_SO) + (JGT04_400_GA - JGT04_400_SO)),
  levels = design1
)
fit1c <- eBayes(contrasts.fit(fit1, cm1))
tt1 <- topTable(fit1c, coef = c("R21_vs_11", "R11_vs_12"), number = Inf, sort.by = "none")

# Model 2: Direct within-mouse GA - SO log2 CPM + limma-trend (n=43 independent mice)
lcpm <- cpm(y, log = TRUE, prior.count = 2)
mice <- unique(meta$mouse_id)
diff_mat <- sapply(mice, function(mid) {
  lcpm[, which(meta$mouse_id == mid & meta$tissue == "GA")] -
  lcpm[, which(meta$mouse_id == mid & meta$tissue == "SO")]
})
colnames(diff_mat) <- mice
mouse_arm <- factor(vapply(mice, function(mid) meta$arm[which(meta$mouse_id == mid)[1]], character(1)))
design2 <- model.matrix(~ 0 + mouse_arm)
colnames(design2) <- sub("^mouse_arm", "", colnames(design2))
fit2 <- lmFit(diff_mat, design2)
cm2 <- makeContrasts(
  R21_vs_11 = 0.5*(JGT02_100 + JGT02_400) - 0.5*(JGT03_100 + JGT03_400),
  R11_vs_12 = 0.5*(JGT03_100 + JGT03_400) - 0.5*(JGT04_100 + JGT04_400),
  levels = design2
)
fit2c <- eBayes(contrasts.fit(fit2, cm2), trend = TRUE)
tt2 <- topTable(fit2c, coef = c("R21_vs_11", "R11_vs_12"), number = Inf, sort.by = "none")

n_sig1 <- sum(tt1$adj.P.Val < 0.05)
n_sig2 <- sum(tt2$adj.P.Val < 0.05)
n_both <- sum(tt1$adj.P.Val < 0.05 & tt2$adj.P.Val < 0.05)
rho_f  <- cor(tt1$F, tt2$F, method = "spearman")
cat(sprintf("DUAL MODEL VERIFIED: Model1=%d, Model2=%d, Both=%d, Spearman(F)=%.4f\n", n_sig1, n_sig2, n_both, rho_f))

dual_df <- data.frame(
  raw_gene_id = rownames(tt1),
  mgi_symbol = all_limma$mgi_symbol[match(rownames(tt1), all_limma$raw_gene_id)],
  F_voom_paired = tt1$F,
  fdr_voom_paired = tt1$adj.P.Val,
  R21_vs_11_logFC = tt1$R21_vs_11,
  R11_vs_12_logFC = tt1$R11_vs_12,
  F_mouse_diff = tt2$F,
  fdr_mouse_diff = tt2$adj.P.Val,
  sig_class = ifelse(tt1$adj.P.Val < 0.05 & tt2$adj.P.Val < 0.05, "Both",
              ifelse(tt1$adj.P.Val < 0.05 | tt2$adj.P.Val < 0.05, "One", "Neither"))
)
write.table(dual_df, file.path(out_dir, "gse227495_dual_model_interaction.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
top_row <- dual_df[which.min(dual_df$fdr_voom_paired), ]
print(top_row)

cebpb_id <- dual_df$raw_gene_id[which(dual_df$mgi_symbol == "Cebpb")[1]]
cebpb_df <- data.frame(
  mouse_id = mice,
  arm = as.character(mouse_arm),
  ratio = ifelse(grepl("JGT02", mouse_arm), "2:1", ifelse(grepl("JGT03", mouse_arm), "1:1", ifelse(grepl("JGT04", mouse_arm), "1:2", as.character(mouse_arm)))),
  dose_mg_kg = ifelse(grepl("_100", mouse_arm), 100, ifelse(grepl("_400", mouse_arm), 400, NA)),
  ga_minus_so_log2cpm = as.numeric(diff_mat[cebpb_id, ])
)
write.table(cebpb_df, file.path(out_dir, "gse227495_cebpb_mouse_diffs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 2. Unified 19-gene ECM summary score in GSE227495 (n=43 mice)
ecm_ids <- all_limma$raw_gene_id[match(ecm19_human, all_limma$human_ortholog)]
ecm_so <- vapply(mice, function(mid) mean(lcpm[ecm_ids, which(meta$mouse_id == mid & meta$tissue == "SO")]), numeric(1))
ecm_ga <- vapply(mice, function(mid) mean(lcpm[ecm_ids, which(meta$mouse_id == mid & meta$tissue == "GA")]), numeric(1))
ecm_diff <- ecm_so - ecm_ga

jgt_arms <- c("JGT02_100","JGT02_400","JGT03_100","JGT03_400","JGT04_100","JGT04_400")
eval_mouse_contrast <- function(yvec) {
  fit <- lm(yvec ~ 0 + mouse_arm)
  coefs <- coef(fit); names(coefs) <- sub("^mouse_arm", "", names(coefs))
  w <- setNames(rep(0, length(coefs)), names(coefs))
  w[jgt_arms] <- 1/6; w["DEX"] <- -1
  est <- sum(w * coefs)
  se <- sqrt(as.numeric(t(w) %*% vcov(fit) %*% w))
  df_res <- df.residual(fit)
  pval <- 2 * pt(-abs(est / se), df = df_res)
  ci <- est + c(-1, 1) * qt(0.975, df = df_res) * se
  arm_vars <- tapply(yvec, mouse_arm, var)
  arm_ns   <- tapply(yvec, mouse_arm, length)
  se_het <- sqrt(sum((w^2) * (arm_vars[names(w)] / arm_ns[names(w)])))
  df_het <- (se_het^4) / sum(((w^2 * arm_vars[names(w)] / arm_ns[names(w)])^2) / pmax(arm_ns[names(w)] - 1, 1))
  ci_het <- est + c(-1, 1) * qt(0.975, df = df_het) * se_het
  lomo <- vapply(seq_along(yvec), function(idx) {
    f_i <- lm(yvec[-idx] ~ 0 + mouse_arm[-idx])
    cf_i <- coef(f_i); names(cf_i) <- sub("^mouse_arm\\[-idx\\]", "", names(cf_i))
    sum(w[names(cf_i)] * cf_i)
  }, numeric(1))
  list(est = est, se = se, df = df_res, p = pval, ci95 = ci, het_ci95 = ci_het, lomo_range = range(lomo))
}

res_so <- eval_mouse_contrast(ecm_so)
res_ga <- eval_mouse_contrast(ecm_ga)
res_sg <- eval_mouse_contrast(ecm_diff)
p_adj3 <- p.adjust(c(res_so$p, res_ga$p, res_sg$p), method = "BH")

fit_sg <- lm(ecm_diff ~ 0 + mouse_arm)
V <- vcov(fit_sg); b <- coef(fit_sg); names(b) <- sub("^mouse_arm", "", names(b))
L <- matrix(0, nrow = 2, ncol = length(b), dimnames = list(c("21vs11","11vs12"), names(b)))
L[1, c("JGT02_100","JGT02_400")] <- 0.5; L[1, c("JGT03_100","JGT03_400")] <- -0.5
L[2, c("JGT03_100","JGT03_400")] <- 0.5; L[2, c("JGT04_100","JGT04_400")] <- -0.5
Lb <- L %*% b
F_ratio <- as.numeric(t(Lb) %*% solve(L %*% V %*% t(L)) %*% Lb) / 2
p_ratio <- pf(F_ratio, 2, df.residual(fit_sg), lower.tail = FALSE)
cat(sprintf("Mouse 19-gene SO: %.4f [%.4f, %.4f], het [%.4f, %.4f], LOMO [%.4f, %.4f], adjP=%.4f\n",
            res_so$est, res_so$ci95[1], res_so$ci95[2], res_so$het_ci95[1], res_so$het_ci95[2], res_so$lomo_range[1], res_so$lomo_range[2], p_adj3[1]))
cat(sprintf("Mouse 19-gene GA: %.4f [%.4f, %.4f], adjP=%.4f\n", res_ga$est, res_ga$ci95[1], res_ga$ci95[2], p_adj3[2]))
cat(sprintf("Mouse 19-gene SO-GA: %.4f [%.4f, %.4f], adjP=%.4f; Ratio F(2,34)=%.4f, P=%.4f\n",
            res_sg$est, res_sg$ci95[1], res_sg$ci95[2], p_adj3[3], F_ratio, p_ratio))

# Gene-level table across Mouse SO/GA + GSE31243 (unadj & age+sex) + GSE21497
g312_all <- read.delim(file.path(root, "phase1b/outputs/gse31243_all_genes_limma.tsv"), check.names = FALSE)
g214_all <- read.delim(file.path(root, "phase2_probes/outputs/gse21497_all_genes_limma.tsv"), check.names = FALSE)
gene_summary <- data.frame(
  gene_symbol = ecm19_human,
  mgi_symbol = ecm19_mouse,
  mouse_so_logfc = vapply(ecm_ids, function(gid) eval_mouse_contrast(vapply(mice, function(mid) lcpm[gid, which(meta$mouse_id == mid & meta$tissue == "SO")], numeric(1)))$est, numeric(1)),
  mouse_ga_logfc = vapply(ecm_ids, function(gid) eval_mouse_contrast(vapply(mice, function(mid) lcpm[gid, which(meta$mouse_id == mid & meta$tissue == "GA")], numeric(1)))$est, numeric(1)),
  cp_unadj_logfc = g312_all$cp_vs_td_pooled_logfc[match(ecm19_human, g312_all$gene_symbol)],
  cp_agesex_logfc = if ("cp_vs_td_agesex_logfc" %in% colnames(g312_all)) g312_all$cp_vs_td_agesex_logfc[match(ecm19_human, g312_all$gene_symbol)] else NA_real_,
  sci_d5_vs_d2_logfc = g214_all$logFC[match(ecm19_human, g214_all$gene_symbol)],
  stringsAsFactors = FALSE
)
write.table(gene_summary, file.path(out_dir, "unified_19gene_ecm_gene_level.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Opposite sign count (CP unadj vs Mouse SO):", sum(gene_summary$cp_unadj_logfc * gene_summary$mouse_so_logfc < 0), "/ 19\n")

summary_out <- list(
  dual_model = list(
    n_expressed = nrow(y),
    n_voom_paired_fdr05 = n_sig1,
    n_mouse_diff_fdr05 = n_sig2,
    n_both_fdr05 = n_both,
    f_stat_spearman_rho = rho_f,
    top_gene = as.character(top_row$mgi_symbol),
    top_gene_fdr = as.numeric(top_row$fdr_voom_paired),
    top_gene_21_vs_11 = as.numeric(top_row$R21_vs_11_logFC),
    top_gene_11_vs_12 = as.numeric(top_row$R11_vs_12_logFC)
  ),
  mouse_19gene_ecm = list(
    soleus = res_so,
    gastrocnemius = res_ga,
    soleus_minus_gastrocnemius = res_sg,
    bh_adj_p_3tests = list(soleus = p_adj3[1], gastrocnemius = p_adj3[2], soleus_minus_gastrocnemius = p_adj3[3]),
    ratio_f_2_34 = F_ratio,
    ratio_p = p_ratio,
    opposite_sign_vs_cp_unadj = sum(gene_summary$cp_unadj_logfc * gene_summary$mouse_so_logfc < 0)
  )
)
write_json(summary_out, file.path(out_dir, "dual_model_and_19gene_mouse_verified.json"), auto_unbox = TRUE, pretty = TRUE)
cat("[DONE] Verified R outputs saved.\n")
