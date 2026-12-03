#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(limma)
  library(data.table)
  library(jsonlite)
})

root <- Sys.getenv("SHAOYAO_DATA_ROOT", unset = ".")
out_dir <- file.path(root, "gate_report/manuscript/verification_data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ecm19 <- read.delim(file.path(root, "figures_tables/Fig3_backing_ecm_ortholog_reversal.tsv"), check.names = FALSE)$gene_symbol

# ---- 1. GSE31243 (n=20 paired children, RMA & GCRMA) ----
sm_lines <- readLines(gzfile(file.path(root, "phase1b/data/GSE31243_series_matrix.txt.gz")), warn = FALSE)
parse_tab <- function(prefix) {
  idx <- which(startsWith(sm_lines, prefix))
  lapply(idx, function(i) gsub('^"|"$', "", strsplit(sm_lines[i], "\t", fixed = TRUE)[[1]][-1]))
}
gsms <- parse_tab("!Sample_geo_accession")[[1]]
chars_list <- parse_tab("!Sample_characteristics_ch1")
ext_c <- function(key) {
  out <- rep(NA_character_, length(gsms))
  for (rv in chars_list) {
    hit <- startsWith(tolower(rv), paste0(tolower(key), ":"))
    if (any(hit)) out[hit] <- trimws(sub("^[^:]+:", "", rv[hit]))
  }
  out
}
meta <- data.frame(
  subject_id = ext_c("subject"),
  disease = ifelse(grepl("cerebral|cp", tolower(ext_c("disease"))), "CP", "TD"),
  muscle = ifelse(grepl("gracilis", tolower(ext_c("muscle"))), "GR", "ST"),
  gender = ext_c("gender"),
  age = as.numeric(ext_c("age")),
  stringsAsFactors = FALSE
)
meta$sample_col <- paste0(ifelse(meta$disease == "TD", "N", "C"), meta$subject_id, meta$muscle)

# GPL571 probe -> single gene symbol
gpl_lines <- readLines(gzfile(file.path(root, "phase1b/data/GPL571.annot.gz")), warn = FALSE)
t0 <- which(gpl_lines == "!platform_table_begin")[1]
t1 <- which(gpl_lines == "!platform_table_end")[1]
gpl <- fread(text = paste(gpl_lines[(t0+1):(t1-1)], collapse = "\n"), data.table = FALSE, quote = "")
gpl_single <- gpl[gpl$`Gene symbol` != "" & !grepl("///", gpl$`Gene symbol`, fixed = TRUE), c("ID", "Gene symbol")]
gpl_single$sym <- toupper(trimws(gpl_single$`Gene symbol`))
gpl_single$sym[gpl_single$sym == "CTGF"] <- "CCN2"

score_31243 <- function(mat_path) {
  dt <- fread(mat_path, data.table = FALSE, check.names = FALSE)
  mat <- log2(as.matrix(dt[, -1]))
  rownames(mat) <- as.character(dt[[1]])
  # Select highest-mean single-gene probe per gene in ecm19
  gmat <- sapply(ecm19, function(sym) {
    ps <- intersect(gpl_single$ID[gpl_single$sym == sym], rownames(mat))
    if (length(ps) == 1) return(mat[ps, ])
    means <- rowMeans(mat[ps, , drop = FALSE])
    mat[ps[which.max(means)], ]
  })
  # Mean across 19 genes per sample, then average GR & ST per subject
  samp_score <- rowMeans(gmat)
  subjs <- unique(meta$subject_id)
  sdf <- data.frame(
    subject_id = subjs,
    disease = factor(vapply(subjs, function(s) meta$disease[which(meta$subject_id == s)[1]], character(1)), levels = c("TD", "CP")),
    age = vapply(subjs, function(s) meta$age[which(meta$subject_id == s)[1]], numeric(1)),
    gender = factor(vapply(subjs, function(s) meta$gender[which(meta$subject_id == s)[1]], character(1))),
    score = vapply(subjs, function(s) mean(samp_score[meta$subject_id == s]), numeric(1))
  )
  f_un <- lm(score ~ disease, data = sdf)
  f_ad <- lm(score ~ disease + age + gender, data = sdf)
  ci_un <- confint(f_un)["diseaseCP", ]
  ci_ad <- confint(f_ad)["diseaseCP", ]
  list(
    unadj = list(est = unname(coef(f_un)["diseaseCP"]), ci95 = unname(ci_un), p = summary(f_un)$coefficients["diseaseCP", 4]),
    agesex = list(est = unname(coef(f_ad)["diseaseCP"]), ci95 = unname(ci_ad), p = summary(f_ad)$coefficients["diseaseCP", 4])
  )
}

cp_rma   <- score_31243(file.path(root, "phase1b/data/GSE31243_RMA.txt.gz"))
cp_gcrma <- score_31243(file.path(root, "phase1b/data/GSE31243_GCRMA.txt.gz"))
cat(sprintf("GSE31243 RMA unadj: %.4f [%.4f, %.4f] p=%.4g | age+sex: %.4f [%.4f, %.4f] p=%.4g\n",
            cp_rma$unadj$est, cp_rma$unadj$ci95[1], cp_rma$unadj$ci95[2], cp_rma$unadj$p,
            cp_rma$agesex$est, cp_rma$agesex$ci95[1], cp_rma$agesex$ci95[2], cp_rma$agesex$p))
cat(sprintf("GSE31243 GCRMA unadj: %.4f [%.4f, %.4f] p=%.4g | age+sex: %.4f [%.4f, %.4f] p=%.4g\n",
            cp_gcrma$unadj$est, cp_gcrma$unadj$ci95[1], cp_gcrma$unadj$ci95[2], cp_gcrma$unadj$p,
            cp_gcrma$agesex$est, cp_gcrma$agesex$ci95[1], cp_gcrma$agesex$ci95[2], cp_gcrma$agesex$p))

# ---- 2. GSE21497 (n=10 paired adult acute SCI, Day 5 vs Day 2) ----
# Read the exact expression matrix created by 08_adult_sci_muscle_gse21497.py or parse series_matrix directly
mat214_p <- file.path(root, "phase2_probes/data/adult_sci_muscle/GSE21497_series_matrix.txt.gz")
gpl570_p <- file.path(root, "phase2_probes/data/adult_sci_muscle/GPL570.annot.gz")
lines214 <- readLines(gzfile(mat214_p), warn = FALSE)
titles214 <- gsub('^"|"$', "", strsplit(lines214[startsWith(lines214, "!Sample_title")][1], "\t", fixed = TRUE)[[1]][-1])
b0 <- which(lines214 == "!series_matrix_table_begin")[1]
b1 <- which(lines214 == "!series_matrix_table_end")[1]
dt214 <- fread(text = paste(lines214[(b0+1):(b1-1)], collapse = "\n"), data.table = FALSE, quote = "\"")
mat214 <- log2(as.matrix(dt214[, -1]) + 1)
rownames(mat214) <- as.character(dt214[[1]])

g570_lines <- readLines(gzfile(gpl570_p), warn = FALSE)
p0 <- which(g570_lines == "!platform_table_begin")[1]
p1 <- which(g570_lines == "!platform_table_end")[1]
g570 <- fread(text = paste(g570_lines[(p0+1):(p1-1)], collapse = "\n"), data.table = FALSE, quote = "")
g570_s <- g570[g570$`Gene symbol` != "" & !grepl("///", g570$`Gene symbol`, fixed = TRUE), c("ID", "Gene symbol")]
g570_s$sym <- toupper(trimws(g570_s$`Gene symbol`))
g570_s$sym[g570_s$sym == "CTGF"] <- "CCN2"

# Collapse highest-mean probe per gene, then quantile normalize gene matrix
all_syms <- unique(g570_s$sym[g570_s$ID %in% rownames(mat214)])
# Fast mean collapse by highest mean probe
rm_vec <- rowMeans(mat214, na.rm = TRUE)
g570_m <- g570_s[g570_s$ID %in% rownames(mat214), ]
g570_m$rm <- rm_vec[g570_m$ID]
g570_m <- g570_m[order(g570_m$sym, -g570_m$rm), ]
g570_top <- g570_m[!duplicated(g570_m$sym), ]
gene_mat214 <- normalizeBetweenArrays(mat214[g570_top$ID, , drop = FALSE], method = "quantile")
rownames(gene_mat214) <- g570_top$sym

stopifnot(all(ecm19 %in% rownames(gene_mat214)))
sci_scores <- colMeans(gene_mat214[ecm19, , drop = FALSE])
day_vec <- ifelse(grepl("day5", tolower(titles214)), "D5", "D2")
subj_id <- sub("-.*", "", titles214)
cat("Parsed days:", paste(day_vec, collapse=","), "\n")
cat("Parsed subjs:", paste(subj_id, collapse=","), "\n")

u_subjs <- unique(subj_id)
diffs_sci <- vapply(u_subjs, function(s) {
  sci_scores[which(subj_id == s & day_vec == "D5")[1]] - sci_scores[which(subj_id == s & day_vec == "D2")[1]]
}, numeric(1))
tt_sci <- t.test(diffs_sci)
cat(sprintf("GSE21497 19-gene D5-D2 paired: %.4f [%.4f, %.4f], p=%.4g\n",
            mean(diffs_sci), tt_sci$conf.int[1], tt_sci$conf.int[2], tt_sci$p.value))

out <- list(
  gse31243_rma = cp_rma,
  gse31243_gcrma = cp_gcrma,
  gse21497_sci = list(est = mean(diffs_sci), ci95 = unname(tt_sci$conf.int), p = tt_sci$p.value, n_subjects = length(diffs_sci))
)
write_json(out, file.path(out_dir, "human_19gene_ecm_verified.json"), auto_unbox = TRUE, pretty = TRUE)
cat("[DONE] Wrote human_19gene_ecm_verified.json\n")
