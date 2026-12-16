#!/usr/bin/env Rscript
# 02a_extract_cell_extra_nrf2_markers.R
# Extracts OSGIN1 (and additional canonical NRF2 targets: SRXN1, SQSTM1, SLC7A11, FTH1, FTL)
# log2-CPM expression across PC12 (162), C2C12 (192), and HepG2 (168) using the exact
# edgeR::filterByExpr + TMM + cpm(..., log=TRUE, prior.count=2) pipeline of 03_score_513_transcriptomes.R,
# verified to < 1e-9 max absolute error against existing *_marker_genes_logCPM.tsv.

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
})

root_dir <- Sys.getenv("SHAOYAO_DATA_ROOT", unset = ".")
proc_dir <- file.path(root_dir, "phase1a", "data", "processed")
res_dir  <- file.path(root_dir, "phase1a", "data", "resources")
sco_dir  <- file.path(proc_dir, "transcriptome_scores")
out_dir  <- file.path(root_dir, "gate_report", "v1_1_reanalysis", "omics", "outputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ortho_hm <- fread(file.path(proc_dir, "ncbi_human_mouse_one_to_one.tsv"))
m2h <- setNames(ortho_hm$human_symbol, ortho_hm$mouse_symbol)

collapse_by_symbol <- function(expr_mat, raw_ids, symbols) {
  keep <- which(!is.na(symbols) & nzchar(symbols) & symbols != "NA")
  ord <- order(symbols[keep], -rowMeans(expr_mat[keep, , drop = FALSE]), raw_ids[keep])
  keep <- keep[ord]
  ix <- keep[!duplicated(symbols[keep])]
  mat <- expr_mat[ix, , drop = FALSE]
  rownames(mat) <- symbols[ix]
  mat
}

extract_lin <- function(lin, cnt_file, led_file, ann_mode) {
  led <- fread(file.path(proc_dir, led_file))
  dt <- fread(file.path(proc_dir, cnt_file))
  raw_ids <- dt[[1]]
  mat <- as.matrix(dt[, -1, with = FALSE])
  rownames(mat) <- raw_ids
  stopifnot(identical(colnames(mat), led$gsm))
  grp_factor <- factor(make.names(led$group))
  dge <- DGEList(counts = mat)
  keep <- filterByExpr(dge, group = grp_factor)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)
  lcpm <- cpm(dge, log = TRUE, prior.count = 2)
  raw_f <- raw_ids[keep]
  if (ann_mode == "PC12") {
    ann <- fread(file.path(res_dir, "jgw03_inputs/GSE289929/gene_annotation.tsv"))
    ann <- ann[match(raw_ids, ann$raw_gene_id), ]
    h_f <- ann$human_symbol[keep]
  } else if (ann_mode == "C2C12") {
    h_f <- unname(m2h[raw_f])
  } else {
    ann <- fread(file.path(res_dir, "jgw03_inputs/GSE299063/gene_annotation.tsv"))
    ann <- ann[match(raw_ids, ann$raw_gene_id), ]
    h_f <- ann$human_symbol[keep]
  }
  col_hu <- collapse_by_symbol(lcpm, raw_f, h_f)
  ref <- fread(file.path(sco_dir, paste0(lin, "_marker_genes_logCPM.tsv")))
  check_g <- intersect(c("NFE2L2", "HMOX1", "NQO1", "TXNRD1", "GCLM"), ref$human_symbol)
  max_err <- max(abs(col_hu[check_g, led$gsm] - as.matrix(ref[match(check_g, ref$human_symbol), -1, with = FALSE])))
  cat(sprintf("[%s] OSGIN1 present=%s, max_err vs marker_genes_logCPM=%.2e\n", lin, "OSGIN1" %in% rownames(col_hu), max_err))
  stopifnot(max_err < 1e-9)
  extra_genes <- intersect(c("OSGIN1", "SRXN1", "SQSTM1", "SLC7A11", "FTH1", "FTL"), rownames(col_hu))
  out <- data.table(lineage = lin, human_symbol = extra_genes, as.data.table(col_hu[extra_genes, , drop = FALSE]))
  fwrite(out, file.path(out_dir, paste0(lin, "_extra_nrf2_markers_logCPM.tsv")), sep = "\t", quote = FALSE)
}

extract_lin("PC12", "PC12_expected_counts.tsv.gz", "PC12_sample_ledger.tsv", "PC12")
extract_lin("C2C12", "C2C12_expected_counts.tsv.gz", "C2C12_sample_ledger.tsv", "C2C12")
extract_lin("HepG2", "HepG2_expected_counts.tsv.gz", "HepG2_sample_ledger.tsv", "HepG2")
