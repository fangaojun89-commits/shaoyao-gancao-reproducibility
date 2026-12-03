#!/usr/bin/env Rscript
# 03_score_513_transcriptomes.R
# Cross-lineage transcriptomic scoring & DE/CAMERA across PC12 (162), C2C12 (192 union / 183 S2 / 186 +C_veh), HepG2 (168):
#   - edgeR::filterByExpr + calcNormFactors + cpm(..., log=TRUE, prior.count=2)
#   - Label-independent highest-mean-logCPM symbol collapse
#   - PROGENy (Human top-500) & DoRothEA (A/B) via decoupleR::run_ulm(..., center=FALSE)
#   - Cross-check PC12 PROGENy scores against v50_PROGENy_scores_126.tsv
#   - limma-voom DE (37 stress/polarity markers + genome-wide logFC matrix for C2C12 concordance)
#   - limma::camera on ReactomePathways.gmt (R-HSA-2022090, R-HSA-380994, R-HSA-9648895, R-HSA-9755511, R-HSA-3700989, R-HSA-170834, etc.)

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(progeny)
  library(decoupleR)
})

options(stringsAsFactors = FALSE)

base_dir <- file.path(Sys.getenv("SHAOYAO_DATA_ROOT", unset = "."), "phase1a")
proc_dir <- file.path(base_dir, "data", "processed")
res_dir  <- file.path(base_dir, "data", "resources")
out_dir  <- file.path(proc_dir, "transcriptome_scores")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

wtsv <- function(x, p) fwrite(x, p, sep = "\t", quote = FALSE, na = "NA")

# ------------------------------------------------------------------------------
# 1. Build Reference Networks (PROGENy top-500, DoRothEA hs/mm/rat A/B, Reactome)
# ------------------------------------------------------------------------------
cat("[03] Building PROGENy, DoRothEA, and Reactome reference sets...\n")

pro_mat <- progeny::getModel("Human", top = 500)
pro_idx <- which(pro_mat != 0, arr.ind = TRUE)
pro_net <- data.frame(
  source = colnames(pro_mat)[pro_idx[, 2]],
  target = rownames(pro_mat)[pro_idx[, 1]],
  mor    = as.numeric(pro_mat[pro_idx])
)
pro_net <- unique(pro_net)

load(file.path(res_dir, "dorothea_hs.rda"))
load(file.path(res_dir, "dorothea_mm.rda"))

dor_hs_ab <- unique(as.data.frame(dorothea_hs[dorothea_hs$confidence %in% c("A", "B"), c("tf", "target", "mor")]))
colnames(dor_hs_ab) <- c("source", "target", "mor")

dor_mm_ab <- unique(as.data.frame(dorothea_mm[dorothea_mm$confidence %in% c("A", "B"), c("tf", "target", "mor")]))
colnames(dor_mm_ab) <- c("source", "target", "mor")

ortho_hmr <- fread(file.path(proc_dir, "ncbi_human_mouse_rat_one_to_one.tsv"))
ortho_hm  <- fread(file.path(proc_dir, "ncbi_human_mouse_one_to_one.tsv"))

# Rat DoRothEA A/B via 1:1 human->rat orthology
h2r <- setNames(ortho_hmr$rat_symbol, ortho_hmr$human_symbol)
dor_rt_ab <- dor_hs_ab
dor_rt_ab$source <- unname(h2r[dor_rt_ab$source])
dor_rt_ab$target <- unname(h2r[dor_rt_ab$target])
dor_rt_ab <- dor_rt_ab[!is.na(dor_rt_ab$source) & !is.na(dor_rt_ab$target), ]
# Keep unique (source, target) deterministically
dor_rt_ab <- dor_rt_ab[!duplicated(dor_rt_ab[, c("source", "target")]), ]

# Parse ReactomePathways.gmt
gmt_lines <- readLines(file.path(res_dir, "ReactomePathways.gmt"), warn = FALSE)
reactome_sets <- list()
reactome_names <- character()
for (ln in gmt_lines) {
  parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
  if (length(parts) >= 3L) {
    tid <- parts[2]
    reactome_names[tid] <- parts[1]
    reactome_sets[[tid]] <- unique(parts[3:length(parts)])
  }
}
cat(sprintf("[03] PROGENy edges=%d; DoRothEA hs=%d, mm=%d, rt=%d; Reactome pathways=%d\n",
            nrow(pro_net), nrow(dor_hs_ab), nrow(dor_mm_ab), nrow(dor_rt_ab), length(reactome_sets)))

# 37 Cross-species stress & polarity marker genes (human symbols + mouse symbols + rat symbols)
markers_df <- data.frame(
  human_symbol = c(
    "TP53", "CDKN1A", "MDM2", "GADD45A",
    "ATF4", "DDIT3", "CHAC1", "TRIB3", "ASNS", "SESN2",
    "TSC22D3", "FKBP5", "DDIT4",
    "NFKB1", "NFKB2", "RELA", "NFKBIA",
    "NFE2L2", "HMOX1", "NQO1", "GCLC", "GCLM", "TXNRD1",
    "TGFB1", "TGFB2", "COL1A1", "COL1A2", "COL3A1", "COL5A1", "FN1", "ACTA2",
    "KCNQ2", "KCNQ3", "KCNQ5", "KCNA3",
    "TRIM63", "FBXO32"
  ),
  mouse_symbol = c(
    "Trp53", "Cdkn1a", "Mdm2", "Gadd45a",
    "Atf4", "Ddit3", "Chac1", "Trib3", "Asns", "Sesn2",
    "Tsc22d3", "Fkbp5", "Ddit4",
    "Nfkb1", "Nfkb2", "Rela", "Nfkbia",
    "Nfe2l2", "Hmox1", "Nqo1", "Gclc", "Gclm", "Txnrd1",
    "Tgfb1", "Tgfb2", "Col1a1", "Col1a2", "Col3a1", "Col5a1", "Fn1", "Acta2",
    "Kcnq2", "Kcnq3", "Kcnq5", "Kcna3",
    "Trim63", "Fbxo32"
  ),
  rat_symbol = c(
    "Tp53", "Cdkn1a", "Mdm2", "Gadd45a",
    "Atf4", "Ddit3", "Chac1", "Trib3", "Asns", "Sesn2",
    "Tsc22d3", "Fkbp5", "Ddit4",
    "Nfkb1", "Nfkb2", "Rela", "Nfkbia",
    "Nfe2l2", "Hmox1", "Nqo1", "Gclc", "Gclm", "Txnrd1",
    "Tgfb1", "Tgfb2", "Col1a1", "Col1a2", "Col3a1", "Col5a1", "Fn1", "Acta2",
    "Kcnq2", "Kcnq3", "Kcnq5", "Kcna3",
    "Trim63", "Fbxo32"
  )
)

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------
collapse_by_symbol <- function(expr_mat, raw_ids, symbols) {
  keep <- which(!is.na(symbols) & nzchar(symbols) & symbols != "NA")
  ord <- order(symbols[keep], -rowMeans(expr_mat[keep, , drop = FALSE]), raw_ids[keep])
  keep <- keep[ord]
  ix <- keep[!duplicated(symbols[keep])]
  mat <- expr_mat[ix, , drop = FALSE]
  rownames(mat) <- symbols[ix]
  list(index = ix, expr = mat)
}

compute_ulm_scores <- function(expr_mat, net, minsize) {
  terms <- sort(unique(net$source))
  net_f <- net[net$target %in% rownames(expr_mat) & net$mor != 0, ]
  cnt <- table(factor(net_f$source, levels = terms))
  elig <- terms[cnt >= minsize]
  net_f <- net_f[net_f$source %in% elig, ]
  res <- decoupleR::run_ulm(expr_mat, net_f, .source = "source", .target = "target", .mor = "mor",
                            minsize = minsize, center = FALSE)
  scores <- matrix(NA_real_, nrow = length(elig), ncol = ncol(expr_mat),
                   dimnames = list(elig, colnames(expr_mat)))
  scores[cbind(match(res$source, elig), match(res$condition, colnames(expr_mat)))] <- res$score
  stopifnot(all(is.finite(scores)))
  # Verify 1st score matches OLS t-stat within 1e-8
  w <- numeric(nrow(expr_mat)); names(w) <- rownames(expr_mat)
  f1 <- net_f[net_f$source == elig[1], ]
  w[f1$target] <- f1$mor
  direct_t <- summary(lm(expr_mat[, 1] ~ w))$coefficients[2, "t value"]
  stopifnot(isTRUE(all.equal(unname(scores[1, 1]), unname(direct_t), tolerance = 1e-8)))
  scores
}

run_contrast_programs_and_genes <- function(lineage, ledger, counts_mat, raw_ids, human_syms, native_syms,
                                            dor_net, native_marker_col, contrasts_spec) {
  cat(sprintf("[%s] Filtering & normalizing (%d genes x %d samples)...\n", lineage, nrow(counts_mat), ncol(counts_mat)))
  stopifnot(identical(colnames(counts_mat), ledger$gsm))

  grp_factor <- factor(make.names(ledger$group))
  has_batch <- length(unique(ledger$batch)) > 1L
  if (has_batch) {
    # Note: group names already encode Batch for controls, whereas JGW05/06 and JGE07/08 span batches
    batch_factor <- factor(ledger$batch)
    design <- model.matrix(~ 0 + grp_factor + batch_factor)
    # Check full rank; if collinear (e.g. controls unique to batch), drop redundant cols cleanly via QR or ~ 0 + grp
    if (qr(design)$rank < ncol(design)) {
      # Use ~ 0 + group_batch or ~ 0 + group (since contrasts pair within-batch controls or adjust explicitly)
      design <- model.matrix(~ 0 + grp_factor)
    }
  } else {
    design <- model.matrix(~ 0 + grp_factor)
  }
  colnames(design) <- sub("^grp_factor", "", colnames(design))

  dge <- DGEList(counts = counts_mat)
  keep <- filterByExpr(dge, group = grp_factor)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)
  logcpm <- cpm(dge, log = TRUE, prior.count = 2)
  raw_f <- raw_ids[keep]
  h_f <- human_syms[keep]
  n_f <- native_syms[keep]

  col_hu <- collapse_by_symbol(logcpm, raw_f, h_f)
  col_na <- collapse_by_symbol(logcpm, raw_f, n_f)

  cat(sprintf("[%s] Retained %d genes -> %d human symbols, %d native symbols.\n",
              lineage, nrow(logcpm), nrow(col_hu$expr), nrow(col_na$expr)))

  pro_scores <- compute_ulm_scores(col_hu$expr, pro_net, 50L)
  dor_scores <- compute_ulm_scores(col_na$expr, dor_net, 5L)

  wtsv(data.frame(term_id = rownames(pro_scores), pro_scores, check.names = FALSE),
       file.path(out_dir, sprintf("%s_PROGENy_scores.tsv", lineage)))
  wtsv(data.frame(term_id = rownames(dor_scores), dor_scores, check.names = FALSE),
       file.path(out_dir, sprintf("%s_DoRothEA_scores.tsv", lineage)))

  # Export 37 marker genes logCPM (keyed by human_symbol so cross-lineage is uniform)
  m_map <- setNames(markers_df$human_symbol, markers_df[[native_marker_col]])
  m_present <- intersect(names(m_map), rownames(col_na$expr))
  m_mat <- col_na$expr[m_present, , drop = FALSE]
  rownames(m_mat) <- unname(m_map[m_present])
  wtsv(data.frame(human_symbol = rownames(m_mat), m_mat, check.names = FALSE),
       file.path(out_dir, sprintf("%s_marker_genes_logCPM.tsv", lineage)))

  # Build contrast matrix using make.names group levels
  # For C2C12/HepG2 where JGW05/06 or JGE07/08 span batches, build a batch-aware design where group_batch is modeled
  # by splitting cross-batch groups or using fixed batch on treated + controls where estimable!
  # Actually, let's build ~ 0 + grp_batch_factor where each (group, batch) cell is a level,
  # then compute equal-weighted contrast across batches if a group spans 2 batches!
  gb_str <- paste0(make.names(ledger$group), "__B", ledger$batch)
  gb_fac <- factor(gb_str)
  des_gb <- model.matrix(~ 0 + gb_fac)
  colnames(des_gb) <- sub("^gb_fac", "", colnames(des_gb))

  c_list <- list()
  c_meta <- list()
  for (cname in names(contrasts_spec)) {
    sp <- contrasts_spec[[cname]]
    # sp has list(pos_groups, neg_groups, contrast_type, run_camera)
    # Match (group, batch) cells belonging to pos_groups and neg_groups
    # If batch_match is specified, restrict to that batch; otherwise weight each prep-level equally or match batch!
    vec <- numeric(ncol(des_gb))
    names(vec) <- colnames(des_gb)

    if (!is.null(sp$pos_cells) && !is.null(sp$neg_cells)) {
      p_cells <- intersect(sp$pos_cells, colnames(des_gb))
      n_cells <- intersect(sp$neg_cells, colnames(des_gb))
      if (length(p_cells) == 0 || length(n_cells) == 0) next
      vec[p_cells] <- 1 / length(p_cells)
      vec[n_cells] <- -1 / length(n_cells)
    } else {
      next
    }
    c_list[[cname]] <- vec
    c_meta[[cname]] <- sp
  }
  cmat <- do.call(cbind, c_list)

  # 1) Program-level fits (PROGENy & DoRothEA)
  fit_prog <- function(scores, coll_name) {
    fit <- eBayes(contrasts.fit(lmFit(scores, des_gb), cmat), robust = TRUE, trend = FALSE)
    res <- rbindlist(lapply(seq_len(ncol(cmat)), function(j) {
      tt <- topTable(fit, coef = j, number = Inf, sort.by = "none", confint = TRUE)
      data.table(
        lineage = lineage,
        collection = coll_name,
        contrast_id = colnames(cmat)[j],
        contrast_type = c_meta[[colnames(cmat)[j]]]$contrast_type,
        term_id = rownames(tt),
        estimate = tt$logFC,
        se = (tt$CI.R - tt$CI.L) / (2 * qt(0.975, df = fit$df.total)),
        t_stat = tt$t,
        p_val = tt$P.Value,
        bh_q_within_contrast = tt$adj.P.Val,
        df = fit$df.total
      )
    }))
    res
  }

  prog_de <- rbind(fit_prog(pro_scores, "PROGENy"), fit_prog(dor_scores, "DoRothEA"))
  wtsv(prog_de, file.path(out_dir, sprintf("%s_program_DE.tsv", lineage)))

  # 2) Gene-level limma-voom fit (for 37 marker genes + genome-wide logFC matrix)
  v_na <- voom(dge[col_na$index, ], des_gb, plot = FALSE)
  rownames(v_na$E) <- rownames(col_na$expr)
  if (!is.null(v_na$weights)) rownames(v_na$weights) <- rownames(col_na$expr)
  fit_g <- eBayes(contrasts.fit(lmFit(v_na, des_gb), cmat), robust = TRUE)

  # Extract 37 markers DE
  m_sub <- intersect(rownames(m_mat), unname(m_map[rownames(v_na$E)]))
  native_keep <- intersect(names(m_map), rownames(v_na$E))
  gene_de <- rbindlist(lapply(seq_len(ncol(cmat)), function(j) {
    tt <- topTable(fit_g, coef = j, number = Inf, sort.by = "none")
    sub <- tt[native_keep, , drop = FALSE]
    data.table(
      lineage = lineage,
      contrast_id = colnames(cmat)[j],
      contrast_type = c_meta[[colnames(cmat)[j]]]$contrast_type,
      native_symbol = rownames(sub),
      human_symbol = unname(m_map[rownames(sub)]),
      logFC = sub$logFC,
      AveExpr = sub$AveExpr,
      t_stat = sub$t,
      p_val = sub$P.Value,
      bh_q_genome = sub$adj.P.Val
    )
  }))
  wtsv(gene_de, file.path(out_dir, sprintf("%s_marker_gene_DE.tsv", lineage)))

  # For C2C12 (and all lineages), export full genome-wide logFC matrix for L3_vs_Vehicle & controls
  vs_veh_cols <- names(c_meta)[vapply(c_meta, function(x) x$contrast_type %in% c("L3_vs_Vehicle", "Control_vs_Vehicle"), logical(1))]
  if (length(vs_veh_cols) > 0) {
    lfc_mat <- fit_g$coefficients[, vs_veh_cols, drop = FALSE]
    wtsv(data.table(native_symbol = rownames(lfc_mat), as.data.table(lfc_mat)),
         file.path(out_dir, sprintf("%s_vs_vehicle_gene_logFC.tsv.gz", lineage)))
  }

  # 3) Reactome CAMERA on human-collapsed voom object for contrasts flagged run_camera=TRUE
  v_hu <- voom(dge[col_hu$index, ], des_gb, plot = FALSE)
  rownames(v_hu$E) <- rownames(col_hu$expr)
  if (!is.null(v_hu$weights)) rownames(v_hu$weights) <- rownames(col_hu$expr)

  idx_all <- lapply(reactome_sets, function(g) which(rownames(v_hu$E) %in% g))
  elig <- lengths(idx_all) >= 10L & lengths(idx_all) <= 500L
  idx_elig <- idx_all[elig]

  cam_cols <- names(c_meta)[vapply(c_meta, function(x) isTRUE(x$run_camera), logical(1))]
  cat(sprintf("[%s] Running Reactome CAMERA (%d eligible sets) across %d contrasts...\n",
              lineage, length(idx_elig), length(cam_cols)))
  cam_res <- rbindlist(lapply(cam_cols, function(cid) {
    a <- camera(v_hu, index = idx_elig, design = des_gb, contrast = cmat[, cid],
                inter.gene.cor = 0.01, use.ranks = FALSE, sort = FALSE)
    data.table(
      lineage = lineage,
      contrast_id = cid,
      contrast_type = c_meta[[cid]]$contrast_type,
      term_id = rownames(a),
      term_name = unname(reactome_names[rownames(a)]),
      NGenes = a$NGenes,
      Direction = a$Direction,
      PValue = a$PValue,
      FDR = a$FDR
    )
  }))
  wtsv(cam_res, file.path(out_dir, sprintf("%s_Reactome_camera.tsv.gz", lineage)))

  list(pro_scores = pro_scores, dor_scores = dor_scores)
}

# ------------------------------------------------------------------------------
# Helper to build batch-matched contrast specs
# ------------------------------------------------------------------------------
make_prep_contrasts <- function(ledger, veh_by_batch) {
  specs <- list()
  preps <- unique(ledger$preparation[ledger$is_jgt_treated])
  for (p in preps) {
    sub <- ledger[ledger$preparation == p, ]
    batches <- unique(sub$batch)
    # L3 vs batch-matched vehicle (equal weight across batches if prep spans 2 batches)
    l3_cells <- unique(paste0(make.names(sub$group[sub$ordinal_level == "L3"]), "__B", sub$batch[sub$ordinal_level == "L3"]))
    l1_cells <- unique(paste0(make.names(sub$group[sub$ordinal_level == "L1"]), "__B", sub$batch[sub$ordinal_level == "L1"]))
    l2_cells <- unique(paste0(make.names(sub$group[sub$ordinal_level == "L2"]), "__B", sub$batch[sub$ordinal_level == "L2"]))

    veh_l3 <- unlist(lapply(unique(sub$batch[sub$ordinal_level == "L3"]), function(b) veh_by_batch[[b]]))
    if (length(veh_l3) > 0 && length(l3_cells) > 0) {
      specs[[paste0(p, "_L3_vs_Veh")]] <- list(
        pos_cells = l3_cells, neg_cells = unique(veh_l3),
        contrast_type = "L3_vs_Vehicle", run_camera = TRUE
      )
    }
    veh_l2 <- unlist(lapply(unique(sub$batch[sub$ordinal_level == "L2"]), function(b) veh_by_batch[[b]]))
    if (length(veh_l2) > 0 && length(l2_cells) > 0) {
      specs[[paste0(p, "_L2_vs_Veh")]] <- list(
        pos_cells = l2_cells, neg_cells = unique(veh_l2),
        contrast_type = "L2_vs_Vehicle", run_camera = (p %in% c("JGW03", "JGE03", "JGE04", "JGE08"))
      )
    }
    veh_l1 <- unlist(lapply(unique(sub$batch[sub$ordinal_level == "L1"]), function(b) veh_by_batch[[b]]))
    if (length(veh_l1) > 0 && length(l1_cells) > 0) {
      specs[[paste0(p, "_L1_vs_Veh")]] <- list(
        pos_cells = l1_cells, neg_cells = unique(veh_l1),
        contrast_type = "L1_vs_Vehicle", run_camera = (p %in% c("JGW03", "JGE03"))
      )
    }
    # Within-prep dose contrasts (only across batches that have both levels)
    common_b_31 <- intersect(sub$batch[sub$ordinal_level == "L3"], sub$batch[sub$ordinal_level == "L1"])
    if (length(common_b_31) > 0) {
      specs[[paste0(p, "_L3_vs_L1")]] <- list(
        pos_cells = paste0(p, "_L3__B", common_b_31),
        neg_cells = paste0(p, "_L1__B", common_b_31),
        contrast_type = "L3_vs_L1", run_camera = (p %in% c("JGW03", "JGE04", "JGE08"))
      )
    }
    common_b_32 <- intersect(sub$batch[sub$ordinal_level == "L3"], sub$batch[sub$ordinal_level == "L2"])
    if (length(common_b_32) > 0) {
      specs[[paste0(p, "_L3_vs_L2")]] <- list(
        pos_cells = paste0(p, "_L3__B", common_b_32),
        neg_cells = paste0(p, "_L2__B", common_b_32),
        contrast_type = "L3_vs_L2", run_camera = (p %in% c("JGE08", "JGW03"))
      )
    }
  }
  specs
}

# ==============================================================================
# 2. PC12 (162 samples)
# ==============================================================================
pc_led <- fread(file.path(proc_dir, "PC12_sample_ledger.tsv"))
pc_cnt_dt <- fread(file.path(proc_dir, "PC12_expected_counts.tsv.gz"))
pc_ids <- pc_cnt_dt$gene_id
pc_mat <- as.matrix(pc_cnt_dt[, -1, with = FALSE])
rownames(pc_mat) <- pc_ids

pc_ann <- fread(file.path(res_dir, "jgw03_inputs", "GSE289929", "gene_annotation.tsv"))
pc_ann <- pc_ann[match(pc_ids, pc_ann$raw_gene_id), ]
stopifnot(identical(pc_ann$raw_gene_id, pc_ids))

pc_specs <- make_prep_contrasts(pc_led, list(A = "Vehicle__BA"))
for (ctrl in c("Resveratrol", "Amifostine", "Duloxetine", "Aspirin")) {
  pc_specs[[paste0(ctrl, "_vs_Veh")]] <- list(
    pos_cells = paste0(ctrl, "__BA"), neg_cells = "Vehicle__BA",
    contrast_type = "Control_vs_Vehicle", run_camera = (ctrl == "Resveratrol")
  )
}
pc_res <- run_contrast_programs_and_genes(
  "PC12", pc_led, pc_mat, pc_ids, pc_ann$human_symbol, pc_ann$gene_symbol,
  dor_rt_ab, "rat_symbol", pc_specs
)

# Cross-check PC12 PROGENy against v50_PROGENy_scores_126.tsv
v50_pro <- fread(file.path(res_dir, "v50_PROGENy_scores_126.tsv"))
ov_gsms <- intersect(colnames(v50_pro)[-1], colnames(pc_res$pro_scores))
v50_m <- as.matrix(v50_pro[, ..ov_gsms])
rownames(v50_m) <- v50_pro$term_id
new_m <- pc_res$pro_scores[rownames(v50_m), ov_gsms]
pc12_cor <- cor(as.vector(v50_m), as.vector(new_m))
cat(sprintf("[PC12 Cross-Check] 126-sample PROGENy Pearson r vs v50_PROGENy_scores_126.tsv = %.6f\n", pc12_cor))
stopifnot(pc12_cor > 0.99)

# ==============================================================================
# 3. C2C12 (192 union; 183 S2; 186 +BatchC_Veh)
# ==============================================================================
c2_led <- fread(file.path(proc_dir, "C2C12_sample_ledger.tsv"))
c2_cnt_dt <- fread(file.path(proc_dir, "C2C12_expected_counts.tsv.gz"))
c2_ids <- c2_cnt_dt$mouse_symbol
c2_mat <- as.matrix(c2_cnt_dt[, -1, with = FALSE])
rownames(c2_mat) <- c2_ids

m2h <- setNames(ortho_hm$human_symbol, ortho_hm$mouse_symbol)
c2_hu <- unname(m2h[c2_ids])

# Batch-matched 0.02% DMSO vehicles (note BatchC vehicle is in GSE295069!)
c2_veh_map <- list(
  A = "BatchA_Vehicle_GSE297726__BA",
  B = "BatchB_Vehicle_GSE297726__BB",
  C = "BatchC_Vehicle_GSE295069__BC",
  D = "BatchD_Vehicle_GSE297726__BD"
)
c2_specs <- make_prep_contrasts(c2_led, c2_veh_map)
# Add JGW03 sensitivity vs GSE227494 same-series 0.1% DMSO
c2_specs[["JGW03_L3_vs_Veh227494"]] <- list(
  pos_cells = "JGW03_L3__BA", neg_cells = "BatchA_Vehicle_GSE227494__BA",
  contrast_type = "Sensitivity_vs_Veh", run_camera = TRUE
)
# Add pooled L3 (500 ug/mL) vs pooled batch-matched DMSO across all 16 preps
all_l3_cells <- unique(paste0(make.names(c2_led$group[c2_led$is_jgt_treated & c2_led$ordinal_level == "L3"]),
                              "__B", c2_led$batch[c2_led$is_jgt_treated & c2_led$ordinal_level == "L3"]))
c2_specs[["ALL16_500_vs_Veh"]] <- list(
  pos_cells = all_l3_cells, neg_cells = unname(unlist(c2_veh_map)),
  contrast_type = "Pooled_L3_vs_Vehicle", run_camera = TRUE
)
# Add all 6 Layout-10 positive controls vs BatchD 0.02% DMSO
for (ctrl in c("Dexamethasone", "Celecoxib", "Resveratrol", "Arachidonic_acid", "Calcitriol", "Palmitic_acid")) {
  c2_specs[[paste0(ctrl, "_vs_BatchD_Veh")]] <- list(
    pos_cells = paste0(ctrl, "__BD"), neg_cells = "BatchD_Vehicle_GSE297726__BD",
    contrast_type = "Control_vs_Vehicle", run_camera = TRUE
  )
}

c2_res <- run_contrast_programs_and_genes(
  "C2C12", c2_led, c2_mat, c2_ids, c2_hu, c2_ids,
  dor_mm_ab, "mouse_symbol", c2_specs
)

# ==============================================================================
# 4. HepG2 (168 samples)
# ==============================================================================
hp_led <- fread(file.path(proc_dir, "HepG2_sample_ledger.tsv"))
hp_cnt_dt <- fread(file.path(proc_dir, "HepG2_expected_counts.tsv.gz"))
hp_ids <- hp_cnt_dt$gene_id
hp_mat <- as.matrix(hp_cnt_dt[, -1, with = FALSE])
rownames(hp_mat) <- hp_ids

hp_ann <- fread(file.path(res_dir, "jgw03_inputs", "GSE299063", "gene_annotation.tsv"))
hp_ann <- hp_ann[match(hp_ids, hp_ann$raw_gene_id), ]
stopifnot(identical(hp_ann$raw_gene_id, hp_ids))

hp_veh_map <- list(
  A = "BatchA_Vehicle__BA",
  B = "BatchB_Vehicle__BB",
  C = "BatchC_Vehicle__BC"
)
hp_specs <- make_prep_contrasts(hp_led, hp_veh_map)
all_hp_l3 <- unique(paste0(make.names(hp_led$group[hp_led$is_jgt_treated & hp_led$ordinal_level == "L3"]),
                           "__B", hp_led$batch[hp_led$is_jgt_treated & hp_led$ordinal_level == "L3"]))
hp_specs[["ALL16_500_vs_Veh"]] <- list(
  pos_cells = all_hp_l3, neg_cells = unname(unlist(hp_veh_map)),
  contrast_type = "Pooled_L3_vs_Vehicle", run_camera = TRUE
)
# Layout 1 controls
hp_specs[["TSA_vs_Veh"]] <- list(
  pos_cells = c("TSA__BA", "TSA__BC"), neg_cells = c("BatchA_Vehicle__BA", "BatchC_Vehicle__BC"),
  contrast_type = "Control_vs_Vehicle", run_camera = FALSE
)
hp_specs[["Wortmannin_vs_Veh"]] <- list(
  pos_cells = "Wortmannin__BA", neg_cells = "BatchA_Vehicle__BA",
  contrast_type = "Control_vs_Vehicle", run_camera = FALSE
)
hp_specs[["Vorinostat_vs_Veh"]] <- list(
  pos_cells = "Vorinostat__BA", neg_cells = "BatchA_Vehicle__BA",
  contrast_type = "Control_vs_Vehicle", run_camera = FALSE
)

hp_res <- run_contrast_programs_and_genes(
  "HepG2", hp_led, hp_mat, hp_ids, hp_ann$human_symbol, hp_ann$human_symbol,
  dor_hs_ab, "human_symbol", hp_specs
)

cat("[03_score_513_transcriptomes] Completed all 3 lineages successfully.\n")
