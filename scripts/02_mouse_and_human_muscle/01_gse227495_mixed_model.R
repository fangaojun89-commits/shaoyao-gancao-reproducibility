#!/usr/bin/env Rscript
# Phase 1B Step 01: GSE227495 43-Mouse Paired GA/SO Mixed Model & 4-Family Analysis
# Note: GSE227495 is an in vivo oral hot-water co-extracted extension within
# SuperSeries GSE227496 (alongside GSE227494), NOT an external independent
# replication, and contains NO ethanol or IEM arms.

suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(statmod)
  library(data.table)
  library(jsonlite)
  library(lme4)
  library(lmerTest)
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

# -------------------------------------------------------------------------
# 1. Load GSE227495 counts (space-delimited) & series_matrix metadata
# -------------------------------------------------------------------------
rcm_path <- file.path(data_dir, "GSE227495_JGT_RCM_mouse.txt.gz")
sm_path <- file.path(data_dir, "GSE227495_series_matrix.txt.gz")
stopifnot(file.exists(rcm_path), file.exists(sm_path))

cat("[01] Loading GSE227495_JGT_RCM_mouse.txt.gz (space-delimited)...\n")
raw_counts_df <- read.table(
  gzfile(rcm_path),
  header = TRUE,
  sep = "",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  row.names = 1,
  quote = ""
)
stopifnot(nrow(raw_counts_df) == 42807, ncol(raw_counts_df) == 86)
raw_mat <- as.matrix(raw_counts_df)
storage.mode(raw_mat) <- "double"
stopifnot(!anyNA(raw_mat), min(raw_mat) >= 0)

frac_entries <- sum(raw_mat != floor(raw_mat))
frac_pct <- 100 * frac_entries / length(raw_mat)

# Parse series_matrix
sm_lines <- readLines(gzfile(sm_path), warn = FALSE)
parse_sm_row <- function(prefix) {
  idx <- which(startsWith(sm_lines, prefix))
  lapply(idx, function(i) {
    vals <- strsplit(sm_lines[i], "\t", fixed = TRUE)[[1]][-1]
    gsub('^"|"$', "", vals)
  })
}

gsms <- parse_sm_row("!Sample_geo_accession")[[1]]
titles <- parse_sm_row("!Sample_title")[[1]]
sources <- parse_sm_row("!Sample_source_name_ch1")[[1]]
chars <- parse_sm_row("!Sample_characteristics_ch1")
trts <- trimws(sub("^treatment:\\s*", "", chars[[2]]))

stopifnot(length(gsms) == 86, length(titles) == 86)

col_ids <- colnames(raw_mat)
# Verify 1:1 pairing G{g}-{i} and S{g}-{i}
ga_cols <- col_ids[1:43]
so_cols <- col_ids[44:86]
stopifnot(all(startsWith(ga_cols, "G")), all(startsWith(so_cols, "S")))
stopifnot(identical(substring(ga_cols, 2), substring(so_cols, 2)))

# Map group codes from title/treatment deterministically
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
  stop(paste("Unknown group in title:", t_str))
}

group_vec <- vapply(titles, map_group, character(1))
stopifnot(all(sources %in% c("Gastrocnemius", "Soleus")))
muscle_vec <- ifelse(sources == "Gastrocnemius", "GA", "SO")
mouse_id_vec <- paste0("M_", gsub("-", "_", substring(col_ids, 2)))

# Assert column sample order matches series_matrix titles (muscle G/S and group 1..9)
group_to_num <- c(
  NonTreat = 1L, DEX = 2L,
  JGT02_100 = 3L, JGT02_400 = 4L,
  JGT03_100 = 5L, JGT03_400 = 6L,
  JGT04_100 = 7L, JGT04_400 = 8L,
  Resv_200 = 9L
)
col_g_num <- as.integer(sub("^[GS]([0-9]+)-.*$", "\\1", col_ids))
for (i in seq_along(col_ids)) {
  expected_m <- ifelse(muscle_vec[i] == "GA", "G", "S")
  stopifnot(startsWith(col_ids[i], expected_m))
  stopifnot(identical(col_g_num[i], unname(group_to_num[group_vec[i]])))
}

coldata <- data.frame(
  sample_id = col_ids,
  gsm = gsms,
  title = titles,
  treatment = trts,
  muscle = factor(muscle_vec, levels = c("GA", "SO")),
  group = factor(group_vec, levels = c(
    "NonTreat", "DEX",
    "JGT02_100", "JGT02_400",
    "JGT03_100", "JGT03_400",
    "JGT04_100", "JGT04_400",
    "Resv_200"
  )),
  mouse_id = factor(mouse_id_vec),
  stringsAsFactors = FALSE
)
coldata$group_muscle <- factor(paste0(coldata$group, "_", coldata$muscle))
stopifnot(length(unique(coldata$mouse_id)) == 43, nrow(coldata) == 86)

# -------------------------------------------------------------------------
# 2. Deterministic MGI + HGNC Symbol & Ortholog Resolution
# -------------------------------------------------------------------------
cat("[01] Resolving GRCm38.86 symbols via MGI MRK_List2/MRK_ENSEMBL/HOM + HGNC...\n")
mrk2 <- fread(file.path(data_dir, "MRK_List2.rpt"), sep = "\t", quote = "", data.table = FALSE)
mrk_ens <- fread(file.path(data_dir, "MRK_ENSEMBL.rpt"), sep = "\t", quote = "", header = FALSE, data.table = FALSE)
hom <- fread(file.path(data_dir, "HOM_MouseHumanSequence.rpt"), sep = "\t", quote = "", data.table = FALSE)
hgnc <- fread(file.path(data_dir, "hgnc_complete_set.txt"), sep = "\t", quote = "\"", data.table = FALSE)

mrk_o <- mrk2[mrk2$Status == "O", c("MGI Accession ID", "Marker Symbol", "Marker Type", "Marker Synonyms (pipe-separated)")]
colnames(mrk_o) <- c("mgi_id", "symbol", "marker_type", "synonyms")
mrk_o$is_gene <- mrk_o$marker_type == "Gene"
mrk_o <- mrk_o[order(-mrk_o$is_gene, mrk_o$mgi_id), ]

raw_ids <- rownames(raw_mat)
n_raw <- length(raw_ids)
resolved_mgi_id <- rep(NA_character_, n_raw)
resolved_symbol <- rep(NA_character_, n_raw)
mapping_type <- rep("unmapped", n_raw)

# Step A: Exact case-sensitive match to official MGI Symbol (preferring Marker Type == Gene)
mrk_unique_sym <- mrk_o[!duplicated(mrk_o$symbol), ]
idx_a <- match(raw_ids, mrk_unique_sym$symbol)
hit_a <- !is.na(idx_a)
resolved_mgi_id[hit_a] <- mrk_unique_sym$mgi_id[idx_a[hit_a]]
resolved_symbol[hit_a] <- mrk_unique_sym$symbol[idx_a[hit_a]]
mapping_type[hit_a] <- "exact_mgi_symbol"

# Step B: Unambiguous case-insensitive match for remaining
unmapped_idx <- which(!hit_a)
if (length(unmapped_idx) > 0) {
  lower_tbl <- mrk_o[mrk_o$is_gene, ]
  lower_tbl$sym_low <- tolower(lower_tbl$symbol)
  dup_low <- lower_tbl$sym_low[duplicated(lower_tbl$sym_low)]
  lower_uniq <- lower_tbl[!(lower_tbl$sym_low %in% dup_low), ]
  m_b <- match(tolower(raw_ids[unmapped_idx]), lower_uniq$sym_low)
  ok_b <- !is.na(m_b) & !(lower_uniq$symbol[m_b] %in% resolved_symbol[!is.na(resolved_symbol)])
  if (any(ok_b)) {
    u_ok <- unmapped_idx[ok_b]
    resolved_mgi_id[u_ok] <- lower_uniq$mgi_id[m_b[ok_b]]
    resolved_symbol[u_ok] <- lower_uniq$symbol[m_b[ok_b]]
    mapping_type[u_ok] <- "case_insensitive_mgi_symbol"
  }
}

# Step C: Unambiguous MGI Marker Synonyms (Marker Type == Gene) when target symbol is unoccupied
unmapped_idx <- which(mapping_type == "unmapped")
if (length(unmapped_idx) > 0) {
  gene_syn <- mrk_o[mrk_o$is_gene & !is.na(mrk_o$synonyms) & mrk_o$synonyms != "", ]
  syn_split <- strsplit(gene_syn$synonyms, "|", fixed = TRUE)
  syn_len <- lengths(syn_split)
  syn_df <- data.frame(
    synonym = trimws(unlist(syn_split)),
    mgi_id = rep(gene_syn$mgi_id, syn_len),
    symbol = rep(gene_syn$symbol, syn_len),
    stringsAsFactors = FALSE
  )
  syn_df <- syn_df[syn_df$synonym != "", ]
  # Keep synonyms that map to a single unique official symbol
  syn_df <- syn_df[!duplicated(syn_df[, c("synonym", "symbol")]), ]
  ambig_syn <- unique(syn_df$synonym[duplicated(syn_df$synonym)])
  syn_uniq <- syn_df[!(syn_df$synonym %in% ambig_syn), ]

  occupied <- unique(resolved_symbol[!is.na(resolved_symbol)])
  m_c <- match(raw_ids[unmapped_idx], syn_uniq$synonym)
  ok_c <- !is.na(m_c) & !(syn_uniq$symbol[m_c] %in% occupied)
  if (any(ok_c)) {
    # Ensure two raw_ids don't collide onto the same target symbol
    cand_targets <- syn_uniq$symbol[m_c[ok_c]]
    dup_target <- duplicated(cand_targets) | duplicated(cand_targets, fromLast = TRUE)
    u_ok <- unmapped_idx[ok_c][!dup_target]
    m_ok <- m_c[ok_c][!dup_target]
    resolved_mgi_id[u_ok] <- syn_uniq$mgi_id[m_ok]
    resolved_symbol[u_ok] <- syn_uniq$symbol[m_ok]
    mapping_type[u_ok] <- "mgi_synonym_resolved"
  }
}

# Join MRK_ENSEMBL (V1 = MGI ID, V6 = ENSMUSG...)
ens_sub <- mrk_ens[startsWith(mrk_ens$V6, "ENSMUSG"), c("V1", "V6")]
colnames(ens_sub) <- c("mgi_id", "ensembl_id")
ens_sub <- ens_sub[!duplicated(ens_sub$mgi_id), ]

# Join HOM_MouseHumanSequence
hom_m <- hom[hom$`NCBI Taxon ID` == 10090 & hom$`Mouse MGI ID` != "", c("DB Class Key", "Mouse MGI ID", "Symbol")]
hom_h <- hom[hom$`NCBI Taxon ID` == 9606 & hom$`HGNC ID` != "", c("DB Class Key", "HGNC ID", "Symbol")]
m_cnt <- as.data.frame(table(hom_m$`DB Class Key`), stringsAsFactors = FALSE)
colnames(m_cnt) <- c("db_class_key", "n_mouse")
h_cnt <- as.data.frame(table(hom_h$`DB Class Key`), stringsAsFactors = FALSE)
colnames(h_cnt) <- c("db_class_key", "n_human")

hom_m$db_class_key <- as.character(hom_m$`DB Class Key`)
hom_h$db_class_key <- as.character(hom_h$`DB Class Key`)

# Build 1:1 and multi-ortholog lookup per Mouse MGI ID
hom_joined <- merge(hom_m[, c("db_class_key", "Mouse MGI ID")],
                    hom_h[, c("db_class_key", "HGNC ID", "Symbol")],
                    by = "db_class_key", all.x = TRUE)
hom_joined <- merge(hom_joined, m_cnt, by = "db_class_key", all.x = TRUE)
hom_joined <- merge(hom_joined, h_cnt, by = "db_class_key", all.x = TRUE)
hom_joined$n_human[is.na(hom_joined$n_human)] <- 0L
hom_joined$orthology_type <- ifelse(
  hom_joined$n_human == 0L, "mouse_only",
  ifelse(hom_joined$n_mouse == 1L & hom_joined$n_human == 1L, "1:1",
         ifelse(hom_joined$n_mouse == 1L & hom_joined$n_human > 1L, "1:many",
                ifelse(hom_joined$n_mouse > 1L & hom_joined$n_human == 1L, "many:1", "many:many")))
)
# Keep unique row per Mouse MGI ID (preferring 1:1)
hom_joined$ord <- ifelse(hom_joined$orthology_type == "1:1", 1L, 2L)
hom_joined <- hom_joined[order(hom_joined$`Mouse MGI ID`, hom_joined$ord), ]
hom_uniq <- hom_joined[!duplicated(hom_joined$`Mouse MGI ID`), ]

# Join HGNC complete set
hgnc_sub <- hgnc[, c("hgnc_id", "symbol", "ensembl_gene_id", "entrez_id")]
colnames(hgnc_sub) <- c("human_hgnc_id", "human_ortholog", "human_ensembl_id", "human_entrez_id")

ortho_map <- data.frame(
  raw_gene_id = raw_ids,
  mgi_id = resolved_mgi_id,
  mgi_symbol = ifelse(is.na(resolved_symbol), raw_ids, resolved_symbol),
  mapping_type = mapping_type,
  stringsAsFactors = FALSE
)
ortho_map$ensembl_id <- ens_sub$ensembl_id[match(ortho_map$mgi_id, ens_sub$mgi_id)]
h_idx <- match(ortho_map$mgi_id, hom_uniq$`Mouse MGI ID`)
ortho_map$db_class_key <- hom_uniq$db_class_key[h_idx]
ortho_map$orthology_type <- ifelse(is.na(h_idx), "unmapped", hom_uniq$orthology_type[h_idx])
ortho_map$human_hgnc_id <- hom_uniq$`HGNC ID`[h_idx]

g_idx <- match(ortho_map$human_hgnc_id, hgnc_sub$human_hgnc_id)
ortho_map$human_ortholog <- hgnc_sub$human_ortholog[g_idx]
ortho_map$human_ensembl_id <- hgnc_sub$human_ensembl_id[g_idx]
ortho_map$human_entrez_id <- hgnc_sub$human_entrez_id[g_idx]

ortho_path <- file.path(outputs_dir, "mouse_human_ortholog_map.tsv")
fwrite(ortho_map, ortho_path, sep = "\t", na = "NA")

n_syn_resolved <- sum(ortho_map$mapping_type == "mgi_synonym_resolved")
n_1to1 <- sum(ortho_map$orthology_type == "1:1", na.rm = TRUE)
cat(sprintf("[01] Ortholog map saved: %d total, %d synonym-resolved, %d 1:1 human orthologs\n",
            nrow(ortho_map), n_syn_resolved, n_1to1))

# Verify key legacy symbols resolved
key_check <- ortho_map[ortho_map$raw_gene_id %in% c("Atp5a1", "Ctgf", "Cyr61", "Lepre1", "Rnf165", "Atp5k", "Ppap2a"), ]
cat("[01] Legacy symbol check:\n")
print(key_check[, c("raw_gene_id", "mgi_symbol", "mapping_type", "human_ortholog")])

# -------------------------------------------------------------------------
# 3. TMM + filterByExpr + Two-Pass voom + duplicateCorrelation(block=mouse_id)
# -------------------------------------------------------------------------
design <- model.matrix(~ 0 + group_muscle, data = coldata)
colnames(design) <- sub("^group_muscle", "", colnames(design))

dge <- DGEList(counts = raw_mat, group = coldata$group_muscle)
keep <- filterByExpr(dge, design = design)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
n_genes_kept <- nrow(dge)
cat(sprintf("[01] filterByExpr kept %d / %d genes\n", n_genes_kept, nrow(raw_mat)))

v1 <- voom(dge, design, plot = FALSE)
cor1 <- duplicateCorrelation(v1, design, block = coldata$mouse_id)
v2 <- voom(dge, design, plot = FALSE, block = coldata$mouse_id, correlation = cor1$consensus.correlation)
cor2 <- duplicateCorrelation(v2, design, block = coldata$mouse_id)
corr_unadj <- cor2$consensus.correlation
cat(sprintf("[01] Two-pass consensus.correlation (43 mice) = %.4f\n", corr_unadj))

fit <- lmFit(v2, design, block = coldata$mouse_id, correlation = corr_unadj)

# Build complete contrast matrix (a)-(e)
cm <- makeContrasts(
  # (a) DEX vs NonTreat
  DEX_vs_NonTreat_GA = DEX_GA - NonTreat_GA,
  DEX_vs_NonTreat_SO = DEX_SO - NonTreat_SO,
  DEX_vs_NonTreat_Avg = 0.5 * (DEX_GA + DEX_SO) - 0.5 * (NonTreat_GA + NonTreat_SO),
  DEX_vs_NonTreat_GA_vs_SO = (DEX_GA - NonTreat_GA) - (DEX_SO - NonTreat_SO),

  # (b) JGT02/03/04 (100 & 400 mg/kg) vs DEX in GA and SO + Avg + All
  JGT02_100_vs_DEX_GA = JGT02_100_GA - DEX_GA,
  JGT02_400_vs_DEX_GA = JGT02_400_GA - DEX_GA,
  JGT03_100_vs_DEX_GA = JGT03_100_GA - DEX_GA,
  JGT03_400_vs_DEX_GA = JGT03_400_GA - DEX_GA,
  JGT04_100_vs_DEX_GA = JGT04_100_GA - DEX_GA,
  JGT04_400_vs_DEX_GA = JGT04_400_GA - DEX_GA,

  JGT02_100_vs_DEX_SO = JGT02_100_SO - DEX_SO,
  JGT02_400_vs_DEX_SO = JGT02_400_SO - DEX_SO,
  JGT03_100_vs_DEX_SO = JGT03_100_SO - DEX_SO,
  JGT03_400_vs_DEX_SO = JGT03_400_SO - DEX_SO,
  JGT04_100_vs_DEX_SO = JGT04_100_SO - DEX_SO,
  JGT04_400_vs_DEX_SO = JGT04_400_SO - DEX_SO,

  JGT02_Avg_vs_DEX_GA = 0.5 * (JGT02_100_GA + JGT02_400_GA) - DEX_GA,
  JGT03_Avg_vs_DEX_GA = 0.5 * (JGT03_100_GA + JGT03_400_GA) - DEX_GA,
  JGT04_Avg_vs_DEX_GA = 0.5 * (JGT04_100_GA + JGT04_400_GA) - DEX_GA,
  JGT02_Avg_vs_DEX_SO = 0.5 * (JGT02_100_SO + JGT02_400_SO) - DEX_SO,
  JGT03_Avg_vs_DEX_SO = 0.5 * (JGT03_100_SO + JGT03_400_SO) - DEX_SO,
  JGT04_Avg_vs_DEX_SO = 0.5 * (JGT04_100_SO + JGT04_400_SO) - DEX_SO,

  JGT_All_vs_DEX_GA = (JGT02_100_GA + JGT02_400_GA + JGT03_100_GA + JGT03_400_GA + JGT04_100_GA + JGT04_400_GA) / 6 - DEX_GA,
  JGT_All_vs_DEX_SO = (JGT02_100_SO + JGT02_400_SO + JGT03_100_SO + JGT03_400_SO + JGT04_100_SO + JGT04_400_SO) / 6 - DEX_SO,
  JGT_All_vs_DEX_Avg = (JGT02_100_GA + JGT02_400_GA + JGT03_100_GA + JGT03_400_GA + JGT04_100_GA + JGT04_400_GA +
                        JGT02_100_SO + JGT02_400_SO + JGT03_100_SO + JGT03_400_SO + JGT04_100_SO + JGT04_400_SO) / 12 -
                       0.5 * (DEX_GA + DEX_SO),

  # (c) Ratio x Muscle interaction + within-muscle ratio comparisons
  JGT02_vs_JGT04_400_GA = JGT02_400_GA - JGT04_400_GA,
  JGT02_vs_JGT04_400_SO = JGT02_400_SO - JGT04_400_SO,
  JGT02_vs_JGT04_Avg_GA = 0.5 * (JGT02_100_GA + JGT02_400_GA) - 0.5 * (JGT04_100_GA + JGT04_400_GA),
  JGT02_vs_JGT04_Avg_SO = 0.5 * (JGT02_100_SO + JGT02_400_SO) - 0.5 * (JGT04_100_SO + JGT04_400_SO),

  Ratio21_vs_12_x_Muscle_400 = (JGT02_400_GA - JGT02_400_SO) - (JGT04_400_GA - JGT04_400_SO),
  Ratio21_vs_12_x_Muscle_100 = (JGT02_100_GA - JGT02_100_SO) - (JGT04_100_GA - JGT04_100_SO),
  Ratio21_vs_12_x_Muscle_Avg = (0.5 * (JGT02_100_GA + JGT02_400_GA) - 0.5 * (JGT02_100_SO + JGT02_400_SO)) -
                               (0.5 * (JGT04_100_GA + JGT04_400_GA) - 0.5 * (JGT04_100_SO + JGT04_400_SO)),
  Ratio21_vs_11_x_Muscle_Avg = (0.5 * (JGT02_100_GA + JGT02_400_GA) - 0.5 * (JGT02_100_SO + JGT02_400_SO)) -
                               (0.5 * (JGT03_100_GA + JGT03_400_GA) - 0.5 * (JGT03_100_SO + JGT03_400_SO)),
  Ratio11_vs_12_x_Muscle_Avg = (0.5 * (JGT03_100_GA + JGT03_400_GA) - 0.5 * (JGT03_100_SO + JGT03_400_SO)) -
                               (0.5 * (JGT04_100_GA + JGT04_400_GA) - 0.5 * (JGT04_100_SO + JGT04_400_SO)),
  Ratio_LinearTrend_x_Muscle_Avg = (0.5 * (JGT04_100_GA + JGT04_400_GA) - 0.5 * (JGT04_100_SO + JGT04_400_SO)) -
                                   (0.5 * (JGT02_100_GA + JGT02_400_GA) - 0.5 * (JGT02_100_SO + JGT02_400_SO)),

  # (d) Dose 400 vs 100
  JGT02_400_vs_100_GA = JGT02_400_GA - JGT02_100_GA,
  JGT03_400_vs_100_GA = JGT03_400_GA - JGT03_100_GA,
  JGT04_400_vs_100_GA = JGT04_400_GA - JGT04_100_GA,
  JGT02_400_vs_100_SO = JGT02_400_SO - JGT02_100_SO,
  JGT03_400_vs_100_SO = JGT03_400_SO - JGT03_100_SO,
  JGT04_400_vs_100_SO = JGT04_400_SO - JGT04_100_SO,
  Dose_400_vs_100_Avg_GA = (JGT02_400_GA + JGT03_400_GA + JGT04_400_GA) / 3 - (JGT02_100_GA + JGT03_100_GA + JGT04_100_GA) / 3,
  Dose_400_vs_100_Avg_SO = (JGT02_400_SO + JGT03_400_SO + JGT04_400_SO) / 3 - (JGT02_100_SO + JGT03_100_SO + JGT04_100_SO) / 3,
  Dose_x_Muscle_Interaction = ((JGT02_400_GA + JGT03_400_GA + JGT04_400_GA) / 3 - (JGT02_100_GA + JGT03_100_GA + JGT04_100_GA) / 3) -
                              ((JGT02_400_SO + JGT03_400_SO + JGT04_400_SO) / 3 - (JGT02_100_SO + JGT03_100_SO + JGT04_100_SO) / 3),

  # (e) Resveratrol 200 mg/kg benchmark
  Resv_200_vs_DEX_GA = Resv_200_GA - DEX_GA,
  Resv_200_vs_DEX_SO = Resv_200_SO - DEX_SO,
  Resv_200_vs_DEX_Avg = 0.5 * (Resv_200_GA + Resv_200_SO) - 0.5 * (DEX_GA + DEX_SO),
  Resv_200_vs_DEX_GA_vs_SO = (Resv_200_GA - DEX_GA) - (Resv_200_SO - DEX_SO),
  JGT02_400_vs_Resv_GA = JGT02_400_GA - Resv_200_GA,
  JGT03_400_vs_Resv_GA = JGT03_400_GA - Resv_200_GA,
  JGT04_400_vs_Resv_GA = JGT04_400_GA - Resv_200_GA,
  JGT02_400_vs_Resv_SO = JGT02_400_SO - Resv_200_SO,
  JGT03_400_vs_Resv_SO = JGT03_400_SO - Resv_200_SO,
  JGT04_400_vs_Resv_SO = JGT04_400_SO - Resv_200_SO,

  levels = design
)

fit2 <- eBayes(contrasts.fit(fit, cm), robust = TRUE)

# 2-df F-test for Ratio x Muscle interaction across the 3 ratios (JGT02 vs JGT03 vs JGT04)
f_cm <- cm[, c("Ratio21_vs_11_x_Muscle_Avg", "Ratio11_vs_12_x_Muscle_Avg"), drop = FALSE]
fit_f2 <- eBayes(contrasts.fit(fit, f_cm), robust = TRUE)
f_tab_2df <- topTable(fit_f2, coef = c(1, 2), number = Inf, sort.by = "none")
n_f2_sig <- sum(f_tab_2df$adj.P.Val < 0.05)
cat(sprintf("[01] Ratio x Muscle 2-df F-test: %d genes at genome FDR < 0.05 (min FDR = %.4g)\n",
            n_f2_sig, min(f_tab_2df$adj.P.Val)))

# -------------------------------------------------------------------------
# 4. GR_QC_score & Model B (GR-deconfounded)
# -------------------------------------------------------------------------
gr_anchor_raw <- c("Fkbp5", "Tsc22d3", "Ddit4")
stopifnot(all(gr_anchor_raw %in% rownames(v2$E)))
ref_idx <- which(coldata$group %in% c("NonTreat", "DEX"))
gr_sub <- v2$E[gr_anchor_raw, , drop = FALSE]
gr_z <- matrix(NA_real_, nrow = nrow(gr_sub), ncol = ncol(gr_sub))
for (r in seq_len(nrow(gr_sub))) {
  mu <- mean(gr_sub[r, ref_idx])
  sdv <- sd(gr_sub[r, ref_idx])
  gr_z[r, ] <- (gr_sub[r, ] - mu) / sdv
}
coldata$GR_QC_score <- colMeans(gr_z)

# Test GR_QC_score by arm within GA and SO
gr_qc_tests <- list()
for (mus in c("GA", "SO")) {
  sub_m <- coldata[coldata$muscle == mus, ]
  dex_vals <- sub_m$GR_QC_score[sub_m$group == "DEX"]
  nt_vals <- sub_m$GR_QC_score[sub_m$group == "NonTreat"]
  jgt_vals <- sub_m$GR_QC_score[grepl("^JGT", sub_m$group)]
  resv_vals <- sub_m$GR_QC_score[sub_m$group == "Resv_200"]
  gr_qc_tests[[mus]] <- list(
    nontreat_mean = mean(nt_vals),
    dex_mean = mean(dex_vals),
    jgt_all_mean = mean(jgt_vals),
    resv_mean = mean(resv_vals),
    dex_vs_nontreat_p = t.test(dex_vals, nt_vals)$p.value,
    jgt_all_vs_dex_p = t.test(jgt_vals, dex_vals)$p.value,
    resv_vs_dex_p = t.test(resv_vals, dex_vals)$p.value
  )
}

# Model B: ~ 0 + group_muscle + GR_QC_score (exploratory post-treatment mediator sensitivity)
design_adj <- model.matrix(~ 0 + group_muscle + GR_QC_score, data = coldata)
colnames(design_adj) <- sub("^group_muscle", "", colnames(design_adj))
v1_adj <- voom(dge, design_adj, plot = FALSE)
cor1_adj <- duplicateCorrelation(v1_adj, design_adj, block = coldata$mouse_id)
v2_adj <- voom(dge, design_adj, plot = FALSE, block = coldata$mouse_id, correlation = cor1_adj$consensus.correlation)
cor2_adj <- duplicateCorrelation(v2_adj, design_adj, block = coldata$mouse_id)
corr_adj <- cor2_adj$consensus.correlation
fit_adj <- lmFit(v2_adj, design_adj, block = coldata$mouse_id, correlation = corr_adj)

cm_adj <- matrix(0, nrow = ncol(design_adj), ncol = ncol(cm))
rownames(cm_adj) <- colnames(design_adj)
colnames(cm_adj) <- colnames(cm)
cm_adj[rownames(cm), ] <- cm
fit2_adj <- eBayes(contrasts.fit(fit_adj, cm_adj), robust = TRUE)
cat(sprintf("[01] Model B (adjGR) consensus.correlation = %.4f\n", corr_adj))

# -------------------------------------------------------------------------
# 5. lmerTest::lmer Sensitivity on Core Marker Genes
# -------------------------------------------------------------------------
core_lmer_genes <- c("Fkbp5", "Tsc22d3", "Ddit4", "Trim63", "Fbxo32", "Col1a1", "Col3a1", "Ppargc1a", "Atp5a1")
lmer_rows <- list()
for (g in core_lmer_genes) {
  if (!(g %in% rownames(v2$E))) next
  df_g <- coldata
  df_g$expr <- as.numeric(v2$E[g, ])
  m_g <- suppressMessages(lmerTest::lmer(expr ~ 0 + group_muscle + (1 | mouse_id), data = df_g, REML = TRUE))
  coefs <- fixef(m_g)
  vc <- as.matrix(vcov(m_g))
  for (cname in c("DEX_vs_NonTreat_GA", "JGT02_400_vs_DEX_GA", "JGT_All_vs_DEX_GA", "Ratio21_vs_12_x_Muscle_Avg")) {
    w <- rep(0, length(coefs))
    names(w) <- names(coefs)
    cvec <- cm[, cname]
    names(cvec) <- paste0("group_muscle", names(cvec))
    common <- intersect(names(w), names(cvec))
    w[common] <- cvec[common]
    est <- sum(w * coefs)
    se <- sqrt(as.numeric(t(w) %*% vc %*% w))
    tt_lim <- topTable(fit2, coef = cname, number = Inf, sort.by = "none")[g, ]
    lmer_rows[[length(lmer_rows) + 1]] <- data.frame(
      gene = g,
      contrast = cname,
      lmer_est = est,
      limma_logFC = tt_lim$logFC,
      abs_diff = abs(est - tt_lim$logFC),
      lmer_t = est / se,
      limma_t = tt_lim$t,
      stringsAsFactors = FALSE
    )
  }
}
lmer_df <- do.call(rbind, lmer_rows)
lmer_corr <- cor(lmer_df$lmer_est, lmer_df$limma_logFC)
cat(sprintf("[01] lmerTest vs limma GLS core marker est correlation r = %.6f\n", lmer_corr))

# -------------------------------------------------------------------------
# 6. Load Predefined 4 Families (MSigDB 2024.1.Mm + KEGG + Curated Panels)
# -------------------------------------------------------------------------
read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  res <- list()
  for (ln in lines) {
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(parts) >= 3) {
      res[[parts[1]]] <- unique(parts[3:length(parts)])
    }
  }
  res
}

parse_kegg_mouse <- function(path) {
  lines <- readLines(path, warn = FALSE)
  in_gene <- FALSE
  syms <- character()
  for (ln in lines) {
    if (startsWith(ln, "GENE")) {
      in_gene <- TRUE
      ln <- sub("^GENE\\s+", "", ln)
    } else if (in_gene && !startsWith(ln, " ")) {
      break
    } else if (in_gene) {
      ln <- trimws(ln)
    }
    if (in_gene && nzchar(ln)) {
      # Format: "<entrez_id>  <Symbol>; ..."
      m <- regmatches(ln, regexec("^[0-9]+\\s+([^;\\s]+);", ln))[[1]]
      if (length(m) >= 2) syms <- c(syms, m[2])
    }
  }
  unique(syms)
}

gmt_hallmark <- read_gmt(file.path(data_dir, "mh.all.v2024.1.Mm.symbols.gmt"))
gmt_reactome <- read_gmt(file.path(data_dir, "m2.cp.reactome.v2024.1.Mm.symbols.gmt"))
gmt_m2all <- read_gmt(file.path(data_dir, "m2.all.v2024.1.Mm.symbols.gmt"))
gmt_gobp <- read_gmt(file.path(data_dir, "m5.go.bp.v2024.1.Mm.symbols.gmt"))

kegg_00190 <- parse_kegg_mouse(file.path(data_dir, "kegg_mmu00190.txt"))
kegg_04512 <- parse_kegg_mouse(file.path(data_dir, "kegg_mmu04512.txt"))

# Map gene symbols onto rownames(dge) via both raw_gene_id and resolved mgi_symbol
dge_raw_ids <- rownames(dge)
dge_mgi_syms <- ortho_map$mgi_symbol[match(dge_raw_ids, ortho_map$raw_gene_id)]

map_set_to_dge_idx <- function(sym_vec) {
  # Match either raw_gene_id or resolved mgi_symbol (case-insensitive fallback only if unique)
  hit <- which(dge_raw_ids %in% sym_vec | dge_mgi_syms %in% sym_vec)
  sort(unique(hit))
}

families <- list(
  ECM_Fibrosis = list(
    sets = list(
      REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION = gmt_reactome[["REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION"]],
      REACTOME_COLLAGEN_FORMATION = gmt_reactome[["REACTOME_COLLAGEN_FORMATION"]],
      REACTOME_CROSSLINKING_OF_COLLAGEN_FIBRILS = gmt_reactome[["REACTOME_CROSSLINKING_OF_COLLAGEN_FIBRILS"]],
      HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = gmt_hallmark[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]],
      KEGG_ECM_RECEPTOR_INTERACTION_MMU04512 = kegg_04512,
      GOBP_COLLAGEN_FIBRIL_ORGANIZATION = gmt_gobp[["GOBP_COLLAGEN_FIBRIL_ORGANIZATION"]]
    ),
    panel_name = "ECM_FIBROSIS_PANEL",
    panel_genes = c(
      "Col1a1", "Col1a2", "Col3a1", "Col4a1", "Col4a2", "Col5a1", "Col5a2",
      "Col6a1", "Col6a2", "Col6a3", "Col12a1", "Col14a1", "Fn1", "Postn",
      "Tgfb1", "Tgfb2", "Tgfbi", "Ccn2", "Ctgf", "Ccn1", "Cyr61",
      "Lox", "Loxl1", "Loxl2", "Sparc", "Bgn", "Dcn", "Lum", "Fbn1",
      "Thbs1", "Mmp2", "Mmp14", "Timp1", "Acta2", "Serpine1"
    )
  ),
  Atrophy_Degradation = list(
    sets = list(
      GOBP_MUSCLE_ATROPHY = gmt_gobp[["GOBP_MUSCLE_ATROPHY"]],
      GOBP_STRIATED_MUSCLE_ATROPHY = gmt_gobp[["GOBP_STRIATED_MUSCLE_ATROPHY"]],
      GOBP_PROTEASOMAL_UBIQUITIN_CATABOLIC = gmt_gobp[["GOBP_POSITIVE_REGULATION_OF_PROTEASOMAL_UBIQUITIN_DEPENDENT_PROTEIN_CATABOLIC_PROCESS"]]
    ),
    panel_name = "ATROGENE_CORE_PANEL",
    panel_genes = c(
      "Trim63", "Fbxo32", "Fbxo30", "Fbxo31", "Fbxo21", "Foxo1", "Foxo3", "Foxo4",
      "Mstn", "Acvr2b", "Gdf15", "Cdkn1a", "Gadd45a", "Gadd45g", "Klf15",
      "Ubc", "Ubb", "Psma1", "Psmb5", "Psmc1", "Psmd1",
      "Map1lc3b", "Becn1", "Bnip3", "Bnip3l", "Ctsl", "Sqstm1",
      "Chrna1", "Chrng", "Musk", "Igf1"
    )
  ),
  Mitochondrial_OXPHOS = list(
    sets = list(
      HALLMARK_OXIDATIVE_PHOSPHORYLATION = gmt_hallmark[["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]],
      REACTOME_RESPIRATORY_ELECTRON_TRANSPORT = gmt_reactome[["REACTOME_RESPIRATORY_ELECTRON_TRANSPORT"]],
      WP_OXIDATIVE_PHOSPHORYLATION = gmt_m2all[["WP_OXIDATIVE_PHOSPHORYLATION"]],
      KEGG_OXIDATIVE_PHOSPHORYLATION_MMU00190 = kegg_00190,
      GOBP_OXIDATIVE_PHOSPHORYLATION = gmt_gobp[["GOBP_OXIDATIVE_PHOSPHORYLATION"]]
    ),
    panel_name = "MITO_OXPHOS_PANEL",
    panel_genes = c(
      "Ppargc1a", "Ppargc1b", "Esrra", "Tfam", "Nrf1",
      "Ndufa9", "Ndufs1", "Ndufv1", "Sdha", "Sdhb",
      "Uqcrc1", "Uqcrc2", "Cox4i1", "Cox5a", "Cox6a2", "Cox8b",
      "Atp5f1a", "Atp5a1", "Atp5f1b", "Atp5b", "Atp5mc1", "Atp5g1", "Cycs", "Cs"
    )
  ),
  GR_QC = list(
    sets = list(
      GOBP_CELLULAR_RESPONSE_TO_GLUCOCORTICOID_STIMULUS = gmt_gobp[["GOBP_CELLULAR_RESPONSE_TO_GLUCOCORTICOID_STIMULUS"]],
      GR_3GENE_CORE = c("Fkbp5", "Tsc22d3", "Ddit4")
    ),
    panel_name = "GR_CANONICAL_QC_CORE",
    panel_genes = c(
      "Fkbp5", "Tsc22d3", "Ddit4", "Sgk1", "Nfkbia", "Per1", "Per2",
      "Cebpd", "Zbtb16", "Sesn1", "Glul", "Nr3c1", "Hsd11b1", "Hsd11b2", "Klf15", "Pdk4"
    )
  )
)

# Verify MGI synonym rescue recovered OXPHOS & ECM genes in MSigDB
ox_idx <- map_set_to_dge_idx(families$Mitochondrial_OXPHOS$sets$HALLMARK_OXIDATIVE_PHOSPHORYLATION)
cat(sprintf("[01] HALLMARK_OXIDATIVE_PHOSPHORYLATION mapped %d / %d genes (after MGI synonym fix)\n",
            length(ox_idx), length(families$Mitochondrial_OXPHOS$sets$HALLMARK_OXIDATIVE_PHOSPHORYLATION)))

# Build flat index list for camera / mroast / cameraPR
set_index_list <- list()
set_meta_df <- list()
for (fam in names(families)) {
  for (sname in names(families[[fam]]$sets)) {
    idx <- map_set_to_dge_idx(families[[fam]]$sets[[sname]])
    if (length(idx) >= 3) {
      set_index_list[[sname]] <- idx
      set_meta_df[[length(set_meta_df) + 1]] <- data.frame(
        family = fam, gene_set_or_panel = sname, is_panel = FALSE,
        stringsAsFactors = FALSE
      )
    }
  }
  p_name <- families[[fam]]$panel_name
  p_idx <- map_set_to_dge_idx(families[[fam]]$panel_genes)
  set_index_list[[p_name]] <- p_idx
  set_meta_df[[length(set_meta_df) + 1]] <- data.frame(
    family = fam, gene_set_or_panel = p_name, is_panel = TRUE,
    stringsAsFactors = FALSE
  )
}
set_meta <- do.call(rbind, set_meta_df)

# -------------------------------------------------------------------------
# 7. Exact 43-Mouse Independent Matrices (v_GA, v_SO, v_diff, v_avg)
# -------------------------------------------------------------------------
mouse_meta <- coldata[1:43, c("mouse_id", "group")]
mouse_meta$group <- factor(mouse_meta$group, levels = levels(coldata$group))
design_9 <- model.matrix(~ 0 + group, data = mouse_meta)
colnames(design_9) <- sub("^group", "", colnames(design_9))

v_GA <- v2[, 1:43]
v_SO <- v2[, 44:86]
colnames(v_GA) <- mouse_meta$mouse_id
colnames(v_SO) <- mouse_meta$mouse_id

v_diff <- v_GA
v_diff$E <- v2$E[, 1:43] - v2$E[, 44:86]
v_diff$weights <- 1 / (1 / v2$weights[, 1:43] + 1 / v2$weights[, 44:86])

v_avg <- v_GA
v_avg$E <- 0.5 * (v2$E[, 1:43] + v2$E[, 44:86])
v_avg$weights <- 4 / (1 / v2$weights[, 1:43] + 1 / v2$weights[, 44:86])

# 43-mouse independent matrices for Model B (adjGR)
v_GA_adj <- v2_adj[, 1:43]
v_SO_adj <- v2_adj[, 44:86]
colnames(v_GA_adj) <- mouse_meta$mouse_id
colnames(v_SO_adj) <- mouse_meta$mouse_id

v_diff_adj <- v_GA_adj
v_diff_adj$E <- v2_adj$E[, 1:43] - v2_adj$E[, 44:86]
v_diff_adj$weights <- 1 / (1 / v2_adj$weights[, 1:43] + 1 / v2_adj$weights[, 44:86])

v_avg_adj <- v_GA_adj
v_avg_adj$E <- 0.5 * (v2_adj$E[, 1:43] + v2_adj$E[, 44:86])
v_avg_adj$weights <- 4 / (1 / v2_adj$weights[, 1:43] + 1 / v2_adj$weights[, 44:86])

elist_adj_map <- list(GA = v_GA_adj, SO = v_SO_adj, diff = v_diff_adj, avg = v_avg_adj)

gr_m_ga <- coldata$GR_QC_score[1:43]
gr_m_so <- coldata$GR_QC_score[44:86]
design_9_adj_map <- list(
  GA = cbind(design_9, GR_QC_score = gr_m_ga),
  SO = cbind(design_9, GR_QC_score = gr_m_so),
  avg = cbind(design_9, GR_QC_score = 0.5 * (gr_m_ga + gr_m_so)),
  diff = cbind(design_9, GR_QC_score = gr_m_ga - gr_m_so)
)

# Map 18-column contrast names to 9-column mouse-level matrix & EList
contrast_specs <- list(
  # (a) DEX vs NonTreat
  list(name = "DEX_vs_NonTreat_GA", group = "DEX_vs_NonTreat", muscle_scope = "GA", elist = "GA", c9 = c(DEX = 1, NonTreat = -1)),
  list(name = "DEX_vs_NonTreat_SO", group = "DEX_vs_NonTreat", muscle_scope = "SO", elist = "SO", c9 = c(DEX = 1, NonTreat = -1)),
  list(name = "DEX_vs_NonTreat_Avg", group = "DEX_vs_NonTreat", muscle_scope = "GA_SO_avg", elist = "avg", c9 = c(DEX = 1, NonTreat = -1)),
  list(name = "DEX_vs_NonTreat_GA_vs_SO", group = "DEX_vs_NonTreat", muscle_scope = "GA_vs_SO_interaction", elist = "diff", c9 = c(DEX = 1, NonTreat = -1)),

  # (b) JGT vs DEX (individual arms + dose-avg + all)
  list(name = "JGT02_100_vs_DEX_GA", group = "JGT_vs_DEX", muscle_scope = "GA", elist = "GA", c9 = c(JGT02_100 = 1, DEX = -1)),
  list(name = "JGT02_400_vs_DEX_GA", group = "JGT_vs_DEX", muscle_scope = "GA", elist = "GA", c9 = c(JGT02_400 = 1, DEX = -1)),
  list(name = "JGT03_100_vs_DEX_GA", group = "JGT_vs_DEX", muscle_scope = "GA", elist = "GA", c9 = c(JGT03_100 = 1, DEX = -1)),
  list(name = "JGT03_400_vs_DEX_GA", group = "JGT_vs_DEX", muscle_scope = "GA", elist = "GA", c9 = c(JGT03_400 = 1, DEX = -1)),
  list(name = "JGT04_100_vs_DEX_GA", group = "JGT_vs_DEX", muscle_scope = "GA", elist = "GA", c9 = c(JGT04_100 = 1, DEX = -1)),
  list(name = "JGT04_400_vs_DEX_GA", group = "JGT_vs_DEX", muscle_scope = "GA", elist = "GA", c9 = c(JGT04_400 = 1, DEX = -1)),

  list(name = "JGT02_100_vs_DEX_SO", group = "JGT_vs_DEX", muscle_scope = "SO", elist = "SO", c9 = c(JGT02_100 = 1, DEX = -1)),
  list(name = "JGT02_400_vs_DEX_SO", group = "JGT_vs_DEX", muscle_scope = "SO", elist = "SO", c9 = c(JGT02_400 = 1, DEX = -1)),
  list(name = "JGT03_100_vs_DEX_SO", group = "JGT_vs_DEX", muscle_scope = "SO", elist = "SO", c9 = c(JGT03_100 = 1, DEX = -1)),
  list(name = "JGT03_400_vs_DEX_SO", group = "JGT_vs_DEX", muscle_scope = "SO", elist = "SO", c9 = c(JGT03_400 = 1, DEX = -1)),
  list(name = "JGT04_100_vs_DEX_SO", group = "JGT_vs_DEX", muscle_scope = "SO", elist = "SO", c9 = c(JGT04_100 = 1, DEX = -1)),
  list(name = "JGT04_400_vs_DEX_SO", group = "JGT_vs_DEX", muscle_scope = "SO", elist = "SO", c9 = c(JGT04_400 = 1, DEX = -1)),

  list(name = "JGT02_Avg_vs_DEX_GA", group = "JGT_vs_DEX", muscle_scope = "GA", elist = "GA", c9 = c(JGT02_100 = 0.5, JGT02_400 = 0.5, DEX = -1)),
  list(name = "JGT03_Avg_vs_DEX_GA", group = "JGT_vs_DEX", muscle_scope = "GA", elist = "GA", c9 = c(JGT03_100 = 0.5, JGT03_400 = 0.5, DEX = -1)),
  list(name = "JGT04_Avg_vs_DEX_GA", group = "JGT_vs_DEX", muscle_scope = "GA", elist = "GA", c9 = c(JGT04_100 = 0.5, JGT04_400 = 0.5, DEX = -1)),
  list(name = "JGT02_Avg_vs_DEX_SO", group = "JGT_vs_DEX", muscle_scope = "SO", elist = "SO", c9 = c(JGT02_100 = 0.5, JGT02_400 = 0.5, DEX = -1)),
  list(name = "JGT03_Avg_vs_DEX_SO", group = "JGT_vs_DEX", muscle_scope = "SO", elist = "SO", c9 = c(JGT03_100 = 0.5, JGT03_400 = 0.5, DEX = -1)),
  list(name = "JGT04_Avg_vs_DEX_SO", group = "JGT_vs_DEX", muscle_scope = "SO", elist = "SO", c9 = c(JGT04_100 = 0.5, JGT04_400 = 0.5, DEX = -1)),

  list(name = "JGT_All_vs_DEX_GA", group = "JGT_vs_DEX", muscle_scope = "GA", elist = "GA",
       c9 = c(JGT02_100 = 1/6, JGT02_400 = 1/6, JGT03_100 = 1/6, JGT03_400 = 1/6, JGT04_100 = 1/6, JGT04_400 = 1/6, DEX = -1)),
  list(name = "JGT_All_vs_DEX_SO", group = "JGT_vs_DEX", muscle_scope = "SO", elist = "SO",
       c9 = c(JGT02_100 = 1/6, JGT02_400 = 1/6, JGT03_100 = 1/6, JGT03_400 = 1/6, JGT04_100 = 1/6, JGT04_400 = 1/6, DEX = -1)),
  list(name = "JGT_All_vs_DEX_Avg", group = "JGT_vs_DEX", muscle_scope = "GA_SO_avg", elist = "avg",
       c9 = c(JGT02_100 = 1/6, JGT02_400 = 1/6, JGT03_100 = 1/6, JGT03_400 = 1/6, JGT04_100 = 1/6, JGT04_400 = 1/6, DEX = -1)),

  # (c) Ratio x Muscle & within-muscle ratio
  list(name = "JGT02_vs_JGT04_400_GA", group = "Ratio_x_Muscle", muscle_scope = "GA", elist = "GA", c9 = c(JGT02_400 = 1, JGT04_400 = -1)),
  list(name = "JGT02_vs_JGT04_400_SO", group = "Ratio_x_Muscle", muscle_scope = "SO", elist = "SO", c9 = c(JGT02_400 = 1, JGT04_400 = -1)),
  list(name = "Ratio21_vs_12_x_Muscle_400", group = "Ratio_x_Muscle", muscle_scope = "GA_vs_SO_interaction", elist = "diff", c9 = c(JGT02_400 = 1, JGT04_400 = -1)),
  list(name = "Ratio21_vs_12_x_Muscle_100", group = "Ratio_x_Muscle", muscle_scope = "GA_vs_SO_interaction", elist = "diff", c9 = c(JGT02_100 = 1, JGT04_100 = -1)),
  list(name = "Ratio21_vs_12_x_Muscle_Avg", group = "Ratio_x_Muscle", muscle_scope = "GA_vs_SO_interaction", elist = "diff", c9 = c(JGT02_100 = 0.5, JGT02_400 = 0.5, JGT04_100 = -0.5, JGT04_400 = -0.5)),
  list(name = "Ratio21_vs_11_x_Muscle_Avg", group = "Ratio_x_Muscle", muscle_scope = "GA_vs_SO_interaction", elist = "diff", c9 = c(JGT02_100 = 0.5, JGT02_400 = 0.5, JGT03_100 = -0.5, JGT03_400 = -0.5)),
  list(name = "Ratio11_vs_12_x_Muscle_Avg", group = "Ratio_x_Muscle", muscle_scope = "GA_vs_SO_interaction", elist = "diff", c9 = c(JGT03_100 = 0.5, JGT03_400 = 0.5, JGT04_100 = -0.5, JGT04_400 = -0.5)),
  list(name = "Ratio_LinearTrend_x_Muscle_Avg", group = "Ratio_x_Muscle", muscle_scope = "GA_vs_SO_interaction", elist = "diff", c9 = c(JGT04_100 = 0.5, JGT04_400 = 0.5, JGT02_100 = -0.5, JGT02_400 = -0.5)),

  # (d) Dose 400 vs 100
  list(name = "JGT02_400_vs_100_GA", group = "Dose_400_vs_100", muscle_scope = "GA", elist = "GA", c9 = c(JGT02_400 = 1, JGT02_100 = -1)),
  list(name = "JGT03_400_vs_100_GA", group = "Dose_400_vs_100", muscle_scope = "GA", elist = "GA", c9 = c(JGT03_400 = 1, JGT03_100 = -1)),
  list(name = "JGT04_400_vs_100_GA", group = "Dose_400_vs_100", muscle_scope = "GA", elist = "GA", c9 = c(JGT04_400 = 1, JGT04_100 = -1)),
  list(name = "JGT02_400_vs_100_SO", group = "Dose_400_vs_100", muscle_scope = "SO", elist = "SO", c9 = c(JGT02_400 = 1, JGT02_100 = -1)),
  list(name = "JGT03_400_vs_100_SO", group = "Dose_400_vs_100", muscle_scope = "SO", elist = "SO", c9 = c(JGT03_400 = 1, JGT03_100 = -1)),
  list(name = "JGT04_400_vs_100_SO", group = "Dose_400_vs_100", muscle_scope = "SO", elist = "SO", c9 = c(JGT04_400 = 1, JGT04_100 = -1)),
  list(name = "Dose_400_vs_100_Avg_GA", group = "Dose_400_vs_100", muscle_scope = "GA", elist = "GA",
       c9 = c(JGT02_400 = 1/3, JGT03_400 = 1/3, JGT04_400 = 1/3, JGT02_100 = -1/3, JGT03_100 = -1/3, JGT04_100 = -1/3)),
  list(name = "Dose_400_vs_100_Avg_SO", group = "Dose_400_vs_100", muscle_scope = "SO", elist = "SO",
       c9 = c(JGT02_400 = 1/3, JGT03_400 = 1/3, JGT04_400 = 1/3, JGT02_100 = -1/3, JGT03_100 = -1/3, JGT04_100 = -1/3)),
  list(name = "Dose_x_Muscle_Interaction", group = "Dose_400_vs_100", muscle_scope = "GA_vs_SO_interaction", elist = "diff",
       c9 = c(JGT02_400 = 1/3, JGT03_400 = 1/3, JGT04_400 = 1/3, JGT02_100 = -1/3, JGT03_100 = -1/3, JGT04_100 = -1/3)),

  # (e) Resveratrol benchmark
  list(name = "Resv_200_vs_DEX_GA", group = "Resveratrol_Benchmark", muscle_scope = "GA", elist = "GA", c9 = c(Resv_200 = 1, DEX = -1)),
  list(name = "Resv_200_vs_DEX_SO", group = "Resveratrol_Benchmark", muscle_scope = "SO", elist = "SO", c9 = c(Resv_200 = 1, DEX = -1)),
  list(name = "Resv_200_vs_DEX_Avg", group = "Resveratrol_Benchmark", muscle_scope = "GA_SO_avg", elist = "avg", c9 = c(Resv_200 = 1, DEX = -1)),
  list(name = "Resv_200_vs_DEX_GA_vs_SO", group = "Resveratrol_Benchmark", muscle_scope = "GA_vs_SO_interaction", elist = "diff", c9 = c(Resv_200 = 1, DEX = -1)),
  list(name = "JGT02_400_vs_Resv_GA", group = "Resveratrol_Benchmark", muscle_scope = "GA", elist = "GA", c9 = c(JGT02_400 = 1, Resv_200 = -1)),
  list(name = "JGT03_400_vs_Resv_GA", group = "Resveratrol_Benchmark", muscle_scope = "GA", elist = "GA", c9 = c(JGT03_400 = 1, Resv_200 = -1)),
  list(name = "JGT04_400_vs_Resv_GA", group = "Resveratrol_Benchmark", muscle_scope = "GA", elist = "GA", c9 = c(JGT04_400 = 1, Resv_200 = -1)),
  list(name = "JGT02_400_vs_Resv_SO", group = "Resveratrol_Benchmark", muscle_scope = "SO", elist = "SO", c9 = c(JGT02_400 = 1, Resv_200 = -1)),
  list(name = "JGT03_400_vs_Resv_SO", group = "Resveratrol_Benchmark", muscle_scope = "SO", elist = "SO", c9 = c(JGT03_400 = 1, Resv_200 = -1)),
  list(name = "JGT04_400_vs_Resv_SO", group = "Resveratrol_Benchmark", muscle_scope = "SO", elist = "SO", c9 = c(JGT04_400 = 1, Resv_200 = -1))
)

elist_map <- list(GA = v_GA, SO = v_SO, diff = v_diff, avg = v_avg)

# Pre-extract topTable for all contrasts (Model A and Model B)
tt_unadj_list <- list()
tt_adj_list <- list()
for (cname in colnames(cm)) {
  tt_u <- topTable(fit2, coef = cname, number = Inf, sort.by = "none")
  tt_u$raw_gene_id <- rownames(tt_u)
  tt_unadj_list[[cname]] <- tt_u

  tt_a <- topTable(fit2_adj, coef = cname, number = Inf, sort.by = "none")
  tt_a$raw_gene_id <- rownames(tt_a)
  tt_adj_list[[cname]] <- tt_a
}

# Helper to get GR QC strings on a contrast
get_gr_qc_info <- function(tt_df) {
  fmt <- function(g) {
    r <- tt_df[g, ]
    sprintf("logFC=%.4f;FDR=%.3e", r$logFC, r$adj.P.Val)
  }
  comp <- mean(tt_df[c("Fkbp5", "Tsc22d3", "Ddit4"), "logFC"], na.rm = TRUE)
  list(
    fkbp5 = fmt("Fkbp5"),
    tsc22d3 = fmt("Tsc22d3"),
    ddit4 = fmt("Ddit4"),
    composite = comp
  )
}

# Helper for Resveratrol alignment per family
get_resv_align <- function(tt_df, tt_resv, idx) {
  x <- tt_df$logFC[idx]
  y <- tt_resv$logFC[idx]
  if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) {
    return(list(r = NA_real_, dir_conc = NA_real_))
  }
  list(
    r = cor(x, y, method = "pearson"),
    dir_conc = mean(sign(x) == sign(y))
  )
}

# Precompute Ratio21_vs_12_x_Muscle_Avg summary per family for cross-reference column
tt_rxm_avg <- tt_unadj_list[["Ratio21_vs_12_x_Muscle_Avg"]]

# -------------------------------------------------------------------------
# 8. Run 43-Mouse camera, mroast, cameraPR, gene_panel, GR-deconfounded & DEX-invariant
# -------------------------------------------------------------------------
cat("[01] Running 43-mouse camera, mroast, cameraPR, and GR-deconfounded tests...\n")
set.seed(20261124)

res_rows <- list()
gene_panel_rows <- list()

# Precompute DEX-perturbed vs DEX-invariant masks per muscle
dex_masks <- list()
for (mus_key in c("GA", "SO", "Avg")) {
  tt_dex <- tt_unadj_list[[paste0("DEX_vs_NonTreat_", mus_key)]]
  dex_masks[[mus_key]] <- list(
    perturbed = abs(tt_dex$logFC) >= log2(1.25) & tt_dex$adj.P.Val < 0.05,
    invariant = tt_dex$adj.P.Val > 0.20 & abs(tt_dex$logFC) < 0.20
  )
}

# For each contrast spec, run camera_43mice, mroast_43mice (on core contrasts to stay fast & thorough),
# cameraPR_gls, gene_panel_summary, and GR-deconfounded / DEX-invariant rows
mroast_contrasts <- c(
  "DEX_vs_NonTreat_GA", "DEX_vs_NonTreat_SO", "DEX_vs_NonTreat_Avg",
  "JGT02_400_vs_DEX_GA", "JGT03_400_vs_DEX_GA", "JGT04_400_vs_DEX_GA",
  "JGT02_400_vs_DEX_SO", "JGT03_400_vs_DEX_SO", "JGT04_400_vs_DEX_SO",
  "JGT_All_vs_DEX_GA", "JGT_All_vs_DEX_SO", "JGT_All_vs_DEX_Avg",
  "Ratio21_vs_12_x_Muscle_400", "Ratio21_vs_12_x_Muscle_Avg",
  "Dose_400_vs_100_Avg_GA", "Dose_400_vs_100_Avg_SO",
  "Resv_200_vs_DEX_GA", "Resv_200_vs_DEX_SO"
)

for (spec in contrast_specs) {
  cname <- spec$name
  cgroup <- spec$group
  mscope <- spec$muscle_scope
  el <- elist_map[[spec$elist]]

  cvec9 <- rep(0, ncol(design_9))
  names(cvec9) <- colnames(design_9)
  cvec9[names(spec$c9)] <- unname(spec$c9)

  tt_u <- tt_unadj_list[[cname]]
  tt_a <- tt_adj_list[[cname]]
  gr_info <- get_gr_qc_info(tt_u)

  resv_cname <- if (mscope == "GA") "Resv_200_vs_DEX_GA" else if (mscope == "SO") "Resv_200_vs_DEX_SO" else if (mscope == "GA_SO_avg") "Resv_200_vs_DEX_Avg" else "Resv_200_vs_DEX_GA_vs_SO"
  tt_resv <- tt_unadj_list[[resv_cname]]

  # camera on 43 independent mice
  cam_res <- limma::camera(el, index = set_index_list, design = design_9, contrast = cvec9, inter.gene.cor = NA)
  cam_res$gene_set_or_panel <- rownames(cam_res)

  # cameraPR on joint GLS t-stats (unadj and adjGR)
  cpr_u <- limma::cameraPR(fit2$t[, cname], index = set_index_list)
  cpr_u$gene_set_or_panel <- rownames(cpr_u)

  cpr_a <- limma::cameraPR(fit2_adj$t[, cname], index = set_index_list)
  cpr_a$gene_set_or_panel <- rownames(cpr_a)

  # mroast on 43 mice for key contrasts
  mro_res <- NULL
  if (cname %in% mroast_contrasts) {
    mro_res <- limma::mroast(el, index = set_index_list, design = design_9, contrast = cvec9, nrot = 1999)
    mro_res$gene_set_or_panel <- rownames(mro_res)
  }

  # 43-mouse adjGR camera + mroast for the 12 GR_Deconfounded contrasts
  adj_deconf_names <- c(
    "JGT02_400_vs_DEX_GA", "JGT03_400_vs_DEX_GA", "JGT04_400_vs_DEX_GA",
    "JGT02_400_vs_DEX_SO", "JGT03_400_vs_DEX_SO", "JGT04_400_vs_DEX_SO",
    "JGT_All_vs_DEX_GA", "JGT_All_vs_DEX_SO", "JGT_All_vs_DEX_Avg",
    "Ratio21_vs_12_x_Muscle_Avg", "Resv_200_vs_DEX_GA", "Resv_200_vs_DEX_SO"
  )
  cam_adj43 <- NULL
  mro_adj43 <- NULL
  if (cname %in% adj_deconf_names) {
    el_a <- elist_adj_map[[spec$elist]]
    des_a <- design_9_adj_map[[spec$elist]]
    cvec_a <- c(cvec9, GR_QC_score = 0)
    cam_adj43 <- limma::camera(el_a, index = set_index_list, design = des_a, contrast = cvec_a, inter.gene.cor = NA)
    cam_adj43$gene_set_or_panel <- rownames(cam_adj43)
    mro_adj43 <- limma::mroast(el_a, index = set_index_list, design = des_a, contrast = cvec_a, nrot = 1999)
    mro_adj43$gene_set_or_panel <- rownames(mro_adj43)
  }

  # Compute per-family within-family BH across sets and collect rows
  for (fam in names(families)) {
    fam_sets <- set_meta$gene_set_or_panel[set_meta$family == fam]
    panel_name <- families[[fam]]$panel_name
    panel_idx <- set_index_list[[panel_name]]

    # Ratio x muscle summary on this family's panel
    rxm_mean <- mean(tt_rxm_avg$logFC[panel_idx], na.rm = TRUE)
    rxm_min_fdr <- min(p.adjust(tt_rxm_avg$P.Value[panel_idx], method = "BH"), na.rm = TRUE)
    rxm_str <- sprintf("panel_mean_logFC=%.4f | min_BH_FDR=%.3e", rxm_mean, rxm_min_fdr)

    resv_al <- get_resv_align(tt_u, tt_resv, panel_idx)

    # Family gene-panel BH FDR across panel genes
    p_panel_genes <- tt_u$P.Value[panel_idx]
    fdr_panel_genes <- p.adjust(p_panel_genes, method = "BH")
    fdr_panel_adj_genes <- p.adjust(tt_a$P.Value[panel_idx], method = "BH")

    # Save gene-level panel table for key contrasts
    if (cname %in% c(mroast_contrasts, "Ratio21_vs_11_x_Muscle_Avg", "Ratio11_vs_12_x_Muscle_Avg", "Ratio_LinearTrend_x_Muscle_Avg", "Dose_x_Muscle_Interaction")) {
      for (gi in seq_along(panel_idx)) {
        r_i <- panel_idx[gi]
        om_i <- match(dge_raw_ids[r_i], ortho_map$raw_gene_id)
        gene_panel_rows[[length(gene_panel_rows) + 1]] <- data.frame(
          family = fam,
          contrast_group = cgroup,
          contrast = cname,
          muscle_scope = mscope,
          raw_gene_id = dge_raw_ids[r_i],
          mgi_symbol = dge_mgi_syms[r_i],
          ensembl_id = ortho_map$ensembl_id[om_i],
          human_ortholog = ortho_map$human_ortholog[om_i],
          human_ensembl_id = ortho_map$human_ensembl_id[om_i],
          orthology_type = ortho_map$orthology_type[om_i],
          ave_expr_log2 = tt_u$AveExpr[r_i],
          logFC = tt_u$logFC[r_i],
          t_stat = tt_u$t[r_i],
          p_value = tt_u$P.Value[r_i],
          fdr_family_bh = fdr_panel_genes[gi],
          fdr_genome_bh = tt_u$adj.P.Val[r_i],
          logFC_adjGR = tt_a$logFC[r_i],
          t_stat_adjGR = tt_a$t[r_i],
          p_value_adjGR = tt_a$P.Value[r_i],
          fdr_family_bh_adjGR = fdr_panel_adj_genes[gi],
          fdr_genome_bh_adjGR = tt_a$adj.P.Val[r_i],
          stringsAsFactors = FALSE
        )
      }
    }

    # Family BH across gene sets in camera_43mice
    cam_fam <- cam_res[match(fam_sets, cam_res$gene_set_or_panel), , drop = FALSE]
    cam_fam$fdr_family_bh <- p.adjust(cam_fam$PValue, method = "BH")
    cpr_u_fam <- cpr_u[match(fam_sets, cpr_u$gene_set_or_panel), , drop = FALSE]
    cpr_u_fam$fdr_family_bh <- p.adjust(cpr_u_fam$PValue, method = "BH")
    cpr_a_fam <- cpr_a[match(fam_sets, cpr_a$gene_set_or_panel), , drop = FALSE]
    cpr_a_fam$fdr_family_bh <- p.adjust(cpr_a_fam$PValue, method = "BH")

    cam_a_fam <- NULL
    if (!is.null(cam_adj43)) {
      cam_a_fam <- cam_adj43[match(fam_sets, cam_adj43$gene_set_or_panel), , drop = FALSE]
      cam_a_fam$fdr_family_bh <- p.adjust(cam_a_fam$PValue, method = "BH")
    }
    mro_a_fam <- NULL
    if (!is.null(mro_adj43)) {
      mro_a_fam <- mro_adj43[match(fam_sets, mro_adj43$gene_set_or_panel), , drop = FALSE]
      mro_a_fam$fdr_family_bh <- p.adjust(mro_a_fam$PValue, method = "BH")
    }

    fam_min_fdr_cam <- min(c(cam_fam$fdr_family_bh, fdr_panel_genes), na.rm = TRUE)
    fam_min_genome <- min(tt_u$adj.P.Val[panel_idx], na.rm = TRUE)
    n_sig_genes <- sum(fdr_panel_genes <= 0.05, na.rm = TRUE)

    # Row for gene_panel_summary
    mean_lfc_p <- mean(tt_u$logFC[panel_idx], na.rm = TRUE)
    mean_t_p <- mean(tt_u$t[panel_idx], na.rm = TRUE)
    mean_lfc_adj <- mean(tt_a$logFC[panel_idx], na.rm = TRUE)
    min_p_panel <- min(p_panel_genes, na.rm = TRUE)
    cam_p_row <- cam_fam[cam_fam$gene_set_or_panel == panel_name, ]
    cpr_a_row <- cpr_a_fam[cpr_a_fam$gene_set_or_panel == panel_name, ]

    res_rows[[length(res_rows) + 1]] <- data.frame(
      family = fam,
      contrast_group = cgroup,
      contrast = cname,
      muscle_scope = mscope,
      test_scope = "gene_panel_summary",
      gene_set_or_panel = panel_name,
      n_genes = length(panel_idx),
      direction = ifelse(mean_lfc_p > 0, "Up", "Down"),
      effect_estimate = round(mean_lfc_p, 6),
      stat = round(mean_t_p, 6),
      p_value = min_p_panel,
      fdr_family_bh = min(fdr_panel_genes, na.rm = TRUE),
      min_FDR = fam_min_fdr_cam,
      fdr_genome_min = fam_min_genome,
      n_sig_fdr05_family = n_sig_genes,
      ratio_x_muscle_interaction = rxm_str,
      gr_qc_fkbp5 = gr_info$fkbp5,
      gr_qc_tsc22d3 = gr_info$tsc22d3,
      gr_qc_ddit4 = gr_info$ddit4,
      gr_qc_composite_logfc = round(gr_info$composite, 6),
      resveratrol_corr_r = round(resv_al$r, 6),
      resveratrol_dir_concordance = round(resv_al$dir_conc, 6),
      gr_deconfounded_effect = round(mean_lfc_adj, 6),
      gr_deconfounded_fdr = min(fdr_panel_adj_genes, na.rm = TRUE),
      notes = "GSE227496_in_vivo_extension; no_ethanol_no_IEM; gr_deconfounded_uses_post_treatment_GR_QC_score",
      stringsAsFactors = FALSE
    )

    # Rows for each set in camera_43mice
    for (si in seq_len(nrow(cam_fam))) {
      sname <- cam_fam$gene_set_or_panel[si]
      s_idx <- set_index_list[[sname]]
      resv_s <- get_resv_align(tt_u, tt_resv, s_idx)
      cpr_a_s <- cpr_a_fam[si, ]
      res_rows[[length(res_rows) + 1]] <- data.frame(
        family = fam,
        contrast_group = cgroup,
        contrast = cname,
        muscle_scope = mscope,
        test_scope = "camera_43mice",
        gene_set_or_panel = sname,
        n_genes = cam_fam$NGenes[si],
        direction = cam_fam$Direction[si],
        effect_estimate = round(mean(tt_u$logFC[s_idx], na.rm = TRUE), 6),
        stat = round(ifelse(cam_fam$Direction[si] == "Up", 1, -1) * qnorm(max(cam_fam$PValue[si]/2, 1e-300), lower.tail = FALSE), 6),
        p_value = cam_fam$PValue[si],
        fdr_family_bh = cam_fam$fdr_family_bh[si],
        min_FDR = min(cam_fam$fdr_family_bh, na.rm = TRUE),
        fdr_genome_min = min(tt_u$adj.P.Val[s_idx], na.rm = TRUE),
        n_sig_fdr05_family = sum(cam_fam$fdr_family_bh <= 0.05, na.rm = TRUE),
        ratio_x_muscle_interaction = rxm_str,
        gr_qc_fkbp5 = gr_info$fkbp5,
        gr_qc_tsc22d3 = gr_info$tsc22d3,
        gr_qc_ddit4 = gr_info$ddit4,
        gr_qc_composite_logfc = round(gr_info$composite, 6),
        resveratrol_corr_r = round(resv_s$r, 6),
        resveratrol_dir_concordance = round(resv_s$dir_conc, 6),
        gr_deconfounded_effect = if (!is.null(cam_a_fam)) round(mean(tt_a$logFC[s_idx], na.rm = TRUE), 6) else NA_real_,
        gr_deconfounded_fdr = if (!is.null(cam_a_fam)) cam_a_fam$fdr_family_bh[si] else NA_real_,
        notes = "43-mouse independent camera(inter.gene.cor=NA); GSE227496_in_vivo_extension",
        stringsAsFactors = FALSE
      )

      # Also cameraPR_gls row
      cpr_u_s <- cpr_u_fam[si, ]
      res_rows[[length(res_rows) + 1]] <- data.frame(
        family = fam,
        contrast_group = cgroup,
        contrast = cname,
        muscle_scope = mscope,
        test_scope = "cameraPR_gls",
        gene_set_or_panel = sname,
        n_genes = cpr_u_s$NGenes,
        direction = cpr_u_s$Direction,
        effect_estimate = round(mean(tt_u$logFC[s_idx], na.rm = TRUE), 6),
        stat = round(mean(fit2$t[s_idx, cname], na.rm = TRUE), 6),
        p_value = cpr_u_s$PValue,
        fdr_family_bh = cpr_u_s$fdr_family_bh,
        min_FDR = min(cpr_u_fam$fdr_family_bh, na.rm = TRUE),
        fdr_genome_min = min(tt_u$adj.P.Val[s_idx], na.rm = TRUE),
        n_sig_fdr05_family = sum(cpr_u_fam$fdr_family_bh <= 0.05, na.rm = TRUE),
        ratio_x_muscle_interaction = rxm_str,
        gr_qc_fkbp5 = gr_info$fkbp5,
        gr_qc_tsc22d3 = gr_info$tsc22d3,
        gr_qc_ddit4 = gr_info$ddit4,
        gr_qc_composite_logfc = round(gr_info$composite, 6),
        resveratrol_corr_r = round(resv_s$r, 6),
        resveratrol_dir_concordance = round(resv_s$dir_conc, 6),
        gr_deconfounded_effect = round(mean(tt_a$logFC[s_idx], na.rm = TRUE), 6),
        gr_deconfounded_fdr = cpr_a_s$fdr_family_bh,
        notes = "Joint 86-lib duplicateCorrelation GLS cameraPR cross-check",
        stringsAsFactors = FALSE
      )
    }

    # mroast_43mice rows when computed
    if (!is.null(mro_res)) {
      mro_fam <- mro_res[match(fam_sets, mro_res$gene_set_or_panel), , drop = FALSE]
      mro_fam$fdr_family_bh <- p.adjust(mro_fam$PValue, method = "BH")
      for (si in seq_len(nrow(mro_fam))) {
        sname <- mro_fam$gene_set_or_panel[si]
        s_idx <- set_index_list[[sname]]
        resv_s <- get_resv_align(tt_u, tt_resv, s_idx)
        cpr_a_s <- cpr_a_fam[si, ]
        res_rows[[length(res_rows) + 1]] <- data.frame(
          family = fam,
          contrast_group = cgroup,
          contrast = cname,
          muscle_scope = mscope,
          test_scope = "mroast_43mice",
          gene_set_or_panel = sname,
          n_genes = mro_fam$NGenes[si],
          direction = mro_fam$Direction[si],
          effect_estimate = round(mean(tt_u$logFC[s_idx], na.rm = TRUE), 6),
          stat = round(ifelse(mro_fam$Direction[si] == "Up", mro_fam$PropUp[si], -mro_fam$PropDown[si]), 6),
          p_value = mro_fam$PValue[si],
          fdr_family_bh = mro_fam$fdr_family_bh[si],
          min_FDR = min(mro_fam$fdr_family_bh, na.rm = TRUE),
          fdr_genome_min = min(tt_u$adj.P.Val[s_idx], na.rm = TRUE),
          n_sig_fdr05_family = sum(mro_fam$fdr_family_bh <= 0.05, na.rm = TRUE),
          ratio_x_muscle_interaction = rxm_str,
          gr_qc_fkbp5 = gr_info$fkbp5,
          gr_qc_tsc22d3 = gr_info$tsc22d3,
          gr_qc_ddit4 = gr_info$ddit4,
          gr_qc_composite_logfc = round(gr_info$composite, 6),
          resveratrol_corr_r = round(resv_s$r, 6),
          resveratrol_dir_concordance = round(resv_s$dir_conc, 6),
          gr_deconfounded_effect = if (!is.null(mro_a_fam)) round(mean(tt_a$logFC[s_idx], na.rm = TRUE), 6) else NA_real_,
          gr_deconfounded_fdr = if (!is.null(mro_a_fam)) mro_a_fam$fdr_family_bh[si] else NA_real_,
          notes = "43-mouse independent mroast(nrot=1999); GSE227496_in_vivo_extension",
          stringsAsFactors = FALSE
        )
      }
    }

    # GR_Deconfounded & DEX-invariant rows for JGT_vs_DEX and Ratio_x_Muscle
    if (cname %in% c("JGT02_400_vs_DEX_GA", "JGT03_400_vs_DEX_GA", "JGT04_400_vs_DEX_GA",
                     "JGT02_400_vs_DEX_SO", "JGT03_400_vs_DEX_SO", "JGT04_400_vs_DEX_SO",
                     "JGT_All_vs_DEX_GA", "JGT_All_vs_DEX_SO", "JGT_All_vs_DEX_Avg",
                     "Ratio21_vs_12_x_Muscle_Avg", "Resv_200_vs_DEX_GA", "Resv_200_vs_DEX_SO")) {
      m_key <- if (mscope == "GA") "GA" else if (mscope == "SO") "SO" else "Avg"
      inv_mask <- dex_masks[[m_key]]$invariant

      # Build DEX-invariant indices for all sets in this family
      inv_list <- list()
      for (sname in fam_sets) {
        sub_idx <- intersect(set_index_list[[sname]], which(inv_mask))
        if (length(sub_idx) >= 3) inv_list[[sname]] <- sub_idx
      }
      if (length(inv_list) > 0) {
        cpr_inv <- limma::cameraPR(fit2$t[, cname], index = inv_list)
        cpr_inv$gene_set_or_panel <- rownames(cpr_inv)
        cpr_inv$fdr_family_bh <- p.adjust(cpr_inv$PValue, method = "BH")
        for (si in seq_len(nrow(cpr_inv))) {
          sname <- cpr_inv$gene_set_or_panel[si]
          s_idx <- inv_list[[sname]]
          res_rows[[length(res_rows) + 1]] <- data.frame(
            family = fam,
            contrast_group = "GR_Deconfounded",
            contrast = paste0(cname, "_DEX_invariant"),
            muscle_scope = mscope,
            test_scope = "dex_invariant_subset",
            gene_set_or_panel = sname,
            n_genes = cpr_inv$NGenes[si],
            direction = cpr_inv$Direction[si],
            effect_estimate = round(mean(tt_u$logFC[s_idx], na.rm = TRUE), 6),
            stat = round(mean(fit2$t[s_idx, cname], na.rm = TRUE), 6),
            p_value = cpr_inv$PValue[si],
            fdr_family_bh = cpr_inv$fdr_family_bh[si],
            min_FDR = min(cpr_inv$fdr_family_bh, na.rm = TRUE),
            fdr_genome_min = min(tt_u$adj.P.Val[s_idx], na.rm = TRUE),
            n_sig_fdr05_family = sum(cpr_inv$fdr_family_bh <= 0.05, na.rm = TRUE),
            ratio_x_muscle_interaction = rxm_str,
            gr_qc_fkbp5 = gr_info$fkbp5,
            gr_qc_tsc22d3 = gr_info$tsc22d3,
            gr_qc_ddit4 = gr_info$ddit4,
            gr_qc_composite_logfc = round(gr_info$composite, 6),
            resveratrol_corr_r = round(resv_al$r, 6),
            resveratrol_dir_concordance = round(resv_al$dir_conc, 6),
            gr_deconfounded_effect = round(mean(tt_a$logFC[s_idx], na.rm = TRUE), 6),
            gr_deconfounded_fdr = cpr_a_fam$fdr_family_bh[match(sname, cpr_a_fam$gene_set_or_panel)],
            notes = "Collider-free DEX-invariant subset (DEX FDR>0.20 & |logFC|<0.20)",
            stringsAsFactors = FALSE
          )
        }
      }

      # Also add explicit adjGR cameraPR row under GR_Deconfounded contrast_group
      for (si in seq_len(nrow(cpr_a_fam))) {
        sname <- cpr_a_fam$gene_set_or_panel[si]
        s_idx <- set_index_list[[sname]]
        res_rows[[length(res_rows) + 1]] <- data.frame(
          family = fam,
          contrast_group = "GR_Deconfounded",
          contrast = paste0(cname, "_adjGR"),
          muscle_scope = mscope,
          test_scope = "cameraPR_gls",
          gene_set_or_panel = sname,
          n_genes = cpr_a_fam$NGenes[si],
          direction = cpr_a_fam$Direction[si],
          effect_estimate = round(mean(tt_a$logFC[s_idx], na.rm = TRUE), 6),
          stat = round(mean(fit2_adj$t[s_idx, cname], na.rm = TRUE), 6),
          p_value = cpr_a_fam$PValue[si],
          fdr_family_bh = cpr_a_fam$fdr_family_bh[si],
          min_FDR = min(cpr_a_fam$fdr_family_bh, na.rm = TRUE),
          fdr_genome_min = min(tt_a$adj.P.Val[s_idx], na.rm = TRUE),
          n_sig_fdr05_family = sum(cpr_a_fam$fdr_family_bh <= 0.05, na.rm = TRUE),
          ratio_x_muscle_interaction = rxm_str,
          gr_qc_fkbp5 = sprintf("logFC=%.4f;FDR=%.3e", tt_a["Fkbp5", "logFC"], tt_a["Fkbp5", "adj.P.Val"]),
          gr_qc_tsc22d3 = sprintf("logFC=%.4f;FDR=%.3e", tt_a["Tsc22d3", "logFC"], tt_a["Tsc22d3", "adj.P.Val"]),
          gr_qc_ddit4 = sprintf("logFC=%.4f;FDR=%.3e", tt_a["Ddit4", "logFC"], tt_a["Ddit4", "adj.P.Val"]),
          gr_qc_composite_logfc = round(mean(tt_a[c("Fkbp5", "Tsc22d3", "Ddit4"), "logFC"], na.rm = TRUE), 6),
          resveratrol_corr_r = round(get_resv_align(tt_a, tt_adj_list[[resv_cname]], s_idx)$r, 6),
          resveratrol_dir_concordance = round(get_resv_align(tt_a, tt_adj_list[[resv_cname]], s_idx)$dir_conc, 6),
          gr_deconfounded_effect = round(mean(tt_a$logFC[s_idx], na.rm = TRUE), 6),
          gr_deconfounded_fdr = cpr_a_fam$fdr_family_bh[si],
          notes = "Exploratory post-treatment GR_QC_score covariate adjustment (~0+group_muscle+GR_QC_score); cameraPR ignores inter-gene correlation",
          stringsAsFactors = FALSE
        )
      }

      # Add VIF-adjusted 43-mouse camera_43mice & mroast_43mice for adjGR
      if (!is.null(cam_adj43)) {
        cam_a_fam <- cam_adj43[match(fam_sets, cam_adj43$gene_set_or_panel), , drop = FALSE]
        cam_a_fam$fdr_family_bh <- p.adjust(cam_a_fam$PValue, method = "BH")
        for (si in seq_len(nrow(cam_a_fam))) {
          sname <- cam_a_fam$gene_set_or_panel[si]
          s_idx <- set_index_list[[sname]]
          res_rows[[length(res_rows) + 1]] <- data.frame(
            family = fam,
            contrast_group = "GR_Deconfounded",
            contrast = paste0(cname, "_adjGR"),
            muscle_scope = mscope,
            test_scope = "camera_43mice",
            gene_set_or_panel = sname,
            n_genes = cam_a_fam$NGenes[si],
            direction = cam_a_fam$Direction[si],
            effect_estimate = round(mean(tt_a$logFC[s_idx], na.rm = TRUE), 6),
            stat = round(ifelse(cam_a_fam$Direction[si] == "Up", 1, -1) * qnorm(max(cam_a_fam$PValue[si]/2, 1e-300), lower.tail = FALSE), 6),
            p_value = cam_a_fam$PValue[si],
            fdr_family_bh = cam_a_fam$fdr_family_bh[si],
            min_FDR = min(cam_a_fam$fdr_family_bh, na.rm = TRUE),
            fdr_genome_min = min(tt_a$adj.P.Val[s_idx], na.rm = TRUE),
            n_sig_fdr05_family = sum(cam_a_fam$fdr_family_bh <= 0.05, na.rm = TRUE),
            ratio_x_muscle_interaction = rxm_str,
            gr_qc_fkbp5 = sprintf("logFC=%.4f;FDR=%.3e", tt_a["Fkbp5", "logFC"], tt_a["Fkbp5", "adj.P.Val"]),
            gr_qc_tsc22d3 = sprintf("logFC=%.4f;FDR=%.3e", tt_a["Tsc22d3", "logFC"], tt_a["Tsc22d3", "adj.P.Val"]),
            gr_qc_ddit4 = sprintf("logFC=%.4f;FDR=%.3e", tt_a["Ddit4", "logFC"], tt_a["Ddit4", "adj.P.Val"]),
            gr_qc_composite_logfc = round(mean(tt_a[c("Fkbp5", "Tsc22d3", "Ddit4"), "logFC"], na.rm = TRUE), 6),
            resveratrol_corr_r = round(get_resv_align(tt_a, tt_adj_list[[resv_cname]], s_idx)$r, 6),
            resveratrol_dir_concordance = round(get_resv_align(tt_a, tt_adj_list[[resv_cname]], s_idx)$dir_conc, 6),
            gr_deconfounded_effect = round(mean(tt_a$logFC[s_idx], na.rm = TRUE), 6),
            gr_deconfounded_fdr = cam_a_fam$fdr_family_bh[si],
            notes = "43-mouse VIF-adjusted camera(inter.gene.cor=NA) after GR_QC_score adjustment",
            stringsAsFactors = FALSE
          )
        }
      }
      if (!is.null(mro_adj43)) {
        mro_a_fam <- mro_adj43[match(fam_sets, mro_adj43$gene_set_or_panel), , drop = FALSE]
        mro_a_fam$fdr_family_bh <- p.adjust(mro_a_fam$PValue, method = "BH")
        for (si in seq_len(nrow(mro_a_fam))) {
          sname <- mro_a_fam$gene_set_or_panel[si]
          s_idx <- set_index_list[[sname]]
          res_rows[[length(res_rows) + 1]] <- data.frame(
            family = fam,
            contrast_group = "GR_Deconfounded",
            contrast = paste0(cname, "_adjGR"),
            muscle_scope = mscope,
            test_scope = "mroast_43mice",
            gene_set_or_panel = sname,
            n_genes = mro_a_fam$NGenes[si],
            direction = mro_a_fam$Direction[si],
            effect_estimate = round(mean(tt_a$logFC[s_idx], na.rm = TRUE), 6),
            stat = round(ifelse(mro_a_fam$Direction[si] == "Up", mro_a_fam$PropUp[si], -mro_a_fam$PropDown[si]), 6),
            p_value = mro_a_fam$PValue[si],
            fdr_family_bh = mro_a_fam$fdr_family_bh[si],
            min_FDR = min(mro_a_fam$fdr_family_bh, na.rm = TRUE),
            fdr_genome_min = min(tt_a$adj.P.Val[s_idx], na.rm = TRUE),
            n_sig_fdr05_family = sum(mro_a_fam$fdr_family_bh <= 0.05, na.rm = TRUE),
            ratio_x_muscle_interaction = rxm_str,
            gr_qc_fkbp5 = sprintf("logFC=%.4f;FDR=%.3e", tt_a["Fkbp5", "logFC"], tt_a["Fkbp5", "adj.P.Val"]),
            gr_qc_tsc22d3 = sprintf("logFC=%.4f;FDR=%.3e", tt_a["Tsc22d3", "logFC"], tt_a["Tsc22d3", "adj.P.Val"]),
            gr_qc_ddit4 = sprintf("logFC=%.4f;FDR=%.3e", tt_a["Ddit4", "logFC"], tt_a["Ddit4", "adj.P.Val"]),
            gr_qc_composite_logfc = round(mean(tt_a[c("Fkbp5", "Tsc22d3", "Ddit4"), "logFC"], na.rm = TRUE), 6),
            resveratrol_corr_r = round(get_resv_align(tt_a, tt_adj_list[[resv_cname]], s_idx)$r, 6),
            resveratrol_dir_concordance = round(get_resv_align(tt_a, tt_adj_list[[resv_cname]], s_idx)$dir_conc, 6),
            gr_deconfounded_effect = round(mean(tt_a$logFC[s_idx], na.rm = TRUE), 6),
            gr_deconfounded_fdr = mro_a_fam$fdr_family_bh[si],
            notes = "43-mouse mroast(nrot=1999) after GR_QC_score adjustment",
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
}

out_4fam_df <- rbindlist(res_rows, use.names = TRUE)
stopifnot(all(out_4fam_df$fdr_family_bh >= out_4fam_df$p_value, na.rm = TRUE))
out_4fam_path <- file.path(outputs_dir, "gse227495_4family_results.tsv")
fwrite(out_4fam_df, out_4fam_path, sep = "\t", na = "NA")

out_4fam_genes_df <- rbindlist(gene_panel_rows, use.names = TRUE)
fwrite(out_4fam_genes_df, file.path(outputs_dir, "gse227495_4family_genes.tsv"), sep = "\t", na = "NA")

# -------------------------------------------------------------------------
# 9. Save Companion All-Genes Table (for Cross-Species Concordance & M4 Lock)
# -------------------------------------------------------------------------
om_kept <- ortho_map[match(dge_raw_ids, ortho_map$raw_gene_id), ]
all_genes_df <- data.frame(
  raw_gene_id = dge_raw_ids,
  mgi_symbol = om_kept$mgi_symbol,
  mgi_id = om_kept$mgi_id,
  ensembl_id = om_kept$ensembl_id,
  orthology_type = om_kept$orthology_type,
  human_ortholog = om_kept$human_ortholog,
  human_ensembl_id = om_kept$human_ensembl_id,
  human_entrez_id = om_kept$human_entrez_id,
  ave_expr_log2 = tt_unadj_list[["JGT_All_vs_DEX_Avg"]]$AveExpr,
  stringsAsFactors = FALSE
)

export_cols <- c(
  "DEX_vs_NonTreat_GA", "DEX_vs_NonTreat_SO", "DEX_vs_NonTreat_Avg",
  "JGT_All_vs_DEX_GA", "JGT_All_vs_DEX_SO", "JGT_All_vs_DEX_Avg",
  "JGT02_400_vs_DEX_GA", "JGT03_400_vs_DEX_GA", "JGT04_400_vs_DEX_GA",
  "JGT02_400_vs_DEX_SO", "JGT03_400_vs_DEX_SO", "JGT04_400_vs_DEX_SO",
  "Ratio21_vs_12_x_Muscle_Avg",
  "Resv_200_vs_DEX_GA", "Resv_200_vs_DEX_SO", "Resv_200_vs_DEX_Avg"
)

for (cn in export_cols) {
  tu <- tt_unadj_list[[cn]]
  all_genes_df[[paste0(cn, "_logFC")]] <- tu$logFC
  all_genes_df[[paste0(cn, "_t")]] <- tu$t
  all_genes_df[[paste0(cn, "_p")]] <- tu$P.Value
  all_genes_df[[paste0(cn, "_fdr")]] <- tu$adj.P.Val
}

for (cn in c("JGT_All_vs_DEX_GA", "JGT_All_vs_DEX_SO", "JGT_All_vs_DEX_Avg",
             "JGT02_400_vs_DEX_GA", "JGT03_400_vs_DEX_GA", "JGT04_400_vs_DEX_GA",
             "JGT02_400_vs_DEX_SO", "JGT03_400_vs_DEX_SO", "JGT04_400_vs_DEX_SO",
             "Ratio21_vs_12_x_Muscle_Avg", "Resv_200_vs_DEX_GA", "Resv_200_vs_DEX_SO")) {
  ta <- tt_adj_list[[cn]]
  all_genes_df[[paste0(cn, "_adjGR_logFC")]] <- ta$logFC
  all_genes_df[[paste0(cn, "_adjGR_t")]] <- ta$t
  all_genes_df[[paste0(cn, "_adjGR_p")]] <- ta$P.Value
  all_genes_df[[paste0(cn, "_adjGR_fdr")]] <- ta$adj.P.Val
}

all_genes_df$Ratio_2df_x_Muscle_Avg_F <- f_tab_2df$F
all_genes_df$Ratio_2df_x_Muscle_Avg_p <- f_tab_2df$P.Value
all_genes_df$Ratio_2df_x_Muscle_Avg_fdr <- f_tab_2df$adj.P.Val

fwrite(all_genes_df, file.path(outputs_dir, "gse227495_all_genes_limma.tsv"), sep = "\t", na = "NA")

# -------------------------------------------------------------------------
# 10. Save QC Summary JSON
# -------------------------------------------------------------------------
# Also compute genome-wide Resveratrol alignment for JGT02/03/04 400
resv_genome_align <- list()
for (mus in c("GA", "SO")) {
  rc <- tt_unadj_list[[paste0("Resv_200_vs_DEX_", mus)]]
  for (arm in c("JGT02_400", "JGT03_400", "JGT04_400", "JGT_All")) {
    jc <- tt_unadj_list[[paste0(arm, "_vs_DEX_", mus)]]
    resv_genome_align[[paste0(arm, "_", mus)]] <- list(
      pearson_r = cor(jc$logFC, rc$logFC),
      spearman_rho = cor(jc$logFC, rc$logFC, method = "spearman"),
      dir_concordance = mean(sign(jc$logFC) == sign(rc$logFC))
    )
  }
}

qc_json <- list(
  study = "GSE227495",
  superseries_note = "SubSeries of GSE227496 alongside GSE227494 (C2C12); in vivo oral hot-water extension, NOT external independent replication; contains NO ethanol and NO IEM arms.",
  n_libraries = ncol(raw_mat),
  n_mice = length(unique(coldata$mouse_id)),
  n_raw_genes = nrow(raw_mat),
  n_expressed_genes = n_genes_kept,
  fractional_entries_count = frac_entries,
  fractional_entries_pct = round(frac_pct, 4),
  n_mgi_synonym_resolved = n_syn_resolved,
  n_1to1_human_orthologs_raw = n_1to1,
  n_1to1_human_orthologs_expressed = sum(all_genes_df$orthology_type == "1:1", na.rm = TRUE),
  consensus_corr_unadj = corr_unadj,
  consensus_corr_adjGR = corr_adj,
  lmer_vs_limma_core_r = lmer_corr,
  lmer_max_abs_logfc_diff = max(lmer_df$abs_diff),
  ratio_2df_x_muscle_sig_fdr05 = n_f2_sig,
  ratio_2df_x_muscle_min_fdr = min(f_tab_2df$adj.P.Val),
  gr_qc_score_summary = gr_qc_tests,
  resveratrol_genome_alignment = resv_genome_align,
  n_4family_rows = nrow(out_4fam_df)
)
write_json(qc_json, file.path(outputs_dir, "gse227495_qc_summary.json"), auto_unbox = TRUE, pretty = TRUE)

cat(sprintf("[01 DONE] Wrote %d rows to %s\n", nrow(out_4fam_df), out_4fam_path))
