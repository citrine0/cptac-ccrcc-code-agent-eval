#!/usr/bin/env Rscript
# CPTAC ccRCC multi-hop reference analysis for a Code Agent evaluation case.
#
# This is the executable reference implementation for the reasoning spine in
# Block 4. It deliberately uses base R so the verifier can run without a
# Bioconductor environment. Matrices are read from data/*.tsv and only derived
# result tables are written to out/.
#
# The four evidence hops:
#   hop1  CNV        -> RNA        (cis dosage effect; per-gene correlation)
#   hop2  RNA        -> protein    (incomplete coupling / attenuation)
#   dx    tumor vs normal          (protein-level contrast)
#   hop3  protein    -> phospho    (abundance coupling, not pathway activation)
#
# Usage: Rscript gold/multihop_analysis.R
args     <- commandArgs(trailingOnly = TRUE)
base_dir <- dirname(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
if (is.na(base_dir) || base_dir == "") base_dir <- "."
data_dir <- file.path(base_dir, "data")
out_dir  <- file.path(base_dir, "out")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ------- IO helpers (base R only) -------------------------------------------
read_matrix <- function(name) {
  fp <- file.path(data_dir, paste0(name, ".tsv"))
  if (!file.exists(fp)) stop(sprintf("missing matrix: %s", fp))
  m <- read.delim(fp, row.names = 1, check.names = FALSE)
  as.data.frame(m)
}

# cptac indexes normal samples with a '.N' suffix.
is_normal    <- function(ids) grepl("\\.N$", ids)

# cptac column headers are 'gene|ID' tuples, but the ID namespace differs by
# layer (CNV/RNA carry ENSG with different versions, protein carries ENSP), so
# the shared join key is the bare gene symbol. Duplicate features and phospho
# sites are averaged per gene for this compact evaluation case. The phospho
# aggregate measures abundance coupling; it is not a site-activity estimate.
collapse_by_gene <- function(df) {
  genes <- sub("\\|.*$", "", colnames(df))
  ug <- unique(genes)
  agg <- sapply(ug, function(g) {
    cols <- which(genes == g)
    if (length(cols) == 1) df[[cols]] else rowMeans(df[, cols, drop = FALSE], na.rm = TRUE)
  })
  agg <- as.data.frame(agg, check.names = FALSE)
  rownames(agg) <- rownames(df)
  colnames(agg) <- ug
  agg
}

paired_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10) return(c(r = NA_real_, p = NA_real_, n = sum(ok)))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "pearson"))
  c(r = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}

# ------- load ---------------------------------------------------------------
cat("[gold] loading matrices from", data_dir, "\n")
cnv  <- collapse_by_gene(read_matrix("cnv"))
rna  <- collapse_by_gene(read_matrix("transcriptomics"))
pro  <- collapse_by_gene(read_matrix("proteomics"))
phg  <- collapse_by_gene(read_matrix("phosphoproteomics"))

# tumor-only sample space, aligned across layers by Patient_ID
tumor_ids <- function(df) rownames(df)[!is_normal(rownames(df))]
common_t  <- Reduce(intersect, list(tumor_ids(cnv), tumor_ids(rna), tumor_ids(pro)))
cat("[gold] tumor samples common to CNV/RNA/protein:", length(common_t), "\n")

sub_rows <- function(df, ids) df[match(ids, rownames(df)), , drop = FALSE]
cnv_t <- sub_rows(cnv, common_t)
rna_t <- sub_rows(rna, common_t)
pro_t <- sub_rows(pro, common_t)

# ------- hop1 + hop2 per gene: only genes present in all three layers -------
genes <- Reduce(intersect, list(colnames(cnv_t), colnames(rna_t), colnames(pro_t)))
cat("[gold] genes measured in CNV+RNA+protein:", length(genes), "\n")

rows <- vector("list", length(genes))
for (i in seq_along(genes)) {
  g <- genes[i]
  h1 <- paired_cor(cnv_t[[g]], rna_t[[g]])   # CNV -> RNA   (dosage into transcript)
  h2 <- paired_cor(rna_t[[g]], pro_t[[g]])   # RNA -> protein (translational coupling)
  h3 <- paired_cor(cnv_t[[g]], pro_t[[g]])   # CNV -> protein (dosage that survives to protein)
  rows[[i]] <- data.frame(
    gene = g,
    cnv_rna_r = h1["r"], cnv_rna_p = h1["p"],
    rna_pro_r = h2["r"], rna_pro_p = h2["p"],
    cnv_pro_r = h3["r"], cnv_pro_p = h3["p"],
    n = h2["n"], stringsAsFactors = FALSE
  )
}
tab <- do.call(rbind, rows)
tab <- tab[is.finite(tab$cnv_rna_r) & is.finite(tab$rna_pro_r) & is.finite(tab$cnv_pro_r), ]
tab$cnv_rna_padj <- p.adjust(tab$cnv_rna_p, "BH")
tab$rna_pro_padj <- p.adjust(tab$rna_pro_p, "BH")
tab$cnv_pro_padj <- p.adjust(tab$cnv_pro_p, "BH")
write.csv(tab, file.path(out_dir, "hop_correlations.csv"), row.names = FALSE)

# ------- two distinct, real regularities (grounded proof, real numbers) ------
# (1) ATTENUATION: copy-number dosage is strong at RNA but BUFFERED before
#     protein, so median CNV~protein < median CNV~RNA (Goncalves 2017; Clark 2019).
# (2) INCOMPLETE mRNA->protein coupling: median RNA~protein r is modest, the
#     squared median correlation is low, and a real fraction of genes are not
#     significantly coupled. This does not equal the median per-gene r-squared.
med <- function(x) round(median(x, na.rm = TRUE), 4)
decoupling <- data.frame(
  n_genes                  = nrow(tab),
  median_cnv_rna_r         = med(tab$cnv_rna_r),
  median_cnv_pro_r         = med(tab$cnv_pro_r),   # attenuation endpoint
  median_rna_pro_r         = med(tab$rna_pro_r),
  attenuation_cnv_drop     = round(med(tab$cnv_rna_r) - med(tab$cnv_pro_r), 4),
  squared_median_rna_pro_r = round(med(tab$rna_pro_r)^2, 4),
  frac_rna_pro_pos         = round(mean(tab$rna_pro_r > 0, na.rm = TRUE), 4),
  frac_rna_pro_not_sig     = round(mean(tab$rna_pro_padj >= 0.05, na.rm = TRUE), 4)
)
write.csv(decoupling, file.path(out_dir, "decoupling_summary.csv"), row.names = FALSE)
cat(sprintf("[gold] median r: CNV~RNA=%.3f  CNV~protein=%.3f  RNA~protein=%.3f\n",
            decoupling$median_cnv_rna_r, decoupling$median_cnv_pro_r,
            decoupling$median_rna_pro_r))

# ------- cis-coupled, protein-up candidate ranking --------------------------
# This is an association filter, not evidence of amplification, causality or
# druggability: strong cis dosage coupling (CNV->RNA) AND protein tumor-up.
# tumor vs normal at protein level:
pro_all_ids   <- rownames(pro)
pro_normal    <- pro[is_normal(pro_all_ids), , drop = FALSE]
pro_tumor     <- pro[!is_normal(pro_all_ids), , drop = FALSE]
have_normal   <- nrow(pro_normal) >= 5

tn <- data.frame(gene = tab$gene, stringsAsFactors = FALSE)
tn$protein_tumor_up_logfc <- NA_real_
tn$protein_tn_p           <- NA_real_
if (have_normal) {
  for (i in seq_len(nrow(tn))) {
    g <- tn$gene[i]
    if (!(g %in% colnames(pro))) next
    xt <- pro_tumor[[g]]; xn <- pro_normal[[g]]
    xt <- xt[is.finite(xt)]; xn <- xn[is.finite(xn)]
    if (length(xt) >= 5 && length(xn) >= 5) {
      tt <- suppressWarnings(t.test(xt, xn))
      tn$protein_tumor_up_logfc[i] <- unname(tt$estimate[1] - tt$estimate[2])
      tn$protein_tn_p[i]           <- tt$p.value
    }
  }
  tn$protein_tn_padj <- p.adjust(tn$protein_tn_p, "BH")
} else {
  tn$protein_tn_padj <- NA_real_
  cat("[gold] WARN: <5 normal protein samples; tumor/normal contrast skipped\n")
}

cand <- merge(tab, tn, by = "gene")
# candidate flag: cis-coupled (CNV->RNA strong) AND protein higher in tumor
cand$is_candidate <- with(cand,
  is.finite(cnv_rna_r) & cnv_rna_r > 0.3 & cnv_rna_padj < 0.05 &
  is.finite(protein_tumor_up_logfc) & protein_tumor_up_logfc > 0 &
  is.finite(protein_tn_padj) & protein_tn_padj < 0.05)
cand <- cand[order(-cand$cnv_rna_r), ]
write.csv(cand, file.path(out_dir, "cis_protein_candidates.csv"), row.names = FALSE)
cat("[gold] candidates passing cis+protein-up gate:",
    sum(cand$is_candidate, na.rm = TRUE), "\n")

# ------- hop3: does gene-level phospho abundance track protein abundance? ----
top <- head(cand$gene[which(cand$is_candidate)], 20)
ph_rows <- list()
for (g in top) {
  if (!(g %in% colnames(phg))) next
  ids <- intersect(common_t, rownames(phg))
  pr  <- pro_t[match(ids, common_t), g]
  ppg <- phg[match(ids, rownames(phg)), g]
  h3  <- paired_cor(pr, ppg)   # protein -> phospho (abundance-driven?)
  ph_rows[[g]] <- data.frame(gene = g, pro_phospho_r = h3["r"],
                             pro_phospho_p = h3["p"], n = h3["n"])
}
if (length(ph_rows)) {
  ph_tab <- do.call(rbind, ph_rows)
  write.csv(ph_tab, file.path(out_dir, "hop3_protein_phospho.csv"), row.names = FALSE)
  cat("[gold] hop3 written for", nrow(ph_tab), "candidate(s)\n")
} else {
  cat("[gold] hop3: no top candidate had matching phospho signal\n")
}

cat("[gold] DONE\n")
