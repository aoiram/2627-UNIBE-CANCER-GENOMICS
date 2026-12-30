#!/usr/bin/env Rscript
.libPaths(c("/data/users/mvaldivia/2627-UNIBE-CANCER-GENOMICS/r_lib", .libPaths()))

suppressPackageStartupMessages({
  library(MutationalPatterns)
  library(BSgenome)
  library(BSgenome.Hsapiens.UCSC.hg19)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(tidyverse)
  library(gridExtra)
})

outdir  <- "/data/users/mvaldivia/2627-UNIBE-CANCER-GENOMICS/mutational_signatures"
plotdir <- file.path(outdir, "plots")
tabdir  <- file.path(outdir, "tables")
dir.create(plotdir, showWarnings = FALSE, recursive = TRUE)
dir.create(tabdir,  showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# PART 1: 9 Example Cancer Samples (hg19 / GRCh37) — Slides 4, 7, 8
# ==============================================================================
cat("========================================================\n")
cat("PART 1: 9 Example Cancer Samples (hg19 / GRCh37)\n")
cat("========================================================\n")

vcf_dir_9   <- "/data/courses/cancergenomics/2026/mutational_signatures/input"
vcf_files_9 <- sort(list.files(vcf_dir_9, pattern = "\\.vcf$", full.names = TRUE))
sample_names_9 <- sub("\\.vcf$", "", basename(vcf_files_9))

ref_hg19 <- "BSgenome.Hsapiens.UCSC.hg19"
grl_9 <- read_vcfs_as_granges(
  vcf_files_9,
  sample_names_9,
  ref_hg19,
  predefined_dbs_mbs = TRUE
)

cat("Loaded SNV counts per sample:\n")
print(sapply(grl_9, length))

mut_mat_9 <- mut_matrix(vcf_list = grl_9, ref_genome = ref_hg19)
write.table(mut_mat_9, file.path(tabdir, "samples9_96channel_matrix.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

# Slide 7: Plot 96-channel profiles for all 9 samples
p_96_all <- plot_96_profile(mut_mat_9, condensed = TRUE)
ggsave(file.path(plotdir, "01_samples9_96profile.png"), p_96_all,
       width = 12, height = 11, dpi = 200)

# Slide 7: Load COSMIC v3.2 signatures for GRCh37
signatures_37 <- get_known_signatures(genome = "GRCh37")
cat("Loaded GRCh37 COSMIC signatures:", ncol(signatures_37), "\n")

# Default & strict fitting
fit_def_9    <- fit_to_signatures(mut_mat_9, signatures_37)
strict_out_9 <- fit_to_signatures_strict(mut_mat_9, signatures_37, max_delta = 0.004)
fit_str_9    <- strict_out_9$fit_res

# Helper to compute relative contributions (%)
rel_contrib <- function(mat) {
  sweep(mat, 2, colSums(mat), "/") * 100
}

rel_def_9 <- rel_contrib(fit_def_9$contribution)
rel_str_9 <- rel_contrib(fit_str_9$contribution)

write.table(round(rel_def_9, 3), file.path(tabdir, "samples9_default_rel_contrib_pct.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)
write.table(round(rel_str_9, 3), file.path(tabdir, "samples9_strict_rel_contrib_pct.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

# Cosine similarity of reconstructed vs original
cos_def_9 <- diag(cos_sim_matrix(mut_mat_9, fit_def_9$reconstructed))
cos_str_9 <- diag(cos_sim_matrix(mut_mat_9, fit_str_9$reconstructed))

comp_9 <- tibble(
  sample = sample_names_9,
  total_snvs = colSums(mut_mat_9),
  default_n_sigs_gt10pct = colSums(rel_def_9 > 10, na.rm = TRUE),
  strict_n_sigs_gt10pct  = colSums(rel_str_9 > 10, na.rm = TRUE),
  default_n_sigs_nonzero = colSums(rel_def_9 > 0, na.rm = TRUE),
  strict_n_sigs_nonzero  = colSums(rel_str_9 > 0, na.rm = TRUE),
  default_cos_sim = round(cos_def_9, 4),
  strict_cos_sim  = round(cos_str_9, 4)
)
write_tsv(comp_9, file.path(tabdir, "samples9_default_vs_strict_comparison.tsv"))
cat("\n=== 9 Samples: Default vs Strict Fit Comparison ===\n")
print(comp_9, width = 180)

cat("\n=== 9 Samples: Signatures > 10% in STRICT fit ===\n")
for (s in sample_names_9) {
  vals <- sort(rel_str_9[, s][rel_str_9[, s] > 10], decreasing = TRUE)
  cat(sprintf("  %s: %s\n", s, paste(sprintf("%s=%.1f%%", names(vals), vals), collapse = ", ")))
}

# Contribution plots (default vs strict)
p_c_def <- plot_contribution(fit_def_9$contribution, coord_flip = FALSE, mode = "relative") +
  ggtitle("9 Samples — Default Fit (Relative Contribution)")
p_c_str <- plot_contribution(fit_str_9$contribution, coord_flip = FALSE, mode = "relative") +
  ggtitle("9 Samples — Strict Fit (Relative Contribution)")
ggsave(file.path(plotdir, "02a_samples9_contrib_default.png"), p_c_def, width = 10, height = 5, dpi = 200)
ggsave(file.path(plotdir, "02b_samples9_contrib_strict.png"),  p_c_str, width = 10, height = 5, dpi = 200)

# Slide 7: Plot sample_02 with plot_compare_profiles (default & strict)
p_s02_def <- plot_compare_profiles(
  mut_mat_9[, "sample_02"],
  fit_def_9$reconstructed[, "sample_02"],
  profile_names = c("Original (sample_02)", "Reconstructed (Default)"),
  condensed = TRUE
)
p_s02_str <- plot_compare_profiles(
  mut_mat_9[, "sample_02"],
  fit_str_9$reconstructed[, "sample_02"],
  profile_names = c("Original (sample_02)", "Reconstructed (Strict)"),
  condensed = TRUE
)
ggsave(file.path(plotdir, "03a_sample02_compare_default.png"), p_s02_def, width = 11, height = 6, dpi = 200)
ggsave(file.path(plotdir, "03b_sample02_compare_strict.png"),  p_s02_str, width = 11, height = 6, dpi = 200)

# Slide 8A: Cosine similarities between the 9 samples
cos_samples_9 <- cos_sim_matrix(mut_mat_9, mut_mat_9)
write.table(round(cos_samples_9, 4), file.path(tabdir, "samples9_pairwise_cosine_sim.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)
cat("\n=== Slide 8A: Pairwise Cosine Similarity (9 samples) ===\n")
print(round(cos_samples_9, 3))

p_cos_s <- plot_cosine_heatmap(cos_samples_9, cluster_rows = TRUE, cluster_cols = TRUE, plot_values = TRUE) +
  ggtitle("Pairwise Cosine Similarity Between the 9 Samples")
ggsave(file.path(plotdir, "04_samples9_pairwise_cosine_heatmap.png"), p_cos_s, width = 8, height = 7, dpi = 200)

# Slide 8B: Cosine similarities between 9 samples and COSMIC signatures
cos_vs_cosmic_9 <- cos_sim_matrix(mut_mat_9, signatures_37)
write.table(round(cos_vs_cosmic_9, 4), file.path(tabdir, "samples9_vs_cosmic_cosine_sim.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

cat("\n=== Slide 8B: Top 3 COSMIC Signatures by Cosine Similarity per Sample ===\n")
for (s in sample_names_9) {
  top3 <- sort(cos_vs_cosmic_9[s, ], decreasing = TRUE)[1:3]
  cat(sprintf("  %s: %s\n", s, paste(sprintf("%s=%.3f", names(top3), top3), collapse = ", ")))
}

# Keep signatures with cos_sim >= 0.5 in at least one sample for readable heatmap
sig_keep <- colnames(cos_vs_cosmic_9)[apply(cos_vs_cosmic_9, 2, max) >= 0.5]
p_cos_c <- plot_cosine_heatmap(cos_vs_cosmic_9[, sig_keep, drop = FALSE],
                               cluster_rows = TRUE, cluster_cols = TRUE, plot_values = TRUE) +
  ggtitle("Cosine Similarity: 9 Samples vs COSMIC v3.2 (max >= 0.5)")
ggsave(file.path(plotdir, "05_samples9_vs_cosmic_heatmap.png"), p_cos_c, width = 12, height = 6, dpi = 200)


# ==============================================================================
# PART 2: Head and Neck Cancer Sample AD2881 (hg38 / GRCh38) — Slides 9, 10, 11
# ==============================================================================
cat("\n========================================================\n")
cat("PART 2: Head and Neck Cancer Sample AD2881 (hg38 / GRCh38)\n")
cat("========================================================\n")

ad2881_vcf <- "/data/courses/cancergenomics/2026/VEP/input/Panagiotis_Chouvardas_2026/AD2881.PASS.vcf.gz"
ref_hg38   <- "BSgenome.Hsapiens.UCSC.hg38"

grl_ad <- read_vcfs_as_granges(
  ad2881_vcf,
  "AD2881",
  ref_hg38,
  predefined_dbs_mbs = TRUE
)
cat("Loaded AD2881 SNV count:", length(grl_ad[[1]]), "\n")

mut_mat_ad <- mut_matrix(vcf_list = grl_ad, ref_genome = ref_hg38)
write.table(mut_mat_ad, file.path(tabdir, "ad2881_96channel_matrix.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

# Slide 10: Plot 96-channel mutational profile for AD2881
p_ad_96 <- plot_96_profile(mut_mat_ad, condensed = TRUE) +
  ggtitle("AD2881 (HNSCC) — 96-Channel Mutational Profile")
ggsave(file.path(plotdir, "06_ad2881_96profile.png"), p_ad_96, width = 11, height = 4, dpi = 200)

# Slide 10: Load COSMIC v3.2 signatures for GRCh38
signatures_38 <- get_known_signatures(genome = "GRCh38")
rownames(signatures_38) <- rownames(mut_mat_ad)

fit_def_ad    <- fit_to_signatures(mut_mat_ad, signatures_38)
strict_out_ad <- fit_to_signatures_strict(mut_mat_ad, signatures_38, max_delta = 0.004)
fit_str_ad    <- strict_out_ad$fit_res

rel_def_ad <- rel_contrib(fit_def_ad$contribution)
rel_str_ad <- rel_contrib(fit_str_ad$contribution)

cos_def_ad <- cos_sim(mut_mat_ad[, 1], fit_def_ad$reconstructed[, 1])
cos_str_ad <- cos_sim(mut_mat_ad[, 1], fit_str_ad$reconstructed[, 1])

cat("\n=== AD2881: Default vs Strict Fit ===\n")
cat(sprintf("Default fit: %d signatures > 10%% (%d non-zero), cosine similarity = %.4f\n",
            sum(rel_def_ad[, 1] > 10), sum(rel_def_ad[, 1] > 0), cos_def_ad))
cat("  Default > 5%:\n")
print(round(sort(rel_def_ad[, 1][rel_def_ad[, 1] > 5], decreasing = TRUE), 2))

cat(sprintf("\nStrict fit:  %d signatures > 10%% (%d non-zero), cosine similarity = %.4f\n",
            sum(rel_str_ad[, 1] > 10), sum(rel_str_ad[, 1] > 0), cos_str_ad))
cat("  Strict (all non-zero):\n")
strict_nonzero_ad <- sort(rel_str_ad[, 1][rel_str_ad[, 1] > 0], decreasing = TRUE)
print(round(strict_nonzero_ad, 2))

ad_comp_tbl <- tibble(
  signature = rownames(rel_def_ad),
  default_abs = fit_def_ad$contribution[, 1],
  default_pct = round(rel_def_ad[, 1], 3),
  strict_abs  = fit_str_ad$contribution[, 1],
  strict_pct  = round(rel_str_ad[, 1], 3)
) %>%
  filter(default_pct > 0 | strict_pct > 0) %>%
  arrange(desc(strict_pct), desc(default_pct))
write_tsv(ad_comp_tbl, file.path(tabdir, "ad2881_default_vs_strict_signatures.tsv"))

# Compare reconstructed vs original for AD2881
p_ad_def <- plot_compare_profiles(
  mut_mat_ad[, 1], fit_def_ad$reconstructed[, 1],
  profile_names = c("Original (AD2881)", "Reconstructed (Default)"),
  condensed = TRUE
)
p_ad_str <- plot_compare_profiles(
  mut_mat_ad[, 1], fit_str_ad$reconstructed[, 1],
  profile_names = c("Original (AD2881)", "Reconstructed (Strict)"),
  condensed = TRUE
)
ggsave(file.path(plotdir, "07a_ad2881_compare_default.png"), p_ad_def, width = 11, height = 6, dpi = 200)
ggsave(file.path(plotdir, "07b_ad2881_compare_strict.png"),  p_ad_str, width = 11, height = 6, dpi = 200)

# Slide 11: Plot the mutational profiles of the top 2 signatures from the strict fit
top2_sigs <- names(strict_nonzero_ad)[1:2]
cat("\n=== Slide 11: Top 2 Strict-Fit Signatures for AD2881 ===\n")
cat("Top 2 signatures:", paste(top2_sigs, collapse = ", "), "\n")
cat(sprintf("Cosine similarity between %s and %s: %.4f\n",
            top2_sigs[1], top2_sigs[2],
            cos_sim(signatures_38[, top2_sigs[1]], signatures_38[, top2_sigs[2]])))

p_top2_cmp <- plot_compare_profiles(
  signatures_38[, top2_sigs[1]],
  signatures_38[, top2_sigs[2]],
  profile_names = top2_sigs,
  condensed = TRUE
)
ggsave(file.path(plotdir, "08a_ad2881_top2_strict_sigs_compare.png"), p_top2_cmp, width = 11, height = 6, dpi = 200)

p_top2_prof <- plot_96_profile(signatures_38[, top2_sigs, drop = FALSE], condensed = TRUE) +
  ggtitle(paste("Top 2 Strict-Fit COSMIC Signatures in AD2881:", paste(top2_sigs, collapse = " & ")))
ggsave(file.path(plotdir, "08b_ad2881_top2_strict_sigs_profiles.png"), p_top2_prof, width = 11, height = 5, dpi = 200)

# Slide 11: Bootstrapped fitting (strict)
set.seed(42)
contri_boots <- fit_to_signatures_bootstrapped(
  mut_mat_ad,
  signatures_38,
  n_boots = 100,
  method = "strict"
)

p_boot_bar <- plot_bootstrapped_contribution(contri_boots) +
  ggtitle("AD2881 — Bootstrapped Strict Signature Fitting (n = 100)")
p_boot_dot <- plot_bootstrapped_contribution(contri_boots, plot_type = "dotplot") +
  ggtitle("AD2881 — Bootstrapped Strict Signature Fitting (Dotplot, n = 100)")
ggsave(file.path(plotdir, "09a_ad2881_bootstrapped_strict.png"),  p_boot_bar, width = 10, height = 5, dpi = 200)
ggsave(file.path(plotdir, "09b_ad2881_bootstrapped_dotplot.png"), p_boot_dot, width = 10, height = 5, dpi = 200)

# Summarize bootstrap results
boot_rel <- sweep(contri_boots, 1, rowSums(contri_boots), "/") * 100
boot_summary <- tibble(
  signature = colnames(boot_rel),
  pct_boots_nonzero = round(colMeans(boot_rel > 0) * 100, 1),
  mean_pct   = round(colMeans(boot_rel), 2),
  sd_pct     = round(apply(boot_rel, 2, sd), 2),
  median_pct = round(apply(boot_rel, 2, median), 2)
) %>%
  filter(pct_boots_nonzero > 0) %>%
  arrange(desc(mean_pct))

write_tsv(boot_summary, file.path(tabdir, "ad2881_bootstrapped_strict_summary.tsv"))
cat("\n=== Slide 11: Bootstrapped Strict Fitting Summary (n=100) ===\n")
print(boot_summary, n = 30, width = 150)

cat("\nALL DONE! Outputs saved to:", outdir, "\n")
