#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggbeeswarm)
})

outdir <- "/data/users/mvaldivia/2627-UNIBE-CANCER-GENOMICS/ad2881_prioritization"
plotdir <- file.path(outdir, "plots")
dir.create(plotdir, showWarnings = FALSE, recursive = TRUE)

vep_all_path  <- file.path(outdir, "AD2881_PASS_vep_clinvar.txt")
vep_filt_path <- file.path(outdir, "AD2881_PASS_vep_clinvar_filtered.txt")
cgl_path      <- "/data/courses/cancergenomics/2026/VEP/cancerGeneList.txt"

extract_field <- function(extra_vec, field) {
  str_match(extra_vec, paste0("(?:^|;)", field, "=([^;]+)"))[, 2]
}

parse_vep <- function(path) {
  df <- read_tsv(path, comment = "##", show_col_types = FALSE)
  # Rename first column if it starts with '#'
  names(df)[1] <- sub("^#", "", names(df)[1])

  chr_levels <- c(paste0("chr", 1:22), "chrX", "chrY", "chrM")

  df <- df %>%
    separate(Location, into = c("chr", "position"), sep = ":", remove = FALSE) %>%
    mutate(
      chr_clean = factor(chr, levels = chr_levels),
      IMPACT = extract_field(Extra, "IMPACT"),
      SYMBOL = extract_field(Extra, "SYMBOL"),
      VARIANT_CLASS = extract_field(Extra, "VARIANT_CLASS"),
      BIOTYPE = extract_field(Extra, "BIOTYPE"),
      CANONICAL = extract_field(Extra, "CANONICAL"),
      HGVSc = extract_field(Extra, "HGVSc"),
      HGVSp = extract_field(Extra, "HGVSp"),
      gnomADg_AF = as.numeric(extract_field(Extra, "gnomADg_AF")),
      gnomADe_AF = as.numeric(extract_field(Extra, "gnomADe_AF")),
      ClinVar_CLNSIG = extract_field(Extra, "ClinVar_CLNSIG"),
      ClinVar_CLNREVSTAT = extract_field(Extra, "ClinVar_CLNREVSTAT"),
      ClinVar_CLNDN = extract_field(Extra, "ClinVar_CLNDN"),
      SIFT_raw = extract_field(Extra, "SIFT"),
      PolyPhen_raw = extract_field(Extra, "PolyPhen")
    ) %>%
    separate(SIFT_raw, into = c("SIFT", "SIFT_score"), sep = "\\(", fill = "right") %>%
    mutate(SIFT_score = as.numeric(gsub("\\)", "", SIFT_score))) %>%
    separate(PolyPhen_raw, into = c("PolyPhen", "PolyPhen_score"), sep = "\\(", fill = "right") %>%
    mutate(PolyPhen_score = as.numeric(gsub("\\)", "", PolyPhen_score)))

  df
}

cat("=== Loading VEP files ===\n")
vep_all  <- parse_vep(vep_all_path)
vep_filt <- parse_vep(vep_filt_path)

cat("Total annotated variants (--pick):", nrow(vep_all), "\n")
cat("Total filtered variants:          ", nrow(vep_filt), "\n")
cat("Retention rate (%):               ", round(100 * nrow(vep_filt) / nrow(vep_all), 3), "%\n\n")

cat("=== Variant classes (ALL) ===\n")
print(vep_all %>% count(VARIANT_CLASS, sort = TRUE))
cat("\n=== Variant classes (FILTERED) ===\n")
print(vep_filt %>% count(VARIANT_CLASS, sort = TRUE))

cat("\n=== IMPACT (ALL) ===\n")
print(vep_all %>% count(IMPACT, sort = TRUE))
cat("\n=== IMPACT (FILTERED) ===\n")
print(vep_filt %>% count(IMPACT, sort = TRUE))

cat("\n=== ClinVar_CLNSIG (FILTERED, non-NA) ===\n")
print(vep_filt %>% filter(!is.na(ClinVar_CLNSIG)) %>% count(ClinVar_CLNSIG, sort = TRUE))

cat("\n=== SIFT (FILTERED, non-NA) ===\n")
print(vep_filt %>% filter(!is.na(SIFT)) %>% count(SIFT, sort = TRUE))

cat("\n=== PolyPhen (FILTERED, non-NA) ===\n")
print(vep_filt %>% filter(!is.na(PolyPhen)) %>% count(PolyPhen, sort = TRUE))

vep_all_long  <- vep_all  %>% separate_rows(Consequence, sep = ",")
vep_filt_long <- vep_filt %>% separate_rows(Consequence, sep = ",")

cat("\n=== Top Consequences (FILTERED) ===\n")
print(vep_filt_long %>% count(Consequence, sort = TRUE) %>% head(20))

# --- Plot 1: Variant classes (All vs Filtered) ---
p1 <- bind_rows(
  vep_all  %>% mutate(Dataset = "All PASS variants"),
  vep_filt %>% mutate(Dataset = "Filtered variants")
) %>%
  count(Dataset, VARIANT_CLASS) %>%
  ggplot(aes(x = reorder(VARIANT_CLASS, n), y = n, fill = Dataset)) +
  geom_col(show.legend = FALSE) +
  coord_flip() +
  facet_wrap(~ Dataset, scales = "free_x") +
  theme_linedraw(base_size = 11) +
  labs(title = "AD2881: Variant Classes (All PASS vs Filtered)",
       x = "Variant Class", y = "Variant Count")
ggsave(file.path(plotdir, "01_variant_classes.png"), p1, width = 9, height = 4, dpi = 200)

# --- Plot 2a: Consequences (All PASS) ---
p2a <- vep_all_long %>%
  count(Consequence) %>%
  ggplot(aes(x = reorder(Consequence, n), y = n)) +
  geom_col(fill = "#3B7EA1") +
  coord_flip() +
  theme_linedraw(base_size = 10) +
  labs(title = "AD2881: Distribution of Variant Consequences (All PASS)",
       x = "Consequence Type", y = "Count")
ggsave(file.path(plotdir, "02a_consequences_all.png"), p2a, width = 8, height = 6, dpi = 200)

# --- Plot 2b: Consequences (Filtered) ---
p2b <- vep_filt_long %>%
  count(Consequence, IMPACT) %>%
  ggplot(aes(x = reorder(Consequence, n), y = n, fill = IMPACT)) +
  geom_col() +
  coord_flip() +
  theme_linedraw(base_size = 10) +
  labs(title = "AD2881: Distribution of Variant Consequences (Filtered)",
       x = "Consequence Type", y = "Count", fill = "IMPACT")
ggsave(file.path(plotdir, "02b_consequences_filtered.png"), p2b, width = 8, height = 5.5, dpi = 200)

# --- Plot 3: Filtered variants by chromosome ---
p3 <- vep_filt %>%
  filter(!is.na(chr_clean)) %>%
  count(chr_clean, IMPACT) %>%
  ggplot(aes(x = chr_clean, y = n, fill = IMPACT)) +
  geom_col() +
  theme_linedraw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "AD2881: Filtered Variants by Chromosome",
       x = "Chromosome", y = "Count", fill = "IMPACT")
ggsave(file.path(plotdir, "03_filtered_by_chromosome.png"), p3, width = 9, height = 4.5, dpi = 200)

# --- Plot 4: SIFT and PolyPhen distributions (Filtered) ---
p4a <- vep_filt %>%
  filter(!is.na(SIFT)) %>%
  ggplot(aes(x = SIFT, y = SIFT_score, color = SIFT)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
  theme_linedraw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none") +
  labs(title = "SIFT Predictions (Filtered)", x = "SIFT Category", y = "SIFT Score")

p4b <- vep_filt %>%
  filter(!is.na(PolyPhen)) %>%
  ggplot(aes(x = PolyPhen, y = PolyPhen_score, color = PolyPhen)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
  theme_linedraw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none") +
  labs(title = "PolyPhen Predictions (Filtered)", x = "PolyPhen Category", y = "PolyPhen Score")

p4 <- gridExtra::grid.arrange(p4a, p4b, ncol = 2)
ggsave(file.path(plotdir, "04_sift_polyphen_filtered.png"), p4, width = 10, height = 4.5, dpi = 200)

# --- Plot 5: ClinVar interpretations (Filtered) ---
clin_df <- vep_filt %>%
  mutate(ClinVar_label = replace_na(ClinVar_CLNSIG, "Not in ClinVar")) %>%
  count(ClinVar_label, sort = TRUE)

p5 <- ggplot(clin_df, aes(x = reorder(ClinVar_label, n), y = n)) +
  geom_col(fill = "#D95F02") +
  coord_flip() +
  theme_linedraw(base_size = 10) +
  labs(title = "AD2881: ClinVar Interpretations (Filtered Variants)",
       x = "ClinVar Clinical Significance", y = "Variant Count")
ggsave(file.path(plotdir, "05_clinvar_filtered.png"), p5, width = 8, height = 4.5, dpi = 200)

# --- Plot 6: gnomADg_AF vs IMPACT (Filtered) ---
af_df <- vep_filt %>%
  mutate(AF_plot = coalesce(gnomADg_AF, gnomADe_AF)) %>%
  filter(!is.na(AF_plot))
if (nrow(af_df) > 0) {
  min_pos <- min(c(af_df$AF_plot[af_df$AF_plot > 0], 1e-8), na.rm = TRUE)
  af_df$AF_plot[af_df$AF_plot == 0] <- min_pos
  p6 <- ggplot(af_df, aes(x = IMPACT, y = AF_plot, color = IMPACT)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.3) +
    geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
    scale_y_log10() +
    theme_linedraw(base_size = 10) +
    theme(legend.position = "none") +
    labs(title = "AD2881: Population Allele Frequency by IMPACT (Filtered)",
         x = "IMPACT", y = "gnomAD AF (log10)")
  ggsave(file.path(plotdir, "06_gnomad_af_by_impact.png"), p6, width = 7, height = 4.5, dpi = 200)
}

# --- Compare filtered hits with cancerGeneList.txt ---
cgl <- read_tsv(cgl_path, show_col_types = FALSE)
names(cgl) <- trimws(names(cgl))

driver_hits <- vep_filt %>%
  inner_join(cgl, by = c("SYMBOL" = "Hugo Symbol")) %>%
  mutate(
    is_pathogenic = grepl("pathogenic", replace_na(ClinVar_CLNSIG, ""), ignore.case = TRUE),
    impact_rank = case_when(
      IMPACT == "HIGH" ~ 1L,
      IMPACT == "MODERATE" ~ 2L,
      IMPACT == "LOW" ~ 3L,
      TRUE ~ 4L
    ),
    af_any = coalesce(gnomADg_AF, gnomADe_AF, 0)
  ) %>%
  arrange(desc(is_pathogenic), impact_rank, desc(`# of occurrence within resources (Column K-P)`), af_any, SIFT_score)

write_tsv(driver_hits, file.path(outdir, "ad2881_driver_hits.tsv"))

cat("\n=== Cancer Driver Gene Hits in Filtered AD2881 Variants ===\n")
cat("Total filtered variants in cancerGeneList.txt:", nrow(driver_hits), "\n")
cat("Unique cancer driver genes hit:", n_distinct(driver_hits$SYMBOL), "\n\n")

summary_cols <- driver_hits %>%
  select(
    Uploaded_variation, Location, SYMBOL, `Gene Type`,
    Consequence, IMPACT, HGVSp,
    SIFT, SIFT_score, PolyPhen, PolyPhen_score,
    ClinVar_CLNSIG, ClinVar_CLNDN,
    gnomADg_AF, gnomADe_AF,
    resources = `# of occurrence within resources (Column K-P)`,
    OncoKB = `OncoKB Annotated`,
    COSMIC = `COSMIC CGC (v99)`
  )

print(summary_cols, n = 60, width = 220)
write_tsv(summary_cols, file.path(outdir, "ad2881_driver_hits_summary.tsv"))
cat("\nDone! Plots saved to:", plotdir, "\n")
