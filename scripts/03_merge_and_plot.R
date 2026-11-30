#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
})

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

meta <- read_csv("data/Metadata.csv", show_col_types = FALSE)

summary_files <- Sys.glob("results/summary_*.tsv")
if (length(summary_files) == 0) {
  stop("No results/summary_*.tsv files found.")
}

logs <- bind_rows(lapply(summary_files, function(f) {
  read_tsv(f, show_col_types = FALSE)
})) %>%
  distinct(Run, .keep_all = TRUE)

merged <- meta %>%
  left_join(logs, by = "Run") %>%
  mutate(
    Cohort_Group = ifelse(is.na(Cohort_Group),
      ifelse(`SRA Study` == "ERP177013", "Primary_Tissue", "Negative_Control_CellLine"),
      Cohort_Group
    ),
    Tissue_Status = ifelse(is.na(Tissue_Status),
      ifelse(grepl("^GT", Sample_name), "Tumor_GT",
        ifelse(grepl("^GN", Sample_name), "Normal_GN", paste0("CellLine_", cell_line))),
      Tissue_Status
    ),
    Hit_Flag = ifelse(is.na(Hit_Flag), 0L, as.integer(Hit_Flag)),
    NonHost_Pct = ifelse(is.na(NonHost_Pct), 0, as.numeric(NonHost_Pct))
  )

write_tsv(merged, "results/merged_cohort_summary.tsv")

# Plot 1: Non-host read retention (%) across cohort groups
p1 <- ggplot(merged, aes(x = Tissue_Status, y = NonHost_Pct, fill = Cohort_Group)) +
  geom_boxplot(outlier.alpha = 0.6) +
  theme_bw(base_size = 12) +
  labs(
    title = "Non-Host Read Retention After GRCh38 Depletion",
    subtitle = "Primary gastric FFPE tissue (GT/GN) vs. cell-line negative controls",
    x = "Sample Group",
    y = "Non-Host Reads (%)",
    fill = "Cohort Tier"
  ) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

ggsave("results/figures/01_nonhost_retention_by_group.png", p1, width = 8, height = 5, dpi = 300)

# Plot 2: Obelisk/Oblin signal counts by sample group
p2 <- ggplot(merged, aes(x = Tissue_Status, y = Obelisk_Mapped_Reads + 1, color = Cohort_Group)) +
  geom_jitter(width = 0.2, height = 0, alpha = 0.75, size = 2) +
  scale_y_log10() +
  theme_bw(base_size = 12) +
  labs(
    title = "Candidate Obelisk / Oblin Signal Across Cohort",
    subtitle = "log10(signal + 1) by tissue status and negative control group",
    x = "Sample Group",
    y = "Signal Count + 1 (log10 scale)",
    color = "Cohort Tier"
  ) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

ggsave("results/figures/02_obelisk_signal_by_group.png", p2, width = 8, height = 5, dpi = 300)

message("Saved results/merged_cohort_summary.tsv and plots in results/figures/")
