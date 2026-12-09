library(ggplot2)
library(dplyr)

gg_theme_obj <- theme_bw(base_family = "Helvetica") +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 8),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    strip.text = element_text(size = 12)
  )

network_type <- snakemake@wildcards$network_type

dataset_label <- function(dataset) {
  case_when(
    dataset == "fdr" ~ "FDR",
    dataset == "pod" ~ "POD",
    TRUE ~ dataset
  )
}
dataset_levels <- c("FDR", "POD")
dataset_colors <- c("FDR" = "#ff7f0e", "POD" = "#1f77b4")

read_one <- function(path) {
  dataset <- sub(
    paste0("_", network_type, "_coessentiality_OR\\.tsv$"),
    "",
    basename(path)
  )
  read.table(path, sep = "\t", header = TRUE) %>%
    mutate(dataset = dataset)
}

df <- bind_rows(lapply(snakemake@input$coessentiality_OR, read_one)) %>%
  mutate(
    dataset_label = factor(dataset_label(dataset), levels = dataset_levels),
    log10_or = log10(odds_ratio),
    log10_ci_lo = log10(ci_lo),
    log10_ci_hi = log10(ci_hi)
  )

g <- ggplot(df, aes(x = dataset_label, y = log10_or, fill = dataset_label)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = log10_ci_lo, ymax = log10_ci_hi), width = 0.15) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  scale_fill_manual(values = dataset_colors) +
  labs(
    title = "Co-essentiality",
    x = "Dataset",
    y = expression(log[10]("Odds ratio")),
    fill = "Dataset"
  ) +
  gg_theme_obj +
  theme(legend.position = "none")

ggsave(
  snakemake@output[[1]],
  g,
  device = svglite::svglite,
  fix_text_size = FALSE,
  dpi = 300,
  height = 4,
  width = 4
)
