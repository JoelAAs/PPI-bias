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

dataset_label <- function(dataset) {
  case_when(
    dataset == "fdr" ~ "SWIP",
    dataset == "pod" ~ "POD",
    TRUE ~ dataset
  )
}
dataset_levels <- c("SWIP", "POD")
dataset_colors <- c("SWIP" = "#ff7f0e", "POD" = "#1f77b4")
method_labels <- c("MI:0055" = "FRET", "MI:1314" = "BioID")

read_one <- function(path) {
  read.table(path, sep = "\t", header = TRUE) %>%
    mutate(dataset = sub("\\.tsv$", "", basename(path)))
}

df <- bind_rows(lapply(snakemake@input$precision, read_one)) %>%
  mutate(
    dataset_label = factor(dataset_label(dataset), levels = dataset_levels),
    method_label = factor(method_labels[method], levels = method_labels),
    n_labelled = n_pos + n_neg,
    baseline = n_pos_set / (n_pos_set + n_neg_set)
  )

g <- ggplot(df, aes(x = dataset_label, y = precision, fill = dataset_label)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.15) +
  geom_text(
    aes(y = ci_hi, label = paste0("n = ", n_labelled)),
    vjust = -0.5,
    size = 3
  ) +
  facet_wrap(~method_label, nrow = 1) +
  scale_fill_manual(values = dataset_colors) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "Precision of other experimental methods",
    x = "Dataset",
    y = "Precision",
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
  width = 8
)
