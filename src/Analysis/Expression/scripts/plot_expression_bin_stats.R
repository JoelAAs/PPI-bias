library(ggplot2)
library(dplyr)
library(ggsignif)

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

read_hri_hrni <- function(path) {
  dataset <- sub(
    paste0("_", network_type, "_hri_hnri\\.tsv$"),
    "",
    basename(path)
  )
  read.table(path, sep = "\t", header = TRUE) %>%
    mutate(dataset = dataset)
}

group_levels <- unlist(lapply(dataset_levels, function(d) {
  paste(d, c("HRNI", "HRI"), sep = "\n")
}))

df <- bind_rows(lapply(snakemake@input$hrni_vs_hri, read_hri_hrni)) %>%
  mutate(
    dataset_label = factor(dataset_label(dataset), levels = dataset_levels),
    pos_label = factor(pos, levels = c(0, 1), labels = c("HRNI", "HRI")),
    group_label = factor(
      paste(dataset_label, pos_label, sep = "\n"),
      levels = group_levels
    )
  )

g_box <- ggplot(df, aes(x = group_label, y = coexpr, fill = dataset_label)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.7) +
  geom_signif(
    comparisons = lapply(dataset_levels, function(d) {
      paste(d, c("HRNI", "HRI"), sep = "\n")
    }),
    test = wilcox.test,
    map_signif_level = FALSE,
    textsize = 3.5
  ) +
  scale_fill_manual(values = dataset_colors) +
  labs(
    title = "Co-expression, HRI/HRNI sets",
    x = NULL,
    y = "Pearson co-expression",
    fill = "Dataset"
  ) +
  theme_bw() +
  theme(plot.title = element_text(size = 10), legend.position = "bottom")

ggsave(snakemake@output$box_plot, g_box, dpi = 300, height = 4, width = 8)

read_expression_or <- function(path) {
  dataset <- sub(
    paste0("_", network_type, "_expression_OR\\.tsv$"),
    "",
    basename(path)
  )
  read.table(path, sep = "\t", header = TRUE) %>%
    mutate(dataset = dataset)
}

or_df <- bind_rows(lapply(
  snakemake@input$expression_OR,
  read_expression_or
)) %>%
  mutate(
    dataset_label = factor(dataset_label(dataset), levels = dataset_levels),
    log_or = log10(OR),
    sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      TRUE ~ ""
    ),
    text_y = log_or + ifelse(log_or >= 0, 0.05, -0.05),
    class_label = factor(
      class,
      levels = c("low", "high"),
      labels = c("Bottom 15%", "Top 15%")
    )
  )

g_bar <- ggplot(or_df, aes(x = class_label, y = log_or, fill = dataset_label)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.7)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_text(
    aes(y = text_y, label = sig),
    position = position_dodge(width = 0.7),
    size = 5
  ) +
  scale_fill_manual(values = dataset_colors) +
  labs(
    title = "Co-expression",
    x = "Co-expression bin",
    y = expression(log[10]("Odds ratio")),
    fill = "Dataset"
  ) +
  gg_theme_obj +
  theme(legend.position = "bottom")

ggsave(
  snakemake@output$or_barplot,
  g_bar,
  device = svglite::svglite,
  fix_text_size = FALSE,
  dpi = 300,
  height = 4,
  width = 4
)
