library(ggplot2)
library(dplyr)
library(tidyr)

gg_theme_obj <- theme_bw(base_family = "Helvetica") +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 8),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    strip.text = element_text(size = 12)
  )

dataset_colors <- c("SWIP" = "#ff7f0e", "POD" = "#1f77b4")

df <- bind_rows(
  read.table(snakemake@input$precision_fdr, sep = "\t", header = TRUE) %>%
    mutate(dataset = "SWIP"),
  read.table(snakemake@input$precision_pod, sep = "\t", header = TRUE) %>%
    mutate(dataset = "POD")
) %>%
  mutate(dataset = factor(dataset, levels = names(dataset_colors)))

g <- ggplot(df, aes(x = threshold, y = precision, color = dataset)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = dataset_colors) +
  labs(
    title = "Estimated precision of RF2-PPI",
    x = "RF2-PPI probability",
    y = "Precision",
    color = "Dataset"
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  gg_theme_obj +
  theme(legend.position = "bottom")

ggsave(
  snakemake@output$svg,
  g,
  device = svglite::svglite,
  fix_text_size = FALSE,
  dpi = 300,
  height = 4,
  width = 5
)

# pairs per score bin (threshold, next threshold], from the cumulative counts above each threshold
counts_df <- df %>%
  group_by(dataset) %>%
  arrange(threshold, .by_group = TRUE) %>%
  mutate(
    Positive = n_pos - lead(n_pos, default = 0),
    Negative = n_neg - lead(n_neg, default = 0)
  ) %>%
  ungroup() %>%
  pivot_longer(c(Positive, Negative), names_to = "class", values_to = "n")

# bins without pairs cannot be drawn on the log axis and are dropped
h <- ggplot(
  counts_df,
  aes(x = threshold, y = n, color = dataset, linetype = class)
) +
  geom_step(direction = "hv") +
  scale_color_manual(values = dataset_colors) +
  scale_linetype_manual(values = c(Positive = "solid", Negative = "dashed")) +
  scale_y_log10() +
  labs(
    title = "Pairs per RF2-PPI score",
    x = "RF2-PPI probability",
    y = "Pairs",
    color = "Dataset",
    linetype = "Class"
  ) +
  coord_cartesian(xlim = c(0, 1)) +
  gg_theme_obj +
  theme(legend.position = "bottom")

ggsave(
  snakemake@output$class_counts,
  h,
  device = svglite::svglite,
  fix_text_size = FALSE,
  dpi = 300,
  height = 4,
  width = 5
)
