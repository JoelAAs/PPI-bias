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

read_one <- function(path) {
  dataset <- sub(paste0("_", network_type, "\\.tsv$"), "", basename(path))
  read.table(path, sep = "\t", header = TRUE) %>%
    mutate(dataset = dataset)
}

df <- bind_rows(lapply(snakemake@input, read_one)) %>%
  mutate(
    dataset_label = factor(
      dataset_label(dataset),
      levels = c("FDR", "POD")
    ),
    log10_or = log10(odds_ratio),
    log10_ci_lo = log10(ci_lo),
    log10_ci_hi = log10(ci_hi)
  )

strip_go_id <- function(x) sub("^GO:[0-9]+\\s*\\((.*)\\)$", "\\1", x)

annotation_order <- df %>%
  group_by(annotation_type, annotation) %>%
  summarise(mean_log10_or = mean(log10_or), .groups = "drop") %>%
  arrange(annotation_type, mean_log10_or) %>%
  pull(annotation)

df <- df %>%
  mutate(
    annotation = factor(
      strip_go_id(annotation),
      levels = strip_go_id(annotation_order)
    )
  )

max_log10_ci_hi <- max(df$log10_ci_hi, na.rm = TRUE)

g <- ggplot(
  df,
  aes(x = log10_or, y = annotation, color = annotation_type)
) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = log10_ci_lo, xmax = log10_ci_hi), height = 0) +
  geom_point(size = 2) +
  coord_cartesian(xlim = c(-max_log10_ci_hi, max_log10_ci_hi)) +
  scale_color_manual(
    values = c("GO" = "blue", "localisation" = "darkorange")
  ) +
  facet_wrap(~dataset_label, nrow = 1) +
  labs(
    title = "Shared annotation",
    x = expression(log[10]("Odds ratio")),
    y = "",
    color = "Annotation type"
  ) +
  gg_theme_obj +
  theme(
    axis.text.y = element_text(size = 6),
    legend.position = "bottom"
  )

ggsave(
  snakemake@output[[1]],
  g,
  device = svglite::svglite,
  fix_text_size = FALSE,
  dpi = 300,
  height = 4,
  width = 7
)
