library(ggplot2)
library(dplyr)

gg_theme_obj <- theme_bw(base_family = "Helvetica") +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 8),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    strip.text = element_text(size = 12),
    legend.position = "bottom"
  )


bp_df <- read.table(snakemake@input$bp_df, sep = "\t", header = TRUE)

# drop isoforms and self-interactions
bp_df %>%
  filter(detection_method %in% snakemake@params$ms_methods) %>%
  mutate(
    uniprot_id_bait = sapply(
      uniprot_id_bait,
      function(x) strsplit(x, "-")[[1]][1]
    ),
    uniprot_id_prey = sapply(
      uniprot_id_prey,
      function(x) strsplit(x, "-")[[1]][1]
    )
  ) %>%
  filter(uniprot_id_bait != uniprot_id_prey) -> bp_df

study_counts <- bp_df %>%
  mutate(study = paste(pubmed_id, detection_method, sep = "_")) %>%
  group_by(study) %>%
  summarise(
    n_bait = n_distinct(uniprot_id_bait),
    n_prey = n_distinct(uniprot_id_prey),
    .groups = "drop"
  )

mm_fit <- nls(n_prey ~ SSmicmen(n_bait, Vm, K), data = study_counts)
coefs <- summary(mm_fit)$coefficients

vm <- coefs["Vm", "Estimate"]
fit_stats <- data.frame(
  n_studies = nrow(study_counts),
  Vm_saturation = vm,
  max_observed_prey = max(study_counts$n_prey),
  frac_of_saturation_max_observed = max(study_counts$n_prey) / vm
)
write.table(
  fit_stats,
  snakemake@output$fit_stats,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

g <- ggplot(study_counts, aes(x = n_bait, y = n_prey)) +
  geom_point(alpha = 0.4) +
  geom_smooth(
    method = "nls",
    formula = y ~ SSmicmen(x, Vm, K), # Michaelis-Menten: y = Vm * x / (K + x)
    se = FALSE,
    color = "steelblue"
  ) +
  geom_hline(yintercept = vm, linetype = "dashed", color = "firebrick") +
  annotate(
    "text",
    x = 0,
    y = vm,
    hjust = 0,
    vjust = -.1,
    color = "Black",
    label = sprintf(
      "Saturation fit at %.0f prey",
      vm
    )
  ) +
  labs(x = "Unique baits", y = "Unique prey") +
  gg_theme_obj

ggsave(
  snakemake@output$plot,
  device = svglite::svglite,
  fix_text_size = FALSE,
  g,
  dpi = 300,
  height = 4,
  width = 4
)


study_counts$ss_explored <- study_counts$n_bait * study_counts$n_prey
study_counts$ss_estimate <- study_counts$n_bait * vm
study_counts$percent_explored <- 100 *
  study_counts$ss_explored /
  study_counts$ss_estimate

g_ss <- ggplot(
  study_counts %>% slice_max(n_bait, n = 5),
  aes(x = n_bait, y = percent_explored)
) +
  geom_point(alpha = 0.4) +
  geom_smooth(
    method = "nls",
    formula = y ~ SSmicmen(x, Vm, K), # Michaelis-Menten: y = Vm * x / (K + x)
    se = FALSE,
    color = "steelblue"
  ) +
  geom_hline(yintercept = 100, linetype = "dashed", color = "firebrick") +
  annotate(
    "text",
    x = 0,
    y = 100,
    hjust = 0,
    vjust = -.1,
    color = "Black",
    label = sprintf("Saturation fit at %.0f prey", vm)
  ) +
  labs(
    x = "N unique baits in study",
    y = "% of search space explicit"
  ) +
  gg_theme_obj

ggsave(
  snakemake@output$searchspace_plot,
  device = svglite::svglite,
  fix_text_size = FALSE,
  g_ss,
  dpi = 300,
  height = 4,
  width = 4
)
