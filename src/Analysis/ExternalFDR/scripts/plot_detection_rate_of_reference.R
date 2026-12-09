library(ggplot2)
library(tidyverse)
library(arrow)


gg_theme_obj <- theme_bw(base_family = "Helvetica") +
    theme(
        plot.title = element_text(size = 16, face = "bold"),
        axis.title = element_text(size = 13), # axis labels
        axis.text = element_text(size = 8), # tick labels
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        strip.text = element_text(size = 12)
    )

max_tests <- 5

id_cols <- paste0(snakemake@params$id_pattern, c("_bait", "_prey"))

# Observed: detection rate of the reference studies over their own inferred search space,
# counts summed per pair over the reference studies
observed <- open_dataset(snakemake@input$reference_studies, format = "tsv") |>
    select(
        bait = all_of(id_cols[1]),
        prey = all_of(id_cols[2]),
        n_tested,
        n_observed
    ) |>
    filter(bait != prey) |>
    group_by(bait, prey) |>
    summarise(n_tested = sum(n_tested), n_observed = sum(n_observed)) |>
    filter(n_tested <= max_tests) |>
    group_by(n_tested) |>
    summarise(detection_rate = sum(n_observed) / sum(n_tested)) |>
    collect()

# BioPlex prey-pool: reference baits assumed to be tested to every BioPlex prey,
prey_pool <- read_tsv(
    snakemake@input$predictive_check,
    show_col_types = FALSE
) |>
    group_by(n_tested) |>
    summarise(
        detection_rate = sum(n_observed * observed) / sum(n_tested * observed)
    )

plot_df <- bind_rows(
    "Observed" = observed,
    "BioPlex prey-pool" = prey_pool,
    .id = "search_space"
)

g <- ggplot(
    plot_df,
    aes(x = n_tested, y = log(detection_rate), color = search_space)
) +
    geom_point() +
    geom_line() +
    scale_x_continuous(breaks = 1:max_tests, limits = c(1, max_tests)) +
    gg_theme_obj +
    labs(
        x = "Number of times tested",
        y = "Log(Detection rate)",
        color = "Search space"
    ) +
    theme(legend.position = "bottom")

ggsave(
    snakemake@output$plot,
    device = svglite::svglite,
    fix_text_size = FALSE,
    g,
    dpi = 300,
    height = 4,
    width = 4
)
