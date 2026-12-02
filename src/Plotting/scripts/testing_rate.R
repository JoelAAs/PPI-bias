library(ggplot2)
library(ggExtra)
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


df_pod <- read_parquet(snakemake@input$pod)

df_pod |>
    group_by(n_tested) |>
    summarise(
        detection_rate = sum(n_observed) / sum(n_tested),
        density = n() / nrow(df_pod)
    ) |>
    ungroup() -> plot_df

g <- ggplot(plot_df, aes(x = n_tested)) +
    geom_point(aes(y = log(detection_rate), color = "Detection rate")) +
    geom_line(aes(y = log(detection_rate), color = "Detection rate")) +
    geom_point(aes(y = log(density), color = "Density: Protein pairs")) +
    geom_line(aes(y = log(density), color = "Density: Protein pairs")) +
    gg_theme_obj +
    labs(
        x = "Number of times tested",
        y = "Log(Value)",
        color = "Data"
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
