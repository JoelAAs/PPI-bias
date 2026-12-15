library(ggplot2)


gg_theme_obj <- theme_bw(base_family = "Helvetica") +
    theme(
        plot.title = element_text(size = 16, face = "bold"),
        axis.title = element_text(size = 13),
        axis.text = element_text(size = 8),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        strip.text = element_text(size = 12),
        panel.widths = unit(3.3, "in"),
        panel.heights = unit(2.65, "in")
    )

df_pval <- read.delim(snakemake@input$p_values, sep = "\t", header = TRUE)
df_coor <- read.delim(snakemake@input$correlations, sep = "\t", header = TRUE)
x_scale <- if (snakemake@wildcards$source == "pod") {
    scale_x_log10()
} else {
    scale_x_continuous()
}

g_test <- ggplot(df_pval, aes(y = p, x = detection, color = role)) +
    geom_point() +
    geom_line() +
    geom_hline(yintercept = 0.1, linetype = "dashed") +
    scale_y_continuous(limits = c(0, 1)) +
    gg_theme_obj +
    labs(
        x = "Detection threshold",
        y = "P-value",
        color = "Protein Role"
    ) +
    x_scale +
    theme(legend.position = "bottom")

ggsave(
    snakemake@output$plot_dristib,
    device = svglite::svglite,
    fix_text_size = FALSE,
    g_test,
    dpi = 300,
    height = 4,
    width = 4
)

g_cor <- ggplot(df_coor, aes(y = rho, x = detection_lim, color = n)) +
    geom_point() +
    geom_line() +
    geom_hline(yintercept = 0.1, linetype = "dashed") +
    gg_theme_obj +
    labs(
        x = "Detection threshold",
        y = "Spearman correlation",
        color = "N shared proteins"
    ) +
    scale_color_continuous(
        labels = scales::label_number(scale = 1e-3, suffix = "k")
    ) +
    guides(color = guide_colourbar(reverse = TRUE)) +
    x_scale +
    theme(legend.position = "bottom")

ggsave(
    snakemake@output$plot_cor,
    device = svglite::svglite,
    fix_text_size = FALSE,
    g_cor,
    dpi = 300,
    height = 4,
    width = 4
)
