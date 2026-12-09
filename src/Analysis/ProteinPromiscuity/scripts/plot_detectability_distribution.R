library(ggplot2)


gg_theme_obj <- theme_bw(base_family = "Helvetica") +
    theme(
        plot.title = element_text(size = 16, face = "bold"),
        axis.title = element_text(size = 13), # axis labels
        axis.text = element_text(size = 8), # tick labels
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        strip.text = element_text(size = 12)
    )


df_pval <- read.delim(snakemake@input$p_values, sep = "\t", header = TRUE)
df_coor <- read.delim(snakemake@input$correlations, sep = "\t", header = TRUE)

g_test <- ggplot(df_pval, aes(y = p, x = search_space_minimum, color = role)) +
    geom_point() +
    geom_line() +
    geom_hline(yintercept = 0.1, linetype = "dashed") +
    gg_theme_obj +
    labs(
        x = "Minimum search space",
        y = "P-value",
        color = "Protein Role"
    ) +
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

g_cor <- ggplot(df_coor, aes(y = rho, x = ss_limit, color = n)) +
    geom_point() +
    geom_line() +
    geom_hline(yintercept = 0.1, linetype = "dashed") +
    gg_theme_obj +
    labs(
        x = "Minimum search space",
        y = "Spearman correlation",
        color = "N shared proteins"
    ) +
    scale_color_continuous(
        labels = scales::label_number(scale = 1e-3, suffix = "k")
    ) +
    guides(color = guide_colourbar(reverse = TRUE)) +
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
