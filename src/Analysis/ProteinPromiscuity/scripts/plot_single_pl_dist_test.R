library(ggplot2)
library(data.table)


gg_theme_obj <- theme_bw(base_family = "Helvetica") +
    theme(
        plot.title = element_text(size = 16, face = "bold"),
        axis.title = element_text(size = 13), # axis labels
        axis.text = element_text(size = 8), # tick labels
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        strip.text = element_text(size = 12)
    )

role_colors <- c(prey = "#ff7f0e", bait = "#1f77b4")

df_detect <- fread(snakemake@input$detectabilites)
df_fit <- fread(snakemake@input$model_fits)

network_source <- snakemake@wildcards$source # only set for the degree rule

if (is.null(network_source)) {
    # detectability per minimum search space
    requested_limits <- snakemake@params$limits
    limit_column <- "search_space_minimum"
    role_columns <- c("p_bait", "p_prey")
    round_limit <- floor
    strip_label <- "Search space >"
    x_label <- "Detectability (x)"
} else {
    # degree per POD or FDR detection threshold
    requested_limits <- list(
        pod = snakemake@params$pod_lims,
        fdr = snakemake@params$fdr_lim
    )[[network_source]]
    limit_column <- "detection"
    role_columns <- c("degree_bait", "degree_prey")
    round_limit <- function(x) round(x, 3)
    strip_label <- c(pod = "POD ≥", fdr = "Log odds ≥")[[network_source]]
    x_label <- "Degree (x)"
}

setnames(df_detect, c(limit_column, role_columns), c("limit", "bait", "prey"))
setnames(df_fit, limit_column, "limit")

df_detect$limit <- round_limit(df_detect$limit)
df_fit$limit <- round_limit(df_fit$limit)

# closest tested limit for each requested one
tested_limits <- unique(df_fit$limit)
plot_limits <- sapply(requested_limits, function(requested) {
    tested_limits[which.min(abs(tested_limits - requested))]
})

df_fit <- df_fit[limit %in% plot_limits]

# one row per protein and role, NA if the protein only passed in the other role
df_detect <- melt(
    df_detect[limit %in% plot_limits],
    id.vars = "limit",
    measure.vars = c("bait", "prey"),
    variable.name = "role",
    value.name = "x",
    na.rm = TRUE
)

# P(X >= x), the scale of the fitted line
df_ccdf <- df_detect[, .N, by = .(limit, role, x)][order(-x)]
df_ccdf[, y := cumsum(N) / sum(N), by = .(limit, role)]

g_fit <- ggplot(mapping = aes(x = x, y = y)) +
    geom_point(data = df_ccdf, aes(color = role), size = 1) +
    geom_line(data = df_fit, aes(linetype = "Power-law fit"), linewidth = 0.8) +
    facet_grid(
        limit ~ role,
        labeller = labeller(
            limit = function(limit) paste(strip_label, limit),
            role = c(bait = "Bait", prey = "Prey")
        )
    ) +
    scale_x_log10() +
    scale_y_log10() +
    scale_color_manual(values = role_colors, guide = "none") +
    gg_theme_obj +
    labs(
        subtitle = toupper(snakemake@wildcards$dataset),
        x = x_label,
        y = "Proportion of proteins ≥ x",
        linetype = NULL
    ) +
    theme(legend.position = "bottom")

ggsave(
    snakemake@output$plot,
    device = svglite::svglite,
    fix_text_size = FALSE,
    g_fit,
    dpi = 300,
    height = 1 + 2 * length(plot_limits),
    width = 6
)
