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
q_cutoff <- 0.05


read_role <- function(path) {
    df <- fread(path)
    role_name <- names(df)[1] # estimate_partner_effect.py writes the role as the index name
    setnames(df, role_name, "protein")
    df <- df[!is.na(p_vs_specific)]
    df[, role := role_name]
    # q-values within role, as each role is its own set of tests (as in significant_grouping.py)
    df[, qvalue := qvalue::qvalue(p_vs_specific)$qvalues]
    return(df)
}

df <- rbindlist(lapply(snakemake@input$ranked, read_role))

rho <- unique(df[, .(role, selected_rho)])
role_labels <- setNames(
    sprintf(
        "%s (ρ = %.2f)",
        c(bait = "Bait", prey = "Prey")[rho$role],
        rho$selected_rho
    ),
    rho$role
)

fill_scale <- scale_fill_manual(
    values = role_colors,
    breaks = names(role_colors),
    labels = role_labels
)


# p-value histogram, prey counts up and bait counts down, rho in a boxed legend inside the panel
g_p <- ggplot(mapping = aes(x = p_vs_specific, fill = role)) +
    geom_histogram(
        data = df[role == "prey"],
        aes(y = after_stat(count)),
        binwidth = 0.05,
        boundary = 0,
        color = "black"
    ) +
    geom_histogram(
        data = df[role == "bait"],
        aes(y = -after_stat(count)),
        binwidth = 0.05,
        boundary = 0,
        color = "black"
    ) +
    geom_hline(yintercept = 0) +
    scale_y_continuous(labels = abs) +
    fill_scale +
    gg_theme_obj +
    labs(
        x = "P-value (vs partner-specific)",
        y = "Proteins",
        fill = NULL
    ) +
    theme(
        legend.position = "inside",
        legend.position.inside = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(color = "black")
    )

ggsave(
    snakemake@output$plot_p_dist,
    device = svglite::svglite,
    fix_text_size = FALSE,
    g_p,
    dpi = 300,
    height = 4,
    width = 4
)


# proteins passing / not passing the q-value cutoff, prey up and bait down
pass_levels <- c(sprintf("q < %s", q_cutoff), sprintf("q ≥ %s", q_cutoff))
counts <- df[,
    .(n = .N),
    by = .(
        role,
        selected = factor(
            fifelse(qvalue < q_cutoff, pass_levels[1], pass_levels[2]),
            levels = pass_levels
        )
    )
]
counts[role == "bait", n := -n]

g_sel <- ggplot(counts, aes(x = selected, y = n, fill = role)) +
    geom_col(color = "black") +
    geom_text(
        aes(label = abs(n), vjust = ifelse(n > 0, -0.4, 1.4)),
        size = 3
    ) +
    geom_hline(yintercept = 0) +
    scale_y_continuous(labels = abs, expand = expansion(mult = 0.12)) +
    fill_scale +
    gg_theme_obj +
    labs(
        x = NULL,
        y = "Proteins",
        fill = NULL
    ) +
    theme(legend.position = "None")

ggsave(
    snakemake@output$plot_selected,
    device = svglite::svglite,
    fix_text_size = FALSE,
    g_sel,
    dpi = 300,
    height = 4,
    width = 2
)
