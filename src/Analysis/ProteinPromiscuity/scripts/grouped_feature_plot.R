library(ggplot2)
library(reshape2)

df_tests <- read.delim(snakemake@input$tests, sep = "\t", header = T)

idvars <- c("role", "feature", "n_sig", "n_other", "odds_ratio", "p")

df_tests <- melt(
    df_tests,
    id.vars = idvars,
    value.name = "ratio",
    variable.name = "q_group"
)

gg_theme_obj <- theme_bw(base_family = "Helvetica") +
    theme(
        plot.title = element_text(size = 16, face = "bold"),
        axis.title = element_text(size = 13), # axis labels
        axis.text = element_text(size = 8), # tick labels
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        strip.text = element_text(size = 12)
    )

role_colors <- c(prey = "#ff7f0e", bait = "#1f77b4") # tab:orange / tab:blue as in significant_grouping.py
fill_scale <- scale_fill_manual(
    values = role_colors,
    breaks = names(role_colors),
    labels = c("prey", "bait")
)


# one bracket per role x feature, spanning the dodged sig_r/other_r pair
df_p <- aggregate(ratio ~ role + feature + p, data = df_tests, FUN = max)
pad <- 0.03 * max(df_tests$ratio)
dodge_half <- 0.225 # geom_col width 0.9 split over 2 groups
df_p$x <- as.numeric(factor(df_p$feature))
df_p$sign <- ifelse(df_p$role == "prey", 1, -1)
df_p$y <- df_p$sign * (df_p$ratio + pad)
df_p$label <- paste0("p=", signif(df_p$p, 2))

p <- ggplot(
    mapping = aes(
        x = feature,
        group = q_group
    )
) +
    geom_col(
        data = df_tests[df_tests$role == "prey", ],
        aes(y = ratio, fill = "prey"),
        position = position_dodge(),
        color = "black"
    ) +
    geom_col(
        data = df_tests[df_tests$role == "bait", ],
        aes(y = -ratio, fill = "bait"),
        position = position_dodge(),
        color = "black"
    ) +
    geom_hline(yintercept = 0) +
    geom_segment(
        data = df_p,
        aes(x = x - dodge_half, xend = x + dodge_half, y = y, yend = y),
        inherit.aes = FALSE
    ) +
    geom_segment(
        data = df_p,
        aes(
            x = x - dodge_half,
            xend = x - dodge_half,
            y = y,
            yend = y - sign * pad / 2
        ),
        inherit.aes = FALSE
    ) +
    geom_segment(
        data = df_p,
        aes(
            x = x + dodge_half,
            xend = x + dodge_half,
            y = y,
            yend = y - sign * pad / 2
        ),
        inherit.aes = FALSE
    ) +
    geom_text(
        data = df_p,
        aes(x = x, y = y + sign * pad, label = label),
        inherit.aes = FALSE,
        size = 3
    ) +
    scale_y_continuous(labels = abs) +
    geom_hline(yintercept = 0) +
    fill_scale +
    gg_theme_obj +
    labs(
        y = "Annotaion Ratio",
        x = "Feature",
        fill = NULL
    )

ggsave(snakemake@output$plot, p, width = 5, height = 4)
