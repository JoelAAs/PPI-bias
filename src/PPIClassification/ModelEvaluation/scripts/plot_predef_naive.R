library(tidyverse)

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


df_metrics <- read_tsv(
    "/mnt/ghost/ieo7513/work_folder/classification/performance/predef_and_naive.tsv"
)

df_metrics <- df_metrics |>
    separate_wider_delim(negative, "-", names = c("negative", "train_state"))


keep_similar <- !(df_metrics$positive %in%
    c("fdr", "pod") &
    df_metrics$positive != df_metrics$negative)

df_metrics |>
    filter(keep_similar) |>
    filter(test_set == "exp") |>
    # plotmath labels, drawn with label_parsed in facet_wrap
    mutate(
        positive = factor(
            positive,
            levels = c("hippie", "pod", "fdr"),
            labels = c("HIPPIE", "Q[2.5] > 0.15", "Posterior > 0.5")
        )
    ) -> df_metrics

box_df <- df_metrics |> filter(split != "predef")


point_df <- df_metrics |>
    filter(split == "predef") |>
    mutate(
        x_dodge = match(esm_model, sort(unique(box_df$esm_model))) +
            if_else(train_state == "exp", -0.75 / 4, 0.75 / 4)
    )

shape_scale <- scale_shape_manual(
    values = c(fdr = 21, pod = 24),
    breaks = c("fdr", "pod"),
    labels = expression(Posterior < 8.5 %*% 10^-3, N[tested] >= 3)
)

pref_g <- ggplot(
    box_df,
    aes(
        fill = train_state,
        y = roc_auc,
        x = esm_model
    )
) +
    geom_boxplot() +
    geom_line(
        data = point_df,
        aes(x = x_dodge, group = interaction(seed, negative, esm_model)),
        colour = "grey40"
    ) +
    geom_point(
        data = point_df,
        aes(x = x_dodge, shape = negative),
        size = 2
    ) +
    geom_hline(yintercept = 0.5, linetype = "dashed") +
    labs(
        x = "Embedding model",
        y = "AUROC",
        shape = "Negative data type",
        fill = "Negative Data"
    ) +
    scale_fill_manual(
        values = c("exp" = "#ff7f0e", "no" = "#1f77b4"),
        breaks = c("exp", "no"),
        labels = c("Experimental", "Non-observed")
    ) +
    shape_scale +
    facet_wrap(vars(positive), labeller = label_parsed) +
    gg_theme_obj


delta_df <- df_metrics |>
    select(split, positive, negative, esm_model, seed, train_state, roc_auc) |>
    pivot_wider(names_from = train_state, values_from = roc_auc) |>
    mutate(delta_auc = exp - no)

delta_p <- ggplot(
    delta_df |> filter(split != "predef"),
    aes(x = esm_model, y = delta_auc)
) +
    geom_boxplot(fill = "#E0C42F") +
    geom_point(
        data = delta_df |> filter(split == "predef"),
        aes(shape = negative),
        fill = "#138A83",
        size = 2
    ) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(
        x = "Embedding model",
        y = expression(Delta * AUROC ~ "(Experimental - Non-observed)"),
        shape = "Negative data type"
    ) +
    shape_scale +
    facet_wrap(vars(positive), labeller = label_parsed) +
    gg_theme_obj


delta_emb_p <- ggplot(df_metrics, aes(colour = train_state)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_point(
        aes(
            x = acc_I - ss_emb_acc_I,
            y = acc_NI - ss_emb_acc_NI,
            shape = "Within-pair similarity logistic"
        )
    ) +
    geom_point(
        aes(
            x = acc_I - NN_emb_acc_I,
            y = acc_NI - NN_emb_acc_NI,
            shape = "1NN classification"
        )
    ) +
    scale_colour_manual(
        values = c("exp" = "#ff7f0e", "no" = "#1f77b4"),
        breaks = c("exp", "no"),
        labels = c("Experimental", "Non-observed")
    ) +
    labs(
        x = expression(Delta * "accuracy: interaction (model - simple)"),
        y = expression(Delta * "accuracy: non-interaction (model - simple)"),
        shape = "Simple model",
        colour = "Negative Data"
    ) +
    facet_grid(
        cols = vars(positive),
        rows = vars(esm_model),
        labeller = labeller(positive = label_parsed)
    ) +
    gg_theme_obj


ggsave(
    snakemake@output$pref_plot,
    device = svglite::svglite,
    fix_text_size = FALSE,
    pref_g,
    dpi = 300,
    height = 4,
    width = 12
)
ggsave(
    snakemake@output$delta_no,
    device = svglite::svglite,
    fix_text_size = FALSE,
    delta_p,
    dpi = 300,
    height = 4,
    width = 12
)
ggsave(
    snakemake@output$emb_delta,
    device = svglite::svglite,
    fix_text_size = FALSE,
    delta_emb_p,
    dpi = 300,
    height = 8,
    width = 12
)
