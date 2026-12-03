library(tidyverse)

# Similarity-adjusted ROC AUC on the HRNI test set, naive vs predefined split.
# Facets: positive set. x: negative source / trained on HRNI or NO negatives,
# dodged by embedding.
# Boxes: naive split, pooling seeds.
# Points: predefined split (one per ILP split seed), coloured by negative source.
df_metrics <- read_tsv(
    snakemake@input$metrics,
    col_types = cols(
        network_type = "c",
        positive = "c",
        negative = "c",
        seed = "c",
        split = "c",
        esm_model = "c",
        classifier = "c",
        roc_auc = "d",
        roc_auc_adj = "d",
        test_set = "c",
        .default = "-"
    )
) %>%
    filter(test_set == "exp") %>%
    # negative is "<source>-<exp|no>", e.g. "pod-exp" (HRNI) or "fdr-no" (NO)
    mutate(
        train_neg = factor(
            str_extract(negative, "[^-]+$"),
            levels = c("exp", "no"),
            labels = c("HRNI", "NO")
        ),
        neg_source = factor(
            str_remove(negative, "-[^-]+$"),
            levels = c("fdr", "pod"),
            labels = c("FDR", "POD")
        ),
        source_train = interaction(neg_source, train_neg, sep = " / ", lex.order = TRUE),
        positive = factor(
            positive,
            levels = c("hippie", "fdr", "pod"),
            labels = c("HIPPIE", "FDR", "POD")
        )
    )
stopifnot(
    !is.na(df_metrics$positive),
    !is.na(df_metrics$neg_source),
    !is.na(df_metrics$train_neg),
    df_metrics$split %in% c("naive", "predef")
)

plot_title <- paste(
    unique(df_metrics$network_type),
    unique(df_metrics$classifier)
)
df_naive <- filter(df_metrics, split == "naive")
df_predef <- filter(df_metrics, split == "predef")
dodge_w <- 0.7

p_auc <- ggplot(df_naive, aes(x = source_train, y = roc_auc_adj)) +
    geom_hline(yintercept = 0.5, colour = "grey60") +
    geom_boxplot(
        aes(fill = esm_model),
        position = position_dodge(width = dodge_w),
        outlier.shape = NA,
        width = 0.6,
        alpha = 0.5
    ) +
    geom_point(
        data = df_predef,
        aes(colour = neg_source, shape = esm_model, group = esm_model),
        position = position_dodge(width = dodge_w),
        size = 2
    ) +
    scale_fill_manual(values = c(ESM2 = "#66a61e", ProstT5 = "#e6ab02")) +
    scale_colour_manual(values = c(FDR = "#1b9e77", POD = "#e7298a")) +
    scale_shape_manual(values = c(ESM2 = 16, ProstT5 = 17)) +
    labs(
        title = plot_title,
        subtitle = "Boxes: naive split. Points: predefined split.",
        x = "Negative source / Trained on",
        y = "Adjusted ROC AUC (HRNI test)",
        colour = "Negative source",
        fill = "Embedding",
        shape = "Embedding"
    ) +
    facet_grid(~positive) +
    theme_bw() +
    theme(legend.position = "top")

ggsave(snakemake@output$plot, p_auc, width = 10, height = 4.5)

# Paired delta: <source>-exp (HRNI) minus <source>-no (NO) trained model,
# same positive set, negative source, embedding and seed, both on the HRNI test set
df_delta <- df_metrics %>%
    select(positive, neg_source, esm_model, seed, split, train_neg, roc_auc) %>%
    pivot_wider(names_from = train_neg, values_from = roc_auc) %>%
    mutate(delta = HRNI - NO)
stopifnot(!is.na(df_delta$delta))

p_delta <- ggplot(
    filter(df_delta, split == "naive"),
    aes(x = esm_model, y = delta)
) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_boxplot(
        aes(fill = esm_model),
        outlier.shape = NA,
        width = 0.6,
        alpha = 0.5
    ) +
    geom_point(
        data = filter(df_delta, split == "predef"),
        aes(colour = neg_source, shape = esm_model),
        size = 2
    ) +
    scale_fill_manual(
        values = c(ESM2 = "#66a61e", ProstT5 = "#e6ab02"),
        guide = "none"
    ) +
    scale_colour_manual(values = c(FDR = "#1b9e77", POD = "#e7298a")) +
    scale_shape_manual(values = c(ESM2 = 16, ProstT5 = 17), guide = "none") +
    labs(
        title = plot_title,
        subtitle = "Δ = trained on -exp − trained on -no. Boxes: naive split, points: predefined split.",
        x = "Embedding",
        y = "Δ ROC AUC (Experimental − Non-observed, HRNI test)",
        colour = "Negative source"
    ) +
    facet_grid(~positive) +
    theme_bw() +
    theme(legend.position = "top")

ggsave(snakemake@output$delta, p_delta, width = 7, height = 4.5)
