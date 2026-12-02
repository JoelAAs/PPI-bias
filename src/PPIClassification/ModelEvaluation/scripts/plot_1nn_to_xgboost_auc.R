library(tidyverse)

# Naive split: per-class accuracy of the model vs two embedding baselines,
# drawn in the sensitivity x specificity plane (= ROC space for binary predictions).
#   Model:              classifier, threshold 0.5
#   Nearest train pair: label of the most similar train pair (1-NN on embeddings)
#   Within-pair cosine: logistic regression on bait-prey cosine similarity
# Dashed anti-diagonal = chance (balanced accuracy 0.5).
# Small points: seeds x negative source x embedding, crosses: mean.
# Facets: positive set (cols) x trained on / tested on HRNI or NO (rows).
df_metrics <- read_tsv(
    snakemake@input$all_metrics,
    col_types = cols(
        positive = "c",
        negative = "c",
        seed = "c",
        esm_model = "c",
        test_set = "c",
        acc_I = "d",
        acc_NI = "d",
        NN_emb_acc_I = "d",
        NN_emb_acc_NI = "d",
        ss_emb_acc_I = "d",
        ss_emb_acc_NI = "d",
        .default = "-"
    )
) %>%
    # negative is "<source>-<exp|no>", e.g. "pod-exp" (HRNI) or "fdr-no" (NO)
    mutate(
        train_neg = factor(
            str_extract(negative, "[^-]+$"),
            levels = c("exp", "no"),
            labels = c("HRNI", "NO")
        ),
        test_neg = factor(
            test_set,
            levels = c("exp", "no"),
            labels = c("HRNI", "NO")
        ),
        positive = factor(
            positive,
            levels = c("hippie", "fdr", "pod"),
            labels = c("HIPPIE", "FDR", "POD")
        )
    )
stopifnot(
    !is.na(df_metrics$positive),
    !is.na(df_metrics$train_neg),
    !is.na(df_metrics$test_neg)
)

df_acc <- df_metrics %>%
    rename(model_acc_I = acc_I, model_acc_NI = acc_NI) %>%
    pivot_longer(
        matches("_acc_(I|NI)$"),
        names_to = c("method", ".value"),
        names_pattern = "(.+)_acc_(I|NI)$"
    ) %>%
    mutate(method = factor(
        method,
        levels = c("model", "NN_emb", "ss_emb"),
        labels = c("Model", "Nearest train pair", "Within-pair cosine")
    ))
stopifnot(!is.na(df_acc$method))

df_acc_mean <- df_acc %>%
    group_by(positive, train_neg, test_neg, method) %>%
    summarise(I = mean(I), NI = mean(NI), .groups = "drop")

p_acc <- ggplot(df_acc, aes(x = NI, y = I, colour = method)) +
    geom_abline(intercept = 1, slope = -1, colour = "grey60", linetype = "dashed") +
    geom_point(alpha = 0.25, size = 1) +
    geom_point(data = df_acc_mean, size = 3, shape = 4, stroke = 1.5) +
    scale_colour_manual(values = c(
        Model = "#d95f02",
        "Nearest train pair" = "#7570b3",
        "Within-pair cosine" = "#1b9e77"
    )) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(
        title = paste(snakemake@wildcards$network_type, snakemake@wildcards$classifier),
        subtitle = "Dashed: chance (balanced accuracy 0.5). Small points: seeds, crosses: mean.",
        x = "Accuracy, non-interacting (specificity)",
        y = "Accuracy, interacting (sensitivity)",
        colour = NULL
    ) +
    facet_grid(
        rows = vars(train_neg, test_neg),
        cols = vars(positive),
        labeller = labeller(
            train_neg = function(x) paste("Train", x),
            test_neg = function(x) paste("Test", x)
        )
    ) +
    theme_bw() +
    theme(legend.position = "top")

ggsave(snakemake@output$plot, p_acc, width = 9, height = 11)
