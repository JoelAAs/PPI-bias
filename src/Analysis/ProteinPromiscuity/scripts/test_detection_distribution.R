## power law testig functions copied from github used martaluc
# only change is from a discrete distribution (degree) to
# the interaction rate of protein (interactions/experiments)
# https://github.com/martaluc/powerlaw-ppi-network/blob/main/functions.R 6/11/2026
# https://doi.org/10.7554/eLife.99951
# ->

library(poweRlaw)
library(ggplot2)
library(data.table)


#########################################################################################################################
# function to check the power-law distribution
# input:
# - data = interaction rate vector
# - t = number of threads
# - myseed = seed used to have same random simulated distribution in bootstrapping
# - n_sims = number of simulations in bootstrapping (bootstrap_p function); 100 is the default suggested by poweRlaw developers
# output: list with the bootstrap_p output (p-value, goodness-of-fit, and bootstraps),
#         the empirical CCDF points and the fitted power-law line for plotting
##########################################################################################################################
check_powerLaw <- function(data, t = 1, myseed = 1, n_sims = 100) {
    m_pl <- conpl$new(data)
    est <- estimate_xmin(m_pl)
    m_pl$setXmin(est)
    print(est)
    bs_p <- bootstrap_p(m_pl, threads = t, seed = myseed, no_of_sims = n_sims)
    print(summary(bs_p$bootstraps$xmin))

    xy <- plot(m_pl, draw = FALSE)
    xy$y <- signif(xy$y, digits = 3)

    return(list(
        est = est,
        bs_p = bs_p,
        xy = xy,
        fit = data.table(lines(m_pl, draw = FALSE), model = "PL")
    ))
}

## <-

get_interaction_distribution <- function(
    df_test,
    search_space_limits,
    steps = 40,
    min_tested = 2
) {
    df_test <- df_test[n_tested >= min_tested, ]

    detection_rate <- function(df, col, ss_limit) {
        df_rate <- df[,
            .(p = sum(n_observed) / sum(n_tested), n_pairs = .N),
            by = .(protein = get(col))
        ]
        df_rate <- df_rate[n_pairs > ss_limit]
        df_rate <- df_rate[p > 0]
        return(df_rate)
    }

    search_detectabilities <- list()
    rho_n_df <- data.table()
    for (ss_limit in seq(
        search_space_limits[1],
        search_space_limits[2],
        length.out = steps
    )) {
        bait_detectability_df <- detection_rate(
            df_test,
            "uniprot_id_bait",
            ss_limit
        )
        prey_detectability_df <- detection_rate(
            df_test,
            "uniprot_id_prey",
            ss_limit
        )

        detectability_df <- merge(
            bait_detectability_df,
            prey_detectability_df,
            by = "protein",
            suffixes = c("_bait", "_prey"),
            all = TRUE
        )

        rho <- cor(
            detectability_df$p_bait,
            detectability_df$p_prey,
            method = "spearman",
            use = "complete.obs"
        )
        n <- nrow(detectability_df)
        rho_n_df <- rbind(
            rho_n_df,
            data.table(ss_limit = ss_limit, n = n, rho = rho)
        )

        detectability_df[, search_space_minimum := ss_limit]

        search_detectabilities[[as.character(ss_limit)]] <- detectability_df
    }
    search_detectabilities[["bp_cor"]] <- rho_n_df
    return(search_detectabilities)
}

# check_lognorm <- function(data, t = 1, myseed = 1, n_sims = 100) {
#     m_ln <- conlnorm$new(data)
#     est <- estimate_xmin(m_ln)
#     m_ln$setXmin(est)
#     print(est)
#     bs_p <- bootstrap_p(m_ln, threads = t, seed = myseed, no_of_sims = n_sims)
#     print(summary(bs_p$bootstraps$xmin))

#     return(list(
#         bs_p = bs_p,
#         fit = data.table(lines(m_ln, draw = FALSE), model = "LN")
#     ))
# }

check_distributions <- function(detectability, t, n_sim = 1000) {
    detectability <- detectability[detectability != 0]
    # Filtered out self-interactions are still part of the searchspace.

    pl_fit <- check_powerLaw(detectability, t = t, myseed = 1234, n_sim)

    return(list(
        bs_p_pl = pl_fit$bs_p,
        xy = pl_fit$xy,
        fit = pl_fit$fit,
        stats = data.table(
            model = "PL",
            n = length(detectability),
            xmin = pl_fit$est$xmin,
            alpha = pl_fit$est$pars,
            ntail = pl_fit$est$ntail,
            gof = pl_fit$est$gof,
            p = pl_fit$bs_p$p,
            n_sims = n_sim
        )
    ))
}

main <- function() {
    df_pairs <- setDT(arrow::read_parquet(
        snakemake@input$pod_data,
        col_select = c(
            "uniprot_id_bait",
            "uniprot_id_prey",
            "n_observed",
            "n_tested"
        )
    ))
    search_space_limits <- snakemake@params$search_space_minimum

    detectabilities <- get_interaction_distribution(
        df_pairs,
        search_space_limits,
        steps = 40,
        min_tested = 2
    )

    rm(df_pairs)
    detectability_cor <- search_space_distributions[["bp_cor"]]
    search_space_distributions[["bp_cor"]] <- NULL

    fwrite(
        detectability_cor,
        snakemake@output$correlations,
        sep = "\t"
    )

    fwrite(
        rbindlist(search_space_distributions),
        snakemake@output$detectabilites,
        sep = "\t"
    )

    fits <- lapply(search_space_distributions, function(x) {
        list(
            bait = check_distributions(x$p_bait, t = snakemake@threads),
            prey = check_distributions(x$p_prey, t = snakemake@threads)
        )
    })

    collect <- function(element) {
        rbindlist(lapply(names(fits), function(ss_limit) {
            rbindlist(lapply(names(fits[[ss_limit]]), function(role) {
                data.table(
                    search_space_minimum = as.numeric(ss_limit),
                    role = role,
                    fits[[ss_limit]][[role]][[element]]
                )
            }))
        }))
    }

    # write p-values for search-space limit with bait and prey annotated
    fwrite(collect("stats"), snakemake@output$p_values, sep = "\t")

    # write model fit to file for each model
    fwrite(collect("fit"), snakemake@output$model_fits, sep = "\t")
}

main()
