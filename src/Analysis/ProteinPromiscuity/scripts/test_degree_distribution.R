## power law testig functions copied from github used martaluc
# https://github.com/martaluc/powerlaw-ppi-network/blob/main/functions.R 6/11/2026
# https://doi.org/10.7554/eLife.99951
# ->

library(poweRlaw)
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
    m_pl <- displ$new(data)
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

check_degree_distributions <- function(degree, t, n_sim = 1000) {
    degree <- degree[degree != 0]

    pl_fit <- check_powerLaw(degree, t = t, myseed = 1234, n_sim)

    return(list(
        bs_p_pl = pl_fit$bs_p,
        xy = pl_fit$xy,
        fit = pl_fit$fit,
        stats = data.table(
            model = "PL",
            n = length(degree),
            xmin = pl_fit$est$xmin,
            alpha = pl_fit$est$pars,
            ntail = pl_fit$est$ntail,
            gof = pl_fit$est$gof,
            p = pl_fit$bs_p$p,
            n_sims = n_sim
        )
    ))
}


get_degree_distro <- function(
    interaction_df,
    min_detection_limit,
    column_name,
    directed = TRUE,
    steps = 40,
    log_scale = FALSE
) {
    interaction_df <- interaction_df[
        get(column_name) >= min_detection_limit
    ]
    protein_max <- rbind(
        interaction_df[,
            .(value = max(get(column_name))),
            by = .(protein = uniprot_id_bait)
        ],
        interaction_df[,
            .(value = max(get(column_name))),
            by = .(protein = uniprot_id_prey)
        ]
    )[, .(value = max(value)), by = protein]
    max_detection_limit <- quantile(protein_max$value, 0.8, names = FALSE)

    degree <- function(df, value_col, role_col, detection_lim) {
        df <- df[get(value_col) >= detection_lim]
        df_deg <- df[,
            .(degree = .N),
            by = .(protein = get(role_col))
        ]
        df_deg <- df_deg[degree > 0]
        return(df_deg)
    }

    if (log_scale) {
        limits <- exp(seq(
            log(min_detection_limit),
            log(max_detection_limit),
            length.out = steps
        ))
        limits[steps] <- max_detection_limit
        limits[1] <- min_detection_limit # potential rounding errors
    } else {
        limits <- seq(
            min_detection_limit,
            max_detection_limit,
            length.out = steps
        )
    }

    detection_limit_degree <- list()
    rho_n_df <- data.table()
    for (detection_limit in limits) {
        bait_degree_df <- degree(
            interaction_df,
            column_name,
            "uniprot_id_bait",
            detection_limit
        )
        prey_degree_df <- degree(
            interaction_df,
            column_name,
            "uniprot_id_prey",
            detection_limit
        )

        degree_df <- merge(
            bait_degree_df,
            prey_degree_df,
            by = "protein",
            suffixes = c("_bait", "_prey"),
            all = TRUE
        )

        if (directed) {
            both_roles <- degree_df[!is.na(degree_bait) & !is.na(degree_prey)] # Drop proteins without bait and prey representation
            rho <- cor(
                both_roles$degree_bait,
                both_roles$degree_prey,
                method = "spearman"
            )
            n <- nrow(both_roles)
            rho_n_df <- rbind(
                rho_n_df,
                data.table(detection_lim = detection_limit, n = n, rho = rho)
            )
        } else {
            degree_df[is.na(degree_bait), degree_bait := 0L]
            degree_df[is.na(degree_prey), degree_prey := 0L]
            degree_df[, degree := degree_bait + degree_prey] # only used when network is undirected, then the proteins are stored as nameA < nameB in the columns.
        }

        degree_df[, detection := detection_limit]

        detection_limit_degree[[as.character(detection_limit)]] <- degree_df
    }
    detection_limit_degree[["bp_cor"]] <- rho_n_df
    return(detection_limit_degree)
}


check_and_write <- function(
    infile,
    lim_column,
    min_detection_limit,
    directed,
    log_scale = FALSE
) {
    df_pairs <- setDT(arrow::read_parquet(
        infile,
        col_select = c(
            "uniprot_id_bait",
            "uniprot_id_prey",
            lim_column
        )
    ))

    interaction_degree_distributions <- get_degree_distro(
        df_pairs,
        min_detection_limit,
        lim_column,
        directed,
        steps = 40,
        log_scale = log_scale
    )

    rm(df_pairs)
    degree_cor <- interaction_degree_distributions[["bp_cor"]]
    interaction_degree_distributions[["bp_cor"]] <- NULL

    # empty for undirected networks: no bait-prey correlation
    fwrite(
        degree_cor,
        snakemake@output$correlations,
        sep = "\t"
    )

    fwrite(
        rbindlist(interaction_degree_distributions),
        snakemake@output$detectabilites,
        sep = "\t"
    )

    fits <- lapply(interaction_degree_distributions, function(x) {
        if (directed) {
            list(
                bait = check_degree_distributions(
                    x[!is.na(degree_bait), degree_bait],
                    t = snakemake@threads
                ),
                prey = check_degree_distributions(
                    x[!is.na(degree_prey), degree_prey],
                    t = snakemake@threads
                )
            )
        } else {
            list(
                all = check_degree_distributions(
                    x$degree,
                    t = snakemake@threads
                )
            )
        }
    })

    collect <- function(element) {
        rbindlist(lapply(names(fits), function(limit) {
            rbindlist(lapply(names(fits[[limit]]), function(role) {
                data.table(
                    detection = as.numeric(limit),
                    role = role,
                    fits[[limit]][[role]][[element]]
                )
            }))
        }))
    }

    # write p-values for detection limit with bait and prey annotated
    fwrite(collect("stats"), snakemake@output$p_values, sep = "\t")

    # write model fit to file for each model
    fwrite(collect("fit"), snakemake@output$model_fits, sep = "\t")
}


main <- function() {
    nt <- snakemake@wildcards$network_type
    if (nt == "directional") {
        directed <- TRUE
    } else if (nt == "undirectional") {
        directed <- FALSE
    } else {
        stop("unknown network_type: ", nt)
    }

    if (!is.null(snakemake@input$pod_data)) {
        check_and_write(
            snakemake@input$pod_data,
            "lower_bound_pod",
            snakemake@params$min_limit,
            directed,
            log_scale = TRUE
        )
    } else {
        check_and_write(
            snakemake@input$fdr_data,
            "log_odds",
            snakemake@params$min_limit,
            directed
        )
    }
}

main()
