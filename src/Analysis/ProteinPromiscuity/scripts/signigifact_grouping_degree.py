import significant_grouping
from significant_grouping import *
import pandas as pd

# annotate_* functions look up snakemake in their own module's globals
significant_grouping.snakemake = snakemake


def read_and_get_degree():
    degree_df = pd.read_csv(snakemake.input.full_detection, sep="\t")

    bait_degree_df = (
        degree_df.groupby("bait", as_index=False)
        .size()
        .rename({"size": "degree", "bait": "protein"}, axis=1)
    )
    prey_degree_df = (
        degree_df.groupby("prey", as_index=False)
        .size()
        .rename({"size": "degree", "prey": "protein"}, axis=1)
    )

    prey_degree_df["top"] = prey_degree_df["degree"] >= prey_degree_df[
        "degree"
    ].quantile(0.9)
    bait_degree_df["top"] = bait_degree_df["degree"] >= bait_degree_df[
        "degree"
    ].quantile(0.9)
    
    return bait_degree_df, prey_degree_df


def test(df, role, features_to_test):
    feature_res = []
    for feature in features_to_test:
        annotated = df[df[feature].notna()]
        sig = annotated["top"]
        sig_r = annotated.loc[sig, feature].mean()
        other_r = annotated.loc[~sig, feature].mean()
        cross_tab = pd.crosstab(annotated["top"], annotated[feature])
        c_or, p = fisher_exact(cross_tab)

        feature_res.append(
            [
                role,
                feature,
                annotated["top"].sum(),
                (~annotated["top"]).sum(),
                sig_r, 
                other_r,
                c_or,
                p,
            ]
        )

    feature_res = pd.DataFrame(
        feature_res,
        columns=[
            "role",
            "feature",
            "n_sig",
            "n_other",
            "sig_r",
            "other_r",
            "odds_ratio",
            "p",
        ],
    )
    return feature_res


def main():
    df_bait, df_prey = read_and_get_degree()
    
    features_to_test = {
        "fdr": ["abundance", "folding_proteins", "nulc_binding", "contaminant", "crapome", "disorded"],
        "pod": ["abundance", "folding_proteins", "nulc_binding", "contaminant", "crapome", "disorded"]
    }[snakemake.wildcards.source]
    df_bait = annotate_ms(df_bait)
    df_prey = annotate_ms(df_prey)
    
    res_bait = test(df_bait, "bait", features_to_test)
    res_prey = test(df_prey, "prey", features_to_test)

    pd.concat([res_bait, res_prey]).to_csv(snakemake.output.tests, sep="\t", index=False)


main()