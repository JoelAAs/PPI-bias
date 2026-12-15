import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio
from py_qvalue import qvalue


# MS
def annotate_abundance(df, high_fraction=0.10):
    paxdb_df = pd.read_csv(
        snakemake.input.pax_db_data, sep="\t", usecols=["uniprot_id", "abundance"]
    ).rename({"uniprot_id": "protein"}, axis=1)
    top_quant_abundance = paxdb_df["abundance"].quantile(1 - high_fraction)
    paxdb_df["abundance"] = paxdb_df["abundance"] >= top_quant_abundance

    df = df.merge(paxdb_df, on="protein", how="left")
    return df


def annotate_crapome_status(df):
    df_crapome = pd.read_csv(
        snakemake.input.crapome_proteins,
        sep="\t"
    )
    df["crapome"] = df["protein"].isin(df_crapome["uniprot_id"])
    return df


def annotate_folding(df):
    query = "https://rest.uniprot.org/uniprotkb/stream?format=tsv&compressed=true&query=organism_id:9606"
    go_chap = set(
        pd.read_csv(
            f"{query}%20AND%20go:0044183&fields=accession", sep="\t", compression="gzip"
        )["Entry"]
    )
    go_hold = set(
        pd.read_csv(
            f"{query}%20AND%20go:0140309&fields=accession", sep="\t", compression="gzip"
        )["Entry"]
    )

    folding_proteins = go_chap | go_hold
    df["folding_proteins"] = df["protein"].isin(folding_proteins)
    return df


def annotate_nucleotide_binding(df):
    query = "https://rest.uniprot.org/uniprotkb/stream?format=tsv&compressed=true&query=organism_id:9606"
    nulc_binding = set(
        pd.read_csv(
            f"{query}%20AND%20GO:0003676&fields=accession", sep="\t", compression="gzip"
        )["Entry"]
    )

    df["nulc_binding"] = df["protein"].isin(nulc_binding)
    return df


def annotate_common_contaminant(df):
    # https://doi.org/10.1021/acs.jproteome.2c00145
    contaminants_df = pd.read_excel(
        "https://raw.githubusercontent.com/HaoGroup-ProtContLib/Protein-Contaminant-Libraries-for-DDA-and-DIA-Proteomics/main/Universal%20protein%20contaminant%20FASTA/Contaminant%20protein%20information%20in%20the%20FASTA%20library%20and%20the%20potential%20source%20of%20contaminations.xlsx",
        skiprows=1,
    )
    df["contaminant"] = df["protein"].isin(contaminants_df["Uniprot ID"])

    return df

def annotate_IDRs(df):
    mobi_df = pd.read_csv(
        snakemake.input.mobi_data, sep="\t", usecols=["uniprot_id", "disorder_fraction"]
    ).rename({"uniprot_id": "protein"}, axis=1)
    mobi_df["disorded"] = mobi_df["disorder_fraction"] > 0.3
    del mobi_df["disorder_fraction"]
    df = df.merge(mobi_df, on="protein", how="left")
    return df


def annotate_ms(df):
    df = annotate_abundance(df)
    df = annotate_folding(df)
    df = annotate_nucleotide_binding(df)
    df = annotate_common_contaminant(df)
    df = annotate_crapome_status(df)
    df = annotate_IDRs(df)
    return df

# y2h
def annotate_nucleoplasm_localisation(df):
    loc_df = pd.read_csv(snakemake.input.localisation, sep="\t").rename(
        {"uniprot_id": "protein"}, axis=1
    )
    loc_df["nucleoplasm"] = loc_df["Main location"].str.contains("Nucleoplasm")
    df = df.merge(loc_df[["protein", "nucleoplasm"]], on="protein", how="left")
    return df

def annotate_coactive_tf(df):
    query = "https://rest.uniprot.org/uniprotkb/stream?format=tsv&compressed=true&query=organism_id:9606"
    go_coactive = set(
        pd.read_csv(f"{query}%20AND%20go:0001228&fields=accession", sep="\t", compression="gzip")["Entry"])
    go_activetf = set(
        pd.read_csv(f"{query}%20AND%20go:0003713&fields=accession", sep="\t", compression="gzip")["Entry"])
    tfs = go_coactive | go_activetf

    df["coac_tfs"] = df["protein"].isin(tfs)

    return df

def annotate_y2h(df):
    df = annotate_nucleoplasm_localisation(df)
    df = annotate_folding(df)
    df = annotate_coactive_tf(df)
    df = annotate_IDRs(df)
    return df


def read_role_effects(path):
    df = pd.read_csv(path, sep="\t", index_col=0).dropna(subset=["p_vs_specific"])
    role = df.index.name  # estimate_partner_effect.py writes the role as the index name
    df = df.rename_axis("protein").reset_index()
    df["role"] = role
    # q-values within role, as each role is its own set of tests
    df["quvalue"] = qvalue(df["p_vs_specific"].to_numpy(), lfdr_out=False)["qvalues"]
    df["sig"] = df["quvalue"] < 0.05
    return df


def main():
    df_protein_effects = pd.concat(
        [read_role_effects(path) for path in snakemake.input.ranked], ignore_index=True
    )

    dataset = snakemake.wildcards.dataset

    if dataset == "ms":
        df_protein_effects = annotate_ms(df_protein_effects)
    elif dataset == "y2h":
        df_protein_effects = annotate_y2h(df_protein_effects)
    else:
        raise ValueError(f"Unkown dataset: {dataset}")

    features_to_test = {
        "ms": ["abundance", "folding_proteins", "nulc_binding", "contaminant", "crapome", "disorded"],
        "y2h": ["nucleoplasm", "folding_proteins", "coac_tfs", "disorded"],
    }[dataset]

    feature_res = []
    for role, role_df in df_protein_effects.groupby("role"):
        for feature in features_to_test:
            annotated = role_df[role_df[feature].notna()]
            sig = annotated["sig"]
            sig_r = annotated.loc[sig, feature].mean()
            other_r = annotated.loc[~sig, feature].mean() 
            cross_tab = pd.crosstab(annotated["sig"], annotated[feature])
            c_or, p = fisher_exact(cross_tab)
            
            feature_res.append(
                [
                    role,
                    feature,
                    annotated["sig"].sum(),
                    (~annotated["sig"]).sum(),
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

    df_protein_effects.to_csv(snakemake.output.annotated, sep="\t", index=False)
    feature_res.to_csv(snakemake.output.tests, sep="\t", index=False)


if __name__ == "__main__":
    main()
