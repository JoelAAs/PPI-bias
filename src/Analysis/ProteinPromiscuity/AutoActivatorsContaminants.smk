import pandas as pd
import numpy as np


rule get_top_crap:
    input:
        crapome = "data/autoactivators/CrapOme6926.csv"
    output:
        crapome_proteins = "work_folder/analysis/ProteinPromiscuity/autoactivators/crapome_proteins.tsv"
    run:
        df = pd.read_csv(input.crapome, sep="\t")
        df.set_index("Uniprot ID", inplace=True)
        drop = ["geneSymbol", "RefSeq Protein ID", "Ensemble Protein ID", "Entrez Gene ID"]
        df.drop(columns=drop, inplace=True)
        
        df["mean_sc"] = df.mean(axis=1)
        
        df["uniprot_id"] = df.index
        df = df[df.mean_sc > 1]
        df[["uniprot_id", "mean_sc"]].to_csv(output.crapome_proteins, sep="\t", index=False)


rule rank_partner_effect:
    input:
        row_wise_data="work_folder/analysis/ProteinPromiscuity/row_data/{dataset}_row_wise_detection.tsv",
    output:
        ranked="work_folder/analysis/ProteinPromiscuity/autoactivators/{dataset}_{role}_partner_effect.tsv",
    params:
        min_pairs=20,
        n_simulations=1000,
    threads:
        10
    script:
        "scripts/estimate_partner_effect.py"


rule get_abundance_paxdb:
    input:
        idmapping = "work_folder/data/uniprot/HUMAN_9606_idmapping.dat.gz"
    output:
        pax_db_data="work_folder/data/paxdb_human.tsv"
    script:
        "scripts/get_format_paxdb.py"


rule get_localisation_file:
    input:
        localisation=config["localisation_file"],
        idmapping="work_folder/data/uniprot/HUMAN_9606_idmapping.dat.gz"
    output:
        with_uniprot="work_folder/data/localisation/uniprot_localisation.csv"
    run:
        localisation_df = pd.read_csv(input.localisation, sep="\t")
        localisation_df = localisation_df[localisation_df["Reliability"].isin(["Enhanced", "Supported", "Approved"])]

        idmapping = pd.read_csv(
            input.idmapping, sep="\t", header=None,
            names=["uniprot_id", "type", "Gene"]
        )
        idmapping = idmapping[idmapping["type"] == "Ensembl"]
        idmapping["Gene"] = idmapping["Gene"].str.replace(r"\.\d+$", "", regex=True)

        # accessions mapped to genes with different main locations are dropped
        loc_df = localisation_df.merge(idmapping[["uniprot_id", "Gene"]], on="Gene")[["uniprot_id", "Main location"]] \
            .drop_duplicates() \
            .drop_duplicates("uniprot_id", keep=False)
        loc_df.to_csv(output.with_uniprot, sep="\t", index=False)


rule get_mobi_data:
    output:
        mobi_data="work_folder/data/disorder/mobi_df.tsv",
        mobi_data_json="work_folder/data/disorder/mobidblite_sprot.jsonl.gz",
    params:
        url="https://data.mobidb.org/releases/2026_07/mobidblite_sprot.jsonl.gz",
    log:
        "logs/data/disorder/mobidblite_sprot.log"
    run:
        import gzip
        import json

        shell("wget {params.url} -O {output.mobi_data_json} > {log} 2>&1")

        rows = []
        with gzip.open(output.mobi_data_json, "rt") as f:
            for line in f:
                entry = json.loads(line)
                if entry["ncbi_taxon_id"] != 9606:
                    continue
                # MobiDB omits the key when MobiDB-lite predicts no disordered region
                mobidb_lite = entry.get("prediction-disorder-mobidb_lite", {"content_fraction": 0.0})
                rows.append([entry["acc"], mobidb_lite["content_fraction"]])

        pd.DataFrame(rows, columns=["uniprot_id", "disorder_fraction"]) \
            .to_csv(output.mobi_data, sep="\t", index=False)

rule group_uniform:
    input:
        ranked=expand("work_folder/analysis/ProteinPromiscuity/autoactivators/{{dataset}}_{role}_partner_effect.tsv",
            role = ["bait", "prey"]
            ),
        pax_db_data="work_folder/data/paxdb_human.tsv",
        localisation="work_folder/data/localisation/uniprot_localisation.csv",
        crapome_proteins="work_folder/analysis/ProteinPromiscuity/autoactivators/crapome_proteins.tsv",
        mobi_data="work_folder/data/disorder/mobi_df.tsv",
    output:
        annotated="work_folder/analysis/ProteinPromiscuity/autoactivators/groups/{dataset}_partner_effect.tsv",
        tests="work_folder/analysis/ProteinPromiscuity/autoactivators/groups/{dataset}_feature_tests.tsv",
    script:
        "scripts/significant_grouping.py"



rule group_degree:
    input:
        full_detection = "work_folder/naive_split/directional/full/pos/{source}.tsv",
        pax_db_data="work_folder/data/paxdb_human.tsv",
        localisation="work_folder/data/localisation/uniprot_localisation.csv",
        crapome_proteins="work_folder/analysis/ProteinPromiscuity/autoactivators/crapome_proteins.tsv",
        mobi_data="work_folder/data/disorder/mobi_df.tsv",
    output:
        tests="work_folder/analysis/ProteinPromiscuity/autoactivators/groups_degree/{source}_feature_tests.tsv",
    script:
        "scripts/signigifact_grouping_degree.py"


rule plot_grouped_features:
    input:
        tests="work_folder/analysis/ProteinPromiscuity/autoactivators/groups/{dataset}_feature_tests.tsv",
    output:
        plot="work_folder/analysis/ProteinPromiscuity/autoactivators/plot/{dataset}_feature_tests.svg"
    conda:
        "R"
    script:
        "scripts/grouped_feature_plot.R"


rule plot_grouped_degree_features:
    input:
        tests="work_folder/analysis/ProteinPromiscuity/autoactivators/groups_degree/{source}_feature_tests.tsv",
    output:
        plot="work_folder/analysis/ProteinPromiscuity/autoactivators/plot/{source}_feature_degree_tests.svg"
    conda:
        "R"
    script:
        "scripts/grouped_feature_plot.R"


rule plot_pvalue_hist_and_bar:
    input:
        ranked=expand("work_folder/analysis/ProteinPromiscuity/autoactivators/{{dataset}}_{role}_partner_effect.tsv",
            role = ["bait", "prey"]
            ),
    output:
        plot_p_dist="work_folder/analysis/ProteinPromiscuity/autoactivators/plot/{dataset}_pdist.svg",
        plot_selected="work_folder/analysis/ProteinPromiscuity/autoactivators/plot/{dataset}_selecet_qval.svg"
    conda:
        "R"
    script:
        "scripts/pval_plot.R"