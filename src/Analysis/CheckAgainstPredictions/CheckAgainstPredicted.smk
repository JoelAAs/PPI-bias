import os
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import numpy as np
from collections import defaultdict



rule get_zhang_heteromer:
    """
    https://datadryad.org/dataset/doi:10.5061/dryad.15dv41p84
    needs final_predictions.tar.gz. download manually to work_folder/data/predicted_interactions and un-tar it
    """
    output:
        "work_folder/data/predicted_interactions/final_predictions/final_predictions_80.tsv",
        "work_folder/data/predicted_interactions/final_predictions/final_predictions_90.tsv",
        "work_folder/data/predicted_interactions/RF2-PPI_scores",
        "work_folder/data/predicted_interactions/AF_scores",
        "work_folder/data/predicted_interactions/DCA_scores"
    run:
        
        raise IOError("You need to download these files yourself, cant wget")



rule sort_score:
    input: 
        scores = "work_folder/data/predicted_interactions/{model}_scores", # AF, RF2, DCA
    output:
        protein_sorted = temp("work_folder/data/predicted_interactions/{model}_scores_protein_sorted") # AF, RF2, DCA
    run:
        with open(output.protein_sorted, "w") as w, open(input.scores, "r") as f:
            for line in f:
                if line[0] == "#" or line.startswith("Pair"):
                    continue
                else:
                    cols = line.split("\t")
                    prot_id = "_".join(sorted(cols[0].split("_")))
                    w.write(f"{prot_id}\t{'\t'.join(cols[1:])}")

rule line_sort_score:
    input:
        protein_sorted = "work_folder/data/predicted_interactions/{model}_scores_protein_sorted"
    output:
        line_sorted = temp("work_folder/data/predicted_interactions/{model}_scores_sorted")
    threads:
        10
    shell:
        """
        if [ "{wildcards.model}" != "DCA" ]; then
            echo -e 'Pair\tinteraction_probability\tSource' > {output.line_sorted}
        else
            echo -e 'Pair\tinteraction_probability' > {output.line_sorted}
        fi
        LC_ALL=C sort --parallel={threads} -t$'\t' -k1,1 {input.protein_sorted} >> {output.line_sorted}
        """


rule join_predictions:
    """
    DCA and RF2-PPI scores of the undirected naive split pos/neg pairs, NaN where the model did not score the pair
    """
    input:
        dca = "work_folder/data/predicted_interactions/DCA_scores_sorted",
        rf2 = "work_folder/data/predicted_interactions/RF2-PPI_scores_sorted",
        pos = "work_folder/naive_split/undirectional/full/pos/{exp_set}.tsv",
        neg = "work_folder/naive_split/undirectional/full/neg/{exp_set}.tsv"
    output:
        joined_scores = "work_folder/data/predicted_interactions/joined/{exp_set}_scores.pq"
    resources:
        mem_gb = 50
    log:
        "logs/data/predicted_interactions/joined/{exp_set}_scores.log"
    run:
        df = pd.concat([pd.read_csv(input[label], sep="\t").assign(label=label) for label in ["pos", "neg"]],
                       ignore_index=True)
        pairs = pd.Index(df["bait"] + "_" + df["prey"])
        df["RF2-PPI_subset"] = None  # Source of the RF2-PPI screen: DNS, DNU, PPI, STR or NEG
        with open(log[0], "w") as fh:
            for model, path in [("DCA", input.dca), ("RF2-PPI", input.rf2)]:
                df[f"{model}_score"] = np.nan
                for chunk in pd.read_csv(path, sep="\t", chunksize=10_000_000):
                    idx = pairs.get_indexer(chunk["Pair"])
                    hit = idx >= 0
                    df.loc[idx[hit], f"{model}_score"] = chunk["interaction_probability"].to_numpy()[hit]
                    if model == "RF2-PPI":
                        df.loc[idx[hit], "RF2-PPI_subset"] = chunk["Source"].to_numpy()[hit]
                fh.write(f"{model}: {df[f'{model}_score'].notna().sum():,} of {len(df):,} pairs scored\n")
        df.to_parquet(output.joined_scores)


rule precision_curves:
    input:
        joined = "work_folder/data/predicted_interactions/joined/{exp_set}_scores.pq"
    output:
        precision = "work_folder/analysis/predicted_interactions/precision/{exp_set}_precision.tsv"
    run:
        thresholds = np.linspace(0, 1, 201)
        df = pd.read_parquet(input.joined, columns=["label", "RF2-PPI_score"]).dropna()
        n_above = {  # pairs scored above each threshold, per label
            label: len(s) - np.searchsorted(np.sort(s.to_numpy()), thresholds, side="right")
            for label, s in df.groupby("label")["RF2-PPI_score"]
        }
        res = pd.DataFrame({"threshold": thresholds, "n_pos": n_above["pos"], "n_neg": n_above["neg"]})
        res["precision"] = res["n_pos"] / (res["n_pos"] + res["n_neg"])
        res.to_csv(output.precision, sep="\t", index=False)


rule plot_precision_predicted:
    input:
        precision_fdr = "work_folder/analysis/predicted_interactions/precision/fdr_precision.tsv",
        precision_pod = "work_folder/analysis/predicted_interactions/precision/pod_precision.tsv"
    output:
        svg = "work_folder/analysis/predicted_interactions/precision/plot/pod_fdr.svg",
        class_counts = "work_folder/analysis/predicted_interactions/precision/plot/pod_fdr_class_counts.svg"
    script:
        "scripts/plot_precision_predicted.R"


rule get_spike_top90:
    input:        
        joined = "work_folder/data/predicted_interactions/joined/{exp_set}_scores.pq"
    output:
        protiens_pair_pos_90 = "work_folder/analysis/predicted_interactions/spike/{exp_set}_pos_top90.tsv"
    run:
        df = pd.read_parquet(input.joined, columns=["bait", "prey", "label", "RF2-PPI_score"])
        df = df[(df["label"] == "pos") & (df["RF2-PPI_score"] > 0.9)]
        df[["bait", "prey"]].to_csv(output.protiens_pair_pos_90, sep="\t", index=False)


rule get_pfam:
    output:
        pfam = "work_folder/data/uniprot/human_pfam.tsv"
    log:
        "logs/data/uniprot/human_pfam.log"
    shell:
        """
        wget 'https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true&fields=accession,xref_pfam&format=tsv' -O {output.pfam} > {log} 2>&1
        """


rule test_DDI:
    params:
        top_domains = 100,
        spike = 0.9
    input:
        joined = "work_folder/data/predicted_interactions/joined/{exp_set}_scores.pq",
        pfam = "work_folder/data/uniprot/human_pfam.tsv"
    output:
        domain_seperation = "work_folder/analysis/predicted_interactions/spike/{exp_set}_domain_enrichment.tsv"
    run:
        pos = pd.read_parquet(input.joined, columns=["bait", "prey", "label", "RF2-PPI_score"])
        pos = pos[(pos["label"] == "pos") & pos["RF2-PPI_score"].notna()].reset_index(drop=True)
        spike = (pos["RF2-PPI_score"] > params.spike).to_numpy()
        n_spike, n_rest = spike.sum(), (~spike).sum()

        pfam = pd.read_csv(input.pfam, sep="\t").dropna()  # Entry, Pfam as "PF00001;PF00002;"
        pfam = pfam.assign(domain=pfam["Pfam"].str.rstrip(";").str.split(";")).explode("domain")
        pfam = pfam.rename(columns={"Entry": "protein"})[["protein", "domain"]]

        # one row per (pair, protein, domain); a pair carries a domain if either protein has it
        carriers = pd.concat([
            pd.DataFrame({"pair": pos.index, "protein": pos[side]}) for side in ["bait", "prey"]
        ]).merge(pfam, on="protein")
        carriers["spike"] = spike[carriers["pair"].to_numpy()]
        pair_domain = carriers.drop_duplicates(["pair", "domain"])

        top = pair_domain["domain"].value_counts().head(params.top_domains).index
        pair_domain = pair_domain[pair_domain["domain"].isin(top)]
        res = pair_domain.groupby("domain")["spike"].agg(n_spike_with="sum", n_with="size")
        res["n_rest_with"] = res["n_with"] - res["n_spike_with"]
        res["frac_spike"] = res["n_spike_with"] / n_spike
        res["frac_rest"] = res["n_rest_with"] / n_rest
        # distinct proteins carrying the domain among spike pairs, few means a protein rather than a domain effect
        res["n_proteins_spike"] = carriers[carriers["spike"] & carriers["domain"].isin(top)].groupby("domain")["protein"].nunique()

        tests = [fisher_exact([[a, n_spike - a], [c, n_rest - c]]) for a, c in zip(res["n_spike_with"], res["n_rest_with"])]
        res["odds_ratio"] = [t[0] for t in tests]
        res["p_val"] = [t[1] for t in tests]
        res["q_val"] = false_discovery_control(res["p_val"])
        res.sort_values("p_val").to_csv(output.domain_seperation, sep="\t")
    
