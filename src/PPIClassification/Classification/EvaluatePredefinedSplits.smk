# ILP output layout: results_matched/split{seed}/{pos_set}_{neg_set}/{split}{suffix}.csv
# cand = negatives drawn from the HRNI candidate set, nonobs = ILP-sampled non-observed negatives
ILP_STATE_SUFFIX = {"cand": "_ilp_candidates", "nonobs": "_ilp"}


rule get_hippie_extra_sequences:
    input:
        splits=expand(
            "results_matched/split{seed}/hippie_{neg_set}/{split}{suffix}.csv",
            seed=config["predef_split"]["seeds"],
            neg_set=["fdr", "pod"],
            split=["train", "val", "test_balanced"],
            suffix=list(ILP_STATE_SUFFIX.values()),
        ) + expand(
            "results_matched/split{seed}/hippie_{neg_set}/test_realistic.csv",
            seed=config["predef_split"]["seeds"],
            neg_set=["fdr", "pod"],
        ),
        canonical_fasta="work_folder/protein_sequences/uniprot_canonical.fasta",
    output:
        fasta="work_folder/protein_sequences/hippie_extra.fasta",
    log:
        "logs/protein_sequences/hippie_extra.log",
    run:
        split_proteins = set()
        for f in input.splits:
            df = pd.read_csv(f, dtype={"protein1": str, "protein2": str})
            split_proteins |= set(df["protein1"]) | set(df["protein2"])

        with open(input.canonical_fasta) as fh:
            canonical = {line.split("|")[1] for line in fh if line.startswith(">")}

        missing = sorted(split_proteins - canonical)
        ac_pattern = re.compile(r'\|([A-Z0-9]+)\|')
        written = 0
        with open(log[0], "w") as logf, open(output.fasta, "w") as w:
            logf.write(f"{len(split_proteins)} proteins in hippie splits, {len(missing)} not in canonical fasta\n")
            for batch in _batches(missing, 100):
                resp = requests.get(
                    "https://rest.uniprot.org/uniprotkb/search",
                    params={"query": " OR ".join(f"accession:{ac}" for ac in batch), "format": "fasta", "size": len(batch) + 10},
                )
                resp.raise_for_status()
                written += _parse_and_write(resp.text, {ac: ac for ac in batch}, ac_pattern, w)
                time.sleep(0.05)
            logf.write(f"{written}/{len(missing)} sequences written\n")
        if written != len(missing):
            raise ValueError(f"Only {written}/{len(missing)} hippie accessions returned by UniProt")


rule get_hippie_extra_esm2_embeddings:
    params:
        model = config["embedding_model"],
        script_location = "src/PPIClassification/Embeddings/get_embeddings.py"
    input:
        fasta = "work_folder/protein_sequences/hippie_extra.fasta"
    output:
        embeddings = "work_folder/embeddings/hippie_extra_ESM2.pt"
    log:
        "logs/embeddings/hippie_extra_ESM2.log"
    container: "/beegfs/scratch/ieo7513/.snakemake/apptainer/huggingface-transformers-all-latest-gpu-latest.sif" # run with --apptainer-args="--nv"
    shell:
        """
        python3 {params.script_location} \
        --protein_fasta {input.fasta} \
        --model_name {params.model} \
        --embedding_output {output.embeddings} \
        > {log} 2>&1
        """


rule get_hippie_extra_prostT5_embeddings:
    params:
        model = config.get("prostt5_model", "Rostlab/ProstT5"),
        script_location = "src/PPIClassification/Embeddings/get_embeddings_prostt5.py"
    input:
        fasta = "work_folder/protein_sequences/hippie_extra.fasta"
    output:
        embeddings = "work_folder/embeddings/hippie_extra_ProstT5.pt"
    log:
        "logs/embeddings/hippie_extra_ProstT5.log"
    container: "/beegfs/scratch/ieo7513/.snakemake/apptainer/huggingface-transformers-all-latest-gpu-latest.sif" # run with --apptainer-args="--nv"
    shell:
        """
        python3 {params.script_location} \
        --protein_fasta {input.fasta} \
        --model_name {params.model} \
        --embedding_output {output.embeddings} \
        > {log} 2>&1
        """


rule get_hippie_extra_mean_max_features:
    input:
        embeddings = "work_folder/embeddings/hippie_extra_{esm_model}.pt"
    output:
        protein_embeddings = "work_folder/embeddings/hippie_extra_{esm_model}_mean_max.csv.gz"
    script:
        "../Embeddings/get_mean_max_embeddings.py"


rule join_hippie_extra_embeddings:
    input:
        canonical = "work_folder/embeddings/canonical_{esm_model}_mean_max.csv.gz",
        extra = "work_folder/embeddings/hippie_extra_{esm_model}_mean_max.csv.gz"
    output:
        protein_embeddings = "work_folder/embeddings/predef_{esm_model}_mean_max.csv.gz"
    shell:
        """
        (zcat {input.canonical}; zcat {input.extra} | tail -n +2) | gzip > {output.protein_embeddings}
        """


rule balanced_predef_splits:
    """
    Currently, the Bernett ILP cannot drop postive protein pairs resulting in a 
        imbalance if the number of candidate negatives are too small.
    Therefore, we will use the splits generated and rebalance them allowing for positives to be dropped.
        Ofc this will break some of the balancing so we need to redo the bias analysis after
    """
    input:
        ilp_data=lambda wc: f"results_matched/split{wc.seed}/{wc.pos_set}_{wc.neg_set}/{wc.split}{ILP_STATE_SUFFIX[wc.state]}.csv"
    output:
        balanced="results_matched/balanced/split{seed}/{pos_set}_{neg_set}-{state}/{split}.csv"
    log:
        "logs/results_matched/balanced/split{seed}/{pos_set}_{neg_set}-{state}/{split}.log"
    script:
        "scripts/balance_predefined_splits.py"
