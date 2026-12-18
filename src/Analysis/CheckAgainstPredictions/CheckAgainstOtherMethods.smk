
rule get_precison_rates:
    """
    Precision of other detection methods, taking the undirected pos/neg sets as true interactions and non-interactions
    """
    params:
        other_methods = ["MI:0055", "MI:1314"], # FRET, BioID
        n_bootstrap = config["bootstrap_replicates"]
    input:
        intact = "work_folder/data/intact/human.txt",
        pos = "work_folder/naive_split/undirectional/full/pos/{exp_set}.tsv",
        neg = "work_folder/naive_split/undirectional/full/neg/{exp_set}.tsv"
    output:
        precision = "work_folder/analysis/other_methods/precision/{exp_set}.tsv"
    resources:
        mem_gb = 20
    log:
        "logs/analysis/other_methods/precision/{exp_set}.log"
    script:
        "scripts/get_precision_rates.py"

rule plot_precision:
    input:
        precision = expand("work_folder/analysis/other_methods/precision/{exp_set}.tsv",
            exp_set=["fdr", "pod"])
    output:
        "work_folder/analysis/other_methods/precision/plots/precision.svg"
    log:
        "logs/analysis/other_methods/precision/plots/precision.log"
    script:
        "scripts/plot_precision.R"


rule get_fdr_for:
    params:
        pod_neg_limit = 3,
        pod_pos_limit = 0.15
    input:
        ms_pod = "work_folder/analysis/POD/undirectional/POD_ms.pq",
        y2h_pod = "work_folder/analysis/POD/undirectional/POD_y2h.pq",
        y2h_leave_out = "work_folder/inferred_search_space/experimental_method/20211142_MI-0397.csv",
        ms_leave_out = "work_folder/inferred_search_space/experimental_method/32707033_MI-0096.csv"
    output:
        rates = "work_folder/analysis/other_methods/leave_out/fdr_for.csv"
    log:
        "logs/analysis/other_methods/leave_out_fdr_for.log"
    script:
        "scripts/leave_out_fdr_for.py"
