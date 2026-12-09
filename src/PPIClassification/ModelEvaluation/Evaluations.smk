from scipy.stats import spearmanr

rule plot_degree_balance:
    input:
        metrics="work_folder/analysis/subset_similarity/balance/all_metrics_{network_type}.csv",
    output:
        plot="work_folder/analysis/subset_similarity/balance/plots/{network_type}_degree_balance.png",
    log:
        "logs/analysis/subset_similarity/balance/plots/{network_type}_degree_balance.log",
    script:
        "scripts/plot_degree_balance.py"


rule get_non_observbed_negatives:
    input:
        test_neg="work_folder/subsets/{source}/test/{dataset}_{network_type}_neg.csv",
        test_pos="work_folder/subsets/{source}/test/{dataset}_{network_type}_pos.csv",
    output:
        no_selected_negative="work_folder/subsets/{source}/test/{dataset}_{network_type}_neg_no.csv"
    script:
        "scripts/get_equivalent_negative.py"


## Naive split
rule naive_model_metrics:
    params:
        predef=False
    input:
        saved_model="work_folder/classification/naive_split/{classifier}/model/{network_type}_{pos_set}_{neg_set}{no}_seed_{seed}_{esm_model}.joblib",
        train="work_folder/naive_split/seed_{seed}_train/{network_type}/balanced/{pos_set}_{neg_set}{no}.tsv",
        test="work_folder/naive_split/seed_{seed}_test/{network_type}/balanced/{pos_set}_{neg_set}{test_no}.tsv",
        max_sim="work_folder/classification/embedding_sim_auc/train_test/{network_type}_{pos_set}_{neg_set}{no}_seed_{seed}_{esm_model}_neg_test_{test_no}_min_sim.tsv",
        protein_embeddings="work_folder/embeddings/canonical_{esm_model}_mean_max.csv.gz",
    output:
        metrics="work_folder/classification/naive_split/{classifier}/metrics/{network_type}_{pos_set}_{neg_set}{no}_seed_{seed}_{esm_model}_test{test_no}_metrics.tsv",
        pred="work_folder/classification/naive_split/{classifier}/predictions/{network_type}_{pos_set}_{neg_set}{no}_seed_{seed}_{esm_model}_test{test_no}_pred.tsv.gz",
    log:
        "logs/classification/naive_split/{classifier}/metrics/{network_type}_{pos_set}_{neg_set}{no}_seed_{seed}_{esm_model}_test{test_no}_metrics.log",
    threads: 1
    resources:
        mem_gb=6,
    script:
        "scripts/evaluate_classification.py"


rule naive_all_metrics:
    input:
        metrics=lambda wc: expand(
            "work_folder/classification/naive_split/{classifier}/metrics/{network_type}_{pos_set}_{neg_set}{no}_seed_{seed}_{esm_model}_test{test_no}_metrics.tsv",
            **dict(wc.items()),  # classifier, network_type, esm_model
            pos_set=["hippie"] + list(config["naive_split"]["positive"]),
            neg_set=list(config["naive_split"]["negative"]),
            no=["", "-no"],
            test_no=["", "-no"],
            seed=config["naive_split"]["seeds"],
        ),
    output:
        all_metrics="work_folder/classification/naive_split/{classifier}/all_metrics_{network_type}_{esm_model}.tsv",
    shell:
        "awk 'FNR > 1 || NR == 1' {input.metrics} > {output.all_metrics}"

rule plot_naive_performance:
    input:
        all_metrics=expand("work_folder/classification/naive_split/{{classifier}}/all_metrics_{{network_type}}_{esm_model}.tsv",
            esm_model=config["naive_split"]["esm_model"]
        )
    output:
        auc="work_folder/classification/naive_split/plots/{network_type}_{classifier}_auc_hrni_test.svg",
        auc_embedding="work_folder/classification/naive_split/plots/{network_type}_{classifier}_auc_hrni_test_by_embedding.svg",
        delta_test="work_folder/classification/naive_split/plots/{network_type}_{classifier}_delta_hrni_vs_no_test.svg",
        delta_adj="work_folder/classification/naive_split/plots/{network_type}_{classifier}_delta_auc_vs_adjusted.svg",
    script:
        "scripts/plot_naive_performance.R"

## Predef
rule predef_model_metrics:
    params:
        predef=True
    input:
        saved_model="work_folder/classification/predef/{classifier}/model/{network_type}_{pos_set}_{neg_set}_{state}_seed_{seed}_{esm_model}.joblib",
        train="results_matched/balanced/split{seed}/{pos_set}_{neg_set}-{state}/train.csv",
        test="results_matched/balanced/split{seed}/{pos_set}_{neg_set}-{test_state}/test_balanced.csv",
        max_sim="work_folder/classification/embedding_sim_auc/predef_train_test/{network_type}_{pos_set}_{neg_set}_{state}_seed_{seed}_{esm_model}_test_{test_state}_min_sim.tsv",
        protein_embeddings = "work_folder/embeddings/predef_{esm_model}_mean_max.csv.gz",
    output:
        metrics="work_folder/classification/predef/{classifier}/metrics/{network_type}_{pos_set}_{neg_set}_{state}_seed_{seed}_{esm_model}_test_{test_state}_metrics.tsv",
        pred="work_folder/classification/predef/{classifier}/predictions/{network_type}_{pos_set}_{neg_set}_{state}_seed_{seed}_{esm_model}_test_{test_state}_pred.tsv.gz",
    log:
        "logs/classification/predef/{classifier}/metrics/{network_type}_{pos_set}_{neg_set}_{state}_seed_{seed}_{esm_model}_test_{test_state}_metrics.log",
    threads: 1
    resources:
        mem_gb=10,
    script:
        "scripts/evaluate_classification.py"


rule predef_all_metrics:
    input:
        metrics=lambda wc: expand(
            "work_folder/classification/predef/xgboost/metrics/{network_type}_{pos_set}_{neg_set}_{state}_seed_{seed}_{esm_model}_test_{test_state}_metrics.tsv",
            network_type="undirectional",
            esm_model = config["naive_split"]["esm_model"],
            pos_set=["hippie", "fdr", "pod"],
            neg_set=["fdr", "pod"],
            state=["cand", "nonobs"],
            test_state=["cand", "nonobs"],
            seed=config["predef_split"]["seeds"],
        ),
    output:
        all_metrics="work_folder/classification/predef/xgboost/all_metrics.tsv",
    shell:
        "awk 'FNR > 1 || NR == 1' {input.metrics} > {output.all_metrics}"


# rule plot_pair_embedding_cosine_similarity:
#     params:
#     input:
#         dataset="work_folder/naive_split/seed_{seed}_train/{network_type}/balanced/{pos_set}_{neg_set}{no}.tsv",
#         protein_embeddings="work_folder/embeddings/canonical_{esm_model}_mean_max.csv.gz",
#     output:
#         emb_sim_vs_score="work_folder/classification/embedding_sim_auc/plots/{dataset}_{source}_{network_type}_{esm_model}_cosine_sim_vs_score.png",
#     log:
#         "logs/classification/{source}/embedding_sim_auc/plots/{dataset}_{network_type}_{esm_model}_cosine_sim_vs_score.log",
#     resources:
#         mem_gb=16,
#     script:
#         "scripts/plot_cosine_sim_vs_score.py"


rule compare_predef_naive:
    input:
        predef_metrics="work_folder/classification/predef/xgboost/all_metrics.tsv",
        naive_metrics= expand("work_folder/classification/naive_split/xgboost/all_metrics_undirectional_{esm_model}.tsv",
            esm_model=config["naive_split"]["esm_model"]
        )
    output:
        pr_na="work_folder/classification/performance/predef_and_naive.tsv"
    shell:
        "awk 'FNR > 1 || NR == 1' {input} > {output}"

rule plot_predef_naive:
    input:
        metrics="work_folder/classification/performance/predef_and_naive.tsv"
    output:
        pref_plot="work_folder/classification/performance/plot/predef_and_naive.svg",
        delta_no="work_folder/classification/performance/plot/predef_and_naive_delta_hrni_no.svg",
        emb_delta="work_folder/classification/performance/plot/emb_simple_model_delta.svg",
    log:
        "logs/classification/performance/predef_and_naive.log"
    resources:
        mem_gb=1,
    script:
        "scripts/plot_predef_naive.R"

rule protein_embedding_cosine_similarity:
    input:
        protein_embeddings="work_folder/embeddings/canonical_{esm_model}_mean_max.csv.gz",
    output:
        emb_sim="work_folder/classification/embedding_sim_auc/pairwise_cosine_similarity_{esm_model}.npz",
    log:
        "logs/classification/embedding_sim_auc/protein_embedding_cosine_similarity_{esm_model}.log",
    script:
        "scripts/protein_embedding_cosine_similarity.py"


rule predef_protein_embedding_cosine_similarity:
    input:
        protein_embeddings="work_folder/embeddings/predef_{esm_model}_mean_max.csv.gz",
    output:
        emb_sim="work_folder/classification/embedding_sim_auc/predef/pairwise_cosine_similarity_{esm_model}.npz",
    log:
        "logs/classification/embedding_sim_auc/predef/protein_embedding_cosine_similarity_{esm_model}.log",
    script:
        "scripts/protein_embedding_cosine_similarity.py"


rule predef_min_embedding_similarity_between_train_test:
    params:
        predef=True
    input:
        train="results_matched/balanced/split{seed}/{pos_set}_{neg_set}-{state}/train.csv",
        test="results_matched/balanced/split{seed}/{pos_set}_{neg_set}-{test_state}/test_balanced.csv",
        emb_sim="work_folder/classification/embedding_sim_auc/predef/pairwise_cosine_similarity_{esm_model}.npz",
    output:
        max_sim="work_folder/classification/embedding_sim_auc/predef_train_test/{network_type}_{pos_set}_{neg_set}_{state}_seed_{seed}_{esm_model}_test_{test_state}_min_sim.tsv",
    log:
        "logs/classification/embedding_sim_auc/predef_train_test/{network_type}_{pos_set}_{neg_set}_{state}_seed_{seed}_{esm_model}_test_{test_state}_min_sim.log",
    script:
        "scripts/set_wise_min_embedding_distance.py"


rule min_embedding_similarity_between_train_test:
    params:
        predef=False
    input:
        train="work_folder/naive_split/seed_{seed}_train/{network_type}/balanced/{pos_set}_{neg_set}{no}.tsv",
        test="work_folder/naive_split/seed_{seed}_test/{network_type}/balanced/{pos_set}_{neg_set}{test_no}.tsv",
        emb_sim="work_folder/classification/embedding_sim_auc/pairwise_cosine_similarity_{esm_model}.npz",
    output:
        max_sim="work_folder/classification/embedding_sim_auc/train_test/{network_type}_{pos_set}_{neg_set}{no}_seed_{seed}_{esm_model}_neg_test_{test_no}_min_sim.tsv",
    log:
        "logs/classification/embedding_sim_auc/train_test/{network_type}_{pos_set}_{neg_set}{no}_seed_{seed}_{esm_model}_neg_test_{test_no}_min_sim.log",
    script:
        "scripts/set_wise_min_embedding_distance.py"


rule prediction_acc_1nn_to_xgboost:
    input:
        all_metrics=expand("work_folder/classification/naive_split/{{classifier}}/all_metrics_{{network_type}}_{esm_model}.tsv",
            esm_model=config["naive_split"]["esm_model"]
        )
    output:
        plot="work_folder/classification/naive_split/plots/{network_type}_{classifier}_embedding_auc.svg",
    script:
        "scripts/plot_1nn_to_xgboost_auc.R"