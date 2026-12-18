import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import beta

id_pattern = snakemake.config["id_pattern"]
bait_col, prey_col = f"{id_pattern}_bait", f"{id_pattern}_prey"


def evaluate(pod_path, leave_out_path, dataset):
    pod = pq.read_table(pod_path, columns=[
        bait_col, prey_col, "n_tested", "n_observed",
        "alpha_post", "beta_post"],
    ).to_pandas(split_blocks=True, self_destruct=True)

    pod["pair_id"] = pod[bait_col] + ":" + pod[prey_col]  # undirected POD is stored with bait < prey
    n_tests = pod.shape[0]
    
    row = pod.iloc[0]
    prior_alpha = row["alpha_post"] - row["n_observed"]
    prior_beta = row["beta_post"] - (row["n_tested"] - row["n_observed"])

    # 2. remove protein pairs from pod from correct leave out.
    held = pd.read_csv(leave_out_path, sep="\t")
    held["pair_id"] = held[[bait_col, prey_col]].apply(lambda row: ":".join(sorted(row)), axis=1)
    held = held.groupby("pair_id", as_index=False).agg(
        held_tested=("n_tested", "sum"), held_observed=("n_observed", "sum"))

    held_size = held.shape[0]
    df = pod.merge(held, on="pair_id", how="inner")
    df["n_tested_loo"] = (df["n_tested"] - df["held_tested"]).clip(lower=0)
    df["n_observed_loo"] = (df["n_observed"] - df["held_observed"]).clip(lower=0)

    # 3. calculate the Q.025 for affected rows
    df["alpha_post_loo"] = prior_alpha + df["n_observed_loo"]
    df["beta_post_loo"] = prior_beta + df["n_tested_loo"] - df["n_observed_loo"]
    df["lower_bound_pod_loo"] = beta.ppf(
        0.025, df["alpha_post_loo"], df["beta_post_loo"])

    df["pos"] = df["lower_bound_pod_loo"] > snakemake.params.pod_pos_limit

    fp_dict = []
    df["neg"] = (df["n_tested_loo"] >= snakemake.params.pod_neg_limit) & (df["n_observed_loo"] == 0)
    ss_df = df[
        (df["pos"]) |
        (df["neg"])
    ]

    pos_rows, neg_rows = ss_df[ss_df["pos"]], ss_df[ss_df["neg"]]
    tp = pos_rows["held_observed"].sum()
    fn = pos_rows["held_tested"].sum() - tp
    fp = neg_rows["held_observed"].sum()
    tn = neg_rows["held_tested"].sum() - fp
    FDR = fp/(fp+tp)
    FOR = fn/(tn+fn)
    cov = ss_df.shape[0]
    fp_dict.append([tp, fp, fn, tn, FDR, FOR, cov, held_size, n_tests])

    return fp_dict


results = []
for dataset, pod_path, held_path in [
    ("y2h", snakemake.input.y2h_pod, snakemake.input.y2h_leave_out),
    ("ms", snakemake.input.ms_pod, snakemake.input.ms_leave_out),
]:
    for row in evaluate(pod_path, held_path, dataset):
        print(dataset, row, flush=True)
        results.append([dataset] + row)

pd.DataFrame(results, columns=[
    "dataset", "TP", "FP", "FN", "TN",
    "fdr", "for", "overlap", "study_tests", "total_tests"
]).to_csv(snakemake.output.rates, sep="\t", index=False)
