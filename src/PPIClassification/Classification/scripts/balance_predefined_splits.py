import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "DataSplit" / "scripts"))
from define_test_set import define_test_set
from sample_balance_multi_network_functions import sanity_check


def read_edges(path):
    """
    ILP splits are allways undirected
    """
    df = pd.read_csv(path, sep=",")
    df["label"] = df["label"].astype(int)
    df = df[df["protein1"] != df["protein2"]]
    swap = (df["protein1"] > df["protein2"]).to_numpy()
    df = pd.DataFrame({
        "protein1": np.where(swap, df["protein2"], df["protein1"]),
        "protein2": np.where(swap, df["protein1"], df["protein2"]),
        "label": df["label"]
    })
    df.rename(columns={"protein1": "bait", "protein2": "prey"}, inplace=True)
    df.drop_duplicates(ignore_index=True) # wont be any but wont hurt
    df_neg = df[df["label"] == 0].copy()
    del df_neg["label"]
    df_pos = df[df["label"] == 1].copy()
    del df_pos["label"]
    
    return df_pos, df_neg


def main():
    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    directed=False

    pos_df, neg_df = read_edges(snakemake.input.ilp_data)
    
    pos_prots = set(pos_df["bait"]) | set(pos_df["prey"])
    neg_df = neg_df[(neg_df["bait"].isin(pos_prots)) & (neg_df["prey"].isin(pos_prots))]
    
    balanced_pos, balanced_neg = define_test_set(pos_df, neg_df, directed=directed) # is just the balancing, look over naming
    sanity_check([balanced_pos], [balanced_neg], [pos_df], [neg_df], directed=directed)
    print(f"Balanced positive: {balanced_pos.shape[0]}, negative: {balanced_neg.shape[0]}", flush=True)

    balanced = pd.concat(
        [balanced_pos.assign(interaction=True), balanced_neg.assign(interaction=False)],
        ignore_index=True
    )
    balanced.rename(columns={"bait": "protein1", "prey": "protein2", "interaction": "label"}, inplace=True)
    balanced.to_csv(snakemake.output.balanced, sep=",", index=False)


if __name__ == "__main__":
    main()
