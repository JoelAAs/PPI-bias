import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
from evaluate_classification import read_pairs


def min_train_to_test_embedding_distance(
    test_pairs, train_pairs, sim_idx, pair_wise_sims
):
    id_set = pa.array(sim_idx)
    b_order_train = pc.index_in(
        train_pairs["bait"].to_numpy(), value_set=id_set
    ).to_numpy()
    p_order_train = pc.index_in(
        train_pairs["prey"].to_numpy(), value_set=id_set
    ).to_numpy()

    b_order_test = pc.index_in(
        test_pairs["bait"].to_numpy(), value_set=id_set
    ).to_numpy()
    p_order_test = pc.index_in(
        test_pairs["prey"].to_numpy(), value_set=id_set
    ).to_numpy()

    max_similariy = np.zeros(len(test_pairs), dtype=np.float32)
    train_pair_identity = np.zeros(len(test_pairs), dtype=bool)
    train_class = train_pairs["interaction"].to_numpy()

    for i, (b_test, p_test) in enumerate(zip(b_order_test, p_order_test)):
        if snakemake.wildcards.network_type == "undirectional":
            max_similariy_in_train = np.maximum(
                pair_wise_sims[b_test, b_order_train]
                + pair_wise_sims[p_test, p_order_train],
                pair_wise_sims[b_test, p_order_train]
                + pair_wise_sims[p_test, b_order_train],
            )
        else:
            max_similariy_in_train = (
                pair_wise_sims[b_test, b_order_train]
                + pair_wise_sims[p_test, p_order_train]
            )

        idx = np.argmax(max_similariy_in_train)
        max_similariy[i] = max_similariy_in_train[idx]
        train_pair_identity[i] = train_class[idx]

    test_pairs["max_similariy_in_train"] = max_similariy
    test_pairs["train_pair_identity"] = train_pair_identity

    return test_pairs


def main():
    data = np.load(snakemake.input.emb_sim, allow_pickle=True)

    sim_idx = data["prot_index"]
    pair_wise_sims = data["pair_wise_sim"]

    df_train = read_pairs(snakemake.input.train, snakemake.params.predef)
    df_test = read_pairs(snakemake.input.test, snakemake.params.predef)

    df_test = min_train_to_test_embedding_distance(
        df_test[["bait", "prey", "interaction"]],
        df_train[["bait", "prey", "interaction"]],
        sim_idx,
        pair_wise_sims,
    )

    df_test.to_csv(snakemake.output.max_sim, sep="\t", index=False)


if __name__ == "__main__":
    main()
