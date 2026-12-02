import numpy as np
import pandas as pd

def load_unit_embeddings(path):
    df = pd.read_csv(path, sep="\t").set_index("id_col")
    embeddings = df.to_numpy(np.float64)
    embeddings = embeddings - embeddings.mean(
        axis=0
    )  # centre
    embeddings /= np.linalg.norm(
        embeddings, axis=1, keepdims=True
    )  # unit length
    return df.index.to_numpy(), embeddings.astype(np.float32)


def main():
    prot_index, embeddings = load_unit_embeddings(snakemake.input.protein_embeddings)
    pair_wise_sim = embeddings @ embeddings.T

    np.savez_compressed(
        snakemake.output.emb_sim,
        prot_index=prot_index,
        pair_wise_sim=pair_wise_sim,
    )


if __name__ == "__main__":
    main()