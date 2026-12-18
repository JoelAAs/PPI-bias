import numpy as np
import pandas as pd

ID_A = "#ID(s) interactor A"
ID_B = "ID(s) interactor B"
METHOD = "Interaction detection method(s)"


def load_other_pairs(intact_file, methods):
    """
    Undirected protein pairs reported by each of the other methods in the IntAct MITAB export
    :param intact_file: IntAct MITAB file
    :param methods: (list) PSI-MI codes, e.g. "MI:0055"
    :return: DataFrame method, bait, prey with bait < prey, as in the undirected naive split sets
    """
    df = pd.read_csv(intact_file, sep="\t", usecols=[ID_A, ID_B, METHOD], dtype=str)
    df["method"] = df[METHOD].str.extract(r'psi-mi:"(MI:\d+)"', expand=False)
    df = df[df["method"].isin(methods)]

    a = df[ID_A].str.extract(r"uniprotkb:([A-Z0-9]+)", expand=False)
    b = df[ID_B].str.extract(r"uniprotkb:([A-Z0-9]+)", expand=False)
    pairs = pd.DataFrame({"method": df["method"], "a": a, "b": b}).dropna()  # non-protein interactors
    pairs = pairs[pairs["a"] != pairs["b"]]  # pos/neg sets have no self-pairs

    pairs["bait"] = pairs["a"].where(pairs["a"] < pairs["b"], pairs["b"])
    pairs["prey"] = pairs["b"].where(pairs["a"] < pairs["b"], pairs["a"])
    return pairs[["method", "bait", "prey"]].drop_duplicates()


def protein_bootstrap(hits, n_bootstrap, seed=0):
    """
    95% interval of precision from resampling proteins with replacement, as pairs sharing a protein are dependent.
    Each pair counts once for each of its two proteins, as in test_shared_annotations.py.
    :param hits: DataFrame bait, prey, label ("pos"/"neg") of the labelled pairs of one method
    :param n_bootstrap: number of bootstrap replicates
    :return: (ci_lo, ci_hi)
    """
    proteins, idx = np.unique(np.concatenate([hits["bait"], hits["prey"]]), return_inverse=True)
    n_prot = len(proteins)
    is_pos = np.tile((hits["label"] == "pos").to_numpy(), 2)
    pos_cnt = np.bincount(idx, weights=is_pos.astype(float), minlength=n_prot)
    neg_cnt = np.bincount(idx, weights=(~is_pos).astype(float), minlength=n_prot)

    rng = np.random.default_rng(seed)
    precision = np.empty(n_bootstrap)
    for i in range(n_bootstrap):
        w = np.bincount(rng.choice(n_prot, size=n_prot), minlength=n_prot)  # times each protein is drawn
        tp, fp = w @ pos_cnt, w @ neg_cnt
        precision[i] = tp / (tp + fp)
    return np.percentile(precision, [2.5, 97.5])


if __name__ == "__main__":
    log = open(snakemake.log[0], "w")
    methods = snakemake.params.other_methods

    other = load_other_pairs(snakemake.input.intact, methods)
    print(f"other-method pairs:\n{other['method'].value_counts()}", file=log, flush=True)

    labelled, set_size = [], {}
    for label in ["pos", "neg"]:
        edges = pd.read_csv(snakemake.input[label], sep="\t", dtype=str)
        labelled.append(other.merge(edges, on=["bait", "prey"]).assign(label=label))
        set_size[label] = len(edges)
        print(f"{label}: {len(edges)} pairs", file=log, flush=True)
    labelled = pd.concat(labelled)

    rows = []
    for method in methods:
        hits = labelled[labelled["method"] == method]
        n_pos = (hits["label"] == "pos").sum()  # TP
        n_neg = (hits["label"] == "neg").sum()  # FP
        ci_lo, ci_hi = protein_bootstrap(hits, snakemake.params.n_bootstrap)
        rows.append(dict(
            method=method,
            n_reported=(other["method"] == method).sum(),
            n_pos=n_pos,
            n_neg=n_neg,
            precision=n_pos / (n_pos + n_neg),
            ci_lo=ci_lo,
            ci_hi=ci_hi,
        ))
        print(f"{method}: {n_pos} pos, {n_neg} neg", file=log, flush=True)

    res = pd.DataFrame(rows)
    res["n_pos_set"] = set_size["pos"]  # precision by chance is n_pos_set / (n_pos_set + n_neg_set)
    res["n_neg_set"] = set_size["neg"]

    res.to_csv(snakemake.output.precision, sep="\t", index=False)
    log.close()
