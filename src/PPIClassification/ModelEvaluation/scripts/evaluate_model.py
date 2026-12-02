import pandas as pd
import numpy as np
import sys
import joblib
from sklearn.metrics import roc_curve, roc_auc_score
from sklearn.linear_model import LinearRegression
from sklearn.preprocessing import SplineTransformer
import matplotlib.pyplot as plt
from sklearn.linear_model import LogisticRegression

def generate_and_plot_performance(model, X_test, y_test, pairs, unit_emb, roc_png):
    y_pred = model.predict_proba(X_test)[:, 1]

    fpr, tpr, _ = roc_curve(y_test, y_pred)
    roc_auc = roc_auc_score(y_test, y_pred)
    fpr_adj, tpr_adj, roc_auc_adj = adjusted_roc(y_test, y_pred, pairs, unit_emb)
    print("plotting ROC curve", flush=True)
    get_roc_plot((fpr, tpr), roc_auc, (fpr_adj, tpr_adj), roc_auc_adj, roc_png)

    y_pred_label = (y_pred >= 0.5).astype(np.int8)
    pos_mask = y_test == 1
    neg_mask = y_test == 0
    pos_accuracy = (y_pred_label[pos_mask] == y_test[pos_mask]).mean()
    neg_accuracy = (y_pred_label[neg_mask] == y_test[neg_mask]).mean()

    return roc_auc, roc_auc_adj, pos_accuracy, neg_accuracy, y_pred


def get_roc_plot(obs_performance, obs_auc, adj_performance, adj_auc, output_png):
    fpr, tpr = obs_performance
    fpr_adj, tpr_adj = adj_performance

    fig, ax = plt.subplots(1, 1, figsize=(8, 6))
    ax.plot(fpr, tpr, color="blue", label=f"Observed ROC (AUC={obs_auc:.4f})")
    ax.plot(fpr_adj, tpr_adj, color="red", label=f"Adjusted ROC (AUC={adj_auc:.4f})")
    ax.plot([0, 1], [0, 1], linestyle="--", color="grey", label="Random chance")
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.set_title("ROC Curve")
    ax.legend()
    plt.tight_layout()
    plt.savefig(output_png)
    plt.close()


def get_dataset(
    pos_data_file, neg_data_file, embedding_dict, embed_length, flip_and_double
):
    df_pos = pd.read_csv(pos_data_file, sep="\t")[["bait", "prey"]]
    df_negative = pd.read_csv(neg_data_file, sep="\t")[["bait", "prey"]]
    df_samples = pd.concat([df_pos, df_negative], ignore_index=True)

    if not flip_and_double:
        baits = df_samples.iloc[:, 0].to_numpy()
        prey = df_samples.iloc[:, 1].to_numpy()
        n_samples = df_samples.shape[0]
        pairs = df_samples
        X = np.zeros((n_samples, embed_length * 2), dtype=np.float32)
        X[:, :embed_length] = [embedding_dict[b] for b in baits]
        X[:, embed_length:] = [embedding_dict[p] for p in prey]
        y = np.zeros(n_samples, dtype=np.int8)
        y[: df_pos.shape[0]] = 1

    else:
        protein_a = df_samples.iloc[:, 0].to_numpy()
        protein_b = df_samples.iloc[:, 1].to_numpy()
        n_samples = df_samples.shape[0] * 2
        flipped = df_samples.rename(columns={"bait": "prey", "prey": "bait"})
        pairs = pd.concat([df_samples, flipped], ignore_index=True)
        X = np.zeros((n_samples, embed_length * 2), dtype=np.float32)
        X[:, :embed_length] = [
            embedding_dict[b] for b in np.concatenate([protein_a, protein_b])
        ]
        X[:, embed_length:] = [
            embedding_dict[p] for p in np.concatenate([protein_b, protein_a])
        ]
        y = np.zeros(n_samples, dtype=np.int8)
        y[: df_pos.shape[0]] = 1
        start_flipped = df_pos.shape[0] + df_negative.shape[0]
        y[start_flipped : start_flipped + df_pos.shape[0]] = 1

    return X, y, pairs


def get_embedding_dict(protein_embeddings_file):
    df_embed = pd.read_csv(protein_embeddings_file, sep="\t")
    embed_length = df_embed.shape[1] - 1
    embedding_dict = {
        row.iloc[-1]: row.iloc[:-1].values for i, row in df_embed.iterrows()
    }
    return embedding_dict, embed_length


def centred_unit_embeddings(embedding_dict):
    ids = list(embedding_dict)
    E = np.vstack([embedding_dict[i] for i in ids]).astype(np.float64)
    E -= E.mean(axis=0)
    E /= np.linalg.norm(E, axis=1, keepdims=True)
    return dict(zip(ids, E))

def model_cosine_similarity(pairs, y_train, unit_emb):
    cos = np.array([
        np.dot(unit_emb[b], unit_emb[p]) for b, p in zip(pairs["bait"], pairs["prey"])
        ]).reshape(-1, 1)
    model = LogisticRegression(max_iter=1000)
    model.fit(cos, y_train)
    return model

def adjusted_roc(y_test, y_pred, test_pairs, y_train, train_pairs, unit_emb):
    model = model_cosine_similarity(train_pairs, y_train, unit_emb)
    cos_test = np.array([
        np.dot(unit_emb[b], unit_emb[p])
        for b, p in zip(test_pairs["bait"], test_pairs["prey"])
    ]).reshape(-1, 1)
    emb_pred_y = model.predict_proba(cos_test)[:, 1]
    emb_only_roc = roc_auc_score(y_test, emb_pred_y)
    adjusted_pred = y_pred - emb_pred_y
    adjusted_roc = roc_auc_score(y_test, adjusted_pred)

    return emb_pred_y, emb_only_roc, adjusted_roc
