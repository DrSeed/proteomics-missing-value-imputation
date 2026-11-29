# Missing-value imputation for log2 protein intensities (proteins x samples, NaN = missing).
import numpy as np
from sklearn.impute import KNNImputer


def impute_min_prob(x, shift=1.8, width=0.3, seed=0):
    # Perseus-style: draw from a narrow Gaussian shifted below each sample's observed distribution.
    rng = np.random.default_rng(seed)
    out = x.copy()
    for j in range(x.shape[1]):
        obs = x[~np.isnan(x[:, j]), j]
        miss = np.isnan(x[:, j])
        out[miss, j] = rng.normal(obs.mean() - shift * obs.std(), width * obs.std(), miss.sum())
    return out


def impute_half_min(x):
    out = x.copy()
    for j in range(x.shape[1]):
        out[np.isnan(out[:, j]), j] = np.nanmin(x[:, j]) - 1.0  # half the minimum, on a log2 scale
    return out


def impute_row_mean(x):
    means = np.nanmean(x, axis=1, keepdims=True)
    return np.where(np.isnan(x), np.broadcast_to(means, x.shape), x)


def impute_knn(x, k=10):
    return KNNImputer(n_neighbors=k).fit_transform(x)


METHODS = {"MinProb (left-shifted)": impute_min_prob, "half-minimum": impute_half_min,
           "protein mean": impute_row_mean, "kNN": impute_knn}
