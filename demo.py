# Self-contained demo: intensity-dependent (MNAR) missingness and four imputation methods.
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score

from impute import METHODS


def simulate(n_prot=3000, n_per_group=6, frac_de=0.1, seed=10):
    rng = np.random.default_rng(seed)
    groups = np.array([False] * n_per_group + [True] * n_per_group)
    mean = rng.normal(24, 2.0, n_prot)
    de = rng.random(n_prot) < frac_de
    lfc = np.where(de, rng.choice([-1.5, 1.5], n_prot), 0.0)
    true = mean[:, None] + np.outer(lfc, groups) + rng.normal(0, 0.4, (n_prot, len(groups)))
    # Detection fails more often at low intensity (MNAR) plus a little random loss (MCAR).
    p_miss = 1 / (1 + np.exp(2.0 * (true - 22.0))) + 0.02
    obs = np.where(rng.random(true.shape) < p_miss, np.nan, true)
    return true, obs, groups, de


def t_stat(x, groups):
    a, b = x[:, ~groups], x[:, groups]
    return (b.mean(1) - a.mean(1)) / np.sqrt(a.var(1, ddof=1) / a.shape[1] + b.var(1, ddof=1) / b.shape[1] + 1e-9)


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    true, obs, groups, de = simulate()
    # Like a real pipeline, keep proteins quantified in at least 3 samples.
    keep = (~np.isnan(obs)).sum(axis=1) >= 3
    true, obs, de = true[keep], obs[keep], de[keep]
    miss = np.isnan(obs)
    on_off = (miss[:, groups].all(axis=1) | miss[:, ~groups].all(axis=1)) & de
    has_missing = miss.any(axis=1) & (~miss).sum(axis=1).astype(bool)
    rows = []
    for name, fn in METHODS.items():
        imp = fn(obs)
        lfc_err = np.abs((imp[:, groups].mean(1) - imp[:, ~groups].mean(1)) - (true[:, groups].mean(1) - true[:, ~groups].mean(1)))
        rows.append({"method": name, "rmse_imputed_values": round(float(np.sqrt(np.mean((imp[miss] - true[miss]) ** 2))), 2),
                     "mean_bias_imputed": round(float(np.mean(imp[miss] - true[miss])), 2),
                     "median_abs_lfc_error": round(float(np.median(lfc_err[has_missing])), 2),
                     "de_auc_proteins_with_missing": round(roc_auc_score(de[has_missing], np.abs(t_stat(imp, groups))[has_missing]), 3),
                     "on_off_de_proteins": int(on_off.sum()),
                     "on_off_median_abs_lfc_est": round(float(np.median(np.abs(imp[on_off][:, groups].mean(1) - imp[on_off][:, ~groups].mean(1)))), 2),
                     "on_off_median_abs_lfc_true": round(float(np.median(np.abs(true[on_off][:, groups].mean(1) - true[on_off][:, ~groups].mean(1)))), 2)})
    table = pd.DataFrame(rows)
    table.to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(17, 4.8))
    bins = np.linspace(16, 32, 60)
    axes[0].hist(true[~miss], bins=bins, alpha=0.6, density=True, label="observed values")
    axes[0].hist(true[miss], bins=bins, alpha=0.6, density=True, label="true values of the missing ones")
    axes[0].set_xlabel("log2 intensity")
    axes[0].set_title(f"{100 * miss.mean():.0f}% missing, mostly at low intensity")
    axes[0].legend(fontsize=8)
    x = np.arange(len(table))
    axes[1].bar(x, table["mean_bias_imputed"], color=["#2a7f62", "#ff7f0e", "#c0504d", "#1f77b4"])
    axes[1].axhline(0, color="k", lw=1)
    axes[1].set_xticks(x, [m.replace(" (", "\n(") for m in table["method"]], fontsize=8)
    axes[1].set_ylabel("imputed minus true (log2)")
    axes[1].set_title("Bias of imputed values")
    axes[2].bar(x, table["on_off_median_abs_lfc_est"], color=["#2a7f62", "#ff7f0e", "#c0504d", "#1f77b4"])
    axes[2].axhline(table["on_off_median_abs_lfc_true"].iloc[0], color="k", ls="--", lw=1, label="true |log2 FC|")
    axes[2].set_xticks(x, [m.replace(" (", "\n(") for m in table["method"]], fontsize=8)
    axes[2].set_ylabel("median |log2 FC| estimated")
    axes[2].set_title("On/off proteins (missing in a whole group)")
    axes[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=120)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
