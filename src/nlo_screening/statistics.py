# SPDX-License-Identifier: GPL-3.0-only
"""Non-parametric statistics, PCA and ridge diagnostics for the descriptor set."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu, pearsonr, rankdata, spearmanr, t as student_t
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error
from sklearn.model_selection import LeaveOneOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

FAMILY_ORDER = ["Ar-substituted", "R-substituted", "π-bridge"]


def spearman_matrix(df: pd.DataFrame, columns: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    rho = pd.DataFrame(index=columns, columns=columns, dtype=float)
    pval = rho.copy()
    for a in columns:
        for b in columns:
            r, p = spearmanr(df[a], df[b])
            rho.loc[a, b] = r
            pval.loc[a, b] = p
    return rho, pval


def holm_adjust(pvalues: list[float]) -> list[float]:
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    running = 0.0
    m = len(p)
    for rank, idx in enumerate(order):
        value = min(1.0, (m - rank) * p[idx])
        running = max(running, value)
        adjusted[idx] = running
    return adjusted.tolist()


def family_tests(df: pd.DataFrame, response: str = "log10_beta_static") -> tuple[dict, pd.DataFrame]:
    groups = [df.loc[df["Family"] == fam, response].to_numpy() for fam in FAMILY_ORDER]
    H, p = kruskal(*groups)
    rows = []
    raw = []
    pairs = list(combinations(FAMILY_ORDER, 2))
    for a, b in pairs:
        stat, pv = mannwhitneyu(
            df.loc[df["Family"] == a, response],
            df.loc[df["Family"] == b, response],
            alternative="two-sided",
        )
        raw.append(float(pv))
        rows.append({"family_1": a, "family_2": b, "U": float(stat), "p_raw": float(pv)})
    adj = holm_adjust(raw)
    for row, pv in zip(rows, adj):
        row["p_holm"] = pv
    return {"H": float(H), "p": float(p)}, pd.DataFrame(rows)


def partial_spearman(
    x: pd.Series,
    y: pd.Series,
    covariates: pd.DataFrame,
) -> tuple[float, float]:
    """Partial rank correlation from rank residuals, with an asymptotic p value.

    Numeric covariates are ranked; categorical ones are expanded to dummy columns.
    Tied-rank handling can move the third decimal place.
    """
    xr = rankdata(np.asarray(x, dtype=float))
    yr = rankdata(np.asarray(y, dtype=float))
    Zparts = []
    for col in covariates.columns:
        vals = covariates[col]
        if pd.api.types.is_numeric_dtype(vals):
            Zparts.append(rankdata(vals.to_numpy(dtype=float)))
        else:
            Zparts.extend(pd.get_dummies(vals, drop_first=True, dtype=float).to_numpy().T)
    Z = np.column_stack([np.ones(len(xr)), *Zparts])
    rx = xr - Z @ np.linalg.lstsq(Z, xr, rcond=None)[0]
    ry = yr - Z @ np.linalg.lstsq(Z, yr, rcond=None)[0]
    r = float(pearsonr(rx, ry).statistic)
    # Asymptotic t approximation on the residual correlation.
    dof = len(xr) - 2
    tval = r * np.sqrt(dof / max(1e-15, 1 - r * r))
    p = float(2 * student_t.sf(abs(tval), dof))
    return r, p


@dataclass
class PCAResult:
    scores: pd.DataFrame
    loadings: pd.DataFrame
    explained_variance_percent: list[float]


def pca_analysis(df: pd.DataFrame, columns: list[str]) -> PCAResult:
    X = StandardScaler().fit_transform(df[columns])
    model = PCA(n_components=2)
    scores = model.fit_transform(X)
    score_df = pd.DataFrame(scores, columns=["PC1", "PC2"], index=df.index)
    load_df = pd.DataFrame(model.components_.T, index=columns, columns=["PC1", "PC2"])
    return PCAResult(score_df, load_df, (100 * model.explained_variance_ratio_).tolist())


def ridge_loocv(
    df: pd.DataFrame,
    features: list[str],
    target: str = "log10_beta_static",
    alpha: float = 10.0,
) -> dict:
    """Standardized ridge regression scored by leave-one-out prediction.

    Scaling is fitted inside each fold. The penalty is recorded in the output dict.
    """
    X = df[features].to_numpy(dtype=float)
    y = df[target].to_numpy(dtype=float)
    loo = LeaveOneOut()
    pred = np.empty_like(y)
    for train, test in loo.split(X):
        model = make_pipeline(StandardScaler(), Ridge(alpha=alpha))
        model.fit(X[train], y[train])
        pred[test] = model.predict(X[test])
    mae = float(mean_absolute_error(y, pred))
    q2 = float(1 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2))
    r2_pred = float(pearsonr(y, pred).statistic ** 2)
    return {"features": features, "alpha": alpha, "MAE_log10": mae, "Q2": q2, "predicted_R2": r2_pred, "predictions": pred}


def complete_statistics(df: pd.DataFrame) -> dict:
    descriptors = ["Eg_eV", "mu_D", "alpha_iso_au", "delta_alpha_au", "lambda_max_nm", "fmax", "log10_beta_static"]
    rho, pvals = spearman_matrix(df, descriptors)
    kw, pairwise = family_tests(df)
    without_top = df.loc[~df["Molecule"].isin(["M24", "M25", "M26"])]
    mu_all = spearmanr(df["mu_D"], df["log10_beta_static"])
    mu_trim = spearmanr(without_top["mu_D"], without_top["log10_beta_static"])
    plane = spearmanr(df["plane_RMSD_A"], df["log10_beta_static"])
    partial = partial_spearman(
        df["plane_RMSD_A"],
        df["log10_beta_static"],
        pd.DataFrame({"mu_D": df["mu_D"], "Family": df["Family"]}),
    )
    pca = pca_analysis(df, ["Eg_eV", "mu_D", "lambda_max_nm", "fmax"])
    static_dynamic = spearmanr(df["beta_static_au"], df["beta_SHG_1064_au"])
    medians = df.groupby("Family", observed=True)["beta_SHG_1064_au"].median().reindex(FAMILY_ORDER)
    ridge = ridge_loocv(df, ["Eg_eV", "mu_D", "alpha_iso_au", "lambda_max_nm", "fmax", "plane_RMSD_A"])
    return {
        "spearman_rho": rho,
        "spearman_p": pvals,
        "kruskal": kw,
        "pairwise": pairwise,
        "mu_all": {"rho": float(mu_all.statistic), "p": float(mu_all.pvalue)},
        "mu_without_M24_M26": {"rho": float(mu_trim.statistic), "p": float(mu_trim.pvalue)},
        "plane_bivariate": {"rho": float(plane.statistic), "p": float(plane.pvalue)},
        "plane_partial": {"rho": partial[0], "p": partial[1]},
        "pca": pca,
        "static_dynamic": {"rho": float(static_dynamic.statistic), "p": float(static_dynamic.pvalue)},
        "dynamic_family_medians": medians,
        "ridge": ridge,
    }
