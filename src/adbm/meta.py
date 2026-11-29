"""Cross-cohort concordance and fixed/random-effect meta-analysis."""

from __future__ import annotations

from typing import Mapping

import numpy as np
import pandas as pd
from scipy.stats import binomtest, chi2, spearmanr
from statsmodels.stats.multitest import multipletests


def _align_effects(
    tables: Mapping[str, pd.DataFrame],
    effect_col: str,
    se_col: str,
    how: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    effects = {}
    ses = {}
    for cohort, table in tables.items():
        if effect_col not in table.columns or se_col not in table.columns:
            raise ValueError(f"{cohort} is missing {effect_col} or {se_col}")
        effects[cohort] = table[effect_col]
        ses[cohort] = table[se_col]
    effect_frame = pd.DataFrame(effects)
    se_frame = pd.DataFrame(ses)
    index = effect_frame.index
    if how == "inner":
        mask = effect_frame.notna().all(axis=1) & se_frame.notna().all(axis=1)
        effect_frame = effect_frame.loc[mask]
        se_frame = se_frame.loc[mask]
    elif how == "outer":
        pass
    else:
        raise ValueError("how must be 'inner' or 'outer'")
    return effect_frame, se_frame


def fixed_effect_meta(
    tables: Mapping[str, pd.DataFrame],
    *,
    effect_col: str = "log_fc",
    se_col: str = "se_raw",
    how: str = "inner",
) -> pd.DataFrame:
    """Inverse-variance fixed-effect meta-analysis plus DL random effects.

    tables: cohort -> DEA table indexed by gene symbol.
    """
    effects, ses = _align_effects(tables, effect_col, se_col, how)
    weights = 1.0 / ses.pow(2)
    weight_sum = weights.sum(axis=1, min_count=1)
    beta_fe = (weights * effects).sum(axis=1, min_count=1) / weight_sum
    se_fe = np.sqrt(1.0 / weight_sum)
    z_fe = beta_fe / se_fe
    # chi2.sf(z^2, df=1) is already the two-sided normal p-value.
    p_fe = np.clip(chi2.sf(z_fe.abs() ** 2, df=1), 0.0, 1.0)

    k = effects.notna().sum(axis=1)
    q = (weights * (effects.sub(beta_fe, axis=0)) ** 2).sum(axis=1, min_count=1)
    df_q = (k - 1).clip(lower=1)
    p_q = chi2.sf(q, df=df_q)
    i2 = pd.Series(np.where(q > df_q, (q - df_q) / q, 0.0) * 100.0, index=effects.index)
    denominator = weight_sum - (weights.pow(2).sum(axis=1, min_count=1) / weight_sum)
    tau2 = pd.Series(
        np.where(denominator > 0, (q - df_q).clip(lower=0) / denominator, 0.0),
        index=effects.index,
    )

    weights_re = 1.0 / (ses.pow(2) + tau2.to_numpy()[:, None])
    beta_re = (weights_re * effects).sum(axis=1, min_count=1) / weights_re.sum(
        axis=1, min_count=1
    )
    se_re = np.sqrt(1.0 / weights_re.sum(axis=1, min_count=1))
    z_re = beta_re / se_re
    p_re = np.clip(chi2.sf(z_re.abs() ** 2, df=1), 0.0, 1.0)

    out = pd.DataFrame(
        {
            "meta_beta_fe": beta_fe,
            "meta_se_fe": se_fe,
            "meta_z_fe": z_fe,
            "meta_p_fe": p_fe,
            "meta_beta_re": beta_re,
            "meta_se_re": se_re,
            "meta_p_re": p_re,
            "n_studies": k,
            "Q": q,
            "Q_p": p_q,
            "I2_percent": i2,
            "tau2": tau2,
        }
    )
    for cohort in effects.columns:
        out[f"{cohort}_logfc"] = effects[cohort]
        out[f"{cohort}_se"] = ses[cohort]
    ok = out["meta_p_fe"].notna()
    out.loc[ok, "meta_fdr_fe"] = multipletests(
        out.loc[ok, "meta_p_fe"], method="fdr_bh"
    )[1]
    ok_re = out["meta_p_re"].notna()
    out.loc[ok_re, "meta_fdr_re"] = multipletests(
        out.loc[ok_re, "meta_p_re"], method="fdr_bh"
    )[1]
    out.index.name = "gene_symbol"
    return out


def concordance_stats(
    discovery: pd.DataFrame,
    replication: pd.DataFrame,
    *,
    effect_col: str = "log_fc",
    p_col: str = "adj_p_value",
    fdr_threshold: float = 0.05,
) -> dict[str, float | int]:
    """Direction/effect-size concordance among discovery DEGs."""
    merged = pd.concat(
        [
            discovery[[effect_col, p_col]].add_prefix("discovery_"),
            replication[[effect_col, p_col]].add_prefix("replication_"),
        ],
        axis=1,
        join="inner",
    ).dropna()
    if merged.empty:
        return {"n": 0}
    deg = merged["discovery_" + p_col] < fdr_threshold
    subset = merged.loc[deg]
    same_direction = (
        np.sign(subset["discovery_" + effect_col])
        == np.sign(subset["replication_" + effect_col])
    )
    n = int(same_direction.shape[0])
    n_same = int(same_direction.sum())
    rho_all = spearmanr(
        merged["discovery_" + effect_col], merged["replication_" + effect_col]
    ).statistic
    rho_deg = (
        spearmanr(subset["discovery_" + effect_col], subset["replication_" + effect_col]).statistic
        if n >= 3
        else float("nan")
    )
    binom_p = binomtest(n_same, n, 0.5, alternative="greater").pvalue if n else float("nan")
    return {
        "n_genes": int(merged.shape[0]),
        "n_discovery_deg": n,
        "n_same_direction": n_same,
        "fraction_same_direction": n_same / n if n else float("nan"),
        "binomial_p": binom_p,
        "spearman_all": float(rho_all),
        "spearman_deg": float(rho_deg),
    }
