import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from scipy.stats import norm

from adbm.dea import run_limma
from adbm.meta import fixed_effect_meta


def test_meta_p_value_is_two_sided_normal_not_doubled():
    table = pd.DataFrame({"log_fc": [0.5], "se_raw": [0.2]}, index=["G"])
    meta = fixed_effect_meta({"A": table, "B": table})
    z = 0.5 / np.sqrt(1.0 / (1.0 / 0.2**2 + 1.0 / 0.2**2))
    expected = 2.0 * norm.sf(abs(z))
    assert meta.loc["G", "meta_p_fe"] == pytest.approx(expected, rel=1e-6)
    assert meta.loc["G", "meta_p_fe"] != pytest.approx(2.0 * expected, rel=1e-6)


def test_run_limma_uses_contrast_specific_standard_errors():
    rng = np.random.default_rng(11)
    n, p = 60, 30
    samples = [f"S{i:03d}" for i in range(n)]
    expression = pd.DataFrame(
        rng.normal(10, 1, (p, n)), index=[f"G{i:02d}" for i in range(p)], columns=samples
    )
    metadata = pd.DataFrame(
        {
            "status": ["CTL"] * 20 + ["MCI"] * 20 + ["AD"] * 20,
            "age": rng.normal(72, 5, n),
            "gender": ["Female", "Male"] * (n // 2),
        },
        index=samples,
    )
    results, prepared, _ = run_limma(
        expression,
        metadata,
        diagnosis_col="status",
        contrasts={"AD_vs_CTL": "AD", "MCI_vs_CTL": "MCI"},
    )
    design = prepared.design
    ols = sm.OLS(expression.loc["G00"].to_numpy(), design.to_numpy()).fit()
    ad_se = ols.bse[design.columns.get_loc("AD")]
    mci_se = ols.bse[design.columns.get_loc("MCI")]
    assert results["AD_vs_CTL"].loc["G00", "se_raw"] == pytest.approx(ad_se, rel=1e-6)
    assert results["MCI_vs_CTL"].loc["G00", "se_raw"] == pytest.approx(mci_se, rel=1e-6)
