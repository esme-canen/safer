"""Paired comparisons and global sensitivity analysis on a model Run."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from .model import Cell, Run


def paired(run: Run, a: Cell, b: Cell, metric: str, partners: float) -> dict:
    """Compare cell `a` with cell `b` draw by draw (both use the same parameter draws).

    Returns the median and 90% interval of the ratio a/b and the difference a-b, and
    P(a < b): the share of parameter draws in which `a` gives the lower (better) value."""
    x = run.metrics(a, partners)[metric]
    y = run.metrics(b, partners)[metric]
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = x / y
    ratio = ratio[np.isfinite(ratio)]
    d = x - y
    return dict(metric=metric, partners=partners,
                ratio_median=np.median(ratio), ratio_p05=np.quantile(ratio, 0.05),
                ratio_p95=np.quantile(ratio, 0.95),
                diff_median=np.median(d), diff_p05=np.quantile(d, 0.05), diff_p95=np.quantile(d, 0.95),
                p_a_better=float(np.mean(x < y)))


def p_better_matrix(run: Run, cells: dict[str, Cell], metric: str, partners: float) -> pd.DataFrame:
    """P(row strategy gives a lower `metric` than column strategy), over parameter draws."""
    vals = {k: run.metrics(c, partners)[metric] for k, c in cells.items()}
    names = list(cells)
    return pd.DataFrame([[np.nan if r == c else float(np.mean(vals[r] < vals[c])) for c in names]
                         for r in names], index=names, columns=names)


def sensitivity(run: Run, output: np.ndarray, top: int | None = 20, min_abs: float = 0.0) -> pd.DataFrame:
    """Spearman rank correlation between `output` (one value per draw) and every sampled
    dataset row that was used in the run. Rows with no spread (point values) are skipped.

    With independent inputs, rho^2 approximates the share of the output's rank variance
    explained by that row alone -- a screening measure for which uncertain inputs matter.
    """
    ds = run.model.ds
    out_rank = stats.rankdata(output)
    out_rank = (out_rank - out_rank.mean()) / out_rank.std()
    rows = []
    for i, x in run.model.draws.used.items():
        if np.ptp(x) == 0:
            continue
        xr = stats.rankdata(x)
        xr = (xr - xr.mean()) / xr.std()
        rho = float(np.mean(xr * out_rank))
        r = ds.rows[i]
        rows.append(dict(row=i, label=ds.row_label(i), param_id=r["param_id"], pathogen=r["pathogen"],
                         era=r["era"], population=r["population"], host=r["host"], act=r["act"],
                         quality=r["quality"], basis=r["basis"], rho=rho))
    df = pd.DataFrame(rows)
    df = df[df.rho.abs() >= min_abs].assign(abs_rho=lambda d: d.rho.abs())
    df = df.sort_values("abs_rho", ascending=False).drop(columns="abs_rho").reset_index(drop=True)
    return df.head(top) if top else df


def mc_error(x: np.ndarray, q: float = 0.5, n_boot: int = 400, seed: int = 0) -> float:
    """Bootstrap standard error of a quantile of `x` (Monte Carlo error of the estimate)."""
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), (n_boot, len(x)))
    return float(np.quantile(x[idx], q, axis=1).std())
