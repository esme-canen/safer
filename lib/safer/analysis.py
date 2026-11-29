"""Paired comparisons and global sensitivity analysis on a model Run."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from .model import Cell, Run


def p_lower(x: np.ndarray, y: np.ndarray) -> float:
    """Share of paired draws in which x is lower than y, counting exact ties as one half, so
    P(x lower) + P(y lower) = 1. Identical arrays give 0.5 (a toss-up), not 0."""
    return float(np.mean(x < y) + 0.5 * np.mean(x == y))


def tie_share(x: np.ndarray, y: np.ndarray) -> float:
    return float(np.mean(x == y))


def paired(run: Run, a: Cell, b: Cell, metric: str, partners: float, run_b: Run | None = None) -> dict:
    """Compare cell `a` with cell `b` draw by draw (both use the same parameter draws).

    `run_b` may be a different Run built with the same seed and draw count (per-row streams
    make the draws identical), e.g. a variant model. Returns the median and 90% interval of
    the ratio a/b and the difference a-b, P(a < b) with ties counted as one half, and the
    tie share."""
    x = run.metrics(a, partners)[metric]
    y = (run_b or run).metrics(b, partners)[metric]
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = x / y
    ratio = ratio[np.isfinite(ratio)]
    d = x - y
    return dict(metric=metric, partners=partners,
                ratio_median=np.median(ratio), ratio_p05=np.quantile(ratio, 0.05),
                ratio_p95=np.quantile(ratio, 0.95),
                diff_median=np.median(d), diff_p05=np.quantile(d, 0.05), diff_p95=np.quantile(d, 0.95),
                p_a_better=p_lower(x, y), tie_share=tie_share(x, y))


def p_better_matrix(run: Run, cells: dict[str, Cell], metric: str, partners: float) -> pd.DataFrame:
    """P(row strategy gives a lower `metric` than column strategy), over parameter draws.
    Exact ties count as one half, so identical strategies show 50%."""
    vals = {k: run.metrics(c, partners)[metric] for k, c in cells.items()}
    names = list(cells)
    return pd.DataFrame([[np.nan if r == c else p_lower(vals[r], vals[c]) for c in names]
                         for r in names], index=names, columns=names)


SENS_COLUMNS = ["row", "label", "input", "param_id", "pathogen", "era", "population", "host", "act", "quality", "basis", "rho"]


def sensitivity(run: Run, output: np.ndarray, top: int | None = 20, min_abs: float = 0.0) -> pd.DataFrame:
    """Spearman rank correlation between `output` (one value per draw) and every sampled
    dataset row that was used in the run. Rows with no spread (point values) are skipped,
    and a constant output gives an empty frame.

    Spearman is rank-based, so any monotone transform of the output (a log, a ratio's
    reciprocal with the sign flipped) gives the same rho. With independent inputs, rho^2
    approximates the share of the output's rank variance explained by that row alone: a
    screening measure, not a variance decomposition, because the model is multiplicative with
    interactions. Under comonotonic era coupling, rows that differ only by era share a draw
    and get identical rho; they are collapsed into one line labelled with every era.
    """
    ds = run.model.ds
    if np.ptp(output) == 0:
        return pd.DataFrame(columns=SENS_COLUMNS)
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
    df = pd.DataFrame(rows, columns=SENS_COLUMNS)
    if run.model.draws.era_coupling == "comonotonic" and len(df):
        key = ["param_id", "pathogen", "population", "host", "act"]
        grouped = []
        for _, grp in df.groupby(key, sort=False):
            if len(grp) == 1 or grp.rho.round(6).nunique() > 1:
                grouped.append(grp)
                continue
            first = grp.iloc[0].copy()
            eras = sorted(grp.era)
            first["era"] = ";".join(eras)
            first["label"] = first["label"].replace(f" | {grp.iloc[0].era}", f" | {eras[0]}-{eras[-1]}") if grp.iloc[0].era != "all" else first["label"]
            first["quality"] = "".join(sorted(set(grp.quality)))
            grouped.append(first.to_frame().T)
        df = pd.concat(grouped, ignore_index=True)
        df["rho"] = df.rho.astype(float)
    if len(df):
        df["input"] = [ds.describe(r) for r in df.to_dict("records")]
    df = df[df.rho.abs() >= min_abs].assign(abs_rho=lambda d: d.rho.abs())
    df = df.sort_values("abs_rho", ascending=False).drop(columns="abs_rho").reset_index(drop=True)
    return df.head(top) if top else df


def decompose(run: Run, profile: str, pool: str, start: tuple[str, str], end: tuple[str, str], metric: str,
              partners: float) -> pd.DataFrame:
    """Split the change in `metric` from (strategy, era) `start` to `end` into three factors:
    the partner pool's era, the era-keyed harm rows (QALYs per infection, test sensitivity),
    and the strategy. Each factor's contribution is the average over the 3! orderings of the
    paired log-ratio when that factor is switched (a Shapley decomposition; it is exact for a
    multiplicative chain). Returns one row per factor plus the total, with the median and 90%
    interval of the multiplicative effect and the share of the total log-change."""
    import itertools
    s0, e0 = start
    s1, e1 = end

    def value(strategy, pool_era, harm_era):
        return run.metrics(run.cell(profile, pool_era, strategy, pool), partners, qaly_era=harm_era)[metric]

    factors = ["partner pool era", "harm rows era", "strategy"]
    contrib = {f: np.zeros(run.model.opt.n_draws) for f in factors}
    base = dict(zip(factors, [e0, e0, s0]))
    final = dict(zip(factors, [e1, e1, s1]))
    with np.errstate(divide="ignore", invalid="ignore"):
        for order in itertools.permutations(factors):
            state = dict(base)
            prev = np.log(value(state["strategy"], state["partner pool era"], state["harm rows era"]))
            for f in order:
                state[f] = final[f]
                cur = np.log(value(state["strategy"], state["partner pool era"], state["harm rows era"]))
                contrib[f] += (cur - prev) / 6
                prev = cur
        total = np.log(value(s1, e1, e1)) - np.log(value(s0, e0, e0))
    rows = []
    for f in factors + ["total"]:
        x = total if f == "total" else contrib[f]
        ok = np.isfinite(x)
        rows.append(dict(factor=f, effect_median=float(np.exp(np.median(x[ok]))),
                         effect_p05=float(np.exp(np.quantile(x[ok], 0.05))), effect_p95=float(np.exp(np.quantile(x[ok], 0.95))),
                         share_of_log_change=float(np.median((x / total)[ok & np.isfinite(total) & (total != 0)])) if f != "total" else 1.0))
    return pd.DataFrame(rows)


def mc_error(x: np.ndarray, q: float = 0.5, n_boot: int = 400, seed: int = 0) -> float:
    """Bootstrap standard error of a quantile of `x` (Monte Carlo error of the estimate)."""
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), (n_boot, len(x)))
    return float(np.quantile(x[idx], q, axis=1).std())
