"""Matplotlib helpers for the notebook. Static, light-mode charts.

Colour follows the entity, never its rank: each strategy and pathogen has a fixed
colour (reference categorical palette, fixed slot order). The no-prevention
baseline is muted grey so the decade ideals carry the colour.
"""

from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"

SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
BLUE_RAMP = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
DIVERGING = LinearSegmentedColormap.from_list("blue_gray_red", ["#d03b3b", "#f0efec", "#256abf"])

STRATEGY_COLORS = {
    "none": MUTED,
    "ideal_1996": SLOTS[0],
    "ideal_2006": SLOTS[1],
    "ideal_2016": SLOTS[2],
    "ideal_2026_biomedical": SLOTS[3],
    "ideal_2026_biomedical_condoms": SLOTS[4],
    # MSM decade ideals share their decade's colour: they play the same role for that pool
    "ideal_msm_1996": SLOTS[0],
    "ideal_msm_2006": SLOTS[1],
    "ideal_msm_2016": SLOTS[2],
    # likewise the WSW decade ideals
    "ideal_wsw_1996": SLOTS[0],
    "ideal_wsw_2006": SLOTS[1],
    "ideal_wsw_2016": SLOTS[2],
}
STRATEGY_LABELS = {
    "none": "No prevention",
    "ideal_1996": "1996 ideal: condoms",
    "ideal_2006": "2006 ideal: + HBV vaccine, yearly testing",
    "ideal_2016": "2016 ideal: + HBV/HPV vaccines",
    "ideal_2026_biomedical": "2026 biomedical (no condoms)",
    "ideal_2026_biomedical_condoms": "2026 biomedical + condoms",
    "ideal_msm_1996": "1996 MSM ideal: condoms + HBV vaccine",
    "ideal_msm_2006": "2006 MSM ideal: + 6-monthly testing",
    "ideal_msm_2016": "2016 MSM ideal: + HPV vaccine, PrEP, quarterly testing",
    "ideal_wsw_1996": "1996 WSW ideal: a sexual-health conversation",
    "ideal_wsw_2006": "2006 WSW ideal: + HBV vaccine, yearly testing",
    "ideal_wsw_2016": "2016 WSW ideal: + HPV vaccine",
}
PATHOGEN_LABELS = {
    "hiv": "HIV", "chlamydia": "Chlamydia", "gonorrhea": "Gonorrhea", "trichomoniasis": "Trichomoniasis",
    "syphilis": "Syphilis", "hsv2": "HSV-2", "hpv9v": "HPV (9v types)", "hbv": "Hepatitis B",
    "hpv_other": "HPV (other high-risk types)",
}
# Eight fixed slots; the non-vaccine HPV types share the HPV hue as a lighter tint rather than taking a 9th hue.
PATHOGEN_COLORS = {k: SLOTS[i] for i, k in enumerate(list(PATHOGEN_LABELS)[:8])}
PATHOGEN_COLORS["hpv_other"] = "#f3b4cd"
PROFILE_LABELS = {
    "receptive_vaginal": "Receptive vaginal (partners from the MSW pool)",
    "insertive_vaginal": "Insertive vaginal (partners from the WSM pool)",
    "receptive_anal": "Receptive anal (partners from the MSM pool)",
    "insertive_anal": "Insertive anal (partners from the MSM pool)",
    "versatile_anal": "Versatile anal (partners from the MSM pool)",
    "wsw": "Sex between women (partners from the WSW pool)",
}
PROFILE_SHORT = {
    "receptive_vaginal": "Receptive vaginal (MSW pool)",
    "insertive_vaginal": "Insertive vaginal (WSM pool)",
    "receptive_anal": "Receptive anal (MSM pool)",
    "insertive_anal": "Insertive anal (MSM pool)",
    "versatile_anal": "Versatile anal (MSM pool)",
    "wsw": "Sex between women (WSW pool)",
}


ADHERENCE_SUFFIXES = ("_perfect", "_realistic")


def strategy_base(s):
    for suf in ADHERENCE_SUFFIXES:
        if s.endswith(suf):
            return s[: -len(suf)]
    return s


def strategy_adherence(s):
    for suf in ADHERENCE_SUFFIXES:
        if s.endswith(suf):
            return suf[1:]
    return None


def strategy_color(s):
    return STRATEGY_COLORS.get(strategy_base(s), INK_2)


def strategy_label(s, adherence=True):
    base = STRATEGY_LABELS.get(strategy_base(s), strategy_base(s))
    adh = strategy_adherence(s)
    return f"{base} · {adh}" if adh and adherence else base


def is_realistic(s):
    return strategy_adherence(s) == "realistic"


def style():
    mpl.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "figure.dpi": 110, "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 10, "text.color": INK, "axes.labelcolor": INK_2, "axes.titlecolor": INK,
        "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
        "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK_2, "ytick.labelcolor": INK_2,
        "legend.frameon": False, "lines.linewidth": 2, "lines.solid_capstyle": "round",
    })


def forest(ax, df: pd.DataFrame, metric: str, label_col: str = "label", color_col: str = "strategy",
           log: bool = False, percent: bool = False, title: str | None = None):
    """Median with 90% uncertainty interval, one row per entry of `df` (top to bottom)."""
    y = np.arange(len(df))[::-1]
    floor = None
    if log:
        pos = pd.concat([df[f"{metric}_p05"], df[f"{metric}_median"]])
        pos = pos[pos > 0]
        floor = float(pos.min()) / 3 if len(pos) else 1e-9
    for yi, (_, r) in zip(y, df.iterrows()):
        c = strategy_color(r[color_col])
        hollow = is_realistic(r[color_col])
        lo, med, hi = r[f"{metric}_p05"], r[f"{metric}_median"], r[f"{metric}_p95"]
        if log and lo <= 0:      # a zero lower bound cannot be drawn on a log axis: open-ended whisker
            ax.plot(floor, yi, "<", ms=5, color=c, alpha=0.7, clip_on=False)
            lo = floor
        ax.plot([lo, max(hi, floor or 0)], [yi, yi], color=c, lw=2, alpha=0.55)
        if log and med <= 0:
            ax.plot(floor, yi, "<", ms=7, color=c, mec=SURFACE, mew=1.2)
        else:
            ax.plot(med, yi, "o", ms=7, color=SURFACE if hollow else c, mec=c if hollow else SURFACE, mew=1.8)
    ax.set_yticks(y, df[label_col])
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)
    if log:
        log_axis(ax, df[[f"{metric}_p05", f"{metric}_median", f"{metric}_p95"]].to_numpy(), pct=percent)
    elif percent:
        ax.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0, decimals=None))
    if title:
        ax.set_title(title)


def stacked_by_pathogen(ax, table: pd.DataFrame, title: str | None = None, xlabel: str | None = None):
    """Horizontal stacked bars. `table`: index = row labels (top to bottom), columns = pathogens."""
    y = np.arange(len(table))[::-1]
    left = np.zeros(len(table))
    for k in table.columns:
        v = table[k].to_numpy()
        ax.barh(y, v, left=left, height=0.62, color=PATHOGEN_COLORS.get(k, MUTED),
                edgecolor=SURFACE, linewidth=1.5, label=PATHOGEN_LABELS.get(k, k))
        left += v
    ax.set_yticks(y, table.index)
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)
    if title:
        ax.set_title(title)
    if xlabel:
        ax.set_xlabel(xlabel)


def pct(v: float) -> str:
    """Probability as a percentage with two significant figures (0.00034 -> '0.034%')."""
    if v == 0:
        return "0"
    x = float(f"{v * 100:.2g}")
    decimals = max(0, 1 - int(np.floor(np.log10(abs(x)))))
    text = f"{x:.{decimals}f}"
    if decimals:
        text = text.rstrip("0").rstrip(".")
    return text + "%"


def pathogen_risk_ratio(ax, df: pd.DataFrame, strategies: list[str], pathogens: list[str], title: str | None = None,
                        xmax: float | None = None):
    """Grouped dot plot on a linear axis: each strategy's risk as a share of no prevention in the same era
    (paired risk ratio), one group per pathogen, so higher is worse as in the other charts. 0% = eliminated,
    100% = no effect, above 100% = more risk than the baseline. Same styling as `pathogen_risk` (open circles
    for realistic adherence). `df` has columns pathogen, strategy, label, median, p05, p95 of the ratio;
    a group with no rows is marked as not transmitted. Values above `xmax` are clipped and marked. By default
    the axis ends just above the largest upper bound (at least 110%, at most 200%)."""
    if xmax is None:
        hi = float(df.p95.max()) if len(df) else 1.0
        xmax = min(2.0, max(1.1, np.ceil(hi * 4) / 4))
    n = len(strategies)
    gap = 1.0
    centers, seen = [], set()
    for g, k in enumerate(pathogens):
        top = -g * (n + gap)
        centers.append(top - (n - 1) / 2)
        sub = df[df.pathogen == k].set_index("strategy")
        if g:
            ax.axhline(top + (gap + 1) / 2, color=GRID, lw=0.8)
        if sub.empty:
            ax.text(0.03, centers[-1], "not transmitted by these acts in the model", va="center",
                    fontsize=8.5, color=MUTED, style="italic")
            continue
        for i, s in enumerate(strategies):
            if s not in sub.index:
                continue
            r = sub.loc[s]
            yi = top - i
            c = strategy_color(s)
            hollow = is_realistic(s)
            key = strategy_base(s)
            label = None if (key in seen or hollow) else r.label
            lo, hi, med = min(r.p05, xmax), min(r.p95, xmax), min(r["median"], xmax)
            ax.plot([lo, hi], [yi, yi], color=c, lw=2, alpha=0.55, solid_capstyle="round")
            if r.p95 > xmax:
                ax.plot(xmax, yi, ">", ms=4, color=c, alpha=0.7, clip_on=False)
            ax.plot(med, yi, "o", ms=6.5, color=SURFACE if hollow else c, mec=c if hollow else SURFACE,
                    mew=1.6 if hollow else 1.2, label=label)
            if not hollow:
                seen.add(key)
    if any(is_realistic(s) for s in strategies):
        ax.plot([], [], "o", ms=6.5, color=INK_2, mec=SURFACE, mew=1.2, label="perfect adherence (filled)")
        ax.plot([], [], "o", ms=6.5, color=SURFACE, mec=INK_2, mew=1.6, label="realistic adherence (open)")
    ax.axvline(1, color=AXIS, lw=1)
    ax.set_yticks(centers, [PATHOGEN_LABELS.get(k, k) for k in pathogens])
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    ax.set_xlim(0, xmax)
    ax.xaxis.set_major_locator(mpl.ticker.MultipleLocator(0.25))
    ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:.0%}"))
    if title:
        ax.set_title(title)


def pathogen_risk(ax, df: pd.DataFrame, strategies: list[str], pathogens: list[str], floor: float | None = None,
                  title: str | None = None):
    """Grouped dot plot on a log axis: one group per pathogen (top to bottom), one row per strategy
    within each group, median dot and 90% interval line in the strategy's colour. Realistic-adherence
    strategies get an open circle and share their base strategy's colour and legend entry; when any
    are present, two legend entries explain filled (perfect) and open (realistic).

    `df` has columns pathogen, strategy, label, median, p05, p95. Values below `floor` are clipped
    to it (default: the decade below the smallest positive p05); a group whose medians are all
    zero is marked as not transmitted."""
    if floor is None:
        floor = 10 ** np.floor(np.log10(df.p05[df.p05 > 0].min()))
    n = len(strategies)
    gap = 1.0
    centers, seen = [], set()
    for g, k in enumerate(pathogens):
        top = -g * (n + gap)
        centers.append(top - (n - 1) / 2)
        sub = df[df.pathogen == k].set_index("strategy")
        if g:
            ax.axhline(top + (gap + 1) / 2, color=GRID, lw=0.8)
        if (sub["median"] == 0).all():
            ax.text(floor * 1.5, centers[-1], "not transmitted by these acts in the model", va="center",
                    fontsize=8.5, color=MUTED, style="italic")
            continue
        for i, s in enumerate(strategies):
            if s not in sub.index:
                continue
            r = sub.loc[s]
            yi = top - i
            c = strategy_color(s)
            hollow = is_realistic(s)
            key = strategy_base(s)
            label = None if (key in seen or hollow) else r.label
            if r["median"] <= 0:     # true zero: this strategy blocks the pathogen entirely
                ax.plot(floor, yi, "<", ms=6, color=c, label=label)
                seen.add(key) if not hollow else None
                continue
            ax.plot([max(r.p05, floor), max(r.p95, floor)], [yi, yi], color=c, lw=2, alpha=0.55,
                    solid_capstyle="round")
            if r.p05 <= floor:
                ax.plot(floor, yi, "<", ms=4, color=c, alpha=0.7)
            ax.plot(max(r["median"], floor), yi, "o", ms=6.5, color=SURFACE if hollow else c,
                    mec=c if hollow else SURFACE, mew=1.6 if hollow else 1.2, label=label)
            if not hollow:
                seen.add(key)
    if any(is_realistic(s) for s in strategies):
        ax.plot([], [], "o", ms=6.5, color=INK_2, mec=SURFACE, mew=1.2, label="perfect adherence (filled)")
        ax.plot([], [], "o", ms=6.5, color=SURFACE, mec=INK_2, mew=1.6, label="realistic adherence (open)")
    ax.set_yticks(centers, [PATHOGEN_LABELS.get(k, k) for k in pathogens])
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    ax.set_xscale("log")
    ax.set_xlim(left=floor)
    ax.xaxis.set_major_locator(mpl.ticker.LogLocator(base=10))
    ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: pct(v)))
    ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    if title:
        ax.set_title(title)


def curves(ax, run, cells: dict, metric: str, partners=np.arange(1, 31), band=(0.05, 0.95),
           percent=False, label_ends=True, band_for=None):
    """Median of `metric` against new partners/yr, one line per cell. Uncertainty bands are drawn
    for the cells named in `band_for` (default: all), since overlapping bands get unreadable."""
    for name, cell in cells.items():
        qs = np.array([np.quantile(run.metrics(cell, N)[metric], [band[0], 0.5, band[1]]) for N in partners])
        c = strategy_color(cell.strategy)
        if band_for is None or name in band_for:
            ax.fill_between(partners, qs[:, 0], qs[:, 2], color=c, alpha=0.15 if band_for else 0.08, lw=0)
        ax.plot(partners, qs[:, 1], color=c, label=name, ls="--" if is_realistic(cell.strategy) else "-")
        if label_ends:
            ax.annotate(name, (partners[-1], qs[-1, 1]), xytext=(6, 0), textcoords="offset points",
                        va="center", fontsize=8.5, color=INK_2)
    ax.set_xlabel("New partners per year")
    ax.set_xlim(partners[0], partners[-1])
    if percent:
        ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0, decimals=0))


def heatmap(ax, table: pd.DataFrame, fmt="{:.3f}", cmap=None, norm=None, title=None, cbar_label=None,
            colorbar=True, cbar_fmt=None):
    """Annotated heatmap. `fmt` is a format string or a callable value -> str. NaN cells stay blank."""
    cmap = cmap or LinearSegmentedColormap.from_list("blue", BLUE_RAMP)
    im = ax.imshow(table.to_numpy(float), cmap=cmap, norm=norm, aspect="auto")
    ax.set_xticks(range(table.shape[1]), table.columns, rotation=30, ha="right")
    ax.set_yticks(range(table.shape[0]), table.index)
    ax.grid(False)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    vals = table.to_numpy(float)
    lo, hi = np.nanmin(vals), np.nanmax(vals)
    for i in range(table.shape[0]):
        for j in range(table.shape[1]):
            v = vals[i, j]
            if np.isnan(v):
                continue
            frac = (norm(v) if norm else (v - lo) / (hi - lo + 1e-300))
            dark = frac > 0.6 or (isinstance(norm, TwoSlopeNorm) and frac < 0.2)
            ax.text(j, i, fmt(v) if callable(fmt) else fmt.format(v), ha="center", va="center", fontsize=8.5,
                    color="#ffffff" if dark else INK)
    if title:
        ax.set_title(title)
    if not colorbar:
        return im
    cb = plt.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    if cbar_fmt:
        cb.ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: cbar_fmt(v)))
        cb.ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0, labelcolor=INK_2)
    if cbar_label:
        cb.set_label(cbar_label, color=INK_2)
    return im


def p_better(ax, matrix: pd.DataFrame, title=None):
    """P(row beats column). Blue = row usually better, red = row usually worse, grey = toss-up."""
    m = matrix.copy()
    m.index = [strategy_label(s) for s in m.index]
    m.columns = [strategy_label(s) for s in m.columns]
    return heatmap(ax, m, fmt="{:.0%}", cmap=DIVERGING, norm=TwoSlopeNorm(0.5, 0, 1), title=title,
                   cbar_label="P(row has lower value than column)")


def tornado(ax, sens: pd.DataFrame, title=None):
    """Spearman rho per input row; plain-language label (`input`) prefixed with the row's evidence grade."""
    d = sens.iloc[::-1]
    y = np.arange(len(d))
    colors = [SLOTS[0] if r >= 0 else SLOTS[1] for r in d.rho]
    ax.barh(y, d.rho, color=colors, height=0.62, edgecolor=SURFACE, linewidth=1)
    labels = d["input"] if "input" in d else d.label
    ax.set_yticks(y, [f"[{q}] {l}" for q, l in zip(d.quality, labels)], fontsize=8.5)
    ax.axvline(0, color=AXIS, lw=0.8)
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Spearman ρ with output (blue: raises it, orange: lowers it)")
    if title:
        ax.set_title(title)


def legend_below(fig, ax, ncol=4):
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=ncol, bbox_to_anchor=(0.5, -0.02), fontsize=9)


class Interval(tuple):
    """A (5th percentile, median, 95th percentile) triple already worked out, for `ci_rows`
    where the draws themselves are not at hand (e.g. the output of `analysis.paired`)."""

    def __new__(cls, lo, med, hi):
        return super().__new__(cls, (float(lo), float(med), float(hi)))


def _summary(d):
    if isinstance(d, Interval):
        return d
    return np.quantile(d, 0.05), np.median(d), np.quantile(d, 0.95)


def ci_rows(ax, items, log=True, ref=1.0, pct=False, band=None, fontsize=8.5):
    """One row per item, top to bottom: the median (dot) and 90% interval (line) of an array of draws.
    An item is (label, draws, colour, hollow) or (label, [(draws, colour, hollow), ...]) for several
    dots on one row; `draws` may be an `Interval`. On a log axis a value at or below zero is drawn
    as an open '<' at a floor."""
    rows = [(it[0], [tuple(it[1:])]) if len(it) == 4 else it for it in items]
    vals = np.concatenate([np.ravel(d) for _, ser in rows for d, _, _ in ser])
    floor = vals[vals > 0].min() / 3 if log and (vals > 0).any() else None
    y = np.arange(len(rows))[::-1]
    for yi, (_, ser) in zip(y, rows):
        for j, (d, color, hollow) in enumerate(ser):
            off = (j - (len(ser) - 1) / 2) * 0.22
            lo, med, hi = _summary(d)
            if log and lo <= 0:
                ax.plot(floor, yi + off, "<", ms=5, color=color, alpha=0.7); lo = floor
            ax.plot([lo, max(hi, floor or hi)], [yi + off] * 2, color=color, lw=2, alpha=0.55, solid_capstyle="butt")
            if log and med <= 0:
                ax.plot(floor, yi + off, "<", ms=8, color=color, mec=SURFACE)
            else:
                ax.plot(med, yi + off, "o", ms=7 if hollow else 8, color=SURFACE if hollow else color, mec=color if hollow else SURFACE,
                        mew=1.8 if hollow else 1.0, zorder=3)
    ax.set_yticks(y, [r[0] for r in rows], fontsize=fontsize)
    ax.grid(axis="y", visible=False); ax.tick_params(axis="y", length=0)
    if band:
        ax.axvspan(*band, color=MUTED, alpha=0.12, lw=0)
    if ref is not None:
        ax.axvline(ref, color=MUTED, lw=1, zorder=1)
    if log:
        log_axis(ax, vals, pct=pct)
    elif pct:
        ax.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0))


def log_axis(ax, vals, pct=False):
    """Log x axis whose ticks stay legible: over many decades only powers of ten are labelled,
    and fewer of them. `pct` labels proportions as percentages."""
    ax.set_xscale("log")
    vals = np.ravel(np.asarray(vals, float))
    pos = vals[vals > 0]
    decades = np.log10(pos.max() / pos.min()) if len(pos) else 0
    subs = (1, 2, 5) if decades <= 1.5 else (1, 3) if decades <= 2.5 else (1,)
    ax.xaxis.set_major_locator(mpl.ticker.LogLocator(base=10, subs=subs, numticks=4 if decades > 4 else 12))
    ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: _log_label(100 * v, "%") if pct else _log_label(v)))


def _log_label(x, unit=""):
    """Tick label: plain digits, or a power of ten in compact form below 0.001 (e.g. 10⁻⁶%)."""
    if 0 < x < 1e-3:
        e = np.log10(x)
        if abs(e - round(e)) < 1e-6:
            return f"$10^{{{int(round(e))}}}${unit}"
    return f"{x:g}{unit}"


def dumbbell(ax, rows, log=True, pct=False, fontsize=8.5):
    """Two values per row, joined by a line, top to bottom: e.g. one strategy's median and another's.
    A row is (label, a, a_colour, b, b_colour, hollow, note); `note` (or None) is written at the
    right edge of the panel. On a log axis a value at or below zero is drawn as an open '<' at a floor."""
    vals = np.array([v for r in rows for v in (r[1], r[3])], float)
    floor = vals[vals > 0].min() / 3 if log and (vals > 0).any() else None
    y = np.arange(len(rows))[::-1]
    for yi, (_, a, ca, b, cb, hollow, note) in zip(y, rows):
        xa, xb = (max(a, floor) if log else a), (max(b, floor) if log else b)
        ax.plot([xa, xb], [yi, yi], color=AXIS, lw=2.5, solid_capstyle="butt", zorder=1)
        for v, x, c in ((a, xa, ca), (b, xb, cb)):
            if log and v <= 0:
                ax.plot(x, yi, "<", ms=8, color=c, mec=SURFACE, zorder=3)
            else:
                ax.plot(x, yi, "o", ms=7 if hollow else 8, color=SURFACE if hollow else c, mec=c if hollow else SURFACE,
                        mew=1.8 if hollow else 1.0, zorder=3)
        if note is not None:
            ax.text(1.07, yi, note, transform=mpl.transforms.blended_transform_factory(ax.transAxes, ax.transData),
                    va="center", ha="left", fontsize=fontsize, color=INK_2, clip_on=False)
    ax.set_yticks(y, [r[0] for r in rows], fontsize=fontsize)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.tick_params(axis="x", labelsize=fontsize)
    ax.grid(axis="y", visible=False); ax.tick_params(axis="y", length=0)
    if log:
        lo, hi = (floor if (vals <= 0).any() else vals[vals > 0].min()), vals.max()
        ax.set_xlim(lo / 1.6, hi * 1.6)
        log_axis(ax, ax.get_xlim(), pct=pct)     # call again with the final limits if they change
    elif pct:
        ax.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0))


def dot_legend(handles_spec, ax=None, fig=None, **kw):
    """Legend from (label, colour, hollow) triples: dots like ci_rows'."""
    h = [plt.Line2D([], [], color=c, marker="o", ms=7, lw=2, alpha=1, mfc=SURFACE if hol else c, mec=c, mew=1.8, label=l) for l, c, hol in handles_spec]
    return (fig or ax).legend(handles=h, frameon=False, **kw)


def mi(x, pct=False, digits=2):
    """median (5th–95th percentile) of an array of draws, as text"""
    m, lo, hi = np.median(x), np.quantile(x, 0.05), np.quantile(x, 0.95)
    if pct:
        return f"{m:.{digits}%} ({lo:.{digits}%}–{hi:.{digits}%})"
    return f"{m:.{digits + 1}g} ({lo:.{digits + 1}g}–{hi:.{digits + 1}g})"
