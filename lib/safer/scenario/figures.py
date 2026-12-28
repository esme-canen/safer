"""Charts of the scenario model's two notebooks: one row per scenario, one panel per place, a shared log axis of ratios.

`ratio_figure`      each scenario against its reference in both calculations, with the verdict and the flags' marks beside the row
`readings_figure`   the same ratio in the two readings of risk
`variants_figure`   the same ratio under other settings of the model

The appendix has four more: `gap_figure` (the gap between the readings against its limit), `reach_figure` (how far an infection gets along
a line of partners), `simulation_figure` (the simulation against the model) and `inputs_figure` (the effect of each input a tool could offer).

The first three take `blocks`, top to bottom: [(heading or None, [(label, {place: cell}), ...]), ...]. A place without a cell for a row
says so. A cell is a dict: for `ratio_figure` {"network": Interval, "simple": Interval or None, "note": text}, and "like", the
Interval of the ratio the verdict uses where that is another one than "network" (its median is drawn as a short bar); for
`readings_figure` {"reach": Interval, "first": Interval, "note": text}; for `variants_figure` an Interval under each name in `series`. {"absent": text} says why there is nothing to draw: use it
for a scenario with no risk at all ("no HIV risk from this partner", `run.compare`'s verdict), whose ratio is 0 or 0/0. An
`Interval` is `plots.Interval`: (5th percentile, median, 95th percentile). A value at zero or beyond the axis is an open arrowhead
at the axis's end. "quiet": True prints the note in grey.

Colour is the place's, the same in every figure. What a marker stands for is its shape and fill: network calculation, reach reading
filled circle; simple calculation open circle; first-passage reading filled diamond; the other settings of the model have squares. The
same scenario with fewer or more partners has a filled triangle, pointing down for fewer and up for more."""

from __future__ import annotations

import textwrap

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .. import plots
from ..plots import AXIS, GRID, INK, INK_2, MUTED, SLOTS, SURFACE, Interval

PLACE_COLORS = {"msm": SLOTS[0], "het_women": SLOTS[1], "het_men": SLOTS[2], "wsw": SLOTS[6]}
MARKERS = {"network": ("o", True), "simple": ("o", False), "reach": ("o", True), "first": ("D", True),      # (shape, filled)
           "person": ("s", True), "lumped": ("s", False), "uncalibrated": ("s", False), "long_run": ("s", False),
           "low": ("v", True), "high": ("^", True)}
SERIES_LABELS = {"network": "network calculation", "simple": "simple calculation (the check)", "reach": "reach reading (the headline)",
                 "first": "first-passage reading", "person": "by site, treating the person", "lumped": "by person",
                 "uncalibrated": "without the network model's multipliers", "long_run": "taken to have been as it is for ever",
                 "low": "the low number of partners", "high": "the high number of partners", "like": "MSM: the ratio the verdict uses (median)"}
TICKS = (1000, 300, 100, 30, 10, 3)          # factors either side of "same"; a narrow axis has 2, 5 and 10, a very wide one powers of a hundred
ROW, HEAD, TOP = 0.40, 0.36, 0.42            # inches: a row, a block's heading, the strip inside a panel that says which side is which
LABEL, PLOT, NOTE = 3.15, 2.75, 1.32         # inches: the labels, a panel, the text beside it
WRAP = 46                                    # characters in a line of a row's label


def interval(x) -> Interval:
    """The median and 90% interval of the finite values of an array of draws; nan where there are none."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return Interval(*np.quantile(x, (0.05, 0.5, 0.95))) if len(x) else Interval(np.nan, np.nan, np.nan)


def ratio_figure(blocks, places, lo, hi, title, footnotes=()):
    """Scenario ÷ reference in the network and the simple calculation, a panel for each place in `places` ({name: label})."""
    return _panels(blocks, places, ("network", "simple"), lo, hi, title, footnotes)


def readings_figure(blocks, places, lo, hi, title, footnotes=()):
    """Scenario ÷ reference in the reach reading and in the first-passage reading (network calculation)."""
    return _panels(blocks, places, ("reach", "first"), lo, hi, title, footnotes)


def variants_figure(blocks, places, series, lo, hi, title, footnotes=(), labels=None):
    """Scenario ÷ reference under several settings of the model: `series` names keys of `MARKERS`, top to bottom within a row; `labels`
    replaces some of their names in the key."""
    return _panels(blocks, places, series, lo, hi, title, footnotes, labels=labels)


def _panels(blocks, places, series, lo, hi, title, footnotes, columns=2, labels=None):
    # every size is in inches and every panel is placed by hand, so that no text can run into a neighbour whatever the number of rows
    ROW_, labels = ROW + 0.15 * max(0, len(series) - 2), {**SERIES_LABELS, **(labels or {})}
    where, y = [], 0.0                       # (kind, y in inches from the top of the panel's rows, heading or row)
    for heading, rows in blocks:
        if heading:
            where.append(("heading", y + HEAD / 2, heading))
            y += HEAD
        for row in rows:
            lines = max([_wrapped(c.get("note", "")).count("\n") + 1 for c in row[1].values() if c] + [textwrap.fill(row[0], WRAP).count("\n") + 1])
            tall = max(ROW_, 0.13 * lines + 0.08)               # room for the longest note beside the row, or for its label
            where.append(("row", y + tall / 2, row))
            y += tall
    columns = min(columns, len(places))
    lines = int(np.ceil(len(places) / columns))
    panel, gap, above = y + TOP, 0.75, 0.88
    foot = 0.62 + 0.19 * len(footnotes)
    width = LABEL + columns * (PLOT + NOTE)
    height = above + lines * panel + (lines - 1) * gap + foot + 0.1
    fig = plt.figure(figsize=(width, height))
    for n, (place, name) in enumerate(places.items()):
        line, column = divmod(n, columns)
        bottom = height - above - line * (panel + gap) - panel
        ax = fig.add_axes([(LABEL + column * (PLOT + NOTE)) / width, bottom / height, PLOT / width, panel / height])
        _axis(ax, lo, hi, y)
        ax.set_title(name, fontsize=10.5, color=INK, pad=5)
        for kind, at, what in where:
            if kind == "heading":
                ax.axhline(at - HEAD / 2, color=GRID, lw=0.8, zorder=0.5)
                if column == 0:
                    ax.text(-LABEL / PLOT + 0.01, at, what, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8.5, fontweight="bold",
                            color=INK, clip_on=False, bbox=dict(facecolor=SURFACE, edgecolor="none", pad=1.2), zorder=5)
                continue
            label, cells = what
            if column == 0:
                ax.text(-0.045, at, textwrap.fill(label, WRAP), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8.5, color=INK_2, linespacing=1.05)
            cell = cells.get(place)
            if cell is None or "absent" in cell:
                said = (cell or {}).get("absent")        # a reason is part of the result, and in the reader's ink; "not for this place" is not
                ax.text(0.04, at, said or "not for this place", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8, color=INK_2 if said else MUTED, style="italic",
                        bbox=dict(facecolor=SURFACE, edgecolor="none", pad=1.5), zorder=5)
                continue
            shown = [(s, cell[s]) for s in series if cell.get(s) is not None and not np.isnan(cell[s][1])]
            if not shown:                    # a ratio of nothing to nothing: say so, or the row would look forgotten
                ax.text(0.04, at, "no ratio to draw", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8, color=MUTED, style="italic")
            for i, (s, q) in enumerate(shown):
                _dot(ax, q, at + (i - (len(shown) - 1) / 2) * 0.15, PLACE_COLORS.get(place, INK_2), *MARKERS[s], lo, hi)
            if cell.get("like") is not None:
                level, middle = at + (0 - (len(shown) - 1) / 2) * 0.15, cell["like"][1]
                if lo <= middle <= hi:
                    ax.plot(middle, level, "|", ms=11, mew=2, color=INK, zorder=3.5)
                else:                        # beyond the axis: an open arrowhead in the bar's black, just inside the place's own
                    ax.plot(0.045 if middle < lo else 0.955, level, "<" if middle < lo else ">", ms=6.5, mfc=SURFACE, mec=INK, mew=1.4, transform=ax.get_yaxis_transform(), zorder=3.5)
            ax.text(1.03, at, _wrapped(cell.get("note", "")), transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8,
                    color=MUTED if cell.get("quiet") else INK_2, linespacing=1.05)
    drawn = {key for _, rows in blocks for _, cells in rows for cell in cells.values() if cell for key, value in cell.items() if value is not None}
    handles = [plt.Line2D([], [], color=INK_2, marker=MARKERS[s][0], ms=6.5, lw=2, mfc=INK_2 if MARKERS[s][1] else SURFACE, mec=INK_2, mew=1.6,
                          label=labels[s]) for s in series if s in drawn]
    if "like" in drawn:
        handles.append(plt.Line2D([], [], color=INK, marker="|", ms=11, mew=2, lw=0, label=SERIES_LABELS["like"]))
    handles.append(plt.Line2D([], [], color=INK_2, marker="<", ms=6, lw=0, mfc=SURFACE, mec=INK_2, mew=1.2, label="zero, or beyond the end of the axis"))
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.005, (foot - 0.52) / height), ncol=len(handles), fontsize=8.5, columnspacing=1.8)
    for i, text in enumerate(footnotes):
        fig.text(0.01, (foot - 0.55 - 0.19 * (i + 0.5)) / height, text, ha="left", va="center", fontsize=8.5, color=INK_2)
    fig.text(0.01, 1 - 0.08 / height, title, ha="left", va="top", fontsize=11.5, fontweight="bold", color=INK, linespacing=1.25)
    return fig


def _factors(ax, which, lo, hi, ticks):
    """A log axis of factors from `lo` to `hi`, with these ticks written as ×n."""
    getattr(ax, f"set_{which}scale")("log")
    getattr(ax, f"set_{which}lim")(lo, hi)
    axis = getattr(ax, f"{which}axis")
    axis.set_major_locator(mpl.ticker.FixedLocator([t for t in ticks if lo <= t <= hi]))
    axis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"×{v:g}"))
    axis.set_minor_locator(mpl.ticker.NullLocator())
    ax.tick_params(labelsize=8)


def gap_figure(points, places, title, footnotes=(), lo=0.93, hi=700, top=6):
    """The gap between the two readings (up) against its limit (across), a point for each comparison. `points`: [(place, limit, gap,
    number or None)]; a point with a number is above the limit and is drawn filled, with the number beside it. A point beyond either axis is an
    open arrowhead at the axis's end."""
    fig, axes = plt.subplots(1, len(places), figsize=(3.0 * len(places) + 0.4, 4.65 + 0.19 * len(footnotes)), sharey=True)
    foot = 0.19 * len(footnotes)
    fig.subplots_adjust(left=0.065, right=0.985, top=1 - 1.0 / fig.get_figheight(), bottom=(1.05 + foot) / fig.get_figheight(), wspace=0.08)
    for ax, (place, name) in zip(np.atleast_1d(axes), places.items()):
        _factors(ax, "x", lo, hi, (1, 2, 5, 20, 100, 500))
        _factors(ax, "y", lo, top, (1, 1.5, 2, 3, 5, 10))
        ax.fill_between([lo, top], [lo, top], [top, top], color=MUTED, alpha=0.10, lw=0, zorder=0)
        ax.plot([lo, top], [lo, top], color=MUTED, lw=1, zorder=1)
        here = [(min(limit, hi), min(gap, top), number, limit > hi or gap > top) for where, limit, gap, number in points if where == place]
        for limit, gap, number, beyond in here:
            if beyond:
                ax.plot(limit, gap, ">" if limit == hi else "^", ms=7, mfc=SURFACE, mec=PLACE_COLORS[place], mew=1.4, clip_on=False, zorder=3)
                continue
            ax.plot(limit, gap, "o", ms=7, color=PLACE_COLORS[place] if number else SURFACE, mec=SURFACE if number else PLACE_COLORS[place], mew=1 if number else 1.4, zorder=3)
        beside = []                          # numbered points too close for a number each share one: [height, right edge, numbers]
        for limit, gap, number, _ in sorted((p for p in here if p[2]), key=lambda p: p[1]):
            if beside and gap / beside[-1][0][-1] < 1.09:
                beside[-1][0].append(gap), beside[-1][1].append(limit), beside[-1][2].append(number)
            else:
                beside.append(([gap], [limit], [number]))
        for gaps, limits, numbers in beside:
            ax.annotate(", ".join(map(str, sorted(numbers))), (min(limits), np.exp(np.mean(np.log(gaps)))), xytext=(-7, 3 if len(numbers) == 1 else 0), textcoords="offset points", ha="right",
                        va="baseline" if len(numbers) == 1 else "center", fontsize=8.5, color=INK, zorder=4)
        ax.set_title(name, fontsize=10.5, color=INK, pad=5)
    np.atleast_1d(axes)[0].set_ylabel("gap between the readings", fontsize=9, color=INK_2)
    fig.text(0.53, (0.63 + foot) / fig.get_figheight(), "limit: how uncertain the ratio already is", ha="center", va="center", fontsize=9, color=INK_2)
    handles = [plt.Line2D([], [], marker="o", ms=7, lw=0, color=INK_2, mec=SURFACE, label="gap above the limit"), plt.Line2D([], [], marker="o", ms=7, lw=0, mfc=SURFACE, mec=INK_2, mew=1.4, label="gap within the limit"),
               plt.Line2D([], [], marker=">", ms=7, lw=0, mfc=SURFACE, mec=INK_2, mew=1.4, label="beyond the end of the axis")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.05, (foot + 0.08) / fig.get_figheight()), ncol=3, fontsize=8.5, frameon=False)
    _words(fig, title, footnotes)
    return fig


def reach_figure(lines, places, steps, title, footnotes=()):
    """The chance that an infection reaches you, by how many steps away the person is who catches it. `lines`: {place: {infection's label:
    (color, [value at each step])}}."""
    fig, axes = plt.subplots(1, len(places), figsize=(3.0 * len(places) + 0.4, 4.0 + 0.19 * len(footnotes)), sharey=True)
    foot, named = 0.19 * len(footnotes), {}
    fig.subplots_adjust(left=0.065, right=0.99, top=1 - 0.8 / fig.get_figheight(), bottom=(1.1 + foot) / fig.get_figheight(), wspace=0.08)
    for ax, (place, name) in zip(np.atleast_1d(axes), places.items()):
        for label, (color, values) in lines[place].items():
            named[label], = ax.plot(range(len(steps)), values, "-o", color=color, lw=2, ms=7, mec=SURFACE, mew=1, label=label)
        ax.set_xlim(-0.3, len(steps) - 0.7)
        ax.set_ylim(0, 1)
        ax.set_xticks(range(len(steps)), steps)
        ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1, decimals=0))
        ax.tick_params(labelsize=8)
        ax.grid(axis="x", visible=False)
        ax.set_title(name, fontsize=10.5, color=INK, pad=5)
    np.atleast_1d(axes)[0].set_ylabel("chance that it gets to you", fontsize=9, color=INK_2)
    fig.text(0.53, (0.55 + foot) / fig.get_figheight(), "steps from you to the person who catches it", ha="center", va="center", fontsize=9, color=INK_2)
    fig.legend(handles=list(named.values()), loc="lower left", bbox_to_anchor=(0.05, foot / fig.get_figheight()), ncol=len(named), fontsize=8.5, frameon=False)
    _words(fig, title, footnotes)
    return fig


def simulation_figure(points, panels, places, title, footnotes=(), within=0.15):
    """The simulation (across) against the model (up), a panel for each quantity, on log axes. `points`: [(quantity, place, simulation, model,
    whether the two agree)]; one that does not agree is drawn open. The band is `within` either side of equal."""
    fig, axes = plt.subplots(1, len(panels), figsize=(4.1 * len(panels) + 0.3, 5.1 + 0.19 * len(footnotes)))
    foot = 0.19 * len(footnotes)
    fig.subplots_adjust(left=0.055, right=0.99, top=1 - 0.8 / fig.get_figheight(), bottom=(1.05 + foot) / fig.get_figheight(), wspace=0.2)
    for ax, (what, name) in zip(np.atleast_1d(axes), panels.items()):
        here = [p for p in points if p[0] == what]
        values = np.array([x for p in here for x in p[2:4]])
        lo, hi = values.min() / 1.5, values.max() * 1.5
        ends = np.array([lo, hi])
        ax.set_xscale("log"), ax.set_yscale("log"), ax.set_xlim(lo, hi), ax.set_ylim(lo, hi)
        ax.fill_between(ends, ends * (1 - within), ends * (1 + within), color=MUTED, alpha=0.18, lw=0, zorder=0)
        ax.plot(ends, ends, color=MUTED, lw=1, zorder=1)
        for _, place, simulated, model, agrees in here:
            ax.plot(simulated, model, "o", ms=7, color=PLACE_COLORS[place] if agrees else SURFACE, mec=SURFACE if agrees else PLACE_COLORS[place], mew=1 if agrees else 1.6, zorder=3 if agrees else 4)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
            axis.set_minor_formatter(mpl.ticker.NullFormatter())
        ax.tick_params(labelsize=8)
        ax.set_title(name, fontsize=10.5, color=INK, pad=5)
        ax.set_xlabel("simulation", fontsize=9, color=INK_2)
    np.atleast_1d(axes)[0].set_ylabel("the model", fontsize=9, color=INK_2)
    shown = [p for p in places if any(q[1] == p for q in points)]
    handles = [plt.Line2D([], [], marker="o", ms=7, lw=0, color=PLACE_COLORS[p], mec=SURFACE, label=places[p]) for p in shown]
    handles.append(plt.Line2D([], [], marker="o", ms=7, lw=0, mfc=SURFACE, mec=INK_2, mew=1.6, label="does not agree, by the rule"))
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.05, (foot + 0.08) / fig.get_figheight()), ncol=len(handles), fontsize=8.5, frameon=False)
    _words(fig, title, footnotes)
    return fig


def inputs_figure(rows, places, title, footnotes=(), hi=30.0):
    """What moving an input does, beside its two limits, on a log axis of factors from 1. `rows`: [(label, {place: {"F": effect, "W": the
    limit of the owner's rule, "T": the stricter one, "note": text}})]; {"absent": text} says why there is nothing to draw. An effect beyond
    the axis is an arrowhead at its end with the number inside."""
    columns, step, above = 2, 0.36, 0.98
    lines = int(np.ceil(len(places) / columns))
    label, plot, note = 3.55, 2.75, 1.45
    panel, gap, foot = len(rows) * step + 0.1, 0.8, 0.62 + 0.19 * len(footnotes)
    width, height = label + columns * (plot + note), above + lines * panel + (lines - 1) * gap + foot + 0.1
    fig = plt.figure(figsize=(width, height))
    for n, (place, name) in enumerate(places.items()):
        line, column = divmod(n, columns)
        ax = fig.add_axes([(label + column * (plot + note)) / width, (height - above - line * (panel + gap) - panel) / height, plot / width, panel / height])
        _factors(ax, "x", 0.94, hi, (1, 2, 3, 5, 10, 20))
        ax.set_ylim(panel, 0)
        ax.set_yticks([])
        ax.grid(axis="y", visible=False)
        ax.spines["left"].set_visible(False)
        ax.axvline(2, color=INK_2, lw=1, ls=(0, (4, 3)), zorder=1)
        ax.set_title(name, fontsize=10.5, color=INK, pad=5)
        for i, (what, cells) in enumerate(rows):
            y, cell = 0.05 + (i + 0.5) * step, cells.get(place) or {"absent": "not for this place"}
            if column == 0:
                ax.text(-0.03, y, what, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8.5, color=INK_2)
            if i:
                ax.axhline(y - step / 2, color=GRID, lw=0.6, zorder=0.5)
            if "absent" in cell:
                ax.text(0.5, y, cell["absent"], transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=8, color=MUTED, style="italic")
                continue
            F, color = cell["F"], PLACE_COLORS[place]
            ax.plot([1, min(F, hi)], [y, y], color=color, lw=2, alpha=0.55, solid_capstyle="butt", zorder=2)
            for key, up, down in (("W", -0.32, 0), ("T", 0, 0.32)):
                ink = INK if key == "W" else MUTED
                if cell[key] > hi:           # a limit beyond the axis: an open arrowhead in its own colour
                    ax.plot(hi, y + (up + down) / 2 * step, ">", ms=4.5, mfc=SURFACE, mec=ink, mew=1.2, clip_on=False, zorder=3)
                elif np.isfinite(cell[key]):
                    ax.plot([cell[key]] * 2, [y + up * step, y + down * step], color=ink, lw=2.2, solid_capstyle="butt", zorder=3)
            if F > hi:
                ax.plot(hi, y, ">", ms=6.5, mfc=SURFACE, mec=color, mew=1.4, clip_on=False, zorder=4)
                ax.text(hi / 1.2, y - 0.02, "∞" if np.isinf(F) else f"×{F:.0f}" if F < 10_000 else "over ×10,000" if F < 10_000 else "over ×10,000", ha="right", va="center", fontsize=8, color=INK, zorder=5, bbox=dict(facecolor=SURFACE, edgecolor="none", pad=0.8))
            else:
                ax.plot(F, y, "o", ms=7, color=color, mec=SURFACE, mew=1, zorder=4)
            ax.text(1.03, y, cell.get("note", ""), transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8, color=INK_2)
    handles = [plt.Line2D([], [], color=INK_2, marker="o", ms=6.5, lw=2, mfc=INK_2, mec=SURFACE, label="F, the input's effect"),
               plt.Line2D([], [], color=INK, marker="|", ms=8, mew=2.2, lw=0, label="W, the owner's limit"),
               plt.Line2D([], [], color=MUTED, marker="|", ms=8, mew=2.2, lw=0, label="T, the stricter limit"),
               plt.Line2D([], [], color=INK_2, lw=1, ls=(0, (4, 3)), label="a factor of two, for the reader"),
               plt.Line2D([], [], color=INK_2, marker=">", ms=6, lw=0, mfc=SURFACE, mec=INK_2, mew=1.2, label="beyond the axis")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.005, (foot - 0.52) / height), ncol=len(handles), fontsize=8.5, columnspacing=1.8)
    _words(fig, title, footnotes)
    return fig


def _words(fig, title, footnotes):
    """A figure's title at the top left and its notes along the bottom."""
    height = fig.get_figheight()
    fig.text(0.01, 1 - 0.08 / height, title, ha="left", va="top", fontsize=11.5, fontweight="bold", color=INK, linespacing=1.25)
    for i, text in enumerate(footnotes):
        fig.text(0.01, (0.06 + 0.19 * (len(footnotes) - i - 0.5)) / height, text, ha="left", va="center", fontsize=8.5, color=INK_2)


def _wrapped(note) -> str:
    """The verdict in lines short enough for the space beside a panel. A line break in the text is kept."""
    return "\n".join(textwrap.fill(part, 21) for part in note.split("\n"))


def _axis(ax, lo, hi, depth):
    """The log axis of `plots.ratio_axis`, with the rows measured in inches from the top. The side below 1 is tinted grey; no colour
    is used for either side, because colour here is the place's."""
    plots.ratio_axis(ax, lo, hi, 1, MUTED, "", SURFACE, "")
    ax.set_ylim(depth, -TOP)
    ax.axvline(1, color=MUTED, lw=1, zorder=1)
    ax.set_yticks([])
    ax.grid(axis="y", visible=False)
    factors = (1_000_000, 10_000, 100) if hi / lo > 30_000 else TICKS if max(1 / lo, hi) > 12 else (10, 5, 2)
    ticks = [1 / f for f in factors if 1 / f >= lo] + [1.0] + [f for f in factors[::-1] if f <= hi]
    names = [f"÷{f:,}" for f in factors if 1 / f >= lo] + ["same"] + [f"×{f:,}" for f in factors[::-1] if f <= hi]
    ax.xaxis.set_major_locator(mpl.ticker.FixedLocator(ticks))
    ax.xaxis.set_major_formatter(mpl.ticker.FixedFormatter(names))
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    one = np.log(1 / lo) / np.log(hi / lo)            # where 1 is, as a share of the width: each side's text ends or begins there
    for text, x, side in (("lower", one - 0.02, "right"), ("higher", one + 0.02, "left")):
        ax.text(x, -TOP / 2, text, transform=ax.get_yaxis_transform(), ha=side, va="center", fontsize=8, color=INK_2)


def _dot(ax, q, y, color, shape, filled, lo, hi):
    low, middle, high = q
    a, b = np.clip((low, high), lo, hi)
    ax.plot([a, b], [y, y], color=color, lw=2, alpha=0.55, solid_capstyle="butt", zorder=2)
    # an arrowhead where the interval, or the median, is zero or runs off the axis
    for outside, end, head in ((low < lo, lo, "<"), (high > hi, hi, ">")):
        if outside:
            median_too = middle < lo if head == "<" else middle > hi
            ax.plot(end, y, head, ms=6.5 if median_too else 4, mfc=SURFACE, mec=color, mew=1.4 if median_too else 1.0, clip_on=False, zorder=3)
    if lo <= middle <= hi:
        ax.plot(middle, y, shape, ms=6 if shape == "D" else 7, color=color if filled else SURFACE, mec=SURFACE if filled else color, mew=1.0 if filled else 1.6, zorder=4)
