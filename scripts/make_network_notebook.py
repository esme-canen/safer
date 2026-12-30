"""Generate network.ipynb, the network model's results, from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_network_notebook.py              # write network.ipynb without outputs
    .venv/bin/python scripts/make_network_notebook.py --execute    # ... and execute it in place (~7 min)
    .venv/bin/python scripts/make_network_notebook.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_network_notebook.py --quick      # check a change: network.quick.ipynb, 300 draws

SAFER_NET_DRAWS sets the draw count for any run; the committed notebook uses the default (4,000).

This notebook holds the results a reader needs. The analysis that backs them (the exposure
elasticity fit, calibration, validation row by row, sensitivity, the agent-based check) is in
network_appendix.ipynb (make_network_appendix.py), which reuses SETUP and VALIDATION below so
both run the same model on the same draws. The model description, the full limitations and the
open questions are prose: docs/network_model.md.

The "Summary" cell and each section's opening text are hand-written from the notebook's own
outputs: update them here when results move.
"""

from __future__ import annotations

from nbgen import Notebook

nb = Notebook("network.ipynb")
md, code = nb.md, nb.code


md(r'''
# The New Safer Sex: the network model

*How the risk of a sexually transmitted infection depends on how many partners you have and who they are.*

The simplest way to work out this risk treats every partner as average. Partners are not average: people with many partners are more likely to be someone's partner, and more likely to have an infection. This model groups people by how many partners they have and by what they do about prevention, and works out how common each of nine infections must be in every group to match what surveys find. A person's risk then follows from how many partners they have and which groups those partners come from.

It covers men who have sex with men (MSM), heterosexual women and men, and women who have sex with women (WSW).

> **What this model can and cannot tell you**
>
> Use it for:
> - how risk differs between people with few and with many partners;
> - how much it matters who your partners are: how many partners *they* have, when they last tested, whether they are new or ongoing;
> - roughly what rates of chlamydia, gonorrhea and syphilis to expect among MSM in PrEP-style care.
>
> Do not use it for:
> - what happens to *one person* who adds partners. The model describes how people with many partners differ from people with few, and it does not know why (§4);
> - your own chance of infection. The percentages are least certain for heterosexual people and WSW, because no study checks them (§5);
> - what would happen if everyone changed their behaviour. The model has not been tested on that.

> **Two infections are counted separately: HPV and trichomoniasis**
>
> When this notebook gives one chance of catching something, it leaves these two out and shows each on its own. Both are common, usually cause no symptoms and are rarely looked for, so many people who have one never find out. Health services mostly step in later: for HPV by screening for precancer (and, earlier, by vaccinating), for trichomoniasis by treating people who have symptoms and their partners. US guidelines recommend no general screening for trichomoniasis, and it isn't a reportable disease ([Workowski 2021](https://doi.org/10.15585/mmwr.rr7004a1)).
>
> That describes how these infections are treated today. It doesn't mean they don't matter. Trichomoniasis is easily cured, and is linked to preterm birth and a higher risk of catching HIV. Both count in full towards harm (Figure 1.3).

*Elsewhere:* the [appendix](network_appendix.ipynb) has the analysis behind this notebook (its sections, tables and figures are numbered A…). [docs/network_model.md](docs/network_model.md) describes the model, every limitation and the open questions. The [strategy notebook](prevention_strategy.ipynb) compares condoms, PrEP, doxyPEP, vaccines and testing for people in these same populations.

## Summary (dataset v0.53, default seed)

1. **Risk rises more slowly than partner count.** People with ten times as many partners have two to three times the risk, not ten times (Figure 1.1, Table 1.1).
2. **For MSM, casual partners seen more than once carry about half of the risk.** A man in quarterly care with five one-time partners a year has a 41% chance of an infection other than HPV; without the usual casual partners it would be 20% (Table 1.1).
3. **Who your partners are matters as much as how many.** For heterosexual people, partners who themselves have at most one partner a year bring a little under a third of the usual risk, and partners who have ten or more bring 1.7 to 2 times as much (Figure 2.1, Table 2.1).
4. **A partner's recent negative test is worth a lot, and wears off within a year.** A test last week cuts the risk to a quarter for MSM and to about a fifth for heterosexual people (Figure 2.1). It does nothing about HPV and little about trichomoniasis, because routine tests don't look for the first and most leave out the second.
5. **One ongoing partner who has other partners can bring as much risk as several new ones**, above all for MSM (Figure 3.1).
6. **The commonest infections are not the most harmful.** HIV is rare and is over half the lifetime harm for MSM. For women chlamydia is about two thirds of it, unless they use doxyPEP (Figure 1.3).
7. **The comparisons are sturdier than the percentages.** The model comes close to most published figures for MSM, but gives too little HIV, and nothing checks how high the risk is for heterosexual people (§5).
''')

SETUP = r'''
import os, sys, pathlib, time
sys.path.insert(0, str(pathlib.Path.cwd() / "lib"))

import textwrap
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from IPython.display import display

from safer import Dataset, analysis, plots
from safer.network import Network, NetOptions, solve_many
from safer.plots import PATHOGEN_LABELS, PATHOGEN_COLORS, SLOTS, MUTED, INK, INK_2, SURFACE, ci_rows, dot_legend, mi

plots.style()
pd.set_option("display.width", 220, "display.max_columns", 40, "display.max_colwidth", 80, "display.float_format", "{:.3g}".format)

QUICK = os.environ.get("SAFER_QUICK") == "1"              # --quick: fewer draws, smaller simulations; never committed
N_DRAWS = int(os.environ.get("SAFER_NET_DRAWS", 300 if QUICK else 4000))
ERA = "2026"
ds = Dataset.load()
nw = Network(ds, NetOptions(n_draws=N_DRAWS))
net = nw.net
# the cohorts of the test on data the model had not seen (docs/fair_test.md) are reported apart, in the appendix's §A8
FAIR = [name for name, c in net["cohorts"].items() if c.get("fair_test")]
STANDING = [name for name in net["cohorts"] if name not in FAIR]
t0 = time.time()
# 1996 is for the strategy notebook, which follows the decades; nothing here uses it
populations = [(system, era) for system in net["systems"] for era in net["eras"] if era != "1996"]
# solved in parallel processes (the same arrays as nw.solve one by one), with the populations the validation cohorts need;
# a run of all four notebooks solves them once and shares them
solve_many([(nw, *p) for p in populations] + nw.cohort_populations(), shared=True)
eqs = {p: nw.solve(*p) for p in populations}
print(f"dataset: {len(ds.rows)} rows, {len(ds.targets)} validation targets; {N_DRAWS} draws; "
      f"{len(eqs)} equilibria solved in {time.time() - t0:.0f} s; all converged: {all(e.converged for e in eqs.values())}")
CURABLE = ("chlamydia", "gonorrhea", "syphilis", "trichomoniasis")
# the main measure first; then the two infections counted apart (nothing passes trichomoniasis on among MSM), then everything at once
MAIN = "any_ex_hpv_trich"
MEASURES = [(MAIN, "any infection except HPV and trichomoniasis"), ("hpv", "HPV"), ("trichomoniasis", "trichomoniasis"), ("any", "any infection")]
COMBINED = [m for m in MEASURES if m[0] in (MAIN, "any")] + [("curable", "any curable infection")]     # for tables that list each infection

SIDE = {(s, side): spec["label"] for s, sysm in net["systems"].items() for side, spec in sysm["sides"].items()}
CLASS = {s: {c: spec["label"] for c, spec in sysm["classes"].items()} for s, sysm in net["systems"].items()}
BEH = {b: spec["label"] for b, spec in net["behaviours"].items()}
OWN = {("msm", "men"): "quarterly", ("het", "women"): "unscreened", ("het", "men"): "unscreened",
       ("wsw", "women"): "unscreened"}                                                           # the default "you"
panels = [(system, side) for system, sysm in net["systems"].items() for side in sysm["sides"]]  # every side of every system
NP = len(panels)
# what a system's activity classes count
CLASS_UNIT = {"msm": "one-time partners a year", "het": "partners in the last 12 months", "wsw": "female partners in the last 12 months"}
# "You" are dating: new partners and nobody settled. MSM also see some casual partners again, as many as men with that many one-time
# partners usually do; WITH_MAIN adds the main partner some of them have. §2 and §3 look at new partners alone.
YOU = {"msm": dict(ongoing="casual"), "het": {}, "wsw": {}}
WITH_MAIN = dict(ongoing="population")


def low1(text):
    """lower-case the first letter only (keeps PrEP, doxyPEP)"""
    return text[0].lower() + text[1:]
'''
code(SETUP)

md(r'''
## 1. Your number of partners

Figure 1.1 gives the chance of catching at least one infection in a year. The top row counts every infection except HPV and trichomoniasis, which have the two rows below.

**What counts as a new partner** follows the surveys behind the model, so it differs between populations:

- *MSM*: one-time partners. The solid lines add the casual partners, seen more than once, that men with that many one-time partners usually have. The dashed line leaves them out.
- *Heterosexual people and WSW*: every new partner of someone who is **dating**. They typically see a new partner about three times: many only once, a few very often. People **settled** in a couple are in the model but not in the figure, and the couples are exclusive.

**Each line is what the person does.** *No routine testing* means condoms as often as surveys find, and care only for symptoms. *Quarterly testing* is PrEP-style care without condoms. The third line adds doxyPEP.

Values here and below are medians with 90% intervals over 4,000 draws of the uncertain inputs. For HPV, herpes, HIV and hepatitis B, the chance is for someone who does not already have the infection.
''')

code(r'''
NS = np.array([1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 75, 100])
LINES = [("unscreened", SLOTS[0], "no routine testing, condoms at survey rate"), ("quarterly", SLOTS[1], "quarterly testing, no condoms"),
         ("quarterly_doxy", SLOTS[2], "quarterly testing + doxyPEP, no condoms")]
ALONE = "quarterly"     # for MSM, this line is also drawn without ongoing partners (dashed)
curve, alone, with_main = {}, {}, {}
fig, axes = plt.subplots(3, NP, figsize=(4.5 * NP, 11), sharey=True, sharex=True)
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    for own, color, label in LINES:
        curve[(system, s, own)] = [eq.annual_risk(s, n, own, **YOU[system]) for n in NS]
    if YOU[system]:
        alone[(system, s)] = [eq.annual_risk(s, n, ALONE) for n in NS]
        with_main[(system, s)] = [eq.annual_risk(s, n, ALONE, **WITH_MAIN) for n in NS]
for row_axes, (key, name) in zip(axes, MEASURES[:3]):
    for ax, (system, s) in zip(row_axes, panels):
        ax.set_title(f"{SIDE[(system, s)]}: {name}", loc="left", fontsize=10)
        if key not in curve[(system, s, ALONE)][0]:
            ax.text(0.5, 0.5, "not passed on by anal\nor oral sex (in the model)", ha="center", va="center", fontsize=9, color=INK_2, transform=ax.transAxes)
            continue
        for own, color, label in LINES:
            r = np.stack([c[key] for c in curve[(system, s, own)]])
            ax.fill_between(NS, 100 * np.quantile(r, 0.05, axis=1), 100 * np.quantile(r, 0.95, axis=1), color=color, alpha=0.13, lw=0)
            ax.plot(NS, 100 * np.median(r, axis=1), color=color, lw=2, label=label)
        if (system, s) in alone:
            r = np.stack([c[key] for c in alone[(system, s)]])
            ax.plot(NS, 100 * np.median(r, axis=1), color=dict((o, c) for o, c, _ in LINES)[ALONE], lw=1.6, ls="--",
                    label="… quarterly testing, one-time partners only (no casual partners)")
        ax.set_xscale("log"); ax.set_xticks([1, 3, 10, 30, 100], ["1", "3", "10", "30", "100"])
        ax.set_ylim(0, 100)
    row_axes[0].set_ylabel("chance in a year, %")
for ax, (system, s) in zip(axes[-1], panels):
    ax.set_xlabel(("one-time partners" if system == "msm" else "new partners") + " per year (log scale)")
h, l = axes[0][0].get_legend_handles_labels()
fig.legend(h, l, frameon=False, fontsize=8.5, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.045))
fig.suptitle(f"Figure 1.1. Annual risk of acquiring an infection, by number of new partners, {ERA}: median and 90% interval. "
             "MSM: with the ongoing casual partners usual at that number", x=0.01, ha="left")
plt.tight_layout(); plt.show()

at = lambda system, s, own, n: curve[(system, s, own)][list(NS).index(n)]
rows = []
for (system, s) in panels:
    measures = [m for m in MEASURES if m[0] in at(system, s, ALONE, 5)]          # no trichomoniasis among MSM
    for own, _, label in LINES:
        for key, name in measures:
            row = {"who": SIDE[(system, s)], "what they do": label, "chance of": name}
            for n in (1, 2, 5, 15, 50):
                row[f"{n} partner" + ("s" if n > 1 else "")] = mi(at(system, s, own, n)[key], pct=True, digits=0)
            row["20 partners ÷ 2 partners"] = mi(at(system, s, own, 20)[key] / at(system, s, own, 2)[key])
            rows.append(row)
    if (system, s) in alone:
        for other, what in ((alone, "one-time partners only"), (with_main, "with main partners as well")):
            for key, name in measures:
                a_ = lambda n: other[(system, s)][list(NS).index(n)][key]
                rows.append({"who": SIDE[(system, s)], "what they do": dict((o, l) for o, _, l in LINES)[ALONE] + "; " + what, "chance of": name,
                             **{f"{n} partner" + ("s" if n > 1 else ""): mi(a_(n), pct=True, digits=0) for n in (1, 2, 5, 15, 50)},
                             "20 partners ÷ 2 partners": mi(a_(20) / a_(2))})
table_1_1 = pd.DataFrame(rows).set_index(["who", "what they do", "chance of"]).style.set_caption(
    f"Table 1.1. Chance of acquiring an infection in a year, by number of new partners a year, {ERA}: median (90% interval). Last column: "
    "paired ratio of 20 partners to 2. MSM: new partners are one-time partners, and the person also has the ongoing casual partners usual for men with "
    "that many. The last MSM rows leave those out, or add the main partners usual for such men. For HPV, HSV-2, HIV and hepatitis B the person is assumed not to carry the infection already.")     # shown below the text on Figure 1.1

rows = []
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    r = at(system, s, OWN[(system, s)], 5)
    rows.append({"who": SIDE[(system, s)], "what they do": BEH[OWN[(system, s)]], **{PATHOGEN_LABELS[k]: mi(r[k], pct=True, digits=1) for k in eq.pathogens},
                 **{name: mi(r[key], pct=True, digits=0) for key, name in COMBINED}})
t62 = pd.DataFrame(rows).fillna("not modelled").set_index(["who", "what they do"])
tail = [name for _, name in COMBINED]
table_1_2 = t62[[c for c in t62.columns if c not in tail] + tail].T.style.set_caption(
    f"Table 1.2. Annual risk by infection at 5 new partners a year, {ERA}: median (90% interval).")     # shown below Figure 1.2

rows = []
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    for own, _, label in LINES:
        row = {"who": SIDE[(system, s)], "what they do": label}
        for n in (1, 5, 20):
            row[f"{n} partner" + ("s" if n > 1 else "")] = mi(1000 * at(system, s, own, n)["qaly"])
        r = at(system, s, own, 5)
        share = {k: float(np.mean(r[f"qaly_{k}"]) / np.mean(r["qaly"])) for k in eq.pathogens}
        top = sorted(share, key=share.get, reverse=True)[:3]
        row["largest shares at 5 partners (of the mean)"] = ", ".join(f"{PATHOGEN_LABELS[k]} {share[k]:.0%}" for k in top)
        rows.append(row)
table_1_3 = pd.DataFrame(rows).set_index(["who", "what they do"]).style.set_caption(
    f"Table 1.3. QALYs lost per 1,000 people a year from the year's new infections, {ERA}: median (90% interval), with the strategy notebook's "
    "QALYs per infection. Quarterly testing here includes oral PrEP at typical adherence.")     # shown below Figure 1.3
''')

md(r'''
**Ten times the partners, two to three times the risk.** Without doxyPEP, twenty new partners a year against two is a little under twice the risk for MSM and WSW, and about two and a half times for heterosexual people (Table 1.1, last column). Nearly all of it is chlamydia and gonorrhea. §4 looks at why it rises so slowly.

**HPV and trichomoniasis don't respond to testing or doxyPEP**, so in their rows the lines lie almost on top of each other; what little gap there is comes from condoms. HPV starts high and rises the least with partner count. For heterosexual people without doxyPEP, trichomoniasis rises a little more steeply than the main count. With five new partners a year and no routine testing, a man is as likely to catch it as anything in the top row, and a woman about three quarters as likely.

**For MSM, about half of the risk comes from casual partners**, the gap between the solid and dashed lines. Some men have a main partner as well, and if that partner also sees other people the risk is higher still (Table 1.1, last MSM rows). An exclusive couple is a different case, and is not shown.

**The left end is higher than one new partner would suggest.** An MSM with one one-time partner a year often has a casual partner too. A heterosexual person with one new partner a year has sex with them about fifty times. And the model scales risk up to match the surveys, which covers for whatever it leaves out (§5). Read the curves as "people like this get infected this often", not as the price of one more partner.

**The WSW curves are a what-if.** Every value for how infections pass between women is assumed, and nothing checks the result.
''')

code(r'''
display(table_1_1)
''')

md(r'''
### Which infections, and how much harm

Figure 1.2 splits the risk at five new partners a year by infection. Figure 1.3 weighs each infection by the health it costs over a lifetime, in quality-adjusted life years (QALYs).

> **What is a QALY?** One [quality-adjusted life year](https://en.wikipedia.org/wiki/Quality-adjusted_life_year) is a year of life in full health. A year lived with an illness counts for less than one, and a year lost to early death counts for nothing, so QALYs put a mild infection and a deadly one on the same scale. Ten QALYs lost per 1,000 people a year is about four days of full health each, on average: most people lose little or nothing, and a few lose a lot. Health lost far in the future is counted for less, as is usual in health economics.
''')

code(r'''
# Figure 1.2: annual risk by infection at 5 new partners a year (Table 1.2)
fig, axes = plt.subplots(1, NP, figsize=(4.5 * NP, 5.2))
for ax, (system, s) in zip(axes, panels):
    eq = eqs[(system, ERA)]
    r = at(system, s, OWN[(system, s)], 5)
    order = sorted(eq.pathogens, key=lambda k: -np.median(r[k]))
    items = [(PATHOGEN_LABELS[k], r[k], PATHOGEN_COLORS[k], False) for k in order]
    items += [(name[0].upper() + name[1:], r[key], INK_2, True) for key, name in COMBINED]
    ci_rows(ax, items, pct=True, ref=None)
    ax.set_title(f"{SIDE[(system, s)]}, {low1(BEH[OWN[(system, s)]])}", fontsize=10)
    ax.set_xlabel("chance of acquiring it in a year (log scale)")
fig.suptitle(f"Figure 1.2. Annual risk by infection at 5 new partners a year, {ERA}: median and 90% interval. Hollow: combined measures", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

code(r'''
# Figure 1.3: QALYs lost by infection (Table 1.3). Bars are the mean split by infection, since means add and medians don't; the median total is printed
fig, axes = plt.subplots(NP, 1, figsize=(11, 2.47 * NP))
for ax, (system, s) in zip(axes, panels):
    eq = eqs[(system, ERA)]
    tab, med = {}, []
    for own, _, label in LINES:
        r = at(system, s, own, 5)
        tab[label] = {k: 1000 * float(np.mean(r[f"qaly_{k}"])) for k in eq.pathogens}
        med.append(1000 * float(np.median(r["qaly"])))
    t = pd.DataFrame(tab).T
    t = t[sorted(t.columns, key=lambda k: -t[k].sum())]
    plots.stacked_by_pathogen(ax, t, title=SIDE[(system, s)])
    for yi, (tot, m) in enumerate(zip(t.sum(axis=1)[::-1], med[::-1])):
        ax.text(tot, yi, f"  median {m:.2g}", va="center", fontsize=8.5, color=INK_2)
    ax.set_xlim(0, t.sum(axis=1).max() * 1.22)
axes[-1].set_xlabel("QALYs lost per 1,000 people a year at 5 new partners (mean, split by infection)")
handles = [plt.Rectangle((0, 0), 1, 1, color=PATHOGEN_COLORS[k]) for k in PATHOGEN_LABELS]
fig.legend(handles, [PATHOGEN_LABELS[k] for k in PATHOGEN_LABELS], ncol=5, loc="lower center", bbox_to_anchor=(0.5, -0.07), fontsize=8.5)
fig.suptitle(f"Figure 1.3. Lifetime harm from a year's infections, by infection, {ERA}", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
**The order changes when harm is counted.** The commonest infections are gonorrhea, HPV and chlamydia for MSM, and HPV, trichomoniasis and chlamydia for heterosexual people. By harm, HIV and then syphilis lead for MSM, and chlamydia leads for women, because it can cause pelvic inflammatory disease. Trichomoniasis is common and does little harm.
''')

code(r'''
display(table_1_2)
''')

code(r'''
display(table_1_3)
''')

md(r'''
## 2. Who your partners are

Here the person stays the same, with five new partners a year, and their partners change. Each row of Figure 2.1 replaces *all* of their partners with one kind, and gives their expected infections, other than HPV and trichomoniasis, relative to the usual mix. Table 2.1 has those two separately. For MSM this section is about one-time partners only.
''')

code(r'''
DAYS = [7, 30, 90, 365]
who_rows, ratios = [], {}

def chances(r):
    return {f"chance of {name}": mi(r[key], pct=True, digits=0) if key in r else "–" for key, name in MEASURES}

for (system, s) in panels:
    eq = eqs[(system, ERA)]
    own, s2 = OWN[(system, s)], eq.st.partner[s]
    base = eq.annual_risk(s, 5, own)
    variants = [("partner's own partner count", f"{CLASS[system][c]} {CLASS_UNIT[system]}", dict(partner_class=c)) for c in eq.st.classes]
    variants += [("partner's routine", BEH[b], dict(partner_behaviour=b)) for b in eq.st.behaviours[s2]]
    variants += [("partner's last negative test", f"{d} days ago", dict(days_since_test=d)) for d in DAYS]
    for group, label, kw in variants:
        r = eq.annual_risk(s, 5, own, **kw)
        ratio = r["infections_ex_hpv_trich"] / base["infections_ex_hpv_trich"]
        ratios[(system, s, group, label)] = ratio
        who_rows.append({"you": f"{SIDE[(system, s)]}, 5 partners a year, {low1(BEH[own])}", "what varies": group, "all your partners are": label,
                         **chances(r), "expected infections except HPV and trichomoniasis ÷ usual mix": mi(ratio),
                         "QALYs lost ÷ usual mix": mi(r["qaly"] / base["qaly"])})
    who_rows.append({"you": f"{SIDE[(system, s)]}, 5 partners a year, {low1(BEH[own])}", "what varies": "(reference)", "all your partners are": "the usual mix",
                     **chances(base), "expected infections except HPV and trichomoniasis ÷ usual mix": "1", "QALYs lost ÷ usual mix": "1"})

fig, axes = plt.subplots(1, NP, figsize=(4.5 * NP, 5.6), sharex=True)
GROUP_COLOR = {"partner's own partner count": SLOTS[0], "partner's routine": SLOTS[1], "partner's last negative test": SLOTS[2]}
for ax, (system, s) in zip(axes, panels):
    keys = [k for k in ratios if k[:2] == (system, s)]
    for y, key in enumerate(reversed(keys)):
        r = ratios[key]
        ax.plot([np.quantile(r, 0.05), np.quantile(r, 0.95)], [y, y], color=GROUP_COLOR[key[2]], lw=2, alpha=0.6)
        ax.plot(np.median(r), y, "o", color=GROUP_COLOR[key[2]], ms=6)
    ax.axvline(1, color=MUTED, lw=1)
    ax.set_yticks(range(len(keys)), [k[3] for k in reversed(keys)], fontsize=8)
    ax.set_xscale("log"); ax.set_xticks([0.1, 0.25, 0.5, 1, 2, 4], ["0.1", "0.25", "0.5", "1", "2", "4"]); ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_title(SIDE[(system, s)], loc="left"); ax.set_xlabel("expected infections except HPV\nand trichomoniasis ÷ usual mix (log scale)")
handles = [plt.Line2D([], [], color=c, marker="o", lw=2, label=g) for g, c in GROUP_COLOR.items()]
fig.legend(handles=handles, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.04))
fig.suptitle(f"Figure 2.1. Relative risk by kind of partner, {ERA} (you: 5 new partners a year): median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()
table_2_1 = pd.DataFrame(who_rows).set_index(["you", "what varies", "all your partners are"]).style.set_caption(
    f"Table 2.1. Risk by kind of partner, {ERA}: median (90% interval); ratios are paired on the same draws. A partner's test date changes "
    "nothing for HPV, HSV-2 and hepatitis B, which a routine test does not cover, and little for trichomoniasis, which most routine tests leave out.")
''')

md(r'''
- **How many partners they have** makes the largest difference for heterosexual people. From partners with at most one partner a year to partners with ten or more, risk goes from a little under a third of the usual to 1.7 times it for women and twice it for men. For MSM the range is narrower, about two thirds to twice. For WSW it matters little in this figure, because the model takes chlamydia and gonorrhea between women from surveys, at the same level for everyone. Only partners with ten or more differ, and they bring less (0.70 of the usual), because people have sex fewer times with each of them. It does matter for their trichomoniasis and HPV (Table 2.1).
- **Their routine** (MSM). Partners in quarterly care bring about two thirds of the usual risk, and partners who also use doxyPEP about a third. The difference is wider in harm than in infections, because HIV that nobody has found is mostly in partners who don't test (Table 2.1).
- **Their last negative test.** This is the model's version of "we both got tested first". A test last week is worth the most, one from three months ago much less, and one from a year ago little.

**What a routine test misses.** It looks for chlamydia, gonorrhea, syphilis and HIV. It does not look for HPV or herpes, and for most people it leaves out trichomoniasis, the commonest curable infection among heterosexual people. In the US only about a third of women who test, and a fifth of men, are tested for it. So a partner's test last week leaves the chance of HPV where it was, and lowers the chance of trichomoniasis by only about a sixth for women and a third for men. Even with every partner tested last week, the chance of catching *something*, those two included, stays above a third for MSM and near a half for heterosexual people (Table 2.1).
''')

code(r'''
display(table_2_1)
''')

md(r'''
## 3. New partners, ongoing partners and closed groups

Figure 3.1 compares three kinds of exposure for the same person, each on its own:

- **five new partners a year** from the usual mix (for MSM, one-time partners);
- **one ongoing partner who has other partners**, with sex about once a week (assumed). For the lasting infections the figure is the first year together;
- **one member of a closed group**, where nobody has partners outside. Only an infection they brought with them can reach you.
''')

code(r'''
def any_of(ps):
    # chance of at least one of them; None where none of them is passed on (trichomoniasis among MSM)
    return None if not ps else 1 - np.prod([1 - p for p in ps], axis=0)

rows, src = [], {}
for (system, s), partner_types in [(("msm", "men"), [("p0_1", "unscreened"), ("p5_9", "unscreened"), ("p5_9", "quarterly"), ("p20_49", "unscreened"), ("p20_49", "quarterly"), ("p20_49", "quarterly_doxy")]),
                                   (("het", "women"), [("p0_1", "unscreened"), ("p2", "unscreened"), ("p2", "annual"), ("p5_9", "unscreened"), ("p5_9", "annual")]),
                                   (("het", "men"), [("p0_1", "unscreened"), ("p2", "unscreened"), ("p2", "annual"), ("p5_9", "unscreened"), ("p5_9", "annual")]),
                                   (("wsw", "women"), [("p0_1", "unscreened"), ("p2", "unscreened"), ("p2", "annual"), ("p5_9", "unscreened"), ("p5_9", "annual")])]:
    eq = eqs[(system, ERA)]
    own = OWN[(system, s)]
    you = f"{SIDE[(system, s)]}, {low1(BEH[own])}"
    bacterial = [k for k in eq.pathogens if k in CURABLE and k != "trichomoniasis"]
    rest = [k for k in eq.pathogens if k not in CURABLE and "hpv" not in k]
    hpv = [k for k in eq.pathogens if "hpv" in k]
    trich = [k for k in eq.pathogens if k == "trichomoniasis"]
    COLS = [("≥1 of chlamydia, gonorrhea, syphilis", bacterial), ("≥1 of HSV-2, HIV, hepatitis B", rest), ("≥1 HPV infection", hpv), ("trichomoniasis", trich)]
    out = src[(system, s)] = []
    def add(source, partner, kind, period, short, values):
        rows.append({"you": you, "source": source, "partner": partner, **{name: "–" if v is None else mi(v, pct=True, digits=1) for name, v in values.items()}, "period": period})
        out.append((short, kind, values))
    base = eq.annual_risk(s, 5, own)
    add("5 new partners a year, usual mix", "–", "new", "per year", "5 new partners a year", {name: any_of([base[k] for k in ks]) for name, ks in COLS})
    for c, b in partner_types:
        label = f"{CLASS[system][c]} partners, {low1(BEH[b])}"
        add("1 ongoing partner who has other partners", label, "ongoing", "per year (lasting infections: the first year)", f"ongoing partner: {label}",
            {name: any_of([eq.ongoing_partner(k, s, own, c, b) for k in ks]) for name, ks in COLS})
    for c, b in partner_types[-2:-1]:
        label = f"{CLASS[system][c]} partners before joining, {low1(BEH[b])}"
        for tested in (False, True):
            add("1 member of a closed group, " + ("tested negative on joining" if tested else "not tested on joining"), label,
                "closed, tested" if tested else "closed", "once (lasting infections: the first year)",
                "closed group member, " + ("tested on joining" if tested else "untested") + f" ({CLASS[system][c]} partners before)",
                {name: any_of([eq.closed_group_member(k, s, own, c, b, tested) for k in ks]) for name, ks in COLS})

KIND = {"new": (SLOTS[0], False), "ongoing": (SLOTS[1], False), "closed": (SLOTS[2], False), "closed, tested": (SLOTS[2], True)}
fig, axes = plt.subplots(NP, len(COLS), figsize=(18, 4.2 * NP), sharex=True, gridspec_kw={"height_ratios": [len(src[p]) for p in panels]})
for row_axes, (system, s) in zip(axes, panels):
    for j, (ax, (name, _)) in enumerate(zip(row_axes, COLS)):
        if (system, s) == panels[0]:
            ax.set_title(name, fontsize=10)
        if any(v[name] is None for _, _, v in src[(system, s)]):
            ax.text(0.5, 0.5, "not passed on by anal\nor oral sex (in the model)", ha="center", va="center", fontsize=9, color=INK_2, transform=ax.transAxes)
            ax.set_yticks([]); ax.grid(visible=False)
            continue
        ci_rows(ax, [(short, v[name], *KIND[kind]) for short, kind, v in src[(system, s)]], pct=True, ref=None, fontsize=8)
        if j:
            ax.set_yticklabels([])
        else:
            ax.set_ylabel(f"{SIDE[(system, s)]}, {low1(BEH[OWN[(system, s)]])}", fontsize=10)
        ax.set_xticks([1e-3, 1e-2, 0.1, 1], ["0.1%", "1%", "10%", "100%"])
for ax in axes[-1]:
    ax.set_xlabel("chance (log scale)")
dot_legend([("5 new partners a year (per year)", *KIND["new"]), ("one ongoing partner (per year; lasting infections: first year)", *KIND["ongoing"]),
            ("closed group member, not tested on joining (once)", *KIND["closed"]), ("… tested negative on joining", *KIND["closed, tested"])],
           fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.04))
fig.suptitle(f"Figure 3.1. New partners, one ongoing partner and a closed group, {ERA}: median and 90% interval (Table 3.1)", x=0.01, ha="left")
plt.tight_layout(rect=(0, 0, 1, 0.985)); plt.show()
table_3_1 = pd.DataFrame(rows).set_index(["you", "source", "partner"]).style.set_caption(
    f"Table 3.1. New, ongoing and closed-group exposure, {ERA}: median (90% interval). Partner classes are their new partners a year (MSM) or partners in the "
    "last 12 months (heterosexual; WSW: female partners). The vaccine columns use the era's cohort coverage for 'you'. The test on joining is a routine one: "
    "chlamydia, gonorrhea, syphilis and HIV, and trichomoniasis only for the share of people whose panel includes it.")
''')

md(r'''
- **For MSM, one ongoing partner can bring more risk than five one-time partners**, if he sees other people and doesn't test. For herpes, HIV and hepatitis B the gap is large, because sex again and again with someone who has an infection passes it on far more surely than sex once.
- **For heterosexual people it differs between women and men.** An ongoing partner who has five to nine partners a year and doesn't test brings a man about as much chlamydia, gonorrhea and syphilis as five new partners do, and a woman about half as much. Both get less trichomoniasis from the ongoing partner. For herpes, HIV and hepatitis B the two are about the same.
- **A closed group is much safer for curable infections, and testing on joining makes it safer still**: about tenfold for chlamydia, gonorrhea and syphilis. The test does much less about trichomoniasis, because it usually leaves it out.
- **A closed group does little against HPV and herpes.** Members may bring them in, and the routine test looks for neither.
''')

code(r'''
display(table_3_1)
''')

md(r'''
## 4. Why risk rises so slowly

Most people have few new partners in a year, and a small group has many (Figure 4.1). If every partnership carried the same risk, that small group would supply most of everyone's partners, and risk would climb steeply with partner count.
''')

code(r'''
# Figure 4.1: each activity class's share of people, of partnerships (if every partner counted equally) and of exposure in the model
SERIES = [("share of people", SLOTS[0]), ("share of new partnerships", SLOTS[1]), ("share of exposure in the model, (partners)^γ", SLOTS[2])]
fig, axes = plt.subplots(1, NP, figsize=(4.5 * NP, 4.2), sharey=True)
for ax, (system, s) in zip(axes, panels):
    st = eqs[(system, ERA)].st
    people = np.array([np.median(st.share[s][i]) for i in range(len(st.classes))])
    partnerships = np.array([np.median(st.share[s][i] * st.partners[s][i]) for i in range(len(st.classes))])
    exposure = np.array([np.median(st.share[s][i] * st.rate[s][i]) for i in range(len(st.classes))])
    x = np.arange(len(st.classes))
    for j, (values, (label, color)) in enumerate(zip([people / people.sum(), partnerships / partnerships.sum(), exposure / exposure.sum()], SERIES)):
        ax.bar(x + (j - 1) * 0.27, 100 * values, width=0.24, color=color, label=label, edgecolor=SURFACE, linewidth=1)
    ax.set_xticks(x, [CLASS[system][c] for c in st.classes], fontsize=8.5)
    ax.set_xlabel(CLASS_UNIT[system], fontsize=9); ax.set_title(SIDE[(system, s)], loc="left", fontsize=10)
    ax.grid(axis="x", visible=False)
axes[0].set_ylabel("share, %")
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.07))
fig.suptitle(f"Figure 4.1. Who has how many partners, {ERA}: the most active supply most partnerships, and far less of the exposure", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

code(r'''
# The PrEPX hazard ratios at two fixed values of γ, for comparison with the dataset's value (the appendix scans the whole range)
g_row = ds.rows[ds.match("partner_exposure_elasticity", population="msm")]
hr_at = {}
for gam in (1.0, 0.5):
    t = Network(ds, NetOptions(n_draws=min(N_DRAWS, 300), elasticity=gam)).solve("msm", "2016").validate("prepx")
    hr_at[gam] = t[t.measure == "hazard_ratio"]
''')

code(r'''
# Hazard ratio by partner count: PrEPX observed vs the model at three values of γ
fig, ax = plt.subplots(figsize=(7.6, 4.6))
main = eqs[("msm", "2016")].validate("prepx")
hr = main[main.measure == "hazard_ratio"]
x = hr.partners_per_year.values
ref_x = eqs[("msm", "2016")]._band_partners(next(t for t in ds.targets if t["cohort"] == "prepx" and t["measure"] == "cohort_share"))
for gam, color, label in [(1.0, SLOTS[1], "γ = 1: every partner adds equal exposure"), (0.5, SLOTS[3], "γ = 0.5")]:
    ax.plot(np.r_[ref_x, x], np.r_[1, hr_at[gam].model.values], color=color, lw=1.8, label=label)
lo = [np.quantile(d, 0.05) for d in hr.draws]; hi = [np.quantile(d, 0.95) for d in hr.draws]
ax.fill_between(np.r_[ref_x, x], np.r_[1, lo], np.r_[1, hi], color=SLOTS[0], alpha=0.18, lw=0)
ax.plot(np.r_[ref_x, x], np.r_[1, hr.model.values], color=SLOTS[0], lw=2.2, label=f"γ from the dataset ({g_row['mode']}; band: 90% of draws)")
ax.errorbar(np.r_[ref_x, x], np.r_[1, hr.observed.values], yerr=[np.r_[0, hr.observed.values - hr.obs_low.values], np.r_[0, hr.obs_high.values - hr.observed.values]],
            fmt="o", color=INK, ms=6, capsize=3, label="PrEPX observed (95% interval)", zorder=5)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("casual anal partners per year (band midpoint × 2; log scale)")
ax.set_ylabel("hazard of an STI diagnosis relative to\nmen with 1–5 partners in 6 months (log scale)")
ax.set_title("Figure 4.2. More partners, but nowhere near proportionally more infections", loc="left")
ax.legend(frameon=False, loc="upper left")
for axis in (ax.xaxis, ax.yaxis):
    axis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
ax.set_yticks([1, 2, 5, 10]); ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
plt.show()
''')

md(r'''
**That is not what studies find** (Figure 4.2). In PrEPX, a cohort of 2,981 MSM on PrEP in Melbourne, men with more than 50 casual partners in six months were diagnosed about 2.5 times as fast as men with 1–5. If every partner added the same exposure it would be about 10 times.

**So the model has a parameter for it**, the exposure elasticity γ: someone with *N* new partners a year has the exposure of *N*^γ partnerships. At γ = 1 every partner counts in full. For MSM it is fitted to PrEPX, and comes to about 0.3. For heterosexual people it is fitted to chlamydia by number of partners in three national surveys, and comes to about 0.6; WSW take the same value. Studies that were not used in the fit want values on both sides of these (appendix Table A2.2).

**Part of the reason is known, and most of it is not.** The model already includes three likely causes: people with more partners have less sex with each, some people with few new partners have ongoing ones, and people move between having few partners and many. The first and the last each explain a small part, and only for heterosexual people: with neither in the model the surveys would ask for a γ of 0.35 (appendix Table A2.4). What is left may be less risky sex with each partner, or partner counts reported with error.

**This is a pattern between people, not a law about one person.** If you add partners and change nothing else, your own risk may rise faster than the curves in §1.

**For heterosexual people the slope is itself uncertain.** It depends on how often people move between few partners and many, which comes from a single study of New Zealanders aged 18 to 26. The surveys fit almost as well with nobody moving, or with everyone moving twice a year. Between those, a woman with twenty partners a year has anywhere from a little under twice to more than six times the infections of a woman with two (appendix Table A2.5).
''')

md(r'''
## 5. How far to trust this

Figure 5.1 sets the model beside the published figures it can be compared with: how often infections were diagnosed in cohorts, and how common they were in surveys. Points in the grey band are within a factor of two.
''')

VALIDATION = r'''
# Every validation target beside the model's value, with what each row is for
UNIT = {"incidence_per_100py": "diagnoses per 100 person-years", "infections_per_100py": "infections per 100 person-years (all counted)",
        "diagnosed_past_year_pct": "% diagnosed in the past year", "quarterly_share": "% of quarterly visits with a diagnosis",
        "hazard_ratio": "hazard ratio vs lowest band", "local_prevalence_pct": "prevalence in the cohort's setting, %",
        "prevalence_pct": "prevalence, %", "prevalence_ratio": "prevalence ratio vs lowest band",
        "population_infections_per_100py": "new infections per 100 people a year, whole population",
        "enrolment_prevalence_pct": "prevalence at enrolment, %", "tested_prevalence_ratio": "prevalence ratio, tested in the past year vs not",
        "incidence_ratio": "incidence ratio vs the group with fewest partners",
        "lifetime_prevalence_pct": "prevalence by lifetime partners, %", "lifetime_prevalence_ratio": "prevalence ratio vs 2–4 lifetime partners"}
# what each kind of row is for; everything not listed is a test
ROLE = {"hazard_ratio": "sets γ", "local_prevalence_pct": "calibrated to it", "prevalence_pct": "level: another country, or the overall level calibrated to",
        "population_infections_per_100py": "consistency with a CDC model that shares inputs",
        "enrolment_prevalence_pct": "context: before the cohort's testing began",
        "lifetime_prevalence_pct": "level rests on an assumed 15 years of sex"}

def role_of(t):
    """what each row of a validation table is for: the heterosexual surveys' chlamydia ratios set that system's γ"""
    role = t.measure.map(ROLE).fillna("test")
    return role.where(~((t.measure == "prevalence_ratio") & (t.pathogen == "chlamydia")), "sets γ")

def validation(cohorts, at=None):
    """the model beside every target of the cohorts named (`at`: other solved populations than the model's own, by system and decade)"""
    at = eqs if at is None else at
    v = pd.concat([at[(net["cohorts"][c]["system"], net["cohorts"][c]["era"])].validate(c) for c in cohorts], ignore_index=True)
    v["cohort_label"] = v.cohort.map(lambda c: net["cohorts"][c]["label"].split(":")[0])
    v["ratio"] = v.model / v.observed.where(v.observed > 0)
    v["role"] = role_of(v)
    # do the model's 90% interval and the observed 95% interval overlap? (only where the source gives an interval)
    v["overlap"] = np.where(v.obs_low.notna() & np.isfinite(v.model), (v.model_p95 >= v.obs_low) & (v.model_p05 <= v.obs_high), np.nan)
    return v

val = validation(STANDING)


def tally(g):
    """how many of a group of targets the model comes within a factor of two of, and how many intervals overlap"""
    iv = g[g.overlap.notna()]
    return {"targets": len(g), "within 2×": int(((g.ratio > 0.5) & (g.ratio < 2)).sum()),
            "intervals overlap": f"{int(iv.overlap.sum())} of {len(iv)}" if len(iv) else "no interval reported"}
'''
code(VALIDATION)

code(r'''
# Observed vs modelled, every target with a model value
fig, ax = plt.subplots(figsize=(7.4, 6.6))
floor = 0.3
shown = val[np.isfinite(val.model) & ~val.role.isin(["calibrated to it", ROLE["enrolment_prevalence_pct"]])]
# eight series is the palette's limit: the two NHBS surveys share a colour, and so do the national surveys, the two cohorts of young women and two small MSM cohorts
shown = shown.assign(series=shown.cohort_label.str.replace(r"^NHBS \d{4}.*", "NHBS 2014 and 2017, US cities", regex=True)
                                              .str.replace(r"^(NHANES|Natsal-3).*", "NHANES (US) and Natsal-3 (Britain): prevalence by partners", regex=True)
                                              .str.replace(r"^(DoxyPEP trial|ExGen).*", "DoxyPEP trial and ExGen: US men at high risk", regex=True)
                                              .str.replace(r"^(Walker 2012|Aghaizu 2014).*", "Walker 2012 and Aghaizu 2014: young women, chlamydia", regex=True))
for i, (label, g) in enumerate(shown.groupby("series", sort=False)):
    pos = g[g.observed > 0]
    ax.errorbar(pos.observed, pos.model, yerr=[pos.model - pos.model_p05, pos.model_p95 - pos.model], fmt="o", ms=5, color=SLOTS[i], ecolor=SLOTS[i],
                elinewidth=0.8, alpha=0.85, label=label)
    zero = g[g.observed == 0]
    ax.scatter(np.full(len(zero), floor), zero.model, marker="<", s=60, facecolors="none", edgecolors=SLOTS[i])
lims = [floor * 0.8, 80]
ax.plot(lims, lims, color=MUTED, lw=1)
ax.fill_between(lims, [v / 2 for v in lims], [v * 2 for v in lims], color=MUTED, alpha=0.12, lw=0)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lims); ax.set_ylim(lims)
ax.set_xlabel("observed (each target in its own unit; log scale)"); ax.set_ylabel("model: median and 90% interval (log scale)")
ax.set_title("Figure 5.1. Model against observation (rows the model is calibrated to, and prevalence at\nenrolment, are left out). Grey band: within 2×. Open ‘<’ marks an observed value of zero.", loc="left")
ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.01, 0.5))   # beside the plot: every corner has points in it
for axis in (ax.xaxis, ax.yaxis):
    axis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
plt.show()
''')

md(r'''
**On the 58 figures used to check it, the model is within a factor of two on 52** (Table 5.1). None of the 58 was fitted. But the model's inputs were revised with some of its misses in view, so that score flatters it. On 18 figures from six studies chosen by their design, before anyone compared them with the model, it was within a factor of two on 13. One of those studies has since been used to fit the heterosexual γ (appendix §A8).

**Where it does well and badly**

| | Compared with studies |
|---|---|
| Chlamydia and gonorrhea at the rectum and throat, and syphilis, among MSM | Mostly within a factor of two. Rectal gonorrhea is too low in one cohort. |
| Chlamydia and gonorrhea at the urethra, among MSM | Off in both directions: too low in one cohort, level in another, too high in two. |
| HIV among MSM | Too low: about half of observed in one cohort, a fifth in another. |
| Herpes | About two thirds of observed among MSM. Too common in heterosexual people with one lifetime partner. |
| HPV, by number of partners | Within a factor of two, and close in the two newest comparisons. |
| Chlamydia, by number of partners, heterosexual | Probably rises faster in reality than in the model. |
| How high the risk is for heterosexual people; hepatitis B; anything for WSW | Nothing to check it against. |
''')

code(r'''
ok = val[np.isfinite(val.ratio)]
rows = []
for (label, measure, role), g in ok.groupby(["cohort_label", "measure", "role"], sort=False):
    rows.append({"cohort": label, "measure": UNIT[measure], "role": role, **tally(g),
                 "median model ÷ observed": g.ratio.median(), "lowest": g.ratio.min(), "highest": g.ratio.max()})
for role, g in ok.groupby("role", sort=False):
    rows.append({"cohort": "all cohorts", "measure": "every measure", "role": role, **tally(g),
                 "median model ÷ observed": g.ratio.median(), "lowest": g.ratio.min(), "highest": g.ratio.max()})
display(pd.DataFrame(rows).set_index(["cohort", "measure", "role"]).style.format({"median model ÷ observed": "{:.2f}", "lowest": "{:.2f}", "highest": "{:.2f}"}).set_caption(
    "Table 5.1. How close the model comes, by cohort and measure, with totals by role at the bottom. Only rows whose role is ‘test’ "
    "count as tests. ‘Intervals overlap’: the model's 90% interval and the observed 95% interval share some value."))
''')

md(r'''
**What the results rest on**

- **Scaling to match surveys.** On their own, the inputs give too little infection. To match how common infections are, the model multiplies the rate of catching the curable ones by about 4–9 for heterosexual people and 2–16 for MSM (appendix §A3). There is no clean reading of that number: it covers for whatever is missing. It is largest among heterosexual people for gonorrhea and trichomoniasis, which suggests a missing route, and overlapping relationships are one candidate.
- **One study each** for several inputs that matter: how often people have sex with a new partner, how many ongoing partners MSM have, how often people move between few partners and many, and how easily HPV passes in vaginal and in anal sex. Trichomoniasis rests on a few small studies. How easily chlamydia passes in one act of vaginal sex has never been measured: the model's value comes from another model's fit, chosen after this project's earlier value gave couples too many infections ([docs/scenario_tests.md](docs/scenario_tests.md)).
- **Exclusive couples.** Everyone settled is exclusive, and everyone dating has no settled partner. The survey finds some overlap, which is left for a later notebook. Adding it would more than halve the scaling that gonorrhea and trichomoniasis need in women (appendix Table A2.4).
- **Assumed behaviour.** Who tests, and who uses PrEP or doxyPEP, by number of partners, is mostly assumed. There is no age, place or ethnicity.
- **A tipping point.** In the model these infections are close to the point where they could no longer sustain themselves, so small changes in how easily they pass move them a lot. That is why it should not be used to predict what a change in everyone's behaviour would do (appendix §A7).

The full list, with the open questions, is in [docs/network_model.md](docs/network_model.md).
''')


def main():
    nb.main(__doc__, timeout=1800)


if __name__ == "__main__":
    main()
