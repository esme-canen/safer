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

The companion notebook, [prevention_strategy.ipynb](prevention_strategy.ipynb), puts strategies (condoms, PrEP, doxyPEP, vaccines, testing) through the same model: the people and partners are the ones solved for here. The analysis behind this notebook is in [network_appendix.ipynb](network_appendix.ipynb) (tables and figures numbered A…). How the model works, every limitation and the open questions are in [docs/network_model.md](docs/network_model.md).

> **What this model can and cannot tell you**
>
> Use it for:
> - how risk differs between people with few and with many partners (§1);
> - how much the kind of partner matters: how many partners *they* have, their testing routine, how long ago they tested, whether they are new or ongoing, whether the group is closed (§2, §3);
> - roughly what rates of chlamydia, gonorrhea and syphilis to expect among men who have sex with men (MSM) in PrEP-style care (§5).
>
> Do not use it for:
> - what happens to *one person* who adds partners. The model describes how people with many partners differ from people with few, and it does not know why (§4);
> - absolute levels for heterosexual people, for women who have sex with women (WSW), or for hepatitis B. No cohort checks any of them. HIV and HSV-2 have one cohort, of MSM, where the model gives a half to two thirds of the infections seen (§5);
> - what would happen to everyone's risk if behaviour changed. The model can pose that question and has not been tested on it.

**In brief.** People are grouped by how many partners they have and by what they do (testing, condoms, PrEP, doxyPEP), in three populations: MSM, heterosexual women and men, and WSW. A partner count means what the surveys behind it measured. For MSM it is one-time partners, one encounter each, and men in the population also have ongoing main and casual partners. For the others it is every new partner in a year, and people change how many partners they have from time to time.

**Dating and settled.** Heterosexual people and WSW have two roles. People with at most one partner in the year are mostly *settled*: in a couple that is exclusive, which passes nothing on. Everyone else is *dating*, and has new partners only. They see a typical new partner about three times, though a few of those partnerships go on to hold much of the sex (appendix §A1, from a US survey). Affairs and open relationships are left for a later notebook; the appendix tests what they would change (Tables A2.4, A5.5). For each of nine infections the model finds the prevalence in every group that is consistent with that group's own rate of acquiring it, and sets the overall level to survey prevalence. A person's risk then follows from who their partners are.

**Reading the numbers.** Values are medians with 90% intervals over 4,000 draws of the uncertain inputs. Risk is given three ways: any infection, any infection except HPV (which is common and usually harmless, and swamps the rest), and any curable infection. For HPV, HSV-2, HIV and hepatitis B it is the chance of *acquiring* the infection, for someone who does not carry it and who asks partners about their status. Ratios between kinds of partner are more reliable than the percentages.

## Summary (dataset v0.45, default seed)

1. **Risk rises more slowly than partner count.** People with 20 new partners a year have about twice the risk of people with 2 (1.8 times for MSM, 2.4–2.5 for heterosexual people), not ten times (Figure 1.1, Table 1.1).
2. **For MSM, casual partners seen more than once carry about half of the risk.** A man in quarterly care with five one-time partners a year and the casual partners usual at that number has a 41% chance of an infection other than HPV. With the one-time partners alone it is 20%; with a main partner who also has others, 57% on average (Table 1.1).
3. **Who your partners are matters as much as how many.** For heterosexual people, if every partner has at most one partner a year, risk is about a quarter of the usual; if every partner has ten or more, about 1.9–2.1 times. For MSM the spread across partners' one-time partner counts is 0.67 to 2.1 (Figure 2.1).
4. **A partner's recent negative test is worth a lot, less for heterosexual people than for MSM, and wears off within a year.** Tested a week ago: a quarter of the usual risk for MSM, and a little under half for heterosexual people, because most routine tests do not look for trichomoniasis. Tested a year ago: 92–98% of it. No routine test covers HPV or HSV-2 (Figure 2.1).
5. **Harm ranks the infections differently.** HIV is 52–70% of the lifetime harm for MSM though it is among the rarest infections; chlamydia is about two thirds of the harm for women without doxyPEP (Figure 1.3, Table 1.3).
6. **How far to trust it.** The model is within a factor of two of 52 of the 58 published figures it was not fitted to. The six misses are three problems: urethral chlamydia and rectal gonorrhea in one cohort of MSM, which the model puts too low, and herpes in men with one lifetime partner, which it puts too high. For HIV and herpes among MSM the rise with partner count fits, and the level is a half to two thirds of observed. Inputs were corrected after seeing where an earlier version failed, so the tests are weaker than they look. Against eighteen figures from six studies it had not seen, the model as it then stood was within a factor of two of thirteen, and its HIV among MSM was far too low in one of them. One input was refitted afterwards: how fast heterosexual risk rises with partner count (§5).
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
MEASURES = [("any", "any infection"), ("any_ex_hpv", "any infection except HPV"), ("curable", "any curable infection")]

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

Figure 1.1 gives the chance of acquiring at least one infection in a year, for people with a given number of new partners. The top row counts all nine infections and the bottom row leaves HPV out.

What a new partner is differs by population. For MSM the count is of one-time partners, and the solid lines include the casual partners, seen more than once, that men with that many one-time partners usually have: about one for every two men with few one-time partners, more than two each for men with fifty or more (appendix Table A1.1). The dashed line is one-time partners alone. For heterosexual people and WSW the count is every new partner in the year of someone who is dating, and the more partners someone has, the fewer encounters they have with each. Nobody here has a main or settled partner.

Each line is what the person does themselves:

- **No routine testing**: condoms at the survey rate, care only when symptomatic. (A yearly test does not change acquisition, so that line would sit on this one.)
- **Quarterly testing, no condoms**: PrEP-style care, with oral PrEP at typical adherence.
- **Quarterly testing and doxyPEP**, no condoms.

**What it shows.** People with twenty new partners a year have about twice the risk of any infection except HPV of people with two: 1.8 times for MSM in quarterly care and 2.4–2.5 for heterosexual women and men (Table 1.1). At five partners that risk is about 41% a year for MSM in quarterly care, 18% with doxyPEP as well, and 36–41% for heterosexual men and women with no routine testing. Nearly all of it is curable.

**For MSM, about half of the risk comes from casual partners.** With five one-time partners a year and nobody seen twice the figure is 20%, not 41% (the dashed line). Some men also have a main partner. With the number of main partners usual at that count, about one for every two men, it is 57% (Table 1.1, last MSM rows). That figure takes those main partners to have other partners of their own, which is how the survey found the average, and does not describe an exclusive couple.

**How to read the left end.** The level at one partner is far above what the inputs alone give for a single new partnership (the strategy notebook's simple calculation, its Table 8.1), for three reasons. An MSM with one one-time partner a year often has a casual partner as well. A heterosexual person with one new partner a year has sex with them about 50 times on average. And to reproduce survey prevalence the model multiplies the rate of acquiring most infections (§6), which stands in for whatever it leaves out. Read the curves as "people like this get infected this often", not as the cost of one more partner.

For WSW every input that sets transmission between women is an assumption, the number of encounters is taken from heterosexual people, and no cohort checks the result: about 16% a year for any infection except HPV at five partners, and 2.2 times as much at twenty partners as at two.
''')

code(r'''
NS = np.array([1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 75, 100])
LINES = [("unscreened", SLOTS[0], "no routine testing, condoms at survey rate"), ("quarterly", SLOTS[1], "quarterly testing, no condoms"),
         ("quarterly_doxy", SLOTS[2], "quarterly testing + doxyPEP, no condoms")]
ALONE = "quarterly"     # for MSM, this line is also drawn without ongoing partners (dashed)
curve, alone, with_main = {}, {}, {}
fig, axes = plt.subplots(2, NP, figsize=(4.5 * NP, 7.6), sharey=True, sharex=True)
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    for own, color, label in LINES:
        curve[(system, s, own)] = [eq.annual_risk(s, n, own, **YOU[system]) for n in NS]
    if YOU[system]:
        alone[(system, s)] = [eq.annual_risk(s, n, ALONE) for n in NS]
        with_main[(system, s)] = [eq.annual_risk(s, n, ALONE, **WITH_MAIN) for n in NS]
for row_axes, (key, name) in zip(axes, MEASURES[:2]):
    for ax, (system, s) in zip(row_axes, panels):
        for own, color, label in LINES:
            r = np.stack([c[key] for c in curve[(system, s, own)]])
            ax.fill_between(NS, 100 * np.quantile(r, 0.05, axis=1), 100 * np.quantile(r, 0.95, axis=1), color=color, alpha=0.13, lw=0)
            ax.plot(NS, 100 * np.median(r, axis=1), color=color, lw=2, label=label)
        if (system, s) in alone:
            r = np.stack([c[key] for c in alone[(system, s)]])
            ax.plot(NS, 100 * np.median(r, axis=1), color=dict((o, c) for o, c, _ in LINES)[ALONE], lw=1.6, ls="--",
                    label="… quarterly testing, one-time partners only (no casual partners)")
        ax.set_xscale("log"); ax.set_xticks([1, 3, 10, 30, 100], ["1", "3", "10", "30", "100"])
        ax.set_title(f"{SIDE[(system, s)]}: {name}", loc="left", fontsize=10); ax.set_ylim(0, 100)
    row_axes[0].set_ylabel("chance in a year, %")
for ax, (system, s) in zip(axes[-1], panels):
    ax.set_xlabel(("one-time partners" if system == "msm" else "new partners") + " per year (log scale)")
h, l = axes[0][0].get_legend_handles_labels()
fig.legend(h, l, frameon=False, fontsize=8.5, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.06))
fig.suptitle(f"Figure 1.1. Annual risk of acquiring at least one infection, by number of new partners, {ERA}: median and 90% interval. "
             "MSM: with the ongoing casual partners usual at that number", x=0.01, ha="left")
plt.tight_layout(); plt.show()

at = lambda system, s, own, n: curve[(system, s, own)][list(NS).index(n)]
rows = []
for (system, s) in panels:
    for own, _, label in LINES:
        for key, name in MEASURES:
            row = {"who": SIDE[(system, s)], "what they do": label, "chance of": name}
            for n in (1, 2, 5, 15, 50):
                row[f"{n} partner" + ("s" if n > 1 else "")] = mi(at(system, s, own, n)[key], pct=True, digits=0)
            row["20 partners ÷ 2 partners"] = mi(at(system, s, own, 20)[key] / at(system, s, own, 2)[key])
            rows.append(row)
    if (system, s) in alone:
        for other, what in ((alone, "one-time partners only"), (with_main, "with main partners as well")):
            for key, name in MEASURES:
                a_ = lambda n: other[(system, s)][list(NS).index(n)][key]
                rows.append({"who": SIDE[(system, s)], "what they do": dict((o, l) for o, _, l in LINES)[ALONE] + "; " + what, "chance of": name,
                             **{f"{n} partner" + ("s" if n > 1 else ""): mi(a_(n), pct=True, digits=0) for n in (1, 2, 5, 15, 50)},
                             "20 partners ÷ 2 partners": mi(a_(20) / a_(2))})
display(pd.DataFrame(rows).set_index(["who", "what they do", "chance of"]).style.set_caption(
    f"Table 1.1. Chance of acquiring at least one infection in a year, by number of new partners a year, {ERA}: median (90% interval). Last column: "
    "paired ratio of 20 partners to 2. MSM: new partners are one-time partners, and the person also has the ongoing casual partners usual for men with "
    "that many. The last MSM rows leave those out, or add the main partners usual for such men. For HPV, HSV-2, HIV and hepatitis B the person is assumed not to carry the infection already."))

rows = []
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    r = at(system, s, OWN[(system, s)], 5)
    rows.append({"who": SIDE[(system, s)], "what they do": BEH[OWN[(system, s)]], **{PATHOGEN_LABELS[k]: mi(r[k], pct=True, digits=1) for k in eq.pathogens},
                 **{name: mi(r[key], pct=True, digits=0) for key, name in MEASURES}})
t62 = pd.DataFrame(rows).fillna("not modelled").set_index(["who", "what they do"])
tail = [name for _, name in MEASURES]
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
**Which infections, and how much harm** (Figures 1.2, 1.3). Gonorrhea, HPV and chlamydia are the commonest for MSM; HPV, trichomoniasis and chlamydia for heterosexual people. Weighted by quality-adjusted life years (QALYs) lost per infection, the order changes: HIV is 52–70% of the harm for MSM and syphilis 13–31%, and chlamydia is about two thirds of the harm for women without doxyPEP (Table 1.3).
''')

code(r'''
# Figure 1.2: annual risk by infection at 5 new partners a year (Table 1.2)
fig, axes = plt.subplots(1, NP, figsize=(4.5 * NP, 5.2))
for ax, (system, s) in zip(axes, panels):
    eq = eqs[(system, ERA)]
    r = at(system, s, OWN[(system, s)], 5)
    order = sorted(eq.pathogens, key=lambda k: -np.median(r[k]))
    items = [(PATHOGEN_LABELS[k], r[k], PATHOGEN_COLORS[k], False) for k in order]
    items += [(name[0].upper() + name[1:], r[key], INK_2, True) for key, name in MEASURES]
    ci_rows(ax, items, pct=True, ref=None)
    ax.set_title(f"{SIDE[(system, s)]}, {low1(BEH[OWN[(system, s)]])}", fontsize=10)
    ax.set_xlabel("chance of acquiring it in a year (log scale)")
fig.suptitle(f"Figure 1.2. Annual risk by infection at 5 new partners a year, {ERA}: median and 90% interval. Hollow: combined measures", x=0.01, ha="left")
plt.tight_layout(); plt.show()
display(table_1_2)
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
display(table_1_3)
''')

md(r'''
## 2. Who your partners are

Here the person is held fixed, at five new partners a year, and their partners are changed. For MSM these are five one-time partners, and casual partners are left out of this section. Each row of Figure 2.1 replaces *all* their partners with one kind and gives the ratio of expected infections (HPV left out) to the usual mix.

- **Their partner count.** For heterosexual people, partners who themselves have at most one partner a year carry about a quarter of the usual risk (0.23 for women, 0.27 for men), partners with five to nine about 1.5–1.7 times, and partners with ten or more about 1.9–2.1 times. The rise flattens at the top because such partners see each person only a few times. For MSM the range is 0.67 for partners with at most one one-time partner a year to 2.1 for partners with fifty or more. For WSW it is 0.59 for partners with at most one female partner a year, and about 1 for the rest.
- **Their routine** (MSM). Partners in quarterly care: 0.69. With doxyPEP as well: 0.31. With no routine testing: 1.30. Measured in QALYs the spread is wider, because undiagnosed HIV sits with partners who do not test.
- **Their last negative test.** A week ago: 0.25 for MSM, and 0.44–0.51 for heterosexual people and WSW. Ninety days ago: 0.69–0.81. A year ago: 0.92–0.98. This is the model's version of "we both got tested first". The test is a routine panel (chlamydia, gonorrhea, syphilis, HIV); it clears what it finds, and afterwards the partner drifts back towards their group's usual prevalence. **A routine panel usually leaves trichomoniasis out**: it is on the panel for about a third of the women who test and a fifth of the men (an input, from US insurance claims), so for most partners a negative result says nothing about the commonest curable infection among heterosexual people. That is why a recent test is worth less to them than to MSM, who do not pass trichomoniasis on in the model. A partner who asked for the trichomoniasis test as well would be worth more than this.

A test does not cover HPV or HSV-2. With every partner tested a week ago, the chance of *any* infection is still about 37% a year for MSM (from five one-time partners) and 47–48% for heterosexual people (Table 2.1).
''')

code(r'''
DAYS = [7, 30, 90, 365]
who_rows, ratios = [], {}
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    own, s2 = OWN[(system, s)], eq.st.partner[s]
    base = eq.annual_risk(s, 5, own)
    variants = [("partner's own partner count", f"{CLASS[system][c]} {CLASS_UNIT[system]}", dict(partner_class=c)) for c in eq.st.classes]
    variants += [("partner's routine", BEH[b], dict(partner_behaviour=b)) for b in eq.st.behaviours[s2]]
    variants += [("partner's last negative test", f"{d} days ago", dict(days_since_test=d)) for d in DAYS]
    for group, label, kw in variants:
        r = eq.annual_risk(s, 5, own, **kw)
        ratio = r["infections_ex_hpv"] / base["infections_ex_hpv"]
        ratios[(system, s, group, label)] = ratio
        who_rows.append({"you": f"{SIDE[(system, s)]}, 5 partners a year, {low1(BEH[own])}", "what varies": group, "all your partners are": label,
                         "chance of ≥1 infection": mi(r["any"], pct=True, digits=0), "… except HPV": mi(r["any_ex_hpv"], pct=True, digits=0),
                         "expected infections except HPV ÷ usual mix": mi(ratio),
                         "expected curable infections ÷ usual mix": mi(r["infections_curable"] / base["infections_curable"]),
                         "QALYs lost ÷ usual mix": mi(r["qaly"] / base["qaly"])})
    who_rows.append({"you": f"{SIDE[(system, s)]}, 5 partners a year, {low1(BEH[own])}", "what varies": "(reference)", "all your partners are": "the usual mix",
                     "chance of ≥1 infection": mi(base["any"], pct=True, digits=0), "… except HPV": mi(base["any_ex_hpv"], pct=True, digits=0),
                     "expected infections except HPV ÷ usual mix": "1", "expected curable infections ÷ usual mix": "1", "QALYs lost ÷ usual mix": "1"})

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
    ax.set_xscale("log"); ax.set_xticks([0.1, 0.25, 0.5, 1, 2, 4], ["0.1", "0.25", "0.5", "1", "2", "4"])
    ax.set_title(SIDE[(system, s)], loc="left"); ax.set_xlabel("expected infections except HPV ÷ usual mix (log scale)")
handles = [plt.Line2D([], [], color=c, marker="o", lw=2, label=g) for g, c in GROUP_COLOR.items()]
fig.legend(handles=handles, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.04))
fig.suptitle(f"Figure 2.1. Relative risk by kind of partner, {ERA} (you: 5 new partners a year): median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()
display(pd.DataFrame(who_rows).set_index(["you", "what varies", "all your partners are"]).style.set_caption(
    f"Table 2.1. Risk by kind of partner, {ERA}: median (90% interval); ratios are paired on the same draws. A partner's test date changes "
    "nothing for HPV, HSV-2 and hepatitis B, which a routine test does not cover, and little for trichomoniasis, which most routine tests leave out."))
''')

md(r'''
## 3. New partners, ongoing partners and closed groups

Three kinds of exposure for the same person (Figure 3.1). Risk here is the chance of acquiring at least one of the infections from that one source.

- **Five new partners a year** from the usual mix (§1; for MSM, five one-time partners and nobody seen twice).
- **One ongoing partner who has other partners**, with sex about weekly (an assumption). Each curable infection the partner picks up elsewhere can be passed on before it is found or clears. For the lasting infections the figure is the first year together: the partner may already carry the infection without knowing, or acquire it during the year. This is one partner of a stated kind, worked out on its own; the casual partners in §1 are the usual mix for a man's activity class, at the rates of sex the ARTnet survey found.
- **One member of a closed group**, where nobody has outside partners. Only an infection they brought in can reach you, and if they tested negative on joining, only what the test missed.

**What it shows.** For MSM in quarterly care, one ongoing partner who has 5–9 one-time partners a year and does not test gives about 28% a year for a curable infection, more than the 20% from five one-time partners. For heterosexual people the same comparison gives 20–30% against 36–40%. For HSV-2, HIV or hepatitis B, one ongoing partner carries far more risk for MSM in the first year than five one-time partners (3.7% against 0.2%), because repeated sex with someone who carries an infection passes it on far more surely. For heterosexual people the two are the same (1.2% against 1.2% for women). A closed-group member gives MSM 5.4% once for a curable infection if untested and 0.5% if tested on joining. For heterosexual people the test on joining does less, because it usually does not look for trichomoniasis: it takes a woman's risk from a male member from 7.5% to 1.2%, and a man's from a female member from 16% to 5.3%. The test removes almost none of the HPV and HSV-2 risk: the routine panel has no test for them.
''')

code(r'''
def any_of(ps):
    return 1 - np.prod([1 - p for p in ps], axis=0)

rows, src = [], {}
for (system, s), partner_types in [(("msm", "men"), [("p0_1", "unscreened"), ("p5_9", "unscreened"), ("p5_9", "quarterly"), ("p20_49", "unscreened"), ("p20_49", "quarterly"), ("p20_49", "quarterly_doxy")]),
                                   (("het", "women"), [("p0_1", "unscreened"), ("p2", "unscreened"), ("p2", "annual"), ("p5_9", "unscreened"), ("p5_9", "annual")]),
                                   (("het", "men"), [("p0_1", "unscreened"), ("p2", "unscreened"), ("p2", "annual"), ("p5_9", "unscreened"), ("p5_9", "annual")]),
                                   (("wsw", "women"), [("p0_1", "unscreened"), ("p2", "unscreened"), ("p2", "annual"), ("p5_9", "unscreened"), ("p5_9", "annual")])]:
    eq = eqs[(system, ERA)]
    own = OWN[(system, s)]
    you = f"{SIDE[(system, s)]}, {low1(BEH[own])}"
    cur = [k for k in eq.pathogens if k in CURABLE]
    rest = [k for k in eq.pathogens if k not in CURABLE and "hpv" not in k]
    hpv = [k for k in eq.pathogens if "hpv" in k]
    COLS = [("≥1 curable infection", cur), ("≥1 of HSV-2, HIV, hepatitis B", rest), ("≥1 HPV infection", hpv)]
    out = src[(system, s)] = []
    def add(source, partner, kind, period, short, values):
        rows.append({"you": you, "source": source, "partner": partner, **{name: mi(v, pct=True, digits=1) for name, v in values.items()}, "period": period})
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
fig, axes = plt.subplots(NP, 3, figsize=(15, 4.2 * NP), sharex=True, gridspec_kw={"height_ratios": [len(src[p]) for p in panels]})
for row_axes, (system, s) in zip(axes, panels):
    for j, (ax, (name, _)) in enumerate(zip(row_axes, COLS)):
        ci_rows(ax, [(short, v[name], *KIND[kind]) for short, kind, v in src[(system, s)]], pct=True, ref=None, fontsize=8)
        if j:
            ax.set_yticklabels([])
        else:
            ax.set_ylabel(f"{SIDE[(system, s)]}, {low1(BEH[OWN[(system, s)]])}", fontsize=10)
        if (system, s) == panels[0]:
            ax.set_title(name, fontsize=10)
        ax.set_xticks([1e-3, 1e-2, 0.1, 1], ["0.1%", "1%", "10%", "100%"])
for ax in axes[-1]:
    ax.set_xlabel("chance (log scale)")
dot_legend([("5 new partners a year (per year)", *KIND["new"]), ("one ongoing partner (per year; lasting infections: first year)", *KIND["ongoing"]),
            ("closed group member, not tested on joining (once)", *KIND["closed"]), ("… tested negative on joining", *KIND["closed, tested"])],
           fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.04))
fig.suptitle(f"Figure 3.1. New partners, one ongoing partner and a closed group, {ERA}: median and 90% interval (Table 3.1)", x=0.01, ha="left")
plt.tight_layout(rect=(0, 0, 1, 0.985)); plt.show()
display(pd.DataFrame(rows).set_index(["you", "source", "partner"]).style.set_caption(
    f"Table 3.1. New, ongoing and closed-group exposure, {ERA}: median (90% interval). Partner classes are their new partners a year (MSM) or partners in the "
    "last 12 months (heterosexual; WSW: female partners). The vaccine columns use the era's cohort coverage for 'you'. The test on joining is a routine one: "
    "chlamydia, gonorrhea, syphilis and HIV, and trichomoniasis only for the share of people whose panel includes it."))
''')

md(r'''
## 4. Why risk rises so slowly

**Who has how many partners** (Figure 4.1). Most people have few new partners in a year, and a small group has many. If every partnership counted equally, that small group would supply most of everyone's partners.

**It does not work out that way** (Figure 4.2). In PrEPX, a cohort of 2,981 MSM on PrEP in Melbourne, men with more than 50 casual partners in six months had 2.5 times the hazard of an STI diagnosis of men with 1–5. If each partner added the same exposure, the model would give about 10 times. So the model has a parameter for this, the exposure elasticity γ: someone with *N* new partners a year has the exposure of *N*^γ partnerships. It has one value for each kind of partner count. For MSM it is fitted to the PrEPX hazard ratios (γ = 0.3, range 0.1–0.5). For heterosexual people it is fitted to the ratio of chlamydia prevalence between partner bands in three national surveys (γ = 0.59, range 0.48–0.73), and WSW take the same value. How do the data sets used in neither fit compare (appendix Table A2.2, Figure A2.1)?

- Chlamydia incidence by new partners in two small cohorts of young women prefers the heterosexual value (0.60). Herpes by *lifetime* partners in a US survey prefers a slightly lower one (0.52), and HPV among women in a British survey a higher one (0.78).
- Among MSM, HIV incidence in the EXPLORE cohort prefers a higher value than the one used (0.56) and herpes incidence in the same cohort a lower one (0.16). In the Health in Men cohort, risk rises more slowly with partner count than the model can reproduce at any γ.

**Three likely reasons are already in the model, and γ is still needed.** People with many partners have fewer encounters with each: for heterosexual people and WSW the number follows a US survey, and MSM have one encounter per one-time partner. Some people with few new partners still have ongoing ones: MSM hold main and casual partners by activity class. And a partner count describes a year, not a person: heterosexual people and WSW change activity class about once every two years in the model and take their infections with them, so prevalence is flatter across partner counts than the risk of acquiring an infection is. The third accounts for part of the heterosexual γ (without it the surveys prefer 0.45); the first two change the best-fitting values little (appendix Table A2.4, Figure A2.2).

**How often people change class matters for §1, and rests on one study.** The rate comes from a birth cohort of New Zealanders followed from age 18 to 26, in which most people with five or more partners in a year were no longer in that group three to five years later. The surveys fit about equally well with less movement and a lower γ, or more movement and a higher one. Those versions disagree on how fast risk rises with partner count: a woman with twenty partners a year expects 1.6 times the infections of a woman with two if nobody changes class, 2.65 times in the model as used, and 5.7 times if people change twice a year (appendix Table A2.5, Figure A2.3).

**What γ is not.** It is a pattern between people, with no mechanism behind it. The candidates left are less of the riskiest sex with each partner and partner counts reported with error. If you add partners and change nothing else, your own risk may rise faster than these curves.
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
ax.set_ylabel("hazard of an STI diagnosis relative to men with 1–5 partners in 6 months (log scale)")
ax.set_title("Figure 4.2. More partners, but nowhere near proportionally more infections", loc="left")
ax.legend(frameon=False, loc="upper left")
plt.show()
''')

md(r'''
## 5. How far to trust this

Figure 5.1 sets the model beside every published figure it can be compared with, and Table 5.1 counts how close it comes. Only figures the model was **not** fitted to count as tests: incidence by body site in four cohorts of MSM, diagnoses and prevalence in two US surveys of MSM, the ratio of HPV prevalence between partner bands in a British survey, the ratio of trichomoniasis prevalence between partner bands in a US survey, the ratio of chlamydia incidence between women by new partners in two cohorts, herpes by lifetime partners in a US survey, and HIV and herpes incidence in a fifth cohort of MSM. The appendix has every row (Table A4.1).

- **52 of the 58 tests are within a factor of two**, and the model's interval overlaps the observed one in 55 of the 58. That is a weak test where the intervals are wide, as they are for single partner bands.
- **The six misses are three problems.** Two are in one cohort of MSM, Health in Men (Sydney, 2001–07; appendix Table A4.1), where most diagnoses were reported by the men themselves between study visits.
  - *Urethral chlamydia* is at 0.41–0.61 of observed, under half in three of five partner bands. This is the surprising one. Chance does not explain it: each band's interval reaches the model's, some only just, but all five are low. The likeliest reason is that some of the men's reports were not laboratory-confirmed chlamydia: in the cohort where every diagnosis is a laboratory result (PrEPX), the model is level with it. Infections that clear by themselves in six weeks would also close the gap, but would put PrEPX at nearly twice observed (appendix Table A5.6).
  - *Rectal gonorrhea* is under a third in two of five bands. The model has enough infections but finds too few, because it has no testing between the yearly visits except for symptoms.
- **The third is herpes in people with one lifetime partner.** In NHANES 2005–08 they have about a quarter of the herpes of people with 2–4 lifetime partners; in the model they have more than half of it. For men that is 2.4 times the observed ratio, the miss; for women it is 2.0 times, just inside. The other four ratios, up to ten or more lifetime partners, are close (0.98–1.3 of observed). The level is somewhat low: people with two or more lifetime partners have 0.64–0.90 of the herpes the survey found. The comparison assumes 15 years of sex at a steady rate, because the model does not track lifetime partners, and people with one lifetime partner are the ones that assumption suits least. Counting every partner in full for herpes passes no more tests overall and fits the six ratios far worse as a set (appendix Tables A5.2 and A2.1, at γ = 1), so the model does not.
- **HIV and herpes among MSM have one check**, the EXPLORE cohort (six US cities, 1999–2003). How fast incidence rises with partner count is within a factor of two for both (0.61–0.89 of observed for HIV, 1.3 for herpes). The level is low: 0.56 of the observed incidence for HIV and 0.67 for herpes. The HIV interval does not reach the observed one.
- **Three passes come from a change made for the purpose.** Urethral chlamydia among MSM has the duration measured at their other sites, in place of a value for men in general. The one study that has measured it directly followed nine infections, too few to settle it, and the change was made knowing it would bring the model's urethral chlamydia in PrEPX from about half of observed to level with it (appendix §A5, Table A5.1).
- **The other eight heterosexual tests pass**: four HPV ratios in the British survey, three incidence ratios in the two cohorts of young women (0.63–1.3 of observed), and the ratio of trichomoniasis prevalence between partner bands in NHANES 2013–2016 (1.06). The cohorts are small, 47 and 42 infections, and they are the only heterosexual data on incidence. The trichomoniasis ratio is the only check on how that infection rises with partner count, and the only one that was not available when the model was built; three studies that counted new infections instead are too flawed to use (appendix §A4).
- **Men who test carry more infection than men who do not** in the model (1.1–1.3 times); a US survey found slightly less (0.7–1.0; appendix Table A4.1). Who tests, by partner count, is assumed.
- **The tests ask for little of the model's structure.** Without people changing activity class the model passes 47 of the 58, with standard new partnerships in every population 49, without any of the three additions 51, and without ongoing partners 53, one more than the model as used (appendix Table A5.5). Giving heterosexual people who date the established partners the survey finds lowers it to 50. Ongoing partners and the encounter rules are in the model because the surveys they come from say that is what a partner count measures.
- **The fit above is not a fair test.** An earlier version was several-fold off for syphilis and for many of these figures. The inputs were then corrected, each from a published measurement, but which inputs to revisit was guided by where the model failed (appendix §A5).
- **On studies it had not seen, the model did worse: 13 of 18 within a factor of two**, with 16 of 18 intervals overlapping (appendix §A8, Table A8.2 and Figure A8.1). The model was frozen, then six studies were chosen by their design and compared with it. The figures in this list are for the model as frozen.
  - HPV by number of partners in two US surveys fits (0.84–1.03 of the observed ratios).
  - Chlamydia rises faster with partners than the model's in an earlier British survey and an English cohort of young women (six ratios at 0.23–0.69 of observed, two misses).
  - HIV in an Atlanta cohort of MSM is the worst miss: the model has 0.18 of the observed incidence.
  - Chlamydia and gonorrhea in two cohorts of MSM are close at the rectum and throat (1.1–1.5) and too high at the urethra (1.8 in Atlanta; 2.5 and 4.1 in an Amsterdam cohort of people starting PrEP, both misses). The urethra is where the model was already weakest, in the other direction.
  - One input was changed afterwards, by rules written before the change: the heterosexual γ was refitted with the earlier British survey added to the two it was fitted to (0.53 to 0.59; §4). With it the six chlamydia ratios are at 0.32–0.90 of observed, still all low, and the three HPV ratios at 0.92–1.16 (appendix Table A8.3). Those are no longer tests: the model has now seen them.
- **Nothing checks hepatitis B**, the heterosexual level (which can only be compared with another model), or any WSW result. The heterosexual surveys' chlamydia ratios set γ, so they no longer test anything.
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
plt.show()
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
## 6. Limitations that matter most

The full list, grouped, is in [docs/network_model.md](docs/network_model.md), with the open questions.

- **The exposure elasticity has no mechanism** (§4). It describes differences between people. It was fitted on curable infections and is applied to the others too. The mechanisms in the model do not account for it among MSM, and for heterosexual people only in part.
- **How often people change activity class rests on one birth cohort** (about once every two years, range 0.3–0.8 a year, for heterosexual people and WSW; none for MSM). It trades off against γ, and the two together set how fast heterosexual risk rises with partner count (§4).
- **The calibration multiplier has no clean reading.** To reproduce survey prevalence the model multiplies the acquisition rate of the curable infections by about 4–9 for heterosexual people and 2–16 for MSM, and by very different amounts at different body sites (for MSM about 2–6 at the urethra and 19–37 at the rectum) (appendix §A3). That is why the levels here are above the simple calculation's. Much of it goes with the exposure elasticity, and little with how careful the model assumes people are (appendix Table A3.5). HPV needs about 4–6 for heterosexual people and 4–9 for MSM (25 for the vaccine types at the rectum): its transmission per act comes from one study of couples and one of teenage men, and at those values new partnerships alone do not keep it as common as surveys find. Infections the model does not solve within a population (hepatitis B; HIV among heterosexual people; chlamydia, gonorrhea, syphilis and HIV among WSW) borrow the average multiplier of those it does, so their risk depends on it.
- **For heterosexual gonorrhea and trichomoniasis the multiplier is large** (about 7 and 9). With most new partners seen a few times and settled couples exclusive, the inputs alone would not keep these infections going. Giving some people an established partner as well halves the gap for women (appendix Table A2.4). So something is missing here, and overlapping relationships are one candidate.
- **Herpes among heterosexual people has one check**, by lifetime partners, and the model gives people with one lifetime partner too much of it (§5).
- **Trichomoniasis rests on thin inputs.** It is the commonest curable infection here for heterosexual people. How long it lasts comes from a few small studies, its chance of passing per act is worked out from two studies of couples, and no cohort checks its level.
- **Encounters and ongoing partners rest on one survey each.** Encounters with a new partner come from the US National Survey of Family Growth, which asks about each person's three most recent partners, so it says little about people with more than about seven a year; WSW are assumed to be the same. The number of ongoing partners by activity class is derived from summary tables of one online survey of US MSM. An ongoing partner passes on only what he catches from his one-time partners: chains through other ongoing partners are left out.
- **Settled couples are exclusive here.** In the same US survey, 16–17% of people with two partners in the year and 32% of those with three or four had sex with an established partner for three months or more after a new one began, though few were living with them (appendix Table A1.2). Leaving that out is a choice, made so that affairs and overlapping relationships can be modelled properly later.
- **Levels were made to fit by correcting inputs after seeing the misfit** (§5), and the syphilis level for MSM rests on diagnoses men reported themselves.
- **No cohort checks the heterosexual level, hepatitis B or WSW**, and the one that checks HIV and herpes among MSM finds the model's level low. For WSW every input that sets transmission is an assumption.
- **MSM do not change group.** HSV-2 or HIV acquired in a busy period stays for life, so the model's gradient of those infections by current one-time partner count is probably too steep for MSM.
- **The populations sit near the point where an infection can only just sustain itself.** Small changes in transmission move prevalence more than tenfold (appendix §A7), so community-level predictions from this model would be fragile.
- **No age, geography or ethnicity**, and most behaviour by partner count (who tests, who uses PrEP or doxyPEP) is assumed.
''')


def main():
    nb.main(__doc__, timeout=1800)


if __name__ == "__main__":
    main()
