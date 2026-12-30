"""Generate scenarios.ipynb, the scenario model's results, from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_scenario_notebook.py              # write scenarios.ipynb without outputs
    .venv/bin/python scripts/make_scenario_notebook.py --execute    # ... and execute it in place
    .venv/bin/python scripts/make_scenario_notebook.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_scenario_notebook.py --quick      # check a change: scenarios.quick.ipynb, 300 draws

SAFER_NET_DRAWS sets the draw count for any run; the committed notebook uses the default (4,000).

This notebook holds the results a reader needs. The analysis behind them is in scenarios_appendix.ipynb
(make_scenario_appendix.py), which reuses SETUP, RUN and NOTIFY below so that both run the same model on the same draws.
The rules for reading the results were fixed before any of them existed: docs/scenario_model.md, "Rules fixed before
the numbers". The scenarios are safer-dataset/data/scenarios.yaml.

The "Summary" cell and each section's text are hand-written from the notebook's own outputs: update them here when
results move.
"""

from __future__ import annotations

from nbgen import Notebook

nb = Notebook("scenarios.ipynb")
md, code = nb.md, nb.code

md(r'''
# The New Safer Sex: the scenario model

*How risk compares between situations: dating, a couple, several ongoing partners, a new partner.*

This model takes a **scenario**, which is one described situation: you, the people you are with, and the people they are with. It works out how many infections you can expect to catch in a year, over nine infections, and compares that with another scenario. Partners who are not described come from the 2026 populations of the [network model](network.ipynb).

It covers men who have sex with men (MSM), women with male partners, men with female partners, and women who have sex with women (WSW).

> **What this model can and cannot tell you**
>
> Use it for:
> - which of two scenarios carries more risk, and roughly by how much;
> - which infections a change affects, and which it leaves alone;
> - where the model cannot say. It answers every question by two calculations, and says so when they disagree.
>
> Do not use it for:
> - your own chance of infection. Every result here is a comparison between two scenarios;
> - how often you would be infected. The count takes each infection once, on its way to you. It leaves out what a couple or group passes back and forth, and where nobody tests that can be much more (§2, §8);
> - what happens to one person who adds partners. In the network model, risk rises more slowly than the number of partners. That is a pattern seen between people, and its cause is not known (§9);
> - proof about groups. We know of no study that measures risk in a group of several ongoing partners.
>
> The model was compared once with studies of couples. What it said about treating a partner was the part least supported (§9), so results on testing, treating or notifying a partner probably promise too much.

> **Two infections are counted separately: HPV and trichomoniasis**
>
> The **main count** is any infection except these two, and they are shown beside it. Both are common, usually cause no symptoms and are rarely looked for, and health services mostly step in after infection. That describes how they are treated today. It doesn't mean they don't matter. For MSM the model leaves trichomoniasis out.

*Elsewhere:* the [appendix](scenarios_appendix.ipynb) has the analysis behind this notebook. [docs/scenario_model.md](docs/scenario_model.md) has the rules for reading the results, written down before any result existed, and what was changed since.

## Summary (dataset v0.53, default seed)

Figures in brackets are 90% intervals. "Between ... and ..." gives the lowest and highest middle estimate over the four groups of people above, or over three in finding 6, which has no figures for WSW; the tables cited have the intervals. "Dating" is someone with the usual number of new partners a year: five for MSM and two for everyone else (Table 1.1).

1. **After some years, a couple who have nobody else have far less risk than someone dating.** After ten years it is between 0.0053 and 0.086 times (Table 2.2), although both start with what they caught before they met. For a couple who have just met, with every infection counted, the model can't say, except for MSM, where both calculations put the risk lower (Table 6.1). One of the two does so only because of adjustments that fit the network model to surveys (§6).
2. **Whose outside partners they are matters, and how much depends on who you are.** Two that your partner has, and you don't know about, bring 0.33 (0.23–0.45) times what two of your own bring among MSM, and 0.73 (0.66–0.79) times among WSW. For women with male partners the same direction is likely, and for men with female partners no clear difference is established (Table 2.1).
3. **Two ongoing partners who see other people probably bring more risk than dating, and three do, except for MSM.** With three, and nobody testing, women with male partners can expect 1.6 (1.2–2.1) times the infections of someone dating, and men with female partners 2.5 (1.9–3.3) times (Table 3.3). For MSM the ratio is below dating, mainly because the man they are compared with also has casual partners. Don't rely on the size. It depends on how many others each partner sees, and if that is few, the model can't say for women with male partners (Figure 3.2, appendix Table A2.3). No data check it.
4. **When everyone in such a group tests, infections fall. With doxyPEP they fall further, and notifying each other shortens them.** With two such partners, testing every three months brings the main count down to between 0.50 and 0.64 times what it is when nobody tests, and with doxyPEP as well to between 0.20 and 0.38 times. Neither changes HPV (Table 3.3). Notifying partners, as people usually do it, hardly changes the main count (Table 7.2). It takes away between about a quarter and a half of the days infected that are left (Table 7.1), and studies of couples suggest that this is too much (§9).
5. **A new partner's negative test is worth more if they stop seeing others.** If they go on, a test today leaves between 0.59 and 0.71 times the main count without it (Table 4.2). In a new couple with nobody else it leaves between 0.17 and 0.50 times (Table 6.1). It does nothing about HPV, herpes or hepatitis B (Figure 6.2).
6. **If your partner has HIV and it is suppressed, there is no HIV risk from this partner.** That is put into the model, from studies of couples, and is not a result. If they are on treatment and nobody knows whether it is suppressed, your HIV risk is between 23 (MSM) and 1,200 (men with female partners) times that of someone dating (Table 5.2), so it is worth finding out. If your partner has herpes, daily medicine brings your risk of catching it down to between 0.57 and 0.63 times, and condoms half the time to between 0.74 and 0.76 times (Table 5.1).
7. **About a quarter of the comparisons with dating have no answer.** The two calculations point in opposite directions in 21 of 86, all but one of them outside MSM (Table 9.2). The way risk is defined matters less often: it moves the answer by more than its uncertainty in 3 of 145 comparisons (Table 8.1). §9 sorts the results by how far they can be relied on.
''')

SETUP = r'''
import os, sys, pathlib, tempfile, time, resource
from dataclasses import replace
START = time.time()
sys.path.insert(0, str(pathlib.Path.cwd() / "lib"))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import yaml
from IPython.display import display

from safer import Dataset, analysis, plots
from safer.network import Network, NetOptions, solve_many
from safer.plots import PATHOGEN_LABELS, Interval
from safer.scenario import ScenarioRun, compare, load, reading_gap, solve_ahead, threshold
from safer.scenario.figures import interval, ratio_figure, readings_figure, variants_figure
from safer.scenario.run import ERA, HEADLINE, direction, verdict

plots.style()
pd.set_option("display.width", 220, "display.max_columns", 40, "display.max_colwidth", 200, "display.float_format", "{:.3g}".format)

QUICK = os.environ.get("SAFER_QUICK") == "1"              # --quick: fewer draws; never committed
N_DRAWS = int(os.environ.get("SAFER_NET_DRAWS", 300 if QUICK else 4000))
ds = Dataset.load()
nw = Network(ds, NetOptions(n_draws=N_DRAWS))             # the network notebook's own options, so its solved populations are the ones read
kept = os.environ.get("SAFER_SOLVE_CACHE")
systems = list(nw.net["systems"])
found = {s: bool(kept) and os.path.exists(os.path.join(kept, nw._solve_key(s, ERA, None) + ".pkl")) for s in systems}
eqs = dict(zip(systems, solve_many([(nw, s, ERA) for s in systems], shared=True)))
print(f"{N_DRAWS} draws; {ERA} populations: " + ", ".join(f"{s} {'read from the network model' if found[s] else 'solved'}" for s in systems)
      + f"; all converged: {all(e.converged for e in eqs.values())}")

PLACES = {"msm": "MSM", "het_women": "Women with male partners", "het_men": "Men with female partners", "wsw": "WSW"}
MAIN = "infections_ex_hpv_trich"                          # the main count: expected infections other than HPV and trichomoniasis
COUNTS = {MAIN: "any except HPV and trichomoniasis", "infections": "every infection", "infections_hsv2": "herpes", "infections_hiv": "HIV"}
# one name for each scenario, the same in every figure and table of both notebooks; the appendix's Table A1.3 has the full descriptions
REFERENCE = "dating"                                      # what a scenario is compared with, unless it names another
OURS, TWO_YEARS, THREE_OF_YOU = "A couple of ten years", "A couple of two years with nobody else", "Two ongoing partners who both see others; all three of you test every three months"
NAMES = {
    "dating_few": "Dating, few new partners",
    "dating": "Dating, the usual number of new partners",
    "dating_many": "Dating, many new partners",
    "couple_exclusive": f"{OURS}; neither of you has anyone else",
    "couple_yours_1": f"{OURS}; you have one outside partner a year",
    "couple_yours_2": f"{OURS}; you have two outside partners a year",
    "couple_yours_5": f"{OURS}; you have five outside partners a year",
    "couple_yours_2_casual": f"{OURS}; you have two outside partners a year, and casual partners",
    "couple_theirs_known_1": f"{OURS}; your partner has one outside partner a year, known about",
    "couple_theirs_known_2": f"{OURS}; your partner has two outside partners a year, known about",
    "couple_theirs_known_5": f"{OURS}; your partner has five outside partners a year, known about",
    "couple_theirs_affair_2": f"{OURS}; your partner has two outside partners a year, not known about",
    "couple_both_known_2": f"{OURS}; each of you has two outside partners a year, known about",
    "group_closed_untested": "Two new ongoing partners, nobody has anyone outside; nobody tested",
    "group_closed_tested": "Two new ongoing partners, nobody has anyone outside; both tested negative today",
    "group_open_1hop": "One ongoing partner, who sees others; nobody tests",
    "group_open_2hop": "One ongoing partner; the person who sees others is two steps away; nobody tests",
    "group_open_3hop": "One ongoing partner; the person who sees others is three steps away; nobody tests",
    "group_two_open": "Two ongoing partners who both see others; nobody tests",
    "group_three_open": "Three ongoing partners who all see others; nobody tests",
    "group_two_open_tests": THREE_OF_YOU,
    "group_two_open_tests_tell": f"{THREE_OF_YOU} and notify each other",
    "group_two_open_tests_doxy": f"{THREE_OF_YOU} and take doxyPEP",
    "newpartner_has_partner": "A new partner whose partner of ten years has two outside partners a year; those two don't test",
    "newpartner_untested": "A new partner who sees others, not tested",
    "newpartner_tested_0": "A new partner who sees others, tested negative today",
    "newpartner_tested_7": "A new partner who sees others, tested negative a week ago",
    "newpartner_tested_90": "A new partner who sees others, tested negative three months ago",
    "newpartner_tested_365": "A new partner who sees others, tested negative a year ago",
    "status_unknown": f"{TWO_YEARS}; whether your partner has herpes is not known",
    "status_hsv2": f"{TWO_YEARS}; your partner has herpes",
    "status_hsv2_suppressive": f"{TWO_YEARS}; your partner has herpes and takes daily medicine",
    "status_hsv2_condoms": f"{TWO_YEARS}; your partner has herpes; condoms half the time",
    "status_hsv2_suppressive_condoms": f"{TWO_YEARS}; your partner has herpes and takes daily medicine; condoms half the time",
    "status_hiv_unknown": f"{TWO_YEARS}; whether your partner has HIV is not known",
    "status_hiv_suppressed": f"{TWO_YEARS}; your partner has HIV, and treatment suppresses it",
    "status_hiv_on_treatment": f"{TWO_YEARS}; your partner has HIV, on treatment, not known whether suppressed",
    "status_hiv_on_treatment_prep": f"{TWO_YEARS}; your partner has HIV, on treatment, not known whether suppressed; you take PrEP",
    "newcouple_untested": "A new couple with nobody else from now on; your partner not tested",
    "newcouple_tested": "A new couple with nobody else from now on; your partner tested negative today",
    "couple_years": "A new couple with nobody else, two years on",
    "couple_long": "A new couple with nobody else, ten years on",
}
# the scenarios about notification: three more groups, and each group or couple when partners notify each other
NOTIFICATION = {
    "group_two_open_yearly": "Two ongoing partners who both see others; all three of you test once a year",
    "group_two_open_one_tests": "Two ongoing partners who both see others; only one of the two tests, every three months",
    "group_open_3hop_tests": "One ongoing partner; the person who sees others is three steps away; all four of you test every three months",
}
NOTIFICATION |= {f"{s}_{end}": f"{(NAMES | NOTIFICATION)[s]}; partners notify each other, {words}" for s in ("group_two_open_tests", *NOTIFICATION, "couple_theirs_known_2")
                 for end, words in (("notify_poor", "but seldom"), ("notify_usual", "as people usually do"), ("notify", "at once and always")) if (s, end) != ("group_two_open_tests", "notify")}
NAMES |= NOTIFICATION
# not in the figures and counts that go over every scenario: the reference, one couple whose ratio would mislead (section 5 says why), and notification, which has section 7
NOT_SHOWN = (REFERENCE, "status_hiv_on_treatment_prep", *NOTIFICATION)
'''
code(SETUP)

RUN = r'''
# Every scenario in every place, once, in both calculations. `results` has one row for each, and both notebooks read from it.
scenarios = load(ds)
assert set(NAMES) == {name.split("@")[0] for name in scenarios}
run = ScenarioRun(nw, scenarios)                               # the network calculation: every figure outside the simple column
solve_ahead([(run, name) for name in scenarios])               # in a few processes at once; the results are the same
# The simple calculation. What is read from it (the ratios, the verdict and the gap between the calculations) does not depend on which chain
# follows the whole group at once, so it uses the quicker one, with one state a person.
check = run.variant(calculation="simple", joint="lumped")
CHLAMYDIA_GONORRHEA_SYPHILIS = ("chlamydia", "gonorrhea", "syphilis")
HERPES_HIV_HBV = ("hsv2", "hiv", "hbv")
HPV = ("hpv9v", "hpv_other")


def total(which, scenario, infections):
    """expected infections a year (D,), over the infections named that the place has"""
    risk = which.risk(scenario)
    return sum(risk[f"infections_{k}"] for k in infections if f"infections_{k}" in risk)

def paired_ratio(x, y):
    """the median and 90% interval of x / y, taken draw by draw"""
    with np.errstate(divide="ignore", invalid="ignore"):
        return interval(np.divide(x, y))

def hazard(p):
    return -np.log1p(-p)                                       # a chance as a cumulative hazard, which does not level off near 1

NO_RISK = ("no HIV risk from this partner", "no risk")           # the verdict where a scenario has no risk at all: it stands in place of a ratio
def contradicts(headline, words):
    """whether a verdict names a direction the headline ratio does not have (or 'about the same' where it has one)"""
    if words in NO_RISK:
        return False
    fits = {"about the same": {"same"}, "cannot say": {"lower", "same", "higher"}, "not applicable": {"lower", "same", "higher"}}
    way = "lower" if "lower" in words else "higher"
    return direction(headline) not in fits.get(words, {way, "same"} if "about the same" in words else {way})

def statistics(c, which):
    return Interval(*(c[f"{which}_ratio_{q}"] for q in ("p05", "median", "p95")))

FLAGS = {"overlap": "several at once", "entry floored": "carries more"}
def row_of(name):
    """everything the tables and figures read of one scenario in one place, against the scenario it is compared with"""
    sc = scenarios[name]
    short, place = name.split("@")
    risk, head = run.risk(name), HEADLINE.get(sc.measure, sc.measure.removeprefix("infections_"))
    row = dict(scenario=short, place=place, family=sc.family, label=sc.label, measure=sc.measure, reference=sc.reference and sc.reference.split("@")[0],
               **{flag: [] for flag in FLAGS.values()})
    for flag in run.parts(name)["flags"]:
        what, k = flag.split(": ")
        row[FLAGS[what]].append(k)
    if sc.reference is not None:
        ref = sc.reference
        c, gap, limit = compare(run, name, ref, check=check), reading_gap(run, name), threshold(run, check, name)
        row.update(network=statistics(c, "network"), like=statistics(c, "network_like"), simple=statistics(c, "simple"), verdict=c["verdict"],
                   network_only=c["calculations"] == "network only", contradicts=contradicts(c["network_ratio_median"], c["verdict"]),
                   main=paired_ratio(risk[MAIN], run.risk(ref)[MAIN]), main_simple=paired_ratio(check.risk(name)[MAIN], check.risk(ref)[MAIN]),
                   hpv=paired_ratio(total(run, name, HPV), total(run, ref, HPV)),
                   trichomoniasis=paired_ratio(risk["infections_trichomoniasis"], run.risk(ref)["infections_trichomoniasis"]) if "trichomoniasis" in risk else None,
                   # the two readings, on the chance that goes with the scenario's count
                   reach=paired_ratio(hazard(risk[head]), hazard(run.risk(ref)[head])), first=paired_ratio(hazard(risk[f"fp_{head}"]), hazard(run.risk(ref)[f"fp_{head}"])),
                   hpv_reach=paired_ratio(hazard(risk["hpv"]), hazard(run.risk(ref)["hpv"])), hpv_first=paired_ratio(hazard(risk["fp_hpv"]), hazard(run.risk(ref)["fp_hpv"])),
                   E=gap["E"], E_lump=gap["E_lump"], **{key: limit[key] for key in ("W", "D", "T")}, over=c["verdict"] not in NO_RISK and not gap["E"] <= limit["T"])
    return row

def rows_for(wanted):
    return pd.DataFrame([row_of(name) for name in scenarios if wanted(name.split("@")[0])]).set_index(["scenario", "place"], drop=False)
results = rows_for(lambda s: s not in NOTIFICATION)               # the scenarios about notification have a section of their own
print(f"{results.scenario.nunique()} scenarios in up to four places, {len(results)} rows; {len(NOTIFICATION)} more, about notification, are in section 7")


def text(q):
    """an interval as text: median (5th to 95th percentile)"""
    if q is None or (not isinstance(q, tuple)):
        return "–"
    if np.isnan(q[1]):
        return "none"
    two = lambda v: f"{float(f'{v:.2g}'):,.10g}"                 # two significant digits, written out
    f = lambda v: ("0" if v == 0 else "<0.001" if v < 0.001 else f"{two(v / 1e9)} billion" if v >= 1e9 else f"{two(v / 1e6)} million" if v >= 1e6 else two(v) if v >= 1000
                   else f"{v:.0f}" if v >= 10 else f"{v:.2f}" if v >= 0.095 else f"{v:.2g}")
    return f"{f(q[1])} ({f(q[0])}–{f(q[2])})"

def marks(r):
    """the flags' marks for a figure: in brackets where HPV is the only infection that meets the condition"""
    out = [(sign if any(k not in HPV for k in r[flag]) else f"({sign})") for sign, flag in (("†", "several at once"), ("‡", "carries more")) if r[flag]]
    return " ".join(out)

LIKE = "MSM: the ratio the verdict uses"
def words_of(r):
    return r.verdict + ("*" if r.contradicts else "")

def network_text(r):
    return r.verdict if r.verdict in NO_RISK else text(r.network)

def like_text(r):
    return text(r.like) if r.place == "msm" and r.reference == REFERENCE else "the same"

def simple_text(r):
    return "the same" if r.verdict in NO_RISK else text(r.simple) + (", not used" if r.network_only else "")

def cell(short, place):
    """a row's cell of `ratio_figure`: a verdict that does not fit the ratio drawn is in grey"""
    if (short, place) not in results.index:
        return None
    r = results.loc[(short, place)]
    if r.verdict in NO_RISK:                                     # no ratio to draw: the words stand in its place
        return dict(absent=r.verdict)
    words = words_of(r) + ("\nnetwork only" if r.network_only else "")
    like = r.like if place == "msm" and r.reference == REFERENCE else None
    return dict(network=r.network, like=like, simple=None if r.network_only or np.isnan(r.simple[1]) else r.simple, note=f"{words}\n{marks(r)}".strip(), quiet=r.contradicts)

def blocks(*spec):
    """[(heading, [scenario, ...]), ...] as the figures take them"""
    return [(heading, [(NAMES[s], {p: cell(s, p) for p in PLACES}) for s in names]) for heading, names in spec]

NOTES = ("Beside each row: the verdict, then marks. † several at once, ‡ carries more than the population; in brackets, for HPV only. The tables name the infections.",
         "MSM: the ratio drawn is against the reference man, who has casual partners. The verdict compares the calculations against him without them (section 1).",
         "* and grey: the verdict does not fit the ratio drawn, so read the ratio (Table 9.1).   Network only: the simple calculation has no casual partners seen again.")

def table(caption, *names):
    """the full rows behind a figure"""
    rows = []
    for short in names:
        for place in PLACES:
            if (short, place) in results.index:
                r = results.loc[(short, place)]
                named = lambda ks: ", ".join(PATHOGEN_LABELS[k] for k in ks) or "–"
                rows.append({"scenario": NAMES[short], "place": PLACES[place], "compared with": NAMES[r.reference], "counts": COUNTS[r.measure], "network calculation": network_text(r),
                             LIKE: like_text(r), "simple calculation": simple_text(r),
                             "verdict": words_of(r) + (" (network only)" if r.network_only else ""),
                             "main count": text(r.main), "HPV": text(r.hpv), "trichomoniasis": text(r.trichomoniasis) if place != "msm" else "–",
                             "several at once": named(r["several at once"]), "carries more than the population": named(r["carries more"])})
    t = pd.DataFrame(rows)
    if t.counts.nunique() == 1 and t.counts[0] == COUNTS[MAIN]:
        t = t.drop(columns=["counts", "main count"])
    if t["compared with"].nunique() == 1:
        t = t.drop(columns="compared with")
    return t.set_index(["scenario", "place"]).style.set_caption(caption)

def side_by_side(caption, *pairs, metric=MAIN, first=False):
    """paired comparisons of two scenarios on one count; `first` adds the chance in the first-passage reading (section 8)"""
    rows = []
    for a, b in pairs:
        for place in PLACES:
            x, y = f"{a}@{place}", f"{b}@{place}"
            if x in run.scenarios and y in run.scenarios:
                c = compare(run, x, y, metric=metric, check=check)
                none = c["verdict"] in NO_RISK
                rows.append({"scenario": NAMES[a], "÷ scenario": NAMES[b], "place": PLACES[place], "network calculation": c["verdict"] if none else text(statistics(c, "network")),
                             LIKE: text(statistics(c, "network_like")) if place == "msm" and b == REFERENCE and not none else "the same",
                             "simple calculation": "the same" if none else text(statistics(c, "simple")) if c["calculations"] == "both" else "–",
                             "verdict": c["verdict"] + ("*" if contradicts(c["network_ratio_median"], c["verdict"]) else "") + (" (network only)" if c["calculations"] == "network only" else "")})
                if first:
                    key = f"fp_{HEADLINE[metric]}"
                    rows[-1]["network calculation, first-passage reading"] = text(paired_ratio(hazard(run.risk(x)[key]), hazard(run.risk(y)[key])))
    t = pd.DataFrame(rows)
    if (t[LIKE] == "the same").all():
        t = t.drop(columns=LIKE)
    return t.set_index(["scenario", "÷ scenario", "place"]).style.set_caption(caption)


# The same scenarios with fewer and with more partners. Two of the file's numbers are the ones a result may turn on: how many partners someone had
# before a couple or a closed group began, and how many a partner who sees others has. Here both are at their low, or both at their high, number (Table 1.1).
raw = yaml.safe_load((ds.root / "data" / "scenarios.yaml").read_text())
def recounted(which):
    """{name: scenario} of the whole file at the "low" or "high" numbers, each filed under "<scenario>@<place>, <which>" """
    other = yaml.safe_load((ds.root / "data" / "scenarios.yaml").read_text())
    for numbers in other["counts"].values():
        numbers |= {word: numbers[f"{word}_{which}"] for word in ("before", "sees_others")}
    with tempfile.TemporaryDirectory() as folder:
        path = pathlib.Path(folder) / "scenarios.yaml"
        path.write_text(yaml.safe_dump(other, sort_keys=False))
        found = load(ds, path)
    against = lambda ref: ref if ref is None or found[ref].people == scenarios[ref].people else f"{ref}, {which}"        # dating has neither number, so it stays the one reference
    return {f"{name}, {which}": replace(sc, name=f"{name}, {which}", reference=against(sc.reference)) for name, sc in found.items()}
for which in ("low", "high"):
    run.add(*recounted(which).values())
counted = run.variant(joint="lumped")                          # the counts are the same whichever chain follows the group, so what needs only counts uses the quicker one
def at_count(short, place, which):
    """a scenario's ratio to its reference at the "low", "usual" or "high" number of partners"""
    sc = counted.scenarios[f"{short}@{place}" + ("" if which == "usual" else f", {which}")]
    return paired_ratio(counted.risk(sc)[sc.measure], counted.risk(sc.reference)[sc.measure])
def count_cells(short):
    """a row of `variants_figure`: the ratio at the three numbers of partners"""
    cells = {}
    for p in PLACES:
        q = {("network" if which == "usual" else which): at_count(short, p, which) for which in ("low", "usual", "high")}
        cells[p] = dict(q, note="\n".join(text(x).split(" (")[0] for x in q.values()))
    return cells
USUAL = {"network": "the usual number of partners (as in the other figures)"}
COUNT_NOTES = ("Beside each row: the three medians, at the low, the usual and the high number (Table 1.1). Appendix Table A2.3 has the intervals and the verdicts.",)
'''

NOTIFY = r'''
# Partners notifying each other: five groups, each with nobody notified and under three settings. The appendix's section A10 uses this cell too
import itertools
from concurrent.futures import ProcessPoolExecutor
from safer.scenario import share_of_perfect
from safer.scenario.sim import SimOptions, extract, waiting

GROUPS = ("group_two_open_tests", "group_two_open_yearly", "group_two_open_one_tests", "group_open_3hop_tests", "couple_theirs_known_2")
SETTINGS = {"seldom": "_notify_poor", "usual": "_notify_usual", "perfect": "_notify"}
MARK_OF = {"seldom": "low", "usual": "network", "perfect": "high"}                                 # the markers of `variants_figure`
SETTING_WORDS = {"seldom": "seldom", "usual": "as people usually do", "perfect": "always"}
SETTING_LABELS = {"low": "notified seldom (a bound)", "network": "as people usually do", "high": "always, and everyone is treated the same day"}
def of_setting(group, setting):
    """the scenario in which these people notify each other so; `setting` None: nobody does"""
    if setting is None:
        return group
    return "group_two_open_tests_tell" if (group, setting) == ("group_two_open_tests", "perfect") else group + SETTINGS[setting]

def against_nobody(which, group, setting, place, key):
    """a figure of `risk` under a setting ÷ the same with nobody notified"""
    return paired_ratio(which.risk(f"{of_setting(group, setting)}@{place}")[key], which.risk(f"{group}@{place}")[key])

def setting_cell(which, group, place, key):
    """a row of `variants_figure`: the ratio under the three settings"""
    if key not in which.risk(f"{group}@{place}") or not which.risk(f"{group}@{place}")[key].any():
        return dict(absent="none in the model")
    q = {MARK_OF[w]: against_nobody(which, group, w, place, key) for w in SETTINGS}
    return dict(q, note="\n".join(text(x).split(" (")[0] for x in q.values()))

def share_text(share):
    """the share of what perfect notification does: median (90% interval), and the draws it rests on where some were left out"""
    left = share[np.isfinite(share)]
    return "–" if not len(left) else text(interval(left)) + ("" if len(left) == len(share) else f", {len(left):,} draws")

def waiting_job(group, place, q, setting="usual"):
    """what `waiting` takes, for the draw at `q` in the order of the days infected under this setting ÷ with nobody notified"""
    name = f"{of_setting(group, setting)}@{place}"
    days_ = lambda n: run.risk(n)["days_infected_ex_trich"]
    draw = int(np.argsort(days_(name) / days_(f"{group}@{place}"))[int(q * (N_DRAWS - 1))])
    # as many groups as give 1,500 infections of you a year by the model's own figure, but at least 4,000 and at most 40,000
    groups = int(np.clip(1500 / run.risk(name)["per_year_ex_trich"][draw], 4000, 40_000)) // (10 if QUICK else 1)
    return [extract(run, name, k, draw) for k in CHLAMYDIA_GONORRHEA_SYPHILIS], SimOptions(replicates=groups)
'''

md(r'''
## 1. What is being compared

**The people.** You and the people described in a scenario are the **group**. **Outside partners** are the new partners that anyone in the group has outside it. They are not described one by one, and come from the network model's population. A **couple** is a main partnership, with sex about 81 to 86 times a year (appendix Table A1.1). An **ongoing partner** is someone you go on seeing who is not a main partner, with sex about 53 (30–79) times a year, which is an assumption. A group is **closed** if nobody in it has outside partners.

**Your place** is which of the four populations you belong to. It decides where outside partners come from, and what you do about prevention. MSM here use no condoms, take PrEP and test every three months. Everyone else uses condoms as often as surveys find and tests only for symptoms. For MSM, someone who is dating also has **casual partners**, whom he sees again.

**How many partners people have** depends on who they are. Table 1.1 has the numbers behind the words used here: "the usual number" for someone dating, and "sees others" for a partner who has other partners too. A number belongs to the person described, so a woman's male partner has the men's number. For heterosexual people the usual numbers are rounded means from a large US survey (NSFG). For MSM the usual five comes from one US study, and the other numbers are mostly assumed. For WSW no survey was found, and they have the women's numbers.

**People start with a past.** On the day a couple or a group begins, each person carries what people dating with their earlier number of partners carry, you included. The model follows the group from that day. A person's own past is in Table 1.1 too.

**Every result is a ratio.** It is the number of infections you can expect in a year in one scenario, divided by the number in another. A ratio of 0.5 means half as many. Unless a figure says otherwise, the other scenario is someone who is **dating, with the usual number of new partners**.

**Two calculations.** The *network calculation* takes outside partners from the network model, and is the result. The *simple calculation* is a check: every outside partner has the infections surveys find, and every partner adds the same risk. Inside the group the two are identical, so their agreement says nothing about that part.

**The verdict** puts the two together in words:

- *lower* or *higher*: both calculations say so, and both 90% intervals are clear of "same". *Likely* means that at least one interval is not;
- *about the same*: both are within 10% of "same";
- *lower (or higher) or about the same*: one says so and the other is within 10%;
- *cannot say*: they point in opposite directions;
- *no HIV risk from this partner*: there is no ratio to give, because the risk is zero (§5).

**MSM are compared in a special way.** The simple calculation has no casual partners. So the verdict for MSM uses the ratio to a reference man without them, drawn as a black bar. Where this makes the verdict differ from the ratio drawn, the verdict is grey with a star, and §9 says what follows.

**Two marks are warnings.** They change no number.

- *Several at once* (†): the infection is present somewhere in the group more than about a sixth of the time. The model follows one infection at a time, so the count may then be too high. HPV meets this condition in nearly every scenario, so a mark for HPV alone is in brackets. In a couple or group with nobody outside, it means that people may still carry what they brought.
- *Carries more than the population* (‡): a partner of some years ends up carrying a lasting infection more than 1.25 times as often as people with their past do in the population. What that partner brings of it is then probably overstated (appendix Table A4.2).

**How numbers are written.** Results are medians over 4,000 draws of the uncertain inputs. A range in brackets is the 90% interval. "Between ... and ..." runs over places instead: it gives the lowest and the highest median, and the table cited has their intervals.

**Whose choices these are.** The project's owner decided that partner counts follow from who the people are, that a couple starts with some rate of infection from before they met, that suppressed HIV is not passed on, that a man who is dating has casual partners, that a simple calculation is kept as a check, and which infections the main count leaves out. Claude chose the numbers of partners and how each decision is carried out. Unless a line says otherwise, the scenarios, the rules and the thresholds in this notebook are Claude's choices too, and the owner has not reviewed them.
''')
code(RUN)

code(r'''
def usual(words, *more):
    """the number behind some words of the scenario file, for each kind of person, with the low and the high one beside it"""
    return {PLACES[p]: f"{n[words]:g}" + (f" ({n[f'{words}_low']:g} to {n[f'{words}_high']:g})" if f"{words}_low" in n else "") for p, n in raw["counts"].items()}
display(pd.DataFrame([{"new partners a year": label, **usual(words)} for label, words in (
    ("dating, few", "few"), ("dating, the usual number (the reference)", "usual"), ("dating, many", "many"),
    ("before a couple or a closed group began, usual (low to high)", "before"), ("a partner who sees others, usual (low to high)", "sees_others"))]).set_index("new partners a year").style.set_caption(
    "Table 1.1. The numbers of new partners a year behind the words in this notebook, by who the person is. Someone who has nobody outside now has the past of someone before a couple began; a partner who sees others has had as many all along. "
    "Outside partners of someone in a couple are written out in the scenario's name: one or two, and five for MSM only."))
''')
code(r'''
DATING = "Compared with dating, the usual number of new partners"
ratio_figure(blocks((DATING, ["dating_few", "dating_many"])), PLACES, 0.25, 5,
             "Figure 1.1. Dating with fewer or more partners: expected infections other than HPV and trichomoniasis,\nas a ratio to dating with the usual number (median and 90% interval)", NOTES)
plt.show()
''')
md(r'''
**Risk differs less than the number of partners does.** Someone with many new partners a year has between 1.3 (WSW) and 1.5 (MSM) times the infections of someone with the usual number (Table 1.2). Someone with few has between 0.67 (men with female partners) and 0.82 (WSW) times. The simple calculation, in which every partner counts in full, gives 3.0 times for many partners among MSM and 2.5 elsewhere, and 0.40 and 0.50 for few. The slower rise comes from the network model, and §9 says what is known about it.

**For MSM, read the ratio in this figure and not the verdict.** Few new partners a year read "higher" beside a ratio of 0.80 (0.72–0.89) (Table 1.2). The rule compares with a man who has no casual partners, and the man dating few has them. So here the rule answers the wrong question (Table 9.1).
''')
code(r'''
display(table("Table 1.2. Dating with few or many new partners a year, as a ratio to the usual number: median (90% interval), 2026. The first ratios count any infection "
              "except HPV and trichomoniasis; the last two are the network calculation's. The ratio the verdict uses is to the reference man without his casual partners. * the verdict does not fit the network ratio.",
              "dating_few", "dating_many"))
''')

md(r'''
## 2. A couple with outside partners

The couple has been together for ten years and uses no condoms with each other. Figure 2.1 changes only who has outside partners. Five outside partners a year are shown for MSM only: surveys of heterosexual people in couples find one or two.

When your partner's outside partners are **known about**, your partner uses condoms with them as often as people do and tests every three months. When they are **not known about**, your partner uses no condoms with them. Heterosexual people and WSW then don't test either, while MSM still do. What each phrase stands for is a choice, not a measurement.
''')
code(r'''
ratio_figure(blocks(("Nobody has outside partners", ["couple_exclusive"]),
                    ("Only you have outside partners", ["couple_yours_1", "couple_yours_2", "couple_yours_5", "couple_yours_2_casual"]),
                    ("Only your partner does", ["couple_theirs_known_1", "couple_theirs_known_2", "couple_theirs_known_5", "couple_theirs_affair_2"]),
                    ("Both of you do", ["couple_both_known_2"])), PLACES, 0.002, 5,
             "Figure 2.1. A couple of ten years: expected infections other than HPV and trichomoniasis,\nas a ratio to dating with the usual number of new partners (median and 90% interval)", NOTES)
plt.show()
''')
md(r'''
**With nobody else, little is left.** After ten years such a couple has between 0.0053 (MSM) and 0.086 (WSW) times the risk of someone dating (Table 2.2). What remains is the chance that your partner still has something from before you met and gives it to you now: mostly herpes, HIV or hepatitis B. Outside MSM nobody in the couple tests, so some of the infections that can be cured are left too. They are about half of what remains for women with male partners, where it is very little (Table 2.3; §6 follows a new couple through this).

**If only you have outside partners, the count is not far from what those partners alone would bring.** With two a year the ratio to dating is between 0.79 (men with female partners) and 0.83 (WSW) outside MSM, where dating also means two (Table 2.2). It is not the same number, because someone in a couple is assumed to have sex fewer times with each outside partner (appendix Table A7.3). The simple calculation adds more for what your partner still carries from before you met. It gives 1.3 for men with female partners and 1.4 for WSW, so there the verdict is "cannot say". Among MSM, the man with five has 0.43 (0.37–0.51) times the count of the man who is dating with five, because he has no casual partners. If a man in a couple with two outside partners a year also has casual partners, his count is 2.5 (2.1–3.0) times as high (Table 2.1).

**That count leaves out catching an infection back from your partner.** In these couples your partner does not test, outside MSM. With reinfection counted, the network calculation gives someone in this couple with two outside partners more chlamydia, gonorrhea and syphilis than someone dating (Table 2.3). For women with male partners it is 1.4 (1.2–1.6) times as many infections a year and 2.2 (1.7–2.9) times as many days infected. For men with female partners it is 2.4 (1.8–3.7) and 2.0 (1.6–2.6) times, and for WSW 1.6 (1.3–2.1) and 1.6 (1.2–2.0). The model may overstate this (§9).

**If only your partner does, an infection has to reach them first and then you.** Here are two outside partners you don't know about, against two of your own (Table 2.1):

- *MSM*: his bring 0.33 (0.23–0.45) times what yours would, with the same prevention.
- *WSW*: 0.73 (0.66–0.79) times.
- *Heterosexual people*: the network calculation gives 0.60 (0.46–0.77) for women and 1.33 (1.05–1.72) for men. The simple one gives 0.85 (0.56–1.08) and 0.93 (0.77–1.14). For women a lower risk is likely but not certain ("likely lower"). For men no clear difference is established ("higher or about the same").

For heterosexual people this comparison changes more than whose partners they are. Your partner uses no condoms with them, and you use condoms with yours as often as surveys find. Women also catch more than men do from the same number of outside partners: with two known ones, 0.11 (0.073–0.16) chlamydia infections a year against 0.073 (0.044–0.11), and gonorrhea goes the same way (appendix Table A4.1). For a man, both push up what his partner's outside partners bring him. For a woman, the two pull in opposite directions.

**Knowing about it matters where it changes what your partner does.** For heterosexual people and WSW, partners you don't know about bring between 1.8 (WSW) and 1.9 (men with female partners) times the risk of known ones (Table 2.1). Among MSM it is about the same, 1.07 (1.04–1.12) times, since the partner tests and takes PrEP in both cases.
''')
code(r'''
display(side_by_side("Table 2.1. Couples compared with each other: expected infections other than HPV and trichomoniasis in the first ÷ in the second, median (90% interval). Table 2.2 has the marks of each scenario.",
                     ("couple_theirs_affair_2", "couple_yours_2"), ("couple_theirs_affair_2", "couple_theirs_known_2"), ("couple_yours_2_casual", "couple_yours_2")))
''')
code(r'''
display(table("Table 2.2. A couple of ten years, as a ratio to dating with the usual number of new partners: median (90% interval), 2026. The first ratios count any infection except HPV and "
              "trichomoniasis; the last two are the network calculation's. HPV is for someone the partner has not passed HPV to so far. The other definition of risk gives higher ratios (Figure 8.2). * the verdict does not fit the network ratio.",
              "couple_exclusive", "couple_yours_1", "couple_yours_2", "couple_yours_5", "couple_yours_2_casual", "couple_theirs_known_1", "couple_theirs_known_2",
              "couple_theirs_known_5", "couple_theirs_affair_2", "couple_both_known_2"))
''')
md(r'''
**What a couple brought from before they met.** Each of you starts with what people dating with your earlier number of partners carry (Table 1.1), whatever the two of you do about other partners now. Table 2.3 sets this beside an older way of reading a couple, in which it has always existed. That way, a couple with nobody else has none of the infections that can be cured. After ten years the past hardly changes the main count. With outside partners in the picture it changes nothing that matters. With nobody else it adds a little to a small number, in proportion most for women with male partners: 0.0056 times dating, where it would be 0.0025. The days infected show it more, but only in a couple with nobody else. Outside MSM nobody in it tests, so an old infection can last: after ten years you still spend between 0.026 and 0.057 times as many days infected as someone dating (Table 2.3).
''')
code(r'''
always = run.variant(start="long_run")                         # the older reading: nobody has a past, and the group has been as it is for ever
rows = []
for s in ("couple_exclusive", "couple_yours_2", "couple_theirs_known_2"):
    for p in PLACES:
        name, ref = f"{s}@{p}", f"{REFERENCE}@{p}"
        row = {"scenario": NAMES[s], "place": PLACES[p]}
        for words, key in (("main count", MAIN), ("days infected", "days_infected_ex_trich"), ("infections a year, reinfections counted", "per_year_ex_trich")):
            for how, which in (("from the day they met (used)", run), ("as if it had always existed", always)):
                a = which.risk(name)[key]
                row[words, how] = text(paired_ratio(a, run.risk(ref)[key])) if a.any() else "0"
        rows.append(row)
t = pd.DataFrame(rows).set_index(["scenario", "place"])
t.columns = pd.MultiIndex.from_tuples(t.columns)
display(t.style.set_caption("Table 2.3. What a couple's past changes: a couple of ten years followed from the day they met, and the same couple as if it had always existed, each as a ratio to dating with the usual number of new partners. Network calculation, median (90% interval). "
                            "The main count is any infection except HPV and trichomoniasis. The other two are for chlamydia, gonorrhea and syphilis over the coming year; for dating they are the long-run average."))
''')

md(r'''
## 3. Several ongoing partners

You have no outside partners here. Your ongoing partners do, or their partners do. You have been together for two years and use no condoms with each other. A partner who sees others has as many outside partners a year as Table 1.1 says.

Nobody in these groups has routine tests unless a row says so. For MSM that means PrEP without its usual tests, which is a level for comparison and not something people do. Unlike the man who is dating, MSM here use condoms with outside partners as often as surveys find. So for MSM a ratio to dating mixes the effect of the group with a different routine.

**Steps.** The person who sees others is one step away if they are your own ongoing partner, two if they are that partner's other ongoing partner, and three if they are one further along the line.

**Closed groups** start today, and nobody has anyone else from today. Your two partners come with the past of Table 1.1. Those rows count every infection, HPV included.
''')
code(r'''
OPEN = ["group_open_1hop", "group_open_2hop", "group_open_3hop", "group_two_open", "group_three_open"]
TESTING = ["group_two_open_tests", "group_two_open_tests_tell", "group_two_open_tests_doxy"]
CLOSED = ["group_closed_untested", "group_closed_tested"]
UNTESTED_TWO = "Compared with two ongoing partners who both see others, where nobody tests"
ratio_figure(blocks((DATING, OPEN), (DATING + ". Counts every infection, HPV included", CLOSED), (UNTESTED_TWO, TESTING)), PLACES, 0.05, 12,
             "Figure 3.1. Several ongoing partners: expected infections as a ratio to the scenario named above each block\n(median and 90% interval). Other than HPV and trichomoniasis unless the block says otherwise", NOTES)
plt.show()
''')
md(r'''
**Each partner who sees others adds the same amount.** The count adds up what each partner brings, so three partners bring three times what one does. That is built in, and not a finding. What the model adds is the size, against dating (Table 3.3):

- *Men with female partners*: one such partner brings 0.83 (0.61–1.1) times the infections, two bring 1.7 (1.2–2.2) times and three 2.5 (1.9–3.3) times. Two and three read "higher", one "lower or about the same".
- *Women with male partners*: one brings 0.55 (0.41–0.72) times, two 1.1 (0.83–1.4) and three 1.6 (1.2–2.1). Three read "higher" and two "likely higher". For one the two calculations disagree ("cannot say").
- *WSW*: two bring 1.3 (0.87–2.0) times and three 1.9 (1.3–3.0), with the same verdicts as for women with male partners. For one it is again "cannot say".
- *MSM*: against the reference man, one, two and three bring 0.19 (0.12–0.28), 0.40 (0.25–0.59) and 0.62 (0.39–0.93) times. Against a man without casual partners two read "higher or about the same" and three read "likely higher". Those two verdicts carry a star, because they do not fit the ratios drawn (§9).

Nobody tests in these groups. Outside MSM the model may overstate infection there (§9).

**How many others each partner sees is the number to doubt first.** For MSM and WSW it is assumed, and for heterosexual people it is the mean of a wide spread. Figure 3.2 shows the same groups at the low and the high number, and appendix Table A2.3 has the verdicts.

- *Women with male partners*: with two or three such partners the verdict is "cannot say" at the low number and "higher" at the high one, at 1.6 (1.1–2.1) and 2.3 (1.7–3.2) times.
- *Men with female partners*: with one such partner it goes from "likely lower", at 0.53 (0.39–0.71) times, to "higher", at 1.6 (1.1–2.3). With two it goes from "higher or about the same" to "higher", at 3.1 (2.2–4.6).
- *WSW*: with two it goes from "higher or about the same" to "higher", at 1.9 (1.3–2.7).
- *MSM*: the ratio drawn stays below dating throughout. With two the verdict goes from "likely lower" to "likely higher", which carries a star.
''')
code(r'''
variants_figure([(DATING, [(NAMES[s], count_cells(s)) for s in ("group_open_1hop", "group_two_open", "group_three_open")])], PLACES, ("low", "network", "high"), 0.05, 12,
                "Figure 3.2. The same groups, where each partner sees few or many others: expected infections\nother than HPV and trichomoniasis, as a ratio to dating with the usual number of new partners (median and 90% interval)", COUNT_NOTES, labels=USUAL)
plt.show()
''')
md(r'''
**Distance helps little or not at all where nobody tests.** Compare a partner who sees others three steps away with one who is one step away (Table 3.1). In the main count women with male partners have 1.09 (0.83–1.24) times the risk, men with female partners 1.2 (0.91–1.3), WSW 1.3 (0.93–1.6) and MSM 0.90 (0.55–1.5). Under the first-passage reading, which §8 explains, it is 1.02 (0.71–1.2), 1.1 (0.81–1.3), 1.05 (0.69–1.4) and 1.03 (0.66–1.6). So in either reading three steps bring about as much risk as one, or somewhat more. Only the main count for MSM is a little lower, and that is no more than likely. An infection caught further away is less likely to get to you. But a longer line has more people in it who may still carry something from before they met, two years ago. That is about half or more of the chlamydia that gets to you from a line of three steps, and a smaller part of the gonorrhea (appendix Table A4.1). No data check this. Compare one step with three, not with two. Along a line of heterosexual partners each step also changes the sex of the person who sees others, and with it how many others they see (Table 1.1).

**Testing helps, and doxyPEP helps more.** When all three of you test every three months, the main count falls to between 0.50 (men with female partners) and 0.64 (MSM) times what it is when nobody tests. With doxyPEP as well it falls to between 0.20 (men with female partners) and 0.38 (WSW) times. Neither does anything for HPV, and they do little for trichomoniasis (Table 3.3).

**Against dating, a closed group has a clear answer only on some counts and in some places.** With every infection counted, it reads "cannot say" for everyone but MSM, whether the partners tested or not (Table 3.3). For MSM it reads "likely lower" if both partners tested. If nobody did, it reads "about the same" with a star, and the ratio drawn is 0.63 (0.40–0.93). A test does nothing about HPV, and in the network calculation such a group has between 0.75 and 1.1 times the HPV of someone dating. On the main count, a group in which both partners tested first is at between 0.11 (men with female partners) and 0.47 (WSW) times dating in the network calculation, and between 0.29 (MSM) and 2.2 (women with male partners) in the simple one (Table 3.2). That is "lower" for MSM, "likely lower" for men with female partners, and "cannot say" for the others. If nobody tested first, the verdict is "lower" in no place, though for MSM it does not fit the ratio drawn.

With every infection counted, the network calculation puts closed groups below dating only because of the network model's **multipliers**, which scale its infection rates to match surveys (§9). Without them all eight ratios are well above it, from 2.5 (1.6–3.5) for WSW whose partners both tested to 4.7 (3.2–6.6) for MSM where nobody did (appendix Table A7.1). The simple calculation has no multipliers. For MSM it gives 0.83 (0.63–1.1) if both tested and 1.1 (0.82–1.4) if nobody did.
''')
code(r'''
# Days infected: the one measure on which notifying each other shows
days = lambda name: run.risk(name)["days_infected_ex_trich"]
days_ratio = {(s, p): paired_ratio(days(f"{s}@{p}"), days(f"group_two_open@{p}")) for s in TESTING for p in PLACES}
ratio_figure([(UNTESTED_TWO, [(NAMES[s], {p: dict(network=days_ratio[s, p], note=text(days_ratio[s, p])) for p in PLACES}) for s in TESTING])],
             PLACES, 0.003, 3, "Figure 3.3. Two ongoing partners who both see others: the days you would spend infected with chlamydia, gonorrhea or syphilis\n"
             "in the coming year, as a ratio to the same group where nobody tests (median and 90% interval)",
             ("Beside each row: the ratio. Without notification, a diagnosis treats the body site where the infection was found; with it, everyone at every site.", "Table 3.3 has the marks of each scenario."))
plt.show()
''')
md(r'''
**Notifying each other shows in the days, not in the count.** People **notify each other** here when a diagnosis of one means that all three are treated that day. The main count asks whether an infection that a partner catches gets to you before it is treated. In this group notification acts after that: it changes how long infection stays (§7 has notification that can fail). Testing every three months brings the days infected down to between 0.032 (WSW) and 0.14 (MSM) times what they are with no testing. If people also notify each other, they fall to between 0.012 (WSW) and 0.028 (MSM) times (Figure 3.3).

These are for the coming year in a group that began two years ago, on the usual test schedule. They rest on two choices:

- *What a diagnosis treats.* Where nobody is notified, it ends the infection at the body site where it was found, and not at others. The network model follows each body site on its own in this way, and the rates at which people catch infections were worked out with it. A course of antibiotics would usually end the infection everywhere in the person. Which to use is open with the project's owner. If the whole person were treated, days with gonorrhea in couples and groups where nobody is notified would fall to between 0.61 and 0.84 times what the model gives for heterosexual people, and to between 0.80 and 0.94 times for MSM (appendix Table A5.4). The ratios in Figure 3.3 would move by a factor of 1.3 at most (appendix Figure A5.1).
- *When people test.* Each test falls at a random moment. In a simulation, evenly spaced test dates give between 1.5 (women with male partners, and WSW) and 2.1 (men with female partners) times the days infected of a shared date (middle draw, appendix Table A6.4).
''')
code(r'''
display(side_by_side("Table 3.1. Distance: the person who sees others is three steps away, compared with one step: expected infections other than HPV and trichomoniasis in the first ÷ in the second, median (90% interval). "
                     "The verdict is on this count. The last column is the ratio in the first-passage reading (section 8). Table 3.3 has the marks of each scenario.", ("group_open_3hop", "group_open_1hop"), first=True))
''')
code(r'''
display(side_by_side("Table 3.2. The closed groups on the main count: expected infections other than HPV and trichomoniasis, as a ratio to dating with the usual number of new partners, median (90% interval), with the verdict on this count. "
                     "* the verdict does not fit the network ratio.", *((s, REFERENCE) for s in CLOSED)))
''')
code(r'''
display(table("Table 3.3. Several ongoing partners: ratio to the scenario named, median (90% interval), 2026. The verdict is on the count named; ‘main count’ is any infection except HPV and "
              "trichomoniasis. The last three ratios are the network calculation's. HPV in the groups of two years is for someone the group has not passed HPV to so far. The other definition of risk gives higher ratios to dating (Figure 8.2). "
              "* the verdict does not fit the network ratio.", *OPEN, *CLOSED, *TESTING))
''')

md(r'''
## 4. A new partner

You start seeing one new ongoing partner today, and have nobody else. You use no condoms with each other. Your partner goes on seeing others, as many as Table 1.1 says, and has no routine tests. The other new partner in Figure 4.1 has nobody new, but has a partner of ten years who has two outside partners a year. Neither of those two tests.
''')
code(r'''
TESTED = ["newpartner_tested_0", "newpartner_tested_7", "newpartner_tested_90", "newpartner_tested_365"]
ratio_figure(blocks((DATING, ["newpartner_untested", "newpartner_has_partner"]), ("Compared with the same new partner, not tested", TESTED)), PLACES, 0.14, 7,
             "Figure 4.1. A new ongoing partner: expected infections other than HPV and trichomoniasis,\nas a ratio to the scenario named above each block (median and 90% interval)", NOTES)
plt.show()
''')
md(r'''
**Against dating.** One new partner who sees others brings men with female partners 1.2 (0.91–1.7) times the infections of someone dating, women 0.83 (0.62–1.1) times, WSW 0.95 (0.64–1.6) and MSM 0.38 (0.23–0.60). No verdict here is clear. It is "likely higher" for men with female partners and "higher or about the same" for WSW. For women with male partners and for MSM the two calculations disagree ("cannot say", Table 4.2). For MSM that is against a man without casual partners (§1).

**A negative test today brings the main count down to 0.59 (0.51–0.69) times for MSM, and to between 0.67 and 0.71 times for everyone else.** It rules out most of the chlamydia, gonorrhea, syphilis and HIV that your partner would bring on the first day (Figure 6.2). It does nothing about what they catch afterwards, which is why it is worth less here than in a couple with nobody else (Table 6.1). A test from last week leaves 0.62 to 0.72 times, one from three months ago 0.77 to 0.82, and one from a year ago 0.90 to 0.98, which is little or no help. The test does not change HPV at all (Table 4.2).

**A partner's long-term partner can matter more than outside partners.** A new partner whose partner of ten years has two outside partners brings women 2.4 (1.8–3.2) times the infections of a new partner who sees others, and men with female partners 1.4 (1.1–1.9) times. For MSM it is 0.85 (0.59–1.2) and for WSW 1.8 (1.4–2.4). The verdict is "likely higher" in every place but MSM, where it is "likely lower" (Table 4.1). Against dating it reads "higher" everywhere outside MSM, at 1.8 to 2.0 times (Table 4.2). Much of what reaches you is what the older couple already hold between them on the first day. For chlamydia that is about half for MSM and most of it elsewhere. For gonorrhea it is between about a third (WSW) and somewhat over half (appendix Table A4.1). This is where the model may count some infection twice (§9). It also holds only for the day you join. The count drops at once afterwards, because of how the model counts, so don't read it as the risk a few weeks in.
''')
code(r'''
variants_figure([(DATING, [(NAMES[s], count_cells(s)) for s in ("newpartner_untested", "newpartner_has_partner")]), ("Compared with the same new partner, not tested", [(NAMES["newpartner_tested_0"], count_cells("newpartner_tested_0"))])],
                PLACES, ("low", "network", "high"), 0.14, 7, "Figure 4.2. The same, with few or many partners in place of the usual number: expected infections other than HPV and trichomoniasis,\nas a ratio to the scenario named above each block (median and 90% interval)",
                (*COUNT_NOTES, "The number is how many others your new partner sees; in the row with the partner of ten years it is how many partners each of those two had before they met."), labels=USUAL)
plt.show()
''')
md(r'''
**How many others your new partner sees** changes the answer against dating (Figure 4.2; appendix Table A2.3 has the verdicts). Outside MSM the verdict is "cannot say" at the low number. At the high one it is "higher" for men with female partners, at 2.1 (1.5–3.1) times, "likely higher" for WSW, at 1.2 (0.86–1.9), and "higher or about the same" for women with male partners, at 1.1 (0.80–1.5). For MSM the ratio drawn stays below dating, at 0.31 to 0.53, while the verdict goes from "likely lower" to "likely higher", with a star. What a test is worth depends on that number much less. It reads "lower" at every number and in every place, and leaves between 0.57 and 0.75 times the risk. Slightly less is taken away where the partner sees many.
''')
code(r'''
display(side_by_side("Table 4.1. Two kinds of new partner compared: expected infections other than HPV and trichomoniasis in the first ÷ in the second, median (90% interval). Table 4.2 has the marks of each scenario.",
                     ("newpartner_has_partner", "newpartner_untested")))
''')
code(r'''
display(table("Table 4.2. A new ongoing partner: ratio to the scenario named, median (90% interval), 2026. The first ratios count any infection except HPV and trichomoniasis; the last two "
              "are the network calculation's.", "newpartner_untested", "newpartner_has_partner", *TESTED))
''')

md(r'''
## 5. A partner known to have herpes or HIV

You have been a couple for two years and neither of you has anyone else. You know that your partner has herpes, or HIV. The risk is for the coming year, if you have not caught it so far. Each figure here counts that one infection and no other.

**Herpes** is compared with the same couple in which nobody knows whether your partner has it. "Daily medicine" is suppressive therapy.
''')
code(r'''
HERPES = ["status_hsv2", "status_hsv2_suppressive", "status_hsv2_condoms", "status_hsv2_suppressive_condoms"]
ratio_figure(blocks(("Herpes only. Compared with the same couple, where nobody knows whether your partner has it", HERPES), ("Herpes only. " + DATING, ["status_unknown"])), PLACES, 0.15, 400,
             "Figure 5.1. A partner known to have herpes: your expected herpes infections as a ratio to the scenario named\nabove each block (median and 90% interval)", NOTES)
plt.show()
''')
md(r'''
**A partner who has herpes brings far more of it than one of whom nothing is known**: between 10 (WSW and men with female partners) and 37 (women with male partners) times as much (Table 5.3). For women with male partners the interval is very wide (21–330), because after two years without catching it a partner of unknown status is unlikely to have it, and how unlikely is uncertain.

**Medicine and condoms each lower it, and both together lower it more** (Table 5.1). Daily medicine leaves 0.57 to 0.63 times the risk, condoms half the time 0.74 to 0.76, and both 0.42 to 0.46. The figure for medicine rests on one trial, and its interval runs from about 0.35 to almost 1. For WSW the model has neither: the trial was of heterosexual couples, and barriers are not modelled between women.

The two calculations agree on what medicine and condoms do because they are nearly the same calculation: nobody has outside partners, and what a known infection does is the same in both. Only what your partner may have brought from before you met can differ.
''')
code(r'''
display(side_by_side("Table 5.1. What medicine and condoms change when your partner is known to have herpes: expected herpes infections in the first ÷ in the second, median (90% interval).",
                     *((s, "status_hsv2") for s in HERPES[1:]), metric="infections_hsv2"))
''')
md(r'''
**HIV** is compared with someone dating. Nobody in the couple takes PrEP and you use no condoms with each other. The reference man among MSM does take PrEP.

"Suppressed" and "on treatment" are different things. Suppressed means that treatment keeps the virus so low that tests do not find it. On treatment, with nothing more known, your partner may or may not be suppressed.
''')
code(r'''
def pair_cell(a, b, place, metric):
    """a cell of `ratio_figure` for any two scenarios on any count"""
    c = compare(run, f"{a}@{place}", f"{b}@{place}", metric=metric, check=check)
    if c["verdict"] in NO_RISK:
        return dict(absent=c["verdict"])
    return dict(network=statistics(c, "network"), like=statistics(c, "network_like") if place == "msm" and b == REFERENCE else None, simple=statistics(c, "simple"),
                note=f"{c['verdict']}\n{text(statistics(c, 'network')).split(' (')[0]}", quiet=contradicts(c["network_ratio_median"], c["verdict"]))
WITH_HIV = {p: PLACES[p] for p in ("msm", "het_women", "het_men")}
KNOWN_HIV = ["status_hiv_unknown", "status_hiv_suppressed", "status_hiv_on_treatment"]
ratio_figure([("HIV only. " + DATING, [(NAMES[s], {p: pair_cell(s, REFERENCE, p, "infections_hiv") for p in WITH_HIV}) for s in KNOWN_HIV])], WITH_HIV, 0.002, 60_000,
             "Figure 5.2. A partner known to have HIV: your expected HIV infections as a ratio to dating with the usual number\nof new partners (median and 90% interval)",
             ("Beside each row: the verdict and the median of the network calculation. HIV statuses are not shown for WSW: the studies are of male couples and heterosexual couples.",
              "MSM: the ratio drawn is against the reference man, who has casual partners. The verdict compares the calculations against him without them (section 1)."))
plt.show()
''')
md(r'''
**If your partner's HIV is suppressed, there is no HIV risk from this partner.** Someone with HIV whose virus is suppressed does not pass it on. PrEP, condoms and how often you have sex change nothing about that. This is what studies of couples and public health say, and it is an input of the model by the owner's decision. It is not a result.

**If your partner is on treatment and nobody knows whether it works, your risk is the chance that it does not.** Averaged over that, your HIV risk is many times that of someone dating: 23 (12–43) times for MSM, 510 (190–1,500) for women with male partners and 1,200 (530–2,800) for men with female partners (Table 5.2). The direction is clear and the size is not: the simple calculation gives 8.0, 7,100 and 17,000. So finding out whether the virus is suppressed settles the question, and nothing else here does.

**The couple whose HIV status is not known is a poor thing to compare with.** The rules fixed beforehand compare a partner on treatment with it, and give a ratio of 31 million for MSM, 4 billion for women with male partners and 6.2 billion for men with female partners (Table 5.3). The number is that large because this couple's risk is almost nothing. They had each other only, tested every three months, and two years have passed. Dividing by almost nothing gives an enormous number, and it says nothing about your risk. What to compare with instead is open with the project's owner.

**Your PrEP, if your partner may not be suppressed.** In a new partnership PrEP leaves 0.64 (0.51–0.79) times the HIV risk for MSM, 0.39 (0.30–0.50) for women with male partners and 0.30 (0.21–0.40) for men with female partners (last rows of Table 5.2). It is shown for a new partnership only. After two years without PrEP and without infection, your partner is probably suppressed; two years on PrEP say less about it. So a ratio after two years compares two different kinds of partner, and not what PrEP does.
''')
code(r'''
# Your PrEP with a partner on treatment, in a partnership that begins today: the file's own two scenarios, with that one change
STARTS = {"status_hiv_on_treatment": "today_hiv_on_treatment", "status_hiv_on_treatment_prep": "today_hiv_on_treatment_prep"}
NAMES |= {"today_hiv_on_treatment": "A new couple with nobody else; your partner has HIV, on treatment, not known whether suppressed",
          "today_hiv_on_treatment_prep": "A new couple with nobody else; your partner has HIV, on treatment, not known whether suppressed; you take PrEP"}
for p in WITH_HIV:
    for old, new in STARTS.items():
        sc = scenarios[f"{old}@{p}"]
        for which in (run, check):
            which.add(replace(sc, name=f"{new}@{p}", partnerships=tuple(replace(ps, together="new") for ps in sc.partnerships)))
display(side_by_side("Table 5.2. HIV only: a couple of two years against someone dating, and, in the last rows, your PrEP against none in a couple that begins today. Expected HIV infections in the first ÷ in the second, median (90% interval). "
                     "* the verdict does not fit the network ratio.", *((s, REFERENCE) for s in KNOWN_HIV), tuple(reversed(STARTS.values())), metric="infections_hiv"))
''')
code(r'''
display(table("Table 5.3. A partner of known status, and the couples they are compared with: ratio to the scenario named, median (90% interval), 2026. The verdict and the first ratios count the infection named; ‘main count’ is any infection except HPV and "
              "trichomoniasis. The last three ratios are the network calculation's. The ratios of HIV to a couple of unknown status are enormous because that couple has almost none (see the text).",
              "status_unknown", *HERPES, *KNOWN_HIV))
''')

md(r'''
## 6. A new couple settling down

From today neither of you has anyone else. Until today your partner had the partners of someone who is about to settle (Table 1.1), and has not tested. You use no condoms with each other. Every infection is counted here, HPV included, because the question is what a couple may still pass between them.
''')
code(r'''
SETTLING = ["newcouple_tested", "couple_years", "couple_long"]
ratio_figure(blocks((DATING + ". Every infection", ["newcouple_untested"]),
                    ("Compared with the new couple, not tested. Every infection", SETTLING)), PLACES, 0.0008, 4,
             "Figure 6.1. A new couple settling down, with nobody else from now on: every infection counted, HPV included,\nas a ratio to the scenario named above each block (median and 90% interval)", NOTES)
plt.show()
''')
code(r'''
display(table("Table 6.1. A new couple settling down: ratio to the scenario named, median (90% interval), 2026. The verdict counts every infection; ‘main count’ is any infection except HPV "
              "and trichomoniasis. The last three ratios are the network calculation's.", "newcouple_untested", *SETTLING))
''')
md(r'''
**Most of the risk comes at the start.** In its third year the couple can expect between 0.046 (women with male partners) and 0.12 (WSW) times the infections of its first year, and in its eleventh between 0.0038 (women with male partners) and 0.026 (WSW) times (Table 6.1). By then each infection your partner brought has mostly reached you, been treated or cleared. For someone who has caught nothing so far, little is left. The other way to read risk leaves more in every place, though most of the risk is gone there too (Figure 8.1).

**What the couple brought fades at different speeds** (Table 6.2). Take the chance that your partner still carries the chlamydia, gonorrhea or syphilis they came with. After two years it is 0.011 to 0.023 times what it was at the start for MSM, depending on the infection, 0.032 to 0.11 times for women with male partners, 0.043 to 0.14 for men with female partners and 0.0032 to 0.16 for WSW. Outside MSM chlamydia lasts longest. After ten years it is 0.015 times or less everywhere. MSM lose chlamydia and syphilis fastest. One difference is that you test every three months there. The days infected fall more slowly. In the third year you would spend 0.034 times as many days infected as in the first for MSM, but 0.50 (WSW), 0.54 (women with male partners) and 0.57 (men with female partners) elsewhere. These days include what is left of an infection you brought yourself.

**Against dating**, the untested couple reads "lower" for MSM and "cannot say" everywhere else (Table 6.1). The network calculation gives between 0.38 (MSM) and 0.52 (WSW) times the infections of dating, and the simple one between 0.65 (MSM) and 3.5 (WSW). The network calculation gets its direction from the network model's multipliers (§9). Without them its ratio is above dating in every place, from 1.9 (1.5–2.4) for WSW to 2.9 (2.1–3.8) for MSM (appendix Table A7.1). So for MSM only the simple calculation says "lower" without their help.
''')
code(r'''
# What is left of what your partner brought, and of the days you spend infected
FOUR = ("chlamydia", "gonorrhea", "syphilis", "trichomoniasis")
def holds(name, k, key):
    """the chance that your partner carries infection k, its body sites added up: on the day you met (`stock`, `brought`), or left of that today (`left`)"""
    return sum(seed[key] for seed in run.parts(name)["seeds"][k])
rows = []
for p in PLACES:
    row = {"place": PLACES[p]}
    for s, words in (("couple_years", "after two years"), ("couple_long", "after ten years")):
        for k in FOUR:
            row[words, PATHOGEN_LABELS[k]] = text(paired_ratio(holds(f"{s}@{p}", k, "left"), holds(f"{s}@{p}", k, "brought"))) if f"infections_{k}" in run.risk(f"{s}@{p}") else "–"
        row[words, "days you are infected ÷ in the first year"] = text(paired_ratio(days(f"{s}@{p}"), days(f"newcouple_untested@{p}")))
    rows.append(row)
t = pd.DataFrame(rows).set_index("place")
t.columns = pd.MultiIndex.from_tuples(t.columns)
display(t.style.set_caption("Table 6.2. A couple with nobody else since they met: the chance that your partner still carries what one of you brought ÷ the chance that they carried it on the day you met, if you are not infected today; and the days you spend infected with chlamydia, gonorrhea "
                            "or syphilis in the coming year ÷ in the couple's first year. Network calculation, median (90% interval). Your partner does not test; you test as your place does."))
''')
code(r'''
# What a partner's negative test takes away, by infection: a new couple with nobody else, and a new partner who goes on seeing others
KINDS = [("Chlamydia, gonorrhea and syphilis", CHLAMYDIA_GONORRHEA_SYPHILIS), ("Trichomoniasis", ("trichomoniasis",)), ("HIV", ("hiv",)), ("Herpes and hepatitis B", ("hsv2", "hbv")), ("HPV", HPV)]
def tested_ratio(tested, untested, p, ks):
    return {which: paired_ratio(total(r, f"{tested}@{p}", ks), total(r, f"{untested}@{p}", ks)) for which, r in (("network", run), ("simple", check))}
by_kind = {}
for tested, untested in (("newcouple_tested", "newcouple_untested"), ("newpartner_tested_0", "newpartner_untested")):
    for kind, ks in KINDS:
        for p in PLACES:
            if any(f"infections_{k}" in run.risk(f"{tested}@{p}") for k in ks):
                by_kind[tested, kind, p] = tested_ratio(tested, untested, p, ks)
cells = lambda tested, kind: {p: dict(by_kind[tested, kind, p], note=text(by_kind[tested, kind, p]["network"])) if (tested, kind, p) in by_kind else dict(absent="not in the model") for p in PLACES}
ratio_figure([("A new couple with nobody else: tested ÷ not tested", [(kind, cells("newcouple_tested", kind)) for kind, _ in KINDS]),
              ("A new partner who sees others: tested ÷ not tested", [(kind, cells("newpartner_tested_0", kind)) for kind, _ in KINDS])], PLACES, 0.005, 2.5,
             "Figure 6.2. What your new partner's negative test on the first day changes, by infection: expected infections\nif they tested ÷ if they did not (median and 90% interval)",
             ("Beside each row: the network calculation's ratio. Tables 4.2 and 6.1 have the marks of each scenario.",))
plt.show()
together = tested_ratio("newcouple_tested", "newcouple_untested", "msm", HERPES_HIV_HBV)
print(f"MSM, a new couple with nobody else, herpes, HIV and hepatitis B together: tested ÷ not tested {text(together['network'])} in the network calculation, {text(together['simple'])} in the simple one")
''')
md(r'''
**What a test takes away depends on the infection** (Figure 6.2). In a new couple with nobody else, your partner's negative test on the first day leaves 0.084 to 0.10 times the chlamydia, gonorrhea and syphilis they would bring, and 0.12 (MSM) or less than 0.01 (the others) times the HIV. It leaves 0.68 to 0.79 times the trichomoniasis, because most routine tests leave it out. It changes nothing for HPV, herpes or hepatitis B, which routine tests don't look for.

**For MSM the two calculations differ on how much HIV there is to remove.** Taking herpes, HIV and hepatitis B together, the test leaves 0.99 (0.96–1.00) times in the network calculation and 0.81 (0.59–0.93) times in the simple one (the line under Figure 6.2). The network model gives too little HIV among MSM (§9), so its figure probably understates what the test is worth there.

So the answer turns on what you count. On the main count, the test brings a couple down to between 0.17 (men with female partners) and 0.50 (WSW) times the risk of the same couple untested. With every infection counted, it is between 0.76 (MSM) and 0.87 (WSW) times (Table 6.1).
''')
code(r'''
variants_figure([(DATING + ". Every infection", [(NAMES["newcouple_untested"], count_cells("newcouple_untested"))]), ("Compared with the new couple, not tested. Every infection", [(NAMES[s], count_cells(s)) for s in SETTLING])],
                PLACES, ("low", "network", "high"), 0.0008, 4, "Figure 6.3. The same, where both of you had few or many partners before you met: every infection counted, HPV included,\nas a ratio to the scenario named above each block (median and 90% interval)",
                (*COUNT_NOTES, "The couples in the lower block are compared with a new couple with the same past."), labels=USUAL)
plt.show()
''')
md(r'''
**How many partners the two of you had before** changes the size of the ratio to dating, and not its direction in the network calculation (Figure 6.3). From the low to the high number it goes from 0.33 to 0.50 for MSM, from 0.21 to 0.56 for women with male partners, from 0.18 to 0.65 for men with female partners and from 0.32 to 0.67 for WSW. The verdict is "cannot say" at every number outside MSM. For MSM it is "lower", and "likely lower" at the high number (appendix Table A2.3). What a test does depends on it little: it reads "lower" throughout and leaves 0.72 to 0.90 times the risk, over all numbers and places. What time does depends on it somewhat more outside MSM, but after ten years 0.039 times or less is left in every case.
''')

md(r'''
## 7. Notifying partners about a positive test

In the sections above nobody notifies anyone, except in the one group of §3 that always does. Most people do something in between. This section compares four ways, called **settings**, in the same group of people:

- **Nobody** is notified.
- **Seldom.** Everyone notifies and goes for care about as rarely as in the poorer studies, both at once, and nobody is treated before a result. This is meant as a bound, and not as a description of anybody.
- **As people usually do.** Someone diagnosed notifies a main partner 82% (66–92) of the time, and an ongoing partner who is not a main partner 64% (41–84) of the time. Of those notified, 77% (64–87) and 51% (34–68) go for care (appendix Table A10.1). Most who go are treated without waiting for a result.
- **Always.** A diagnosis of one means that everyone they are with is treated the same day. It is the ceiling.

Whoever is notified passes the notice on to their own partners right away, before they have a result. Those partners can only be tested, not treated at once. Notification is instant here; Figure 7.3 shows what waiting does.

There are five groups: the two ongoing partners of §3 where all three of you test every three months, the same with yearly tests, the same where only one partner tests, a line of four who all test every three months, and the couple of §2 in which your partner has two outside partners, known about.

*Whose choices these are.* The project's owner decided that partners notify each other, that whoever is notified passes it on at once, that only the partners of the person diagnosed are treated without a result, that people with HIV always tell their partners, and that notification is instant. The owner accepted the usual chance for a casual partner. Claude chose the other values, the settings and the groups, and the owner has not reviewed them.
''')
code(NOTIFY)
code(r'''
def setting_cells(key, group, places=PLACES):
    return {p: setting_cell(run, group, p, key) for p in places}
variants_figure([("Compared with the same people when nobody is notified", [(NAMES[g], setting_cells("days_infected_ex_trich", g)) for g in GROUPS])], PLACES, tuple(MARK_OF.values()), 0.005, 1.5,
                "Figure 7.1. What notifying partners does: the days you would spend infected with chlamydia, gonorrhea or syphilis\nin the coming year, as a ratio to the same people when nobody is notified (median and 90% interval)",
                ("Beside each row: the three medians, top to bottom. The model probably overstates what notification does (see the text).",), labels=SETTING_LABELS)
plt.show()
''')
md(r'''
**Notification mostly shortens infections, and usual notification does about half or more of what "always" does.** Its share of that is 0.45 to 0.66 in the groups with two ongoing partners, 0.70 to 0.78 in the line of four and 0.74 to 0.85 in the couple (Table 7.1). As people usually do it, notification brings the days infected down to between 0.45 and 0.72 times in the groups with two ongoing partners, 0.23 and 0.33 times in the line and 0.24 and 0.48 times in the couple (Figure 7.1).

**The size is the result here, not the direction.** In the model notification can hardly do anything but shorten infections. Both calculations share all of it, so their agreement is no check.

**The model probably makes too much of it.** In studies of couples, treating the partner made less difference than the model said, for chlamydia between women and men. For gonorrhea the one trial pointed the other way. §9 says what has been changed since. No study compared couples with and without notification, and none was of a group. Of 13 expectations about notification written down before any result, six failed at least in part. Nearly always that was because notification did more in the model than expected; for HIV among WSW it did less (appendix Table A10.7).

**Always is more than notification.** It also treats the person diagnosed at every body site, where the other settings treat the site where the infection was found, and its treatment of the partners never fails. Where every setting treats the whole person, the shares hardly change: none moves by more than about 0.05 (appendix Table A10.3). So most of the gap between "always" and usual notification is about who gets notified and treated.
''')
code(r'''
rows = []
for g, p in itertools.product(GROUPS, PLACES):
    share = share_of_perfect(run, *(f"{of_setting(g, w)}@{p}" for w in (None, "usual", "perfect")))
    rows.append({"people": NAMES[g], "place": PLACES[p], **{f"days infected: {words}": text(against_nobody(run, g, w, p, "days_infected_ex_trich")) for w, words in SETTING_WORDS.items()},
                 "share of what ‘always’ does that ‘as people usually do’ gets": share_text(share), "days with trichomoniasis: as people usually do": text(against_nobody(run, g, "usual", p, "days_infected_trichomoniasis")) if p != "msm" else "–"})
display(pd.DataFrame(rows).set_index(["people", "place"]).style.set_caption(
    "Table 7.1. Days infected in the coming year under each setting ÷ with nobody notified, network calculation, median (90% interval). Days infected: chlamydia, gonorrhea and syphilis. "
    "Share: (nobody − as people usually do) ÷ (nobody − always) in days infected, draw by draw."))
''')
code(r'''
rows = []
for g, p in itertools.product(GROUPS, PLACES):
    rows.append({"people": NAMES[g], "place": PLACES[p], **{f"{words}: {SETTING_WORDS[w]}": text(against_nobody(run, g, w, p, key)) for words, key in (("main count", MAIN), ("infections a year, reinfections counted", "per_year_ex_trich")) for w in ("usual", "perfect")}})
display(pd.DataFrame(rows).set_index(["people", "place"]).style.set_caption(
    "Table 7.2. New infections under two of the settings ÷ with nobody notified, network calculation, median (90% interval). Main count: any infection except HPV and trichomoniasis, each counted once on its way to you. "
    "Infections a year: chlamydia, gonorrhea and syphilis, reinfections included. Appendix Table A10.4 has every setting."))
''')
md(r'''
**New infections fall less than days** (Table 7.2). With usual notification the main count stays the same in the couple, and falls by about 1% at most in the groups with two ongoing partners. In the line of four it falls to between 0.78 (men with female partners) and 0.98 (WSW) times. In the couple nothing changes by construction: once your partner is diagnosed they are treated, whether or not you hear of it. What you gain is that yours is found, so that you pass less back. That shows when reinfections are counted. Infections a year are then 0.68 to 0.91 times as many in the couple, 0.60 to 0.98 in the groups with two ongoing partners and 0.31 to 0.47 in the line.

**HIV is notified by different rules.** Someone diagnosed with HIV always tells their partners. Those who go are tested, and nobody is treated without a result. Figure 7.2 has your risk of HIV and the days on which you would have HIV without knowing.
''')
code(r'''
LINE = "group_open_3hop_tests"
variants_figure([(f"{words}. Compared with nobody notified", [(NAMES[g], setting_cells(key, g)) for g in shown_groups])
                 for words, key, shown_groups in (("Your risk of HIV, in the one group where it changes", "infections_hiv", (LINE,)), ("Days with HIV and not knowing it", "days_unaware_hiv", GROUPS))], PLACES, tuple(MARK_OF.values()), 0.05, 1.5,
                "Figure 7.2. What notifying partners does for HIV: your expected infections in the coming year, and the days of it on which\nyou have HIV without knowing, as ratios to the same people when nobody is notified (median and 90% interval)",
                ("Beside each row: the three medians, top to bottom. Someone diagnosed with HIV tells their partners under all three settings. Appendix Table A10.5 has the intervals.",), labels=SETTING_LABELS)
plt.show()
elsewhere = [against_nobody(run, g, w, p, "infections_hiv")[1] for g in GROUPS if g != LINE for w in SETTINGS for p in PLACES]
print(f"Your risk of HIV in the other four groups, every setting and place: between {min(elsewhere):.3f} and {max(elsewhere):.3f} times that with nobody notified (medians)")
''')
md(r'''
**For HIV, notification mainly shortens the time people have it without knowing** (Figure 7.2). In the couple, with usual notification, you would have HIV without knowing on 0.33 times as many days if you are a man with female partners, 0.54 times for women with male partners and 0.61 times for MSM. For WSW it is 0.96 times, which is hardly a change. In the groups with two ongoing partners it is 0.67 to 0.90 times outside WSW, and 0.82 to 0.99 for WSW. Your own risk of HIV changes only in the line of four: 0.50 times for MSM, 0.52 for men with female partners, 0.58 for women with male partners and 0.99 for WSW. In the couple and in the groups with two ongoing partners it stays the same. These are ratios of small numbers: HIV is rare in every group here.
''')
code(r'''
# What waiting does, which only the simulation has. One draw for each group and place: the middle one, in the order of the ratio that Figure 7.1 draws
t0 = time.time()
with ProcessPoolExecutor(4) as pool:
    waited = dict(zip(itertools.product(GROUPS, PLACES), pool.map(waiting, *zip(*(waiting_job(g, p, 0.5) for g, p in itertools.product(GROUPS, PLACES))))))
WAYS = {"short": "network", "full": "person", "no_pause": "simple"}
fewest = {key: min(x[way]["seen"] for way in ("none", *WAYS)) for key, x in waited.items()}       # infections of you behind the figures: with fewer than 400 the errors are not to be believed
def simulated_cell(x, seen):
    if seen < (40 if QUICK else 400):
        return dict(absent="too few infections in the simulation to say")
    spans = {key: (x[way]["days_ratio"], 1.645 * x[way]["days_ratio_se"]) for way, key in WAYS.items()}
    return dict({key: Interval(max(m - e, 1e-9), m, m + e) for key, (m, e) in spans.items()}, note="\n".join(f"{m:.2f}" for m, _ in spans.values()))
variants_figure([("Simulated. Compared with the same people when nobody is notified",
                  [(NAMES[g], {p: simulated_cell(waited[g, p], fewest[g, p]) for p in PLACES}) for g in GROUPS])],
                PLACES, tuple(WAYS.values()), 0.02, 1.5,
                "Figure 7.3. What waiting does, from the simulation: days infected with chlamydia, gonorrhea or syphilis in the coming year\nwhen people notify as they usually do, as a ratio to the same people when nobody is notified",
                ("One middle draw of the inputs for each row and place, so the intervals show only the chance error of the simulation (90%). They are not the uncertainty of Figure 7.1.",
                 "The days: about 2 from diagnosis to notice, 3 more until the partner is seen, and 7 from a test to treatment for those who wait for a result.", "Beside each row: the three figures, top to bottom."),
                labels={"network": "instant, as in Figure 7.1", "person": "with delays, no sex in the group while waiting", "simple": "with delays, and nobody pauses"})
plt.show()
drawn = [x for key, x in waited.items() if fewest[key] >= (40 if QUICK else 400)]
added = {way: [x[way]["days_ratio"] - x["short"]["days_ratio"] for x in drawn] for way in ("full", "no_pause")}
print("What waiting adds to the ratio, over the rows drawn: " + "; ".join(f"{words} {min(added[way]):+.2f} to {max(added[way]):+.2f}, median {np.median(added[way]):+.2f}" for way, words in (("full", "with a pause"), ("no_pause", "without a pause"))) + f". {time.time() - t0:.0f} s")
''')
md(r'''
**In the simulation, waiting takes away little of the gain if people pause sex, and more if nobody does** (Figure 7.3). With delays and a pause the ratio changes by between −0.03 and +0.07, and by +0.01 in the middle case. With delays and no pause it changes by between −0.01 and +0.19, and by +0.07 in the middle case. Whether people pause is not known: no study was found that measured it. The figures in the rest of this section are for instant notification, and are closest to people who pause.
''')

md(r'''
## 8. Two ways to read "your risk this year"

For an infection you can catch more than once, there are two sensible definitions.

- **The reach reading** follows each infection that enters the group and asks whether it reaches you. Each one counts once. What is left of the infections that people brought when they joined counts as one more. Everything above uses this reading unless it says otherwise, and it was chosen as the headline before any result existed.
- **The first-passage reading** is the chance of at least one infection within the year, given that you are not infected today. It includes catching something back from a partner you gave it to, and infections that keep passing between the others.

For herpes, HIV and hepatitis B the two are the same number.

The **reading gap** is the factor by which a ratio changes from one reading to the other. The **limit** is how uncertain the ratio already is: the larger of the width of its 90% interval (upper end ÷ lower end) and the factor between the two calculations. A rule fixed beforehand says that the choice of reading matters when the gap is above the limit. Figure 8.1 shows every scenario in which that happens somewhere.

The figures in this section compare chances, because first passage is a chance. Each chance is first turned into the number of infections that would give it, so that a chance near 100% can still double. For the main count, the reach reading's ratios are then the ones in the figures above.
''')
code(r'''
# Every scenario shown in a figure above, in every place: where does the choice of reading move the ratio by more than the ratio's own uncertainty?
SHOWN = [s for s in raw["scenarios"] if s not in NOT_SHOWN]
shown = results[results.scenario.isin(SHOWN)]
over = shown[shown.over.astype(bool)]
def reading_cell(s, p, a="reach", b="first", limit=True):
    if (s, p) not in results.index:
        return None
    r = results.loc[(s, p)]
    if r.verdict in NO_RISK:
        return dict(absent=r.verdict)
    return dict(reach=r[a], first=r[b], note=f"{text(r[a]).split(' ')[0]}\n{text(r[b]).split(' ')[0]}" if not limit else f"gap ×{r.E:.2f} {marks(r)}\nlimit ×{r['T']:.2f}" if r.over else f"within the limit\n{marks(r)}")
rows_over = [s for s in SHOWN if s in set(over.scenario)]
beyond_limit = {}                                                # {(what it is compared with, what it counts): [scenario, ...]}
for s in rows_over:
    r = shown[shown.scenario == s].iloc[0]
    beyond_limit.setdefault((r.reference, r.measure), []).append(s)
heading = lambda ref, measure: ("Compared with " + NAMES[ref][0].lower() + NAMES[ref][1:]) + ("" if measure == MAIN else f". Counts {COUNTS[measure]}" + (", HPV included" if measure == "infections" else ""))
readings_figure([(heading(*key), [(NAMES[s], {p: reading_cell(s, p) for p in PLACES}) for s in names]) for key, names in beyond_limit.items()], PLACES, 0.0005, 5,
                "Figure 8.1. The two readings, for every scenario in which the gap between them is above the limit in at least one place:\nchance of an infection, other than HPV and trichomoniasis unless the block says otherwise, as a ratio (median and 90% interval)",
                ("Beside each row, where the gap is above the limit: both, as factors. Then the marks: † several at once, ‡ carries more than the population; in brackets, for HPV only.",))
plt.show()
print(f"{len(over)} of {len(shown)} rows are above the limit: " + ", ".join(f"{PLACES[p]} {int((over.place == p).sum())}" for p in PLACES)
      + f". Not computed: {int(shown.E.isna().sum())}.")
''')
code(r'''
rows = [{"scenario": NAMES[r.scenario], "place": PLACES[r.place], "compared with": NAMES[r.reference], "counts": COUNTS[r.measure], "ratio, reach reading": text(r.reach), "ratio, first-passage reading": text(r["first"]),
         "reading gap": f"{r.E:.2f}", "limit": f"{r['T']:.2f}", "the limit comes from": "the width of the interval" if r.W >= r.D else "the factor between the calculations", "marks": marks(r) or "–"} for _, r in over.iterrows()]
display(pd.DataFrame(rows).set_index(["scenario", "place"]).style.set_caption(
    "Table 8.1. Where the choice of reading moves a ratio by more than its uncertainty: chance of an infection of the kind counted, network calculation, median (90% interval). "
    "Marks: † several at once, ‡ carries more than the population; in brackets, for HPV only."))
''')
md(r'''
**By this rule the choice matters in 3 of 145 comparisons, all of them for heterosexual people** (Table 8.1). They are all of one kind: a new couple with nobody else, some years on, against its own first year, with every infection counted. In the third year women with male partners are at 0.043 (0.023–0.063) times in the reach reading and 0.16 (0.12–0.20) in the first-passage reading. Both say that most of the risk is gone, and they differ on how much is left. No comparison with dating is above the limit, and no group of several partners. That does not mean that the readings agree there. It means that they differ by less than the ratio is uncertain.

**The headline stays the reach reading until the project's owner decides.** Neither reading is wrong. First passage has a weakness of its own. It starts from your being uninfected today. If your partners pass infections to you readily, you are uninfected today mostly when none of them is infected. So raising a risk to you can lower the first-passage figure.

**One thing was changed after the first results had been seen.** The rule was written for a version of the first-passage calculation in which a person is either infected or not. The version used here follows each body site separately. It agrees with a simulation of the same groups in 200 of 216 checks, and the earlier version in 83 (appendix Table A6.1). The change is Claude's, and it is open with the project's owner. It decides little here. Under the earlier version the choice of reading would matter in 4 of the appendix's 148 comparisons, against 3 (appendix Table A5.1).
''')
code(r'''
HPV_ROWS = ["couple_yours_2", "couple_theirs_known_2", "couple_theirs_affair_2", "couple_both_known_2", "group_open_1hop", "group_two_open", "group_three_open", "newpartner_untested"]
readings_figure([(DATING, [(NAMES[s], {p: reading_cell(s, p, "hpv_reach", "hpv_first", limit=False) for p in PLACES}) for s in HPV_ROWS])], PLACES, 0.02, 12,
                "Figure 8.2. The two readings for HPV: chance of a new HPV infection, as a ratio to dating with the usual number of new partners\n(median and 90% interval)",
                ("Beside each row: the two medians, reach reading first. Tables 2.2, 3.3 and 4.2 have the marks of each scenario.",))
plt.show()
''')
md(r'''
**For HPV the readings differ in most established couples and groups** (Figure 8.2). The reach reading asks for your risk given that the group has not passed HPV to you so far, which after years together is mostly small. First passage lets you have had it and cleared it. With three ongoing partners, the ratio to dating for women with male partners is 1.2 (0.83–1.8) under the reach reading and 2.3 (1.4–3.6) under first passage (appendix Table A2.2). For a new partner the two are nearly the same in every place, and furthest apart for women with male partners, at 0.96 and 1.02.
''')

md(r'''
## 9. How far to trust this

| | Which results | Why |
|---|---|---|
| **The direction holds** | What testing, doxyPEP, a partner's negative test and time together change within one kind of couple or group | Both readings of risk point the same way (appendix Table A2.1), and so does the network calculation without its multipliers (appendix Table A7.1). The one weak case is a test from a year ago, which changes little. The size is less firm (§8), and no data check it |
| | A couple of ten years with nobody else, against dating | Both calculations read "lower" in every place (Table 2.2), and this does not rest on the multipliers (appendix Table A7.1) |
| **Holds by an input** | A partner whose HIV is suppressed; what medicine does for herpes | The first is the owner's decision, from studies of couples. The second rests on one trial (§5) |
| **Depends on an open choice** | How much risk is left in a new heterosexual couple after some years | Which reading of risk to use (Table 8.1) |
| | MSM against dating | Which reference man to compare with (Table 9.1) |
| | HPV in couples and groups of some years | Which reading of risk to use (Figure 8.2) |
| | Days infected | What a diagnosis treats, and when people test (§3) |
| **Depends on how many partners people have** | Against dating: one ongoing partner who sees others, or a line of three steps, for men with female partners; two or three ongoing partners for women with male partners; a new partner who sees others, for men with female partners and WSW | In the network calculation these six ratios go from below dating at the low number to above it at the high one (appendix Table A2.3). The usual numbers are survey means for heterosexual people and mostly assumed for MSM and WSW (Table 1.1) |
| **Not to be relied on** | A new partner, a new couple or a closed group, against dating; but not a new partner who has a partner of ten years, outside MSM (§4) | The calculations disagree in 11 of these 17 comparisons (Tables 3.3, 4.2 and 6.1), and 15 of the 17 ratios go from one side of "same" to the other without the multipliers (appendix Table A7.1) |
| | One ongoing partner who sees others, or a line of partners, against dating, outside MSM | The calculations disagree in 7 of 9 comparisons (Table 3.3), and 5 of the 9 ratios change side without the multipliers (appendix Table A7.1) |
| | The size of any result for a group | No data |
| | HIV with a partner on treatment, against a couple of unknown status | That couple has almost no risk (§5) |
| | Anything for WSW beyond direction | Several of the inputs that matter most are assumed (appendix Table A7.5) |

**What checks the model**

- *The network model.* Someone with nobody named in their scenario gets exactly the network model's own figures (appendix Table A3.1).
- *A simulation* that follows the same groups person by person and event by event, from the day each began. It shares the model's inputs, so it can test the arithmetic, and says nothing about the world. It covers six scenarios, two places and two infections. It mostly agrees with what the model says about the group followed as a whole (§8 has the count). For the reach of single infections, which the headline adds up, it agrees in 271 of 312 cases. The model is too high in 33 of the others and too low in 8 (appendix Table A6.3).
- *The simple calculation*, for everything outside the group.

**What studies of couples say**

How easily an infection passes within a named partnership is the same in both calculations, so only studies can check it. The model was compared once with 12 of them, by rules fixed beforehand ([docs/scenario_tests.md](docs/scenario_tests.md#results)). It agreed with 11 of 20 comparisons, and eight of the nine misses were too high. For chlamydia between women and men it gave two to three times as many infections from an untreated partner as two of the studies saw, and too few from a treated one.

Three things in the model were changed afterwards. Chlamydia now passes about half as easily per act of vaginal sex, a change made because of the test. Nobody in a group keeps an HIV diagnosis quiet, which moved none of these comparisons. And some treatments now fail, which comes from studies of treatment. The comparison was not run again, so **it is evidence about the model as it was, and the chlamydia comparisons no longer count for it. The model probably still makes too much of a partner being treated or notified.**

**What nothing checks**

- Any result for a group of several ongoing partners. We know of no data.
- Any result for WSW: none of the studies of couples was of women who have sex with women.
- How easily hepatitis B and HPV pass within a couple. The studies compared did not cover them.

**Where the verdict among MSM does not fit the ratio drawn.** The reference man has casual partners, and the simple calculation has none. The rule therefore takes them away from the reference before it compares the calculations. Where you have casual partners yourself, that leaves them on one side only.
''')
code(r'''
# Where the verdict among MSM does not fit the ratio drawn, and the rows where you have casual partners yourself
msm = results[(results.place == "msm") & results.scenario.isin(SHOWN)]
odd = msm[msm.contradicts.astype(bool) | msm.network_only.astype(bool)]
rows = [{"scenario": NAMES[r.scenario], "counts": COUNTS[r.measure], "ratio drawn (network)": text(r.network), "ratio the verdict uses (network)": text(r.like), "simple calculation": simple_text(r),
         "verdict by the rule": r.verdict, "fits the ratio drawn": "no" if r.contradicts else "yes", "verdict on the ratio drawn, network alone": verdict((r.network[1], r.network[0], r.network[2]))}
        for _, r in odd.iterrows()]
assert (odd.reference == REFERENCE).all()                       # the caption names it
display(pd.DataFrame(rows).set_index("scenario").style.set_caption(
    "Table 9.1. MSM: the verdict by the rule, and what it would be on the ratio drawn. Rows where the two do not fit, and every row in which you have casual partners yourself. "
    "Compared with dating, the usual number of new partners; median (90% interval)."))
''')
md(r'''
**On the ratio drawn, the six rows that do not fit would all read "lower" (Table 9.1).** In two of them you have casual partners of your own: the man dating few, and the couple with two outside partners and casual partners. There the rule gives the wrong answer to the question a reader would ask. In the other four it answers a different question: how you compare with a man who has no casual partners. The rule was fixed before the results, so it is applied as written. Whether to change it is open with the project's owner.
''')
code(r'''
# A count of verdicts and marks, by place and by what the scenario is compared with
VERDICTS = ["lower", "likely lower", "lower or about the same", "about the same", "higher or about the same", "likely higher", "higher", "cannot say", NO_RISK[0]]
apart = shown.reference == REFERENCE
rows = [{"": label, "comparisons": len(g), **{v: int((g.verdict == v).sum()) for v in VERDICTS}, "verdict does not fit the ratio drawn": int(g.contradicts.sum()),
         "several at once": int(g["several at once"].map(bool).sum()), "several at once, for an infection other than HPV": int(g["several at once"].map(lambda ks: any(k not in HPV for k in ks)).sum()),
         "carries more than the population": int(g["carries more"].map(bool).sum())}
        for label, g in [(PLACES[p], shown[shown.place == p]) for p in PLACES] + [("All", shown), ("All, against dating", shown[apart]), ("All, against another couple, group or new partner", shown[~apart])]]
assert all(row["comparisons"] == sum(row[v] for v in VERDICTS) for row in rows)
display(pd.DataFrame(rows).set_index("").style.set_caption("Table 9.2. How many of the comparisons in Tables 1.2 to 6.1 have each verdict, and how many carry each mark. Each scenario is compared with the one its table names."))
print(f"{results.scenario.nunique()} scenarios in the file besides those about notification, {len(results)} with their places, {int(results.reference.notna().sum())} comparisons; {len(shown)} of them are in this notebook.")
print(f"This notebook ran in {(time.time() - START) / 60:.0f} minutes; its peak memory was {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** (30 if sys.platform == 'darwin' else 20):.1f} GB.")
''')
md(r'''
**Against dating, 42 of 86 comparisons have a clear verdict** (Table 9.2). Two of the 42 are rows for MSM with a star, where the verdict does not fit the ratio drawn. Twenty-one read "cannot say", and 20 of them are outside MSM. The 21 are the closed groups (6), one ongoing partner or a line of partners (7), the new couple with nobody else (3), a new partner who sees others (2), a couple in which only you have two outside partners (2), and a couple in which nobody knows whether the partner has herpes (1). These comparisons depend on how much risk dating carries, which is where the two calculations differ.

**Agreement means less in the other 59.** They set one group against another, or a tested partner against an untested one. There the two calculations share nearly everything that differs between the two scenarios. With a partner of known status they are nearly the same calculation. So their agreement is not a check. Only the simulation and the studies of couples bear on those results.

**What matters most**

1. **What comes from outside is only as good as the network model.** It gives too little HIV among MSM, and is off in both directions for chlamydia and gonorrhea at the urethra. Among heterosexual people, chlamydia probably rises faster with partner count than it says, and nothing checks how high heterosexual people's risk is. Nothing checks anything for WSW. Its inputs were corrected after some of its misses had been seen (network notebook, §5).
2. **Two of the network model's adjustments have no clear meaning.** Its multipliers make infection rates match surveys, and so cover for whatever is missing. They can decide the direction of an answer. Without them, 23 of 145 ratios go from one side of "same" to the other (the line under appendix Figure A7.1). Seventeen of the 23 read "cannot say" here anyway. The other six are all for MSM (appendix Table A7.1). Three of them have a verdict with a star. The other three read "lower" or "likely lower", and would be above "same" without the multipliers: a new couple with nobody else, a closed group whose partners both tested, and a new partner who has a partner of ten years. The model also lets risk rise more slowly than the number of partners. That is a pattern between people, with no known cause, and says nothing certain about one person who adds partners.
3. **Outside MSM, couples and groups where nobody tests may be overstated.** Take a woman and a male partner of ten years who has two outside partners a year and does not test. In the model he has chlamydia 14% (9.0–21) of the time. Among men like him in the population it is 6.6% (4.7–9.3) (appendix Table A4.3). The infection passes back and forth in the couple, on top of outside rates that were already matched to surveys. Whether that counts some of it twice is open. The table covers couples only, but the same may hold for every heterosexual or WSW row above in which nobody tests. For WSW couples it shows for chlamydia and not for gonorrhea. In MSM couples it is the other way round: the untested partner has chlamydia for 0.20 (0.15–0.31) times as much of the time as men like him, and gonorrhea for 0.37 (0.22–0.59) times.
4. **Several at once.** In 15 of 145 comparisons an infection other than HPV is often present in the group, 13 of them for heterosexual people (Table 9.2). There the main count is least accurate, and may be too high.
5. **Which reading of risk is the headline is open** (§8). It matters most for how much risk is left in a couple after some years, and for HPV in couples and groups.
6. **Some behaviour is assumed**: how many partners MSM and WSW have (Table 1.1), how often people have sex with an ongoing partner (appendix Table A1.1), and that WSW couples have sex as often as heterosexual ones.
7. **What people do about a positive test is simplified.** Outside §7 nobody notifies a partner, except in one group of §3. A share of treatments fail, and nobody waits after one before having sex again. In §7 notification is instant, and its chances come from what patients said.

The rules behind these choices, and which of them the project's owner has made, are in [docs/scenario_model.md](docs/scenario_model.md). Its "Limitations" section has the full list, and this section the ones that matter most.
''')


def main():
    nb.main(__doc__, timeout=7200)


if __name__ == "__main__":
    main()
