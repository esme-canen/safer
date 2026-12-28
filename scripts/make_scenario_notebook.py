"""Generate scenarios.ipynb, the scenario model's results, from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_scenario_notebook.py              # write scenarios.ipynb without outputs
    .venv/bin/python scripts/make_scenario_notebook.py --execute    # ... and execute it in place
    .venv/bin/python scripts/make_scenario_notebook.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_scenario_notebook.py --quick      # check a change: scenarios.quick.ipynb, 300 draws

SAFER_NET_DRAWS sets the draw count for any run; the committed notebook uses the default (4,000).

This notebook holds the results a reader needs. The analysis behind them is in scenarios_appendix.ipynb
(make_scenario_appendix.py), which reuses SETUP and RUN below so that both run the same model on the same draws.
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
> - how often you would be infected. The count takes each infection once, on its way to you. It leaves out what a couple or group passes back and forth, and where nobody tests that can be much more (§2, §7);
> - what happens to one person who adds partners. In the network model, risk rises more slowly than the number of partners. That is a pattern seen between people, and its cause is not known (§8);
> - proof about groups. We know of no study that measures risk in a group of several ongoing partners.
>
> Not in it yet:
> - notifying a partner about a positive test, except in one scenario where everyone is always notified;
> - tests of the model against studies of couples. The rules for them are written and none has been run.

> **Two infections are counted separately: HPV and trichomoniasis**
>
> The **main count** is any infection except these two, and they are shown beside it. Both are common, usually cause no symptoms and are rarely looked for, and health services mostly step in after infection. That describes how they are treated today. It doesn't mean they don't matter. For MSM the model leaves trichomoniasis out.

*Elsewhere:* the [appendix](scenarios_appendix.ipynb) has the analysis behind this notebook. [docs/scenario_model.md](docs/scenario_model.md) has the rules for reading the results, written down before any result existed, and what was changed since.

## Summary (dataset v0.52, default seed)

Figures in brackets are 90% intervals. "Between ... and ..." gives the lowest and highest middle estimate over the four groups of people above; the tables cited have the intervals. "Dating" is someone with the usual number of new partners a year: [[n: usual number for MSM and for the others, Table 1.1]].

1. **A couple who have nobody else have far less risk than someone dating.** After ten years it is between [[n: lowest and highest median, `couple_exclusive` ÷ `dating`, main count, Table 2.2]] times. That holds although both start with what they caught before they met (Table 2.3, §6).
2. **Whose outside partners they are matters, and differs by place.** Among MSM, two that your partner has, and you don't know about, bring [[n: `couple_theirs_affair_2` ÷ `couple_yours_2`, MSM, with interval, Table 2.1]] times what two of your own bring. For heterosexual people [[words: what the two calculations say of the same comparison, Table 2.1]].
3. **Two or three ongoing partners who see other people [[words: whether they match, exceed or stay below dating, by place, Table 3.3]].** With three, and nobody testing, women can expect [[n: `group_three_open` ÷ `dating`, women with male partners, with interval, Table 3.3]] times the infections of someone dating, and men with female partners [[n: the same, men with female partners, with interval, Table 3.3]] times. Don't rely on the size: it depends on how many others each partner sees (Figure 3.2) and on how risk is defined (Table 7.1), and no data check it.
4. **When everyone in such a group tests, infections fall, and with doxyPEP they fall further.** With two such partners, testing every three months brings the main count down to between [[n: lowest and highest median, `group_two_open_tests` ÷ `group_two_open`, Table 3.3]] times. With doxyPEP as well it is between [[n: the same, `group_two_open_tests_doxy`, Table 3.3]] times.
5. **A partner's negative test is worth most when they stop seeing others.** If they go on, a test today brings the main count down to between [[n: lowest and highest median, `newpartner_tested_0` ÷ `newpartner_untested`, Table 4.2]] times. In a new couple with nobody else it is between [[n: the same, `newcouple_tested` ÷ `newcouple_untested`, main count, Table 6.1]] times. It does nothing about HPV (Figure 6.2).
6. **If your partner has HIV and it is suppressed, there is no HIV risk from this partner.** If they are on treatment and nobody knows whether it is suppressed, the risk is [[n: `status_hiv_on_treatment` ÷ `dating`, HIV, all three places, Table 5.2]] times that of dating, so it is worth finding out. If your partner has herpes, daily medicine brings the risk down to between [[n: lowest and highest median, `status_hsv2_suppressive` ÷ `status_hsv2`, Table 5.1]] times, and condoms half the time to between [[n: the same, `status_hsv2_condoms` ÷ `status_hsv2`, Table 5.1]] times.
7. **Many comparisons with dating depend on choices that are not settled.** The two calculations point in opposite directions in [[n: comparisons that read "cannot say", of how many, Table 8.2]] comparisons. In [[n: rows above the limit, Table 7.1]], the way risk is defined moves the answer by more than its uncertainty. §8 sorts the results by how far they can be relied on.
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
from safer.scenario import ScenarioRun, compare, load, reading_gap, threshold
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
# not in this notebook's figures: the reference, one couple whose ratio would mislead (section 5 says why), and notification, which has no section yet
NOT_SHOWN = (REFERENCE, "status_hiv_on_treatment_prep", *NOTIFICATION)
'''
code(SETUP)

RUN = r'''
# Every scenario in every place, once, in both calculations. `results` has one row for each, and both notebooks read from it.
scenarios = load(ds)
assert set(NAMES) == {name.split("@")[0] for name in scenarios}
run = ScenarioRun(nw, scenarios)                               # the network calculation: every figure outside the simple column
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
results = rows_for(lambda s: s not in NOTIFICATION)               # the scenarios about notification are evaluated where they are shown, in the appendix's section A10
print(f"{results.scenario.nunique()} scenarios in up to four places, {len(results)} rows; {len(NOTIFICATION)} more, about notification, are not evaluated here")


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
         "* and grey: the verdict does not fit the ratio drawn, so read the ratio (Table 8.1).   Network only: the simple calculation has no casual partners seen again.")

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
    """paired comparisons of two scenarios on one count; `first` adds the chance in the first-passage reading (section 7)"""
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

md(r'''
## 1. What is being compared

**The people.** You and the people described in a scenario are the **group**. **Outside partners** are the new partners that anyone in the group has outside it. They are not described one by one, and come from the network model's population. A **couple** is a main partnership, with sex about [[n: median encounters a year in a couple, lowest to highest place, appendix Table A1.1]] times a year. An **ongoing partner** is someone you go on seeing who is not a main partner, with sex about [[n: median encounters a year with an ongoing partner, appendix Table A1.1]] times a year, which is an assumption. A group is **closed** if nobody in it has outside partners.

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

**MSM are compared in a special way.** The simple calculation has no casual partners. So the verdict for MSM uses the ratio to a reference man without them, drawn as a black bar. Where this makes the verdict differ from the ratio drawn, the verdict is grey with a star, and §8 says what follows.

**Two marks are warnings.** They change no number.

- *Several at once* (†): the infection is present somewhere in the group more than about a sixth of the time. The model follows one infection at a time, so the count may then be too high. HPV meets this condition in many scenarios, so a mark for HPV alone is in brackets. In a couple or group with nobody outside, it means that people may still carry what they brought.
- *Carries more than the population* (‡): a partner of some years ends up carrying a lasting infection more than 1.25 times as often as people with their past do in the population. What that partner brings of it is then probably overstated (appendix Table A4.2).

**How numbers are written.** Results are medians over 4,000 draws of the uncertain inputs. A range in brackets is the 90% interval. "Between ... and ..." runs over places instead: it gives the lowest and the highest median, and the table cited has their intervals.

**Whose choices these are.** The project's owner decided that partner counts follow from who the people are, that a couple starts with some rate of infection from before they met, that suppressed HIV is not passed on, and which infections the main count leaves out. Claude chose the numbers of partners and how each decision is carried out. Unless a line says otherwise, the scenarios, the rules and the thresholds in this notebook are Claude's choices too, and the owner has not reviewed them.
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
**Risk differs less than the number of partners does.** Someone with many new partners a year has between [[n: lowest median, `dating_many` ÷ `dating`, main count, with its place, Table 1.2]] and [[n: highest median of the same, with its place, Table 1.2]] times the infections of someone with the usual number. Someone with few has between [[n: lowest median, `dating_few` ÷ `dating`, Table 1.2]] and [[n: highest median of the same, Table 1.2]] times. The simple calculation, in which every partner counts in full, gives [[n: `dating_many` ÷ `dating`, simple calculation, MSM and the others, Table 1.2]] and [[n: `dating_few` ÷ `dating`, simple calculation, MSM and the others, Table 1.2]]. The slower rise comes from the network model, and §8 says what is known about it.

**For MSM, read the ratio in this figure and not the verdict.** Few new partners a year read [[words: verdict of `dating_few`, MSM, Table 1.2]] beside a ratio of [[n: `dating_few` ÷ `dating`, MSM, with interval, Table 1.2]]. The rule compares with a man who has no casual partners, and the man dating few has them. So here the rule answers the wrong question (Table 8.1).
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
**With nobody else, little is left.** After ten years such a couple has between [[n: lowest median, `couple_exclusive` ÷ `dating`, main count, Table 2.2]] and [[n: highest median of the same, with its place, Table 2.2]] times the risk of someone dating. What remains is what one of you caught before you met and has not yet passed on or lost: mostly herpes, HIV or hepatitis B, and for heterosexual couples who never test some of the infections that can be cured (Table 2.3; §6 follows a new couple through this).

**If only you have outside partners, the count is close to what those partners alone would bring.** With two a year the ratio to dating is between [[n: lowest median, `couple_yours_2` ÷ `dating`, outside MSM, Table 2.2]] and [[n: highest median of the same, Table 2.2]] outside MSM, where dating also means two. It is not the same number, because someone in a couple is assumed to have sex fewer times with each outside partner (appendix Table A7.3). Among MSM, the man with five has [[n: `couple_yours_5` ÷ `dating`, MSM, with interval, Table 2.2]] times the count of the man who is dating with five, because he has no casual partners. If a man in a couple with two outside partners a year also has casual partners, his count is [[n: `couple_yours_2_casual` ÷ `couple_yours_2`, MSM, with interval, Table 2.1]] times as high.

**That count leaves out catching an infection back from your partner.** In these couples your partner does not test, outside MSM. With reinfection counted, someone in this couple with two outside partners has [[n: `couple_yours_2` ÷ `dating`, infections a year with reinfections, women with male partners, with interval, appendix Table A2.2]] times the chlamydia, gonorrhea and syphilis of someone dating (women) and [[n: the same, men with female partners, appendix Table A2.2]] times (men with female partners). The days spent infected are [[n: `couple_yours_2` ÷ `dating`, days infected, women with male partners, with interval, appendix Table A2.2]] and [[n: the same, men with female partners, appendix Table A2.2]] times as many.

**If only your partner does, an infection has to reach them first and then you.** Here are two outside partners you don't know about, against two of your own (Table 2.1):

- *MSM*: his bring [[n: `couple_theirs_affair_2` ÷ `couple_yours_2`, MSM, with interval, Table 2.1]] times what yours would, with the same prevention.
- *WSW*: [[n: the same, WSW, with interval, Table 2.1]] times.
- *Heterosexual people*: the network calculation gives [[n: the same, women with male partners, Table 2.1]] for women and [[n: the same, men with female partners, Table 2.1]] for men. The simple one gives [[n: the same, simple calculation, women and men, Table 2.1]]. [[words: whether a difference is established for women and for men, by the verdicts, Table 2.1]].

For heterosexual people this comparison changes more than whose partners they are. Your partner uses no condoms with them, and you use condoms with yours as often as surveys find. Women also catch more than men do from the same number of outside partners. So a man's partner brings home more than he would, and a woman's partner brings less than she would (chlamydia, for example, in appendix Table A4.1).

**Knowing about it matters where it changes what your partner does.** For heterosexual people and WSW, partners you don't know about bring between [[n: lowest median, `couple_theirs_affair_2` ÷ `couple_theirs_known_2`, outside MSM, Table 2.1]] and [[n: highest median of the same, Table 2.1]] times the risk of known ones. Among MSM it is [[n: the same, MSM, with interval, Table 2.1]] times, since the partner tests and takes PrEP in both cases.
''')
code(r'''
display(side_by_side("Table 2.1. Couples compared with each other: expected infections other than HPV and trichomoniasis in the first ÷ in the second, median (90% interval). Table 2.2 has the marks of each scenario.",
                     ("couple_theirs_affair_2", "couple_yours_2"), ("couple_theirs_affair_2", "couple_theirs_known_2"), ("couple_yours_2_casual", "couple_yours_2")))
''')
code(r'''
display(table("Table 2.2. A couple of ten years, as a ratio to dating with the usual number of new partners: median (90% interval), 2026. The first ratios count any infection except HPV and "
              "trichomoniasis; the last two are the network calculation's. HPV is for someone the partner has not passed HPV to so far. The other definition of risk gives higher ratios (Figure 7.2). * the verdict does not fit the network ratio.",
              "couple_exclusive", "couple_yours_1", "couple_yours_2", "couple_yours_5", "couple_yours_2_casual", "couple_theirs_known_1", "couple_theirs_known_2",
              "couple_theirs_known_5", "couple_theirs_affair_2", "couple_both_known_2"))
''')
md(r'''
**What a couple brought from before they met.** Each of you starts with what people dating with your earlier number of partners carry (Table 1.1), whatever the two of you do about other partners now. Table 2.3 sets this beside an older way of reading a couple, in which it has always existed. That way, a couple with nobody else has none of the infections that can be cured. After ten years the past [[words: how much the past still changes the main count, with nobody else and with outside partners, Table 2.3]]. The days infected show it more, for heterosexual couples above all: they never test, so an old infection can last (Table 2.3).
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

Nobody in these groups has routine tests unless a row says so. For MSM that means PrEP without its usual tests, which is a level for comparison and not something people do. Unlike in §1 and §2, MSM here use condoms with outside partners as often as surveys find. So for MSM a ratio to dating mixes the effect of the group with a different routine.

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

- *Men with female partners*: one such partner brings [[n: `group_open_1hop` ÷ `dating`, men with female partners, with interval, Table 3.3]] times the infections, two bring [[n: `group_two_open` ÷ `dating`, the same place, with interval, Table 3.3]] times and three [[n: `group_three_open` ÷ `dating`, the same place, with interval, Table 3.3]] times.
- *Women with male partners*: one brings [[n: `group_open_1hop`, women with male partners, with interval, Table 3.3]] times, two [[n: `group_two_open`, the same place, with interval, Table 3.3]] and three [[n: `group_three_open`, the same place, with interval, Table 3.3]].
- *WSW*: two bring [[n: `group_two_open`, WSW, with interval, Table 3.3]] times and three [[n: `group_three_open`, WSW, with interval, Table 3.3]].
- *MSM*: against the reference man, one, two and three bring [[n: `group_open_1hop`, `group_two_open` and `group_three_open`, MSM, with intervals, Table 3.3]] times. Against a man without casual partners two read [[words: verdict of `group_two_open`, MSM, Table 3.3]] and three read [[words: verdict of `group_three_open`, MSM, Table 3.3]].

These are groups in which nobody tests, and the model may overstate infection there (§8).

**How many others each partner sees is the number to doubt first.** For MSM and WSW it is assumed, and for heterosexual people it is the mean of a wide spread. Figure 3.2 shows the same groups at the low and the high number. [[words: in which rows and places the direction changes between the low and the high number, Figure 3.2 and appendix Table A2.3]].
''')
code(r'''
variants_figure([(DATING, [(NAMES[s], count_cells(s)) for s in ("group_open_1hop", "group_two_open", "group_three_open")])], PLACES, ("low", "network", "high"), 0.05, 12,
                "Figure 3.2. The same groups, where each partner sees few or many others: expected infections\nother than HPV and trichomoniasis, as a ratio to dating with the usual number of new partners (median and 90% interval)", COUNT_NOTES, labels=USUAL)
plt.show()
''')
md(r'''
**Distance.** Compare a partner who sees others three steps away with one who is one step away. In the main count heterosexual people have [[n: `group_open_3hop` ÷ `group_open_1hop`, women and men, with intervals, Table 3.1]] times the risk, MSM [[n: the same, MSM, with interval, Table 3.1]] and WSW [[n: the same, WSW, with interval, Table 3.1]]. Under the first-passage reading, which §7 explains, it is [[n: the same in the first-passage reading, all four places, with intervals, Table 3.1]]. So [[words: whether distance helps, in each reading and place, Table 3.1]]. A longer line of people who do not test keeps an infection going. Which definition to use is open, and no data check either figure. Compare one step with three, not with two. Along a line of heterosexual partners each step also changes the sex of the person who sees others, and with it how many others they see (Table 1.1).

**Testing helps, and doxyPEP helps more.** When all three of you test every three months, the main count falls to between [[n: lowest median, `group_two_open_tests` ÷ `group_two_open`, Table 3.3]] and [[n: highest median of the same, Table 3.3]] times. With doxyPEP as well it falls to between [[n: lowest median, `group_two_open_tests_doxy` ÷ `group_two_open`, Table 3.3]] and [[n: highest median of the same, Table 3.3]] times. Neither does anything for HPV, and they do little for trichomoniasis (Table 3.3).

**Against dating, a closed group depends on what you count.** With every infection counted it reads [[words: verdicts of `group_closed_untested` and `group_closed_tested` in each place, Table 3.3]]. Part of the reason is that such a group protects little against HPV. On the main count, a group in which both partners tested first is at between [[n: lowest median, `group_closed_tested` ÷ `dating`, main count, network calculation, Table 3.2]] and [[n: highest median of the same, Table 3.2]] times dating in the network calculation, and between [[n: lowest and highest median of the same, simple calculation, Table 3.2]] in the simple one. For MSM even that direction rests on the network model's multipliers (§8).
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
**Notifying each other shows in the days, not in the count.** People **notify each other** here when a diagnosis of one means that all three are treated that day. The main count asks whether an infection that a partner catches gets to you before it is treated. Notification acts after that: it changes how long infection stays in the group. Testing every three months brings the days infected down to between [[n: lowest median, `group_two_open_tests` ÷ `group_two_open`, days infected, Figure 3.3]] and [[n: highest median of the same, Figure 3.3]] times what they are with no testing. If people also notify each other, they fall to between [[n: lowest and highest median, `group_two_open_tests_tell` ÷ `group_two_open`, days infected, Figure 3.3]] times.

These are for the coming year in a group that began two years ago, on the usual test schedule. They rest on two choices:

- *What a diagnosis treats.* Here it ends the infection at the body site where it was found, and not at others. The network model follows each body site on its own in this way, and the rates at which people catch infections were worked out with it. A course of antibiotics would usually end the infection everywhere in the person. Which to use is open with the project's owner. With the second, days with gonorrhea fall to between [[n: lowest and highest median, treating the person ÷ treating the site, heterosexual people in couples and groups, appendix Table A5.4]] for heterosexual people in couples and groups, and to between [[n: the same, MSM, appendix Table A5.4]] for MSM. The ratios in Figure 3.3 move by [[n: largest factor between treating the site and treating the person, appendix Figure A5.1]] at most.
- *When people test.* Each test falls at a random moment. In a simulation, evenly spaced test dates give [[n: lowest to highest factor over places, evenly spaced ÷ same day, middle draw, appendix Table A6.4]] times the days infected of a shared date.
''')
code(r'''
display(side_by_side("Table 3.1. Distance: the person who sees others is three steps away, compared with one step: expected infections other than HPV and trichomoniasis in the first ÷ in the second, median (90% interval). "
                     "The verdict is on this count. The last column is the ratio in the first-passage reading (section 7). Table 3.3 has the marks of each scenario.", ("group_open_3hop", "group_open_1hop"), first=True))
''')
code(r'''
display(side_by_side("Table 3.2. The closed groups on the main count: expected infections other than HPV and trichomoniasis, as a ratio to dating with the usual number of new partners, median (90% interval), with the verdict on this count. "
                     "* the verdict does not fit the network ratio.", *((s, REFERENCE) for s in CLOSED)))
''')
code(r'''
display(table("Table 3.3. Several ongoing partners: ratio to the scenario named, median (90% interval), 2026. The verdict is on the count named; ‘main count’ is any infection except HPV and "
              "trichomoniasis. The last three ratios are the network calculation's. HPV in the groups of two years is for someone the group has not passed HPV to so far. The other definition of risk gives higher ratios to dating (Figure 7.2). "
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
**Against dating.** One new partner who sees others brings men with female partners [[n: `newpartner_untested` ÷ `dating`, men with female partners, with interval, Table 4.2]] times the infections of someone dating, women [[n: the same, women with male partners, with interval, Table 4.2]] times, WSW [[n: the same, WSW, with interval, Table 4.2]] and MSM [[n: the same, MSM, with interval, Table 4.2]]. [[words: in which places the verdict is clear, and in which the two calculations disagree, Table 4.2]].

**A negative test today brings the main count down to [[n: `newpartner_tested_0` ÷ `newpartner_untested`, MSM, with interval, Table 4.2]] times for MSM, and to between [[n: lowest and highest median of the same outside MSM, Table 4.2]] times for everyone else.** It rules out most of what your partner would bring on the first day. It does nothing about what they catch afterwards, which is why it is worth less here than in a couple with nobody else (Figure 6.2). A test from last week leaves [[n: lowest and highest median, `newpartner_tested_7` ÷ `newpartner_untested`, Table 4.2]] times, one from three months ago [[n: the same, `newpartner_tested_90`, Table 4.2]], and one from a year ago [[n: the same, `newpartner_tested_365`, Table 4.2]]. The test does not change HPV at all (Table 4.2).

**A partner's long-term partner can matter more than outside partners.** A new partner whose partner of ten years has two outside partners brings women [[n: `newpartner_has_partner` ÷ `newpartner_untested`, women with male partners, with interval, Table 4.1]] times the infections of a new partner who sees others, and men with female partners [[n: the same, men with female partners, with interval, Table 4.1]] times. For MSM it is [[n: the same, MSM, with interval, Table 4.1]] and for WSW [[n: the same, WSW, with interval, Table 4.1]]. Much of what reaches you is what the older couple already hold between them on the first day (appendix Table A4.1). This is where the model may count some infection twice (§8). It also holds only for the day you join. The count drops at once afterwards, because of how the model counts, so don't read it as the risk a few weeks in.
''')
code(r'''
variants_figure([(DATING, [(NAMES[s], count_cells(s)) for s in ("newpartner_untested", "newpartner_has_partner")]), ("Compared with the same new partner, not tested", [(NAMES["newpartner_tested_0"], count_cells("newpartner_tested_0"))])],
                PLACES, ("low", "network", "high"), 0.14, 7, "Figure 4.2. The same, with few or many partners in place of the usual number: expected infections other than HPV and trichomoniasis,\nas a ratio to the scenario named above each block (median and 90% interval)",
                (*COUNT_NOTES, "The number is how many others your new partner sees; in the row with the partner of ten years it is how many partners each of those two had before they met."), labels=USUAL)
plt.show()
''')
md(r'''
**How many others your new partner sees** [[words: whether the direction against dating changes between the low and the high number, by place, Figure 4.2 and appendix Table A2.3]]. What a test is worth [[words: whether it depends on that number, Figure 4.2]].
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
**A partner who has herpes brings far more of it than one of whom nothing is known**: between [[n: lowest and highest median, `status_hsv2` ÷ `status_unknown`, herpes, with places, Table 5.3]] times as much. The interval is wide, because after two years without catching it a partner of unknown status is unlikely to have it, and how unlikely is uncertain.

**Medicine and condoms each lower it, and add up** (Table 5.1). Daily medicine leaves [[n: lowest and highest median, `status_hsv2_suppressive` ÷ `status_hsv2`, Table 5.1]] times the risk, condoms half the time [[n: the same, `status_hsv2_condoms` ÷ `status_hsv2`, Table 5.1]], and both [[n: the same, `status_hsv2_suppressive_condoms` ÷ `status_hsv2`, Table 5.1]]. The figure for medicine rests on one trial. For WSW the model has neither: the trial was of heterosexual couples, and barriers are not modelled between women.

The two calculations agree here because they are nearly the same calculation: nobody has outside partners, and what a known infection does is the same in both. Only what your partner may have brought from before you met can differ.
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

**If your partner is on treatment and nobody knows whether it works, your risk is the chance that it does not.** Averaged over that, your HIV risk is [[n: `status_hiv_on_treatment` ÷ `dating`, HIV, all three places, with intervals, Table 5.2]] times that of someone dating. So finding out whether the virus is suppressed settles the question, and nothing else here does.

**The couple whose HIV status is not known is a poor thing to compare with.** The rules fixed beforehand compare a partner on treatment with it, and give a ratio of [[n: `status_hiv_on_treatment` ÷ `status_hiv_unknown`, all three places, Table 5.3]]. The number is that large because this couple's risk is almost nothing. They had each other only, tested every three months, and two years have passed. Dividing by almost nothing gives an enormous number, and it says nothing about your risk. What to compare with instead is open with the project's owner.

**Your PrEP, if your partner may not be suppressed.** In a new partnership PrEP leaves [[n: PrEP ÷ no PrEP, new partnership, HIV, all three places, with intervals, last rows of Table 5.2]] times the HIV risk. It is shown for a new partnership only. After two years without PrEP and without infection, your partner is probably suppressed; two years on PrEP say less about it. So a ratio after two years compares two different kinds of partner, and not what PrEP does.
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
**Most of the risk comes at the start.** In its third year the couple can expect between [[n: lowest and highest median, `couple_years` ÷ `newcouple_untested`, every infection, Table 6.1]] times the infections of its first year, and in its eleventh between [[n: the same, `couple_long` ÷ `newcouple_untested`, Table 6.1]] times. By then each infection your partner brought has mostly reached you, been treated or cleared. For someone who has caught nothing so far, little is left.

**What the couple brought fades at different speeds** (Table 6.2). After two years your partner still carries [[n: share left after two years, range over chlamydia, gonorrhea and syphilis, by place, Table 6.2]] of the chlamydia, gonorrhea and syphilis they came with, and after ten years [[n: the same after ten years, Table 6.2]]. MSM lose it fastest, because you test every three months there. You would spend [[n: days infected in the third year ÷ in the first, all four places, Table 6.2]] times as many days infected in the third year as in the first. These days include what is left of an infection you brought yourself.

**Against dating**, the untested couple reads [[words: verdicts of `newcouple_untested` in each place, Table 6.1]]. The network calculation gives between [[n: lowest and highest median, `newcouple_untested` ÷ `dating`, network calculation, Table 6.1]] times the infections of dating, and the simple one between [[n: the same, simple calculation, Table 6.1]]. For MSM the direction rests on the network model's multipliers. Without them the ratio is [[n: `newcouple_untested` ÷ `dating`, MSM, without the multipliers, with interval, appendix Table A7.1]].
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
**What a test takes away depends on the infection** (Figure 6.2). In a new couple with nobody else, your partner's negative test on the first day leaves [[n: lowest and highest median, tested ÷ not tested, chlamydia, gonorrhea and syphilis, Figure 6.2]] times the chlamydia, gonorrhea and syphilis they would bring, and [[n: the same, HIV, MSM and the others, Figure 6.2]] times the HIV. It leaves [[n: the same, trichomoniasis, Figure 6.2]] times the trichomoniasis, because most routine tests leave it out. It changes nothing for HPV, herpes or hepatitis B, which routine tests don't look for.

**For MSM the two calculations differ on how much HIV there is to remove.** Taking herpes, HIV and hepatitis B together, the test leaves [[n: tested ÷ not tested, MSM, the three together, network calculation, with interval, the line under Figure 6.2]] times in the network calculation and [[n: the same, simple calculation, with interval, the line under Figure 6.2]] times in the simple one. The network model gives too little HIV among MSM (§8), so its figure probably understates what the test is worth there.

So the answer turns on what you count. On the main count, the test brings a couple down to between [[n: lowest and highest median, `newcouple_tested` ÷ `newcouple_untested`, main count, Table 6.1]] times the risk of the same couple untested. With every infection counted, it is between [[n: the same, every infection, Table 6.1]] times.
''')
code(r'''
variants_figure([(DATING + ". Every infection", [(NAMES["newcouple_untested"], count_cells("newcouple_untested"))]), ("Compared with the new couple, not tested. Every infection", [(NAMES[s], count_cells(s)) for s in SETTLING])],
                PLACES, ("low", "network", "high"), 0.0008, 4, "Figure 6.3. The same, where both of you had few or many partners before you met: every infection counted, HPV included,\nas a ratio to the scenario named above each block (median and 90% interval)",
                (*COUNT_NOTES, "The couples in the lower block are compared with a new couple with the same past."), labels=USUAL)
plt.show()
''')
md(r'''
**How many partners the two of you had before** [[words: how far the ratio to dating moves between the low and the high number, by place, and whether what time and a test do depends on it, Figure 6.3 and appendix Table A2.3]].
''')

md(r'''
## 7. Two ways to read "your risk this year"

For an infection you can catch more than once, there are two sensible definitions.

- **The reach reading** follows each infection that enters the group and asks whether it reaches you. Each one counts once. What is left of the infections that people brought when they joined counts as one more. Everything above uses this reading unless it says otherwise, and it was chosen as the headline before any result existed.
- **The first-passage reading** is the chance of at least one infection within the year, given that you are not infected today. It includes catching something back from a partner you gave it to, and infections that keep passing between the others.

For herpes, HIV and hepatitis B the two are the same number.

The **reading gap** is the factor by which a ratio changes from one reading to the other. The **limit** is how uncertain the ratio already is: the larger of the width of its 90% interval (upper end ÷ lower end) and the factor between the two calculations. A rule fixed beforehand says that the choice of reading matters when the gap is above the limit. Figure 7.1 shows every scenario in which that happens somewhere.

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
                "Figure 7.1. The two readings, for every scenario in which the gap between them is above the limit in at least one place:\nchance of an infection, other than HPV and trichomoniasis unless the block says otherwise, as a ratio (median and 90% interval)",
                ("Beside each row, where the gap is above the limit: both, as factors. Then the marks: † several at once, ‡ carries more than the population; in brackets, for HPV only.",))
plt.show()
print(f"{len(over)} of {len(shown)} rows are above the limit: " + ", ".join(f"{PLACES[p]} {int((over.place == p).sum())}" for p in PLACES)
      + f". Not computed: {int(shown.E.isna().sum())}.")
''')
code(r'''
rows = [{"scenario": NAMES[r.scenario], "place": PLACES[r.place], "compared with": NAMES[r.reference], "counts": COUNTS[r.measure], "ratio, reach reading": text(r.reach), "ratio, first-passage reading": text(r["first"]),
         "reading gap": f"{r.E:.2f}", "limit": f"{r['T']:.2f}", "the limit comes from": "the width of the interval" if r.W >= r.D else "the factor between the calculations", "marks": marks(r) or "–"} for _, r in over.iterrows()]
display(pd.DataFrame(rows).set_index(["scenario", "place"]).style.set_caption(
    "Table 7.1. Where the choice of reading moves a ratio by more than its uncertainty: chance of an infection of the kind counted, network calculation, median (90% interval). "
    "Marks: † several at once, ‡ carries more than the population; in brackets, for HPV only."))
''')
md(r'''
**The choice matters in [[n: rows above the limit, the line under Figure 7.1]] of [[n: comparisons shown, the line under Figure 7.1]] comparisons, [[n: of these, for women with male partners and men with female partners together, the line under Figure 7.1]] of them for heterosexual people** (Table 7.1). They are of these kinds: [[words: which kinds of scenario are above the limit (untested lines and groups; testing in a group; you with outside partners; others), with one pair of ratios for each, Table 7.1]].

**The headline stays the reach reading until the project's owner decides.** Neither reading is wrong. First passage has a weakness of its own. It starts from your being uninfected today. If your partners pass infections to you readily, you are uninfected today mostly when none of them is infected. So raising a risk to you can lower the first-passage figure.

**One thing was changed after the first results had been seen.** The rule was written for a version of the first-passage calculation in which a person is either infected or not. The version used here follows each body site separately. It agrees with a simulation of the same groups in [[n: checks in which the model agrees, appendix Table A6.1]] of [[n: checks, appendix Table A6.1]] checks, and the earlier version in [[n: checks in which the version by person agrees, appendix Table A6.1]]. The change is Claude's, and it is open with the project's owner. Under the earlier version the choice of reading would matter in [[n: comparisons above the limit by person, appendix Table A5.1]] of the appendix's comparisons, against [[n: comparisons above the limit by site, appendix Table A5.1]].
''')
code(r'''
HPV_ROWS = ["couple_yours_2", "couple_theirs_known_2", "couple_theirs_affair_2", "couple_both_known_2", "group_open_1hop", "group_two_open", "group_three_open", "newpartner_untested"]
readings_figure([(DATING, [(NAMES[s], {p: reading_cell(s, p, "hpv_reach", "hpv_first", limit=False) for p in PLACES}) for s in HPV_ROWS])], PLACES, 0.02, 12,
                "Figure 7.2. The two readings for HPV: chance of a new HPV infection, as a ratio to dating with the usual number of new partners\n(median and 90% interval)",
                ("Beside each row: the two medians, reach reading first. Tables 2.2, 3.3 and 4.2 have the marks of each scenario.",))
plt.show()
''')
md(r'''
**For HPV the readings differ in most established couples and groups** (Figure 7.2). The reach reading asks for your risk given that the group has not passed HPV to you so far, which after years together is mostly small. First passage lets you have had it and cleared it. With three ongoing partners, women's ratio to dating is [[n: `group_three_open` ÷ `dating`, HPV, reach reading, women with male partners, with interval, appendix Table A2.2]] under the reach reading and [[n: the same, first passage, with interval, appendix Table A2.2]] under first passage. For a new partner the two are [[words: how close they are for `newpartner_untested`, Figure 7.2]].
''')

md(r'''
## 8. How far to trust this

| | Which results | Why |
|---|---|---|
| **The direction holds** | What testing, doxyPEP, a partner's negative test and time together change within one kind of couple or group | [[words: whether each is the same under both readings (appendix Table A2.1) and with or without the network model's multipliers (appendix Table A7.1)]]. The size is less firm (§7), and no data check it |
| **Holds by an input** | A partner whose HIV is suppressed; what medicine does for herpes | The first is the owner's decision, from studies of couples. The second rests on one trial (§5) |
| **Depends on an open choice** | Lines of partners, and groups of three, where nobody tests | Which reading of risk to use (Table 7.1) |
| | MSM against dating | Which reference man to compare with (Table 8.1) |
| | HPV in couples and groups of some years | Which reading of risk to use (Figure 7.2) |
| | Days infected | What a diagnosis treats, and when people test (§3) |
| **Depends on how many partners people have** | [[words: which results change direction between the low and the high number of partners, appendix Table A2.3]] | The usual numbers are survey means for heterosexual people and mostly assumed for MSM and WSW (Table 1.1) |
| **Not to be relied on** | A new partner, a new couple or a closed group, against dating | The calculations often disagree, and [[n: such ratios that go from one side of "same" to the other without the multipliers, the line under appendix Figure A7.1 and Table A7.1]] of these ratios change side without the multipliers |
| | The size of any result for a group | No data |
| | HIV with a partner on treatment, against a couple of unknown status | That couple has almost no risk (§5) |
| | Anything for WSW beyond direction | Several of the inputs that matter most are assumed (appendix Table A7.5) |

**What checks the model**

- *The network model.* Someone with nobody named in their scenario gets exactly the network model's own figures (appendix Table A3.1).
- *A simulation* that follows the same groups person by person and event by event, from the day each began. It shares the model's inputs, so it can test the arithmetic, and says nothing about the world. It covers six scenarios, two places and two infections. In [[n: checks in which the model agrees, of how many, appendix Table A6.1]] checks it agrees with what the model says about the group followed as a whole. It agrees with the reach of single infections, which the headline adds up, in [[n: infections followed that agree, of how many, appendix Table A6.3]]. The model is too high in [[n: cases too high, appendix Table A6.3]] of the others and too low in [[n: cases too low, appendix Table A6.3]].
- *The simple calculation*, for everything outside the group.

**What studies of couples say**

How easily an infection passes within a named partnership is the same in both calculations, so only studies can check it. The model was compared once with 12 of them, by rules fixed beforehand ([docs/scenario_tests.md](docs/scenario_tests.md#results)). It agrees with 11 of 20 comparisons. Eight of the nine misses are too high. For chlamydia between women and men it gives about twice as many infections from an untreated partner as were seen. **So it probably makes too much of a partner being treated or notified.**

**What nothing checks**

- Any result for women who have sex with women against a study of couples.
- Any result for a group of several ongoing partners. We know of no data.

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
    "Table 8.1. MSM: the verdict by the rule, and what it would be on the ratio drawn. Rows where the two do not fit, and every row in which you have casual partners yourself. "
    "Compared with dating, the usual number of new partners; median (90% interval)."))
''')
md(r'''
**On the ratio drawn, the [[n: rows that do not fit, Table 8.1]] rows that do not fit would read [[words: their verdicts on the ratio drawn, Table 8.1]].** Where you have casual partners of your own, the rule gives the wrong answer to the question a reader would ask. In the other rows it answers a different question: how you compare with a man who has no casual partners. The rule was fixed before the results, so it is applied as written. Whether to change it is open with the project's owner.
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
display(pd.DataFrame(rows).set_index("").style.set_caption("Table 8.2. How many of the comparisons in Tables 1.2 to 6.1 have each verdict, and how many carry each mark. Each scenario is compared with the one its table names."))
print(f"{results.scenario.nunique()} scenarios in the file besides those about notification, {len(results)} with their places, {int(results.reference.notna().sum())} comparisons; {len(shown)} of them are in this notebook.")
print(f"This notebook ran in {(time.time() - START) / 60:.0f} minutes; its peak memory was {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** (30 if sys.platform == 'darwin' else 20):.1f} GB.")
''')
md(r'''
**Against dating, [[n: comparisons with a clear verdict ("lower" or "higher"), of how many against dating, Table 8.2]] comparisons have a clear verdict** (Table 8.2). [[n: comparisons that read "cannot say" against dating, Table 8.2]] read "cannot say", and [[words: which scenarios these are, Tables 1.2 to 6.1]]. They depend on how much risk dating carries, which is where the two calculations differ.

**Agreement means less in the other [[n: comparisons against another couple, group or new partner, Table 8.2]].** They set one group against another, or a tested partner against an untested one. There the two calculations share nearly everything that differs between the two scenarios. With a partner of known status they are the same calculation. So their agreement is not a check. Only the simulation, and the planned tests against studies of couples, bear on those results.

**What matters most**

1. **What comes from outside is only as good as the network model.** It gives too little HIV among MSM, and is off in both directions for chlamydia and gonorrhea at the urethra. Among heterosexual people, chlamydia probably rises faster with partner count than it says, and nothing checks how high heterosexual people's risk is. Nothing checks anything for WSW. Its inputs were corrected after some of its misses had been seen (network notebook, §5).
2. **Two of its adjustments have no clear meaning.** It multiplies infection rates to match surveys, and those multipliers cover for whatever is missing. They can decide the direction of an answer: without them, [[n: ratios that go from one side of "same" to the other, of how many, the line under appendix Figure A7.1]] ratios change side. [[words: which of those have a verdict of a direction here, appendix Table A7.1]]. The model also lets risk rise more slowly than the number of partners. That is a pattern between people, with no known cause, and says nothing certain about one person who adds partners.
3. **Which reading of risk is the headline is open.** In [[n: rows above the limit, of how many, the line under Figure 7.1]] comparisons it moves the answer by more than its uncertainty (§7).
4. **Couples and groups where nobody tests may be overstated.** Take a woman and a male partner of ten years who has two outside partners a year and does not test. In the model he has chlamydia [[n: share of the coming year the partner is infected with chlamydia, women with male partners, partner does not test, with interval, appendix Table A4.3]] of the time. Among men like him in the population it is [[n: people like him, the same row, with interval, appendix Table A4.3]]. The infection passes back and forth in the couple, on top of outside rates that were already matched to surveys. Whether that counts some of it twice is open. It bears on every row above in which nobody tests.
5. **Several at once.** In [[n: comparisons with the mark for an infection other than HPV, of how many, Table 8.2]] comparisons an infection other than HPV is often present in the group, [[words: mostly in which places, Table 8.2]]. There the main count is least accurate, and may be too high.
6. **Some behaviour is assumed**: how many partners MSM and WSW have (Table 1.1), how often people have sex with an ongoing partner (appendix Table A1.1), and that WSW couples have sex as often as heterosexual ones.
7. **People notify each other in one scenario only**, and there at once and always. In life some do and some don't. Notification that can fail is being added to the model (appendix §A10).

The rules behind these choices, and which of them the project's owner has made, are in [docs/scenario_model.md](docs/scenario_model.md). Its "Limitations" section has the full list, and this section the ones that matter most.
''')


def main():
    nb.main(__doc__, timeout=7200)


if __name__ == "__main__":
    main()
