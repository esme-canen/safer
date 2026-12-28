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
> - how often you would be infected. The count takes each infection once, on its way to you. It leaves out what a couple or group passes back and forth, and where nobody tests that can be much more (§2, §6);
> - what happens to one person who adds partners. In the network model, risk rises more slowly than the number of partners. That is a pattern seen between people, and its cause is not known (§7);
> - proof about groups. We know of no study that measures risk in a group of several ongoing partners.
>
> Not in it yet:
> - a partner known to have herpes or HIV;
> - tests of the model against studies of couples.

> **Two infections are counted separately: HPV and trichomoniasis**
>
> The **main count** is any infection except these two, and they are shown beside it. Both are common, usually cause no symptoms and are rarely looked for, and health services mostly step in after infection. That describes how they are treated today. It doesn't mean they don't matter. For MSM the model leaves trichomoniasis out.

*Elsewhere:* the [appendix](scenarios_appendix.ipynb) has the analysis behind this notebook. [docs/scenario_model.md](docs/scenario_model.md) has the rules for reading the results. They were written down before any result existed.

## Summary (dataset v0.48, default seed)

Figures in brackets are 90% intervals. "Between ... and ..." gives the lowest and highest middle estimate over the four groups of people above; the tables cited have the intervals.

1. **A couple who have nobody else have far less risk than someone dating five new partners a year.** After ten years both calculations put it below 0.1 times, except for WSW, where they give 0.06 (0.016–0.10) and 0.15 (0.023–0.25) (Table 2.2). The model assumes that such a couple has none of the infections that can be cured (§5).
2. **Among MSM, a partner's outside partners bring less risk than your own.** Two that he has, and you don't know about, bring 0.32 times (0.22–0.44) what two of your own bring. For heterosexual people the two calculations do not agree on a clear difference (Table 2.1).
3. **Two or three ongoing partners who see other people can match or exceed dating.** With three, each having five outside partners a year and nobody testing, women can expect 1.6 times (1.2–2.2) the infections of someone dating, and men with female partners 3.3 times (2.4–4.5) (Table 3.3). Don't rely on the size: another sensible definition of risk gives men 8.5 times (4.7–15) (Table 6.1), and no data check it. Among MSM the answer depends on whom you compare with (§7).
4. **When everyone in such a group tests, infections fall, and with doxyPEP they fall further.** With two such partners, testing every three months brings the main count down to between 0.51 and 0.67 times. With doxyPEP as well it is between 0.20 and 0.32 times (Table 3.3). Treating all three when one is diagnosed does not lower the count, but it cuts the days spent infected much further (Figure 3.2).
5. **A new partner's negative test is worth less if they go on seeing others.** A test today then brings the main count down to 0.59 times (0.51–0.69) for MSM, and to between 0.72 and 0.75 times for everyone else. A test from a year ago takes off less than a tenth (Table 4.2).
6. **For a new couple with nobody else, your partner's negative test removes about nine tenths of chlamydia, gonorrhea and syphilis, and none of the HPV** (Figure 5.2). With every infection counted, the total falls only to between 0.70 and 0.88 times (Table 5.1).
7. **Many comparisons with dating depend on choices that are not settled.** The two calculations point in opposite directions in 12 of 125 comparisons (Table 7.2). In 13, the way risk is defined moves the answer by more than its uncertainty (Table 6.1). §7 sorts the results by how far they can be relied on.
''')

SETUP = r'''
import os, sys, pathlib, time, resource
START = time.time()
sys.path.insert(0, str(pathlib.Path.cwd() / "lib"))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from IPython.display import display

from safer import Dataset, analysis, plots
from safer.network import Network, NetOptions, solve_many
from safer.plots import PATHOGEN_LABELS, Interval
from safer.scenario import ScenarioRun, compare, load, reading_gap, threshold
from safer.scenario.figures import interval, ratio_figure, readings_figure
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
OURS, THREE_OF_YOU = "A couple of ten years", "Two ongoing partners, each with five; all three test every three months"
NAMES = {
    "dating_2": "Dating, two new partners a year",
    "dating_5": "Dating, five new partners a year",
    "dating_15": "Dating, fifteen new partners a year",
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
    "group_open_1hop": "One ongoing partner, who has five outside partners a year; nobody tests",
    "group_open_2hop": "One ongoing partner; the five outside partners a year are two steps away; nobody tests",
    "group_open_3hop": "One ongoing partner; the five outside partners a year are three steps away; nobody tests",
    "group_two_open": "Two ongoing partners, each with five outside partners a year; nobody tests",
    "group_three_open": "Three ongoing partners, each with five outside partners a year; nobody tests",
    "group_two_open_tests": THREE_OF_YOU,
    "group_two_open_tests_tell": f"{THREE_OF_YOU} and tell each other",
    "group_two_open_tests_doxy": f"{THREE_OF_YOU} and take doxyPEP",
    "newpartner_has_partner": "A new partner whose partner of ten years has two outside partners a year; nobody tests",
    "newpartner_untested": "A new partner who has five outside partners a year, not tested",
    "newpartner_tested_0": "A new partner who has five outside partners a year, tested negative today",
    "newpartner_tested_7": "A new partner who has five outside partners a year, tested negative a week ago",
    "newpartner_tested_90": "A new partner who has five outside partners a year, tested negative three months ago",
    "newpartner_tested_365": "A new partner who has five outside partners a year, tested negative a year ago",
    "newcouple_untested": "A new couple with nobody else from now on; your partner not tested",
    "newcouple_tested": "A new couple with nobody else from now on; your partner tested negative today",
    "couple_years": "A new couple with nobody else, two years on",
    "couple_long": "A new couple with nobody else, ten years on",
    "status_unknown": "A couple of two years with nobody else; herpes status not known",
    "status_hiv_unknown": "A couple of two years with nobody else; HIV status not known",
}
# not in this notebook's figures: the reference, and the two couples that are there to be compared with partners of known status, which are not built yet
NOT_SHOWN = ("dating_5", "status_unknown", "status_hiv_unknown")
'''
code(SETUP)

RUN = r'''
# Every scenario in every place, once, in both calculations. `results` has one row for each, and both notebooks read from it.
scenarios = load(ds)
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

def contradicts(headline, words):
    """whether a verdict names a direction the headline ratio does not have (or 'about the same' where it has one)"""
    fits = {"about the same": {"same"}, "cannot say": {"lower", "same", "higher"}, "not applicable": {"lower", "same", "higher"}}
    way = "lower" if "lower" in words else "higher"
    return direction(headline) not in fits.get(words, {way, "same"} if "about the same" in words else {way})

def statistics(c, which):
    return Interval(*(c[f"{which}_ratio_{q}"] for q in ("p05", "median", "p95")))

FLAGS = {"overlap": "several at once", "entry floored": "carries more"}
rows = []
for name, sc in scenarios.items():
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
                   E=gap["E"], E_lump=gap["E_lump"], **{key: limit[key] for key in ("W", "D", "T")}, over=not gap["E"] <= limit["T"])
    rows.append(row)
results = pd.DataFrame(rows).set_index(["scenario", "place"], drop=False)
print(f"{results.scenario.nunique()} scenarios in up to four places, {len(results)} rows")


def text(q):
    """an interval as text: median (5th to 95th percentile)"""
    if q is None or (not isinstance(q, tuple)):
        return "–"
    if np.isnan(q[1]):
        return "none"
    f = lambda v: "0" if v == 0 else "<0.001" if v < 0.001 else f"{v:.0f}" if v >= 10 else f"{v:.2f}" if v >= 0.095 else f"{v:.2g}"
    return f"{f(q[1])} ({f(q[0])}–{f(q[2])})"

def marks(r):
    """the flags' marks for a figure: in brackets where HPV is the only infection that meets the condition"""
    out = [(sign if any(k not in HPV for k in r[flag]) else f"({sign})") for sign, flag in (("†", "several at once"), ("‡", "carries more")) if r[flag]]
    return " ".join(out)

LIKE = "MSM: the ratio the verdict uses"
def words_of(r):
    return r.verdict + ("*" if r.contradicts else "")

def simple_text(r):
    return text(r.simple) + (", not used" if r.network_only else "")

def cell(short, place):
    """a row's cell of `ratio_figure`: a verdict that does not fit the ratio drawn is in grey"""
    if (short, place) not in results.index:
        return None
    r = results.loc[(short, place)]
    words = words_of(r) + ("\nnetwork only" if r.network_only else "")
    like = r.like if place == "msm" and r.reference == "dating_5" else None
    return dict(network=r.network, like=like, simple=None if r.network_only or np.isnan(r.simple[1]) else r.simple, note=f"{words}\n{marks(r)}".strip(), quiet=r.contradicts)

def blocks(*spec):
    """[(heading, [scenario, ...]), ...] as the figures take them"""
    return [(heading, [(NAMES[s], {p: cell(s, p) for p in PLACES}) for s in names]) for heading, names in spec]

NOTES = ("Beside each row: the verdict, then marks. † several at once, ‡ carries more than the population; in brackets, for HPV only. The tables name the infections.",
         "MSM: the ratio drawn is against the reference man, who has casual partners. The verdict compares the calculations against him without them (section 1).",
         "* and grey: the verdict does not fit the ratio drawn, so read the ratio (Table 7.1).   Network only: the simple calculation has no casual partners seen again.")

def table(caption, *names):
    """the full rows behind a figure"""
    rows = []
    for short in names:
        for place in PLACES:
            if (short, place) in results.index:
                r = results.loc[(short, place)]
                named = lambda ks: ", ".join(PATHOGEN_LABELS[k] for k in ks) or "–"
                rows.append({"scenario": NAMES[short], "place": PLACES[place], "compared with": NAMES[r.reference], "counts": COUNTS[r.measure], "network calculation": text(r.network),
                             LIKE: text(r.like) if place == "msm" and r.reference == "dating_5" else "the same", "simple calculation": simple_text(r),
                             "verdict": words_of(r) + (" (network only)" if r.network_only else ""),
                             "main count": text(r.main), "HPV": text(r.hpv), "trichomoniasis": text(r.trichomoniasis) if place != "msm" else "–",
                             "several at once": named(r["several at once"]), "carries more than the population": named(r["carries more"])})
    t = pd.DataFrame(rows)
    if t.counts.nunique() == 1 and t.counts[0] == COUNTS[MAIN]:
        t = t.drop(columns=["counts", "main count"])
    if t["compared with"].nunique() == 1:
        t = t.drop(columns="compared with")
    return t.set_index(["scenario", "place"]).style.set_caption(caption)

def side_by_side(caption, *pairs, first=False):
    """paired comparisons of two scenarios on the main count; `first` adds the chance in the first-passage reading (section 6)"""
    rows = []
    for a, b in pairs:
        for place in PLACES:
            if (a, place) in results.index and (b, place) in results.index:
                x, y = f"{a}@{place}", f"{b}@{place}"
                c = compare(run, x, y, metric=MAIN, check=check)
                rows.append({"scenario": NAMES[a], "÷ scenario": NAMES[b], "place": PLACES[place], "network calculation": text(statistics(c, "network")),
                             LIKE: text(statistics(c, "network_like")) if place == "msm" and b == "dating_5" else "the same",
                             "simple calculation": text(statistics(c, "simple")) if c["calculations"] == "both" else "–",
                             "verdict": c["verdict"] + ("*" if contradicts(c["network_ratio_median"], c["verdict"]) else "") + (" (network only)" if c["calculations"] == "network only" else "")})
                if first:
                    key = f"fp_{HEADLINE[MAIN]}"
                    rows[-1]["network calculation, first-passage reading"] = text(paired_ratio(hazard(run.risk(x)[key]), hazard(run.risk(y)[key])))
    t = pd.DataFrame(rows)
    if (t[LIKE] == "the same").all():
        t = t.drop(columns=LIKE)
    return t.set_index(["scenario", "÷ scenario", "place"]).style.set_caption(caption)
'''

md(r'''
## 1. What is being compared

**The people.** You and the people described in a scenario are the **group**. **Outside partners** are the new partners that anyone in the group has outside it. They are not described one by one, and come from the network model's population. A **couple** is a main partnership, with sex about 81 to 86 times a year. An **ongoing partner** is someone you go on seeing who is not a main partner, with sex about 53 times a year, which is an assumption (appendix Table A1.1). A group is **closed** if nobody in it has outside partners.

**Your place** is which of the four populations you belong to. It decides where outside partners come from, and what you do about prevention. MSM here use no condoms, take PrEP and test every three months. Everyone else uses condoms as often as surveys find and tests only for symptoms. For MSM, someone who is dating also has **casual partners**, whom he sees again.

**Every result is a ratio.** It is the number of infections you can expect in a year in one scenario, divided by the number in another. A ratio of 0.5 means half as many. Unless a figure says otherwise, the other scenario is someone who is **dating, with five new partners a year**.

**Two calculations.** The *network calculation* takes outside partners from the network model, and is the result. The *simple calculation* is a check: every outside partner has the infections surveys find, and every partner adds the same risk. Inside the group the two are identical, so their agreement says nothing about that part.

**The verdict** puts the two together in words:

- *lower* or *higher*: both calculations say so, and both 90% intervals are clear of "same". *Likely* means that at least one interval is not;
- *about the same*: both are within 10% of "same";
- *lower (or higher) or about the same*: one says so and the other is within 10%;
- *cannot say*: they point in opposite directions.

**MSM are compared in a special way.** The simple calculation has no casual partners. So the verdict for MSM uses the ratio to a reference man without them, drawn as a black bar. Where this makes the verdict differ from the ratio drawn, the verdict is grey with a star, and §7 says what follows.

**Two marks are warnings.** They change no number.

- *Several at once* (†): the infection is present somewhere in the group more than about a sixth of the time. The model follows one infection at a time, so the count may then be too high. HPV meets this condition in nearly every scenario with outside partners, so a mark for HPV alone is in brackets.
- *Carries more than the population* (‡): a partner of some years ends up carrying a lasting infection more than 1.25 times as often as people like them do in the population. What that partner brings of it is then probably overstated (appendix Table A4.2).

**How numbers are written.** Results are medians over 4,000 draws of the uncertain inputs. A range in brackets is the 90% interval. "Between ... and ..." runs over places instead: it gives the lowest and the highest median, and the table cited has their intervals.

**Whose choices these are.** Unless a line says otherwise, the scenarios, the reference, the rules and the thresholds in this notebook are Claude's choices, and the project's owner has not reviewed them.
''')
code(RUN)

code(r'''
DATING = "Compared with dating, five new partners a year"
ratio_figure(blocks((DATING, ["dating_2", "dating_15"])), PLACES, 0.25, 5,
             "Figure 1.1. Dating with fewer or more partners: expected infections other than HPV and trichomoniasis,\nas a ratio to dating with five new partners a year (median and 90% interval)", NOTES)
plt.show()
''')
md(r'''
**Risk differs less than the number of partners does.** Someone with fifteen new partners a year has between 1.3 times (WSW) and 1.8 times (women and men with partners of the other sex) the infections of someone with five. Someone with two has between 0.63 and 0.80 times (Table 1.1). The simple calculation, in which every partner counts in full, gives 3 and 0.4. The slower rise comes from the network model, and §7 says what is known about it.

**For MSM, read the ratio in this figure and not the verdict.** Two new partners a year read "higher" beside a ratio of 0.80 (0.72–0.89). The rule compares with a man who has no casual partners, and the man dating two has them. So here the rule answers the wrong question (Table 7.1).
''')
code(r'''
display(table("Table 1.1. Dating with two or fifteen new partners a year, as a ratio to five: median (90% interval), 2026. The first ratios count any infection "
              "except HPV and trichomoniasis; the last two are the network calculation's. The ratio the verdict uses is to the reference man without his casual partners. * the verdict does not fit the network ratio.",
              "dating_2", "dating_15"))
''')

md(r'''
## 2. A couple with outside partners

The couple has been together for ten years and uses no condoms with each other. Figure 2.1 changes only who has outside partners.

When your partner's outside partners are **known about**, your partner uses condoms with them as often as people do and tests every three months. When they are **not known about**, your partner uses no condoms with them. Heterosexual people and WSW then don't test either, while MSM still do. What each phrase stands for is a choice, not a measurement.
''')
code(r'''
ratio_figure(blocks(("Nobody has outside partners", ["couple_exclusive"]),
                    ("Only you have outside partners", ["couple_yours_1", "couple_yours_2", "couple_yours_5", "couple_yours_2_casual"]),
                    ("Only your partner does", ["couple_theirs_known_1", "couple_theirs_known_2", "couple_theirs_known_5", "couple_theirs_affair_2"]),
                    ("Both of you do", ["couple_both_known_2"])), PLACES, 0.02, 5,
             "Figure 2.1. A couple of ten years: expected infections other than HPV and trichomoniasis,\nas a ratio to dating with five new partners a year (median and 90% interval)", NOTES)
plt.show()
''')
md(r'''
**With nobody else, little is left.** The model takes such a couple to be free of chlamydia, gonorrhea, syphilis and trichomoniasis. That is an assumption (§5). What remains is herpes, HIV or hepatitis B that one of you caught before you met and has not yet passed on.

**If only you have outside partners, the count is close to what those partners alone would bring.** With five a year the ratio to dating with five is between 1.00 and 1.06 outside MSM (Table 2.2). With one or two it is lower than for dating with the same number, because someone in a couple is assumed to have sex fewer times with each outside partner (appendix Table A7.3). Among MSM, the man with five has 0.43 times (0.37–0.51) the count of the man who is dating, because he has no casual partners. If a man in a couple with two outside partners a year also has casual partners, his count is 2.5 times (2.1–3.0) as high (Table 2.1).

**That count leaves out catching an infection back from your partner.** In these couples your partner does not test, outside MSM. With reinfection counted, someone in this couple with five outside partners has more chlamydia, gonorrhea and syphilis in a year than someone dating five: 1.9 times (1.5–2.3) for women and 3.5 times (2.7–5.2) for men with female partners. The days spent infected are 3.5 times (2.7–4.7) and 3.8 times (2.9–4.9) as many (appendix Table A2.2).

**If only your partner does, an infection has to reach them first and then you.** Here are two outside partners you don't know about, against two of your own (Table 2.1):

- *MSM*: his bring 0.32 times (0.22–0.44) what yours would, with the same prevention.
- *WSW*: 0.70 times (0.62–0.76).
- *Heterosexual people*: the network calculation gives 0.65 for women and 1.5 for men. The simple one gives nearly the same risk either way, so neither difference is established.

For heterosexual people this comparison changes more than whose partners they are. Your partner uses no condoms with them, and you use condoms with yours as often as surveys find. Women also catch more than men do from the same number of outside partners. So a man's partner brings home more than he would, and a woman's partner brings less than she would (chlamydia, for example, in appendix Table A4.1).

**Knowing about it matters where it changes what your partner does.** For heterosexual people and WSW, partners you don't know about bring between 1.6 and 1.8 times the risk of known ones. Among MSM it makes almost no difference, since the partner tests and takes PrEP in both cases (Table 2.1).
''')
code(r'''
display(side_by_side("Table 2.1. Couples compared with each other: expected infections other than HPV and trichomoniasis in the first ÷ in the second, median (90% interval). Table 2.2 has the marks of each scenario.",
                     ("couple_theirs_affair_2", "couple_yours_2"), ("couple_theirs_affair_2", "couple_theirs_known_2"), ("couple_yours_2_casual", "couple_yours_2")))
''')
code(r'''
display(table("Table 2.2. A couple of ten years, as a ratio to dating with five new partners a year: median (90% interval), 2026. The first ratios count any infection except HPV and "
              "trichomoniasis; the last two are the network calculation's. HPV is for someone the partner has not passed HPV to so far. The other definition of risk gives higher ratios (Figure 6.2). * the verdict does not fit the network ratio.",
              "couple_exclusive", "couple_yours_1", "couple_yours_2", "couple_yours_5", "couple_yours_2_casual", "couple_theirs_known_1", "couple_theirs_known_2",
              "couple_theirs_known_5", "couple_theirs_affair_2", "couple_both_known_2"))
''')

md(r'''
## 3. Several ongoing partners

You have no outside partners here. Your ongoing partners do, or their partners do. You have been together for two years and use no condoms with each other.

Nobody in these groups has routine tests unless a row says so. For MSM that means PrEP without its usual tests, which is a level for comparison and not something people do. Unlike in §1 and §2, MSM here use condoms with outside partners as often as surveys find. So for MSM a ratio to dating mixes the effect of the group with a different routine.

**Steps.** The people with outside partners are one step away if they are your own ongoing partner, two if they are that partner's other ongoing partner, and three if they are one further along the line.

**Closed groups** start today. Your two partners each had five partners a year until now, and nobody has anyone else from today. Those rows count every infection, HPV included.
''')
code(r'''
OPEN = ["group_open_1hop", "group_open_2hop", "group_open_3hop", "group_two_open", "group_three_open"]
TESTING = ["group_two_open_tests", "group_two_open_tests_tell", "group_two_open_tests_doxy"]
CLOSED = ["group_closed_untested", "group_closed_tested"]
UNTESTED_TWO = "Compared with two ongoing partners, each with five, where nobody tests"
ratio_figure(blocks((DATING, OPEN), (DATING + ". Counts every infection, HPV included", CLOSED), (UNTESTED_TWO, TESTING)), PLACES, 0.08, 12,
             "Figure 3.1. Several ongoing partners: expected infections as a ratio to the scenario named above each block\n(median and 90% interval). Other than HPV and trichomoniasis unless the block says otherwise", NOTES)
plt.show()
''')
md(r'''
**Each partner who sees others adds the same amount.** The count adds up what each partner brings, so three partners bring three times what one does. That is built in, and not a finding. What the model adds is the size, against dating (Table 3.3):

- *Men with female partners*: one such partner is about level with dating (1.1, 0.80–1.5), two bring 2.2 times (1.6–3.0) the infections and three 3.3 times (2.4–4.5).
- *Women with male partners*: one brings 0.54 times (0.39–0.72), two are level or higher, and three bring 1.6 times (1.2–2.2).
- *WSW*: two are likely higher (1.4, 0.95–1.9), and three bring 2.0 times (1.4–2.8).
- *MSM*: against the reference man, one, two and three bring 0.19 (0.12–0.26), 0.37 (0.24–0.53) and 0.56 times (0.37–0.79). Against a man without casual partners two read "cannot say" and three read "likely higher".

These are groups in which nobody tests, and the model may overstate infection there (§7).

**Distance helps little, and by the other definition of risk it does not help.** Compare five outside partners three steps away with five one step away. In the main count heterosexual people keep almost nine tenths of the risk. For MSM it falls to 0.58 times (0.38–0.96), and for WSW it likely falls. Under the first-passage reading, which §6 explains, three steps carry *more* risk than one for heterosexual people: 2.7 times (1.3–5.3) for women and 3.1 times (1.4–5.8) for men (Table 3.1). A longer line of people who do not test keeps an infection going. Which definition to use is open, and no data check either figure. Compare one step with three, not with two: along a line of heterosexual partners each step also changes the sex of the person who has the five.

**Testing helps, and doxyPEP helps more.** When all three of you test every three months, the main count falls to between 0.51 and 0.67 times. With doxyPEP as well it falls to between 0.20 and 0.32 times. Neither does anything for HPV, and they do little for trichomoniasis (Table 3.3).

**Against dating, a closed group depends on what you count.** With every infection counted it reads "cannot say" outside MSM: the network calculation puts it below dating and the simple one above (Table 3.3). Part of the reason is that such a group protects little against HPV. On the main count, a group in which both partners tested first reads "lower" for MSM and for men with female partners, and "likely lower" for women with male partners and WSW. The network calculation puts it between 0.12 and 0.37 times, and the simple one between 0.27 and 0.82 (Table 3.2). For MSM even that direction rests on the network model's multipliers (§7).
''')
code(r'''
# Days infected: the one measure on which telling each other shows
days = lambda name: run.risk(name)["days_infected_ex_trich"]
days_ratio = {(s, p): paired_ratio(days(f"{s}@{p}"), days(f"group_two_open@{p}")) for s in TESTING for p in PLACES}
ratio_figure([(UNTESTED_TWO, [(NAMES[s], {p: dict(network=days_ratio[s, p], note=text(days_ratio[s, p])) for p in PLACES}) for s in TESTING])],
             PLACES, 0.002, 3, "Figure 3.2. Two ongoing partners, each with five outside partners a year: the days a year you would spend infected\n"
             "with chlamydia, gonorrhea or syphilis, as a ratio to the same group where nobody tests (median and 90% interval)",
             ("Beside each row: the ratio. Without telling, a diagnosis treats the body site where the infection was found; with it, everyone at every site.", "Table 3.3 has the marks of each scenario."))
plt.show()
''')
md(r'''
**Telling each other shows in the days, not in the count.** People **tell each other** when a diagnosis of one means that all three are treated that day. The main count asks whether an infection that a partner catches gets to you before it is treated. Telling acts after that: it changes how long infection stays in the group. Testing every three months brings the days infected down to between 0.02 and 0.08 times what they are with no testing. If people also tell each other, they fall to about 0.01 times (Figure 3.2).

These are long-run averages for a group that carries on as described. They rest on two choices:

- *What a diagnosis treats.* Here it ends the infection at the body site where it was found, and not at others. The network model follows each body site on its own in this way, and the rates at which people catch infections were worked out with it. A course of antibiotics would usually end the infection everywhere in the person. Which to use is open with the project's owner. With the second, days with gonorrhea fall to between about half and three quarters for heterosexual people in couples and groups, and by less for MSM. But the ratios in Figure 3.2 move by about a fifth at most (appendix Table A5.4, Figure A5.1).
- *When people test.* Each test falls at a random moment. In a simulation, evenly spaced test dates give 1.5 to 2.5 times the days infected of a shared date (appendix Table A6.4, on a middle draw).
''')
code(r'''
display(side_by_side("Table 3.1. Distance: the five outside partners a year are three steps away, compared with one step: expected infections other than HPV and trichomoniasis in the first ÷ in the second, median (90% interval). "
                     "The verdict is on this count. The last column is the ratio in the first-passage reading (section 6). Table 3.3 has the marks of each scenario.", ("group_open_3hop", "group_open_1hop"), first=True))
''')
code(r'''
display(side_by_side("Table 3.2. The closed groups on the main count: expected infections other than HPV and trichomoniasis, as a ratio to dating with five new partners a year, median (90% interval), with the verdict on this count. "
                     "* the verdict does not fit the network ratio.", *((s, "dating_5") for s in CLOSED)))
''')
code(r'''
display(table("Table 3.3. Several ongoing partners: ratio to the scenario named, median (90% interval), 2026. The verdict is on the count named; ‘main count’ is any infection except HPV and "
              "trichomoniasis. The last three ratios are the network calculation's. HPV in the groups of two years is for someone the group has not passed HPV to so far. The other definition of risk gives higher ratios to dating (Figure 6.2). "
              "* the verdict does not fit the network ratio.", *OPEN, *CLOSED, *TESTING))
''')

md(r'''
## 4. A new partner

You start seeing one new ongoing partner today, and have nobody else. You use no condoms with each other. Your partner goes on having five outside partners a year and has no routine tests. The other new partner in Figure 4.1 has nobody new, but has a partner of ten years who has two outside partners a year. Neither of those two tests.
''')
code(r'''
TESTED = ["newpartner_tested_0", "newpartner_tested_7", "newpartner_tested_90", "newpartner_tested_365"]
ratio_figure(blocks((DATING, ["newpartner_untested", "newpartner_has_partner"]), ("Compared with the same new partner, not tested", TESTED)), PLACES, 0.18, 5.5,
             "Figure 4.1. A new ongoing partner: expected infections other than HPV and trichomoniasis,\nas a ratio to the scenario named above each block (median and 90% interval)", NOTES)
plt.show()
''')
md(r'''
**Against dating, only men with female partners get a clear answer.** For them, one new partner who sees others carries more risk than dating five (1.6 times, 1.2–2.2). For women and MSM the two calculations disagree, and for WSW the risk is higher or about the same (Table 4.2).

**A negative test today brings the main count down to 0.59 times (0.51–0.69) for MSM, and to between 0.72 and 0.75 times for everyone else.** It rules out most of what your partner would bring on the first day. It does nothing about what they catch afterwards, which is why it is worth less here than in a couple with nobody else (Figure 5.2). A test from last week is worth almost as much. One from three months ago takes off about a fifth, and one from a year ago under a tenth. The test does not change HPV at all (Table 4.2).

**For women, a partner's long-term partner can matter more than outside partners.** A new partner whose partner of ten years has two outside partners brings them 2.2 times (1.5–3.5) the infections of a new partner who has five. For men with female partners it is about level or higher, for MSM it is likely lower, and for WSW the model cannot say (Table 4.1). Much of what reaches women is chlamydia that the older couple already hold between them on the first day (appendix Table A4.1). This is where the model may count some infection twice (§7).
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
## 5. A new couple settling down

Your partner had five partners a year until today, and from today neither of you has anyone else. You use no condoms with each other. Every infection is counted here, HPV included, because the question is what a couple may still pass between them.
''')
code(r'''
ratio_figure(blocks((DATING + ". Every infection", ["newcouple_untested"]),
                    ("Compared with the new couple, not tested. Every infection", ["newcouple_tested", "couple_years", "couple_long"])), PLACES, 0.004, 4,
             "Figure 5.1. A new couple settling down, with nobody else from now on: every infection counted, HPV included,\nas a ratio to the scenario named above each block (median and 90% interval)", NOTES)
plt.show()
''')
md(r'''
**Most of the risk comes at the start.** In its third year the couple can expect between 0.02 and 0.08 times the infections of its first year, and in its eleventh 0.02 times or less (Table 5.1). By then each infection your partner brought has mostly reached you, been treated or cleared. For someone who has caught nothing so far, little is left.

**For the infections that can be cured this is an assumption, not a result.** For a couple already together with nobody else, the model takes chlamydia, gonorrhea, syphilis and trichomoniasis to be gone. If one of you still had an untreated infection after two years, it would not be counted here. Whether to keep this assumption is open with the project's owner.

**Against dating, treat the untested couple as "cannot say" everywhere.** Outside MSM that is the verdict: the network calculation gives between 0.40 and 0.50 times the infections of dating, and the simple one gives more than dating (Table 5.1). For MSM both calculations say lower (0.38, 0.26–0.54, in the network one). But that direction rests on the network model's multipliers. Without them the ratio is 2.8 (2.1–3.8) (appendix Table A7.1).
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
              ("A new partner who has five others a year: tested ÷ not tested", [(kind, cells("newpartner_tested_0", kind)) for kind, _ in KINDS])], PLACES, 0.005, 2.5,
             "Figure 5.2. What your new partner's negative test on the first day changes, by infection: expected infections\nif they tested ÷ if they did not (median and 90% interval)",
             ("Beside each row: the network calculation's ratio. Tables 4.2 and 5.1 have the marks of each scenario.",))
plt.show()
together = tested_ratio("newcouple_tested", "newcouple_untested", "msm", HERPES_HIV_HBV)
print(f"MSM, a new couple with nobody else, herpes, HIV and hepatitis B together: tested ÷ not tested {text(together['network'])} in the network calculation, {text(together['simple'])} in the simple one")
''')
md(r'''
**What a test takes away depends on the infection** (Figure 5.2). In a new couple with nobody else, your partner's negative test on the first day removes about nine tenths of the chlamydia, gonorrhea and syphilis they would bring. It removes about nine tenths of the HIV for MSM, and nearly all of it for everyone else. It removes between a fifth and a third of the trichomoniasis, because most routine tests leave it out. It changes nothing for HPV, herpes or hepatitis B, which routine tests don't look for.

**For MSM the two calculations differ on how much HIV there is to remove.** Taking herpes, HIV and hepatitis B together, the test leaves 0.99 times (0.96–1.00) in the network calculation and 0.81 times (0.59–0.93) in the simple one (the line under Figure 5.2). The network model gives too little HIV among MSM (§7), so its figure probably understates what the test is worth there.

So the answer turns on what you count. On the main count, the test brings a couple down to between 0.13 and 0.50 times the risk of the same couple untested. With every infection counted, it is only down to between 0.70 and 0.88 times (Table 5.1).
''')
code(r'''
display(table("Table 5.1. A new couple settling down: ratio to the scenario named, median (90% interval), 2026. The verdict counts every infection; ‘main count’ is any infection except HPV "
              "and trichomoniasis. The last three ratios are the network calculation's.", "newcouple_untested", "newcouple_tested", "couple_years", "couple_long"))
''')

md(r'''
## 6. Two ways to read "your risk this year"

For an infection you can catch more than once, there are two sensible definitions.

- **The reach reading** follows each infection that enters the group and asks whether it reaches you. Each one counts once. Everything above uses it unless it says otherwise, and it was chosen as the headline before any result existed.
- **The first-passage reading** is the chance of at least one infection within the year, given that you are not infected today. It includes catching something back from a partner you gave it to, and infections that keep passing between the others.

For herpes, HIV and hepatitis B the two are the same number.

The **reading gap** is the factor by which a ratio changes from one reading to the other. The **limit** is how uncertain the ratio already is: the larger of the width of its 90% interval (upper end ÷ lower end) and the factor between the two calculations. A rule fixed beforehand says that the choice of reading matters when the gap is above the limit. Figure 6.1 shows every scenario in which that happens somewhere.

The figures in this section compare chances, because first passage is a chance. Each chance is first turned into the number of infections that would give it, so that a chance near 100% can still double. For the main count, the reach reading's ratios are then the ones in the figures above.
''')
code(r'''
# Every scenario shown in a figure above, in every place: where does the choice of reading move the ratio by more than the ratio's own uncertainty?
SHOWN = [s for s in NAMES if s not in NOT_SHOWN]
shown = results[results.scenario.isin(SHOWN)]
over = shown[shown.over.astype(bool)]
assert (over.measure == MAIN).all()      # the figure and the table below name that count
def reading_cell(s, p, a="reach", b="first", limit=True):
    if (s, p) not in results.index:
        return None
    r = results.loc[(s, p)]
    return dict(reach=r[a], first=r[b], note=f"{text(r[a]).split(' ')[0]}\n{text(r[b]).split(' ')[0]}" if not limit else f"gap ×{r.E:.2f} {marks(r)}\nlimit ×{r['T']:.2f}" if r.over else f"within the limit\n{marks(r)}")
rows_over = [s for s in SHOWN if s in set(over.scenario)]
under = lambda ref: [(NAMES[s], {p: reading_cell(s, p) for p in PLACES}) for s in rows_over if results.loc[(s, "msm")].reference == ref]
readings_figure([(DATING, under("dating_5")), (UNTESTED_TWO, under("group_two_open"))], PLACES, 0.08, 12,
                "Figure 6.1. The two readings, for every scenario in which the gap between them is above the limit in at least one\nplace: chance of any infection except HPV and trichomoniasis, as a ratio (median and 90% interval)",
                ("Beside each row, where the gap is above the limit: both, as factors. Then the marks: † several at once, ‡ carries more than the population; in brackets, for HPV only.",))
plt.show()
print(f"{len(over)} of {len(shown)} rows are above the limit: " + ", ".join(f"{PLACES[p]} {int((over.place == p).sum())}" for p in PLACES)
      + f". Not computed: {int(shown.E.isna().sum())}.")
''')
code(r'''
rows = [{"scenario": NAMES[r.scenario], "place": PLACES[r.place], "compared with": NAMES[r.reference], "ratio, reach reading": text(r.reach), "ratio, first-passage reading": text(r["first"]),
         "reading gap": f"{r.E:.2f}", "limit": f"{r['T']:.2f}", "the limit comes from": "the width of the interval" if r.W >= r.D else "the factor between the calculations", "marks": marks(r) or "–"} for _, r in over.iterrows()]
display(pd.DataFrame(rows).set_index(["scenario", "place"]).style.set_caption(
    "Table 6.1. Where the choice of reading moves a ratio by more than its uncertainty: chance of any infection except HPV and trichomoniasis, network calculation, median (90% interval). "
    "Marks: † several at once, ‡ carries more than the population; in brackets, for HPV only."))
''')
md(r'''
**The choice matters in 13 of 125 comparisons, 11 of them for heterosexual people** (Table 6.1). They are of three kinds:

- **Infections that can circulate.** Where nobody tests and the group is a line or has three partners, first passage gives a higher risk. It can change the answer: with the outside partners two steps away, women's ratio to dating moves from 0.74 (0.55–0.87) to 1.4 (0.82–2.1), and men's from 0.67 (0.50–0.81) to 1.6 (0.90–2.5). Among MSM the gap is below the limit in these groups.
- **Testing in a group.** Testing looks better under first passage: 0.47 times (0.37–0.58) and not 0.67 for women, 0.34 (0.29–0.41) and not 0.57 for men. It stops infections from circulating. For MSM the choice matters only where people also tell each other, where it is 0.52 (0.43–0.62) and not 0.67.
- **You with five outside partners a year.** The gap is small (a factor of 1.1 to 1.2), but this ratio is so precise that even a small gap is above its limit.

**The headline stays the reach reading until the project's owner decides.** Neither reading is wrong. First passage has a weakness of its own. It starts from your being uninfected today. If your partners pass infections to you readily, you are uninfected today mostly when none of them is infected. So raising a risk to you can lower the first-passage figure.

**One thing was changed after the first results had been seen.** The rule was written for a version of the first-passage calculation in which a person is either infected or not. The version used here follows each body site separately. It agrees with a simulation of the same groups in 209 of 216 checks, and the earlier version in 93 (appendix Table A6.1). The change is Claude's, and it is open with the project's owner. Under the earlier version the choice of reading would matter in 15 comparisons (appendix Table A5.1).
''')
code(r'''
HPV_ROWS = ["couple_yours_2", "couple_theirs_known_2", "couple_theirs_affair_2", "couple_both_known_2", "group_open_1hop", "group_two_open", "group_three_open", "newpartner_untested"]
readings_figure([(DATING, [(NAMES[s], {p: reading_cell(s, p, "hpv_reach", "hpv_first", limit=False) for p in PLACES}) for s in HPV_ROWS])], PLACES, 0.04, 8,
                "Figure 6.2. The two readings for HPV: chance of a new HPV infection, as a ratio to dating with five new partners a year\n(median and 90% interval)",
                ("Beside each row: the two medians, reach reading first. Tables 2.2, 3.3 and 4.2 have the marks of each scenario.",))
plt.show()
''')
md(r'''
**For HPV the readings differ in most established couples and groups** (Figure 6.2). The reach reading asks for your risk given that the group has not passed HPV to you so far, which after years together is mostly small. First passage lets you have had it and cleared it. With three ongoing partners, women's ratio to dating is 1.3 (0.87–1.9) under the reach reading and 3.7 (1.7–7.1) under first passage (appendix Table A2.2). For a new partner the two nearly agree.
''')

md(r'''
## 7. How far to trust this

| | Which results | Why |
|---|---|---|
| **The direction holds** | What testing, doxyPEP, a partner's negative test and time together change within one kind of couple or group | It is the same under both readings (appendix Table A2.1), and with or without the network model's multipliers (appendix Table A7.1). The size is less firm (§6), and no data check it |
| **Depends on an open choice** | Lines of partners, and groups of three, where nobody tests | Which reading of risk to use (Table 6.1) |
| | MSM against dating | Which reference man to compare with (Table 7.1) |
| | HPV in couples and groups of some years | Which reading of risk to use (Figure 6.2) |
| | Days infected | What a diagnosis treats, and when people test (§3) |
| **Not to be relied on** | A new partner, a new couple or a closed group, against dating | The calculations often disagree, and 14 such ratios change side without the multipliers (appendix §A7) |
| | The size of any result for a group | No data |
| | Anything for WSW beyond direction | Several of the inputs that matter most are assumed (appendix Table A7.5) |

**What checks the model**

- *The network model.* Someone with nobody named in their scenario gets exactly the network model's own figures (appendix Table A3.1).
- *A simulation* that follows the same groups person by person and event by event. It shares the model's inputs, so it can test the arithmetic, and says nothing about the world. It covers six scenarios, two places and two infections. In 209 of 216 checks it agrees with what the model says about the group followed as a whole (appendix Table A6.1). It agrees with the reach of single infections, which the headline adds up, in 266 of 312. The model is too high in 33 of the others, mostly for chlamydia, and too low in 13 (appendix Table A6.3).
- *The simple calculation*, for everything outside the group.

**What nothing checks**

- How easily an infection passes within a named partnership over the years. Both calculations share it. Tests against studies of couples are planned and have not been run.
- Any result for a group of several ongoing partners. We know of no data.

**Where the verdict among MSM does not fit the ratio drawn.** The reference man has casual partners, and the simple calculation has none. The rule therefore takes them away from the reference before it compares the calculations. Where you have casual partners yourself, that leaves them on one side only.
''')
code(r'''
# Where the verdict among MSM does not fit the ratio drawn, and the rows where you have casual partners yourself
msm = results[(results.place == "msm") & results.scenario.isin(SHOWN)]
odd = msm[msm.contradicts.astype(bool) | msm.network_only.astype(bool)]
rows = [{"scenario": NAMES[r.scenario], "ratio drawn (network)": text(r.network), "ratio the verdict uses (network)": text(r.like), "simple calculation": simple_text(r),
         "verdict by the rule": r.verdict, "fits the ratio drawn": "no" if r.contradicts else "yes", "verdict on the ratio drawn, network alone": verdict((r.network[1], r.network[0], r.network[2]))}
        for _, r in odd.iterrows()]
display(pd.DataFrame(rows).set_index("scenario").style.set_caption(
    "Table 7.1. MSM: the verdict by the rule, and what it would be on the ratio drawn. Rows where the two do not fit, and every row in which you have casual partners yourself. "
    "Compared with dating, five new partners a year; median (90% interval)."))
''')
md(r'''
**The five rows that do not fit would all read "lower" on the ratio drawn.** In two of them, both with casual partners of your own, the rule gives the wrong answer to the question a reader would ask. In the other three it answers a different question: how you compare with a man who has no casual partners. The rule was fixed before the results, so it is applied as written. Whether to change it is open with the project's owner.
''')
code(r'''
# A count of verdicts and marks, by place and by what the scenario is compared with
VERDICTS = ("lower", "likely lower", "lower or about the same", "about the same", "higher or about the same", "likely higher", "higher", "cannot say")
apart = shown.reference == "dating_5"
rows = [{"": label, "comparisons": len(g), **{v: int((g.verdict == v).sum()) for v in VERDICTS}, "verdict does not fit the ratio drawn": int(g.contradicts.sum()),
         "several at once": int(g["several at once"].map(bool).sum()), "several at once, for an infection other than HPV": int(g["several at once"].map(lambda ks: any(k not in HPV for k in ks)).sum()),
         "carries more than the population": int(g["carries more"].map(bool).sum())}
        for label, g in [(PLACES[p], shown[shown.place == p]) for p in PLACES] + [("All", shown), ("All, against dating", shown[apart]), ("All, against another couple, group or new partner", shown[~apart])]]
display(pd.DataFrame(rows).set_index("").style.set_caption("Table 7.2. How many of the comparisons in Figures 1.1 to 5.1 have each verdict, and how many carry each mark."))
print(f"This notebook ran in {(time.time() - START) / 60:.0f} minutes; its peak memory was {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** (30 if sys.platform == 'darwin' else 20):.1f} GB.")
''')
md(r'''
**Against dating, 50 of 85 comparisons have a clear verdict** (Table 7.2). Two of those are the MSM rows in which the rule gives the wrong answer. Twelve read "cannot say", and all but one of them set a new partner, a new couple or a closed group against dating. They depend on how much risk dating carries, which is where the two calculations differ.

**Agreement means less in the other 40.** They set one group against another, or a tested partner against an untested one, and 36 of them read "lower". There the two calculations share nearly everything that differs between the two scenarios. So their agreement is not a check. Only the simulation, and the planned tests against studies of couples, bear on those results.

**What matters most**

1. **What comes from outside is only as good as the network model.** It gives too little HIV among MSM, and is off in both directions for chlamydia and gonorrhea at the urethra. Among heterosexual people, chlamydia probably rises faster with partner count than it says, and nothing checks how high heterosexual people's risk is. Nothing checks anything for WSW. Its inputs were corrected after some of its misses had been seen (network notebook, §5).
2. **Two of its adjustments have no clear meaning.** It multiplies infection rates to match surveys, and those multipliers cover for whatever is missing. They can decide the direction of an answer: without them, 16 of the appendix's 132 ratios go from one side of "same" to the other. Two of those read "lower" or "likely lower" here, both for MSM: the new couple, and the closed group whose partners tested first (appendix Table A7.1). The model also lets risk rise more slowly than the number of partners. That is a pattern between people, with no known cause, and says nothing certain about one person who adds partners.
3. **Which reading of risk is the headline is open.** In 13 of 125 comparisons it moves the answer by more than its uncertainty (§6).
4. **Couples and groups where nobody tests may be overstated.** Take a woman and a male partner of ten years who has two outside partners a year and does not test. In the model he has chlamydia 23% (15–34) of the time. Among men like him in the population it is 6.2% (4.5–8.5) (appendix Table A4.3). The infection passes back and forth in the couple, on top of outside rates that were already matched to surveys. Whether that counts some of it twice is open. It bears on every row above in which nobody tests.
5. **Several at once.** In 37 of the 125 comparisons an infection other than HPV is often present in the group, mostly among heterosexual people (Table 7.2). There the main count is least accurate, and may be too high.
6. **Some behaviour is assumed**: how often people have sex with an ongoing partner (about 53 times a year, 30–79, appendix Table A1.1), and that WSW couples have sex as often as heterosexual ones.

The rules behind these choices, and which of them the project's owner has made, are in [docs/scenario_model.md](docs/scenario_model.md). Its "Limitations" section has the full list, and this section the ones that matter most.
''')


def main():
    nb.main(__doc__, timeout=3600)


if __name__ == "__main__":
    main()
