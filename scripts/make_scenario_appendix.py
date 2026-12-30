"""Generate scenarios_appendix.ipynb, the analysis behind scenarios.ipynb, from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_scenario_appendix.py              # write scenarios_appendix.ipynb without outputs
    .venv/bin/python scripts/make_scenario_appendix.py --execute    # ... and execute it in place
    .venv/bin/python scripts/make_scenario_appendix.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_scenario_appendix.py --quick      # check a change: scenarios_appendix.quick.ipynb, 300 draws, short simulations

It runs the same model on the same draws as the results notebook (SETUP, RUN and NOTIFY are imported from make_scenario_notebook.py), so a
number here and the same number there are identical. Sections, tables and figures are numbered A1, A2, ...; the results notebook's
are 1, 2, .... The rules it applies were fixed before any result: docs/scenario_model.md, "Rules fixed before the numbers".

The text is hand-written from the notebook's own outputs: update it here when results move.
"""

from __future__ import annotations

from make_scenario_notebook import NOTIFY, RUN, SETUP
from nbgen import Notebook

nb = Notebook("scenarios_appendix.ipynb")
md, code = nb.md, nb.code

md(r'''
# The scenario model: appendix

*The analysis behind [scenarios.ipynb](scenarios.ipynb), the results notebook.*

This notebook is for looking things up and for judging how far the results can be trusted. It runs the same model on the same 4,000 draws of the uncertain inputs as the results notebook, so a number that appears in both is identical. A section, table or figure with an A in its number is here; one without is in the results notebook.

| Section | What it establishes |
|---|---|
| A1 | What each place, routine and scenario means |
| A2 | Every scenario in every place, with both calculations and both readings |
| A3 | The model gives the two existing models' own figures where it should |
| A4 | What each person in a group brings, and what a partner of many years carries |
| A5 | What depends on how the group is followed |
| A6 | Whether a simulation of the same groups agrees |
| A7 | What the results owe to the model's own choices |
| A8 | Which questions a tool built on this model would ask |
| A9 | Tests against studies of couples |
| A10 | What notifying partners does, both ways a diagnosis can clear, and which expectations held |

**Words used throughout**

- A **scenario** is one described situation: **you**, whose risk is counted, and the people you are with. The people described are the **group**. Anyone in it other than you is a **named person**.
- A **place** is the population you belong to: men who have sex with men (MSM), women with male partners, men with female partners, or women who have sex with women (WSW).
- **Outside partners** are anyone's new partners who are not described. They come from the network model's population. A group is **closed** if nobody in it has any.
- Everyone in a couple or a group has a **past**: the number of new partners a year they had until they joined. It says what they carried on that day.
- A **couple** is a main partnership. An **ongoing partner** is someone you go on seeing who is not a main partner. **Casual partners** are men a man sees again who are not described in the scenario.
- Every result is a ratio to another scenario, the **reference**. Unless a table says otherwise that is someone dating, with the usual number of new partners a year for their place (results notebook, Table 1.1).
- The **main count** is infections other than HPV and trichomoniasis.
- The **network calculation** is the result: it takes outside partners from the network model. The **simple calculation** is the check: every outside partner has the infections surveys find.
- The **verdict** puts the two calculations together in words, such as "lower" or "cannot say" (results notebook, §1). Where a scenario has no risk at all, it says so in words and there is no ratio. For MSM it uses the ratio to a man without casual partners, because the simple calculation has none. A star marks a verdict that does not fit the ratio drawn.
- The **reach reading** counts each infection that enters the group once, and asks whether it reaches you. It is the headline. The **first-passage reading** is the chance that you are infected at least once within a year, given that you are not infected today.
- Two **marks** are warnings and change no number. *Several at once*: an infection is often present in the group, so the main count may be too high. *Carries more than the population*: a partner of some years ends up with a lasting infection more often than people with their past.
- **Median (90% interval)**: the middle of the 4,000 draws, and the range that holds the middle nine tenths of them.

**What limits everything here.** The outside partners come from the [network model](network.ipynb), so its weak points are this model's too. It multiplies infection rates to match surveys, and those multipliers have no clear meaning. Its slow rise of risk with partner count is a pattern between people, not a finding about one person. Its inputs were corrected after some of its misses had been seen. The results notebook lists the other limits (§9).

**What was left out to keep the run short.** Only the simulations use fewer draws than the results notebook: three each. The one that checks the model (§A6) covers six of the 59 scenarios, two places and two infections. The model's other options (§A7) are run on a few scenarios each, except that the multipliers are taken out of every comparison the results notebook shows.

The project's owner decided that partner counts follow from who the people are, that a couple starts with some rate of infection from before they met, that suppressed HIV is not passed on, that someone who has not said they have HIV does not know it, that a man who is dating has casual partners, and which infections the main count leaves out. The owner's decisions about notification are in §7 of the results notebook. Unless a line says otherwise, every other choice described here is Claude's, and the owner has not reviewed it.
''')

code(SETUP)
code(RUN)

code(r'''
# What this appendix adds to the two cells above, which are the results notebook's own
import itertools
from concurrent.futures import ProcessPoolExecutor
from safer import Cell, PersonRun
from safer.model import CURABLE
from safer.scenario import Partnership, Person, Scenario, Status, engine, load_inputs, screen, variations
from safer.scenario.figures import gap_figure, inputs_figure, reach_figure, simulation_figure
from safer.scenario.run import CARRIES_MORE, CROWDED, _change, _factor, _levels_left, outcome
from safer.scenario.sim import SimOptions, extract, simulate_rates

pd.set_option("display.max_rows", 400)
inputs = {x.name: x for x in load_inputs(ds)}
SIM_SCALE = 0.1 if QUICK else 1.0                              # length of the simulations, as a share of the committed run's
WITHIN = 0.15                                                  # the model agrees with the simulation within this share of it, or within three standard errors: written before the first simulation was run
lumped = counted                                               # the quicker way of following the group (section A5): the counts are the same, so what needs only counts uses it
for which in ("low", "high"):
    check.add(*recounted(which).values())                      # the simple calculation of the low and high numbers of partners, for their verdicts (Table A2.3)
compared = results[results.reference.notna()]
assert (results.scenario.nunique(), len(results), len(compared), len(NOTIFICATION), len(inputs)) == (42, 152, 148, 17, 39)       # the numbers that the text of both notebooks gives
# each place's system, side, own routine, act profile and partner pool, as the network and strategy notebooks name them
WHO_IS = {"msm": ("msm", "men", "quarterly", "versatile_anal", "msm"), "het_women": ("het", "women", "unscreened", "receptive_vaginal", "msw"),
          "het_men": ("het", "men", "unscreened", "insertive_vaginal", "wsm"), "wsw": ("wsw", "women", "unscreened", "wsw", "wsw")}
names_of = lambda ks: ", ".join(PATHOGEN_LABELS[k] for k in ks) or "–"
small = lambda v: "0" if v == 0 else "<0.001" if v < 0.001 else f"{v:.2g}"
percent = lambda x: "0%" if not np.any(x) else (lambda q: f"{small(q[1])}% ({small(q[0])}–{small(q[2])})")(100 * np.quantile(x, (0.05, 0.5, 0.95)))
def number(x):
    """a single figure as text, two or three significant digits"""
    return "–" if x is None or np.isnan(x) else "∞" if np.isinf(x) else "0" if x == 0 else f"{x:.0f}" if abs(x) >= 100 else f"{x:.3g}" if abs(x) >= 1 else f"{x:.2g}"
apart = lambda x: "none" if x == 0 else "under 10⁻¹²" if x < 1e-12 else number(x)          # a difference that is only the rounding of the arithmetic, in words
def simulated_together(jobs):
    """what `simulate_rates` gives for each (what to simulate, options), in four processes; they hold no populations"""
    with ProcessPoolExecutor(4) as pool:
        return list(pool.map(simulate_rates, *zip(*jobs)))
def show(rows, index, caption):
    display(pd.DataFrame(rows).set_index(index).style.set_caption(caption))
''')

# ---------------------------------------------------------------------------------------------------------------- A1
md(r'''
## A1. The scenarios at a glance

Table A1.1 says what a place stands for, Table A1.2 what people do with partners outside the group, and Table A1.3 who is in each scenario. All three show the file the model itself runs from (`safer-dataset/data/scenarios.yaml`). The numbers and the wording are Claude's choices, and so is the reference.

**One detail matters for MSM.** The tests of a named person check every body site. In the network model's population, only a share of the men who test every three months have the throat and rectum checked. So a named man's tests find more than the population's do. Whether named men should be tested as the population is tested is open with the project's owner.

**People's numbers of partners are words in the file**, such as "usual" or "before". Each stands for a number that depends on who the person is. Table 1.1 of the results notebook has the numbers and says where they come from.
''')
code(r'''
rows = []
for place, here in raw["places"].items():
    system, side, *_ = WHO_IS[place]
    pair = run._encounters(system, Partnership("you", "partner", here["couple_encounters"]))
    test = nw.net["behaviours"][here["routine"]]["testing_interval_days"]
    rows.append({"place": PLACES[place], "with outside partners you use": {"msm": "no condoms, PrEP", "wsw": "condoms as often as surveys find (no effect between women in the model)"}.get(place, "condoms as often as surveys find"),
                 "you are tested": f"every {test} days" if test else "only for symptoms", "when dating you also have": "casual partners you see again" if here.get("dating_ongoing") else "nobody else",
                 "sex a year in a couple": text(interval(pair)), "sex a year with an ongoing partner who is not a main partner": text(interval(nw.g("ongoing_encounters_per_year")))})
show(rows, "place", "Table A1.1. The four places: what each stands for unless a scenario says otherwise. Sex a year: median (90% interval) over the draws. WSW couples have the figure of heterosexual ones, by assumption.")
''')
code(r'''
def in_words(p):
    """a routine's parts, as a person would say them"""
    out = [{"none": "no condoms", "realistic": "condoms as people use them", "always": "condoms always"}[p.get("condoms", "none")]]
    out.append(f"tests every {p['testing_interval_days']} days" if p.get("testing_interval_days") else "no routine tests")
    if p.get("prep"):
        out.append({"oral_typical": "PrEP, typical adherence", "oral_high_adherence": "PrEP, high adherence"}[p["prep"]])
    return ", ".join(out + ["doxyPEP"] * bool(p.get("doxypep")) + ["hepatitis B and HPV vaccines"] * bool(p.get("vaccines")))
ROUTINE = {"place": "as the place", "tests_none": "no tests", "tests_yearly": "yearly tests", "tests_quarterly": "tests every 3 months", "tests_quarterly_doxy": "tests every 3 months, doxyPEP",
           "affair": "outside partners not known about", "outside_bare": "no condoms outside", "outside_always": "condoms always outside", "prep_off": "no PrEP", "prep_typical": "PrEP, typical adherence",
           "prep_high": "PrEP, high adherence", "doxy_off": "no doxyPEP", "doxy_on": "doxyPEP", "vaccinated": "vaccinated"}
rows = []
for name, r in raw["routines"].items():
    at = r.get("by_place", {})
    rows.append({"routine": ROUTINE[name], "MSM": in_words(at.get("msm", r)), "the other three places": in_words(at.get("default", r))})
show(rows, "routine", "Table A1.2. The routines a scenario can give a person: what they do with partners outside the group. Vaccination is that of a 25-year-old of 2026 unless the routine names the vaccines. "
     "Several rows say the same thing: each input of section A8 names its own levels.")
''')
code(r'''
COUNT_WORDS = {"few": "few", "usual": "the usual number", "many": "many", "before": "as before a couple or closed group", "sees_others": "as someone who sees others"}
KNOWN = {"positive": "has herpes", "positive_suppressive": "has herpes, takes daily medicine", "suppressed": "has HIV, suppressed", "on_treatment": "has HIV, on treatment", "untreated": "has HIV, not treated"}
INSIDE = {"none": "no condoms", "routine": "condoms as with others", "always": "condoms always", 0.5: "condoms half the time"}
def of_person(p, here, closed=False):
    """a person of the file in words: outside partners, past, routine, and what is known of them"""
    n, past, status = p.get("partners", 0), p.get("partners_before"), p.get("status", {})
    say = lambda x: COUNT_WORDS.get(x) or f"{x:g} a year"
    out = ["nobody outside" if closed or n == 0 else f"outside: {say(n)}", ROUTINE[p.get("routine", "place")]]
    past = n if past is None and closed else past
    if past is not None:
        out.insert(1, f"past: {say(past)}")
    if p.get("ongoing", here) not in (None, 0):
        out.append("casual partners (MSM)")
    if "tested_days_ago" in status and status["tested_days_ago"] is not None:
        out.append(f"tested negative {status['tested_days_ago']} days ago" if status["tested_days_ago"] else "tested negative today")
    return ", ".join(out + [KNOWN[status[k]] for k in ("hsv2", "hiv") if status.get(k)])
TOGETHER = {"new": "starts today", "years": "2 years", "long": "10 years"}
NOTIFIED = {"poor": "poor", "usual": "usual", True: "perfect"}
rows = []
for name, s in raw["scenarios"].items():
    group = s.get("group", {})
    met = lambda n: n if n in ("you", "partner") else f"person {n}"
    first = next(p for p in ("het_women", *PLACES) if f"{name}@{p}" in scenarios)
    sc = scenarios[f"{name}@{first}"]
    rows.append({"scenario": NAMES[name], "in the file's own words": sc.label, "you": of_person(s["you"], None if s.get("partnerships") else "place", group.get("closed")),
                 "named people": "; ".join(f"{met(n)}: {of_person(p, None, group.get('closed'))}" for n, p in s.get("people", {}).items()) or "nobody",
                 "partnerships": "; ".join(f"{met(ps['between'][0])} and {met(ps['between'][1])}, {'couple' if ps['encounters'] == 'place' else 'ongoing'}, {TOGETHER[ps['together']]}, {INSIDE[ps['condoms']]}" for ps in s.get("partnerships", [])) or "–",
                 "group": ", ".join((["closed"] if group.get("closed") else ["open"] if group else []) + ["all tested on joining"] * bool(group.get("tested_on_joining")) + ([f"{NOTIFIED[group['tell']]} notification"] if group.get("tell") else [])) or "–",
                 "counts": COUNTS[sc.measure], "compared with": "nothing: the reference" if name == raw["reference"] else NAMES[sc.reference.split("@")[0]],
                 "places": "all four" if len(s["places"]) == 4 else ", ".join(PLACES[p] for p in s["places"])})
show(rows, "scenario", f"Table A1.3. The {len(rows)} scenarios, as the file has them. Outside: new partners a year while in the group. Past: the same until they joined, in the words of Table 1.1 of the results notebook. Someone with no past given is dating, or has a past like their present. "
     "The file's own words are those for women with male partners, or for MSM where the scenario is only for them; elsewhere the numbers in them can differ. A couple has sex as often as Table A1.1 says; an ongoing partner who is not a main partner, about once a week. "
     "Closed: nobody has had anyone outside since they joined. Notification: partners are notified of a positive test. Perfect: a diagnosis of one treats everyone the same day. Usual: each step can fail, about as often as studies find. Poor: as often as in the worst of them.")
''')

# ---------------------------------------------------------------------------------------------------------------- A2
md(r'''
## A2. Every scenario in every place

There are 148 comparisons: each of the 41 scenarios other than the reference, in every place it applies to. The file has 17 more scenarios, about partners who notify each other. They are in §A10 and the results notebook's §7, and are not counted here. The results notebook shows 145 of the 148. It leaves out one couple, in three places: you take PrEP, and your partner of two years has HIV, is on treatment, and nobody knows whether it is suppressed. Its ratio misleads: for MSM it is no lower than without PrEP (Table A2.1). The risk is for someone not infected so far. Two years without infection suggest that your partner is suppressed, but they suggest it less if you took PrEP. The results notebook shows PrEP for a new partnership instead (Table 5.2).

Table A2.1 is the full version of the results notebook's figures. Table A2.2 splits it into the main count, HPV and trichomoniasis. Table A2.3 repeats every comparison with fewer and with more partners.

Two columns of Table A2.1 need a definition. The **reading gap** is the factor by which a ratio would change if first passage replaced the reach reading. The **limit** is the larger of two factors: the width of the ratio's 90% interval (upper end ÷ lower end), and the gap between the two calculations. A factor of 1 means no gap, or no uncertainty. Where the reading gap is above the limit, which reading is used matters more than the uncertainty.

**Days infected are for the coming year** in a couple or group, from where it stands today. For someone dating they are the network model's long-run figure. So a ratio of days between a group and dating sets one year against a long run. Between two groups it compares like with like.
''')
code(r'''
def every_column(t):
    """a row of Table A2.1 for each comparison in `t`"""
    return [{"scenario": NAMES[r.scenario], "place": PLACES[r.place], "compared with": NAMES[r.reference], "counts": COUNTS[r.measure], "network calculation": network_text(r),
         LIKE: like_text(r), "simple calculation": simple_text(r),
         "verdict": words_of(r) + (" (network only)" if r.network_only else ""), "chance, reach reading": text(r.reach), "chance, first passage": text(r["first"]),
         "reading gap": number(r.E) + (" ▲" if r.over else ""), "limit": number(r["T"]), "days infected": text(interval(run.risk(f"{r.scenario}@{r.place}")["days_infected_ex_trich"])),
         "several at once": names_of(r["several at once"]), "carries more than the population": names_of(r["carries more"])} for _, r in t.iterrows()]
show(every_column(compared), ["scenario", "place"], "Table A2.1. Every comparison: ratio to the scenario it is compared with, median (90% interval). The ratio the verdict uses is to the reference man without his casual partners. "
     "* the verdict does not fit the network ratio. Network only, not used: the simple calculation has no casual partners seen again. Each chance is first turned into the number of infections that would give it, so that a chance near 100% can still double. "
     "▲ the reading gap is above its limit; “–”: no limit, because the scenario has no risk. Days infected: with chlamydia, plus those with gonorrhea, plus those with syphilis, so the sum can be more than 365. For a couple or group they are for the coming year; for someone dating they are a long-run average. They are nobody's own figure.")
''')
code(r'''
def of_reference(r, key):
    a, b = run.risk(f"{r.scenario}@{r.place}")[key], run.risk(f"{r.reference}@{r.place}")[key]
    return "0" if not a.any() else text(paired_ratio(a, b)) if b.any() else "none"
def by_infection(t):
    """a row of Table A2.2 for each comparison in `t`"""
    return [{"scenario": NAMES[r.scenario], "place": PLACES[r.place], "compared with": NAMES[r.reference], "main count": text(r.main), "main count, simple": text(r.main_simple), "HPV": text(r.hpv),
         "HPV chance, reach reading": text(r.hpv_reach), "HPV chance, first passage": text(r.hpv_first), "trichomoniasis": text(r.trichomoniasis) if r.place != "msm" else "–",
         "days infected": of_reference(r, "days_infected_ex_trich"), "infections a year, reinfections counted": of_reference(r, "per_year_ex_trich")} for _, r in t.iterrows()]
show(by_infection(compared), ["scenario", "place"], "Table A2.2. The main count, HPV and trichomoniasis separately, as ratios to the scenario each is compared with: median (90% interval). Network calculation unless the column says otherwise. "
     "The last two columns are for chlamydia, gonorrhea and syphilis: over the coming year for a couple or a group, and the network model's long-run figure for someone dating. “None”: the scenario it is compared with has none. Table A2.1 has the marks.")
''')
code(r'''
above = compared[compared.over.astype(bool)]
number_of = {s: i + 1 for i, s in enumerate(dict.fromkeys(above.scenario))}
limited = compared[compared["T"].notna()]                      # without a risk there is no limit, and nothing to draw
points = [(r.place, r["T"], r.E, number_of[r.scenario] if r.over else None) for _, r in limited.iterrows()]
key = [f"{i}  {NAMES[s]}" for s, i in number_of.items()]
gap_figure(points, PLACES, "Figure A2.1. The gap between the two readings of risk against its limit, one point for each comparison",
           ["Shaded: the gap is above the limit, so which reading is used matters more than the uncertainty. Not drawn: "
            f"the {len(compared) - len(limited)} comparisons with a partner whose HIV is suppressed, who has no risk. The numbered comparisons:", *key], top=12)
plt.show()
shown_there = compared[~compared.scenario.isin(NOT_SHOWN)]
print(f"{len(above)} of {len(compared)} comparisons are above the limit; not computed: {int(compared.E.isna().sum())}. The results notebook leaves out {len(compared) - len(shown_there)} of them, and counts "
      f"{int(shown_there.over.sum())} of {len(shown_there)}.")
''')
code(r'''
# Every scenario that uses a number of partners which is not well known, at its low, usual and high value (Table 1.1 of the results notebook), with the verdict at each
uses = lambda s: {p.get(key) for p in (s["you"], *s.get("people", {}).values()) for key in ("partners", "partners_before")} & {"before", "sees_others"}
rows, turns = [], []
for (short, place), r in compared.iterrows():
    if not uses(raw["scenarios"][short]):
        continue
    at = {}
    for which in ("low", "usual", "high"):
        sc = counted.scenarios[f"{short}@{place}" + ("" if which == "usual" else f", {which}")]
        at[which] = compare(counted, sc.name, sc.reference, check=check)
    ways = {which: direction(c["network_ratio_median"]) for which, c in at.items()}
    said = {which: c["verdict"] for which, c in at.items()}
    side = {"lower", "higher"} <= set(ways.values())
    if side:
        turns.append(f"{NAMES[short]} ({PLACES[place]})")
    rows.append({"scenario": NAMES[short], "place": PLACES[place], "compared with": NAMES[r.reference], "counts": COUNTS[r.measure],
                 **{f"network calculation, {which} number": c["verdict"] if c["verdict"] in NO_RISK else text(statistics(c, "network")) for which, c in at.items()},
                 **{f"verdict, {which} number": c["verdict"] + ("*" if contradicts(c["network_ratio_median"], c["verdict"]) else "") + (" (network only)" if c["calculations"] == "network only" else "") for which, c in at.items()},
                 "what changes": "the ratio goes from one side of “same” to the other" if side else "between same and one side" if len(set(ways.values())) > 1 else "the verdict only" if len(set(said.values())) > 1 else "nothing"})
show(rows, ["scenario", "place"], "Table A2.3. The same comparisons with fewer and with more partners. Two numbers are changed together, for everyone who has them: how many partners someone had before a couple or a closed group began, and how many a partner who sees others has. "
     "Low, usual and high are in Table 1.1 of the results notebook. A scenario compared with another couple, group or new partner is compared with that one at the same numbers; dating keeps the usual number. Ratio, median (90% interval). * the verdict does not fit the network ratio. Table A2.1 has the marks.")
t = pd.DataFrame(rows)
print(f"{len(t)} comparisons use one of these numbers. " + "; ".join(f"{what}: {n}" for what, n in t["what changes"].value_counts().items()) + ".")
print("From one side to the other: " + ("; ".join(turns) or "none"))
''')
md(r'''
**The choice of reading matters in 3 of the 148 comparisons** (Figure A2.1). All three set a couple who have been together for years, with nobody else, against the same couple on its first day: after two years for women with male partners and for men with female partners, and after ten years for the men. In both readings the risk falls a long way, but less in first passage. For women after two years the ratio is 0.043 (0.023–0.063) in the reach reading and 0.16 (0.12–0.20) in first passage (Table A2.1). The difference comes mostly from HPV (Table A2.2).

**The last two columns of Table A2.2 show what the main count leaves out.** The main count takes each infection that enters the group once. These columns also count catching one back from a partner, and an infection that stays in the group.

- A woman in a couple with two outside partners of her own has a main count of 0.81 (0.76–0.85) times that of someone dating. With reinfection counted she has 1.4 (1.2–1.6) times the chlamydia, gonorrhea and syphilis, and 2.2 (1.7–2.9) times the days infected.
- A man with three ongoing female partners in a group where nobody tests would be infected for 204 (109–290) days of the coming year, added over the three infections (Table A2.1). That is 7.4 (4.0–11) times as many as someone dating, and probably more than is plausible. The model lets infections pass back and forth without limit, and some of that may be counted twice (§A4).

**How many partners people have decides some answers** (Table A2.3). With the low and the high number in place of the usual one, 6 of the 140 comparisons that use such a number go from one side of "same" to the other. They are one ongoing partner who sees others, and the same with that person three steps away (both for men with female partners); two and three ongoing partners who see others (both for women with male partners); and an untested new partner who sees others (men with female partners, and WSW). All six are against dating. For these the answer depends on how many partners the people involved have. Comparisons between two groups, two couples or two new partners keep their direction: none of those 62 changes side, and 58 don't change at all.
''')

# ---------------------------------------------------------------------------------------------------------------- A3
md(r'''
## A3. Against the two existing models

Someone with nobody named should have exactly the risk the [network model](network.ipynb) and the [strategy model](prevention_strategy.ipynb) give the same person. One named partner should bring what the network model gives for an ongoing partner, or for a member of a closed group. These tables test that. They check the arithmetic and say nothing about whether the shared inputs are right.

**The first day is left out in Tables A3.2 and A3.3.** The network model has no first day: its partnerships have always existed. So the scenario model is run there in the same way, and not from the day the two people met.

**One difference is left in.** In this model some treatments of a curable infection fail. In the network model they always work. So a named partner stays infected a little longer here, and brings slightly more of the infections that can be cured.
''')
code(r'''
def dating(place, routine, partners, **you):
    system, side, *_ = WHO_IS[place]
    return Scenario(f"check: dating {place} {routine} {partners} {sorted(you.items())}", "Dating", system, (Person("you", routine, partners=partners, side=side, **you),))
KEYS = [("p_any", "any"), ("p_any_ex_hpv", "any_ex_hpv"), ("p_any_ex_hpv_trich", "any_ex_hpv_trich"), ("p_hpv", "hpv"), ("p_curable", "curable"), ("infections", "infections"), ("qaly", "qaly")]
people = PersonRun(nw)
IDEALS = {"none": "no prevention", "ideal_2026_biomedical_perfect": "the 2026 biomedical ideal"}
rows = []
for place, (system, side, own, profile, pool) in WHO_IS.items():
    casual = {"ongoing": "casual"} if system == "msm" else {}
    for short, word in (("dating_few", "few"), ("dating", "usual"), ("dating_many", "many")):
        n = raw["counts"][place][word]
        theirs, ours = eqs[system].annual_risk(side, n, own, **casual), run.risk(f"{short}@{place}")
        rows.append({"place": PLACES[place], "person": f"dating, {n} new partner{'s' * (n != 1)} a year, the place's routine", "the other model": "network model", "its figure": percent(theirs["any_ex_hpv_trich"]),
                     "the scenario model's": percent(ours["any_ex_hpv_trich"]), "largest difference, any figure, any draw": apart(max(np.abs(theirs[k] - ours[k]).max() for _, k in KEYS))})
    for strategy, words in IDEALS.items():
        cell = Cell(profile, pool, ERA, strategy)
        for which, theirs, ours in (("network calculation", people, lumped), ("simple calculation", people.simple([cell]), check)):
            sc = dating(place, strategy, 5, profile=profile, **casual)
            theirs, ours = theirs.metrics(cell, 5), ours.risk(sc)
            rows.append({"place": PLACES[place], "person": f"dating, 5 new partners a year, {words}", "the other model": f"strategy model, {which}", "its figure": percent(theirs["p_any_ex_hpv_trich"]),
                         "the scenario model's": percent(ours["any_ex_hpv_trich"]), "largest difference, any figure, any draw": apart(max(np.abs(theirs[a] - ours[b]).max() for a, b in KEYS))})
show(rows, ["place", "person", "the other model"], "Table A3.1. Someone with nobody named, in the scenario model and in the two models it is built on: chance in a year of any infection except HPV and trichomoniasis, median (90% interval). "
     "The last column is taken over seven figures for each person (the chance of any infection, of any but HPV, of any but HPV and trichomoniasis, of HPV and of one that can be cured; the number of infections; and QALYs lost) and every draw. "
     "These figures check the arithmetic; they are not anyone's own risk.")
''')
code(r'''
# One named partner described as one of the network model's own types of person, against the network model's figures for an ongoing partner and for a member of a closed group
always = lumped.variant(start="long_run")                        # the network model's partnerships have no first day
unremoved = always.variant(lasting="history_no_removal")         # and it lets no lasting infection end within the first year
def pair(place, cls, behaviour, together, **partner):
    system, side, own, *_ = WHO_IS[place]
    theirs = nw.net["systems"][system]["sides"][side]["partner_side"]
    keeps = {"partners": None, "ongoing": "population" if system == "msm" and partner.get("partners") != 0 else 0}
    return Scenario(f"check: pair {place} {cls} {behaviour} {together} {sorted(partner.items(), key=str)}", "A pair", system,
                    (Person("you", own, side=side), Person("partner", behaviour, cls=cls, side=theirs, **{**keeps, **partner})),
                    (Partnership("you", "partner", "ongoing", "routine", together),), tell=False)
CASES = [("an established ongoing partner who sees others", "ongoing partner", dict(together="long"), ("chlamydia", "gonorrhea", "syphilis", "trichomoniasis")),
         ("a new ongoing partner who sees others", "ongoing partner", dict(together="new"), ("hsv2", "hiv", "hpv_other")),
         ("a new partner with nobody else, not tested", "closed group", dict(together="new", partners=0, status=Status(tested_days_ago=None)), ("chlamydia", "gonorrhea", "syphilis", "trichomoniasis", "hsv2", "hiv")),
         ("a new partner with nobody else, tested today", "closed group", dict(together="new", partners=0, status=Status(tested_days_ago=0)), ("chlamydia", "gonorrhea", "syphilis", "trichomoniasis", "hsv2", "hiv"))]
rows, apart_by_design = [], []
for place, (system, side, own, *_) in WHO_IS.items():
    eq = eqs[system]
    s2 = eq.st.partner[side]
    types = [(cls, b) for cls in (eq.st.classes[1], eq.st.classes[-2]) for b in eq.st.behaviours[s2]]
    for what, theirs, how, ks in CASES:
        def figures(k, cls, b):
            sc = pair(place, cls, b, **how)
            ours = -np.expm1(-(always if k in CURABLE else unremoved).parts(sc)["group"][k])
            return ours, eq.ongoing_partner(k, side, own, cls, b) if theirs == "ongoing partner" else eq.closed_group_member(k, side, own, cls, b, how["status"].tested_days_ago == 0)
        ks = [k for k in ks if k in eq.pathogens]
        got = {(k, *t): figures(k, *t) for k in ks for t in types}
        row = {"place": PLACES[place], "the partner is": what, "network model's figure for": theirs, "kinds of person compared": len(types)}
        for k in ("chlamydia", "hsv2"):
            row[f"{PATHOGEN_LABELS[k]}: network model"], row[f"{PATHOGEN_LABELS[k]}: scenario model"] = (percent(got[k, *types[0]][i]) if k in ks else "–" for i in (1, 0))
        rows.append(dict(row, **{"largest difference, any kind of person and draw": apart(max(np.abs(a - b).max() for a, b in got.values())), "infections compared": len(ks)}))
        if how["together"] == "new" and "partners" not in how:
            for k in ("hbv", "hpv9v"):
                ours, model = figures(k, *types[0])
                apart_by_design.append({"place": PLACES[place], "infection": PATHOGEN_LABELS[k], "share of partners like this who are protected": percent(eq.immune[k][s2]), "scenario ÷ network model": text(paired_ratio(ours, model))})
show(rows, ["place", "the partner is"], "Table A3.2. One named partner, described as one of the network model's kinds of person (a band of partner count and a way of testing), against the network model's own figures for the same partner: chance of catching each infection from them, median (90% interval), "
     "for the first kind compared. Curable infections: ever, for a new partner with nobody else. Lasting ones: in the first year together.")
show(apart_by_design, ["place", "infection"], "Table A3.3. Where the two differ by design: a new partner who sees others, for the two infections with a vaccine. Ratio of the chances, median (90% interval), for the first kind of person in Table A3.2.")
''')
md(r'''
**Wherever the models should agree, they do.** For someone with nobody named, the largest difference in any draw is the computer's own rounding (Table A3.1). So it is for the lasting infections that a new ongoing partner brings (Table A3.2). For the infections that can be cured there is a small difference, because some treatments fail here. The medians shown, for chlamydia, differ by 0.1 percentage points at most, and single draws by up to 1.1 points. With treatment that always works the difference is gone, which the project's tests check. The rows of Table A3.1 with the place's own routine use the network notebook's calculation (its Table 1.1), and the others the strategy notebook's (its Table 7.2).

**Table A3.3 is an exception too, and it is intended.** The network model spreads a vaccine's protection over everyone. Here a named person is either protected or not, because they are one person. Once an unprotected person is infected, more exposure adds nothing, so this model gives slightly less: 1% to 4% less for HPV of the vaccine types, and for hepatitis B a difference too small to show.
''')

# ---------------------------------------------------------------------------------------------------------------- A4
md(r'''
## A4. What each person in a group brings

The model asks three things about the people named: how many infections each one picks up outside, what they still hold today from before, and how likely each infection is to get to you. Table A4.1 shows this for five scenarios. Figure A4.1 shows how the last of these changes with distance.

**What people hold today** comes from two sources: what they carried on the day they joined, and what they have caught since. Someone who joins today brings what people with their past carry. For a couple or group that began earlier, the model follows everyone from the first day, and the result is one figure for the group, not one for each person. Table A4.1 gives it a row of its own.

**What a couple starts with** depends on how many partners each had before. Table A4.4 shows it at the low, the usual and the high number, and what is left of it two and ten years later.
''')
code(r'''
FEW = ["couple_theirs_known_2", "group_two_open", "group_open_3hop", "newpartner_untested", "newpartner_has_partner"]
rows = []
for short, place, k in itertools.product(FEW, PLACES, ("chlamydia", "gonorrhea")):
    parts = run.parts(f"{short}@{place}")
    by_person = {}
    for seed in parts["seeds"][k]:
        by_person.setdefault(seed["member"], []).append(seed)
    at = {"scenario": NAMES[short], "place": PLACES[place], "infection": PATHOGEN_LABELS[k]}
    done, whole = {}, 0.0
    for who, seeds in by_person.items():
        flow, stock = (sum(s[key] for s in seeds) for key in ("flow", "stock"))
        if not flow.any() and not stock.any():
            continue
        brings = sum((s["flow"] + s["stock"]) * s["reach"] for s in seeds)
        whole = whole + brings
        same = next((row for row, x in done.values() if np.allclose(x, brings, rtol=1e-9)), None)
        if same is not None:                                    # two people described alike share a row
            same["who"] += f", and person {who} the same"
            continue
        rows.append(at | {"who": "your partner" if who == "partner" else f"person {who}", "catches outside, a year": text(interval(flow)), "carries, joining today": text(interval(stock)) if stock.any() else "–",
                          "chance that one gets to you": text(interval(np.divide(brings, flow + stock))), "brings you, a year": text(interval(brings))})
        done[who] = rows[-1], brings
    # what an older part of the group holds today is one figure for all of them; if you join it today it is what they carried and what they have caught since, otherwise only what is left of what everyone carried on joining
    joining = parts["day_read"][k] == "sites"
    today = parts["held_today" if joining else "left_over"][k]
    if np.any(today):
        rows.append(at | {"who": "the two of them together, what they hold today" if joining else "everyone together, what is left from before you met", "catches outside, a year": "–", "carries, joining today": "–", "chance that one gets to you": "–",
                          "brings you, a year": text(interval(today))})
    assert np.allclose(whole + today, parts["group_intro"][k], rtol=1e-9, atol=1e-15)              # the rows of a scenario, place and infection add up to what the group brings
    rows.append(at | {"who": "all of these", "catches outside, a year": "–", "carries, joining today": "–", "chance that one gets to you": "–", "brings you, a year": text(interval(parts["group_intro"][k]))})
show(rows, ["scenario", "place", "infection", "who"], "Table A4.1. What the people named bring you, for five scenarios and two infections: expected infections, median (90% interval). People who catch nothing outside and don't join today are left out. "
     "Chance that one gets to you: averaged over the body sites at which the person is infected. The last row of each block is the sum of the others in every draw; medians need not add up.")
''')
code(r'''
STEPS = [("group_open_1hop", "1"), ("group_open_2hop", "2"), ("group_open_3hop", "3")]
def reached(short, place, k):
    seeds = [s for s in run.parts(f"{short}@{place}")["seeds"][k] if s["flow"].any()]
    return float(np.median(sum(s["flow"] * s["reach"] for s in seeds) / sum(s["flow"] for s in seeds)))
lines = {p: {PATHOGEN_LABELS[k]: (plots.PATHOGEN_COLORS[k], [reached(s, p, k) for s, _ in STEPS]) for k in CURABLE if k in eqs[WHO_IS[p][0]].pathogens} for p in PLACES}
reach_figure(lines, PLACES, [n for _, n in STEPS], "Figure A4.1. The chance that an infection someone catches outside gets to you, by how many steps away they are\n(median)",
             ("Nobody tests, and people have been together for two years. The people in between have nobody else outside. 1: your own ongoing partner. 2: their other partner. 3: that person's other partner.",
              "Among women with male partners and men with female partners the steps alternate between men and women, so the lines need not fall steadily."))
plt.show()
''')
code(r'''
LASTING = ("hsv2", "hiv", "hbv", "hpv9v", "hpv_other")
rows = []
for place, k, n in itertools.product(PLACES, LASTING, (2, 5)):
    if n == 5 and place != "msm":                                # five outside partners a year, in a couple: MSM only
        continue
    for s in run.parts(f"couple_theirs_known_{n}@{place}")["seeds"][k]:
        rows.append({"place": PLACES[place], "infection": PATHOGEN_LABELS[k], "body site": s["site"].replace("any", "–"), "outside partners a year": n, "carried on joining": percent(s["entry"]), "carries today": percent(s["carried"]),
                     "today ÷ people with their past": text(paired_ratio(s["carried"], s["stock"])) + (" ‡" if np.median(s["carried"] / s["stock"]) > CARRIES_MORE else "")})
show(rows, ["place", "infection", "body site", "outside partners a year"], "Table A4.2. A partner of ten years with known outside partners: what they carried on joining, what they carry today, and today's figure ÷ what people with their past carry in the population, median (90% interval). "
     f"Shares are of those who are not protected by a vaccine. ‡ the median ratio is above {CARRIES_MORE:g}, which gives the mark “carries more than the population”.")
''')
code(r'''
# The curable infections in a couple of ten years: how much of the coming year the partner is infected, following the couple as a whole, beside the population's figure for people like them
quiet = {place: dict(inputs["partner_testing"].levels[0].scenarios)[place] for place in PLACES}         # the couple whose partner has two outside partners a year, where that partner does not test
rows = []
for place, k in itertools.product(PLACES, CURABLE):
    if k not in eqs[WHO_IS[place][0]].pathogens:
        continue
    row = {"place": PLACES[place], "infection": PATHOGEN_LABELS[k]}
    for words, sc in (("the partner does not test", quiet[place]), ("the partner tests every three months", scenarios[f"couple_theirs_known_2@{place}"])):
        holds = engine.site_chain(run.site_rates(sc, k))["infected"][1]
        like = run._brings(sc, k, sc.people[1])["prev"].sum(0)
        row |= {f"{words}: share of the coming year infected": percent(holds), f"{words}: people like them": percent(like), f"{words}: ratio": text(paired_ratio(holds, like))}
    rows.append(row)
show(rows, ["place", "infection"], "Table A4.3. Curable infections in a couple of ten years whose partner has two outside partners a year: the share of the coming year that the partner is infected in the model's couple, beside the share of people like them who are infected in the "
     "population. Median (90% interval). You test as your place does. The population's figure adds up body sites, so it is if anything too high.")
''')
code(r'''
# What a couple starts with, and what is left of it: your partner and you, by the number of partners each had before
rows = []
for place in PLACES:
    system = WHO_IS[place][0]
    for k in (*CURABLE, *LASTING):
        if k not in eqs[system].pathogens:
            continue
        either = lambda sites: 1 - np.prod(1 - np.stack(list(sites)), axis=0)       # at one body site or more, the sites taken as independent
        row = {"place": PLACES[place], "infection": PATHOGEN_LABELS[k]}
        for which in ("low", "usual", "high"):
            sc = run.scenarios[f"newcouple_untested@{place}" + ("" if which == "usual" else f", {which}")]
            row["your partner, on the day you meet", which] = percent(either(run._brings(sc, k, sc.people[1])["prior"]))
        sc = run.scenarios[f"newcouple_untested@{place}"]
        row["you, that day", "usual"] = percent(either(run._brings(sc, k, sc.people[0])["prior"]))
        for short, words in (("couple_years", "after two years"), ("couple_long", "after ten years")):
            row["your partner, usual number", words] = percent(either(seed["left" if k in CURABLE else "carried"] for seed in run.parts(f"{short}@{place}")["seeds"][k]))
        rows.append(row)
t = pd.DataFrame(rows).set_index(["place", "infection"])
t.columns = pd.MultiIndex.from_tuples(t.columns)
display(t.style.set_caption("Table A4.4. What a couple with nobody else starts with, and what is left of it: the chance that the person carries the infection, at any body site, median (90% interval). Low, usual and high: the number of new partners a year until they met "
                            "(results notebook, Table 1.1). Not counted: people who are protected by a vaccine, and infections that a person knows of and would tell you about. Later: for the infections that can be cured, anything that either of you brought and your partner has today, "
                            "if you are not infected today; for the others, what your partner brought and still has, whether or not you have caught it. Body sites are taken as independent."))
''')
md(r'''
**Distance protects MSM and WSW from one infection, and heterosexual people less** (Figure A4.1). For MSM and WSW the chance that chlamydia or gonorrhea gets to you falls with every step. For women and men with partners of the other sex it falls less, and not always at every step. Chlamydia that your own ongoing partner picks up reaches an MSM with a chance of 32% (15–50, the figure for each of two such partners in Table A4.1). From three steps away it is 5.9% (0.8–23). For women with male partners the figures are 53% and 40% (21–56), and for men with female partners 48% and 37% (19–52). Nobody tests in these groups, so an infection has time to travel. Syphilis lasts long when nobody treats it, and its chance hardly changes with distance: it stays between about 85% and 91%.

**The whole group's risk need not fall with distance.** Everyone in the line also brings what is left of their own past. In the line of four, that is together about as much chlamydia as the person at the far end catches and brings, and more for WSW (Table A4.1). Table 3.1 of the results notebook compares the whole risk at three steps and at one.

**A long-term partner with outside partners can end up carrying more of an infection than people with their past do** (Table A4.2). With two outside partners a year this holds for herpes and hepatitis B in every place except MSM, and for men with female partners also for both kinds of HPV. For MSM no infection has the mark, even with five. The largest ratio is 2.5 (1.6–3.9), for hepatitis B in the partners of men with female partners. This is what the mark "carries more than the population" warns of.

**In a heterosexual couple, a partner who does not test holds more curable infection than people like them in the population**, for all four infections (Table A4.3). The partner here has two outside partners a year. A woman's male partner has chlamydia 14% (9–21) of the time, against 6.6% (4.7–9.3) among men like him in the population. For a man's female partner it is 20% (13–29) against 8.9% (6.2–13). The infection passes back and forth inside the couple, while the rates at which it comes in from outside were already matched to surveys. This may count some of it twice, and whether it does is open. Among MSM the partner has less gonorrhea and chlamydia than men like him. Casual partners are one likely reason: men in the population have them, and he has none.

**How much a couple starts with depends on the past that is assumed** (Table A4.4). A woman's male partner carries chlamydia on the first day with a chance of 1.8% (1.3–2.5) at the low number, 5.8% (4.2–8) at the usual one and 8% (5.3–12) at the high one. After ten years 0.07% (0.02–0.18) is left at the usual number, if you are not infected today. Herpes stays for life, and so does the hepatitis B counted here, so what was brought of them does not fade. HIV is diagnosed over the years, and then your partner knows and tells you.
''')

# ---------------------------------------------------------------------------------------------------------------- A5
md(r'''
## A5. Three ways of following the group

The reach reading follows one infection at a time. First passage, the days infected and the mark "several at once" need the whole group followed at once, you included. There are three ways of doing that:

- **By site, treating the site.** Every body site of every person is infected or not. A diagnosis ends the infection at the site where it was found. This is what the model uses.
- **By site, treating the person.** The same, but a diagnosis ends the infection everywhere in that person.
- **By person.** Each person is infected or not, with their body sites averaged. It is quicker, and it is the way for which the rule about the two readings was written.

**Why the model treats the site.** The network model follows each body site on its own in this way, and the rates at which people catch infections were worked out with it. A course of antibiotics usually ends an infection everywhere in the body, which is what the second way does. Which of the two to use is open with the project's owner.

The main count, the verdicts and the limit are the same in all three.

The reading gap has two parts when people are followed "by person". One is the choice of reading. The other comes from averaging a person's body sites, which the reach reading does not do. The rule asks for the second part to be shown beside the gap, so Table A5.2 has a column for it.

All three follow a couple or a group from its first day, with what everyone carried then. All days infected here are for the coming year, except for someone dating.
''')
code(r'''
t0 = time.time()
person = run.variant(treats="person")
THREE = {"site": run, "person": person, "lumped": lumped}
WAY = {"site": "by site, treating the site", "person": "by site, treating the person", "lumped": "by person"}
chains = {}
for (short, place), r in compared.iterrows():
    name, ref = f"{short}@{place}", f"{r.reference}@{place}"
    if r.verdict in NO_RISK:                                    # no risk under any of them, so no gap
        continue
    head = HEADLINE.get(r.measure, r.measure.removeprefix("infections_"))
    for way, which in THREE.items():
        gap = reading_gap(which, name)
        chains[short, place, way] = dict(E=gap["E"], E_lump=gap["E_lump"], over=not gap["E"] <= r["T"], first=paired_ratio(hazard(which.risk(name)[f"fp_{head}"]), hazard(which.risk(ref)[f"fp_{head}"])))
print(f"every scenario under the other two ways of following the group: {time.time() - t0:.0f} s")
show([{"way of following the group": WAY[w], **{PLACES[p]: sum(x["over"] for (_, q, v), x in chains.items() if (q, v) == (p, w)) for p in PLACES}, "all": sum(x["over"] for (*_, v), x in chains.items() if v == w),
       "differs from the first row in (+ above there, − not above)": "; ".join(f"{'+' if chains[s, q, w]['over'] else '−'} {NAMES[s]} ({PLACES[q]})" for s, q in compared.index if (s, q, w) in chains and chains[s, q, w]["over"] != chains[s, q, "site"]["over"]) or "none"} for w in THREE],
     "way of following the group", f"Table A5.1. In how many of the {len(compared)} comparisons the reading gap is above its limit, under each way of following the group. The first row is the model's.")
''')
code(r'''
rows = []
for (short, place), r in compared.iterrows():
    if (short, place, "site") not in chains:
        continue
    x = {w: chains[short, place, w] for w in THREE}
    if any(v["over"] for v in x.values()):
        rows.append({"scenario": NAMES[short], "place": PLACES[place], "limit": number(r["T"]), **{f"reading gap: {WAY[w]}": number(v["E"]) + (" ▲" if v["over"] else "") for w, v in x.items()},
                     "by person: the part from averaging body sites": number(x["lumped"]["E_lump"]), "by person: the gap ÷ that part": number(x["lumped"]["E"] / x["lumped"]["E_lump"]), "ratio, reach reading": text(r.reach),
                     **{f"ratio, first passage: {WAY[w]}": text(v["first"]) for w, v in x.items()}})
show(rows, ["scenario", "place"], "Table A5.2. Every comparison whose reading gap is above its limit (▲) under at least one way of following the group: the gap, and the ratio of chances in the first-passage reading, median (90% interval). Table A2.1 has the marks.")
''')
code(r'''
rows = []
for (short, place), r in results.iterrows():
    index = {w: run_.parts(f"{short}@{place}")["overlap"] for w, run_ in THREE.items()}
    for k in index["site"]:
        x = {w: float(np.median(v[k])) for w, v in index.items()}
        if len({v > CROWDED for v in x.values()}) > 1:
            rows.append({"scenario": NAMES[short], "place": PLACES[place], "infection": PATHOGEN_LABELS[k], **{WAY[w]: f"{v:.3f}" + (" †" if v > CROWDED else "") for w, v in x.items()}})
show(rows, ["scenario", "place", "infection"], f"Table A5.3. Where the mark “several at once” (†) depends on the way of following the group: the time the infection is somewhere in the group ÷ the time it is not, median. The mark is given above {CROWDED:g}, which is about a sixth of the time.")
''')
code(r'''
def days_blocks():
    out = []
    for s in TESTING:
        cells = {}
        for p in PLACES:
            q = {("network" if w == "site" else w): paired_ratio(which.risk(f"{s}@{p}")["days_infected_ex_trich"], which.risk(f"group_two_open@{p}")["days_infected_ex_trich"]) for w, which in THREE.items()}
            cells[p] = dict(q, note="\n".join(number(v[1]) for v in q.values()))
        out.append((NAMES[s], cells))
    return [("Compared with the same group where nobody tests", out)]
TESTING = ["group_two_open_tests", "group_two_open_tests_tell", "group_two_open_tests_doxy"]
variants_figure(days_blocks(), PLACES, ("network", "person", "lumped"), 0.002, 3, "Figure A5.1. Two ongoing partners who both see others: days of the coming year infected with chlamydia, gonorrhea or syphilis,\n"
                "as a ratio to the same group where nobody tests (median and 90% interval), under the three ways of following the group",
                ("Filled circle: the way the model uses (Figure 3.3 of the results notebook). Beside each row: the three medians, top to bottom. Table A2.1 has the marks.",),
                labels={"network": "by site, treating the site (used)"})
plt.show()
rows = []
for short in ("dating", "couple_yours_2", "couple_theirs_affair_2", "group_open_2hop", "group_two_open", "group_three_open", "newpartner_has_partner", "group_two_open_tests", "group_two_open_tests_tell"):
    for place in ("msm", "het_women", "het_men"):
        d = {w: which.risk(f"{short}@{place}")["days_infected_gonorrhea"] for w, which in THREE.items()}
        rows.append({"scenario": NAMES[short], "place": PLACES[place], **{f"days: {WAY[w]}": number(np.median(x)) for w, x in d.items()}, "treating the person ÷ treating the site": text(paired_ratio(d["person"], d["site"])),
                     "by person ÷ by site, treating the site": text(paired_ratio(d["lumped"], d["site"]))})
show(rows, ["scenario", "place"], "Table A5.4. Gonorrhea, the infection for which the way of following the group matters most: median days infected, and the ratios between the ways, median (90% interval). "
     "The days are for comparing the ways, and nobody's own figure: of the coming year for a couple or group, and a long-run average for someone dating. WSW have one body site for each infection in the model, so all three are the same there. Table A2.1 has the marks.")
''')
md(r'''
**Where the choice of reading matters** hardly depends on the way of following the group (Table A5.1). The reading gap is above its limit in the same 3 comparisons under both ways by site. By person it is above in 4: the new couple two years on is added for MSM. In those four, the first-passage ratios move by about 2% at most between the two ways by site, and by up to a factor of 1.3 followed by person (Table A5.2).

**The days infected depend on it more.** Where two people keep reinfecting each other, treating the person and not the site cuts the days with gonorrhea. For heterosexual people in couples and groups they fall to between 0.61 and 0.84 times, and for MSM to between 0.80 and 0.94 times (Table A5.4). Where a diagnosis of one always treats everyone it makes no difference, because everyone is treated at every site on the same day.

**How much testing cuts the days** moves too. For chlamydia, gonorrhea and syphilis together, the ratio of the days in a group that tests to those in one that does not changes by a factor of 1.3 at most between treating the site and treating the person (Figure A5.1). Followed by person it changes by up to 1.5, for women with male partners in the group that also notifies.
''')

# ---------------------------------------------------------------------------------------------------------------- A6
md(r'''
## A6. The simulation

The simulation follows the same groups one event at a time: every act of sex, every test on its own date, symptoms, treatment. It takes its inputs from the model, so it can show that the arithmetic is right. It says nothing about whether the inputs are.

It covers six scenarios chosen before its first run, two places, and chlamydia and gonorrhea. Each is run on three draws of the inputs: a low, a middle and a high one, in the order of the chance in the first-passage reading (the 10th, 50th and 90th in every hundred). Three draws show whether agreement holds from low to high risk. They cannot give a 90% interval, and none is given.

A **check** is one quantity for one scenario, place, infection and draw. The simulation does what the model does: it starts each group on its first day, with what everyone carried then, lives through its years up to today, and then through the coming year. A run is many such groups. How many was fixed beforehand by a rule: as many as give 6,000 infections of you by the model's own figure, but at least 2,000 and at most 40,000. A simulated figure is off by chance because a run is finite, and its **standard error** says by how much, typically. The rule for agreement was written before the first run: the model is within 15% of the simulation, or within three standard errors of it.
''')
code(r'''
t0 = time.time()
SIX = ["couple_yours_2", "couple_theirs_affair_2", "group_open_2hop", "group_two_open", "group_two_open_tests_tell", "newpartner_has_partner"]
QUANTITY = {"first_passage": "infected within a year, if not infected today", "per_year": "infections in the coming year", "days": "days of it infected"}
KEY = {"first_passage": "fp_{}", "per_year": "per_year_{}", "days": "days_infected_{}"}
agree = lambda model, simulated, error: abs(model - simulated) <= max(3 * error, WITHIN * simulated)
def of_path(got):
    return {"first_passage": (got["first_passage"], got["first_passage_se"]), "per_year": (got["per_year"], got["per_year_se"]), "days": (365 * got["share_infected"], 365 * got["share_infected_se"])}
cases, jobs = [], []
for short, place, k in itertools.product(SIX, ("het_women", "msm"), ("chlamydia", "gonorrhea")):
    name = f"{short}@{place}"
    risk = run.risk(name)
    for q in (0.1, 0.5, 0.9):
        d = int(np.argsort(risk[f"fp_{k}"])[int(q * (N_DRAWS - 1))])                                              # the draw at this place in the order of first passage
        groups = int(max(np.clip(6000 / float(risk[f"per_year_{k}"][d]), 2000, 40_000) * SIM_SCALE, 500))          # by a rule fixed beforehand, so that no figure depends on where the run stops
        spec, treated = extract(run, name, k, d), ("site", "person") if q == 0.5 else ("site",)
        cases.append((short, place, k, q, d, treated))
        jobs += [(spec, SimOptions(mode="path", replicates=groups, treats=treats)) for treats in treated] + [(spec, SimOptions(replicates=int(2000 * SIM_SCALE)))]
done = iter(simulated_together(jobs))
cells, seeds, fewest = [], [], np.inf
for short, place, k, q, d, treated in cases:
    name = f"{short}@{place}"
    risk, parts = run.risk(name), run.parts(name)
    simulated, one = {treats: next(done) for treats in treated}, next(done)
    fewest = min(fewest, *(x["infections_of_you"] for x in simulated.values()))
    for what in QUANTITY:
        model = {w: float(which.risk(name)[KEY[what].format(k)][d]) for w, which in THREE.items()}
        row = dict(scenario=short, place=place, infection=k, draw=q, what=what, **model, headline=float(risk[k][d]))
        for treats in simulated:
            row[f"sim_{treats}"], row[f"se_{treats}"] = of_path(simulated[treats])[what]
        cells.append(row)
    for seed, x, e in zip(parts["seeds"][k], one["reach"], one["reach_se"]):
        seeds.append(dict(kind="one infection", scenario=short, place=place, infection=k, draw=q, who=seed["member"], site=seed["site"], model=float(seed["reach"][d]), simulated=x, error=e))
    today = "held_today" if "held_today" in one else "left_over"                                             # what the group holds today, as one: everything, for someone who joins it today, otherwise what is left of what people brought
    seeds.append(dict(kind="what the group holds today", scenario=short, place=place, infection=k, draw=q, who="everyone", site="", model=float(parts[today][k][d]), simulated=one[today], error=one[f"{today}_se"]))
cells, seeds = pd.DataFrame(cells), pd.DataFrame(seeds)
for w, treats in (("site", "site"), ("lumped", "site"), ("person", "person")):
    cells[f"ok_{w}"] = [bool(agree(m, s, e)) for m, s, e in zip(cells[w], cells[f"sim_{treats}"], cells[f"se_{treats}"])]
cells["ok_headline"] = [agree(m, s, e) for m, s, e in zip(cells.headline, cells.sim_site, cells.se_site)]
seeds["ok"] = [agree(m, s, e) for m, s, e in zip(seeds.model, seeds.simulated, seeds.error)]
print(f"{len(cells)} checks: {len(SIX)} scenarios, 2 places, 2 infections, 3 draws, 3 quantities; {time.time() - t0:.0f} s; fewest infections of you in a run: {fewest}")
''')
code(r'''
spread = lambda x: f"{np.median(x):.2f} ({np.min(x):.2f}–{np.max(x):.2f})"
rows = []
for (place, k, what), g in [*cells.groupby(["place", "infection", "what"], sort=False), (("all", None, None), cells)]:
    rows.append({"place": PLACES.get(place, "all"), "infection": PATHOGEN_LABELS.get(k, ""), "quantity": QUANTITY.get(what, ""), "checks": len(g), "the model agrees": int(g.ok_site.sum()), "model ÷ simulation": spread(g.site / g.sim_site),
                 "followed by person: agrees": int(g.ok_lumped.sum()), "followed by person ÷ simulation": spread(g.lumped / g.sim_site),
                 "treating the person in both: agrees": f"{int(g.ok_person.sum())} of {int(g.sim_person.notna().sum())}", "treating the person in both: model ÷ simulation": spread((g.person / g.sim_person).dropna())})
show(rows, ["place", "infection", "quantity"], f"Table A6.1. How many checks agree with the simulation, by the rule written beforehand: within {WITHIN:.0%}, or within three standard errors. Ratios: median (lowest to highest). "
     "“The model” follows the group by site, treating the site, and so does the simulation. In the last two columns both treat the person, on the middle draw only.")
first = cells[cells.what == "first_passage"]
print(f"First passage, {len(first)} checks: the first-passage reading and the headline both agree with the simulation in {int((first.ok_site & first.ok_headline).sum())}, only first passage in {int((first.ok_site & ~first.ok_headline).sum())}, "
      f"only the headline in {int((~first.ok_site & first.ok_headline).sum())}, neither in {int((~first.ok_site & ~first.ok_headline).sum())}.")
''')
code(r'''
simulation_figure([(r.what, r.place, r.sim_site, r.site, r.ok_site) for _, r in cells.iterrows()], QUANTITY, PLACES, "Figure A6.1. The simulation against the model, one point for each check of Table A6.1",
                  (f"Six scenarios, chlamydia and gonorrhea, three draws of the inputs each. Shaded: within {WITHIN:.0%}.",), within=WITHIN)
plt.show()
''')
code(r'''
QUANTILE = {0.1: "low", 0.5: "middle", 0.9: "high"}
off = cells[~cells.ok_site]
show([{"scenario": NAMES[r.scenario], "place": PLACES[r.place], "infection": PATHOGEN_LABELS[r.infection], "draw": QUANTILE[r.draw], "quantity": QUANTITY[r.what], "simulation": f"{number(r.sim_site)} ± {number(r.se_site)}", "the model": number(r.site),
       "followed by person": number(r.lumped), "model ÷ simulation": f"{r.site / r.sim_site:.2f}"} for _, r in off.iterrows()] or [{"scenario": "none", "place": ""}],
     ["scenario", "place"], "Table A6.2. Every check in which the model does not agree with the simulation (± one standard error). These are single draws, for checking the arithmetic, and nobody's own figure.")
rows = []
alone = seeds[seeds.kind == "one infection"]
held = seeds[seeds.kind != "one infection"]
for what, (place, k), g in [*(("one infection", *x) for x in alone.groupby(["place", "infection"], sort=False)), ("one infection", ("all", None), alone), *(("what the group holds today", *x) for x in held.groupby(["place", "infection"], sort=False)),
                            ("what the group holds today", ("all", None), held)]:
    rows.append({"followed": what, "place": PLACES.get(place, "all"), "infection": PATHOGEN_LABELS.get(k, ""), "cases": len(g), "agree": int(g.ok.sum()), "the model is too high": int((~g.ok & (g.model > g.simulated)).sum()),
                 "too low": int((~g.ok & (g.model < g.simulated)).sum()), "model ÷ simulation": spread((g.model / g.simulated)[g.simulated > 0])})
show(rows, ["followed", "place", "infection"], "Table A6.3. The reach reading, by what is followed: one infection at a time, put at each body site of each named person, and the share of times it gets to you; or a whole group from its first day, and the share of times that something it holds today gets to you. "
     "For the new partner who has a partner that is everything the older couple holds; for the other five it is what is left of what people brought on joining. Agreement is by the same rule. Ratios: median (lowest to highest), where the simulation saw any.")
''')
code(r'''
# The order of people's test dates, which only the simulation has. Three schedules on the same random events, 20 runs each
t0 = time.time()
SCHEDULES = {"together": "everyone on the same day", "staggered": "each on a day of their own", "alternating": "evenly spaced"}
RUNS, GROUPS = 20, int(max(2000 * SIM_SCALE, 500))
at, jobs = [], []
for place in PLACES:
    name = f"group_two_open_tests@{place}"
    order = np.argsort(run.risk(name)["days_infected_ex_trich"])
    for q in (0.1, 0.5, 0.9):
        d = int(order[int(q * (N_DRAWS - 1))])
        specs = [extract(run, name, k, d) for k in CHLAMYDIA_GONORRHEA_SYPHILIS]
        at.append((place, q))
        jobs += [(spec, SimOptions(mode="path", replicates=GROUPS, tests=tests, seed=seed)) for seed in range(1, RUNS + 1) for tests in SCHEDULES for spec in specs]
days_of = np.reshape([365 * x["share_infected"] for x in simulated_together(jobs)], (len(at), RUNS, len(SCHEDULES), len(CHLAMYDIA_GONORRHEA_SYPHILIS)))
dates = dict(zip(at, days_of.sum(-1)))                         # {(place, draw): (runs, schedules)}, days of the coming year infected
def of_dates(x):
    """the largest factor between two schedules: (factor, its two schedules, how many standard errors its logarithm is from 0)"""
    out = []
    for i, j in itertools.combinations(range(len(SCHEDULES)), 2):
        with np.errstate(divide="ignore", invalid="ignore"):   # a short run can have no day infected
            logs = np.log(x[:, i] / x[:, j])
        logs = logs[np.isfinite(logs)]
        out.append((float(np.exp(abs(logs.mean()))), (i, j), float(abs(logs.mean()) / (logs.std(ddof=1) / np.sqrt(len(logs))))))
    return max(out)
show([{"place": PLACES[p], "draw": QUANTILE[q], **{f"days infected, tests {w}": number(x[:, i].mean()) for i, w in enumerate(SCHEDULES.values())},
       "the model, on the same draw": number(float(np.quantile(run.risk(f"group_two_open_tests@{p}")["days_infected_ex_trich"], q, method="lower"))), "largest factor between two": f"{of_dates(x)[0]:.2f}",
       "in standard errors": f"{of_dates(x)[2]:.1f}", "larger than chance": "yes" if of_dates(x)[2] > 2 else "no"} for (p, q), x in dates.items()], ["place", "draw"],
     f"Table A6.4. Two ongoing partners, all three of you tested every three months: the days you are infected with chlamydia, gonorrhea or syphilis under three orders of the test dates. Mean of {RUNS} runs of {GROUPS:,} groups each, "
     "with the same random events under every order. Days are of the coming year, for a group that began two years ago, and added up over the three infections; they are for single draws, and nobody's own figure. The model has no dates: a test comes at a random moment. Larger than chance: more than two standard errors.")
print(f"{time.time() - t0:.0f} s")
''')
md(r'''
**The model agrees with the simulation in 200 of 216 checks. Followed by person, it agrees in 83** (Table A6.1). In 14 of the 16 that fail the model is too high, by between 15% and 52%. In the other two it is 16% and 22% too low (Table A6.2). Eleven of the 16 are about days infected. The largest misses are for gonorrhea among MSM, with the person who sees others two steps away. If both treat the whole person after a diagnosis, 64 of 72 agree. So the simulation supports following each body site, and not each person as a whole. It cannot say what a diagnosis treats, because it can be run either way.

**The two readings are different quantities.** The simulation counts what the first-passage reading counts, and that reading agrees with it in 69 of 72 checks. The headline, put beside the same number, agrees in 60 (the line under Table A6.1).

**The reach reading itself was checked by following single infections.** It agrees in 271 of 312 cases (Table A6.3). Where it fails it is mostly too high: in 33 cases against 8 that are too low. Of the 33, 25 are chlamydia, in both places, and the rest gonorrhea among MSM. One likely reason for a figure that is too high: the model gives every infection the same average length. In the simulation some cause symptoms and end early, before they can be passed on. What a group holds today agrees in all 72 cases, but that is a weak check: the simulation's errors are so wide there that ratios from 0.20 to 1.47 all pass.

**The order of test dates matters.** Being tested on the same day leaves you infected on fewer days than spacing the tests out. On the middle draw, evenly spaced dates give between 1.5 and 2.1 times as many days as a shared date (Table A6.4). The model's figure is closest to tests on days of their own in 8 of the 12 cases, and to evenly spaced ones in 3. So if you all test on the same day, the model gives too many days.
''')

# ---------------------------------------------------------------------------------------------------------------- A7
md(r'''
## A7. What the results owe to the model's own choices

Four choices could have been made otherwise. Two more tables are about uncertain inputs: which ones go most closely with the results (Table A7.5), and what one of them does, how often a couple has sex (Table A7.6).

- **The multipliers.** The network model multiplies the rates at which people catch each infection, so that it reproduces surveys. Taking the multipliers out shows how much of a result rests on them. This was run on the 145 comparisons of the results notebook.
- **Fewer than one outside partner a year.** The network model has no pattern to follow there, so risk falls in proportion to the number.
- **Sex with each outside partner, for someone in a couple.** In the network model, people with fewer partners have more sex with each. A person in a couple is assumed to have as much with each outside partner as someone dating five a year, whatever their own number.
- **Lasting infections end.** Over the years of a partnership HPV clears, and HIV is diagnosed and then told.
''')
code(r'''
t0 = time.time()
bare = lumped.variant(calibrated=False)
without = {}
for (short, place), r in compared[~compared.verdict.isin(NO_RISK)].iterrows():
    without[short, place] = paired_ratio(bare.risk(f"{short}@{place}")[r.measure], bare.risk(f"{r.reference}@{place}")[r.measure])
CHOSEN = [("Compared with dating, the usual number of new partners", ["couple_yours_2", "couple_theirs_known_2", "couple_theirs_affair_2", "group_open_1hop", "group_open_3hop", "group_three_open", "newpartner_untested", "newpartner_has_partner", "newcouple_untested"]),
          ("Compared with two ongoing partners who both see others, where nobody tests", ["group_two_open_tests", "group_two_open_tests_doxy"]), ("Compared with the same new partner, not tested", ["newpartner_tested_0"])]
cells_of = lambda s: {p: dict(network=results.loc[(s, p)].network, uncalibrated=without[s, p], note=f"{number(results.loc[(s, p)].network[1])}\n{number(without[s, p][1])}") for p in PLACES}
variants_figure([(h, [(NAMES[s], cells_of(s)) for s in names]) for h, names in CHOSEN], PLACES, ("network", "uncalibrated"), 0.05, 12,
                "Figure A7.1. With and without the network model's multipliers: expected infections as a ratio to the scenario named above each block\n(median and 90% interval)",
                ("Beside each row: the two medians, with and without. The new couple counts every infection, HPV included; the other rows leave out HPV and trichomoniasis.", "Table A2.1 has the marks."))
plt.show()
moved = [(s, p) for s, p in without if direction(without[s, p][1]) != direction(results.loc[(s, p)].network[1])]
turned = [(s, p) for s, p in moved if {direction(without[s, p][1]), direction(results.loc[(s, p)].network[1])} == {"lower", "higher"}]
print(f"Without the multipliers {len(moved)} of {len(without)} ratios change between lower, same and higher; {len(turned)} of them go from one side to the other. {time.time() - t0:.0f} s")
show([{"scenario": NAMES[s], "place": PLACES[p], "compared with": NAMES[results.loc[(s, p)].reference], "with the multipliers": text(results.loc[(s, p)].network), "without": text(without[s, p]), "simple calculation": simple_text(results.loc[(s, p)]),
       "verdict": words_of(results.loc[(s, p)])} for s, p in moved], ["scenario", "place"], "Table A7.1. Every ratio that changes between lower, same and higher (a factor of 1.1) without the network model's multipliers: median (90% interval). * the verdict does not fit the network ratio. Table A2.1 has the marks.")
''')
code(r'''
t0 = time.time()
half, one = (dict(next(lv for lv in inputs["partner_outside_partners"].levels if lv.name == n).scenarios) for n in ("half", "one"))
power = lumped.variant(below_one="power")
budgets = {"as dating with their own number": lumped.variant(couple_budget=None), "as dating with fifteen": lumped.variant(couple_budget=15.0)}
show([{"place": PLACES[p], "in proportion (used)": text(paired_ratio(lumped.risk(half[p])[MAIN], lumped.risk(one[p])[MAIN])), "by the population's slower rise": text(paired_ratio(power.risk(half[p])[MAIN], power.risk(one[p])[MAIN]))} for p in PLACES],
     "place", "Table A7.2. A partner with one outside partner every two years, against one a year, under two rules for less than one partner a year: expected infections other than HPV and trichomoniasis, ratio, median (90% interval).")
COUPLES = ["couple_yours_1", "couple_yours_2", "couple_theirs_known_1", "couple_theirs_known_2", "couple_theirs_affair_2", "couple_both_known_2"]
show([{"scenario": NAMES[s], "place": PLACES[p], "as dating with five (used)": text(results.loc[(s, p)].main), **{w: text(paired_ratio(b.risk(f"{s}@{p}")[MAIN], run.risk(f"{REFERENCE}@{p}")[MAIN])) for w, b in budgets.items()}}
      for s in COUPLES for p in ("het_women", "het_men", "wsw")], ["scenario", "place"], "Table A7.3. How often someone in a couple has sex with each outside partner, three assumptions: expected infections other than HPV and trichomoniasis as a ratio to dating with "
     "the usual number of new partners, median (90% interval). “Five” and “fifteen” say how often you have sex with each partner, not how many partners you have. Among MSM a new partnership is one encounter whatever the assumption.")
print(f"{time.time() - t0:.0f} s")
''')
code(r'''
t0 = time.time()
endless = lumped.variant(lasting="history_no_removal")
rows = []
for s, p in itertools.product(("couple_theirs_known_2", "couple_theirs_known_5", "group_two_open", "newcouple_untested", "couple_years", "couple_long"), PLACES):
    if f"{s}@{p}" not in scenarios:
        continue
    row = {"scenario": NAMES[s], "place": PLACES[p]}
    for label, ks in (("HIV", ("hiv",)), ("HPV", HPV), ("main count", None)):
        x, y = ((r[MAIN] if ks is None else sum(r[f"infections_{k}"] for k in ks)) for r in (which.risk(f"{s}@{p}") for which in (endless, run)))
        row[label] = text(paired_ratio(x, y))
    rows.append(row)
show(rows, ["scenario", "place"], "Table A7.4. If no lasting infection ended, so that HPV never cleared and HIV was never diagnosed in the group: expected infections ÷ those in the model, median (90% interval). Herpes and hepatitis B don't end in the model, so theirs don't change.")
print(f"{time.time() - t0:.0f} s")
''')
code(r'''
t0 = time.time()
rows = []
for s, p in itertools.product(("couple_theirs_known_2", "group_two_open", "newpartner_untested", "newcouple_untested"), PLACES):
    r = results.loc[(s, p)]
    with np.errstate(divide="ignore", invalid="ignore"):
        x = run.risk(f"{s}@{p}")[r.measure] / run.risk(f"{r.reference}@{p}")[r.measure]
    top = analysis.sensitivity(run, x, top=5)
    rows.append({"scenario": NAMES[s], "place": PLACES[p], **{str(i + 1): f"{t.input} [{t.quality}] {t.rho:+.2f}" for i, (_, t) in enumerate(top.iterrows())}})
show(rows, ["scenario", "place"], "Table A7.5. The five uncertain inputs that go most closely with each ratio to dating: name, [grade of the evidence, where X is an assumption], and how closely, from 0 to 1, the order of the draws by that input matches their order by the ratio "
     "(rank correlation; + the ratio rises with the input, − it falls). A pool is a population partners come from: MSW men with female partners, WSM women with male partners.")
print(f"{time.time() - t0:.0f} s")
''')
code(r'''
# How often a couple has sex, for one very easily passed infection and one that is passed rarely
TIMES = {"enc_20": "20 times a year", "enc_50": "50 times a year", "enc_150": "150 times a year"}
rows = []
for what, name, k in (("HPV (9v types), partner with two outside partners a year", "partnership_encounters", "hpv9v"), ("herpes, partner with two outside partners a year", "partnership_encounters", "hsv2"),
                      ("herpes, partner known to have it, nobody else", "partnership_encounters_known_hsv2", "hsv2")):
    at = {lv.name: dict(lv.scenarios) for lv in inputs[name].levels}
    for p in PLACES:
        if p in at["place"]:
            usual = lumped.risk(at["place"][p])[f"infections_{k}"]
            rows.append({"infection, and couple": what, "place": PLACES[p], **{words: text(paired_ratio(lumped.risk(at[lv][p])[f"infections_{k}"], usual)) for lv, words in TIMES.items()}})
show(rows, ["infection, and couple", "place"], "Table A7.6. How often you have sex with your partner: expected infections of one kind ÷ those at the usual number of times for the place (Table A1.1), median (90% interval). No condoms inside the couple. "
     "In the first two blocks the couple is ten years old, and in the last two years old; all are for someone not infected so far.")
''')
md(r'''
**Comparisons with dating lean most on the multipliers where something is brought on the first day** (Table A7.1). The multipliers act on what comes from outside partners, not on what a named partner already carries. Without them, 23 of 145 ratios go from one side of "same" to the other. In every one the ratio is below 1 with the multipliers and above it without. Of the 23, 15 set a new partner, a new couple or a closed group against dating, out of 20 such comparisons. For a new couple among MSM the ratio goes from 0.38 (0.26–0.54) to 2.9 (2.1–3.8). Eleven of the 15 read "cannot say" already, and one reads "about the same". Three have a direction, all for MSM: the untested new couple ("lower"), the closed group tested today, and the new partner who has a long-term partner (both "likely lower"). These need the same caution.

The other eight set a group or couple of two years against dating, out of 66 comparisons with dating that bring nothing on the first day. Six of them read "cannot say". The other two are MSM with two and three ongoing partners, whose verdicts already lean to "higher".

**Comparisons between groups hold without the multipliers.** Testing every three months, doxyPEP and a new partner's test today still lower the risk in every place (Figure A7.1). Their sizes change: for MSM doxyPEP with testing leaves 0.48 times the risk and not 0.25. No comparison between two groups or two new partners changes side.

**The other choices matter in places:**

- *Fewer than one partner a year.* With one outside partner every two years, a partner brings between 0.51 and 0.66 times what one a year would. Under the slower rise seen in the population it would be between 0.66 and 0.81 times (Table A7.2).
- *Sex with each outside partner.* On the main count, the assumption moves the ratios for couples outside MSM by a factor of up to 2.1, for WSW with one outside partner a year (Table A7.3). With every infection counted, going from the most sex to the least changes what a partner with two outside partners brings by a factor of 1.7 to 1.9 (input 20 in Table A8.1).
- *Lasting infections that never end.* The median of the main count would move by less than 1% in every row. But a partner of ten years with two outside partners would bring 9.7 (5.9–17) times the HIV for MSM, and between 30 and 290 times elsewhere. A couple of ten years with nobody else would have about 150 times the HPV (Table A7.4).

**How often a couple has sex** matters most when your partner is known to have herpes (Table A7.6). At 20 times a year your risk of catching it is then between 0.24 and 0.28 times what it is at the usual number, and at 150 times a year between 1.5 and 1.7 times. HPV of the vaccine types passes more easily, and there the figure at 20 times a year is between 0.77 and 1.0 times. All of these are for someone not infected so far. In a couple that has sex less often, less has reached you already, so the risk ahead need not be lower.

**The most influential unmeasured input** is how often you have sex with an ongoing partner. It comes first in 6 of the 16 rows of Table A7.5: two ongoing partners, and a new partner who sees others, in every place except WSW. For WSW herpes transmission through vulva-to-vulva contact matters about as much in the same two scenarios. Both are assumptions, so they are priorities for research, not findings.
''')

# ---------------------------------------------------------------------------------------------------------------- A8
md(r'''
## A8. Which questions a tool would ask

A tool built on this model could ask people dozens of questions. A question is worth asking only if the answer moves the result by more than the result's own uncertainty. This section applies that test to 39 **inputs**, each in every place where it applies. An input is something a person could say about their situation, and its **levels** are the answers on offer. Each input is varied in one scenario, its **base scenario**. The rules, and the inputs with their expectations, were fixed before any result existed ([docs/scenario_model.md](docs/scenario_model.md)). Three things came later. The numbers of partners behind the levels of inputs 1, 2, 3, 18, 19 and 27 changed. Input 29 was added; it has no expectation. Inputs 30 and 31, about notification, were added with that part of the model. They were fixed before any scenario with notification was evaluated, also without an expectation, and are judged on days infected in a group whose partners notify each other as people usually do.

**The outcome.** Under the owner's rule 29 of the 39 inputs stay in at least one place, 4 keep two levels at most, 5 are fixed, and for 1 the model cannot say. Under the stricter rule the numbers are 25, 8, 5 and 1 (the lists under Table A8.2).

**The rule.** **F** is the largest factor between any two levels of an input. It is compared with a limit:

- F above the limit: the input **stays**. Neighbouring levels closer than the square root of the limit are merged.
- F between the square root of the limit and the limit: it keeps **two levels**, its first and its last.
- F below that: it is **fixed** at the scenario's own value.
- The two calculations move in opposite directions: **cannot say**, and it is not offered.

**The two versions.** The project's owner asked for F to be compared with **W**, the width of the 90% interval on the base scenario's ratio to its reference. The stricter version, added by Claude, uses **T**, the larger of W and **D**, the gap between the two calculations. T is the limit of §A2. Table A8.1 gives both. Which one to use is open with the owner.

**Partners known to have herpes or HIV** (inputs 8, 9, 10a, 13b and 21b). The rule is applied to them as it is written, but it fits badly for HIV. Their base scenario is compared with a couple whose HIV status is not known, whose risk is almost nothing. A ratio to almost nothing has a very wide interval, so the limit is enormous: a factor of 220 to 257 (Table A8.1). An input then stays only if one of its levels has no risk, or almost none. What to judge these inputs on is open with the owner.

**How it was run**

- The rules ask for all 4,000 draws, or for 1,000 if the results notebook takes more than 10 minutes or this one more than 20. The results notebook took 34 minutes, and this one 97 up to the end of this section. So the rules ask for 1,000 here. All 4,000 were used all the same, which departs from the rule but is the more exact of the two.
- Every input judged on a count of infections is judged in the reach reading. Table A8.4 shows where the first-passage reading might change that.
- The order of test dates (24) exists only in the simulation. It is judged there on the middle draw of Table A6.4. The rules do not name a draw, so that is Claude's choice.
''')
code(r'''
# number, words, and what the committed document expected of each input that can be judged ("stays", "fixed", something to look up, or nothing)
ASKED = {
    "your_partners_dating": ("1", "Your new partners a year, dating", "stays"), "your_outside_partners": ("2", "Your outside partners a year, in a couple", "stays"),
    "partner_outside_partners": ("3", "Your partner's outside partners a year", "stays"), "closed_or_open": ("4", "Your partner sees others, or has stopped", "stays"),
    "time_together": ("5", "How long together", "stays"), "partner_test_days_ago": ("6", "Partner tested negative, days ago", "stays"), "tested_on_joining": ("7", "Tested on joining", "stays"),
    "known_hsv2": ("8", "Your partner is known to have herpes", "stays"), "known_hiv": ("9", "Your partner is known to have HIV", "stays"), "your_prep_known_hiv": ("10a", "Your PrEP, when your partner has HIV", "stays"),
    "your_prep_dating": ("10b", "Your PrEP, dating", "as 10a: stays for HIV"), "your_doxypep": ("11a", "Your doxyPEP", "stays"), "your_vaccines": ("11b", "Your vaccines", "stays"), "your_act_profile": ("12", "Receptive, versatile or insertive", "stays"),
    "condoms_in_partnership": ("13a", "Condoms with your partner", None), "condoms_with_known_hsv2": ("13b", "Condoms with a partner who has herpes", None), "your_condoms_outside": ("14a", "Your condoms with outside partners", None), "partner_condoms_outside": ("14b", "Your partner's condoms with outside partners", None),
    "partner_testing": ("15", "Your partner's routine tests", None), "partner_doxypep": ("16a", "Your partner's doxyPEP", None), "partner_prep": ("16b", "Your partner's PrEP", None), "telling": ("17", "Notification, and treating together", None),
    "ongoing_partners": ("18", "Number of ongoing partners", None), "hops": ("19", "How many steps away the outside partners are", "third step merges with the second"), "outside_encounters": ("20", "Sex with each outside partner", None),
    "partnership_encounters": ("21a", "Sex a year with your partner", "fixed for curable infections; may stay for herpes and HIV"), "partnership_encounters_known_hsv2": ("21b", "Sex a year with a partner who has herpes", "may stay (not scored)"),
    "your_testing": ("22", "Your own routine tests", "lowers days infected"),
    "new_partners_class": ("23a", "Who your new partners are: their partner count", "stays"), "new_partners_routine": ("23b", "Who your new partners are: their routine", None),
    "new_partners_test_days_ago": ("23c", "Who your new partners are: their last negative test", "stays"), "test_dates": ("24", "The order of people's test dates", "fixed, or not resolved"),
    "partner_unnamed_ongoing": ("25", "Your partner's own casual partners", None), "partner_vaccination": ("26", "Your partner's vaccines", None), "partner_partners_before": ("27", "A new partner's partners a year until now", "stays"),
    "your_unnamed_casual": ("28", "Your own casual partners, in a couple", None), "ongoing_partner_sees_others": ("29", "How many others each ongoing partner sees", None),
    "chance_of_notifying": ("30", "How often partners notify each other", None), "treated_at_once": ("31", "Partners treated without waiting for a result", None)}
ON_DAYS = ("telling", "your_testing", "chance_of_notifying", "treated_at_once")       # judged on days infected, which depend on how the whole group is followed
assert set(ASKED) == set(inputs) == {e["input"] for e in raw["screening"]}
LEVEL = {"zero": "none", "half": "half", "one": "1", "two": "2", "three": "3", "five": "5", "fifteen": "15", "few": "few", "usual": "the usual number", "many": "many", "low": "the low number", "high": "the high number", "closed": "stopped", "open": "sees others",
         "not_tested": "not tested", "tested": "tested", "unknown": "not known", "positive": "has herpes", "suppressive": "has herpes, daily medicine", "suppressed": "HIV, suppressed", "on_treatment": "HIV, on treatment", "untreated": "HIV, not treated",
         "receptive_anal": "receptive", "versatile_anal": "versatile", "insertive_anal": "insertive", "no_condoms": "never", "always": "always", "none": "no tests", "yearly": "yearly", "quarterly": "every 3 months", "vaccinated": "vaccinated",
         "no_telling": "no", "telling": "yes", "usual_mix": "the usual mix", "never": "never", "none_stated": "none stated", "enc_20": "20", "enc_50": "50", "place": "the place's", "enc_150": "150", "p0_1": "0–1", "p2": "2", "p2_4": "2–4", "p3_4": "3–4", "p5_9": "5–9", "p10_19": "10–19",
         "p10plus": "10+", "doxy_off": "no doxyPEP", "doxy_on": "doxyPEP", "prep_off": "no PrEP", "prep_typical": "PrEP, typical adherence", "prep_high": "PrEP, high adherence", "no_casual": "none", "casual": "casual partners",
         "unscreened": "no tests", "annual": "yearly", "quarterly_doxy": "quarterly with doxyPEP", "new": "starts today", "years": "2 years", "long": "10 years", "together": "the same day", "staggered": "days of their own", "alternating": "evenly spaced", "p20_49": "20–49", "p50plus": "50+", "outside_bare": "none", "tests_quarterly": "as people use them", "lowest": "25 in 100", "highest": "95 in 100", "outside_always": "always", "as_dating": "their own number", "cohort": "as a 25-year-old of 2026"}
level = lambda n: n.removeprefix("days_") if n.startswith("days_") else LEVEL[n]
assert all(level(lv.name) for x in inputs.values() for lv in x.levels)      # every level has a name in words
levels_left = lambda groups: " | ".join(" = ".join(map(level, g)) for g in groups) or "–"

t0 = time.time()
rows = []
one_place = lambda x, place: replace(x, bases=((place, dict(x.bases)[place]),))
for place in PLACES:
    # a run of its own for each place, thrown away afterwards: every level's result is kept while its run lives
    here = {n: sc for n, sc in scenarios.items() if n.endswith(f"@{place}")}
    counts = ScenarioRun(nw, here, joint="lumped")
    counts_check = counts.simple()
    for name, x in inputs.items():
        if place in dict(x.bases) and name not in (*ON_DAYS, "test_dates"):
            rows.append(screen(counts, counts_check, one_place(x, place)).iloc[0].to_dict())
            if name == "partnership_encounters":        # the expectation written for it is by kind of infection
                measured = [{g: sum(counts.risk(dict(lv.scenarios)[place])[f"infections_{k}"] for k in ks) for g, ks in (("curable", CHLAMYDIA_GONORRHEA_SYPHILIS), ("lasting", HERPES_HIV_HBV))} for lv in x.levels]
                rows[-1]["by_kind"] = {g: max(_factor(_change(a[g], b[g])) for a, b in itertools.combinations(measured, 2)) for g in ("curable", "lasting")}
    del counts, counts_check
# the ones judged on days infected, under each way of following the whole group; the model's own is the one that counts
days_judged = {}
plain = {"site": run.simple(), "person": person.simple(), "lumped": check}      # the simple calculation under each
for name in ON_DAYS:
    for way, which in THREE.items():
        days_judged[name, way] = screen(which, plain[way], inputs[name])
    rows += days_judged[name, "site"].to_dict("records")
for place, base in inputs["test_dates"].bases:
    F, _, errors = of_dates(dates[place, 0.5])
    limits = threshold(run, plain["site"], base, "days_infected_ex_trich")
    said = {rule: outcome(F, limits[key]) if errors > 2 else "not resolved" for rule, key in (("owner", "W"), ("strict", "T"))}
    left = {f"{rule}_levels": _levels_left(tuple(SCHEDULES), list(dates[place, 0.5].T), limits[key], said[rule]) for rule, key in (("owner", "W"), ("strict", "T"))}
    way = direction(np.exp(np.log(dates[place, 0.5][:, -1] / dates[place, 0.5][:, 0]).mean()))
    rows.append(dict(input="test_dates", place=place, base=base.name, measure="days_infected_ex_trich", levels=tuple(SCHEDULES), F=F, F_nonzero=F, **limits, direction=way, **said, **left, equal=()))
judged = pd.DataFrame(rows)
judged["at"] = [list(ASKED).index(n) for n in judged.input]
judged["where"] = [list(PLACES).index(p) for p in judged.place]
judged = judged.sort_values(["at", "where"]).set_index(["input", "place"], drop=False)
print(f"{len(judged)} inputs and places judged, {judged.input.nunique()} inputs, in {time.time() - t0:.0f} s")
''')
code(r'''
def merges(r, limit):
    """whether the third step would be merged with the second: the factor between them against the square root of the limit"""
    two, three = (lumped.risk(dict(lv.scenarios)[r.place])[MAIN] for lv in inputs["hops"].levels[1:])
    return _factor(_change(two, three)) < np.sqrt(limit)
def as_expected(r, rule):
    expected, said = ASKED[r.input][2], r[rule]
    if expected is None or "not scored" in expected or said == "not judged":
        return "–"
    if r.input == "your_prep_dating":                          # the one expectation written for 10a and 10b is about HIV, and 10b is judged on the main count
        return "not comparable"
    return "yes" if {"stays": said == "stays", "fixed, or not resolved": said in ("fixed", "not resolved"), "lowers days infected": r.direction == "lower",
                     "third step merges with the second": r.input == "hops" and merges(r, r["W" if rule == "owner" else "T"]),
                     "fixed for curable infections; may stay for herpes and HIV": r.input == "partnership_encounters" and outcome(r.by_kind["curable"], r["W" if rule == "owner" else "T"]) == "fixed"}[expected] else "no"
for rule in ("owner", "strict"):
    judged[f"{rule}_expected"] = [as_expected(r, rule) for _, r in judged.iterrows()]
JUDGED_ON = {MAIN: "main count", "infections": "every infection", "infections_hiv": "HIV", "infections_hsv2": "herpes", "infections_hpv9v": "HPV, vaccine types", "days_infected_ex_trich": "days infected"}
rows = [{"no.": ASKED[r.input][0], "input": ASKED[r.input][1], "place": PLACES[r.place], "judged on": f"{JUDGED_ON[r.measure]}; {NAMES[r.base.split('@')[0]][0].lower() + NAMES[r.base.split('@')[0]][1:]}",
         "F": number(r.F) + (f" ({number(r.F_nonzero)} without the level at zero)" if np.isinf(r.F) else ""), "W": number(r.W), "D": number(r.D), "T": number(r["T"]), "first level to last": r.direction,
         "owner's rule (F, W)": r.owner, "stricter rule (F, T)": r.strict, "levels left, owner's rule": levels_left(r.owner_levels), "levels left, stricter rule": levels_left(r.strict_levels),
         "expected beforehand": ASKED[r.input][2] or "open", "as expected, owner's rule": r.owner_expected, "as expected, stricter rule": r.strict_expected} for _, r in judged.iterrows()]
show(rows, ["no.", "input", "place"], "Table A8.1. Every input, in every place it applies to. F: the largest factor between two of its levels. W: the width of the 90% interval on the base scenario's ratio to its reference. D: the gap between the "
     "two calculations for that ratio. T: the larger of W and D. Levels left: | separates the levels a tool would show, = joins those it would merge; two levels are the first and the last.")
print("Levels of one input whose figures are equal in every draw: " + ("; ".join(f"{ASKED[r.input][0]} ({PLACES[r.place]}): " + ", ".join(" = ".join(map(level, e)) for e in r.equal) for _, r in judged.iterrows() if r.equal) or "none"))
''')
code(r'''
BRIEF = {"stays": "stays", "two levels": "two", "fixed": "fixed", "cannot say": "cannot say", "not judged": "not judged", "not resolved": "not resolved"}
def drawn(name, place):
    if (name, place) not in judged.index:
        return None
    r = judged.loc[(name, place)]
    return dict(F=r.F, W=r.W, T=r["T"], note=BRIEF[r.owner] if r.owner == r.strict else f"{BRIEF[r.owner]} / {BRIEF[r.strict]}")
inputs_figure([(f"{ASKED[n][1]}  ({ASKED[n][0]})", {p: drawn(n, p) for p in PLACES}) for n in ASKED], PLACES,
              "Figure A8.1. What moving each input does (F), beside the two limits it is judged against (W and T)",
              ("Beside each row: the outcome under the owner's rule (F against W), and after the stroke under the stricter one (F against T) where it differs. “Two”: kept at its first and last levels.",
               "Where the two limits are the same, their bars join."))
plt.show()
''')
code(r'''
OUTCOMES = ["stays", "two levels", "fixed", "not resolved", "cannot say", "not judged"]
show([{"rule": words, "place": PLACES.get(p, "all four"), "inputs": len(g), **{o: int((g[rule] == o).sum()) for o in OUTCOMES}, "expected something": int(g[f"{rule}_expected"].isin(("yes", "no")).sum()), "as expected": int((g[f"{rule}_expected"] == "yes").sum())}
      for rule, words in (("owner", "the owner's (F against W)"), ("strict", "the stricter (F against T)")) for p, g in [*((p, judged[judged.place == p]) for p in PLACES), ("all", judged)]],
     ["rule", "place"], "Table A8.2. How many inputs come out each way. Input 10b is left out of the last two columns: its expectation is about HIV, and it is judged on the main count.")
tenb = judged[judged.input == "your_prep_dating"]
print("With 10b counted as expected to stay: " + "; ".join(f"{words}, {int((judged[f'{rule}_expected'] == 'yes').sum()) + int((tenb[rule] == 'stays').sum())} of {int(judged[f'{rule}_expected'].isin(('yes', 'no')).sum()) + len(tenb)} as expected"
      for rule, words in (("owner", "the owner's rule"), ("strict", "the stricter rule"))))
SHORT_PLACE = {"msm": "MSM", "het_women": "women", "het_men": "men", "wsw": "WSW"}
def where(name, rule, *said):
    g = judged[judged.input == name]
    return [SHORT_PLACE[p] for p in g.place[g[rule].isin(said)]]
for rule, words in (("owner", "Under the owner's rule (F against W)"), ("strict", "Under the stricter rule (F against T)")):
    print(words)
    stays = {n: where(n, rule, "stays") for n in ASKED}
    print("  stays somewhere, so it would be in the tool: " + "; ".join(f"{ASKED[n][0]} {ASKED[n][1]} ({', '.join(w) if len(w) < len(judged[judged.input == n]) else 'everywhere it applies'})" for n, w in stays.items() if w))
    left = [n for n in ASKED if not stays[n]]
    print("  two levels at most: " + ("; ".join(f"{ASKED[n][0]} {ASKED[n][1]} ({', '.join(where(n, rule, 'two levels'))})" for n in left if where(n, rule, "two levels")) or "none"))
    print("  in no place more than fixed: " + ("; ".join(f"{ASKED[n][0]} {ASKED[n][1]}" for n in left if not where(n, rule, "two levels", "cannot say", "not judged")) or "none"))
    print("  cannot say: " + ("; ".join(f"{ASKED[n][0]} {ASKED[n][1]} ({', '.join(where(n, rule, 'cannot say'))})" for n in ASKED if where(n, rule, "cannot say")) or "none")
          + ".  not judged: " + ("; ".join(f"{ASKED[n][0]} ({', '.join(where(n, rule, 'not judged'))})" for n in ASKED if where(n, rule, "not judged")) or "none") + "\n")
one_level = [f"{ASKED[r.input][0]} ({SHORT_PLACE[r.place]}, {words})" for _, r in judged.iterrows() for rule, words in (("owner", "owner's rule"), ("strict", "stricter rule")) if r[rule] == "stays" and len(r[f"{rule}_levels"]) == 1]
print("Stays, though merging leaves it a single level: " + ("; ".join(one_level) or "none"))
''')
code(r'''
# The calls that turn on a choice that is still open
rows = []
for name in ON_DAYS:
    for place in PLACES:
        said = {w: days_judged[name, w].set_index("place").loc[place] for w in THREE}
        for w in ("person", "lumped"):
            if (said[w].owner, said[w].strict) != (said["site"].owner, said["site"].strict):
                rows.append({"no.": ASKED[name][0], "input": ASKED[name][1], "place": PLACES[place], "the open choice": "what a diagnosis treats" if w == "person" else "how the group is followed", "the other way": WAY[w],
                             "as judged: owner's / stricter": f"{said['site'].owner} / {said['site'].strict}", "the other way: owner's / stricter": f"{said[w].owner} / {said[w].strict}",
                             "F, W, T as judged": ", ".join(number(said["site"][q]) for q in "FWT"), "F, W, T the other way": ", ".join(number(said[w][q]) for q in "FWT")})
for (name, place), r in judged.iterrows():
    base = scenarios[r.base]
    if place != "msm" or base.people[0].ongoing == 0:
        continue
    ref, m = base.reference, r.measure
    simple = check.risk(base.name)[m] / check.risk(ref)[m]
    others = {"casual partners taken out of both sides": lumped.like_for_like(base.name)[m] / lumped.like_for_like(ref)[m], "casual partners left on both sides (the ratio drawn)": lumped.risk(base.name)[m] / lumped.risk(ref)[m]}
    for words, ratio in others.items():
        T = max(r.W, _factor(np.median(ratio / simple)))
        said = "cannot say" if r.strict == "cannot say" else outcome(r.F, T)
        if said != r.strict:
            rows.append({"no.": ASKED[name][0], "input": ASKED[name][1], "place": PLACES[place], "the open choice": "which man the calculations are compared on", "the other way": words, "as judged: owner's / stricter": f"{r.owner} / {r.strict}",
                         "the other way: owner's / stricter": f"{r.owner} / {said}", "F, W, T as judged": ", ".join(number(r[q]) for q in "FWT"), "F, W, T the other way": ", ".join(map(number, (r.F, r.W, T)))})
show(rows or [{"no.": "none", "input": "", "place": ""}], ["no.", "input", "place"], "Table A8.3. Every call in Table A8.1 that would come out differently under the other side of a choice that is open. The rest do not turn on these choices.")
kinds = judged[judged.input == "partnership_encounters"]
print("Input 21a by kind of infection (F: chlamydia, gonorrhea and syphilis; herpes, HIV and hepatitis B; W): " + "; ".join(f"{PLACES[r.place]} {number(r.by_kind['curable'])}, {number(r.by_kind['lasting'])}, {number(r.W)}" for _, r in kinds.iterrows()))
''')
code(r'''
# Inputs whose base scenario, or one of whose levels, is a scenario whose reading gap is above its limit (Figure A2.1)
same_as = {(sc.system, sc.people, sc.partnerships, sc.tell): name for name, sc in scenarios.items()}
beyond = {f"{s}@{p}" for s, p in above.index}
rows = []
for (name, place), r in judged.iterrows():
    at = [r.base] + [same_as.get((sc.system, sc.people, sc.partnerships, sc.tell)) for lv in inputs[name].levels if not lv.options and not lv.sim for p, sc in lv.scenarios if p == place]
    hit = [n for n in dict.fromkeys(at) if n in beyond]
    if hit:
        rows.append({"no.": ASKED[name][0], "input": ASKED[name][1], "place": PLACES[place], "judged on": JUDGED_ON[r.measure], "the base scenario": "yes" if r.base in hit else "no",
                     "a level": "; ".join(NAMES[n.split("@")[0]] for n in hit if n != r.base) or "none", "outcome: owner's / stricter": f"{r.owner} / {r.strict}"})
show(rows, ["no.", "input", "place"], "Table A8.4. Inputs that involve a scenario in which the choice of reading matters by more than the uncertainty: whether that is the base scenario, and which of the levels it is. "
     "Only levels that are also scenarios of Table A1.3 can be found this way.")
print(f"This notebook ran in {(time.time() - START) / 60:.0f} minutes; its peak memory was {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** (30 if sys.platform == 'darwin' else 20):.1f} GB.")
''')
md(r'''
**How to read the outcome.** Table A8.1 has the outcome for each input and place, and Table A8.2 and the lists under it count them up. An input that stays in at least one place would be in the tool, and would be shown in the places where it stays. In the lists, "women" are women with male partners and "men" are men with female partners.

**An input could stay and still lose its levels.** Its first and last levels can differ by more than the limit while each level is close to the next, so merging them one by one would leave a single level. This happens to none of them (the last line under Table A8.2).

**Against what was expected.** Of the 75 cases with an expectation, 51 came out as expected under the owner's rule and 42 under the stricter one (Table A8.2). The clearest misses:

- Three inputs were expected to stay, and stay nowhere: a partner's negative test (6), being tested on joining (7) and your PrEP when your partner has HIV (10a). Under the stricter rule your vaccines (11b) and a new partner's partners until now (27) stay nowhere either.
- Receptive, versatile or insertive (12) was expected to stay as well. The two calculations disagree on its direction, so the model cannot say.
- Sex a year with your partner (21a) was expected to come out fixed for the infections that can be cured. It stays in every place. For those infections F is between 2.5 and 4.1, above W everywhere. The line under Table A8.3 gives F by kind of infection, as the expectation was written.
- The order of test dates (24) was expected to come out fixed, or too small to tell from chance. It keeps two levels in every place.

For your PrEP while dating (10b), one expectation was written together with 10a, and it is about HIV with a partner who has it. On the main count, on which 10b is judged, PrEP changes next to nothing: F is 1 in every place (Table A8.1). Claude reads the two as not comparable and leaves 10b out of the count. The line under Table A8.2 counts it the other way.

**A partner known to have herpes or HIV** (Table A8.1). Whether your partner has herpes (8) or HIV (9) stays under both rules wherever it applies. For herpes, condoms (13b) stay for men with female partners and are fixed for MSM and for women with male partners. How often you have sex (21b) stays for men with female partners and WSW, and keeps two levels for the other two. Your PrEP when your partner has HIV (10a) is fixed everywhere, although it moves the risk by a factor of 5.6 to 9.3. That says nothing about whether PrEP is worth taking: the limit is the spread of a ratio to almost nothing, and for MSM two years without infection hide what PrEP does at typical adherence (§A2). In a new partnership PrEP lowers the risk in all three places (results notebook, Table 5.2).

**What turns on an open choice** (Table A8.3)

- *What a diagnosis treats*, the site or the person: no outcome changes.
- *How the group is followed*, by site or by person: one outcome changes. For MSM your own routine tests (22) keep two levels by site, and stay by person, under both rules.
- *Which man MSM are compared with*: five outcomes change, all of them for MSM and only under the stricter rule. They are your new partners a year (1), your doxyPEP (11a), and your new partners' partner count, routine and last negative test (23a, 23b and 23c). Each keeps more when both men are taken with casual partners, or both without. The exception is 23c, which changes only without them. These inputs are judged on a man dating few new partners a year, who has casual partners. The rule removes them from the reference man and not from him, which makes D large (results notebook, §9).
- *Which reading of risk is used.* No outcome was worked out in the first-passage reading. Table A8.4 lists the inputs that involve a scenario in which the choice of reading matters: how long together (5), and whether your partner has herpes (8). Input 8 is judged on herpes, for which the two readings are the same (Table A2.1). So of the two only input 5 could change.
''')

# ---------------------------------------------------------------------------------------------------------------- A9
md(r'''
## A9. Tests against studies of couples

The model was compared once with studies of couples, by rules written before any comparison. It agreed with 11 of 20 comparisons, from 12 studies. Eight of the nine misses were too high, and one was too low. The model has been changed three times since. Chlamydia passes less easily, because of this test. Nobody named keeps an HIV diagnosis quiet, which moved none of these comparisons. And some treatments fail. The comparison was not run again. The reading is in [docs/scenario_tests.md](docs/scenario_tests.md#results), and every figure in [docs/scenario_tests_results.md](docs/scenario_tests_results.md). No cell here repeats it.
''')

# ---------------------------------------------------------------------------------------------------------------- A10
md(r'''
## A10. Notifying partners about a positive test

This is the analysis behind §7 of the results notebook, which explains the four settings (nobody is notified, seldom, as people usually do, and always) and says which choices are the owner's. How the process runs, its values, the groups and what was expected were all written down before any result ([docs/scenario_model.md](docs/scenario_model.md#partners-notifying-each-other-fixed-before-the-numbers)). Trial figures were seen before this run, and nothing was changed to fit them. One step for HIV was changed after they had been seen, to follow a general rule of the owner's as Claude reads it; the same document says how. The two inputs a tool might ask about are judged in §A8 (numbers 30 and 31).

**Both ways a diagnosis can clear are shown.** Under "always", a diagnosis treats everyone at every body site. The other settings end the infection at the site where it was found, as the rest of this model does. So part of the gap between them is not notification. Where every setting treats the whole person, the gap is notification alone.

**A treatment that fails sends no notice in this arithmetic.** In life partners would be notified whatever the treatment does. The simulation below has it that way. The difference makes notification look slightly weaker here.
''')
code(NOTIFY)
code(r'''
VALUES = {"partner_notified_main": "a main partner is notified", "partner_notified_casual": "an ongoing partner who is not a main partner is notified", "partner_care_main": "a main partner who is notified goes for care",
          "partner_care_casual": "an ongoing partner who is notified goes for care", "partner_treated_at_once": "a partner of the person diagnosed, once seen, is treated without waiting for a result",
          "days_to_notice": "days from diagnosis to notice (simulation only)", "days_notice_to_seen": "days from notice to being seen (simulation only)", "days_test_to_treatment": "days from test to treatment, if waiting for a result (simulation only)"}
by_id = {r["param_id"]: r for r in ds.rows if r["param_id"] in VALUES}
show([{"input": words, "lowest": by_id[k]["low"], "most likely": by_id[k]["mode"], "highest": by_id[k]["high"], "drawn": text(interval(nw.g(k))), "grade": by_id[k]["quality"]} for k, words in VALUES.items()], "input",
     "Table A10.1. The values behind “as people usually do”: lowest, most likely and highest, and what the draws come to, median (90% interval). “Seldom” has 0.50 and 0.25 for being notified (main and other partners), 0.50 and 0.25 for going for care, and nobody treated without a result. Grades: B good, C weak or indirect, X assumed.")
''')
code(r'''
# Every group, setting and place, with both ways a diagnosis can clear, and the variations, worked out in a few processes at once
t0 = time.time()
everything = [(which, f"{of_setting(g, w)}@{p}") for which in (run, person, plain["site"], plain["person"]) for g in GROUPS for w in (None, *SETTINGS) for p in PLACES]
VARIED = ("group_two_open_tests", "couple_theirs_known_2")
VARIATION = {"passed_on_less": "a notice is passed on less often (0.45)", "not_passed_on": "a notice is not passed on", "nobody_at_once": "nobody is treated without a result", "casual_as_main": "ongoing partners notify and go for care as main partners do"}
varied = {(g, p): variations(scenarios[f"{of_setting(g, 'usual')}@{p}"]) for g in (*VARIED, "group_open_3hop_tests") for p in PLACES}
everything += [(run, sc) for (g, p), found in varied.items() for v, (sc, _) in found.items() if v in VARIATION and (g in VARIED or v == "not_passed_on")]
solve_ahead(everything)
WAYS_CLEARED = {"the site where it was found": (run, plain["site"]), "the whole person": (person, plain["person"])}
DAYS = "days_infected_ex_trich"
def said(which, simple, g, w, p):
    c = compare(which, f"{of_setting(g, w)}@{p}", f"{g}@{p}", metric=DAYS, check=simple)
    return f"{text(statistics(c, 'network'))}, {c['verdict']}"
show([{"people": NAMES[g], "place": PLACES[p], **{f"{SETTING_WORDS[w]}; clears {how}": said(*runs, g, w, p) for how, runs in WAYS_CLEARED.items() for w in SETTINGS}} for g in GROUPS for p in PLACES], ["people", "place"],
     "Table A10.2. Days infected with chlamydia, gonorrhea or syphilis in the coming year ÷ with nobody notified, under both ways a diagnosis can clear: network calculation, median (90% interval), and the verdict of the two calculations. "
     "Everything about notification is the same in both calculations, so the verdict is no evidence for it.")
print(f"{time.time() - t0:.0f} s")
''')
code(r'''
shares = {(how, g, w, p): share_of_perfect(which, *(f"{of_setting(g, x)}@{p}" for x in (None, w, "perfect"))) for how, (which, _) in WAYS_CLEARED.items() for g in GROUPS for w in ("seldom", "usual") for p in PLACES}
show([{"people": NAMES[g], "place": PLACES[p], **{f"{SETTING_WORDS[w]}; clears {how}": share_text(shares[how, g, w, p]) for how in WAYS_CLEARED for w in ("seldom", "usual")}} for g in GROUPS for p in PLACES], ["people", "place"],
     "Table A10.3. The share of what “always” does that the other settings get: (nobody − setting) ÷ (nobody − always) in days infected, median (90% interval). A draw in which “always” lowers the days by less than 10% is left out; where that happens, the number of draws left is given.")
print("Draws left out: " + ("none" if all(np.isfinite(x).all() for x in shares.values()) else str({k: int((~np.isfinite(x)).sum()) for k, x in shares.items() if not np.isfinite(x).all()})))
''')
code(r'''
BY = {"days with chlamydia": "days_infected_chlamydia", "days with gonorrhea": "days_infected_gonorrhea", "days with syphilis": "days_infected_syphilis", "days with trichomoniasis": "days_infected_trichomoniasis",
      "infections a year, reinfections counted": "per_year_ex_trich", "main count": MAIN}
def of_nobody(g, w, p, key):
    return "–" if key not in run.risk(f"{g}@{p}") else "none" if not run.risk(f"{g}@{p}")[key].any() else text(against_nobody(run, g, w, p, key))
show([{"people": NAMES[g], "notified": SETTING_WORDS[w], "place": PLACES[p], **{words: of_nobody(g, w, p, key) for words, key in BY.items()}} for g in GROUPS for w in SETTINGS for p in PLACES], ["people", "notified", "place"],
     "Table A10.4. Each setting ÷ nobody notified, by infection, and the two counts of new infections: network calculation, median (90% interval), clearing the site where it was found. Infections a year: chlamydia, gonorrhea and syphilis.")
show([{"people": NAMES[g], "place": PLACES[p], **{f"{what}: {SETTING_WORDS[w]}": of_nobody(g, w, p, key) for what, key in (("your risk of HIV", "infections_hiv"), ("days with HIV, not knowing", "days_unaware_hiv")) for w in SETTINGS}}
      for g in GROUPS for p in PLACES], ["people", "place"],
     "Table A10.5. HIV: each setting ÷ nobody notified, network calculation, median (90% interval). Someone diagnosed with HIV always tells every partner; what varies is whether it is passed on and whether people go to be tested.")
''')
code(r'''
def variation_cells(g, key=DAYS):
    # the five ways notification could work, each against the same people when nobody is notified. The whole person is compared with nobody notified in the same variant
    def cell(which, scenario, p):
        q = paired_ratio(which.risk(scenario)[key], which.risk(f"{g}@{p}")[key])
        return dict(network=q, note=text(q))
    rows = [("as people usually do (used)", {p: cell(run, f"{of_setting(g, 'usual')}@{p}", p) for p in PLACES})]
    rows += [(words, {p: cell(run, varied[g, p][v][0], p) for p in PLACES}) for v, words in VARIATION.items()]
    return rows + [("a diagnosis clears the whole person", {p: cell(person, f"{of_setting(g, 'usual')}@{p}", p) for p in PLACES})]
variants_figure([(NAMES[g], variation_cells(g)) for g in VARIED], PLACES, ("network",), 0.05, 1.5,
                "Figure A10.1. Other ways that notification could work, each with one change from what people usually do: days infected with\nchlamydia, gonorrhea or syphilis in the coming year, as a ratio to the same people when nobody is notified (median and 90% interval)",
                ("In the couple there is nobody to pass a notice on to, and the partner is a main partner already, so three of the five change nothing.",), labels={"network": "median and 90% interval"})
plt.show()
''')
code(r'''
# The arithmetic against the simulation of the same process, and what waiting does, at a low, a middle and a high draw
t0 = time.time()
at = list(itertools.product(GROUPS, PLACES, (0.1, 0.5, 0.9)))
jobs = {key: waiting_job(*key) for key in at}
with ProcessPoolExecutor(4) as pool:
    waited = dict(zip(at, pool.map(waiting, *zip(*jobs.values()))))
rows, near = [], []
for (g, p, q), x in waited.items():
    d = jobs[g, p, q][0][0]["draw"]
    model = float(run.risk(f"{of_setting(g, 'usual')}@{p}")[DAYS][d] / run.risk(f"{g}@{p}")[DAYS][d])
    simulated, error = x["short"]["days_ratio"], x["short"]["days_ratio_se"]
    ok = agree(model, simulated, error)
    near.append((ok, model / simulated))
    show_ = lambda way: f"{x[way]['days_ratio']:.2f} ± {x[way]['days_ratio_se']:.2f}"
    rows.append({"people": NAMES[g], "place": PLACES[p], "draw": QUANTILE[q], "the arithmetic": f"{model:.2f}", "simulated, instant": show_("short"), "agree": "yes" if ok else "no", "with delays and a pause": show_("full"), "with delays, no pause": show_("no_pause"),
                 "infections behind it": min(x[way]["seen"] for way in x)})
show(rows, ["people", "place", "draw"], "Table A10.6. Days infected when people notify as they usually do ÷ with nobody notified, on single draws: the arithmetic, the simulation of the same instant process, and the simulation with days between the steps (± one standard error). "
     "Draws: the 10th, 50th and 90th in every hundred, in the order of this ratio. Agreement is by the rule of §A6. Infections behind it: the fewest infections of you in any of the four runs; below 400 the errors are not to be believed.")
print(f"The arithmetic agrees with the simulation in {sum(ok for ok, _ in near)} of {len(near)}; arithmetic ÷ simulation {spread(np.array([r for _, r in near]))}. {time.time() - t0:.0f} s")
for q, word in QUANTILE.items():
    for way, words in (("full", "with a pause"), ("no_pause", "without")):
        factors = [x[way]["days_ratio"] - x["short"]["days_ratio"] for (*_, r), x in waited.items() if r == q]
        print(f"What the delays add to the ratio, {word} draw, {words}: {min(factors):+.2f} to {max(factors):+.2f}, median {np.median(factors):+.2f}")
''')
code(r'''
# The 13 expectations written down beforehand, each against the medians it names
middle = lambda which, g, w, p, key: float(against_nobody(which, g, w, p, key)[1])
share_at = lambda how, g, w, p: float(np.nanmedian(shares[how, g, w, p]))
SITE, PERSON = WAYS_CLEARED
ONGOING, TWO_PARTNERS, LINE_OF_FOUR, COUPLE = GROUPS[:4], GROUPS[:3], GROUPS[3], GROUPS[4]
OTHERS = ("het_women", "het_men", "wsw")
expected = []
def judge(number, words, figures, holds):
    # `figures` {(group or None, place): a figure}; `holds` says whether one is as expected
    wrong = [key for key, x in figures.items() if not holds(x)]
    low, high = min(figures.values()), max(figures.values())
    expected.append({"no.": number, "expected": words, "found, lowest to highest": number_range(low, high), "held": "yes" if not wrong else f"no: {len(wrong)} of {len(figures)} outside", "outside in": "; ".join(f"{SHORT_GROUP[g]} ({SHORT_PLACE[p]}) {number_(figures[g, p])}" for g, p in wrong) or "–"})
number_ = lambda x: f"{x:.3f}" if 0.95 < x < 1.05 and x != 1 else f"{x:.2f}" if x >= 0.095 or x == 0 else f"{x:.2g}"
number_range = lambda a, b: number_(a) if number_(a) == number_(b) else f"{number_(a)} to {number_(b)}"
SHORT_GROUP = {"group_two_open_tests": "two partners, 3-monthly tests", "group_two_open_yearly": "two partners, yearly tests", "group_two_open_one_tests": "two partners, one tests", "group_open_3hop_tests": "line of four", "couple_theirs_known_2": "couple"}
for how, (which, _) in WAYS_CLEARED.items():
    steps = {(g, p): max(b / a for a, b in itertools.pairwise([1.0, *(middle(which, g, w, p, DAYS) for w in SETTINGS)])) for g in GROUPS for p in PLACES}
    judge("1", f"Days fall in order: nobody, seldom, usual, always. Largest step ratio below 1. Clears {how}", steps, lambda x: x < 1)
judge("2", "Couple: usual gets a share of 0.45 to 0.8. Clears the whole person", {(COUPLE, p): share_at(PERSON, COUPLE, "usual", p) for p in PLACES}, lambda x: 0.45 <= x <= 0.8)
for how in WAYS_CLEARED:
    judge("2", f"Couple: seldom gets a share of 0.1 to 0.4. Clears {how}", {(COUPLE, p): share_at(how, COUPLE, "seldom", p) for p in PLACES}, lambda x: 0.1 <= x <= 0.4)
for how in WAYS_CLEARED:
    judge("3", f"Groups: usual gets a share of 0.2 to 0.55. Clears {how}", {(g, p): share_at(how, g, "usual", p) for g in ONGOING for p in PLACES}, lambda x: 0.2 <= x <= 0.55)
    judge("3", f"Groups: seldom gets a share below 0.15. Clears {how}", {(g, p): share_at(how, g, "seldom", p) for g in ONGOING for p in PLACES}, lambda x: x < 0.15)
judge("4", "Usual notification does more with yearly than with three-monthly tests: one ratio ÷ the other below 1", {(GROUPS[1], p): middle(run, GROUPS[1], "usual", p, DAYS) / middle(run, GROUPS[0], "usual", p, DAYS) for p in PLACES}, lambda x: x < 1)
judge("5", "Where one partner tests, always brings the days below 0.67", {(GROUPS[2], p): middle(run, GROUPS[2], "perfect", p, DAYS) for p in PLACES}, lambda x: x < 0.67)
judge("6", "Couple: the usual ratio is lower outside MSM. That ratio ÷ the one for MSM", {(COUPLE, p): middle(run, COUPLE, "usual", p, DAYS) / middle(run, COUPLE, "usual", "msm", DAYS) for p in OTHERS}, lambda x: x < 1)
passing = {(g, p): float(paired_ratio(run.risk(varied[g, p]["not_passed_on"][0])[DAYS], run.risk(f"{of_setting(g, 'usual')}@{p}")[DAYS])[1]) for g in (LINE_OF_FOUR,) for p in PLACES}
judge("7", "Line of four: not passing notices on changes the days by a factor below 1.1", passing, lambda x: 1 / 1.1 < x < 1.1)
furthest = lambda a, b: float(np.abs(a - b).max())                # the largest difference in any draw: "to the last digit" is 0
judge("7", "Couple: not passing them on changes nothing. Largest difference in days, in any draw", {(COUPLE, p): furthest(run.risk(varied[COUPLE, p]["not_passed_on"][0])[DAYS], run.risk(f"{of_setting(COUPLE, 'usual')}@{p}")[DAYS]) for p in PLACES}, lambda x: x == 0)
def unchanged_reach(p):
    # the chance that each infection your partner brings home gets to you: the largest difference that notification makes to it, over every draw and infection it covers
    seeds = [run.parts(f"{of_setting(COUPLE, w)}@{p}")["seeds"] for w in (None, "usual")]
    return max(furthest(a["reach"], b["reach"]) for k in CURABLE if k in seeds[0] for a, b in zip(seeds[0][k], seeds[1][k]))
judge("8", "Couple: the part of the main count from new infections doesn't change. Largest difference in any draw", {(COUPLE, p): unchanged_reach(p) for p in PLACES}, lambda x: x == 0)
judge("8", "Couple: the main count falls by a factor below 1.05", {(COUPLE, p): middle(run, COUPLE, "usual", p, MAIN) for p in PLACES}, lambda x: 1 / 1.05 < x <= 1)
judge("8", "Groups: the main count falls, by less than a quarter", {(g, p): middle(run, g, "usual", p, MAIN) for g in ONGOING for p in PLACES}, lambda x: 0.75 < x < 1)
judge("9", "Groups: infections a year are 0.75 to 1 times as many", {(g, p): middle(run, g, "usual", p, "per_year_ex_trich") for g in ONGOING for p in PLACES}, lambda x: 0.75 <= x <= 1)
judge("10", "Trichomoniasis falls less than chlamydia: one ratio of days ÷ the other above 1", {(g, p): middle(run, g, "usual", p, "days_infected_trichomoniasis") / middle(run, g, "usual", p, "days_infected_chlamydia") for g in GROUPS for p in OTHERS}, lambda x: x > 1)
judge("11", "Couple: your risk of HIV doesn't change, under any setting. Largest difference in any draw", {(COUPLE, p): max(furthest(run.risk(f"{of_setting(COUPLE, w)}@{p}")["infections_hiv"], run.risk(f"{COUPLE}@{p}")["infections_hiv"]) for w in SETTINGS) for p in PLACES}, lambda x: x == 0)
judge("12", "Two partners: your risk of HIV falls by a factor below 1.05", {(g, p): middle(run, g, "usual", p, "infections_hiv") for g in TWO_PARTNERS for p in PLACES}, lambda x: 1 / 1.05 < x < 1)
judge("12", "Line of four: your risk of HIV is 0.75 to 0.99 times as high", {(LINE_OF_FOUR, p): middle(run, LINE_OF_FOUR, "usual", p, "infections_hiv") for p in PLACES}, lambda x: 0.75 <= x <= 0.99)
judge("13", "Couple, outside MSM: days with HIV and not knowing are 0.2 to 0.65 times as many", {(COUPLE, p): middle(run, COUPLE, "usual", p, "days_unaware_hiv") for p in OTHERS}, lambda x: 0.2 <= x <= 0.65)
judge("13", "Couple, MSM: 0.6 to 0.95 times", {(COUPLE, "msm"): middle(run, COUPLE, "usual", "msm", "days_unaware_hiv")}, lambda x: 0.6 <= x <= 0.95)
show(expected, ["no.", "expected"], "Table A10.7. What was expected of notification before any result, and what came out. Each figure is a median over the draws, and the range runs over the groups and places the expectation names. It fails if any of them is outside.")
t = pd.DataFrame(expected)
whole = t.groupby("no.", sort=False)["held"].apply(lambda x: (x == "yes").all())
print(f"{int(whole.sum())} of {len(whole)} expectations held in full: {', '.join(whole.index[whole])}. Failed somewhere: {', '.join(whole.index[~whole])}.")
''')
code(r'''
notified = rows_for(lambda s: s in NOTIFICATION)
show(every_column(notified), ["scenario", "place"], "Table A10.8. The scenarios about notification on the count each is measured by: ratio to the scenario each is compared with, median (90% interval). The columns and marks are those of Table A2.1. The three groups that are new here are compared with the like group in which nobody tests.")
same_group = notified.scenario.str.contains("_notify")
print(f"Reading gap above its limit: {int(notified.over[same_group].sum())} of {int(same_group.sum())} comparisons of a group with notification and without it, "
      f"and {int(notified.over[~same_group].sum())} of the other {int((~same_group).sum())}.")
''')
md(r'''
**Which way a diagnosis clears changes little.** No verdict differs between the site and the whole person (Table A10.2). Where the whole person is cleared, notification cuts the days infected slightly less for heterosexual people: with usual notification the ratio is up to 0.08 higher, and with "always" up to 0.09. The share of what "always" does moves by 0.05 at most (Table A10.3).

**By infection, usual notification does most for syphilis and least for trichomoniasis**, in every group and place (Table A10.4). It leaves between 0.16 and 0.44 times the days with syphilis, 0.20 to 0.78 with gonorrhea, 0.26 to 0.85 with chlamydia and 0.66 to 0.89 with trichomoniasis. Trichomoniasis was expected to fall less than chlamydia, because routine tests look for it in only a share of people.

**The count of infections moves less than the days.** Usual notification leaves the main count at 0.99 to 1.00 times in the couple and in the groups with two partners (Table A10.4). In the line of four it is between 0.78 and 0.98 times. The verdict there is "lower" for MSM, "lower or about the same" for heterosexual people and "about the same" for WSW (Table A10.8).

**For HIV, notification mostly shortens the time you have it without knowing** (Table A10.5). Usual notification leaves between 0.33 and 0.90 times those days outside WSW. For WSW it is 0.82 times where all three test every three months, and 0.96 to 0.99 elsewhere. Your risk of catching it changes only in the line of four. There usual notification leaves between 0.50 and 0.58 times the risk, except for WSW, where it hardly changes.

**What matters in the process is whether ongoing partners are notified and go for care** (Figure A10.1). If they did both as often as main partners do, the ratio in the group with two ongoing partners would fall from 0.52 to 0.36 for MSM, and by 0.15 to 0.17 in the other places. The other variations move it by 0.08 at most. In the couple no variation moves it by more than 0.03, and three of the five change nothing.

**The simulation gives notification slightly more than the arithmetic does** (Table A10.6). The two agree in 45 of 60 cases. In all 15 that fail, the arithmetic leaves too many days. Over all 60 its ratio is 1.09 (0.89–1.40) times the simulated one, as median and range. Part of this is that a failed treatment sends no notice in the arithmetic.

**Waiting takes some of it back.** With delays and a pause in sex while people wait, the ratio rises by 0.01 to 0.02 in the median. With delays and no pause it rises by 0.05 to 0.07, and by up to 0.19 (the lines under Table A10.6). The arithmetic's figure lies between the two in the median. Five of the 60 cases rest on fewer than 400 infections, too few to judge.

**What was expected, and what the failures mean** (Table A10.7). Of the 13 expectations 7 held in full and 6 failed somewhere. Nearly all the failures say the same thing: in this model notification does more than was expected.

- *Usual and seldom notification get closer to "always" than expected (2 and 3).* Usual notification gets 0.78 to 0.85 of what "always" does in the couple, where at most 0.8 was expected, and 0.45 to 0.79 in the groups, where at most 0.55 was. Seldom gets up to 0.56 in the couple and up to 0.28 in the groups, where at most 0.4 and less than 0.15 were expected. The bands started from the chance that one notice succeeds. They probably allowed too little for a partner who is missed once and reached after the next diagnosis.
- *Passing a notice on matters in the line of four (7).* If nobody passed one on, you would be infected on 1.19 to 1.29 times as many days. Less than 1.1 was expected. That counted only notices that start at the far end and have to be sent three times. But all four people test, so a notice can start nearer to you. In the group with two ongoing partners passing on matters little (Figure A10.1), and in the couple there is nobody to pass a notice on to.
- *You catch infections less often than expected (9).* Usual notification leaves between 0.31 and 0.98 times the infections a year in the groups, reinfections counted, where at least 0.75 was expected. The line of four has the lowest, 0.31 to 0.47. The likely reason is that fewer partners are left to reinfect you.
- *HIV in the line of four (12)* falls to between 0.50 and 0.58 times outside WSW, where at least 0.75 was expected.
- *WSW are the exception (12 and 13).* Notification hardly changes their risk of HIV in the line of four (0.99 times), or their days with HIV and not knowing in the couple (0.96 times). More was expected of both.

**These failures show that the model's arithmetic was misjudged beforehand, not that notification does this much in life.** Studies of couples suggest that the model makes too much of treating partners (results notebook, §7 and §9).

**The reading gap is counted apart here.** The rule asks whether the choice of reading moves a ratio by more than its uncertainty. A group with notification and the same group without it share nearly everything, so the uncertainty is often a percent or less, and a gap of the same size can be above the limit. That happens in 36 of the 56 comparisons of this kind, and in none of the other 12 (the line under Table A10.8). The gaps themselves are small there: a factor of 1.14 at most. The rule is the one of §A2, unchanged.
''')


def main():
    nb.main(__doc__, timeout=14400)


if __name__ == "__main__":
    main()
