"""Generate scenarios_appendix.ipynb, the analysis behind scenarios.ipynb, from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_scenario_appendix.py              # write scenarios_appendix.ipynb without outputs
    .venv/bin/python scripts/make_scenario_appendix.py --execute    # ... and execute it in place
    .venv/bin/python scripts/make_scenario_appendix.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_scenario_appendix.py --quick      # check a change: scenarios_appendix.quick.ipynb, 300 draws, short simulations

It runs the same model on the same draws as the results notebook (SETUP and RUN are imported from make_scenario_notebook.py), so a
number here and the same number there are identical. Sections, tables and figures are numbered A1, A2, ...; the results notebook's
are 1, 2, .... The rules it applies were fixed before any result: docs/scenario_model.md, "Rules fixed before the numbers".

The text is hand-written from the notebook's own outputs: update it here when results move.
"""

from __future__ import annotations

from make_scenario_notebook import RUN, SETUP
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

**Words used throughout**

- A **scenario** is one described situation: **you**, whose risk is counted, and the people you are with. The people described are the **group**. Anyone in it other than you is a **named person**.
- A **place** is the population you belong to: men who have sex with men (MSM), women with male partners, men with female partners, or women who have sex with women (WSW).
- **Outside partners** are anyone's new partners who are not described. They come from the network model's population. A group is **closed** if nobody in it has any.
- A **couple** is a main partnership. An **ongoing partner** is someone you go on seeing who is not a main partner. **Casual partners** are men a man sees again who are not described in the scenario.
- Every result is a ratio to another scenario, the **reference**. Unless a table says otherwise that is someone dating, with five new partners a year.
- The **main count** is infections other than HPV and trichomoniasis.
- The **network calculation** is the result: it takes outside partners from the network model. The **simple calculation** is the check: every outside partner has the infections surveys find.
- The **verdict** puts the two calculations together in words, such as "lower" or "cannot say" (results notebook, §1). For MSM it uses the ratio to a man without casual partners, because the simple calculation has none. A star marks a verdict that does not fit the ratio drawn.
- The **reach reading** counts each infection that enters the group once, and asks whether it reaches you. It is the headline. The **first-passage reading** is the chance that you are infected at least once within a year, given that you are not infected today.
- Two **marks** are warnings and change no number. *Several at once*: an infection is often present in the group, so the main count may be too high. *Carries more than the population*: a partner of some years ends up with a lasting infection more often than people like them.
- **Median (90% interval)**: the middle of the 4,000 draws, and the range that holds the middle nine tenths of them.

**What limits everything here.** The outside partners come from the [network model](network.ipynb), so its weak points are this model's too. It multiplies infection rates to match surveys, and those multipliers have no clear meaning. Its slow rise of risk with partner count is a pattern between people, not a finding about one person. Its inputs were corrected after some of its misses had been seen. The results notebook lists the other limits (§7).

**What was left out to keep the run short.** Nothing below uses fewer draws than the results notebook. The simulation (§A6) covers six of the 35 scenarios, two places, two infections and three draws. The model's other options (§A7) are run on a few scenarios each, except that the multipliers are taken out of every comparison.

Unless a line says otherwise, the choices described here are Claude's, and the project's owner has not reviewed them.
''')

code(SETUP)
code(RUN)

code(r'''
# What this appendix adds to the two cells above, which are the results notebook's own
import itertools, yaml
from dataclasses import replace
from safer import Cell, PersonRun
from safer.model import CURABLE
from safer.scenario import Partnership, Person, Scenario, Status, engine, load_inputs, screen
from safer.scenario.figures import gap_figure, inputs_figure, reach_figure, simulation_figure, variants_figure
from safer.scenario.run import CROWDED, _change, _factor, _levels_left, outcome
from safer.scenario.sim import SimOptions, extract, simulate_rates

pd.set_option("display.max_rows", 400)
raw = yaml.safe_load((ds.root / "data" / "scenarios.yaml").read_text())
inputs = {x.name: x for x in load_inputs(ds)}
SIM_SCALE = 0.1 if QUICK else 1.0                              # length of the simulations, as a share of the committed run's
WITHIN = 0.15                                                  # the model agrees with the simulation within this share of it, or within three standard errors: written before the first simulation was run
lumped = run.variant(joint="lumped")                           # the quicker way of following the group (section A5): the counts are the same, so what needs only counts uses it
# each place's system, side, own routine, act profile and partner pool, as the network and strategy notebooks name them
WHO_IS = {"msm": ("msm", "men", "quarterly", "versatile_anal", "msm"), "het_women": ("het", "women", "unscreened", "receptive_vaginal", "msw"),
          "het_men": ("het", "men", "unscreened", "insertive_vaginal", "wsm"), "wsw": ("wsw", "women", "unscreened", "wsw", "wsw")}
names_of = lambda ks: ", ".join(PATHOGEN_LABELS[k] for k in ks) or "–"
percent = lambda x: "0%" if not np.any(x) else (lambda q: f"{100 * q[1]:.2g}% ({100 * q[0]:.2g}–{100 * q[2]:.2g})")(np.quantile(x, (0.05, 0.5, 0.95)))
def number(x):
    """a single figure as text, two or three significant digits"""
    return "–" if x is None or np.isnan(x) else "∞" if np.isinf(x) else "0" if x == 0 else f"{x:.0f}" if abs(x) >= 100 else f"{x:.3g}" if abs(x) >= 1 else f"{x:.2g}"
apart = lambda x: "none" if x == 0 else "under 10⁻¹²" if x < 1e-12 else number(x)          # a difference that is only the rounding of the arithmetic, in words
def show(rows, index, caption):
    display(pd.DataFrame(rows).set_index(index).style.set_caption(caption))
''')

# ---------------------------------------------------------------------------------------------------------------- A1
md(r'''
## A1. The scenarios at a glance

Table A1.1 says what a place stands for, Table A1.2 what people do with partners outside the group, and Table A1.3 who is in each scenario. All three show the file the model itself runs from (`safer-dataset/data/scenarios.yaml`). The numbers and the wording are Claude's choices, and so is the reference.

**One detail matters for MSM.** The tests of a named person check every body site. In the network model's population, only a share of the men who test every three months have the throat and rectum checked. So a named man's tests find more than the population's do. Whether named men should be tested as the population is tested is open with the project's owner.

Seven scenarios with a partner known to have herpes or HIV are planned and not in the file yet.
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
def of_person(p):
    n = p["partners"]
    return f"{n:g} a year" + (f" ({p['partners_before']:g} until they joined)" if "partners_before" in p else "") + f"; {ROUTINE[p.get('routine', 'place')]}" + ("; casual partners" if p.get("ongoing") not in (None, "place", 0) else "")
TOGETHER = {"new": "starts today", "years": "2 years", "long": "10 years"}
rows = []
for name, s in raw["scenarios"].items():
    group = s.get("group", {})
    met = lambda n: n if n in ("you", "partner") else f"person {n}"
    rows.append({"scenario": NAMES[name], "in the file's own words": s["label"], "you: outside partners; routine": of_person(s["you"]), "named people": "; ".join(f"{met(n)}: {of_person(p)}" for n, p in s.get("people", {}).items()) or "nobody",
                 "partnerships": "; ".join(f"{met(ps['between'][0])} and {met(ps['between'][1])}, {'couple' if ps['encounters'] == 'place' else 'ongoing'}, {TOGETHER[ps['together']]}" for ps in s.get("partnerships", [])) or "–",
                 "group": ", ".join((["closed"] if group.get("closed") else ["open"] if group else []) + ["all tested on joining"] * bool(group.get("tested_on_joining")) + ["people tell"] * bool(group.get("tell"))) or "–",
                 "counts": COUNTS[s["measure"]], "compared with": "nothing: the reference" if name == raw["reference"] else NAMES[s.get("reference", raw["reference"])],
                 "places": "all four" if len(s["places"]) == 4 else ", ".join(PLACES[p] for p in s["places"])})
show(rows, "scenario", f"Table A1.3. The {len(rows)} scenarios, as the file has them. A couple has sex as often as Table A1.1 says; an ongoing partner who is not a main partner, about once a week. Nobody uses condoms inside the group. "
     "Closed: nobody has had anyone outside since they joined. People tell: a diagnosis of one treats everyone the same day.")
''')

# ---------------------------------------------------------------------------------------------------------------- A2
md(r'''
## A2. Every scenario in every place

There are 132 comparisons: each of the 34 scenarios other than the reference, in every place it applies to. The results notebook shows 125 of them. It leaves out the couple whose herpes status is not known and the couple whose HIV status is not known, seven rows in all. They are there to be compared with partners of known status, which are not built yet. Meanwhile they are compared with dating. What the scenarios with a partner known to have HIV will be compared with is open ([docs/scenario_model.md](docs/scenario_model.md), "Decisions open with the project's owner").

Table A2.1 is the full version of the results notebook's figures. Table A2.2 splits it into the main count, HPV and trichomoniasis.

Two columns of Table A2.1 need a definition. The **reading gap** is the factor by which a ratio would change if first passage replaced the reach reading. The **limit** is the larger of two factors: the width of the ratio's 90% interval (upper end ÷ lower end), and the gap between the two calculations. A factor of 1 means no gap, or no uncertainty. Where the reading gap is above the limit, which reading is used matters more than the uncertainty.
''')
code(r'''
compared = results[results.reference.notna()]
rows = [{"scenario": NAMES[r.scenario], "place": PLACES[r.place], "compared with": NAMES[r.reference], "counts": COUNTS[r.measure], "network calculation": text(r.network),
         LIKE: text(r.like) if r.place == "msm" and r.reference == "dating_5" else "the same", "simple calculation": simple_text(r),
         "verdict": words_of(r) + (" (network only)" if r.network_only else ""), "chance, reach reading": text(r.reach), "chance, first passage": text(r["first"]),
         "reading gap": number(r.E) + (" ▲" if r.over else ""), "limit": number(r["T"]), "days infected": number(np.median(run.risk(f"{r.scenario}@{r.place}")["days_infected_ex_trich"])),
         "several at once": names_of(r["several at once"]), "carries more than the population": names_of(r["carries more"])} for _, r in compared.iterrows()]
show(rows, ["scenario", "place"], "Table A2.1. Every comparison: ratio to the scenario it is compared with, median (90% interval). The ratio the verdict uses is to the reference man without his casual partners. "
     "* the verdict does not fit the network ratio. Network only, not used: the simple calculation has no casual partners seen again. Each chance is first turned into the number of infections that would give it, so that a chance near 100% can still double. "
     "▲ the reading gap is above its limit. Days infected: median days a year with chlamydia, plus those with gonorrhea, plus those with syphilis, so the sum can be more than 365. It is a long-run average for a group that carries on as described, and nobody's own figure.")
''')
code(r'''
def of_reference(r, key):
    a, b = run.risk(f"{r.scenario}@{r.place}")[key], run.risk(f"{r.reference}@{r.place}")[key]
    return "0" if not a.any() else text(paired_ratio(a, b)) if b.any() else "none"
first_day = lambda r: r.scenario.startswith("newpartner_tested")      # these differ from their reference only on the first day, which a long-run average does not show
rows = [{"scenario": NAMES[r.scenario], "place": PLACES[r.place], "compared with": NAMES[r.reference], "main count": text(r.main), "main count, simple": text(r.main_simple), "HPV": text(r.hpv),
         "HPV chance, reach reading": text(r.hpv_reach), "HPV chance, first passage": text(r.hpv_first), "trichomoniasis": text(r.trichomoniasis) if r.place != "msm" else "–",
         "days infected": "–" if first_day(r) else of_reference(r, "days_infected_ex_trich"), "infections a year, reinfections counted": "–" if first_day(r) else of_reference(r, "per_year_ex_trich")} for _, r in compared.iterrows()]
show(rows, ["scenario", "place"], "Table A2.2. The main count, HPV and trichomoniasis separately, as ratios to the scenario each is compared with: median (90% interval). Network calculation unless the column says otherwise. "
     "The last two columns are long-run averages for chlamydia, gonorrhea and syphilis, if the group carried on as described. “–” there: a test on the first day does not change a long-run average. Table A2.1 has the marks.")
''')
code(r'''
above = compared[compared.over.astype(bool)]
number_of = {s: i + 1 for i, s in enumerate(dict.fromkeys(above.scenario))}
points = [(r.place, r["T"], r.E, number_of[r.scenario] if r.over else None) for _, r in compared.iterrows()]
key = [f"{i}  {NAMES[s]}" for s, i in number_of.items()]
gap_figure(points, PLACES, "Figure A2.1. The gap between the two readings of risk against its limit, one point for each comparison",
           ["Shaded: the gap is above the limit, so which reading is used matters more than the uncertainty. The numbered comparisons:", *key])
plt.show()
print(f"{len(above)} of {len(compared)} comparisons are above the limit; not computed: {int(compared.E.isna().sum())}. The results notebook leaves out the two couples whose status is not known, and counts "
      f"{int(compared[~compared.scenario.isin(NOT_SHOWN)].over.sum())} of {int((~compared.scenario.isin(NOT_SHOWN)).sum())}.")
''')
md(r'''
**The choice of reading matters in 13 of 132 comparisons**, 11 of them for heterosexual people (Figure A2.1). They are of three kinds: nobody tests and an infection can circulate; testing stops it circulating; or a ratio is so precise that even a small gap exceeds the limit.

For a couple who have had nobody else for years, the reading gap is 1 because both readings start from a couple free of the infections that can be cured.

**The last two columns of Table A2.2 show what the main count leaves out.** The main count takes each infection that enters the group once. These columns also count catching one back from a partner, and an infection that stays in the group.

- A woman in a couple with five outside partners of her own has a main count of 1.00 times (1.00–1.01) that of someone dating five. With reinfection counted she has 1.9 times (1.5–2.3) the chlamydia, gonorrhea and syphilis, and 3.5 times (2.7–4.7) the days infected.
- A man with three ongoing female partners in a group where nobody tests would be infected for 689 days a year, added over the three infections (Table A2.1). That is more than is plausible. The model lets infections pass back and forth without limit, and some of that may be counted twice (§A4).
''')

# ---------------------------------------------------------------------------------------------------------------- A3
md(r'''
## A3. Against the two existing models

Someone with nobody named should have exactly the risk the [network model](network.ipynb) and the [strategy model](prevention_strategy.ipynb) give the same person. One named partner should bring exactly what the network model gives for an ongoing partner, or for a member of a closed group. These tables test that. They check the arithmetic and say nothing about whether the shared inputs are right.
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
    for n in (2, 5, 15):
        theirs, ours = eqs[system].annual_risk(side, n, own, **casual), run.risk(f"dating_{n}@{place}")
        rows.append({"place": PLACES[place], "person": f"dating, {n} new partners a year, the place's routine", "the other model": "network model", "its figure": percent(theirs["any_ex_hpv_trich"]),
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
unremoved = lumped.variant(lasting="history_no_removal")          # the network model lets no lasting infection end within the first year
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
            ours = -np.expm1(-(lumped if k in CURABLE else unremoved).parts(sc)["group"][k])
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
**Wherever the models should agree, they do. No difference is larger than the computer's own rounding** (Tables A3.1 and A3.2). The first rows for each place in Table A3.1 are the network notebook's Table 1.1, and the rows without prevention are the strategy notebook's Table 7.2.

**Table A3.3 is the exception, and it is intended.** The network model spreads a vaccine's protection over everyone. Here a named person is either protected or not, because they are one person. Once an unprotected person is infected, more exposure adds nothing, so the two forms differ slightly: by 1–4% for HPV, and by nothing visible for hepatitis B.
''')

# ---------------------------------------------------------------------------------------------------------------- A4
md(r'''
## A4. What each person in a group brings

The model asks two things of each named person: how many infections they pick up, and how likely each one is to get to you. Table A4.1 shows both for five scenarios. Figure A4.1 shows how the second changes with distance.

**What a partner of many years carries.** For herpes, HIV, hepatitis B and HPV, the model works backwards. It asks what share of people like your partner must have carried the infection when the couple began, so that this share plus what they have caught since gives the share the population shows today. That starting share cannot be below zero or above the population's own, so the model stops it there. Table A4.2 shows how often that happens, and what the partner then carries today.
''')
code(r'''
FEW = ["couple_theirs_known_2", "group_two_open", "group_open_3hop", "newpartner_untested", "newpartner_has_partner"]
rows = []
for short, place, k in itertools.product(FEW, PLACES, ("chlamydia", "gonorrhea")):
    parts = run.parts(f"{short}@{place}")
    by_person = {}
    for seed in parts["seeds"][k]:
        by_person.setdefault(seed["member"], []).append(seed)
    done = {}
    for who, seeds in by_person.items():
        flow, stock = (sum(s[key] for s in seeds) for key in ("flow", "stock"))
        held = sum(s["flow"] * s["carry"] for s in seeds)
        if not flow.any() and not stock.any():
            continue
        brings = sum(s["flow"] * np.maximum(s["reach"] + s["carry"], 0) + s["stock"] * s["reach"] for s in seeds)
        reach = np.divide(sum((s["flow"] + s["stock"]) * s["reach"] for s in seeds), flow + stock)
        same = next((row for row, x in done.values() if np.allclose(x, brings, rtol=1e-9)), None)
        if same is not None:                                    # two people described alike share a row
            same["person"] += f", and person {who} the same"
            continue
        rows.append({"scenario": NAMES[short], "place": PLACES[place], "infection": PATHOGEN_LABELS[k], "person": "your partner" if who == "partner" else f"person {who}", "catches outside, a year": text(interval(flow)),
                     "carries on the first day": text(interval(stock)) if stock.any() else "0", "chance that one gets to you": text(interval(reach)),
                     "what people already together hold on the first day, counted as infections that reach you": text(interval(held)) if held.any() else "0", "brings you, a year": text(interval(brings))})
        done[who] = rows[-1], brings
show(rows, ["scenario", "place", "infection", "person"], "Table A4.1. What each named person brings, for five scenarios and two infections: expected infections, median (90% interval). People who catch nothing outside and carry nothing on the first day are left out. "
     "Chance that one gets to you: averaged over the body sites at which the person is infected.")
''')
code(r'''
STEPS = [("group_open_1hop", "1"), ("group_open_2hop", "2"), ("group_open_3hop", "3")]
def reached(short, place, k):
    seeds = [s for s in run.parts(f"{short}@{place}")["seeds"][k] if s["flow"].any()]
    return float(np.median(sum(s["flow"] * s["reach"] for s in seeds) / sum(s["flow"] for s in seeds)))
lines = {p: {PATHOGEN_LABELS[k]: (plots.PATHOGEN_COLORS[k], [reached(s, p, k) for s, _ in STEPS]) for k in CURABLE if k in eqs[WHO_IS[p][0]].pathogens} for p in PLACES}
reach_figure(lines, PLACES, [n for _, n in STEPS], "Figure A4.1. The chance that an infection someone catches outside gets to you, by how many steps away they are\n(median)",
             ("Nobody tests, and people have been together for two years. 1: your own ongoing partner. 2: their other partner. 3: that person's other partner.",
              "Among women with male partners and men with female partners the steps alternate between men and women, so the lines need not fall steadily."))
plt.show()
''')
code(r'''
LASTING = ("hsv2", "hiv", "hbv", "hpv9v", "hpv_other")
rows = []
for place, k in itertools.product(PLACES, LASTING):
    both = {n: [s for s in run.parts(f"couple_theirs_known_{n}@{place}")["seeds"][k]] for n in (2, 5)}
    for at in range(len(both[2])):
        row = {"place": PLACES[place], "infection": PATHOGEN_LABELS[k], "body site": both[2][at]["site"].replace("any", "–")}
        for n, seeds in both.items():
            s = seeds[at]
            some = s["stock"] > 0
            row[f"{n} a year: carried ÷ population's figure"] = text(paired_ratio(s["carried"][some], s["stock"][some])) if some.any() else "–"
            row[f"{n} a year: share on joining set to 0"] = f"{np.mean(s['entry'][some] == 0):.0%}" if some.any() else "–"
            row[f"{n} a year: share on joining held at the population's figure"] = f"{np.mean(s['entry'][some] == s['stock'][some]):.0%}" if some.any() else "–"
        rows.append(row)
show(rows, ["place", "infection", "body site"], "Table A4.2. A partner of ten years with two or five known outside partners a year: what they carry today ÷ what people like them carry in the population, median (90% interval), "
     "and the share of draws in which the share on joining was stopped at 0 or at the population's figure.")
''')
code(r'''
# The curable infections in a couple of ten years: what the partner has at a random moment, following the couple as a whole, beside the population's figure for people like them
quiet = {place: dict(inputs["partner_testing"].levels[0].scenarios)[place] for place in PLACES}         # the couple whose partner has two outside partners a year, where that partner does not test
rows = []
for place, k in itertools.product(PLACES, CURABLE):
    if k not in eqs[WHO_IS[place][0]].pathogens:
        continue
    row = {"place": PLACES[place], "infection": PATHOGEN_LABELS[k]}
    for words, sc in (("the partner does not test", quiet[place]), ("the partner tests every three months", scenarios[f"couple_theirs_known_2@{place}"])):
        holds = engine.site_chain(run.site_rates(sc, k))["infected"][1]
        like = run._brings(sc, k, sc.people[1])["prev"].sum(0)
        row |= {f"{words}: share of time infected": percent(holds), f"{words}: people like them": percent(like), f"{words}: ratio": text(paired_ratio(holds, like))}
    rows.append(row)
show(rows, ["place", "infection"], "Table A4.3. Curable infections in a couple of ten years whose partner has two outside partners a year: the share of time the partner is infected in the model's couple, beside the share of people like them who are in the "
     "population. Median (90% interval). You test as your place does. The population's figure adds up body sites, so it is if anything too high.")
''')
md(r'''
**Distance protects MSM and WSW more than heterosexual people.** Chlamydia that your own ongoing partner picks up reaches an MSM about one time in three (0.31, 0.15–0.50). From three steps away it is about one time in seventeen (0.057, 0.0075–0.22). For women and men with partners of the other sex it stays near 60% (Table A4.1, chlamydia; Figure A4.1 shows every infection that can be cured). Nobody tests in these groups, so an infection has time to travel. Syphilis lasts long when nobody treats it, and its chance hardly falls with distance.

**A long-term partner with outside partners can end up carrying more of an infection than people like them do.** With five a year outside MSM, that happens with HPV even if they carried none when the couple began: they carry 1.4 to 1.6 times the population's figure. A man's female partner also carries 2.3 times (1.0–4.6) the hepatitis B (Table A4.2). This is what the mark "carries more than the population" warns of. HIV goes the other way: a partner who had it all along would mostly have been diagnosed by now and would have said so.

**An untested heterosexual couple holds more curable infection than the population it is drawn from** (Table A4.3). Take a couple in which the partner has two outside partners a year and does not test. A woman's male partner then has chlamydia 23% (15–34) of the time, against 6.2% (4.5–8.5) among men like him in the population. For a man's female partner it is 32% (20–46) against 8.4% (6.0–12). The infection passes back and forth inside the couple, while the rates at which it comes in from outside were already matched to surveys. This may count some of it twice, and whether it does is open. Among MSM the couple holds less chlamydia and gonorrhea than the population, because you test every three months there even when your partner does not.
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
''')
code(r'''
t0 = time.time()
person = run.variant(treats="person")
THREE = {"site": run, "person": person, "lumped": lumped}
WAY = {"site": "by site, treating the site", "person": "by site, treating the person", "lumped": "by person"}
chains = {}
for (short, place), r in compared.iterrows():
    name, ref = f"{short}@{place}", f"{r.reference}@{place}"
    head = HEADLINE.get(r.measure, r.measure.removeprefix("infections_"))
    for way, which in THREE.items():
        gap = reading_gap(which, name)
        chains[short, place, way] = dict(E=gap["E"], E_lump=gap["E_lump"], over=not gap["E"] <= r["T"], first=paired_ratio(hazard(which.risk(name)[f"fp_{head}"]), hazard(which.risk(ref)[f"fp_{head}"])))
print(f"every scenario under the other two ways of following the group: {time.time() - t0:.0f} s")
show([{"way of following the group": WAY[w], **{PLACES[p]: sum(chains[s, q, w]["over"] for s, q in compared.index if q == p) for p in PLACES}, "all": sum(chains[s, q, w]["over"] for s, q in compared.index),
       "differs from the first row in (+ above there, − not above)": "; ".join(f"{'+' if chains[s, q, w]['over'] else '−'} {NAMES[s]} ({PLACES[q]})" for s, q in compared.index if chains[s, q, w]["over"] != chains[s, q, "site"]["over"]) or "none"} for w in THREE],
     "way of following the group", f"Table A5.1. In how many of the {len(compared)} comparisons the reading gap is above its limit, under each way of following the group. The first row is the model's.")
''')
code(r'''
rows = []
for (short, place), r in compared.iterrows():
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
            rows.append({"scenario": NAMES[short], "place": PLACES[place], "infection": PATHOGEN_LABELS[k], **{WAY[w]: number(v) + (" †" if v > CROWDED else "") for w, v in x.items()}})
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
variants_figure(days_blocks(), PLACES, ("network", "person", "lumped"), 0.002, 3, "Figure A5.1. Two ongoing partners, each with five outside partners a year: days a year infected with chlamydia, gonorrhea or syphilis,\n"
                "as a ratio to the same group where nobody tests (median and 90% interval), under the three ways of following the group",
                ("Filled circle: the way the model uses (Figure 3.2 of the results notebook). Beside each row: the three medians, top to bottom. Table A2.1 has the marks.",),
                labels={"network": "by site, treating the site (used)"})
plt.show()
rows = []
for short in ("dating_5", "couple_yours_2", "couple_theirs_affair_2", "group_open_2hop", "group_two_open", "group_three_open", "newpartner_has_partner", "group_two_open_tests", "group_two_open_tests_tell"):
    for place in ("msm", "het_women", "het_men"):
        d = {w: which.risk(f"{short}@{place}")["days_infected_gonorrhea"] for w, which in THREE.items()}
        rows.append({"scenario": NAMES[short], "place": PLACES[place], **{f"days: {WAY[w]}": number(np.median(x)) for w, x in d.items()}, "treating the person ÷ treating the site": text(paired_ratio(d["person"], d["site"])),
                     "by person ÷ by site, treating the site": text(paired_ratio(d["lumped"], d["site"]))})
show(rows, ["scenario", "place"], "Table A5.4. Gonorrhea, the infection for which the way of following the group matters most: median days a year infected if the group carried on as described, and the ratios between the ways, median (90% interval). "
     "The days are long-run averages for comparing the ways, and nobody's own figure. WSW have one body site for each infection in the model, so all three are the same there. Table A2.1 has the marks.")
''')
md(r'''
**Where the choice of reading matters hardly depends on this.** The reading gap is above its limit in 13 comparisons under either way that follows body sites, and in 15 followed by person (Table A5.1). The three ways differ on four comparisons. The first-passage ratios move by an eighth at most between the two ways by site, and by up to a third followed by person (Table A5.2).

**The days infected depend on it more.** Where two people keep reinfecting each other, treating the person and not the site cuts the days with gonorrhea. For heterosexual people in couples and groups they fall to between 0.53 and 0.77 times, and for MSM to between 0.78 and 0.95 times (Table A5.4). Where people tell each other it makes no difference, because everyone is treated at every site on the same day.

**How much testing cuts the days depends on it less.** The ratio of the days in a group that tests to those in one that does not moves by about a fifth at most between treating the site and treating the person (Figure A5.1). Followed by person it moves more, by a factor of about 1.5 where people tell each other.
''')

# ---------------------------------------------------------------------------------------------------------------- A6
md(r'''
## A6. The simulation

The simulation follows the same groups one event at a time: every act of sex, every test on its own date, symptoms, treatment. It takes its inputs from the model, so it can show that the arithmetic is right. It says nothing about whether the inputs are.

It covers six scenarios chosen before its first run, two places, and chlamydia and gonorrhea. Each is run on three draws of the inputs: a low, a middle and a high one, in the order of the chance in the first-passage reading (the 10th, 50th and 90th in every hundred). Three draws show whether agreement holds from low to high risk. They cannot give a 90% interval, and none is given.

A **check** is one quantity for one scenario, place, infection and draw. A simulated figure is off by chance because a run is finite, and its **standard error** says by how much, typically. The rule for agreement was written before the first run: the model is within 15% of the simulation, or within three standard errors of it.
''')
code(r'''
t0 = time.time()
SIX = ["couple_yours_2", "couple_theirs_affair_2", "group_open_2hop", "group_two_open", "group_two_open_tests_tell", "newpartner_has_partner"]
QUANTITY = {"first_passage": "infected within a year, if not infected today", "per_year": "infections a year", "days": "days a year infected"}
KEY = {"first_passage": "fp_{}", "per_year": "per_year_{}", "days": "days_infected_{}"}
agree = lambda model, simulated, error: abs(model - simulated) <= max(3 * error, WITHIN * simulated)
def of_path(got):
    return {"first_passage": (got["first_passage"], got["first_passage_se"]), "per_year": (got["per_year"], got["per_year_se"]), "days": (365 * got["share_infected"], 365 * got["share_infected_se"])}
cells, seeds, fewest = [], [], np.inf
for short, place, k in itertools.product(SIX, ("het_women", "msm"), ("chlamydia", "gonorrhea")):
    name = f"{short}@{place}"
    risk, parts = run.risk(name), run.parts(name)
    for q in (0.1, 0.5, 0.9):
        d = int(np.argsort(risk[f"fp_{k}"])[int(q * (N_DRAWS - 1))])                                              # the draw at this place in the order of first passage
        spec = extract(run, name, k, d)
        years = max(min(6000 / float(risk[f"per_year_{k}"][d]), 100_000.0) * SIM_SCALE, 500.0)                    # as long as the model gives you 6,000 infections: fixed beforehand, so that no rate depends on where the run stops
        simulated = {treats: simulate_rates(spec, SimOptions(mode="path", enough=None, path_years=years, replicates=int(8000 * SIM_SCALE), treats=treats)) for treats in (("site", "person") if q == 0.5 else ("site",))}
        fewest = min(fewest, *(s["infections_of_you"] for s in simulated.values()))
        for what in QUANTITY:
            model = {w: float(which.risk(name)[KEY[what].format(k)][d]) for w, which in THREE.items()}
            row = dict(scenario=short, place=place, infection=k, draw=q, what=what, **model, headline=float(risk[k][d]))
            for treats in simulated:
                row[f"sim_{treats}"], row[f"se_{treats}"] = of_path(simulated[treats])[what]
            cells.append(row)
        one = simulate_rates(spec, SimOptions(replicates=int(2000 * SIM_SCALE)))
        for at, (seed, x, e) in enumerate(zip(parts["seeds"][k], one["reach"], one["reach_se"])):
            seeds.append(dict(scenario=short, place=place, infection=k, draw=q, who=seed["member"], site=seed["site"], model=float(seed["reach"][d]), simulated=x, error=e))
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
for (place, k), g in [*seeds.groupby(["place", "infection"], sort=False), (("all", None), seeds)]:
    rows.append({"place": PLACES.get(place, "all"), "infection": PATHOGEN_LABELS.get(k, ""), "infections followed": len(g), "agree": int(g.ok.sum()), "the model is too high": int((~g.ok & (g.model > g.simulated)).sum()),
                 "too low": int((~g.ok & (g.model < g.simulated)).sum()), "model ÷ simulation": spread((g.model / g.simulated)[g.simulated > 0])})
show(rows, ["place", "infection"], "Table A6.3. The reach reading: one infection at a time, put at each body site of each named person, and the share of times it gets to you. Agreement is by the same rule. Ratios: median (lowest to highest), where the simulation saw any.")
''')
code(r'''
# The order of people's test dates, which only the simulation has. Three schedules on the same random events, 20 runs each
t0 = time.time()
SCHEDULES = {"together": "everyone on the same day", "staggered": "each on a day of their own", "alternating": "evenly spaced"}
RUNS, YEARS = 20, max(2000 * SIM_SCALE, 500.0)
dates = {}
for place in PLACES:
    name = f"group_two_open_tests@{place}"
    order = np.argsort(run.risk(name)["days_infected_ex_trich"])
    for q in (0.1, 0.5, 0.9):
        d = int(order[int(q * (N_DRAWS - 1))])
        specs = [extract(run, name, k, d) for k in CHLAMYDIA_GONORRHEA_SYPHILIS]
        dates[place, q] = np.array([[sum(365 * simulate_rates(spec, SimOptions(mode="path", enough=None, path_years=YEARS, tests=tests, seed=seed))["share_infected"] for spec in specs)
                                     for tests in SCHEDULES] for seed in range(1, RUNS + 1)])                       # (runs, schedules): days a year infected
def of_dates(x):
    """the largest factor between two schedules: (factor, its two schedules, how many standard errors its logarithm is from 0)"""
    out = []
    for i, j in itertools.combinations(range(len(SCHEDULES)), 2):
        logs = np.log(x[:, i] / x[:, j])
        logs = logs[np.isfinite(logs)]
        out.append((float(np.exp(abs(logs.mean()))), (i, j), float(abs(logs.mean()) / (logs.std(ddof=1) / np.sqrt(len(logs))))))
    return max(out)
show([{"place": PLACES[p], "draw": QUANTILE[q], **{f"days a year infected, tests {w}": number(x[:, i].mean()) for i, w in enumerate(SCHEDULES.values())},
       "the model, on the same draw": number(float(np.quantile(run.risk(f"group_two_open_tests@{p}")["days_infected_ex_trich"], q, method="lower"))), "largest factor between two": f"{of_dates(x)[0]:.2f}",
       "in standard errors": f"{of_dates(x)[2]:.1f}", "larger than chance": "yes" if of_dates(x)[2] > 2 else "no"} for (p, q), x in dates.items()], ["place", "draw"],
     f"Table A6.4. Two ongoing partners, all three of you tested every three months: the days you are infected with chlamydia, gonorrhea or syphilis under three orders of the test dates. Mean of {RUNS} runs of {YEARS:,.0f} years each, "
     "with the same random events under every order. Days are added up over the three infections; they are long-run averages on single draws, and nobody's own figure. The model has no dates: a test comes at a random moment. Larger than chance: more than two standard errors.")
print(f"{time.time() - t0:.0f} s")
''')
md(r'''
**The model agrees with the simulation in 209 of 216 checks. Followed by person, it agrees in only 93** (Table A6.1). The seven that fail are off by 27% at most, in both directions (Table A6.2). If both treat the whole person after a diagnosis, 70 of 72 agree. So the simulation supports following each body site. It cannot say what a diagnosis treats, because it can be run either way.

**The two readings are different quantities.** The simulation counts what the first-passage reading counts, and that reading agrees with it in 70 of 72 checks. The headline, put beside the same number, agrees in 48 (the line under Table A6.1).

**The reach reading itself was checked by following single infections.** It agrees in 266 of 312 cases (Table A6.3). Where it fails it is more often too high, mostly for chlamydia. The likely reason is that the model gives every infection the same average length. In the simulation some cause symptoms and end early, before they can be passed on. Where it is too low, it is nearly always gonorrhea among MSM.

**The order of test dates matters.** Being tested on the same day leaves you infected on fewer days than spacing the tests out. On the middle draw, evenly spaced dates give 1.5 to 2.5 times as many days as a shared date (Table A6.4). The model's figure is close to the one for people who each have their own date.
''')

# ---------------------------------------------------------------------------------------------------------------- A7
md(r'''
## A7. What the results owe to the model's own choices

Four choices could have been made otherwise.

- **The multipliers.** The network model multiplies the rates at which people catch each infection, so that it reproduces surveys. Taking the multipliers out shows how much of a result rests on them. This was run on every comparison.
- **Fewer than one outside partner a year.** The network model has no pattern to follow there, so risk falls in proportion to the number.
- **Sex with each outside partner, for someone in a couple.** In the network model, people with fewer partners have more sex with each. A person in a couple is assumed to have as much with each outside partner as someone dating five a year, whatever their own number.
- **Lasting infections.** What a long-term partner carried at the start is worked backwards (§A4), and HPV clears and HIV is diagnosed over the years.
''')
code(r'''
t0 = time.time()
bare = lumped.variant(calibrated=False)
without = {}
for (short, place), r in compared.iterrows():
    without[short, place] = paired_ratio(bare.risk(f"{short}@{place}")[r.measure], bare.risk(f"{r.reference}@{place}")[r.measure])
CHOSEN = [("Compared with dating, five new partners a year", ["couple_yours_2", "couple_theirs_known_2", "couple_theirs_affair_2", "group_open_1hop", "group_open_3hop", "group_three_open", "newpartner_untested", "newpartner_has_partner", "newcouple_untested"]),
          ("Compared with two ongoing partners, each with five, where nobody tests", ["group_two_open_tests", "group_two_open_tests_doxy"]), ("Compared with the same new partner, not tested", ["newpartner_tested_0"])]
cells_of = lambda s: {p: dict(network=results.loc[(s, p)].network, uncalibrated=without[s, p], note=f"{number(results.loc[(s, p)].network[1])}\n{number(without[s, p][1])}") for p in PLACES}
variants_figure([(h, [(NAMES[s], cells_of(s)) for s in names]) for h, names in CHOSEN], PLACES, ("network", "uncalibrated"), 0.05, 12,
                "Figure A7.1. With and without the network model's multipliers: expected infections as a ratio to the scenario named above each block\n(median and 90% interval)",
                ("Beside each row: the two medians, with and without. The new couple counts every infection, HPV included; the other rows leave out HPV and trichomoniasis.", "Table A2.1 has the marks."))
plt.show()
moved = [(s, p) for s, p in compared.index if direction(without[s, p][1]) != direction(results.loc[(s, p)].network[1])]
turned = [(s, p) for s, p in moved if {direction(without[s, p][1]), direction(results.loc[(s, p)].network[1])} == {"lower", "higher"}]
print(f"Without the multipliers {len(moved)} of {len(compared)} ratios change between lower, same and higher; {len(turned)} of them go from one side to the other. {time.time() - t0:.0f} s")
show([{"scenario": NAMES[s], "place": PLACES[p], "compared with": NAMES[results.loc[(s, p)].reference], "with the multipliers": text(results.loc[(s, p)].network), "without": text(without[s, p]), "simple calculation": simple_text(results.loc[(s, p)]),
       "verdict": words_of(results.loc[(s, p)])} for s, p in moved], ["scenario", "place"], "Table A7.1. Every ratio that changes between lower, same and higher (a factor of 1.1) without the network model's multipliers: median (90% interval). * the verdict does not fit the network ratio. Table A2.1 has the marks.")
''')
code(r'''
t0 = time.time()
half, one = (dict(inputs["partner_outside_partners"].levels[i].scenarios) for i in (1, 2))
power = lumped.variant(below_one="power")
budgets = {"as dating with their own number": lumped.variant(couple_budget=None), "as dating with fifteen": lumped.variant(couple_budget=15.0)}
show([{"place": PLACES[p], "in proportion (used)": text(paired_ratio(lumped.risk(half[p])[MAIN], lumped.risk(one[p])[MAIN])), "by the population's slower rise": text(paired_ratio(power.risk(half[p])[MAIN], power.risk(one[p])[MAIN]))} for p in PLACES],
     "place", "Table A7.2. A partner with one outside partner every two years, against one a year, under two rules for less than one partner a year: expected infections other than HPV and trichomoniasis, ratio, median (90% interval).")
COUPLES = ["couple_yours_1", "couple_yours_2", "couple_yours_5", "couple_theirs_known_1", "couple_theirs_known_2", "couple_theirs_known_5", "couple_theirs_affair_2", "couple_both_known_2"]
show([{"scenario": NAMES[s], "place": PLACES[p], "as dating with five (used)": text(results.loc[(s, p)].main), **{w: text(paired_ratio(b.risk(f"{s}@{p}")[MAIN], run.risk(f"dating_5@{p}")[MAIN])) for w, b in budgets.items()}}
      for s in COUPLES for p in ("het_women", "het_men", "wsw")], ["scenario", "place"], "Table A7.3. How often someone in a couple has sex with each outside partner, three assumptions: expected infections other than HPV and trichomoniasis as a ratio to dating with "
     "five new partners a year, median (90% interval). Among MSM a new partnership is one encounter whatever the assumption.")
print(f"{time.time() - t0:.0f} s")
''')
code(r'''
t0 = time.time()
OPTIONS = {"the population's figure taken as what they carried on joining": lumped.variant(backdate=False), "nothing ends: no clearance of HPV, no diagnosis of HIV": lumped.variant(lasting="history_no_removal")}
rows = []
for s, p in itertools.product(("couple_theirs_known_2", "couple_theirs_known_5", "group_two_open", "newcouple_untested", "couple_years"), PLACES):
    base = run.risk(f"{s}@{p}")
    row = {"scenario": NAMES[s], "place": PLACES[p]}
    for words, which in OPTIONS.items():
        other = which.risk(f"{s}@{p}")
        for label, ks in (("herpes", ("hsv2",)), ("HIV", ("hiv",)), ("hepatitis B", ("hbv",)), ("HPV", HPV), ("main count", None)):
            x, y = ((r[MAIN] if ks is None else sum(r[f"infections_{k}"] for k in ks)) for r in (other, base))
            row[f"{label}: {words}"] = text(paired_ratio(x, y))
    rows.append(row)
t = pd.DataFrame(rows).set_index(["scenario", "place"])
t.columns = pd.MultiIndex.from_tuples([tuple(c.split(": ", 1)[::-1]) for c in t.columns])
display(t.style.set_caption("Table A7.4. Lasting infections under two other rules: expected infections under the rule named ÷ under the model's, median (90% interval)."))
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
md(r'''
**Comparisons with dating lean on the multipliers wherever something is brought on the first day.** The multipliers act on what comes from outside partners, not on what a named partner already carries. Without them, 16 ratios go from one side of "same" to the other. Fourteen of these set a new partner, a new couple or a closed group against dating (Table A7.1). For a new couple among MSM the ratio goes from 0.38 (0.26–0.54) to 2.8 (2.1–3.8). Most of these already read "cannot say", because the simple calculation, which has no multipliers, disagrees in the same way. Two read "lower" or "likely lower", both for MSM: the new couple, and the closed group whose partners tested first. They deserve the same caution.

**Comparisons between groups keep their direction.** Testing, doxyPEP and a new partner's test today still lower risk without the multipliers, by more in some places and less in others (Figure A7.1).

**The other choices matter in places:**

- *Fewer than one partner a year.* With one outside partner every two years, a partner brings about half of what one a year would, and two thirds for WSW. Under the slower rise seen in the population it would be between 0.65 and 0.81 times (Table A7.2).
- *Sex with each outside partner.* On the main count, the assumption moves the ratios for couples by up to about 1.6 times, most for WSW (Table A7.3). With every infection counted, going from the most sex to the least changes what a partner with two outside partners brings by a factor of 1.7 to 1.9 (input 20 in Table A8.1).
- *Lasting infections.* The rules do not move the main count by more than about 10%. If HIV were never diagnosed, a long-term partner would bring far more of it, 11 times (6.6–18) for MSM and more elsewhere (Table A7.4).

**The most influential unmeasured input is how often people have sex with an ongoing partner.** It is first or second in every row of Table A7.5 for two ongoing partners and for a new partner, and it is an assumption. For WSW, herpes transmission between women comes next and is also assumed. Both are priorities for research, not findings.
''')

# ---------------------------------------------------------------------------------------------------------------- A8
md(r'''
## A8. Which questions a tool would ask

A tool built on this model could ask people dozens of questions. A question is worth asking only if the answer moves the result by more than the result's own uncertainty. This section applies that test to the 31 **inputs** that can be judged now, in every place where each applies. An input is something a person could say about their situation, and its **levels** are the answers on offer. Each input is varied in one scenario, its **base scenario**. The rules, the base scenarios, the levels and the expectations were all fixed before any result existed ([docs/scenario_model.md](docs/scenario_model.md)).

**The outcome.** Under the owner's rule, 23 of the 31 inputs stay in at least one place, 6 keep two levels at most, 1 is fixed and 1 cannot be judged. Under the stricter rule 21 stay, 6 keep two levels at most, 3 are fixed and 1 cannot be judged (the lists under Table A8.2).

**The rule.** **F** is the largest factor between any two levels of an input. It is compared with a limit:

- F above the limit: the input **stays**. Neighbouring levels closer than the square root of the limit are merged.
- F between the square root of the limit and the limit: it keeps **two levels**, its first and its last.
- F below that: it is **fixed** at the scenario's own value.
- The two calculations move in opposite directions: **cannot say**, and it is not offered.

**The two versions.** The project's owner asked for F to be compared with **W**, the width of the 90% interval on the base scenario's ratio to its reference. The stricter version, added by Claude, uses **T**, the larger of W and **D**, the gap between the two calculations. T is the limit of §A2. Table A8.1 gives both. Which one to use is open with the owner.

**How it was run**

- All 4,000 draws are used. The rules asked for fewer only if this notebook took more than 20 minutes; its run time is under Table A8.4.
- Every input judged on a count of infections is judged in the reach reading. Table A8.4 shows where the first-passage reading might change that.
- The order of test dates (24) exists only in the simulation. It is judged there on the middle draw of Table A6.4. The rules do not name a draw, so that is Claude's choice.
''')
code(r'''
# number, words, and what the committed document expected of each input that can be judged ("stays", "fixed", something to look up, or nothing)
ASKED = {
    "your_partners_dating": ("1", "Your new partners a year, dating", "stays"), "your_outside_partners": ("2", "Your outside partners a year, in a couple", "stays"),
    "partner_outside_partners": ("3", "Your partner's outside partners a year", "stays"), "closed_or_open": ("4", "Your partner sees others, or has stopped", "stays"),
    "time_together": ("5", "How long together", "stays"), "partner_test_days_ago": ("6", "Partner tested negative, days ago", "stays"), "tested_on_joining": ("7", "Tested on joining", "stays"),
    "your_prep_dating": ("10b", "Your PrEP, dating", "as 10a: stays for HIV"), "your_doxypep": ("11a", "Your doxyPEP", "stays"), "your_vaccines": ("11b", "Your vaccines", "stays"), "your_act_profile": ("12", "Receptive, versatile or insertive", "stays"),
    "condoms_in_partnership": ("13a", "Condoms with your partner", None), "your_condoms_outside": ("14a", "Your condoms with outside partners", None), "partner_condoms_outside": ("14b", "Your partner's condoms with outside partners", None),
    "partner_testing": ("15", "Your partner's routine tests", None), "partner_doxypep": ("16a", "Your partner's doxyPEP", None), "partner_prep": ("16b", "Your partner's PrEP", None), "telling": ("17", "Telling, and treating together", None),
    "ongoing_partners": ("18", "Number of ongoing partners", None), "hops": ("19", "How many steps away the outside partners are", "third step merges with the second"), "outside_encounters": ("20", "Sex with each outside partner", None),
    "partnership_encounters": ("21a", "Sex a year with your partner", "fixed for curable infections; may stay for herpes and HIV"), "your_testing": ("22", "Your own routine tests", "lowers days infected"),
    "new_partners_class": ("23a", "Who your new partners are: their partner count", "stays"), "new_partners_routine": ("23b", "Who your new partners are: their routine", None),
    "new_partners_test_days_ago": ("23c", "Who your new partners are: their last negative test", "stays"), "test_dates": ("24", "The order of people's test dates", "fixed, or not resolved"),
    "partner_unnamed_ongoing": ("25", "Your partner's own casual partners", None), "partner_vaccination": ("26", "Your partner's vaccines", None), "partner_partners_before": ("27", "A new partner's partners a year until now", "stays"),
    "your_unnamed_casual": ("28", "Your own casual partners, in a couple", None)}
WAITING = {"known_hsv2": "8, a partner known to have herpes", "known_hiv": "9, a partner known to have HIV", "your_prep_known_hiv": "10a, your PrEP with a partner who has HIV", "condoms_with_known_hsv2": "13b, condoms with a partner who has herpes",
           "partnership_encounters_known_hsv2": "21b, sex a year with a partner who has herpes"}
assert set(ASKED) == set(inputs) and set(WAITING) | set(ASKED) == {e["input"] for e in raw["screening"]}
LEVEL = {"usual_mix": "the usual mix", "never": "never", "none_stated": "none stated", "enc_20": "20", "enc_50": "50", "place": "the place's", "enc_150": "150", "p0_1": "0–1", "p2": "2", "p2_4": "2–4", "p3_4": "3–4", "p5_9": "5–9", "p10_19": "10–19",
         "p10plus": "10+", "doxy_off": "no doxyPEP", "doxy_on": "doxyPEP", "prep_off": "no PrEP", "prep_typical": "PrEP, typical adherence", "prep_high": "PrEP, high adherence", "no_casual": "none", "casual": "casual partners",
         "unscreened": "no tests", "annual": "yearly", "quarterly_doxy": "quarterly with doxyPEP", "new": "starts today", "years": "2 years", "long": "10 years", "together": "the same day", "staggered": "days of their own", "alternating": "evenly spaced", "p20_49": "20–49", "p50plus": "50+", "outside_bare": "none", "tests_quarterly": "as people use them", "outside_always": "always", "as_dating": "their own number", "cohort": "as a 25-year-old of 2026"}
level = lambda n: LEVEL.get(n, n.removeprefix("days_").replace("_", " "))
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
        if place in dict(x.bases) and name not in ("telling", "your_testing", "test_dates"):
            rows.append(screen(counts, counts_check, one_place(x, place)).iloc[0].to_dict())
            if name == "partnership_encounters":        # the expectation written for it is by kind of infection
                measured = [{g: sum(counts.risk(dict(lv.scenarios)[place])[f"infections_{k}"] for k in ks) for g, ks in (("curable", CHLAMYDIA_GONORRHEA_SYPHILIS), ("lasting", HERPES_HIV_HBV))} for lv in x.levels]
                rows[-1]["by_kind"] = {g: max(_factor(_change(a[g], b[g])) for a, b in itertools.combinations(measured, 2)) for g in ("curable", "lasting")}
    del counts, counts_check
# the three judged on days infected, under each way of following the whole group; the model's own is the one that counts
days_judged = {}
plain = {"site": run.simple(), "person": person.simple(), "lumped": check}      # the simple calculation under each
for name in ("telling", "your_testing"):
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
    if expected is None or said == "not judged":
        return "–"
    if r.input == "your_prep_dating":                          # the one expectation written for 10a and 10b is about HIV, and 10b is judged on the main count
        return "not comparable"
    return "yes" if {"stays": said == "stays", "fixed, or not resolved": said in ("fixed", "not resolved"), "lowers days infected": r.direction == "lower",
                     "third step merges with the second": r.input == "hops" and merges(r, r["W" if rule == "owner" else "T"]),
                     "fixed for curable infections; may stay for herpes and HIV": r.input == "partnership_encounters" and outcome(r.by_kind["curable"], r["W" if rule == "owner" else "T"]) == "fixed"}[expected] else "no"
for rule in ("owner", "strict"):
    judged[f"{rule}_expected"] = [as_expected(r, rule) for _, r in judged.iterrows()]
JUDGED_ON = {MAIN: "main count", "infections": "every infection", "infections_hiv": "HIV", "infections_hpv9v": "HPV, vaccine types", "days_infected_ex_trich": "days infected"}
rows = [{"no.": ASKED[r.input][0], "input": ASKED[r.input][1], "place": PLACES[r.place], "judged on": f"{JUDGED_ON[r.measure]}; {NAMES[r.base.split('@')[0]][0].lower() + NAMES[r.base.split('@')[0]][1:]}",
         "F": number(r.F) + (f" ({number(r.F_nonzero)} without the level at zero)" if np.isinf(r.F) else ""), "W": number(r.W), "D": number(r.D), "T": number(r["T"]), "first level to last": r.direction,
         "owner's rule (F, W)": r.owner, "stricter rule (F, T)": r.strict, "levels left, owner's rule": levels_left(r.owner_levels), "levels left, stricter rule": levels_left(r.strict_levels),
         "expected beforehand": ASKED[r.input][2] or "open", "as expected, owner's rule": r.owner_expected, "as expected, stricter rule": r.strict_expected} for _, r in judged.iterrows()]
show(rows, ["no.", "input", "place"], "Table A8.1. Every input that can be judged, in every place it applies to. F: the largest factor between two of its levels. W: the width of the 90% interval on the base scenario's ratio to its reference. D: the gap between the "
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
print("Waiting for the scenarios with a partner of known status: " + "; ".join(WAITING.values()))
one_level = [f"{ASKED[r.input][0]} ({SHORT_PLACE[r.place]}, {words})" for _, r in judged.iterrows() for rule, words in (("owner", "owner's rule"), ("strict", "stricter rule")) if r[rule] == "stays" and len(r[f"{rule}_levels"]) == 1]
print("Stays, though merging leaves it a single level: " + ("; ".join(one_level) or "none"))
''')
code(r'''
# The calls that turn on a choice that is still open
rows = []
for name in ("telling", "your_testing"):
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

**An input can stay and still lose its levels.** For WSW, the number of new partners a year (1) stays under the stricter rule, because its first and last levels differ by more than the limit. But each level is close to the next, so merging them one by one leaves a single level.

**Against what was expected.** Of the 65 cases with an expectation, 40 came out as expected under the owner's rule and 35 under the stricter one (Table A8.2). The clearest misses:

- A partner's negative test (6), tests on joining a closed group (7), and how many partners a new partner had until now (27) were expected to stay. They stay nowhere. Their effect is smaller than the uncertainty.
- Your own vaccines (11b) were expected to stay and do so only for MSM, under the owner's rule.
- Being receptive, versatile or insertive (12) was expected to stay. The two calculations move in opposite directions, so the model cannot say.
- Sex a year with your partner (21a) was expected to be fixed for the infections that can be cured. It stays in every place, because at 20 times a year risk has not levelled off. The line under Table A8.3 gives F by kind of infection, as the expectation was written.

For your PrEP while dating (10b), one expectation was written together with 10a, and it is about HIV with a partner who has it. On the main count, on which 10b is judged, PrEP changes almost nothing. Claude reads the two as not comparable and leaves 10b out of the count. The line under Table A8.2 counts it the other way.

**What waits.** Five inputs need a partner of known herpes or HIV status, and those scenarios do not exist yet.

**What turns on an open choice** (Table A8.3)

- *What a diagnosis treats*, the site or the person, changes no outcome.
- *How the group is followed.* By person, two outcomes would change: telling (17) for men with female partners, and your own tests (22) for MSM.
- *Which man MSM are compared with.* Five outcomes would change, all under the stricter rule. All five are judged on a man dating two new partners a year, who has casual partners. The rule removes them from the reference man and not from him, which makes D large (results notebook, §7).
- *Which reading of risk is used.* No outcome was worked out in the first-passage reading. Table A8.4 lists the inputs that involve a scenario in which the choice of reading matters. Those judged on days infected do not use either reading, so for them it changes nothing.
''')


def main():
    nb.main(__doc__, timeout=5400)


if __name__ == "__main__":
    main()
