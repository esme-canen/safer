"""Generate network_appendix.ipynb, the analysis behind network.ipynb, from the cell sources below.

    .venv/bin/python scripts/make_network_appendix.py              # write network_appendix.ipynb without outputs
    .venv/bin/python scripts/make_network_appendix.py --execute    # ... and execute it in place (~20 min: the γ scans, the model versions, the agent-based check)
    .venv/bin/python scripts/make_network_appendix.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_network_appendix.py --quick      # check a change: network_appendix.quick.ipynb, 300 draws, 1/4-size simulations

It runs the same model on the same draws as the main notebook (the SETUP and VALIDATION cells are
imported from make_network_notebook.py), so a number here and the same number there are identical.
Sections, tables and figures are numbered A1, A2, …; the main notebook's are 1, 2, ….
"""

from __future__ import annotations

from make_network_notebook import SETUP, VALIDATION
from nbgen import Notebook

nb = Notebook("network_appendix.ipynb")
md, code = nb.md, nb.code


md(r'''
# The network model: appendix

*The analysis behind [network.ipynb](network.ipynb): what the model's population looks like, how its fitted parameter was set for each population, how it is calibrated, every validation target, what made the levels fit, which inputs drive the answers, and a check by simulation.*

This notebook runs the same model on the same parameter draws as the main notebook, so the numbers match. Its sections, tables and figures are numbered A1, A2, …; references without an A are to the main notebook. The model itself is described in [docs/network_model.md](docs/network_model.md), with the full limitations and the open questions.

| Section | What it establishes |
|---|---|
| A1 | The activity classes: who has how many partners, what they do, and how often people have sex with a new partner |
| A2 | The exposure elasticity γ: the fit for each population, the data sets that were not fitted, the alternative curve, and the model without its encounter rules and ongoing partners |
| A3 | Calibration: the multiplier κ, by infection and body site; the solved population |
| A4 | Validation: every published figure beside the model's |
| A5 | What made the levels fit, what still does not, and what was tried |
| A6 | Which inputs drive the answers |
| A7 | The agent-based check |
| A8 | A test on cohorts the model had not seen: eighteen figures from six studies chosen by design, against the model frozen beforehand; and the one input refitted afterwards |
''')

code(SETUP)

code(r'''
import itertools
from safer.abm import simulate, refit, run_parallel, AbmOptions

def solved(networks, populations, at_a_time=4):
    """The networks given, each with its populations solved: `populations(network)` lists them as (system, era) or
    (system, era, cohort calibrated to). They are solved a few networks at a time in parallel processes, which gives the
    same arrays as solving them one after another. `networks` should be a generator, so that each network is made when
    its turn comes and let go when the loop is done with it: together the scans' solutions would take several GB."""
    networks = iter(networks)
    while part := list(itertools.islice(networks, at_a_time)):
        solve_many([(n, *p) for n in part for p in populations(n)])
        while part:
            yield part.pop(0)

def cohort_populations(network):
    return [job[1:] for job in network.cohort_populations(STANDING)]

ABM_SCALE = 0.25 if QUICK else 1.0                         # people simulated, as a share of the committed run's
# The same model with one multiplier per infection and system instead of one per surveyed site and sex (§A3, §A5)
nw_one = Network(ds, NetOptions(n_draws=N_DRAWS, calibrate="total"))
eqs_one = dict(zip([(system, ERA) for system in net["systems"]], solve_many([(nw_one, system, ERA) for system in net["systems"]])))
# The model before dataset v0.28: every new partnership a standard one (a median of three encounters), no ongoing partners,
# nobody changing activity class. §A2 compares it with the model as used, and the simulation in §A7 can represent only this version.
EARLIER = dict(budget=False, ongoing=False, turnover=0)
''')

md(r'''
## A1. The activity classes

Figure 4.1 of the main notebook draws these shares; Table A1.1 has the numbers and each class's behaviour.

Each system is split into activity classes. For MSM the classes are one-time partners per year, from the ARTnet study (a quarter of men have none, half have two or fewer, a quarter have eight or more, and the mean is 8.5). For heterosexual men and women they are the survey categories of the National Survey of Family Growth (NSFG), partners in the last 12 months, with the number of them who were *new* taken from the same survey (Table A1.2; for ten or more partners it is assumed). Men report more partners than women, so both are scaled to meet in the middle. For WSW the classes count female partners in the last 12 months; their shares are assumed (a UK survey of lesbian and bisexual women found a median of one female partner a year), and the new-partner rates are the heterosexual ones.

**Exposure** is the column to watch. It is the class's partner count raised to the power γ (§A2), in units of one new partnership. It is what drives both how fast a class acquires infections from new partners and how much of everyone's partner pool that class makes up.

**Settled and dating** (heterosexual people and WSW). The classes divide people into two roles. People with no partner or one in the year are *settled*: 70% of them have an established partner, meaning one they first had sex with more than a year ago. Such a couple is exclusive by the survey's definition of the class, since a new partner would make two. They can give each other nothing they did not already have, so their sex plays no part in the model. Everyone else is *dating*: they have new partners and no established one. People move between the two roles as they change class. Affairs, and couples who agree to see other people, are left out of the model as used. The survey finds them, and §A2 shows what adding them does.

**Encounters with a new partner** depend on what the partner count measures. For MSM a new partner is a one-time partner: one encounter. For heterosexual people who are dating, they come from NSFG (Table A1.3, Figure A1.1): with *N* new partners in a year someone has on average (50 + 3.4 *N*) ÷ *N* encounters with each, and those are very unequally spread. A partnership has the smaller of the two people's numbers. WSW are assumed to follow the same rule.

**Ongoing partners** (MSM). Men in the ARTnet survey had 0.45 main and 0.74 casual ongoing partners on average (Weiss 2020), and more casual ones the more one-time partners they had (Jenness 2022). Each activity class holds the number derived from those two papers, with anal sex 79 times a year in a main partnership and 28 in a casual one (ARTnet's act-rate model, Jenness 2022). The counts by class come from published tables with an assumed spread of one-time rates, not from the survey's microdata. Each ongoing partner passes on what he catches from his own one-time partners; infections that travel further along chains of ongoing partners are left out. This is the population. The *person* whose risk the notebooks report has the casual partners and no main one, unless a table says otherwise: main partners alongside one-time ones are what the survey measured, but too uncommon a way of life to be the default.

**Movement between activity classes** (heterosexual people and WSW). A partner count describes someone's last year, not the person. In these two systems people leave their activity class about once every two years (range 0.3–0.8 times a year) and join a class in proportion to its size, taking their infections with them. The rate is derived from a birth cohort in Dunedin, New Zealand (Humblet 2003). Of the people with five or more partners in the year before, 24–31% were still in that group three years later (ages 18 to 21) and 16–24% five years later (ages 21 to 26), and the two intervals for each sex give 0.40–0.56 changes a year. It is one cohort, at the ages when sexual behaviour changes most. An infection that outlasts the behaviour that led to it is then found among people who now have few partners, so HSV-2 and HPV are spread more evenly over current partner counts than if nobody changed (for HSV-2 among women, Table A2.5). MSM have no movement in the model: their gradient data are diagnoses against a partner count for the same months, which movement would not change (§A2).

Screening rises with activity (Natsal-3: the odds of a chlamydia test in the past year roughly double from one partner to two, and rise again for three or more). Most behaviour shares are assumptions (grade X); §A6 shows which ones matter.
''')

code(r'''
rows = []
for system in net["systems"]:
    st = eqs[(system, ERA)].st
    for s in st.sides:
        offered = st.share[s] * st.rate[s] / (st.share[s] * st.rate[s]).sum(0)
        for i, c in enumerate(st.classes):
            row = {"who": SIDE[(system, s)], "partners (class)": CLASS[system][c], "share of people": f"{np.median(st.share[s][i]):.1%}",
                   "new partners / yr": f"{np.median(st.partners[s][i]):.2g}", "exposure / yr": f"{np.median(st.rate[s][i]):.2f}",
                   "share of exposure offered": f"{np.median(offered[i]):.0%}",
                   "encounters with a new partner: mean (median)": f"{st.enc_fixed:g}" if st.enc_fixed is not None
                       else f"{np.median(st.mean_encounters(st.partners[s][i])):.2g} ({np.median(np.maximum(st.encounters(st.partners[s][i]), 1)):.2g})"}
            for kind in (st.ongoing or {}):
                row[f"ongoing partners: {kind}"] = f"{np.median(st.ongoing[kind][s][i]):.2f}"
            for j, b in enumerate(st.behaviours[s]):
                row[BEH[b]] = f"{np.median(st.beh[s][i, j]):.0%}"
            rows.append(row)
display(pd.DataFrame(rows).fillna("–").set_index(["who", "partners (class)"]).style.set_caption(
    f"Table A1.1. Activity classes in {ERA} (medians over draws). MSM classes are one-time partners a year; heterosexual classes are partners in the "
    "last 12 months. Exposure = (new partners)^γ, balanced between men and women. Encounters with a new partner: one for MSM; elsewhere the "
    "mean and median for two people of this class (a partnership has the smaller of the two people's numbers). The behaviour columns are the share of each "
    "class in each behaviour."))
''')

md(r'''
**What the survey says about new and established partners** (Tables A1.2 and A1.3, Figure A1.1).

These figures describe about 55,000 people aged 15–49 interviewed for the National Survey of Family Growth in 2006–2019. For each of someone's three most recent partners in the past year the survey has the dates of first and last sex, so new partners can be told from established ones, and it can be worked out how long partnerships last and how much sex happens in them.

- **Most people with several partners in a year have no settled partner alongside.** About 30% of people with two or more partners have an established one now. In 16–17% of people with two partners, and 32% with three or four, sex with an established partner went on for three months or more after a new one began. Only 3–5% of them were living with a spouse or partner. Of everyone with an established partner, 4% of women and 7% of men had a new one overlap by a month or more.
- **The more new partners, the fewer encounters with each**: about 50–65 in the first year with an only new partner, 20 with each of three, 14 with each of five or six.
- **The average describes hardly anyone.** With five new partners a year, a third of them are one-time, the median is 3 encounters, and 5% pass fifty and account for half of all the sex (Figure A1.1, right). Most new partnerships end quickly; a few become relationships.

The spread is the least certain part. Men call far more of their new partners one-time than women do (38% against 11%, with three new partners), though they agree better on how many ended within the month (57% and 52%). The survey asks how often someone had sex in the last four weeks but not with whom, so the sex of people with two current partners is divided by assumption; giving new partners a fifth or half of it changes the averages by under 10%.
''')

code(r'''
# The survey's own figures (safer-dataset/data/nsfg_partnerships.csv, from scripts/derive_nsfg.py) beside what the model uses
nsfg = pd.read_csv(ds.root / "data" / "nsfg_partnerships.csv")
SEX = {"f": "women", "m": "men"}
share = nsfg[(nsfg.table == "partners") & (nsfg.group != "0-1")]
ORDER = ["has an established partner now", "established partner went on 3+ months after a new one began", "the same, and now living with a spouse or partner"]
rows = {}
for g in ("0-1", "2", "3-4", "5-9"):
    for sx in ("f", "m"):
        q = nsfg[(nsfg.table == "partners") & (nsfg.group == g) & (nsfg.sex == sx)].set_index("quantity")
        rows[(g.replace("-", "–"), SEX[sx])] = {"people": f"{q.n.iloc[0]:,}", "new partners a year": f"{q.value['new partners a year']:.2f}",
                                                **{name: f"{q.value[name]:.0%}" if name in q.index else "–" for name in ORDER}}
t = pd.DataFrame(rows).T; t.index.names = ["partners in the past year", ""]
display(t.style.set_caption(
    "Table A1.2. New and established partners by partners in the past year, NSFG 2006–2019, ages 15–49. New: first sex within the past year. Established: earlier. "
    "In the 0–1 class an established partner is the only partner of the year, so there is no new one for the relationship to overlap with."))

st = eqs[("het", ERA)].st
counts = np.array([1, 2, 3, 4, 5.5, 8])
GROUP_N = dict(zip(["1", "2", "3", "4", "5-6", "7+"], counts))
rows = {}
for g, n in GROUP_N.items():
    row = {}
    for sx in ("f", "m"):
        r = nsfg[(nsfg.table == "encounters") & (nsfg.group == g) & (nsfg.sex == sx) & (nsfg.quantity == "mean encounters per new partner, first year")].iloc[0]
        row[f"survey, {SEX[sx]}: mean"] = f"{r.value:.0f} ({r.low:.0f}–{r.high:.0f})"
    mean, med = st.mean_encounters(n), np.maximum(st.encounters(n), 1)
    whole = lambda x: f"{np.median(x):.0f} ({np.quantile(x, 0.05):.0f}–{np.quantile(x, 0.95):.0f})"
    row["model: mean"], row["model: median"] = whole(mean), whole(med)
    rows[g.replace("-", "–")] = row
t = pd.DataFrame(rows).T; t.index.name = "new partners in the year"
display(t.style.set_caption(
    "Table A1.3. Sexual encounters in the first year with each new partner, by how many new partners someone had: the survey's means (95% interval) and the model's "
    "rule, for a partnership between two people with the same number (median and 90% interval over draws). The survey codes men's partners as seven or more, "
    "and describes only the three most recent; the last row sets the model at eight."))

def spread_of(n, bins):
    """share of new partnerships, and of the sex in them, by number of encounters, for someone with n new partners a year (mean over draws)"""
    z = np.random.default_rng(0).standard_normal((4000, 1))
    d = slice(0, 400)
    x = np.maximum(st.encounters(n)[None, d] * np.exp(st.enc_sd[None, d] * z), 1)
    return [(np.mean((x >= lo) & (x < hi)), np.mean(np.where((x >= lo) & (x < hi), x, 0).sum(0) / x.sum(0))) for lo, hi in bins]

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 4.6))
ns = np.linspace(1, 10, 60)
m_ = np.stack([st.mean_encounters(n) for n in ns])
ax.fill_between(ns, *np.quantile(m_, [0.05, 0.95], axis=1), color=SLOTS[0], alpha=0.15, lw=0)
ax.plot(ns, np.median(m_, axis=1), color=SLOTS[0], lw=2, label="model: mean")
ax.plot(ns, [np.median(np.maximum(st.encounters(n), 1)) for n in ns], color=SLOTS[0], lw=1.6, ls="--", label="model: median")
for sx, dx, marker in (("f", -0.06, "o"), ("m", 0.06, "s")):
    r = nsfg[(nsfg.table == "encounters") & (nsfg.sex == sx) & (nsfg.quantity == "mean encounters per new partner, first year")]
    x = r.group.map(GROUP_N).values + dx
    ax.errorbar(x, r.value, yerr=[r.value - r.low, r.high - r.value], fmt=marker, color=INK if sx == "f" else MUTED, ms=6, capsize=3, lw=1.2, label=f"survey: mean, {SEX[sx]}")
ax.set_ylim(0); ax.set_xlabel("new partners in the year"); ax.set_ylabel("encounters with each new partner, first year")
ax.set_title("More new partners, fewer encounters with each", fontsize=10, loc="left"); ax.legend(frameon=False)
BINS = [(1, 1.5), (1.5, 4.5), (4.5, 14.5), (14.5, 49.5), (49.5, np.inf)]
sp = np.array(spread_of(float(5), BINS))
x = np.arange(len(BINS))
for j, (label, color) in enumerate([("share of new partners", SLOTS[0]), ("share of the sex with new partners", SLOTS[1])]):
    bars = ax2.bar(x + (j - 0.5) * 0.4, 100 * sp[:, j], width=0.37, color=color, label=label, edgecolor=SURFACE)
    ax2.bar_label(bars, fmt="%.0f%%", fontsize=8.5, color=INK_2)
ax2.set_xticks(x, ["once", "2–4", "5–14", "15–49", "50 or more"]); ax2.grid(axis="x", visible=False)
ax2.set_xlabel("encounters with that partner"); ax2.set_ylabel("%")
ax2.set_title("Five new partners a year: most are brief, a few hold most of the sex", fontsize=10, loc="left"); ax2.legend(frameon=False)
fig.suptitle("Figure A1.1. Encounters with new partners among heterosexual people: the survey and the model's rule", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## A2. The exposure elasticity γ

Figure 4.2 of the main notebook shows the PrEPX hazard ratios against the model. This section has the scan behind it (Table A2.1), the value each data set prefers (Table A2.2, Figure A2.1), the alternative curve (Table A2.3), other versions of the model (Table A2.4, Figure A2.2), and movement between activity classes against γ (Table A2.5, Figure A2.3).

The first version of this model had every partner add the same exposure. It failed against cohort data, badly, and in a consistent direction.

In **PrEPX** (2,981 MSM on PrEP in Melbourne, tested about quarterly), men who reported more than 50 casual anal partners in six months had 2.5 times the hazard of an STI diagnosis of men who reported 1–5. PrEPX analysed the time to a visit with a diagnosis, so the model's counterpart is the chance of a visit with one diagnosis or more, not the number of infections. Proportional exposure predicts about 10 times (21 as a ratio of diagnosis rates), even with one encounter per one-time partner and ongoing partners in the model. Chlamydia prevalence by number of partners in **NHANES** (US) and in **Natsal-2** and **Natsal-3** (Britain) also rises more slowly than proportional exposure gives, though for heterosexual people the model already gives people with more partners fewer encounters with each, and lets people change activity class.

So the model has an **exposure elasticity γ**: someone with *N* new partners a year has the exposure of *N*^γ new partnerships. γ = 1 is proportional. A partner count means different things for MSM and for the other populations (§A1), so each has its own γ. The cell below scans γ and fits each:

- **MSM**: to the four PrEPX hazard ratios. The posterior mean is 0.29 (95% range 0.10–0.55); the dataset has 0.3 (0.1–0.5).
- **Heterosexual people**: to the ratio of chlamydia prevalence between partner bands in three national surveys, NHANES 2007–12, Natsal-3 and Natsal-2, nine ratios in all. The comparison is a *ratio* (each band against the lowest) because the surveys' overall level belongs to their own country and years (§A4). The posterior mean is 0.59 (0.50–0.70); the dataset has 0.59 (0.48–0.73). The surveys do not agree with each other: alone, NHANES prefers 0.45, Natsal-3 0.62 and Natsal-2 0.72 (the three rows marked … in Figure A2.1; they are the parts of this fit, not separate checks). WSW take the same value, by assumption.
  - Natsal-2 was added after the test of §A8. There the model, then fitted to the other two surveys (0.53), put all four of Natsal-2's ratios below observed, and γ was refitted by rules written before the refit ([docs/fair_test.md](docs/fair_test.md)).
  - None of the nine ratios is a test any more. Their out-of-sample score is in Table A2.2: γ fitted without each survey in turn, and the left-out survey's ratios as the other two predict them. Seven of the nine come within a factor of two. The two that do not are men with two partners in Natsal-3 (2.2 times the observed ratio) and men with five or more in Natsal-2 (0.44).

Five data sets were used in neither fit. The heterosexual ones agree with it better than the MSM ones do:

- **Chlamydia incidence by new partners in two cohorts of young women** (Walker 2012, Australia; Aghaizu 2014, London) prefers 0.60 (0.45–0.75). These are the only heterosexual data on *incidence*, and they ask for about the same γ as the surveys' prevalence does. They are small (47 and 42 new infections) and sort women by the new partners they reported over three or twelve months; §A4 says how the model is compared with them.
- **High-risk HPV among women in Natsal-3** prefers 0.78 (0.6–1), above the value used. (Natsal-3's HPV figures for men are left out of this check: they come from urine, which finds little of men's HPV. They are in §A4.)
- **HSV-2 by lifetime partners in NHANES 2005–08** prefers 0.52 (0.45–0.60), a little below chlamydia. An earlier version of the model counted every lifetime partner in full for infections a partner can give you only once. With encounters as the survey finds them that rule fits far worse (log-likelihood −57 at γ = 1, against −8.4 at 0.5), and it is gone; §A5 has the version with it. Even the best value leaves a misfit: the model has too little difference between people with one lifetime partner and people with two to four. §A4 says how a model that does not track lifetime partners is compared with this survey.
- **EXPLORE** (4,295 HIV-negative MSM in six US cities, 1999–2003) has incidence by partners in the last six months for the two infections nothing else checks. The HIV hazard ratios prefer 0.56 (0.30–0.80), above the MSM value used, and the HSV-2 one 0.16 (0.05–0.40), below it. The value used lies between.
- **Health in Men** (Sydney). Its incidence rises with partner count with a slope of 0.29 (log incidence on log partners). The model's slope is 0.30 at the lowest γ scanned and steeper at every other value: 0.43 at the γ used. Ongoing partners rise with the one-time count and add a gradient of their own, so no γ makes the model as flat as this cohort.

**Is a power of the partner count the right curve?** The obvious alternative is one that is proportional for the first few partners and then levels off: exposure = *N* / (*N* + *h*), where *h* is the partner count at which exposure reaches half its ceiling. Table A2.3 scans it the same way, with one *h* for every population. With *h* between 4 and 6 partners a year it fits the PrEPX hazard ratios better than any γ does (log-likelihood −2.7 against −4.1), because those flatten at the top. It fits the surveys' chlamydia ratios much worse (−12 to −14 against −4.9 for the best γ) and herpes by lifetime partners worse still (−37 to −43 against −8.4). The power curve is kept.

Why would exposure rise so slowly? Three likely reasons are in the model: people with many partners have fewer encounters with each, MSM with few new partners still have ongoing ones, and a partner count describes a year of someone's life, not the person. Table A2.4, below, takes each out again. The third accounts for part of the heterosexual γ; the other two for little. Other candidates: less of the riskiest sex with each partner, and partner counts reported with error. All of these are differences *between people*. If you add partners without changing what you do with each one, your own risk may rise faster than this.
''')

code(r'''
def loglik(table, measure, pathogen=None, sex=None):
    """log of the draw-averaged likelihood of a cohort's targets: each observed value is taken as
    log-normal around the model's, with the standard error implied by its 95% interval"""
    rows_ = table[(table.measure == measure) & table.obs_low.notna() & table.draws.notna()]
    if pathogen is not None:
        rows_ = rows_[rows_.pathogen == pathogen]
    if sex is not None:
        rows_ = rows_[rows_.sex == sex]
    ll = sum(-0.5 * ((np.log(r.observed) - np.log(r.draws)) / ((np.log(r.obs_high) - np.log(r.obs_low)) / 3.92)) ** 2 for r in rows_.itertuples())
    return float(np.log(np.mean(np.exp(ll))))

def him_slope(table, col):
    """mean slope of log incidence on log partners across the Health in Men bands (2-5 and up)"""
    b = table[(table.measure == "incidence_per_100py") & (table.band != "all") & (table.band != "1–1")]
    return float(np.mean([np.polyfit(np.log(g.partners_per_year.values), np.log(g[col].values), 1)[0] for _, g in b.groupby(["pathogen", "site"])]))

PREPX, CT, HPV_F = "MSM: PrEPX hazard ratios (fitted)", "Heterosexual: chlamydia ratios in three surveys (fitted)", "Heterosexual: Natsal-3 HPV ratios, women"
NHANES, NATSAL, NATSAL2 = "… NHANES 2007–12, 2+ partners vs 1", "… Natsal-3 chlamydia", "… Natsal-2 chlamydia"
SURVEYS = {"nhanes_2007_2012": NHANES, "natsal3": NATSAL, "natsal2": NATSAL2}      # their chlamydia ratios between partner bands set the heterosexual γ

def survey_fits(network):
    """({survey: log-likelihood of its chlamydia prevalence ratios}, {survey: its validation table}) for the three surveys"""
    tabs = {c: network.solve("het", net["cohorts"][c]["era"]).validate(c) for c in SURVEYS}
    return {SURVEYS[c]: loglik(t, "prevalence_ratio", "chlamydia") for c, t in tabs.items()}, tabs

def ct_ratios(t):
    return t[(t.measure == "prevalence_ratio") & (t.pathogen == "chlamydia") & t.obs_low.notna() & t.draws.notna()]
COHORTS = "Heterosexual: chlamydia incidence ratios, Walker 2012 and Aghaizu 2014"
HR_TOP = "PrEPX: model hazard ratio, >50 vs 1–5 partners"

EXPLORE_HIV, EXPLORE_HSV = "MSM: HIV hazard ratios, EXPLORE", "MSM: HSV-2 hazard ratio, EXPLORE"
HSV_LIFE = "Heterosexual: HSV-2 by lifetime partners, NHANES 2005–08"

def incidence_cohorts(network):
    """the rows of the two cohorts of young women (chlamydia incidence by new partners reported), which sit in the 2006 era"""
    return pd.concat([network.solve(net["cohorts"][c]["system"], net["cohorts"][c]["era"]).validate(c) for c in ("walker2012", "aghaizu2014")], ignore_index=True)

SCAN_POPULATIONS = lambda n2: [("msm", "2016"), ("het", "2016"), ("msm", "2006"), ("msm", "2006", "him"), ("het", "2006")]
curve_network = lambda **curve: Network(ds, NetOptions(n_draws=min(N_DRAWS, 300), **curve))

def scan_curve(n2):
    """One exposure curve (a network made by `curve_network`) against every gradient data set: (the PrEPX hazard-ratio rows,
    the Health in Men rows, a row of Table A2.1 or A2.3). The populations are separate systems, so one run with the same
    curve in each serves both fits."""
    prepx = n2.solve("msm", "2016").validate("prepx")
    fits, tabs = survey_fits(n2)
    natsal = tabs["natsal3"]
    scan_curve.ratios = {c: ct_ratios(t) for c, t in tabs.items()}        # the last curve's survey ratios, for the leave-one-out rows
    him = n2.solve("msm", "2006").validate("him")
    explore = n2.solve("msm", "2006").validate("explore")
    hr = prepx[prepx.measure == "hazard_ratio"]
    return hr, him, {HR_TOP: hr.model.iloc[-1], PREPX: loglik(prepx, "hazard_ratio"),
                     "MSM: Health in Men, model slope": him_slope(him, "model"),
                     EXPLORE_HIV: loglik(explore, "incidence_ratio", "hiv"), EXPLORE_HSV: loglik(explore, "incidence_ratio", "hsv2"),
                     CT: sum(fits.values()), **fits, HPV_F: loglik(natsal, "prevalence_ratio", "hpv9v+hpv_other", "f"),
                     COHORTS: loglik(incidence_cohorts(n2), "incidence_ratio"),
                     HSV_LIFE: loglik(n2.solve("het", "2006").validate("nhanes_2005_2008"), "lifetime_prevalence_ratio")}

GRID = np.round(np.arange(0.05, 1.0001, 0.05), 3)
scan, hr_at, ratios_at = [], {}, {}
for gam, n2 in zip(GRID, solved((curve_network(elasticity=float(gam)) for gam in GRID), SCAN_POPULATIONS)):
    hr_at[gam], him, row = scan_curve(n2)
    ratios_at[gam] = scan_curve.ratios
    scan.append({"γ": gam, **row})
scan = pd.DataFrame(scan).set_index("γ")
obs_slope = him_slope(him, "observed")
# PrEPX's hazard ratios compare the chance of a visit with a diagnosis; the same model compared on diagnosis rates, at γ = 1
rates = Network(ds, NetOptions(n_draws=min(N_DRAWS, 300), elasticity=1.0, visit_events=False)).solve("msm", "2016").validate("prepx")
hr_rates = float(rates[rates.measure == "hazard_ratio"].model.iloc[-1])
display(scan.style.format("{:.3g}").format_index("{:.3g}").set_caption(
    "Table A2.1. Scanning the exposure elasticity γ, the same value in every population. MSM, columns 1–5: the model's hazard ratio for the "
    "top PrEPX band (observed: 2.47), counted as PrEPX counted it, by visits with a diagnosis (as a ratio of diagnosis rates it would be "
    f"{hr_rates:.0f} at γ = 1); the log-likelihood of the four PrEPX hazard ratios (higher is better), which sets γ for MSM; and the "
    f"model's slope of log incidence on log partners in Health in Men (observed: {obs_slope:.2f}), which is not fitted; and the log-likelihoods of EXPLORE's hazard ratios for HIV and HSV-2 by number of partners, not fitted. Heterosexual, columns 6–12: "
    "the log-likelihood of the ratio of chlamydia prevalence between partner bands in the three surveys together, which sets γ for heterosexual "
    "people; each survey alone; high-risk HPV among women in Natsal-3; and the three ratios of chlamydia incidence between groups of young women "
    "by new partners reported, in two cohorts; and HSV-2 prevalence by lifetime partners. The last three are not fitted."))

LEFT_OUT = "the survey left out: model ÷ observed, by partner band"
g_rows = {"msm": ds.rows[ds.match("partner_exposure_elasticity", population="msm")], "het": ds.rows[ds.match("partner_exposure_elasticity")]}
fit = []
for system, col, fitted in [("msm", PREPX, True), ("msm", EXPLORE_HIV, False), ("msm", EXPLORE_HSV, False), ("het", CT, True), ("het", NHANES, False), ("het", NATSAL, False), ("het", NATSAL2, False), ("het", HPV_F, False), ("het", COHORTS, False), ("het", HSV_LIFE, False)]:
    w = np.exp(scan.loc[GRID, col] - scan.loc[GRID, col].max()); w = w / w.sum(); cdf = np.cumsum(w.values)
    fit.append({"system": system, "fitted": fitted, "data set": col, "γ (posterior mean)": float((w * GRID).sum()),
                "95% range": f"{GRID[np.searchsorted(cdf, 0.025)]:.3g}–{GRID[min(len(GRID) - 1, np.searchsorted(cdf, 0.975))]:.3g}"})
# Leave one survey out: γ from the other two, and the left-out survey's ratios predicted with it (the posterior-weighted
# geometric mean of the model's ratios over the grid). None of the nine ratios is a test, so this is their out-of-sample score.
loo, at = [], [r["data set"] for r in fit].index(NATSAL2) + 1
for c, label in SURVEYS.items():
    others = sum(scan.loc[GRID, SURVEYS[o]] for o in SURVEYS if o != c)
    w = np.exp(others - others.max()); w = w / w.sum(); cdf = np.cumsum(w.values)
    obs = ratios_at[GRID[0]][c]
    pred = np.exp(sum(wg * np.log(ratios_at[gam][c].model.values.astype(float)) for wg, gam in zip(w.values, GRID)))
    rel = pred / obs.observed.values
    loo.append({"survey": c, "ratios": rel})
    fit.insert(at + len(loo) - 1, {"system": "het", "fitted": None, "data set": "… fitted without " + label.split(",")[0].replace("… ", "").replace(" chlamydia", ""),
               "γ (posterior mean)": float((w * GRID).sum()),
               "95% range": f"{GRID[np.searchsorted(cdf, 0.025)]:.3g}–{GRID[min(len(GRID) - 1, np.searchsorted(cdf, 0.975))]:.3g}",
               LEFT_OUT: ", ".join(f"{dict(f='women', m='men').get(r.sex, 'all')} {r.band.split(' vs ')[0].replace('2–2', '2')}: {x:.2f}" for r, x in zip(obs.itertuples(), rel))})
loo_all = np.concatenate([r["ratios"] for r in loo])
print(f"leave one survey out: {int(((loo_all > 0.5) & (loo_all < 2)).sum())} of {len(loo_all)} left-out ratios within a factor of two")
slopes = scan.loc[GRID, "MSM: Health in Men, model slope"]
fit.insert(1, {"system": "msm", "fitted": False, "data set": "MSM: Health in Men incidence gradient",
               "γ (posterior mean)": float(np.interp(obs_slope, slopes, GRID)) if obs_slope >= slopes.min() else np.nan,
               "95% range": "slope match; no interval" if obs_slope >= slopes.min() else f"at or below {GRID[0]:g}: the model's slope is steeper than observed at every γ scanned"})
for system, label in [("msm", "MSM"), ("het", "heterosexual and WSW")]:
    fit.append({"system": system, "fitted": None, "data set": f"dataset row, {label}", "γ (posterior mean)": float(g_rows[system]["mode"]),
                "95% range": f"{g_rows[system]['low']}–{g_rows[system]['high']} (PERT)"})
display(pd.DataFrame(fit).fillna({LEFT_OUT: ""}).drop(columns=["system", "fitted"]).set_index("data set").style.format({"γ (posterior mean)": "{:.2f}"}, na_rep="–").set_caption(
    f"Table A2.2. The exposure elasticity each data set prefers (uniform prior on {GRID[0]:g}–{GRID[-1]:g}). The rows marked ‘fitted’ set the two dataset values. "
    "Below the heterosexual fit: each of its three surveys alone, and the fit without each survey in turn, with the left-out survey's ratios as the "
    "other two predict them (1 is a match)."))

# The alternative curve: proportional at first, then levelling off
best = float(scan.loc[GRID, PREPX].idxmax())
sat = [{"curve": f"power, γ = {best:g} (best fit to PrEPX)", **scan.loc[best].to_dict()}]
HALVES = [2, 4, 6, 8, 12, 20]
for h, n2 in zip(HALVES, solved((curve_network(saturation=float(h)) for h in HALVES), SCAN_POPULATIONS)):
    sat.append({"curve": f"levelling off, half of the ceiling at {h} partners a year", **scan_curve(n2)[2]})
sat = pd.DataFrame(sat).set_index("curve")
display(sat.style.format("{:.3g}").set_caption(
    "Table A2.3. The same comparison for a curve that levels off: exposure = N / (N + h), in every population. Columns as in Table A2.1 "
    f"(log-likelihoods: higher is better; observed top-band hazard ratio 2.47 and Health in Men slope {obs_slope:.2f})."))
''')

code(r'''
# Figure A2.1: the γ each data set prefers (Table A2.2)
fig, ax = plt.subplots(figsize=(9.4, 4.6))
shown = [r for r in fit if r["fitted"] is not None]
ys = dict(zip([r["data set"] for r in shown], range(len(shown))[::-1]))
for system in ("msm", "het"):
    mine = [ys[r["data set"]] for r in shown if r["system"] == system]
    ax.fill_betweenx([min(mine) - 0.45, max(mine) + 0.45], float(g_rows[system]["low"]), float(g_rows[system]["high"]), color=MUTED, alpha=0.14, lw=0)
    ax.plot([float(g_rows[system]["mode"])] * 2, [min(mine) - 0.45, max(mine) + 0.45], color=MUTED, lw=1)
for r in shown:
    y, color = ys[r["data set"]], SLOTS[0] if r["fitted"] else SLOTS[1]
    if "–" in r["95% range"] and r["95% range"][0].isdigit():
        lo, hi = (float(v) for v in r["95% range"].split("–"))
        ax.plot([lo, hi], [y, y], color=color, lw=2, alpha=0.55, solid_capstyle="butt")
    if np.isfinite(r["γ (posterior mean)"]):
        ax.plot(r["γ (posterior mean)"], y, "o", ms=8, color=color, mec=SURFACE, zorder=3)
    else:
        ax.plot(GRID[0], y, "<", ms=8, mfc="none", mec=color, zorder=3)          # below the scanned range
ax.set_yticks(list(ys.values()), [d.replace(" (fitted)", "") for d in ys], fontsize=8.5)
ax.set_ylim(-0.6, len(shown) - 0.4); ax.grid(axis="y", visible=False); ax.tick_params(axis="y", length=0)
ax.set_xlim(0, GRID[-1] + 0.02); ax.set_xlabel("exposure elasticity γ (dot: posterior mean; line: 95% range; grey: the range used for that population)")
dot_legend([("used to set γ", SLOTS[0], False), ("not used in the fit", SLOTS[1], False)], ax=ax, loc="upper right", fontsize=8.5)
fig.suptitle("Figure A2.1. The exposure elasticity each data set prefers (open ‘<’: at or below the lowest value scanned)", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
**Other versions of the model** (Table A2.4, Figure A2.2). Three parts of §A1 were added to the first version of the model, all from how published models handle the same problem: encounters that depend on partner count, the ongoing partners of MSM, and movement between activity classes. Each is a `NetOptions` setting, and six versions of the model are compared:

- **The model as used.**
- **With established partners alongside new ones** (heterosexual people and WSW). People who are dating also have established partners, as many as the survey finds (about three in ten, Table A1.2), with 86 encounters a year. Each passes on what they catch from their own new partners. The established partner of a settled person has no one else and passes on nothing.
- **Nobody changes activity class.** Affects heterosexual people only (and WSW, not shown); for MSM it is the model as used.
- **Without ongoing partners.** MSM have one-time partners only, one encounter each.
- **Every new partnership a standard one.** A new partnership is the strategy model's (a median of three encounters) in every population; MSM keep their ongoing partners.
- **None of the three.** The model as it was before they were added.

Each version is solved over a grid of γ and shown at the value that best fits its population's data: the PrEPX hazard ratios for MSM, the surveys' chlamydia ratios for heterosexual people. PrEPX's hazard ratios are counted per visit in every version.
''')

code(r'''
# The model as used against the same model without ongoing partners, without the encounter rules, and without either
# (the model before dataset v0.28): each at the γ that best fits its population's data
OVERLAP = "with established partners alongside new ones (heterosexual)"
MECHANISMS = {"the model as used": {}, OVERLAP: dict(overlap=True),
              "nobody changes activity class (heterosexual)": dict(turnover=0),
              "without ongoing partners (MSM)": dict(ongoing=False), "every new partnership a standard one": dict(budget=False),
              "none of the three": EARLIER}
MSM_SAME = {OVERLAP, "nobody changes activity class (heterosexual)"}          # versions that are the model as used for MSM
M_GRID = {"msm": [0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5], "het": [0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9]}
M_DRAWS = min(N_DRAWS, 200)
KAPPAS = [("MSM: chlamydia, rectal", "msm", "chlamydia", "men", "rectal"), ("MSM: chlamydia, urethral", "msm", "chlamydia", "men", "urethral"),
          ("MSM: gonorrhea, rectal", "msm", "gonorrhea", "men", "rectal"), ("MSM: gonorrhea, urethral", "msm", "gonorrhea", "men", "urethral"),
          ("MSM: syphilis", "msm", "syphilis", "men", "any"), ("MSM: HSV-2", "msm", "hsv2", "men", "any"), ("MSM: HIV", "msm", "hiv", "men", "any"),
          ("women: chlamydia", "het", "chlamydia", "women", "cervicovaginal"), ("women: gonorrhea", "het", "gonorrhea", "women", "cervicovaginal"),
          ("women: trichomoniasis", "het", "trichomoniasis", "women", "any"), ("women: HSV-2", "het", "hsv2", "women", "any")]

def mechanism(system, n2):
    """One version of the model in one system at one γ (the network `n2`): (PrEPX hazard-ratio rows or None, fit to that
    system's gradient data, median multipliers, converged). The populations are separate systems, so each is scanned on its own grid."""
    eq2 = n2.solve(system, "2016")
    if system == "msm":
        prepx = eq2.validate("prepx")
        hr = prepx[prepx.measure == "hazard_ratio"]
        fit_ = {HR_TOP: hr.model.iloc[-1], PREPX: loglik(prepx, "hazard_ratio")}
    else:
        (fits, tabs), hr = survey_fits(n2), None
        fit_ = {CT: sum(fits.values()), HPV_F: loglik(tabs["natsal3"], "prevalence_ratio", "hpv9v+hpv_other", "f")}
    kap = {label: float(np.median(eq2.kap[k][side][eq2.comps[k][side].index(c)])) for label, sys_, k, side, c in KAPPAS if sys_ == system}
    assert eq2.converged, (system, n2.opt)
    return hr, fit_, kap

def mechanisms(system, gammas, **kw):
    """{γ: mechanism(...)} for one version of the model in one system, the populations solved in parallel"""
    made = solved((Network(ds, NetOptions(n_draws=M_DRAWS, elasticity=float(gam), **kw)) for gam in gammas), lambda n2: [(system, "2016")] + ([("het", "2006")] if system == "het" else []), at_a_time=8)       # Natsal-2 sits in the 2006 era
    return {gam: mechanism(system, n2) for gam, n2 in zip(gammas, made)}

mech, best_g = {}, {}
for name, kw in MECHANISMS.items():
    runs = {system: mechanisms(system, grid, **kw) for system, grid in M_GRID.items()}
    # each population takes the γ that best fits its own data
    best_g[name] = {"msm": max(M_GRID["msm"], key=lambda gam: runs["msm"][gam][1][PREPX]), "het": max(M_GRID["het"], key=lambda gam: runs["het"][gam][1][CT])}
    mech[name] = {"msm": runs["msm"][best_g[name]["msm"]], "het": runs["het"][best_g[name]["het"]], "proportional": mechanisms("msm", [1.0], **kw)[1.0]}
t24 = pd.DataFrame({name: {"MSM: γ that best fits PrEPX": best_g[name]["msm"],
                           HR_TOP: m["msm"][1][HR_TOP],
                           "… the same hazard ratio at γ = 1": m["proportional"][1][HR_TOP],
                           PREPX.replace(" (fitted)", ""): m["msm"][1][PREPX],
                           "Heterosexual: γ that best fits the chlamydia ratios": best_g[name]["het"],
                           CT.replace(" (fitted)", ""): m["het"][1][CT], HPV_F: m["het"][1][HPV_F],
                           **{f"multiplier κ, {label}": m["het" if system == "het" else "msm"][2][label] for label, system, *_ in KAPPAS}}
                    for name, m in mech.items()})
display(t24.style.format("{:.3g}").set_caption(
    f"Table A2.4. The model as used, with established partners as well, and without each of its three additions, each at the γ (grid: MSM {M_GRID['msm'][0]}–{M_GRID['msm'][-1]}, "
    f"heterosexual {M_GRID['het'][0]}–{M_GRID['het'][-1]}) that best fits "
    "its population's data: the PrEPX hazard ratios for MSM, the surveys' chlamydia ratios for heterosexual people. Hazard ratios: the top PrEPX band "
    "(observed: 2.47). Log-likelihoods: higher is better. Last rows: the median calibration multiplier at that γ (1 would mean the inputs explain "
    f"the survey prevalence unaided). {M_DRAWS} draws."))
''')

code(r'''
# Figure A2.2: the versions against the PrEPX hazard ratios, and their multipliers (Table A2.4)
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw={"width_ratios": [1, 1.15]})
color = dict(zip(MECHANISMS, SLOTS))
obs_hr = mech["the model as used"]["msm"][0]
xs = np.arange(1, len(obs_hr) + 1)
for name, m in mech.items():
    if name in MSM_SAME:                # the same curve as the model as used: legend entry only
        ax.plot([], [], "-o", color=color[name], lw=1.8, ms=5, mec=SURFACE, label=f"{name} (γ: MSM {best_g[name]['msm']:g}, heterosexual {best_g[name]['het']:g})")
        continue
    ax.plot(np.r_[0, xs], np.r_[1, m["msm"][0].model.values], "-o", color=color[name], lw=1.8, ms=5, mec=SURFACE,
            label=f"{name} (γ: MSM {best_g[name]['msm']:g}, heterosexual {best_g[name]['het']:g})")
ax.errorbar(xs, obs_hr.observed, yerr=[obs_hr.observed - obs_hr.obs_low, obs_hr.obs_high - obs_hr.observed], fmt="s", color=INK, ms=6, capsize=3, lw=1.2,
            label="PrEPX, observed (95% interval)", zorder=4)
ax.plot(0, 1, "s", color=INK, ms=6, zorder=4)
ax.set_yscale("log"); ax.set_yticks([1, 1.5, 2, 3, 4], ["1", "1.5", "2", "3", "4"]); ax.minorticks_off()
ax.set_xticks(np.r_[0, xs], ["1–5\n(reference)"] + [str(b) for b in obs_hr.band])
ax.set_xlabel("casual anal partners in six months"); ax.set_ylabel("hazard ratio for any STI (log scale)")
ax.set_title("Fit to the PrEPX hazard ratios", fontsize=10, loc="left")
labels = [k[0] for k in KAPPAS]
for i, name in enumerate(mech):
    ax2.plot([t24.loc[f"multiplier κ, {l}", name] for l in labels], np.arange(len(labels))[::-1] + (2.5 - i) * 0.13, "o", color=color[name], ms=7, mec=SURFACE)
ax2.axvline(1, color=MUTED, lw=1)
ax2.set_xscale("log"); ax2.set_xticks([0.1, 0.3, 1, 3, 10, 30, 100], ["0.1", "0.3", "1", "3", "10", "30", "100"]); ax2.minorticks_off()
ax2.set_yticks(np.arange(len(labels))[::-1], labels, fontsize=8.5); ax2.grid(axis="y", visible=False); ax2.tick_params(axis="y", length=0)
ax2.set_xlabel("median calibration multiplier κ (log scale; 1: the inputs explain the survey prevalence unaided)")
ax2.set_title("Calibration multipliers", fontsize=10, loc="left")
h, l = ax.get_legend_handles_labels()
fig.legend(h, l, frameon=False, ncol=2, loc="upper center", bbox_to_anchor=(0.5, 0.0))
fig.suptitle("Figure A2.2. The model with and without its three additions: fit to the PrEPX hazard ratios, and the multipliers (Table A2.4)", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
What the comparison shows:

- **No version removes the need for γ.** Every one prefers a γ of 0.2–0.3 for MSM and 0.35–0.7 for heterosexual people. With γ = 1 the model as used gives the top PrEPX band 10 times the hazard of the lowest, against an observed 2.47 (13 times without ongoing partners).
- **Established partners fit the surveys slightly better and are not needed to fit them** (log-likelihood −4.6 against −4.9, at a γ of 0.7). What they do is bring two large multipliers down: for women, gonorrhea from 12 to 5.6 and trichomoniasis from 14 to 5.7. People who pass between an established partner and new ones are a route for these infections that the model as used lacks. A person who is dating and has no one settled is the simpler case and the commoner one, so it is the default, and the strategy notebook's appendix shows its headline with established partners added (Table A6.4).
- **Movement between classes accounts for part of the heterosexual γ.** With nobody changing class the surveys prefer 0.45; with movement, 0.6. Among MSM, ongoing partners move the γ that PrEPX prefers from 0.3 to 0.2 on this grid: ARTnet's most active men hold the most of them (about 2.4 casual partners in the top class against 0.5 in the lowest), so they add to the gradient that γ has to flatten.
- **The gradient data fit about equally in every version.** The log-likelihood of the PrEPX hazard ratios is −4.2 with ongoing partners and −3.2 without; of the surveys' chlamydia ratios, −4.4 to −5.2 throughout. Differences this small are weak evidence.
- **Among MSM, one encounter per one-time partner pushes the multipliers up and ongoing partners bring most of them back down** (Figure A2.2, right). With one encounter and no ongoing partners rectal chlamydia needs about 190 and urethral chlamydia 40; with both additions, 46 and 8. Against the model with none of the three, the model as used is nearer 1 for urethral gonorrhea (2.3 against 3.2), rectal gonorrhea (23 against 35) and syphilis (2.3 against 3.4), about the same for chlamydia, and further from 1 for HSV-2 (3.1 against 1.7) and HIV (2.9 against 1.6).
- **Ongoing partners with standard new partnerships give the lowest MSM multipliers**: 17 for rectal chlamydia, 3.5 for urethral chlamydia, and 1.0–1.1 for HSV-2 and HIV. But that version gives every one-time partner three encounters, which ARTnet's definition of a one-time partner contradicts.
- **The survey's encounters bring women's multipliers down**: against standard new partnerships, chlamydia from 5.8 to 3.6, gonorrhea from 17 to 12, trichomoniasis from 20 to 14 and HSV-2 from 7.4 to 1.8.
- **Against the test targets, the versions hardly differ** (Table A5.5).

So none of these parts earns its place by improving the fit. They are in the model because the surveys behind them describe what its partner counts measure. Three limits apply. An ongoing partner passes on only what he catches from one-time partners: chains through other ongoing partners, and reinfection within a partnership, need a model of partnerships, which the simulation in §A7 could become. The ongoing-partner counts by class among MSM are derived from published ARTnet tables with an assumed spread of one-time rates, not from the survey's microdata. And the simulation in §A7 has none of the three additions, so nothing checks them independently.

What remains unexplained is most of γ among MSM, and the top of the gradient in particular: among men with more than 20 partners in six months, risk hardly rises with further partners. Reporting error in large partner counts, partners with whom there was only oral sex, and a six-month count that says little about the months the diagnoses fall in are the candidates left. The size of the rectal multipliers is a separate problem (§A3).
''')

md(r'''
**Movement between activity classes against γ** (Table A2.5, Figure A2.3). People who change activity class take their infections with them. That flattens *prevalence* across classes and leaves alone how fast someone with a given partner count acquires infection. A survey of prevalence by partner count can therefore be matched by little movement and a low γ, or by more movement and a higher γ. Table A2.5 fixes the movement rate at four values and refits γ to the surveys each time; Figure A2.3 shows the two fits over γ.

- **The surveys cannot tell the two apart.** Their best log-likelihood is −4.9 to −5.9 at every rate, while the γ that gives it rises from 0.45 with no movement to 0.85 at twice a year.
- **The two cohorts ask for some movement.** They measure incidence by current partner count, which movement does not flatten (Figure A2.3, right). Along the surveys' ridge they fit best at 0.5 a year (−1.2), a little worse at once a year (−1.9) or with no movement (−2.1), and worst at twice a year (−4.7). The cohorts have 89 infections between them, so this is weak evidence, but it agrees with the rate measured in Dunedin, which they had no part in setting.
- **The HPV ratios pull in opposite directions.** Among women they fit best with little movement (−2.5 with none, −2.9 at 0.5 a year, −4.5 at once a year). Among men the model's ratios are 1.9–2.2 times the observed ones with no movement and 1.6–1.8 times at 0.5 a year; those rest on urine samples (§A4).
- **HSV-2 is spread evenly over *current* partner counts.** The most active women carry 2.1 times as much as the least active with no movement and 1.1 times with any. HSV-2 lasts for life, so even slow movement mixes it. By *lifetime* partners it rises steeply, as in the survey (Table A4.1).
- **The multipliers hardly change** (women's chlamydia 3.3–3.7).
- **A person's risk gradient is what changes.** Along the ridge, a woman with 20 partners a year expects 1.6 times the infections of a woman with 2 if nobody moves, 2.7 times at 0.5 a year, 3.6 times at once a year and 5.7 times at twice. The model as used gives 2.65.

The model uses the rate measured in Dunedin (0.5 a year, range 0.3–0.8), with the γ fitted to the surveys at that rate. Two things could make the measured rate too high for the model's purpose: the cohort was followed between 18 and 26, when people change most, and a count for one year is a noisy measure of someone's habit. Random movement also leaves out that people tend to return to their usual number.
''')

code(r'''
# Movement between activity classes against γ, in the heterosexual system: at each movement rate, the fit of the surveys'
# chlamydia ratios (which set γ) and of the two cohorts' incidence ratios (not fitted) over γ; then, at the γ the surveys
# prefer, what else follows
RATES = [0.0, 0.5, 1.0, 2.0]
WOMAN = OWN[("het", "women")]

MOVED_POPULATIONS = lambda n2: [("het", "2016"), ("het", "2006")]      # the surveys, and the two cohorts of young women

def moved(n2):
    eq2 = n2.solve("het", "2016")
    natsal = eq2.validate("natsal3")
    return {"eq": eq2, "natsal": natsal, CT: sum(survey_fits(n2)[0].values()),
            COHORTS: loglik(incidence_cohorts(n2), "incidence_ratio")}

def consequences(eq2, natsal):
    men = natsal[(natsal.measure == "prevalence_ratio") & (natsal.pathogen == "hpv9v+hpv_other") & (natsal.sex == "m")]
    cls = lambda k: eq2.class_prevalence(k, "women", "genital")
    kap = lambda k: float(np.median(eq2.kap[k]["women"][0]))
    return {"Natsal-3 HPV ratios, women (log-likelihood)": loglik(natsal, "prevalence_ratio", "hpv9v+hpv_other", "f"),
            "Natsal-3 HPV ratios, men: model ÷ observed": " and ".join(f"{x:.2g}" for x in men.model / men.observed),
            "HSV-2 prevalence, most active ÷ least active women": float(np.median(cls("hsv2")[-1] / cls("hsv2")[0])),
            "multiplier κ, women: chlamydia": kap("chlamydia"), "multiplier κ, women: HSV-2": kap("hsv2"),
            "a woman's expected infections a year, 20 partners ÷ 2": float(np.median(eq2.annual_risk("women", 20, WOMAN)["infections"] / eq2.annual_risk("women", 2, WOMAN)["infections"]))}

ridge, t25 = {}, {}
for rate in RATES:
    made = solved((Network(ds, NetOptions(n_draws=M_DRAWS, elasticity=float(gam), turnover={"het": rate})) for gam in M_GRID["het"]), MOVED_POPULATIONS, at_a_time=8)
    ridge[rate] = {gam: moved(n2) for gam, n2 in zip(M_GRID["het"], made)}
    gam = max(ridge[rate], key=lambda g_: ridge[rate][g_][CT])
    r = ridge[rate][gam]
    t25["nobody moves" if rate == 0 else f"{rate:g} a year"] = {"γ that best fits the surveys' chlamydia ratios": f"{gam:g}", "… their log-likelihood (fitted)": r[CT],
                                                                 "chlamydia incidence ratios in two cohorts (log-likelihood)": r[COHORTS], **consequences(r["eq"], r["natsal"])}
used = eqs[("het", "2016")]
natsal_used = used.validate("natsal3")
turn_row, het_row = ds.rows[ds.match("activity_class_turnover_per_year")], ds.rows[ds.match("partner_exposure_elasticity")]
t25[f"the model as used: {turn_row['low']}–{turn_row['high']} a year"] = {
    "γ that best fits the surveys' chlamydia ratios": f"{het_row['low']}–{het_row['high']} (the dataset row)",
    "… their log-likelihood (fitted)": sum(survey_fits(nw)[0].values()),
    "chlamydia incidence ratios in two cohorts (log-likelihood)": loglik(incidence_cohorts(nw), "incidence_ratio"), **consequences(used, natsal_used)}
display(pd.DataFrame(t25).style.format(lambda x: f"{x:.3g}" if isinstance(x, float) else x).set_caption(
    "Table A2.5. Movement between activity classes against γ, heterosexual system. Each of the first four columns fixes the rate at which people change "
    f"class and takes the γ (grid: {M_GRID['het'][0]}–{M_GRID['het'][-1]}) that best fits the surveys' chlamydia ratios; the last is the model as used, "
    f"with both drawn from their dataset rows ({N_DRAWS} draws; the others {M_DRAWS}). Log-likelihoods: higher is better. HPV among men: the two ratios "
    "between partner bands, model ÷ observed (1 is a match). Multipliers: 1 would mean the inputs explain the survey prevalence unaided."))

# Figure A2.3: the two fits over γ at each movement rate
fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), sharex=True)
for ax, col, title in [(axes[0], CT, "Chlamydia prevalence ratios in three surveys (these set γ)"), (axes[1], COHORTS, "Chlamydia incidence ratios in two cohorts (not fitted)")]:
    for rate, color in zip(RATES, SLOTS):
        ys = [ridge[rate][gam][col] for gam in M_GRID["het"]]
        ax.plot(M_GRID["het"], ys, "-", color=color, lw=1.8, label="nobody moves" if rate == 0 else f"{rate:g} a year")
        i = int(np.argmax(ys))
        ax.plot(M_GRID["het"][i], ys[i], "o", color=color, ms=7, mec=SURFACE, zorder=3)
    ax.set_ylim(-12, 0); ax.set_xlabel("exposure elasticity γ"); ax.set_title(title, fontsize=10, loc="left")
axes[0].set_ylabel("log-likelihood (higher is better; dot: best γ)")
axes[1].legend(frameon=False, title="people change activity class", loc="lower right")
fig.suptitle("Figure A2.3. Movement between activity classes against γ: the surveys cannot tell the two apart, and the cohorts ask for a γ near 0.6 either way (Table A2.5)", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## A3. Calibration: what the population looks like once the model is solved

**The multiplier κ** (Table A3.1, and by site in Figure A3.2; where an infection has several, Table A3.1 gives their geometric mean) is whatever it takes to reproduce survey prevalence. For the curable infections in the heterosexual system it is 3.5 for chlamydia, 3.7 for syphilis, 7.4 for gonorrhea and 8.8 for trichomoniasis (14 among women, the largest in that system: Table A3.2). People who are dating see most new partners a few times, and settled couples pass nothing on, so these inputs alone would not keep those infections going; established partners alongside new ones would close about half of the gap for gonorrhea and trichomoniasis (Table A2.4). Among MSM it is about 16 for chlamydia, 8 for gonorrhea and 2.1 for syphilis, and 2–2.5 for HIV and HSV-2. For HPV it is about 3–6 among heterosexual people and WSW and 4–9 among MSM, where it differs by site: for the vaccine types 25 at the rectum, 16 at the throat and under 2 at the urethra (Table A3.2). Its transmission per act comes from a study of young heterosexual couples for vaginal sex and from a study of teenage men for anal sex, and at those values new partnerships do not keep HPV as common as the surveys find; the value for oral sex is assumed. HIV and hepatitis B among heterosexual people, hepatitis B among MSM and five infections among WSW are not solved here and take the average of their system's fitted multipliers, so they move whenever an unrelated infection's multiplier does: a rule of thumb, with nothing behind it. Do not read its size as a measurement. With γ well below 1, a man with 80 one-time partners a year counts as fewer than four new partnerships, so κ has to scale that back up; it also stands in for everything the model leaves out (chains of ongoing partners, partnerships that take time, routes between body sites). And §A7 shows that near these prevalence levels a 1% change in transmission moves prevalence by about 10% or more, so κ is pinned down tightly by the surveys while saying little about any one input.

For HSV-2 κ is about 2.1 among heterosexual people and 1.5 among WSW, so the inputs come near to reproducing its prevalence. The rows for HIV among heterosexual people, for hepatitis B, and for the bacterial infections, HIV and hepatitis B among WSW are not fitted: those infections are imported (see docs/network_model.md), and the row shows the average of the system's other multipliers, which is what a person's risk calculation uses.

**One κ per site and sex** (Table A3.2, Figure A3.3). With a single κ per infection, only the total was fitted, and how it divided between sites and sexes was a check. That check failed in one consistent direction among MSM: too little rectal infection and too much urethral, for chlamydia, gonorrhea and both HPV groups. The last two columns of Table A3.2 keep that comparison. The model gives each surveyed site its own κ, so it reproduces every survey value. The price is that the κ values differ widely between sites (MSM chlamydia: about 6 at the urethra, 38 at the rectum, 18 at the throat), which says the inputs for acquiring infection at each site (per-act transmission by act and role, and the routes modelled) are off by very different amounts. The rectal and pharyngeal values are the largest partly because those infections are short: a shorter infection needs more acquisition to hold the same prevalence. Urethral prevalence among MSM was not in the survey: those rows are measurements from a Sydney cohort and San Francisco clinics.

**Lasting infections** (Table A3.4) lists the three additions for HPV, HSV-2, HIV and hepatitis B: the share protected by vaccination, the share of carriers who do not know, and the years an infection stays in prevalence.

**Is κ large because the model's population is too careful?** (Table A3.5, Figure A3.5.) If the model had people using condoms, testing or seeking treatment more than they really do, it would need a large κ to make up for it. The cell at the end of this section takes each of those away from the whole population and solves again. It would not be enough. With no condoms, no routine testing and no treatment prompted by symptoms anywhere in the population, κ falls by a factor of 1.1–4.5 for most infections and does not fall at the rectum among MSM, where it stays above 20. (Without care, urethral infections last longer, so the same urethral prevalence comes from fewer new infections, and new infections are what ongoing partners pass on.) Letting every partner add equal exposure lowers κ 4–7 times among MSM, to 1.5 or below everywhere but the rectum: with γ = 1 these inputs give too much transmission, and with γ = 0.3 too little. Among women the change is two- to threefold for the curable infections. So κ is mostly the other face of γ, and §A2 looks at what might stand behind γ.

**Average person against average partner** (Table A3.3, Figure A3.4) is the point the strategy model missed. The gap is modest. Among MSM the partners of the most active men have 1.2–1.6 times the average prevalence; among heterosexual people about 2.3–5.8 times for the curable infections and about 1.8 times for HPV. The strategy model's too-low risks for people with many partners were not mainly a partner-prevalence problem among MSM; among heterosexual people partner prevalence is a larger part of it. For HSV-2 among heterosexual people and WSW the partners of the most active carry hardly more than the average (1.05–1.06 times): people change class about once every two years and HSV-2 lasts for life, so the model spreads it fairly evenly over *current* partner counts. By *lifetime* partners it rises steeply, as in NHANES (§A5).
''')

code(r'''
rows = []
for (system, era), eq in eqs.items():
    for k in eq.pathogens:
        rows.append({"system": net["systems"][system]["label"], "infection": PATHOGEN_LABELS[k], "era": era, "κ": mi(eq.kappa[k])})
display(pd.DataFrame(rows).pivot(index=["system", "infection"], columns="era", values="κ").style.set_caption(
    "Table A3.1. Calibration multiplier κ on the acquisition rate, median (90% interval). 1 = the inputs reproduce survey prevalence unaided."))

rows = []
for system in net["systems"]:
    eq, one = eqs[(system, ERA)], eqs_one[(system, ERA)]
    for k in eq.pathogens:
        survey = nw.survey_prevalence(k, system, ERA)
        for s in eq.st.sides:
            for xi, x in enumerate(eq.comps[k][s]):
                has = x in survey[s]
                rows.append({"who": SIDE[(system, s)], "infection": PATHOGEN_LABELS[k], "site": x,
                             "survey": mi(survey[s][x], pct=True) if has else "no survey value",
                             "model": mi(eq.population_prevalence(k, s, x), pct=True),
                             "multiplier κ for this site": "survey value used as is" if nw.imported(k, system) else mi(eq.kap[k][s][xi]) if has else "mean of the others",
                             "model with a single κ": "–" if nw.imported(k, system) else mi(one.population_prevalence(k, s, x), pct=True),
                             "single κ: model ÷ survey": mi(one.population_prevalence(k, s, x) / survey[s][x]) if has and not nw.imported(k, system) else "–"})
            inc = nw.survey_incidence(k, system, ERA)
            if inc is not None:                     # calibrated to new infections a year; the prevalence row above is then an output
                rows[-1]["survey"] = mi(survey[s]["any"], pct=True) + " (derived, not fitted)"
                rows.append({"who": SIDE[(system, s)], "infection": PATHOGEN_LABELS[k], "site": "new infections per 100 people a year",
                             "survey": mi(100 * inc[s]["any"]), "model": mi(100 * eq.population_incidence(k, s)),
                             "multiplier κ for this site": mi(eq.kap[k][s][0]), "model with a single κ": mi(100 * one.population_incidence(k, s)),
                             "single κ: model ÷ survey": mi(one.population_incidence(k, s) / inc[s]["any"])})
display(pd.DataFrame(rows).set_index(["who", "infection", "site"]).style.set_caption(
    f"Table A3.2. Population prevalence by site, {ERA}, median (90% interval). The model reproduces every survey value, with one multiplier per "
    "surveyed site and sex. Syphilis has no prevalence survey: it is calibrated to new infections a year (its second row), and its prevalence "
    "is then an output, lower than the strategy notebook's figure (new infections × time untreated without testing) because people who test are treated sooner. "
    "Last two columns: what the model gives when a single multiplier per infection is fitted to the total "
    "(MSM: the sum over sites; heterosexual: the sum over women and men), which makes the split an unfitted check. "
    "For lasting infections prevalence counts everyone carrying the infection, aware of it or not."))

rows = []
for system in net["systems"]:
    eq = eqs[(system, ERA)]
    for k in eq.pathogens:
        for s in eq.st.sides:
            s2 = eq.st.partner[s]
            person = eq.population_prevalence(k, s2)
            partner = eq.partner_prevalence(k, s)
            rows.append({"who": SIDE[(system, s)], "infection": PATHOGEN_LABELS[k], "an average potential partner": mi(person, pct=True),
                         f"a partner of someone in the lowest class": mi(partner[0] / person), "a partner of someone in the highest class": mi(partner[-1] / person)})
display(pd.DataFrame(rows).set_index(["who", "infection"]).style.set_caption(
    f"Table A3.3. Any-site prevalence in {ERA}: an average person on the partner side, and how many times higher prevalence is among the "
    "actual partners of people in the lowest and highest activity class (paired ratio, median and 90% interval)."))

rows = []
for system in net["systems"]:
    eq = eqs[(system, ERA)]
    for s in eq.st.sides:
        pop = nw.side_cfg(system, s)["population"]
        for k in eq.pathogens:
            if k in CURABLE:
                continue
            unaware, aware = eq.w[k][s]
            by_beh = eq.undiagnosed_fraction(k, s)
            row = {"who": SIDE[(system, s)], "infection": PATHOGEN_LABELS[k],
                   "protected by vaccination": mi(eq.immune[k][s], pct=True, digits=0) if np.any(eq.immune[k][s]) else "–",
                   "unaware of it (all carriers)": mi((eq.st.weight(s) * eq.prev[k][s][:, :, 0] * by_beh[None]).sum((0, 1)) / (eq.st.weight(s) * eq.prev[k][s][:, :, 0]).sum((0, 1)), pct=True, digits=0)}
            if k == "hiv":
                for j, b in enumerate(eq.st.behaviours[s]):
                    row[f"unaware: {low1(BEH[b])}"] = mi(by_beh[j], pct=True, digits=0)
            row["years counted in prevalence"] = "survey prevalence used as is" if nw.imported(k, system) else mi(nw.g("prevalent_years_per_infection", k, ERA))
            rows.append(row)
display(pd.DataFrame(rows).fillna("–").set_index(["who", "infection"]).style.set_caption(
    f"Table A3.4. Lasting infections, {ERA}: share of each side protected by vaccination, share of carriers who do not know (HIV: by testing "
    "behaviour, spread in proportion to time from infection to diagnosis), and the years an infection stays counted in prevalence. Median (90% interval)."))
''')

code(r'''
# Any-site prevalence by activity class
fig, axes = plt.subplots(1, NP, figsize=(4.5 * NP, 4.2))
for ax, (system, s) in zip(axes, panels):
    eq = eqs[(system, ERA)]
    xs = np.arange(len(eq.st.classes))
    for k in eq.pathogens:
        p = 100 * eq.class_prevalence(k, s)
        ax.fill_between(xs, np.quantile(p, 0.05, axis=1), np.quantile(p, 0.95, axis=1), color=PATHOGEN_COLORS[k], alpha=0.13, lw=0)
        ax.plot(xs, np.median(p, axis=1), color=PATHOGEN_COLORS[k], marker="o", ms=4, lw=1.8, label=PATHOGEN_LABELS[k])
    ax.set_yscale("log"); ax.set_xticks(xs, [CLASS[system][c] for c in eq.st.classes])
    ax.set_xlabel(CLASS_UNIT[system])
    ax.set_title(SIDE[(system, s)], loc="left")
axes[0].set_ylabel("prevalence at any site, % (log scale)")
axes[1].legend(frameon=False, fontsize=7, loc="lower right", ncol=2)      # the heterosexual panels have every infection
fig.suptitle(f"Figure A3.1. Prevalence by activity class, {ERA}: median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

code(r'''
# Figures A3.2 and A3.3: the multiplier for every surveyed site and sex, and what a single multiplier per infection got wrong
surveyed = {}
for system in net["systems"]:
    eq = eqs[(system, ERA)]
    surveyed[system] = []
    for k in eq.pathogens:
        if nw.imported(k, system):
            continue
        survey = nw.survey_prevalence(k, system, ERA)
        for s in eq.st.sides:
            for xi, x in enumerate(eq.comps[k][s]):
                if x in survey[s]:
                    where = x if system == "msm" else s if len(survey[s]) == 1 else f"{s}, {x}"
                    surveyed[system].append((k, s, xi, x, f"{PATHOGEN_LABELS[k]}: {where}", survey[s][x]))
for fig_no, title, xlabel, value, band in [
        ("A3.2", "the multiplier κ for each surveyed site and sex", "κ (log scale; 1 = the inputs reproduce the survey unaided)",
         lambda system, k, s, xi, x, sv: eqs[(system, ERA)].kap[k][s][xi], None),
        ("A3.3", "with a single multiplier per infection, how far the split between sites and sexes misses the survey",
         "model ÷ survey (log scale; grey band: within 2×)",
         lambda system, k, s, xi, x, sv: eqs_one[(system, ERA)].population_prevalence(k, s, x) / sv, (0.5, 2))]:
    # Figure A3.3 leaves out a system with one survey value per infection (WSW), where a single multiplier fits it exactly
    systems = [sy for sy in net["systems"] if fig_no == "A3.2" or len(surveyed[sy]) > len({k for k, *_ in surveyed[sy]})]
    fig, axes = plt.subplots(1, len(systems), figsize=(6.8 * len(systems), 6.2))
    for ax, system in zip(axes, systems):
        items = [(label, value(system, k, s, xi, x, sv), PATHOGEN_COLORS[k], False) for k, s, xi, x, label, sv in surveyed[system]]
        ci_rows(ax, items, band=band)
        ax.set_title(net["systems"][system]["label"]); ax.set_xlabel(xlabel)
    fig.suptitle(f"Figure {fig_no}. {title[0].upper() + title[1:]}, {ERA}: median and 90% interval", x=0.01, ha="left")
    plt.tight_layout(); plt.show()
''')

code(r'''
# Figure A3.4: prevalence among the actual partners of the least and most active, relative to an average person
fig, axes = plt.subplots(1, NP, figsize=(4.5 * NP, 4.8), sharex=True)
for ax, (system, s) in zip(axes, panels):
    eq = eqs[(system, ERA)]
    person = lambda k: eq.population_prevalence(k, eq.st.partner[s])
    items = [(PATHOGEN_LABELS[k], [(eq.partner_prevalence(k, s)[0] / person(k), PATHOGEN_COLORS[k], True),
                                   (eq.partner_prevalence(k, s)[-1] / person(k), PATHOGEN_COLORS[k], False)])
             for k in eq.pathogens if not nw.imported(k, system)]
    ci_rows(ax, items)
    ax.set_title(SIDE[(system, s)]); ax.set_xlabel("partners' prevalence ÷ an average person's (log scale)")
dot_legend([("partners of people in the lowest activity class", INK_2, True), ("partners of people in the highest class", INK_2, False)],
    fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.06))
fig.suptitle(f"Figure A3.4. How much riskier partners are than average people, {ERA}: median and 90% interval (Table A3.3)", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

code(r'''
# Is the multiplier large because the model's population is too careful? Take the prevention away and solve again.
K_DRAWS = min(N_DRAWS, 400)
NO_CONDOMS, NO_TESTS, NO_CARE = {"condom_use_prob_realistic": 0.0}, {"screened_share": 1e-6, "quarterly_share": 0.0}, {"p_symptomatic": 0.0}
CAUTION = {"the model as used": {}, "nobody uses condoms": dict(overrides=NO_CONDOMS), "nobody tests routinely": dict(overrides=NO_TESTS),
           "symptoms never lead to treatment": dict(overrides=NO_CARE), "none of the three": dict(overrides={**NO_CONDOMS, **NO_TESTS, **NO_CARE}),
           "every partner adds equal exposure (γ = 1)": dict(elasticity=1.0)}
t35 = {}
made = solved((Network(ds, NetOptions(n_draws=K_DRAWS, **kw)) for kw in CAUTION.values()), lambda n2: [("msm", "2016"), ("het", "2016")], at_a_time=6)
for name, n2 in zip(CAUTION, made):
    eq2 = {"msm": n2.solve("msm", "2016"), "het": n2.solve("het", "2016")}
    assert all(e.converged for e in eq2.values()), name
    t35[name] = {label: float(np.median(eq2[system].kap[k][side][eq2[system].comps[k][side].index(c)])) for label, system, k, side, c in KAPPAS}
t35 = pd.DataFrame(t35)
for name in list(CAUTION)[-2:]:
    t35[f"the model as used ÷ {name}"] = t35["the model as used"] / t35[name]
display(t35.style.format("{:.3g}").set_caption(
    "Table A3.5. The median multiplier κ in 2016 when prevention is taken out of the whole population, and when every partner adds equal exposure. "
    "Without routine testing nobody is in PrEP care either. Last two columns: how many times smaller κ becomes. " f"{K_DRAWS} draws."))

fig, ax = plt.subplots(figsize=(9.6, 4.6))
shown = ["the model as used", "none of the three", "every partner adds equal exposure (γ = 1)"]
labels = [k[0] for k in KAPPAS]
for i, (name, color) in enumerate(zip(shown, [SLOTS[0], SLOTS[1], SLOTS[2]])):
    ax.plot(t35.loc[labels, name], np.arange(len(labels))[::-1] + (1 - i) * 0.2, "o", color=color, ms=7, mec=SURFACE, label=name)
ax.axvline(1, color=MUTED, lw=1)
ax.set_xscale("log"); ax.set_xticks([0.1, 0.3, 1, 3, 10, 30, 100], ["0.1", "0.3", "1", "3", "10", "30", "100"]); ax.minorticks_off()
ax.set_yticks(np.arange(len(labels))[::-1], labels, fontsize=8.5); ax.grid(axis="y", visible=False); ax.tick_params(axis="y", length=0)
ax.set_xlabel("median calibration multiplier κ (log scale)")
ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8.5,
          labels=["the model as used", "no condoms, no routine testing,\nno treatment for symptoms", "every partner adds equal exposure (γ = 1)"])
ax.set_title("Figure A3.5. Taking prevention out of the population moves κ far less than γ does (Table A3.5)", loc="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## A4. Validation against cohorts and surveys

Figure 5.1 and Table 5.1 of the main notebook summarise this section; Table A4.1 has every row.

Each row below is a published number set beside the model's. Seven kinds of row are **not** tests:

- the four PrEPX hazard ratios, which set γ for MSM, and the nine ratios of chlamydia prevalence between partner bands in NHANES, Natsal-3 and Natsal-2, which set it for heterosexual people (Natsal-2's rows are in §A8, with the test it was part of before it was fitted). The hazard ratios come from an analysis of the time to a visit with a diagnosis of any STI, so the model's figure is the chance of a visit with one diagnosis or more, relative to the lowest band;
- the prevalence a cohort found in its own setting (Health in Men). Sydney in 2001–07 had far less gonorrhea than US venue surveys of 2017, so for that cohort the model is calibrated to the cohort's own baseline prevalence and the test is the incidence that follows. A site the cohort did not measure is scaled by the same factor as the sites it did;
- prevalence *levels* in surveys from another country or period (NHANES 2007–12, Natsal-3). They are shown, but what is compared is the ratio of each partner band to the lowest: for chlamydia those ratios set γ, and for HPV in Natsal-3 they are tests;
- prevalence *levels* by partner band in the survey the model's own level comes from (trichomoniasis in women, NHANES 2013–2016). Reproducing the overall level there is calibration, not validation; the ratio between the bands is a test, and nothing else tests how trichomoniasis rises with partner count;
- HSV-2 prevalence *levels* by lifetime partners in NHANES 2005–08. The model does not track lifetime partners, so its figure rests on an assumed 15 years of sex. The ratio of each band to people with two to four lifetime partners is a test;
- CDC's estimates of new chlamydia, gonorrhea and trichomoniasis infections among everyone aged 15–39 in 2018. They are a model's output. For gonorrhea that model supplied this one's prevalence and clearance times, and for trichomoniasis the two rest on the same few clearance studies, so agreement there is largely built in. They are the only figures to set beside the heterosexual system's level. Chlamydia among women comes out lower here than in CDC's model (0.68), and trichomoniasis among men higher (1.6 times, with wide intervals on both sides);
- prevalence among PrEPX's members on the day they enrolled. The model's figure is what they would carry under the study's quarterly tests; before enrolling they were tested less often, so the observed value should be the higher one. It is context for Table A5.4.

Everything else is a test, and the model was not fitted to any of it.

How each comparison is made:

- **Cohort incidence** counts *diagnoses*. The model's new infections are multiplied by the chance an infection is diagnosed before it clears under the cohort's own testing schedule. Cohort members are modelled as people with the reported number of partners (six-month or three-month counts are annualised), behaving like the type named in `network.yaml`.
- **Whole-cohort** rows average over the cohort's reported spread of partner counts. Health in Men did not report that spread, so only its bands are compared.
- **ExGen** (Seattle) had men swab themselves every week and tested the swabs afterwards, so it counted every infection, diagnosed or not. The model's figure there is new infections, with no detection step.
- **NHBS 2014** asked a venue sample of US MSM whether they had been diagnosed in the past year. The model's figure is the share of the whole MSM population diagnosed at least once, each type under its own testing. Only some of those tests include rectal and throat swabs (§A5). The answers are self-reported: when men's answers were checked against health-department records, about half of past-year infections were reported as such, and about as many older ones were wrongly placed in the past year, so the two errors roughly cancel.
- **NHBS 2017** swabbed men's rectums and throats in five cities and reported prevalence separately for men who had and had not been tested in the past year. The row is the ratio of the two; the model's is prevalence among its testing types over prevalence among the type with no routine testing.
- **Walker 2012 and Aghaizu 2014** followed young women (Australian primary care, ages 16–25; London students) and reported chlamydia incidence by the new partners a woman reported: none, one, or two or more in about three months (Walker), none or any in a year (Aghaizu). The row is the incidence ratio against women reporting none. A count over a few months says little about a woman's usual rate: most women who report no new partner in three months are not in the least active class. So the model's figure for each group is the mix of activity classes that would report that count (class share × the Poisson chance of the count at the class's rate), each class at its own incidence. The model's women are untested apart from the study's own tests, and the 2006 population stands for both.
- **Survey prevalence** rows compare the model's genital prevalence in the matching activity classes. The Natsal-3 HPV rows are high-risk HPV in urine; the model's figure is either HPV group. The type lists differ a little and urine finds less HPV than a swab, most of all in men. The trichomoniasis rows (NHANES 2013–2016, women aged 14–59) are a nucleic-acid test on urine; its sensitivity in women's urine is about 88%, so the observed levels are if anything a little low, which the ratio between bands largely cancels.
- **EXPLORE** followed HIV-negative MSM in six US cities in 1999–2003, seen every six months. It reports hazard ratios for HIV by male partners in the last six months against none or one (Koblin 2006), one for HSV-2 for six or more against five or fewer (Brown 2006), and the overall incidence of each. Its count includes main partners; the model's bands are one-time partners, as for the other MSM cohorts. The model's figure for the overall rows averages over the cohort's spread of partner counts. Men in long monogamous relationships with an HIV-negative man were left out of the study.
- **HSV-2 by lifetime partners** (Xu 2010, NHANES 2005–08, ages 14–49, people who have had sex). The model's counterpart is one person's own risk added up over 15 years (assumed) with their partners spread evenly over them, at today's prevalence among partners. People's rates are not steady, which is one reason the comparison is rough.
- There are no targets for hepatitis B and none at all for WSW.

Caveats: PrEPX, Health in Men and Walker 2012 are Australian and Natsal-3 and Aghaizu 2014 are British, while the model's populations are calibrated to US surveys. The PrEPX and Health in Men bands are compared at the band's partner count, without the allowance for short recall periods made for the two cohorts of young women. PrEP cohorts, and ExGen and the DoxyPEP trial more so, select for people at high risk in ways partner counts do not capture (ExGen required a recent rectal infection, syphilis or many partners).
''')

code(VALIDATION)

code(r'''
def show(v):
    obs = [f"{r.observed:.3g}" + (f" ({r.obs_low:.3g}–{r.obs_high:.3g})" if np.isfinite(r.obs_low) else "") for r in v.itertuples()]
    mod = ["partner spread not reported" if not np.isfinite(r.model) else f"{r.model:.3g} ({r.model_p05:.3g}–{r.model_p95:.3g})" for r in v.itertuples()]
    who = v.sex.map({"f": "women", "m": "men", "both": "both sexes", "": ""})
    return pd.DataFrame({"cohort": v.cohort_label.values, "measure": v.measure.map(UNIT).values, "role": v.role.values, "infection": v.pathogen.replace({"hpv9v+hpv_other": "HPV, either group", "chlamydia+gonorrhea+syphilis": "chlamydia, gonorrhea or syphilis"}).values,
                         "site": (v.site + np.where(who != "", ", " + who, "")).values, "partners (band)": v.band.values,
                         "observed": obs, "model": mod, "model ÷ observed": [f"{x:.2f}" if np.isfinite(x) else "–" for x in v.ratio]})

display(show(val).set_index(["cohort", "measure", "role", "infection", "site", "partners (band)"]).style.set_caption(
    "Table A4.1. Observed (95% interval where reported) vs modelled (median and 90% interval over draws). "
    "Partner bands are counts over the cohort's recall period (PrEPX and Health in Men: 6 months; surveys: 12 months; Walker 2012: new partners "
    "in 3 months; Aghaizu 2014: in 12 months)."))
''')

md(r'''
## A5. What made the levels fit: inputs, not structure

With the inputs of dataset v0.21 this model was about five times too low for syphilis in PrEP cohorts, and more than a factor of two off for 16 of the 58 test targets. Four structural additions had been tried (below), and none closed the gap. The reason is simple once seen. A cohort's predicted incidence is, roughly,

> (prevalence the model is calibrated to ÷ how long an infection lasts) × (the cohort's exposure relative to the average person) × (share of infections diagnosed).

The network sets only the middle factor, and §A2 already fits it. A misfit that differs by infection and by site therefore comes from the first factor: the calibration targets and durations taken from the dataset. Dataset v0.22 corrected four of them and v0.23 two more, each from a published measurement; v0.30 changed one more by extrapolation. Table A5.1 and Figure A5.1 add them one at a time. Later changes to structure (movement between classes, ongoing partners, the encounters of people who are dating) are in every column of Table A5.1. Dataset v0.32 also replaced the assumed duration of trichomoniasis with one derived from small cohorts; no test involves it.

1. **Syphilis among MSM is calibrated to diagnoses in the population the other MSM targets come from.** Chlamydia, gonorrhea and HIV among MSM are calibrated to NHBS, a venue survey of sexually active men. Syphilis was calibrated to reported primary and secondary cases divided by *all* MSM (about 0.3% a year), a much less active population. NHBS asks about syphilis diagnoses too: 5.2% of men in 2014 and 2.4% in 2008 reported one in the past year. The model now uses those, and calibrates syphilis to new infections a year, not to a prevalence built from an assumed duration. For heterosexual people it still uses reported cases, now multiplied by the 4.2 infections per reported case that CDC's own estimates imply (it was an assumed 1.3).
2. **Durations are the measured ones.** Rectal chlamydia: 0.36 years (ExGen's weekly swabs), not an assumed 1.0. Genital gonorrhea: the clearance times in CDC's incidence estimates (about 46 days in men and 91 in women), not an assumed half-year. Urethral chlamydia in men: CDC's 361 days, where the dataset had a 2.8-year estimate from an evidence synthesis whose range ran to 19 years. Because gonorrhea now clears faster in men than in women, its heterosexual prevalence is taken by sex from the same CDC estimates (0.29% of women, 0.09% of men, where one figure served both); no test target involves it, and the comparison with CDC's incidence (Table A4.1) is what it was chosen to satisfy.
3. **Urethral prevalence among MSM is measured**, in Health in Men and in San Francisco clinics: about 0.5% for gonorrhea and 1.8% for chlamydia, where the dataset assumed 1.5% and 2.5%.
4. **Health in Men is compared with a model calibrated to its own prevalence**, as described above.
5. **The share of infections with symptoms is a share of new infections** (dataset v0.23). The source reports what share of the infections *diagnosed* in two San Francisco clinics had symptoms. People with symptoms come in; a symptomless infection is diagnosed only if a screen finds it before it clears. So diagnoses over-represent infections with symptoms. Allowing for that takes the rectal share from 15% to about 4%. For urethral chlamydia among MSM the same clinics (58% of diagnoses) give about 44% of new infections; the model had 16%, a general-population figure.
6. **Only some routine tests include rectal and throat swabs** (dataset v0.23). The model had every test cover three sites. In a 2017 survey of US MSM, about 30% of men who tested outside PrEP care, and 57% of those in it, had a given site swabbed. At the rectum and throat, each testing type is now a mix of men tested there and men who never are. A cohort's own protocol, and a person's own tests in §1–§3 of the main notebook, still cover every site.
7. **Urethral chlamydia among MSM lasts as long as it does at their other sites** (dataset v0.30). It had the duration CDC uses for men in general (361 days to natural clearance). Two cohorts of MSM say it turns over faster than that allows: in PrEPX, prevalence at enrolment ÷ diagnoses is 0.18 years at the urethra, the same as at the rectum (Table A5.4), and in Health in Men it is 0.12 years (Table A5.3). The model now gives it the duration measured among MSM at the rectum (0.36 years; ExGen took no urine samples). Unlike the six above this is an extrapolation: the only study that has followed urethral chlamydia among MSM had nine infections (Liu 2026), and what shortens it is not known. With it the model matches PrEPX's urethral chlamydia diagnoses (1.02 of observed, 0.52 before; Table A5.1) and about half of Health in Men's (a quarter before), and 1.5 times the chlamydia diagnoses men reported in NHBS 2014 (1.1 before).

**The structural versions** (Table A5.2, Figure A5.2) were re-run with the corrected inputs. Each is a `NetOptions` setting. The model as used has one multiplier per surveyed site and sex, the encounter rules, ongoing partners and movement between activity classes; the other settings are off. The model without each of those additions is at the end of this section (Table A5.5).

- **One multiplier per infection**, instead of one per surveyed site and sex.
- **Sorting by behaviour.** Half of all partnerships form within one's own group: people in quarterly PrEP-style care with each other, everyone else with each other.
- **Venue-survey weighting.** The MSM prevalence surveys sample at venues and probably over-sample men with many partners. Here the survey is matched with classes weighted by (new partners)^0.3 instead of equally.
- **An exposure curve that levels off** (§A2, Table A2.3), at the half-point that best fits PrEPX, in every population.

The model as used passes 52 of the 58. So does one multiplier per infection, which is closer on Health in Men's urethral chlamydia (0.85) and further out on PrEPX's rectal chlamydia (0.46) and urethral gonorrhea (2.3). The curve that levels off passes 51, and it fits the surveys' chlamydia ratios and herpes by lifetime partners much worse (Table A2.3). Sorting passes 51 and venue weighting 48.

In the last column every partner counts in full for HSV-2, HIV and hepatitis B, for heterosexual people and WSW (`caught_once`). A partner can give you these only once, so there is a reason for it, and an earlier version of the model used it. It passes the same number of tests, 52. But it puts the six herpes ratios too high (median 1.8 times the observed ones, against 1.3), and they prefer a γ of 0.52, close to the one the model uses (Table A2.2), to a γ of 1 (log-likelihood −8 against −57, Table A2.1). So the model has one exposure curve for every infection.

**What still does not fit.** Six of the 58 tests are outside a factor of two. They are three problems, not six: urethral chlamydia in Health in Men (three partner bands), rectal gonorrhea in the same cohort (two bands), and herpes in men with one lifetime partner (the same ratio for women is just inside). Some tests that are inside lean one way.

- **Urethral chlamydia in Health in Men** (0.41–0.61 of observed, three of five bands under half; Table A5.3, Figure A5.3). This is the surprising one. Each band's interval reaches the model's, two of them only just, but all five bands are low, so chance does not explain it. Health in Men's own figures leave little room: 0.92% of men had it at baseline and 7.4 per 100 were diagnosed each year, so an infection can have lasted no more than about six weeks on average. In the model it lasts about two months for a man tested yearly, with the shorter duration of dataset v0.30. Nine in ten of those diagnoses were reported by the men between the study's yearly tests: 7.0 per 100 person-years, against 0.83 found by the study's own urine tests. For anal chlamydia the two routes found about the same (2.2 and 2.75). In PrEPX every diagnosis is a laboratory result, and there the model matches the urethral chlamydia diagnoses (1.02 of observed, Table A5.4). So the likeliest explanation is that many of the men's reports were not laboratory-confirmed chlamydia, though nothing found proves it. Table A5.6 at the end of this section tries that and two others: infections that clear by themselves in six weeks, and chlamydia cured by the antibiotics given for gonorrhea.
- **How long urethral chlamydia lasts among MSM has barely been measured.** One study followed nine infections (Liu 2026; see the end of this section). Men in general have been followed in a few small studies (Table A5.6). A study that retested people between screening and treatment (van Liere 2019) found 9% of urine infections gone in a median of ten days, which would mean three to four months, close to the model's value, but the same method gives five months for vaginal infections, which longer follow-up puts at over a year. Men also learn of an infection when a partner tests positive and tells them. That route was tried outside this notebook and does little for urethral chlamydia: the infections a urethral one comes from, at the rectum and throat, are seldom diagnosed, so few men would be told.
- **Rectal gonorrhea in Health in Men** (two of five bands under half, and two more under two thirds). This one is expected. Two thirds of the cohort's anal gonorrhea diagnoses were made between study visits. The model can find an infection only through symptoms (about 4% of rectal infections) or the cohort's yearly test, and gonorrhea has mostly cleared by then. Men also tested elsewhere and were treated as contacts of partners with gonorrhea, and neither is modelled. Halving the cohort's testing interval was tried in an earlier version: rectal gonorrhea fitted and rectal chlamydia then overshot by as much. The two failing bands also rest on few infections, about 5 in men with one partner and 19 in men with 6–10. The paper gives no interval for each band's rate, so the ones here are derived from its hazard ratios.
- **Herpes in people with one lifetime partner** (NHANES 2005–08). This one is expected too, and partly an artefact. They have 0.57 (women) and 0.55 (men) of the prevalence of people with two to four lifetime partners in the model, and 0.29 and 0.23 in the survey: 2.0 and 2.4 times the survey's ratio, so the men's is outside a factor of two and the women's just inside. The other four are within about a third (0.98–1.3). The model's figure assumes 15 years of sex at a steady rate and today's prevalence among partners. One partner in 15 years is far less than one a year, and there the exposure curve, (new partners)^γ, counts more than the partners there were: one partner counts as about 3 and three as about 6, so the two groups come out too alike. Someone with one lifetime partner is also mostly someone in one couple, often with a partner who has had nobody else, and the model has no such couples: their one partner is drawn from everyone. The level is 0.64–0.90 of the survey's for people with two or more lifetime partners (Table A4.1).
- **EXPLORE** is inside a factor of two on all six rows and low on the level: 0.56 of the observed HIV incidence and 0.67 of the HSV-2 incidence. The model's 2006 population stands for 1999–2003, when fewer people with HIV were suppressed, and the cohort recruited men who had had anal sex with a man in the past year. The HIV hazard ratios are low too (0.61 for the top two bands), and the HSV-2 one high (1.3).
- **HPV ratios among men in Natsal-3** (1.6–1.8 times observed: inside a factor of two, and on the high side). The survey measured men's HPV in urine, which finds little of it, and found nearly the same prevalence in every partner band (8–11%); the model's rises from 21% to 47% (Table A4.1).
- **Tested against untested men** (NHBS 2017; all four within a factor of two, all four on the same side). In the model, men who test carry 1.1–1.3 times the rectal and throat infection of men who do not, because testing goes with having more partners and most tests do not sample those sites. The survey found slightly less in tested men (0.71–0.96, each interval including 1). With every test covering every site the model came closer to this ratio and gave 1.6 times the survey's diagnoses; with measured swab coverage it overshoots the ratio and gives 1.1 times the gonorrhea diagnoses and, since urethral chlamydia was shortened, 1.5 times the chlamydia diagnoses (Table A5.1). Both cannot be right at once in this model, so something about who tests is wrong: probably testing is less concentrated among the most active men than the assumed behaviour shares make it.
- **ExGen rectal gonorrhea** (1.91) rests on 20 infections, and the cohort's partner counts are two-month counts multiplied by six, which overstates distinct partners in a year.
- **The two cohorts of young women** (0.63–1.3 of the observed incidence ratios) are inside a factor of two with wide intervals on both sides: 47 and 42 infections.
- **CDC's chlamydia estimate for women** (0.68; a consistency check, not a test). CDC's model has chlamydia lasting 398 days in women and this one 1.35 years, so the same prevalence implies fewer new infections here.
- **CDC's trichomoniasis estimates** (0.90 for women, 1.5 for men; also a consistency check). This model has the infection lasting about 45 days in men where CDC has 52, so the same prevalence implies more new infections here.

The shorter testing interval for Health in Men, above, was not adopted, because no measurement supports it. The rectal duration for urethral chlamydia among MSM was first set aside for the same reason and then adopted (item 7): the one direct measurement since, of nine infections, is too small to confirm or replace it, and it was chosen knowing which tests it would move.
''')

code(r'''
V_DRAWS = min(N_DRAWS, 1000)

def against_tests(variants, table_no, caption):
    """Median model ÷ observed for each group of test targets under several versions of the model,
    given as {name: (dataset, NetOptions arguments)}. Returns the numbers and the within-2× counts."""
    vv = []
    made = solved((Network(data, NetOptions(n_draws=V_DRAWS, **kw)) for data, kw in variants.values()), cohort_populations, at_a_time=2)
    for vname, n3 in zip(variants, made):
        t = pd.concat([n3.solve(net["cohorts"][name]["system"], net["cohorts"][name]["era"]).validate(name) for name in STANDING], ignore_index=True)
        t = t[np.isfinite(t.model) & (t.observed > 0) & (role_of(t) == "test")]
        vv.append(t.assign(variant=vname, ratio=t.model / t.observed))
    vv = pd.concat(vv, ignore_index=True)
    vv["group"] = vv.cohort.map(lambda c: net["cohorts"][c]["label"].split(":")[0].split(",")[0]) + ": " + vv.pathogen.map(lambda k: "HPV" if "hpv" in k else k) \
        + np.where(vv.site.isin(["any", "genital"]), "", ", " + vv.site) + np.where(vv.measure.isin(["prevalence_ratio", "lifetime_prevalence_ratio", "incidence_ratio"]), ", ratio between partner bands", "")
    num = vv.groupby(["group", "variant"], sort=False).ratio.median().unstack("variant")[list(variants)]
    total = vv.groupby("variant").ratio.agg(lambda r: f"{int(((r > 0.5) & (r < 2)).sum())} of {len(r)}")[list(variants)]
    out = pd.concat([num.map(lambda x: f"{x:.2f}"), pd.DataFrame([total.values], index=["test targets within 2× of observed"], columns=list(variants))])
    display(out.style.set_caption(f"Table {table_no}. {caption} Median model ÷ observed for each group of test targets ({V_DRAWS} draws each); 1 is a perfect match."))
    return num, total

def variants_figure(num, total, title):
    fig, ax = plt.subplots(figsize=(10.5, 0.44 * len(num) + 0.22 * len(num.columns) + 1.2))
    col = dict(zip(num.columns, SLOTS))
    ci_rows(ax, [(g, [([num.loc[g, v]], col[v], False) for v in num.columns]) for g in num.index], band=(0.5, 2))
    ax.set_xlabel("median model ÷ observed for the group (log scale; grey band: within 2×)")
    dot_legend([(f"{v} ({total[v]} within 2×)", col[v], False) for v in num.columns], ax=ax, loc="upper center", bbox_to_anchor=(0.4, -0.05), fontsize=8.5)
    for i in range(0, len(num), 2):
        ax.axhspan(i - 0.5, i + 0.5, color=MUTED, alpha=0.07, lw=0, zorder=0)
    ax.set_ylim(-0.5, len(num) - 0.5); ax.set_title(title, loc="left")
    plt.tight_layout(); plt.show()

# The inputs as they were in dataset v0.21, to be restored one group at a time (Dataset.with_rows leaves the files alone)
row = lambda lo, mode, hi, **more: dict(low=lo, mode=mode, high=hi, **more)
MSM_URETHRA = "vaginal_receptive;anal_receptive;fellatio_giving"       # the acts whose source is the partner's urethra
# reported P&S cases per 100,000 of all MSM; with 2.6 infections per case the new formula gives the v0.21 prevalence
# (v0.21: cases × 1.3 × the whole untreated duration, about twice the time untreated once symptoms are allowed for)
OLD_SYPHILIS = [({"param_id": "syphilis_diagnosis_rate_per_100k", "population": "msm", "era": era}, row(*v))
                for era, v in {"1996": (3, 10, 30), "2006": (90, 140, 200), "2016": (250, 330, 420), "2026": (200, 320, 450)}.items()] \
    + [({"param_id": "syphilis_infections_per_diagnosis"}, row(2.0, 2.6, 4.0))]
D = {"param_id": "untreated_duration_years"}
OLD_DURATIONS = [({**D, "pathogen": "chlamydia", "act": "anal_receptive;fellatio_giving;cunnilingus_giving"}, row(0.3, 1.0, 2.0)),
                 ({**D, "pathogen": "chlamydia", "host": "m"}, row(0.87, 2.84, 18.79, dist="inverse_gamma")),
                 ({**D, "pathogen": "gonorrhea", "act": "vaginal_insertive;anal_insertive;fellatio_receiving"}, row(0.17, 0.5, 1.0)),
                 ({**D, "pathogen": "gonorrhea", "act": "vaginal_receptive;cunnilingus_receiving"}, row(0.17, 0.5, 1.0))]
OLD_URETHRAL = [({"param_id": "prevalence", "population": "msm", "pathogen": k, "era": era, "act": MSM_URETHRA}, row(*v))
                for (k, era), v in {("chlamydia", "1996"): (0.0036, 0.015, 0.042), ("chlamydia", "2006"): (0.0045, 0.01875, 0.0525),
                                    ("chlamydia", "2016"): (0.01, 0.025, 0.05), ("chlamydia", "2026"): (0.0054, 0.0225, 0.063),
                                    ("gonorrhea", "1996"): (0.0018, 0.009, 0.0336), ("gonorrhea", "2006"): (0.00225, 0.01125, 0.042),
                                    ("gonorrhea", "2016"): (0.005, 0.015, 0.04), ("gonorrhea", "2026"): (0.0027, 0.0135, 0.0504)}.items()]
# the two corrections of dataset v0.23: the share with symptoms as it was (clinic diagnoses taken as new infections; MSM
# urethral chlamydia at the general-population value), and every routine test covering every site
OLD_SYMPTOMS = [({"param_id": "p_symptomatic", "pathogen": "chlamydia", "population": "msm"}, row(0.082, 0.158, 0.262)),
                ({"param_id": "p_symptomatic", "pathogen": "chlamydia;gonorrhea", "act": "anal_receptive"}, row(0.08, 0.15, 0.25))]
v22 = dict(partial_swabs=False)
# the correction of dataset v0.30: urethral chlamydia among MSM lasting as long as in other men (OLD_DURATIONS sets
# every men's chlamydia row, this one included, so the first two versions do not need it)
OLD_MSM_URETHRAL_DURATION = [({**D, "pathogen": "chlamydia", "population": "msm"}, row(0.85, 1.0, 2.84))]
v29 = OLD_MSM_URETHRAL_DURATION
INPUTS = {"inputs as in dataset v0.21": (ds.with_rows(OLD_SYPHILIS + OLD_DURATIONS + OLD_URETHRAL + OLD_SYMPTOMS), dict(incidence_targets=False, local_calibration=False, **v22)),
          "+ syphilis from NHBS diagnoses": (ds.with_rows(OLD_DURATIONS + OLD_URETHRAL + OLD_SYMPTOMS), dict(local_calibration=False, **v22)),
          "+ measured durations": (ds.with_rows(OLD_URETHRAL + OLD_SYMPTOMS + v29), dict(local_calibration=False, **v22)),
          "+ measured urethral prevalence, MSM": (ds.with_rows(OLD_SYMPTOMS + v29), dict(local_calibration=False, **v22)),
          "+ Health in Men's own prevalence (dataset v0.22)": (ds.with_rows(OLD_SYMPTOMS + v29), v22),
          "+ share with symptoms among new infections": (ds.with_rows(v29), v22),
          "+ swabs at only some tests (dataset v0.23)": (ds.with_rows(v29), dict()),
          "+ MSM urethral chlamydia as short as at other sites (the model as used)": (ds, dict())}
t53, total53 = against_tests(INPUTS, "A5.1", "The input corrections of datasets v0.22, v0.23 and v0.30, added one at a time from left to right.")
variants_figure(t53, total53, "Figure A5.1. The input corrections against the test targets (Table A5.1)")

best_h = float(sat.index[1:][np.argmax(sat[PREPX].values[1:])].split(" at ")[1].split()[0])
STRUCTURE = {"one multiplier per infection": (ds, dict(calibrate="total")),
             "one per surveyed site and sex (the model as used)": (ds, dict()),
             "… and sorting by behaviour (0.5)": (ds, dict(sorting=0.5)),
             "… and venue-survey weighting (0.3)": (ds, dict(survey_elasticity=0.3)),
             f"… and an exposure curve levelling off (half at {best_h:g})": (ds, dict(saturation=best_h)),
             "… but every partner counting in full for HSV-2, HIV and hepatitis B": (ds, dict(caught_once=True))}
t54, total54 = against_tests(STRUCTURE, "A5.2", "Structural versions of the model, all with the corrected inputs.")
variants_figure(t54, total54, "Figure A5.2. Structural versions of the model against the test targets (Table A5.2)")

# What Health in Men's own figures imply about how long an infection lasts there
him_t = val[val.cohort == "him"]
him_eq = nw.solve("msm", "2006", local="him")
rows = []
for r in him_t[him_t.measure == "local_prevalence_pct"].itertuples():
    inc = him_t[(him_t.measure == "incidence_per_100py") & (him_t.band == "all") & (him_t.pathogen == r.pathogen) & (him_t.site == r.site)].observed.iloc[0]
    bands = him_t[(him_t.measure == "incidence_per_100py") & (him_t.band != "all") & (him_t.pathogen == r.pathogen) & (him_t.site == r.site) & (him_t.observed > 0)]
    rows.append({"infection": PATHOGEN_LABELS[r.pathogen], "site": r.site, "prevalence at baseline, %": r.observed, "diagnoses per 100 person-years": inc,
                 "prevalence ÷ diagnoses, years (the longest an infection can last on average)": r.observed / inc,
                 "model: years an infection lasts, tested yearly": mi(nw.duration_years(r.pathogen, "msm", "men", r.site, "2006", 365)),
                 "model ÷ observed incidence (range over partner bands)": f"{(bands.model / bands.observed).min():.2f}–{(bands.model / bands.observed).max():.2f}"})
display(pd.DataFrame(rows).set_index(["infection", "site"]).style.format(precision=2).set_caption(
    "Table A5.3. Health in Men: what its own prevalence and incidence imply. Prevalence = new infections × duration, and diagnoses cannot exceed "
    "new infections, so prevalence ÷ diagnoses is an upper limit on the average duration. Where the model's duration is above that limit, "
    "a model calibrated to the cohort's prevalence must give too few diagnoses (urethral chlamydia)."))

# The same arithmetic for PrEPX: prevalence on the day of enrolment against diagnoses during the study
px = val[val.cohort == "prepx"]
rows = []
for r in px[px.measure == "enrolment_prevalence_pct"].itertuples():
    inc = px[(px.measure == "incidence_per_100py") & (px.band == "all") & (px.pathogen == r.pathogen) & (px.site == r.site)].iloc[0]
    dur = lambda interval: mi(nw.duration_years(r.pathogen, "msm", "men", r.site, "2016", interval))
    rows.append({"infection": PATHOGEN_LABELS[r.pathogen], "site": r.site, "prevalence at enrolment, %": r.observed, "diagnoses per 100 person-years in the study": inc.observed,
                 "prevalence ÷ diagnoses, years": r.observed / inc.observed,
                 "model: years an infection lasts, never tested there": dur(None), "tested yearly": dur(365), "tested quarterly": dur(91),
                 "model ÷ observed diagnoses": f"{inc.model / inc.observed:.2f}"})
display(pd.DataFrame(rows).set_index(["infection", "site"]).style.format(precision=2).set_caption(
    "Table A5.4. PrEPX: prevalence at enrolment ÷ diagnoses during the study. If men were acquiring infections at the same rate before they "
    "enrolled, this is roughly how long an infection had lasted under the testing they had before (an upper limit, as in Table A5.3). "
    "The model's durations are for a man whose tests always sample the site."))
''')

code(r'''
# Figure A5.3: how long an infection can have lasted, from each cohort's own figures, against the model's duration (Tables A5.3, A5.4)
dur_rows = []
for cohort, era, prev_measure, label in [("him", "2006", "local_prevalence_pct", "Health in Men"), ("prepx", "2016", "enrolment_prevalence_pct", "PrEPX")]:
    t = val[val.cohort == cohort]
    for r in t[t.measure == prev_measure].itertuples():
        inc = t[(t.measure == "incidence_per_100py") & (t.band == "all") & (t.pathogen == r.pathogen) & (t.site == r.site)].observed.iloc[0]
        dur_rows.append((f"{label}: {PATHOGEN_LABELS[r.pathogen].lower()}, {r.site}", r.observed / inc,
                         nw.duration_years(r.pathogen, "msm", "men", r.site, era, 365), nw.duration_years(r.pathogen, "msm", "men", r.site, era, 91)))
fig, ax = plt.subplots(figsize=(9.5, 0.42 * len(dur_rows) + 1.6))
ci_rows(ax, [(label, [(yearly, SLOTS[0], False), (quarterly, SLOTS[1], False)]) for label, _, yearly, quarterly in dur_rows], ref=None)
for y, (_, implied, _, _) in zip(range(len(dur_rows))[::-1], dur_rows):
    ax.plot(implied, y, "D", ms=7, color=INK, zorder=4)
ax.set_xlabel("years an infection lasts (log scale)")
h = [plt.Line2D([], [], color=INK, marker="D", ms=7, lw=0, label="cohort: prevalence ÷ diagnoses a year (the longest an infection can last on average)"),
     plt.Line2D([], [], color=SLOTS[0], marker="o", ms=7, lw=2, mfc=SLOTS[0], mec=SLOTS[0], label="model, tested yearly (median and 90% interval)"),
     plt.Line2D([], [], color=SLOTS[1], marker="o", ms=7, lw=2, mfc=SLOTS[1], mec=SLOTS[1], label="model, tested quarterly")]
ax.legend(handles=h, frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.4, -0.22), ncol=1)
ax.set_title("Figure A5.3. How long infections last: what two cohorts' own figures allow, against the model", loc="left")
plt.tight_layout(); plt.show()
''')

md(r'''
**The three additions against the tests** (Table A5.5, Figure A5.4). The versions of Table A2.4, each at the γ that best fits its own population's gradient data, against the same 58 tests. The model as used passes 52, the model without ongoing partners 53, the one with none of the three additions 51, the one with established partners alongside new ones 50, the one with standard new partnerships 49, and the model in which nobody changes class 47. Health in Men's urethral chlamydia and rectal gonorrhea sit at about half of observed in every version (medians 0.47–0.51 and 0.47–0.53), so the count turns partly on which of their bands fall just inside a factor of two. Beyond those the versions trade rows near the line: the London cohort's incidence ratio is 0.63 in the model as used and 0.46 with none of the three, ExGen's rectal gonorrhea is 1.9 against 2.1 without ongoing partners, and the DoxyPEP trial's gonorrhea is 0.72 against 0.48 with standard new partnerships. Without ongoing partners EXPLORE fits better on HIV (0.89 of the observed hazard ratios against 0.62). Differences of one to five tests in 58 are weak grounds for choosing between these versions. Ongoing partners do not help on this count, for MSM or for heterosexual people.
''')

code(r'''
# The model as used and the versions of §A2 without each addition, each at the γ that best fits its own population's data
ADDITIONS = {"the model as used": (ds, dict()),
             **{f"{name} (γ: MSM {best_g[name]['msm']:g}, heterosexual {best_g[name]['het']:g})": (ds, dict(elasticity=dict(best_g[name]), **kw))
                for name, kw in list(MECHANISMS.items())[1:]}}
t55, total55 = against_tests(ADDITIONS, "A5.5", "The versions of Table A2.4, each at the γ that best fits "
                             "its population's gradient data.")
variants_figure(t55, total55, "Figure A5.4. The model with and without its three additions against the test targets (Table A5.5)")
''')

md(r'''
**Three explanations for Health in Men's urethral chlamydia** (Table A5.6). The model gives about half of it, and more testing cannot close the gap: if every infection in the model were found, the three lowest bands would still be a quarter to a third short. Each row below changes one thing.

- **Infections that clear by themselves in about six weeks** would bring all five bands within about a quarter of observed. Two things count against it. Where every diagnosis is a laboratory result, in PrEPX, the model would go from level with the observed rate to nearly twice it. And untreated men have been followed: 7 of 21 had cleared the infection after four weeks (Paavonen 1980), but 8 of 9 found by screening still had it after six months (van den Brule 2002; both as tabulated by Lewis 2017). If all infections cleared in six weeks on average, about one in a hundred would last that long. A third or so clearing quickly and the rest lasting for months fits those studies better. Lewis 2017 does not say whether any of these men had sex with men.
- **The one study of men who have sex with men** points between the two (Liu 2026, two Chinese cities, weekly tests for 12 weeks). It followed nine urethral infections without symptoms, and seven cleared: about 32 days each, with an interval of 17 to 79 days. But it counted one positive test as an infection and one negative test as clearance. Counted that way rectal chlamydia lasted about 50 days, where ExGen, which asked for two tests in a row, gives the 0.36 years the model uses. Scaling the urethra by the same factor gives about 12 weeks (5 to 25), the third row of the table. That would bring every band inside a factor of two and PrEPX to 1.5 times observed. Nine infections cannot tell 12 weeks from the model's 19, so the model keeps its value.
- **Chlamydia cured by the antibiotics given for gonorrhea** is real but too small. In an Edinburgh clinic 12% of men who have sex with men and had gonorrhea also had chlamydia in the urethra (McMillan 2005), and in an Adelaide one 13% (Khaw 2012). Applied to this cohort's urethral gonorrhea that is less than one infection per 100 men a year, even if each is counted as a chlamydia diagnosis. An infection treated without being noticed would not be in the men's reports at all.
- **Treatment reported as a diagnosis** could be large enough. Men treated for urethritis of unknown cause are given a drug that also treats chlamydia. For gonorrhea the practice varied: the Adelaide clinic gave chlamydia treatment to heterosexual men with presumed gonorrhea but, until mid-2011, not to men who have sex with men, and says other Australian centres differed (Khaw 2012). What Sydney clinics did is not known. If every man with urethral gonorrhea had also reported chlamydia, four of the five bands would be within a fifth of observed. The band with one partner would not move, because nobody in it had urethral gonorrhea. That is an upper limit, not an estimate.

That the men reported chlamydia they did not have still has the most support, though less through gonorrhea than through urethritis. Urethral chlamydia was 3.2 times as common as rectal in what the men reported, and 0.3 times as common in the study's own tests (Table 1 of the paper), against 0.35 in PrEPX. In Liu 2026 it was 0.2 times as common (20 and 104 new infections per 100 person-years). In Melbourne fewer than a third of men with urethritis not caused by gonorrhea had chlamydia, and men who have sex with men were the less likely to (Rane 2014, doi 10.1128/JCM.00899-14). None of this is proof: three papers from Health in Men were read, and none says whether the men's reports were checked against a clinic's records. The model is left as it is.
''')

code(r'''
# What would close the gap in Health in Men's urethral chlamydia, and what each explanation does to PrEPX, where diagnoses are laboratory results
URETHRAL_CT = {"param_id": "untreated_duration_years", "pathogen": "chlamydia", "population": "msm"}
clears = lambda weeks: ds.with_rows([(URETHRAL_CT, row(*(weeks * f / 52.18 for f in (0.7, 1.0, 1.3))))])
COINFECTED = 0.12        # share of MSM with gonorrhea who had urethral chlamydia too (McMillan 2005: 32 of 268)

def urethral_rates(data):
    """(diagnoses, all infections) per 100 person-years and draw: {"him": one row per partner band, "prepx": the whole cohort}, and the untreated duration"""
    n6, out = Network(data, NetOptions(n_draws=V_DRAWS)), {}
    for cohort, kw in (("him", dict(local="him")), ("prepx", {})):
        c = net["cohorts"][cohort]
        eq6 = n6.solve(c["system"], c["era"], **kw)
        def rates(partners):
            p = eq6.person("chlamydia", "men", partners, c["behaviour"], interval=c["testing_interval_days"], conversation=False,
                           test_era=c.get("test_era"), ongoing="population")
            i = p["sites"].index("urethral")
            return 100 * np.stack([p["diagnosed"][i], p["incidence"][i]])
        if cohort == "him":
            out[cohort] = np.stack([rates(eq6._band_partners(t)) for t in HIM_CT])                     # (band, diagnosed or all, draw)
        else:
            bands = [(eq6._band_partners(t), float(t["value"]) / 100) for t in ds.targets if t["cohort"] == cohort and t["measure"] == "cohort_share"]
            out[cohort] = sum(w * rates(n) for n, w in bands)
    return out, n6.natural_history("chlamydia", "msm", "men", "urethral", "2006")[0] / 365.0

him_rows = lambda k: [t for t in ds.targets if t["cohort"] == "him" and t["measure"] == "incidence_per_100py" and t["pathogen"] == k
                      and t["site"] == "urethral" and t["partners_low"] != ""]
HIM_CT = him_rows("chlamydia")
HIM_NG = np.array([float(t["value"]) for t in him_rows("gonorrhea")])
obs_him = np.array([float(t["value"]) for t in HIM_CT])
PX = {k: next(float(t["value"]) for t in ds.targets if t["cohort"] == "prepx" and t["measure"] == "incidence_per_100py" and t["pathogen"] == k
              and t["site"] == "urethral" and t["partners_low"] == "") for k in ("chlamydia", "gonorrhea")}
used6, dur6 = urethral_rates(ds)
lasting = lambda d, years: f"{np.median(np.exp(-years / d)):.0%}"
rows = []
def explain(name, him_, prepx_, d):
    rows.append({"": name, **{f"{t['partners_low']}{'–' + str(t['partners_high']) if t['partners_high'] not in ('', t['partners_low']) else '' if t['partners_high'] else '+'}": f"{v:.2f}"
                              for t, v in zip(HIM_CT, np.median(him_, axis=1) / obs_him)},
                 "PrEPX, laboratory diagnoses": "–" if prepx_ is None else f"{np.median(prepx_) / PX['chlamydia']:.2f}",
                 "untreated men still infected after 4 weeks": lasting(d, 4 / 52.18), "after 6 months": lasting(d, 0.5)})
explain("the model as used", used6["him"][:, 0], used6["prepx"][0], dur6)
explain("every infection is found", used6["him"][:, 1], used6["prepx"][1], dur6)
for weeks in (12, 6):
    r6, d6 = urethral_rates(clears(weeks))
    explain(f"infections clear by themselves in {weeks} weeks on average", r6["him"][:, 0], r6["prepx"][0], d6)
explain("chlamydia found in 12% of men treated for urethral gonorrhea", used6["him"][:, 0] + COINFECTED * HIM_NG[:, None], used6["prepx"][0] + COINFECTED * PX["gonorrhea"], dur6)
explain("every man with urethral gonorrhea reports chlamydia too (upper limit)", used6["him"][:, 0] + HIM_NG[:, None], None, dur6)
display(pd.DataFrame(rows).set_index("").style.set_caption(
    f"Table A5.6. Urethral chlamydia, model ÷ observed diagnoses, under three explanations for the gap in Health in Men ({V_DRAWS} draws). Columns 1 to 51+: "
    "Health in Men, by casual partners in six months. The last two columns are what each row says about untreated infections; observed: 14 of 21 men "
    "still infected after 4 weeks, and 8 of 9 after 6 months (Lewis 2017, Table 1)."))
''')

md(r'''
## A6. What drives the answers

Rank correlation between each sampled input and eight outputs, over the parameter draws. A large value means the output's uncertainty comes mostly from that input. Grade-X inputs near the top are research priorities, not findings.
''')

code(r'''
m = eqs[("msm", ERA)]; h = eqs[("het", ERA)]; w = eqs[("wsw", ERA)]
outputs = {
    "MSM: expected infections except HPV at 5 partners (quarterly testing, no condoms)": m.annual_risk("men", 5, "quarterly", **YOU["msm"])["infections_ex_hpv"],
    "MSM: risk at 20 partners ÷ risk at 2": m.annual_risk("men", 20, "quarterly", **YOU["msm"])["infections_ex_hpv"] / m.annual_risk("men", 2, "quarterly", **YOU["msm"])["infections_ex_hpv"],
    "MSM: partners with 50+ partners ÷ partners with 0–1": m.annual_risk("men", 5, "quarterly", partner_class="p50plus")["infections_ex_hpv"] / m.annual_risk("men", 5, "quarterly", partner_class="p0_1")["infections_ex_hpv"],
    "MSM: QALYs lost at 5 partners (no routine testing, no PrEP)": m.annual_risk("men", 5, "unscreened", **YOU["msm"])["qaly"],
    "Women: expected infections except HPV at 5 partners (no routine testing)": h.annual_risk("women", 5, "unscreened")["infections_ex_hpv"],
    "Women: QALYs lost at 5 partners (no routine testing)": h.annual_risk("women", 5, "unscreened")["qaly"],
    "WSW: expected infections except HPV at 5 partners (no routine testing)": w.annual_risk("women", 5, "unscreened")["infections_ex_hpv"],
    "WSW: QALYs lost at 5 partners (no routine testing)": w.annual_risk("women", 5, "unscreened")["qaly"],
}
tables = []
fig, axes = plt.subplots(4, 2, figsize=(15, 15.3))
for ax, (name, out) in zip(axes.flat, outputs.items()):
    sens = analysis.sensitivity(nw, out, top=7)
    tables.append(sens.assign(output=name)[["output", "input", "quality", "basis", "rho"]])
    plots.tornado(ax, sens, title="\n".join(textwrap.wrap(name, 60)))
    ax.set_xlim(-1, 1); ax.title.set_fontsize(10)
fig.suptitle(f"Figure A6.1. The inputs that drive eight outputs, {ERA}: rank correlation over draws; [grade] before each input (X = assumption)", x=0.01, ha="left")
plt.tight_layout(); plt.show()
display(pd.concat(tables).set_index(["output", "input"]).style.format({"rho": "{:+.2f}"}).set_caption(
    f"Table A6.1. The seven inputs with the largest rank correlation (rho) with each output, {ERA}. Quality: A–C evidence grades, X = assumption."))
''')

md(r'''
## A7. Agent-based check

A simulation of individual people (`lib/safer/abm.py`). It covers the curable infections only, is not calibrated separately and produces no headline numbers. It scales the partnership rate by a single multiplier, and it has standard new partnerships (a median of three encounters) and no ongoing partners. So it is run against that version of the solved model: one κ per infection, and none of the three additions of §A2. It checks the solver's maths and what happens when partnerships take time; it says nothing about the encounter rules, the ongoing-partner term or movement between activity classes. It takes one parameter draw from that solved model, with the same types, mixing, exposure rates, κ, per-encounter transmission and natural history, and plays it forward week by week.

**First, the maths (Table A7.1).** Far from the epidemic threshold, the simulation should reproduce the solved prevalence. The check uses γ = 1, no calibration and an untreated duration of one year for every infection. That setting is chosen only to put gonorrhea far from the threshold: it is then several times as common as it really is. This also tests two shortcuts in the equilibrium: body sites within a person are independent, and a partner's infected sites combine independently.

**Then, structure (Table A7.2).** At the calibrated values, three variants:

- **As the model assumes:** all of a partnership's encounters at one instant; each site treated on its own.
- **Encounters a week apart:** partnerships now last for weeks, overlap with others, and a partner can be infected or cured partway through.
- **Whole-person treatment:** a diagnosis at one site clears every site, as in real care.

Calibrated prevalence sits close to the threshold where an infection can only just sustain itself, so prevalence at fixed inputs swings widely with small changes (the table gives the steepness). The fair comparison is therefore at equal population prevalence: for each variant, the factor on κ that restores the model's prevalence, and then whether the pattern of prevalence across activity classes still matches the model's.
''')

code(r'''
t0 = time.time()
# the simulations run in parallel, one per process (abm.run_parallel); each seeds its own random
# stream, so the results are the same as running them in turn
far = Network(ds, NetOptions(n_draws=8, elasticity=1.0, calibrate=False, overrides={"untreated_duration_years": 1.0}, **EARLIER))
FAR = [("msm", "gonorrhea"), ("het", "gonorrhea")]
far_calls = [(simulate, (far.solve(system, ERA), k, 0, AbmOptions(population=int(20000 * ABM_SCALE), years=20, burn_in=8, dt_days=3.5)), {}) for system, k in FAR]

# the simulation scales partnership rates by one multiplier and has only standard new partnerships, so it checks that version of the model
eq, k = Network(ds, NetOptions(n_draws=N_DRAWS, calibrate="total", **EARLIER)).solve("msm", ERA), "gonorrhea"
d = int(np.argsort(eq.kappa[k])[len(eq.kappa[k]) // 2])          # the draw with the median κ
base = dict(population=int(30000 * ABM_SCALE), years=40, burn_in=15)
VARIANTS = [("as the model assumes", AbmOptions(**base)),
            ("encounters a week apart", AbmOptions(**base, spacing_days=7)),
            ("whole-person treatment", AbmOptions(**base, treat_all_sites=True))]
# the re-fits go first: each is a chain of simulations, the longest path through this cell
calls = [(refit, (eq, k, d, opt), {}) for _, opt in VARIANTS] + far_calls + [(simulate, (eq, k, d, opt), {}) for _, opt in VARIANTS]
results = run_parallel(calls)
refit_res, far_res, same_res = results[:len(VARIANTS)], results[len(VARIANTS):len(VARIANTS) + len(FAR)], results[len(VARIANTS) + len(FAR):]

rows = []
for (system, k_far), r in zip(FAR, far_res):
    for row in r[r.cls == "all"].itertuples():
        rows.append({"system": net["systems"][system]["label"], "infection": PATHOGEN_LABELS[k_far], "who": SIDE[(system, row.side)], "site": row.site,
                     "solved": f"{row.equilibrium:.2%}", "simulated": f"{row.simulated:.2%}", "simulated ÷ solved": row.simulated / row.equilibrium})
display(pd.DataFrame(rows).set_index(["system", "infection", "who", "site"]).style.format({"simulated ÷ solved": "{:.2f}"}).set_caption(
    "Table A7.1. Verification far from threshold (γ = 1, κ = 1, every infection lasting a year if untreated, one parameter draw): population prevalence, solved vs simulated "
    "(20,000 people per side, 12 years after an 8-year run-in)."))

rows = []
for (label, opt), same, (factor, r, slope) in zip(VARIANTS, same_res, refit_res):
    tot = same[same.cls == "all"]
    rtot = r[r.cls == "all"]
    pop = rtot.simulated.sum() / rtot.equilibrium.sum()
    g = r[r.cls != "all"].groupby("cls", sort=False)[["simulated", "equilibrium"]].sum()
    rows.append({"variant": label, "prevalence at the model's inputs ÷ model": tot.simulated.sum() / tot.equilibrium.sum(),
                 "factor on κ that restores it": factor, "% change in prevalence per 1% change in κ": slope,
                 **{f"class {CLASS['msm'][c]}": g.simulated[c] / g.equilibrium[c] / pop for c in eq.st.classes}})
t102 = pd.DataFrame(rows).set_index("variant")
display(t102.style.format({c: "{:.0f}" if c.startswith("%") else "{:.2f}" for c in t102.columns}).set_caption(
    f"Table A7.2. Gonorrhea among MSM, {ERA}, at the draw with the median κ (30,000 people, 25 years after a 15-year run-in). "
    "Column 1: simulated ÷ solved population prevalence with the model's inputs unchanged. Column 2: the factor on κ that brings the simulation "
    "back to the model's prevalence. Column 3: how steeply simulated prevalence responds to κ. Class columns: after that re-fit, each class's "
    "prevalence relative to the model's, divided by the same ratio for the whole population. Values near 1 mean the pattern across partner counts survives."))

fig, ax = plt.subplots(figsize=(8, 4.2))
cls_cols = [c for c in t102.columns if c.startswith("class ")]
for (label, row), color in zip(t102.iterrows(), SLOTS):
    ax.plot(range(len(cls_cols)), row[cls_cols].values, marker="o", ms=7, color=color, label=label)
ax.axhline(1, color=MUTED, lw=1, zorder=1)
ax.set_xticks(range(len(cls_cols)), [c.removeprefix("class ") for c in cls_cols])
ax.set_xlabel("activity class (new partners a year)"); ax.set_ylabel("simulated ÷ model, relative to the population")
lo_, hi_ = ax.get_ylim(); ax.set_ylim(min(lo_, 0.8), max(hi_, 1.2)); ax.legend(frameon=False, fontsize=8.5, loc="upper left")
ax.set_title("Figure A7.1. Prevalence by activity class after re-fitting κ,\nrelative to the model's pattern (Table A7.2, class columns)", loc="left")
plt.tight_layout(); plt.show()
print(f"simulations: {time.time() - t0:.0f} s")
''')

md(r'''
## A8. A test on cohorts the model had not seen

Nearly every correction to this model's inputs was chosen after seeing which of the tests in §A4 failed, so its score there flatters it. This section is the answer to that: studies that played no part in building the model, compared with the model as it stood before any of them was read. The rules were written before the comparison and are in [docs/fair_test.md](docs/fair_test.md), with the search, every candidate and the reason each was kept or left out. In short: studies were chosen by their design and not by what they found, every row of an included study is reported, and nothing in the model changes while the test is run. One input was refitted after the test was reported (the end of this section). The tables and the figure's filled markers keep the model as it was frozen, which is today's model with that input put back.

Six studies met the criteria, in two batches (Table A8.1). The second batch was supplied after the first had been reported, and how each of its studies would be compared was written down before it was run.

- **Natsal-2** (Britain, 1999–2001): chlamydia in urine by partners in the past year, in women and in men. The two later surveys' chlamydia ratios set the heterosexual γ at the time, so this is the least independent of the six.
- **NHANES 2003–06**, women, and **NHANES 2013–14**, men: high-risk HPV by partners in the past year. The surveys' type lists differ from the model's, so the levels are context and the ratios between partner bands are the test.
- **AMPrEP** (Amsterdam, 2015–18): 367 people starting PrEP, tested at three body sites every three months. It is not a United States cohort, so by the rules the model's whole population is calibrated to the prevalence the cohort found at enrolment, as for Health in Men. Before the comparison this was noted as a poor design for people starting PrEP: they are the most active men, their prevalence is above their community's, and the model should come out too high. The same rates against the model calibrated to United States surveys are shown beside it and not scored.
- **InvolveMENt** (Atlanta, 2010–14; second batch): 562 HIV-negative black and white MSM recruited at venues, not on PrEP, tested at study visits three to six months apart. It is a United States cohort, so the model's own calibration applies. Four rates: HIV, urethral and rectal chlamydia, and rectal gonorrhea. Half the cohort is Black by design; the model has no race, so the two groups are pooled.
- **The Chlamydia Recall Study** (England, 2002–05; second batch): women aged 16–24 from clinics, chlamydia by new partners in six months, compared the way the two cohorts of young women in §A4 are. A rule written while the first batch was read says bands by new partners are not entered. It was meant for surveys that offer several counts, and before this comparison the study was ruled in, because the model has a counterpart for this design and leaving it out would flatter the model. Table A8.2 gives the count without it as well.

That is eighteen tests: six chlamydia ratios, three HPV ratios and nine rates of diagnosis.
''')

code(r'''
# The model as frozen for the test (git tag fair-test-frozen), against every row of the cohorts chosen for it. One input has changed
# since: the heterosexual γ, refitted with Natsal-2. So the frozen model is today's with that row put back; MSM populations do not use it.
FROZEN_G = dict(low=0.38, mode=0.53, high=0.7)
frozen_nw = Network(ds.with_rows([({"param_id": "partner_exposure_elasticity", "population": "all"}, FROZEN_G)]), NetOptions(n_draws=N_DRAWS))
het_eras = sorted({net["cohorts"][c]["era"] for c in FAIR if net["cohorts"][c]["system"] == "het"})
frozen = {**eqs, **dict(zip([("het", e) for e in het_eras], solve_many([(frozen_nw, "het", e) for e in het_eras], shared=True)))}
fair = validation(FAIR, frozen)
refit = validation([c for c in FAIR if net["cohorts"][c]["system"] == "het"])        # the same rows with the model as it is now
FAIR_LABEL = {"natsal2": "Natsal-2, Britain 1999–2001", "nhanes_2003_2006": "NHANES 2003–06, US women", "nhanes_2013_2014": "NHANES 2013–14, US men",
              "amprep": "AMPrEP, Amsterdam 2015–18, calibrated to its enrolment prevalence", "amprep_us": "AMPrEP against United States calibration",
              "involvement": "InvolveMENt, Atlanta 2010–14", "recall_study": "Chlamydia Recall Study, England 2002–05"}
for t in (fair, refit):
    t["cohort_label"] = t.cohort.map(FAIR_LABEL)
    t["band"] = t.band.str.replace("2–2", "2")                 # a band of exactly two partners
# nothing here was fitted, so the chlamydia ratios are tests too; levels are context; the United States calibration is shown and not scored
fair["role"] = fair.role.where(fair.role != "sets γ", "test").where(fair.measure != "prevalence_pct", "level: context")
fair.loc[fair.cohort == "amprep_us", "role"] = "shown, not scored"
# after the refit Natsal-2's chlamydia ratios are fitted; the other heterosexual rows were seen before it, so they are no longer a fair test
refit["role"] = refit.role.where(refit.role != "sets γ", "fitted since the refit").where(refit.measure != "prevalence_pct", "level: context").replace("test", "seen before the refit")
display(show(fair).set_index(["cohort", "measure", "role", "infection", "site", "partners (band)"]).style.set_caption(
    "Table A8.1. The test on cohorts the model had not seen, every row: observed (95% interval) vs modelled (median and 90% interval over draws). "
    "Partner bands are sex partners in the past 12 months (the Recall Study: new partners in six months, against women with none). AMPrEP's and "
    "InvolveMENt's rates are for the whole cohort, whose partner counts are spread over four bands bounded by the reported quartiles."))

def scored(g):
    return {**tally(g), "median model ÷ observed": g.ratio.median(), "lowest": g.ratio.min(), "highest": g.ratio.max()}

POPULATION = {"msm": "MSM", "het": "heterosexual women and men", "wsw": "women who have sex with women"}
population = lambda t: t.cohort.map(lambda c: POPULATION[net["cohorts"][c]["system"]])
new_tests = fair[(fair.role == "test") & np.isfinite(fair.ratio)]
old_tests = val[(val.role == "test") & np.isfinite(val.ratio)]
rows = [{"set": "not seen before: by study", "group": label, **scored(g)} for label, g in new_tests.groupby("cohort_label", sort=False)]
for name, t in [("not seen before", new_tests), ("already in the model (Table 5.1)", old_tests)]:
    rows += [{"set": name + ": by population", "group": label, **scored(g)} for label, g in t.groupby(population(t), sort=False)]
    rows.append({"set": name + ": by population", "group": "every population", **scored(t)})
rows.insert(-4, {"set": "not seen before: by population", "group": "every population, without the Chlamydia Recall Study", **scored(new_tests[new_tests.cohort != "recall_study"])})
unscored = fair[(fair.role == "shown, not scored") & np.isfinite(fair.ratio)]
rows.append({"set": "shown, not scored", "group": FAIR_LABEL["amprep_us"], **scored(unscored)})
het_tests = new_tests[population(new_tests) == POPULATION["het"]]
KEYS = ["cohort", "measure", "pathogen", "site", "sex", "band"]
again = refit.merge(het_tests[KEYS])                              # the test rows, with the model as it is now
for name, g in [("Natsal-2's four ratios, fitted since", again[again.cohort == "natsal2"]), ("the other five heterosexual rows, seen before the refit", again[again.cohort != "natsal2"])]:
    rows.append({"set": "after the heterosexual γ was refitted (not a test)", "group": name, **scored(g)})
display(pd.DataFrame(rows).rename(columns={"targets": "tests"}).set_index(["set", "group"]).style.format({"median model ÷ observed": "{:.2f}", "lowest": "{:.2f}", "highest": "{:.2f}"}).set_caption(
    "Table A8.2. How close the model comes to the cohorts it had not seen, beside the same count for the cohorts it was built with. "
    "‘Within 2×’: the model's median is within a factor of two of the observed value. ‘Intervals overlap’: the model's 90% interval and the "
    "observed 95% interval share some value. ‘Not seen before’ is the model as frozen for the test; ‘already in the model’ is the model as it is "
    "now. Then the comparison the rules left unscored, and the heterosexual rows of the test under the γ refitted afterwards (Table A8.3)."))

both = het_tests.merge(again, on=KEYS, suffixes=("", "_now"))
t83 = pd.DataFrame({"study": both.cohort_label, "infection": both.pathogen.map(lambda k: "HPV, either group" if "hpv" in k else k),
                    "sex": both.sex.map({"f": "women", "m": "men"}), "partners (band)": both.band,
                    "observed": [f"{r.observed:.3g} ({r.obs_low:.3g}–{r.obs_high:.3g})" for r in both.itertuples()],
                    "model as frozen": [f"{r.model:.3g} ({r.model_p05:.3g}–{r.model_p95:.3g})" for r in both.itertuples()], "frozen ÷ observed": both.ratio,
                    "model as refitted": [f"{r.model_now:.3g} ({r.model_p05_now:.3g}–{r.model_p95_now:.3g})" for r in both.itertuples()], "refitted ÷ observed": both.ratio_now,
                    "status after the refit": both.role_now})
display(t83.set_index(["study", "infection", "sex", "partners (band)"]).style.format({"frozen ÷ observed": "{:.2f}", "refitted ÷ observed": "{:.2f}"}).set_caption(
    f"Table A8.3. The heterosexual rows of the test before and after the heterosexual γ was refitted with Natsal-2 added (γ {FROZEN_G['mode']} as frozen, "
    f"{ds.rows[ds.match('partner_exposure_elasticity')]['mode']} now). Only the frozen column is a test. The MSM rows do not depend on this value."))

# Figure A8.1: model ÷ observed for each test row, with the observed interval on the same scale
f = fair[fair.role.isin(["test", "shown, not scored"]) & np.isfinite(fair.ratio)].reset_index(drop=True)
colour = dict(zip(["natsal2", "nhanes_2003_2006", "nhanes_2013_2014", "amprep", "involvement", "recall_study"], SLOTS)); colour["amprep_us"] = colour["amprep"]
who = {"f": "women", "m": "men"}
def what(r):
    k = "HPV" if "hpv" in r.pathogen else "HIV" if r.pathogen == "hiv" else r.pathogen
    if r.measure == "incidence_ratio":
        return f"{k}, {who[r.sex]}, {r.band} new partners vs none"
    return k + (", " + who[r.sex] + ", " + r.band.replace(" vs ", " partners vs ") if r.sex in who else "" if r.site == "any" else ", " + r.site)
fig, ax = plt.subplots(figsize=(8.6, 0.34 * len(f) + 1.9))
ax.axvspan(0.5, 2, color=MUTED, alpha=0.12, lw=0); ax.axvline(1, color=MUTED, lw=1)
ticks, names, y = [], [], 0
for cohort, g in f.groupby("cohort", sort=False):
    for r in g.itertuples():
        ax.plot([r.obs_low / r.observed, r.obs_high / r.observed], [y + 0.26] * 2, color=INK_2, lw=3, alpha=0.4, solid_capstyle="butt")
        ax.errorbar(r.ratio, y, xerr=[[r.ratio - r.model_p05 / r.observed], [r.model_p95 / r.observed - r.ratio]], fmt="o", ms=6.5, color=colour[cohort],
                    mfc=colour[cohort] if r.role == "test" else SURFACE, mew=1.6, elinewidth=1.2)
        now = both[(both.cohort == r.cohort) & (both.pathogen == r.pathogen) & (both.sex == r.sex) & (both.band == r.band)]
        if len(now):                                                   # the same row under the refitted γ: not a test
            ax.plot(now.ratio_now.iloc[0], y, "D", ms=5.5, mfc=SURFACE, mec=INK_2, mew=1.3, zorder=4)
        ticks.append(y); names.append(what(r)); y += 1
    ax.text(0.115, y - len(g) - 0.75, FAIR_LABEL[cohort], color=colour[cohort], fontsize=8.5, fontweight="bold", va="center", ha="left")
    y += 1.4
ax.set_yticks(ticks, names, fontsize=8.5); ax.set_ylim(y - 1, -1.5)
ax.set_xscale("log"); ax.set_xlim(0.11, 9)
ax.set_xticks([0.125, 0.25, 0.5, 1, 2, 4, 8], ["⅛", "¼", "½", "1", "2", "4", "8"]); ax.minorticks_off()
ax.set_xlabel("model ÷ observed (log scale)")
h = [plt.Line2D([], [], color=INK, marker="o", ms=6.5, lw=1.2, label="test: model ÷ observed, median and 90% interval"),
     plt.Line2D([], [], color=INK, marker="o", ms=6.5, lw=1.2, mfc=SURFACE, mew=1.6, label="shown, not scored"),
     plt.Line2D([], [], color=INK_2, lw=0, marker="D", ms=5.5, mfc=SURFACE, mew=1.3, label="after the heterosexual γ was refitted (not a test)"),
     plt.Line2D([], [], color=INK_2, lw=3, alpha=0.4, label="observed 95% interval ÷ observed value")]
ax.legend(handles=h, frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2)
ax.set_title("Figure A8.1. The model against cohorts it had not seen (Table A8.1). Grey band: within 2×", loc="left")
plt.show()
''')

md(r'''
**What it shows (Table A8.2, Figure A8.1).** Thirteen of the eighteen tests are within a factor of two, and the model's interval overlaps the observed one in sixteen. For the cohorts the model was built with, the counts are 52 of 58 and 55 of 58 with the model as it is now (51 of 58 when the test was run). Eighteen tests are few, and the pattern inside each study says more than the count.

- **HPV by number of partners fits.** The three ratios are 0.84–1.03 of observed, in women and in men, in surveys a decade apart. In the British survey of §A4 the model's rise was too flat for women and too steep for men; these two do not repeat that.
- **Chlamydia rises faster with partners than the model's, in both studies of it.** In Natsal-2 all four ratios are below observed (0.44–0.69), and the one for men with five or more partners is outside a factor of two. In the Recall Study women with 1–3 new partners in six months are at 0.60 of the observed ratio and women with more than 3 at 0.23, the second miss; that band has five infections and a very wide interval. Add the two cohorts of §A4 as the frozen model had them ([docs/fair_test.md](docs/fair_test.md)) and eight of the nine chlamydia ratios the model was not fitted to were below observed, with the ninth level. The γ fitted to the two later surveys was too low for the rest of the evidence, and has been refitted since (below). In Natsal-2 the levels show where the gap is: the model gives people with no partner or one more chlamydia than the survey found (1.3 and 1.7 times), and the bands above them 0.57–1.15 of it.
- **HIV among MSM is the worst miss: 0.18 of observed in InvolveMENt.** The model gives 0.7 new infections per 100 person-years and the cohort had 3.8; the intervals are far apart. The cohort is half Black by design, and the paper reports 6.5 per 100 person-years among its Black men and 1.7 among its white men (Kelley 2015, Table 1), so even the lower of the two is more than twice the model's. With EXPLORE (0.56, §A4) this is the second cohort, and the later one, in which the model has too little HIV.
- **Chlamydia and gonorrhea among MSM fit at the rectum and throat and are too high at the urethra.** Every one of the eight rates is above observed. In InvolveMENt, on the model's own calibration, rectal chlamydia and gonorrhea are both at 1.5 and urethral chlamydia at 1.8. In AMPrEP, calibrated to its enrolment prevalence, the rectum and throat are at 1.1–1.5 and the urethra at 2.5 (gonorrhea) and 4.1 (chlamydia), the other two misses; urethral chlamydia there is one of the two tests whose intervals do not overlap, with InvolveMENt's HIV. Against United States calibration AMPrEP's rates are 1.0–1.3 of observed, urethral chlamydia 1.8, and syphilis 0.99. That comparison was set aside as unscored before it was run, so it does not count. It does show that most of AMPrEP's excess at the urethra comes from giving every man in the population the prevalence of men who are starting PrEP, and that what is left matches InvolveMENt.
- **The urethra is the model's weak site, in both directions.** In Health in Men the model has half the observed urethral chlamydia or less (§A5); in PrEPX it is level; in these two cohorts it has 1.8 times on the model's own calibration. A shorter infection at the urethra, which Health in Men asks for, means more diagnoses at a given prevalence and would move the other three further off. So the cohorts do not point to one correction, and this test is a reason not to shorten that duration.
- **Men at their first visit carry more than the model's version of the cohort does** (InvolveMENt's baseline prevalence: the model has 0.33–0.54 of it), as in PrEPX. The model's men have already been through the study's testing; the men at baseline had not.

**What it does not cover.** No study of women who have sex with women met the criteria. Nothing here tests herpes, syphilis, trichomoniasis or the heterosexual level; the heterosexual tests are all ratios between partner bands. One candidate could not be obtained (a Californian PrEP cohort of MSM) and will be run if it is; the refit below does not touch the MSM populations, so for that cohort the model is still the frozen one. The studies were screened by someone who had read their abstracts, the model's record on similar data was known, and the second batch was run after the first had been seen, as [docs/fair_test.md](docs/fair_test.md) sets out.

**After the test: one input refitted (Table A8.3; the diamonds in Figure A8.1).** Once the test was reported, one thing was changed, by rules written before the change ([docs/fair_test.md](docs/fair_test.md)). The heterosexual γ was refitted with Natsal-2 added to the two surveys it was already fitted to, and moved from 0.53 to 0.59 (§A2).

- **The chlamydia ratios come closer and are still all low.** The six are at 0.32–0.90 of observed, where they were at 0.23–0.69. The Recall Study's top band is still outside a factor of two. The three HPV ratios move from 0.84–1.03 to 0.92–1.16.
- **None of this tests the refitted model.** Natsal-2's ratios are now fitted, and the other five rows were seen before the refit, which went the way the Recall Study's would favour. The out-of-sample score for the fitted surveys is the leave-one-out rows of Table A2.2.
- **The MSM rows do not depend on this value**, and nothing was changed for them: HIV in InvolveMENt and the urethra stand as they were.
- **The cohorts the model was built with** go from 51 to 52 of 58 within a factor of two: herpes in women with one lifetime partner comes just inside (§A5).
''')


def main():
    nb.main(__doc__, timeout=3600)


if __name__ == "__main__":
    main()
