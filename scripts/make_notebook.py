"""Generate simulation.ipynb (unexecuted) from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_notebook.py            # write simulation.ipynb without outputs
    .venv/bin/python scripts/make_notebook.py --execute  # ... and execute it in place (~3 min)

The "Findings so far" cell is hand-written from the notebook's own outputs: update it here when
results move.
"""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

import nbformat as nbf

ROOT = pathlib.Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / "simulation.ipynb"
cells = []


def md(src: str):
    cells.append(nbf.v4.new_markdown_cell(src.strip("\n")))


def code(src: str):
    cells.append(nbf.v4.new_code_cell(src.strip("\n")))


md(r'''
# The New Safer Sex: annual STI risk by decade-ideal strategy

**Question.** When someone chooses a safer-sex strategy today, what is the risk tradeoff across the options, and how does it compare with what a careful person did in 1996, 2006 and 2016?

**Approach.** This is a Monte Carlo Bernoulli model of *one person's* risk over a year with *N* new partners. It covers eight STIs, with HPV split into the vaccine-covered (9-valent) types and the other high-risk types, and is driven by the parameter dataset in `safer-dataset/`. Each dataset row is a distribution with an evidence grade and citations. Population parameters are held fixed: there is no network feedback.

**Scenarios.** Each scenario pairs an *act profile*, defined only by acts and roles, with a *partner pool*:

| Profile | Main act | Other acts | Partner pool |
|---|---|---|---|
| receptive vaginal | vaginal, receptive | oral (often), anal (sometimes) | men who have sex with women (MSW) |
| insertive vaginal | vaginal, insertive | oral (often), anal (sometimes) | women who have sex with men (WSM) |
| receptive anal | anal, receptive | oral | men who have sex with men (MSM) |
| insertive anal | anal, insertive | oral | MSM |
| versatile anal | anal, each role on half of encounters | oral | MSM |

**Strategies** are each decade's "responsible" ideal for that pool. Each runs at two **adherence** levels: *perfect* (a condom on every vaginal and anal act, never oral; PrEP at high adherence) and *realistic* (era- and pool-specific survey condom use; PrEP at trial-typical adherence). DoxyPEP and testing are the same at both levels. MSM ideals follow MSM guidance in each era: HBV vaccine since 1982, 3–6-monthly testing from 2006, PrEP from 2016. Both pools share the 2026 strategies.

| Decade | MSW / WSM pools | MSM pool |
|---|---|---|
| 1996 | condoms | condoms + HBV vaccine |
| 2006 | + HBV vaccine, yearly testing | + testing every 6 months |
| 2016 | + HBV/HPV vaccines | + HPV vaccine, oral PrEP, quarterly testing |
| 2026 | PrEP + doxyPEP + vaccines + quarterly testing, **no condoms** | same |
| 2026 | the same **+ condoms** | same |

Every strategy includes a **sexual-health conversation**, so a partner who knows they have an infection says so, and you don't have sex with them. The **no-prevention baseline** has no condoms, testing *or* conversation, so partners who know they have HSV-2 or hepatitis B are in its pool too. It does carry the vaccination a 25-year-old of that era had without choosing anything (infant hepatitis B and adolescent HPV coverage by birth cohort), so in 2016 and 2026 the baseline is partly vaccinated. People with HIV are assumed always to disclose, conversation or not. In every strategy, including the baseline, nobody has sex while symptomatic, and symptomatic curable infections get treated.

**Model.** For pathogen *k* and one new partner, each act carries a per-act transmission probability reduced by condoms and PrEP. DoxyPEP acts on *your* exposed site. Vaccines (HBV, HPV) protect per person: a share VE of vaccinees cannot be infected. The HPV outcome is a *new* vaccine-type infection, so the vaccine works at its type-naive efficacy (§11a). Which of the *partner's* sites an act draws on matters when prevalence is site-specific. In the MSM pool, chlamydia, gonorrhea and HPV prevalence differ sharply by site: receptive anal sex exposes you to the partner's urethra, insertive anal sex to their rectum. There the partner's sites are treated as independent infections. In the heterosexual pools, a partner has one any-site infection. Annual risk is $(1-VE_k)\,[1-(1-P_k)^N]$, Only partners *unaware* of an infection count, except in the baseline. There, diagnosed partners with HSV-2 or hepatitis B are added, at about their usual infectiousness. Diagnosed HIV is always disclosed, and diagnosed curable infections are treated, so they add nothing.

**Method.**
- Encounters per partner vary **between partners**, integrated by quadrature.
- Every strategy uses the same parameter draws, so comparisons are **paired**.
- Untreated days are exact expectations.
- Sampling is Latin hypercube, with an independent stable stream per dataset row.
- A global **sensitivity** analysis reports each input's evidence grade.

Section 12 checks that, in reference mode, this code reproduces `safer-dataset/scripts/reference_output.csv` for the heterosexual scenarios.
''')

md(r'''
### Pathogens in the model

The model covers eight sexually transmitted infections. HPV is split in two: the nine types in the 9-valent vaccine, and the seven other high-risk types that no vaccine covers. Low-risk non-vaccine HPV types are left out: they cause few warts and mostly low-grade cervical changes. "Prevention in the model" lists what reduces the chance of *acquiring* each one. Testing never changes acquisition: for the four curable infections it shortens time spent infected and untreated (the untreated-days output).

| Pathogen | Kind | Curable? | What the QALY loss counts | Prevention in the model | Notes |
|---|---|---|---|---|---|
| **HIV** | virus | No; lifelong treatment | Lifetime QALYs lost per infection. Set per era, falling from 1996 to 2026 as treatment improved. | Condoms; PrEP | Per-act risk is far highest for receptive anal sex. Dominates the MSM burden. The 2026 QALY value is assumed (grade X). |
| **Syphilis** | bacterium | Yes | Average QALYs lost per case | Condoms; doxyPEP; testing | Prevalence comes from reported primary and secondary case rates times an assumed infectious-prevalence factor. Per-act risk is very uncertain (1–60%). |
| **Gonorrhea** | bacterium | Yes | Lifetime sequelae, mainly pelvic inflammatory disease in women; small for men | Condoms; doxyPEP (weaker than for the others); testing | MSM prevalence is by site: rectal, throat, urethral. |
| **Chlamydia** | bacterium | Yes | As gonorrhea: mostly pelvic inflammatory disease in women; small for men | Condoms; doxyPEP; testing | Usually asymptomatic. MSM prevalence is by site. |
| **Trichomoniasis** | parasite (protozoan) | Yes | Small; mostly sequelae in women | Condoms; testing (doxyPEP has no effect) | Only vaginal sex transmits it in the model, so it is zero in the anal scenarios. |
| **HSV-2** | virus | No; lifelong | Genital herpes outbreaks | Condoms (they protect the receptive partner more) | No vaccine. Genital HSV-1 is not modelled. Most infected people (~87%) have never been diagnosed. Partners unaware of their infection are ~0.8× as infectious per act as the recognized-herpes partners the per-act values come from. Survey seroprevalence is corrected for assay error. |
| **Hepatitis B** | virus | Adult infections usually clear; a few percent become chronic | The acute infection plus downstream chronic disease (cirrhosis, liver cancer) | Condoms; HBV vaccine | Vaccine is in the MSM ideals from 1996 and the heterosexual ideals from 2016. |
| **HPV** (9v types) | virus | Infection usually clears on its own; no treatment for the infection | Genital warts, precancers and cancers caused by the nine vaccine types | Condoms; HPV vaccine (4-valent from 2006, 9-valent from 2016) | Only the nine vaccine types are counted, and only *new* infections: the vaccine protects at type-naive efficacy (~89%), with no discount for types acquired before vaccination. HPV dominates P(any), so results are given with and without it ("excl. HPV" leaves out both HPV rows). |
| **HPV** (other high-risk types) | virus | As for 9v types | Their share of HPV disease: about 11% of HPV-attributable cervical cancers and roughly a quarter of high-grade cervical precancers (CIN2/3), but few other cancers and no warts. Per infection, about 15% of a 9v-type infection's harm (women) | Condoms only | Types 35, 39, 51, 56, 59, 66 and 68. No vaccine covers them, so they are unchanged by vaccination. Partner prevalence (~12%) is derived from NHANES (grade C), and the MSM anal value is assumed. |

QALY losses are discounted lifetime values per infection, fixed per pathogen and host. They do not depend on how long an infection goes untreated (see §11c for a conjectural variant).
''')

code(r'''
import sys, pathlib, time
sys.path.insert(0, str(pathlib.Path.cwd() / "lib"))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from IPython.display import display, Markdown

from safer import Dataset, Model, Options, METRIC_LABELS, SHORT_LABELS
from safer import analysis, plots
from safer.plots import strategy_label, PROFILE_LABELS, PROFILE_SHORT, PATHOGEN_LABELS

plots.style()
pd.set_option("display.width", 200, "display.max_columns", 40, "display.float_format", "{:.4g}".format)

PARTNERS = 5   # headline partner count; the grid also has 2 and 15
ds = Dataset.load()
print(f"dataset: {ds.root}  ({len(ds.rows)} rows, {len(ds.sources)} sources) — validation passed")
''')

md(r'''
## Findings so far (dataset v0.10, default seed)

*Written from this notebook's own outputs. Re-check these against the cells below whenever the dataset changes.*

All figures are at 5 new partners a year. "Beats" means a lower value in that share of paired parameter draws. "Bio" is the 2026 biomedical package without condoms. Every ideal runs at two adherence levels (§3, §8): **perfect** (a condom on every vaginal/anal act, high-adherence PrEP) and **realistic** (survey condom use, trial-typical PrEP adherence). Numbers are at perfect adherence unless stated.

**Adherence decides the ranking.** Realistic condom use multiplies the QALYs of the condom-based 2016 ideal by 1.35–1.37× (heterosexual) and by 2.7× (insertive anal) to 8–12× (receptive and versatile anal, where PrEP adherence also slips). Realistic PrEP adherence multiplies the 2026 package's QALYs by 3.4× (insertive anal) to 8.5× (receptive anal), and barely changes it for heterosexuals. So at realistic adherence 2026 bio beats the 2016 ideal in every heterosexual scenario, while for receptive and versatile anal sex the two become a toss-up.

**Heterosexual pools (receptive vaginal / MSW, insertive vaginal / WSM)**

1. **2026 bio vs the 2016 ideal on QALYs depends on adherence.** At perfect adherence bio usually wins for receptive (ratio 0.80, 90% interval 0.47–1.29, bio winning 77% of draws) and the comparison leans the other way for insertive (1.08, 0.83–1.36, bio winning 31%): dropping condoms raises non-vaccine HPV, which is a large share of the small burden men carry in this scenario. At realistic adherence bio wins clearly in both: 0.58 (0.37–0.87, 99%) for receptive and 0.80 (0.64–0.98, 97%) for insertive. Excluding HPV, infection probabilities are similar at perfect adherence (ratios 0.91 and 0.98) and favour bio at realistic adherence (0.69 and 0.73, bio winning 97–99%).
2. **Uncertain inputs decide it.** For receptive: doxyPEP efficacy at the cervicovaginal site (grade X, extrapolated), and chlamydia condom effectiveness. For insertive QALYs: WSM-pool 9v-type HPV prevalence in 2016 and 2026, chlamydia QALYs in men, and QALYs per non-vaccine HPV infection in men. For insertive infection counts: 2026 trichomoniasis prevalence and the assumed condom effectiveness against trichomoniasis.
3. **PrEP barely moves total burden**, because annual HIV risk is below 10⁻⁶. DoxyPEP matters more: removing it raises 2026 QALYs for receptive by about 80% (×1.8).
4. **About half the gain from 1996 to 2026 is the partner pool, not the strategy.** Running the 1996 ideal against the 2026 pool cuts QALYs by 28% (receptive) and 49% (insertive).

**MSM pool (receptive, insertive, versatile anal)**

5. **HIV dominates lifetime burden until PrEP arrives.** The MSM decade ideals cut QALYs sharply over time: 2026 bio comes to 3.9% of the 1996 MSM ideal for receptive and 8.6% for insertive. Most of that drop is PrEP. Without PrEP, the 2016 MSM ideal loses about 9.5× more QALYs for receptive.
6. **2026 bio vs the 2016 MSM ideal (condoms + PrEP + quarterly testing): the two measures disagree, and adherence matters.**
   - Bio has *fewer infections* at either adherence level, because doxyPEP cuts bacterial STIs. The ratio of P(any, excl. HPV) is 0.58 for receptive, 0.45 for insertive and 0.55 for versatile at perfect adherence (bio winning 94–99.9% of draws), and 0.56 / 0.41 / 0.51 at realistic.
   - At perfect adherence bio has *more lifetime burden* for receptive and versatile partners: QALY ratio 1.50 (0.92–2.55), bio winning only 8% of draws; versatile 1.24 (0.79–2.02), winning 22%. Dropping condoms gives back HIV protection that high-adherence oral PrEP does not fully replace for receptive anal sex. For insertive partners bio usually wins: 0.73 (0.49–1.09), 90%.
   - At realistic adherence the QALY comparison becomes a toss-up for receptive (1.13, 0.75–1.70, bio winning 32%) and versatile (1.11, 0.75–1.66, 34%), and insertive leans to bio (0.90, 0.64–1.31, 68%): imperfect condom use costs the 2016 ideal more than imperfect PrEP adherence costs bio.
7. **What decides the QALY comparison:**
   - PrEP efficacy for anal exposure (grade B, modelled from drug levels)
   - lifetime QALYs per HIV infection in 2026 (grade X)
   - condom effectiveness against HIV for anal sex (grade B)
   - the syphilis infectious-prevalence factor (grade X), which leads for insertive partners along with syphilis QALYs (grade B)

   For the infection-count comparison, the main driver is assumed partner *urethral* gonorrhea prevalence (grade X; NHBS did not test urethral sites).
8. **Adding condoms to 2026 bio** cuts QALYs by 37–63% at perfect adherence and 12–27% at realistic (lower in every draw), but infections excluding HPV only by 13–17%. Condoms don't cover oral sex, and doxyPEP already handles most bacterial STIs.
9. **Lenacapavir instead of oral PrEP** lowers the receptive-anal QALYs of the bio package by about 43%. **Realistic PrEP adherence** multiplies them by 8.5× (4.7–18) for receptive anal and 3.4× for insertive. For MSM, PrEP adherence is the biggest strategy lever.
10. **Roles differ as expected.** Receptive anal carries about 10× the HIV risk of insertive anal. Insertive anal carries more chlamydia and HPV, because the partner's rectum is the most commonly infected site.
11. **Pool effect.** Bacterial STIs in the MSM pool rose from 1996 to 2026, so the 1996 MSM ideal does *worse* on infections against the 2026 pool (×1.45–1.5). It does far better on QALYs (×0.19–0.33). Part of that is the fall in MSM partners with undiagnosed HIV; part is the assumed fall in QALYs lost per HIV infection (13 in 1996 to 5 in 2026, grade X), which the cross grid also changes.

**Per pathogen (§5)**

12. **2026 bio trades some infections for others.** Against the 2016 ideal it lowers chlamydia (bio lower in 89–100% of draws), gonorrhea (57–97%) and, for MSM, syphilis (100%). But without condoms it raises the infections that neither PrEP nor doxyPEP covers:
    - HSV-2 is about 4.6× higher for receptive vaginal and 5.7× for receptive anal; bio is never lower in any draw.
    - 9v-type HPV is about 1.1–1.4× higher, with bio lower in 4–42% of draws. Both strategies include the HPV vaccine, so the difference is mostly the condoms.
    - Non-vaccine high-risk HPV is 1.5–1.7× higher, with bio lower in no draw: only condoms act on it.
    - For the heterosexual pools, trichomoniasis is higher (bio lower in 1–6%) and so is hepatitis B.
    - For receptive and versatile anal sex, HIV is about 2.8× higher, with bio lower in no draw. For insertive it is 2.0× higher, with bio lower in 1% of draws.
13. **The largest single risks under the 2026 strategies** are non-vaccine high-risk HPV (21–54% a year), gonorrhea for MSM (6–8%, since doxyPEP works least well against it), 9v-type HPV (1.5–6.1%, counting only new infections in a vaccinated person) and trichomoniasis for insertive vaginal sex (3–5%). Heterosexual HIV risk is below one in a million a year under bio.
14. **Oral sex carries a large and growing share of bacterial STI risk, because no strategy uses barriers for it (§5a).**
    - For MSM, oral sex accounts for 52–73% of expected infections excluding HPV under the 2016 ideal, 46–72% under 2026 bio, and 60–84% under 2026 bio + condoms. For gonorrhea the share is 50–91% under the 2026 strategies, and highest for insertive partners.
    - In the heterosexual scenarios the share of all infections excluding HPV is smaller (3–21%), because chlamydia and trichomoniasis dominate the count. It is large for syphilis (29–60% under the 2026 strategies) and for HSV-2 once condoms are used (66–70%).
    - The heterosexual shares are probably understated: those pools have no separate throat prevalence, and kissing is not modelled.
15. **Non-vaccine high-risk HPV (types 35/39/51/56/59/66/68) is now the most common infection, but carries modest harm (§5).**
    - No vaccine covers these types, so their risk is the same with or without vaccination: about 30–33% a year in the heterosexual scenarios and 33–54% for MSM under 2026 bio, and 21–34% with condoms. It dominates P(any) once the vaccine has removed most 9v-type risk.
    - Per infection they carry about 15% of a 9v-type infection's harm for women (mostly cervical precancer and ~11% of HPV-attributable cervical cancers) and less for men. They are 12–13% of 2026 QALYs for receptive vaginal, 38% for insertive vaginal (where total burden is small), and 2–16% for MSM.
    - The annual risk inherits the assumed (grade X) HPV per-act values, so it is high and uncertain. Partner prevalence (~12%) is derived from NHANES; the MSM anal value is assumed.

16. **What the sexual-health conversation is worth: little, for these pathogens.** Only the no-prevention baseline lacks it, and HIV is assumed always disclosed. Letting known-positive partners back in raises the baseline's HSV-2 risk only about 1.17× in 2026 (~87% of people with HSV-2 have never been diagnosed) and hepatitis B about 1.4×. Total QALYs rise by less than 4%.

**Both**: treating encounters per partner as variability between partners, not as shared uncertainty, narrows intervals about fourfold without changing rankings.
''')

md(r'''
## 1. The dataset at a glance

Grades: **A** RCT, national survey or regulatory fact; **B** surveillance, cohort or meta-analysis; **C** weak, old or extrapolated; **X** project conjecture or scenario choice.
''')

code(r'''
rows = pd.DataFrame(ds.rows)
display(pd.crosstab(rows["group"], rows["quality"], margins=True))
display(pd.crosstab([rows["group"]], rows["population"], margins=True).rename(columns={"all": "all pools"}))
''')

md(r'''
## 2. Run the model

Grid: 5 scenarios × 4 eras × every strategy, at 20,000 parameter draws. All cells share one set of draws, so differences between cells are paired. Every strategy also runs in every pool and era (the cross grid, §9). "Native" cells are each pool's decade ideal in its own decade.
''')

code(r'''
t = time.time()
model = Model(ds, Options(n_draws=20_000))
run = model.run()
SCENARIOS = model.scenarios()
print(f"{len(run.results)} cells in {time.time() - t:.1f}s; {len(model.draws.used)} dataset rows sampled")

summary = run.summary(partners=(2, 5, 15))
native = summary[summary.native].copy()
native["label"] = native.era + " · " + native.strategy.map(strategy_label)

BIO, BIOC = "ideal_2026_biomedical_perfect", "ideal_2026_biomedical_condoms_perfect"
STRATEGY_POS = {s: i for i, s in enumerate(model.cfg["strategies"])}   # config order: perfect before realistic

def ideal(pool, era, adherence="perfect"):
    # The decade ideal of `pool` native to `era`, at the given adherence level
    return next(s for s, e in model.native_strategies(pool, adherence).items() if e == era)

def decade_cells(prof, pool, adherence="perfect"):
    return {strategy_label(s): run.cell(prof, e, s, pool) for s, e in model.native_strategies(pool, adherence).items()}

def native_order(d):
    return d.sort_values(["era", "strategy"], key=lambda s: s if s.name == "era" else s.map(STRATEGY_POS))
''')

md(r'''
## 3. Headline: each decade's ideal, in its own decade

Each strategy runs against its own decade's partner pool, next to the no-prevention baseline for that decade, at two adherence levels: **perfect** (filled dots: a condom on every vaginal or anal act, PrEP at high adherence) and **realistic** (hollow dots: era- and pool-specific survey condom use, PrEP at trial-typical adherence). Dots are medians; lines are 90% uncertainty intervals over parameter draws. QALYs and untreated days use log scales.

- **P(any)** is dominated by HPV, so it is shown with and without HPV.
- **QALYs lost** weights infections by lifetime health burden and is the closest thing to "total harm".
- **Untreated days** is where testing shows up: it is expected days per year carrying an untreated curable STI.
''')

code(r'''
specs = [("p_any_ex_hpv", False, True), ("p_any", False, True), ("qaly", True, False), ("untreated_days", True, False)]
for prof, pool in SCENARIOS:
    d = native_order(native[(native.profile == prof) & (native.partners == PARTNERS)])
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.2), sharey=True)
    for ax, (m, log, pct) in zip(axes, specs):
        plots.forest(ax, d, m, log=log, percent=pct, title=SHORT_LABELS[m])
    fig.suptitle(f"{PROFILE_LABELS[prof]} — {PARTNERS} new partners/yr", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    plt.show()
''')

code(r'''
cols = ["profile", "era", "strategy", "p_any_ex_hpv_median", "p_any_median", "qaly_median", "qaly_p05", "qaly_p95",
        "untreated_days_median"]
display(native[native.partners == PARTNERS][cols].set_index(["profile", "era", "strategy"]))
''')

md(r'''
## 4. Where the burden comes from

Expected QALYs lost and expected infections per year, split by pathogen. These are means over draws, so the per-pathogen parts add up. In the MSM pool, HIV dominates the QALY burden until PrEP arrives; in the heterosexual pools, chlamydia (through PID) does, along with HPV where there is no vaccine.
''')

code(r'''
ps = run.pathogen_summary(partners=PARTNERS, stat="mean")
ps = ps[ps.native]
for prof, pool in SCENARIOS:
    d = ps[ps.profile == prof].copy()
    d["label"] = d.era + " · " + d.strategy.map(strategy_label)
    order = native_order(d.drop_duplicates("label")).label
    fig, axes = plt.subplots(1, 2, figsize=(15, 4.4), sharey=True)
    for ax, val, title in [(axes[0], "qaly", "Expected QALYs lost per year"),
                           (axes[1], "infections", "Expected infections per year")]:
        t = d.pivot(index="label", columns="pathogen", values=val).loc[order, run.pathogens]
        plots.stacked_by_pathogen(ax, t, title=title)
    plots.legend_below(fig, axes[0], ncol=5)
    fig.suptitle(f"{PROFILE_LABELS[prof]} — {PARTNERS} new partners/yr", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    plt.show()
''')

md(r'''
## 5. Risk of acquiring each pathogen

The annual probability of acquiring each pathogen at 5 new partners a year, for each named scenario. Strategies are each pool's decade ideals in their own era, next to the 2026 no-prevention baseline. Dots are medians and lines are 90% intervals over parameter draws.

The axis is logarithmic and shared by all five charts, because the risks span about seven orders of magnitude: from below one in a million (heterosexual HIV under PrEP) to tens of percent (HPV). Trichomoniasis is transmitted only by vaginal sex in the model, so it is zero in the anal scenarios.

These are acquisition risks only. They do not weigh how serious each infection is; §4 does that with QALYs.
''')

code(r'''
# Per-pathogen annual risk at PARTNERS new partners/yr: median and 90% interval over draws
def pathogen_risk_table(prof, pool, strategies):
    rows_ = []
    for s, e in strategies:
        m = run.metrics(run.cell(prof, e, s, pool), PARTNERS)
        for k in run.pathogens:
            x = m[f"annual_{k}"]
            rows_.append(dict(profile=prof, strategy=s, era=e, pathogen=k,
                              label=("No prevention (2026)" if s == "none" else strategy_label(s)),
                              median=np.median(x), p05=np.quantile(x, 0.05), p95=np.quantile(x, 0.95)))
    return pd.DataFrame(rows_)

pathogen_order = ["hiv", "syphilis", "gonorrhea", "chlamydia", "trichomoniasis", "hsv2", "hbv", "hpv9v", "hpv_other"]
risk, plotted = {}, {}
for prof, pool in SCENARIOS:
    native_ = sorted(((s, e) for s, e in model.native_strategies(pool, "perfect").items() if s != "none"), key=lambda x: (x[1], x[0]))
    strategies = [("none", "2026"), *native_]
    plotted[prof] = [s for s, _ in strategies]
    risk[prof] = pathogen_risk_table(prof, pool, strategies)

# One x-range for every scenario, so the charts can be compared by eye
all_risk = pd.concat(risk.values())
floor = 10 ** np.floor(np.log10(all_risk.p05[all_risk.p05 > 0].min()))
for prof, pool in SCENARIOS:
    fig, ax = plt.subplots(figsize=(11, 10.5))
    plots.pathogen_risk(ax, risk[prof], plotted[prof], pathogen_order, floor=floor)
    ax.set_xlim(floor, 1)
    ax.set_xlabel(f"Probability of acquiring the pathogen in a year with {PARTNERS} new partners (log scale)")
    plots.legend_below(fig, ax, ncol=3)
    fig.suptitle(PROFILE_LABELS[prof], x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    plt.show()
''')

md(r'''
The same medians side by side across scenarios. The colour scale is logarithmic. Blank cells are pathogens the scenario's acts cannot transmit in the model.
''')

code(r'''
from matplotlib.colors import LogNorm

# Median annual risk per pathogen across the five scenarios, for three strategies
cols = [PROFILE_SHORT[p] for p, _ in SCENARIOS]
med = all_risk["median"]
norm = LogNorm(10 ** np.floor(np.log10(med[med > 0].min())), 10 ** np.ceil(np.log10(med.max())))
fig, axes = plt.subplots(1, 3, figsize=(18, 5.8), sharey=True, gridspec_kw=dict(width_ratios=(1, 1, 1.12)))
for ax, (s_key, title) in zip(axes, [("none", "No prevention (2026)"),
                                     ("2016", "Each pool's 2016 ideal (2016)"),
                                     (BIO, "2026 biomedical (no condoms)")]):
    t = {}
    for prof, pool in SCENARIOS:
        d = risk[prof]
        sel = d[d.era == "2016"] if s_key == "2016" else d[d.strategy == s_key]
        t[PROFILE_SHORT[prof]] = sel.set_index("pathogen")["median"]
    t = pd.DataFrame(t).loc[pathogen_order, cols]
    t.index = t.index.map(PATHOGEN_LABELS)
    plots.heatmap(ax, t.where(t > 0), fmt=plots.pct, norm=norm, title=title, colorbar=ax is axes[-1],
                  cbar_label="Median annual risk (log scale)", cbar_fmt=plots.pct)
    ax.set_xticks(range(t.shape[1]), [c.replace(" (", "\n(") for c in t.columns], rotation=0, ha="center",
                  fontsize=8.5)
fig.tight_layout()
plt.show()
''')

md(r'''
The 2016 ideal against the two 2026 strategies, per pathogen. P(bio < 2016 ideal) is the share of paired draws in which 2026 biomedical gives the lower risk. The 2016 ideal runs against the 2016 pool and the 2026 strategies against the 2026 pool. The last column is the median paired reduction from adding condoms to 2026 biomedical.
''')

code(r'''
# Median (90% interval) annual risk per pathogen, and paired P(lower risk) between strategies
rows_ = []
for prof, pool in SCENARIOS:
    i16 = run.metrics(run.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)
    bio = run.metrics(run.cell(prof, "2026", BIO, pool), PARTNERS)
    bioc = run.metrics(run.cell(prof, "2026", BIOC, pool), PARTNERS)
    for k in pathogen_order:
        a, b, c = (m[f"annual_{k}"] for m in (i16, bio, bioc))
        fmt = lambda x: f"{plots.pct(np.median(x))} ({plots.pct(np.quantile(x, .05))}–{plots.pct(np.quantile(x, .95))})"
        tie = np.all(a == b)
        rows_.append({"scenario": PROFILE_SHORT[prof], "pathogen": PATHOGEN_LABELS[k],
                      "2016 ideal": fmt(a), "2026 biomedical": fmt(b), "2026 biomedical + condoms": fmt(c),
                      "P(bio < 2016 ideal)": np.nan if tie else analysis.p_lower(b, a),
                      "condoms cut bio risk by": np.nan if np.all(b == 0) else 1 - np.median(c[b > 0] / b[b > 0])})
display(pd.DataFrame(rows_).set_index(["scenario", "pathogen"]).style
        .format({"P(bio < 2016 ideal)": "{:.0%}", "condoms cut bio risk by": "{:.0%}"}, na_rep="–"))
''')

md(r'''
### 5a. How much of each risk comes from oral sex

No strategy, in any era, uses barriers for oral sex: condoms cover vaginal and anal acts only. PrEP, vaccines and doxyPEP still act on oral exposures. So as condoms and biomedical tools cut the other routes, oral sex carries a growing share of what is left, especially for the bacterial STIs.

To measure this, the 2016 and 2026 cells are re-run with no oral sex in any partnership (`p_partnership_includes_oral` = 0). Every other dataset row keeps its own draw stream, so the comparison is paired draw by draw. Each cell shows the median share of expected infections, or QALYs, that would disappear without oral sex. Partners and all other acts are unchanged.

Rows that are blank have no risk to share: trichomoniasis is transmitted only by vaginal sex in the model. Its 0% in the heterosexual scenarios reflects the same assumption.
''')
code(r'''
# Re-run the 2016 and 2026 native cells without oral sex; paired with `run` (same seed, same row streams)
no_oral = Model(ds, Options(n_draws=20_000, overrides={"p_partnership_includes_oral": 0.0})).run(
    eras=["2016", "2026"], native_only=True)

def oral_shares(prof, pool, era, strategy):
    a = run.metrics(run.cell(prof, era, strategy, pool), PARTNERS)
    b = no_oral.metrics(no_oral.cell(prof, era, strategy, pool), PARTNERS)
    def share(x, y):
        return np.nan if np.all(x == 0) else float(np.median(1 - y[x > 0] / x[x > 0]))
    out = {PATHOGEN_LABELS[k]: share(a[f"infections_{k}"], b[f"infections_{k}"]) for k in pathogen_order}
    ex = [k for k in pathogen_order if not k.startswith("hpv")]
    out["All infections excl. HPV"] = share(sum(a[f"infections_{k}"] for k in ex), sum(b[f"infections_{k}"] for k in ex))
    out["QALYs lost"] = share(a["qaly"], b["qaly"])
    return out

panels = {"No prevention (2026)": lambda pool: ("2026", "none"),
          "Each pool's 2016 ideal (2016)": lambda pool: ("2016", ideal(pool, "2016")),
          "2026 biomedical (no condoms)": lambda pool: ("2026", BIO),
          "2026 biomedical + condoms": lambda pool: ("2026", BIOC)}
oral = {title: pd.DataFrame({PROFILE_SHORT[prof]: oral_shares(prof, pool, *pick(pool)) for prof, pool in SCENARIOS})
        for title, pick in panels.items()}

fig, axes = plt.subplots(2, 2, figsize=(17, 11.5), sharey=True)
for i, (ax, (title, t)) in enumerate(zip(axes.flat, oral.items())):
    plots.heatmap(ax, t, fmt="{:.0%}", norm=plt.Normalize(0, 1), title=title, colorbar=i % 2 == 1,
                  cbar_label="Share from oral sex", cbar_fmt=lambda v: f"{v:.0%}")
    ax.set_xticks(range(t.shape[1]), [c.replace(" (", "\n(") for c in t.columns], rotation=0, ha="center",
                  fontsize=8.5)
    ax.axhline(len(pathogen_order) - 0.5, color="#ffffff", lw=3)
fig.suptitle(f"Share of each risk that comes from oral sex — {PARTNERS} new partners/yr", x=0.01, ha="left",
             fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()
''')
md(r'''
Caveats specific to oral sex:

- **Per-act oral transmission** rests on old partner studies and model fits. Gonorrhea when giving fellatio spans 30–80% per act.
- **The heterosexual pools have one any-site prevalence.** A partner's throat infection is not represented separately, so oral exposure draws on a genital-based prevalence. This probably understates throat-to-genital and throat-to-throat transmission between heterosexual partners.
- **Kissing and oral–anal sex (rimming) are not modelled.** Kissing is a proposed route for throat gonorrhea in MSM, so oral-route gonorrhea is likely understated there too.
- **DoxyPEP at the throat** uses the MSM/TGW trial estimates, which mostly report gonorrhea and chlamydia across sites combined.
''')

md(r'''
## 6. Roles and pools side by side

The two 2026 strategies and the 2016 ideal across all five scenarios, at 5 partners a year. Rows are scenarios. Act and role set per-act risk; the pool sets partner prevalence.
''')

code(r'''
rows_ = []
for prof, pool in SCENARIOS:
    for s in (ideal(pool, "2016"), BIO, BIOC):
        e = "2016" if s == ideal(pool, "2016") else "2026"
        r = native[(native.profile == prof) & (native.strategy == s) & (native.era == e) & (native.partners == PARTNERS)].iloc[0]
        rows_.append(r)
side = pd.DataFrame(rows_)
side["label"] = side.profile.map(PROFILE_SHORT) + " · " + side.strategy.map(
    lambda s: "2016 ideal" if "2016" in s else strategy_label(s, adherence=False).replace("2026 ", ""))
fig, axes = plt.subplots(1, 3, figsize=(17, 7), sharey=True)
for ax, (m, log, pct) in zip(axes, [("p_any_ex_hpv", False, True), ("qaly", True, False), ("untreated_days", True, False)]):
    plots.forest(ax, side, m, log=log, percent=pct, title=SHORT_LABELS[m])
fig.suptitle(f"2016 ideal vs 2026 strategies, every scenario — {PARTNERS} new partners/yr", x=0.01, ha="left",
             fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()
''')

md(r'''
## 7. Risk versus number of partners

Each decade's ideal in its own era, from 1 to 30 new partners a year. Shaded 90% bands are shown only for the 2016 ideal and 2026 biomedical, so they stay readable.
''')

code(r'''
for prof, pool in SCENARIOS:
    cells = decade_cells(prof, pool)
    cells["No prevention (2026)"] = run.cell(prof, "2026", "none", pool)
    bands = [strategy_label(ideal(pool, "2016")), strategy_label(BIO)]
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.4))
    for ax, m, pct in [(axes[0], "p_any_ex_hpv", True), (axes[1], "qaly", False), (axes[2], "untreated_days", False)]:
        plots.curves(ax, run, cells, m, percent=pct, label_ends=False, band_for=bands)
        ax.set_title(SHORT_LABELS[m])
    plots.legend_below(fig, axes[0], ncol=6)
    fig.suptitle(PROFILE_LABELS[prof], x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    plt.show()
''')

md(r'''
## 8. Paired comparisons: how often does one strategy beat another?

Every strategy uses the same parameter draws, so for each draw we can ask which strategy did better. Each cell shows the share of draws in which the **row** strategy had a *lower* value than the **column** strategy, each in its own era. Near 50% means the dataset cannot tell them apart. Near 0% or 100% means the ranking holds across the whole uncertainty range.
''')

code(r'''
for prof, pool in SCENARIOS:
    cells = {s: run.cell(prof, e, s, pool) for s, e in model.native_strategies(pool).items()}
    fig, axes = plt.subplots(1, 2, figsize=(20, 7.5))
    for ax, m in zip(axes, ("qaly", "p_any_ex_hpv")):
        plots.p_better(ax, analysis.p_better_matrix(run, cells, m, PARTNERS), title=SHORT_LABELS[m])
    fig.suptitle(f"P(row beats column) — {PROFILE_LABELS[prof]}, {PARTNERS} partners/yr", x=0.01, ha="left",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    plt.show()
''')

code(r'''
out = []
for prof, pool in SCENARIOS:
    i16r, bio_r = ideal(pool, "2016", "realistic"), "ideal_2026_biomedical_realistic"
    pairs = [(BIO, "2026", ideal(pool, "2016"), "2016", "2026 bio vs 2016 ideal (perfect)"),
             (bio_r, "2026", i16r, "2016", "2026 bio vs 2016 ideal (realistic)"),
             (BIO, "2026", ideal(pool, "1996"), "1996", "2026 bio vs 1996 ideal (perfect)"),
             (bio_r, "2026", ideal(pool, "1996", "realistic"), "1996", "2026 bio vs 1996 ideal (realistic)"),
             (BIOC, "2026", BIO, "2026", "2026 + condoms vs 2026 bio (perfect)"),
             ("ideal_2026_biomedical_condoms_realistic", "2026", bio_r, "2026", "2026 + condoms vs 2026 bio (realistic)"),
             (ideal(pool, "2016"), "2016", ideal(pool, "2006"), "2006", "2016 ideal vs 2006 ideal (perfect)"),
             (i16r, "2016", ideal(pool, "2016"), "2016", "2016 ideal: realistic vs perfect"),
             (bio_r, "2026", BIO, "2026", "2026 bio: realistic vs perfect")]
    for a, ea, b, eb, name in pairs:
        for m in ("p_any_ex_hpv", "qaly", "untreated_days"):
            r = analysis.paired(run, run.cell(prof, ea, a, pool), run.cell(prof, eb, b, pool), m, PARTNERS)
            out.append(dict(profile=prof, comparison=name, **r))
cmp = pd.DataFrame(out)
display(cmp[["profile", "comparison", "metric", "ratio_median", "ratio_p05", "ratio_p95", "p_a_better", "tie_share"]]
        .set_index(["profile", "comparison", "metric"]))
''')

md(r'''
## 9. Strategy effect versus partner-pool effect

The cross grid runs every strategy in every era and pool. Strategies used before they existed are counterfactual. Moving along a row changes only the partner pool's era; moving down a column changes only the strategy. Each pool's own decade ideals are listed; the other pool's are left out for readability.
''')

code(r'''
s5 = summary[summary.partners == PARTNERS]
for prof, pool in SCENARIOS:
    strategies = ["none", *model.native_strategies(pool)]
    fig, axes = plt.subplots(1, 2, figsize=(15, 6.2))
    for ax, (m, fmt) in zip(axes, [("qaly", "{:.2g}"), ("p_any_ex_hpv", "{:.3f}")]):
        t = s5[s5.profile == prof].pivot(index="strategy", columns="era", values=f"{m}_median").loc[strategies]
        t.index = t.index.map(strategy_label)
        plots.heatmap(ax, t, fmt=fmt, title=f"Median {SHORT_LABELS[m]}")
        ax.set_xticks(range(t.shape[1]), t.columns, rotation=0, ha="center")
    fig.suptitle(f"{PROFILE_LABELS[prof]} — every strategy × every era's pool, {PARTNERS} partners/yr",
                 x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    plt.show()
''')

code(r'''
# Decompose (1996 ideal, 1996 pool) -> (2026 biomedical, 2026 pool) into pool and strategy effects, as paired ratios
rows_ = []
for prof, pool in SCENARIOS:
    i96 = ideal(pool, "1996")
    for m in ("qaly", "p_any_ex_hpv"):
        a = run.metrics(run.cell(prof, "1996", i96, pool), PARTNERS)[m]
        b = run.metrics(run.cell(prof, "2026", i96, pool), PARTNERS)[m]
        c = run.metrics(run.cell(prof, "2026", BIO, pool), PARTNERS)[m]
        rows_.append(dict(profile=prof, metric=m,
                          pool_effect=np.median(b / a), strategy_effect=np.median(c / b), total=np.median(c / a)))
display(pd.DataFrame(rows_).set_index(["profile", "metric"])
        .style.format("{:.2f}").set_caption("Median paired ratios (<1 = lower risk). total ≈ pool × strategy"))
''')

md(r'''
## 10. What drives the answer: global sensitivity

The Spearman rank correlation between each sampled dataset row and an output, across all draws. Rows are prefixed with their evidence grade. A high-|ρ| row graded **C** or **X** is where better research would most change the conclusions.

Two outputs per scenario:
1. the absolute QALY burden of the 2026 biomedical strategy;
2. the **log ratio** of 2026 biomedical to the pool's 2016 ideal (each in its own era). This identifies which inputs decide *which strategy wins*.

`acts_per_partnership` does not appear: it is treated as between-partner variability, not as an uncertain parameter (see §11c).
''')

code(r'''
for prof, pool in SCENARIOS:
    bio = run.metrics(run.cell(prof, "2026", BIO, pool), PARTNERS)
    i16 = run.metrics(run.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)
    fig, axes = plt.subplots(1, 2, figsize=(17, 6.2))
    plots.tornado(axes[0], analysis.sensitivity(run, bio["qaly"], top=14), title="QALYs lost: 2026 biomedical")
    plots.tornado(axes[1], analysis.sensitivity(run, np.log(bio["qaly"] / i16["qaly"]), top=14),
                  title="log(QALY ratio): 2026 biomedical ÷ 2016 ideal")
    fig.suptitle(f"{PROFILE_LABELS[prof]} — {PARTNERS} partners/yr", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    plt.show()
''')

code(r'''
# Top drivers of the HPV-excluded infection-probability comparison, per scenario
for prof, pool in SCENARIOS:
    bio = run.metrics(run.cell(prof, "2026", BIO, pool), PARTNERS)
    i16 = run.metrics(run.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)
    display(Markdown(f"**{PROFILE_LABELS[prof]}**: log ratio of P(any ex-HPV), 2026 biomedical ÷ 2016 ideal"))
    display(analysis.sensitivity(run, np.log(bio["p_any_ex_hpv"] / i16["p_any_ex_hpv"]), top=8)
            [["label", "quality", "basis", "rho"]])
''')

md(r'''
## 11. Scenario and structural sensitivity

Each subsection changes one assumption and re-runs only the cells it affects.
''')

md(r'''
### 11a. How the vaccines are modelled

By default, vaccines protect **per person**: a share VE of vaccinees cannot be infected and the rest face the unvaccinated risk. This matches how trial efficacy is measured, as a per-person reduction in incidence. HPV VE is the efficacy in type-naive recipients (~89%) times the share of 9v-type risk the product covers. The outcome is a **new** vaccine-type infection, so risk acquired before vaccination is not counted.

Two alternatives, which together are the reference model's treatment:

- **Per act**: VE multiplies each act's transmission probability, like a condom. HPV's per-act risk is high, so several encounters with an infected partner wear this protection down and it protects much less.
- **Prior-exposure discount**: VE is multiplied by (1 − the share of 9v-type risk already acquired at vaccination age). This answers a different question: the protection of someone vaccinated at that age, counting types they may already have had. The prior-exposure fractions are grade X; the dataset's default age is 25.
''')

code(r'''
# HPV annual risk and P(any) under each vaccine treatment: 2016 ideal and 2026 biomedical
vaccine_variants = {
    "per person, new infections (default)": {},
    "per act": dict(vaccines="per_act"),
    **{f"per person, prior-exposure discount, age {a}": dict(
        hpv_prior_exposure=True, overrides={"focal_age_at_hpv_vaccination": a}) for a in (15, 25, 35)},
    "per act + prior-exposure discount, age 25 (reference model)": dict(vaccines="per_act", hpv_prior_exposure=True),
}
rows_ = []
for name, kw in vaccine_variants.items():
    r = run if not kw else Model(ds, Options(n_draws=10_000, **kw)).run(eras=["2016", "2026"], native_only=True)
    for prof, pool in SCENARIOS:
        for e, s in [("2016", ideal(pool, "2016")), ("2026", BIO)]:
            m = r.metrics(r.cell(prof, e, s, pool), PARTNERS)
            rows_.append(dict(variant=name, scenario=PROFILE_SHORT[prof],
                              strategy="2016 ideal" if e == "2016" else "2026 bio",
                              hpv=np.median(m["annual_hpv9v"]), p_any=np.median(m["p_any"])))
hpv = pd.DataFrame(rows_)
for col, title in [("hpv", "Median annual HPV (9v types) risk"), ("p_any", "Median P(any infection)")]:
    display(Markdown(f"**{title}**, {PARTNERS} new partners/yr"))
    display(hpv.pivot_table(index="variant", columns=["scenario", "strategy"], values=col, sort=False)
            .style.format(plots.pct))
''')

md(r'''
### 11b. Strategy variants

These are what-if strategies added in memory; the dataset files are unchanged. Each inherits its base strategy's era and pool. Adherence (realistic condom use, typical PrEP adherence) is no longer a variant: every ideal runs at both levels in §3 and §8.
''')

code(r'''
variants = {
    "msm_2016_no_prep": dict(base="ideal_msm_2016_perfect", prep="none"),
    "2026_bio_lenacapavir": dict(base=BIO, prep="lenacapavir"),
    "2026_bio_no_doxypep": dict(base=BIO, doxypep=False),
    "2026_bio_realistic_lenacapavir": dict(base="ideal_2026_biomedical_realistic", prep="lenacapavir"),
}
mv = Model(ds.with_strategies(variants), Options(n_draws=20_000))
rv = mv.run(eras=["2016", "2026"], native_only=True)
sv = rv.summary(partners=[PARTNERS], metrics=("p_any_ex_hpv", "qaly", "untreated_days", "annual_hiv"))
sv = sv[sv.strategy != "none"]
display(sv[["profile", "era", "strategy", "p_any_ex_hpv_median", "qaly_median", "untreated_days_median", "annual_hiv_median"]]
        .set_index(["profile", "era", "strategy"]))
''')

md(r'''
### 11c. Structural choices

- **Acts as uncertainty**: the reference model's treatment of `acts_per_partnership`. All partners in a draw share one act count, and there is no one-act floor.
- **Comonotonic eras**: rows that differ only by era share their quantile. This assumes era estimates share systematic error (e.g. one survey method), which tightens cross-era comparisons.
- **Testing-linked QALYs** (*conjecture*): the burden of curable infections scales with expected time untreated, relative to symptom-driven care alone. This credits screening in health terms. Li et al. QALYs already reflect typical US care, so treat it as an upper bound on testing's health value.
''')

code(r'''
structural = {
    "default": run,
    "acts as uncertainty": Model(ds, Options(acts="uncertainty", min_acts=0)).run(native_only=True),
    "comonotonic eras": Model(ds, Options(era_coupling="comonotonic")).run(native_only=True),
}
rows_ = []
def compare(name, r, prof, pool, m_in, m_out=None):
    bio = r.metrics(r.cell(prof, "2026", BIO, pool), PARTNERS)[m_in]
    i16 = r.metrics(r.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)[m_in]
    rows_.append(dict(variant=name, profile=prof, metric=m_out or m_in,
                      bio_median=np.median(bio), bio_p05=np.quantile(bio, .05), bio_p95=np.quantile(bio, .95),
                      ratio_vs_2016=np.median(bio / i16), p_bio_better=analysis.p_lower(bio, i16)))
for name, r in structural.items():
    for prof, pool in SCENARIOS:
        for m in ("qaly", "p_any_ex_hpv"):
            compare(name, r, prof, pool, m)
for prof, pool in SCENARIOS:
    compare("testing-linked QALYs", run, prof, pool, "qaly_duration_scaled", "qaly")
display(pd.DataFrame(rows_).set_index(["profile", "metric", "variant"]).sort_index())
''')

md(r'''
## 12. Model checks

1. **Reference reproduction.** In reference mode (acts as uncertainty with no floor, vaccines per act, HPV prior-exposure discount, only the reference model's eight pathogens, so without the non-vaccine HPV types, and known-positive partners excluded in every strategy, including the baseline), this code should match `safer-dataset/scripts/reference_output.csv` for the heterosexual scenarios, up to Monte Carlo noise. The draws differ, so the match is not exact. The v0.8 HSV-2 adjustments (assay correction, lower infectiousness of unaware partners) stay on in reference mode, which adds a small HSV-2 difference.
2. **Monte Carlo error.** Bootstrap standard error of the headline medians at 20,000 draws, plus the medians under a different seed.
''')

code(r'''
ref_path = ds.root / "scripts" / "reference_output.csv"
if ref_path.exists():
    ref = pd.read_csv(ref_path, dtype={"era": str})
    hetero = [sc for sc in SCENARIOS if sc[1] in ("msw", "wsm")]
    ref_pathogens = ("hiv", "hsv2", "gonorrhea", "chlamydia", "syphilis", "trichomoniasis", "hpv9v", "hbv")  # the reference model's list
    s_ref = Model(ds, Options(acts="uncertainty", min_acts=0, vaccines="per_act", hpv_prior_exposure=True,
                              pathogens=ref_pathogens, status_disclosure="always")).run(scenarios=hetero).summary(
        metrics=("p_any", "p_any_ex_hpv", "qaly"))
    mm = s_ref.merge(ref, on=["profile", "era", "strategy", "partners"], suffixes=("", "_ref"))
    print(f"matched {len(mm)} of {len(ref)} reference rows")
    for col in ("p_any_median", "p_any_ex_hpv_median", "qaly_median"):
        rel = (mm[col] / mm[col + "_ref"] - 1).abs()
        print(f"  {col:<22} max |rel diff| {rel.max():.3%}   median {rel.median():.3%}")
''')

code(r'''
alt = Model(ds, Options(seed=7)).run(eras=["2016", "2026"], native_only=True)
rows_ = []
for prof, pool in SCENARIOS:
    for e, s in [("2016", ideal(pool, "2016")), ("2026", BIO)]:
        for m in ("qaly", "p_any_ex_hpv"):
            x = run.metrics(run.cell(prof, e, s, pool), PARTNERS)[m]
            y = alt.metrics(alt.cell(prof, e, s, pool), PARTNERS)[m]
            se = analysis.mc_error(x)
            rows_.append(dict(profile=prof, strategy=s, metric=m, median=np.median(x), mc_se=se,
                              rel_se=se / np.median(x), median_seed7=np.median(y)))
display(pd.DataFrame(rows_).set_index(["profile", "strategy", "metric"]))
''')

md(r'''
## 13. Limitations carried into these results

- **Oral sex.** No strategy uses barriers for oral sex, in any era. The heterosexual pools have a single any-site prevalence, with no separate throat prevalence, and kissing and oral–anal sex are not modelled. Oral-route bacterial STIs are probably understated, most of all in the heterosexual pools.
- **Known-positive partners.** The baseline's extra risk from diagnosed partners is small for HSV-2 (~17% in 2026), because about 87% of people with HSV-2 have never been diagnosed. Suppressive HSV therapy and HBV antivirals in diagnosed partners are only roughly allowed for (grade X). HIV disclosure is assumed universal, which understates the baseline's HIV risk if some people with HIV don't disclose.
- **Independence.** Interventions combine multiplicatively and independently, and pathogens are independent within a partner. In the MSM pool, a partner's site infections (urethral, rectal, pharyngeal) are also treated as independent. Real infections are positively correlated, so P(any) is somewhat overstated relative to expected infections.
- **Per-act inputs** for HPV, HBV, trichomoniasis and syphilis are close to guesses; the syphilis prior spans 1–60%. §10 shows how much each matters.
- **MSM partner pool.**
  - Chlamydia and gonorrhea site prevalence rests on one community-venue survey (NHBS 2017, 5 cities). Urethral prevalence is assumed, and pre-2016 eras are scaled.
  - Anal 9v-HPV prevalence and chronic HBV prevalence in MSM are grade X.
  - The pool is MSM in general, not specifically men seeking new partners.
- **PrEP efficacy** uses one high-adherence oral estimate for every route. Protection for receptive anal sex at high adherence may be higher.
- **HPV vaccine.** The model counts new vaccine-type infections in a type-naive person. It ignores natural immunity after a cleared infection and reinfection with the same type. The prior-exposure variant in §11a shows the effect of vaccinating someone who may already have had some types.
- **Consistent-use condom effectiveness** for chlamydia and gonorrhea (aOR 0.42) is a per-person estimate applied here per act.
- **DoxyPEP at the cervicovaginal site** is extrapolated, with a lower bound of zero.
- **Testing** affects only untreated days, not acquisition or burden, except in the conjectural testing-linked QALY variant.
- **No network effects.** 2026 partner-pool prevalence partly reflects everyone else's choices; that is the next model.
''')



def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--execute", action="store_true", help="execute the notebook in place after writing it")
    args = ap.parse_args()
    nb = nbf.v4.new_notebook(cells=cells, metadata={
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python"}})
    nbf.write(nb, NOTEBOOK)
    print(f"wrote {NOTEBOOK.relative_to(ROOT)} ({len(cells)} cells)")
    if args.execute:
        jupyter = pathlib.Path(sys.executable).with_name("jupyter")
        subprocess.run([str(jupyter), "nbconvert", "--to", "notebook", "--execute", "--inplace",
                        "--ExecutePreprocessor.timeout=1200", str(NOTEBOOK)], check=True, cwd=ROOT)


if __name__ == "__main__":
    main()
