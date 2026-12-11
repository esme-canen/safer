"""Generate network.ipynb, the network model, from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_network_notebook.py            # write network.ipynb without outputs
    .venv/bin/python scripts/make_network_notebook.py --execute  # ... and execute it in place (~7 min)

For a quick look while editing, SAFER_NET_DRAWS=400 in the environment runs it with fewer
parameter draws; the committed notebook uses the default (4,000).

The "Findings so far" cell is hand-written from the notebook's own outputs: update it here when
results move.
"""

from __future__ import annotations

from nbgen import Notebook

nb = Notebook("network.ipynb")
md, code = nb.md, nb.code


md(r'''
# The New Safer Sex: the network model

*Risk by how many partners you have and who they are. The companion notebook, `prevention_strategy.ipynb`, compares what you do when you have sex (condoms, PrEP, doxyPEP, vaccines, testing).*

**Question.** How does the risk of a curable STI depend on how many partners someone has, and on who those partners are: how many partners *they* have, whether they test, and what they use?

> **Read this first.**
> - **Version 1 covers the four curable infections only**: chlamydia, gonorrhea, syphilis and trichomoniasis. HIV, HSV-2, hepatitis B and HPV are not here yet (see the TODO at the end), so "any STI" below means any of these four.
> - **Risk does not rise in proportion to partner count.** The model has one parameter for this, fitted to a cohort and checked against three other data sets (§3). It describes how people with many partners differ from people with few. It is not a promise about what happens if *you* add partners and change nothing else.
> - **Levels are checked against cohorts, and they do not all fit** (§5). Gonorrhea is within about 2× in most comparisons; chlamydia and syphilis in PrEP cohorts come out 2–5× too low. Comparisons between kinds of partner are more reliable than absolute percentages.

**Approach.** The strategy model gives every new partner the survey prevalence of an average *person*. But partners are not average people: someone with twenty partners a year is far more likely to be your partner than someone with one, and more likely to be infected. Here, people are grouped into **types**: side (MSM; or women and men) × number of partners × behaviour (screening, condoms, doxyPEP). For each infection the model solves for the prevalence in every type that is consistent with that type's own acquisition rate, and calibrates the overall level to the same survey prevalence the strategy model uses. A person's risk is then read off from who their partners are. Transmission per partnership, natural history and screening come from the strategy model's library and dataset, so both notebooks share their inputs.
''')

md(r'''
## Findings so far (dataset v0.16, default seed)

Medians with 90% intervals over parameter draws unless stated. "Any STI" here means any of chlamydia, gonorrhea, syphilis and (heterosexual only) trichomoniasis. Ratios between kinds of partner are more trustworthy than the percentages: see finding 5.

1. **Risk rises far more slowly than partner count.**
   - In PrEPX, men with more than 50 casual anal partners in six months had 2.47 times the STI rate of men with 1–5. A model in which every partner adds equal exposure gives 40.4 (Table 3.1).
   - Exposure that rises as (partners)^γ fits with γ = 0.30 (95% range 0.225–0.35). Three data sets not used in the fit prefer 0.30 (NHANES), 0.36 (Natsal-3) and 0.23 (Health in Men) (Table 3.2).
   - In the model, people with 20 new partners a year have 1.65 (1.45–1.97) times the risk of people with 2 among MSM who test quarterly and use no condoms, 2.25 (1.79–3.55) times among women and 2.32 (1.79–3.91) times among men with no routine testing (Table 6.1).
   - This describes how people with many partners differ from people with few. It is not what happens to one person who adds partners and changes nothing else.

2. **Who your partners are matters at least as much as how many** (Table 7.1: expected infections relative to the usual mix of partners, for someone with 5 new partners a year).
   - *Their partner count.* MSM: 0.48 (0.32–0.66) if every partner has 0–1 new partners a year, 1.40 (1.05–1.97) if every partner has 50 or more. Women: 0.47 (0.22–0.69) to 2.17 (1.70–3.04). Men: 0.56 (0.29–0.78) to 2.28 (1.65–3.44).
   - *Their routine.* MSM: partners with no routine testing 1.60 (1.45–1.81); partners who test quarterly 0.41 (0.33–0.51); partners who test quarterly and take doxyPEP 0.18 (0.12–0.26). Heterosexual: partners who test yearly 0.62 (0.51–0.74) for women and 0.54 (0.42–0.67) for men.
   - *Their last negative test.* Seven days ago: 0.17 (0.13–0.21) for MSM, 0.16 (0.11–0.25) for women, 0.10 (0.07–0.13) for men. Ninety days ago: 0.62 (0.52–0.71), 0.59 (0.46–0.72), 0.39 (0.30–0.49). A year ago: 0.88 (0.81–0.93), 0.79 (0.69–0.89), 0.78 (0.65–0.89). A recent test is worth a lot and wears off within a year.

3. **One ongoing partner who has other partners can carry as much risk as several new ones; a tested closed group carries very little** (Table 8.1).
   - MSM, quarterly testing: five new partners a year 49% (38%–60%). One ongoing partner who has 5–9 new partners a year and no routine testing: 49% (38%–61%) a year. One ongoing partner with 0–1: 21% (14%–30%).
   - Women, no routine testing: five new partners a year 16% (10%–27%). One ongoing partner with 5–9 partners in the last year: 19% (12%–33%) a year.
   - A member of a closed group: 8.3% (5.5%–12.1%) once if they were not tested on joining and 0.7% (0.4%–1.3%) if they tested negative (MSM; partner had 20–49 partners a year before). For women, 10.1% (6.8%–16.0%) and 0.8% (0.5%–1.4%).

4. **Absolute levels** (Tables 6.1, 6.2), to be read with finding 5.
   - MSM, quarterly testing, no condoms: 32% (24%–41%) a year at 1 new partner, 49% (38%–60%) at 5, 76% (61%–88%) at 50. With doxyPEP, 25% (18%–35%) at 5.
   - Women, no routine testing: 9% (6%–12%) at 1, 16% (10%–27%) at 5, 33% (19%–62%) at 50. Men: 10% (6%–16%), 20% (12%–34%), 40% (22%–73%).
   - At 5 partners, gonorrhea leads for MSM (37%, against 17% for chlamydia and 1.3% for syphilis); trichomoniasis and chlamydia lead for heterosexual men and women.
   - The one-partner levels are high because the calibration loads everything that goes with being sexually active onto each reported new partner (§6).

5. **Validation is mixed: gradients fit, levels often do not** (Tables 5.1, 5.2).
   - *Gradients.* PrEPX hazard ratios 1.50 / 1.85 / 2.41 / 3.11 modelled against 1.54 / 2.19 / 2.32 / 2.47 observed (these set γ). Not fitted: NHANES chlamydia prevalence at one and at two or more partners 1.77% / 4.11% against 1.4% / 3.2%; Natsal-3 women 1.50% / 3.23% / 3.92% against 1.1% / 3.2% / 3.7%.
   - *Levels that fit.* PrEPX gonorrhea: pharyngeal 21.0 against 19.7 diagnoses per 100 person-years, rectal 17.6 against 22.6.
   - *Levels that do not.* PrEPX urethral gonorrhea 21.1 against 7.3; rectal chlamydia 11.5 against 34.3; syphilis 1.5 against 8.0. DoxyPEP standard-care arm, share of quarterly visits with a diagnosis: gonorrhea 14.5% against 20.2%, chlamydia 6.9% against 12.1%, syphilis 0.56% against 2.7%. Health in Men: urethral gonorrhea 2.6–4.8 times too high, chlamydia at 0.38–0.67 of observed. Natsal-3 men with up to two partners: 3–5 times too high.
   - Of the 37 level targets, 19 are within a factor of two.

6. **Partners are only modestly riskier than average people** (Tables 4.3, 4.1). The partners of the most active MSM have 1.37 (1.15–1.95) times the average gonorrhea prevalence; for heterosexual people in the top class the figure is 1.5–2.1. So a riskier partner pool does not by itself explain why the strategy notebook's risks are too low for people with many partners. Here the gap is closed by the calibration multiplier κ, which is about 4–9 and has no clean interpretation.

7. **An unfitted check that fails: the model under-produces rectal infection in MSM** (Table 4.2). Modelled against surveyed rectal prevalence: chlamydia 3.9% against 6.7%, gonorrhea 2.9% against 4.2%. Urethral prevalence comes out higher than the survey value, but NHBS did not test urethral sites, so that survey value is an assumption. Dataset v0.14 replaced the assumed rectal durations with measured ones (ExGen); that made the gonorrhea split worse, so durations are not the explanation. Dataset v0.16 raised the receptive anal chlamydia per-act value (mode 6% → 10%, now extrapolated from vaginal sex because the cited anal estimate did not exist); rectal chlamydia rose from 3.2% to 3.9%, still well short. The suspects are rectal acquisition: the anal per-act values (one from a conference abstract) and routes the model leaves out (oral–anal sex, saliva).

8. **What drives the answers** (Table 9.1). The partner-count gradient depends on γ (rank correlation +0.87) and on like-with-like mixing (+0.40), which is an assumption. The comparison between partners with many and few partners depends on γ (+0.65), the screening gradient (−0.44) and mixing (+0.42). Women's risk at 5 partners depends most on mixing (+0.56). The MSM level depends most on MSM gonorrhea prevalence at the throat and rectum (+0.40, +0.37) and on how long urethral chlamydia lasts untreated (−0.35).

9. **The agent-based check supports the pattern, and shows how fragile the level is** (Tables 10.1, 10.2).
   - Far from the epidemic threshold, simulated prevalence is 0.92–1.00 of the solved value (the 0.92 is women's throat chlamydia, at 0.4% prevalence: about 80 simulated people).
   - At calibrated values, prevalence changes by 10–13% for each 1% change in transmission. Run with the model's own assumptions, the simulation gives 0.68 of the model's prevalence, and a 1% rise in κ restores it.
   - Spreading a partnership's encounters a week apart multiplies prevalence by 7.0 at fixed inputs (κ would need to be 0.66 of its value). Whole-person treatment gives 0.47 (κ × 1.06).
   - After re-fitting κ, prevalence by activity class stays within 0.93–1.11 of the model's pattern, except that spacing encounters out raises the top class to 1.33. Structure the model leaves out mostly changes κ, not the pattern across partner counts, but partnerships that take time concentrate infection further in the most active men.
''')

code(r'''
import os, sys, pathlib, time
sys.path.insert(0, str(pathlib.Path.cwd() / "lib"))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from IPython.display import display

from safer import Dataset, analysis, plots
from safer.network import Network, NetOptions
from safer.abm import simulate, refit, AbmOptions
from safer.plots import PATHOGEN_LABELS, PATHOGEN_COLORS, SLOTS, MUTED, INK

plots.style()
pd.set_option("display.width", 220, "display.max_columns", 40, "display.max_colwidth", 80, "display.float_format", "{:.3g}".format)

N_DRAWS = int(os.environ.get("SAFER_NET_DRAWS", 4000))
ERA = "2026"
ds = Dataset.load()
nw = Network(ds, NetOptions(n_draws=N_DRAWS))
net = nw.net
t0 = time.time()
eqs = {(system, era): nw.solve(system, era) for system in net["systems"] for era in net["eras"]}
print(f"dataset: {len(ds.rows)} rows, {len(ds.targets)} validation targets; {N_DRAWS} draws; "
      f"{len(eqs)} equilibria solved in {time.time() - t0:.0f} s; all converged: {all(e.converged for e in eqs.values())}")

SIDE = {(s, side): spec["label"] for s, sysm in net["systems"].items() for side, spec in sysm["sides"].items()}
CLASS = {s: {c: spec["label"] for c, spec in sysm["classes"].items()} for s, sysm in net["systems"].items()}
BEH = {b: spec["label"] for b, spec in net["behaviours"].items()}
OWN = {("msm", "men"): "quarterly", ("het", "women"): "unscreened", ("het", "men"): "unscreened"}   # default "you" in §6-8


def low1(text):
    """lower-case the first letter only (keeps PrEP, doxyPEP)"""
    return text[0].lower() + text[1:]


def mi(x, pct=False, digits=2):
    """median (5th–95th percentile) of an array of draws"""
    m, lo, hi = np.median(x), np.quantile(x, 0.05), np.quantile(x, 0.95)
    if pct:
        return f"{m:.{digits}%} ({lo:.{digits}%}–{hi:.{digits}%})"
    return f"{m:.{digits + 1}g} ({lo:.{digits + 1}g}–{hi:.{digits + 1}g})"
''')

md(r'''
## 1. Who has how many partners

Each system is split into activity classes. For MSM the classes are new partners per year, from the ARTnet study (one-time partners: a quarter of men have none, half have two or fewer, a quarter have eight or more, and the mean is 8.5). For heterosexual men and women they are the survey categories of the National Survey of Family Growth, partners in the last 12 months, with an assumed number of *new* partners for each. Men report more partners than women, so both are scaled to meet in the middle.

**Exposure** is the column to watch. It is the class's partner count raised to the power γ (§3), in units of one standard partnership (the strategy model's partnership: a median of three encounters). It is what drives both how fast a class acquires infections and how much of everyone's partner pool that class makes up.

Screening rises with activity (Natsal-3: the odds of a chlamydia test in the past year roughly double from one partner to two, and rise again for three or more). Most behaviour shares are assumptions (grade X); §9 shows which ones matter.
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
                   "share of exposure offered": f"{np.median(offered[i]):.0%}"}
            for j, b in enumerate(st.behaviours[s]):
                row[BEH[b]] = f"{np.median(st.beh[s][i, j]):.0%}"
            rows.append(row)
display(pd.DataFrame(rows).fillna("–").set_index(["who", "partners (class)"]).style.set_caption(
    f"Table 1.1. Activity classes in {ERA} (medians over draws). MSM classes are new partners a year; heterosexual classes are partners in the "
    "last 12 months. Exposure = (new partners)^γ, balanced between men and women. The last columns are the share of each class in each behaviour."))
''')

md(r'''
## 2. The model in brief

For each infection and each parameter draw:

- **Mixing.** A share ε of partnerships form within one's own activity class (like with like); the rest are drawn in proportion to the exposure each class offers. ε is an assumption with a wide range (0 to 0.7).
- **Acquisition.** A type's acquisition rate at each body site = κ × its exposure × the chance that one standard partnership with a random partner infects that site. That chance uses the partner type's prevalence at each of *their* sites and the strategy model's per-partnership transmission (acts, encounter counts, condoms, doxyPEP).
- **Prevalence.** A type's prevalence at a site = acquisition rate × how long an infection there goes untreated, given how often that type screens.
- **Solve.** Acquisition depends on partners' prevalence and prevalence depends on acquisition, so the two are solved together.
- **Calibrate.** κ is one multiplier per infection and system, set in every draw so that population prevalence equals that draw's survey prevalence (NHANES for the heterosexual system; the NHBS venue survey, by site, for MSM).

Chlamydia and gonorrhea are tracked per site: urethra, rectum, throat, cervix/vagina. Syphilis and trichomoniasis are one infection per person. A partnership's condom use is the average of the two people's; doxyPEP protects the person who takes it.

Partnerships are instantaneous in this model. §10 uses a simulation of individual people to check the maths and to see what changes when partnerships take time.
''')

md(r'''
## 3. Risk rises much more slowly than partner count

The first version of this model had every partner add the same exposure. It failed against cohort data, badly, and in a consistent direction.

In **PrEPX** (2,981 MSM on PrEP in Melbourne, tested about quarterly), men who reported more than 50 casual anal partners in six months had 2.5 times the STI rate of men who reported 1–5. Proportional exposure predicts about 40 times. The **Health in Men** cohort (Sydney) shows the same flat gradient, and so does chlamydia prevalence by number of partners in **NHANES** (US) and **Natsal-3** (Britain).

So the model has an **exposure elasticity γ**: someone with *N* new partners a year has the exposure of *N*^γ standard partnerships. γ = 1 is proportional. The cell below fits γ to the four PrEPX hazard ratios and then asks the other three data sets, which were not used in the fit, what γ they prefer.

Why would exposure rise so slowly? The data cannot say. Likely reasons: people with many partners have fewer encounters with each, and less of the riskiest sex with each; people with few *new* partners still have ongoing partners; and partner counts are reported with error. All of these are differences *between people*. If you add partners without changing what you do with each one, your own risk may rise faster than this.
''')

code(r'''
def loglik(table, measure):
    """log of the draw-averaged likelihood of a cohort's targets: each observed value is taken as
    log-normal around the model's, with the standard error implied by its 95% interval"""
    rows_ = table[(table.measure == measure) & table.obs_low.notna() & table.draws.notna()]
    ll = sum(-0.5 * ((np.log(r.observed) - np.log(r.draws)) / ((np.log(r.obs_high) - np.log(r.obs_low)) / 3.92)) ** 2 for r in rows_.itertuples())
    return float(np.log(np.mean(np.exp(ll))))

def him_slope(table, col):
    """mean slope of log incidence on log partners across the Health in Men bands (2-5 and up)"""
    b = table[(table.band != "all") & (table.band != "1–1")]
    return float(np.mean([np.polyfit(np.log(g.partners_per_year.values), np.log(g[col].values), 1)[0] for _, g in b.groupby(["pathogen", "site"])]))

GRID = np.round(np.arange(0.10, 0.5001, 0.025), 3)
scan, hr_at = [], {}
for gam in list(GRID) + [0.7, 1.0]:
    n2 = Network(ds, NetOptions(n_draws=300, elasticity=float(gam)))
    prepx = n2.solve("msm", "2016").validate("prepx")
    het = n2.solve("het", "2016")
    him = n2.solve("msm", "2006").validate("him")
    hr_at[gam] = prepx[prepx.measure == "hazard_ratio"]
    scan.append({"γ": gam, "PrEPX: model hazard ratio, >50 vs 1–5 partners": hr_at[gam].model.iloc[-1],
                 "PrEPX hazard ratios (fitted)": loglik(prepx, "hazard_ratio"),
                 "NHANES prevalence by partners": loglik(het.validate("nhanes_2007_2012"), "prevalence_pct"),
                 "Natsal-3 prevalence by partners": loglik(het.validate("natsal3"), "prevalence_pct"),
                 "Health in Men: model slope": him_slope(him, "model")})
scan = pd.DataFrame(scan).set_index("γ")
obs_slope = him_slope(him, "observed")
display(scan.loc[[0.1, 0.2, 0.25, 0.275, 0.3, 0.35, 0.4, 0.5, 0.7, 1.0]].style.format("{:.3g}").format_index("{:.3g}").set_caption(
    "Table 3.1. Scanning the exposure elasticity γ. Column 1: the model's hazard ratio for the top PrEPX band (observed: 2.47). "
    "Columns 2–4: log-likelihood of each data set (higher is better; only column 2 is used to set γ). "
    f"Column 5: the model's slope of log incidence on log partners in Health in Men (observed: {obs_slope:.2f})."))

fit = []
for col in ["PrEPX hazard ratios (fitted)", "NHANES prevalence by partners", "Natsal-3 prevalence by partners"]:
    w = np.exp(scan.loc[GRID, col] - scan.loc[GRID, col].max()); w = w / w.sum(); cdf = np.cumsum(w.values)
    fit.append({"data set": col, "γ (posterior mean)": float((w * GRID).sum()),
                "95% range": f"{GRID[np.searchsorted(cdf, 0.025)]:.3g}–{GRID[min(len(GRID) - 1, np.searchsorted(cdf, 0.975))]:.3g}"})
fit.append({"data set": "Health in Men incidence gradient", "γ (posterior mean)": float(np.interp(obs_slope, scan.loc[GRID, "Health in Men: model slope"], GRID)),
            "95% range": "slope match; no interval"})
g_row = ds.rows[ds.match("partner_exposure_elasticity")]
fit.append({"data set": "dataset row used in every other section", "γ (posterior mean)": float(g_row["mode"]), "95% range": f"{g_row['low']}–{g_row['high']} (PERT)"})
display(pd.DataFrame(fit).set_index("data set").style.format({"γ (posterior mean)": "{:.2f}"}).set_caption(
    "Table 3.2. The exposure elasticity each data set prefers (uniform prior on 0.10–0.50). Only the first row was used to set the dataset value."))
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
ax.set_ylabel("STI rate relative to men with 1–5 partners in 6 months (log scale)")
ax.set_title("Figure 3.1. More partners, but nowhere near proportionally more infections", loc="left")
ax.legend(frameon=False, loc="upper left")
plt.show()
''')

md(r'''
## 4. Calibration: what the population looks like once the model is solved

**The multiplier κ** (Table 4.1) is whatever it takes to reproduce survey prevalence. It is between about 4 and 9 for every infection in both systems: with γ well below 1, the inputs alone produce too little transmission to sustain the prevalence the surveys find. Do not read its size as a measurement. A man with 80 partners a year counts as fewer than four standard partnerships, so κ has to scale that back up; it also stands in for everything the model leaves out (ongoing partners, partnerships that take time). And §10 shows that near these prevalence levels a 1% change in transmission moves prevalence by more than 10%, so κ is pinned down tightly by the surveys while saying little about any one input.

**Unfitted checks** (Table 4.2). Only the *total* is fitted: for MSM the sum over three sites, for the heterosexual system the sum over the two sexes. How that total divides between sites and sexes is the model's own, so it can be compared with the surveys.

**Average person against average partner** (Table 4.3) is the point the strategy model missed. With γ near 0.28 the gap is modest: the strategy model's too-low risks for people with many partners were not mainly a partner-prevalence problem.
''')

code(r'''
rows = []
for (system, era), eq in eqs.items():
    for k in eq.pathogens:
        rows.append({"system": net["systems"][system]["label"], "infection": PATHOGEN_LABELS[k], "era": era, "κ": mi(eq.kappa[k])})
display(pd.DataFrame(rows).pivot(index=["system", "infection"], columns="era", values="κ").style.set_caption(
    "Table 4.1. Calibration multiplier κ on the acquisition rate, median (90% interval). 1 = the inputs reproduce survey prevalence unaided."))

rows = []
for system in net["systems"]:
    eq = eqs[(system, ERA)]
    for k in eq.pathogens:
        survey = nw.survey_prevalence(k, system, ERA)
        for s in eq.st.sides:
            for x in eq.comps[k][s]:
                rows.append({"who": SIDE[(system, s)], "infection": PATHOGEN_LABELS[k], "site": x,
                             "survey": mi(survey[s][x], pct=True) if x in survey[s] else "no survey value",
                             "model": mi(eq.population_prevalence(k, s, x), pct=True)})
display(pd.DataFrame(rows).set_index(["who", "infection", "site"]).style.set_caption(
    f"Table 4.2. Population prevalence by site, {ERA}: survey input vs solved model, median (90% interval). Only totals are fitted "
    "(MSM: the sum over sites; heterosexual: the sum over women and men), so the split is an unfitted check."))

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
    f"Table 4.3. Any-site prevalence in {ERA}: an average person on the partner side, and how many times higher prevalence is among the "
    "actual partners of people in the lowest and highest activity class (paired ratio, median and 90% interval)."))
''')

code(r'''
# Any-site prevalence by activity class
panels = [("msm", "men"), ("het", "women"), ("het", "men")]
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
for ax, (system, s) in zip(axes, panels):
    eq = eqs[(system, ERA)]
    xs = np.arange(len(eq.st.classes))
    for k in eq.pathogens:
        p = 100 * eq.class_prevalence(k, s)
        ax.fill_between(xs, np.quantile(p, 0.05, axis=1), np.quantile(p, 0.95, axis=1), color=PATHOGEN_COLORS[k], alpha=0.13, lw=0)
        ax.plot(xs, np.median(p, axis=1), color=PATHOGEN_COLORS[k], marker="o", ms=4, lw=1.8, label=PATHOGEN_LABELS[k])
    ax.set_yscale("log"); ax.set_xticks(xs, [CLASS[system][c] for c in eq.st.classes])
    ax.set_xlabel("new partners per year" if system == "msm" else "partners in the last 12 months")
    ax.set_title(SIDE[(system, s)], loc="left")
axes[0].set_ylabel("prevalence at any site, % (log scale)")
axes[1].legend(frameon=False, fontsize=8, loc="lower right")      # the heterosexual panels have all four infections
fig.suptitle(f"Figure 4.1. Prevalence by activity class, {ERA}: median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## 5. Validation against cohorts and surveys

Each row below is a published number the model was **not** calibrated to, with two exceptions: the four PrEPX hazard ratios set γ, and the survey prevalence totals set κ. Everything else is a test.

How each comparison is made:

- **Cohort incidence** counts *diagnoses*. The model's new infections are multiplied by the chance an infection is diagnosed before it clears under the cohort's own testing schedule. Cohort members are modelled as people with the reported number of partners (six-month or three-month counts are annualised), behaving like the type named in `network.yaml`.
- **Whole-cohort** rows average over the cohort's reported spread of partner counts. Health in Men did not report that spread, so only its bands are compared.
- **Survey prevalence** rows compare the model's genital prevalence in the matching activity classes.

Caveats: PrEPX and Health in Men are Australian and Natsal-3 is British, while the model's populations are calibrated to US surveys. PrEP cohorts select for people at high risk in ways partner counts do not capture.
''')

code(r'''
val = pd.concat([eqs[(c["system"], c["era"])].validate(name) for name, c in net["cohorts"].items()], ignore_index=True)
val["cohort_label"] = val.cohort.map(lambda c: net["cohorts"][c]["label"].split(":")[0])
val["ratio"] = val.model / val.observed.where(val.observed > 0)
UNIT = {"incidence_per_100py": "diagnoses per 100 person-years", "prevalence_pct": "prevalence, %", "hazard_ratio": "hazard ratio vs lowest band",
        "quarterly_share": "% of quarterly visits with a diagnosis"}

def show(v):
    obs = [f"{r.observed:.3g}" + (f" ({r.obs_low:.3g}–{r.obs_high:.3g})" if np.isfinite(r.obs_low) else "") for r in v.itertuples()]
    mod = ["partner spread not reported" if not np.isfinite(r.model) else f"{r.model:.3g} ({r.model_p05:.3g}–{r.model_p95:.3g})" for r in v.itertuples()]
    who = v.sex.map({"f": "women", "m": "men", "both": "both sexes", "": ""})
    return pd.DataFrame({"cohort": v.cohort_label.values, "measure": v.measure.map(UNIT).values, "infection": v.pathogen.values,
                         "site": (v.site + np.where(who != "", ", " + who, "")).values, "partners (band)": v.band.values,
                         "observed": obs, "model": mod, "model ÷ observed": [f"{x:.2f}" if np.isfinite(x) else "–" for x in v.ratio]})

display(show(val).set_index(["cohort", "measure", "infection", "site", "partners (band)"]).style.set_caption(
    "Table 5.1. Observed (95% interval where reported) vs modelled (median and 90% interval over draws). "
    "Partner bands are counts over the cohort's recall period (PrEPX and Health in Men: 6 months; surveys: 12 months)."))

ok = val[np.isfinite(val.ratio)]
rows = []
for (label, measure), g in ok.groupby(["cohort_label", "measure"], sort=False):
    rows.append({"cohort": label, "measure": UNIT[measure], "targets": len(g), "within 2×": int(((g.ratio > 0.5) & (g.ratio < 2)).sum()),
                 "median model ÷ observed": g.ratio.median(), "lowest": g.ratio.min(), "highest": g.ratio.max()})
display(pd.DataFrame(rows).set_index(["cohort", "measure"]).style.format({"median model ÷ observed": "{:.2f}", "lowest": "{:.2f}", "highest": "{:.2f}"}).set_caption(
    "Table 5.2. How close the model comes, by cohort and measure. The PrEPX hazard ratios were used to set γ; all other rows are tests."))
''')

code(r'''
# Observed vs modelled, every target with a model value
fig, ax = plt.subplots(figsize=(7.4, 6.6))
floor = 0.3
for i, (label, g) in enumerate(val[np.isfinite(val.model)].groupby("cohort_label", sort=False)):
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
ax.set_title("Figure 5.1. Model against observation. Grey band: within 2×.\nOpen ‘<’ marks an observed value of zero.", loc="left")
ax.legend(frameon=False, fontsize=8, loc="upper left")
plt.show()
''')

md(r'''
## 6. Risk against your number of partners

The chart shows the chance of at least one curable STI in a year for someone with a given number of new partners, whose partners are drawn the way the model says people at that level meet each other (interpolated between activity classes, so the curves have no steps). Infections are counted per person: one partnership that infects two body sites is one infection. Lines are what the person does themselves:

- **No routine testing**: condoms at the survey rate for the era and pool, care only when symptomatic.
- **Yearly testing**: the same, plus a yearly screen. Testing does not change acquisition here, so this line sits on the first; it is omitted.
- **Quarterly testing, no condoms**: PrEP-style care.
- **Quarterly testing + doxyPEP**, no condoms. DoxyPEP's effect on vaginal exposure is extrapolated from trials in men and transgender women (see the strategy notebook).

The dashed line is what proportional risk would look like, starting from the one-partner level: the gap between it and the curves is §3's finding.

**How to read the left end.** These curves describe *people who report N new partners a year*. The level at one partner is several times what the strategy notebook gives for a single new partnership, because the calibration (κ) loads onto each reported new partner everything else that goes with being sexually active: ongoing partners, repeat encounters, uncounted partners. Read the curves as "people like this get infected this often", not as the cost of one extra partner.
''')

code(r'''
NS = np.array([1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 75, 100])
LINES = [("unscreened", SLOTS[0], "no routine testing, condoms at survey rate"), ("quarterly", SLOTS[1], "quarterly testing, no condoms"),
         ("quarterly_doxy", SLOTS[2], "quarterly testing + doxyPEP, no condoms")]
curve = {}
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4), sharey=True)
for ax, (system, s) in zip(axes, panels):
    eq = eqs[(system, ERA)]
    for own, color, label in LINES:
        r = np.stack([eq.annual_risk(s, n, own)["any"] for n in NS])
        curve[(system, s, own)] = r
        ax.fill_between(NS, 100 * np.quantile(r, 0.05, axis=1), 100 * np.quantile(r, 0.95, axis=1), color=color, alpha=0.13, lw=0)
        ax.plot(NS, 100 * np.median(r, axis=1), color=color, lw=2, label=label)
    p1 = np.median(curve[(system, s, "unscreened")][0])
    ax.plot(NS, 100 * (1 - (1 - p1) ** NS), color=MUTED, lw=1.2, ls="--", label="if risk were proportional to partners")
    ax.set_xscale("log"); ax.set_xticks([1, 3, 10, 30, 100], ["1", "3", "10", "30", "100"])
    ax.set_xlabel("new partners per year (log scale)"); ax.set_title(SIDE[(system, s)], loc="left"); ax.set_ylim(0, 100)
axes[0].set_ylabel("chance of ≥1 curable STI in a year, %")
axes[0].legend(frameon=False, fontsize=8, loc="upper left")
fig.suptitle(f"Figure 6.1. Annual risk of any curable STI by number of new partners, {ERA}: median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()

rows = []
for (system, s) in panels:
    for own, _, label in LINES:
        r = curve[(system, s, own)]
        row = {"who": SIDE[(system, s)], "what they do": label}
        for n in (1, 2, 5, 15, 50):
            row[f"{n} partner" + ("s" if n > 1 else "")] = mi(r[list(NS).index(n)], pct=True, digits=0)
        row["20 partners ÷ 2 partners"] = mi(r[list(NS).index(20)] / r[list(NS).index(2)])
        rows.append(row)
display(pd.DataFrame(rows).set_index(["who", "what they do"]).style.set_caption(
    f"Table 6.1. Chance of at least one curable STI in a year, {ERA}: median (90% interval). Last column: paired ratio of 20 partners to 2."))

rows = []
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    r = eq.annual_risk(s, 5, OWN[(system, s)])
    rows.append({"who": SIDE[(system, s)], "what they do": BEH[OWN[(system, s)]], **{PATHOGEN_LABELS[k]: mi(r[k], pct=True, digits=1) for k in eq.pathogens},
                 "any of these": mi(r["any"], pct=True, digits=0)})
t62 = pd.DataFrame(rows).fillna("not modelled").set_index(["who", "what they do"])
display(t62[[c for c in t62.columns if c != "any of these"] + ["any of these"]].style.set_caption(
    f"Table 6.2. Annual risk by infection at 5 new partners a year, {ERA}: median (90% interval)."))
''')

md(r'''
## 7. Who your partners are

Here the person is held fixed, at 5 new partners a year, and their partners are changed. Each row replaces *all* their partners with one kind and gives the paired ratio to the usual mix. A ratio of 2 means twice the expected infections per year.

- **Partner's own partner count.** All partners from one activity class.
- **Partner's routine.** All partners with one screening and prevention behaviour.
- **Partner's last test.** All partners tested negative for everything that many days ago. A test clears what it finds; after it, the partner drifts back towards their type's usual prevalence. This is the model's version of "we both got tested first".
''')

code(r'''
DAYS = [7, 30, 90, 365]
who_rows, ratios = [], {}
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    own, s2 = OWN[(system, s)], eq.st.partner[s]
    base = eq.annual_risk(s, 5, own)
    variants = [("partner's own partner count", CLASS[system][c] + (" a year" if system == "msm" else " in the last 12 months"), dict(partner_class=c)) for c in eq.st.classes]
    variants += [("partner's routine", BEH[b], dict(partner_behaviour=b)) for b in eq.st.behaviours[s2]]
    variants += [("partner's last negative test", f"{d} days ago", dict(days_since_test=d)) for d in DAYS]
    for group, label, kw in variants:
        r = eq.annual_risk(s, 5, own, **kw)
        ratio = r["infections"] / base["infections"]
        ratios[(system, s, group, label)] = ratio
        who_rows.append({"you": f"{SIDE[(system, s)]}, 5 partners a year, {low1(BEH[own])}", "what varies": group, "all your partners are": label,
                         "chance of ≥1 curable STI": mi(r["any"], pct=True, digits=0), "expected infections ÷ usual mix": mi(ratio)})
    who_rows.append({"you": f"{SIDE[(system, s)]}, 5 partners a year, {low1(BEH[own])}", "what varies": "(reference)", "all your partners are": "the usual mix",
                     "chance of ≥1 curable STI": mi(base["any"], pct=True, digits=0), "expected infections ÷ usual mix": "1"})
display(pd.DataFrame(who_rows).set_index(["you", "what varies", "all your partners are"]).style.set_caption(
    f"Table 7.1. Risk by kind of partner, {ERA}: median (90% interval); ratios are paired on the same draws."))

fig, axes = plt.subplots(1, 3, figsize=(13.5, 5.6), sharex=True)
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
    ax.set_title(SIDE[(system, s)], loc="left"); ax.set_xlabel("expected infections ÷ usual mix of partners (log scale)")
handles = [plt.Line2D([], [], color=c, marker="o", lw=2, label=g) for g, c in GROUP_COLOR.items()]
fig.legend(handles=handles, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.04))
fig.suptitle(f"Figure 7.1. Relative risk by kind of partner, {ERA} (you: 5 new partners a year): median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## 8. New partners, ongoing partners and closed groups

Three kinds of exposure, for the same person:

- **Five new partners a year** from the usual mix (§6).
- **One ongoing partner who has other partners.** Sex about weekly (an assumption). Every infection the partner picks up elsewhere can be passed on before it is found or clears. The risk is per year, and it depends on the partner's own partner count and screening.
- **One member of a closed group**: nobody in the group has outside partners. Only an infection they brought in can reach you. If they tested negative on joining, only what the test missed remains; this is a one-off risk, not a yearly one.

Risk here is the chance of acquiring at least one of the infections from that one source.
''')

code(r'''
def any_of(ps):
    return 1 - np.prod([1 - p for p in ps], axis=0)

rows = []
for (system, s), partner_types in [(("msm", "men"), [("p0_1", "unscreened"), ("p5_9", "unscreened"), ("p5_9", "quarterly"), ("p20_49", "unscreened"), ("p20_49", "quarterly"), ("p20_49", "quarterly_doxy")]),
                                   (("het", "women"), [("p0_1", "unscreened"), ("p2", "unscreened"), ("p2", "annual"), ("p5_9", "unscreened"), ("p5_9", "annual")]),
                                   (("het", "men"), [("p0_1", "unscreened"), ("p2", "unscreened"), ("p2", "annual"), ("p5_9", "unscreened"), ("p5_9", "annual")])]:
    eq = eqs[(system, ERA)]
    own = OWN[(system, s)]
    you = f"{SIDE[(system, s)]}, {low1(BEH[own])}"
    rows.append({"you": you, "source": "5 new partners a year, usual mix", "partner": "–", "chance of ≥1 curable STI": mi(eq.annual_risk(s, 5, own)["any"], pct=True, digits=1), "period": "per year"})
    for c, b in partner_types:
        label = f"{CLASS[system][c]} partners, {low1(BEH[b])}"
        rows.append({"you": you, "source": "1 ongoing partner who has other partners", "partner": label, "period": "per year",
                     "chance of ≥1 curable STI": mi(any_of([eq.ongoing_partner(k, s, own, c, b) for k in eq.pathogens]), pct=True, digits=1)})
    for c, b in partner_types[-2:-1]:
        label = f"{CLASS[system][c]} partners before joining, {low1(BEH[b])}"
        for tested in (False, True):
            rows.append({"you": you, "source": "1 member of a closed group, " + ("tested negative on joining" if tested else "not tested on joining"), "partner": label, "period": "once",
                         "chance of ≥1 curable STI": mi(any_of([eq.closed_group_member(k, s, own, c, b, tested) for k in eq.pathogens]), pct=True, digits=1)})
display(pd.DataFrame(rows).set_index(["you", "source", "partner"]).style.set_caption(
    f"Table 8.1. New, ongoing and closed-group exposure, {ERA}: median (90% interval). Partner classes are their new partners a year (MSM) or partners in the last 12 months (heterosexual)."))
''')

md(r'''
## 9. What drives the answers

Rank correlation between each sampled input and four outputs, over the parameter draws. A large value means the output's uncertainty comes mostly from that input. Grade-X inputs near the top are research priorities, not findings.
''')

code(r'''
m = eqs[("msm", ERA)]; h = eqs[("het", ERA)]
outputs = {
    "MSM: annual risk at 5 partners (quarterly testing, no condoms)": m.annual_risk("men", 5, "quarterly")["infections"],
    "MSM: risk at 20 partners ÷ risk at 2": m.annual_risk("men", 20, "quarterly")["infections"] / m.annual_risk("men", 2, "quarterly")["infections"],
    "MSM: partners with 50+ partners ÷ partners with 0–1": m.annual_risk("men", 5, "quarterly", partner_class="p50plus")["infections"] / m.annual_risk("men", 5, "quarterly", partner_class="p0_1")["infections"],
    "Women: annual risk at 5 partners (no routine testing)": h.annual_risk("women", 5, "unscreened")["infections"],
}
tables = []
for name, out in outputs.items():
    sens = analysis.sensitivity(nw, out, top=7)
    tables.append(sens.assign(output=name)[["output", "input", "quality", "basis", "rho"]])
display(pd.concat(tables).set_index(["output", "input"]).style.format({"rho": "{:+.2f}"}).set_caption(
    f"Table 9.1. The seven inputs with the largest rank correlation (rho) with each output, {ERA}. Quality: A–C evidence grades, X = assumption."))
''')

md(r'''
## 10. Agent-based check

A simulation of individual people (`lib/safer/abm.py`). It is not calibrated separately and produces no headline numbers: it takes one parameter draw from the solved model, with the same types, mixing, exposure rates, κ, per-encounter transmission and natural history, and plays it forward week by week.

**First, the maths (Table 10.1).** Far from the epidemic threshold (γ = 1 and no calibration, where gonorrhea among MSM would be several times as common as it is), the simulation should reproduce the solved prevalence. This also tests two shortcuts in the equilibrium: body sites within a person are independent, and a partner's infected sites combine independently.

**Then, structure (Table 10.2).** At the calibrated values, three variants:

- **As the model assumes:** all of a partnership's encounters at one instant; each site treated on its own.
- **Encounters a week apart:** partnerships now last for weeks, overlap with others, and a partner can be infected or cured partway through.
- **Whole-person treatment:** a diagnosis at one site clears every site, as in real care.

Calibrated prevalence sits close to the threshold where an infection can only just sustain itself, so prevalence at fixed inputs swings widely with small changes (the table gives the steepness). The fair comparison is therefore at equal population prevalence: for each variant, the factor on κ that restores the model's prevalence, and then whether the pattern of prevalence across activity classes still matches the model's.
''')

code(r'''
t0 = time.time()
rows = []
far = Network(ds, NetOptions(n_draws=8, elasticity=1.0, calibrate=False))
for system, k in [("msm", "gonorrhea"), ("het", "chlamydia")]:
    eq = far.solve(system, ERA)
    r = simulate(eq, k, 0, AbmOptions(population=20000, years=20, burn_in=8, dt_days=3.5))
    for row in r[r.cls == "all"].itertuples():
        rows.append({"system": net["systems"][system]["label"], "infection": PATHOGEN_LABELS[k], "who": SIDE[(system, row.side)], "site": row.site,
                     "solved": f"{row.equilibrium:.2%}", "simulated": f"{row.simulated:.2%}", "simulated ÷ solved": row.simulated / row.equilibrium})
display(pd.DataFrame(rows).set_index(["system", "infection", "who", "site"]).style.format({"simulated ÷ solved": "{:.2f}"}).set_caption(
    "Table 10.1. Verification far from threshold (γ = 1, κ = 1, one parameter draw): population prevalence, solved vs simulated "
    "(20,000 people per side, 12 years after an 8-year run-in)."))

eq, k = eqs[("msm", ERA)], "gonorrhea"
d = int(np.argsort(eq.kappa[k])[len(eq.kappa[k]) // 2])          # the draw with the median κ
base = dict(population=30000, years=40, burn_in=15)
VARIANTS = [("as the model assumes", AbmOptions(**base)),
            ("encounters a week apart", AbmOptions(**base, spacing_days=7)),
            ("whole-person treatment", AbmOptions(**base, treat_all_sites=True))]
rows = []
for label, opt in VARIANTS:
    same = simulate(eq, k, d, opt)
    tot = same[same.cls == "all"]
    factor, r, slope = refit(eq, k, d, opt)
    rtot = r[r.cls == "all"]
    pop = rtot.simulated.sum() / rtot.equilibrium.sum()
    g = r[r.cls != "all"].groupby("cls", sort=False)[["simulated", "equilibrium"]].sum()
    rows.append({"variant": label, "prevalence at the model's inputs ÷ model": tot.simulated.sum() / tot.equilibrium.sum(),
                 "factor on κ that restores it": factor, "% change in prevalence per 1% change in κ": slope,
                 **{f"class {CLASS['msm'][c]}": g.simulated[c] / g.equilibrium[c] / pop for c in eq.st.classes}})
t102 = pd.DataFrame(rows).set_index("variant")
display(t102.style.format({c: "{:.0f}" if c.startswith("%") else "{:.2f}" for c in t102.columns}).set_caption(
    f"Table 10.2. Gonorrhea among MSM, {ERA}, at the draw with the median κ (30,000 people, 25 years after a 15-year run-in). "
    "Column 1: simulated ÷ solved population prevalence with the model's inputs unchanged. Column 2: the factor on κ that brings the simulation "
    "back to the model's prevalence. Column 3: how steeply simulated prevalence responds to κ. Class columns: after that re-fit, each class's "
    "prevalence relative to the model's, divided by the same ratio for the whole population. Values near 1 mean the pattern across partner counts survives."))
print(f"simulations: {time.time() - t0:.0f} s")
''')

md(r'''
## 11. Limitations

- **Curable infections only.** HIV, HSV-2, hepatitis B and HPV are not modelled here, so "any STI" understates total risk, and the comparison with the strategy notebook's P(any), with or without HPV, cannot be made yet.
- **The exposure elasticity is a pattern between people, not a mechanism.** It was fitted to one cohort and agrees with three other data sets, but the model does not know *why* exposure rises slowly with partner count. Fewer encounters per partner, less risky sex per partner, ongoing partners among people with few new ones, and misreported counts would all produce it. It does not tell one person what adding partners would do.
- **Levels in PrEP cohorts are too low for chlamydia and syphilis** (§5). Partner count does not capture what makes PrEP users higher risk. The likeliest missing piece is that people sort by behaviour: condomless, frequently tested people partner with each other. In this model behaviour does not affect whom you meet within an activity class.
- **Site pattern.** The model under-produces rectal chlamydia and gonorrhea in MSM against the survey (Table 4.2). Measured rectal durations (v0.14) did not fix it, so rectal acquisition is the suspect: anal per-act values and routes not modelled (oral–anal sex, saliva). The urethral survey values it is compared with are themselves assumed.
- **Partnerships are instantaneous** in the solved model. The simulation shows that partnership timing changes how much transmission the inputs produce by a large factor, which the calibration absorbs, and tilts the class pattern somewhat (§10).
- **κ has no clean reading.** It is a fitted constant of about 4–9, sensitive to γ and to structure (Table 4.1, §10). Per-partnership risk for one new partner is therefore several times the strategy notebook's, and the two notebooks' absolute levels should not be mixed.
- **The populations sit close to the point where an infection can only just sustain itself**, as any model calibrated to prevalence of a few percent does. Prevalence then responds more than tenfold to small changes in transmission (Table 10.2), so the model would predict large community effects from modest changes in behaviour. That is untested.
- **The MSM survey is a venue sample** and probably over-represents men with many partners, but its prevalence is applied to all MSM, including the 38% with at most one new partner a year. Absolute risk for MSM with few partners is probably too high.
- **Behaviour by activity class is mostly assumed**: screening shares, the PrEP-style quarterly share, doxyPEP uptake and the screening gradient are grade X or C.
- **No age structure**, no geography, no race or ethnicity, and one mixing parameter. Chlamydia is concentrated in the young; the classes mix ages.
- **Heterosexual data stop at "five or more" partners.** There is no validation target for heterosexual people with many partners, and the upper classes rest on assumptions.
- **MSM activity comes from an online convenience sample** (ARTnet), which reports quartiles and a mean but not the upper tail.
- **Countries differ.** Three of the five validation sources are Australian or British; the populations are calibrated to US surveys.
- **Condom use in a partnership is the mean of the two people's**, and realistic condom use is the pool-wide survey value, which already includes people who never use them.
- **Testing changes how long an infection lasts, and through that everyone's prevalence**, but the person's own acquisition risk in §6 does not depend on their own testing.
- **Body sites within a person are independent** in the solved population model, and treatment at one site does not clear the others. The simulation finds this matters little once κ is re-fitted (§10).
- **Syphilis and trichomoniasis in the heterosexual system** are calibrated to very low prevalence; the model treats them as sustained within the heterosexual classes, when in reality bridging from other networks matters.
''')

md(r'''
## 12. TODO

Coming up, roughly in order:

1. **Rectal acquisition in MSM** (finding 7): add oral–anal transmission and revisit the anal per-act values, then re-check the site split.
2. **The other infections.** HPV next (it clears, so the same equilibrium approach works), then HSV-2, HIV and hepatitis B, which need cumulative exposure over years of activity. HIV also needs partner status modelled directly: diagnosed and suppressed, on PrEP, time since last test. After that, P(any) with and without HPV and QALYs, comparable with the strategy notebook.
3. **Sorting by behaviour.** Let condomless, frequently tested people partner preferentially with each other (PrEP sorting). This is the first candidate for closing the chlamydia and syphilis gap in PrEP cohorts.
4. **A mechanism for the exposure elasticity.** Replace N^γ with something that can be checked: encounters per partner that fall with partner count (a sex-act budget), ongoing partners in the population model, and reporting error in partner counts. The simulation in §10 is the place to test each.
5. **Feed this back into the strategy model.** Offer class-specific partner prevalence as partner pools there, so its absolute risks stop being too low for people with many partners.
6. **More and better validation targets.** Heterosexual cohorts with many partners (clinic attendees), US MSM cohorts by partner number, EXPLORE and the Amsterdam cohort when HIV is added, the partner-count spread for Health in Men, and Natsal-3's HPV table.
7. **Replace assumed behaviour inputs**: screening and PrEP use by partner count (AMIS, NHBS), doxyPEP uptake, heterosexual screening coverage, and the tail of the MSM partner distribution. Read the two AMIS sources in full (their rows were taken from summaries and are marked unverified).
8. **Calibrate MSM prevalence to the surveyed sample, not the whole population**: the venue survey over-represents men with many partners, so weight the model's classes the way the survey sampled them.
9. **Activity that changes over time.** People move between activity classes; long-lasting infections acquired in a busy period persist into a quiet one. This is another route to a flat gradient.
10. **Age structure**, at least young and older adults, for chlamydia.
11. **Simulation follow-ups**: re-fit across several draws and for chlamydia; ongoing partnerships with concurrency; whole-person treatment in the solved model if it proves to matter.
12. **Community-level questions** the solved model can already pose: what happens to everyone's risk if more people test quarterly or use doxyPEP.
13. **Fit γ and ε jointly**, with weights on the draws, once there are more gradient targets; γ may differ between the MSM and heterosexual systems.
''')


def main():
    nb.main(__doc__, timeout=3600)


if __name__ == "__main__":
    main()
