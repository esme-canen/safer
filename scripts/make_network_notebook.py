"""Generate network.ipynb, the network model, from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_network_notebook.py              # write network.ipynb without outputs
    .venv/bin/python scripts/make_network_notebook.py --execute    # ... and execute it in place (~2.5 min)
    .venv/bin/python scripts/make_network_notebook.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_network_notebook.py --quick      # check a change: network.quick.ipynb, 300 draws (~1 min)

SAFER_NET_DRAWS sets the draw count for any run; the committed notebook uses the default (4,000).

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

**Question.** How does the risk of a sexually transmitted infection depend on how many partners someone has, and on who those partners are: how many partners *they* have, whether they test, and what they use?

> **Read this first.**
> - **All nine infections of the strategy notebook are here** (since dataset v0.19): chlamydia, gonorrhea, syphilis, trichomoniasis, HPV (vaccine types and other high-risk types), HSV-2, HIV and hepatitis B. Results are given three ways: any infection, any infection except HPV, and any curable infection. HPV is common and usually harmless, and it dominates "any infection".
> - **For infections that last** (HPV, HSV-2, HIV, hepatitis B) the figures are the chance of *acquiring* the infection, for someone who does not already carry it. HIV among heterosexual people and hepatitis B are not spread mainly by sex within these populations, so the model does not solve for them: every kind of partner gets the survey prevalence.
> - **Risk does not rise in proportion to partner count.** The model has one parameter for this, fitted to a cohort and checked against three other data sets (§3). It describes how people with many partners differ from people with few. It is not a promise about what happens if *you* add partners and change nothing else.
> - **Levels are checked against cohorts, and they do not all fit** (§5). Gonorrhea is within about 2× in most comparisons; in PrEP cohorts syphilis comes out about 5× too low and urethral chlamydia about 4×. Nothing yet checks HIV, HSV-2 or hepatitis B against a cohort. Comparisons between kinds of partner are more reliable than absolute percentages.

**Approach.** The strategy model gives every new partner the survey prevalence of an average *person*. But partners are not average people: someone with twenty partners a year is far more likely to be your partner than someone with one, and more likely to be infected. Here, people are grouped into **types**: side (MSM; or women and men) × number of partners × behaviour (screening, condoms, doxyPEP). For each infection the model solves for the prevalence in every type that is consistent with that type's own acquisition rate, and calibrates the level at every surveyed body site, and for each sex, to the same survey prevalence the strategy model uses. A person's risk is then read off from who their partners are. Transmission per partnership, natural history and screening come from the strategy model's library and dataset, so both notebooks share their inputs.
''')

md(r'''
## Findings so far (dataset v0.20, default seed)

*Every number below comes from a cell of this notebook; the table it comes from is cited.*

Medians with 90% intervals over parameter draws unless stated. Risk is given as any infection, any infection except HPV (both HPV groups), and any curable infection. For HPV, HSV-2, HIV and hepatitis B it is the chance of acquiring the infection, for someone who does not carry it and who asks partners about their status. Ratios between kinds of partner are more trustworthy than the percentages: see finding 7.

1. **Risk rises far more slowly than partner count.**
   - In PrEPX, men with more than 50 casual anal partners in six months had 2.47 times the STI rate of men with 1–5. A model in which every partner adds equal exposure gives 36.5 (Table 3.1).
   - Exposure that rises as (partners)^γ fits with γ = 0.30 (95% range 0.25–0.35). Data sets not used in the fit prefer 0.30 (NHANES chlamydia), 0.38 (Natsal-3 chlamydia), 0.24 (Health in Men) and, for the one lasting infection with data, 0.34 (95% range 0.25–0.45; Natsal-3 HPV among women) (Table 3.2).
   - People with 20 new partners a year have 1.61 (1.42–1.91) times the risk of any infection except HPV of people with 2, among MSM who test quarterly and use no condoms; 2.21 (1.77–3.36) times among women and 2.34 (1.79–4.04) times among men with no routine testing. With HPV counted the ratios are smaller, because risk is already high at 2 partners: 1.38 (1.25–1.57), 1.92 (1.66–2.32) and 2.00 (1.67–2.56) (Table 6.1).
   - This describes how people with many partners differ from people with few. It is not what happens to one person who adds partners and changes nothing else.

2. **Absolute levels** (Tables 6.1, 6.2), to be read with finding 7.
   - MSM, quarterly testing, oral PrEP, no condoms. Any infection: 54% (44%–64%) a year at 1 new partner, 73% (64%–81%) at 5, 93% (86%–98%) at 50. Except HPV: 35% (26%–45%), 53% (42%–64%), 79% (66%–91%). With doxyPEP, at 5 partners: 58% (48%–69%) and 27% (19%–38%).
   - Women, no routine testing. Any infection: 23% (18%–30%) at 1, 38% (27%–55%) at 5, 65% (45%–88%) at 50. Except HPV: 11% (8%–14%), 19% (13%–31%), 37% (22%–68%).
   - Men, no routine testing. Any infection: 23% (17%–32%), 41% (28%–58%), 69% (47%–91%). Except HPV: 9% (5%–18%), 18% (10%–35%), 37% (18%–72%).
   - Nearly all of the risk outside HPV is curable infection: at 5 partners, 52% of the 53% for MSM and 18% of the 19% for women. By infection at 5 partners, for MSM: gonorrhea 38.6%, HPV 25.2% (vaccine types) and 21.4% (other types), chlamydia 20.4%, syphilis 1.3%, HSV-2 0.6%, HIV 0.1% (on PrEP, with partners who know their status saying so). For women: HPV of other types 17.5%, trichomoniasis 7.8%, chlamydia 7.7%, HPV vaccine types 7.1%, gonorrhea 2.9%, HSV-2 1.3%.
   - The one-partner levels are high because the calibration loads everything that goes with being sexually active onto each reported new partner (§6).

3. **Harm ranks the infections differently** (Table 6.3: QALYs lost per 1,000 people a year, at 5 partners).
   - MSM: 14.7 (10.8–20.1) with no routine testing and no PrEP, 10.8 (7.8–14.8) in quarterly care with PrEP, 9.1 (6.4–12.9) with doxyPEP as well. HIV is 64–75% of the total in all three, although it is the rarest infection in finding 2.
   - Women with no routine testing: 6.0 (3.4–11.3), 69% of it chlamydia. Men: 0.88 (0.57–1.45), mostly vaccine-type HPV (36%) and HSV-2 (30%).

4. **The strategy notebook's strategies, run through this model** (Table 6.4: 5 new partners a year, 2026 population; ratios are 2026 biomedical ÷ the 2016 ideal, paired).
   - MSM. Biomedical has fewer infections except HPV at either adherence level: 0.54 (0.43–0.67) realistic, 0.66 (0.52–0.86) perfect. Counting HPV: 0.75 (0.66–0.85) and 1.00 (0.83–1.21). QALYs are level: 0.96 (0.84–1.06) realistic, 0.95 (0.66–1.34) perfect. Adding condoms to biomedical roughly halves its QALY loss at perfect adherence (1.04 against 2.28 per 1,000).
   - Women. At realistic adherence biomedical is level on infections (1.02, 0.95–1.09; except HPV 0.91, 0.76–1.05) and ahead on QALYs (0.71, 0.48–0.97). At perfect adherence the 2016 ideal has fewer infections (1.45, 1.24–1.74; except HPV 1.35, 1.05–1.81) and QALYs are level (1.12, 0.69–1.84).
   - Men. Realistic: 1.03 (0.93–1.10), except HPV 0.91 (0.68–1.08), QALYs 0.90 (0.74–1.05). Perfect: 1.45 (1.21–1.77), 1.31 (0.92–1.88), QALYs 1.28 (0.99–1.67).
   - For heterosexual people this is the strategy notebook's result (its finding 1). For MSM at perfect adherence it is not: the strategy notebook has the 2016 ideal ahead on QALYs for receptive and versatile anal sex (its finding 6), and here the two are level. The likely reason is the calibration. It multiplies acquisition of the curable infections, which doxyPEP prevents, several-fold, and leaves HIV and HSV-2, which condoms prevent, almost unchanged (Table 4.1). Which notebook is nearer the truth depends on whether those multipliers are real.

5. **Who your partners are matters at least as much as how many** (Table 7.1: expected infections except HPV relative to the usual mix of partners, for someone with 5 new partners a year).
   - *Their partner count.* MSM: 0.48 (0.32–0.66) if every partner has 0–1 new partners a year, 1.39 (1.02–1.97) if every partner has 50 or more. Women: 0.47 (0.22–0.68) to 2.16 (1.70–2.97). Men: 0.56 (0.29–0.78) to 2.28 (1.67–3.42).
   - *Their routine.* MSM: partners with no routine testing 1.64 (1.47–1.90); partners in quarterly care 0.39 (0.30–0.50); with doxyPEP as well 0.17 (0.12–0.25). In QALYs the spread is wider, 1.92 (1.68–2.23) against 0.28 (0.20–0.39), because undiagnosed HIV sits with partners who do not test: 27% (23%–31%) of men with HIV and no routine testing are unaware of it, against 1% of those in quarterly care (Table 4.4). Heterosexual: partners who test yearly 0.63 (0.51–0.75) for women and 0.56 (0.44–0.69) for men.
   - *Their last negative test* (chlamydia, gonorrhea, syphilis, trichomoniasis, HIV). Seven days ago: 0.17 (0.14–0.21) for MSM, 0.21 (0.16–0.28) for women, 0.13 (0.09–0.17) for men. Ninety days ago: 0.60 (0.49–0.71), 0.60 (0.48–0.72), 0.41 (0.32–0.52). A year ago: 0.85 (0.72–0.93), 0.79 (0.66–0.91), 0.79 (0.67–0.89). A recent test is worth a lot and wears off within a year.
   - *What a test does not cover.* With every partner tested a week ago, the chance of at least one infection of any kind is still 49% (39%–60%) for MSM, 27% (18%–41%) for women and 29% (20%–43%) for men: HPV, and some HSV-2. For men, whose QALY loss is mostly HPV and HSV-2, partners' recent tests lower QALYs lost only to 0.78 (0.65–0.87).

6. **Ongoing partners and closed groups** (Table 8.1).
   - *Curable infections.* MSM in quarterly care: five new partners a year 52.5% (41.9%–63.8%); one ongoing partner who has 5–9 new partners a year and no routine testing 33.1% (23.1%–45.1%) a year; one ongoing partner with 0–1, 13.3% (8.1%–20.3%). Women with no routine testing: 17.8% (11.6%–29.6%) from five new partners, 11.6% (6.7%–20.9%) a year from one ongoing partner with 5–9 partners. A member of a closed group: 3.3% (1.9%–5.4%) once if not tested on joining and 0.3% (0.1%–0.6%) if tested negative (MSM; they had 20–49 partners a year before); for women 7.5% (5.0%–11.8%) and 0.6% (0.4%–1.1%). The ongoing-partner figures are lower than in earlier versions of this notebook, which applied the calibration multiplier inside the partnership (§8).
   - *Lasting infections.* One ongoing partner carries more of this risk in the first year than five new partners do, because repeated sex with someone who carries an infection passes it on far more surely than one partnership's few encounters. MSM, HSV-2, HIV or hepatitis B: 0.8% (0.6%–1.0%) from five new partners, 4.2% (2.0%–10.3%) from one ongoing partner with 5–9 partners and no routine testing. Women: 1.3% (0.9%–2.1%) against 2.3% (0.7%–7.7%). HPV: 42.0% (31.1%–54.1%) against 83.0% (73.3%–90.1%) for MSM, 23.6% (15.1%–37.2%) against 61.6% (50.0%–74.7%) for women.
   - *A test on joining a closed group* removes nearly all the curable risk and almost none of the rest (MSM: HSV-2, HIV or hepatitis B 4.5% untested, 4.4% tested; HPV 84.5% either way), because the routine panel has no test for HPV or HSV-2.

7. **Validation is mixed: gradients fit, levels often do not** (Tables 5.1, 5.2).
   - *Gradients.* PrEPX hazard ratios 1.49 / 1.83 / 2.39 / 3.06 modelled against 1.54 / 2.19 / 2.32 / 2.47 observed (these set γ). Not fitted: NHANES chlamydia prevalence at one and at two or more partners 1.77% / 4.14% against 1.4% / 3.2%; Natsal-3 women, chlamydia 1.84% / 3.91% / 4.71% against 1.1% / 3.2% / 3.7%, and high-risk HPV 17.0% / 33.4% / 43.8% against 12.1% / 26.1% / 41.2%.
   - *Levels that fit.* PrEPX gonorrhea: rectal 26.7 against 22.6 diagnoses per 100 person-years, pharyngeal 18.1 against 19.7. Health in Men rectal chlamydia: 0.86–1.24 of observed in every partner band.
   - *Levels that do not.* PrEPX: syphilis 1.52 against 8.0, urethral chlamydia 3.34 against 12.0, rectal chlamydia 20.2 against 34.3, urethral gonorrhea 13.7 against 7.3. DoxyPEP standard-care arm, share of quarterly visits with a diagnosis: gonorrhea 14.8% against 20.2%, chlamydia 8.0% against 12.1%, syphilis 0.55% against 2.7%. Health in Men: urethral gonorrhea 1.8–3.3 times too high, urethral chlamydia at 0.20–0.25 of observed, rectal gonorrhea 1.1–4.2 times observed. Natsal-3 men: chlamydia 2.9–4.7 times too high up to two partners, and HPV 2.6–4.5 times the urine-based figures, which do not rise with partner count as the model's do.
   - Of the 43 level targets, 25 are within a factor of two.
   - No cohort here measures HIV, HSV-2 or hepatitis B, so those levels rest on the calibration alone.

8. **Extra parameters to match prevalence: one adopted, two tried and left off** (Tables 4.2, 5.3).
   - *With a single multiplier per infection*, the split between sites among MSM fails in one direction. Model ÷ survey: rectal chlamydia 0.61 (0.38–0.90) and urethral 1.92 (1.03–4.34); rectal gonorrhea 0.74 (0.47–1.21); vaccine-type HPV 0.53 (0.38–0.67) rectal and 3.4 (1.6–7.1) oral; other HPV types 4.5 (1.8–10.9) oral. The split between women and men mostly holds: HSV-2 1.06 (0.83–1.28) for women and 0.88 (0.49–1.37) for men, chlamydia 0.83 and 1.17, vaccine-type HPV 1.31 and 0.82.
   - *One multiplier per surveyed site and sex* (adopted) reproduces every survey value by construction. The multipliers it needs among MSM: chlamydia 2.1 urethral, 21.7 rectal, 10.3 pharyngeal; gonorrhea 5.0, 13.7, 8.8; vaccine-type HPV 0.58, 9.9, 0.75. Against the cohorts, which it was not fitted to, 25 of 43 targets are within 2× instead of 23. Model ÷ observed moves from 0.32 to 0.59 for PrEPX rectal chlamydia, 0.78 to 1.17 for rectal gonorrhea, 2.87 to 1.91 for urethral gonorrhea and 0.57 to 0.98 for Health in Men rectal chlamydia. It gets worse for urethral chlamydia (0.54 to 0.28 in PrEPX, 0.41 to 0.22 in Health in Men), whose survey value is an assumption, and for Health in Men rectal gonorrhea (1.17 to 1.88).
   - *Sorting by behaviour* (half of partnerships formed within one's own group, PrEP-style care or not) was the leading candidate for the shortfall in PrEP cohorts. It makes the fit worse: 22 of 43, PrEPX rectal chlamydia 0.31, syphilis 0.12. People in PrEP care test quarterly, so partners drawn from among them carry less infection, not more.
   - *Weighting the MSM survey the way a venue sample is drawn* (towards men with more partners): 26 of 43, with small changes in both directions.
   - *Syphilis* in PrEP cohorts stays at 0.19–0.21 of observed in every version without sorting. None of these parameters reaches it.

9. **Partners are only modestly riskier than average people** (Tables 4.3, 4.1). The partners of the most active MSM have 1.13 (0.95–1.43) times the average prevalence for chlamydia, 1.38 (1.16–1.96) for gonorrhea, 1.44 (1.21–1.90) for HIV and 1.58 (1.28–2.15) for HSV-2; for heterosexual people in the top class the figures are 1.5–2.1. So a riskier partner pool does not by itself explain why the strategy notebook's risks are too low for people with many partners. Here the gap is closed by the calibration multiplier κ, which is about 4–9 for the curable infections and has no clean interpretation. For HIV among MSM it is 1.21 (0.77–1.95): those inputs nearly reproduce HIV prevalence unaided. For HPV it is 0.7–2.0, and for HSV-2 1.6 among MSM and 7.3 among heterosexual people.

10. **What drives the answers** (Table 9.1).
    - The partner-count gradient depends on γ (rank correlation +0.86) and on like-with-like mixing (+0.39), which is an assumption. The comparison between partners with many and few partners depends on γ (+0.64), the screening gradient (−0.46) and mixing (+0.42).
    - The MSM level of infections depends most on gonorrhea prevalence at the rectum and throat (+0.46, +0.37) and on how long rectal and pharyngeal chlamydia lasts (−0.33). Women's depends most on mixing (+0.58), γ (+0.47) and the assumed duration of trichomoniasis (−0.43).
    - MSM QALYs depend most on the assumed QALYs lost per HIV infection (+0.62), HIV prevalence (+0.43), how infectious diagnosed, unsuppressed people are (−0.30) and how long an HIV infection stays in prevalence (−0.27). The last two work through the calibration: the more of HIV prevalence the population model explains through diagnosed people, the less risk is left for someone whose partners disclose. Women's QALYs depend most on QALYs lost per chlamydia infection (+0.66).

11. **The agent-based check supports the pattern, and shows how fragile the level is** (Tables 10.1, 10.2). It covers curable infections and the single-multiplier version of the model.
    - Far from the epidemic threshold, simulated prevalence is 0.94–0.99 of the solved value.
    - At calibrated values, prevalence changes by 13–15% for each 1% change in transmission. Run with the model's own assumptions, the simulation gives 0.35 of the model's prevalence, and a 4% rise in κ restores it.
    - Spreading a partnership's encounters a week apart multiplies prevalence by 8.0 at fixed inputs (κ would need to be 0.70 of its value). Whole-person treatment gives 0.21 (κ × 1.07).
    - After re-fitting κ, prevalence by activity class stays within 0.90–1.11 of the model's pattern in all three variants. Spacing encounters out tilts it towards the most active men (0.95 in the lowest class, 1.11 in the highest). Structure the model leaves out mostly changes κ, not the pattern across partner counts.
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
from safer.abm import simulate, refit, run_parallel, AbmOptions
from safer.plots import PATHOGEN_LABELS, PATHOGEN_COLORS, SLOTS, MUTED, INK

plots.style()
pd.set_option("display.width", 220, "display.max_columns", 40, "display.max_colwidth", 80, "display.float_format", "{:.3g}".format)

QUICK = os.environ.get("SAFER_QUICK") == "1"              # --quick: fewer draws, smaller simulations; never committed
N_DRAWS = int(os.environ.get("SAFER_NET_DRAWS", 300 if QUICK else 4000))
ABM_SCALE = 0.25 if QUICK else 1.0                         # people simulated, as a share of the committed run's
ERA = "2026"
ds = Dataset.load()
nw = Network(ds, NetOptions(n_draws=N_DRAWS))
net = nw.net
t0 = time.time()
eqs = {(system, era): nw.solve(system, era) for system in net["systems"] for era in net["eras"]}
print(f"dataset: {len(ds.rows)} rows, {len(ds.targets)} validation targets; {N_DRAWS} draws; "
      f"{len(eqs)} equilibria solved in {time.time() - t0:.0f} s; all converged: {all(e.converged for e in eqs.values())}")
# The same model with one multiplier per infection and system instead of one per surveyed site and sex (§4, §5, §10)
nw_one = Network(ds, NetOptions(n_draws=N_DRAWS, calibrate="total"))
eqs_one = {(system, ERA): nw_one.solve(system, ERA) for system in net["systems"]}
CURABLE = ("chlamydia", "gonorrhea", "syphilis", "trichomoniasis")
MEASURES = [("any", "any infection"), ("any_ex_hpv", "any infection except HPV"), ("curable", "any curable infection")]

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
- **Prevalence.** A type's prevalence at a site follows from its acquisition rate and how long an infection there lasts. For curable infections that is the time untreated, given how often that type screens. For the others it is the time an infection stays counted in a survey: about two years for HPV, and for HSV-2 and HIV the number of people living with the infection divided by the number who acquire it each year (about 33 and 37 years).
- **Solve.** Acquisition depends on partners' prevalence and prevalence depends on acquisition, so the two are solved together.
- **Calibrate.** κ multiplies the acquisition rate. There is one κ for every body site and sex that has a survey value, set in every draw so that the model's prevalence there equals that draw's survey prevalence (NHANES for the heterosexual system; the NHBS venue survey, by site, for MSM). Until dataset v0.19 there was a single κ per infection; §4 and §5 show what changed.

Chlamydia and gonorrhea are tracked per site: urethra, rectum, throat, cervix/vagina. So is HPV among MSM, where surveys give anal, penile and oral prevalence. The other infections are one per person. A partnership's condom use is the average of the two people's; doxyPEP and PrEP protect the person who takes them.

Three things are specific to the infections that last:

- **Vaccination** (HPV vaccine types, hepatitis B) protects a share of people completely. For the population that share is the vaccine coverage of each birth cohort, averaged over ages 15–49; for a person it is whatever their own strategy says.
- **Who can transmit.** Most people with HIV know it, and most of those are virally suppressed and cannot transmit. In the population's own dynamics, HIV is passed on by people who do not know and by diagnosed people who are not suppressed (at 0.73 of the rate, a CDC model estimate). HSV-2 and hepatitis B are passed on by people who know and people who do not. A *person* in the tables below is assumed to ask, so they meet only partners who do not know they carry HIV, HSV-2 or hepatitis B: the same assumption as the strategy notebook.
- **HIV and testing.** The share of people with HIV who are undiagnosed comes from surveillance. The model spreads it across testing habits in proportion to how long each takes to find an infection: years without routine testing, months with yearly tests, weeks in quarterly care.

Partnerships are instantaneous in this model. §10 uses a simulation of individual people to check the maths and to see what changes when partnerships take time.
''')

md(r'''
## 3. Risk rises much more slowly than partner count

The first version of this model had every partner add the same exposure. It failed against cohort data, badly, and in a consistent direction.

In **PrEPX** (2,981 MSM on PrEP in Melbourne, tested about quarterly), men who reported more than 50 casual anal partners in six months had 2.5 times the STI rate of men who reported 1–5. Proportional exposure predicts about 37 times. The **Health in Men** cohort (Sydney) shows the same flat gradient, and so does chlamydia prevalence by number of partners in **NHANES** (US) and **Natsal-3** (Britain).

So the model has an **exposure elasticity γ**: someone with *N* new partners a year has the exposure of *N*^γ standard partnerships. γ = 1 is proportional. The cell below fits γ to the four PrEPX hazard ratios and then asks the other data sets, which were not used in the fit, what γ they prefer. The last of them is high-risk HPV among women in Natsal-3: the only check on whether a γ fitted to curable infections also suits one that lasts. (Natsal-3's HPV figures for men are left out of this check: they come from urine, which finds little of men's HPV, and the model is several times above them at every partner count. They are in §5.)

Why would exposure rise so slowly? The data cannot say. Likely reasons: people with many partners have fewer encounters with each, and less of the riskiest sex with each; people with few *new* partners still have ongoing partners; and partner counts are reported with error. All of these are differences *between people*. If you add partners without changing what you do with each one, your own risk may rise faster than this.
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
    b = table[(table.band != "all") & (table.band != "1–1")]
    return float(np.mean([np.polyfit(np.log(g.partners_per_year.values), np.log(g[col].values), 1)[0] for _, g in b.groupby(["pathogen", "site"])]))

GRID = np.round(np.arange(0.10, 0.5001, 0.025), 3)
scan, hr_at = [], {}
for gam in list(GRID) + [0.7, 1.0]:
    n2 = Network(ds, NetOptions(n_draws=min(N_DRAWS, 300), elasticity=float(gam)))
    prepx = n2.solve("msm", "2016").validate("prepx")
    het = n2.solve("het", "2016")
    natsal = het.validate("natsal3")
    him = n2.solve("msm", "2006").validate("him")
    hr_at[gam] = prepx[prepx.measure == "hazard_ratio"]
    scan.append({"γ": gam, "PrEPX: model hazard ratio, >50 vs 1–5 partners": hr_at[gam].model.iloc[-1],
                 "PrEPX hazard ratios (fitted)": loglik(prepx, "hazard_ratio"),
                 "NHANES prevalence by partners": loglik(het.validate("nhanes_2007_2012"), "prevalence_pct"),
                 "Natsal-3 chlamydia prevalence by partners": loglik(natsal, "prevalence_pct", "chlamydia"),
                 "Natsal-3 HPV prevalence by partners, women": loglik(natsal, "prevalence_pct", "hpv9v+hpv_other", "f"),
                 "Health in Men: model slope": him_slope(him, "model")})
scan = pd.DataFrame(scan).set_index("γ")
obs_slope = him_slope(him, "observed")
display(scan.loc[[0.1, 0.2, 0.25, 0.275, 0.3, 0.35, 0.4, 0.5, 0.7, 1.0]].style.format("{:.3g}").format_index("{:.3g}").set_caption(
    "Table 3.1. Scanning the exposure elasticity γ. Column 1: the model's hazard ratio for the top PrEPX band (observed: 2.47). "
    "Columns 2–5: log-likelihood of each data set (higher is better; only column 2 is used to set γ). "
    f"Column 6: the model's slope of log incidence on log partners in Health in Men (observed: {obs_slope:.2f})."))

fit = []
for col in ["PrEPX hazard ratios (fitted)", "NHANES prevalence by partners", "Natsal-3 chlamydia prevalence by partners",
            "Natsal-3 HPV prevalence by partners, women"]:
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

**The multiplier κ** (Table 4.1; where an infection has several, their geometric mean) is whatever it takes to reproduce survey prevalence. For the curable infections it is between about 4 and 9: with γ well below 1, the inputs alone produce too little transmission to sustain the prevalence the surveys find. Do not read its size as a measurement. A man with 80 partners a year counts as fewer than four standard partnerships, so κ has to scale that back up; it also stands in for everything the model leaves out (ongoing partners, partnerships that take time). And §10 shows that near these prevalence levels a 1% change in transmission moves prevalence by more than 10%, so κ is pinned down tightly by the surveys while saying little about any one input. For HIV and HSV-2 among MSM and for HPV, κ is between about 0.7 and 2: those inputs come near to reproducing prevalence unaided. HSV-2 among heterosexual people needs about 7. The rows for HIV among heterosexual people and for hepatitis B are not fitted: those infections are imported (§2), and the row shows the average of the system's other multipliers, which is what a person's risk calculation uses.

**One κ per site and sex** (Table 4.2). With a single κ per infection, only the total was fitted, and how it divided between sites and sexes was a check. That check failed in one consistent direction among MSM: too little rectal infection and too much urethral, for chlamydia, gonorrhea and both HPV groups, and far too much oral HPV. The last two columns of Table 4.2 keep that comparison. The model now gives each surveyed site its own κ, so it reproduces every survey value. The price is that the κ values differ widely between sites, which says the inputs for acquiring infection at each site (per-act transmission by act and role, how long infection lasts at each site) are off by different amounts. Urethral prevalence among MSM was not surveyed: those rows are assumptions, and the model now reproduces the assumptions.

**Lasting infections** (Table 4.4) lists the three additions for HPV, HSV-2, HIV and hepatitis B: the share protected by vaccination, the share of carriers who do not know, and the years an infection stays in prevalence.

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
display(pd.DataFrame(rows).set_index(["who", "infection", "site"]).style.set_caption(
    f"Table 4.2. Population prevalence by site, {ERA}, median (90% interval). The model reproduces every survey value, with one multiplier per "
    "surveyed site and sex. Last two columns: what the model gives when a single multiplier per infection is fitted to the total "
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
    f"Table 4.3. Any-site prevalence in {ERA}: an average person on the partner side, and how many times higher prevalence is among the "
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
    f"Table 4.4. Lasting infections, {ERA}: share of each side protected by vaccination, share of carriers who do not know (HIV: by testing "
    "behaviour, spread in proportion to time from infection to diagnosis), and the years an infection stays counted in prevalence. Median (90% interval)."))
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
axes[1].legend(frameon=False, fontsize=7, loc="lower right", ncol=2)      # the heterosexual panels have every infection
fig.suptitle(f"Figure 4.1. Prevalence by activity class, {ERA}: median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## 5. Validation against cohorts and surveys

Each row below is a published number the model was **not** calibrated to, with two exceptions: the four PrEPX hazard ratios set γ, and survey prevalence sets κ. Everything else is a test.

How each comparison is made:

- **Cohort incidence** counts *diagnoses*. The model's new infections are multiplied by the chance an infection is diagnosed before it clears under the cohort's own testing schedule. Cohort members are modelled as people with the reported number of partners (six-month or three-month counts are annualised), behaving like the type named in `network.yaml`.
- **Whole-cohort** rows average over the cohort's reported spread of partner counts. Health in Men did not report that spread, so only its bands are compared.
- **Survey prevalence** rows compare the model's genital prevalence in the matching activity classes. The Natsal-3 HPV rows are high-risk HPV in urine; the model's figure is either HPV group. The type lists differ a little and urine finds less HPV than a swab, most of all in men, so compare how prevalence rises across the partner bands, not its level.
- There are no cohort targets yet for HIV, HSV-2 or hepatitis B.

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
    return pd.DataFrame({"cohort": v.cohort_label.values, "measure": v.measure.map(UNIT).values, "infection": v.pathogen.replace({"hpv9v+hpv_other": "HPV, either group", "chlamydia+gonorrhea+syphilis": "chlamydia, gonorrhea or syphilis"}).values,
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

md(r'''
### 5b. Additions that were tried

Three additions to the model were tested against the same targets. Each is a `NetOptions` setting; only the first is switched on in the rest of this notebook.

- **One multiplier per surveyed site and sex** (the default since dataset v0.19), instead of one per infection. The model then reproduces every survey prevalence, where a single multiplier left rectal infection in MSM well short (Table 4.2).
- **Sorting by behaviour.** Half of all partnerships form within one's own group: people in quarterly PrEP-style care with each other, everyone else with each other.
- **Venue-survey weighting.** The MSM prevalence surveys sample at venues and probably over-sample men with many partners. Here the survey is matched with classes weighted by (new partners)^0.3 instead of equally.
''')

code(r'''
V_DRAWS = min(N_DRAWS, 1000)
VARIANTS = {"one multiplier per infection": dict(calibrate="total"),
            "one per surveyed site and sex (this notebook)": dict(),
            "… and sorting by behaviour (0.5)": dict(sorting=0.5),
            "… and venue-survey weighting (0.3)": dict(survey_elasticity=0.3)}
vv = []
for vname, kw in VARIANTS.items():
    n3 = Network(ds, NetOptions(n_draws=V_DRAWS, **kw))
    t = pd.concat([n3.solve(c["system"], c["era"]).validate(name) for name, c in net["cohorts"].items()], ignore_index=True)
    t = t[np.isfinite(t.model) & (t.observed > 0) & (t.measure != "hazard_ratio")]
    vv.append(t.assign(variant=vname, ratio=t.model / t.observed))
vv = pd.concat(vv, ignore_index=True)
vv["group"] = vv.cohort.map(lambda c: net["cohorts"][c]["label"].split(":")[0].split(",")[0]) + ": " + vv.pathogen.map(lambda k: "HPV" if "hpv" in k else k) \
    + np.where(vv.site.isin(["any", "genital"]), "", ", " + vv.site)
t53 = vv.groupby(["group", "variant"], sort=False).ratio.median().unstack("variant")[list(VARIANTS)]
total = vv.groupby("variant").ratio.agg(lambda r: f"{int(((r > 0.5) & (r < 2)).sum())} of {len(r)}")[list(VARIANTS)]
t53 = pd.concat([t53.map(lambda x: f"{x:.2f}"), pd.DataFrame([total.values], index=["targets within 2× of observed"], columns=list(VARIANTS))])
display(t53.style.set_caption(
    f"Table 5.3. Median model ÷ observed for each group of level targets under four versions of the model ({V_DRAWS} draws each). "
    "1 is a perfect match. The hazard ratios, which set γ, are left out."))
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

The chart shows the chance of acquiring at least one infection in a year for someone with a given number of new partners, whose partners are drawn the way the model says people at that level meet each other (interpolated between activity classes, so the curves have no steps). The top row counts all nine infections and the bottom row leaves HPV out. Infections are counted per person: one partnership that infects two body sites is one infection. For HPV, HSV-2, HIV and hepatitis B the person is assumed not to carry the infection already; a share is protected by the vaccines their age group has had. Lines are what the person does themselves:

- **No routine testing**: condoms at the survey rate for the era and pool, care only when symptomatic.
- **Yearly testing**: the same, plus a yearly screen. Testing does not change acquisition here, so this line sits on the first; it is omitted.
- **Quarterly testing, no condoms**: PrEP-style care, with oral PrEP at typical adherence.
- **Quarterly testing + doxyPEP**, no condoms. DoxyPEP's effect on vaginal exposure is extrapolated from trials in men and transgender women (see the strategy notebook). It does nothing against the viral infections.

The dashed line is what proportional risk would look like, starting from the one-partner level: the gap between it and the curves is §3's finding.

**How to read the left end.** These curves describe *people who report N new partners a year*. The level at one partner is several times what the strategy notebook gives for a single new partnership, because the calibration (κ) loads onto each reported new partner everything else that goes with being sexually active: ongoing partners, repeat encounters, uncounted partners. Read the curves as "people like this get infected this often", not as the cost of one extra partner.

**QALYs** (Table 6.3) weight each infection by the strategy notebook's quality-adjusted life years lost per infection. **Table 6.4** runs the strategy notebook's own strategies through this model, for a person with 5 new partners a year in the 2026 population, so the two notebooks can be compared.
''')

code(r'''
NS = np.array([1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 75, 100])
LINES = [("unscreened", SLOTS[0], "no routine testing, condoms at survey rate"), ("quarterly", SLOTS[1], "quarterly testing, no condoms"),
         ("quarterly_doxy", SLOTS[2], "quarterly testing + doxyPEP, no condoms")]
curve = {}
fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.6), sharey=True, sharex=True)
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    for own, color, label in LINES:
        curve[(system, s, own)] = [eq.annual_risk(s, n, own) for n in NS]
for row_axes, (key, name) in zip(axes, MEASURES[:2]):
    for ax, (system, s) in zip(row_axes, panels):
        for own, color, label in LINES:
            r = np.stack([c[key] for c in curve[(system, s, own)]])
            ax.fill_between(NS, 100 * np.quantile(r, 0.05, axis=1), 100 * np.quantile(r, 0.95, axis=1), color=color, alpha=0.13, lw=0)
            ax.plot(NS, 100 * np.median(r, axis=1), color=color, lw=2, label=label)
        p1 = np.median(curve[(system, s, "unscreened")][0][key])
        ax.plot(NS, 100 * (1 - (1 - p1) ** NS), color=MUTED, lw=1.2, ls="--", label="if risk were proportional to partners")
        ax.set_xscale("log"); ax.set_xticks([1, 3, 10, 30, 100], ["1", "3", "10", "30", "100"])
        ax.set_title(f"{SIDE[(system, s)]}: {name}", loc="left", fontsize=10); ax.set_ylim(0, 100)
    row_axes[0].set_ylabel("chance in a year, %")
for ax in axes[-1]:
    ax.set_xlabel("new partners per year (log scale)")
axes[0][0].legend(frameon=False, fontsize=8, loc="lower right")
fig.suptitle(f"Figure 6.1. Annual risk of acquiring at least one infection, by number of new partners, {ERA}: median and 90% interval", x=0.01, ha="left")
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
display(pd.DataFrame(rows).set_index(["who", "what they do", "chance of"]).style.set_caption(
    f"Table 6.1. Chance of acquiring at least one infection in a year, {ERA}: median (90% interval). Last column: paired ratio of 20 partners to 2. "
    "For HPV, HSV-2, HIV and hepatitis B the person is assumed not to carry the infection already."))

rows = []
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    r = at(system, s, OWN[(system, s)], 5)
    rows.append({"who": SIDE[(system, s)], "what they do": BEH[OWN[(system, s)]], **{PATHOGEN_LABELS[k]: mi(r[k], pct=True, digits=1) for k in eq.pathogens},
                 **{name: mi(r[key], pct=True, digits=0) for key, name in MEASURES}})
t62 = pd.DataFrame(rows).fillna("not modelled").set_index(["who", "what they do"])
tail = [name for _, name in MEASURES]
display(t62[[c for c in t62.columns if c not in tail] + tail].T.style.set_caption(
    f"Table 6.2. Annual risk by infection at 5 new partners a year, {ERA}: median (90% interval)."))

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
display(pd.DataFrame(rows).set_index(["who", "what they do"]).style.set_caption(
    f"Table 6.3. QALYs lost per 1,000 people a year from the year's new infections, {ERA}: median (90% interval), with the strategy notebook's "
    "QALYs per infection. Quarterly testing here includes oral PrEP at typical adherence."))

STRATS = {"msm": [("none", "no prevention"), ("ideal_msm_2016_realistic", "2016 MSM ideal, realistic"), ("ideal_msm_2016_perfect", "2016 MSM ideal, perfect"),
                  ("ideal_2026_biomedical_realistic", "2026 biomedical, realistic"), ("ideal_2026_biomedical_perfect", "2026 biomedical, perfect"),
                  ("ideal_2026_biomedical_condoms_perfect", "2026 biomedical + condoms, perfect")],
          "het": [("none", "no prevention"), ("ideal_2016_realistic", "2016 ideal, realistic"), ("ideal_2016_perfect", "2016 ideal, perfect"),
                  ("ideal_2026_biomedical_realistic", "2026 biomedical, realistic"), ("ideal_2026_biomedical_perfect", "2026 biomedical, perfect"),
                  ("ideal_2026_biomedical_condoms_perfect", "2026 biomedical + condoms, perfect")]}
rows, strat = [], {}
for (system, s) in panels:
    eq = eqs[(system, ERA)]
    for name, label in STRATS[system]:
        r = strat[(system, s, name)] = eq.annual_risk(s, 5, name)
        rows.append({"who": SIDE[(system, s)], "strategy": label, **{nm: mi(r[key], pct=True, digits=0) for key, nm in MEASURES[:2]},
                     "QALYs lost per 1,000": mi(1000 * r["qaly"])})
    a, b = strat[(system, s, "ideal_2026_biomedical_realistic")], strat[(system, s, STRATS[system][1][0])]
    rows.append({"who": SIDE[(system, s)], "strategy": "2026 biomedical ÷ 2016 ideal, both realistic (paired)",
                 **{nm: mi(a[key] / b[key]) for key, nm in MEASURES[:2]}, "QALYs lost per 1,000": mi(a["qaly"] / b["qaly"])})
    a, b = strat[(system, s, "ideal_2026_biomedical_perfect")], strat[(system, s, STRATS[system][2][0])]
    rows.append({"who": SIDE[(system, s)], "strategy": "2026 biomedical ÷ 2016 ideal, both perfect (paired)",
                 **{nm: mi(a[key] / b[key]) for key, nm in MEASURES[:2]}, "QALYs lost per 1,000": mi(a["qaly"] / b["qaly"])})
display(pd.DataFrame(rows).set_index(["who", "strategy"]).style.set_caption(
    f"Table 6.4. The strategy notebook's strategies in this model: 5 new partners a year, {ERA} population, median (90% interval). "
    "The person's own condom use applies to every partnership; known-positive partners are excluded except under no prevention."))
''')

md(r'''
## 7. Who your partners are

Here the person is held fixed, at 5 new partners a year, and their partners are changed. Each row replaces *all* their partners with one kind and gives the paired ratio to the usual mix. A ratio of 2 means twice the expected infections per year.

- **Partner's own partner count.** All partners from one activity class.
- **Partner's routine.** All partners with one screening and prevention behaviour.
- **Partner's last test.** All partners tested negative that many days ago on a routine panel: chlamydia, gonorrhea, syphilis, trichomoniasis and HIV. A test clears the curable infections it finds; after it, the partner drifts back towards their type's usual prevalence. For HIV, only an infection acquired since about three weeks before the test can be there. The panel does not cover HPV, HSV-2 or hepatitis B, so the date changes nothing for those. This is the model's version of "we both got tested first".

Ratios are given for expected infections except HPV, for curable infections alone (the measure this notebook used before v0.19) and for QALYs lost.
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
display(pd.DataFrame(who_rows).set_index(["you", "what varies", "all your partners are"]).style.set_caption(
    f"Table 7.1. Risk by kind of partner, {ERA}: median (90% interval); ratios are paired on the same draws. A partner's test date changes "
    "nothing for HPV, HSV-2 and hepatitis B, which a routine test does not cover."))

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
    ax.set_title(SIDE[(system, s)], loc="left"); ax.set_xlabel("expected infections except HPV ÷ usual mix (log scale)")
handles = [plt.Line2D([], [], color=c, marker="o", lw=2, label=g) for g, c in GROUP_COLOR.items()]
fig.legend(handles=handles, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.04))
fig.suptitle(f"Figure 7.1. Relative risk by kind of partner, {ERA} (you: 5 new partners a year): median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## 8. New partners, ongoing partners and closed groups

Three kinds of exposure, for the same person:

- **Five new partners a year** from the usual mix (§6).
- **One ongoing partner who has other partners.** Sex about weekly (an assumption). Every curable infection the partner picks up elsewhere can be passed on before it is found or clears; that risk is per year. For the lasting infections the figure is the first year together: the partner may already carry the infection without knowing, or acquire it during the year. Both depend on the partner's own partner count and screening.
- **One member of a closed group**: nobody in the group has outside partners. Only an infection they brought in can reach you. If they tested negative on joining (the routine panel of §7), only what the test missed remains. For curable infections this is a one-off risk; for lasting ones it is again the first year.

Within an ongoing partnership the encounters are counted directly, so the calibration multiplier κ is not applied to them (it was before dataset v0.19, which overstated the chance that an infected ongoing partner transmits).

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
    cur = [k for k in eq.pathogens if k in CURABLE]
    rest = [k for k in eq.pathogens if k not in CURABLE and "hpv" not in k]
    hpv = [k for k in eq.pathogens if "hpv" in k]
    COLS = [("≥1 curable infection", cur), ("≥1 of HSV-2, HIV, hepatitis B", rest), ("≥1 HPV infection", hpv)]
    base = eq.annual_risk(s, 5, own)
    rows.append({"you": you, "source": "5 new partners a year, usual mix", "partner": "–",
                 **{name: mi(any_of([base[k] for k in ks]), pct=True, digits=1) for name, ks in COLS}, "period": "per year"})
    for c, b in partner_types:
        label = f"{CLASS[system][c]} partners, {low1(BEH[b])}"
        rows.append({"you": you, "source": "1 ongoing partner who has other partners", "partner": label,
                     **{name: mi(any_of([eq.ongoing_partner(k, s, own, c, b) for k in ks]), pct=True, digits=1) for name, ks in COLS},
                     "period": "per year (lasting infections: the first year)"})
    for c, b in partner_types[-2:-1]:
        label = f"{CLASS[system][c]} partners before joining, {low1(BEH[b])}"
        for tested in (False, True):
            rows.append({"you": you, "source": "1 member of a closed group, " + ("tested negative on joining" if tested else "not tested on joining"), "partner": label,
                         **{name: mi(any_of([eq.closed_group_member(k, s, own, c, b, tested) for k in ks]), pct=True, digits=1) for name, ks in COLS},
                         "period": "once (lasting infections: the first year)"})
display(pd.DataFrame(rows).set_index(["you", "source", "partner"]).style.set_caption(
    f"Table 8.1. New, ongoing and closed-group exposure, {ERA}: median (90% interval). Partner classes are their new partners a year (MSM) or partners in the "
    "last 12 months (heterosexual). The vaccine columns use the era's cohort coverage for 'you'. The test on joining covers the curable infections and HIV."))
''')

md(r'''
## 9. What drives the answers

Rank correlation between each sampled input and six outputs, over the parameter draws. A large value means the output's uncertainty comes mostly from that input. Grade-X inputs near the top are research priorities, not findings.
''')

code(r'''
m = eqs[("msm", ERA)]; h = eqs[("het", ERA)]
outputs = {
    "MSM: expected infections except HPV at 5 partners (quarterly testing, no condoms)": m.annual_risk("men", 5, "quarterly")["infections_ex_hpv"],
    "MSM: risk at 20 partners ÷ risk at 2": m.annual_risk("men", 20, "quarterly")["infections_ex_hpv"] / m.annual_risk("men", 2, "quarterly")["infections_ex_hpv"],
    "MSM: partners with 50+ partners ÷ partners with 0–1": m.annual_risk("men", 5, "quarterly", partner_class="p50plus")["infections_ex_hpv"] / m.annual_risk("men", 5, "quarterly", partner_class="p0_1")["infections_ex_hpv"],
    "MSM: QALYs lost at 5 partners (no routine testing, no PrEP)": m.annual_risk("men", 5, "unscreened")["qaly"],
    "Women: expected infections except HPV at 5 partners (no routine testing)": h.annual_risk("women", 5, "unscreened")["infections_ex_hpv"],
    "Women: QALYs lost at 5 partners (no routine testing)": h.annual_risk("women", 5, "unscreened")["qaly"],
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

A simulation of individual people (`lib/safer/abm.py`). It covers the curable infections only, is not calibrated separately and produces no headline numbers. It scales the partnership rate by a single multiplier, so it is run against the single-κ version of the model (the last columns of Table 4.2), not the per-site one. It takes one parameter draw from that solved model, with the same types, mixing, exposure rates, κ, per-encounter transmission and natural history, and plays it forward week by week.

**First, the maths (Table 10.1).** Far from the epidemic threshold (γ = 1 and no calibration, where gonorrhea among MSM would be several times as common as it is), the simulation should reproduce the solved prevalence. This also tests two shortcuts in the equilibrium: body sites within a person are independent, and a partner's infected sites combine independently.

**Then, structure (Table 10.2).** At the calibrated values, three variants:

- **As the model assumes:** all of a partnership's encounters at one instant; each site treated on its own.
- **Encounters a week apart:** partnerships now last for weeks, overlap with others, and a partner can be infected or cured partway through.
- **Whole-person treatment:** a diagnosis at one site clears every site, as in real care.

Calibrated prevalence sits close to the threshold where an infection can only just sustain itself, so prevalence at fixed inputs swings widely with small changes (the table gives the steepness). The fair comparison is therefore at equal population prevalence: for each variant, the factor on κ that restores the model's prevalence, and then whether the pattern of prevalence across activity classes still matches the model's.
''')

code(r'''
t0 = time.time()
# the simulations run in parallel, one per process (abm.run_parallel); each seeds its own random
# stream, so the results are the same as running them in turn
far = Network(ds, NetOptions(n_draws=8, elasticity=1.0, calibrate=False))
FAR = [("msm", "gonorrhea"), ("het", "chlamydia")]
far_calls = [(simulate, (far.solve(system, ERA), k, 0, AbmOptions(population=int(20000 * ABM_SCALE), years=20, burn_in=8, dt_days=3.5)), {}) for system, k in FAR]

eq, k = eqs_one[("msm", ERA)], "gonorrhea"      # the simulation scales partnership rates by one multiplier, so it checks the single-κ model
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
    "Table 10.1. Verification far from threshold (γ = 1, κ = 1, one parameter draw): population prevalence, solved vs simulated "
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
    f"Table 10.2. Gonorrhea among MSM, {ERA}, at the draw with the median κ (30,000 people, 25 years after a 15-year run-in). "
    "Column 1: simulated ÷ solved population prevalence with the model's inputs unchanged. Column 2: the factor on κ that brings the simulation "
    "back to the model's prevalence. Column 3: how steeply simulated prevalence responds to κ. Class columns: after that re-fit, each class's "
    "prevalence relative to the model's, divided by the same ratio for the whole population. Values near 1 mean the pattern across partner counts survives."))
print(f"simulations: {time.time() - t0:.0f} s")
''')

md(r'''
## 11. Limitations

- **The exposure elasticity is a pattern between people, not a mechanism.** It was fitted to one cohort and agrees with three other data sets, but the model does not know *why* exposure rises slowly with partner count. Fewer encounters per partner, less risky sex per partner, ongoing partners among people with few new ones, and misreported counts would all produce it. It does not tell one person what adding partners would do. It was fitted on curable infections and is applied unchanged to the others; the one check available for a lasting infection, HPV among women in Natsal-3, agrees with it (Table 3.2).
- **Levels in PrEP cohorts are too low for syphilis and for urethral chlamydia** (§5). Partner count does not capture what makes PrEP users higher risk. Sorting by behaviour was the leading suspect, and it makes the fit worse, not better (Table 5.3). What remains: the syphilis prevalence the model is calibrated to (reported cases × an assumed under-count × duration), oral transmission, and partners from outside the modelled population.
- **A κ for every site fits the surveys without explaining them.** The site κ values differ several-fold (Table 4.2), so the inputs for acquisition at each site are off by different amounts: anal and oral per-act values, routes not modelled (oral–anal sex, saliva), duration by site. The urethral survey values for MSM are assumed, and the model now reproduces the assumption.
- **The lasting infections are solved as if the epidemic were steady.** HIV incidence has fallen for years while the number of people living with HIV has grown; HPV prevalence is falling as vaccinated cohorts age. The "years in prevalence" inputs (Table 4.4) fold that history into one number per era. They set the level, which is then calibrated; the pattern across activity classes is the model's.
- **People do not change activity class.** HSV-2 or HIV acquired in a busy period stays for life, so real prevalence is spread more evenly across current partner counts than the model's. The model's gradient of prevalence by partner count is probably too steep for these infections.
- **HIV among heterosexual people and hepatitis B are imported**, not solved: every partner has the survey prevalence, whatever their partner count or testing. Their risk rises with partner count only through exposure.
- **Nothing checks the lasting infections against cohorts.** There are no validation targets for HIV, HSV-2 or hepatitis B incidence by partner number, and the HPV targets (Natsal-3) measure a somewhat different thing (§5).
- **Vaccination is all-or-nothing and averaged over ages 15–49** for the population. A person's own protection in §6–§8 is that of a 25-year-old of the era unless their strategy includes the vaccines.
- **PrEP in the population** is oral, at typical adherence, for everyone in quarterly care and nobody else.
- **Diagnosed partners.** A person in §6–§8 is assumed to ask, and partners who know they carry HIV, HSV-2 or hepatitis B are assumed to say so. Someone who does not ask faces more HSV-2 risk than shown.
- **Partnerships are instantaneous** in the solved model. The simulation shows that partnership timing changes how much transmission the inputs produce by a large factor, which the calibration absorbs, and tilts the class pattern somewhat (§10).
- **κ has no clean reading.** It is a fitted constant, about 4–9 for the curable infections, sensitive to γ and to structure (Table 4.1, §10). Per-partnership risk for one new partner is therefore several times the strategy notebook's, and the two notebooks' absolute levels should not be mixed.
- **The populations sit close to the point where an infection can only just sustain itself**, as any model calibrated to prevalence of a few percent does. Prevalence then responds more than tenfold to small changes in transmission (Table 10.2), so the model would predict large community effects from modest changes in behaviour. That is untested.
- **The MSM survey is a venue sample** and probably over-represents men with many partners, but its prevalence is applied to all MSM, including the 38% with at most one new partner a year. Absolute risk for MSM with few partners is probably too high. Weighting the model's classes the way a venue survey would sample them was tried and changes the fit little (Table 5.3); the size of the over-sampling is not known.
- **Behaviour by activity class is mostly assumed**: screening shares, the PrEP-style quarterly share, doxyPEP uptake and the screening gradient are grade X or C.
- **No age structure**, no geography, no race or ethnicity, and one mixing parameter. Chlamydia is concentrated in the young; the classes mix ages.
- **Heterosexual data stop at "five or more" partners.** There is no validation target for heterosexual people with many partners, and the upper classes rest on assumptions.
- **MSM activity comes from an online convenience sample** (ARTnet), which reports quartiles and a mean but not the upper tail.
- **Countries differ.** Three of the five validation sources are Australian or British; the populations are calibrated to US surveys.
- **Condom use in a partnership is the mean of the two people's**, and realistic condom use is the pool-wide survey value, which already includes people who never use them.
- **Testing changes how long an infection lasts, and through that everyone's prevalence**, but the person's own acquisition risk in §6 does not depend on their own testing. Its benefit to the person (less time infected, earlier HIV treatment) is in the strategy notebook, not here.
- **Body sites within a person are independent** in the solved population model, and treatment at one site does not clear the others. The simulation finds this matters little once κ is re-fitted (§10).
- **Syphilis and trichomoniasis in the heterosexual system** are calibrated to very low prevalence; the model treats them as sustained within the heterosexual classes, when in reality bridging from other networks matters.
''')

md(r'''
## 12. TODO

Done since the last version: the other five infections, P(any) with and without HPV, QALYs, the strategy notebook's strategies run through this model (Table 6.4), sorting by behaviour and venue weighting (both tried, both left off: Table 5.3), and Natsal-3's HPV table.

Coming up, roughly in order:

1. **Why the sites need different multipliers** (Table 4.2). Add oral–anal transmission and revisit the anal and oral per-act values, then see whether one κ per infection can reproduce the site split. Find a measured urethral prevalence for MSM.
2. **Syphilis.** The model is far below PrEP cohorts in every variant tried. Check the calibration target first (under-count and duration are assumed), then oral transmission and pathogen-specific exposure elasticity.
3. **People who change activity class.** Lasting infections acquired in a busy period persist into a quiet one. This flattens the prevalence gradient for HSV-2, HIV and HPV, and is one candidate mechanism for the exposure elasticity.
4. **An importation term** for every infection (partners outside the modelled population: travel, other networks), in place of the all-or-nothing "imported" switch. It would also take the near-threshold edge off the calibration.
5. **A mechanism for the exposure elasticity.** Replace N^γ with something that can be checked: encounters per partner that fall with partner count (a sex-act budget), ongoing partners in the population model, and reporting error in partner counts. The simulation in §10 is the place to test each. γ may differ by infection.
6. **Feed this back into the strategy model.** Offer class-specific partner prevalence as partner pools there, so its absolute risks stop being too low for people with many partners.
7. **Validation targets for the lasting infections**: HIV incidence by partner number (EXPLORE, the Amsterdam cohort, iPrEx placebo arm), HSV-2 seroprevalence by lifetime partners (NHANES), HPV by partner number in US data. Also heterosexual cohorts with many partners (clinic attendees), US MSM cohorts, and the partner-count spread for Health in Men.
8. **A time-varying HIV epidemic**, or at least era-specific incidence targets, in place of the steady-state "years in prevalence".
9. **Replace assumed behaviour inputs**: screening and PrEP use by partner count (AMIS, NHBS), doxyPEP uptake, heterosexual screening coverage, and the tail of the MSM partner distribution.
10. **Age structure**, at least young and older adults, for chlamydia and for the vaccines.
11. **Simulation follow-ups**: lasting infections and per-site multipliers in the simulation; re-fit across several draws and for chlamydia; ongoing partnerships with concurrency; whole-person treatment in the solved model if it proves to matter.
12. **Community-level questions** the solved model can already pose: what happens to everyone's risk if more people test quarterly, use doxyPEP or take PrEP.
13. **Fit γ and ε jointly**, with weights on the draws, once there are more gradient targets; γ may differ between the MSM and heterosexual systems.
''')


def main():
    nb.main(__doc__, timeout=3600)


if __name__ == "__main__":
    main()
