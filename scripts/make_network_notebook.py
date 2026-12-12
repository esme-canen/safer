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
> - **How fast risk rises with partner count** is set by one parameter, fitted to a cohort and checked against three other data sets (§3). It describes how people with many partners differ from people with few. It is not a promise about what happens if *you* add partners and change nothing else.
> - **Women who have sex with women** (WSW, since dataset v0.21) are a third system, partnering with each other. Many also have male partners, who are outside the system, so the bacterial infections, HIV and hepatitis B are not solved there: every partner gets the WSW survey prevalence. Trichomoniasis, HPV and HSV-2 are solved. Transmission by fingers, vulva-to-vulva contact and shared toys has never been measured, the WSW activity classes are assumed, and no cohort checks the WSW results.
> - **Levels are checked against cohorts, and most fit** (§5). Of 47 published figures the model was not fitted to, it is within 2× of 39, among them every infection and site in the PrEP cohorts. Seven of the eight misses are one cohort, Health in Men (urethral chlamydia at 0.26–0.37 of observed, and two rectal gonorrhea bands). The fit came from correcting inputs after seeing where the model failed (§5b), and the syphilis figure for MSM rests on self-reported diagnoses. Nothing yet checks HIV, HSV-2 or hepatitis B against a cohort. Comparisons between kinds of partner are more reliable than absolute percentages.

**Approach.** The strategy model gives every new partner the survey prevalence of an average *person*. But partners are not average people: someone with twenty partners a year is far more likely to be your partner than someone with one, and more likely to be infected. Here, people are grouped into **types**: side (MSM; women and men who partner with each other; or WSW) × number of partners × behaviour (screening, condoms, doxyPEP). For each infection the model solves for the prevalence in every type that is consistent with that type's own acquisition rate, and calibrates the level at every surveyed body site, and for each sex, to the same survey prevalence the strategy model uses. A person's risk is then read off from who their partners are. Transmission per partnership, natural history and screening come from the strategy model's library and dataset, so both notebooks share their inputs.
''')

md(r'''
## Findings so far (dataset v0.23, default seed)

*Every number below comes from a cell of this notebook; the table it comes from is cited.*

Medians with 90% intervals over parameter draws unless stated. Risk is given as any infection, any infection except HPV (both HPV groups), and any curable infection. For HPV, HSV-2, HIV and hepatitis B it is the chance of acquiring the infection, for someone who does not carry it and who asks partners about their status. Ratios between kinds of partner are more trustworthy than the percentages: see findings 7 and 8.

1. **Risk rises far more slowly than partner count** (§3: Figure 3.1, Tables 3.1–3.3; Table 6.1).
   - Exposure that rises as (partners)^γ fits the PrEPX gradient with γ = 0.28 (95% range 0.2–0.35). Data sets not used in the fit prefer 0.21–0.39: 0.29 for the NHANES prevalence ratio, 0.39 for Natsal-3 chlamydia and for the one lasting infection with data (Natsal-3 HPV among women), 0.21 for Health in Men (Table 3.2).
   - A curve that is proportional at first and then levels off was tried in its place. It fits PrEPX a little better (log-likelihood −2.64 against −3.65) and the surveys far worse (−17.1, −9.75 and −12.6 against −0.31, −2.84 and −2.19), because prevalence rises slowly even between one partner and three (Table 3.3). The power curve stays.
   - Twenty new partners a year carry 1.59 (1.39–1.92) times the risk of any infection except HPV of two, for MSM in quarterly care; 2.25 (1.79–3.50) for women and 2.32 (1.78–3.93) for men with no routine testing.
   - This describes how people with many partners differ from people with few. It is not what happens to one person who adds partners and changes nothing else.

2. **Absolute levels** (Figures 6.1, 6.2; Tables 6.1, 6.2), to be read with findings 7 and 8. At 5 new partners a year:
   - Any infection except HPV: 58% (47%–70%) for MSM in quarterly care with PrEP, 26% (19%–36%) with doxyPEP as well; 22% (15%–35%) for women and 22% (13%–38%) for men with no routine testing. Nearly all of it is curable.
   - The MSM levels follow from how long infections last: the shorter the infection, the more new infections a year the same survey prevalence takes to sustain (finding 10). Syphilis among MSM is 5.8% a year at this level (Table 6.2).
   - The commonest infections are gonorrhea (35.4%), chlamydia (29.4%) and HPV for MSM, and non-vaccine HPV, chlamydia and trichomoniasis for heterosexual people (Figure 6.2).
   - The one-partner levels are high because the calibration loads everything that goes with being sexually active onto each reported new partner (§6).

3. **Harm ranks the infections differently** (Figure 6.3, Table 6.3: QALYs lost per 1,000 people a year at 5 partners). MSM: 19.3 (14.0–25.7) with no routine testing and no PrEP, 10.3 (7.3–14.4) in quarterly care with PrEP and doxyPEP; HIV is 45–67% of it, though it is one of the rarest infections, and syphilis 15–38%. Women: 7.0 (3.9–13.1), 66% of it chlamydia. Men: 1.01 (0.66–1.63), mostly HPV and HSV-2.

4. **The strategy notebook's strategies, run through this model** (Figure 6.4, Table 6.4: 2026 biomedical ÷ the 2016 ideal, paired, at 5 new partners a year).
   - Heterosexual people: as in the strategy notebook. At realistic adherence the two are level on infections (1.01 for women, 0.97 for men) and biomedical is ahead on QALYs (women 0.70, 0.48–0.93; men 0.80, 0.65–0.96). At perfect adherence the 2016 ideal has fewer infections (1.41 and 1.34) and the two are level on QALYs (1.07 and 1.11).
   - MSM: biomedical has fewer infections except HPV at both levels (0.47, 0.37–0.59 realistic; 0.59, 0.46–0.77 perfect) and fewer QALYs lost as well (0.74, 0.57–0.89 realistic; 0.55, 0.35–0.80 perfect). Syphilis decides it: doxyPEP prevents it, and it is 15–38% of the MSM burden (Table 6.3). The strategy notebook agrees in direction: its ratio at perfect adherence is 0.41–0.91 depending on role (its Table 8.1). This model favours biomedical more, because the calibration multiplies acquisition of the curable infections, which doxyPEP prevents, several-fold, and leaves HIV and HSV-2, which condoms prevent, almost unchanged (Figure 4.2).
   - Adding condoms to biomedical roughly halves its QALY loss at perfect adherence (MSM: 1.88 against 3.36 per 1,000).

5. **Who your partners are matters at least as much as how many** (Figure 7.1, Table 7.1: expected infections except HPV when every partner is of one kind, relative to the usual mix, for someone with 5 new partners a year).
   - *Their partner count*: about half the usual risk if every partner has 0–1 new partners a year (0.43–0.56), 1.7–2.4 times if every partner has 50 or more (MSM) or 10 or more (heterosexual).
   - *Their routine* (MSM): partners in quarterly care 0.58 (0.47–0.68), with doxyPEP as well 0.23 (0.16–0.33), with no routine testing 1.44 (1.31–1.63). In QALYs the spread is wider (0.20 to 1.78), because undiagnosed HIV sits with partners who do not test: 27% of men with HIV and no routine testing are unaware of it, against 1% in quarterly care (Table 4.4).
   - *Their last negative test*: a week ago 0.13–0.23, ninety days 0.45–0.71, a year 0.80–0.94. A recent test is worth a lot and wears off within a year.
   - *What a test does not cover*: with every partner tested a week ago, the chance of any infection is still 52% (42%–63%) for MSM, 28% for women and 30% for men: HPV, some HSV-2, and what a test misses or a partner has caught since.

6. **Ongoing partners and closed groups** (Figure 8.1, Table 8.1).
   - *Curable infections*: for MSM in quarterly care, one ongoing partner who has 5–9 new partners a year and no routine testing gives 31.9% (23.7%–41.1%) a year, against 57.8% from five new partners; one with 0–1 partners, 12.6%. Joining a closed group: 5.7% once if untested, 0.5% if tested negative on joining.
   - *Lasting infections*: one ongoing partner carries more risk in the first year than five new partners, because repeated sex with someone who carries an infection passes it on far more surely. MSM, HSV-2, HIV or hepatitis B: 4.2% (2.0%–10.3%) against 0.8%; HPV 83.0% against 42.0%.
   - *A test on joining a closed group* removes nearly all the curable risk and almost none of the rest: the routine panel has no test for HPV or HSV-2.

7. **Validation: the gradients fit, and most levels do** (Figure 5.1, Tables 5.1, 5.2).
   - *What counts as a test*: 47 published figures the model was not fitted to. They are cohort incidence by body site (PrEPX, Health in Men, the DoxyPEP trial's standard-care arm, ExGen), diagnoses in the past year in NHBS 2014, prevalence among tested against untested men in NHBS 2017, and the ratio of prevalence between partner bands in NHANES and Natsal-3. The model is within a factor of two of 39 of them, and its 90% interval overlaps the observed 95% interval for all 28 that report one.
   - *PrEP cohorts fit.* PrEPX, model ÷ observed: syphilis 0.90 (7.2 against 8.0 diagnoses per 100 person-years), rectal chlamydia 0.73, rectal gonorrhea 0.94, urethral gonorrhea 1.06, pharyngeal gonorrhea 0.82, pharyngeal chlamydia 1.07, urethral chlamydia 0.57. DoxyPEP standard-care arm: gonorrhea 0.68, chlamydia 0.94, syphilis 0.90. ExGen, which counted every infection: rectal chlamydia 1.07, pharyngeal gonorrhea 1.13, rectal gonorrhea 1.88.
   - *NHBS.* Diagnoses in the past year are 1.12 times the survey's for both infections. Men tested in the past year carry 1.23–1.38 times the rectal and throat infection of untested men in the model; the survey found 0.71–0.96 (model ÷ observed 1.34–1.73, every interval overlapping).
   - *Health in Men*, calibrated to its own prevalence: 12 of 19 within a factor of two. Urethral gonorrhea 0.87–1.77 of observed across partner bands, rectal chlamydia 1.02–1.39, rectal gonorrhea 0.25–1.19, urethral chlamydia 0.26–0.37.
   - *What still fails*: eight tests. Seven are Health in Men: all five urethral chlamydia bands and two of the rectal gonorrhea bands (finding 8). The eighth is one Natsal-3 ratio, men's chlamydia at 3 or more partners against 0–1 (0.42, intervals overlapping).
   - *Levels in another country*: Natsal-3 men's chlamydia is 2.8–4.7 times too high up to two partners and men's urinary HPV 2.6–4.5 times; those rows are shown and not counted as tests, and of the ratios between partner bands, which are counted, seven of eight fit (0.42–1.71).
   - *The heterosexual level* has only a model to be compared with: CDC's 2018 estimates of new infections among everyone aged 15–39. Gonorrhea agrees by construction (1.09 and 1.04 of CDC's figure for women and men). Chlamydia is lower here: 0.63 for women and 0.83 for men.
   - No cohort here measures HIV, HSV-2 or hepatitis B, so those levels rest on the calibration alone.

8. **What made the levels fit was the inputs, not the structure** (Tables 5.3–5.6, Figures 5.2, 5.3; Table 4.2).
   - *With the inputs of dataset v0.21* the same model is within a factor of two of 30 of the 47 tests, and gives 0.20 of observed syphilis in PrEPX (Table 5.3).
   - *Four corrections in dataset v0.22, each from a measurement*: syphilis among MSM from NHBS diagnoses in place of reported cases per all MSM (PrEPX syphilis 0.20 → 0.90, DoxyPEP 0.22 → 0.91); measured durations (PrEPX rectal chlamydia 0.59 → 0.98, ExGen 0.67 → 1.36); measured urethral prevalence among MSM (PrEPX urethral gonorrhea 3.50 → 1.07); and Health in Men compared with a model calibrated to Sydney's prevalence (rectal gonorrhea 2.70 → 0.77). Together: 38 of 47. The durations alone make the count worse (27) until the urethral prevalence they expose is corrected too.
   - *Two more in dataset v0.23* (Table 5.3, last two columns). The share of infections with symptoms is now a share of new infections, not of clinic diagnoses, and for urethral chlamydia among MSM it comes from MSM clinics: PrEPX urethral chlamydia 0.38 → 0.57 and Health in Men 0.17 → 0.29, while Health in Men rectal gonorrhea falls from 0.77 to 0.53. And only some men's routine tests include rectal and throat swabs: NHBS diagnoses go from 1.74 and 1.61 times the survey's to 1.12 and 1.13, while tested men's prevalence relative to untested men's moves away from the survey (0.97–1.34 of observed → 1.34–1.73). Together: 39 of 47.
   - *Structure does not separate the versions* (Table 5.4). One multiplier per infection scores 40, one per site and sex 39, venue weighting 37 and sorting by behaviour 36. They miss different ones: a single multiplier puts PrEPX urethral gonorrhea at 3.0 times observed and rectal chlamydia at 0.45; sorting lowers syphilis and chlamydia in PrEP cohorts to about 0.5–0.6. The levelling-off exposure curve scores 29, failing every survey ratio between partner bands by 3.8–5.5 times.
   - *One multiplier per surveyed site and sex is kept* because only it reproduces the surveys site by site: with a single multiplier MSM rectal chlamydia is 0.66 of the survey and urethral 2.18 (Table 4.2). The site multipliers still differ widely (MSM chlamydia: 4.1 urethral, 46 rectal): the inputs for acquiring infection at the rectum and throat are too low by a large factor.
   - *Urethral chlamydia in Health in Men* (Table 5.5): the cohort's own figures put the average urethral infection at no more than 0.12 years (prevalence 0.92% ÷ 7.43 diagnoses per 100 a year). The model has 0.25 years for a man tested yearly, so it cannot produce more than about half of those diagnoses whatever it is calibrated to. PrEPX does not show the same thing: there prevalence at enrolment ÷ diagnoses is 0.18 years for urethral chlamydia, the same as for rectal (Table 5.6).

9. **Partners are only modestly riskier than average people** (Figure 4.4, Tables 4.3, 4.1). The partners of the most active MSM have 1.24–1.58 times the average prevalence, depending on the infection; for heterosexual people in the top class, 1.6–2.2. So a riskier partner pool does not by itself explain why the strategy notebook's risks are too low for people with many partners. Here the gap is closed by the calibration multiplier κ, with no clean interpretation: for the curable infections 5.7–13 among heterosexual people and, among MSM, 3.9 for syphilis and about 15–17 for chlamydia and gonorrhea (the average of a small urethral and a large rectal one). For HIV among MSM it is 1.21 (0.77–1.95), for HPV 0.7–2.0, and for HSV-2 1.6 among MSM and 7.3 among heterosexual people.

10. **What drives the answers** (Figure 9.1, Table 9.1). The partner-count gradient depends on γ (rank correlation +0.79) and on like-with-like mixing (+0.57), which is an assumption. MSM infection levels depend most on how long rectal and pharyngeal chlamydia lasts (−0.58: the shorter the infection, the more new infections the survey prevalence implies) and on rectal chlamydia and gonorrhea prevalence (+0.37, +0.34); women's on mixing (+0.63), γ and the assumed duration of trichomoniasis. QALYs depend most on QALYs lost per infection: syphilis (+0.49) and HIV (+0.47) for MSM, chlamydia for women (+0.63).

11. **The agent-based check supports the pattern, and shows how fragile the level is** (Figure 10.1, Tables 10.1, 10.2; curable infections, single-multiplier model).
    - Far from the epidemic threshold, simulated prevalence is 0.93–1.01 of the solved value.
    - At calibrated values, prevalence changes by 10–16% for each 1% change in transmission. With the model's own assumptions the simulation gives 0.78 of the model's prevalence, and a 1% rise in κ restores it. Spacing a partnership's encounters a week apart multiplies prevalence by 10.3 at fixed inputs; whole-person treatment gives 0.34.
    - After re-fitting κ, prevalence by activity class stays within 0.90–1.18 of the model's pattern in all three variants. Structure the model leaves out mostly changes κ, not the pattern across partner counts.

12. **Women who have sex with women** (Tables 4.1, 6.1, 6.3, 6.4, 7.1; dataset v0.21). Every input that sets transmission between women is assumed, the activity classes are assumed, the bacterial infections, HIV and hepatitis B are imported, and no cohort checks any of it.
    - At 5 new partners a year with no routine testing: any infection 30% (22%–42%), any except HPV 8% (5%–14%), any curable 7% (4%–13%) (Table 6.1). QALYs lost 2.04 per 1,000 (1.32–3.16), 39% of it chlamydia and 28% HSV-2 (Table 6.3).
    - Twenty new partners a year carry 2.08 (1.74–2.83) times the risk of any infection except HPV of two (Table 6.1). Partners with 0–1 female partners a year give 0.61 (0.43–0.77) of the usual mix's expected infections except HPV, partners with 10 or more 1.46 (1.21–1.88), and partners tested negative a week ago 0.22 (0.16–0.30) (Table 7.1).
    - The strategy notebook's comparison holds here: 2026 biomedical ÷ the 2016 WSW ideal is 0.69 (0.52–0.83) for QALYs and 0.87 (0.76–0.94) for any infection except HPV (Table 6.4).
    - κ is 5.2 (2.7–11.5) for trichomoniasis and 4.7 (1.6–11.6) for HSV-2 (Table 4.1): with the assumed per-act values, sex between women does not reproduce survey prevalence unaided. Partners outside the system, or transmission the inputs understate, carry the rest.
''')

code(r'''
import os, sys, pathlib, time
sys.path.insert(0, str(pathlib.Path.cwd() / "lib"))

import textwrap
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from IPython.display import display

from safer import Dataset, analysis, plots
from safer.network import Network, NetOptions
from safer.abm import simulate, refit, run_parallel, AbmOptions
from safer.plots import PATHOGEN_LABELS, PATHOGEN_COLORS, STRATEGY_COLORS, SLOTS, MUTED, INK, INK_2, SURFACE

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
OWN = {("msm", "men"): "quarterly", ("het", "women"): "unscreened", ("het", "men"): "unscreened",
       ("wsw", "women"): "unscreened"}                                                           # default "you" in §6-8
panels = [(system, side) for system, sysm in net["systems"].items() for side in sysm["sides"]]  # every side of every system
NP = len(panels)
# what a system's activity classes count
CLASS_UNIT = {"msm": "new partners a year", "het": "partners in the last 12 months", "wsw": "female partners in the last 12 months"}


def low1(text):
    """lower-case the first letter only (keeps PrEP, doxyPEP)"""
    return text[0].lower() + text[1:]


def ci_rows(ax, items, log=True, ref=1.0, pct=False, band=None, fontsize=8.5):
    """One row per item, top to bottom: the median (dot) and 90% interval (line) of an array of draws.
    An item is (label, draws, colour, hollow) or (label, [(draws, colour, hollow), ...]) for several
    dots on one row. On a log axis a value at or below zero is drawn as an open '<' at a floor."""
    rows = [(it[0], [tuple(it[1:])]) if len(it) == 4 else it for it in items]
    vals = np.concatenate([np.ravel(d) for _, ser in rows for d, _, _ in ser])
    floor = vals[vals > 0].min() / 3 if log and (vals > 0).any() else None
    y = np.arange(len(rows))[::-1]
    for yi, (_, ser) in zip(y, rows):
        for j, (d, color, hollow) in enumerate(ser):
            off = (j - (len(ser) - 1) / 2) * 0.22
            lo, med, hi = np.quantile(d, 0.05), np.median(d), np.quantile(d, 0.95)
            if log and lo <= 0:
                ax.plot(floor, yi + off, "<", ms=5, color=color, alpha=0.7); lo = floor
            ax.plot([lo, max(hi, floor or hi)], [yi + off] * 2, color=color, lw=2, alpha=0.55, solid_capstyle="butt")
            if log and med <= 0:
                ax.plot(floor, yi + off, "<", ms=8, color=color, mec=SURFACE)
            else:
                ax.plot(med, yi + off, "o", ms=7 if hollow else 8, color=SURFACE if hollow else color, mec=color if hollow else SURFACE,
                        mew=1.8 if hollow else 1.0, zorder=3)
    ax.set_yticks(y, [r[0] for r in rows], fontsize=fontsize)
    ax.grid(axis="y", visible=False); ax.tick_params(axis="y", length=0)
    if band:
        ax.axvspan(*band, color=MUTED, alpha=0.12, lw=0)
    if ref is not None:
        ax.axvline(ref, color=MUTED, lw=1, zorder=1)
    if log:
        ax.set_xscale("log")
        pos = vals[vals > 0]
        decades = np.log10(pos.max() / pos.min()) if len(pos) else 0   # many decades: label only powers of ten, fewer of them
        ax.xaxis.set_major_locator(mpl.ticker.LogLocator(base=10, subs=(1,) if decades > 2.5 else (1, 2, 5), numticks=4 if decades > 4 else 12))
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{100 * v:g}%" if pct else f"{v:g}"))
    elif pct:
        ax.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0))


def dot_legend(handles_spec, ax=None, fig=None, **kw):
    """Legend from (label, colour, hollow) triples: dots like ci_rows'."""
    h = [plt.Line2D([], [], color=c, marker="o", ms=7, lw=2, alpha=1, mfc=SURFACE if hol else c, mec=c, mew=1.8, label=l) for l, c, hol in handles_spec]
    return (fig or ax).legend(handles=h, frameon=False, **kw)


def mi(x, pct=False, digits=2):
    """median (5th–95th percentile) of an array of draws"""
    m, lo, hi = np.median(x), np.quantile(x, 0.05), np.quantile(x, 0.95)
    if pct:
        return f"{m:.{digits}%} ({lo:.{digits}%}–{hi:.{digits}%})"
    return f"{m:.{digits + 1}g} ({lo:.{digits + 1}g}–{hi:.{digits + 1}g})"
''')

md(r'''
## 1. Who has how many partners

Each system is split into activity classes. For MSM the classes are new partners per year, from the ARTnet study (one-time partners: a quarter of men have none, half have two or fewer, a quarter have eight or more, and the mean is 8.5). For heterosexual men and women they are the survey categories of the National Survey of Family Growth, partners in the last 12 months, with an assumed number of *new* partners for each. Men report more partners than women, so both are scaled to meet in the middle. For WSW the classes count female partners in the last 12 months; their shares are assumed (a UK survey of lesbian and bisexual women found a median of one female partner a year), and the new-partner rates are the heterosexual ones.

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
- **Prevalence.** A type's prevalence at a site follows from its acquisition rate and how long an infection there lasts. For curable infections that is the time untreated, given how often that type screens; among MSM only some of those screens include rectal and throat swabs (dataset v0.23, §5b). For the others it is the time an infection stays counted in a survey: about two years for HPV, and for HSV-2 and HIV the number of people living with the infection divided by the number who acquire it each year (about 33 and 37 years).
- **Solve.** Acquisition depends on partners' prevalence and prevalence depends on acquisition, so the two are solved together.
- **Calibrate.** κ multiplies the acquisition rate. There is one κ for every body site and sex that has a survey value, set in every draw so that the model's prevalence there equals that draw's survey prevalence (NHANES for the heterosexual system; the NHBS venue survey, by site, for MSM). Until dataset v0.19 there was a single κ per infection; §4 and §5 show what changed. Syphilis has no prevalence survey, so its κ is set to reproduce new infections a year, estimated from diagnoses (dataset v0.22), and its prevalence is an output.

In the WSW system the bacterial infections, HIV and hepatitis B are imported (see the note at the top); a partnership is fingers on most encounters, with oral sex, vulva-to-vulva contact and shared toys in some partnerships, as in the strategy notebook.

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

So the model has an **exposure elasticity γ**: someone with *N* new partners a year has the exposure of *N*^γ standard partnerships. γ = 1 is proportional. The cell below fits γ to the four PrEPX hazard ratios and then asks the other data sets, which were not used in the fit, what γ they prefer. For the surveys the comparison is the *ratio* of prevalence between partner bands (each band against the lowest), because the surveys' overall level belongs to their own country and years (§5). The last of them is high-risk HPV among women in Natsal-3: the only check on whether a γ fitted to curable infections also suits one that lasts. (Natsal-3's HPV figures for men are left out of this check: they come from urine, which finds little of men's HPV. They are in §5.)

**Is a power of the partner count the right curve?** The obvious alternative is one that is proportional for the first few partners and then levels off: exposure = *N* / (*N* + *h*), where *h* is the partner count at which exposure reaches half its ceiling. Table 3.3 scans it the same way. It matches the PrEPX hazard ratios about as well as the power curve, because those flatten at the top. It fails the surveys: among people with one to five partners a year it is nearly proportional, and prevalence there rises much more slowly than that. The power curve is kept.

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
    b = table[(table.measure == "incidence_per_100py") & (table.band != "all") & (table.band != "1–1")]
    return float(np.mean([np.polyfit(np.log(g.partners_per_year.values), np.log(g[col].values), 1)[0] for _, g in b.groupby(["pathogen", "site"])]))

def scan_curve(**curve):
    """One exposure curve against every gradient data set: (the PrEPX hazard-ratio rows, a row of Table 3.1 or 3.3)"""
    n2 = Network(ds, NetOptions(n_draws=min(N_DRAWS, 300), **curve))
    prepx = n2.solve("msm", "2016").validate("prepx")
    het = n2.solve("het", "2016")
    natsal = het.validate("natsal3")
    him = n2.solve("msm", "2006").validate("him")
    hr = prepx[prepx.measure == "hazard_ratio"]
    return hr, him, {"PrEPX: model hazard ratio, >50 vs 1–5 partners": hr.model.iloc[-1],
                     "PrEPX hazard ratios (fitted)": loglik(prepx, "hazard_ratio"),
                     "NHANES prevalence ratio, 2+ partners vs 1": loglik(het.validate("nhanes_2007_2012"), "prevalence_ratio"),
                     "Natsal-3 chlamydia prevalence ratios": loglik(natsal, "prevalence_ratio", "chlamydia"),
                     "Natsal-3 HPV prevalence ratios, women": loglik(natsal, "prevalence_ratio", "hpv9v+hpv_other", "f"),
                     "Health in Men: model slope": him_slope(him, "model")}

GRID = np.round(np.arange(0.10, 0.5001, 0.025), 3)
scan, hr_at = [], {}
for gam in list(GRID) + [0.7, 1.0]:
    hr_at[gam], him, row = scan_curve(elasticity=float(gam))
    scan.append({"γ": gam, **row})
scan = pd.DataFrame(scan).set_index("γ")
obs_slope = him_slope(him, "observed")
display(scan.loc[[0.1, 0.2, 0.25, 0.275, 0.3, 0.35, 0.4, 0.5, 0.7, 1.0]].style.format("{:.3g}").format_index("{:.3g}").set_caption(
    "Table 3.1. Scanning the exposure elasticity γ. Column 1: the model's hazard ratio for the top PrEPX band (observed: 2.47). "
    "Columns 2–5: log-likelihood of each data set (higher is better; only column 2 is used to set γ). The survey columns compare "
    "the ratio of prevalence in each partner band to the lowest band. "
    f"Column 6: the model's slope of log incidence on log partners in Health in Men (observed: {obs_slope:.2f})."))

fit = []
for col in ["PrEPX hazard ratios (fitted)", "NHANES prevalence ratio, 2+ partners vs 1", "Natsal-3 chlamydia prevalence ratios",
            "Natsal-3 HPV prevalence ratios, women"]:
    w = np.exp(scan.loc[GRID, col] - scan.loc[GRID, col].max()); w = w / w.sum(); cdf = np.cumsum(w.values)
    fit.append({"data set": col, "γ (posterior mean)": float((w * GRID).sum()),
                "95% range": f"{GRID[np.searchsorted(cdf, 0.025)]:.3g}–{GRID[min(len(GRID) - 1, np.searchsorted(cdf, 0.975))]:.3g}"})
fit.append({"data set": "Health in Men incidence gradient", "γ (posterior mean)": float(np.interp(obs_slope, scan.loc[GRID, "Health in Men: model slope"], GRID)),
            "95% range": "slope match; no interval"})
g_row = ds.rows[ds.match("partner_exposure_elasticity")]
fit.append({"data set": "dataset row used in every other section", "γ (posterior mean)": float(g_row["mode"]), "95% range": f"{g_row['low']}–{g_row['high']} (PERT)"})
display(pd.DataFrame(fit).set_index("data set").style.format({"γ (posterior mean)": "{:.2f}"}).set_caption(
    "Table 3.2. The exposure elasticity each data set prefers (uniform prior on 0.10–0.50). Only the first row was used to set the dataset value."))

# The alternative curve: proportional at first, then levelling off
best = float(scan.loc[GRID, "PrEPX hazard ratios (fitted)"].idxmax())
sat = [{"curve": f"power, γ = {best:g} (best fit to PrEPX)", **scan.loc[best].to_dict()}]
for h in [2, 4, 6, 8, 12, 20]:
    sat.append({"curve": f"levelling off, half of the ceiling at {h} partners a year", **scan_curve(saturation=float(h))[2]})
sat = pd.DataFrame(sat).set_index("curve")
display(sat.style.format("{:.3g}").set_caption(
    "Table 3.3. The same comparison for a curve that levels off: exposure = N / (N + h). Columns as in Table 3.1 "
    f"(log-likelihoods: higher is better; observed top-band hazard ratio 2.47 and Health in Men slope {obs_slope:.2f})."))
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

**The multiplier κ** (Table 4.1, and by site in Figure 4.2; where an infection has several, Table 4.1 gives their geometric mean) is whatever it takes to reproduce survey prevalence. For the curable infections it is between about 4 and 17 (heterosexual system 5.7–13; MSM about 15–17 for chlamydia and gonorrhea and 3.9 for syphilis): with γ well below 1, the inputs alone produce too little transmission to sustain the prevalence the surveys find. Do not read its size as a measurement. A man with 80 partners a year counts as fewer than four standard partnerships, so κ has to scale that back up; it also stands in for everything the model leaves out (ongoing partners, partnerships that take time). And §10 shows that near these prevalence levels a 1% change in transmission moves prevalence by more than 10%, so κ is pinned down tightly by the surveys while saying little about any one input. For HIV and HSV-2 among MSM and for HPV, κ is between about 0.7 and 2: those inputs come near to reproducing prevalence unaided. HSV-2 among heterosexual people needs about 7. The rows for HIV among heterosexual people and for hepatitis B are not fitted: those infections are imported (§2), and the row shows the average of the system's other multipliers, which is what a person's risk calculation uses.

**One κ per site and sex** (Table 4.2, Figure 4.3). With a single κ per infection, only the total was fitted, and how it divided between sites and sexes was a check. That check failed in one consistent direction among MSM: too little rectal infection and too much urethral, for chlamydia, gonorrhea and both HPV groups, and far too much oral HPV. The last two columns of Table 4.2 keep that comparison. The model now gives each surveyed site its own κ, so it reproduces every survey value. The price is that the κ values differ widely between sites (MSM chlamydia: about 4 at the urethra, 46 at the rectum, 25 at the throat), which says the inputs for acquiring infection at each site (per-act transmission by act and role) are off by different amounts. The rectal and pharyngeal values rose with dataset v0.22: a shorter infection needs more acquisition to hold the same prevalence. Urethral prevalence among MSM was not in the survey: since dataset v0.22 those rows are measurements from a Sydney cohort and San Francisco clinics.

**Lasting infections** (Table 4.4) lists the three additions for HPV, HSV-2, HIV and hepatitis B: the share protected by vaccination, the share of carriers who do not know, and the years an infection stays in prevalence.

**Average person against average partner** (Table 4.3, Figure 4.4) is the point the strategy model missed. With γ near 0.28 the gap is modest: the strategy model's too-low risks for people with many partners were not mainly a partner-prevalence problem.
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
            inc = nw.survey_incidence(k, system, ERA)
            if inc is not None:                     # calibrated to new infections a year; the prevalence row above is then an output
                rows[-1]["survey"] = mi(survey[s]["any"], pct=True) + " (derived, not fitted)"
                rows.append({"who": SIDE[(system, s)], "infection": PATHOGEN_LABELS[k], "site": "new infections per 100 people a year",
                             "survey": mi(100 * inc[s]["any"]), "model": mi(100 * eq.population_incidence(k, s)),
                             "multiplier κ for this site": mi(eq.kap[k][s][0]), "model with a single κ": mi(100 * one.population_incidence(k, s)),
                             "single κ: model ÷ survey": mi(one.population_incidence(k, s) / inc[s]["any"])})
display(pd.DataFrame(rows).set_index(["who", "infection", "site"]).style.set_caption(
    f"Table 4.2. Population prevalence by site, {ERA}, median (90% interval). The model reproduces every survey value, with one multiplier per "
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
fig.suptitle(f"Figure 4.1. Prevalence by activity class, {ERA}: median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

code(r'''
# Figures 4.2 and 4.3: the multiplier for every surveyed site and sex, and what a single multiplier per infection got wrong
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
        ("4.2", "the multiplier κ for each surveyed site and sex", "κ (log scale; 1 = the inputs reproduce the survey unaided)",
         lambda system, k, s, xi, x, sv: eqs[(system, ERA)].kap[k][s][xi], None),
        ("4.3", "with a single multiplier per infection, how far the split between sites and sexes misses the survey",
         "model ÷ survey (log scale; grey band: within 2×)",
         lambda system, k, s, xi, x, sv: eqs_one[(system, ERA)].population_prevalence(k, s, x) / sv, (0.5, 2))]:
    # Figure 4.3 leaves out a system with one survey value per infection (WSW), where a single multiplier fits it exactly
    systems = [sy for sy in net["systems"] if fig_no == "4.2" or len(surveyed[sy]) > len({k for k, *_ in surveyed[sy]})]
    fig, axes = plt.subplots(1, len(systems), figsize=(6.8 * len(systems), 6.2))
    for ax, system in zip(axes, systems):
        items = [(label, value(system, k, s, xi, x, sv), PATHOGEN_COLORS[k], False) for k, s, xi, x, label, sv in surveyed[system]]
        ci_rows(ax, items, band=band)
        ax.set_title(net["systems"][system]["label"]); ax.set_xlabel(xlabel)
    fig.suptitle(f"Figure {fig_no}. {title[0].upper() + title[1:]}, {ERA}: median and 90% interval", x=0.01, ha="left")
    plt.tight_layout(); plt.show()
''')

code(r'''
# Figure 4.4: prevalence among the actual partners of the least and most active, relative to an average person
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
fig.suptitle(f"Figure 4.4. How much riskier partners are than average people, {ERA}: median and 90% interval (Table 4.3)", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## 5. Validation against cohorts and surveys

Each row below is a published number set beside the model's. Five kinds of row are **not** tests:

- the four PrEPX hazard ratios, which set γ;
- the prevalence a cohort found in its own setting (Health in Men). Sydney in 2001–07 had far less gonorrhea than US venue surveys of 2017, so for that cohort the model is calibrated to the cohort's own baseline prevalence and the test is the incidence that follows. A site the cohort did not measure is scaled by the same factor as the sites it did;
- prevalence *levels* in surveys from another country or period (NHANES 2007–12, Natsal-3). They are shown, but the test is the ratio of each partner band to the lowest;
- CDC's estimates of new chlamydia and gonorrhea infections among everyone aged 15–39 in 2018. They are a model's output, and for gonorrhea that model supplied this one's prevalence and clearance times, so agreement there is built in. They are the only figures to set beside the heterosexual system's level, and they show that chlamydia among women comes out lower here than in CDC's model;
- prevalence among PrEPX's members on the day they enrolled. The model's figure is what they would carry under the study's quarterly tests; before enrolling they were tested less often, so the observed value should be the higher one. It is context for Table 5.6.

Everything else is a test, and the model was not fitted to any of it.

How each comparison is made:

- **Cohort incidence** counts *diagnoses*. The model's new infections are multiplied by the chance an infection is diagnosed before it clears under the cohort's own testing schedule. Cohort members are modelled as people with the reported number of partners (six-month or three-month counts are annualised), behaving like the type named in `network.yaml`.
- **Whole-cohort** rows average over the cohort's reported spread of partner counts. Health in Men did not report that spread, so only its bands are compared.
- **ExGen** (Seattle) had men swab themselves every week and tested the swabs afterwards, so it counted every infection, diagnosed or not. The model's figure there is new infections, with no detection step.
- **NHBS 2014** asked a venue sample of US MSM whether they had been diagnosed in the past year. The model's figure is the share of the whole MSM population diagnosed at least once, each type under its own testing. Since dataset v0.23 only some of those tests include rectal and throat swabs (§5b). The answers are self-reported: when men's answers were checked against health-department records, about half of past-year infections were reported as such, and about as many older ones were wrongly placed in the past year, so the two errors roughly cancel.
- **NHBS 2017** swabbed men's rectums and throats in five cities and reported prevalence separately for men who had and had not been tested in the past year. The row is the ratio of the two; the model's is prevalence among its testing types over prevalence among the type with no routine testing.
- **Survey prevalence** rows compare the model's genital prevalence in the matching activity classes. The Natsal-3 HPV rows are high-risk HPV in urine; the model's figure is either HPV group. The type lists differ a little and urine finds less HPV than a swab, most of all in men.
- There are no cohort targets yet for HIV, HSV-2 or hepatitis B, and none at all for WSW.

Caveats: PrEPX and Health in Men are Australian and Natsal-3 is British, while the model's populations are calibrated to US surveys. PrEP cohorts, and ExGen and the DoxyPEP trial more so, select for people at high risk in ways partner counts do not capture (ExGen required a recent rectal infection, syphilis or many partners).
''')

code(r'''
val = pd.concat([eqs[(c["system"], c["era"])].validate(name) for name, c in net["cohorts"].items()], ignore_index=True)
val["cohort_label"] = val.cohort.map(lambda c: net["cohorts"][c]["label"].split(":")[0])
val["ratio"] = val.model / val.observed.where(val.observed > 0)
UNIT = {"incidence_per_100py": "diagnoses per 100 person-years", "infections_per_100py": "infections per 100 person-years (all counted)",
        "diagnosed_past_year_pct": "% diagnosed in the past year", "quarterly_share": "% of quarterly visits with a diagnosis",
        "hazard_ratio": "hazard ratio vs lowest band", "local_prevalence_pct": "prevalence in the cohort's setting, %",
        "prevalence_pct": "prevalence, %", "prevalence_ratio": "prevalence ratio vs lowest band",
        "population_infections_per_100py": "new infections per 100 people a year, whole population",
        "enrolment_prevalence_pct": "prevalence at enrolment, %", "tested_prevalence_ratio": "prevalence ratio, tested in the past year vs not"}
# what each kind of row is for; everything not listed is a test
ROLE = {"hazard_ratio": "sets γ", "local_prevalence_pct": "calibrated to it", "prevalence_pct": "level from another country or period",
        "population_infections_per_100py": "consistency with a CDC model that shares inputs",
        "enrolment_prevalence_pct": "context: before the cohort's testing began"}
val["role"] = val.measure.map(ROLE).fillna("test")
# do the model's 90% interval and the observed 95% interval overlap? (only where the source gives an interval)
val["overlap"] = np.where(val.obs_low.notna() & np.isfinite(val.model), (val.model_p95 >= val.obs_low) & (val.model_p05 <= val.obs_high), np.nan)

def show(v):
    obs = [f"{r.observed:.3g}" + (f" ({r.obs_low:.3g}–{r.obs_high:.3g})" if np.isfinite(r.obs_low) else "") for r in v.itertuples()]
    mod = ["partner spread not reported" if not np.isfinite(r.model) else f"{r.model:.3g} ({r.model_p05:.3g}–{r.model_p95:.3g})" for r in v.itertuples()]
    who = v.sex.map({"f": "women", "m": "men", "both": "both sexes", "": ""})
    return pd.DataFrame({"cohort": v.cohort_label.values, "measure": v.measure.map(UNIT).values, "role": v.role.values, "infection": v.pathogen.replace({"hpv9v+hpv_other": "HPV, either group", "chlamydia+gonorrhea+syphilis": "chlamydia, gonorrhea or syphilis"}).values,
                         "site": (v.site + np.where(who != "", ", " + who, "")).values, "partners (band)": v.band.values,
                         "observed": obs, "model": mod, "model ÷ observed": [f"{x:.2f}" if np.isfinite(x) else "–" for x in v.ratio]})

display(show(val).set_index(["cohort", "measure", "role", "infection", "site", "partners (band)"]).style.set_caption(
    "Table 5.1. Observed (95% interval where reported) vs modelled (median and 90% interval over draws). "
    "Partner bands are counts over the cohort's recall period (PrEPX and Health in Men: 6 months; surveys: 12 months)."))

def tally(g):
    """how many of a group of targets the model comes within a factor of two of, and how many intervals overlap"""
    iv = g[g.overlap.notna()]
    return {"targets": len(g), "within 2×": int(((g.ratio > 0.5) & (g.ratio < 2)).sum()),
            "intervals overlap": f"{int(iv.overlap.sum())} of {len(iv)}" if len(iv) else "no interval reported"}

ok = val[np.isfinite(val.ratio)]
rows = []
for (label, measure, role), g in ok.groupby(["cohort_label", "measure", "role"], sort=False):
    rows.append({"cohort": label, "measure": UNIT[measure], "role": role, **tally(g),
                 "median model ÷ observed": g.ratio.median(), "lowest": g.ratio.min(), "highest": g.ratio.max()})
for role, g in ok.groupby("role", sort=False):
    rows.append({"cohort": "all cohorts", "measure": "every measure", "role": role, **tally(g),
                 "median model ÷ observed": g.ratio.median(), "lowest": g.ratio.min(), "highest": g.ratio.max()})
display(pd.DataFrame(rows).set_index(["cohort", "measure", "role"]).style.format({"median model ÷ observed": "{:.2f}", "lowest": "{:.2f}", "highest": "{:.2f}"}).set_caption(
    "Table 5.2. How close the model comes, by cohort and measure, with totals by role at the bottom. Only rows whose role is ‘test’ "
    "count as tests. ‘Intervals overlap’: the model's 90% interval and the observed 95% interval share some value."))
''')

md(r'''
### 5b. What made the levels fit: inputs, not structure

Until dataset v0.21 this model was about five times too low for syphilis in PrEP cohorts, and off by a factor of two or more for half its level targets. Four structural additions had been tried (below), and none closed the gap. The reason is simple once seen. A cohort's predicted incidence is, roughly,

> (prevalence the model is calibrated to ÷ how long an infection lasts) × (the cohort's exposure relative to the average person) × (share of infections diagnosed).

The network sets only the middle factor, and §3 already fits it. A misfit that differs by infection and by site therefore comes from the first factor: the calibration targets and durations taken from the dataset. Dataset v0.22 corrected four of them and v0.23 two more, each from a published measurement. Table 5.3 and Figure 5.2 add them one at a time.

1. **Syphilis among MSM is calibrated to diagnoses in the population the other MSM targets come from.** Chlamydia, gonorrhea and HIV among MSM are calibrated to NHBS, a venue survey of sexually active men. Syphilis was calibrated to reported primary and secondary cases divided by *all* MSM (about 0.3% a year), a much less active population. NHBS asks about syphilis diagnoses too: 5.2% of men in 2014 and 2.4% in 2008 reported one in the past year. The model now uses those, and calibrates syphilis to new infections a year, not to a prevalence built from an assumed duration. For heterosexual people it still uses reported cases, now multiplied by the 4.2 infections per reported case that CDC's own estimates imply (it was an assumed 1.3).
2. **Durations are the measured ones.** Rectal chlamydia: 0.36 years (ExGen's weekly swabs), not an assumed 1.0. Genital gonorrhea: the clearance times in CDC's incidence estimates (about 46 days in men and 91 in women), not an assumed half-year. Urethral chlamydia in men: CDC's 361 days, where the dataset had a 2.8-year estimate from an evidence synthesis whose range ran to 19 years. Because gonorrhea now clears faster in men than in women, its heterosexual prevalence is taken by sex from the same CDC estimates (0.29% of women, 0.09% of men, where one figure served both); no test target involves it, and the comparison with CDC's incidence (Table 5.1) is what it was chosen to satisfy.
3. **Urethral prevalence among MSM is measured**, in Health in Men and in San Francisco clinics: about 0.5% for gonorrhea and 1.8% for chlamydia, where the dataset assumed 1.5% and 2.5%.
4. **Health in Men is compared with a model calibrated to its own prevalence**, as described above.
5. **The share of infections with symptoms is a share of new infections** (dataset v0.23). The source reports what share of the infections *diagnosed* in two San Francisco clinics had symptoms. People with symptoms come in; a symptomless infection is diagnosed only if a screen finds it before it clears. So diagnoses over-represent infections with symptoms. Allowing for that takes the rectal share from 15% to about 4%. For urethral chlamydia among MSM the same clinics (58% of diagnoses) give about 44% of new infections; the model had 16%, a general-population figure.
6. **Only some routine tests include rectal and throat swabs** (dataset v0.23). The model had every test cover three sites. In a 2017 survey of US MSM, about 30% of men who tested outside PrEP care, and 57% of those in it, had a given site swabbed. At the rectum and throat, each testing type is now a mix of men tested there and men who never are. A cohort's own protocol, and a person's own tests in §6–§8, still cover every site.

**The structural additions** (Table 5.4, Figure 5.3) were re-run with the corrected inputs. Each is a `NetOptions` setting; only the first is switched on in the rest of this notebook.

- **One multiplier per surveyed site and sex** (the default since dataset v0.19), instead of one per infection.
- **Sorting by behaviour.** Half of all partnerships form within one's own group: people in quarterly PrEP-style care with each other, everyone else with each other.
- **Venue-survey weighting.** The MSM prevalence surveys sample at venues and probably over-sample men with many partners. Here the survey is matched with classes weighted by (new partners)^0.3 instead of equally.
- **An exposure curve that levels off** (§3, Table 3.3), at the half-point that best fits PrEPX.

**What still does not fit.** Eight of the 47 tests are outside a factor of two, and some that are inside lean one way.

- **Urethral chlamydia in Health in Men** (0.26–0.37 of observed; Table 5.5). The cohort's own figures leave little room: 0.92% of men had it at baseline and 7.4 per 100 were diagnosed each year, so an infection can have lasted no more than about six weeks on average. In the model it lasts about three months for a man tested yearly. Nine in ten of those diagnoses were reported by the men between the study's yearly tests: 7.0 per 100 person-years, against 0.83 found by the study's own urine tests. For anal chlamydia the two routes found about the same (2.2 and 2.75). Either urethral chlamydia in these men was found and treated within weeks, which a mostly symptomless infection is not, or many of the reported diagnoses were urethritis treated as chlamydia without a positive test. PrEPX, where every diagnosis is a laboratory result, does not show the same thing: prevalence at enrolment ÷ diagnoses is 0.18 years for urethral chlamydia, as for rectal (Table 5.6), and the model gives 0.57 of its urethral diagnoses. No measurement of how long urethral chlamydia lasts among MSM was found. A study that retested people between screening and treatment (van Liere 2019) cannot supply one: its ten-day clearance rate would mean five months for vaginal infections, which longer follow-up puts at over a year.
- **Rectal gonorrhea in Health in Men** (two of five bands under half). Two thirds of its anal gonorrhea diagnoses were made between study visits. The model can find an infection only through symptoms (about 4% of rectal infections) or the cohort's yearly test. Men also tested elsewhere and were treated as contacts of partners with gonorrhea, and neither is modelled. Halving the cohort's testing interval was tried: rectal gonorrhea fits and rectal chlamydia then overshoots by as much.
- **Tested against untested men** (NHBS 2017; all four within a factor of two, all four on the same side). In the model, men who test carry 1.2–1.4 times the rectal and throat infection of men who do not, because testing goes with having more partners and most tests do not sample those sites. The survey found slightly less in tested men (0.71–0.96, each interval including 1). With every test covering every site the model matched this ratio and gave 1.6–1.7 times the survey's diagnoses; with measured swab coverage it matches the diagnoses and overshoots the ratio (Table 5.3). Both cannot be right at once in this model, so something about who tests is wrong: probably testing is less concentrated among the most active men than the assumed behaviour shares make it.
- **ExGen rectal gonorrhea** (1.88) rests on 20 infections, and the cohort's partner counts are two-month counts multiplied by six, which overstates distinct partners in a year.
- **CDC's chlamydia estimate for women** (0.63; a consistency check, not a test). CDC's model has chlamydia lasting 398 days in women and this one 1.35 years, so the same prevalence implies fewer new infections here.
- **One Natsal-3 ratio** (men's chlamydia, 3 or more partners against 0–1: 0.42). The lowest band's prevalence is 0.6% with a wide interval.

Two alternatives were tried and not adopted, because no measurement supports them: giving urethral chlamydia among MSM the rectal duration (0.36 years) brings PrEPX to 1.1 and Health in Men to 0.5 but puts NHBS diagnoses back at 1.5 times the survey's; and the shorter testing interval for Health in Men, above.
''')

code(r'''
V_DRAWS = min(N_DRAWS, 1000)
TESTED = sorted(set(val.measure[val.role == "test"]))

def against_tests(variants, table_no, caption):
    """Median model ÷ observed for each group of test targets under several versions of the model,
    given as {name: (dataset, NetOptions arguments)}. Returns the numbers and the within-2× counts."""
    vv = []
    for vname, (data, kw) in variants.items():
        n3 = Network(data, NetOptions(n_draws=V_DRAWS, **kw))
        t = pd.concat([n3.solve(c["system"], c["era"]).validate(name) for name, c in net["cohorts"].items()], ignore_index=True)
        t = t[np.isfinite(t.model) & (t.observed > 0) & t.measure.isin(TESTED)]
        vv.append(t.assign(variant=vname, ratio=t.model / t.observed))
    vv = pd.concat(vv, ignore_index=True)
    vv["group"] = vv.cohort.map(lambda c: net["cohorts"][c]["label"].split(":")[0].split(",")[0]) + ": " + vv.pathogen.map(lambda k: "HPV" if "hpv" in k else k) \
        + np.where(vv.site.isin(["any", "genital"]), "", ", " + vv.site) + np.where(vv.measure == "prevalence_ratio", ", ratio between partner bands", "")
    num = vv.groupby(["group", "variant"], sort=False).ratio.median().unstack("variant")[list(variants)]
    total = vv.groupby("variant").ratio.agg(lambda r: f"{int(((r > 0.5) & (r < 2)).sum())} of {len(r)}")[list(variants)]
    out = pd.concat([num.map(lambda x: f"{x:.2f}"), pd.DataFrame([total.values], index=["test targets within 2× of observed"], columns=list(variants))])
    display(out.style.set_caption(f"Table {table_no}. {caption} Median model ÷ observed for each group of test targets ({V_DRAWS} draws each); 1 is a perfect match."))
    return num, total

def variants_figure(num, total, title):
    fig, ax = plt.subplots(figsize=(10.5, 0.34 * len(num) + 1.6))
    col = dict(zip(num.columns, SLOTS))
    ci_rows(ax, [(g, [([num.loc[g, v]], col[v], False) for v in num.columns]) for g in num.index], band=(0.5, 2))
    ax.set_xlabel("median model ÷ observed for the group (log scale; grey band: within 2×)")
    dot_legend([(f"{v} ({total[v]} within 2×)", col[v], False) for v in num.columns], ax=ax, loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8.5)
    ax.set_title(title, loc="left")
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
INPUTS = {"inputs as in dataset v0.21": (ds.with_rows(OLD_SYPHILIS + OLD_DURATIONS + OLD_URETHRAL + OLD_SYMPTOMS), dict(incidence_targets=False, local_calibration=False, **v22)),
          "+ syphilis from NHBS diagnoses": (ds.with_rows(OLD_DURATIONS + OLD_URETHRAL + OLD_SYMPTOMS), dict(local_calibration=False, **v22)),
          "+ measured durations": (ds.with_rows(OLD_URETHRAL + OLD_SYMPTOMS), dict(local_calibration=False, **v22)),
          "+ measured urethral prevalence, MSM": (ds.with_rows(OLD_SYMPTOMS), dict(local_calibration=False, **v22)),
          "+ Health in Men's own prevalence (dataset v0.22)": (ds.with_rows(OLD_SYMPTOMS), v22),
          "+ share with symptoms among new infections": (ds, v22),
          "+ swabs at only some tests (this notebook)": (ds, dict())}
t53, total53 = against_tests(INPUTS, "5.3", "The input corrections of datasets v0.22 and v0.23, added one at a time from left to right.")
variants_figure(t53, total53, "Figure 5.2. The input corrections against the test targets (Table 5.3)")

best_h = float(sat.index[1:][np.argmax(sat["PrEPX hazard ratios (fitted)"].values[1:])].split(" at ")[1].split()[0])
STRUCTURE = {"one multiplier per infection": (ds, dict(calibrate="total")),
             "one per surveyed site and sex (this notebook)": (ds, dict()),
             "… and sorting by behaviour (0.5)": (ds, dict(sorting=0.5)),
             "… and venue-survey weighting (0.3)": (ds, dict(survey_elasticity=0.3)),
             f"… and an exposure curve levelling off (half at {best_h:g})": (ds, dict(saturation=best_h))}
t54, total54 = against_tests(STRUCTURE, "5.4", "Structural versions of the model, all with the corrected inputs.")
variants_figure(t54, total54, "Figure 5.3. Structural versions of the model against the test targets (Table 5.4)")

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
    "Table 5.5. Health in Men: what its own prevalence and incidence imply. Prevalence = new infections × duration, and diagnoses cannot exceed "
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
    "Table 5.6. PrEPX: prevalence at enrolment ÷ diagnoses during the study. If men were acquiring infections at the same rate before they "
    "enrolled, this is roughly how long an infection had lasted under the testing they had before (an upper limit, as in Table 5.5). "
    "The model's durations are for a man whose tests always sample the site."))
''')

code(r'''
# Observed vs modelled, every target with a model value
fig, ax = plt.subplots(figsize=(7.4, 6.6))
floor = 0.3
shown = val[np.isfinite(val.model) & ~val.role.isin(["calibrated to it", ROLE["enrolment_prevalence_pct"]])]
# the two NHBS surveys share a colour: eight series is the palette's limit
shown = shown.assign(series=shown.cohort_label.str.replace(r"^NHBS \d{4}.*", "NHBS 2014 and 2017, US cities", regex=True))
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

For WSW, condoms play no part and PrEP does almost nothing, so the first two lines coincide.

**How to read the left end.** These curves describe *people who report N new partners a year*. The level at one partner is several times what the strategy notebook gives for a single new partnership, because the calibration (κ) loads onto each reported new partner everything else that goes with being sexually active: ongoing partners, repeat encounters, uncounted partners. Read the curves as "people like this get infected this often", not as the cost of one extra partner.

**Which infections** (Figure 6.2, Table 6.2) at 5 new partners a year, for each side's usual routine. **QALYs** (Figure 6.3, Table 6.3) weight each infection by the strategy notebook's quality-adjusted life years lost per infection. **Figure 6.4 and Table 6.4** run the strategy notebook's own strategies through this model, for a person with 5 new partners a year in the 2026 population, so the two notebooks can be compared.
''')

code(r'''
NS = np.array([1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 75, 100])
LINES = [("unscreened", SLOTS[0], "no routine testing, condoms at survey rate"), ("quarterly", SLOTS[1], "quarterly testing, no condoms"),
         ("quarterly_doxy", SLOTS[2], "quarterly testing + doxyPEP, no condoms")]
curve = {}
fig, axes = plt.subplots(2, NP, figsize=(4.5 * NP, 7.6), sharey=True, sharex=True)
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
                  ("ideal_2026_biomedical_condoms_perfect", "2026 biomedical + condoms, perfect")],
          # no condoms for sex between women, so no "+ condoms" strategy; the two adherence levels differ only in PrEP
          "wsw": [("none", "no prevention"), ("ideal_wsw_2016_realistic", "2016 WSW ideal, realistic"), ("ideal_wsw_2016_perfect", "2016 WSW ideal, perfect"),
                  ("ideal_2026_biomedical_realistic", "2026 biomedical, realistic"), ("ideal_2026_biomedical_perfect", "2026 biomedical, perfect")]}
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

code(r'''
# Figure 6.2: annual risk by infection at 5 new partners a year (Table 6.2)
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
fig.suptitle(f"Figure 6.2. Annual risk by infection at 5 new partners a year, {ERA}: median and 90% interval. Hollow: combined measures", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

code(r'''
# Figure 6.3: QALYs lost by infection (Table 6.3). Bars are the mean split by infection, since means add and medians don't; the median total is printed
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
fig.suptitle(f"Figure 6.3. Lifetime harm from a year's infections, by infection, {ERA}", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

code(r'''
# Figure 6.4: the strategy notebook's comparisons in this model (Table 6.4), paired ratios
BIO_C, BIOC_C = STRATEGY_COLORS["ideal_2026_biomedical"], STRATEGY_COLORS["ideal_2026_biomedical_condoms"]
fig, axes = plt.subplots(1, 3, figsize=(13.5, 5.8), sharey=True)
for ax, (key_, name) in zip(axes, MEASURES[:2] + [("qaly", "QALYs lost")]):
    items = []
    for (system, s) in panels:
        g = lambda st: strat[(system, s, st)][key_]
        items += [(f"{SIDE[(system, s)]}: 2026 bio ÷ 2016 ideal", [(g("ideal_2026_biomedical_realistic") / g(STRATS[system][1][0]), BIO_C, True),
                                                                   (g("ideal_2026_biomedical_perfect") / g(STRATS[system][2][0]), BIO_C, False)])]
        if (system, s, "ideal_2026_biomedical_condoms_perfect") in strat:
            items += [(f"{SIDE[(system, s)]}: + condoms ÷ 2026 bio", g("ideal_2026_biomedical_condoms_perfect") / g("ideal_2026_biomedical_perfect"), BIOC_C, False)]
    ci_rows(ax, items)
    ax.set_title(name[0].upper() + name[1:], fontsize=10); ax.set_xlabel("paired ratio (log scale; < 1: first strategy lower)")
dot_legend([("2026 biomedical ÷ 2016 ideal, realistic adherence", BIO_C, True), ("… perfect adherence", BIO_C, False),
     ("2026 biomedical + condoms ÷ 2026 biomedical, perfect", BIOC_C, False)], fig=fig, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.06))
fig.suptitle(f"Figure 6.4. The strategy notebook's strategies run through this model: 5 new partners a year, {ERA}, median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()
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
display(pd.DataFrame(who_rows).set_index(["you", "what varies", "all your partners are"]).style.set_caption(
    f"Table 7.1. Risk by kind of partner, {ERA}: median (90% interval); ratios are paired on the same draws. A partner's test date changes "
    "nothing for HPV, HSV-2 and hepatitis B, which a routine test does not cover."))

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
display(pd.DataFrame(rows).set_index(["you", "source", "partner"]).style.set_caption(
    f"Table 8.1. New, ongoing and closed-group exposure, {ERA}: median (90% interval). Partner classes are their new partners a year (MSM) or partners in the "
    "last 12 months (heterosexual; WSW: female partners). The vaccine columns use the era's cohort coverage for 'you'. The test on joining covers the curable infections and HIV."))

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
fig.suptitle(f"Figure 8.1. New partners, one ongoing partner and a closed group, {ERA}: median and 90% interval (Table 8.1)", x=0.01, ha="left")
plt.tight_layout(rect=(0, 0, 1, 0.985)); plt.show()
''')

md(r'''
## 9. What drives the answers

Rank correlation between each sampled input and six outputs, over the parameter draws. A large value means the output's uncertainty comes mostly from that input. Grade-X inputs near the top are research priorities, not findings.
''')

code(r'''
m = eqs[("msm", ERA)]; h = eqs[("het", ERA)]; w = eqs[("wsw", ERA)]
outputs = {
    "MSM: expected infections except HPV at 5 partners (quarterly testing, no condoms)": m.annual_risk("men", 5, "quarterly")["infections_ex_hpv"],
    "MSM: risk at 20 partners ÷ risk at 2": m.annual_risk("men", 20, "quarterly")["infections_ex_hpv"] / m.annual_risk("men", 2, "quarterly")["infections_ex_hpv"],
    "MSM: partners with 50+ partners ÷ partners with 0–1": m.annual_risk("men", 5, "quarterly", partner_class="p50plus")["infections_ex_hpv"] / m.annual_risk("men", 5, "quarterly", partner_class="p0_1")["infections_ex_hpv"],
    "MSM: QALYs lost at 5 partners (no routine testing, no PrEP)": m.annual_risk("men", 5, "unscreened")["qaly"],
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
fig.suptitle(f"Figure 9.1. The inputs that drive eight outputs, {ERA}: rank correlation over draws; [grade] before each input (X = assumption)", x=0.01, ha="left")
plt.tight_layout(); plt.show()
display(pd.concat(tables).set_index(["output", "input"]).style.format({"rho": "{:+.2f}"}).set_caption(
    f"Table 9.1. The seven inputs with the largest rank correlation (rho) with each output, {ERA}. Quality: A–C evidence grades, X = assumption."))
''')

md(r'''
## 10. Agent-based check

A simulation of individual people (`lib/safer/abm.py`). It covers the curable infections only, is not calibrated separately and produces no headline numbers. It scales the partnership rate by a single multiplier, so it is run against the single-κ version of the model (the last columns of Table 4.2), not the per-site one. It takes one parameter draw from that solved model, with the same types, mixing, exposure rates, κ, per-encounter transmission and natural history, and plays it forward week by week.

**First, the maths (Table 10.1).** Far from the epidemic threshold, the simulation should reproduce the solved prevalence. The check uses γ = 1, no calibration and, since dataset v0.22 shortened gonorrhea's measured duration, an untreated duration of one year for every infection: a setting chosen only because gonorrhea is then several times as common as it really is. This also tests two shortcuts in the equilibrium: body sites within a person are independent, and a partner's infected sites combine independently.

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
far = Network(ds, NetOptions(n_draws=8, elasticity=1.0, calibrate=False, overrides={"untreated_duration_years": 1.0}))
FAR = [("msm", "gonorrhea"), ("het", "gonorrhea")]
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
    "Table 10.1. Verification far from threshold (γ = 1, κ = 1, every infection lasting a year if untreated, one parameter draw): population prevalence, solved vs simulated "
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

fig, ax = plt.subplots(figsize=(8, 4.2))
cls_cols = [c for c in t102.columns if c.startswith("class ")]
for (label, row), color in zip(t102.iterrows(), SLOTS):
    ax.plot(range(len(cls_cols)), row[cls_cols].values, marker="o", ms=7, color=color, label=label)
ax.axhline(1, color=MUTED, lw=1, zorder=1)
ax.set_xticks(range(len(cls_cols)), [c.removeprefix("class ") for c in cls_cols])
ax.set_xlabel("activity class (new partners a year)"); ax.set_ylabel("simulated ÷ model, relative to the population")
lo_, hi_ = ax.get_ylim(); ax.set_ylim(min(lo_, 0.8), max(hi_, 1.2)); ax.legend(frameon=False, fontsize=8.5, loc="upper left")
ax.set_title("Figure 10.1. Prevalence by activity class after re-fitting κ,\nrelative to the model's pattern (Table 10.2, class columns)", loc="left")
plt.tight_layout(); plt.show()
print(f"simulations: {time.time() - t0:.0f} s")
''')

md(r'''
## 11. Limitations

- **The exposure elasticity is a pattern between people, not a mechanism.** It was fitted to one cohort and agrees with three other data sets, but the model does not know *why* exposure rises slowly with partner count. Fewer encounters per partner, less risky sex per partner, ongoing partners among people with few new ones, and misreported counts would all produce it. It does not tell one person what adding partners would do. It was fitted on curable infections and is applied unchanged to the others; the one check available for a lasting infection, HPV among women in Natsal-3, agrees with it (Table 3.2).
- **The levels fit because inputs were corrected after seeing the misfit** (§5b). Each correction replaces an assumption with a published figure, and none was tuned to a cohort, but the choice of which inputs to revisit was guided by where the model failed, in dataset v0.22 and again in v0.23. The 47 tests are therefore weaker evidence than they would be for a model specified in advance. New cohorts would be a fair test.
- **The syphilis target for MSM is self-reported.** NHBS asks men whether they were diagnosed with syphilis in the past year. The model takes that as the diagnosis rate, with an assumed number of infections per diagnosis and an assumed share brought to care by symptoms. When MSM's self-reports were checked against health-department records (Cunningham 2017), about half of men with syphilis in the past year reported it as such, and 16% of men whose syphilis was older placed it in the past year: errors in both directions, of similar size, so self-report is unbiased only roughly. Syphilis in HIV-negative and HIV-positive MSM is not separated; syphilis is commoner among men with HIV.
- **Health in Men is still missed** for urethral chlamydia (0.26–0.37 of observed) and partly for rectal gonorrhea (§5b, Table 5.5). Most of its diagnoses were reported by the men between study visits. The model has no route to diagnosis except symptoms and the scheduled test: testing elsewhere, treatment as a partner's contact and treatment without a positive test are left out. No measurement of how long urethral chlamydia lasts among MSM was found.
- **Who tests.** Men who test carry more rectal and throat infection than men who do not in the model, and slightly less in NHBS 2017 (§5b). The shares of each activity class that test are assumed.
- **Swab coverage is measured once.** The share of tests that include rectal and throat swabs comes from one internet survey (2017); the 2006 and 2026 values are assumed. It is applied to MSM only: the heterosexual and WSW systems still have every test cover every site.
- **The heterosexual level has no cohort behind it.** The only check is CDC's own model of new infections; this model has 0.63 of CDC's chlamydia figure for women and 0.83 for men (Table 5.1), and gonorrhea agrees because prevalence and duration both come from that source.
- **A κ for every site fits the surveys without explaining them.** The site κ values differ more than tenfold (Table 4.2: for MSM chlamydia, about 4 at the urethra and 46 at the rectum), so the inputs for acquisition at each site are off by different amounts: anal and oral per-act values, routes not modelled (oral–anal sex, saliva). The urethral values for MSM are measurements from Sydney (2001–07) and San Francisco (2003), not from the survey the other sites come from.
- **The lasting infections are solved as if the epidemic were steady.** HIV incidence has fallen for years while the number of people living with HIV has grown; HPV prevalence is falling as vaccinated cohorts age. The "years in prevalence" inputs (Table 4.4) fold that history into one number per era. They set the level, which is then calibrated; the pattern across activity classes is the model's.
- **People do not change activity class.** HSV-2 or HIV acquired in a busy period stays for life, so real prevalence is spread more evenly across current partner counts than the model's. The model's gradient of prevalence by partner count is probably too steep for these infections.
- **HIV among heterosexual people and hepatitis B are imported**, not solved: every partner has the survey prevalence, whatever their partner count or testing. Their risk rises with partner count only through exposure.
- **Nothing checks the lasting infections against cohorts.** There are no validation targets for HIV, HSV-2 or hepatitis B incidence by partner number, and the HPV targets (Natsal-3) measure a somewhat different thing (§5).
- **Vaccination is all-or-nothing and averaged over ages 15–49** for the population. A person's own protection in §6–§8 is that of a 25-year-old of the era unless their strategy includes the vaccines.
- **PrEP in the population** is oral, at typical adherence, for everyone in quarterly care and nobody else.
- **Diagnosed partners.** A person in §6–§8 is assumed to ask, and partners who know they carry HIV, HSV-2 or hepatitis B are assumed to say so. Someone who does not ask faces more HSV-2 risk than shown.
- **Partnerships are instantaneous** in the solved model. The simulation shows that partnership timing changes how much transmission the inputs produce by a large factor, which the calibration absorbs, and tilts the class pattern somewhat (§10).
- **κ has no clean reading.** It is a fitted constant, about 4–17 for the curable infections, sensitive to γ, to how long infections last and to structure (Table 4.1, §10). Per-partnership risk for one new partner is therefore several times the strategy notebook's, and the two notebooks' absolute levels should not be mixed.
- **The populations sit close to the point where an infection can only just sustain itself**, as any model calibrated to prevalence of a few percent does. Prevalence then responds more than tenfold to small changes in transmission (Table 10.2), so the model would predict large community effects from modest changes in behaviour. That is untested.
- **The MSM survey is a venue sample** and probably over-represents men with many partners, but its prevalence is applied to all MSM, including the 38% with at most one new partner a year. Absolute risk for MSM with few partners is probably too high. Weighting the model's classes the way a venue survey would sample them was tried and changes the fit little (Table 5.4); the size of the over-sampling is not known.
- **Cohorts select people.** Men enrol in a PrEP study or a doxyPEP trial because of recent risk or recent infections. The model represents a cohort by its members' partner counts and testing schedule only. That it now reproduces PrEP-cohort levels without any selection term may mean selection matters little beyond partner count, or that errors cancel.
- **Behaviour by activity class is mostly assumed**: screening shares, the PrEP-style quarterly share, doxyPEP uptake and the screening gradient are grade X or C.
- **No age structure**, no geography, no race or ethnicity, and one mixing parameter. Chlamydia is concentrated in the young; the classes mix ages. Age was considered as a cause of the misfit and not tested: the cohorts that failed were adult MSM, where age matters least. It matters most for the heterosexual chlamydia level, which has no cohort to test it.
- **Heterosexual data stop at "five or more" partners.** There is no validation target for heterosexual people with many partners, and the upper classes rest on assumptions.
- **MSM activity comes from an online convenience sample** (ARTnet), which reports quartiles and a mean but not the upper tail.
- **Countries and periods differ.** PrEPX, Health in Men and Natsal-3 are Australian or British, and the populations are calibrated to US surveys. Where a cohort reported its own prevalence (Health in Men) the model is calibrated to that, and the difference was large (Table 5.3). PrEPX reported none, and is compared with a population calibrated to US prevalence of the same years. Survey levels from another country are shown and not counted (§5).
- **Condom use in a partnership is the mean of the two people's**, and realistic condom use is the pool-wide survey value, which already includes people who never use them.
- **Testing changes how long an infection lasts, and through that everyone's prevalence**, but the person's own acquisition risk in §6 does not depend on their own testing. Its benefit to the person (less time infected, earlier HIV treatment) is in the strategy notebook, not here.
- **Body sites within a person are independent** in the solved population model, and treatment at one site does not clear the others. The simulation finds this matters little once κ is re-fitted (§10).
- **WSW: every input that sets transmission between women is assumed.** Per-act values for fingers, vulva-to-vulva contact and shared toys are fractions of the receptive vaginal value (grade X); how often each act happens is assumed; the activity classes are assumed. Prevalence comes from surveys of women who report female partners, most of whom also have male partners. The bacterial infections, HIV and hepatitis B are imported, so their WSW risk rises with partner count only through exposure, with the calibration multiplier borrowed from the solved infections. For trichomoniasis and HSV-2 κ is about 5 (Table 4.1), as for the curable infections in the heterosexual system: with the assumed per-act values, sex between women does not sustain them unaided, and partners outside the system, or transmission the inputs understate, carry the rest. No cohort checks any WSW result.
- **Syphilis and trichomoniasis in the heterosexual system** are calibrated to very low levels; the model treats them as sustained within the heterosexual classes, when in reality bridging from other networks matters.
''')

md(r'''
## 12. TODO

Done since the last version (dataset v0.23): a second look at the comparisons that still failed (§5b). The share of infections with symptoms is derived as a share of new infections, with a value for urethral chlamydia among MSM; routine tests include rectal and throat swabs for only some men; NHBS 2017's tested-against-untested prevalence is a new test and PrEPX's prevalence at enrolment new context (Table 5.6); the remaining misfits are documented.

Coming up, roughly in order:

1. **Urethral chlamydia.** Find a measurement of how long it lasts in men, and in MSM in particular (Table 5.5 bounds it at about six weeks in Health in Men; the model has about three months for a man tested yearly). Also check what Health in Men's self-reported urethral diagnoses were: laboratory-confirmed chlamydia, or urethritis treated on suspicion.
2. **Firm up the syphilis target.** Infections per diagnosis, the share of infections that symptoms bring to care, and untreated duration are assumed. Check the NHBS self-reports against clinic or surveillance data for the same cities, and separate men with and without HIV.
3. **Can the model be simpler?** With the corrected inputs, one multiplier per infection, sorting and venue weighting all score the same against the tests (Table 5.4). Per-site multipliers are kept because they reproduce the surveys site by site, but several options in the code are now unused.
4. **Why the sites need different multipliers** (Table 4.2). Add oral–anal transmission and revisit the anal and oral per-act values, then see whether one κ per infection can reproduce the site split.
5. **A fair test.** Cohorts not yet looked at: US MSM cohorts with site-specific incidence, the Amsterdam cohort, heterosexual clinic cohorts with many partners. The inputs were revised with the present cohorts in view.
6. **People who change activity class.** Lasting infections acquired in a busy period persist into a quiet one. This flattens the prevalence gradient for HSV-2, HIV and HPV, and is one candidate mechanism for the exposure elasticity.
7. **An importation term** for every infection (partners outside the modelled population: travel, other networks), in place of the all-or-nothing "imported" switch. It would also take the near-threshold edge off the calibration.
8. **A mechanism for the exposure elasticity.** Replace N^γ with something that can be checked: encounters per partner that fall with partner count (a sex-act budget), ongoing partners in the population model, and reporting error in partner counts. The simulation in §10 is the place to test each. γ may differ by infection.
9. **Feed this back into the strategy model.** Offer class-specific partner prevalence as partner pools there, so its absolute risks stop being too low for people with many partners.
10. **Validation targets for the lasting infections**: HIV incidence by partner number (EXPLORE, the Amsterdam cohort, iPrEx placebo arm), HSV-2 seroprevalence by lifetime partners (NHANES), HPV by partner number in US data. Also the partner-count spread for Health in Men.
11. **A time-varying HIV epidemic**, or at least era-specific incidence targets, in place of the steady-state "years in prevalence".
12. **Replace assumed behaviour inputs**: screening and PrEP use by partner count (AMIS, NHBS), doxyPEP uptake, heterosexual screening coverage, and the tail of the MSM partner distribution. NHBS 2017 suggests testing is less concentrated among the most active men than assumed (§5b). Swab coverage has one measurement (2017); look for 2008–10 and post-2020 values, and for other routes to diagnosis (partner notification).
13. **Age structure**, at least young and older adults, for chlamydia and for the vaccines. CDC's chlamydia incidence for ages 15–24 against 25–39 would test it.
14. **Simulation follow-ups**: lasting infections and per-site multipliers in the simulation; re-fit across several draws and for chlamydia; ongoing partnerships with concurrency; whole-person treatment in the solved model if it proves to matter.
15. **Community-level questions** the solved model can already pose: what happens to everyone's risk if more people test quarterly, use doxyPEP or take PrEP.
16. **WSW**: validation targets (STI incidence or prevalence by number of female partners), a US distribution of female partners per year, partners of both sexes (a bridge between the WSW and heterosexual systems instead of importing), and the full texts behind the assumed per-act and behaviour inputs (Xu 2010 for HSV-2 by partner sex, Schick 2012, Marrazzo 2005).
17. **Fit γ and ε jointly**, with weights on the draws, once there are more gradient targets; γ may differ between the MSM and heterosexual systems.
''')


def main():
    nb.main(__doc__, timeout=3600)


if __name__ == "__main__":
    main()
