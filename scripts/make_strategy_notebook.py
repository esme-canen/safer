"""Generate prevention_strategy.ipynb, the prevention strategy model, from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_strategy_notebook.py              # write prevention_strategy.ipynb without outputs
    .venv/bin/python scripts/make_strategy_notebook.py --execute    # ... and execute it in place (~4 min)
    .venv/bin/python scripts/make_strategy_notebook.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_strategy_notebook.py --quick      # check a change: prevention_strategy.quick.ipynb, 2,000 draws (~1 min)

The network model has its own notebook and generator (make_network_notebook.py); make_notebooks.py runs both at once.

The "Findings so far" cell is hand-written from the notebook's own outputs: update it here when
results move.
"""

from __future__ import annotations

from nbgen import Notebook

nb = Notebook("prevention_strategy.ipynb")
md, code = nb.md, nb.code


md(r'''
# The New Safer Sex: the prevention strategy model

*Annual STI risk by decade-ideal strategy. The companion notebook, `network.ipynb`, is the network model: risk by how many partners you have and who they are.*

**Question.** When someone chooses a safer-sex strategy today, what is the risk tradeoff across the options, and how does it compare with what a careful person did in 1996, 2006 and 2016?

> **Read this first: compare, don't quote absolute risks.** The main output is *comparative*: one strategy or era against another, as paired ratios on the same inputs. The absolute risks are too low for people with many partners: to reproduce the chlamydia, gonorrhea and HIV incidence seen in PrEP cohorts and trial control arms, the model needs 31–57 new partners a year (§12b; syphilis, since dataset v0.22, needs about 9, which is plausible). Treat absolute percentages as lower bounds for that group. The network model (`network.ipynb`) takes this up, with partner prevalence that depends on the partner's own number of partners and screening, checked against cohorts by partner number. It finds that a riskier partner pool explains only a small part of the gap: the partners of the most active people have about 1.2–2.2 times average prevalence (its Table 4.3). For the curable infections it reaches cohort levels only by multiplying acquisition by about 4–17 (its Table 4.1), and with that multiplier it now reproduces most cohort incidence it was not fitted to (its §5). Its Table 6.4 runs this notebook's strategies through that model. So the shortfall here more likely lies in transmission per partnership, encounters per partner, and ongoing or repeat partners than in partner prevalence.

**Approach.** This is a Monte Carlo Bernoulli model of *one person's* risk over a year with *N* new partners. It covers eight STIs, with HPV split into the vaccine-covered (9-valent) types and the other high-risk types, and is driven by the parameter dataset in `safer-dataset/`. Each dataset row is a distribution with an evidence grade and citations. Population parameters are held fixed: there is no network feedback.

**Scenarios.** Each scenario pairs an *act profile*, defined only by acts and roles, with a *partner pool*:

| Profile | Main act | Other acts | Partner pool |
|---|---|---|---|
| receptive vaginal | vaginal, receptive | oral (often), anal (sometimes) | men who have sex with women (MSW) |
| insertive vaginal | vaginal, insertive | oral (often), anal (sometimes) | women who have sex with men (WSM) |
| receptive anal | anal, receptive | oral | men who have sex with men (MSM) |
| insertive anal | anal, insertive | oral | MSM |
| versatile anal | anal, each role on half of encounters | oral | MSM |
| sex between women | a partner's fingers, on most encounters | oral (often), vulva-to-vulva contact (often), a shared toy (sometimes) | women who have sex with women (WSW) |

The WSW pool (dataset v0.21) is women who report female partners. Its prevalence is that of women with male partners times a ratio from surveys that compare the two: measured for HPV and chlamydia (about 1.35), derived for syphilis (1.6), assumed for the rest. Many of these women also have male partners, and the ratios include what they acquire from them. **No per-act transmission value has been measured for fingers, vulva-to-vulva contact or a shared toy**: every one is the receptive vaginal value times an assumed factor (grade X), so the WSW results show what follows from those assumptions (§6a shows which act each result rests on).

**Strategies** are each decade's "responsible" ideal for that pool. Each runs at two **adherence** levels: *perfect* (a condom on every vaginal and anal act, never oral; PrEP at high adherence) and *realistic* (era- and pool-specific survey condom use; PrEP at trial-typical adherence). DoxyPEP and testing are the same at both levels. MSM ideals follow MSM guidance in each era: HBV vaccine since 1982, 3–6-monthly testing from 2006, PrEP from 2016. WSW ideals are the heterosexual ones without condoms: dental dams, gloves and condoms on shared toys were promoted from the 1990s, but surveys find few women used them, so no ideal includes barriers. With no condoms and PrEP of little use, a WSW ideal's two adherence levels are the same. All pools share 2026 biomedical; the condoms variant is not a WSW strategy.

| Decade | MSW / WSM pools | MSM pool | WSW pool |
|---|---|---|---|
| 1996 | condoms | condoms + HBV vaccine | a sexual-health conversation only |
| 2006 | + HBV vaccine, yearly testing | + testing every 6 months | + HBV vaccine, yearly testing |
| 2016 | + HBV/HPV vaccines | + HPV vaccine, oral PrEP, quarterly testing | + HPV vaccine |
| 2026 | PrEP + doxyPEP + vaccines + quarterly testing, **no condoms** | same | same |
| 2026 | the same **+ condoms** | same | – |

Every strategy includes a **sexual-health conversation**, so a partner who knows they have an infection, from an outbreak or a test result, says so, and you don't have sex with them. The **no-prevention baseline** has no condoms, testing *or* conversation, so partners who know they have HSV-2 or hepatitis B are in its pool too. It does carry the vaccination a 25-year-old of that era had without choosing anything (infant hepatitis B and adolescent HPV coverage by birth cohort), so in 2016 and 2026 the baseline is partly vaccinated. People with HIV are assumed always to disclose, conversation or not. In every strategy, including the baseline, nobody has sex while symptomatic, and symptomatic curable infections get treated.

**Model.** For pathogen *k* and one new partner, each act carries a per-act transmission probability reduced by condoms and PrEP. Condom effectiveness measured per person (consistent users vs non-users over months) is converted to the per-act value that reproduces it over a partnership's encounters, so condoms keep their measured protection against pathogens that saturate within a few acts, such as gonorrhea. DoxyPEP acts on *your* exposed site. Vaccines (HBV, HPV) protect per person: a share VE of vaccinees cannot be infected. The HPV outcome is a *new* vaccine-type infection, so the vaccine works at its type-naive efficacy (§11a). Which of the *partner's* sites an act draws on matters when prevalence is site-specific. In the MSM pool, chlamydia, gonorrhea and HPV prevalence differ sharply by site: receptive anal sex exposes you to the partner's urethra, insertive anal sex to their rectum. There the partner's sites are treated as independent infections. In the heterosexual pools, a partner has one any-site infection. Annual risk is $(1-VE_k)\,[1-(1-P_k)^N]$. Only partners *unaware* of an infection count, except in the baseline. There, diagnosed partners with HSV-2 or hepatitis B are added, at about their usual infectiousness. Diagnosed HIV is always disclosed, and diagnosed curable infections are treated, so they add nothing.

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
| **Syphilis** | bacterium | Yes | Average QALYs lost per case | Condoms; doxyPEP; testing | No survey measures prevalence. New infections a year are diagnoses (reported primary and secondary cases for the heterosexual pools, diagnoses MSM report in NHBS for the MSM pool) times an assumed number of infections per diagnosis; prevalence is that rate times the untreated time (v0.22). Per-act risk is derived from a per-partnership rate (9–48%). |
| **Gonorrhea** | bacterium | Yes | Lifetime sequelae, mainly pelvic inflammatory disease in women; small for men | Condoms; doxyPEP (weaker than for the others); testing | MSM prevalence is by site: rectal, throat, urethral. |
| **Chlamydia** | bacterium | Yes | As gonorrhea: mostly pelvic inflammatory disease in women; small for men | Condoms; doxyPEP; testing | Usually asymptomatic. MSM prevalence is by site. |
| **Trichomoniasis** | parasite (protozoan) | Yes | Small; mostly sequelae in women | Condoms; testing (doxyPEP has no effect) | Only genital contact transmits it in the model (vaginal sex; between women, fingers, vulva-to-vulva contact and shared toys), so it is zero in the anal scenarios. |
| **HSV-2** | virus | No; lifelong | Genital herpes outbreaks | Condoms (they protect the receptive partner more) | No vaccine. Genital HSV-1 is not modelled. Most infected people (~87%) have never been diagnosed. Partners unaware of their infection are ~0.8× as infectious per act as the recognized-herpes partners the per-act values come from. Survey seroprevalence is corrected for assay error. |
| **Hepatitis B** | virus | Adult infections usually clear; a few percent become chronic | The acute infection plus downstream chronic disease (cirrhosis, liver cancer) | Condoms; HBV vaccine | Vaccine is in the MSM ideals from 1996 and the heterosexual ideals from 2016. |
| **HPV** (9v types) | virus | Infection usually clears on its own; no treatment for the infection | Genital warts, precancers and cancers caused by the nine vaccine types | Condoms; HPV vaccine (4-valent from 2006, 9-valent from 2016) | Only the nine vaccine types are counted, and only *new* infections: the vaccine protects at type-naive efficacy (~89%), with no discount for types acquired before vaccination. HPV dominates P(any), so results are given with and without it ("excl. HPV" leaves out both HPV rows). |
| **HPV** (other high-risk types) | virus | As for 9v types | Their share of HPV disease: about 11% of HPV-attributable cervical cancers and roughly a quarter of high-grade cervical precancers (CIN2/3), but few other cancers and no warts. Per infection, about 15% of a 9v-type infection's harm (women) | Condoms only | Types 35, 39, 51, 56, 59, 66 and 68. No vaccine covers them, so they are unchanged by vaccination. Partner prevalence (~12%) is derived from NHANES (grade C), and the MSM anal value is assumed. |

QALY losses are discounted lifetime values per infection, fixed per pathogen and host. They do not depend on how long an infection goes untreated (see §11c for a conjectural variant).
''')

code(r'''
import os, sys, pathlib, time
sys.path.insert(0, str(pathlib.Path.cwd() / "lib"))

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from IPython.display import display, Markdown

from safer import Dataset, Model, Options, Cell, METRIC_LABELS, SHORT_LABELS
from safer import analysis, plots
from safer.plots import strategy_label, PROFILE_LABELS, PROFILE_SHORT, PATHOGEN_LABELS

plots.style()
pd.set_option("display.width", 200, "display.max_columns", 40, "display.float_format", "{:.4g}".format)

PARTNERS = 5   # headline partner count; the grid also has 2 and 15
QUICK = os.environ.get("SAFER_QUICK") == "1"   # --quick: fewer draws; never committed
N_DRAWS = 2_000 if QUICK else 20_000

def Opts(**kw):
    """Model options at this notebook's draw count. Every run uses the same count and seed, so runs are paired."""
    return Options(**{"n_draws": N_DRAWS, **kw})
ds = Dataset.load()
print(f"dataset: {ds.root.relative_to(pathlib.Path.cwd())}  ({len(ds.rows)} rows, {len(ds.sources)} sources) — validation passed")
''')

md(r'''
## Findings so far (dataset v0.23, default seed)

*Every number below comes from a cell of this notebook; the table it comes from is cited. Re-check them whenever the dataset changes.*

All figures are at 5 new partners a year. "Beats" means a lower value in that share of paired parameter draws (ties count half). "Bio" is the 2026 biomedical package without condoms. Every ideal runs at two adherence levels (§3, §8): **perfect** (a condom on every vaginal/anal act, high-adherence PrEP) and **realistic** (survey condom use, trial-typical PrEP adherence). Numbers are at perfect adherence unless stated. Rows that differ only by era share a draw, so cross-era comparisons are fully paired.

**Adherence decides the ranking for heterosexual people, and the size of the gap for MSM (Table 8.1).** Realistic condom use multiplies the QALYs of the condom-based 2016 ideal by 1.5–1.6× (heterosexual and insertive anal) and by 3.8–5.5× (versatile and receptive anal, where PrEP adherence also slips). Realistic PrEP adherence multiplies the 2026 package's QALYs by 2.2× (insertive anal) to 5.6× (receptive anal) and leaves it unchanged for heterosexuals, whose HIV risk is negligible either way. For heterosexuals the condom-based 2016 ideal matches or beats 2026 biomedical at perfect adherence and loses at realistic adherence. For MSM, since dataset v0.22, bio is level or ahead at both.

**Each intervention's own effect, within one era (§5 remaining-risk chart).** Against no prevention in the same era, perfect condom use alone (the 1996 ideal) cuts HIV risk by 64–72%, HSV-2 by about 90% for receptive partners and about 50% for insertive ones, hepatitis B by about 70% (heterosexual pools), trichomoniasis by about 50%, chlamydia and HPV by about 35–50%, and gonorrhea and syphilis by only 5–26%, because most of their risk comes through oral sex, which no strategy protects. DoxyPEP does the most against chlamydia and syphilis; PrEP against HIV; vaccines against hepatitis B and 9v HPV.

**Heterosexual pools (receptive vaginal / MSW, insertive vaginal / WSM)**

1. **2026 bio vs the 2016 ideal on QALYs depends on adherence (Table 8.1).** At perfect adherence the two are level for receptive (ratio 1.02, 90% interval 0.59–1.81, bio winning 47% of draws) and the 2016 ideal wins for insertive (1.26, 1.01–1.59, bio winning 5%): dropping condoms raises HSV-2, non-vaccine HPV and trichomoniasis. At realistic adherence bio wins in both: 0.65 (0.43–0.89) for receptive and 0.85 (0.72–0.96) for insertive, in 99% of draws. Excluding HPV, infection probabilities favour the 2016 ideal at perfect adherence (1.14 and 1.11; bio winning 30% and 28%) and bio at realistic adherence (0.73 and 0.75).
2. **Uncertain inputs decide the perfect-adherence comparison (§10).** For receptive QALYs: doxyPEP efficacy at the cervicovaginal site (grade X, extrapolated; ρ = −0.53), chlamydia condom effectiveness (C; +0.48) and HSV-2 per-act transmission (C, two measurements 30-fold apart; +0.45). For insertive QALYs: chlamydia QALYs in men (B; −0.41), HSV-2 per-act transmission and condom effectiveness against it for the insertive partner (C; +0.38, +0.33) and the per-act risk of non-vaccine HPV (X; +0.26). For insertive infection counts: the assumed condom effectiveness against trichomoniasis (X; +0.56), trichomoniasis per-act risk (X; +0.42), chlamydia condom effectiveness (C; +0.40) and trichomoniasis prevalence (+0.32).
3. **PrEP barely moves heterosexual burden; doxyPEP does (Table 11.1).** Annual HIV risk under bio is below one in a million, so lenacapavir instead of oral PrEP changes QALYs by 1% or less. Removing doxyPEP raises bio's QALYs by 1.67× (1.25–2.54) for receptive and 1.35× (1.17–1.65) for insertive.
4. **The gain from 1996 to 2026 is the partner pool, not the strategy (Table 9.1).** From the 1996 ideal in 1996 to bio in 2026, QALYs fall to 0.53 (receptive) and 0.28 (insertive). The partner pool's era contributes ×0.54 and ×0.32 of that; the strategy ×1.01 and ×0.90; the era-keyed harm rows ×0.98. The pool effect includes other people's uptake of condoms, vaccines and treatment.

**MSM pool (receptive, insertive, versatile anal)**

Dataset v0.22 changed this pool's syphilis. The rate of new infections now comes from the diagnoses MSM themselves report in NHBS, the survey the pool's other prevalence comes from, and is several times the earlier figure, which divided reported cases by all MSM (changelog, v0.22). Annual syphilis risk at 5 partners is now about 5% under the 2016 MSM ideal (§5 table). Findings 5–7 moved with it.

5. **HIV dominates lifetime burden where PrEP is missing or adherence slips; with both handled, syphilis does (§4; Tables 8.1, 9.1, 11.1).**
   - HIV is 79–89% of QALYs lost with no prevention for receptive and versatile partners and 43–46% for insertive ones (§4), and 61–91% under 2026 bio at realistic PrEP adherence. Without PrEP, the 2016 MSM ideal loses 4.0× (2.3–7.5) more QALYs for receptive, 1.4× for insertive and 2.9× for versatile (Table 11.1).
   - At perfect adherence, syphilis is 77–88% of the 2016 MSM ideal's QALYs and 26–56% of bio's; HIV is 14–48% of bio's (§4).
   - Bio in 2026 loses 0.07 (0.03–0.16) of the QALYs of the 1996 MSM ideal in 1996 for receptive, 0.17 for insertive and 0.08 for versatile (Table 8.1). For receptive, that splits into the partner pool's era (×0.55), the fall in assumed QALYs lost per HIV infection from 13 to 5 (×0.48, grade X) and the strategy (×0.25) (Table 9.1).
6. **2026 bio vs the 2016 MSM ideal (condoms + PrEP + quarterly testing): bio has fewer infections, and no longer more lifetime burden (Table 8.1).**
   - Bio has *fewer infections* at either adherence level, because doxyPEP cuts bacterial STIs: P(any, excl. HPV) ratios 0.56 (receptive), 0.40 (insertive) and 0.50 (versatile) at perfect adherence, bio winning in 97–100% of draws; 0.50 / 0.35 / 0.44 at realistic, bio winning in every draw.
   - On *QALYs at perfect adherence* bio wins for insertive partners (0.41, 0.25–0.63, every draw) and usually for versatile (0.71, 0.42–1.23, 85%); receptive is level (0.91, 0.51–1.65, bio winning 61%). Before dataset v0.22 the 2016 ideal was ahead for receptive and versatile partners. The difference is syphilis, which doxyPEP prevents: 5.1% a year under the 2016 ideal against 1.2–1.5% under bio (§5 table). Dropping condoms still gives back HIV protection for receptive anal sex (0.052% against 0.017% a year) and exposes receptive partners to HSV-2 (1.9% against 0.18%), which is why receptive is level and not ahead.
   - At *realistic adherence* bio is modestly ahead for receptive (0.93, 0.79–1.10, bio winning 76%) and versatile (0.87, 0.70–1.05, 89%) and clearly ahead for insertive (0.55, 0.36–0.77, every draw). Realistic adherence costs both strategies about the same for receptive partners (5.5× for the 2016 ideal, 5.6× for bio), since HIV through imperfect PrEP dominates both.
   - This is less settled than it looks. It rests on the new syphilis inputs: the diagnoses are self-reported, and the infections per diagnosis and untreated duration are assumed (finding 7). More encounters per partner (median 5 in place of 3) puts receptive at 1.11, and crediting testing with QALYs reverses receptive and versatile (Table 11.2).
7. **What decides the MSM QALY comparison (§10).** At perfect adherence, for receptive and versatile: QALYs lost per syphilis infection (B; ρ = −0.43, −0.45), PrEP efficacy for anal exposure (B, modelled from drug levels; −0.41, −0.38), HSV-2 per-act transmission for receptive anal sex (X, extrapolated from vaginal sex; +0.40, +0.33), syphilis untreated duration (X; −0.33, −0.34) and doxyPEP efficacy against syphilis (B; −0.24, −0.36). For insertive, doxyPEP efficacy against syphilis leads (−0.69), then the same two syphilis inputs (−0.39, −0.29). For the infection-count comparison, the drivers are HSV-2 per-act transmission for receptive anal sex (X; +0.77 receptive, +0.55 versatile), doxyPEP efficacy against gonorrhea (B; −0.31 to −0.61) and against syphilis (B; −0.27 to −0.38), and partners' pharyngeal gonorrhea prevalence (+0.15 to +0.30).
8. **Adding condoms to 2026 bio (Table 8.1)** cuts QALYs by 32–60% at perfect adherence and 10–19% at realistic (lower in every draw), and infections excluding HPV by 17–52% (perfect; most for heterosexuals) and 3–18% (realistic; 3–6% for MSM, who in 2023 used condoms in a fifth of anal encounters). Condoms don't cover oral sex, and doxyPEP already handles most bacterial STIs.
9. **Lenacapavir removes the PrEP-adherence penalty (Table 11.1).** Against perfect-adherence oral PrEP it lowers bio's receptive-anal QALYs by 25% (ratio 0.75, 0.39–1.23, lower in 84% of draws); against realistic oral PrEP by 87% (0.13, 0.06–0.25). Realistic oral-PrEP adherence multiplies bio's QALYs by 5.6× (3.3–10.9) for receptive, 2.2× for insertive and 4.6× for versatile (Table 8.1). For MSM, PrEP adherence is the biggest strategy lever.
10. **Roles differ as expected (§5).** Receptive anal carries about 10× the HIV risk of insertive anal and, without condoms, about 8× the HSV-2 risk. Insertive anal carries more chlamydia and HPV, because the partner's rectum is the most commonly infected site.
11. **Pool effect (Table 9.1).** Bacterial STIs in the MSM pool rose from 1996 to 2026, so moving the 1996 MSM ideal to the 2026 pool *raises* infections excluding HPV (×1.57–1.80). It lowers QALYs (×0.55–0.70) because fewer partners have undiagnosed HIV; a separate factor of similar size (×0.48–0.67) is the assumed fall in QALYs lost per HIV infection, which is a change in the harm rows, not in the partners.

**Per pathogen (§5)**

12. **2026 bio trades some infections for others (§5 table).** Against the 2016 ideal it lowers chlamydia (bio lower in 87–100% of draws), gonorrhea for MSM and insertive vaginal (93–100%; only 53% for receptive vaginal, where doxyPEP at the cervix is weak) and, for MSM, syphilis (100%). But without condoms it raises the infections that neither PrEP nor doxyPEP covers:
    - HSV-2: 0.62% vs 0.064% a year for receptive vaginal and 1.9% vs 0.18% for receptive anal; bio is lower in at most 1% of draws. These levels are several times those of dataset versions before v0.18, when per-act transmission came to span both published measurements.
    - 9v-type HPV is higher in every scenario (bio lower in 0–12% of draws); both strategies include the vaccine, so the difference is the condoms. Non-vaccine high-risk HPV is higher in every draw: only condoms act on it.
    - For the heterosexual pools, trichomoniasis is higher (bio lower in 0% of draws) and so is hepatitis B.
    - For receptive and versatile anal sex, HIV is about 3× higher (0.052% vs 0.017% a year for receptive), with bio lower in no draw. For insertive it is 2× higher.
13. **The largest single risks under the 2026 strategies (§5 table)** are non-vaccine high-risk HPV (18–54% a year), 9v-type HPV (1.3–7.6%, counting only new infections in a vaccinated person), gonorrhea for MSM (3.5–4.3%, since doxyPEP works least well against it and oral sex is unprotected), trichomoniasis for insertive vaginal sex (2.5–5%), syphilis for MSM (1.0–1.5%) and, without condoms, HSV-2 for receptive partners (0.6–1.9%). Heterosexual HIV risk is below one in a million a year under bio.
14. **Oral sex carries a large share of bacterial STI risk, because no strategy uses barriers for it (§5a).**
    - For MSM, oral sex accounts for 61–65% of expected infections excluding HPV under the 2016 ideal, 46–58% under 2026 bio, and 72–76% under 2026 bio + condoms. For gonorrhea the share is 65–84% under the 2026 strategies.
    - In the heterosexual scenarios the share of all infections excluding HPV is smaller (4–22%), because chlamydia and trichomoniasis dominate the count. It is large for syphilis (26–66% under the 2026 strategies) and substantial for HSV-2 once condoms are used (30–39%).
    - The heterosexual shares are probably understated: those pools have no separate throat prevalence, and kissing is not modelled.
15. **Non-vaccine high-risk HPV (types 35/39/51/56/59/66/68) is the most common infection, but carries modest harm (§5).**
    - No vaccine covers these types, so their risk is the same with or without vaccination: 30–33% a year in the heterosexual scenarios and 33–54% for MSM under 2026 bio, and 18–27% with condoms. It dominates P(any) once the vaccine has removed most 9v-type risk.
    - Per infection they carry about 15% of a 9v-type infection's harm for women (mostly cervical precancer and ~11% of HPV-attributable cervical cancers) and less for men. They are 10–12% of 2026 QALYs for receptive vaginal, 30% for insertive vaginal (where total burden is small), and at most 7% for MSM (§4).
    - The annual risk inherits the assumed (grade X) HPV per-act values, whose cited couple rates imply far lower per-act risk, so it is high and uncertain. Partner prevalence (~11–12%) is derived from NHANES; the MSM anal value is assumed.
16. **What the sexual-health conversation is worth: understated here, by construction (Table 11.3).** The conversation is how a partner's positive status reaches you, whether that status comes from a past outbreak or from a test: an HIV diagnosis, a recent chlamydia, gonorrhea or syphilis result, a hepatitis B or HSV-2 diagnosis. In this model only the no-prevention baseline lacks it, and two assumptions take most of its value away:
    - **HIV disclosure is assumed to happen even without a conversation**, so none of the protection from knowing a partner has HIV is credited to it.
    - **Bacterial STIs found by testing are assumed treated, and partners abstain until cured**, in every strategy. The model gives no risk to a partner who has tested positive and not yet finished treatment, or who was told by another partner that they were exposed, so the conversation gets no credit for surfacing them either.
    - What remains is partners who know they have HSV-2 or hepatitis B. Letting them back in raises the baseline's HSV-2 risk by 1.17–1.18× (1.11–1.26) in 2026 (~87% of people with HSV-2 have never been diagnosed) and hepatitis B by 1.43× (1.27–1.66); total QALYs rise by 3% or less. Read this as a lower bound on the conversation's worth, not an estimate of it.

**WSW pool (sex between women, dataset v0.21)**

Every per-act value for sex between women is assumed (grade X), and so is how often each act happens. These findings say what follows from those assumptions and from survey prevalence among women with female partners; nothing here has been checked against incidence among women who have sex with women. The WSW ideals have no condoms, so their two adherence levels are identical.

17. **2026 bio beats every WSW ideal, in every draw (Tables 8.1, 9.1, 11.1).** Against the 2016 WSW ideal (HBV and HPV vaccines, yearly testing): QALYs 0.58 (0.42–0.73), P(any, excl. HPV) 0.72 (0.59–0.83), untreated days 0.24 (0.19–0.29). DoxyPEP does most of it: without it bio's QALYs rise 1.62× (1.28–2.25). Against the 1996 WSW ideal in 1996 (a sexual-health conversation only), bio's QALYs are 0.27 (0.19–0.37); the partner pool's era contributes ×0.47 and the strategy ×0.58.
18. **What is left under bio (§5 table, Table 11.2).** At 5 new partners a year P(any, excl. HPV) is 4.1% (2.6%–6.4%). Bio cuts chlamydia (1.9% → 0.56% a year against the 2016 ideal) and gonorrhea (0.71% → 0.52%), and leaves trichomoniasis (2.3%) and non-vaccine HPV (33%) where they were; nothing in either strategy acts on them. Syphilis is a little higher under bio (0.042% against 0.026%, bio lower in 9% of draws), because the 2026 pool has more syphilis than the 2016 one.
19. **Which act carries the risk is set by the assumed per-act values (Table 6.1).** With no prevention, removing oral sex removes 27% of expected infections excluding HPV, fingers 24%, vulva-to-vulva contact 25% and shared toys 9%. Oral sex carries most of the chlamydia (63%), syphilis (52%) and gonorrhea (46%); vulva-to-vulva contact most of the HSV-2 (56%); fingers the largest share of trichomoniasis (39%). Under bio the oral share of infections excluding HPV falls to 14%, because doxyPEP acts at the throat. These shares restate the assumed per-act factors; they are a guide to which assumption matters, not evidence about the acts.

**Absolute levels are too low for people with many partners, syphilis now excepted (§12b, Table 12.1).** Against cohorts of MSM on PrEP (PrEPX, the DoxyPEP control arm) and the iPrEx placebo arm, the model reproduces the observed incidence of chlamydia, gonorrhea and HIV only at 31–57 new partners a year (chlamydia 56–57, gonorrhea 36, HIV 31–51), which is far above what those cohorts report. Three targets come out near plausible rates: PrEPX syphilis (8.6 partners a year, 90% interval 4.8–16.3; it was 53 before dataset v0.22 took the pool's syphilis from NHBS diagnoses), the general-population POPI chlamydia cohort (8.5, plausible for women 16–27 seeking testing), and HSV-2 in the Herpevac control arm (8.9, 2.3–29.3). CDC's modelled chlamydia incidence among all US women aged 15–24 needs 54. So for chlamydia, gonorrhea and HIV the model's relative comparisons rest on absolute risks that are probably several-fold too low for people who actually have many new partners. Partner prevalence is not the main reason. In the network model, the partners of the most active people have only about 1.2–2.2 times the average prevalence (network notebook, Table 4.3), and that model reaches cohort levels for the curable infections only through a multiplier on their acquisition: about 6–13 among heterosexual people, about 17 for chlamydia and gonorrhea among MSM and about 4 for syphilis (Table 4.1 there; for HIV among MSM its multiplier is close to 1). The likelier reasons are per-act transmission from long-term couples, too few encounters per new partner, no repeat or ongoing partners, no co-infection, and cohorts enriched for repeat infection. Closing this gap is the top modelling priority, ahead of any single parameter.

**Structural choices (§11c, Tables 8.2 and 11.2).** Treating encounters per partner as variability between partners, not as shared uncertainty, narrows 90% intervals by 3.0× (1.5–4.0×) across 24 cell × metric pairs without changing any ranking. Moving the assumed median of 3 encounters per partner to 2 or 5 moves bio's chance of any infection except HPV by −18% to −26% and by +24% to +44% (QALYs for receptive anal by −26% and +49%) and the bio-vs-2016 QALY ratios by up to 0.2; receptive anal goes from 0.78 to 1.11, level in both. Drawing eras independently changes medians by nothing and P(beats) by up to 2 points. Crediting testing with QALYs (the conjectural testing-linked variant) leaves receptive vaginal level (1.00, bio winning 50%) and moves every anal comparison towards the 2016 ideal: 1.61 for receptive (bio winning 7% of draws) and 1.27 for versatile (21%), with insertive still bio's (0.66, 96%).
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

Grid: 6 scenarios × 4 eras × every strategy, at 20,000 parameter draws. All cells share one set of draws, so differences between cells are paired. Every strategy also runs in every pool and era (the cross grid, §9). "Native" cells are each pool's decade ideal in its own decade.
''')

code(r'''
t = time.time()
model = Model(ds, Opts())
run = model.run()
SCENARIOS = model.scenarios()
print(f"{len(run.results)} cells in {time.time() - t:.1f}s; {len(model.draws.used)} dataset rows sampled")

summary = run.summary(partners=(2, 5, 15))
native = summary[summary.native].copy()
native["label"] = native.era + " · " + native.strategy.map(strategy_label)

BIO, BIOC = "ideal_2026_biomedical_perfect", "ideal_2026_biomedical_condoms_perfect"
STRATEGY_POS = {s: i for i, s in enumerate(model.cfg["strategies"])}   # config order: perfect before realistic

def has_condoms_2026(pool):
    # "2026 biomedical + condoms" is not an ideal in the WSW pool, where condoms play no part
    return model.native(BIOC, "2026", pool)

def ideal(pool, era, adherence="perfect"):
    # The decade ideal of `pool` native to `era`, at the given adherence level
    return next(s for s, e in model.native_strategies(pool, adherence).items() if e == era)

def decade_cells(prof, pool, adherence="perfect"):
    return {strategy_label(s): run.cell(prof, e, s, pool) for s, e in model.native_strategies(pool, adherence).items()}

def native_order(d):
    return d.sort_values(["era", "strategy"], key=lambda s: s if s.name == "era" else s.map(STRATEGY_POS))

def picks(*pairs, scenarios=None):
    # The cells a variant run needs: (era, strategy) pairs in every scenario, where the strategy may be
    # a function of the pool. A variant computes only these; the draws are the same, so it stays paired with `run`.
    return [Cell(prof, pool, e, s(pool) if callable(s) else s)
            for prof, pool in (scenarios or SCENARIOS) for e, s in pairs]

HEADLINE = picks(("2016", lambda pool: ideal(pool, "2016")), ("2026", BIO))   # what most variant runs compare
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

How each strategy's burden splits by pathogen. Bars show each pathogen's **share of the mean** burden (shares add to 100%), and the number at the end of each bar is the **median** total, the same statistic as §3. The split uses means because per-pathogen means add up; the inputs are skewed, so the mean totals themselves would not match §3's medians. In the MSM pool, HIV dominates the QALY burden until PrEP arrives, and syphilis is most of what is left at perfect adherence; in the heterosexual pools, chlamydia (through PID) does, along with HPV where there is no vaccine.
''')

code(r'''
ps = run.pathogen_summary(partners=PARTNERS, stat="mean")
ps = ps[ps.native]
med5 = native[native.partners == PARTNERS].set_index(["profile", "era", "strategy"])
for prof, pool in SCENARIOS:
    d = ps[ps.profile == prof].copy()
    d["label"] = d.era + " · " + d.strategy.map(strategy_label)
    order = native_order(d.drop_duplicates("label")).label
    fig, axes = plt.subplots(1, 2, figsize=(16, 6.4), sharey=True)
    for ax, val, title in [(axes[0], "qaly", "Share of mean QALYs lost per year (label: median total)"),
                           (axes[1], "infections", "Share of mean infections per year (label: median total)")]:
        t = d.pivot(index="label", columns="pathogen", values=val).loc[order, run.pathogens]
        share = t.div(t.sum(axis=1), axis=0)
        plots.stacked_by_pathogen(ax, share, title=title)
        ax.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0, decimals=0))
        ax.set_xlim(0, 1.18)
        for yi, lab in zip(np.arange(len(share))[::-1], share.index):
            row = d[d.label == lab].iloc[0]
            tot = med5.loc[(prof, row.era, row.strategy), f"{val}_median"]
            ax.text(1.01, yi, f"{tot:.3g}", va="center", fontsize=8.5, color=plots.INK_2)
    plots.legend_below(fig, axes[0], ncol=5)
    fig.suptitle(f"{PROFILE_LABELS[prof]} — {PARTNERS} new partners/yr", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    plt.show()
''')

md(r'''
## 5. Risk of acquiring each pathogen

The annual probability of acquiring each pathogen at 5 new partners a year, for each named scenario. Strategies are each pool's decade ideals in their own era, next to the 2026 no-prevention baseline, each at perfect adherence (filled dots) and realistic adherence (open dots, directly below). Dots are medians and lines are 90% intervals over parameter draws. The heatmaps below show both levels; the table further down uses perfect adherence.

The axis is logarithmic and shared by all six charts, because the risks span about seven orders of magnitude: from below one in a million (heterosexual HIV under PrEP) to tens of percent (HPV). Trichomoniasis is transmitted only by vaginal sex in the model, so it is zero in the anal scenarios.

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
                              label=("No prevention (2026)" if s == "none" else strategy_label(s, adherence=False)),
                              median=np.median(x), p05=np.quantile(x, 0.05), p95=np.quantile(x, 0.95)))
    return pd.DataFrame(rows_)

pathogen_order = ["hiv", "syphilis", "gonorrhea", "chlamydia", "trichomoniasis", "hsv2", "hbv", "hpv9v", "hpv_other"]
risk, plotted = {}, {}
for prof, pool in SCENARIOS:
    # each decade ideal at perfect then realistic adherence, in era order
    native_ = sorted(((s, e) for s, e in model.native_strategies(pool).items() if s != "none"),
                     key=lambda x: (x[1], plots.strategy_base(x[0]), plots.is_realistic(x[0])))
    strategies = [("none", "2026"), *native_]
    plotted[prof] = [s for s, _ in strategies]
    risk[prof] = pathogen_risk_table(prof, pool, strategies)

# One x-range for every scenario, so the charts can be compared by eye
all_risk = pd.concat(risk.values())
floor = 10 ** np.floor(np.log10(all_risk.p05[all_risk.p05 > 0].min()))
for prof, pool in SCENARIOS:
    fig, ax = plt.subplots(figsize=(11, 17))
    plots.pathogen_risk(ax, risk[prof], plotted[prof], pathogen_order, floor=floor)
    ax.set_xlim(floor, 1)
    ax.set_xlabel(f"Probability of acquiring the pathogen in a year with {PARTNERS} new partners (log scale)")
    plots.legend_below(fig, ax, ncol=3)
    fig.suptitle(PROFILE_LABELS[prof], x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    plt.show()
''')

md(r'''
The log axis above spans eight orders of magnitude, which hides how much each strategy does: a 5× cut is a short hop. The chart below shows the same strategies as **remaining risk: each strategy's risk as a share of no prevention in the same era and pool** (paired risk ratio, median and 90% interval), on a linear axis. Higher is worse, as in the other charts: 0% means the pathogen is eliminated, 100% (the vertical line) means no effect, and values above 100% mean the strategy carries *more* risk than the baseline (the baseline includes known-positive HSV-2 and hepatitis B partners but has age-cohort vaccination). Because both sides of each ratio are in the same era, partner-pool changes don't enter.
''')

code(r'''
# Remaining risk vs no prevention in the same era and pool, per pathogen (paired risk ratio over draws)
def risk_ratio_table(prof, pool, strategies):
    rows_ = []
    for s, e in strategies:
        m = run.metrics(run.cell(prof, e, s, pool), PARTNERS)
        b = run.metrics(run.cell(prof, e, "none", pool), PARTNERS)
        for k in run.pathogens:
            x, y = m[f"annual_{k}"], b[f"annual_{k}"]
            ok = y > 0
            if not ok.any():
                continue
            rr = x[ok] / y[ok]
            rows_.append(dict(strategy=s, era=e, pathogen=k, label=strategy_label(s, adherence=False),
                              median=np.median(rr), p05=np.quantile(rr, 0.05), p95=np.quantile(rr, 0.95)))
    return pd.DataFrame(rows_)

for prof, pool in SCENARIOS:
    strategies = [(s, e) for s, e in sorted(((s, e) for s, e in model.native_strategies(pool).items()),
                                            key=lambda x: (x[1], plots.strategy_base(x[0]), plots.is_realistic(x[0])))]
    rr = risk_ratio_table(prof, pool, strategies)
    fig, ax = plt.subplots(figsize=(11, 16))
    plots.pathogen_risk_ratio(ax, rr, [s for s, _ in strategies], pathogen_order)
    ax.set_xlabel(f"Risk as % of no prevention in the same era ({PARTNERS} new partners/yr; paired risk ratio; higher is worse)")
    plots.legend_below(fig, ax, ncol=3)
    fig.suptitle(PROFILE_LABELS[prof], x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    plt.show()
''')

md(r'''
The same medians side by side across scenarios, for the baseline and for the 2016 ideal and 2026 biomedical at perfect (top row) and realistic (bottom row) adherence. The colour scale is logarithmic. Blank cells are pathogens the scenario's acts cannot transmit in the model.
''')

code(r'''
from matplotlib.colors import LogNorm

# Median annual risk per pathogen across the five scenarios: the baseline, then the 2016 ideal and 2026 biomedical
# at perfect (top row) and realistic (bottom row) adherence
cols = [PROFILE_SHORT[p] for p, _ in SCENARIOS]
med = all_risk["median"]
norm = LogNorm(10 ** np.floor(np.log10(med[med > 0].min())), 10 ** np.ceil(np.log10(med.max())))

def risk_table(select):
    t = {}
    for prof, pool in SCENARIOS:
        d = risk[prof]
        t[PROFILE_SHORT[prof]] = d[select(d)].set_index("pathogen")["median"]
    t = pd.DataFrame(t).loc[pathogen_order, cols]
    t.index = t.index.map(PATHOGEN_LABELS)
    return t

is_2016 = lambda d, adh: (d.era == "2016") & (d.strategy.map(plots.strategy_adherence) == adh)
panels = [
    (0, 0, "No prevention (2026)", lambda d: d.strategy == "none"),
    (0, 1, "Each pool's 2016 ideal · perfect adherence", lambda d: is_2016(d, "perfect")),
    (0, 2, "2026 biomedical (no condoms) · perfect adherence", lambda d: d.strategy == BIO),
    (1, 1, "Each pool's 2016 ideal · realistic adherence", lambda d: is_2016(d, "realistic")),
    (1, 2, "2026 biomedical (no condoms) · realistic adherence", lambda d: d.strategy == "ideal_2026_biomedical_realistic"),
]
fig, axes = plt.subplots(2, 3, figsize=(18, 11), sharey=True, gridspec_kw=dict(width_ratios=(1, 1, 1.12)))
axes[1, 0].axis("off")
axes[1, 0].text(0.5, 0.5, "The baseline has no condoms or PrEP,\nso it has only one adherence level.",
                ha="center", va="center", fontsize=10, color=plots.INK_2, transform=axes[1, 0].transAxes)
for r_, c_, title, select in panels:
    ax = axes[r_, c_]
    t = risk_table(select)
    plots.heatmap(ax, t.where(t > 0), fmt=plots.pct, norm=norm, title=title, colorbar=c_ == 2,
                  cbar_label="Median annual risk (log scale)", cbar_fmt=plots.pct)
    ax.set_xticks(range(t.shape[1]), [c.replace(" (", "\n(").replace(" ", "\n", 1) for c in t.columns], rotation=0,
                  ha="center", fontsize=8.5)
    ax.tick_params(axis="y", labelleft=(c_ == 0 or (r_ == 1 and c_ == 1)))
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
    bioc = run.metrics(run.cell(prof, "2026", BIOC, pool), PARTNERS) if has_condoms_2026(pool) else None
    for k in pathogen_order:
        a, b = i16[f"annual_{k}"], bio[f"annual_{k}"]
        c = bioc[f"annual_{k}"] if bioc is not None else None
        fmt = lambda x: "–" if x is None else f"{plots.pct(np.median(x))} ({plots.pct(np.quantile(x, .05))}–{plots.pct(np.quantile(x, .95))})"
        tie = np.all(a == b)
        rows_.append({"scenario": PROFILE_SHORT[prof], "pathogen": PATHOGEN_LABELS[k],
                      "2016 ideal": fmt(a), "2026 biomedical": fmt(b), "2026 biomedical + condoms": fmt(c),
                      "P(bio < 2016 ideal)": np.nan if tie else analysis.p_lower(b, a),
                      "condoms cut bio risk by": np.nan if (c is None or np.all(b == 0)) else 1 - np.median(c[b > 0] / b[b > 0])})
display(pd.DataFrame(rows_).set_index(["scenario", "pathogen"]).style
        .format({"P(bio < 2016 ideal)": "{:.0%}", "condoms cut bio risk by": "{:.0%}"}, na_rep="–"))
''')

md(r'''
### 5a. How much of each risk comes from oral sex

No strategy, in any era, uses barriers for oral sex: condoms cover vaginal and anal acts only, and the WSW ideals use no barriers at all. PrEP, vaccines and doxyPEP still act on oral exposures. So as condoms and biomedical tools cut the other routes, oral sex carries a growing share of what is left, especially for the bacterial STIs.

To measure this, the 2016 and 2026 cells are re-run with no oral sex in any partnership (`p_partnership_includes_oral` = 0). Every other dataset row keeps its own draw stream, so the comparison is paired draw by draw. Each cell shows the median share of expected infections, or QALYs, that would disappear without oral sex. Partners and all other acts are unchanged.

Rows that are blank have no risk to share: trichomoniasis is transmitted only by vaginal sex in the model. Its 0% in the heterosexual scenarios reflects the same assumption.
''')
code(r'''
# Re-run the 2016 and 2026 native cells without oral sex; paired with `run` (same seed, same row streams)
no_oral = Model(ds, Opts(overrides={"p_partnership_includes_oral": 0.0})).run(cells=picks(
    ("2026", "none"), ("2016", lambda pool: ideal(pool, "2016")), ("2026", BIO), ("2026", BIOC)))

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
          "2026 biomedical + condoms": lambda pool: ("2026", BIOC) if has_condoms_2026(pool) else None}
oral = {title: pd.DataFrame({PROFILE_SHORT[prof]: oral_shares(prof, pool, *pick(pool))
                             for prof, pool in SCENARIOS if pick(pool)}) for title, pick in panels.items()}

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

The two 2026 strategies and the 2016 ideal across all six scenarios, at 5 partners a year (the condoms variant is not a WSW strategy). Rows are scenarios. Act and role set per-act risk; the pool sets partner prevalence.
''')

code(r'''
rows_ = []
for prof, pool in SCENARIOS:
    for s in (ideal(pool, "2016"), BIO) + ((BIOC,) if has_condoms_2026(pool) else ()):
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
### 6a. Sex between women: which acts carry the risk

Every per-act value for sex between women is an assumption (grade X): no study has measured transmission by fingers, vulva-to-vulva contact or a shared toy. So it matters which act the result rests on. Each column below re-runs the WSW cells with one act removed from every partnership and gives the median share of expected infections, or QALYs, that disappears (paired, same draws). The shares need not add to 100%: removing an act takes away its own risk and also the overlap with risk the other acts would have carried anyway.
''')

code(r'''
WSW_ACTS = {"oral sex": {"p_partnership_includes_oral": 0.0}, "fingers": {"digital_acts_fraction": 0.0},
            "vulva to vulva": {"p_partnership_includes_genital_contact": 0.0}, "shared toys": {"p_partnership_includes_shared_toys": 0.0}}
WSW_CELLS = [("2026", "none"), ("2016", "ideal_wsw_2016_perfect"), ("2026", BIO)]
wsw_runs = {act: Model(ds, Opts(overrides=ov)).run(cells=picks(*WSW_CELLS, scenarios=[("wsw", "wsw")])) for act, ov in WSW_ACTS.items()}

def act_share(x, y):
    return np.nan if np.all(x == 0) else float(np.median(1 - y[x > 0] / x[x > 0]))

ex_hpv = [k for k in pathogen_order if not k.startswith("hpv")]
rows_ = {}
for era, strat in WSW_CELLS:
    a = run.metrics(run.cell("wsw", era, strat, "wsw"), PARTNERS)
    for act, vr in wsw_runs.items():
        b = vr.metrics(vr.cell("wsw", era, strat, "wsw"), PARTNERS)
        col = {PATHOGEN_LABELS[k]: act_share(a[f"infections_{k}"], b[f"infections_{k}"]) for k in pathogen_order}
        col["All infections excl. HPV"] = act_share(sum(a[f"infections_{k}"] for k in ex_hpv), sum(b[f"infections_{k}"] for k in ex_hpv))
        col["QALYs lost"] = act_share(a["qaly"], b["qaly"])
        rows_[(f"{era} · {strategy_label(strat, adherence=False)}", act)] = col
t6a = pd.DataFrame(rows_)
t6a.columns = pd.MultiIndex.from_tuples(t6a.columns, names=["strategy", "act removed"])
display(t6a.style.format("{:.0%}", na_rep="–").set_caption(
    f"Table 6.1. Sex between women: median share of each risk removed when one act is left out of every partnership, "
    f"{PARTNERS} new partners/yr (paired with the main run). Columns: strategy, then the act removed."))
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
    if not has_condoms_2026(pool):
        pairs = [p for p in pairs if "condoms" not in p[4]]
    for a, ea, b, eb, name in pairs:
        for m in ("p_any_ex_hpv", "qaly", "untreated_days"):
            r = analysis.paired(run, run.cell(prof, ea, a, pool), run.cell(prof, eb, b, pool), m, PARTNERS)
            out.append(dict(profile=prof, comparison=name, **r))
cmp = pd.DataFrame(out)
display(cmp[["profile", "comparison", "metric", "ratio_median", "ratio_p05", "ratio_p95", "p_a_better", "tie_share"]]
        .set_index(["profile", "comparison", "metric"]).style.format({"ratio_median": "{:.2f}", "ratio_p05": "{:.2f}", "ratio_p95": "{:.2f}",
                                                                      "p_a_better": "{:.0%}", "tie_share": "{:.0%}"})
        .set_caption("Table 8.1. Paired ratios (row ÷ column strategy), 90% intervals and P(first strategy lower). Findings 1, 6, 8 and the adherence paragraph quote this table."))

# Interval width: between-partner variability vs the reference model's shared act count (the "Both" claim)
widths = []
alt_acts = Model(ds, Opts(acts="uncertainty", min_acts=0)).run(cells=HEADLINE)
for prof, pool in SCENARIOS:
    for e, st in [("2016", ideal(pool, "2016")), ("2026", BIO)]:
        for m in ("qaly", "p_any_ex_hpv"):
            x = run.metrics(run.cell(prof, e, st, pool), PARTNERS)[m]
            y = alt_acts.metrics(alt_acts.cell(prof, e, st, pool), PARTNERS)[m]
            w = lambda v: np.log(np.quantile(v, .95) / np.quantile(v, .05))
            widths.append(dict(profile=prof, strategy=st, metric=m, log_width_ratio=w(y) / w(x)))
widths = pd.DataFrame(widths)
display(Markdown(f"Table 8.2. 90% interval width (in log units) with acts as shared uncertainty ÷ default (between-partner variability): "
                 f"median ratio **{widths.log_width_ratio.median():.1f}×** (range {widths.log_width_ratio.min():.1f}–{widths.log_width_ratio.max():.1f}×) over "
                 f"{len(widths)} cell × metric pairs."))
''')

md(r'''
## 9. Strategy effect versus partner-pool effect

The cross grid runs every strategy in every era and pool. Strategies used before they existed are counterfactual. Moving along a row changes the era: the partner pool **and** the era-keyed harm rows (QALYs lost per HIV infection fall from 13 in 1996 to 5 in 2026, grade X; test sensitivity rises). Moving down a column changes only the strategy. Each pool's own decade ideals are listed; the other pool's are left out for readability.

The decomposition below (Table 9.1) separates the three: partner pool era, harm-row era, and strategy. Each factor's effect is averaged over all orderings of switching the factors (a Shapley split of the paired log-ratio), with 90% intervals; the factors multiply to the total.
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
# Three-factor decomposition of (ideal, era) -> (2026 biomedical, 2026): partner pool era, harm-row era, strategy
rows_ = []
for prof, pool in SCENARIOS:
    for start_era in ("1996", "2016"):
        for m in ("qaly", "p_any_ex_hpv"):
            d = analysis.decompose(run, prof, pool, (ideal(pool, start_era), start_era), (BIO, "2026"), m, PARTNERS)
            d.insert(0, "from", f"{start_era} ideal"); d.insert(0, "metric", m); d.insert(0, "profile", prof)
            rows_.append(d)
decomp = pd.concat(rows_, ignore_index=True)
decomp["effect"] = decomp.apply(lambda r: f"{r.effect_median:.2f} ({r.effect_p05:.2f}–{r.effect_p95:.2f})", axis=1)
display(decomp.pivot_table(index=["profile", "from", "metric"], columns="factor", values="effect", aggfunc="first", sort=False)
        [["partner pool era", "harm rows era", "strategy", "total"]]
        .style.set_caption("Table 9.1. Multiplicative effect of each factor (median and 90% interval of the paired ratio; <1 = lower risk). "
                           "The three factors multiply to the total. P(any) has no harm-row factor."))
decomp_shares = decomp[decomp.factor != "total"].pivot_table(index=["profile", "from", "metric"], columns="factor", values="share_of_log_change", sort=False)
display(decomp_shares[["partner pool era", "harm rows era", "strategy"]].style.format("{:.0%}")
        .set_caption("Table 9.2. Median share of the total log-change attributed to each factor. Shares can exceed 100% or go negative "
                     "when factors pull in opposite directions (e.g. a rising MSM bacterial-STI pool against a falling strategy effect)."))
''')

md(r'''
## 10. What drives the answer: global sensitivity

The Spearman rank correlation between each sampled dataset row and an output, across all draws. Each row is labelled with what it is (parameter: pathogen, act or site, era, pool, host, where the row is keyed by them; no era means the row covers every era) and prefixed with its evidence grade. A high-|ρ| row graded **C** or **X** is where better research would most change the conclusions.

Two outputs per scenario:
1. the absolute QALY burden of the 2026 biomedical strategy;
2. the ratio of 2026 biomedical to the pool's 2016 ideal (each in its own era, both at perfect adherence). This identifies which inputs decide *which strategy wins*.

Spearman ρ is rank-based, so it captures monotone main effects only; interactions (PrEP efficacy × condom effectiveness) are not separated, and ρ² is a screening measure rather than a variance decomposition. Rows that differ only by era share a draw (comonotonic coupling) and are shown once. `acts_per_partnership` does not appear: it is treated as between-partner variability, not as an uncertain parameter; §11c varies its median instead.
''')

code(r'''
for prof, pool in SCENARIOS:
    bio = run.metrics(run.cell(prof, "2026", BIO, pool), PARTNERS)
    i16 = run.metrics(run.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)
    fig, axes = plt.subplots(1, 2, figsize=(17, 6.2))
    plots.tornado(axes[0], analysis.sensitivity(run, bio["qaly"], top=14), title="QALYs lost: 2026 biomedical")
    plots.tornado(axes[1], analysis.sensitivity(run, bio["qaly"] / i16["qaly"], top=14),
                  title="QALY ratio: 2026 biomedical ÷ 2016 ideal")
    fig.suptitle(f"{PROFILE_LABELS[prof]} — {PARTNERS} partners/yr", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    plt.show()
''')

code(r'''
# Top drivers of the HPV-excluded infection-probability comparison, per scenario
for prof, pool in SCENARIOS:
    bio = run.metrics(run.cell(prof, "2026", BIO, pool), PARTNERS)
    i16 = run.metrics(run.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)
    display(Markdown(f"**{PROFILE_LABELS[prof]}**: ratio of P(any ex-HPV), 2026 biomedical ÷ 2016 ideal"))
    display(analysis.sensitivity(run, bio["p_any_ex_hpv"] / i16["p_any_ex_hpv"], top=8)
            [["input", "quality", "basis", "rho"]])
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

**Infections the person already has (not modelled).** Results are for someone susceptible: new HPV infections are not discounted for types the person already carries, or has cleared with some natural immunity. A rough bound, from the literature rather than this notebook:

- About 10–15% of adults carry at least one 9v type at a time, usually one or two of the nine.
- Natural immunity after clearance is partial in women and weak or absent in men.
- Together these would block perhaps 10–20% of 9v-type risk in women, less in men, and more in people with many past partners.

The discount scales every strategy's HPV risk by about the same factor. Someone carrying a type can't newly acquire it, vaccinated or not. The vaccine still protects against types a person has cleared: trial efficacy in women seropositive but DNA-negative for a type was high. So the discount lowers absolute HPV risk and P(any), but moves strategy comparisons only by HPV's share of the burden times that factor (§4). HPV is about half of the insertive-vaginal QALYs and under 5% of the MSM QALYs, so comparisons move by at most a few percent.

Other pathogens need no discount:

- **HPV reinfection after clearance** barely matters within one year, since infections take one to two years to clear.
- **Curable STIs:** expected infections already count repeat infections. The model doesn't block a new infection while one is untreated, which overcounts by about the share of the year spent infected: a few percent.
- **HIV, HSV-2 and hepatitis B:** results are for someone not already infected.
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
    r = run if not kw else Model(ds, Opts(**kw)).run(cells=HEADLINE)   # same draw count and seed: paired with `run`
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
mv = Model(ds.with_strategies(variants), Opts())
bases = {"msm_2016_no_prep": ("2016", "ideal_msm_2016_perfect"), "2026_bio_lenacapavir": ("2026", BIO),
         "2026_bio_no_doxypep": ("2026", BIO), "2026_bio_realistic_lenacapavir": ("2026", "ideal_2026_biomedical_realistic")}
rv = mv.run(cells=[c for c in picks(*((e, v) for v, (e, _) in bases.items())) if mv.native(c.strategy, c.era, c.pool)])
rows_ = []
for prof, pool in SCENARIOS:
    for v, (e, base) in bases.items():
        if not mv.native(v, e, pool):
            continue
        for m in ("qaly", "p_any_ex_hpv", "annual_hiv"):
            r = analysis.paired(rv, rv.cell(prof, e, v, pool), run.cell(prof, e, base, pool), m, PARTNERS, run_b=run)
            rows_.append(dict(profile=prof, variant=v, vs=strategy_label(base), metric=m,
                              ratio=f"{r['ratio_median']:.2f} ({r['ratio_p05']:.2f}–{r['ratio_p95']:.2f})", p_variant_lower=r["p_a_better"]))
display(pd.DataFrame(rows_).set_index(["profile", "variant", "vs", "metric"]).style.format({"p_variant_lower": "{:.0%}"})
        .set_caption("Table 11.1. Variant ÷ its base strategy, paired (same draws): median ratio, 90% interval, P(variant lower). Findings 3, 5 and 9 quote this table."))
''')

md(r'''
### 11c. Structural choices

- **Acts as uncertainty**: the reference model's treatment of `acts_per_partnership`. All partners in a draw share one act count, and there is no one-act floor.
- **Acts median 2 / 5**: the between-partner distribution of encounters with its median moved from the assumed 3 (grade X) to 2 or 5.
- **Independent eras**: the default couples rows that differ only by era (they share a quantile, as if era estimates share their systematic error, e.g. one survey method); this variant draws each era independently, which widens cross-era intervals and pulls P(beats) toward 50%.
- **Known-positive partners excluded everywhere**: the reference model's treatment, where even the baseline excludes diagnosed HSV-2/HBV partners (finding 16). HPV partners are never excluded, by default or here. Most people don't know their HPV status, and knowing it rarely changes who people have sex with, so the HPV undiagnosed fraction is 1. Some people avoid partners with visible genital warts (HPV 6 and 11); that is not modelled.
- **Testing-linked QALYs** (*conjecture*): the burden of curable infections scales with expected time untreated, relative to symptom-driven care alone. This credits screening in health terms. Li et al. QALYs already reflect typical US care, so treat it as an upper bound on testing's health value.
''')

code(r'''
structural = {
    "default": run,
    "acts as uncertainty": alt_acts,
    "acts median 2": Model(ds, Opts(acts_median=2)).run(cells=HEADLINE),
    "acts median 5": Model(ds, Opts(acts_median=5)).run(cells=HEADLINE),
    "independent eras": Model(ds, Opts(era_coupling="independent")).run(cells=HEADLINE),
    "known-positive excluded everywhere": Model(ds, Opts(status_disclosure="always")).run(cells=HEADLINE + picks(("2026", "none"))),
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
display(pd.DataFrame(rows_).set_index(["profile", "metric", "variant"]).sort_index()
        .style.format({"bio_median": "{:.3g}", "bio_p05": "{:.3g}", "bio_p95": "{:.3g}", "ratio_vs_2016": "{:.2f}", "p_bio_better": "{:.0%}"})
        .set_caption("Table 11.2. 2026 biomedical (perfect) under each structural variant, and its paired ratio to the 2016 ideal."))

# What the baseline's known-positive partners add (finding 16): default baseline ÷ baseline with them excluded
excl = structural["known-positive excluded everywhere"]
rows_ = []
for prof, pool in SCENARIOS:
    for k in ("annual_hsv2", "annual_hbv", "qaly", "p_any_ex_hpv"):
        r = analysis.paired(run, run.cell(prof, "2026", "none", pool), excl.cell(prof, "2026", "none", pool), k, PARTNERS, run_b=excl)
        rows_.append(dict(profile=prof, metric=k, ratio=f"{r['ratio_median']:.2f} ({r['ratio_p05']:.2f}–{r['ratio_p95']:.2f})"))
display(pd.DataFrame(rows_).pivot(index="profile", columns="metric", values="ratio")
        .style.set_caption("Table 11.3. 2026 baseline with known-positive HSV-2/HBV partners in the pool ÷ without them (paired)."))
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
    s_ref = Model(ds, Opts(acts="uncertainty", min_acts=0, vaccines="per_act", hpv_prior_exposure=True,
                              pathogens=ref_pathogens, status_disclosure="always")).run(scenarios=hetero).summary(
        metrics=("p_any", "p_any_ex_hpv", "qaly"))
    mm = s_ref.merge(ref, on=["profile", "era", "strategy", "partners"], suffixes=("", "_ref"))
    print(f"matched {len(mm)} of {len(ref)} reference rows")
    for col in ("p_any_median", "p_any_ex_hpv_median", "qaly_median"):
        rel = (mm[col] / mm[col + "_ref"] - 1).abs()
        print(f"  {col:<22} max |rel diff| {rel.max():.3%}   median {rel.median():.3%}")
''')

code(r'''
alt = Model(ds, Opts(seed=7)).run(cells=HEADLINE)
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
## 12b. Plausibility against observed incidence

An order-of-magnitude check, not a calibration. Each cohort below reports *diagnoses* per 100 person-years (or per quarter), so the model's expected infections are multiplied by the probability that an infection is diagnosed before it clears under the cohort's screening schedule (`Model.detection_probability`: symptom-driven care plus screening every *I* days; chronic infections count as always detected). The cohorts don't report their members' rate of new partners, so instead of picking one the table shows the model at 5 and 15 new partners a year and the **implied partner rate**: the new partners per year at which the model would reproduce the observed incidence, with its 90% interval. An implied rate far outside the plausible range for that cohort is a sign the model is off.

The strategy chosen for each cohort is the closest available one at *realistic* adherence (cohort participants were not perfect condom users).

**Reading the result.** The model matches the general-population young-women cohort (POPI: implied ~8 partners a year) and, since dataset v0.18 put HSV-2 per-act transmission between its two published measurements, HSV-2 in the Herpevac control arm (implied ~9, with a wide interval). Since dataset v0.22 took the MSM pool's syphilis from the diagnoses MSM report in NHBS, it also matches syphilis in PrEPX (implied ~9). It needs 31–57 new partners a year to reproduce chlamydia, gonorrhea and HIV in the MSM PrEP cohorts and the iPrEx placebo arm. Those cohorts do have many partners, but not that many: the model's absolute risk for people with many partners is probably several-fold too low. Partner prevalence from general-population surveys is an obvious suspect, but the network model (`network.ipynb`) finds it explains only a small part: there, the partners of the most active people have about 1.2–2.2 times the average prevalence (its Table 4.3), and for the curable infections the model needs a multiplier of about 4–17 on acquisition to reach cohort levels (its Table 4.1; for HIV among MSM the multiplier is close to 1). The likelier causes are that per-act transmission values come from long-term couples, that the assumed number of encounters per new partner is low, and that the model has no repeat or ongoing partners and no co-infection. Caveats: cohorts are enriched for people with many partners and for repeat infections; the DoxyPEP control arm is a quarterly proportion, converted with a Poisson assumption; the Kreisel estimate counts infections, not diagnoses, in all women of that age, partnered or not.
''')

code(r'''
val_ds = ds.with_strategies({"prep_quarterly_realistic": dict(base="ideal_2026_biomedical_realistic", doxypep=False)})
vm = Model(val_ds, Opts())
targets = [
    dict(cohort="PrEPX 2016-18: MSM on PrEP, quarterly testing", profile="versatile_anal", pool="msm", era="2016",
         strategy="ideal_msm_2016_realistic", interval=91, rows=[("observed_incidence", k) for k in ("chlamydia", "gonorrhea", "syphilis")]),
    dict(cohort="DoxyPEP trial 2020-22, standard-of-care arm: MSM/TGW on PrEP, quarterly testing", profile="versatile_anal", pool="msm",
         era="2026", strategy="prep_quarterly_realistic", interval=91,
         rows=[("observed_quarterly_incidence_any", "chlamydia;gonorrhea;syphilis"), ("observed_quarterly_incidence", "chlamydia")]),
    dict(cohort="iPrEx placebo arm 2007-09: MSM/TGW, condoms and counselling", profile="versatile_anal", pool="msm", era="2006",
         strategy="ideal_msm_2006_realistic", interval=182, rows=[("observed_incidence", "hiv")]),
    dict(cohort="iPrEx OLE 2011-13: no PrEP drug detected", profile="versatile_anal", pool="msm", era="2016",
         strategy="ideal_msm_2006_realistic", interval=91, rows=[("observed_incidence", "hiv")]),
    dict(cohort="Herpevac control arm 2002-08: HSV-seronegative women 18-30", profile="receptive_vaginal", pool="msw", era="2006",
         strategy="ideal_1996_realistic", interval=None, rows=[("observed_incidence", "hsv2")]),
    dict(cohort="POPI cohort 2004-06: sexually active women 16-27, UK, retested after a year", profile="receptive_vaginal", pool="msw",
         era="2006", strategy="ideal_2006_realistic", interval=365, rows=[("observed_incidence", "chlamydia")]),
    dict(cohort="US women 15-24, 2018 (modelled infections, all women)", profile="receptive_vaginal", pool="msw", era="2016",
         strategy="ideal_2016_realistic", interval=None, rows=[("observed_incidence", "chlamydia")]),
]
rows_ = []
for t in targets:
    vr = vm.run(eras=[t["era"]], strategies=[t["strategy"]], scenarios=[(t["profile"], t["pool"])])
    c = vr.cell(t["profile"], t["era"], t["strategy"], t["pool"])
    res = vr.results[c]
    host = vm.cfg["act_profiles"][t["profile"]]["host"]
    for pid, paths in t["rows"]:
        ks = paths.split(";")
        i = val_ds.match(pid, ks[0], t["era"], t["pool"])
        obs = vm.draws.row(i)
        # expected *diagnosed* infections per partner, summed over the pathogens the target counts
        per_partner = sum(res.p_partner[vr.pathogens.index(k)] * (1 - res.immune[vr.pathogens.index(k)])
                          * vm.detection_probability(k, t["era"], host, t["interval"], res.site_share[k], t["pool"]) for k in ks)
        if pid.startswith("observed_quarterly"):
            # share of quarters with >=1 diagnosis = 1 - exp(-N * per_partner / 4)
            model = {N: 1 - np.exp(-N * per_partner / 4) for N in (5, 15)}
            implied = -4 * np.log(1 - obs) / per_partner
            fmt = lambda x: f"{np.median(x):.0%} ({np.quantile(x, .05):.0%}–{np.quantile(x, .95):.0%})"
            unit = "share of quarters"
        else:
            model = {N: 100 * N * per_partner for N in (5, 15)}
            implied = obs / 100 / per_partner
            fmt = lambda x: f"{np.median(x):.2g} ({np.quantile(x, .05):.2g}–{np.quantile(x, .95):.2g})"
            unit = "per 100 PY"
        rows_.append({"cohort": t["cohort"], "pathogen(s)": paths.replace(";", "+"), "unit": unit, "observed": fmt(obs),
                      "model @5 partners/yr": fmt(model[5]), "model @15 partners/yr": fmt(model[15]),
                      "implied partners/yr": f"{np.median(implied):.1f} ({np.quantile(implied, .05):.1f}–{np.quantile(implied, .95):.1f})",
                      "strategy": strategy_label(t["strategy"]) if t["strategy"] in STRATEGY_POS else "PrEP + quarterly testing, no doxyPEP · realistic"})
display(pd.DataFrame(rows_).set_index(["cohort", "pathogen(s)"])
        .style.set_caption("Table 12.1. Observed cohort incidence vs the model (expected diagnosed infections at the cohort's screening interval), "
                           "and the new-partner rate at which the model matches the observation."))
''')

md(r'''
## 13. Limitations carried into these results

- **Oral sex.** No strategy uses barriers for oral sex, in any era. The heterosexual pools have a single any-site prevalence, with no separate throat prevalence, and kissing and oral–anal sex are not modelled. Oral-route bacterial STIs are probably understated, most of all in the heterosexual pools.
- **Known-positive partners and the sexual-health conversation.** The conversation surfaces positive status from outbreaks and from testing (HIV, bacterial STIs, hepatitis B, HSV-2), but the model credits it only for HSV-2 and hepatitis B: HIV disclosure is assumed to happen regardless, and partners who tested positive for a bacterial STI are assumed to abstain until treated in every strategy. Its value in finding 16 is therefore a lower bound. Within that, the extra risk from diagnosed HSV-2 partners is small (~17% in 2026), because about 87% of people with HSV-2 have never been diagnosed. Suppressive HSV therapy and HBV antivirals in diagnosed partners are only roughly allowed for (grade X).
- **Independence.** Interventions combine multiplicatively and independently. Two kinds of clustering are not modelled:
  - **Site clustering (MSM pool).** A partner's urethral, rectal and pharyngeal infections are independent in the model; in reality they cluster: someone with rectal gonorrhea is more likely to have it in the throat too. A one-off check, not in this notebook, held each site's prevalence fixed and clustered the infections (a mix of independent and fully nested site states). At 40% clustering it lowered MSM gonorrhea risk by 3–8%; at full clustering by 8–20%. Chlamydia and HPV moved less, QALYs by under 2%, and the bio-vs-2016 QALY ratios not at all to two decimals. Independence slightly overstates bacterial risk in the MSM scenarios but doesn't change the comparisons.
  - **Co-infection across pathogens.** A partner with gonorrhea is more likely to have chlamydia too. This overstates P(any) and P(any excl. HPV); expected infections and QALYs add over pathogens and are unaffected.
- **Per-act inputs** for HPV, HBV, trichomoniasis and syphilis are close to guesses. Syphilis transmission is observed only per partnership (about 60%), so its per-act value (v0.16: 9–48%, mode 26%) is derived with this model's encounters per new partner, a grade-X input; partnerships with more encounters would mean lower per-act values. HSV-2 per-act transmission has been measured twice, about 30-fold apart (US couples who knew of the infection; HIV-1/HSV-2-discordant African couples), and the model spans both (v0.18). §10 shows how much each matters.
- **MSM partner pool.**
  - Chlamydia and gonorrhea site prevalence rests on one community-venue survey (NHBS 2017, 5 cities). Urethral prevalence is assumed, and pre-2016 eras are scaled.
  - Anal 9v-HPV prevalence is one two-city sample of men aged 18–26 (45.7%; Meites 2016). Anal non-vaccine HPV prevalence and chronic HBV prevalence in MSM are grade X.
  - Realistic condom use is the share of most-recent anal encounters with a condom in NHBS venue surveys (58% in 2008, 44% in 2014, 20% in 2023), standing in for per-act use with new partners.
  - The pool is MSM in general, not specifically men seeking new partners.
- **PrEP efficacy** at the perfect level uses drug-level estimates (per route); at the realistic level it uses trial intention-to-treat efficacy, which bundles adherence with the trial populations' behaviour.
- **HPV vaccine.** The model counts new vaccine-type infections in a type-naive person. It ignores natural immunity after a cleared infection and reinfection with the same type. The prior-exposure variant in §11a shows the effect of vaccinating someone who may already have had some types.
- **Consistent-use condom effectiveness** for chlamydia and gonorrhea (aOR 0.42) is a per-person estimate applied here per act.
- **DoxyPEP at the cervicovaginal site** is extrapolated, with a lower bound of zero.
- **Testing** affects only untreated days, not acquisition or burden, except in the conjectural testing-linked QALY variant.
- **What QALYs leave out.** The harm measure counts infections' own health consequences. It omits the burdens of the strategies themselves (PrEP and doxyPEP side effects and monitoring, antimicrobial resistance from doxyPEP, the cost and hassle of quarterly testing), stigma and disclosure burden from lifelong infections, and harm to partners.
- **Shared encounters.** All pathogens share a partnership's encounter count and which acts it includes, which correlates them. The model combines pathogens as independent after averaging over these. An exact one-off check, averaging jointly and with per-person vaccine immunity, moved P(any) by at most 1.1% (versatile anal, no prevention) and P(any excl. HPV) by under 0.5%. The shortcut stays; expected infections and QALYs are unaffected.
- **One kind of partner.** Every partner is new, each year; there are no ongoing or repeat partners, no concurrency, and the partner count is held fixed across strategies (no risk compensation).
- **Absolute incidence is low against high-partner-number cohorts (§12b).** The model needs 31–57 new partners a year to reproduce the chlamydia, gonorrhea and HIV incidence seen in PrEP cohorts and trial control arms (syphilis, since dataset v0.22, about 9), so for people with many partners it probably understates risk several-fold. The comparisons between strategies may survive this (they are ratios on the same inputs). The network model suggests a riskier partner pool closes only a small part of the gap (`network.ipynb`, Tables 4.1 and 4.3); transmission per partnership and ongoing partners are the likelier fixes.
- **No network effects.** 2026 partner-pool prevalence partly reflects everyone else's choices, and partners here are average people, not people weighted by how many partners they have. The network model (`network.ipynb`) addresses the second point for the curable infections.
''')



def main():
    nb.main(__doc__, timeout=1200)


if __name__ == "__main__":
    main()
