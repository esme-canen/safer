# Safer — STI risk parameter dataset (v0.53)

This is the parameter dataset for a Monte Carlo / Bayesian model of **one person's annual STI risk**. It compares the "responsible" safer-sex practice of four decades (1996, 2006, 2016, 2026), each evaluated against its own decade's partner pool.

For that model, population parameters are held fixed. Since v0.13 the dataset also feeds a second model, the **network model** (`network.ipynb` in the parent repo), which asks how risk depends on how many partners someone has and who they are. Its inputs are the `network` group, `data/network.yaml` and `data/validation_targets.csv`.

Transmission is modeled from **acts and roles only** (receptive/insertive vaginal, receptive/insertive anal, giving/receiving fellatio and cunnilingus), with no sex or orientation. A population label enters in one place: the **partner pool**, which sets partner prevalence. Current scope: US partner pools of men who have sex with women (`msw`), women who have sex with men (`wsm`) and men who have sex with men (`msm`).

**What changed in each version** is in [CHANGELOG.md](CHANGELOG.md).

Since v0.47 it also feeds a third model, the **scenario model** (`scenarios.ipynb`), which compares described situations. `data/scenarios.yaml` is part of the dataset from this version, as `network.yaml` and `condom_studies.yaml` are, so a change to it raises the dataset version. The scenarios, routines and input levels are the ones fixed in the parent repo's `docs/scenario_model.md`, with the changes recorded there, and a test compares the two. The numbers of partners in it (`counts`, v0.48) rest on `data/nsfg_partner_counts.csv` and Rosenberg 2011 where there is evidence, and are assumed where there is none. The dataset loader does not read the file; the scenario model does. Three parameters (three rows) in `parameters.csv` are for that model only: `suppressive_therapy_relative_transmission`, `hiv_suppressed_relative_transmission` and `hiv_on_treatment_suppressed_share`. They describe a partner known to have herpes or HIV.

## Files

| File | Contents |
|---|---|
| `CHANGELOG.md` | What each dataset version changed, newest first |
| `EXCLUDED_REFERENCES.md` | References considered for some part of the model and not used, what for and why, above all those that contradict the model. Kept up to date with every version. |
| `data/parameters.csv` | 497 rows. One row per parameter × pathogen × era × partner pool × host × act. Each row has a distribution, quality grade, `basis`, source IDs and notes. |
| `data/sources.csv` | 294 sources: `source_id`, citation, canonical URL, and (v0.15) `doi`, `pmid`, `pmcid`, `fulltext_url` from `source_links.csv` |
| `data/source_links.csv` | Per source: identifiers, an open full-text URL (plus alternates), how it was found (`status`: open / web / none / no_url / manual) and when. Written by `fetch_sources.py`; hand edits are kept. |
| `data/strategies.yaml` | The decade-ideal strategies, what each era actually had available, and the scenario grid |
| `data/network.yaml` | Network model configuration: systems and sides, which infections each system has (by site, or imported), activity classes, behaviour types, validation cohorts (v0.13; all nine infections since v0.19). Since v0.23 each behaviour names the row giving the share of its tests that include rectal and throat swabs (`swabs`), and a system lists the sites this applies to (`partial_swab_sites`: MSM only); since v0.28 what a new partnership is (`new_partner_encounters`: one encounter for MSM; `by_partner_count`, from NSFG, elsewhere since v0.36) and a system's ongoing partner kinds (`ongoing`); since v0.36 the established partners that heterosexual people and WSW can be given alongside new ones (`overlap`, off by default) and the class whose couples are exclusive (`exclusive_class`); since v0.29 whether people change activity class (`class_turnover`: heterosexual and WSW), since v0.32 the infections a partner can give you only once (`caught_once`: HSV-2, HIV and hepatitis B, heterosexual and WSW), for which exposure can be made the number of distinct partners (the default until v0.35, off since), and for a cohort how its hazard ratios were counted (`hazard_ratio_counts: visits` for PrEPX) and, for `incidence_ratio` targets, the reference group (`ratio_reference`) |
| `data/validation_targets.csv` | 163 rows: cohort and survey results, most by number of partners, for the network model's validation (v0.13). Of these, 50 belong to the test on studies the model had not seen (v0.41, v0.42; cohorts marked `fair_test` in `network.yaml`, reported apart from the others). Since v0.22 they include a cohort's own baseline prevalence (`local_prevalence_pct`: the model calibrates to it for that cohort), incidence counting every infection (`infections_per_100py`) the share of a survey diagnosed in the past year (`diagnosed_past_year_pct`) and CDC's modelled national incidence (`population_infections_per_100py`: a consistency check, not a test; gonorrhea, chlamydia and, since v0.32, trichomoniasis); since v0.23 also prevalence among a cohort's members when they enrolled (`enrolment_prevalence_pct`: context, not a test) and the ratio of prevalence between people tested in the past year and people not (`tested_prevalence_ratio`); since v0.29 the ratio of incidence between groups by new partners reported in a recall window (`incidence_ratio`: two cohorts of young women, chlamydia). Columns: `cohort, measure, pathogen, site, sex, partners_low, partners_high, recall_months, value, low, high, source, notes`. |
| `data/nsfg_partnerships.csv` | What the National Survey of Family Growth's public-use files (2006–2019) say about heterosexual people's new and established partners: how many of a year's partners are new, how often an established partnership overlaps a new one, and how much sex there is with each new partner (v0.36). Every row made from it in `parameters.csv` can be traced here. Written by `scripts/derive_nsfg.py`. |
| `data/nsfg_partner_counts.csv` | From the same files: how many new partners a year people have who are dating, who see someone besides the partner they live with, who have several ongoing partners, or who are about to start a relationship, by sex, with 95% intervals (v0.48). The scenario model's partner counts for heterosexual people rest on it. Written by `scripts/derive_nsfg.py`. |
| `data/condom_studies.yaml` | Seventeen results from studies of infection among people who say they always use condoms, with each study's encounters, comparison group and design grade, and how far such reports can be believed (v0.34). Nothing in it feeds the risk calculation: `lib/safer/condoms.py` predicts each study from the model's inputs. Hand-written. |
| `data/scenarios.yaml` | The scenario model's scenarios, the places each is evaluated in, the routines people follow, how many partners each kind of person has (v0.48), whether partners notify each other about a positive test and how often (v0.50; the chances are the rows of the group `notification`), and the inputs a public tool could offer (v0.47). Hand-written; described above. |
| `data/couple_targets.yaml` | The studies of couples that the scenario model is tested on (v0.49): each study's figure with its interval and counts, the words of the paper it was taken from, the situation given to the model, and whether it counts as a test, a consistency check, or is only listed. Nothing in it feeds a model, and nothing in it is a model's result. The rules are in the parent repo's `docs/scenario_tests.md`. An entry is not changed once the model's value for it has been computed. Hand-written. |
| `scripts/build_dataset.py` | Source of truth: regenerates the three CSVs. Edit values here, not in the CSVs. |
| `scripts/derive_nsfg.py` | Downloads the survey's files from CDC into the gitignored `cache/nsfg/` and writes `data/nsfg_partnerships.csv` and `data/nsfg_partner_counts.csv`; `--check` recomputes both and compares (v0.36). |
| `scripts/fetch_sources.py` | Finds each source's identifiers and an open full text (PubMed Central via NCBI and Europe PMC, open copies listed by OpenAlex or Unpaywall, or the source's own URL for reports and web pages), downloads it to `cache/fulltext/<source_id>.<pdf|xml|html>` (or to `mirror/` for a web-only source) and extracts `cache/fulltext/<source_id>.txt`. `status` reports coverage, `missing` lists what still needs a copy and where to save it, and `path ID` prints a source's text. Open routes only. |
| `mirror/` | Copies of the web-only sources (no DOI, PMID or PMCID): agency pages, reports and news items, which change or disappear. **Committed**, so a cited page can still be checked later (v0.16). |
| `cache/` | Local full-text cache for sources with a DOI, PMID or PMCID, which can always be retrieved again. **Gitignored**: copies of papers are not redistributed. To add a paper with no open copy, save one you have access to as `cache/fulltext/<source_id>.pdf` and run `fetch --only <source_id>`. |
| `scripts/reference_model.py` | Validates the dataset, then runs the reference Bernoulli model over the heterosexual grid (4 eras × 11 strategies × 2 act profiles × 3 partner counts). It does not handle site-specific prevalence or multi-act profiles, so it skips the `msm` scenarios. Its pathogen list is fixed at the original eight, so it leaves out `hpv_other`. The full model is `lib/safer` in the parent repo. |
| `scripts/reference_output.csv` | Output of the reference run: medians, 5th/95th percentiles and per-pathogen risks, with `native` and `anachronistic` flags. |

## Strategies: each decade's ideal

Each ideal runs at two adherence levels, `<name>_perfect` and `<name>_realistic` (see "Adherence" below).

| Strategy | Native era | Condoms (vaginal/anal) | Testing | Vaccines | PrEP | DoxyPEP |
|---|---|---|---|---|---|---|
| `none` | reference in every era | – | – | age-cohort coverage | – | – |
| `ideal_1996` | 1996 | yes | – | – | – | – |
| `ideal_2006` | 2006 | yes | yearly | HBV | – | – |
| `ideal_2016` | 2016 | yes | yearly | HBV + HPV | – | – |
| `ideal_2026_biomedical` | 2026 | – | quarterly, trichomoniasis asked for every time | HBV + HPV | oral | yes |
| `ideal_2026_biomedical_condoms` | 2026 | yes | quarterly, trichomoniasis asked for every time | HBV + HPV | oral | yes |
| `ideal_msm_1996` | 1996 (msm) | yes | – | HBV | – | – |
| `ideal_msm_2006` | 2006 (msm) | yes | every 6 months | HBV | – | – |
| `ideal_msm_2016` | 2016 (msm) | yes | quarterly | HBV + HPV | oral | – |
| `ideal_wsw_1996` | 1996 (wsw) | – | – | – | – | – |
| `ideal_wsw_2006` | 2006 (wsw) | – | yearly | HBV | – | – |
| `ideal_wsw_2016` | 2016 (wsw) | – | yearly | HBV + HPV | – | – |

The `ideal_1996`/`2006`/`2016` strategies are the norms for the `msw` and `wsm` pools (`pools: [msw, wsm]`). The `ideal_msm_*` strategies are the norms for `msm` and follow MSM guidance of each era:
- HBV vaccine for MSM recommended since 1982 (ACIP)
- CDC 2006: STI screening every 3–6 months for MSM with multiple or anonymous partners
- 2014 PrEP guideline: quarterly testing on PrEP

The `ideal_wsw_*` strategies (v0.21) are the norms for `wsw`: the heterosexual ideals without condoms. Dental dams, gloves and condoms on shared toys were promoted to women who have sex with women from the 1990s, but surveys find few used them (Marrazzo 2005, Schick 2012), so no ideal includes them (the project owner's decision). Every ideal still includes a sexual-health conversation.

`ideal_2026_biomedical` is shared by all pools; `ideal_2026_biomedical_condoms` by `msw`, `wsm` and `msm`, since condoms play no part in sex between women.

Notes on the strategy table:

- **Adherence** (v0.10). *Perfect*: a condom on every vaginal and anal act, with the failures of ordinary use (about 9% of uses leave the partner exposed, `condom_effectiveness`); PrEP at `prep_efficacy_oral_high_adherence`. *Realistic*: `condom_use_prob_realistic` (era-specific; separate `msm` anal rows; survey values lowered by about 16% for over-reporting since v0.34) times effectiveness; PrEP at `prep_efficacy_oral_typical` (trial intention-to-treat). Condoms are never used for oral sex. DoxyPEP efficacy and the testing schedule are identical at both levels for now.
- **Baseline vaccination**: `none` uses `vaccination_coverage` × efficacy, the protection a 25-year-old of that era had from infant HBV and adolescent HPV programmes without choosing a strategy (near zero before 2016).
- **Vaccines** = whatever was licensed for that host in that era. HBV is available in all eras. HPV becomes available in 2006 (women ≤26, 4-valent), 2016 (9-valent, both sexes) and 2026 (9-valent to age 45). See the HPV section below.
- **2016 and PrEP.** Oral PrEP existed in 2016 (approved 2012) but was not yet the norm outside MSM, so it is left out of `ideal_2016`.
- **Primary comparison:** each strategy in its native era and pool (`native == True`).
- **Cross grid:** every strategy in every era and pool. This separates the strategy effect from the partner-pool effect. Components used before they existed are flagged in `anachronistic`.

## Acts, profiles and partner pools

| Concept | Where | What it is |
|---|---|---|
| `act` | `parameters.csv` | The act and the exposed person's role. Vocabulary: `vaginal_receptive`, `vaginal_insertive`, `anal_receptive`, `anal_insertive`, `fellatio_giving` (your mouth, partner's penis), `fellatio_receiving`, `cunnilingus_giving`, `cunnilingus_receiving`, and between women (v0.21) `digital_genital` (partner's fingers), `genital_genital` (vulva to vulva) and `toy_shared` (a toy used in the partner's vagina, then yours). One row can list several acts separated by `;`. |
| act profile | `strategies.yaml` | What happens in a partnership: a main act on every encounter, plus optional groups (e.g. oral, anal), each present with some probability and occurring on a fraction of encounters. `main` may also map several acts to their share of encounters (`versatile_anal`: half receptive, half insertive). Current profiles: `receptive_vaginal`, `insertive_vaginal`, `receptive_anal`, `insertive_anal`, `versatile_anal`, `wsw` (fingers on most encounters; oral sex, vulva-to-vulva contact and shared toys as groups). |
| `population` | `parameters.csv` | Partner pool for prevalence and behavior rows: `msw`, `wsm`, `msm`, `wsw`. This is the only population label in the model. |
| subgroup pool | `strategies.yaml` (`subgroup_pools`) | A pool that is a subgroup of another (v0.21: `wsw` of `wsm`). Its prevalence is the parent's times `subgroup_prevalence_ratio`, from surveys comparing women with and without female partners; the parameters listed under `inherits` come from the parent, and the pool may not have rows of its own for them. |
| `host` | `parameters.csv` | Anatomy of the exposed person (`f` = vagina/cervix, `m` = penis). Used only where biology depends on it: sequelae/QALYs (e.g. PID), clearance, symptoms, and vaccine licensure. Implied by the profile's acts. |
| exposure site | `strategies.yaml` | Your cervicovaginal, urethral, rectal or pharyngeal site. DoxyPEP efficacy is applied per site, because the trial evidence is site-specific. |
| partner source site | `strategies.yaml` (`partner_source_sites`) | The *partner's* site an act exposes you to. For example, `anal_receptive` and `fellatio_giving` draw on the partner's urethra; `anal_insertive` on their rectum; `fellatio_receiving` on their pharynx. Site-specific `prevalence` rows are keyed by the list of acts that draw on that site. |

The scenario grid pairs a profile with a partner pool (`receptive_vaginal` × `msw`, `insertive_vaginal` × `wsm`, `receptive_anal`/`insertive_anal`/`versatile_anal` × `msm`, and `wsw` × `wsw`).

Per-act values were measured in particular populations (heterosexual couples, MSM cohorts). What transfers is the act and role; each row's note says where the number came from.

## Model

### Acquisition (Bernoulli process)

```
pi_k      = prevalence_k(era, partner pool) × undiagnosed_fraction_k(era, partner pool)
            (syphilis, v0.22: syphilis_diagnosis_rate_per_100k / 1e5 × syphilis_infections_per_diagnosis
                              × expected untreated time when symptoms bring people to care)
a_k,act   = per_act_k(act) × (1 − u_group · condom_effectiveness_k(act))
            × (1 − PrEP_eff_k)                     [HIV; HBV for oral PrEP since v0.25, the reference model: HIV only]
            × (1 − vaccine_eff_k)                  [HBV, HPV; the full model applies vaccines per person instead]
            × undiagnosed_infectivity_multiplier   [HIV >1: acute-infection enrichment; HSV-2 <1: no recognized outbreaks]
escape_site(n) = Π_{acts at site} (1 − r_act · a_k,act)^n     r_act = share of the n encounters that include the act
P_site    = 1 − escape_site(n)
P_k       = pi_k × [1 − Π_sites (1 − (1 − doxyPEP_eff_k,site) × P_site)]
annual_k  = 1 − (1 − P_k)^N ;  expected infections = N × P_k
```

PrEP efficacy is looked up per act, so anal exposure can use the MSM drug-level estimate.

**PrEP and hepatitis B (v0.25).** Oral PrEP (emtricitabine with tenofovir disoproxil or alafenamide) is active against HBV, and in an MSM PrEP cohort and HIV treatment cohorts far fewer people taking tenofovir acquired it. Every `prep_efficacy_*` parameter therefore has an `hbv` row: oral PrEP 0.88 (0.60–0.98) at high adherence, trial-typical adherence scaled down as for HIV, and lenacapavir 0 (no HBV activity). It acts per act, like the HIV rows, on top of per-person vaccine protection. `Options(prep_hbv=False)` turns it off.

**Site-specific prevalence (v0.5).** When a pool has act-keyed `prevalence` rows for a pathogen (currently chlamydia, gonorrhea and HPV in `msm`), each partner source site *j* is infected independently with probability `pi_k,j`. Only acts that draw on an infected site can transmit:

```
P_k = Σ over infected-site states S ≠ ∅ of  P(S) × [1 − Π_sites (1 − (1 − doxyPEP) × P_site | S)]
```

In this formula, `P_site | S` counts only acts whose source site is in S. Pools without act-keyed rows use the single-infection formula above, which this reduces to when there is one any-site "source".

Acts per partnership follow the act profile; the model averages over which optional act groups a partnership includes.

### Testing → time untreated

In an individual-risk model, testing does not change acquisition. It changes how long a curable infection (chlamydia, gonorrhea, syphilis, trichomoniasis) goes untreated:

```
days = min( natural clearance ~ Exp(untreated_duration),
            care if symptomatic (p_symptomatic → days_to_treatment),
            detection at the next screen: U(0, interval) + interval × (missed screens, via test sensitivity) )
```

Test sensitivity varies by era: culture/EIA in 1996, NAAT from 2006. Trichomoniasis moves from wet mount to NAAT by 2016.

**Only some routine tests look for trichomoniasis (v0.44).** `trich_test_share` is the share of people who test whose routine tests include it: 34% of women (22–50%) and 22% of men (10–35%) in 2026, from US insurance claims for screening tests in 2023 (Baron 2026); about 20% of women and 2% of men in 1996 and 2006 (women: 15 STD clinics in 2010–11, Meites 2013; men: assumed); 2016 in between. It is a fixed trait: those people have it on every routine test and everyone else on none, because the claims study finds that the clinician decides. Someone whose panel leaves it out finds a trichomoniasis infection only through symptoms, unless their strategy sets `trich_test_interval_days` (how often they ask for the test). The two 2026 ideals set it to their 90-day testing interval (v0.45, the project owner's decision: someone who cares about trichomoniasis gets tested for it), so every one of their tests looks for it; the earlier ideals' routine tests get the population's share. `reference_model.py` draws the trait once per draw.

Natural history and test sensitivity are keyed by exposure site (v0.9): the full model weights each infection's untreated days by the share of expected site infections (rectal and pharyngeal infections are mostly asymptomatic and, before NAAT, poorly detected); `reference_model.py` uses the host's genital site for every infection. The share symptomatic is also keyed by pool where a pool has its own row (v0.23: urethral chlamydia among MSM). So is the untreated duration (v0.30: urethral chlamydia among MSM takes the value measured among MSM at the rectum). Rows taken from clinic data give the symptomatic share of *diagnoses*; the dataset converts that to a share of new infections, because symptomless infections are diagnosed only if a screen finds them before they clear (`_incident_symptomatic` in `build_dataset.py`). Partner notification is ignored, and HIV testing has no modelled effect on acquisition.

### Outputs (per scenario)

- `p_any`: probability of at least one infection in the year.
- `p_any_ex_hpv`: the same, excluding HPV (both `hpv9v` and `hpv_other`). The reference model reports this one.
- `p_any_ex_hpv_trich`: the same, excluding trichomoniasis as well. It is the notebooks' main count of infections, with HPV (`p_hpv`) and trichomoniasis (`p_trich`) reported beside it: both are common, mostly without symptoms and seldom looked for. `qaly` and `untreated_days` still count them (HPV has no untreated days).
- `qaly`: expected discounted lifetime QALYs lost from the year's infections.
- `untreated_days`: expected days per year spent with an untreated curable STI. This is where testing shows up.
- Per-pathogen annual risk for each STI.

QALYs per infection (Li et al. 2023 and others) reflect typical US care. They do **not** yet scale with `untreated_days`. Doing so would credit testing in burden terms; that is a reasonable next step, but it is conjecture.

## HPV types

- `hpv9v`: the nine types in the 9-valent vaccine (6, 11, 16, 18, 31, 33, 45, 52, 58). They cause about 92% of HPV-attributable cancers in the US and nearly all genital warts.
- `hpv_other`: the other high-risk types detected by clinical HPV tests (35, 39, 51, 56, 59, 66, 68). No vaccine covers them. They cause about 11% of HPV-attributable cervical cancers, roughly a quarter of high-grade cervical precancers, and a few percent of other HPV cancers. Prevalence is held constant across eras with one row per pool (one shared draw). Per-act transmission and condom effectiveness copy the `hpv9v` values; QALYs per infection are derived (about 15% of a 9v-type infection for women).
- Low-risk non-vaccine types are not modelled.

## HPV vaccine handling

The vaccine acts on `hpv9v` only. The reference model applies it per act, with a prior-exposure discount. The licensed age band does **not** gate the vaccine:

```
VE_eff = efficacy_naive × type_coverage(era) × (1 − prior_exposure_fraction(age at vaccination))
```

- `hpv_vaccine_efficacy_naive`: per-protocol efficacy in type-naive recipients, about 89% for women 24–45 (FUTURE III) and about 97–98% at younger ages.
- `hpv_vaccine_type_coverage`: 0 in 1996, about 0.5 in 2006 (4-valent), 1.0 from 2016 (9-valent).
- `hpv_prior_exposure_fraction_{le18,19_26,27_45}`: the share of 9v-type risk already acquired before vaccination. This is conjecture (grade X).
- `hpv_vaccine_licensed_max_age` only sets the `hpv_off_label` flag.
- `hpv_vaccine_available_to_host`: 0 for men in 2006, and for everyone in 1996. Unavailable means no protection, even in cross-grid runs.
- `focal_age_at_hpv_vaccination` is a scenario input (default 25).

The full model (`lib/safer`) instead applies vaccine efficacy **per person** and counts only **new** vaccine-type infections, so by default it drops the prior-exposure factor. Both reference treatments are available there as options.

## Assumptions (set by the project, not by the evidence)

1. **No sex with a partner known to be positive, and disclosure is accurate,** in every strategy except the no-prevention baseline. The partner pool is therefore only *undiagnosed* infections. The baseline also includes diagnosed HSV-2 and HBV partners. HIV is always disclosed, and nobody has sex while symptomatic.
   - For HIV, this means viral suppression mostly drops out. What matters is the undiagnosed fraction (≈33% → 21% → 14.5% → 13%) and the acute-infection enrichment among undiagnosed partners (`undiagnosed_infectivity_multiplier`).
2. **Population parameters are constant.**
3. **Interventions combine multiplicatively and independently.** This is unverified.
4. **DoxyPEP at the cervicovaginal site is extrapolated.**
   - Urethral, rectal and pharyngeal sites use MSM/TGW trial efficacy directly.
   - Cervicovaginal exposure: the only trial in cis women (dPEP Kenya) was null overall, with drug detected in just 29% of hair samples. The prior assumes an adherent user and is wide, with a lower bound of 0.
5. **2026 partner-pool values are partly carried forward or extrapolated** from the most recent surveys (2015–2018 for chlamydia, gonorrhea, trichomoniasis, HSV-2 and HIV prevalence). The 2016 values are therefore better grounded than the 2026 ones.

## Evidence quality

| Grade | Meaning | Rows |
|---|---|---|
| A | RCT, national probability survey, regulatory fact | 46 |
| B | Surveillance, large cohort, meta-analysis, good model fit | 95 |
| C | Weak, old, single-site, derived or extrapolated | 166 |
| X | Our conjecture or a scenario choice | 190 |

The `basis` column says how each value was obtained:

| Basis | Meaning | Rows |
|---|---|---|
| measured | Taken directly from a source, possibly with a range we set | 113 |
| derived | Computed from sourced numbers (the arithmetic is in the note) | 128 |
| extrapolated | Carried to another era, act, site or population than the source measured. The note says from what | 102 |
| assumed | No usable source; our judgment (the note says why) | 113 |
| scenario | Project choices (age at vaccination, HIV disclosure, suppressed HIV not transmitted) | 3 |
| definitional | Regulatory or structural facts (licensure dates, no drug activity, treated infections, undiagnosed fraction of curable STIs) | 38 |

- Every derived, extrapolated and assumed row has an explanatory note. `reference_model.py` fails validation if one doesn't.
- 45 rows carry a source ID ending in `+`. These figures came from the earlier research report, or (v0.21, the WSW rows) from an abstract, and were not checked against the full text; verify them before publishing.
- There are no remaining placeholders. HPV and HBV QALYs are now derived (see their notes).

## Biggest gaps

1. **Per-act transmission for HBV and syphilis, and for HPV in oral sex.** These are essentially guesses. HPV in vaginal sex left this list in v0.39: it is derived (grade C) from how often young couples in one Montreal cohort shared a type, about 1.6% per act (0.3–4.5%) where the guess had been 20%. HPV in anal sex left it in v0.40: about 22% per act for the receptive partner (10–55%) and 1.1% for the insertive one (0.2–3.4%), derived (grade C) from per-partner estimates in one Melbourne cohort of teenage men, which rest on a prevalence among partners borrowed from another study and on this model's encounters per partner. The value for oral sex is still an assumed quarter of the vaginal one. Syphilis is observed only per partnership (about 60%); its per-act value depends on how many encounters the traced partnerships had, which no study recorded. Trichomoniasis left this list in v0.35: it is now derived (grade C) from the share of infected people's ongoing partners who were infected in two studies, but through this model's own steady state and with the same dependence on an assumed number of encounters. HBV per-act values are extrapolated from one fitted model plus reasoning about chronic carriers. Gonorrhea's per-act values rest on 1970s partner studies and model fits. Chlamydia's left the guess list in v0.52 without leaving this one: it is derived (grade C) from Althaus 2015's maximum-likelihood per-act probability for Natsal-2, about 4.6% once the protected acts it includes are taken out, fitted with the same counted act rate as this dataset's 86 encounters a year in an established partnership. **Nothing has ever measured a per-act probability for chlamydia**: every published figure is per partnership or a parameter fitted inside a model. The value was cut by a factor of about 2.2 after the scenario model's test on studies of couples found the old one about twice too high inside a couple, and the anal and between-women rows still carry the old value and are now assumptions of their own (the parent repo's `docs/scenario_tests.md`).
2. **Encounters per new partnership.** Measured since v0.36 for heterosexual people, from NSFG (see 10 below), and used by the network calculation. The simple calculation still assumes a lognormal with median 3 for every pool; the survey agrees with that median at about five new partners a year and finds a much longer tail. Nothing measures it for WSW.
3. **QALYs per infection are fixed.** They don't respond to time untreated. HPV and HBV values are derived (grade C), not directly estimated.
4. **The 1996 partner pool** (no NHANES STI testing before 1999–2001) and **the 2026 partner pool** (no national STI surveys retrieved after 2018).
5. **HIV and syphilis prevalence in the `msw` pool.** National male figures include MSM, so these values are derived. Gonorrhea prevalence is by sex for 2016 and 2026 (v0.22), from CDC's modelled estimates; the last national survey ended in 2008, and the earlier eras use its both-sexes figure. Chlamydia prevalence is still one figure for both sexes (CDC: 2.4% of women, 1.9% of men).
6. **The `msm` pool.**
   - Chlamydia and gonorrhea site prevalence rests on one community-venue survey (NHBS 2017, 5 cities). That survey did not test urethral sites; since v0.22 urethral prevalence lies between two measurements from other populations (Health in Men's first test, and men without symptoms screened in San Francisco; grade C). Earlier eras are scaled from 2016.
   - Syphilis (v0.22) is the share of NHBS men who reported a diagnosis in the past year (2008 and 2014), with an assumed 1.0 infections per reported diagnosis. Self-report can err either way, and the 1996 and 2026 values are extrapolated.
   - Anal 9v-HPV prevalence is measured in one two-city sample of men aged 18–26 (Meites 2016); anal non-vaccine high-risk HPV and chronic HBV prevalence are assumed.
   - 1996 HIV and syphilis values are extrapolated: from the 1997–98 Urban Men's Health Study, and from CDC's estimate that MSM had near-zero syphilis cases in 1998.
   - The pool is MSM in general, not specifically men seeking new partners.
7. **Oral-route transmission.**
8. **Trichomoniasis.** How long it lasts untreated is derived since v0.32 from a few small cohorts (37 infections in US adolescents, 69 in Colombian women, 67 untreated men), most of them clinic patients. The share with symptoms comes from a model fitted to treated cases, and no condom estimate is for trichomoniasis alone. Transmission per act is derived since v0.35 from concordance within couples (Sena 2007, Bochner 2017) and rests on the men's untreated duration and on how often those couples had sex, so it inherits the uncertainty in both; the two studies' implied values differ about threefold. How often a routine test looks for it (v0.44) is measured for 2023 only, in privately insured people, by a study a test maker paid for; the earlier decades are extrapolated from one survey of STD clinics for women and assumed for men.
9. **Non-vaccine high-risk HPV.** Type-specific US prevalence was not retrieved; partner prevalence is derived from the union of disease-associated types minus 9v types. The split of CIN1 and CIN2/3 by type, and of incident infections between 9v and other types, are approximate.

10. **Network model inputs** (v0.13).
   - Behaviour by activity class (who screens, who is in quarterly care, who uses doxyPEP) is mostly assumed.
   - The exposure elasticity is a fitted, cross-sectional pattern with no mechanism behind it: one value for MSM (from PrEPX) and one for heterosexual people (from three surveys' chlamydia ratios), the second also used for WSW (v0.28; the second refitted in v0.31). Refitted again in v0.36 (0.53, two surveys) and in v0.43 with Natsal-2 added (0.59; the three surveys alone prefer 0.45, 0.62 and 0.72). From v0.32 to v0.35 it was not applied to HSV-2, HIV and hepatitis B; since v0.36 it is, because with the survey's encounters herpes by lifetime partners asks for the same value as chlamydia.
   - Movement between activity classes (heterosexual people and WSW): the rate, about once every two years (0.3–0.8 a year), is derived since v0.31 from one birth cohort of young New Zealanders (Humblet 2003), over ages at which sexual behaviour changes most. It trades off against the heterosexual exposure elasticity: the surveys fit about equally well with less movement and a lower exponent. MSM have none: the one study found (Romero-Severson 2015, not a source) has men changing their level of activity about every two years, and it would not change the MSM gradient data, which are incidence against a partner count for the same period.
   - Like-with-like mixing has no data.
   - Heterosexual surveys stop at "five or more" partners, and there is no validation target for heterosexual people with many partners. The two heterosexual incidence cohorts (v0.29: Walker 2012, Aghaizu 2014) are young women, give chlamydia only, and sort people by new partners in three or twelve months (none, one, two or more), with 47 and 42 incident infections.
   - ARTnet is an online convenience sample and reports quartiles and a mean, not the upper tail.
   - Five of the thirteen validation cohorts and surveys are Australian or British. Health in Men is compared with a model calibrated to its own baseline prevalence (v0.22); for the surveys from another period or country the test is the ratio between partner bands, not the level.
   - Health in Men is the cohort the model still misses: urethral chlamydia at 0.41–0.61 of observed and two of five rectal gonorrhea bands under half. Its own prevalence and incidence imply that urethral chlamydia lasts at most six weeks; most of its diagnoses were reported by the men between study visits, and the model has no route to diagnosis except symptoms and the scheduled test. Whether those reports were checked against clinic records is not stated in any paper found. The paper gives no interval for each partner band's rate; since v0.37 they are derived from its hazard ratios (`poisson_interval` in `build_dataset.py`).
   - Urethral chlamydia among MSM has one direct measurement of its duration, from nine infections (Liu 2026: about 0.09 years by a loose definition, about 0.23 once scaled to ExGen's), too few to replace the value used. Since v0.30 it takes the value measured among MSM at the rectum (0.36 years), in place of the one for men in general (1.0 year); the choice was made after seeing the misfit in PrEPX and Health in Men.
   - The share of infections with symptoms (v0.23) is derived from the symptomatic share of clinic diagnoses in one city (Kent 2005), with an assumed screening interval for clinic attendees; the MSM value for urethral chlamydia (0.44) is nearly three times the general-population one.
   - Swab coverage of routine tests (v0.23) has one measurement, an internet survey of 2017; the 2006 and 2026 values are assumed. It applies to MSM only. With it the model reproduces self-reported diagnoses in NHBS and gives men who test more rectal and throat infection than men who do not, where NHBS 2017 found slightly less: who tests, by partner count, is assumed.
   - Lasting infections (v0.19): the years an infection stays in prevalence are ratios of national prevalence and incidence estimates, and for HSV-2 the incidence estimate is itself modelled from the same survey. The share of diagnosed HIV that is unsuppressed in 1996 and 2006 is assumed, as is who tested among MSM in 1996 (v0.33, when the network model was first solved for 1996). HIV among heterosexual people and hepatitis B everywhere are not solved: every type gets the survey prevalence. Population vaccine protection is averaged over birth cohorts from rows that describe a 25-year-old.
   - HIV and HSV-2 among MSM have one cohort by number of partners (EXPLORE, v0.31), and HSV-2 among heterosexual people one survey by *lifetime* partners (NHANES 2005–08), which the model can only be compared with by assuming 15 years of sex. Hepatitis B has none; HPV has one prevalence gradient (Natsal-3).
   - Condoms (v0.34): one per-use failure rate, 9% (3.5–24%), serves every infection but HSV-2. It is measured as semen exposure and as reported problems, not as infection; syphilis and HPV also spread from skin a condom does not cover. How far reported condom use is overstated is measured in women only, and how much of misreporters' sex was unprotected is assumed; both are applied to everyone, MSM included.
   - Encounters per new partner and ongoing partners (v0.28). MSM ongoing partners by activity class are derived from published ARTnet tables with an assumed spread of one-time rates, not from the microdata; act rates in ongoing partnerships count anal sex only, and how often oral sex happens in each kind of partnership was not found.
   - New and established partners among heterosexual people (v0.36, NSFG 2006–2019). The survey asks for dates with the three most recent partners only, codes men's partner counts at seven or more, and gives sex in the last four weeks without saying with whom. The number of encounters with each new partner is therefore worked out from how long partnerships last and how often people have sex at each stage, and is extrapolated beyond six new partners a year. How unequal partnerships are (log-sd 1.7, 1.3–2.0) is the weakest part: men and women disagree on how many were one-time. All of it is applied unchanged to every era and, by assumption, to WSW. The new partners of people with ten or more partners are still assumed.
   - People who are dating have no established partner in the model as used (v0.36). The survey finds one for about 30% of them; `NetOptions(overlap=True)` adds it.
   - A partner known to have herpes or HIV (v0.47, scenario model). Suppressive therapy for herpes rests on one trial, in heterosexual couples. Suppressed HIV is not transmitted: the row is 0 for everyone, by the project owner's decision (v0.48), and the studies behind it saw no infection. The share of people on HIV treatment who are suppressed is provisional: CDC's figures for 2024 give 62% to 92%, depending on who is counted as on treatment and how a missing test is counted.

11. **Women who have sex with women** (v0.21).
   - No per-act transmission value has been measured for fingers, vulva-to-vulva contact or a shared toy. Every one of the 27 rows is the receptive vaginal value times an assumed factor (grade X).
   - How often each act happens per partnership and per encounter is assumed; the lifetime figures (Schick 2012) and the sharing of toys (Marrazzo 2005) were read from abstracts.
   - Prevalence ratios to women with male partners only are measured for HPV (Reiter 2017) and chlamydia (Paris 2025, Singh 2011), derived for syphilis (Gore 2026 with Xu 2010), and assumed for gonorrhea, trichomoniasis, HSV-2, HIV and hepatitis B. The surveys include women who also have male partners, and so do the ratios.
   - The network model's WSW activity classes (female partners a year) are assumed; no US distribution was found. Many women in the system also have male partners, who are outside it, so the bacterial infections, HIV and hepatitis B are imported there.
   - Full texts still to read: Xu 2010 (HSV-2 by partner sex, NHANES), Bailey 2003, Marrazzo 2005, Singh 2011, Schick 2012, Muzny 2012, Marrazzo 2001, Norman 1996, Branstetter 2017.

## Open after the v0.17 review

v0.18 applied the review's five main corrections. These smaller ones are still open; none moved a headline number in a trial run:

- `screening_class_or`: mode 1.7 → about 1.6 (Woodhall 2015's crude odds ratios give 1.5–1.65 per class step).
- HSV-2 prevalence in men, 1996: 17% (derived) → the measured 17.8% (Fleming 1997).
- QALYs per HSV-2 infection: upper bound 0.08 → 0.09 (You 2023's HSV-2-specific interval).
- QALYs per syphilis infection for MSM: 0.06 (Lee 2022) instead of the all-population 0.09. Needs a pool-keyed row.
- Condom effectiveness against HIV for insertive anal sex: 62.9% (46.3–74.3%) against 72.3% for receptive (Smith 2015). Now one row at 0.72.
- Non-vaccine high-risk anal HPV prevalence in MSM (assumed 22%) is consistent with Meites 2016 under independence (about 24%), but type-specific data would replace the assumption.
- Condom use among last anal encounters is by partner type only in the 2008 NHBS report; the 2014 and 2023 values are for any partner, and all three stand in for per-act use with new partners.

## Regenerating

```bash
python3 scripts/fetch_sources.py     # identifiers and open full texts for new sources -> data/source_links.csv, cache/, mirror/
python3 scripts/build_dataset.py     # writes data/parameters.csv, data/sources.csv, data/validation_targets.csv
python3 scripts/reference_model.py   # validates and runs the reference grid
```

Requires `numpy`, `scipy` and `pyyaml`; `fetch_sources.py` uses only the standard library, plus `pypdf` to extract PDF text.
