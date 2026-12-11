# Safer — STI risk parameter dataset (v0.18)

This is the parameter dataset for a Monte Carlo / Bayesian model of **one person's annual STI risk**. It compares the "responsible" safer-sex practice of four decades (1996, 2006, 2016, 2026), each evaluated against its own decade's partner pool.

For that model, population parameters are held fixed. Since v0.13 the dataset also feeds a second model, the **network model** (`network.ipynb` in the parent repo), which asks how risk depends on how many partners someone has and who they are. Its inputs are the `network` group, `data/network.yaml` and `data/validation_targets.csv`.

Transmission is modeled from **acts and roles only** (receptive/insertive vaginal, receptive/insertive anal, giving/receiving fellatio and cunnilingus), with no sex or orientation. A population label enters in one place: the **partner pool**, which sets partner prevalence. Current scope: US partner pools of men who have sex with women (`msw`), women who have sex with men (`wsm`) and men who have sex with men (`msm`).

**v0.18** applies the five value corrections that the v0.17 review found (the project owner's decision), each with the best source located:
- **MSM realistic condom use** now comes from CDC's National HIV Behavioral Surveillance reports, which give condom use among most-recent encounters that included anal sex: 58% with casual partners in 2008, 44% in 2014 and 20% in 2023 (HIV-negative men). The rows are 0.58 (2006), 0.45 (2016) and 0.20 (2026; it was an assumed 0.40), with 0.65 assumed for 1996. The old values (0.65, 0.55) were 1 − "condomless anal sex at last sex", a share of all men, a quarter of whose last encounters included no anal sex.
- **Condom effectiveness against gonorrhea and chlamydia** is on the risk-ratio scale the model uses: gonorrhea 0.44 (Warner 2004's adjusted odds ratio converted at its 43% baseline), chlamydia 0.50 (between that and Niccolai 2005's crude 0.61 for chlamydia alone). Both were 0.58, which is 1 − Warner's odds ratio.
- **HSV-2 per act** spans the two measurements, which differ about 30-fold: a lognormal with Wald 2001 (8.9 per 10,000 acts, male to female) at the 2.5th percentile and Magaret 2016 (28.5 per 1,000) at the 97.5th, median 5 per 1,000. The female-to-male row is built the same way (median 5 per 10,000), and the two anal rows keep their earlier ratios to the vaginal rows. The medians are about 3–6 times the old modes.
- **MSM partners' anal 9-valent-type HPV prevalence**: the measured 45.7% (Meites 2016), was an assumed 30%. The 2026 row keeps its ×0.8 for vaccination (36.6%).
- **Gonorrhea per act, male to female**: range 0.21–0.79 (the binomial interval for Platt 1983's 6 of 12), was 0.4–0.73. Mode unchanged at 0.5.
- New sources: `nhbs_msm_2008` (MMWR Surveill Summ 60(14)), `nhbs_msm_2014` and `nhbs_msm_2023` (HIV Surveillance Special Reports 15 and 37; mirrored, the 2023 one as the text of its Table 6 because the report is a 27 MB file) and `niccolai2005` (checked against its abstract only).

**v0.17** is a review of every cited figure against the full texts collected in v0.15–v0.16. It changes grades, `basis` labels, citations and notes; **no sampled value changes**, so model results are the same as v0.16. The review also found inputs whose values should change; v0.18 applies the five that matter, and the smaller ones are listed under "Open after the v0.17 review" below.
- **Verified, `+` removed**: Wald 2001, Fleming 1997, Magaret 2016, Winer 2006, Kelley 2024, Luetkemeyer 2023, Joura 2015, Lunny 2015, Patel 2014 (acute-infection ratio), Burchell 2006, Goldstone 2011 and both American Men's Internet Survey papers.
- **Wrong attributions corrected**:
  - The share of people with HSV-2 who have never been diagnosed (87%) was cited to the NCHS data brief for 2015–16, which reports prevalence only. It is Fanfair 2013's figure for NHANES 2007–2010 (87.4%; 90.7% in 1988–94), so the 2016 row is now marked extrapolated.
  - `screening_class_or` quoted odds ratios that are not in the Sonnenberg 2013 paper it cited. Woodhall 2015 (also Natsal-3) has chlamydia testing by number of partners; its crude odds ratios give 1.5–1.65 per class step against the mode of 1.7.
  - `hpv_msm_sites` is Kahn 2019, a study of young MSM *with HIV* (now `kahn2019_hpv_msm_hiv`). `nhanes_nonvaccine_hpv` and `markowitz2022_hpv_ve` were the same paper (now `rosenblum2022_hpv`). `tuite2014_syph_cea` is Chesson 2016 (now `chesson2016_syph_cea`).
  - The 1996 STD surveillance report could not be found; the chlamydia clinic-positivity figure now comes from the 1997 report (`cdc_std_1997`, mirrored), and `cdc_std_1996` is gone.
- **Secondhand sources marked `+`** (primaries queued in the parent repo's `CLAUDE.md`): gonorrhea per-act values (Kirkcaldy 2019's review; the anal and oral values are a model calibration by Hui 2015, so their basis is now `derived`, not `measured`), symptomatic fractions (Chesson 2021's model inputs), QALYs per HIV infection (Farnham 2013 via Chesson 2016), chlamydia duration in women (Price 2013 via Lewis 2017), chronic hepatitis B prevalence and awareness (NHANES analyses via CDC's 2023 recommendation). `platt1983` (gonorrhea, male to female: 6 of 12 women infected after one exposure) and `fanfair2013` were checked against their PubMed abstracts only.
- **Grades**: HSV-2 per act, male to female (one study, 26 events) B → C; HPV condom effectiveness (82 university women) B → C; chlamydia and gonorrhea NAAT sensitivity B → C and `extrapolated` (Lunny 2015 measured self- against clinician-collected samples, not sensitivity against true infection); symptomatic fractions B → C; syphilis untreated duration and pre-NAAT trichomoniasis test sensitivity, which have no source, C → X. Oral PrEP efficacy for anal sex (iPrEx) is `measured`, not `extrapolated`.
- Notes now say what each study measured where that differs from what the model uses (Warner 2004's odds ratio and comparison group; Paz-Bailey 2016's denominator; Meites 2016's anal 9-valent-type prevalence of 45.7% against our assumed 30%).

**v0.16** goes back to primary sources. Sources that reported a study secondhand (a news item, an earlier research report, a summary) are replaced by the study itself, and each figure was checked against it:
- **Syphilis per-act transmission** was PERT(0.01, 0.15, 0.6), from an unsourced note that read the observed 9–64% *per partnership* as per act. It is now derived from the observed per-partnership probability, PERT(0.3, 0.6, 0.8) (Garnett 1997; Schober 1983; Stoltey 2015), converted to the per-act value that reproduces it over the model's encounters per new partner: PERT(0.087, 0.258, 0.479). Gray 2010's 1–2% per act is the same observation spread over an assumed 50–100 acts a year, so it is not used as a separate estimate. Mean per-act transmissibility rises about a third; the top of the range falls.
- Condom effectiveness for anal sex among MSM now cites Johnson 2018 itself (91%, 95% CI 69–101%, per partner), not aidsmap's report of it. Doxycycline mucosal levels cite Haaland 2024 (eBioMedicine), not a CROI abstract via aidsmap. QALYs per HBV infection cite Hoerger 2013. iPrEx OLE cites Grant 2014; the 96%/99% drug-level efficacy figures are Anderson 2012's. MSM hepatitis B prevalence cites the USPSTF 2020 statement (which gives 1.1–2.3% HBsAg for MSM, not "≥2%" as a summary had it); the doxyPEP ecological effect in women cites Menza 2026 (46.9% fewer cases than expected; checked against the PubMed abstract, as the full text is embargoed until March 2027); the 1996 gonorrhea and P&S syphilis rates cite CDC's Summary of Notifiable Diseases, 1996 (MMWR 45(53)), not the STD surveillance report's web page; HPV prevalence by lifetime partners is Rositch 2021 (Clin Infect Dis; id `rositch2021_hpv_ltsp`), previously mislabelled as a Lewis 2021 J Infect Dis paper; anal HPV in young MSM cites Meites 2016; MSM HSV-2 in Atlanta cites the Emory thesis that reports it. A duplicate entry for Torrone 2014 is merged.
- **Receptive anal chlamydia per act** cited a "5.8% anal fit in MSM" to an Althaus abstract that reports heterosexual couples only. With no anal estimate found, it is now extrapolated from penile-vaginal transmission (Althaus 2012): PERT(0.04, 0.10, 0.17), was (0.03, 0.06, 0.10).
- Web-only sources (no DOI, PMID or PMCID) are now **mirrored** in `mirror/`, which is committed, because web pages change or vanish. Sources with an identifier stay in the gitignored cache.

**v0.15** links every source to its full text. `sources.csv` gains `doi`, `pmid`, `pmcid` and `fulltext_url` columns, merged from the new `data/source_links.csv`. `scripts/fetch_sources.py` fills that file and downloads open full texts into a local cache, which is gitignored. No parameter values changed.

**v0.14** re-sources four untreated-duration rows. The network model ranked them among its most influential inputs, and its one failed unfitted check was the site split of MSM chlamydia.
- Urethral chlamydia in men keeps Lewis 2017's 2.84 years (slow-clearing infections; the ~7-day fast-clearing third is not counted as an infection, consistent with the per-act and QALY rows). It is now drawn as the paper estimates it: a Gamma-distributed clearance rate (new `inverse_gamma` dist: `mode` = median duration, `high` = 97.5th, `low` = 2.5th, checked for consistency). That reproduces the reported 0.87–18.79 years; the old lognormal put the 2.5th percentile at 0.43.
- Rectal gonorrhea: ExGen (Barbee 2022, weekly rectal swabs in 140 MSM), median 9 weeks, so an exponential mean of 0.25 years. This replaces an assumption of 0.5 years (grade X → B).
- Rectal and pharyngeal chlamydia: 0.3–1.0–2.0 years, spanning ExGen (median 13 weeks, heavily censored) and Chow 2016's prevalence/incidence ratios (1.6–1.8 years). This replaces an extrapolation from the female genital estimate (mode 1.35 years; grade X → C).
- Pharyngeal gonorrhea: ExGen's Kaplan–Meier median (16.3 weeks) converted to an exponential mean (0.45 years). Earlier versions used the median as the mean.

**v0.13** adds the inputs of the network model. Nothing the strategy model reads has changed.
- A `network` group of 41 rows:
  - `activity_share_<class>` and `new_partners_per_year_<class>`: who has how many partners. MSM classes are new partners a year, from ARTnet's one-time partner counts (quartiles 0 / 2 / 8, mean 8.5). Heterosexual classes are the NSFG categories of opposite-sex partners in the last 12 months (2006–08 and 2015–19), with an assumed number of *new* partners per class. The top class of each pool and the heterosexual new-partner counts are grade X.
  - `partner_exposure_elasticity` (γ, mode 0.28): exposure rises as (new partners)^γ. Fitted to the four PrEPX hazard ratios by number of casual anal partners; NHANES, Natsal-3 and Health in Men, which were not used, prefer 0.24–0.35. With γ = 1 the model's hazard ratio for the top PrEPX band is about 40 against an observed 2.47.
  - `mixing_assortativity` (ε): the share of partnerships formed within one's own activity class. Assumed, 0–0.7.
  - `screened_share`, `quarterly_share`, `doxypep_share_of_quarterly`, `screening_class_or`: how many people screen yearly, are in PrEP-style quarterly care, and use doxyPEP, and how steeply screening rises with activity (Natsal-3 testing odds). Mostly assumed.
  - `ongoing_encounters_per_year`: sex with an ongoing partner. Assumed.
- `data/network.yaml`: the network model's systems (MSM; heterosexual women and men), activity classes, behaviour types and validation cohorts.
- `data/validation_targets.csv`: 55 published results by number of partners, which the network model is compared with and (apart from the PrEPX hazard ratios) not fitted to. PrEPX incidence by site and hazard ratios by casual-partner band; Health in Men incidence by band; the DoxyPEP trial's standard-care arm; chlamydia prevalence by partners in NHANES 2007–2012 and Natsal-3.
- Eight new sources. Two (`amis2019`, `amis2017_extragenital`) were read from summaries only, so the rows citing them carry `+`.

**v0.12** marks how each condom-effectiveness row was measured, in its `units`: "per person" (consistent users vs non-users over whole partnerships: HIV, chlamydia, gonorrhea, syphilis, trichomoniasis, HPV, HBV) or "per act" (HSV-2). The full model converts per-person values to the per-act effectiveness that reproduces the measured reduction over its encounter distribution; applying them directly per act had understated condom protection against pathogens that saturate within a few acts (gonorrhea per-act effectiveness 0.55 becomes ~0.8). The reference model applies the rows per act.

**v0.11** added a `validation` group: observed incidence from cohorts (PrEPX, the DoxyPEP trial's standard-of-care arm, iPrEx and iPrEx OLE, the Herpevac control arm, the POPI chlamydia cohort, Kreisel 2021), read by the notebook's plausibility check (§12b) rather than by the model. `strategies.yaml` is now validated (strategy fields and modes, act profiles, site maps, scenarios), and `measured` rows must cite a source.

**v0.10** replaced the arbitrary "very good" (95%) condom use with an explicit **adherence** dimension, and corrects a set of inconsistent rows (review pass 2).
- Every decade ideal is written once in `strategies.yaml` and expanded at load time into `<name>_perfect` and `<name>_realistic`. Perfect = a condom on every vaginal and anal act (the consistent-use effectiveness rows then apply directly) and PrEP at high adherence; realistic = era- and pool-specific survey condom use (`condom_use_prob_realistic`, with new `msm` anal rows from NHBS) and PrEP at trial intention-to-treat efficacy (new `prep_efficacy_oral_typical` row for anal exposure, iPrEx). DoxyPEP and testing are the same at both levels until adherence data exist. `condom_use_prob_ideal` is gone.
- `ideal_2006` now includes the HBV vaccine (ACIP recommended it for adults with more than one partner); `ideal_1996` does not.
- The no-prevention baseline carries age-cohort vaccination (`vaccines: cohort`, new `vaccination_coverage` rows for a 25-year-old's infant HBV and adolescent HPV coverage by era and sex) instead of being unvaccinated.
- Syphilis prevalence = reported P&S rate × `syphilis_underascertainment` × `untreated_duration_years` (one shared duration draw), replacing `infectious_prevalence_factor`, which sampled the duration independently of the untreated-days duration.
- Corrections: `prevalence/hiv/2016,2026/msw` follow their cited scaling (~0.09%, ~0.08%); `hpv9v/2016/msw` is the measured 15.4% with pre-vaccine proxies at or above it; HSV-2 `msm` rows match their notes (2016 = 19.5%); the HSV-2 assay correction applies only to the NHANES-scale pools (`msw`, `wsm`); HPV per-act lower bounds widened to 1% (the cited couple rates imply ~0.5–1% per act, so this row is a top research priority); HBV per-act lower bounds reach the chronic-carrier anchor; `p_partnership_includes_oral` is discounted from person-year to per-partnership; `hpv_other` for `wsm` is anchored on a measured 9v value; HPV QALY notes reconciled; several `basis` labels corrected.

**v0.9** was a correctness release (review pass 1).
- Acts that occur on a fraction *r* of encounters now contribute per-encounter escape `1 − r·a`, not `(1 − a)^r`, in both models. The old form overstated gonorrhea and HPV risk from oral sex and from the versatile and anal act groups.
- `undiagnosed_fraction` for the curable STIs is 1.0: survey prevalence already counts only current, mostly asymptomatic infections, so the earlier 0.85–0.95 discount double-counted treatment.
- Natural history (`p_symptomatic`, `untreated_duration_years`) and `bacterial_test_sensitivity` are keyed by **exposure site** through the `act` column: urethral and cervicovaginal rows carry the genital values, and new rectal and pharyngeal rows (mostly asymptomatic; pharyngeal gonorrhea clears in ~16 weeks; extragenital tests were culture until NAAT) apply to anal-receptive and oral exposures. The full model weights each infection's untreated days by where it was acquired.
- No silent defaults: every parameter the model reads has an explicit row, and a test checks that every row is reachable. Removed unused rows (`hiv_test_window_days`, `condom_use_problem_rate`, `new_partners_per_year_*`).
- Lognormal rows must state the `low` implied by their median and 97.5th percentile (`acts_per_partnership` 0.45, male chlamydia duration 0.43).

**v0.8** refined HSV-2.
- `serology_specificity` and `serology_sensitivity` correct survey seroprevalence for assay error. NHANES uses a highly specific glycoprotein G-2 immunodot, so the correction mostly *raises* prevalence slightly for missed infections. The error is assigned to the never-diagnosed group.
- `undiagnosed_infectivity_multiplier` (~0.8) makes partners unaware of their HSV-2 less infectious per act than the recognized-herpes partners the per-act values come from (Tronstein 2011 shedding rates).

**v0.7** added known-positive partners to the no-prevention baseline. Every other strategy includes a sexual-health conversation, so partners who know their status are excluded. The baseline (`status_disclosure: false` in `strategies.yaml`) has none, so diagnosed HSV-2 and HBV partners are in its pool at `diagnosed_relative_transmission`. Diagnosed HIV is assumed always disclosed, and diagnosed curable infections are treated, so both stay at 0. Nobody has sex while symptomatic in any strategy.

**v0.6** added `hpv_other`: the high-risk HPV types not covered by any vaccine (35, 39, 51, 56, 59, 66, 68), as a separate pathogen with derived prevalence and QALYs. Low-risk non-vaccine types are omitted because their health burden is minimal (few warts, mostly CIN1). The dataset is now maintained in this repository; the version number increments with every data change.

**v0.5** added the `msm` pool, receptive/insertive/versatile anal profiles, MSM-specific decade ideals, site-specific partner prevalence (chlamydia, gonorrhea and HPV in `msm`), and route-specific condom and PrEP efficacy for anal sex.

## Files

| File | Contents |
|---|---|
| `data/parameters.csv` | 376 rows. One row per parameter × pathogen × era × partner pool × host × act. Each row has a distribution, quality grade, `basis`, source IDs and notes. |
| `data/sources.csv` | 154 sources: `source_id`, citation, canonical URL, and (v0.15) `doi`, `pmid`, `pmcid`, `fulltext_url` from `source_links.csv` |
| `data/source_links.csv` | Per source: identifiers, an open full-text URL (plus alternates), how it was found (`status`: open / web / none / no_url / manual) and when. Written by `fetch_sources.py`; hand edits are kept. |
| `data/strategies.yaml` | The decade-ideal strategies, what each era actually had available, and the scenario grid |
| `data/network.yaml` | Network model configuration: systems and sides, activity classes, behaviour types, validation cohorts (v0.13) |
| `data/validation_targets.csv` | 55 rows: cohort and survey results by number of partners, for the network model's validation (v0.13). Columns: `cohort, measure, pathogen, site, sex, partners_low, partners_high, recall_months, value, low, high, source, notes`. |
| `scripts/build_dataset.py` | Source of truth: regenerates the three CSVs. Edit values here, not in the CSVs. |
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
| `ideal_2026_biomedical` | 2026 | – | quarterly | HBV + HPV | oral | yes |
| `ideal_2026_biomedical_condoms` | 2026 | yes | quarterly | HBV + HPV | oral | yes |
| `ideal_msm_1996` | 1996 (msm) | yes | – | HBV | – | – |
| `ideal_msm_2006` | 2006 (msm) | yes | every 6 months | HBV | – | – |
| `ideal_msm_2016` | 2016 (msm) | yes | quarterly | HBV + HPV | oral | – |

The `ideal_1996`/`2006`/`2016` strategies are the norms for the `msw` and `wsm` pools (`pools: [msw, wsm]`). The `ideal_msm_*` strategies are the norms for `msm` and follow MSM guidance of each era:
- HBV vaccine for MSM recommended since 1982 (ACIP)
- CDC 2006: STI screening every 3–6 months for MSM with multiple or anonymous partners
- 2014 PrEP guideline: quarterly testing on PrEP

The 2026 strategies are shared by all pools.

Notes on the strategy table:

- **Adherence** (v0.10). *Perfect*: a condom on every vaginal and anal act, so the consistent-use effectiveness rows apply directly; PrEP at `prep_efficacy_oral_high_adherence`. *Realistic*: `condom_use_prob_realistic` (era-specific; separate `msm` anal rows) times effectiveness, the standard per-act approximation; PrEP at `prep_efficacy_oral_typical` (trial intention-to-treat). Condoms are never used for oral sex. DoxyPEP efficacy and the testing schedule are identical at both levels for now.
- **Baseline vaccination**: `none` uses `vaccination_coverage` × efficacy, the protection a 25-year-old of that era had from infant HBV and adolescent HPV programmes without choosing a strategy (near zero before 2016).
- **Vaccines** = whatever was licensed for that host in that era. HBV is available in all eras. HPV becomes available in 2006 (women ≤26, 4-valent), 2016 (9-valent, both sexes) and 2026 (9-valent to age 45). See the HPV section below.
- **2016 and PrEP.** Oral PrEP existed in 2016 (approved 2012) but was not yet the norm outside MSM, so it is left out of `ideal_2016`.
- **Primary comparison:** each strategy in its native era and pool (`native == True`).
- **Cross grid:** every strategy in every era and pool. This separates the strategy effect from the partner-pool effect. Components used before they existed are flagged in `anachronistic`.

## Acts, profiles and partner pools

| Concept | Where | What it is |
|---|---|---|
| `act` | `parameters.csv` | The act and the exposed person's role. Vocabulary: `vaginal_receptive`, `vaginal_insertive`, `anal_receptive`, `anal_insertive`, `fellatio_giving` (your mouth, partner's penis), `fellatio_receiving`, `cunnilingus_giving`, `cunnilingus_receiving`. One row can list several acts separated by `;`. |
| act profile | `strategies.yaml` | What happens in a partnership: a main act on every encounter, plus optional groups (e.g. oral, anal), each present with some probability and occurring on a fraction of encounters. `main` may also map several acts to their share of encounters (`versatile_anal`: half receptive, half insertive). Current profiles: `receptive_vaginal`, `insertive_vaginal`, `receptive_anal`, `insertive_anal`, `versatile_anal`. |
| `population` | `parameters.csv` | Partner pool for prevalence and behavior rows: `msw`, `wsm`, `msm`. This is the only population label in the model. |
| `host` | `parameters.csv` | Anatomy of the exposed person (`f` = vagina/cervix, `m` = penis). Used only where biology depends on it: sequelae/QALYs (e.g. PID), clearance, symptoms, and vaccine licensure. Implied by the profile's acts. |
| exposure site | `strategies.yaml` | Your cervicovaginal, urethral, rectal or pharyngeal site. DoxyPEP efficacy is applied per site, because the trial evidence is site-specific. |
| partner source site | `strategies.yaml` (`partner_source_sites`) | The *partner's* site an act exposes you to. For example, `anal_receptive` and `fellatio_giving` draw on the partner's urethra; `anal_insertive` on their rectum; `fellatio_receiving` on their pharynx. Site-specific `prevalence` rows are keyed by the list of acts that draw on that site. |

The scenario grid pairs a profile with a partner pool (`receptive_vaginal` × `msw`, `insertive_vaginal` × `wsm`, and `receptive_anal`/`insertive_anal`/`versatile_anal` × `msm`).

Per-act values were measured in particular populations (heterosexual couples, MSM cohorts). What transfers is the act and role; each row's note says where the number came from.

## Model

### Acquisition (Bernoulli process)

```
pi_k      = prevalence_k(era, partner pool) × undiagnosed_fraction_k(era, partner pool)
            (syphilis: ps_rate_per_100k / 1e5 × syphilis_underascertainment × untreated_duration_years)
a_k,act   = per_act_k(act) × (1 − u_group · condom_effectiveness_k(act))
            × (1 − PrEP_eff)                       [HIV only]
            × (1 − vaccine_eff_k)                  [HBV, HPV; the full model applies vaccines per person instead]
            × undiagnosed_infectivity_multiplier   [HIV >1: acute-infection enrichment; HSV-2 <1: no recognized outbreaks]
escape_site(n) = Π_{acts at site} (1 − r_act · a_k,act)^n     r_act = share of the n encounters that include the act
P_site    = 1 − escape_site(n)
P_k       = pi_k × [1 − Π_sites (1 − (1 − doxyPEP_eff_k,site) × P_site)]
annual_k  = 1 − (1 − P_k)^N ;  expected infections = N × P_k
```

PrEP efficacy is looked up per act, so anal exposure can use the MSM drug-level estimate.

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

Natural history and test sensitivity are keyed by exposure site (v0.9): the full model weights each infection's untreated days by the share of expected site infections (rectal and pharyngeal infections are mostly asymptomatic and, before NAAT, poorly detected); `reference_model.py` uses the host's genital site for every infection. Partner notification is ignored, and HIV testing has no modelled effect on acquisition.

### Outputs (per scenario)

- `p_any`: probability of at least one infection in the year.
- `p_any_ex_hpv`: the same, excluding HPV (both `hpv9v` and `hpv_other`). Report this alongside `p_any`, because HPV dominates the any-infection measure.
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
| A | RCT, national probability survey, regulatory fact | 45 |
| B | Surveillance, large cohort, meta-analysis, good model fit | 77 |
| C | Weak, old, single-site, derived or extrapolated | 113 |
| X | Our conjecture or a scenario choice | 141 |

The `basis` column says how each value was obtained:

| Basis | Meaning | Rows |
|---|---|---|
| measured | Taken directly from a source, possibly with a range we set | 118 |
| derived | Computed from sourced numbers (the arithmetic is in the note) | 55 |
| extrapolated | Carried to another era, act, site or population than the source measured. The note says from what | 88 |
| assumed | No usable source; our judgment (the note says why) | 76 |
| scenario | Project choices (age at vaccination, HIV disclosure) | 2 |
| definitional | Regulatory or structural facts (licensure dates, no drug activity, treated infections, undiagnosed fraction of curable STIs) | 37 |

- Every derived, extrapolated and assumed row has an explanatory note. `reference_model.py` fails validation if one doesn't.
- 46 rows carry a source ID ending in `+`. These figures came from the earlier research report and were not re-retrieved; verify them before publishing.
- There are no remaining placeholders. HPV and HBV QALYs are now derived (see their notes).

## Biggest gaps

1. **Per-act transmission for HPV, HBV, trichomoniasis and syphilis.** These are essentially guesses. Syphilis is observed only per partnership (about 60%); its per-act value depends on how many encounters the traced partnerships had, which no study recorded. HBV per-act values are extrapolated from one fitted model plus reasoning about chronic carriers. Gonorrhea and chlamydia per-act values rest on 1970s partner studies and model fits.
2. **Acts per new partnership.** Assumed lognormal, median 3.
3. **QALYs per infection are fixed.** They don't respond to time untreated. HPV and HBV values are derived (grade C), not directly estimated.
4. **The 1996 partner pool** (no NHANES STI testing before 1999–2001) and **the 2026 partner pool** (no national STI surveys retrieved after 2018).
5. **HIV and syphilis prevalence in the `msw` pool.** National male figures include MSM, so these values are derived.
6. **The `msm` pool.**
   - Chlamydia and gonorrhea site prevalence rests on one community-venue survey (NHBS 2017, 5 cities). That survey did not test urethral sites, so urethral prevalence is assumed (grade X). Earlier eras are scaled from 2016.
   - Anal 9v-HPV prevalence is measured in one two-city sample of men aged 18–26 (Meites 2016); anal non-vaccine high-risk HPV and chronic HBV prevalence are assumed.
   - 1996 HIV and syphilis values are extrapolated: from the 1997–98 Urban Men's Health Study, and from CDC's estimate that MSM had near-zero syphilis cases in 1998.
   - The pool is MSM in general, not specifically men seeking new partners.
7. **Oral-route transmission.**
8. **Non-vaccine high-risk HPV.** Type-specific US prevalence was not retrieved; partner prevalence is derived from the union of disease-associated types minus 9v types. The split of CIN1 and CIN2/3 by type, and of incident infections between 9v and other types, are approximate.

9. **Network model inputs** (v0.13).
   - Behaviour by activity class (who screens, who is in quarterly care, who uses doxyPEP) is mostly assumed.
   - The exposure elasticity is a fitted, cross-sectional pattern with no mechanism behind it.
   - Like-with-like mixing has no data.
   - Heterosexual surveys stop at "five or more" partners, and there is no validation target for heterosexual people with many partners.
   - ARTnet is an online convenience sample and reports quartiles and a mean, not the upper tail.
   - Three of the five validation sources are Australian or British.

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
