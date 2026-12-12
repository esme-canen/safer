# Changelog — Safer STI risk parameter dataset

One section per dataset version, newest first. Every change to the data (`scripts/build_dataset.py`, `data/strategies.yaml`, `data/network.yaml`) gets a new version and a section here. The [README](README.md) describes the dataset as it stands.

## v0.21

This version adds women who have sex with women (WSW) to both models, at the project owner's request: partners are women who report female partners, and sex between women is oral sex, fingers, vulva-to-vulva contact and shared toys. 47 rows and 13 sources are new; no existing value changes, so results for the other scenarios are unchanged.

- **A subgroup pool** (`subgroup_pools` in `strategies.yaml`): `wsw` is a subgroup of `wsm`. Its prevalence rows, syphilis case rates, HSV-2 assay rows and screening share come from `wsm`, and partner prevalence is the `wsm` value times **`subgroup_prevalence_ratio`**, keyed by pathogen: HPV 1.36 (vaccine types) and 1.34 (other high-risk types) from NHANES (Reiter 2017); chlamydia 1.35 from NHANES serology and family-planning clinic positivity (Paris 2025, Singh 2011); syphilis 1.6 (0.8–3.0), derived from the share of women's early syphilis cases reporting female partners (Gore 2026) and the share of women with a female partner (Xu 2010); gonorrhea, trichomoniasis, HSV-2, HIV and hepatitis B assumed (grade X). The surveys include women who also have male partners.
- **Three new acts**, all at the cervicovaginal site: `digital_genital` (a partner's fingers), `genital_genital` (vulva to vulva) and `toy_shared` (a toy used in the partner's vagina, then yours). No per-act value has been measured for any of them; each of the 27 `per_act` rows is the receptive vaginal value (for syphilis, the all-acts value) times an assumed factor, with ranges that reach near zero. Natural history, test sensitivity and doxyPEP efficacy at the site are looked up as for receptive vaginal sex.
- **A `wsw` act profile**: fingers on most encounters (`digital_acts_fraction`), with oral sex, vulva-to-vulva contact and shared toys each present in a share of partnerships and on a share of encounters (`p_partnership_includes_genital_contact`, `genital_contact_acts_fraction`, `p_partnership_includes_shared_toys`, `shared_toys_acts_fraction`, and `wsw` rows of `p_partnership_includes_oral`). All assumed or derived from lifetime figures (Schick 2012).
- **WSW decade ideals** (`ideal_wsw_1996`, `_2006`, `_2016`): the heterosexual ideals without condoms (a sexual-health conversation; + HBV vaccine and yearly testing; + HPV vaccine). Barriers were promoted to WSW from the 1990s but little used (Marrazzo 2005, Schick 2012), so no ideal includes them. A new condom group, `barrier`, covers the three new acts and is off in every strategy. `ideal_2026_biomedical_condoms` is no longer a norm for `wsw`. A scenario `wsw` × `wsw` joins the grid.
- **Network model**: a one-sided `wsw` system in `network.yaml`, with heterosexual-style activity classes counting female partners (shares assumed: `activity_share_*` for `wsw`). The bacterial infections, HIV and hepatitis B are imported there, since many women in the system have male partners outside it; trichomoniasis, HPV and HSV-2 are solved and calibrated.
- New sources: `xu2010_wsw`, `bailey2003_wsw`, `schick2012_wsw`, `singh2011_ct_wsw`, `marrazzo2001_hpv_wsw`, `marrazzo2005_wsw`, `copen2016_nsfg`, `branstetter2017_hpv_smw`, `reiter2017_hpv_smw`, `gore2026_syph_wsw`, `paris2025_ct_sero`, `norman1996_wsw`, `muzny2012_trich_wsw`. Only Reiter 2017, Paris 2025, Gore 2026 and Copen 2016 were read in full; figures from the others come from their abstracts and carry a `+`.

## v0.20

This version checks five rows against full texts the project owner supplied (Delaney 2017, Fanfair 2013, Niccolai 2005, Platt 1983), which until now had been checked against their PubMed abstracts only. Every figure quoted from them was right.
- **HIV test window** (`hiv_test_window_days`): the paper's Table 3 gives the median for laboratory antigen/antibody tests, 17.8 days (interquartile range 13.0–23.6), which the abstract does not. The row is now a lognormal fitted to that median and range (7.5 / 17.8 / 42.4 days at the 2.5th / 50th / 97.5th percentiles), grade B; it was a PERT 10/18/44 with an assumed mode, grade C. Only the network model reads it, for partners who tested negative recently; its effect on results is small.
- **Notes only**: HSV-2 undiagnosed fraction (Fanfair's figures are for non-Hispanic black and white people combined, with confidence intervals and the two intermediate survey periods); gonorrhea per act, male to female (Platt's 6 of 7 and 7 of 7 after two and more exposures, and the classification that biases the one-exposure figure upward); chlamydia condom effectiveness (Niccolai's counts, 4 of 30 against 42 of 122).
- **HSV-2 prevalent years per infection**: Spicknall 2021 has no open copy, so its figures are now checked against the CDC overview of the same 2018 estimates (new source `kreisel2021_sti`, Kreisel 2021, open in PubMed Central). Its Tables 2 and 3 give 18.6 million (quartiles 18.1–19.0 million) prevalent and 572,000 (479,000–673,000) incident infections, as the row had them, for ages 15–49 (the note had said 18–49). The value is unchanged.

## v0.19

This version adds the inputs the network model needs for the infections a course of treatment does not end (HPV, HSV-2, HIV, hepatitis B), so that it covers all nine. Nothing the strategy model reads has changed.

- **`prevalent_years_per_infection`**: how long an infection stays counted in prevalence, which links the model's incidence to survey prevalence. HPV 2.0 years (1.0–3.5; between single-type clearance in the HIM cohort, Giuliano 2011, and the prevalence-to-incidence ratio in Lewis 2021). HSV-2 32.5 years (Spicknall 2021: 18.6 million prevalent, 572,000 incident). HIV 20, 28 and 37 years for 2006, 2016 and 2026 (people living with HIV divided by new infections: Hall 2008, Li 2019, CDC 2022).
- **Who sustains HIV in the population**: the share of people with diagnosed HIV who are not virally suppressed (0.65 assumed for 2006; 0.40 in 2016 from Li 2019; 0.345 for 2026 from CDC's 2022 figures as summarised by KFF), and their transmissions per person-year relative to people unaware of their infection (0.73, Li 2019). The project's scenario that a person who asks does not have sex with a partner known to have HIV is unchanged; these rows only set the population's prevalence pattern.
- **HIV testing**: years from infection to diagnosis without routine testing (4.3, range 3–8; Dailey 2017), used to spread each draw's undiagnosed fraction across testing behaviours, and the window period of a laboratory test (mode 18 days assumed; 99th percentile 44 days from Delaney 2017), used for a partner's recent negative test.
- **Validation targets**: Natsal-3 high-risk HPV prevalence by partners in the past year (six rows; Sonnenberg 2013, Table 4).
- **`network.yaml`**: each system lists its infections, which are tracked by site and which are `imported` (hepatitis B everywhere, HIV in the heterosexual system: not sustained by sex within the system, so every type has the survey prevalence); behaviours gain `prep`; `population_ages` sets the cohorts over which vaccine coverage is averaged.
- **Network model changes made alongside** (library, not data; the network notebook has the details): the calibration multiplier is now one per surveyed body site and sex, so every survey prevalence is reproduced; it is no longer applied to encounters within an ongoing partnership, which lowers the ongoing-partner risks for curable infections; sorting by behaviour and venue-survey weighting were tried and left off.
- New sources: `giuliano2011_him`, `spicknall2021_hsv`, `hall2008_hiv_incidence`, `dailey2017_hiv_delay`, `delaney2017_hiv_window`. Spicknall 2021 and Delaney 2017 have no open copy and were checked against their PubMed abstracts only.

## v0.18

This version applies the five value corrections that the v0.17 review found (the project owner's decision), each with the best source located:
- **MSM realistic condom use** now comes from CDC's National HIV Behavioral Surveillance reports, which give condom use among most-recent encounters that included anal sex: 58% with casual partners in 2008, 44% in 2014 and 20% in 2023 (HIV-negative men). The rows are 0.58 (2006), 0.45 (2016) and 0.20 (2026; it was an assumed 0.40), with 0.65 assumed for 1996. The old values (0.65, 0.55) were 1 − "condomless anal sex at last sex", a share of all men, a quarter of whose last encounters included no anal sex.
- **Condom effectiveness against gonorrhea and chlamydia** is on the risk-ratio scale the model uses: gonorrhea 0.44 (Warner 2004's adjusted odds ratio converted at its 43% baseline), chlamydia 0.50 (between that and Niccolai 2005's crude 0.61 for chlamydia alone). Both were 0.58, which is 1 − Warner's odds ratio.
- **HSV-2 per act** spans the two measurements, which differ about 30-fold: a lognormal with Wald 2001 (8.9 per 10,000 acts, male to female) at the 2.5th percentile and Magaret 2016 (28.5 per 1,000) at the 97.5th, median 5 per 1,000. The female-to-male row is built the same way (median 5 per 10,000), and the two anal rows keep their earlier ratios to the vaginal rows. The medians are about 3–6 times the old modes.
- **MSM partners' anal 9-valent-type HPV prevalence**: the measured 45.7% (Meites 2016), was an assumed 30%. The 2026 row keeps its ×0.8 for vaccination (36.6%).
- **Gonorrhea per act, male to female**: range 0.21–0.79 (the binomial interval for Platt 1983's 6 of 12), was 0.4–0.73. Mode unchanged at 0.5.
- New sources: `nhbs_msm_2008` (MMWR Surveill Summ 60(14)), `nhbs_msm_2014` and `nhbs_msm_2023` (HIV Surveillance Special Reports 15 and 37; mirrored, the 2023 one as the text of its Table 6 because the report is a 27 MB file) and `niccolai2005` (checked against its abstract only).

## v0.17

This version is a review of every cited figure against the full texts collected in v0.15–v0.16. It changes grades, `basis` labels, citations and notes; **no sampled value changes**, so model results are the same as v0.16. The review also found inputs whose values should change; v0.18 applies the five that matter, and the smaller ones are listed under "Open after the v0.17 review" below.
- **Verified, `+` removed**: Wald 2001, Fleming 1997, Magaret 2016, Winer 2006, Kelley 2024, Luetkemeyer 2023, Joura 2015, Lunny 2015, Patel 2014 (acute-infection ratio), Burchell 2006, Goldstone 2011 and both American Men's Internet Survey papers.
- **Wrong attributions corrected**:
  - The share of people with HSV-2 who have never been diagnosed (87%) was cited to the NCHS data brief for 2015–16, which reports prevalence only. It is Fanfair 2013's figure for NHANES 2007–2010 (87.4%; 90.7% in 1988–94), so the 2016 row is now marked extrapolated.
  - `screening_class_or` quoted odds ratios that are not in the Sonnenberg 2013 paper it cited. Woodhall 2015 (also Natsal-3) has chlamydia testing by number of partners; its crude odds ratios give 1.5–1.65 per class step against the mode of 1.7.
  - `hpv_msm_sites` is Kahn 2019, a study of young MSM *with HIV* (now `kahn2019_hpv_msm_hiv`). `nhanes_nonvaccine_hpv` and `markowitz2022_hpv_ve` were the same paper (now `rosenblum2022_hpv`). `tuite2014_syph_cea` is Chesson 2016 (now `chesson2016_syph_cea`).
  - The 1996 STD surveillance report could not be found; the chlamydia clinic-positivity figure now comes from the 1997 report (`cdc_std_1997`, mirrored), and `cdc_std_1996` is gone.
- **Secondhand sources marked `+`** (primaries queued in the parent repo's `CLAUDE.md`): gonorrhea per-act values (Kirkcaldy 2019's review; the anal and oral values are a model calibration by Hui 2015, so their basis is now `derived`, not `measured`), symptomatic fractions (Chesson 2021's model inputs), QALYs per HIV infection (Farnham 2013 via Chesson 2016), chlamydia duration in women (Price 2013 via Lewis 2017), chronic hepatitis B prevalence and awareness (NHANES analyses via CDC's 2023 recommendation). `platt1983` (gonorrhea, male to female: 6 of 12 women infected after one exposure) and `fanfair2013` were checked against their PubMed abstracts only.
- **Grades**: HSV-2 per act, male to female (one study, 26 events) B → C; HPV condom effectiveness (82 university women) B → C; chlamydia and gonorrhea NAAT sensitivity B → C and `extrapolated` (Lunny 2015 measured self- against clinician-collected samples, not sensitivity against true infection); symptomatic fractions B → C; syphilis untreated duration and pre-NAAT trichomoniasis test sensitivity, which have no source, C → X. Oral PrEP efficacy for anal sex (iPrEx) is `measured`, not `extrapolated`.
- Notes now say what each study measured where that differs from what the model uses (Warner 2004's odds ratio and comparison group; Paz-Bailey 2016's denominator; Meites 2016's anal 9-valent-type prevalence of 45.7% against our assumed 30%).

## v0.16

This version goes back to primary sources. Sources that reported a study secondhand (a news item, an earlier research report, a summary) are replaced by the study itself, and each figure was checked against it:
- **Syphilis per-act transmission** was PERT(0.01, 0.15, 0.6), from an unsourced note that read the observed 9–64% *per partnership* as per act. It is now derived from the observed per-partnership probability, PERT(0.3, 0.6, 0.8) (Garnett 1997; Schober 1983; Stoltey 2015), converted to the per-act value that reproduces it over the model's encounters per new partner: PERT(0.087, 0.258, 0.479). Gray 2010's 1–2% per act is the same observation spread over an assumed 50–100 acts a year, so it is not used as a separate estimate. Mean per-act transmissibility rises about a third; the top of the range falls.
- Condom effectiveness for anal sex among MSM now cites Johnson 2018 itself (91%, 95% CI 69–101%, per partner), not aidsmap's report of it. Doxycycline mucosal levels cite Haaland 2024 (eBioMedicine), not a CROI abstract via aidsmap. QALYs per HBV infection cite Hoerger 2013. iPrEx OLE cites Grant 2014; the 96%/99% drug-level efficacy figures are Anderson 2012's. MSM hepatitis B prevalence cites the USPSTF 2020 statement (which gives 1.1–2.3% HBsAg for MSM, not "≥2%" as a summary had it); the doxyPEP ecological effect in women cites Menza 2026 (46.9% fewer cases than expected; checked against the PubMed abstract, as the full text is embargoed until March 2027); the 1996 gonorrhea and P&S syphilis rates cite CDC's Summary of Notifiable Diseases, 1996 (MMWR 45(53)), not the STD surveillance report's web page; HPV prevalence by lifetime partners is Rositch 2021 (Clin Infect Dis; id `rositch2021_hpv_ltsp`), previously mislabelled as a Lewis 2021 J Infect Dis paper; anal HPV in young MSM cites Meites 2016; MSM HSV-2 in Atlanta cites the Emory thesis that reports it. A duplicate entry for Torrone 2014 is merged.
- **Receptive anal chlamydia per act** cited a "5.8% anal fit in MSM" to an Althaus abstract that reports heterosexual couples only. With no anal estimate found, it is now extrapolated from penile-vaginal transmission (Althaus 2012): PERT(0.04, 0.10, 0.17), was (0.03, 0.06, 0.10).
- Web-only sources (no DOI, PMID or PMCID) are now **mirrored** in `mirror/`, which is committed, because web pages change or vanish. Sources with an identifier stay in the gitignored cache.

## v0.15

This version links every source to its full text. `sources.csv` gains `doi`, `pmid`, `pmcid` and `fulltext_url` columns, merged from the new `data/source_links.csv`. `scripts/fetch_sources.py` fills that file and downloads open full texts into a local cache, which is gitignored. No parameter values changed.

## v0.14

This version re-sources four untreated-duration rows. The network model ranked them among its most influential inputs, and its one failed unfitted check was the site split of MSM chlamydia.
- Urethral chlamydia in men keeps Lewis 2017's 2.84 years (slow-clearing infections; the ~7-day fast-clearing third is not counted as an infection, consistent with the per-act and QALY rows). It is now drawn as the paper estimates it: a Gamma-distributed clearance rate (new `inverse_gamma` dist: `mode` = median duration, `high` = 97.5th, `low` = 2.5th, checked for consistency). That reproduces the reported 0.87–18.79 years; the old lognormal put the 2.5th percentile at 0.43.
- Rectal gonorrhea: ExGen (Barbee 2022, weekly rectal swabs in 140 MSM), median 9 weeks, so an exponential mean of 0.25 years. This replaces an assumption of 0.5 years (grade X → B).
- Rectal and pharyngeal chlamydia: 0.3–1.0–2.0 years, spanning ExGen (median 13 weeks, heavily censored) and Chow 2016's prevalence/incidence ratios (1.6–1.8 years). This replaces an extrapolation from the female genital estimate (mode 1.35 years; grade X → C).
- Pharyngeal gonorrhea: ExGen's Kaplan–Meier median (16.3 weeks) converted to an exponential mean (0.45 years). Earlier versions used the median as the mean.

## v0.13

This version adds the inputs of the network model. Nothing the strategy model reads has changed.
- A `network` group of 41 rows:
  - `activity_share_<class>` and `new_partners_per_year_<class>`: who has how many partners. MSM classes are new partners a year, from ARTnet's one-time partner counts (quartiles 0 / 2 / 8, mean 8.5). Heterosexual classes are the NSFG categories of opposite-sex partners in the last 12 months (2006–08 and 2015–19), with an assumed number of *new* partners per class. The top class of each pool and the heterosexual new-partner counts are grade X.
  - `partner_exposure_elasticity` (γ, mode 0.28): exposure rises as (new partners)^γ. Fitted to the four PrEPX hazard ratios by number of casual anal partners; NHANES, Natsal-3 and Health in Men, which were not used, prefer 0.24–0.35. With γ = 1 the model's hazard ratio for the top PrEPX band is about 40 against an observed 2.47.
  - `mixing_assortativity` (ε): the share of partnerships formed within one's own activity class. Assumed, 0–0.7.
  - `screened_share`, `quarterly_share`, `doxypep_share_of_quarterly`, `screening_class_or`: how many people screen yearly, are in PrEP-style quarterly care, and use doxyPEP, and how steeply screening rises with activity (Natsal-3 testing odds). Mostly assumed.
  - `ongoing_encounters_per_year`: sex with an ongoing partner. Assumed.
- `data/network.yaml`: the network model's systems (MSM; heterosexual women and men), activity classes, behaviour types and validation cohorts.
- `data/validation_targets.csv`: 55 published results by number of partners, which the network model is compared with and (apart from the PrEPX hazard ratios) not fitted to. PrEPX incidence by site and hazard ratios by casual-partner band; Health in Men incidence by band; the DoxyPEP trial's standard-care arm; chlamydia prevalence by partners in NHANES 2007–2012 and Natsal-3.
- Eight new sources. Two (`amis2019`, `amis2017_extragenital`) were read from summaries only, so the rows citing them carry `+`.

## v0.12

This version marks how each condom-effectiveness row was measured, in its `units`: "per person" (consistent users vs non-users over whole partnerships: HIV, chlamydia, gonorrhea, syphilis, trichomoniasis, HPV, HBV) or "per act" (HSV-2). The full model converts per-person values to the per-act effectiveness that reproduces the measured reduction over its encounter distribution; applying them directly per act had understated condom protection against pathogens that saturate within a few acts (gonorrhea per-act effectiveness 0.55 becomes ~0.8). The reference model applies the rows per act.

## v0.11

This version added a `validation` group: observed incidence from cohorts (PrEPX, the DoxyPEP trial's standard-of-care arm, iPrEx and iPrEx OLE, the Herpevac control arm, the POPI chlamydia cohort, Kreisel 2021), read by the notebook's plausibility check (§12b) rather than by the model. `strategies.yaml` is now validated (strategy fields and modes, act profiles, site maps, scenarios), and `measured` rows must cite a source.

## v0.10

This version replaced the arbitrary "very good" (95%) condom use with an explicit **adherence** dimension, and corrects a set of inconsistent rows (review pass 2).
- Every decade ideal is written once in `strategies.yaml` and expanded at load time into `<name>_perfect` and `<name>_realistic`. Perfect = a condom on every vaginal and anal act (the consistent-use effectiveness rows then apply directly) and PrEP at high adherence; realistic = era- and pool-specific survey condom use (`condom_use_prob_realistic`, with new `msm` anal rows from NHBS) and PrEP at trial intention-to-treat efficacy (new `prep_efficacy_oral_typical` row for anal exposure, iPrEx). DoxyPEP and testing are the same at both levels until adherence data exist. `condom_use_prob_ideal` is gone.
- `ideal_2006` now includes the HBV vaccine (ACIP recommended it for adults with more than one partner); `ideal_1996` does not.
- The no-prevention baseline carries age-cohort vaccination (`vaccines: cohort`, new `vaccination_coverage` rows for a 25-year-old's infant HBV and adolescent HPV coverage by era and sex) instead of being unvaccinated.
- Syphilis prevalence = reported P&S rate × `syphilis_underascertainment` × `untreated_duration_years` (one shared duration draw), replacing `infectious_prevalence_factor`, which sampled the duration independently of the untreated-days duration.
- Corrections: `prevalence/hiv/2016,2026/msw` follow their cited scaling (~0.09%, ~0.08%); `hpv9v/2016/msw` is the measured 15.4% with pre-vaccine proxies at or above it; HSV-2 `msm` rows match their notes (2016 = 19.5%); the HSV-2 assay correction applies only to the NHANES-scale pools (`msw`, `wsm`); HPV per-act lower bounds widened to 1% (the cited couple rates imply ~0.5–1% per act, so this row is a top research priority); HBV per-act lower bounds reach the chronic-carrier anchor; `p_partnership_includes_oral` is discounted from person-year to per-partnership; `hpv_other` for `wsm` is anchored on a measured 9v value; HPV QALY notes reconciled; several `basis` labels corrected.

## v0.9

This version was a correctness release (review pass 1).
- Acts that occur on a fraction *r* of encounters now contribute per-encounter escape `1 − r·a`, not `(1 − a)^r`, in both models. The old form overstated gonorrhea and HPV risk from oral sex and from the versatile and anal act groups.
- `undiagnosed_fraction` for the curable STIs is 1.0: survey prevalence already counts only current, mostly asymptomatic infections, so the earlier 0.85–0.95 discount double-counted treatment.
- Natural history (`p_symptomatic`, `untreated_duration_years`) and `bacterial_test_sensitivity` are keyed by **exposure site** through the `act` column: urethral and cervicovaginal rows carry the genital values, and new rectal and pharyngeal rows (mostly asymptomatic; pharyngeal gonorrhea clears in ~16 weeks; extragenital tests were culture until NAAT) apply to anal-receptive and oral exposures. The full model weights each infection's untreated days by where it was acquired.
- No silent defaults: every parameter the model reads has an explicit row, and a test checks that every row is reachable. Removed unused rows (`hiv_test_window_days`, `condom_use_problem_rate`, `new_partners_per_year_*`).
- Lognormal rows must state the `low` implied by their median and 97.5th percentile (`acts_per_partnership` 0.45, male chlamydia duration 0.43).

## v0.8

This version refined HSV-2.
- `serology_specificity` and `serology_sensitivity` correct survey seroprevalence for assay error. NHANES uses a highly specific glycoprotein G-2 immunodot, so the correction mostly *raises* prevalence slightly for missed infections. The error is assigned to the never-diagnosed group.
- `undiagnosed_infectivity_multiplier` (~0.8) makes partners unaware of their HSV-2 less infectious per act than the recognized-herpes partners the per-act values come from (Tronstein 2011 shedding rates).

## v0.7

This version added known-positive partners to the no-prevention baseline. Every other strategy includes a sexual-health conversation, so partners who know their status are excluded. The baseline (`status_disclosure: false` in `strategies.yaml`) has none, so diagnosed HSV-2 and HBV partners are in its pool at `diagnosed_relative_transmission`. Diagnosed HIV is assumed always disclosed, and diagnosed curable infections are treated, so both stay at 0. Nobody has sex while symptomatic in any strategy.

## v0.6

This version added `hpv_other`: the high-risk HPV types not covered by any vaccine (35, 39, 51, 56, 59, 66, 68), as a separate pathogen with derived prevalence and QALYs. Low-risk non-vaccine types are omitted because their health burden is minimal (few warts, mostly CIN1). The dataset is now maintained in this repository; the version number increments with every data change.

## v0.5

This version added the `msm` pool, receptive/insertive/versatile anal profiles, MSM-specific decade ideals, site-specific partner prevalence (chlamydia, gonorrhea and HPV in `msm`), and route-specific condom and PrEP efficacy for anal sex.
