# A test of the network model on cohorts it has not seen

**Result (18 December 2026): 13 of 18 tests within a factor of two, 16 of 18 intervals overlap. The first batch of four studies gave 9 of 12; two studies supplied later gave 4 of 6. See "Results" and "Results of the second batch" below.**

**After the test (18 December 2026, dataset v0.43):** the project's owner decided to refit one input, the heterosexual exposure elasticity, with Natsal-2 added to its data, by rules written before the refit. It went from 0.53 to 0.59. The result above is for the model as frozen and stands; Natsal-2's rows are fitted from here on. See "After the test" and "Results of the refit".

**A second change after the test (28 December 2026, dataset v0.52):** chlamydia's transmission per act in vaginal sex was cut by a factor of about 2.2, because the scenario model's test on studies of couples found it about twice too high inside a couple ([scenario_tests.md](scenario_tests.md)). It was not made for anything this test found, and the chlamydia gradient was not refitted with it, although the fit would now prefer γ ≈ 0.62 against the row's 0.59 (inside its range): a second post-test change to that one value was judged worse than leaving it. The multiplier the heterosexual chlamydia fit needs rises by about half. The anal and WSW rows keep the old value, so the nine MSM rows of this test do not move at all; the nine heterosexual rows were already fitted or seen before the refit above, so none of the eighteen is independent evidence for the model as it now stands. On 30 December 2026 the network appendix was executed with the new value, and the fit gives 0.61 (0.50–0.70). The appendix goes on showing the model as frozen, by putting back both the old γ and the old chlamydia value.

Written on 17 December 2026, before any of the cohorts below was compared with the model. The project's owner asked for the test; the rules are Claude's and have not been reviewed. Extended on 18 December 2026, after the candidate papers were read and still before any comparison: the frozen version, the section "Settled while reading the papers" and the screening results.

## Why

Nearly every correction to the network model's inputs since dataset v0.22 was chosen after seeing which validation tests failed. The model now comes within a factor of two of most of them, but that is weaker evidence than it looks: a model adjusted to fit a set of cohorts will fit that set. This test asks how it does on cohorts that played no part.

## Rules

1. **The model is frozen.** Predictions come from dataset v0.40 and the code at the git tag `fair-test-frozen`. (This document first said v0.39. The owner had asked for HPV's transmission per act to come from data first; the vaginal value was done in v0.39 and the anal one in v0.40, both before the tag and before any cohort here was compared.) Nothing in the inputs or the structure changes in response to a result until the whole test has been reported. A change made afterwards is marked as made after this test.
2. **Cohorts are chosen by design, not by result.** A cohort is included if it meets every criterion below, whatever it found. Abstracts state results, so whoever screens them has seen some; the criteria are about design only and are fixed here.
3. **Every row is kept.** Each included cohort's rows are entered in `validation_targets.csv` with a note saying they belong to this test, and each is reported, pass or fail. A cohort found unusable after it was read (the paper lacks the numbers) goes in `EXCLUDED_REFERENCES.md` with the reason.
4. **Scoring is the existing one.** A row passes if the model's median is within a factor of two of the observed value; the count of rows whose intervals overlap is given beside it. Results are reported by cohort and by population, next to the same figures for the cohorts already in the model.

## Which cohorts count

A cohort or survey counts if all of these hold.

- **Population.** MSM, heterosexual women or men, or women who have sex with women, in a high-income country, and not selected for something the model does not represent: sex work, injecting drug use, pregnancy, detention, or (for anything but a level among MSM) people living with HIV only.
- **Outcome.** A laboratory-confirmed infection that is in the model. For chlamydia and gonorrhea among MSM, results by body site, or testing at all three sites.
- **Design.** One of:
  - *A gradient*: incidence or prevalence in two or more bands of the number of sex partners over a stated period. The ratios between bands are the test.
  - *A level*: incidence under a stated testing schedule, in a United States population within five years of a decade the model has (2006, 2016, 2026), so that the model's own calibration applies; or anywhere, if the cohort reports prevalence at enrolment, so that the model can be calibrated to that as it is for Health in Men.
- **Size.** At least 30 infections for the outcome.
- **New to the model.** Not in `validation_targets.csv`, not the same participants as a cohort there, and not already read for this purpose and set aside in `EXCLUDED_REFERENCES.md`.
- **Enough in the paper.** Rates, or counts with person-time, by band; or prevalence by band with denominators or intervals.

What a row is for follows the existing rules (the network notebook's Table 5.1): ratios between partner bands and incidence under a stated schedule are tests; a prevalence level from another country or period is context, and only its ratios are tests.

## Settled while reading the papers

Written on 18 December 2026. The papers' own figures had been read by then; no model value for any row below had been computed.

- **Which model decade a cohort is compared with.** The nearest of the decades validation already uses: 2006 for data collected up to 2010, 2016 for 2011–2020, 2026 after that. The model's 1996 populations were built for the strategy notebook's comparison of decades and have never been set against data, so a survey from 1999–2001 goes to 2006, as EXPLORE (1999–2003) already does.
- **The lowest partner band.** The model's lowest activity class is people with no partner or one in the past year. Where a survey reports those two groups separately they are combined, weighted by sample size, with the interval from the two reported intervals.
- **Which partner bands.** The number of sex partners in the past year, as for the surveys already in the model. Bands by new partners, by concurrent partners or by partners without a condom are not entered: the model's classes have no direct counterpart.
- **HPV.** The surveys' "high-risk HPV" is compared with either of the model's two HPV groups at the genital site, as for Natsal-3. The type lists differ (the 2003–06 survey counts 23 types as high-risk, the 2013–14 one 14, the model 16 of which two are low-risk), so levels are context and the ratios between bands are the test.
- **A cohort calibrated to its own prevalence.** The rule above says a cohort outside the United States counts if it reports prevalence at enrolment, "so that the model can be calibrated to that as it is for Health in Men". For a cohort of people starting PrEP that is a worse design than it looked when the rule was written: the men who enrol are the most active, so their prevalence is above their community's, and calibrating the whole population to it should make the model too high. PrEPX, the same kind of cohort, is compared with a population calibrated to United States surveys, and its enrolment prevalence is shown as context. The rule stands as written and decides what is scored. The comparison under United States calibration is shown beside it, unscored, so the reader can see how much the choice matters.
- **Partner counts in a cohort that reports only a median and quartiles**: four bands of a quarter each, bounded by the quartiles, as for ExGen and the DoxyPEP trial.
- **Intervals.** Where a paper gives a rate without an interval, the exact Poisson interval for the number of positive tests is used, as for Health in Men's bands. Repeat infections in the same person make it too narrow.
- **The model's record on similar data is known**, and that cannot be undone. On Natsal-3 its HPV ratios among women are 0.63–0.86 of observed and among men 1.4–1.7 times; Natsal-3's and NHANES's chlamydia ratios were fitted. So HPV ratios that are low for women and high for men in the surveys below would be no surprise, and Natsal-2's chlamydia is the least independent of the new tests.

## Results

Run on 18 December 2026 with dataset v0.41, which adds the four studies' observed figures to v0.40 and changes no parameter; `lib/` is as at the tag `fair-test-frozen`. The observed figures were committed before the model's value for any of them was computed. Every row is in the network appendix, Table A8.1; the counts below are from its Table A8.2 and Figure A8.1. Ratios are the model's median ÷ the observed value.

| Study | Tests | Within 2× | Intervals overlap | Model ÷ observed |
|---|---|---|---|---|
| Natsal-2: chlamydia ratios between partner bands | 4 | 3 | 4 | 0.44–0.69 |
| NHANES 2003–06, women: HPV ratios | 2 | 2 | 2 | 0.98, 1.03 |
| NHANES 2013–14, men: HPV ratio | 1 | 1 | 1 | 0.84 |
| AMPrEP: diagnoses by body site, calibrated to enrolment prevalence | 5 | 3 | 4 | 1.1–4.1 |
| **All** | **12** | **9** | **11** | |
| Heterosexual women and men | 7 | 6 | 7 | |
| MSM | 5 | 3 | 4 | |
| *Cohorts the model was built with (network notebook, Table 5.1)* | *58* | *51* | *55* | |

The three misses:

- **Natsal-2, men with five or more partners against none or one: 0.44.** All four Natsal-2 ratios are below observed. The model's chlamydia rises more slowly with partners than this survey's, mostly because it gives people with no partner or one more chlamydia than the survey found (1.3 and 1.7 times). The survey has about 31 infections in each sex and its intervals are wide.
- **AMPrEP, urethral chlamydia: 4.1**, the one row whose intervals do not overlap, and **urethral gonorrhea: 2.5.** All five AMPrEP rows are above observed (rectal 1.1 and 1.5, pharyngeal gonorrhea 1.2), the direction expected of this calibration before the run.

Not scored, as settled beforehand: AMPrEP against United States calibration gives 1.0–1.3 for five rows (syphilis 0.99) and 1.8 for urethral chlamydia, all six within a factor of two.

What follows from it is in [network_model.md](network_model.md) (limitations and open questions). Nothing in the model was changed in response. A later change to the heterosexual γ, the urethral inputs among MSM or anything else these rows bear on is a change made after this test, and these twelve rows stop being a fair test of it.

Still to run against the same frozen model if copies are obtained: Hechter 2022, Kelley 2015 and Scott LaMontagne 2007. (Kelley 2015 and Scott LaMontagne 2007 were supplied the same day: next two sections.)

## Two more studies: settled before their comparison

Written on 18 December 2026, after the twelve rows above were reported and before the model's value for any row below had been computed. Two of the three candidates that could not be obtained earlier were supplied (Kelley 2015, Scott LaMontagne 2007); Hechter 2022 is still missing. Both were read against the criteria, and both meet them. The model is the same frozen one.

**InvolveMENt, Atlanta 2010–14** (Kelley 2015; partner counts, visit schedule and baseline infections from Sullivan 2015, the same cohort's HIV paper): 562 HIV-negative black and white MSM recruited at venues, followed for up to two years, 843 person-years.

- A level in a United States population within five years of 2016, so the model's own calibration applies and the rows are scored against it.
- Rows, by the size rule: HIV (32 infections), urethral chlamydia (31), rectal chlamydia (56), rectal gonorrhea (45). Left out: urethral gonorrhea (9) and syphilis (22).
- Black and white men are pooled, cases and person-years summed, because the model has no race. Half the cohort is Black by design and HIV incidence among them was nearly four times that of the white men (6.5 against 1.7 per 100 person-years), so the pooled HIV rate is above what a representative sample would give. Race-stratified sampling is not among the selections the criteria exclude, so the row counts.
- In the model: men not on PrEP who test once a year when left to themselves (`annual`, as for EXPLORE and Health in Men), tested by the study every 146 days (visits at 3, 6, 12, 18 and 24 months). Partner counts as four bands bounded by the quartiles of male partners in the past 12 months (median 6, quartiles 4 and 10).
- Infections found at the baseline visit are entered as context, as PrEPX's are.
- The model's record on similar data: HIV among MSM is about half of EXPLORE's. A low HIV row here would be no surprise.

**The Chlamydia Recall Study, England 2002–05** (Scott LaMontagne 2007): women aged 16–24 from general practice, family planning and genitourinary medicine clinics, negative at the start, urine tested every six months; 43 new infections among those with a partner history.

- A gradient: incidence by new male partners per six months (none, 1–3, more than 3). The ratios to women with none are the test, two rows. No level is entered: it is not a United States population.
- **This needs a ruling, made here before the comparison.** "Settled while reading the papers" says bands by new partners are not entered because "the model's classes have no direct counterpart". That was written about surveys that offer several counts, and for this design the reason does not hold: two cohorts already in the model (Walker 2012, Aghaizu 2014) are compared by new partners over a few months, each band as the mix of activity classes that would report that count. The cohort was on the candidate list for that reason. So it counts, compared the same way. Leaving it out would also be the choice that flatters the model, whose ratios for those two cohorts are 0.53–1.0 of observed. The tally is given both with and without it.
- The three settings are pooled: events summed, and person-years taken as events ÷ the reported rate. The clinic group with more than 3 new partners had 5 women, no infections and no rate; its person-years are taken as the other two settings' per woman (0.59 each). The band has 5 infections in about 8 person-years, so its interval is very wide.
- In the model: the 2006 population, women who do not otherwise test, tested every 182 days, as for Walker 2012.
- The model's record on similar data: low but inside a factor of two on the two earlier cohorts. Low ratios here would be no surprise.

That is six more tests: four rates in InvolveMENt and two ratios in the Recall Study.

## Results of the second batch

Run on 18 December 2026 with dataset v0.42, which adds these two studies' observed figures and changes no parameter; `lib/` was as at the tag `fair-test-frozen` when the values were computed. The observed figures were committed first (commit `70fb32c`). Every row is in the network appendix, Table A8.1; counts from its Table A8.2.

| Study | Test | Model ÷ observed | Within 2× | Intervals overlap |
|---|---|---|---|---|
| InvolveMENt | HIV | 0.18 | no | no |
| | urethral chlamydia | 1.80 | yes | yes |
| | rectal chlamydia | 1.53 | yes | yes |
| | rectal gonorrhea | 1.49 | yes | yes |
| Chlamydia Recall Study | 1–3 new partners in six months against none | 0.60 | yes | yes |
| | more than 3 against none | 0.23 | no | yes |

| | Tests | Within 2× | Intervals overlap |
|---|---|---|---|
| Second batch | 6 | 4 | 5 |
| **Both batches** | **18** | **13** | **16** |
| Both batches without the Recall Study (the earlier rule read literally) | 16 | 12 | 14 |
| Heterosexual women and men | 9 | 7 | 9 |
| MSM | 9 | 6 | 7 |
| *Cohorts the model was built with* | *58* | *51* | *55* |

- **HIV in InvolveMENt is the largest miss of the whole test.** The model gives 0.7 new infections per 100 person-years; the cohort had 3.8. The pooled rate is raised by the cohort's design (half Black, whose rate was 6.5), but the white men's 1.7 is still more than twice the model's. The model was already low on EXPLORE (0.56).
- **Chlamydia and gonorrhea in InvolveMENt pass and are all high** (1.5–1.8), on the model's own calibration. Urethral chlamydia at 1.8 matches AMPrEP against United States calibration (1.8).
- **The Recall Study's ratios are low**, like Natsal-2's and like the two cohorts of young women already in the model. The band of more than 3 new partners is a miss at 0.23, on five infections.
- Men at InvolveMENt's baseline visit carried about two to three times what the model's version of the cohort carries under the study's testing (context rows, 0.33–0.54).

Across both batches the errors lean one way by subject: every chlamydia ratio among heterosexual people is low (six of six), every chlamydia and gonorrhea rate among MSM is high (eight of eight), HIV among MSM is far too low, and HPV ratios fit.

## After the test: refitting the heterosexual γ

**Written on 18 December 2026, before the refit was run.** The rules above say nothing in the model changes *in response to a result while the test is being run*. The test is now reported, and what to do about its misses was left to the project owner, who decided to change one thing: refit the exposure elasticity for heterosexual people (`partner_exposure_elasticity`, the `all` row, which WSW share by assumption) with Natsal-2 added to the data it is fitted to.

**Why this and nothing else.** A held-out result is taken as a reason to change the model only where independent studies err in the same direction and an existing parameter, refitted by a rule fixed beforehand, can answer it. The heterosexual gradient meets that: eight of the nine chlamydia ratios by partner count that the model had not been fitted to are below observed, in four studies (Natsal-2, the Recall Study, Walker 2012, Aghaizu 2014). γ is one number, fitted until now to five ratios. HIV among MSM does not (both cohorts recruited men at higher risk than the national population the model is calibrated to), and nor does the urethra among MSM (too low in one cohort, level in another, too high in two). Those stay as tests and nothing is changed for them.

**The rules for the refit.**

1. **What it is fitted to:** the nine ratios of chlamydia prevalence between bands of partners in the past year in three national probability samples: NHANES 2007–12 (one ratio), Natsal-3 (four) and Natsal-2 (four). Natsal-2 is added because it is the same kind of measurement as the two the value was already fitted to. Nothing else is added: the cohorts with chlamydia *incidence* by new partners (Walker 2012, Aghaizu 2014, the Recall Study), the HPV ratios and herpes by lifetime partners stay out of the fit, so the fit and its tests are separated by kind of measurement.
2. **How:** exactly as before (network appendix §A2). The same likelihood (each observed ratio log-normal around the model's, with the standard error its 95% interval implies, averaged over draws), the same grid (γ from 0.05 to 1 in steps of 0.05, uniform prior), the same number of draws, people changing activity class at the sampled rate, and every other input as in the frozen model.
3. **The dataset row:** a PERT whose mode is the posterior mean to two decimals, and whose ends are the posterior's 95% range widened by half a grid step (0.025) at each end, to two decimals. It is adopted whatever it turns out to be, and whether or not any test improves.
4. **Nothing else changes:** not the MSM value, not the movement rate, no other input, no structure.
5. **Leave one survey out.** For each of the three surveys, γ's posterior is computed from the other two, and the left-out survey's ratios are predicted as the posterior-weighted geometric mean of the model's ratios over the grid. Reported: the γ each pair of surveys prefers, model ÷ observed for each left-out ratio, and how many are within a factor of two. This is the out-of-sample score for the fitted ratios, since none of the nine is a test any more.
6. **What becomes of the fair test.** The result above stands as the test of the model as frozen, and the appendix goes on showing it: the frozen model is the current dataset with the old γ row put back, shown beside the refitted one. From here on Natsal-2's four ratios are fitted rows. Five other rows of the test are heterosexual and move with γ (three HPV ratios in NHANES, two in the Recall Study): they were seen before the refit, which was made in the direction the Recall Study's would favour, so they are not independent evidence for the refitted model. The nine MSM rows do not depend on this value. Hechter 2022, not yet read, is kept for the refitted model.
7. **Reported whatever the outcome:** γ before and after; the leave-one-out table; the tests passed by the cohorts the model was built with, before and after; and every headline number that moves (risk by partner count for heterosexual people and WSW, and the strategy comparisons).

## Results of the refit

Run on 18 December 2026, after the rules above were committed (commit `79293c4`). Dataset v0.43 changes this one row and nothing else. Every number is from the network appendix (§A2, §A5, §A8) or the notebooks named.

**The value.** The nine ratios together give γ = 0.59 (95% range 0.50–0.70; Table A2.2), where the two surveys used until now gave 0.53 (0.40–0.65). The dataset row is a PERT of 0.48 / 0.59 / 0.73: the ends are 0.475 and 0.725 by rule 3, rounded half up to two decimals. The rule did not say which way an exact half rounds; the other way would give 0.47 and 0.72.

**The three surveys do not agree.** Each alone prefers a different value: NHANES 2007–12 0.45 (0.30–0.65), Natsal-3 0.62 (0.45–0.80), Natsal-2 0.72 (0.55–0.95). The ranges overlap, and the pooled value sits between them, so it is a compromise between surveys and not something all three point to.

**Leave one survey out** (Table A2.2): 7 of the 9 left-out ratios are within a factor of two.

| Left out | γ from the other two | Model ÷ observed for the left-out ratios |
|---|---|---|
| NHANES 2007–12 | 0.66 (0.55–0.80) | 2+ partners against 1: 1.71 |
| Natsal-3 | 0.58 (0.45–0.70) | women 2: 0.99; women 3+: 1.13; men 2: 2.20; men 3+: 0.55 |
| Natsal-2 | 0.53 (0.40–0.65) | men 2–4: 0.69; men 5+: 0.44; women 2–4: 0.57; women 5+: 0.68 |

The two outside are Natsal-3's men with two partners (2.20) and Natsal-2's men with five or more (0.44, the fair test's own miss). The errors run in both directions: NHANES is over-predicted by the British surveys' value, Natsal-2 under-predicted by the other two's.

**The heterosexual rows of the fair test, before and after** (Table A8.3; model ÷ observed). Only the first column is a test.

| Row | As frozen (γ 0.53) | Refitted (γ 0.59) | Status now |
|---|---|---|---|
| Natsal-2, men 2–4 against 0–1 | 0.69 | 0.78 | fitted |
| Natsal-2, men 5+ | 0.44 | 0.58 | fitted |
| Natsal-2, women 2–4 | 0.57 | 0.65 | fitted |
| Natsal-2, women 5+ | 0.67 | 0.90 | fitted |
| NHANES 2003–06 HPV, women 2 against 0–1 | 0.98 | 1.06 | seen before the refit |
| NHANES 2003–06 HPV, women 3+ | 1.03 | 1.16 | seen before the refit |
| NHANES 2013–14 HPV, men 2+ | 0.84 | 0.92 | seen before the refit |
| Recall Study, 1–3 new partners against none | 0.60 | 0.70 | seen before the refit |
| Recall Study, more than 3 | 0.23 | 0.32 | seen before the refit |

All six chlamydia ratios are still below observed, and the Recall Study's top band is still outside a factor of two. The refit moved each of them towards observed, by 0.08 to 0.23, and did not close the gap: NHANES holds the pooled value down. The HPV ratios moved up and stay close. The frozen column equals the committed result of the test row for row, so the 13 of 18 stands as the test of the model as frozen; the nine MSM rows are the same under both.

**The cohorts and surveys the model was built with** (network notebook Table 5.1; appendix Tables A5.1, A5.5): 52 of 58 within a factor of two, where it was 51; intervals overlap in 55 of 58, as before. The one gained is herpes among women with one lifetime partner in NHANES 2005–08 (2.0 times observed, just inside; men are still outside at 2.4). The five Health in Men misses are untouched, as is every MSM row. The three incidence ratios in the two cohorts of young women move from 0.53, 0.81 and 1.03 times observed to 0.63, 0.93 and 1.34: two closer, one further and now on the high side.

**What else moved** (v0.42 → v0.43).

- *Risk by partner count* (network notebook Table 1.1, no routine testing). At five new partners a year, any infection except HPV: women 36% → 42%, men 32% → 36%, WSW 16% → 18%. Twenty partners against two: women 2.1 → 2.3, men 2.1 → 2.4, WSW 1.7 → 2.1. MSM unchanged. WSW take the heterosexual value by assumption, so their numbers moved on evidence from heterosexual surveys only.
- *Calibration multipliers* fell a little (appendix Table A3.1): heterosexual chlamydia 3.7 → 3.5, gonorrhea 8.3 → 7.4, syphilis 4.3 → 3.7, trichomoniasis 11 → 9.8.
- *Strategy comparisons* hardly moved (strategy notebook Table 2.1; QALYs, 2026 biomedical ÷ the 2016 ideal): at perfect adherence women 1.24 → 1.24 and men 1.23 → 1.25; at realistic adherence 0.64 and 0.73 → 0.64 and 0.74; WSW 0.55 at both. The levels behind them rose with the network's (heterosexual, any infection except HPV, 15–41% → 17–48% a year; Table 7.2).
- *The other versions of the model* (appendix Tables A2.4, A2.5, A5.5) were scanned again with Natsal-2 in the likelihood. With nobody changing class the surveys now prefer 0.45 (47 of 58 tests); with established partners as well, 0.7 (50).

**What this does and does not show.** Adding a third survey of the same kind moved γ up by 0.06, well inside the old row's range, and every result that depends on it moved in the direction the held-out studies asked for. The out-of-sample score for the fitted ratios is 7 of 9. It leaves the heterosexual gradient without an independent survey test: all three national surveys of chlamydia by partner count are now fitted, and what still tests it is two small cohorts of young women, the Recall Study (seen before the refit, still low) and the HPV and herpes ratios. Hechter 2022 is kept for the refitted model.

## Screening

Every candidate in the table below that could be obtained was read against the criteria on 18 December 2026.

**Included** (12 test rows):

| Cohort or survey | Compared with | Rows that are tests | Other rows |
|---|---|---|---|
| Natsal-2, Britain 1999–2001, ages 18–44 (Fenton 2001): chlamydia in urine by partners in the past year, about 31 infections in men and 31 in women | heterosexual, 2006 | 4: bands 2–4 and 5+ against 0–1, each sex | 6 levels (another country: context) |
| NHANES 2003–06, women aged 18–59 (Hariri 2011): high-risk HPV by partners in the past 12 months | heterosexual, 2006 | 2: bands 2 and 3+ against 0–1 | 3 levels (context) |
| NHANES 2013–14, men aged 14–59 (Gargano 2017): high-risk HPV on penile swabs by partners in the past 12 months | heterosexual, 2016 | 1: 2+ against 0–1 | 2 levels (context) |
| AMPrEP, Amsterdam 2015–18 (Hoornenborg 2019; van den Elshout 2024): 367 people starting PrEP, tested every three months at three sites, 682 person-years | MSM, 2016, quarterly testing, calibrated to prevalence at enrolment | 5: diagnoses per 100 person-years of anal, urogenital chlamydia and anal, urogenital, pharyngeal gonorrhea | 6 enrolment prevalences (calibrated to); the same 5 rates and syphilis under United States calibration (unscored) |

Left out of AMPrEP's test rows, for reasons of design: pharyngeal chlamydia (29 positive tests, under the 30 the size rule asks for) and syphilis (the model sets syphilis from diagnoses a year, not from a prevalence, so it cannot be calibrated to the five cases found at enrolment; shown under United States calibration only).

**Do not meet the criteria** (each has an entry in `EXCLUDED_REFERENCES.md`):

- Add Health wave III (Miller 2004, Miller 2005) and NHANES 1999–2008 chlamydia (Datta 2012): prevalence with no bands by number of partners.
- NHANES 2003–04 HPV (Dunne 2007): the same participants as part of Hariri 2011, and any-type HPV only.
- HPTN 061 (Koblin 2013): 28 HIV infections.
- AMPrEP trajectories (Jongen 2023): groups by STI trajectory, no partner bands; the cohort is included through the two papers above.
- Engage (Lambert 2026): the outcome mixes laboratory and self-reported diagnoses, and only adjusted ratios are given.
- SPANC (Wong 2022): bands are receptive anal partners with and without condoms, not partners.
- EPIC-NSW (McManus 2020): test positivity per quarter, with no person-time rates and no prevalence at enrolment by site.
- US PrEP Demonstration Project (Liu 2016) and the Seattle PrEP clinic (Montaño 2019): shares of participants diagnosed, with no person-time rates by site.

**Not yet read**, because no copy could be obtained: Kaiser Permanente Southern California (Hechter 2022), InvolveMENt (Kelley 2015) and the English cohort of young women (Scott LaMontagne 2007). If obtained they are judged by the same criteria and run against the same frozen model.

## How cohorts are found

A structured search, not a systematic review: PubMed queries for each population and design (listed below), plus the cohorts already named as candidates in `docs/network_model.md` (open questions 5 and 10) before this was written: United States MSM cohorts with incidence by body site, the Amsterdam cohort, the iPrEx placebo arm, heterosexual clinic cohorts, and HPV by number of partners in United States surveys. Every hit that meets the criteria is included, up to about a dozen cohorts; if there are more, the largest are taken for each population.

**The queries**, run on PubMed on 17 December 2026, sorted by relevance; the first 14 hits of each were screened by title and abstract.

1. `(chlamydia OR gonorrhea OR trichomonas) AND incidence AND ("number of partners" OR "number of sex partners" OR "new partners") AND cohort AND (women OR heterosexual) AND (United States OR United Kingdom OR Australia OR Netherlands) NOT review[pt]`
2. `National Longitudinal Study of Adolescent Health AND (chlamydia OR trichomoniasis OR gonorrhea) AND prevalence AND young adults`
3. `NHANES AND (papillomavirus OR herpes simplex virus type 2 OR chlamydia) AND prevalence AND "sex partners" AND ("past year" OR "past 12 months")`
4. `Natsal AND chlamydia AND prevalence AND partners AND urine`
5. `(women who have sex with women OR lesbian) AND (trichomonas OR papillomavirus OR herpes OR bacterial STI) AND ("number of female" OR "female sex partners" OR "female partners") AND (prevalence OR incidence)`
6. `men who have sex with men AND (chlamydia OR gonorrhea) AND incidence AND "number of partners" AND (rectal OR urethral OR pharyngeal) AND cohort`
7. `pre-exposure prophylaxis AND men who have sex with men AND sexually transmitted infections AND incidence AND (rectal OR pharyngeal) AND United States AND cohort NOT review[pt]`
8. `Amsterdam AND men who have sex with men AND (chlamydia OR gonorrhoea OR syphilis) AND incidence AND (partners OR determinants) AND cohort`
9. `men who have sex with men AND HIV incidence AND "number of" AND partners AND (placebo OR cohort) AND (iPrEx OR HPTN OR vaccine trial OR Amsterdam)`

## Candidates

Found by the search on 17 December 2026 and judged from titles and abstracts only. Each still has to be read against the criteria above; one that fails is logged with the reason. "Open" means a copy can be fetched without library access.

| Population | Cohort or survey | Paper | Identifier | Copy |
|---|---|---|---|---|
| MSM | AMPrEP, Amsterdam 2015–20: PrEP users tested quarterly | van den Elshout 2024, PLoS Med | PMID 38718068 | open |
| MSM | the same, first two years | Hoornenborg 2019, Lancet HIV | doi 10.1016/S2352-3018(19)30136-5 | to fetch |
| MSM | the same, who gets the infections | Jongen 2023, AIDS | PMID 37503635 | open |
| MSM | EPIC-NSW, New South Wales 2016–18: PrEP users | McManus 2020, JAMA Netw Open | PMID 33355675 | open |
| MSM | Engage, three Canadian cities 2017–23 | Lambert 2026, BMJ Open | PMID 42191194 | open |
| MSM | SPANC, Sydney 2010–15: anal HPV by partners | Wong 2022, Sex Transm Infect | PMID 33727339 | open |
| MSM | US PrEP Demonstration Project 2012–15 | Liu 2016, JAMA Intern Med | PMID 26571482 | open |
| MSM | InvolveMENt, Atlanta 2010–14 | Kelley 2015, AIDS Res Hum Retroviruses | PMID 25719950 | open |
| MSM | Seattle PrEP clinic | Montaño 2019, AIDS Behav | PMID 30117076 | open |
| MSM | HPTN 061, six US cities 2009–11: HIV | Koblin 2013, PLoS One | PMID 23922989 | open |
| MSM | Kaiser Permanente Southern California 2014–18: PrEP users | Hechter 2022, J Acquir Immune Defic Syndr | doi 10.1097/QAI.0000000000003015 | to fetch |
| Heterosexual | Add Health wave III, US 2001–02: chlamydia, gonorrhea | Miller 2004, JAMA | doi 10.1001/jama.291.18.2229 | to fetch |
| Heterosexual | the same: trichomoniasis | Miller 2005, Sex Transm Dis | doi 10.1097/01.olq.0000179874.76360.ad | to fetch |
| Heterosexual | Natsal-2, Britain 2000: chlamydia | Fenton 2001, Lancet | doi 10.1016/S0140-6736(01)06886-6 | to fetch |
| Heterosexual | NHANES 2003–04, women: HPV | Dunne 2007, JAMA | doi 10.1001/jama.297.8.813 | to fetch |
| Heterosexual | NHANES 2003–06, women: HPV | Hariri 2011, J Infect Dis | doi 10.1093/infdis/jir341 | to fetch |
| Heterosexual | NHANES 2013–14, men: HPV | Gargano 2017, J Infect Dis | doi 10.1093/infdis/jix057 | to fetch |
| Heterosexual | NHANES 1999–2008: chlamydia | Datta 2012, Sex Transm Dis | doi 10.1097/OLQ.0b013e31823e2ff7 | to fetch |
| Heterosexual | Young women in England, about 2002–04: chlamydia incidence | Scott LaMontagne 2007, Sex Transm Infect | PMID 17050567 | open |
| WSW | none found | | | |

Already ruled out from the abstract: the iPrEx trial (most sites were not in high-income countries); Chow 2021, throat infections among MSM in Melbourne (seven incident infections); Janulis 2023, the RADAR cohort in Chicago (odds ratios per added partner, no bands).
