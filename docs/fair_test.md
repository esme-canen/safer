# A test of the network model on cohorts it has not seen

Written on 17 December 2026, before any of the cohorts below was compared with the model. The project's owner asked for the test; the rules are Claude's and have not been reviewed.

## Why

Nearly every correction to the network model's inputs since dataset v0.22 was chosen after seeing which validation tests failed. The model now comes within a factor of two of most of them, but that is weaker evidence than it looks: a model adjusted to fit a set of cohorts will fit that set. This test asks how it does on cohorts that played no part.

## Rules

1. **The model is frozen.** Predictions come from dataset v0.39 and the code at the git tag `fair-test-frozen`. Nothing in the inputs or the structure changes in response to a result until the whole test has been reported. A change made afterwards is marked as made after this test.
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

## How cohorts are found

A structured search, not a systematic review: PubMed queries for each population and design, listed with the results in the network appendix when the test is reported, plus the cohorts already named as candidates in `docs/network_model.md` (open questions 5 and 10) before this was written: United States MSM cohorts with incidence by body site, the Amsterdam cohort, the iPrEx placebo arm, heterosexual clinic cohorts, and HPV by number of partners in United States surveys. Every hit that meets the criteria is included, up to about a dozen cohorts; if there are more, the largest are taken for each population.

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
