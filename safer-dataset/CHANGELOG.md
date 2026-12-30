# Changelog — Safer STI risk parameter dataset

One section per dataset version, newest first. Every change to the data (`scripts/build_dataset.py`, `data/strategies.yaml`, `data/network.yaml`, `data/scenarios.yaml` since v0.47, and `data/couple_targets.yaml` since v0.49) gets a new version and a section here. The [README](README.md) describes the dataset as it stands.

## v0.53

Treatment that sometimes fails, in the scenario model alone. Five new rows and five new sources, and the model's open question 1 loses one of its three untouched parts. Nothing in the strategy or network model changes, and this version moves no figure of theirs. The scenario notebooks had not been run again when it was committed.

**The notebooks, 30 December 2026.** All six were executed on this version. They take in v0.49 to v0.53 at once: the strategy and network ones move because of chlamydia's transmission per act (v0.52), and the scenario ones because of everything since v0.46. The scenario notebooks have sections on a partner of known status and on notification for the first time (§5 and §7; appendix §A10). The strategy appendix has one new variant, chlamydia's assumed transmission in oral sex cut by the same factor as the vaginal value (Table A6.4), and its variant with established partners uses an exposure elasticity of 0.75, the value that fits it best now. The network appendix's "as frozen" tables (§A8) put back both inputs changed since the fair test. No data changed.

**Data.**

- **`data/parameters.csv`**: a new group `treatment` with five rows of **`treatment_failure_share`**, the share of courses of treatment of a diagnosed curable infection that leave the person still infected: chlamydia PERT(0.03, 0.08, 0.13), grade C, derived; gonorrhea PERT(0.005, 0.02, 0.08), C, derived; trichomoniasis PERT(0.03, 0.069, 0.12) in women, C, derived, and PERT(0.07, 0.126, 0.20) in men, X, extrapolated; syphilis PERT(0, 0.02, 0.08), X, assumed and the weakest of the five. These are *use*-effectiveness figures where any exist, not trial efficacy: what fails in the field is adherence, re-exposure counted as failure and the drug, and no study here separates them. Each row's note gives the arithmetic.
- **`data/sources.csv`**: four new sources, all with open full texts. `kissinger2016_azithro_failure` (the azithromycin arm of a chlamydia treatment trial, reclassified), `batteiger2010_ct_repeat` (210 adolescent women followed quarterly with ompA genotyping, which separates failure from re-infection: use-effectiveness 92.1%), `geisler2015_ct_trial` (directly observed treatment, which bounds the drug's own contribution), `howe2017_tv_meta` (meta-analysis of metronidazole for trichomoniasis, single dose against multi-dose), and `tu2011_ct_markov`, which fits this model's own arithmetic — a treated infection that persists, a new one, or neither — to 1,173 quarterly tests of the same cohort as Batteiger 2010 and puts failure at 9.6%. Its wide upper tail is not taken into the range; its per-act figure for chlamydia is recorded in `EXCLUDED_REFERENCES.md` and in `docs/dev/model_choices.md`, since it runs against the v0.52 cut.
- **`EXCLUDED_REFERENCES.md`**: Batteiger 2010's entry in section 10 is now marked as used in part, for this share, and its note is corrected: treatment failure **raises** repeat infection, where the note had it lowering the figure the model was already too high on. Its findings on immunity and on the different-genotype share are still not used.
- 497 rows (492), 294 sources (289), 163 targets.

**What reads it.** The scenario model alone (`lib/safer/scenario/`). The strategy and network models still have treatment always work, so a named person's curable infections now last longer than those of the population type they are read from — a stated limitation, and the reason `ScenarioRun(treatment_fails=False)` exists.

**In the model** (`docs/scenario_model.md`, change 14; `docs/dev/scenario_code.md`). A failed course clears nothing and the infection goes on at the same rates, so it can be found again. Each diagnosis is a coin of its own: `ScenarioRun._with_failure` multiplies the expected duration by 1/(1 − det × f) and takes the share of endings that are a diagnosis to det(1 − f)/(1 − det × f), which keeps the rate of ending above the rate of ending in a diagnosis, as the engine needs. It is **one course a person**, which clears every site it covers or none of them; with `treats="person"` that is all their sites, with `treats="site"` the site found. `tell: true` keeps its meaning as a bound: there a diagnosis clears everyone, treatment included.

**What it leaves out.** In the arithmetic the notice of a diagnosis rides on the rate of diagnosis, which the share that fails thins, so a failed course sends no notice. The simulation has the exact process (`sim.py`, `_Group.failing`), so the two together price it.

## v0.52

One value: chlamydia's transmission per act of vaginal sex, cut by a factor of about 2.2. It is the **one change made because of the test on studies of couples**, which is closed, and the project owner asked for it to be documented as such: an accurate model matters more here than a pre-specified one, as long as the places where that rigour was given up are named (`docs/scenario_tests.md`, the record of 28 December 2026). Also one decision of the owner's about HIV in the scenario model, which moves almost nothing.

**Data.**

- **`data/parameters.csv`**: chlamydia `per_act`, vaginal, from PERT(0.04, 0.10, 0.17) and PERT(0.02, 0.07, 0.15) to **PERT(0.019, 0.046, 0.067)** and **PERT(0.013, 0.032, 0.047)**; `basis` from `measured` to `derived` on both, because nothing has ever measured a per-act probability for chlamydia. Sources now lead with `althaus2015_sex_acts` and add `althaus2012_ct_models` (which was in the file and cited by no row).

  The old value came from one fit (Althaus 2012: 9.5%, IQR 6.0–16.7%, with one act assumed every five days), while the dataset's 86 acts a year in an established partnership come from another (Althaus 2015, which counted them in Natsal-2). The two are not compatible, and a per-act value fitted at a low act rate, used at a high one, gives an established couple about twice the risk the studies of couples observed. The value now comes from the same fit as the act rate: 3.0% (1.9–4.1%) per act, which covers protected acts too, so it is divided by 1 − 0.378 × 0.91 to give 4.6% per unprotected act. The high end is the largest of the three per-act rates Althaus 2012 (J R Soc Interface) fitted to Natsal-2000 with three models harmonised on one set of behaviour data (Kretzschmar 4.4%, Turner 3.5%, ClaSS 2.2%), adjusted the same way; the low end is Althaus 2015's own lower limit taken at face value. The row key does not change, so no draw stream is re-seeded and every comparison stays paired.

  **Not changed:** the anal and the three WSW chlamydia rows, which are extrapolations from the old vaginal value and keep it (`_CT_PRE_V052` in `build_dataset.py`). Rescaling them would raise the MSM chlamydia multiplier from about 16 to about 27 and move every MSM result the fair test bears on, and nothing in the derivation speaks to rectal infection or to sex between women. Their notes now say they are assumptions standing on their own. The heterosexual exposure elasticity was not refitted either, although the fit would now prefer about 0.62 against the row's 0.59.

  The owner's own reading of the miss — that couples keep using condoms, for contraception as much as for infection — was tested first and is not the cause: NSFG puts condom use inside an established heterosexual partnership at 0.143 of acts (0.136–0.152, n = 25,913), 0.120 after this dataset's over-reporting factor, so couples do keep using them, and the motive is largely contraception: Nasrullah 2017 finds that married or cohabiting people who used a condom at last vaginal sex more often give preventing pregnancy alone as the reason, where unmarried people give pregnancy and infection together; but four couples in five use none at all and one in six uses one every time, so the shape of that distribution caps what a couple condom row could do at 0.85 of the no-condom figure, where this miss needs 0.48. Golden 2005 is in any case already entered at 0.251 of acts. A condom row for couples is logged in `TODO.md` as realism for later, kept apart so that two changes cannot pay for the same gap.

- **`EXCLUDED_REFERENCES.md`**: a new section 10 with everything weighed against this value and set aside, every entry marked †, several of them contradicting the model as it stands (Clad 2001's 35% concordance in community couples; Batteiger 2010's 92% treatment effectiveness and its finding that about half of repeat infections are a different strain; Tu 2011's lower per-encounter figure; and the published work saying a constant per-act probability is the wrong shape in both directions at once). Two entries in section 9 whose reason was that the scenario model left HIV out of notification were corrected: it is in it since v0.50.
- 492 rows, 289 sources, 163 targets, as in v0.51.

**Model.** One change to the scenario model, the project owner's (change 12 in `docs/scenario_model.md`): **nobody in a named group has HIV without having said so.** Someone who has not said that they have HIV does not know it, or knows it to be negative. Until now a named partner could be a carrier who had said nothing — about 14% of named MSM without PrEP. What anyone carries *unknowingly* is unchanged.

**What moved.**

- *The chlamydia value.* Everywhere chlamydia is caught in vaginal sex, and nowhere else. In the strategy model's fixture (`tests/fixtures/risk_regression_v0.25.json`, regenerated) per-partner chlamydia falls to 0.59–0.86 of its earlier value in the 16 heterosexual cells, untreated days do not move, and the 24 MSM cells are identical. `reference_output.csv` was rerun. Every gonorrhea, trichomoniasis and syphilis figure in the couple comparisons is unchanged to four decimals.
- *The network model* (200 draws, heterosexual system, 2026). The prevalence fit does not break, because a multiplier is solved in every draw so that each survey prevalence is reproduced: what moves is how large a multiplier the fit needs. Chlamydia's goes from **3.57 to 5.20**, and the two that take the geometric mean of the system's multipliers (hepatitis B, HIV) from 4.50 to 4.78. Every other multiplier is identical. One person's annual chlamydia, unscreened, rises at low partner counts and falls at high ones, because the multiplier acts on exposure at every count: for a woman 0.074 to 0.083 at one new partner a year (+13%), 0.104 to 0.113 at two, 0.150 to 0.147 at five and 0.227 to 0.205 at fifteen (−10%); for a man +16%, +11%, +1% and −7%. The main count moves by at most 9% in the same direction. So the model's chlamydia gradient is flatter than before, which is why the γ fit would now prefer about 0.62; it was left at 0.59 (`docs/fair_test.md`).
- *The simple calculation*: over its encounters with one infected new partner (2006, realistic condom use) the chance of catching chlamydia falls from 0.30 to 0.20 for a woman and from 0.25 to 0.17 for a man. Lewis 2021 measured 0.32 (Natsal-2) and 0.35 (NHANES) one way and 0.21 and 0.05 the other, so the row is still within a factor of two of the male-to-female figures, which it used to match.
- *The studies of couples*, reported and not part of the closed test (a chain written independently of the program, 300 draws): the chlamydia arms fall by roughly half, two of the misses come inside the agreed factor of two, and the two that stay are *differences* against a treated-partner arm the model puts far too low, because treatment never fails in it. The figures are in `docs/scenario_tests.md`.
- *The HIV decision.* No scenario's median risk of HIV or days unaware moves by more than 0.5% (220 scenario-and-place keys, both calculations, 200 draws); the largest single-draw moves are 0.56% and 3.3%; the main count of infections moves by less than one part in a million; the five HIV figures of the studies of couples are identical to six decimals.

- *Two tests needed adjusting*, both because the new value makes figures smaller, not because anything is wrong: a hand-written read-out chain's "nobody left the study" came to 1 ± 2e-16 and is now compared with a tolerance, and the check that a group followed from its beginning differs from the same group in the long run moved to a draw where it still does (half the draws part the two by well over the test's six standard errors; the one it used no longer does for that group).

The notebooks have not been run again.

## v0.51

What was left to do in the scenario model before the studies of couples are compared with it. Data: two inputs that a tool might ask about, and the notification figures of five studies. Code: HIV is followed in a new way. No row of `parameters.csv` changes. No value of the model has been computed for any study.

**Data.**

- **`data/scenarios.yaml`**: two more inputs, 39 in all. Both are judged on days infected from `group_two_open_tests_notify_usual`, at the lowest and the highest value of the rows of v0.50. `chance_of_notifying` (30) takes 0.25 and 0.95, the ends for a casual partner, for notifying and for passing a notice on. `treated_at_once` (31) takes 0 and 1. They were named in `docs/scenario_model.md`, "Partners notifying each other: fixed before the numbers", before anything was evaluated. No scenario changes.
- **`data/couple_targets.yaml`**: the couples of five studies get what their own papers report about notification, for diagnoses before the study and for later ones during it. The usual values become a repeat for them. The rule is the project owner's: what the paper reports, otherwise the usual values. That it covers these figures, and how they were worked out, is Claude's reading. The reasons are in `docs/scenario_tests.md`, "Settled before the freeze".

  | Study | Notified | Goes for care, if notified |
  |---|---|---|
  | Golden 2005 | 0.783 | 0.691 |
  | Kissinger 2006 | 0.877 | 0.803 |
  | Whittington 2001 | 0.843 | 0.746 |
  | Schillinger 2003 | 0.748 | as usual |
  | Schwebke 2010 | as usual | 0.31, a floor |

  No figure of a study, no role and no count changed: 48 candidates and 60 comparisons.
- 492 rows, 289 sources, 163 targets, as in v0.50.

**Model.** Three changes to the scenario model, in the parent repo's `docs/scenario_model.md`.

- *A diagnosis of HIV is for good*, with notification and without (change 11 there). Before, someone diagnosed could catch HIV again, which was a mistake. A named person may also have known of their HIV when they joined, and then doesn't catch it or pass it on. Nobody who takes PrEP or has a recent negative test is one of them.
- *Someone whose HIV is found because of a notice notifies all their partners too.* This is Claude's reading of the owner's rule that people with HIV tell their partners, made after trial figures for the other rule had been seen. It moves your risk only in the line of four.
- *New functions*: how far usual notification gets, as a share of what perfect notification does (`run.share_of_perfect`), and the five variations of it (`describe.variations`).

**What moved.** Nothing in the strategy and network models: every row and its draws are identical, and so is `reference_output.csv`. In the scenario model only HIV and the totals that contain it. All 59 scenarios were run in every place, in both calculations, before and after (trial runs on 200 draws). Every other figure is the same to the last digit.

- Your risk of HIV from a new partner who has a long-term partner is 0.61 times what it was for MSM, 0.73 for men with female partners and 0.85 for women with male partners. The two no longer reinfect each other.
- For MSM it rises by 7% to 14% with an established partner who has outside partners when you have none, and with a new partner tested in the last week. With other new partners it rises by 2% to 3%. The older calculation took off a share for men who already have HIV, which does not hold for men on PrEP.
- In lines of three and four people it is 0.91 to 1.05 times what it was. 172 of the 220 rows move by less than 0.5%, or have no risk of HIV.
- The days you have HIV without knowing it move only where people notify each other: 0.88 times as many for MSM in the line of four under *usual*, and by less than 3% elsewhere.
- The main count of infections moves by at most 0.2% (1.5% in the simple calculation), and no verdict on the measure of a scenario changes. Two verdicts on HIV alone do, both for a new partner who has a partner. The table is in the parent repo's `docs/scenario_model.md`, change 11.

The notebooks have not been run again.

## v0.50

People in the scenario model can notify their partners about a positive test. The project owner decided that they do and what follows from it (27 and 28 December 2026). The values, how they were derived and the details of the process are Claude's work, not reviewed by the owner. All of it was fixed in `docs/scenario_model.md`, "Partners notifying each other: fixed before the numbers", before any scenario was evaluated with it. This version puts those values and scenarios into the dataset and changes none of them.

**Data.**

- **Eight rows in a new group, `notification`.** Five chances: that someone diagnosed notifies a main partner (`partner_notified_main`, 0.50 / 0.85 / 0.95 for lowest, usual and highest) or a casual one (`partner_notified_casual`, 0.25 / 0.65 / 0.95); that a partner who was notified goes for care (`partner_care_main`, 0.50 / 0.80 / 0.90; `partner_care_casual`, 0.25 / 0.50 / 0.80); and that the partner of someone diagnosed, once seen, is treated without waiting for a result (`partner_treated_at_once`, 0 / 0.90 / 1). Three delays in days, which only the simulation reads and which are not drawn: `days_to_notice` (0 / 2 / 14, assumed), `days_notice_to_seen` (1 / 3 / 7) and `days_test_to_treatment` (5 / 7 / 8).
- **The two chances of being notified are a judgement.** The five studies with a figure for each kind of partner disagree: from 0.53 to 0.93 for main partners and from 0.03 to 0.95 for casual ones. The usual value lies half way between the median of all five and the mean of the two that count only partners who could be reached. No study found anything near the casual one.
- **16 new sources.** Eleven are behind the eight rows. Ten of those have a full text in the local cache; Hall 2025, behind the days from the notice to being seen, was read as an abstract only. The other five are behind what the couples of the studies get, and all have a full text: Hammar 1972 and Ramstedt 1991 (tracing in Sweden), a CDC report of 2009 and Holt 2014 (how often people are tested), and Taleghani 2019 (notification in Africa). No study that the scenario model is tested on is among the 16.
- **`data/scenarios.yaml`**: 17 new scenarios, at the end of the list. Two are `group_two_open_tests` with partners notifying each other seldom (`poor`) and as people usually do (`usual`). Three groups are new, each with nobody notified, `poor`, `usual` and everyone treated the same day. The couple `couple_theirs_known_2` gets the last three. 59 scenarios in all, 220 over the places (42 and 152 before). None of the older ones is changed, nor is any input.
- **The file's format.** `tell` can be `poor`, `usual`, or one of these with something changed, as in `{setting: usual, onward: 0.45}`. A partnership can state `partner: main` or `partner: casual`, and has to where its `encounters` is a number and people notify.
- **`data/couple_targets.yaml`**: the couples of the studies get routine tests and notification. The owner decided that they should be those to be expected of each study's population. The values are Claude's, not reviewed by the owner, and were entered before any value of the model was computed for a study. What each study gets and why is in `docs/scenario_tests.md`, "Testing and notification in each study".
  - *Notification.* Nearly every couple gets the usual values for a main partner before the study. Two studies have their own: gonorrhea in Lycke 1980, where Swedish law had partners traced (0.95 notified, 0.90 of those go for care), and Bochner 2017, in African clinics (0.53 and 0.25). Herpes and HIV get none, because it would change nothing. People who had just been treated notify nobody about that infection, and may about later ones. In Gray 2025 and Kenyon 2017 every finding of a visit can be notified.
  - *Routine tests*, by a new row in rule 15: 365 days divided by the share of such people tested in a year, where a survey gives it. American women get 1,440 days in six studies and 880 in Niccolai 2011 (none before); Australian men 990, and 640 with HIV (365 before). Nobody has a routine test for trichomoniasis.
  - *Repeats* with other settings of notification and other intervals. They are shown and not counted.
  - *Three misses are no longer marked as certain:* Schillinger 2003, Drumright 2004 and Jennings 2004, by the person's own partners. With notification an outside partner can also lead to an old infection being cleared. One mark is left, on Kissinger 2006's trial.
  - *The format.* `tell` has `before`, `during`, `from` and `how`, and `by_infection` where one infection differs. `from` can be `usual row` or `not applicable`. `repeats` takes `tell` and `testing_interval_days`.
  - *Figures of their own.* Five studies print how many patients notified a partner, or how many partners were treated (Golden 2005, Kissinger 2006, Whittington 2001, Schillinger 2003 and Schwebke 2010). Their couples keep the usual values, and the figures stand beside them. Which to use is open with the owner (`docs/scenario_tests.md`).
  - No figure of a study and no role changed. The file still has 48 candidates and 60 comparisons.
- 492 rows, 289 sources, 163 targets (484, 273 and 163 in v0.49).

**What moved.** Nothing in the strategy and network models: every older row and its draws are identical, and so is `reference_output.csv`. The populations are solved again on first use, because their cache is filed under a hash of the dataset.

In the scenario model, no figure of a scenario in which nobody notifies has moved. In the one older scenario in which everyone does, `group_two_open_tests_tell`, HIV and the totals that contain it move, because a diagnosis of HIV is now notified too. Every scenario has one new output, the days of having HIV without knowing it (`days_unaware_hiv`). The notebooks have not been run again.

## v0.49

The studies of couples that the scenario model will be tested on. The project owner asked for the models to be checked on observed data and approved the rules of this test (27 December 2026). The choice of studies, the readings of the rules, the figures and the way each study is described to the model are Claude's work, not reviewed by the owner. **No value of the model has been computed for any of them.** Two couples from the model's own scenarios, read out to see how much telling partners could matter, came close to the comparisons of Kenyon 2017 and Gray 2025. What was printed pointed to the model missing both, so they stay in the count, and the total is given again without them (`docs/scenario_tests.md`, the record under rule 2). The rules ask for the figures to be committed first. This commit does not open the test: the model is frozen for it by a later one, after notification of partners is built, which the owner asked for (`docs/scenario_tests.md`, the record under rule 2).

**Data.**

- **`data/couple_targets.yaml`**, new: 48 candidates, 60 comparisons. 20 are tests, from 12 studies. 20 are consistency checks, because the study is behind an input. 20 are listed: shown and not counted. The outcome of four tests is certain before the model is run, and they are marked. Each has the observed figure with its interval and counts, the paper's own words, the situation, the visits and body sites, and the reason for its role.
- **What is left untested:** herpes and HIV from a partner of known status, HPV by time together, trichomoniasis and syphilis in both partners, both partners of male couples, and women with female partners.
- **18 new sources**: 17 papers, each read in its own text, and one supplement. No parameter rests on any of them.
- **`EXCLUDED_REFERENCES.md`**, section 8: the studies that are listed or could not be read, with the reason. Four older entries now say what became of the study (Cornelisse 2017, Golden 2005, Kenyon 2017, Mujugira 2013).
- 484 rows, 273 sources, 163 targets (484, 255 and 163 in v0.48). `parameters.csv` is unchanged.

**What the papers changed.** Several differ from the notes the rules were written from.

- *Lin 1998* was expected to be a test and is listed: 97 of the 603 partners named were examined.
- *Weir 2015* doesn't say which body sites were sampled. *Schillinger 2003*, as a trial, doesn't give the share of partners treated. *Nyitray 2014* counts only types a partner already carried. All three are listed.
- *Seven papers* compare people by their own new or other partners, which the table of candidates had not named. Six of these comparisons are tests. Three of the six found fewer infections among people with other partners, which the model can't give. Where everyone had just been treated, the two groups differ from that day on, and have the paper's own number of partners before it.
- *Schwebke 2010* is a test once its two visits are chained, as Whittington 2001's are: 28 infections, and more of them where more partners were treated. The share of partners treated is 71.5% in the group given medicine for them, not the 79.9% to whom it was delivered. The visit a week after treatment is a test of cure: it counts nothing, and whoever is positive there leaves.
- *Mujugira 2013* is a consistency check through Magaret 2016, on the same couples. It found no benefit from daily therapy, against the model's input.
- *Cornelisse 2017*: the supplement was found. Its tables cover the 416 couples without symptoms in the urethra, not all 473, and don't give concordance at any site.
- The DOI given for Hernandez 2008 in `docs/scenario_tests.md` was wrong and is corrected.

**Model.** Two changes to the scenario model were made before the test, neither of which a comparison with a study uses. The headline of a group that someone new joins uses what the group holds on that day instead of an approximation, for the curable infections. Days infected and infections a year are those of the coming year in new groups too. They are recorded in `docs/scenario_tests.md` under rule 2 and in `docs/scenario_model.md`.

**What moved.** Nothing in the strategy and network models: every row and its draws are identical, and so is `reference_output.csv`.

## v0.48

Three changes to the scenario model's data, each after a decision of the project owner (27 December 2026): how many partners the people in a scenario have, that couples start with some infection from before they met, and that suppressed HIV is not transmitted. The owner decided what should hold. The values, where to take them from and how to write them down are Claude's work, not reviewed by the owner. How each changed the model is in the parent repo's `docs/scenario_model.md`, "Changes made after the numbers were seen" (6 to 8).

**Data.**

- **`hiv_suppressed_relative_transmission`** is now one row, a point at 0, for every population and act; basis `scenario`, grade X, which stands for a stated assumption. It is the owner's decision: suppressed HIV is not transmitted, as the public health message says. It replaces two rows with 0 as the most likely value and an upper limit, the most the studies could rule out. Those limits are kept here and in the row's note for the record: 0.0063 of the untreated rate per act for men with male partners (PARTNER2 and Opposites Attract) and 0.064 for heterosexual couples (PARTNER and HPTN 052 before its interim analysis). They measure how much was observed, and no infection was seen in any of the four studies. The derivation is under v0.47 and still computed and checked in `build_dataset.py`.
- **`data/scenarios.yaml`** has a new part, `counts`: new partners a year by the kind of person described, in place of a round five for everyone. A scenario names them by a word (`few`, `usual`, `many`; `before`; `sees_others`), and each person gets the figure of their own kind, so a woman's male partner has the men's. The table with every source and what is assumed is in `docs/scenario_model.md` (change 6).
  - The three dating scenarios are renamed `dating_few`, `dating` (the reference) and `dating_many`.
  - `couple_yours_5` and `couple_theirs_known_5` are for MSM only. 42 scenarios, now 152 over the places (158 before).
  - Everyone in a couple or a group has a stated past.
  - A label can be written `by_place`. WSW labels no longer speak of condoms, which the model does not have between women.
  - 37 inputs (36 before): `ongoing_partner_sees_others` is new. The levels that are numbers of partners come from `counts`. Eight inputs are judged on `dating_few` where they were on `dating_2`. `partner_outside_partners` has no level of fifteen any more.
- **`data/nsfg_partner_counts.csv`**, new, written by `derive_nsfg.py` beside `nsfg_partnerships.csv`: new partners a year among people who are dating, people who see someone besides the partner they live with, people with several ongoing partners, and people about to start a relationship, by sex, with 95% intervals that respect the survey's strata and clusters. The survey describes three partners at most, so the file gives two means: one that takes the others to be new, one that takes them to be new as often as the described ones. `nsfg_partnerships.csv` is unchanged.
- **One new source**, Rosenberg 2011 (`rosenberg2011_msm_partners`, read in full): men who have sex with men had a median of 5 casual partners in the past year without a main partner and 2 with one (15 US cities, 2003 to 2005).
- **Two entries in `EXCLUDED_REFERENCES.md`** (section 4), from the local full-text copies: Nyitray 2014, which suggests immunity to HPV within couples, and Golden 2005, in which some women tested positive after treatment without having had sex. The model has neither.
- 484 rows, 255 sources, 163 targets (485, 254 and 163 in v0.47).

**Model.** The scenario model follows a group from the day it began, starting from what each person carried then (`ScenarioRun(start="met")`). A scenario without any risk is said in words and not as a ratio. The two existing models are unchanged.

**What moved.** Nothing in the strategy and network models: every other row and its draws are identical, and so is `reference_output.csv`. The populations are solved again on first use, because their cache is filed under a hash of the dataset. The scenario model's results move. Its notebooks have not been run again at this version.

## v0.47

Three parameters for a partner known to have herpes or HIV, and the scenario model's file becomes part of the dataset. The project owner asked for the scenario model, and for scenarios with a partner of known status among its families (25 and 26 December 2026). The values, their ranges and their derivations are Claude's work and the owner has not reviewed them.

**Data.**

- **`suppressive_therapy_relative_transmission`** (HSV-2): lognormal 0.52 (0.27–0.99), grade B, measured. The hazard ratio for any new HSV-2 infection in the partner of someone on daily valacyclovir, against placebo: 14 of 743 couples against 27 of 741 (Corey 2004, Table 2). The trial's primary end point, infection with symptoms, gave 0.25 (0.08–0.75). It is not used, because the model counts every infection.
- **`hiv_suppressed_relative_transmission`**: two rows, both derived, both with 0 as the most likely value. Nobody has been seen to catch HIV from a partner whose virus was suppressed. The upper limit is what the studies can rule out, because "exactly zero" says more than a study with no events can show. It is 3.69 events (the upper 95% limit when none is seen) over the infections the same couples would have had without treatment. Couples of different kinds rule out very different amounts, so there is a row for each.
  - *Men with male partners* (`msm`): 0 / 0 / 0.0063, grade B. PARTNER2 (Rodger 2019: 76,088 condomless anal acts, 1,593 couple-years) and Opposites Attract (Bavinton 2018: 12,447 acts, 232 couple-years), added up. At the model's risk per act they would have had 518 and 69 infections. PARTNER's first phase is part of PARTNER2 and is not counted again. Opposites Attract counts acts by role (35% receptive). PARTNER2 does not, and 45% is assumed, from the share of men who ever reported each role.
  - *Everyone else* (`all`): 0 / 0 / 0.064, grade C. PARTNER's heterosexual couples (Rodger 2016: 35,940 condomless acts, 799 couple-years; 21 infections expected) and HPTN 052 up to its interim analysis (Cohen 2016: 36 expected in the early-treatment arm, at the delayed arm's rate). WSW take this row by assumption.
  - *What other choices would give.* Men: PARTNER2 alone 0.0071; both studies with 35% receptive throughout 0.0075. Heterosexual couples: PARTNER alone 0.17; HPTN 052 up to the interim analysis alone 0.10; HPTN 052 with all the early arm's years alone 0.041, and with PARTNER 0.033 (too low, because the delayed arm's untreated rate comes from the first years only). One row for everyone, on the assumption that suppression lowers every kind of sex by the same ratio: 0.0057.
  - The heterosexual limit is ten times the other mostly because vaginal sex carries far less risk per act, so the same number of acts without an infection shows less. It does not say that treatment works less well.
  - The limit is the end of the distribution, as a 95% limit is in other rows, so 97.5% of draws are below 0.0033 and 0.033. Oral sex takes the same ratios by assumption.
- **`hiv_on_treatment_suppressed_share`** (2026): PERT 0.62 / 0.84 / 0.92, grade C, derived, **provisional**. No source gives the share of people on treatment who are suppressed. All the figures are CDC's for 2024.
  - *Mode:* midway between 62.4 / 79.6 = 78% (Medical Monitoring Project: suppressed at the latest test, over prescribed treatment) and 756,523 / 849,766 = 89% (National HIV Surveillance System: suppressed, over people with any test).
  - *Low:* 58.7 / 95.4 = 62%, suppressed at every test in the year over people who say they take treatment. A missing record counts as not suppressed, so this is a floor.
  - *High:* 756,523 / 821,340 = 92%, among people with a viral load test.
  - *Check:* Li 2019 has 82% of people in care in 2016. Those counts are group sizes in CDC's transmission model, so they are not used.
- **`data/scenarios.yaml` is part of the dataset from this version.** It is hand-written, like `network.yaml` and `condom_studies.yaml`: the scenario model's scenarios, routines and input levels. The seven scenarios with a partner of known status, which it only listed until now, are written out from the table fixed in `docs/scenario_model.md`, so the `not_yet` list is gone; nothing else in it changed. A change to it now raises the version.
- **Eight sources added:** `rodger2019_partner2`, `cohen2016_hptn052`, `rodger2016_partner` and `bavinton2018_opposites`, all read in full (the owner supplied the last two); two CDC pages, `cdc_nhss_care_2024` and `cdc_mmp_2024`; and the workbooks of tables behind them, `cdc_nhss_care_2024_tables` and `cdc_mmp_2024_tables`. The pages and workbooks are mirrored, and `fetch_sources.py` now reads workbooks. 485 rows, 254 sources, 163 targets (481, 246 and 163 in v0.46).
- **Three entries in `EXCLUDED_REFERENCES.md`** (section 4). Mujugira 2013 (read in full; the owner supplied it): acyclovir did not lower herpes transmission from people who also had HIV (hazard ratio 1.35, 0.83–2.20). Wald 2001's estimate for acyclovir (0.64, 0.24–1.73), which mixes occasional with daily use. Li 2019's counts of people in care.

**Model.** The scenario model reads these rows for a named partner who is known to have herpes or HIV. The two existing models do not use them, and no code of theirs changed.

**What moved.** Nothing. The draws of all 481 older rows are identical, and so is `reference_output.csv`. The populations are solved again on first use, because their cache is filed under a hash of the dataset.

## v0.46

The main count of infections in all four notebooks is now "any infection except HPV and trichomoniasis", in place of "any infection except HPV". The project owner's decision (25 December 2026): trichomoniasis is in a similar place to HPV, common and mostly silent, with health services stepping in after infection more than before it. The owner wants that acknowledged and explained, not endorsed, and wants the 2026 ideals to go on asking for the trichomoniasis test. No parameter, strategy or model structure changed; the version goes up because a source was added.

**Data.**

- New source `cdc_sti_tx_2021` (Workowski 2021, CDC's treatment guidelines; full text PMC8344968). Both results notebooks cite it for how trichomoniasis is treated today: most people with it have minimal or no symptoms, there is no recommendation to screen the general population, and it isn't a reportable disease. It is still not used for how often routine tests look for trichomoniasis (`EXCLUDED_REFERENCES.md`).
- 481 rows (unchanged), 246 sources, 163 targets.

**Model.** New output measures only. `Run` and `PersonRun` have `p_any_ex_hpv_trich`; the network model's `annual_risk` returns `any_ex_hpv_trich`, `hpv` and `infections_ex_hpv_trich`. The older `p_any_ex_hpv` stays, for the reference model and strategy appendix Table A3.1.

**Notebooks.**

- Both results notebooks have a box near the top saying why the two infections are counted separately, and show each of them beside the main count: strategy Figure 1.1 and Tables 2.1, 6.1, 7.2; network Figures 1.1, 1.2, 3.1 and Tables 1.1, 2.1, 3.1.
- Strategy §2 says that the new count favours biomedical for heterosexual people, since trichomoniasis is what dropping condoms raises most.
- QALYs and untreated days leave nothing out, as before.

**What moved** (4,000 draws; all four notebooks re-executed, one at a time). Only what is counted. Every infection's own risk, QALYs, untreated days and the validation tables are identical to v0.45.

- **Strategy, 2026 biomedical ÷ the 2016 ideal, main count, old measure → new** (strategy notebook Table 2.1). Perfect adherence: women 1.75 → 1.13 (0.85–1.52), biomedical lower in 0% → 24% of draws; men 1.74 → 0.62 (0.46–0.83), 0% → 100%; WSW 0.82 → 0.53. Realistic adherence: women 0.92 → 0.70, men 0.85 → 0.37. So for men with female partners the direction of the count turns round at perfect adherence, while the QALY ratio still favours the 2016 ideal (1.25). MSM are unchanged, because the model passes no trichomoniasis through anal or oral sex.
- **Network, five new partners a year** (network notebook Table 1.1; no routine testing): women 41% → 26%, men 36% → 19%, WSW 16% → 7%; MSM unchanged. Twenty partners ÷ two: women 2.4 → 2.7, men 2.5 → 2.9, WSW 2.2 → 1.8.
- **A partner's negative test a week ago** (network notebook Table 2.1; expected infections ÷ the usual mix): women 0.47 → 0.21, men 0.44 → 0.16, WSW 0.51 → 0.26. The old figures were high because most routine tests leave trichomoniasis out; that now shows in its own column.

**Tests.** New assertions that the new measure combines exactly the infections it should, in the strategy model, the person-level calculation and the network model.

**Two fixes to the network model's person-level calculation, after this version (26 December 2026; no data change).** Both were found while reading the code for the scenario model.

- **A partner's negative HIV test, outside MSM.** How long an HIV infection stays undiagnosed was stored in years for MSM and as a share for heterosexual people and WSW, where HIV is imported, and then used as years (`Equilibrium._weights`, `_partner_state`). A heterosexual or WSW partner who tested negative today was left with about 30% of the usual undiagnosed HIV; with the unit put right it is about 1%, as for MSM. Network notebook Table 2.1 moves only in its QALY column, for the rows with a recent negative test (a week ago, QALYs lost ÷ the usual mix: women's partners 0.261 → 0.256, men's 0.625 → 0.616, WSW 0.383 unchanged), because HIV among heterosexual people is rare; the counts of infections are the same to three figures.
- **What an ongoing partner may acquire during the year** (`Equilibrium.ongoing_partner`, lasting infections). The share of the partner's type still able to acquire the infection was taken as (1 − protected) × (1 − prevalence); prevalence is already a share of the whole type, so it is 1 − protected − prevalence, as elsewhere in the model. It matters where many people are vaccinated and many infected, which is HPV: in network notebook Table 3.1 the chance of HPV from one ongoing partner falls by one or two points (MSM, partner with 5–9 partners and no testing, 47.5% → 46.5%; women 34.9% → 34.4%). Hepatitis B moves in the fourth figure.

All four notebooks were re-executed, one at a time. Outside those two tables and their figures (network notebook Figures 2.1 and 3.1) every output is identical, the validation and fair-test tables included. Two new assertions in `tests/test_network.py` pin both.

## v0.45

The two 2026 ideals ask for a trichomoniasis test at every routine test. The project owner's decision (25 December 2026): someone who cares about trichomoniasis will get tested for it. At v0.44 the 2026 ideals' quarterly tests looked for it only for the population's share (34% of women, 22% of men), like everyone's.

**Data.**

- `strategies.yaml`: `trich_test_interval_days: 90` on `ideal_2026_biomedical` and `ideal_2026_biomedical_condoms`, the same as their testing interval, so every one of their tests looks for trichomoniasis. The earlier ideals are unchanged: their routine tests get the population's share (`trich_test_share`). That the decision covers the 2026 ideals only is how Claude read it.
- No parameter rows or sources changed: 481 rows, 245 sources, 163 targets.

**Model.** No library code changed. `reference_model.py` now applies a strategy's asked interval to the people whose panel leaves trichomoniasis out.

**Notebooks.** Strategy appendix §A6b: the two variants now ask *less* often than the ideal (the routine panel alone; the panel and a test once a year), and Table A6.3b lists the ideal first. The "asked for at every test" variant is gone, since it is the ideal.

**What moved** (4,000 draws; all four notebooks re-executed, one at a time). Only untreated days and the testing-linked QALY variant, and only for the 2026 ideals. The chance of every infection, the headline QALYs and both network notebooks are identical to v0.44, output by output.

- **Untreated days, 2026 biomedical ÷ the 2016 ideal, perfect adherence** (strategy appendix Table A3.1): women 1.82 → 0.63 (0.44–0.97), biomedical lower in 96% of draws; men 0.97 → 0.70 (0.46–1.09), 91%; WSW 0.66 → 0.19. Realistic adherence: women 0.70 → 0.24, men 0.44 → 0.32. Medians (strategy notebook Table 2.1): women under biomedical 48 → 17 days a year, men 13 → 9.0, WSW 17 → 4.9.
- **Crediting testing in QALYs** (strategy appendix Table A6.4, an upper bound on what testing is worth): women 0.77 (biomedical ahead in 87% of draws) → 0.67 (97%); men 1.25 → 1.22; WSW 0.52 → 0.45. MSM unchanged.
- **Asking less often** (strategy appendix Tables A6.3, A6.3b; 2026 biomedical, perfect adherence, against the ideal). A woman with male partners carries untreated trichomoniasis for 10 days a year under the ideal; on the routine panel alone 41 (4.2 times, 2.9–6.0), and with a test once a year as well 21 (2.2 times, 1.9–2.4). Men: 6.9, 10 and 9.4 days (1.5 and 1.4 times). With testing credited in QALYs, the routine panel alone raises a woman's QALYs lost 1.14 times (1.02–1.38). The days themselves are those of v0.44's table.

**Tests.** The risk fixture (`tests/fixtures/risk_regression_v0.25.json`) was regenerated: per-partner risk is unchanged in every cell, and the only change is trichomoniasis untreated days in the 20 cells of the 2026 ideals, which go back to their v0.43 values. `reference_output.csv` was regenerated from the changed reference model. `test_only_some_routine_tests_look_for_trichomoniasis` now checks that the 2026 ideals ask at their testing interval, that no other strategy asks, and that asking less often means more untreated days and the same risk.

## v0.44

Only a share of routine tests look for trichomoniasis, and the strategy notebook draws the curable infections as two panels. Both came from one question of the project owner's: why perfect condom use seemed to beat doxyPEP so clearly against curable infections. The answer was trichomoniasis, which doxyPEP does not act on. The owner decided to split the panel and asked for the testing gap to be modelled (25 December 2026); the values and how the gap is modelled are Claude's work and the owner has not reviewed them.

**Data.**

- **New parameter `trich_test_share`** (8 rows: women and men in each decade): the share of people who test whose routine tests include trichomoniasis.
  - *2026:* women PERT 0.22 / 0.34 / 0.50, men 0.10 / 0.22 / 0.35 (grade B, measured). US commercial insurance claims, 2023: among chlamydia and gonorrhea tests ordered for screening, 34% of women's and 22% of men's also tested for trichomoniasis (`baron2026_sti_testing`, Figure 3). Over all chlamydia and gonorrhea tests it was 40.7% and 24.4%, and for tests ordered for symptoms 62% and 29%. The ranges are Claude's: the claims cover privately insured people only, and the study was paid for by a maker of the tests.
  - *1996 and 2006:* women 0.03 / 0.20 / 0.50 (grade C, extrapolated), men 0 / 0.02 / 0.10 (grade X, assumed). In 15 STD clinics in 2010–11, 3,909 of 19,197 women without symptoms were screened (20.4%; 1.6–84.8% by city, 52.5% leaving New York out), nearly all by wet mount, and the paper says men were not commonly tested (`meites2013_tv_clinics`). Carried from STD clinics to all testing, and back in time.
  - *2016:* women 0.10 / 0.27 / 0.45, men 0.02 / 0.10 / 0.25 (grade X, extrapolated): between the two.
- Two sources added, both read in full from copies the owner supplied. 481 rows, 245 sources, 163 targets (473, 243 and 163 in v0.43).
- **One reference set aside** (`EXCLUDED_REFERENCES.md`, section 5): Stanford 2023, one hospital's test counts with no split by sex or symptoms. It agrees with the claims study. The CDC guideline's recommendation is logged there too: it says who should be screened, not who is.
- Before reading the two papers the plan had 20% for women and 5% for men, the same in every decade. The claims study put the 2026 values higher.

**Model.**

- **A fixed trait, not a chance per test.** A share of people have trichomoniasis on every routine test; the rest are never screened for it and find an infection only through symptoms. The claims study finds that the clinician decides whether the test is ordered (median odds ratio 8.3 between providers), which is why it is not modelled as each test including it with some probability: that would have nearly everyone tested within a year or two.
- **The person** (`Model._untreated_days_at`): expected untreated days are the mix of the two kinds of person. Every strategy with routine testing gets the population's share, the 2026 ones included.
- **A new optional strategy key, `trich_test_interval_days`**: how often the person asks for the test where their panel leaves it out. No decade ideal sets it. Two what-if variants in the strategy appendix do (§A6b): asked for once a year, and at every routine test.
- **The population** (`Network.test_coverage`, `behaviour_parts`): each type that tests is two parts for trichomoniasis, as the MSM types already were for rectal and throat swabs. A partner's negative test and the test on joining a closed group count for trichomoniasis by the share (`Network.test_sensitivity`). Cohort protocols are untouched. The agent-based check gives each agent the trait.
- **`reference_model.py`** draws the trait once per draw.
- **Infection groups** (`model.PATHOGEN_GROUPS`): `p_curable` is split into `p_bacterial` (chlamydia, gonorrhea, syphilis) and `p_trich`; `p_curable` stays as a combined measure. `outcomes` also returns untreated days for each curable infection.

**Notebooks.**

- Strategy notebook: Figures 1.1 and 1.3 have seven panels, with "Chlamydia, gonorrhea, syphilis" and "Trichomoniasis" in place of "Curable infection" (for MSM the trichomoniasis panel says anal and oral sex do not pass it on in the model). Tables 1.1 and 1.3 have both rows and keep the combined one. Figures 2.1–2.6 have the same split, and "any infection" joins the bottom row where trichomoniasis is passed on. Table 2.1 has both columns.
- Strategy appendix: Table A6.3 gains the two asking variants, and Table A6.3b gives the days behind them.

**What moved** (4,000 draws; all four notebooks re-executed, one at a time: run together they exhausted this machine's memory once).

- **Nothing for MSM, and no fitted infection but trichomoniasis.** Compared output by output with v0.43: every MSM table is identical, and so are chlamydia, gonorrhea, syphilis, HSV-2 and HPV in the heterosexual system. The fair test's tables (network appendix A8.1–A8.3) are identical.
- **Trichomoniasis multipliers fall**, because people who are never screened carry it longer, so less transmission reproduces the survey: heterosexual 9.8 → 8.8 in 2026 (women 15.9 → 13.6, men 6.1 → 5.8), WSW 5.6 → 4.7 (network appendix Tables A3.1, A3.2). The imported infections take the mean of their system's fitted multipliers and move with it: heterosexual HIV and hepatitis B 4.6 → 4.5, WSW's five imported infections 3.5 → 3.35.
- **Risk of trichomoniasis falls a little for the same reason** (network notebook Table 1.2, five new partners a year, no routine testing): women 21.7% → 19.4%, WSW 11.0% → 9.7%, men unchanged at 21%. Any infection except HPV: women 42% → 41%, men 36%, WSW 18% → 16%. Twenty partners against two: women 2.3 → 2.4, men 2.4 → 2.5, WSW 2.1 → 2.2 (Table 1.1).
- **A partner's recent negative test is worth much less to heterosexual people and WSW** (network notebook Table 2.1; expected infections except HPV ÷ the usual mix). Tested a week ago: women's partners 0.20 → 0.47, men's 0.12 → 0.44, WSW's 0.11 → 0.51; MSM unchanged at 0.25. Ninety days ago: 0.51–0.81 → 0.69–0.81 over the four populations. The test on joining a closed group (Table 3.1): a woman's risk from a male member 0.6% → 1.2%, a man's from a female member 1.2% → 5.3%, WSW 0.3% → 2.0%.
- **Standing tests: 52 of 58 within a factor of two, 55 of 58 intervals overlapping, as in v0.43.** The trichomoniasis ratio between partner bands (NHANES 2013–2016) 1.00 → 1.06. CDC's trichomoniasis estimates (a consistency check): women 1.06 → 0.90, men 1.56 → 1.53.
- **Strategy headline, hardly moved** (strategy notebook Table 1.1; QALYs, 2026 biomedical ÷ the 2016 ideal, perfect adherence): women 1.24 → 1.23 (the 2016 ideal ahead in 81% → 80% of draws), men 1.25, WSW 0.55 → 0.56, MSM unchanged. Realistic adherence 0.54–0.74 as before.
- **The split** (Table 1.1, perfect adherence). Chlamydia, gonorrhea and syphilis together, biomedical ÷ 2016 ideal: women 1.10 (0.81–1.51), men 0.59 (0.44–0.81), WSW 0.47, receptive MSM 1.03, versatile 0.87, insertive 0.58. Trichomoniasis: 4.1 for women, 4.0 for men. The combined "curable infection" row is 1.76 and 1.75 (1.80 and 1.74 in v0.43).
- **Untreated days turn round for women** (strategy appendix Table A3.1; biomedical ÷ 2016 ideal, perfect adherence): 0.80 → 1.82 (1.33–2.65); men 0.71 → 0.97 (0.67–1.47). Medians (strategy notebook Table 2.1): women under biomedical 18 → 48 days a year, under the 2016 ideal 22 → 26.
- **Crediting testing in QALYs helps biomedical less** (strategy appendix Table A6.4, an upper bound on what testing is worth): women 0.68 (biomedical ahead in 96% of draws) → 0.77 (87%); men 1.22 → 1.25; WSW 0.47 → 0.52.
- **Asking for the test** (strategy appendix Tables A6.3, A6.3b; 2026 biomedical, perfect adherence). A woman with male partners: 41 days a year with untreated trichomoniasis (27–66) on the routine panel alone, 21 if she asks once a year (0.52 times, 0.40–0.65), 10 if at every test (0.24). Days untreated per infection: 158, 82, 38. Men: 10, 9.4 and 6.9 days (0.91 and 0.67). WSW: 16, 8.3, 3.8. With testing credited in QALYs, asking once a year gives a woman 0.92 times the QALYs lost (0.83–0.99).

**Tests.** The risk fixture (`tests/fixtures/risk_regression_v0.25.json`) was regenerated: per-partner risk is unchanged in every cell, and the only change is trichomoniasis untreated days in the 30 of 40 cells with routine testing (1.1 to 4.2 times). `reference_output.csv` was regenerated from the changed reference model. New tests: the mixture, the asked interval and the strategy key (`test_only_some_routine_tests_look_for_trichomoniasis`), the two-part population (`test_trichomoniasis_test_coverage`), and the split groups in `test_pathogen_groups_partition_the_infections`.

**Not done, and why.** The population keeps its survey prevalence whatever is assumed about testing, so the model cannot say what would happen to trichomoniasis if everyone were tested for it: a multiplier absorbs the change. The two asking variants change one person only.

## v0.43

The heterosexual exposure elasticity refitted with a third survey, after the fair test. The project owner asked whether to update the model on the held-out studies or keep them as tests; Claude recommended changing one thing only, and the owner agreed ("yes, do it"). The rules for the refit, how the row is built from the fit and the leave-one-out check are Claude's work and the owner has not reviewed them.

**Why this and nothing else.** A held-out result was taken as a reason to change the model only where independent studies err in the same direction and an existing parameter, refitted by a rule fixed beforehand, can answer it. Eight of the nine chlamydia ratios by partner count that the model had not been fitted to were below observed, in four studies, and γ is one number that had been fitted to five ratios. HIV among MSM (both cohorts recruited men at higher risk than the national population the model is calibrated to) and the urethra among MSM (too low in one cohort, level in another, too high in two) do not meet that; they stay as tests and nothing was changed for them.

**Order of events.** The rules were written into `docs/fair_test.md` ("After the test") and committed (commit `79293c4`) before the refit was run. They fix what the value is fitted to, how, how the dataset row follows from the fit, that nothing else changes, and what is reported whatever the outcome.

**Data.**

- **`partner_exposure_elasticity`, the `all` row (heterosexual people; WSW by assumption): PERT 0.38 / 0.53 / 0.70 → 0.48 / 0.59 / 0.73.** Fitted to nine ratios of chlamydia prevalence between bands of partners in the past year: NHANES 2007–12 (one), Natsal-3 (four) and, new, Natsal-2 (four; `fenton2001_natsal2`). Same likelihood, grid, prior, draws and movement between classes as before. Posterior mean 0.59, 95% range 0.50–0.70; the row's ends are that range widened by half a grid step (0.475, 0.725), with the exact halves rounded up.
- No other row, no structure and no validation target changed. 473 rows, 243 sources, 163 targets, as in v0.42. The row's draws are seeded by its key, which did not change, so only its values moved.

**What the fit found** (network appendix Table A2.2).

- **The three surveys do not agree.** Alone they prefer 0.45 (NHANES; 0.30–0.65), 0.62 (Natsal-3; 0.45–0.80) and 0.72 (Natsal-2; 0.55–0.95). The pooled value is a compromise between them.
- **Leave one survey out: 7 of 9 left-out ratios within a factor of two.** Without NHANES, γ 0.66 and its ratio at 1.71 times observed. Without Natsal-3, 0.58: 0.99, 1.13, 2.20, 0.55. Without Natsal-2, 0.53: 0.69, 0.44, 0.57, 0.68.

**What moved** (4,000 draws; all four notebooks re-executed).

- **The fair test's heterosexual rows, frozen → refitted** (network appendix Table A8.3; model ÷ observed). Natsal-2: 0.69 → 0.78, 0.44 → 0.58, 0.57 → 0.65, 0.67 → 0.90 (now fitted rows). NHANES HPV: 0.98 → 1.06, 1.03 → 1.16, 0.84 → 0.92. Recall Study: 0.60 → 0.70, 0.23 → 0.32 (still outside a factor of two). All six chlamydia ratios are still below observed.
- **The fair test's result stands for the model as frozen**: 13 of 18. The appendix reproduces the frozen model as the current dataset with the old row put back, and Table A8.1 is identical to v0.42's. Natsal-2's ratios are fitted from here on; the other five heterosexual rows were seen before the refit and are not independent evidence for the refitted model; the nine MSM rows do not depend on this value.
- **The cohorts and surveys the model was built with: 52 of 58 within a factor of two (51 in v0.42)**, intervals overlapping in 55 of 58 as before. Gained: herpes among women with one lifetime partner (2.0 times the survey's ratio, just inside; men 2.4, still a miss). The three incidence ratios in the cohorts of young women: 0.53, 0.81, 1.03 → 0.63, 0.93, 1.34. No MSM row moved.
- **Network headline** (network notebook Table 1.1; no routine testing). Five new partners a year, any infection except HPV: women 36% → 42%, men 32% → 36%, WSW 16% → 18%. Twenty partners against two: women 2.1 → 2.3, men 2.1 → 2.4, WSW 1.7 → 2.1.
- **Multipliers, 2026** (appendix Table A3.1): heterosexual chlamydia 3.7 → 3.5, gonorrhea 8.3 → 7.4, syphilis 4.3 → 3.7, trichomoniasis 11 → 9.8; imported infections 4.8 → 4.6 (heterosexual) and 3.6 → 3.5 (WSW).
- **Strategy comparison** (strategy notebook Table 1.1; QALYs, 2026 biomedical ÷ the 2016 ideal): hardly moved. Perfect adherence: women 1.24 (unchanged; the 2016 ideal ahead in 81% of draws), men 1.23 → 1.25 (92% → 93%), WSW 0.55. Realistic adherence: the range over scenarios 0.54–0.73 → 0.54–0.74. The simple calculation does not use γ and did not move. The levels rose with the network's (heterosexual, any infection except HPV: 15–41% → 17–48% a year; Table 8.1).
- **Other versions of the model**, scanned again with Natsal-2 in the likelihood (appendix Tables A2.4, A2.5, A5.5): with nobody changing class the surveys prefer 0.45 and it passes 47; with established partners alongside new ones 0.7 (it was 0.6) and 50, and the strategy appendix's variant of that name now uses 0.7; without ongoing partners among MSM 53; standard new partnerships 49; none of the three additions 51.

**Notebooks.** The network appendix's §A2 fit has three surveys, each alone, and the leave-one-out rows; §A8 shows the frozen model beside the refitted one (Table A8.3, two extra rows in Table A8.2, hollow markers in Figure A8.1). One correction to a number that was already wrong: the network notebook's summary gave HIV as 54–73% of the harm to MSM where its Table 1.3 has 52–70%.

**What it costs.** No national survey of chlamydia by partner count is left to test the heterosexual gradient; what tests it now is two small cohorts of young women, the Recall Study (seen before the refit) and the HPV and herpes ratios. WSW results moved on evidence from heterosexual surveys only.

## v0.42

The fair test, second batch: two more studies the network model had not seen, and a faster strategy notebook. The project owner supplied the two papers ("the other two are in the incoming dir") and asked for the speed work ("parallelize the person-level calculations and keep the solved populations between runs"). How the studies are compared and how the speed-ups are done are Claude's work and the owner has not reviewed them. **No parameter changed and no earlier result moved.**

**Order of events.** How each study would be compared was written into `docs/fair_test.md` first, with one ruling (below); the observed figures were committed (commit `70fb32c`) before any model value for them was computed; the comparison was then run once, with `lib/` as at the tag `fair-test-frozen`. The speed work changed `lib/` afterwards; the notebooks' values for these rows are the ones computed before it.

**Data.**

- **`data/validation_targets.csv`: 14 new rows (163 in all; 50 belong to the fair test).**
  - `involvement` (`kelley2015_involvement`; partner counts, visit schedule and baseline infections from `sullivan2015_involvement`): 562 HIV-negative black and white MSM in Atlanta, 2010–14, recruited at venues, not on PrEP, 843 person-years. Four rates (HIV, urethral chlamydia, rectal chlamydia, rectal gonorrhea), each pooled over the two groups from cases and person-years, with exact Poisson intervals; four partner bands bounded by the reported quartiles; four baseline prevalences as context. A United States cohort, so it is scored against the model's own calibration. Urethral gonorrhea (9 infections) and syphilis (22) are under the size rule and not entered.
  - `recall_study` (`lamontagne2007_recall`): women aged 16–24 from clinics in England, 2002–05, chlamydia by new male partners in six months. Two rate ratios against women with none, pooled over the three clinic settings (person-years = infections ÷ reported rate; `rate_ratio_interval` gives the exact interval). Compared as Walker 2012 is: each band as the mix of activity classes that would report that count.
- **A ruling, made before the comparison.** A rule written while the first batch was read says bands by new partners are not entered. It was about surveys that offer several counts; this cohort's design has a counterpart in the model and was on the candidate list for that reason, and leaving it out would flatter the model. It counts; the tally without it is given too.
- **`data/network.yaml`**: the two cohorts, marked `fair_test: true`.
- **Sources** (243): the three above.

**Result** (4,000 draws; network appendix Tables A8.1 and A8.2, Figure A8.1). Model's median ÷ observed:

- **Second batch: 4 of 6 within a factor of two. Both batches: 13 of 18, intervals overlapping in 16 of 18** (12 of 16 without the Recall Study). The cohorts the model was built with: 51 of 58 and 55 of 58.
- InvolveMENt: **HIV 0.18**, the largest miss of the test (the model gives 0.7 per 100 person-years, the cohort had 3.8); urethral chlamydia 1.80, rectal chlamydia 1.53, rectal gonorrhea 1.49. Baseline prevalence (context): 0.33–0.54.
- Recall Study: 0.60 for 1–3 new partners against none; **0.23 for more than 3**, on five infections.

**What it adds to v0.41's reading.**

- HIV among MSM is too low in the model, in a second and later cohort and by more than in EXPLORE (0.56). The cohort is half Black by design, which raises its pooled rate, but the white men's rate (1.7) is still more than twice the model's.
- Of the nine chlamydia ratios among heterosexual people that the model was not fitted to (six in this test, three in the cohorts of young women it already had), eight are below observed and one is level. The γ fitted to Natsal-3 and NHANES is too low for the rest.
- Every chlamydia and gonorrhea rate among MSM in the test is above observed (eight of eight), most at the urethra: 1.8 in InvolveMENt, as in AMPrEP against United States calibration.

**Speed (no output changes).**

- **Person-level results in parallel** (`PersonRun.precompute` in `lib/safer/person.py`): the rates of many (cell, partner count) pairs are worked out in separate processes, each by a network and model that have done nothing else, and taken in when first asked for. The arrays are identical, and the dataset rows the calculation consults are recorded at the same moment and in the same order as before, which the sensitivity tables depend on (`test_rates_worked_out_in_other_processes_are_the_same`). `PersonRun.summary` and `pathogen_summary` use it; so does the strategy notebook's partner-count figure.
- **Solved populations and person-level results kept between runs** in `.cache/solves/<version>/` (gitignored; `solve_cache` in `scripts/nbgen.py`). Each file is named by everything it depends on, so nothing stale can be read; the last two versions of the dataset and code are kept and older ones removed. `SAFER_SOLVE_CACHE=off` keeps nothing; a directory name uses that directory.
- `make_notebooks.py` works out the person-level results both strategy notebooks start from before launching them, so neither computes them.
- **Checked:** all four notebooks were executed twice, once from an empty directory and once from the kept one, and every output (tables, printed text, figure bytes) is identical to the previous commit's apart from §A8's new rows and the dataset's counts.
- **What it bought, measured on the project's 8-core, 16 GB machine.** The strategy notebook alone, from the kept directory: 47 seconds (it took about 15 minutes in a joint run). All four together: 27 minutes from an empty directory and 28 from the kept one, as before. A joint run's time goes on solving populations that are not kept: the 60 behind the strategy appendix's structural variants (18 to 22 minutes in a joint run) and the scans and model versions in the network appendix. Those are up to 220 MB each, too many to keep.

## v0.41

The fair test: four studies the network model had not seen, compared with the model as frozen beforehand. The project owner asked for it ("let's do the test against fresh cohorts") and supplied the papers. The rules, the choice of studies and how each is compared are Claude's work and the owner has not reviewed them. **No parameter changed and no earlier result moved**: this version adds validation targets, cohorts and sources only.

**Order of events**, which is the point of the exercise:

1. The rules were written on 17 December 2026 (`docs/fair_test.md`), and extended on 18 December while the papers were read.
2. The model was frozen at git tag `fair-test-frozen` (dataset v0.40, after the HPV per-act values the owner had asked for first).
3. The studies' observed figures were entered and committed (commit `ba601b7`) before the model's value for any of them was computed.
4. The comparison was run once. `lib/` is unchanged since the tag.

**Data.**

- **`data/validation_targets.csv`: 36 new rows (149 in all)**, each noted as belonging to the fair test.
  - `natsal2` (`fenton2001_natsal2`): chlamydia in urine by partners in the past year, Britain 1999–2001, ages 18–44; three bands for each sex.
  - `nhanes_2003_2006` (`hariri2011_hpv_nhanes`): high-risk HPV among women aged 18–59 by partners in the past 12 months; three bands. People with no partner and with one are combined, weighted by sample size (`combined` in `build_dataset.py`), because the model's lowest activity class holds both.
  - `nhanes_2013_2014` (`gargano2017_hpv_men`): high-risk HPV on penile swabs among men aged 14–59; two bands, combined the same way.
  - `amprep` (`hoornenborg2019_amprep`, `vandenelshout2024_amprep`): 367 people starting PrEP in Amsterdam, 2015–18, tested at three sites every three months over 682 person-years. Five rates of diagnosis by site, six prevalences at enrolment (`local_prevalence_pct`, exact binomial intervals: `binomial_interval`), and the cohort's partner counts as four bands bounded by the reported quartiles. The two urethral rates are positive tests ÷ person-years, with exact Poisson intervals.
  - `amprep_us`: the same rates and syphilis with no local prevalence, so the model stays calibrated to United States surveys. Shown and not scored, as settled before the comparison.
- **`data/network.yaml`**: the five cohorts, each marked `fair_test: true`. The notebooks keep them out of the standing validation (Table 5.1 and appendix Table A4.1 are unchanged) and report them in the network appendix's new §A8.
- **Sources** (240): the five above. Four are library copies; van den Elshout 2024 is open.
- **`EXCLUDED_REFERENCES.md`**, new section 7: the fourteen candidates that did not meet the criteria, with what each found and why, and the two AMPrEP outcomes left out (pharyngeal chlamydia, 29 positive tests; syphilis, which cannot be calibrated to a prevalence).

**Result** (4,000 draws; network appendix Tables A8.1 and A8.2, Figure A8.1). Model's median ÷ observed:

- **9 of 12 tests within a factor of two; the intervals overlap in 11 of 12.** The cohorts the model was built with: 51 of 58 and 55 of 58.
- Natsal-2 chlamydia ratios: 0.69 and 0.44 for men (2–4 and 5+ partners against 0–1), 0.57 and 0.67 for women. One miss, and all four low. The levels: 1.3 and 1.7 times observed in the lowest band, 0.57–1.15 above it.
- NHANES HPV ratios: 0.98 and 1.03 for women, 0.84 for men. All pass. Levels 0.81–0.85 for women, 1.0 and 1.2 for men.
- AMPrEP, calibrated to its enrolment prevalence: rectal chlamydia 1.08, urethral chlamydia 4.08, rectal gonorrhea 1.53, urethral gonorrhea 2.45, pharyngeal gonorrhea 1.17. Two misses, both urethral, and all five high. Urethral chlamydia is the one row whose intervals do not overlap.
- Not scored: against United States calibration the six rates are 1.16, 1.84, 1.02, 1.31, 1.02 and syphilis 0.99.

**What it says about the model.**

- The heterosexual gradient for chlamydia is flatter than Natsal-2's. The γ of 0.53 was fitted to Natsal-3 and NHANES; the two cohorts of young women and HPV among women already asked for more.
- HPV by partner count holds up in two surveys the model had not seen, for both sexes.
- The urethra among MSM is wrong in both directions: half of observed in Health in Men, level in PrEPX, and two to four times in AMPrEP. A shorter urethral infection would help the first and hurt the others, so this is a reason to leave that duration alone.
- Calibrating a whole population to the prevalence of people starting PrEP was expected to put the model too high, and did. The rule was written before that was thought through, and it decided what was scored.

**Limits of the test.** Twelve rows. No study of WSW met the criteria; nothing tests HIV, herpes, syphilis, trichomoniasis or the heterosexual level. Three candidates could not be obtained (Hechter 2022, Kelley 2015, Scott LaMontagne 2007). Whoever screened the studies had read their abstracts, and the model's record on Natsal-3's HPV was known.

**Notebooks.** The network appendix gains §A8 (Tables A8.1, A8.2, Figure A8.1); the network notebook's §5 and summary report the count. The shared setup cell defines `STANDING` and `FAIR`, and `validation(cohorts)` builds the table for either.

## v0.40

HPV transmission per act of anal sex comes from data. This finishes, for anal sex, what the project owner asked for at v0.39 ("the HPV numbers to be based on data instead of a guess"); they supplied the two papers. How the per-act values are derived, their ranges, and the use of the same values for heterosexual anal sex are Claude's choices and have not been reviewed.

**Data.**

- **`per_act`, `hpv9v`, receptive anal sex: PERT 10% / 22% / 55%; insertive anal sex: 0.2% / 1.1% / 3.4%** (grade C, derived), in place of the vaginal value (0.3% / 1.6% / 4.5%) carried over in v0.39. From the HYPER cohort in Melbourne: 200 men aged 16–20 who have sex with men, tested at the anus, penis and mouth four times in a year (`zou2015_hyper`).
  - *What the paper estimates.* Transmission per partner, for HPV 6, 11, 16 and 18: new infections divided by the number of partners estimated to carry the type. Pooled over the four types and counting definite and possible infections (its Table 3): 47 infections at the anus among 85 partners estimated infected (55%), and 15 at the penis among 303 (5.0%).
  - *Per act.* Over this model's standard partnership (a median of three encounters), as for syphilis: 22% and 1.1%. Receptive range: the lowest single type (34% per partner, 10% per act) to the pooled figure if every partner was met once (55%). Insertive range: the lowest and highest single type.
  - *What it rests on.* The cohort did not test partners. For transmission to the anus, how common each type is on partners' penises is borrowed from young men with five or fewer lifetime partners in a vaccine trial, which is probably too low and so puts the estimate too high. A positive anal swab a few days after sex can be deposited virus. Some of the sex was with condoms, which pushes the other way. The cohort did not report encounters per partner.
  - *Support.* At enrolment anal HPV was found in 10% of the men with no receptive anal partner and 47% of those with four or more (`zou2014_hyper`).
- **`hpv_other`** takes the same two values (grade X, extrapolated). **Heterosexual anal sex** uses the same rows, by assumption: nothing was found for it. **Oral sex** is unchanged: an assumed quarter of the vaginal value.
- **Sources**: two new (`zou2015_hyper`, `zou2014_hyper`), from copies the project owner supplied. 235 sources, 473 rows.
- **`EXCLUDED_REFERENCES.md`**: Zou 2014 is taken up (its entry stays).

**What moved** (4,000 draws; the tables named are in the notebooks).

- *The rectal multiplier for HPV falls from 77 to 25* for the vaccine types among MSM, and from 18 to 5.7 for the others; at the urethra it falls from 4.7 to 1.7, and at the throat it rises from 6 to 16 (network appendix Table A3.2). Over the sites, 7.9 and 4.1 in 2016 (were 11.7 and 6.2; Table A3.1). The change was made after seeing the 77, so this is calibration and not a test.
- *More HPV for MSM, most for receptive partners.* At five one-time partners a year plus the usual casual ones, an MSM person in quarterly care has a 64% chance of any infection (was 57%); any infection except HPV is unchanged at 41% (network notebook Tables 1.1 and 1.2). In the strategy notebook a receptive MSM person under biomedical has 8.1% a year for the vaccine types (was 5.1%) and 28% for the others (15%); an insertive one 1.1% and 6.0% (1.3% and 7.3%) (Table 4.1).
- *The headline moves a little for MSM.* 2026 biomedical ÷ the 2016 ideal, QALYs, perfect adherence, simple calculation in brackets: receptive anal 1.04 (1.01), biomedical ahead in 43% of draws (was 0.98, 53%); versatile 0.82 (0.75), 80% (0.79, 83%); insertive anal 0.49 (0.37). Heterosexual people and WSW: receptive vaginal 1.24 (1.39), insertive vaginal 1.23 (1.36), WSW 0.55 (0.52). Realistic adherence: 0.54–0.73 in every scenario and every draw, as before (strategy notebook Tables 1.1 and 1.2).
- *With one-time partners only*, where a condom matters most against an infection that passes this easily, receptive MSM go from 0.76 to 0.95 and versatile from 0.57 to 0.67 (strategy appendix Table A6.4).
- *Vaccine-type HPV is a larger share of MSM harm*: 8–10% of QALYs lost for receptive and versatile MSM under biomedical at perfect adherence (was 4–5%; strategy notebook Table 3.1).
- *Per-act against per-person vaccine protection now differ for receptive anal sex*: 6.9% against 3.4% a year for the vaccine types under biomedical in the simple calculation (strategy appendix Table A6.1). At 1.6% per act the two were nearly the same.
- *Heterosexual people*: women's HPV risk per partner rises by a tenth to a quarter through the anal sex in some partnerships; the chance of any infection at five partners is 54% for women (was 53%) and 52% for men. Imported infections' multipliers fall slightly with HPV's: heterosexual HIV and hepatitis B 4.6–4.8 (were 4.7–4.9), hepatitis B among MSM 4.5–4.7 (5.1–5.3).
- *The network model's tests*: 51 of 58 within a factor of two, the same seven misses; every structural version passes as many as before. Natsal-3 HPV ratios: women 0.86 and 0.63, men 1.68 and 1.44. HPV among women prefers a γ of 0.78.
- *The condom studies* are unchanged (both HPV studies are of vaginal sex).

**Costs and caveats, to be reported with any claim about the model.**

- The per-partner figures are estimates, not observations: the partners were never tested.
- Even at the new value HPV needs a multiplier of 25 at the rectum among MSM and 16 at the throat, where the per-act value is assumed.
- Heterosexual anal sex takes values measured among teenage men who have sex with men.
- Oral sex is still not measured.

**Tests.** The risk fixture (`tests/fixtures/risk_regression_v0.25.json`) is regenerated: per-partner risk moved for the two HPV pathogens only, in all 40 cells (receptive anal 4.3–6.5 times, versatile 2.3–3.3, insertive anal 0.73–0.89, receptive vaginal 1.10–1.27, insertive vaginal unchanged to two figures), and no untreated days moved. The largest gap from the reference model on QALYs is 10.9%, inside the 12% allowed.

## v0.39

HPV transmission per act of vaginal sex comes from data. The project owner asked for the HPV numbers "to be based on data instead of a guess". Which studies, how the per-act value is derived from them, the range, and what was done with anal and oral sex are Claude's choices and have not been reviewed.

**Data.**

- **`per_act`, `hpv9v` and `hpv_other`, vaginal sex: PERT 0.3% / 1.6% / 4.5%** (grade C, derived), in place of 1% / 20% / 60% (a guess). From the HITCH cohort of young couples in Montreal, recruited within six months of starting to have sex:
  - *The mode.* 42% (36–47%) of the type-specific infections found in either partner were found in both, after a median of 63 encounters, 52% of them with a condom (`burchell2010_hpv_couples`). If each type starts in one partner, the chance it has passed in *n* unprotected acts is 1 − (1 − *p*)^*n*, which gives 1.6% per act. Condoms are taken at the model's own effectiveness.
  - *The high end.* Couples seen within two months (about 12 encounters) already shared 25% of infections: 4.5% per act. Couples at five to six months (about 112) shared 68%: 1.9%.
  - *The low end.* Among couples who still differed at enrolment, 4.2 transmissions per 100 person-months followed (`malagon2021_hpv`), at four acts a week (`burchell2011`): 0.3% per act. These are the infections that had not passed in the first months, so they understate a new partnership.
  - What the derivation leaves out: a type that both partners brought to the relationship counts as passed (too high), and an infection that passed and cleared in one partner counts as not passed (too low). Infections detected a day or two after sex were commoner (49% shared against 29–35%), so some "shared" infections are deposits, not infections.
- **Anal sex takes the same values (grade X, extrapolated) and oral sex a quarter of them (0.075% / 0.4% / 1.1%, assumed)**, the same share of the mode as before. The acts between women scale from the new value. Nothing was found for oral sex; two papers on anal HPV among young men (Zou 2014, Zou 2015) are to be read.
- **`condom_studies.yaml`**: one more result, the seventeenth. Malagón 2021 compared HITCH couples who always and never used condoms: rate ratio 0.22 (0.05–0.61). Partner known to be infected, new infections, condom use for the same period: strong on all three questions. It is from the cohort the per-act value comes from; the value does not use the comparison.
- **Sources**: two new (`burchell2010_hpv_couples`, `malagon2021_hpv`), both with open copies. 233 sources.
- **`EXCLUDED_REFERENCES.md`**: Burchell 2011 is taken up (its entry stays). New entries: a simulation that puts the value near 40% per act (Burchell 2006, abstract only), which contradicts the new one; Winer 2008; Hernandez 2008; Zou 2014.

**What moved** (4,000 draws; the tables named are in the notebooks).

- *HPV risk falls, and "any infection" with it.* At five new partners a year the chance of any infection is 57% for MSM in quarterly care (was 61%), 53% for women (60%), 52% for men (59%) and 38% for WSW (41%); any infection except HPV is unchanged for MSM and heterosexual people (network notebook, Table 1.2).
- *The headline hardly moves.* 2026 biomedical ÷ the 2016 ideal, QALYs, perfect adherence, with the simple calculation in brackets: receptive vaginal 1.24 (1.38), the 2016 ideal ahead in 81% of draws; insertive vaginal 1.23 (1.36), 92%; receptive anal 0.98 (0.99); insertive anal 0.49 (0.38); versatile 0.79 (0.73); WSW 0.55 (0.52). Realistic adherence: 0.54–0.73 in every scenario and every draw (strategy notebook, Tables 1.1 and 1.2).
- *Condoms do more against HPV*, because a condom that sometimes fails protects more the less easily an infection passes: a condom every time cuts a heterosexual person's HPV by 59% over a year (was 43%; strategy appendix Table A7.6), and adding condoms to biomedical cuts HPV to 0.45 of biomedical's for heterosexual people (was 0.62) and to 0.18–0.23 for MSM (0.25–0.30).
- *The condom studies.* The model is inside the observed interval of nine of the ten strong and fair studies (was seven of nine): Winer 2006, which it missed, now fits (0.34 against 0.30), and the new study fits (0.44 against 0.22, 0.05–0.61). The one miss is Crosby 2003. With every report believed it is five of ten (strategy appendix Tables A7.3 and A7.5).
- *The network model's tests*: 51 of 58 within a factor of two, as before. The four Natsal-3 HPV ratios still pass: women 0.86 and 0.62 of observed (were 0.88 and 0.75), men 1.68 and 1.43 (1.67 and 1.67). HPV among women now prefers a γ of 0.79 (was 0.72). The version in which nobody changes class passes 47 (was 46).

**Costs, to be reported with any claim about the model.**

- **HPV now needs a multiplier.** With the guess the inputs reproduced HPV prevalence nearly unaided (κ 0.8–2). With the measured value κ is about 4–6 for heterosexual people, 3–6 for WSW and 5–13 for MSM, and 77 for the vaccine types at the rectum (network appendix Tables A3.1 and A3.2). So transmission between new couples, as HITCH measured it, does not keep HPV as common as surveys find in this model; and the anal value, carried over from vaginal sex, is probably too low.
- **Imported infections moved, for no reason of their own.** They take the geometric mean of their system's fitted multipliers, which HPV's raised: heterosexual HIV and hepatitis B from 3.4 to 4.7–4.9, hepatitis B among MSM from 3.0 to 5.1–5.3, and the five imported infections among WSW from 1.8 to 3.5–3.6. A WSW person's chance of any infection except HPV at five partners rose from 13% to 16%, and the WSW headline ratio moved from 0.62 to 0.55. The rule is now listed as a limitation (docs/network_model.md).
- The anal and oral values are still not measured.

**Tests.** The risk fixture (`tests/fixtures/risk_regression_v0.25.json`) is regenerated: per-partner risk moved for the two HPV pathogens only, in all 40 cells, and no untreated days moved. The reference-model comparison allows 12% on QALYs (was 10%): the largest gap is 10.7%, because the known HSV-2 difference weighs more now that HPV is a smaller share. The condom test expects the new strong study and one miss.

## v0.38

Three papers on urethral chlamydia and coinfection, supplied by the project owner after v0.37, read in full. No parameter value changed, so no result moves. What to make of them is Claude's judgement and has not been reviewed.

- **`liu2026_weekly`**: the first direct measurement of how long urethral chlamydia lasts among MSM. Nine infections, seven cleared in 12 weeks: 223 infected days ÷ 7, about 32 days (17–79). It counts single positives and single negatives; by the same count its rectal chlamydia lasts 50 days, against ExGen's 0.36 years. Scaled by that, the urethra comes to 0.23 years (0.09–0.47). `untreated_duration_years` for MSM urethral chlamydia stays at 0.17 / 0.36 / 1.2 (grade X): the new value is inside that range and nine infections cannot tell the two apart. Its note no longer says nobody has measured it.
- **Corrections to v0.37.** Lyu 2024 is not separate evidence: it is the Zhuhai part of the same study as Liu 2026. And chlamydia treatment was not given to MSM with gonorrhea everywhere: an Adelaide clinic started only in mid-2011 (`khaw2012_coinfection`), which weakens one way that men could have come to report chlamydia they did not have.
- **`mcmillan2005_coinfection`**: the 12% used in the network appendix (Table A5.6) is confirmed in the full text (32 of 268). Khaw 2012 has 13.4% (9–18.8%), though its printed counts, 22 of 207, are 10.6%; 22 of 164 would give the percentage and interval it prints.
- **`helms2008_tv`**, already in EXCLUDED_REFERENCES.md, is now a source with a cached copy.
- **`source_links.csv`**: sources whose copies were added by hand were still marked as having none; they are now `manual`.

## v0.37

Intervals for Health in Men's partner bands, and a closer look at its urethral chlamydia. The project owner asked which tests still fail and why, approved adding the intervals and searching for how the urethral diagnoses were confirmed, and suggested two explanations to check: chlamydia cured by gonorrhea treatment, and infections that clear in six weeks. How it is done is Claude's choice and has not been reviewed. No parameter changed, so no result moves.

- **`validation_targets.csv`**: the 20 Health in Men rows by partner band have 95% intervals. The paper gives rates without them, but hazard ratios with them. The person-years in each band that reproduce all 15 published hazard-ratio intervals (within 1.5%) give the number of infections behind each rate, and the interval is the exact Poisson one. A test repeats the check. (Earlier notes said the paper reported no interval; that is true of the rates only.) Its Table 3 labels the one-partner band as the reference, but the ratios are against 2–5 partners.
- **Network appendix, Table A5.6** (new): three explanations for the model giving about half of Health in Men's urethral chlamydia, each also compared with PrEPX.
  - *Clearing in six weeks* closes the gap, but puts PrEPX at 1.9 times observed, and small studies of untreated men have most infections lasting longer.
  - *Cured by gonorrhea treatment* covers about a tenth of the gap.
  - *Reported, but not laboratory-confirmed* could cover nearly all of it, and has the most indirect support. No paper found says whether the reports were checked.
- The seven failing tests are described as three problems. The count is unchanged: the self-reported diagnoses still count as tests, because dropping them after seeing them fail would flatter the model.
- Papers read for this and not used are in [EXCLUDED_REFERENCES.md](EXCLUDED_REFERENCES.md), sections 3 and 4.

## v0.36

Dating and settled relationships are separate, and how often people have sex with a new partner is measured. The project owner asked for a plausible number of sex acts per partner for heterosexual people that tells "established relationship" sex from "dating" sex; said non-monogamy with a long-term partner should not be a basic assumption; and chose separate dating and settled roles. The survey, the derivations, the ranges and the model rules are Claude's choices and have not been reviewed.

**Data.**

- **`scripts/derive_nsfg.py`** (new) and **`data/nsfg_partnerships.csv`** (new, 112 rows): the US National Survey of Family Growth's public-use files, 2006–2019. They give the months of first and last sex with each person's three most recent partners, and how often the person had sex in the last four weeks. No published table splits sex between new and established partners, so the script does.
- **Encounters with each new partner**, in place of a year's total sex divided among the year's partners (Natsal-2's `encounter_budget_per_year`, gone; that total is mostly the sex of settled couples):
  - `new_partner_encounters_per_year` 40 / 50 / 61 and `encounters_per_new_partner` 0.5 / 3.4 / 6.8: with *N* new partners in a year, (50 + 3.4 *N*) ÷ *N* encounters with each on average.
  - `new_partner_encounters_log_sd` 1.3 / 1.7 / 2.0: how unequal partnerships are. At five new partners a year the mean is 13 and the median 3; a third of partners are seen once, and one in twenty fifty times or more. It was 43 encounters with each, all partnerships much alike.
- **`new_partners_per_year_*`** for the heterosexual and WSW classes: from NSFG (0.105 / 1.12 / 2.3 / 5.2), in place of assumptions (0.15 / 1.5 / 3 / 6). The top class is still assumed.
- **`ongoing_partners_established_*`** and **`established_partnership_encounters_per_year`** (new): established partners held alongside new ones, for a variant that is off by default.
- **`partner_exposure_elasticity`** (heterosexual people and WSW) fitted again: 0.38 / 0.53 / 0.70 (was 0.35 / 0.5 / 0.7).
- **Source**: one new (`nsfg_puf_2006_2019`; the survey's page is mirrored, the files themselves are downloaded by the script).
- He 2016, the averages in Nordvik & Liljeros 2006 and Natsal-2's budget are in [EXCLUDED_REFERENCES.md](EXCLUDED_REFERENCES.md) for this purpose.

**Model.**

- *Roles.* In the heterosexual and WSW systems, people with at most one partner in the year are settled, in couples that are exclusive by the survey's definition of that class, and pass nothing on. Everyone else is dating and has new partners only. `NetOptions(overlap=True)` adds the established partners NSFG finds alongside new ones (about 30% of people with two or more partners have one).
- *The person in the headline results* has no main or settled partner. For MSM that means one-time partners and the casual partners usual at that number, not main partners as well (`PersonRun(ongoing="casual")`). The MSM population is unchanged.
- *Herpes, HIV and hepatitis B count partners like every other infection.* The rule that counted each partner in full for them (v0.32, adopted to fit herpes by lifetime partners in NHANES) is off: with measured encounters those ratios ask for a γ of 0.52, the value already used for chlamydia, and fit far worse at 1 (log-likelihood −57 against −8). `NetOptions(caught_once=True)` is the old rule.
- `NetOptions(spread=)` is gone with the budget it belonged to.

**What it changes.**

- *Strategy notebook* (Tables 1.1, 1.2): 2026 biomedical ÷ the 2016 ideal in QALYs, perfect / realistic, with v0.35 in brackets:
  - receptive vaginal 1.23 / 0.64 (0.91 / 0.62); insertive vaginal 1.21 / 0.75 (1.01 / 0.73);
  - receptive anal 1.00 / 0.67 (1.13 / 0.66); insertive anal 0.50 / 0.54 (0.61 / 0.61); versatile 0.80 / 0.65 (0.96 / 0.65);
  - sex between women 0.62 (0.62).
  - At perfect adherence the 2016 ideal is now more likely ahead for heterosexual people (in 81% of draws for women, 92% for men), as the simple calculation had it. With few encounters in most partnerships, condoms hold up better over a year.
- *Network notebook* (Table 1.1): at 5 new partners a year, any infection except HPV: MSM in quarterly care 41% (57% with main partners as well, as before), women 36%, men 32%, WSW 13%. 20 partners ÷ 2: 1.8, 2.1, 2.1, 1.7 (heterosexual people were 3.0–3.4).
- *Tests*: 51 of 58 within a factor of two (53). The two lost are herpes in people with one lifetime partner, 2.1 and 2.5 times the observed ratio, which the dropped rule had been adopted to fit. The other five misses are Health in Men, as before.
- *A cost.* Multipliers for heterosexual people are larger: chlamydia 3.7 (1.4), gonorrhea 8.3 (4.0), syphilis 4.3 (3.1), trichomoniasis 11 (4.3); HSV-2's is 1.8 (0.7). With settled couples exclusive, the inputs alone would not keep gonorrhea or trichomoniasis going. Established partners alongside new ones halve both for women.

## v0.35

Trichomoniasis: transmission per act is derived from two studies of couples instead of assumed, and its rise with partner count has a test for the first time. The project owner asked for both ("if it's possible to find quality references for trichomonaisis risk, I'd like to use them") and supplied the Bochner paper. The derivation, the ranges and the choice of what to count as a test are Claude's and have not been reviewed.

- **`per_act` for trichomoniasis (vaginal acts)**: 0.025 / 0.09 / 0.32 per act (grade C, derived), in place of an assumed 0.05 / 0.2 / 0.5 (grade X). No study measures transmission per act. Two studies tested both people in ongoing partnerships: Sena 2007 (177 of 247 male partners of women with trichomoniasis infected, about 3 acts a week, condoms almost never used by most) and Bochner 2017 (195 of the 857 infected women in 7,531 African HIV-serodiscordant couples had an infected partner, median 4 acts in the prior month). Each is inverted through the steady state the network model itself uses for an ongoing partnership, at the men's untreated duration: 0.15 and 0.056 per act. The mode is their geometric mean and the range is each at the end of the duration row that favours it. Both have biases, running opposite ways: some of these men infected the woman rather than the reverse (pushes it up), and a third of Bochner's couples reported any unprotected sex that month, so counting all their acts pushes it down (at a third of the acts Bochner gives 0.17, near Sena's).
- The three **sex-between-women** trichomoniasis rows, which are multiples of the vaginal value, follow it down.
- **`nhanes_2013_2016`** (new cohort, 2 validation targets): trichomoniasis in women by partners in the past 12 months, NHANES 2013–2016 with a nucleic-acid test (Flagg 2019 Table 2): 1.44% (1.05–1.97) at 0–1 partners, 6.39% (4.33–9.34) at 2 or more. The ratio of the two bands is the test; the levels are not, since the overall level is what the model is calibrated to. The criterion for counting it was set before the model's value was computed: a national probability sample, a nucleic-acid test, and partners counted over a stated period. The same table's bands by *lifetime* partners are not entered: trichomoniasis clears, so a prevalent infection reflects recent partners.
- **Sources**: one new (Bochner 2017; no open copy, the project owner supplied it).
- The risk fixture and the reference output are regenerated.

**What it changes.**

- *The new test passes.* Observed prevalence ratio 4.4 (2.7–7.3) between women with two or more partners in the past year and women with 0–1; the model gives 3.8 (2.5–6.2), and its band levels are 1.3% and 5.1% against the observed 1.4% and 6.4%. Trichomoniasis had no test of its gradient before; the three studies that bear on it are in [EXCLUDED_REFERENCES.md](EXCLUDED_REFERENCES.md) with their flaws, and this one is better designed than all three.
- *The condom studies* (strategy appendix, Tables A7.3–A7.6): lower per-act transmission means a condom over many encounters prevents a larger share of trichomoniasis, so the predicted effect grows. Crosby 2003, a composite of three infections, moves from just inside its observed interval to just outside (0.40 against a lower bound of 0.41; it was 0.43), so the model is inside the interval of seven of the nine strong and fair studies instead of eight. Every interval still overlaps.
- *Strategy model*: a heterosexual person's trichomoniasis risk per partner falls by up to 55%; untreated days are unchanged.

## v0.34

The model now has to reproduce the condom studies. Until v0.33 each infection's condom effect came *from* studies of people who say they always use condoms; now it comes from how often a single use fails, and those studies are the test. The project owner asked for this, agreed to allow for over-reported condom use, and asked that studies unlikely to be valid be left out or count for less. The values, the ranges and the design questions are Claude's choices and have not been reviewed.

- **`condom_effectiveness`**: one row per act, 0.76 / 0.91 / 0.965 (grade B, derived), for every infection but HSV-2, in place of nine per-person rows. It is 1 minus the share of uses that leave the partner as exposed as with no condom: 3.5% (semen after use in a randomised trial, Macaluso 2007), 9% (problems reported by clinic patients, Warner 2008), 24% (errors and problems in daily diaries, Crosby 2012). HSV-2 keeps its own per-act row.
- **`condom_use_prob_realistic`**: every row multiplied by 0.84 (0.70–0.93), because some reported use did not happen. Semen markers among women who reported a condom at every act found unprotected sex in 10–56% (Rose 2009, Rosenbaum 2014, Jadack 2006, Mose 2013). How much of those women's sex was unprotected is assumed, and the correction is applied to everyone, men and MSM included, by assumption.
- **`condom_study_encounters`** is gone, with the conversion from per-person to per-act effects (`Options.condom_scale`).
- **`data/condom_studies.yaml`** (new): sixteen results from twelve papers, each with its encounters, comparison group and design grade. `lib/safer/condoms.py` predicts each from the model's inputs.
- **Which studies count.** Three questions: partners known to be infected, or each person compared with themselves; infections new; condom use asked about for the same period. Three yeses are strong, two fair; the seven results with fewer are shown and not counted. The questions were written after the model's misses were known.
- **`EXCLUDED_REFERENCES.md`** (new, at the project owner's request): references considered for some part of the model and not used, with the reason, above all those that contradict the model.
- **`NetOptions(spread="partners")`** (new, off): divides a heterosexual person's year of sex among their actual partners, not among the partnerships the model counts.
- **Sources**: eleven new. Crosby 2003 and Weller & Davis 2002 are known only through papers that quote them.
- The risk fixture and the reference output are regenerated.

**What it changes.**

- *The condom studies* (strategy appendix, Tables A7.3–A7.6): the prediction is inside the observed interval for eight of the nine strong and fair results, and for four if every report of condom use is believed. The miss is HPV (Winer 2006: 0.64 predicted, 0.30 observed), probably because HPV's transmission per act is set too high. It agrees with five of the seven weak ones.
- *Strategy notebook* (Tables 1.1, 1.2): condoms do more, so the 2016 ideal does better at perfect adherence. 2026 biomedical ÷ the 2016 ideal in QALYs, perfect / realistic, with v0.33 in brackets:
  - receptive vaginal 0.90 / 0.62 (0.77 / 0.62); insertive vaginal 1.00 / 0.73 (0.96 / 0.74);
  - receptive anal 1.13 / 0.66 (0.96 / 0.67); insertive anal 0.61 / 0.61 (0.58 / 0.61); versatile 0.96 / 0.65 (0.85 / 0.65);
  - sex between women 0.62 (0.62).
  - Simple calculation, perfect adherence: 1.44 and 1.49 for receptive and insertive vaginal sex (1.09 and 1.45), 1.00, 0.45 and 0.78 for receptive, insertive and versatile anal sex (0.91, 0.44 and 0.73).
- *What is still open*: for heterosexual people who use either strategy perfectly, the answer turns on how often people have sex with each new partner. About 43 times each gives the ratios above; about 20 gives 1.10 for both (appendix Table A6.4).
- *Network model*: hardly moves. 52 of 57 tests, as before. The model with none of its three additions passes 50 (49).

## v0.33

The strategy notebook now reads one person's risk off the network model's populations, and the calculation it used before stays as a check beside it (the project owner's decision, December 2026). That needed the network model to solve 1996, which it did not before. How it is done, and the 1996 inputs, are Claude's choices and have not been reviewed.

- **1996 in `network.yaml`**, with five new rows:
  - `screened_share` (MSM, at least yearly): PERT 0.15 / 0.30 / 0.5, assumed.
  - `quarterly_share` (MSM): 0. PrEP did not exist.
  - `swab_share_routine` (MSM): the 2006 values, assumed.
  - `prevalent_years_per_infection` (HIV): PERT 12 / 15 / 19 years, derived from 650,000–900,000 people living with HIV in 1992 (Karon 1996) and about 49,000–58,000 new infections a year (Hall 2008).
  - `hiv_diagnosed_unsuppressed_share`: PERT 0.8 / 0.93 / 1.0, assumed. Combination treatment had only just been licensed.
- **Source** (one new): Karon 1996, JAMA 276:126–31, read as its PubMed abstract only when the row was made; the full paper, read since, confirms the figure. No open copy was found.
- No existing row changed.

**What it changes.**

- *Network model*: nothing for 2006 to 2026. Its notebook no longer runs the strategy comparison, which now lives in the strategy notebook, and its appendix loses the section that bridged the two.
- *Strategy notebook*: every number. 2026 biomedical ÷ the 2016 ideal in QALYs, each in its own decade, at perfect / realistic adherence (simple calculation, which is the notebook's earlier one, in brackets; Tables 1.1 and 1.2):
  - receptive vaginal 0.77 / 0.62 (1.09 / 0.65); insertive vaginal 0.96 / 0.74 (1.45 / 0.86);
  - receptive anal 0.96 / 0.67 (0.91 / 0.95); insertive anal 0.58 / 0.61 (0.44 / 0.56); versatile 0.85 / 0.65 (0.73 / 0.89);
  - sex between women 0.62 (0.58).
- v0.32's comparison of the two notebooks (0.81 and 0.86 against 1.10 and 1.46) was not like for like: the network notebook put both strategies in the 2026 population, and the strategy notebook put each in its own decade. Like for like it is 0.77 and 0.96 against 1.09 and 1.45.
- *A weakness found on the way.* For heterosexual people the network calculation gives perfect condom use less effect over a year than condom studies measured: 18% against 49% for chlamydia, 6% against 45% for gonorrhea, 19% against 68% for HPV (strategy appendix, Table A7.3). If condoms protect over the model's 43 encounters per partner as well as the studies found over about a dozen, the perfect-adherence ratios become 0.89 and 1.02 (Table A6.4). That comparison is therefore open.


## v0.32

Two things the project owner asked for: a fix for the network model's herpes, which rose too slowly with lifetime partners, and better references for how long trichomoniasis lasts. The owner supplied the papers that had no open copy. How the herpes rule works, and the ranges of the new rows, are Claude's choices and have not been reviewed.

- **`caught_once`** (new, `network.yaml`; HSV-2, HIV and hepatitis B in the heterosexual and WSW systems): infections a partner can give you only once, because they last for life or leave immunity. Exposure to them is the number of distinct partners, not *N*^γ, and the year's encounters are spread over those partners. With γ at 0.5 someone with fewer than one new partner a year had *more* exposure than partners: a person with one lifetime partner was treated as having had about four. No new parameter is fitted. The rule was chosen after seeing the misfit against NHANES, so those six ratios are no longer a fair test.
  - Not applied to MSM, whose classes count one-time partners: EXPLORE's HSV-2 hazard ratio is far flatter than the rule would make it.
  - Not applied to HPV: it would push two more of Natsal-3's ratios for men outside a factor of two.
  - `NetOptions(caught_once=False)` is the earlier behaviour.
- **`untreated_duration_years`, trichomoniasis**, was assumed and is now derived (grade C).
  - Women: PERT 0.4 / 0.69 / 1.5 years (was 0.5 / 1.0 / 3.0). CDC's 252 days to natural clearance (Lewis 2021), from 37 infections in US adolescents swabbed weekly (Van Der Pol 2005); in Colombia about half of 69 infected women had cleared within six months (Hernandez-Buelvas 2021).
  - Men: PERT 0.05 / 0.11 / 0.25 years (was 0.03 / 0.1 / 0.5). Of 67 untreated men seen again, 27 had cleared, a mean of 31 days (Krieger 1993, Van Gerwen 2024, and Schwebke 2011 as Van Gerwen reports it); CDC has 52 days.
- **`p_symptomatic`, trichomoniasis**: same values, traced to the model behind them (Lewis 2021). They are fitted to treated cases, not observed, and are marked derived.
- **`condom_effectiveness`, trichomoniasis**: same values (0.2 / 0.5 / 0.8), now with evidence behind them: Crosby 2012 and Gallo 2007, for chlamydia, gonorrhea and trichomoniasis together (grade C, extrapolated; was X).
- **Validation targets** (2 new rows): CDC's modelled new trichomoniasis infections among people aged 15–39 in 2018, 3.7 per 100 women and 3.0 per 100 men a year (Lewis 2021). A consistency check, not a test: it rests on the same clearance data.
- **Sources** (seven new, all read in full): Lewis 2021, Van Der Pol 2005, Hernandez-Buelvas 2021, Krieger 1993, Van Gerwen 2024, Crosby 2012, Gallo 2007. Read and not used:
  - Helms 2008 (trichomoniasis by new partners). It looked like a test of the heterosexual gradient, but women with no partner at all between visits had as many "new" infections as women with one (4.2% and 3.8%), so its culture tests were finding old infections. Ruled out before any comparison with the model.
  - Kenyon 2017 and Alcaide 2016.
  - Bowden & Garnett 2000, as an abstract only: 3–5 years in women, but as the value their model needed, not an observation.
  - No per-act estimate for trichomoniasis was found.
- The risk fixture is regenerated: untreated days for trichomoniasis move, per-partner risk does not.

**What it changes.**

- *Strategy model*: nothing but untreated days for trichomoniasis.
- *Network model* (network appendix, Tables A3.1, A4.1, A5.2, A8.1): 52 of 57 tests within a factor of two (49). The three more are the NHANES herpes ratios that failed, and no other test changes. The five misses are all Health in Men. MSM results do not move.
  - The HSV-2 multiplier for heterosexual people is 0.67 (0.38), and for WSW 0.43 (0.29). The trichomoniasis one rises to 3.9 (3.1), because a shorter infection needs more acquisition to hold the same prevalence.
  - At five new partners a year, any infection except HPV: women 37% (32%), men 32% (30%), WSW 14% (11%), mostly through trichomoniasis. Herpes: women 2.0% a year (0.9%), men 0.5% (0.3%).
  - 2026 biomedical ÷ 2016 ideal, QALYs, perfect adherence: women 0.81 (0.57–1.1; was 0.74), men 0.86 (0.67–1.1; was 0.78). Biomedical is still ahead more often than not (86% and 84% of draws), less clearly than before. The strategy notebook's 1.10 and 1.46 stand, so the two notebooks are closer and still disagree.
  - New trichomoniasis infections are 1.1 (women) and 1.6 (men) times CDC's modelled figures.
  - Still low: herpes prevalence among people with two or more lifetime partners is 0.42–0.61 of NHANES, over an assumed 15 years of sex.


## v0.31

Found while working out why the two notebooks disagreed about 2026 biomedical against the 2016 ideal for heterosexual people at perfect adherence. Condoms against HSV-2 get one value for both sexes, two errors in how the models use encounters are fixed, and HIV and HSV-2 get their first tests. The project owner approved the condom value, the two fixes and the NHANES test, and supplied the papers. The measured rate of movement between classes, the refit that follows from it, the EXPLORE tests and the ranges of the new encounter rows are Claude's choices and have not been reviewed.

- **`condom_effectiveness`, HSV-2**: one row for every act, PERT 0.30 / 0.65 / 0.90 per act (grade C, derived). It replaces 0.96 (0.8–0.99) for the receptive partner and 0.65 (0.2–0.85) for the insertive one, both from Magaret 2016. The figure for women rested on 14 infections and few unprotected acts. Stanaway 2012, which compares each person with themselves over time (419 infections), finds about 77% lower risk per act and no difference between the sexes. Comparisons between people give 28–50% (Martin 2009, Wald 2005, Corey 2004, Gottlieb 2004, Gallo 2008) and are biased towards no effect; none finds women better protected than men.
- **`condom_study_encounters`** (three new rows): the number of encounters over which the per-person condom studies measured their effect. Gonorrhea and chlamydia 10 (6–18; Warner 2008, Warner 2004, Noell 2001), HPV 26 (15–45; Winer 2006), HIV, hepatitis B, syphilis and trichomoniasis 10 (5–30; assumed). **Fix 1**: the strategy and network models convert each per-person effect to a per-act value, and did so over one new partnership's encounters (a median of three), although the studies followed people for months. Over more encounters the same per-person effect means a larger per-act one, so condoms now protect more per act against the infections that pass easily. `Options(condom_scale="own_encounters")` is the earlier conversion.
- **Fix 2, network model**: the year's encounters of a heterosexual person or WSW are now spread over the partnerships the model counts, *N*^γ, not over *N*. Before, a person with many partners lost most of a year's sex: the encounters were divided by *N* and then multiplied by *N*^γ partnerships. No dataset row changes.
- **`activity_class_turnover_per_year`**: PERT 0.3 / 0.5 / 0.8 (grade C, derived), was an assumed 0.5 / 1 / 2. The Dunedin birth cohort (Humblet 2003) reports how many of the people with five or more partners in a year were still in that group three and five years later. Four such figures give 0.40–0.56 a year, 0.48 together (95% 0.38–0.67).
- **`partner_exposure_elasticity`**, the row for heterosexual people and WSW: PERT 0.35 / 0.5 / 0.7, was 0.5 / 0.65 / 0.9. Refitted to the same five chlamydia ratios with the two changes above in the model. The MSM row keeps 0.1 / 0.3 / 0.5.
- **Validation targets** (18 new rows): HSV-2 prevalence by lifetime partners in NHANES 2005–08 (`lifetime_prevalence_pct`, Xu 2010; the model is compared on the ratio of each band to people with 2–4 lifetime partners), and the EXPLORE cohort of 4,295 US MSM in 1999–2003: HIV incidence by partners in the last six months and overall (Koblin 2006), and the same for HSV-2 (Brown 2006). They are tests, not fitted.
- **Sources** (nine new, all read in full): Stanaway 2012, Wald 2005, Gallo 2008, Corey 2004, Gottlieb 2004, Noell 2001, Koblin 2006, Brown 2006, Humblet 2003. Read and not used: Buchbinder 2005 (odds per HIV-negative partner only), Peterman 2006 (people who came back to a clinic), Stanberry 2002 (no condom effect reported).
- The reference model's output (`scripts/reference_output.csv`) and the risk fixture (`tests/fixtures/risk_regression_v0.25.json`) are regenerated: per-partner risk moves for every strategy with condoms.

**What it changes.**

- *Strategy model* (QALYs lost, 2026 biomedical ÷ 2016 ideal, perfect adherence): receptive vaginal 1.10 (was 1.02), insertive vaginal 1.46 (1.24), receptive anal 0.90 (0.91), insertive anal 0.43 (0.41), versatile 0.73 (0.71). At realistic adherence nothing moves by more than 0.02. Giving up condoms now about doubles herpes for a receptive partner at perfect adherence; it was about tenfold.
- *Network model*: 49 of 57 tests within a factor of two. The 45 earlier tests still pass 40; of the 12 new ones 9 pass, and the three that fail are herpes ratios by lifetime partners. The same comparison at perfect adherence: women 0.74 (0.76), men 0.78 (0.70), MSM 0.93 (0.88).
- *The disagreement that started this is still there* for heterosexual people at perfect adherence, and is now explained step by step in the network appendix, §A8: mostly how much each infection weighs in the two models, and for women the number of encounters per partner.

## v0.30

Urethral chlamydia among MSM gets the duration measured among MSM at the rectum. One new parameter row, no new sources. It is an extrapolation chosen after seeing the misfit, made while trying a list of improvements the project owner asked for; the owner has not reviewed it.

- `untreated_duration_years`, chlamydia, MSM pool, urethral acts: PERT 0.17 / 0.36 / 1.2 years (grade X, extrapolated), the values of the rectal and pharyngeal row (ExGen: 140 MSM with weekly swabs, no urine samples). Before, MSM used the row for men in general (mode 1.0 year, CDC's 361 days to natural clearance). No study has followed urethral chlamydia among MSM. Two cohorts say it turns over faster than a year-long infection allows: in PrEPX prevalence at enrolment ÷ diagnoses a year is 0.18 years at the urethra, the same as at the rectum, and in Health in Men 0.12 years. Neither figure sets the value, so both cohorts remain tests.
- `Model._natural_history_at` now looks the duration up with the pool, as it already did for the share symptomatic. The strategy model's untreated days for chlamydia move in the MSM pool and nothing else does; the risk fixture is regenerated (`tests/fixtures/risk_regression_v0.25.json`).
- Tried and not added: treatment as a partner's contact (partner notification, the owner's suggestion for the urethral chlamydia misses). In scratch runs it does little for urethral chlamydia, because the infections a urethral one comes from, at the rectum and throat, are seldom diagnosed; it does more for rectal gonorrhea and then overshoots the diagnoses men reported in NHBS 2014. Also tried: comparing the PrEPX and Health in Men partner bands as the mix of activity classes that would report each count (as for the two cohorts of young women), which changes no test.

What it changes (network notebook and its appendix, which have the numbers): 40 of 45 tests are within a factor of two (37 in v0.29). The model gives 0.97 of PrEPX's urethral chlamydia diagnoses (0.48) and about half of Health in Men's (a quarter); the five remaining misses are all Health in Men (three bands of urethral chlamydia, two of rectal gonorrhea). The chlamydia diagnoses men reported in NHBS 2014 are now 1.5 times observed (1.1). The multipliers for chlamydia among MSM are about 6 at the urethra and 37 at the rectum (1.6 and 74). The MSM exposure elasticity that PrEPX prefers is 0.29 (0.10–0.55); the row keeps 0.3 (0.1–0.5). Without ongoing partners, or with none of the three structural additions of v0.28 and v0.29, the model passes 41 of the 45, one more than the model as used. For a man with five one-time partners a year in quarterly care the chance of an infection other than HPV is 57% (55%), and 20% from the one-time partners alone (23%); a partner's testing routine and last test date matter somewhat less than before (network notebook, Table 2.1).

## v0.29

The network model gains movement between activity classes for heterosexual people and WSW, compares itself with PrEPX the way PrEPX was analysed, and has two heterosexual incidence cohorts as tests (the project owner's decision, after a look at what might stand behind the exposure elasticity). One new parameter row, two refitted rows, two new sources and three new validation targets. The strategy model and its notebooks are unaffected.

- `activity_class_turnover_per_year` (all pools; PERT 0.5 / 1.0 / 2.0, grade X, assumed): the rate at which a person leaves their activity class and joins one in proportion to class size, taking their infections along. Once a year is the assumption in Althaus 2015's model, which pairs it with the sex-act budget (v0.28); the range is a guess. `network.yaml` switches it on for the heterosexual and WSW systems (`class_turnover: true`). MSM have none: their gradient data are diagnoses against a partner count for the same months, which movement does not change.
- `network.yaml`, cohort `prepx`: `hazard_ratio_counts: visits`. PrEPX's hazard ratios come from a time-to-event analysis of a diagnosis of any STI, with visits about every three months, so the model's counterpart is now the chance of a visit with one diagnosis or more in each partner band, not the ratio of summed diagnosis rates. With every partner adding equal exposure the model's ratio for the top band is then about 10 (it was 22), against an observed 2.47.
- `partner_exposure_elasticity` refitted (network appendix §A2). MSM: 0.3 (0.1–0.5), was 0.22 (0.1–0.4); the change is the per-visit outcome. Heterosexual people and WSW (the `all` row): 0.65 (0.5–0.9), was 0.42 (0.3–0.55); the change is movement between classes, which flattens prevalence across classes, so the same survey ratios need a steeper exposure curve. Movement and this exponent trade off: the surveys fit about equally well with less movement and a lower exponent.
- Sources and targets: `walker2012_ct_incidence` (Walker 2012, PLoS One: Australian women aged 16–25 recruited in primary care, 47 incident chlamydia infections) and `aghaizu2014_ct_incidence` (Aghaizu 2014, Sex Transm Infect: London students, 42 incident infections). New measure `incidence_ratio`: chlamydia incidence among women reporting one new partner (3.2, 1.6–6.8) and two or more (4.8, 2.4–9.8) in about three months, against none (Walker, Table 1), and among women with a new partner in the year against none (5.4, 2.4–12.0; Aghaizu, Table 2). They are tests, not fitted. The model's figure for each group is the mix of activity classes that would report that count over the recall period (class share × the Poisson chance of the count at the class's rate): a three-month count says little about a person's rate, and comparing at the count itself would overstate the model's contrast. Cohorts `walker2012` and `aghaizu2014` in `network.yaml` (heterosexual system, women, 2006 era, no routine testing).
- `NetOptions(turnover=0)` is the model without movement; `NetOptions(visit_events=False)` compares PrEPX on diagnosis rates as before; `NetOptions(budget=False, ongoing=False, turnover=0)` with a fixed `elasticity` is the model as it was before v0.28.

What it changes (network notebook and its appendix, which have the numbers): 37 of 45 tests are within a factor of two (31 of 42 in v0.28), including all seven heterosexual ones; the HPV ratios among men in Natsal-3 now pass, and HSV-2 is no longer concentrated among the least active heterosexual people. Heterosexual risk rises faster with partner count than before and is higher at five partners a year. Of the three structural additions of v0.28 and v0.29 only movement is asked for by the tests; the model with none of them passes 37 as well.

## v0.28

The network model gains its two structural additions as part of the model as used (the project owner's decision): how many encounters a new partnership has, and ongoing partners among MSM. Seventeen new parameter rows, one revised row and four new sources. The strategy model and its notebooks are unaffected. The ARTnet microdata needs a data agreement, so the MSM rows are derived from published tables.

- Sources: `jenness2022_partner_services` (Jenness 2022, Sex Transm Dis) and `goodreau2017_disparities` (Goodreau 2017, Lancet HIV), with their supplementary appendices as `jenness2022_partner_services_app` and `goodreau2017_disparities_app` (kept in the cache; `source_links.csv` gives the parent DOI).
- `ongoing_partners_main_<class>` and `ongoing_partners_casual_<class>` (MSM, one per activity class, derived, grade C): ongoing partners held by men with that many one-time partners a year. From ARTnet's degree table (Weiss 2020, Table 3) and its one-time contact rates by degree (Jenness 2022, Supplemental Table 4), by Bayes' rule with a Gamma spread of rates within each degree group fitted to the class shares. Main partners hardly change with class (0.42 to 0.56); casual ones rise from 0.50 to 2.35. Population means 0.45 and 0.70 (ARTnet 0.45 and 0.74). Range ±25%, assumed.
- `main_partnership_encounters_per_year` (79, 60–117) and `casual_partnership_encounters_per_year` (28, 22–59), MSM: anal acts a year from ARTnet's act-rate model (Jenness 2022, Supplemental Table 5), with the Atlanta studies (Goodreau 2017) setting the range.
- `encounter_budget_per_year` (86.6) and `encounters_per_new_partner` (2.2), all pools: the Natsal-2 linear model (Althaus 2015), used by the heterosexual and WSW systems.
- `network.yaml`: the MSM system says that a one-time partner is one encounter (`new_partner_encounters: 1`; ARTnet's classes count one-time partners) and lists its ongoing kinds (`ongoing: [main, casual]`). The heterosexual system spreads the budget over its partners (`new_partner_encounters: budget`; NSFG's classes count every partner in the year), and so does the WSW system, by assumption.
- `partner_exposure_elasticity` is now one row per population, each fitted with these structures in the model (network appendix §A2). MSM: 0.22 (0.1–0.4), from the PrEPX hazard ratios; it was 0.28 (0.2–0.4) for everyone. Heterosexual people and WSW (the `all` row): 0.42 (0.3–0.55), from the ratio of chlamydia prevalence between partner bands in NHANES 2007–2012 and Natsal-3. Those five survey ratios were tests of the model before and now set a parameter; high-risk HPV among women in Natsal-3, not fitted, prefers the same value.
- `NetOptions(budget=False, ongoing=False)` with a fixed `elasticity` gives the model as it was.

What it changes (network notebook and its appendix, which have the numbers): risk for a typical person moves little, MSM risk can now be split between one-time and ongoing partners, the calibration multipliers come nearer 1 for heterosexual people and for most MSM infections but not at the rectum, and the model passes slightly fewer of its tests than the earlier version does.

## v0.27

No value changes and no new parameter rows. Seven sources are added: the literature on why risk rises slowly with the number of partners, and on how published transmission models reach observed prevalence. The project owner supplied the full texts.

- `althaus2015_sex_acts` (Althaus, Choisy, Alizon 2015, preprint): in Natsal-2, heterosexual sex acts in the last four weeks were 6.64 (6.20–7.09) + 0.17 (0.01–0.33) × new partners in the last year. A model in which acts per partner fall with partner count fits chlamydia prevalence by partner number; one with a fixed number of acts per partner does not.
- `nordvik2006_encounters` (Nordvik and Liljeros 2006): the same pattern in a Swedish survey.
- `jenness2017_sti_prep` (Jenness 2017): a network model of gonorrhea and chlamydia among MSM with main, casual and one-time partnerships, whose transmission probabilities are fitted to incidence.
- `althaus2012_ct_models`, `johnson2016_frameworks`, `spicknall2019_ng_sites`, `whittles2017_ng`: how model structure, site-specific routes and fitted natural history change what a model needs to reach observed prevalence.

The network appendix (§A2, Table A2.4) uses two figures from this literature as optional structures, set through `NetOptions` and not through dataset rows, because neither is switched on in the model as used:

- A sex-act budget from Althaus 2015: 87 encounters a year whatever the partner count, plus 2.2 for each new partner.
- Ongoing partners among MSM from ARTnet (`weiss2020_artnet`, already a source): 1.19 per man.

Should either become part of the model, it gets parameter rows then.

## v0.26

No value changes. The project owner supplied the full texts of three studies behind oral PrEP's protection against hepatitis B (v0.25), which had been read as abstracts: Gatanaga 2013, Heuft 2014 and Shilaih 2016. The note on `prep_efficacy_oral_high_adherence` (hbv) now gives the tenofovir-specific results from them.

- Shilaih 2016 (Table 3), adjusted hazard ratios:
  - TDF + FTC, the PrEP combination: 0.16 (0.05–0.55).
  - TDF + lamivudine: 0.03.
  - Lamivudine alone: 0.41.
  - HBV-active ART without HIV suppression: 0.6 (0.2–1.7), so the drug has to be taken.
- Heuft 2014: tenofovir-containing ART HR 0.07 (0.02–0.25).
- Gatanaga 2013: no infections in 233 person-years on TDF-containing ART, against 30 in 446 with no ART.

All three are at least as strong as the PrEP cohort's 0.13 (Mizushima 2023), so the mode of 0.88 and the range stay as they are. Notes do not enter any row's draws, so no result moves. Lee 2026, the source for lenacapavir's zero, is still read as an abstract only: no copy could be obtained.

## v0.25

**Oral PrEP now protects against hepatitis B.** The project owner asked for PrEP's effect on hepatitis B to be modelled. Both drugs in oral PrEP (emtricitabine with tenofovir disoproxil, or with tenofovir alafenamide) are active against HBV. Until now the model gave PrEP no effect on it, so the biomedical strategies were charged with every hepatitis B infection that dropping condoms let through.

- **New rows.** Every `prep_efficacy_*` parameter now has an `hbv` row, and `Dataset.validate` requires one, so a future PrEP product has to state its HBV activity, even if that is zero.
  - `prep_efficacy_oral_high_adherence`, hbv: PERT 0.60 / 0.88 / 0.98, grade C, measured.
    - The PrEP evidence is one cohort of HIV-negative MSM in Tokyo (Mizushima 2023, read in full). It had 1 incident HBV infection in 223 person-years on F/TDF, daily or event-driven, in a daily user who had taken none. Off PrEP there were 21 in 560 person-years. The hazard ratio was 0.13 (95% CI 0.017–0.94), unadjusted because there were too few events to adjust.
    - Cohorts of people with HIV on HBV-active treatment found the same size of effect: Heuft 2014, tenofovir 0.14 vs 2.85 per 100 person-years; Gatanaga 2013, lamivudine or TDF 0.67 vs 6.7; Shilaih 2016, adjusted HR 0.3. These three were read as abstracts only.
    - In MACS (Falade-Nwulia 2015, read in full), treatment protected only when HIV was suppressed, so the effect depends on taking the drug.
    - A Chinese PrEP cohort (Wu 2025: 0 infections in 278 person-years on PrEP, 1 in 130 off it) is consistent but uninformative.
  - `prep_efficacy_oral_typical`, hbv: derived, grade X, because no study measured the effect at trial-typical adherence. It is the high-adherence value scaled by how much of the high-adherence HIV effect trial-typical adherence keeps in the matching HIV rows: 0.73 (0.41–0.88) for all acts and 0.40 (0.10–0.62) for anal sex.
  - `prep_efficacy_lenacapavir`, hbv: 0. Neither lenacapavir nor cabotegravir has any activity against HBV (Lee 2026, abstract read).
- **Model.** PrEP acts per act on HBV as it does on HIV, on top of the vaccine's per-person protection (`Model.prep_pathogens`). `Options(prep_hbv=False)` restores HIV only. The reference regression and appendix §A7 use it, because the reference model has no such effect, and appendix §A6c shows it as the variant "PrEP on HIV only".
- **New sources:** `mizushima2023_prep_hbv`, `falade2015_macs_hbv`, `wu2025_croprep_hbv` (open copies cached), and `gatanaga2013_hbv`, `heuft2014_hbv`, `shilaih2016_hbv`, `lee2026_hbv_tdf_sparing` (no open copy).
- **What changes in the results.**
  - Strategy notebook, heterosexual and WSW scenarios: hepatitis B under 2026 biomedical goes from 2.5–3.1 times the 2016 ideal's to 0.35–0.46 at perfect adherence, and from about 1.3 times to 0.40–0.44 at realistic adherence. For WSW it is 0.14 (Table 1.1).
  - MSM: both the 2016 MSM ideal and biomedical include PrEP. Their hepatitis B risk falls about sevenfold, and the ratio between them barely moves.
  - Hepatitis B is at most 3% of QALYs lost in any scenario (Table 3.1). No headline QALY ratio moves by more than 0.02: insertive vaginal sex at perfect adherence goes from 1.26 to 1.24.
  - Switching biomedical to lenacapavir now raises hepatitis B about sevenfold (appendix Table A6.3).
  - Network model: the risk of people in quarterly care moves in the third significant figure.
  - The risk fixture is regenerated (`tests/fixtures/risk_regression_v0.25.json`). Only HBV per-partner risk moved, and only in the six strategies with oral PrEP.

## v0.24

No value changes. Each analysis is now a results notebook, an appendix notebook and a document in `docs/`, and their tables were renumbered, so two notes that pointed at the old network notebook now point at the network appendix: genital gonorrhea's duration in men (Health in Men's prevalence ÷ diagnoses, now appendix Table A5.3) and `partner_exposure_elasticity` (the fit is in appendix §A2). Notes do not enter any row's draws, so no result moves.

## v0.23

This version follows up the comparisons the network model still failed after v0.22. The project owner asked whether more references or unchecked assumptions could fix them, and for the rest to be documented. Two inputs changed, each from a published measurement; ten validation rows were added; the remaining misfits are documented in the network notebook (§5b, §11). Like the v0.22 corrections, these were chosen after seeing where the model failed.

- **The share of infections with symptoms is now a share of new infections, not of clinic diagnoses.** Kent 2005 reports how many of the infections diagnosed in San Francisco's municipal STD clinic and gay men's health centre were symptomatic. People with symptoms come in; people without are found only if a screen catches the infection before it clears. So the symptomatic share of diagnoses overstates the symptomatic share of new infections. With *s* the share of diagnoses that are symptomatic and *q* the chance that a symptomless infection is found by screening (test sensitivity 0.9 × the chance an infection of duration *D* is still present at a screen every *I* days), the share of new infections with symptoms is *sq* / (1 − *s* + *sq*). `build_dataset.py` does the arithmetic (`_incident_symptomatic`).
  - *Urethral chlamydia among MSM* (new row, population `msm`, host `m`): 0.44 (0.34–0.58). 181 of 314 urethral chlamydial infections (58%) were symptomatic; the mode takes yearly screening, the low end screening every two years, and the high end is the unadjusted share. It was the general-population value, 0.16 (Chesson 2021, from the models behind CDC's incidence estimates), which describes men found by population screening. Other men keep that value. `p_symptomatic` is now looked up with the scenario's pool.
  - *Rectal chlamydia and gonorrhea*: 0.04 (0.02–0.15), from the same clinics (86 of 580 infections, 15%, symptomatic) by the same arithmetic. It was 0.15 (0.08–0.25): the unadjusted share.
- **Only some routine tests include rectal and throat swabs** (new rows `swab_share_routine` and `swab_share_prep_care`, MSM). The network model had every test cover the urethra, rectum and throat. In the American Men's Internet Survey 2017 (de Voux 2019; 10,049 sexually active MSM), 41.5% of HIV-negative men not on PrEP had an STI test in the past year and 14.7% an extragenital one; among men who had used PrEP, 86.5% and 58.1%. About 85% of extragenital testers had a given site sampled (68% both, 19% throat only, 14% rectum only). So the share of testers whose tests sample the rectum, or the throat, is 0.30 (0.20–0.40) outside PrEP care and 0.57 (0.45–0.70) in it (2016; derived, grade C). The 2006 value (0.10) is assumed and the 2026 values (0.40 and 0.70) extrapolated; all three are grade X.
  - In the network model each behaviour names its row (`swabs:` in `network.yaml`) and the MSM system lists `partial_swab_sites: [rectal, pharyngeal]`. At those sites a testing type is a mix of people tested there and people never tested there. A cohort's own protocol still covers every site, and so does a person's own testing in the ego layer. The heterosexual and WSW systems are unchanged. `NetOptions(partial_swabs=False)` restores full coverage. The agent-based check gives each agent the trait.
- **Validation targets** (78 → 88 rows) and two new measures:
  - NHBS 2017 (`nhbs_2017`, five cities; the survey the MSM site prevalence comes from) reported rectal and pharyngeal prevalence separately for men tested and not tested for STIs in the past 12 months. The ratio is a new test (`tested_prevalence_ratio`, four rows): 0.91 and 0.84 for rectal chlamydia and gonorrhea, 0.71 and 0.96 for pharyngeal.
  - PrEPX's prevalence on the day of enrolment, by site (`enrolment_prevalence_pct`, six rows; Traeger 2019). Context, not a test: the men had been tested less often before they enrolled than the model's cohort is.
- **Self-reported diagnoses** (NHBS 2014 chlamydia and gonorrhea, and the MSM syphilis rate): the notes now cite Cunningham 2017, which checked MSM's self-reports against health-department records. 51–56% of men with a recorded infection in the past year reported one as past-year; 16% of men whose last recorded syphilis was older placed it in the past year; 3–6% of men with no record reported one. The errors run both ways and are of similar size, so self-report is not a reason to expect the survey figure to be far below the truth. No value changes.
- **Checked and not changed.**
  - *Urethral chlamydia duration among MSM.* No measurement was found. van Liere 2019 (abstract only; the full text was not read) retested people between screening and treatment (median 10 days): 9% of urine infections had cleared, in a mix of MSM and heterosexual men. That rate would mean three to four months, but the same method gives about five months for vaginal infections, where longer follow-up finds over a year, so it cannot set a duration. Taking the rectal value (0.36 years) for the urethra as well was tried: PrEPX urethral chlamydia goes to 1.1 of observed and Health in Men to 0.5, but NHBS diagnoses go back up to 1.5 times the survey's. Not adopted without a measurement.
  - *Health in Men's testing schedule.* Men were tested yearly by the study and also reported diagnoses made elsewhere in between (45% of anal chlamydia and 67% of anal gonorrhea diagnoses, and nine in ten urethral ones). A shorter effective interval (200 days) improves rectal gonorrhea and worsens rectal chlamydia by as much, and leaves urethral chlamydia where it is. Not adopted.
  - *ExGen rectal gonorrhea*: 20 infections in 70.5 person-years, and partner counts over two months annualised by six, which overstates distinct partners in a year.
  - *CDC's modelled chlamydia incidence*: CDC's clearance time for women is 398 days and this dataset's is 1.35 years (Price 2013's slow-clearing class, via Lewis 2017), which accounts for the model's lower incidence among women.
- New sources: `devoux2019_amis` and `cunningham2017_selfreport` (both read in full, PMC). `fetch_sources.py` cached them.
- **Results that move.** Network model (its Tables 5.1–5.3): there are now 47 tests and the model is within a factor of two of 39 (the same 47 score 38 with the v0.22 inputs). PrEPX urethral chlamydia goes from 0.38 to 0.57 of observed and Health in Men's from 0.17 to 0.29. NHBS diagnoses in the past year go from 1.6–1.9 times the survey's to 1.12. Two things get worse: Health in Men rectal gonorrhea falls from 0.77 to 0.51 of observed, and the new tested-against-untested ratios are 1.34–1.73 of observed where full swab coverage gave 0.97–1.34. MSM risk levels fall a little (any infection except HPV at 5 partners a year in quarterly care: 58%, from 64%), because infections that last longer need fewer new infections to sustain the same prevalence. Strategy model: per-partner risk does not move. Days with untreated chlamydia fall by a fifth to a third for insertive and versatile anal sex (urethral infections are found sooner) and rise by 2–4%, with gonorrhea's, for receptive anal sex; the heterosexual scenarios move by under half a percent. No ranking or headline ratio changes; the plausibility check's implied partner counts move by about one. The risk fixture is regenerated (`tests/fixtures/risk_regression_v0.23.json`).

## v0.22

This version corrects the inputs that kept the network model from matching cohort incidence. The project owner asked what would have to change for the model to validate; the answer was four inputs, not the model's structure (network notebook §5b). Every change replaces an assumed or modelled value with a measured one. The strategy model reads the same rows, so its syphilis, chlamydia and gonorrhea results move too.

- **Syphilis: incidence first, and for MSM from the surveyed population.** `ps_rate_per_100k` becomes **`syphilis_diagnosis_rate_per_100k`** and `syphilis_underascertainment` becomes **`syphilis_infections_per_diagnosis`**. New infections a year = diagnosis rate × infections per diagnosis. Prevalence of untreated infection = that × the expected untreated time of an infection when symptoms bring people to care (`Model.syphilis_untreated_years`); it used to be multiplied by the whole untreated duration, as if nobody with symptoms were treated.
  - *MSM*: the rate was reported primary and secondary (P&S) cases per 100,000 of **all** MSM (about 330 in 2016), while the pool's chlamydia, gonorrhea and HIV prevalence come from NHBS, a venue sample of sexually active men. NHBS asks about syphilis too: 197 of 8,175 men (2.4%) in 2008 and 503 of 9,640 (5.2%) in 2014 reported a diagnosis in the past 12 months. The rows are now 2,400 (2006) and 5,200 (2016) per 100,000, grade C; 1996 (170) and 2026 (5,000) are extrapolated, grade X. Because self-reported diagnoses of any stage already count most infections, the MSM row of `syphilis_infections_per_diagnosis` is 1.0 (0.7–1.5), assumed.
  - *Everyone else*: the rates are unchanged (reported P&S cases), and infections per reported case is 4.2 (3.0–5.5), derived from CDC's 2018 estimate of 146,000 new infections (Kreisel 2021) against 35,063 reported P&S cases (STD Surveillance 2018, Tables 27–29). It was an assumed 1.3.
  - The network model now calibrates syphilis to new infections a year, not to a prevalence (`NetOptions(incidence_targets=...)`).
- **Durations of untreated infection, measured in place of assumed.**
  - Rectal and pharyngeal chlamydia: mode 0.36 years (ExGen's weekly swabs: median 13 weeks, so an exponential mean of 0.36 years), range 0.17–1.2. The mode was 1.0, halfway to Chow 2016's prevalence-to-incidence ratio, which overstates duration.
  - Genital gonorrhea: the times to natural clearance in CDC's 2018 incidence estimates (Kreisel 2021, Table 1): 91.3 days in women (row: 0.17 / 0.25 / 0.4 years; grade C, from a single study of 16 women) and 45.5 days in men (0.08 / 0.125 / 0.25; grade X, `extrapolated`: CDC assumes men clear twice as fast as women). The men's value has one piece of support: in Health in Men, urethral gonorrhea prevalence divided by diagnoses a year gives at most 34 days. One assumed row (0.5 years for both) becomes two.
  - Urethral chlamydia in men: mode 1.0 year (CDC's 361 days), upper end 2.84 years (Lewis 2017's mean). It was Lewis 2017 alone, an inverse gamma with a mean of 5.5 years. No row uses the `inverse_gamma` distribution now; the code for it stays.
- **Gonorrhea prevalence among heterosexual partners is by sex** (2016 and 2026): women 0.29% (0.19–0.42%), men 0.09% (0.05–0.15%), from the same CDC table that gave the both-sexes 0.2% (Kreisel 2021, Table 2: 286 and 90 per 100,000). It has to be, once duration is by sex: with one prevalence for both and a man's infection lasting a third as long as a woman's, the network model gave men about 3 infections per 100 a year, against the 1.25 CDC estimates from case reports. The 1996 and 2006 rows (NHANES, both sexes) are unchanged; NHANES 1999–2008 reports 0.34% for women and no figure for men.
- **Urethral prevalence among MSM, measured in place of assumed.** Chlamydia 1.8% (0.9–2.7%) and gonorrhea 0.5% (0.3–0.8%) for 2016, between Health in Men's first test (0.92% and 0.33%; Jin 2007) and men without urethral symptoms screened in San Francisco (2.7% and 0.8%; Kent 2005). They were assumed at 2.5% and 1.5%. Neither study is of the NHBS population, so the rows are grade C, `extrapolated`. Other eras are scaled as before.
- **Validation targets** (61 → 78 rows) and four new measures:
  - Health in Men's prevalence at its first test (`local_prevalence_pct`, four rows). The network model calibrates to these when it is compared with that cohort, because Sydney in 2001–07 had about a quarter of the gonorrhea of the US surveys. The cohort also gets `test_era: "2016"` in `network.yaml`: it used nucleic acid tests.
  - ExGen (`exgen`: Seattle, weekly swabs): new infections per 100 person-years for rectal gonorrhea, rectal chlamydia and pharyngeal gonorrhea (`infections_per_100py`: every infection counted, not only the diagnosed ones), with partner-count bands built from the reported quartiles.
  - NHBS 2014 (`nhbs_2014`): the share of men who reported a chlamydia (5.3%) or gonorrhea (7.1%) diagnosis in the past year (`diagnosed_past_year_pct`).
  - CDC's estimates of new chlamydia and gonorrhea infections per 100 people aged 15–39 in 2018, by sex (`cdc_2018`, `population_infections_per_100py`; Kreisel 2021, Table 3). A model's output that shares this dataset's clearance times, so it is a consistency check on the heterosexual system's level, not a test.
  - The network model also derives a prevalence ratio between partner bands from the NHANES and Natsal-3 rows; those levels belong to another period and country, so the ratio is the test.
- **Tried and not adopted**: a share of men with symptoms of urethral chlamydia of 58% (Kent 2005) in place of the current row. It closed less than half of the remaining gap for urethral chlamydia and made the gonorrhea fit worse.
- New sources: `cdc_std_2018` (read in full; mirrored) and `spicknall2021_syph` (the paper behind CDC's syphilis estimate; no open copy, so the figures are taken from Kreisel 2021, which tabulates them). The clearance times in Kreisel 2021 are bootstrapped from empirical studies that were not checked here.
- **Results that move.** Network model: syphilis in PrEP cohorts goes from about a fifth of observed to about nine tenths, and the number of test targets within a factor of two rises (network notebook Table 5.3). Urethral chlamydia is still too low. Strategy model: syphilis risk for the MSM scenarios rises several-fold and for the heterosexual scenarios by about half; days with untreated gonorrhea and (for men) chlamydia fall. The regression fixture is renamed `tests/fixtures/risk_regression_v0.22.json` and regenerated; per-partner risk moved only for chlamydia, gonorrhea and syphilis. In the strategy model a woman's gonorrhea risk from a male partner falls by about half and a man's from a female partner rises by about 45%, with the prevalence split.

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
