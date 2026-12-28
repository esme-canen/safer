# Scenario model: how the code works

Working notes for Claude and anyone changing the code. `CLAUDE.md` at the repo root is the starting point and points here. Read this before changing `lib/safer/scenario/`, `safer-dataset/data/scenarios.yaml` or the two scenario notebooks. It describes the code as it stands; how the model is meant to be read is in `docs/scenario_model.md`, whose section "Rules fixed before the numbers" is never edited. A change to what it says is written first, under "Changes made after the numbers were seen" in the same file.

## The package

`lib/safer/scenario/` is a subpackage on purpose. The kept populations are filed under a hash of `lib/safer/*.py` (`docs/dev/solve_cache.md`), which does not look into subdirectories, so editing the scenario code does not solve 2 GB of populations again. For the same reason nothing in `lib/safer/*.py` may import it (a test checks), and a helper needed from `network.py` can't be added there without paying for a full solve. The scenario file is not read by `Dataset.load` and is not in the cache version either.

| Module | What it has |
|---|---|
| `describe.py` | What a scenario is: frozen, hashable dataclasses (`Scenario`, `Person`, `Partnership`, `Prevention`, `Status`, `Input`, `Level`), the checks (`check`), and the file's loaders (`load`, `load_inputs`, `validate`). |
| `engine.py` | The arithmetic for one infection in one group, on plain arrays. It knows nothing of infections by name, populations or scenarios. |
| `run.py` | `ScenarioRun`: takes the populations' figures, makes the engine's arrays, adds up a scenario's result. Then the rules for reading results: `compare`, `verdict`, `reading_gap`, `threshold`, `screen`. |
| `sim.py` | The event-by-event simulation. It shares no arithmetic with `engine` (a test checks). |
| `figures.py` | Charts for the two notebooks. Colour is the place's. |

**`engine.py`.** The draw is the last axis everywhere, and member 0 is you. A state is a bitmask of who (or which site) is infected.

- `GroupRates` holds one infection with one state a person: `eta[i, j]` (hazard a year from j into i), `rho` (rate of ending), `delta` (the part of it that is a diagnosis), `age` (nan where two people are not partners, and `eta` must be 0 there), the inflow, and a list of `Seed`s, one for each site of each named person. `SiteRates` is the same with one state a body site.
- The headline: `reach` (chance that a seed gets to you), `carry` (what an established part of the group holds on the day a new partnership opens), `replay` with `backdate` and `carried` (lasting infections), `year_risk`. `site_weights` gives where in the body an infection sits. `reach_lumped` and `path_product` exist for comparison.
- The joint chain over sites: `site_chain(rates)` gives first passage, infections per year, days infected and the crowding index. `SiteRates.reduced` drops sites that nothing can infect, and `key` identifies a problem, so that two scenarios that come to the same one are solved once.
- The older chain, one state a person: `stationary`, `today`, `first_passage`. Still used with `joint="lumped"`, above the site limit, and in the appendix's §A5.

**`ScenarioRun(network, scenarios)`.** `risk(sc)` returns per-draw arrays under the keys of `Equilibrium.annual_risk`, plus `fp_*`, `per_year_*`, `days_infected_*` and `days_infected_ex_trich`. `parts(sc)` has what they are made of; its docstring defines every entry. `metrics` lets `analysis.paired` and `analysis.sensitivity` take a run as it stands.

- *Settings.* `calculation`, `calibrated`, `below_one`, `couple_budget`, `lasting`, `backdate`, `joint` (`"sites"` or `"lumped"`), `treats` (`"site"` or `"person"`), `most_sites` (12), `couples_differ` (off). `simple()` and `variant(**settings)` give a run on the same network that shares the tables which do not depend on outside partners.
- *Refused networks.* `NetOptions` with `caught_once`, `overlap` or `budget=False`: each changes what a scenario would name or count.
- *What it keeps.* Whole results by scenario (`_results`), outside rates (`_bg`), one-encounter tables (`_H`), the engine's tables (`_tables`), and solved chains (`_solved`).
- *The population is left as it was.* `Equilibrium` keeps every table its ego layer builds, about 1 MB each at 4,000 draws. Every call into it goes through `_background`, which takes out what the call added to `_L`, `_cache` and `_dur`. A test compares the population before and after.
- *Strategies.* A routine is registered in `network.model.cfg["strategies"]` under a name made from its contents (`strategy_name`), and a name is never redefined. A scenario has to be added or evaluated before anything asks the network about its routine by that name.
- *What a named person carries* is read from the population by `_nearest`: the behaviour whose testing is closest to their routine, separately for each infection, between the activity classes on either side of their partner count.
- *A partner known to have herpes or HIV* (`Status`). `_known(p, k)` is the one place that says whether an infection is known of. `_brings` then gives a stock of 1 and no inflow, in both calculations. `_rates` takes away the ending (HIV would otherwise be "found"), sets the hazard into them to 0, and multiplies the hazard out of them by `_known_to_pass`. That factor holds the whole rule: herpes `d / u`, or the smaller of `d` and the trial's ratio over `u` on therapy; HIV `1 / u`, times the ratio under suppression. `u` is the multiplier for partners who don't know, which every one-encounter table has in it. Someone who catches it from them during the year is an ordinary partner who does not know.
- *On HIV treatment, suppression not known.* Two alternatives, combined by `_patterns` and `year_risk` as vaccination is, weighed by you not having been infected so far. `group_rates` has to be told which: `((member, "suppressed"),)` or `"untreated"`. `on_treatment(sc, k)` lists the members it applies to. Inside the run use `_treated`: `like_for_like` evaluates a copy that is not in the run, under the name of the original, and `on_treatment` would try to add it.
- *`couples_differ`* reads the draws of the herpes hazard as couples who differ (`_over_couples`): one risk, the same in every draw, that falls with the years together. It acts only where a named person is known to have herpes, so a ratio to `status_unknown` then sets one number beside a spread. Compare the known-herpes scenarios with each other instead.

**Private names it reads.** From `Equilibrium`: `_partner_state`, `_parts`, `_recipient`, `_strategy_of`, `_L`, `_cache`, `_dur`, and the solved arrays `prev`, `lam`, `inflow`, `kap`, `immune`, `w`, `comps`, `st`. From `Network`: `_strategy`, `_site`. Also `network._condoms` and `person.KNOWN_AND_IN_POOL`. The tests alone also read `Equilibrium._durations`, `_ongoing_inflow` and `_encounter_hazard`. A change to any of them in `network.py` or `person.py` has to be checked against `tests/test_scenario.py`.

## The scenario file

`safer-dataset/data/scenarios.yaml` holds what the fixed section's tables say, and `test_the_scenario_file_is_the_committed_document` compares the two. To change a scenario, a routine or a level, record it in the document first (as above), then change the file, and give the test the exception by name. The file is part of the versioned dataset, so a change raises the version.

- `places` and `routines` say who "you" are and what a routine is in each place. `reference` is `dating_5`.
- `scenarios`: 42, giving 158 scenarios over the places. `load(ds)` returns `{"<scenario>@<place>": Scenario}` and expands `you`, `place`, `new`/`years`/`long` (0, 2 and 10 years) and references.
- `screening`: 36 inputs and their levels. `load_inputs(ds)` returns them all. A level may set four of the run's settings (`below_one`, `couple_budget`, `lasting`, `backdate`), or one of the simulation's (`tests`).
- The tests hold the counts (42, 158, 36).

## The simulation

`extract(run, scenario, k, draw)` takes the inputs of one infection in one draw from a run, and `simulate_rates(...)` runs them with `SimOptions`. `mode` is `seed` (one infection put into the group and followed, for the reach and the replay) or `path` (the whole group for thousands of years, for what the joint chain gives). `encounters` is `regular`, `poisson` or `smooth`; `tests` is `staggered`, `together` or `alternating`; `course` is `dated` (symptoms, tests and clearance, each on its day) or `exponential`; `treats` is as in the run.

- Compare with fixed lengths. Stopping after `enough` events pushes rates up: 2–3% at 400 events, under 1% at 4,000.
- `poisson` encounters are not the smooth hazard: each act still has its chance. Only `smooth` with `exponential` courses is the chain's own model.
- `mode="path"` raises for an infection that never ends. Its standard errors come from 50 stretches of equal length.
- What someone brings on the first day starts a fresh course that day, as in the chain. The top of `sim.py` says what this and the redrawing of people every 50 years cost.
- Two runs with one `seed` that differ only in test dates have the same luck everywhere else. Compare test dates that way.
- A known status is in `T1` (0 into the person, their factor on the log-escape out of them). Someone on HIV treatment is suppressed or not for a whole replicate (`alternatives`). The number for that is drawn only in a group that has such a person, so every other group keeps its random numbers. A group with a known status can be run by seed and not as a path: nothing ends.
- Test dates exist only here, so `screen` refuses that input and the appendix judges it.

## Tests and timings

- `tests/test_scenario.py` takes about 150 s, half of the whole suite's time. Three groups: the engine against closed forms and generators written out by hand; `ScenarioRun` against `annual_risk`, `ongoing_partner`, `closed_group_member` and `PersonRun`; the file and the simulation.
- Someone with nobody named has to equal the network model bit for bit. Don't tidy the order of sums in `_evaluate`.
- Notebooks at 4,000 draws, populations read from the cache: results 275 s, appendix 18 min, each about 2.6 GB. Run one at a time.
- A scenario at 200 draws takes under a second for up to five people, and about 2.5 s for six.
- The chain over sites grows about threefold for each site. At 4,000 draws: 12 sites, the largest in the file, about 10 s; five heterosexual people in a line up to 40 s for each infection; 15 sites about 6 min and 0.6 GB; 18 sites about 4 h and 4 GB. The 136 scenarios of the file before dataset v0.47 took 7.5 min; the 22 with a partner of known status add little, since a known infection has no joint chain.

Things to know before changing it:

**Engine**

- **`without` and `protected` are different.** Both take someone's infections away. `without` also removes them from the group, so whoever they joined to you is cut off. `protected` keeps them in place, so everyone's standing as new or established stays. `today`, `carry` and `first_passage` read that standing from the ages.
- **`today()["p"]` is 1 where you have no established partnership**, whatever comes in from your own outside partners.
- **`rho` = 0 is allowed in the replay and not in the chains.** `site_chain` refuses it. The older functions raise `LinAlgError` only where the matrix is singular, and give nan where you are infected for certain.
- **`replay` cuts the past into pieces of at most ten years** and raises where the surviving share falls below the smallest ordinary float (a hazard above about 70 a year over a piece).
- **`carry` is first order.** With `newpartner_has_partner` it is somewhat low (most for gonorrhea among MSM), and with one more person behind it is too high. With telling on and you in the established part it can be far too low, or negative. A seed whose reach plus carry is below 0 counts for nothing (`_reach_reading`). Don't read a negative carry as a benefit of telling, and don't offer "your long-term partner starts seeing someone new" with telling in a tool.
- **`site_weights` raises on a nan duration** at a site that can be infected, and ignores one elsewhere.
- **The reach keeps the site for its first step only.** After that a person is one state.

**Runs**

- **Your outside rate is scaled in the site chain** (`_your_inflow`), so that your sites add up to the rate of catching the infection anywhere. This keeps first passage equal to the headline where nobody is named. Named people's rates are not scaled. The price is that your own days infected are probably too few for heterosexual people.
- **A group above 12 sites is followed by person**, and `parts(sc)["joint"]` says so. Five heterosexual people in a line have 12 sites if you are a man and 13 if you are a woman, so the same group can be worked in two ways in two places.
- **HIV that may not be suppressed is refused behind someone whose status is not known** (`describe.check`: `untreated` or `on_treatment` in someone partnered with a named person other than you who has no HIV status). The replay returns a diagnosed person to being able to catch HIV. That is second order for an outside rate of a few percent a year, and wrong beside a source that infects them again and again. In trial runs the figure was 1.2 to about 600 times that of a chain in which a diagnosis is for good among MSM, and up to about 3 times among heterosexual people. The simulation has the same shortcut, so it can't show it. With the far partner suppressed it is worth under 2% in the median after ten years. To lift the refusal, give HIV a state for "diagnosed", and first settle what "status not known" means (`docs/dev/model_choices.md`).
- **One infection at a time overstates a group with a known infection behind someone else.** `year_risk` multiplies the chances of escaping each seed as if they were independent, and a stock of 1 makes the overlap large. Against a chain of the whole group, trial runs gave 1.03 (herpes, MSM) with one such person behind your partner, and 1.27, at most 1.33, with two. Exact where the known person is your own partner.
- **What `check` refuses and lets through about a status.** Refused: a measure that counts one infection where partners are known to have another only; `lasting: steady` in a level with a known status. Let through without a word: `status: {}` (nothing is known); `partners_before` beside a known infection, which is read for the other infections only; a negative test beside one, for the same reason; HIV, or herpes on therapy, in WSW, which the committed table leaves out.
- **A known status changes one infection and nothing else.** No joint chain is solved for herpes or HIV, so the headline and first passage are the same number there too. With `lasting="steady"` a known infection has no figure (nan).
- **With a partner known to have it, the network and simple calculations give the same number for that infection** when nobody else brings any in. Agreement between them says nothing there.
- **No joint chain is solved for HSV-2, HIV or hepatitis B**, so they never get the mark "several at once". `site_rates` raises for them.
- **Under `lasting="history_no_removal"`** HPV still clears in the joint chain. `lasting="steady"` has no figure for a lasting infection in a described person, or for an imported one: results are nan, and `group_rates` raises.
- **A described person and a population type differ for HSV-2, HIV and hepatitis B.** A described person asks their outside partners, so catches these only from partners who don't know. A type (`Person.cls`) does not ask.
- **`partners_before=0` is the lowest class's figure**, not "nothing". It can't be given with `cls`. `partners` has to be stated for everyone.
- **A named routine tests every body site.** The `quarterly` behaviour, which is the MSM place's own routine, swabs only a share of men. `Prevention.swabs="usual"` gives a named man the same share; no scenario uses it.
- **`parts["seeds"][…]["stock"]` is 0 for established people** and curable infections. That doesn't mean they carry nothing: see `carry`.
- **Marks:** `entry floored: <k>` is printed as "carries more than the population" and `overlap: <k>` as "several at once". The names in the code are the older ones. Adding someone who passes you nothing can still move the crowding index over its limit.
- **The simple run has its own flags.** Never merge them: the tables print the network calculation's.

**Rules for reading**

- **References are names with a place** (`dating_5@msm`).
- **`simple()` and `variant()` copy the scenarios of that moment.** `compare`, `threshold` and `screen` still work for ones added later.
- **`screen` adds every level's scenario to the runs it is given**, and they keep whole results. Give it throw-away variants, and don't loop over `run.scenarios` meanwhile.
- **`compare` takes the casual partners out of the reference only**, as the fixed rule says. Its docstring says which statistic the verdict uses.
- **Your PrEP with a partner on HIV treatment is not what PrEP does.** The risk is for someone not infected so far, and your routine is taken to have been the same all along. Two years without PrEP and without infection say that the partner is probably suppressed; two years on PrEP say less. So the ratio, PrEP against none, rises with the years together. For MSM it is 0.64 in a new partnership, 0.82 after one year, 1.04 after two and 2.1 after five; for women 0.39, 0.42, 0.44 and 0.53; for men with women 0.30, 0.31, 0.32 and 0.34 (trial figures, 200 draws). At typical adherence the hazard on PrEP is 0.57 of the one without for MSM, 0.38 for women and 0.30 for men with women. What a reader asks is what starting PrEP today would do, whatever they did before: close to the figure for a new partnership at any length (0.64 after two years for MSM). The model has no routine that changes, so give the new partnership's figure for it. Condoms with such a partner have the same problem: always against never is 0.15, 0.24, 0.39 and 1.8 for MSM at the same four lengths. With one status (herpes, HIV untreated or suppressed) there is nothing to learn from the past and the problem does not arise.
- **Ratios to `status_hiv_unknown` run from about a million to several billion**: that couple's risk is almost nil. Show the ratio to `dating_5` beside them.
- **A suppressed partner's figure is a limit on the evidence, and differs by place because the evidence does.** `hiv_suppressed_relative_transmission` has a row for men with male partners and one for everyone else, ten times apart; no infection was seen in either. So "higher than dating with five" for a heterosexual couple means that the studies cannot rule it out, not that it was found. Don't show the verdict without saying so.
- **In `screen`**, F takes each pair of levels both ways round, "cannot say" comes before everything, and `F_nonzero` is only for the table.
- **Never quote a number from fewer than 4,000 draws.** Outcomes near a limit change with the draws.
