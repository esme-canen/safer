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

- *Settings.* `calculation`, `calibrated`, `below_one`, `couple_budget`, `lasting`, `backdate`, `joint` (`"sites"` or `"lumped"`), `treats` (`"site"` or `"person"`), `most_sites` (12). `simple()` and `variant(**settings)` give a run on the same network that shares the tables which do not depend on outside partners.
- *Refused networks.* `NetOptions` with `caught_once`, `overlap` or `budget=False`: each changes what a scenario would name or count.
- *What it keeps.* Whole results by scenario (`_results`), outside rates (`_bg`), one-encounter tables (`_H`), the engine's tables (`_tables`), and solved chains (`_solved`).
- *The population is left as it was.* `Equilibrium` keeps every table its ego layer builds, about 1 MB each at 4,000 draws. Every call into it goes through `_background`, which takes out what the call added to `_L`, `_cache` and `_dur`. A test compares the population before and after.
- *Strategies.* A routine is registered in `network.model.cfg["strategies"]` under a name made from its contents (`strategy_name`), and a name is never redefined. A scenario has to be added or evaluated before anything asks the network about its routine by that name.
- *What a named person carries* is read from the population by `_nearest`: the behaviour whose testing is closest to their routine, separately for each infection, between the activity classes on either side of their partner count.

**Private names it reads.** From `Equilibrium`: `_partner_state`, `_parts`, `_recipient`, `_strategy_of`, `_L`, `_cache`, `_dur`, and the solved arrays `prev`, `lam`, `inflow`, `kap`, `immune`, `w`, `comps`, `st`. From `Network`: `_strategy`, `_site`. Also `network._condoms` and `person.KNOWN_AND_IN_POOL`. The tests alone also read `Equilibrium._durations`, `_ongoing_inflow` and `_encounter_hazard`. A change to any of them in `network.py` or `person.py` has to be checked against `tests/test_scenario.py`.

## The scenario file

`safer-dataset/data/scenarios.yaml` holds what the fixed section's tables say, and `test_the_scenario_file_is_the_committed_document` compares the two. To change a scenario, a routine or a level, record it in the document first (as above), then change the file, and give the test the exception by name. The file is marked as work in progress and is not part of the versioned dataset yet.

- `places` and `routines` say who "you" are and what a routine is in each place. `reference` is `dating_5`.
- `scenarios`: 35, giving 136 scenarios over the places. `load(ds)` returns `{"<scenario>@<place>": Scenario}` and expands `you`, `place`, `new`/`years`/`long` (0, 2 and 10 years) and references.
- `not_yet`: the seven scenarios with a known status. They are not loaded.
- `screening`: 36 inputs and their levels. `load_inputs(ds)` returns the 31 that can be judged now. A level may set four of the run's settings (`below_one`, `couple_budget`, `lasting`, `backdate`), or one of the simulation's (`tests`).
- When a known status is built: move its scenarios out of `not_yet`, take out `_refuse_unbuilt`'s case and its test, and update the counts the tests hold (35, 7, 136, 31).

## The simulation

`extract(run, scenario, k, draw)` takes the inputs of one infection in one draw from a run, and `simulate_rates(...)` runs them with `SimOptions`. `mode` is `seed` (one infection put into the group and followed, for the reach and the replay) or `path` (the whole group for thousands of years, for what the joint chain gives). `encounters` is `regular`, `poisson` or `smooth`; `tests` is `staggered`, `together` or `alternating`; `course` is `dated` (symptoms, tests and clearance, each on its day) or `exponential`; `treats` is as in the run.

- Compare with fixed lengths. Stopping after `enough` events pushes rates up: 2–3% at 400 events, under 1% at 4,000.
- `poisson` encounters are not the smooth hazard: each act still has its chance. Only `smooth` with `exponential` courses is the chain's own model.
- `mode="path"` raises for an infection that never ends. Its standard errors come from 50 stretches of equal length.
- What someone brings on the first day starts a fresh course that day, as in the chain. The top of `sim.py` says what this and the redrawing of people every 50 years cost.
- Two runs with one `seed` that differ only in test dates have the same luck everywhere else. Compare test dates that way.
- Test dates exist only here, so `screen` refuses that input and the appendix judges it.

## Tests and timings

- `tests/test_scenario.py` takes about 130 s, half of the whole suite's time. Three groups: the engine against closed forms and generators written out by hand; `ScenarioRun` against `annual_risk`, `ongoing_partner`, `closed_group_member` and `PersonRun`; the file and the simulation.
- Someone with nobody named has to equal the network model bit for bit. Don't tidy the order of sums in `_evaluate`.
- Notebooks at 4,000 draws, populations read from the cache: results 275 s, appendix 18 min, each about 2.6 GB. Run one at a time.
- A scenario at 200 draws takes under a second for up to five people, and about 2.5 s for six.
- The chain over sites grows about threefold for each site. At 4,000 draws: 12 sites, the largest in the file, about 10 s; five heterosexual people in a line up to 40 s for each infection; 15 sites about 6 min and 0.6 GB; 18 sites about 4 h and 4 GB. All 136 scenarios take 7.5 min.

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
- **In `screen`**, F takes each pair of levels both ways round, "cannot say" comes before everything, and `F_nonzero` is only for the table.
- **Never quote a number from fewer than 4,000 draws.** Outcomes near a limit change with the draws.
