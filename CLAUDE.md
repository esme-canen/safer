# Safer — project guide for Claude

Research project on "the New Safer Sex". Disease risk only; contraception is out of scope. See README.md for the framing. There are two analyses, and a third in progress on the branch `scenario-model`:

- **The prevention strategy model** (`prevention_strategy.ipynb`): what you do when you have sex. How annual STI risk compares across safer-sex strategies (condoms, testing, HBV/HPV vaccines, PrEP, doxyPEP), and how today's options compare with what a careful person did in 1996, 2006 and 2016.
- **The network model** (`network.ipynb`): how many partners you have and who they are. All nine infections.
- **The scenario model** (`scenarios.ipynb`, in progress): how risk compares between described situations: dating, a couple with outside partners, several ongoing partners, a new partner. It takes outside partners from the network model.

Each analysis is three things: a short **results notebook**, an **appendix notebook** with the analysis that backs it, and a **markdown document** in `docs/` with the model description, the full limitations and the open questions. See "Notebook structure" under Working conventions.

**This file describes the project as it stands; it is not a history, and it is kept short.** The detail is in the documents below; read the one a task calls for before starting on it.

| When | Read |
|---|---|
| Changing `data.py`, `model.py`, `person.py`, `analysis.py`, `condoms.py` or `strategies.yaml` | `docs/dev/strategy_code.md` |
| Changing `network.py`, `abm.py`, `network.yaml` or `validation_targets.csv` | `docs/dev/network_code.md` |
| Changing `lib/safer/scenario/`, `scenarios.yaml` or the scenario notebooks | `docs/dev/scenario_code.md`; and `docs/scenario_model.md`, whose section "Rules fixed before the numbers" is never edited |
| Changing how populations are solved in parallel or cached, or a notebook's scan and variant cells | `docs/dev/solve_cache.md` |
| Adding or changing a source or a dataset row | `safer-dataset/CLAUDE.md` |
| Reading or changing `couple_targets.yaml`, or comparing the scenario model with a study of couples | `docs/scenario_tests.md`, in full. No value of the model may be computed for a study before its entry is committed |
| Quoting a current number, or after results move | `docs/dev/results.md` |
| Saying where a value or a design choice came from; before proposing a change to the model's structure or inputs | `docs/dev/model_choices.md` |
| What a version changed and why, what was tried, the numbers at the time | `safer-dataset/CHANGELOG.md` |
| A reference that was considered and set aside | `safer-dataset/EXCLUDED_REFERENCES.md` |
| How a model works in prose, its limitations, the open research questions | `docs/strategy_model.md`, `docs/network_model.md`, `docs/scenario_model.md` |
| The test on studies the network model had not seen | `docs/fair_test.md` |
| What the user wants done next | `TODO.md` |

Keeping it that way:

- Don't add per-version blocks here: the story of a version goes in the changelog. (The blocks this file carried until 18 December 2026 are in git: `git show 7211e62:CLAUDE.md`.)
- **No results here.** Current numbers live in the notebooks and in `docs/dev/results.md`, which is updated in place when results move; a copy in this file would only need keeping in step.
- A new decision of the user's goes under "Decisions the user has made" here. A choice of Claude's that the user has not reviewed goes in `docs/dev/model_choices.md`, and moves here when the user confirms it.
- A new fact about how the code works goes in the code notes, not here.

## Layout

| Path | What | Who owns it |
|---|---|---|
| `safer-dataset/` | Parameter dataset (**v0.53**). In `data/`: `parameters.csv`, `sources.csv` (with DOI/PMID/PMCID/full-text link from `source_links.csv`), `strategies.yaml`, the network model's `network.yaml` and `validation_targets.csv`, the condom studies the model has to reproduce (`condom_studies.yaml`, hand-written), and what NSFG says about new and established partners (`nsfg_partnerships.csv`) and about how many partners people have by situation (`nsfg_partner_counts.csv`; both written by `scripts/derive_nsfg.py` from 300 MB of public-use files in the gitignored `cache/nsfg/`; run it with `-I`, `--check` recomputes and compares). Also `EXCLUDED_REFERENCES.md` (see Working conventions), `scripts/build_dataset.py` (source of truth for the CSVs), `scripts/fetch_sources.py` (identifiers and open full texts into the gitignored `cache/fulltext/`, or, for web-only sources, into the committed `mirror/`) and `scripts/reference_model.py` (original reference simulation; heterosexual scenarios only). Its README documents the model and every assumption; its `CHANGELOG.md` has one section per version. | Started in a claude.ai research chat; **now maintained in this repo, which holds the authoritative dataset.** Do not put new simulation code here. Data edits go in `build_dataset.py`; then rerun it and `reference_model.py`. |
| `lib/safer/` | Simulation library: `data.py` (load, validate, sample), `model.py` (Bernoulli model, `Run`), `person.py` (`PersonRun`: one person's risk by strategy, read off the solved network populations; the calculation the strategy notebook reports), `analysis.py` (paired comparisons, sensitivity), `plots.py` (matplotlib helpers, palette), `network.py` (network model: `Network`, `Equilibrium`), `abm.py` (agent-based check of the network model), `condoms.py` (`CondomStudies`: what the model's inputs predict for each condom study; `failure_fit`). | This repo |
| `prevention_strategy.ipynb` ← `scripts/make_strategy_notebook.py` | The strategy model's **results** notebook (numbered 1, 2, …): what the model can and cannot tell you, a summary, then §1 what is being compared (the strategies, the scenarios, and all four decades at once, Figure 1.1), §2 the headline comparison (2026 biomedical against the 2016 ideal, Figure 2.1; at 2, 5 and 15 partners, Table 2.2), §3 which infections go up and down, §4 where the harm comes from, §5 what condoms, adherence and oral sex change, §6 the change since 1996, strategy vs partner pool, §7 how far to trust it (the simple calculation beside the network one, Figure 7.1; the levels under both, Table 7.2; top limitations). The generator's `SETUP`, `RUN`, `RISK` and `DECOMPOSE` cell sources are imported by the appendix generator, so both notebooks run the same model. | This repo |
| `prevention_strategy_appendix.ipynb` ← `scripts/make_strategy_appendix.py` | The strategy model's **appendix** (A1–A8): dataset at a glance, per-infection detail, each decade's ideal by infection group (Figures A2.13–A2.18), every paired comparison (Table A3.1, with the simple calculation beside it), the cross grid, sensitivity, other assumptions (A6a vaccines, A6b strategy variants, A6c structural choices, A6d which WSW acts matter), §A7 the simple calculation (the bridge to the network one, cohorts, the condom studies reproduced, Tables A7.3–A7.6, its own variants), §A8 model checks. | This repo |
| `network.ipynb` ← `scripts/make_network_notebook.py` | The network model's **results** notebook (numbered 1, 2, …): what the model can and cannot tell you, a summary, then §1 risk by your number of partners, §2 who your partners are, §3 ongoing partners and closed groups, §4 why risk rises slowly (activity classes, the exposure elasticity), §5 how far to trust it (validation figure and tally, top limitations). The generator's `SETUP` and `VALIDATION` cell sources are imported by the appendix generator. | This repo |
| `network_appendix.ipynb` ← `scripts/make_network_appendix.py` | The network model's **appendix** (A1–A8): activity classes (with encounters per partnership, ongoing partners, and what NSFG finds about new and established partners), the exposure-elasticity fit for each population, the model with and without its three additions and movement between classes against γ, calibration, every validation target, what made the levels fit, sensitivity, agent-based check, and §A8 the test on studies the model had not seen. | This repo |
| `lib/safer/scenario/` | The scenario model: `describe.py` (what a scenario is, and the file's loader), `notification.py` (partners notifying each other about a positive test: the chances, and what one diagnosis brings about), `engine.py` (the arithmetic for one infection in one group), `run.py` (`ScenarioRun`, and the rules for reading results), `sim.py` (an event-by-event simulation that checks it), `readout.py` (a couple read out as a study would have measured it), `targets.py` (the loader for the studies' figures, `couple_targets.yaml`, and whether the model agrees with them), `figures.py`. A subpackage so that editing it does not solve the populations again; nothing in `lib/safer/*.py` may import it. | This repo |
| `safer-dataset/data/scenarios.yaml` | The scenario model's 59 scenarios, their routines, how many partners each kind of person has (`counts`), and the inputs a tool could offer. Hand-written from the tables in `docs/scenario_model.md`, with the changes recorded there. Part of the versioned dataset since v0.47: a change to it raises the version. | This repo |
| `safer-dataset/data/couple_targets.yaml` | The studies of couples the scenario model is tested on: figures, situations, roles. The rules are in `docs/scenario_tests.md`: it is committed before any model value is computed, and an entry doesn't change after that. Read by `lib/safer/scenario/targets.py`. Part of the versioned dataset since v0.49. | This repo |
| `scenarios.ipynb` ← `scripts/make_scenario_notebook.py` | The scenario model's **results** notebook: §1 what is being compared, §2 a couple with outside partners, §3 several ongoing partners, §4 a new partner, §5 a new couple settling down, §6 two ways to read "your risk this year", §7 how far to trust it. Its `SETUP` and `RUN` are imported by the appendix generator. | This repo |
| `scenarios_appendix.ipynb` ← `scripts/make_scenario_appendix.py` | The scenario model's **appendix** (A1–A8): the scenarios, every scenario in every place, against the two existing models, what each person brings, ways of following the group, the simulation, what the results owe to the model's choices, which inputs a tool would offer. | This repo |
| `scripts/compare_couple_studies.py` | Runs the comparison of the scenario model with the studies of couples and writes its tables. **It is run once.** It refuses the studies' file until `docs/scenario_tests.md` names the commit that began the freeze; how the run is done is settled there. Rehearse a change to it on an invented file. | This repo |
| `docs/scenario_model.md`, `docs/scenario_tests.md` | The scenario model in prose: the rules fixed before any result, how it works, what was changed after numbers were seen, what is open with the user, limitations, open questions. And the test on studies of couples: the rules, written before any comparison, and the results (run once, 28 December 2026, and closed; the raw figures are in `docs/scenario_tests_results.md`, which is never edited). | This repo |
| `docs/strategy_model.md`, `docs/network_model.md` | Prose that needs no data: how each model works, the full limitations (the notebooks carry only the top few), and the open research questions. Hand-written; they cite notebook tables and figures, so keep the numbers in step when a notebook is renumbered. | This repo |
| `docs/fair_test.md` | The test of the network model on studies it had not seen: the rules, written before any comparison (December 2026), the search, every candidate with the reason it was kept or left out, and the results. | This repo |
| `scripts/nbgen.py`, `scripts/make_notebooks.py` | The shared notebook-writing helper (`Notebook.md`, `.code`, `.main`; `solve_cache`) used by all six generators, and the script that runs them all with the same flag (`--execute` and `--quick` one at a time, `--text-only` together). | This repo |
| `tests/` | pytest suite (`test_network.py` covers the network model and the agent-based check, `test_person.py` the person-level calculation, `test_scenario.py` the scenario model, `test_readout.py` its read-outs for studies of couples, `test_notification.py`, `test_notification_engine.py`, `test_notification_sim.py` and `test_notification_cross.py` partners notifying each other): regression against `safer-dataset/scripts/reference_output.csv` (reference mode), a risk fixture (`tests/fixtures/risk_regression_v0.25.json`; regenerate only on a deliberate model or data change that moves per-partner risk or untreated days, and say so), reachability of every dataset row, config validation, closed forms vs brute force, plot smoke tests. | This repo |
| `docs/dev/` | Working notes this file points to: `strategy_code.md`, `network_code.md` and `scenario_code.md` (how the code works, and what to know before changing it), `solve_cache.md` (solving in parallel, the kept cache), `model_choices.md` (Claude's choices the user has not reviewed; what was tried and not adopted), `results.md` (where the results stand). Hand-written. | This repo |
| `safer-dataset/CLAUDE.md` | Rules for handling sources, and the queue of sources still cited secondhand. | This repo |
| `TODO.md` | Things the user has decided they want but that aren't done yet. | Shared: the user edits it too. |

All six notebooks are **generated (don't hand-edit)** and committed **with outputs**.

**Dataset versioning.** Every change to the data (`build_dataset.py`, `strategies.yaml`, `network.yaml`, `scenarios.yaml`, `couple_targets.yaml`) increments the dataset version, e.g. v0.6 → v0.7. Update it in all of these:
- the `build_dataset.py` docstring
- a new section at the top of `safer-dataset/CHANGELOG.md` (what changed and why)
- the `safer-dataset/README.md` title, row/source counts and the grade/basis tables
- the `CLAUDE.md` layout row above; and if results moved, `docs/dev/results.md` (its title too)
- the results notebooks' "Summary" headings (in `scripts/make_strategy_notebook.py`, `make_network_notebook.py` and `make_scenario_notebook.py`)

`.gitignore` has a generic `lib/` rule from the Python template. `!/lib/` re-includes ours; keep that line.

## Environment

```bash
/opt/homebrew/bin/python3.13 -m venv .venv          # already created; Python 3.13
.venv/bin/pip install -e '.[dev]'                   # numpy scipy pandas matplotlib pyyaml + pytest/jupyter
.venv/bin/pip install -r requirements.lock            # the exact versions behind the committed outputs; refresh with pip freeze after an upgrade
.venv/bin/python -m pytest                          # ~7 min, two thirds of it test_scenario.py
.venv/bin/python scripts/make_notebooks.py --execute           # all six notebooks, one after the other, because several at once run this 16 GB machine out of memory (~50 min: the strategy and network ones ~27, the scenario ones ~23 on the last run, and an estimated 100 or more with v0.50); also --quick and --text-only
.venv/bin/python scripts/make_strategy_notebook.py --execute   # regenerate prevention_strategy.ipynb from the script and execute it (under 1 min from the kept cache; ~7 min in a joint run after the data or lib/ changed)
.venv/bin/python scripts/make_strategy_appendix.py --execute   # prevention_strategy_appendix.ipynb (~27 min when run with the others: the structural variants solve 60 populations)
.venv/bin/python scripts/make_network_notebook.py --execute    # network.ipynb (~6 min)
.venv/bin/python scripts/make_network_appendix.py --execute    # network_appendix.ipynb (~26 min when run with the others, ~9 min --quick: the γ scans in §A2, the model versions in §A2 and §A5, the agent-based check)
.venv/bin/python scripts/make_scenario_notebook.py --execute   # scenarios.ipynb (~5 min on the last run; an estimated 15–20 with dataset v0.50)
.venv/bin/python scripts/make_scenario_appendix.py --execute   # scenarios_appendix.ipynb (~18 min on the last run; an estimated 90 or more with v0.50, a third of it the 17 scenarios about notification)
.venv/bin/python scripts/make_network_notebook.py --text-only  # markdown-only change: copy the script's text into the executed notebook, keep outputs (~1 s)
.venv/bin/python scripts/make_network_notebook.py --quick      # check a code change: writes network.quick.ipynb (gitignored), 300 draws
```

- **Python.** The shell's default `python3` belongs to an unrelated virtualenv and lacks numpy. Always use `.venv/bin/python`. The notebooks import the library by inserting `lib/` into `sys.path`, so they work without an editable install. pytest gets `lib` from `pyproject.toml`.
- **Flags.** The same three flags work for every generator. Quick runs use 300 draws instead of 4,000 (the network appendix's also uses quarter-size simulations), go to `*.quick.ipynb` and carry a banner, so they can't be committed by mistake; never take findings numbers from them. `--text-only` refuses if any code cell changed, since its outputs would be stale.
- **Changing a notebook.** Edit its generator script and rerun it with `--execute` (or `--text-only` if only markdown changed); edits made directly in the `.ipynb` are lost on the next regeneration. While iterating on code, use `--quick`, then `--execute` once before committing. After changing library code or the dataset, rerun all six with `make_notebooks.py` so the committed outputs stay current; after changing only `lib/safer/scenario/` or `scenarios.yaml`, the two scenario ones. Execute one notebook at a time. A cell source shared with an appendix (`SETUP`, `RUN`, …) changes both notebooks, so re-execute both.
- **Hand-written numbers.** Each results notebook's "Summary" and the opening text of each section (in the script) have hand-written numbers, and so do `docs/*.md` and `docs/dev/results.md`: update them when results move.
- **Same numbers in both notebooks.** A results notebook and its appendix use the same seed and draw count and share their setup cells, so a number that appears in both is identical.
- **Long jobs** run in the background under `caffeinate -is`: if the machine sleeps mid-run (closing the lid does it), a notebook kernel can be left waiting for worker processes that are gone, and the run never ends.
- **Don't edit `lib/` while notebooks are executing**: workers import it when they start.
- **Checking that a change leaves outputs alone:** compare executed notebooks output by output (tables, printed text, figure bytes), not only tables.

Populations are solved in separate processes and the nine default ones are kept between runs in `.cache/solves/<version>/` (gitignored, about 2 GB a version; delete it at will; `SAFER_SOLVE_CACHE=off` keeps nothing). Never point the cache into `safer-dataset/cache`, which is a link into a synced folder. The variant and scan populations are solved again every run, and they are what a run's time goes on; the machine has 16 GB and is usually short of memory. Details: `docs/dev/solve_cache.md`.

## The models in brief

The code notes (`docs/dev/strategy_code.md`, `docs/dev/network_code.md`, `docs/dev/scenario_code.md`) have the full description and the list of things to know before changing each.

**Strategy model.** The strategy notebook reports the **network calculation** (`PersonRun` in `person.py`): one person placed in the network model's solved population for each decade, with the scenario's own acts and the strategy's prevention. The **simple calculation** (`Run`, `PersonRun.simple()`) is the check shown beside it: for each pathogen and each new partner, partner prevalence × undiagnosed fraction × probability of transmission over the partnership's encounters, and annual risk `1 − (1 − P)^N` over N new partners. Transmission per act, condoms, PrEP, doxyPEP, vaccines, testing, untreated days and QALYs are shared code. Condoms and PrEP act per act, doxyPEP per exposure site, vaccines per person. Testing does not change acquisition; it changes days with an untreated curable infection, and only a share of people's routine tests look for trichomoniasis (`trich_test_share`), unless the strategy has the person ask for it (`trich_test_interval_days`: the 2026 ideals do, at every test). HPV is two pathogens (`hpv9v`, `hpv_other`). Every cell (profile × era × strategy) uses the same parameter draws, so comparisons are paired (`analysis.paired`).

**Network model.** People are grouped into **types**: side (`msm`; `het`, women and men; `wsw`) × activity class (bands of new partners a year) × behaviour (`unscreened`, `annual`, `quarterly`, `quarterly_doxy`). For each pathogen and draw, `Network.solve(system, era)` finds the prevalence of every type and site that is consistent with that type's own acquisition rate. Exposure is `(new partners)^γ`, not the partner count, with one γ for MSM and one for the other systems. A multiplier κ per surveyed site and sex is solved in every draw so that each survey prevalence is reproduced. For MSM a new partnership is one encounter, and men in the population hold ongoing main and casual partners alongside. In the heterosexual and WSW systems it is the number of encounters NSFG finds with a new partner, people change activity class about once every two years, the lowest class is *settled* (an exclusive couple, which passes nothing on) and everyone else is *dating*. The **ego layer** (`Equilibrium.annual_risk`, `.person`, …) gives one person's risk by their partner count and by who their partners are; `Equilibrium.validate(cohort)` compares with `validation_targets.csv`. An agent-based simulation (`abm.py`) checks the model as it was before its three additions (encounter rules, ongoing partners, movement between classes); nothing checks those independently.

**Scenario model.** A scenario is you and up to five **named people** joined by partnerships. Partners outside the group come from the network model's solved 2026 populations, which are not changed. Each infection that a named person catches outside, or brings on the first day, counts by its **reach**: the chance that it gets to you before it ends. A group is followed from the day it began, starting with what each person carried then. Beside this headline, a **joint chain** follows every body site of everyone at once and gives first passage, days infected and the warning "several at once". The simple calculation changes only what outside partners bring, so nothing but the simulation checks what happens inside a group, and the simulation shares its inputs. Results are ratios between scenarios with a verdict in words, never one person's percentage.

The traps that come up most:

- **A dataset row's draws are seeded by its key.** Adding rows doesn't perturb other draws; changing a row's key (its act list, for instance) moves every result that uses it.
- **`Draws.get` has no defaults**, and `test_every_dataset_row_is_consulted` fails on a row nothing reaches.
- **Never mutate returned arrays**: they are cached and shared across models.
- **Risk is counted per person.** Don't sum site rates; one partnership can infect several sites.
- **Calibrated prevalence is near threshold**, so it responds about tenfold to changes in transmission. Don't treat a 2× gap at fixed calibrated inputs as a bug without checking the κ factor that closes it.
- **A cohort's predicted incidence ≈ (calibration prevalence ÷ duration) × relative exposure × share diagnosed.** The network sets only the middle factor, so misfits that differ by infection and site come from targets and durations, not structure.

## Decisions the user has made (don't relitigate)

**Scope and framing**

- The user wants "the simplest plausible model that actually explains reality", **several models that check each other, and checks on observed data**. A pass to remove parameters that are not needed is planned and put off until other improvements have been looked at (`TODO.md`).
- The strategy notebook reports the network model's person-level calculation, and the simple calculation stays as an independent check, so headline ratios are shown both ways. Community effects belong to the network model.
- Per-year risk with **2, 5 and 15 new partners/yr**. **The strategy notebook has no curves of risk against partner count (25 December 2026): the network notebook covers that.** It keeps the headline comparison at 2, 5 and 15 partners (Table 2.2). **Keep the per-act numbers.** A per-partnership simplification was considered and rejected.
- Transmission is keyed by **act and role** (`vaginal_receptive`, `fellatio_giving`, …), not by gender or orientation. Population enters only through the **partner pool** (`msw`, `wsm`, `msm`, `wsw`). Host anatomy (`f`/`m`) is used only for biology: sequelae, clearance, symptoms, vaccine licensure.
- Scenarios: receptive/insertive vaginal × msw/wsm, receptive/insertive/versatile anal × msm, and `wsw` × `wsw`.

**The scenario model** (25 and 26 December 2026)

- A third model for scenarios, checked against the first two.
- It covers all four families: a couple with outside partners, several ongoing partners, a partner with a known status or a recent test, and a new couple settling down.
- If a useful tool for the general public is feasible, that comes later. It is decided after seeing which analysis is credible.
- The work stays on a branch.
- The rules for testing it on studies of couples (`docs/scenario_tests.md`) are Claude's; the user approved them on 27 December 2026.
- **Couples start with a baseline rate of infection from before they met**, however they practise monogamy (27 December 2026).
- **Partner counts are set per scenario, by what is expected of the people in it** (27 December 2026), not a round five for everyone.
- **Comparisons with studies count within the limits of the data** (27 December 2026): a lasting positive is one infection unless the study saw it end, and a body site the study didn't test is not compared.
- **Someone with HIV whose virus is suppressed does not pass it on** (27 December 2026): the scenario model gives no risk from them. "On treatment" is kept apart: whether the virus is suppressed is then not known.
- **Partners notify each other about a positive test** (27 and 28 December 2026). The word is "notification", not "telling". Anyone who is notified notifies their other partners right away, before their own result; each step can fail. By default only the partners of the person **diagnosed** are treated without waiting for a result. **HIV is included:** someone diagnosed tells their partners, who test sooner than they would have and often wait with sex until a test after the window period, so they pass it on less and have it for fewer days without knowing. **Someone with HIV always tells their partners that they have been diagnosed** (28 December 2026); that it also holds when it was found because of a notice is Claude's reading. **Notification is instant for now**; delays, with and without pausing sex while waiting, are shown from the simulation beside the results. How often a casual partner is notified depends on the people; 0.65 is accepted as the usual value because it rests on references. In the model's own scenarios notification is a strategy to compare, not the default. It was built before the comparison with studies of couples, not after. **For validation, a study's couples are given the testing and the notification to be expected of that study's population**: what the paper reports, otherwise the usual values. **A diagnosis of trichomoniasis is notified like any other.** Few people are tested for it without symptoms, so couples in the studies are taken to have no routine test for it, apart from the study's own.
- **A partner who has not said that they have HIV does not know it** (28 December 2026), or knows it to be negative: people who know tell their partners, and the exceptions are too rare to model. Nobody in a named group carries a diagnosis quietly. What anyone carries **unknowingly** is unchanged. (Change 12 in `docs/scenario_model.md`.)
- **One change was to be made in the model because of the test on studies of couples, and documented as made because of it** (28 December 2026): "An accurate model is more important here than being as scientifically rigorous as possible, as long as we're clear about the areas where we deviated from that rigor." The change made was chlamydia's transmission per act (dataset v0.52, change 13 there, and `docs/scenario_tests.md`). The user's own reading, that couples keep using condoms for contraception, is right (NSFG: about 14% of acts inside an established partnership, and Nasrullah 2017 on the motive) and is still not the cause of the miss; a condom row for couples is in `TODO.md`. Which change, and the value, are Claude's.
- The design is Claude's (`docs/dev/model_choices.md`). What is open for the user to decide is listed in `docs/scenario_model.md`.

**Strategies and adherence**

- Strategies are **each decade's "responsible" ideal**: 1996 condoms; 2006 + HBV vaccine + yearly testing (HBV per ACIP's multiple-partner recommendation; not in 1996, when it wasn't in the public conversation); 2016 + HBV/HPV vaccines; 2026 biomedical (oral PrEP + doxyPEP + vaccines + quarterly testing, no condoms; **its tests include trichomoniasis every time, 25 December 2026**: someone who cares about it will get tested for it, and the same goes for biomedical + condoms; earlier ideals' tests cover it only for the population's share); 2026 biomedical + condoms. Plus a no-prevention baseline. The primary comparison is each strategy in its own era; the cross grid separates strategy from partner-pool effects.
- **MSM decade ideals are MSM-specific**: 1996 condoms + HBV vaccine; 2006 + testing every 6 months; 2016 + HPV vaccine + oral PrEP + quarterly testing. 2026 strategies are shared by all pools. Heterosexual ideals still run on the msm pool in the cross grid.
- **Adherence is an explicit dimension**, replacing an arbitrary ~95% "ideal" condom use. Perfect = condoms on every vaginal/anal act + high-adherence PrEP; realistic = `condom_use_prob_realistic` (era × pool) + `prep_efficacy_oral_typical`. DoxyPEP and testing are identical at both levels until adherence data exist. Headline comparisons show both levels side by side.
- **Baseline vaccination:** `none` has `vaccines: cohort`, i.e. `vaccination_coverage` × efficacy for a 25-year-old of that era (infant HBV, adolescent HPV), not "unvaccinated".
- **Vaccines act per person** (all-or-nothing), because trial efficacy is a per-person incidence reduction. Applies to HBV and HPV.
- **HPV vaccine**: the licensed age band does not gate protection; it only flags off-label use. The outcome is a **new** vaccine-type infection, so effect = naive efficacy × type coverage, with no prior-exposure discount.
- DoxyPEP efficacy at non-cervicovaginal sites comes straight from MSM/TGW trials; at the cervicovaginal site it is extrapolated.

**What partners know, and symptoms**

- Every strategy except `none` includes a sexual-health conversation, so known-positive partners are excluded, even without testing.
- `none` has no conversation, so diagnosed partners with chronic latent infections (HSV-2, HBV) are in the pool (`status_disclosure: false`, `diagnosed_relative_transmission`).
- People with HIV always disclose, in every strategy.
- Nobody has sex while actively symptomatic, and symptomatic disease gets treated, `none` included. Symptoms act like a positive test. Diagnosed curable infections therefore add no risk.

**Infections**

- **Non-vaccine HPV**: include high-risk types no vaccine covers, since they cause some cervical cancer and precancer; omit low-risk non-vaccine types (minimal harm).
- **HPV transmission per act comes from data, not a guess.** Done for vaginal and anal sex; oral sex is still an assumed quarter of the vaginal value (`TODO.md`).
- **HSV-2**: unaware partners are less infectious per act (~0.8×, from Tronstein 2011 shedding); seroprevalence is corrected for assay sensitivity and specificity (`serology_*`), with the error assigned to the never-diagnosed group. **Condom effectiveness against HSV-2 is 65% (30–90%) per act, the same for both sexes**: it spans Stanaway 2012's within-person ~77% and the between-person 28–50%.
- **The model should reproduce the condom studies**, with over-reported condom use accounted for. Weak studies are listed, not counted (`safer-dataset/CLAUDE.md`).
- **Syphilis prevalence** = reported P&S rate × `syphilis_underascertainment` × `untreated_duration_years` (shared draw). Revised by Claude since (`docs/dev/model_choices.md`, Inputs).
- **The v0.17 review's five value corrections:** MSM realistic condom use from NHBS last-anal-encounter tables (0.58 / 0.45 / 0.20 for 2006 / 2016 / 2026; the user's own figure for the share of last encounters that were anal, 75%, matched the measured 73–74%); condom effectiveness against gonorrhea and chlamydia on the risk-ratio scale (superseded by the per-act condom row); HSV-2 transmission per act as a lognormal spanning Wald 2001 and Magaret 2016 (all four vaginal and anal rows); MSM anal 9v HPV prevalence 45.7% (Meites 2016); gonorrhea male-to-female range 0.21–0.79. Smaller open items are in the dataset README, "Open after the v0.17 review".
- **Infection groups in the strategy notebook.** Charts group the infections by what happens after infection, not by severity: curable (chlamydia, gonorrhea, syphilis, trichomoniasis), herpes (HSV-2), HIV and hepatitis B, and HPV (both kinds). **The curable ones are drawn as two panels (25 December 2026): chlamydia, gonorrhea and syphilis, which doxyPEP acts on, and trichomoniasis, which it does not**; tables keep the combined "curable infection" row beside the two. **The main count of infections, in all four notebooks, is "any infection except HPV and trichomoniasis" (25 December 2026)**, with HPV and trichomoniasis each shown on its own beside it. The reason, given once near the top of each results notebook: both are common, mostly silent and seldom looked for, and health services mostly step in after infection. It describes current practice and doesn't endorse it, and the 2026 ideals still ask for the trichomoniasis test. The older "any except HPV" stays only in appendix Table A3.1. QALYs and untreated days leave nothing out. HIV and hepatitis B are separate panels (a combined panel hid PrEP's effect on HIV behind hepatitis B). QALYs lost carry severity. Figures 2.1 and 7.1 show the paired ratio (how many times higher or lower, median and 90% interval) per scenario and group, on a shared log axis whose halves are tinted by which strategy is lower (`plots.ratio_axis`): the user wants how much better, not only the share of draws in which one is better.

**Women who have sex with women**

- Partners are women who report female partners (the `wsw` pool, a subgroup of `wsm`: prevalence = wsm × `subgroup_prevalence_ratio`).
- Acts: oral sex, fingers, vulva-to-vulva contact and shared toys.
- No barriers (dental dams, gloves, condoms on toys) in any ideal, because the evidence is that few ever used them (Marrazzo 2005, Schick 2012). The ideals are the heterosexual ones without condoms; `ideal_2026_biomedical_condoms` is not a WSW norm.
- In the network model WSW is its own one-sided system, and infections sex between women can't sustain are imported.

**Network model**

- A type-based equilibrium model, checked by an agent-based simulation that borrows its parameters; all nine infections; a look at extra parameters that would make the model match prevalence measurements. Partner traits compared: their partner count, testing recency, prevention use, and new vs ongoing partners including closed groups. It lives in its own notebook.
- In the model as used: the encounter rules for new partnerships and ongoing partners among MSM; movement between activity classes for heterosexual people and WSW; PrEPX compared per visit, as it was analysed; Walker 2012 and Aghaizu 2014 as validation cohorts; NHANES 2005–08 herpes by lifetime partners as a test. (How each is implemented is Claude's work: `docs/dev/model_choices.md`.)
- **Roles:** non-monogamy with a long-term partner is not a basic assumption of the analysis, for any population. Dating and settled are **separate roles**, not one person's mix; settled couples are exclusive. Affairs, open relationships and people who date and then settle get a later notebook on local relationship network types. **The headline MSM person has casual partners and no main partner.**
- **Urethral chlamydia among MSM keeps the 0.36 y duration for now** (agreed 17 December 2026, on Claude's recommendation not to adopt Liu 2026's ~0.23 y). The user may be able to get Liu's weekly data, which would allow a recount by ExGen's rule.
- Health in Men's partner bands carry intervals derived from the paper's hazard-ratio intervals (`HIM_PERSON_YEARS`, `poisson_interval` in `build_dataset.py`).
- **The fair test** (the frozen model against studies it had not seen) was the user's request. **One thing has been changed in response to it, by the user's decision (18 December 2026): the heterosexual γ was refitted with Natsal-2 added to its data**, by rules written before the refit (`docs/fair_test.md`, "After the test"). HIV among MSM and the urethra among MSM stay as tests, with nothing changed for them; **what to do about the remaining misses is the user's to decide.**

## Claude's choices the user has not reviewed

The full list is in `docs/dev/model_choices.md`, with what was tried and not adopted. The user asked for the work in each case; the values, derivations and implementation are Claude's. Don't present them as the user's decisions, and say so when a result leans on one. Check that list before proposing a change to the model: much has been tried already.

The ones results lean on most:

- **The exposure elasticity γ.** The plan had every partner add equal exposure, which fails every gradient check: risk rises far more slowly with partner count than that. γ is fitted to PrEPX's hazard ratios for MSM, and to chlamydia prevalence ratios in three surveys (NHANES, Natsal-3, Natsal-2) for heterosexual people and WSW; the three want different values, and the rules of the refit that added Natsal-2 are Claude's. It is a cross-sectional pattern between people, with no mechanism, and says nothing certain about one person adding partners. **Always state these caveats with network results.**
- **κ** has no clean reading: it compensates for what a count of new partners leaves out. Imported infections take the geometric mean of their system's fitted multipliers, a rule with nothing behind it.
- **Inputs and structure were corrected after seeing the misfit**, more than once, so the standing tests are weaker evidence than for a pre-specified model. The clearest case: urethral chlamydia among MSM takes the rectal duration, an extrapolation adopted after seeing the misfit.
- **Chlamydia's transmission per act in vaginal sex**, cut by a factor of about 2.2 in v0.52 after the test on studies of couples (the user asked for one change and for it to be documented; the value and the derivation are Claude's). Nothing has ever measured this quantity, the row no longer reproduces Lewis 2021's per-partnership figure, the heterosexual chlamydia multiplier rises by about half, and the chlamydia comparisons with couples are no longer evidence for the model. Say so with any chlamydia result for heterosexual people.
- **Trichomoniasis is on the routine panel for only a share of people** (the user asked for it to be modelled, 25 December 2026; the values, and the rule that it is a fixed trait of the person's clinic and not a chance per test, are Claude's). The careful person's routine tests get the same share as everyone's in the ideals before 2026; that the 2026 ideals ask for the test every time is the user's decision.
- **Treatment that sometimes fails** (dataset v0.53, in the scenario model only; the user asked for open question 1 to be addressed). The five shares, the rule that a course is one coin for the person and not one per body site, and the decision to leave the strategy and network models alone are Claude's. A named person's curable infections therefore last a little longer than those of the population type they are read from, and `ScenarioRun(treatment_fails=False)` is what the checks against the other two models use.
- **Derived inputs:** syphilis incidence and prevalence; the condom failure rate per use and over-reporting of condom use; trichomoniasis and HPV transmission per act; encounters with a new partner from NSFG; the movement rate from one cohort (Humblet 2003).
- **The fair test's** rules, the studies chosen and how each is compared.

## Reporting results

Current numbers for the models are in `docs/dev/results.md`, with table references; take numbers for a report from the notebooks themselves.

- **Every number in a notebook's "Summary" or section text must come from a cell of that notebook** (or of its appendix, cited as such) and cite its table or figure. The same goes for numbers in `docs/*.md`. Don't quote ratios of medians from separate tables; use `analysis.paired` (it works across variant runs).
- **Strategy results** come from the network calculation; give the simple calculation's answer too where the two disagree. The infection count to lead with is **any infection except HPV and trichomoniasis**; always give trichomoniasis and HPV beside it, and say for heterosexual people that trichomoniasis is what dropping condoms raises most, since leaving it out favours biomedical. Quote 90% intervals or paired P(A beats B), not bare medians, and give both adherence levels where they disagree.
- **Network results:** give any infection except HPV and trichomoniasis, then HPV, trichomoniasis and any infection at all (`MEASURES` in the network notebook), and say that for lasting infections the figure is the chance of acquiring it for someone who doesn't carry it. Prefer paired ratios between kinds of partner over absolute percentages. Say which role a result is for: the person is dating or has casual partners, and nobody here is in a settled couple.
- **Alongside any network headline, report where validation fails and what the model rests on.** The current list is at the end of `docs/dev/results.md`: the fair test by study and direction, not only the count; where the standing tests fail; what nothing checks; that inputs and structure were corrected after seeing the misfit; the multipliers; and the γ caveats above.
- **The fair-test rows are a fair test only of the model as frozen** (git tag `fair-test-frozen`). The heterosexual γ has been refitted since: Natsal-2's four ratios are now fitted, and the other five heterosexual rows were seen before the refit, so none of the nine is independent evidence for the model as it stands (the nine MSM rows do not depend on that value). Any further change to the MSM urethral inputs or anything else the rows bear on is likewise a change made after the test: say so.
- Treat grade-X / `assumed` inputs that rank high in the sensitivity analysis as research priorities, not findings.
- Dataset rows whose source ID ends in `+` were not re-verified against the original paper.

## Working conventions

- **Notebook structure (user's decision, December 2026, after a review of the text).**
  - *Results notebook*: a box saying what the model can and cannot be used for; a summary of at most seven findings with one or two numbers each; then result sections, each opened by its figure and a short reading of it; a short "how far to trust this" section and the handful of limitations that matter most. Keep it short: nothing goes here only to establish trust.
  - *Appendix notebook*: everything that renders from data and exists to establish trust (fits, calibration, validation rows, sensitivity, variants, model checks). Same seed and draws as the results notebook.
  - *`docs/<model>_model.md`*: prose that needs no data. The model description, the full limitations (grouped, most important first) and the open research questions.
  - The strategy notebook opens with all four decades in one figure, so the basis for every comparison is clear before the headline (user's decision, 25 December 2026).
  - Sections, tables and figures are numbered 1, 2, … in a results notebook and A1, A2, … in an appendix. Number every figure and caption every table. A reference across notebooks says which notebook.
  - Numbers in prose: only the ones that carry the point, to about two significant figures. Restatements of a table (log-likelihoods, per-site multipliers, rank correlations) stay in the table.
  - No version history in notebook prose ("since dataset v0.x"): it belongs in `safer-dataset/CHANGELOG.md`. The exception is the network appendix's §A5, whose subject is what the input corrections changed.
  - Say a caveat once where it applies (the box, and the section that shows it), not in every section.
  - A new result gets a chart if the number matters; a table alone is for lookup.
- **Charts** follow the dataviz palette in `lib/safer/plots.py`. Colour follows the entity (fixed per strategy base; realistic adherence is hollow/dashed); the baseline is muted grey. No dual axes. Zeros on log axes are drawn as open-ended `<` markers at a floor, not dropped. The strategy notebook's §4 stacked bars are shares of the mean with the median total annotated (means add, medians don't).
- **`TODO.md` (user's decision).** When the user decides they want something that isn't done yet, for whatever reason, add it to `TODO.md`. When something on it is finished, remove it in the same change. Only things the user has decided on go there: open research questions and model weaknesses go in the "Open questions" section of `docs/strategy_model.md` or `docs/network_model.md`, and nowhere else. The user edits the file too, so read it before changing it and keep their wording.
- **Sources (the user's rules; in full in `safer-dataset/CLAUDE.md`, with the queue of sources still cited secondhand).**
  - Cite the study that produced a number, not something that repeats it, and check the figure against the study itself.
  - Prefer observed values to modelled ones; derive the model's quantity from the observed one in `build_dataset.py`.
  - Every reference considered and set aside gets an entry in `safer-dataset/EXCLUDED_REFERENCES.md` in the same change, above all one that contradicts the model.
  - Weak studies are listed, not counted: judge a study by its design, not by whether the model agrees with it, and write the criterion down.
  - Read a source from the local copy first (`fetch_sources.py path <source_id>`). Every new source gets a full-text copy when it is added, by open routes only; if there is none, ask the user to fetch it. **Move** a PDF out of `safer-dataset/incoming-papers/` once it is imported.

## Open items

The open research questions for each model are in `docs/network_model.md` and `docs/strategy_model.md` ("Open questions"), most important first. The top ones for the strategy model: how often condoms fail per use, which now matters most for women with male partners at perfect adherence, and HPV's transmission per act in oral sex, with a second measurement for anal sex. The top ones for the network model: a measured duration for urethral chlamydia among MSM, why gonorrhea and trichomoniasis need large multipliers among heterosexual people (overlapping relationships, for the later notebook), who tests by partner count, the syphilis target, the rectal multipliers, and what the fair test left open (HIV among MSM; why the three surveys behind the heterosexual gradient want different values; the urethra among MSM in both directions; and how a cohort is calibrated to its own prevalence). Its question 3 lists the candidates for the simplification pass, and its question 8 what is open about the exposure elasticity.

The primary-source queue is in `safer-dataset/CLAUDE.md`.
