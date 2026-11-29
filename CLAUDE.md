# Safer — project guide for Claude

Research project on "the New Safer Sex": how annual STI risk compares across safer-sex strategies (condoms, testing, HBV/HPV vaccines, PrEP, doxyPEP), and how today's options compare with what a careful person did in 1996, 2006 and 2016. Disease risk only; contraception is out of scope. See README.md for the framing.

## Layout

| Path | What | Who owns it |
|---|---|---|
| `safer-dataset/` | Parameter dataset (**v0.12**): `data/parameters.csv`, `data/sources.csv`, `data/strategies.yaml`, plus `scripts/build_dataset.py` (source of truth for the CSVs) and `scripts/reference_model.py` (original reference simulation; heterosexual scenarios only). Its README documents the model and every assumption. | Started in a claude.ai research chat; **now maintained in this repo, which holds the authoritative dataset.** Do not put new simulation code here. Data edits go in `build_dataset.py`; then rerun it and `reference_model.py`. |
| `lib/safer/` | Simulation library: `data.py` (load, validate, sample), `model.py` (Bernoulli model, `Run`), `analysis.py` (paired comparisons, sensitivity), `plots.py` (matplotlib helpers, palette). | This repo |
| `scripts/make_notebook.py` | Generates `simulation.ipynb`: every cell's source lives here. | This repo |
| `simulation.ipynb` | The analysis notebook: headline results, charts, per-pathogen risk and oral-sex share, sensitivity, model checks. **Generated; don't hand-edit.** Committed **with outputs**. | This repo |
| `tests/` | pytest suite: regression against `safer-dataset/scripts/reference_output.csv` (reference mode), a pre-refactor fixture (`tests/fixtures/risk_regression_v0.10.json`; regenerate only on a deliberate model change and say so), reachability of every dataset row, config validation, closed forms vs brute force, plot smoke tests. | This repo |

**Dataset versioning.** Every change to the data (`build_dataset.py`, `strategies.yaml`) increments the dataset version, e.g. v0.6 → v0.7. Update it in all of these:
- the `build_dataset.py` docstring
- the `safer-dataset/README.md` title, plus a short "vX adds …" note, row/source counts and the grade/basis tables
- the `CLAUDE.md` layout row above
- the notebook's "Findings so far" heading (in `scripts/make_notebook.py`)

`.gitignore` has a generic `lib/` rule from the Python template. `!/lib/` re-includes ours; keep that line.

## Environment

```bash
/opt/homebrew/bin/python3.13 -m venv .venv          # already created; Python 3.13
.venv/bin/pip install -e '.[dev]'                   # numpy scipy pandas matplotlib pyyaml + pytest/jupyter
.venv/bin/python -m pytest                          # ~10 s
.venv/bin/python scripts/make_notebook.py --execute   # regenerate simulation.ipynb from the script and execute it (~3 min)
```

The shell's default `python3` belongs to an unrelated virtualenv and lacks numpy. Always use `.venv/bin/python`. The notebook imports the library by inserting `lib/` into `sys.path`, so it works without an editable install. pytest gets `lib` from `pyproject.toml`.

To change the notebook, edit `scripts/make_notebook.py` and rerun it with `--execute`; edits made directly in the `.ipynb` are lost on the next regeneration. After changing library code or the dataset, rerun it so the committed outputs stay current. The **"Findings so far"** cell (in the script) has hand-written numbers: update it when results move.

## Model in one paragraph

For each pathogen and each new partner: partner prevalence × undiagnosed fraction (a sexual-health conversation excludes known-positive partners; in the no-prevention baseline diagnosed HSV-2/HBV partners are added back, v0.7) × probability of transmission over the partnership's encounters. Per-act risk is reduced by condoms and PrEP; an act on a fraction *r* of encounters contributes per-encounter escape `1 − r·a` (v0.9; the old `(1−a)^r` overstated risk); doxyPEP is applied per exposure site; vaccines act per person. Annual risk is `1 − (1 − P)^N` over N new partners. Testing does not change acquisition. It changes expected days with an untreated curable STI, computed in closed form and weighted over the exposure sites the infection may be at (v0.9: rectal and pharyngeal CT/NG are mostly asymptomatic, so `p_symptomatic`, durations and test sensitivity are keyed by site via the `act` column). HPV is two pathogens: `hpv9v` (vaccine types; the vaccine acts on this one only) and `hpv_other` (high-risk types 35/39/51/56/59/66/68, v0.6). Outputs: P(any), P(any excluding HPV, i.e. both HPV pathogens: `HPV_TYPES` in `model.py`), expected infections, QALYs lost, and untreated days, plus per-pathogen values.

Differences from `reference_model.py`, all deliberate:

- **Variability vs. uncertainty.** `acts_per_partnership` is between-partner variability, integrated by Gauss–Hermite quadrature with a one-encounter floor. `Options(acts="uncertainty", min_acts=0)` reproduces the reference behaviour for acts.
- **Common random numbers.** Every cell (profile × era × strategy) uses the same parameter draws, so comparisons are paired: `analysis.paired` (accepts a second `Run` built with the same seed and draw count, e.g. a variant model), `analysis.p_better_matrix`. **Era coupling is comonotonic by default** (rows that differ only by era share a quantile), so cross-era pairs such as 2016 ideal vs 2026 bio are fully paired; `Options(era_coupling="independent")` is the §11c variant. Marginals are identical either way.
- **Decomposition.** `analysis.decompose` splits a (strategy, era) → (strategy, era) change into partner-pool era, harm-row era (era-keyed QALYs per infection and test sensitivity) and strategy, as a Shapley average over orderings of paired log-ratios; `Run.metrics(cell, N, qaly_era=...)` re-weights with another era's QALYs.
- **Caching.** `per_partner_risk_by_site` is cached on a resolved key (so strategies that differ only in components irrelevant to a pathogen share one computation) and `Run.metrics` caches per (cell, N, qaly_era); never mutate returned arrays. `Options(acts_median=...)` moves the encounter distribution's median for sensitivity runs.
- **Sampling.** Each dataset row has its own seeded stream (sha256 of its key), so adding rows doesn't perturb other draws. Draws use Latin hypercube sampling and inverse CDFs.
- **Lookups.** `Dataset.match` uses the most-specific-row-wins rule and raises on ties. `Dataset.validate` also rejects duplicate key cells and lognormal rows whose `low` contradicts their median/97.5th. `Draws.get` has **no defaults**: a missing row raises, and `test_every_dataset_row_is_consulted` fails if a row is unreachable, so don't add rows the model can't reach (and keep the reachability fixtures in that test up to date when adding variants).
- **Site-keyed natural history** (v0.9). `per_partner_risk_by_site` returns expected infections per exposure site; `untreated_days` averages site-specific values with those shares. The reference model uses the host's genital site only.
- **Condom effectiveness scale** (v0.12). `condom_effectiveness` rows whose `units` say "per person" are converted by `Model.condom_act_effectiveness` to the per-act value that reproduces the measured per-partner reduction over the encounter distribution (bisection per draw); per-act rows (HSV-2) are used as is. Applying per-person values per act had made condoms nearly useless against saturating pathogens (gonorrhea ×0.9). `Options(condom_scale="per_act")` is the reference behaviour (the regression test uses it).
- **Ties** in paired comparisons count as one half (`analysis.p_lower`), so identical strategies show 50%, not 0%.
- **Config validation.** `Dataset.validate` checks `strategies.yaml` (fields, condom/prep/vaccine modes resolve to rows, act profiles, site maps cover every act once, scenarios); `basis: measured` requires a source. `per_partner_risk` is split into `per_act_prob`, `encounter_log_escapes`, `doxypep_by_site` and `risk_from_log_escapes`, each testable on its own.
- **Vaccines** act per person and HPV has no prior-exposure discount (see decisions below). `Options(acts="uncertainty", min_acts=0, vaccines="per_act", hpv_prior_exposure=True, status_disclosure="always")` reproduces the reference model; add `pathogens=` the reference model's eight (it has no `hpv_other`), as the regression test and §12 do.
- **PrEP/doxyPEP efficacy** is always looked up as the 2026 product (`INTERVENTION_ERA`). Earlier-era use is flagged `anachronistic`. PrEP efficacy is looked up **per act**, so anal exposure gets the MSM drug-level estimate.
- **Site-specific prevalence** (v0.5). Each act has an *exposure site* (yours; doxyPEP applies there) and a *partner source site* (`partner_source_sites` in `strategies.yaml`). If a pool has act-keyed `prevalence` rows for a pathogen (currently CT/NG/HPV in `msm`), partner sites are independent infections, and `Model.per_partner_risk` enumerates their states. Otherwise there is one any-site infection per partner, which is the reference-model behaviour.
- **Pools and native strategies.** Strategies may carry `pools:`. `Model.native(strategy, era, pool)` and `Model.native_strategies(pool)` give each pool's decade ideals.
- Behaviour lookups (`p_partnership_includes_*`, fractions) pass the pool, so `msm` rows override `all`.

## Decisions the user has made (don't relitigate)

- Individual risk only, with population parameters held fixed. A network/community model (a town where everyone adopts a strategy) is a **later**, separate model.
- Per-year risk with **2, 5 and 15 new partners/yr**. **Keep the per-act numbers.** A per-partnership simplification was considered and rejected.
- Transmission is keyed by **act and role** (`vaginal_receptive`, `fellatio_giving`, …), not by gender or orientation. Population enters only through the **partner pool** (`msw`, `wsm`, later `msm`). Host anatomy (`f`/`m`) is used only for biology: sequelae, clearance, symptoms, vaccine licensure.
- Strategies are **each decade's "responsible" ideal**: 1996 condoms; 2006 + HBV vaccine + yearly testing (HBV added in v0.10 per ACIP's multiple-partner recommendation; not in 1996, when it wasn't in the public conversation); 2016 + HBV/HPV vaccines; 2026 biomedical (oral PrEP + doxyPEP + vaccines + quarterly testing, no condoms); 2026 biomedical + condoms. Plus a no-prevention baseline. The primary comparison is each strategy in its own era; the cross grid separates strategy from partner-pool effects.
- **Adherence is an explicit dimension (v0.10, user's decision), replacing the arbitrary ~95% "ideal" condom use.** Each ideal is written once in `strategies.yaml` with `adherence: [perfect, realistic]` and expanded at load (`data.expand_strategies`) into `<name>_perfect` / `<name>_realistic` (fields `base`, `adherence`). Perfect = condoms on every vaginal/anal act + high-adherence PrEP; realistic = `condom_use_prob_realistic` (era × pool) + `prep_efficacy_oral_typical`. DoxyPEP and testing are identical at both levels until adherence data exist. Headline comparisons show both levels side by side; the ranking flips between them for several scenarios. `Model.native_strategies(pool, adherence=None)` filters by level; plots key colour by `strategy_base` and draw realistic hollow/dashed.
- **Baseline vaccination (v0.10, user's decision):** `none` has `vaccines: cohort`, i.e. `vaccination_coverage` × efficacy for a 25-year-old of that era (infant HBV, adolescent HPV), not "unvaccinated".
- **HPV vaccine**: the licensed age band does not gate protection; it only flags off-label use. The outcome is a **new** vaccine-type infection, so effect = naive efficacy × type coverage, with no prior-exposure discount (user's choice, replacing the reference model's `× (1 − prior exposure at vaccination age)`, which is kept as `Options(hpv_prior_exposure=True)` for §11a).
- **Vaccines act per person** (all-or-nothing): annual risk and expected infections are multiplied by (1 − VE), because trial efficacy is a per-person incidence reduction. `Options(vaccines="per_act")` gives the reference model's per-act treatment. Applies to HBV and HPV.
- **Syphilis prevalence** (v0.10) = reported P&S rate × `syphilis_underascertainment` × `untreated_duration_years` (shared draw); `infectious_prevalence_factor` is gone.
- **Status conversations and symptoms** (v0.7, user's decision):
  - Every strategy except `none` includes a sexual-health conversation, so known-positive partners are excluded, even without testing.
  - `none` has no conversation, so diagnosed partners with chronic latent infections (HSV-2, HBV) are in the pool (`status_disclosure: false`, `diagnosed_relative_transmission`).
  - People with HIV always disclose, in every strategy.
  - Nobody has sex while actively symptomatic, and symptomatic disease gets treated, `none` included. Symptoms act like a positive test. Diagnosed curable infections therefore add no risk.
- **HSV-2 refinements** (v0.8, user's request):
  - Unaware partners are less infectious per act (~0.8×, from Tronstein 2011 shedding).
  - Seroprevalence is corrected for assay sensitivity and specificity (`serology_*`), with the error assigned to the never-diagnosed group.
  - Reference mode does not switch these off.
- **Non-vaccine HPV** (v0.6, user's request): include high-risk types no vaccine covers, since they cause some cervical cancer and precancer; omit low-risk non-vaccine types (minimal harm).
- Scenarios (v0.5): receptive/insertive vaginal × msw/wsm, and receptive/insertive/versatile anal × msm.
- **MSM decade ideals are MSM-specific** (user's choice): 1996 condoms + HBV vaccine; 2006 + testing every 6 months; 2016 + HPV vaccine + oral PrEP + quarterly testing. 2026 strategies are shared by all pools. Heterosexual ideals still run on the msm pool in the cross grid.
- DoxyPEP efficacy at non-cervicovaginal sites comes straight from MSM/TGW trials; at the cervicovaginal site it is extrapolated.

## Working conventions

- Charts follow the dataviz palette in `lib/safer/plots.py`. Colour follows the entity (fixed per strategy base; realistic adherence is hollow/dashed); the baseline is muted grey. No dual axes. Zeros on log axes are drawn as open-ended `<` markers at a floor, not dropped. §4 stacked bars are shares of the mean with the median total annotated (means add, medians don't).
- When reporting results, always give P(any) **with and without HPV**, since HPV dominates the any-infection measure. Quote 90% intervals or paired P(A beats B), not bare medians, and give both adherence levels where they disagree.
- **Every number in the notebook's "Findings so far" must come from a notebook cell** and cite its table (8.1, 9.1, 11.1, 11.3 …). Don't quote ratios of medians from separate tables; use `analysis.paired` (it works across variant runs).
- Treat grade-X / `assumed` inputs that rank high in the sensitivity analysis as research priorities, not findings.
- Dataset rows whose source ID ends in `+` were not re-verified against the original paper.

## Open items / likely next steps

**Top priority: the plausibility check (§12b) shows absolute incidence 3–10× too low for high-partner-number cohorts** (implied 30–60 partners/yr to match PrEPX, the DoxyPEP control arm, iPrEx, Herpevac; the general-population POPI cohort matches at ~8). Likely fixes: a higher-prevalence partner pool for people with many partners (assortative mixing), per-act values for new rather than steady partners, repeat/ongoing partners, co-infection. Ratios between strategies may survive; absolute levels won't.

Research priorities (grade-X or C inputs that the sensitivity analysis ranks high; see §10): HPV per-act transmission (the cited couple rates imply far less than the mode); syphilis under-ascertainment and untreated duration; QALYs lost per HIV infection by era; MSM partner urethral gonorrhea prevalence; oral exposure frequency; acts per partnership; doxyPEP and testing adherence (no rows yet); extragenital natural history and pre-NAAT test sensitivity; MSM realistic condom use.

Done in the review passes (v0.9–v0.11): fractional-act math, curable undiagnosed fraction, site-keyed natural history, no silent defaults, adherence split, cohort-vaccinated baseline, HBV in the 2006 ideal, comonotonic eras, three-factor decomposition, cited findings, config validation, plausibility check.


- MSM pool weak spots: urethral CT/NG prevalence (assumed), pre-2016 site prevalence (scaled), anal 9v-HPV, chronic HBV, HIV QALYs per infection in 2026. HIV dominates MSM burden, so PrEP efficacy for anal sex and HIV QALYs drive the MSM comparisons.
- `hpv_other`: type-specific US prevalence not retrieved (derived from NHANES disease-associated minus 9v); MSM anal prevalence assumed; CIN1/CIN2-3 split by type and the 9v/other incidence split are approximate. Its annual risk (~22–54% under 2026 strategies) inherits the grade-X HPV per-act values.
- Anal-specific HPV prior-exposure/QALY values for MSM. (A partner's site infections are independent; a one-off check found clustering them moves MSM gonorrhea risk 3–20% and QALY ratios not at all, so it is recorded in §13 rather than modelled. Sharing encounter counts across pathogens moves P(any) by ≤1.1%; also left out.)
- Firm up the inputs the sensitivity analysis flags. Heterosexual: cervicovaginal doxyPEP efficacy, chlamydia condom effectiveness, trichomoniasis prevalence (2026) and condom effectiveness. MSM: urethral gonorrhea prevalence, HIV QALYs, the syphilis infectious-prevalence factor. Both: HPV per-act, prior-exposure fractions.
- Validation (§12b) is a plausibility table against seven cohorts via `Model.detection_probability` and an implied partner rate; it is not a calibration. Next: more cohorts (Amsterdam Cohort, Health in Men, DISCOVER), partner-rate data for each cohort, and repeat-infection handling.
- Link testing to burden (the `qaly_duration_scaled` output is a conjectural upper bound).
- Oral sex (no barriers in any era, by design): the heterosexual pools have no separate throat (pharyngeal) prevalence, so oral exposure uses genital-based any-site prevalence. Add pharyngeal CT/NG (and syphilis/HPV where data exist) for `msw`/`wsm`. Kissing and oral–anal sex (rimming) are not modelled; kissing is a proposed route for pharyngeal gonorrhea in MSM. Oral per-act values (gonorrhea fellatio 30–80%) are weak.
- Correlated co-infection within a partner; a network model.
