# Safer — project guide for Claude

Research project on "the New Safer Sex". Disease risk only; contraception is out of scope. See README.md for the framing. There are two analyses:

- **The prevention strategy model** (`prevention_strategy.ipynb`): what you do when you have sex. How annual STI risk compares across safer-sex strategies (condoms, testing, HBV/HPV vaccines, PrEP, doxyPEP), and how today's options compare with what a careful person did in 1996, 2006 and 2016.
- **The network model** (`network.ipynb`): how many partners you have and who they are. Curable infections only so far.

## Layout

| Path | What | Who owns it |
|---|---|---|
| `safer-dataset/` | Parameter dataset (**v0.18**): `data/parameters.csv`, `data/sources.csv` (with DOI/PMID/PMCID/full-text link from `data/source_links.csv`), `data/strategies.yaml`, the network model's `data/network.yaml` and `data/validation_targets.csv`, plus `scripts/build_dataset.py` (source of truth for the CSVs), `scripts/fetch_sources.py` (identifiers and open full texts into the gitignored `cache/fulltext/`, or, for web-only sources, into the committed `mirror/`) and `scripts/reference_model.py` (original reference simulation; heterosexual scenarios only). Its README documents the model and every assumption. | Started in a claude.ai research chat; **now maintained in this repo, which holds the authoritative dataset.** Do not put new simulation code here. Data edits go in `build_dataset.py`; then rerun it and `reference_model.py`. |
| `lib/safer/` | Simulation library: `data.py` (load, validate, sample), `model.py` (Bernoulli model, `Run`), `analysis.py` (paired comparisons, sensitivity), `plots.py` (matplotlib helpers, palette), `network.py` (network model: `Network`, `Equilibrium`), `abm.py` (agent-based check of the network model). | This repo |
| `scripts/make_strategy_notebook.py` | Generates `prevention_strategy.ipynb`: every cell's source lives here. | This repo |
| `prevention_strategy.ipynb` | The strategy notebook: headline results, charts, per-pathogen risk and oral-sex share, sensitivity, model checks. **Generated; don't hand-edit.** Committed **with outputs**. | This repo |
| `scripts/make_network_notebook.py` | Generates `network.ipynb`. | This repo |
| `network.ipynb` | The network notebook: activity classes, the exposure-elasticity fit, calibration, validation against cohorts, risk by number and kind of partner, ongoing partners and closed groups, sensitivity, agent-based check, limitations, TODO. **Generated; don't hand-edit.** Committed **with outputs**. | This repo |
| `scripts/nbgen.py` | Shared notebook-writing helper (`Notebook.md`, `.code`, `.main`) used by both generators. | This repo |
| `tests/` | pytest suite (`test_network.py` covers the network model and the agent-based check): regression against `safer-dataset/scripts/reference_output.csv` (reference mode), a pre-refactor fixture (`tests/fixtures/risk_regression_v0.18.json`; regenerate only on a deliberate model or data change that moves per-partner risk or untreated days, and say so), reachability of every dataset row, config validation, closed forms vs brute force, plot smoke tests. | This repo |

**Dataset versioning.** Every change to the data (`build_dataset.py`, `strategies.yaml`) increments the dataset version, e.g. v0.6 → v0.7. Update it in all of these:
- the `build_dataset.py` docstring
- the `safer-dataset/README.md` title, plus a short "vX adds …" note, row/source counts and the grade/basis tables
- the `CLAUDE.md` layout row above
- both notebooks' "Findings so far" headings (in `scripts/make_strategy_notebook.py` and `scripts/make_network_notebook.py`)

`.gitignore` has a generic `lib/` rule from the Python template. `!/lib/` re-includes ours; keep that line.

## Environment

```bash
/opt/homebrew/bin/python3.13 -m venv .venv          # already created; Python 3.13
.venv/bin/pip install -e '.[dev]'                   # numpy scipy pandas matplotlib pyyaml + pytest/jupyter
.venv/bin/python -m pytest                          # ~40 s
.venv/bin/python scripts/make_strategy_notebook.py --execute   # regenerate prevention_strategy.ipynb from the script and execute it (~3 min)
.venv/bin/python scripts/make_network_notebook.py --execute    # regenerate network.ipynb and execute it (~7 min, about 5 of them the agent-based check)
SAFER_NET_DRAWS=300 .venv/bin/python scripts/make_network_notebook.py --execute   # quick look while editing; don't commit this one
```

The shell's default `python3` belongs to an unrelated virtualenv and lacks numpy. Always use `.venv/bin/python`. The notebook imports the library by inserting `lib/` into `sys.path`, so it works without an editable install. pytest gets `lib` from `pyproject.toml`.

To change a notebook, edit its generator script and rerun it with `--execute`; edits made directly in the `.ipynb` are lost on the next regeneration. After changing library code or the dataset, rerun both so the committed outputs stay current. Each **"Findings so far"** cell (in the script) has hand-written numbers: update it when results move.

## Strategy model in one paragraph

For each pathogen and each new partner: partner prevalence × undiagnosed fraction (a sexual-health conversation excludes known-positive partners; in the no-prevention baseline diagnosed HSV-2/HBV partners are added back, v0.7) × probability of transmission over the partnership's encounters. Per-act risk is reduced by condoms and PrEP; an act on a fraction *r* of encounters contributes per-encounter escape `1 − r·a` (v0.9; the old `(1−a)^r` overstated risk); doxyPEP is applied per exposure site; vaccines act per person. Annual risk is `1 − (1 − P)^N` over N new partners. Testing does not change acquisition. It changes expected days with an untreated curable STI, computed in closed form and weighted over the exposure sites the infection may be at (v0.9: rectal and pharyngeal CT/NG are mostly asymptomatic, so `p_symptomatic`, durations and test sensitivity are keyed by site via the `act` column). HPV is two pathogens: `hpv9v` (vaccine types; the vaccine acts on this one only) and `hpv_other` (high-risk types 35/39/51/56/59/66/68, v0.6). Outputs: P(any), P(any excluding HPV, i.e. both HPV pathogens: `HPV_TYPES` in `model.py`), expected infections, QALYs lost, and untreated days, plus per-pathogen values.

Differences from `reference_model.py`, all deliberate:

- **Variability vs. uncertainty.** `acts_per_partnership` is between-partner variability, integrated by Gauss–Hermite quadrature with a one-encounter floor. `Options(acts="uncertainty", min_acts=0)` reproduces the reference behaviour for acts.
- **Common random numbers.** Every cell (profile × era × strategy) uses the same parameter draws, so comparisons are paired: `analysis.paired` (accepts a second `Run` built with the same seed and draw count, e.g. a variant model), `analysis.p_better_matrix`. **Era coupling is comonotonic by default** (rows that differ only by era share a quantile), so cross-era pairs such as 2016 ideal vs 2026 bio are fully paired; `Options(era_coupling="independent")` is the §11c variant. Marginals are identical either way.
- **Decomposition.** `analysis.decompose` splits a (strategy, era) → (strategy, era) change into partner-pool era, harm-row era (era-keyed QALYs per infection and test sensitivity) and strategy, as a Shapley average over orderings of paired log-ratios; `Run.metrics(cell, N, qaly_era=...)` re-weights with another era's QALYs.
- **Caching.** `per_partner_risk_by_site` is cached on a resolved key (so strategies that differ only in components irrelevant to a pathogen share one computation) and `Run.metrics` caches per (cell, N, qaly_era); never mutate returned arrays. `Options(acts_median=...)` moves the encounter distribution's median for sensitivity runs.
- **Sampling.** Each dataset row has its own seeded stream (sha256 of its key), so adding rows doesn't perturb other draws. Draws use Latin hypercube sampling and inverse CDFs.
- **Lookups.** `Dataset.match` uses the most-specific-row-wins rule and raises on ties. `Dataset.validate` also rejects duplicate key cells and lognormal or `inverse_gamma` rows whose `low` contradicts their median/97.5th. `inverse_gamma` (v0.14) is for durations estimated as a clearance rate: the rate is Gamma, the duration its reciprocal. `Draws.get` has **no defaults**: a missing row raises, and `test_every_dataset_row_is_consulted` fails if a row is unreachable, so don't add rows the model can't reach (and keep the reachability fixtures in that test up to date when adding variants).
- **Site-keyed natural history** (v0.9). `per_partner_risk_by_site` returns expected infections per exposure site; `untreated_days` averages site-specific values with those shares. The reference model uses the host's genital site only.
- **Condom effectiveness scale** (v0.12). `condom_effectiveness` rows whose `units` say "per person" are converted by `Model.condom_act_effectiveness` to the per-act value that reproduces the measured per-partner reduction over the encounter distribution (bisection per draw); per-act rows (HSV-2) are used as is. Applying per-person values per act had made condoms nearly useless against saturating pathogens (gonorrhea ×0.9). `Options(condom_scale="per_act")` is the reference behaviour (the regression test uses it).
- **Ties** in paired comparisons count as one half (`analysis.p_lower`), so identical strategies show 50%, not 0%.
- **Config validation.** `Dataset.validate` checks `strategies.yaml` (fields, condom/prep/vaccine modes resolve to rows, act profiles, site maps cover every act once, scenarios); `basis: measured` requires a source. `per_partner_risk` is split into `per_act_prob`, `encounter_log_escapes`, `doxypep_by_site` and `risk_from_log_escapes`, each testable on its own.
- **Vaccines** act per person and HPV has no prior-exposure discount (see decisions below). `Options(acts="uncertainty", min_acts=0, vaccines="per_act", hpv_prior_exposure=True, status_disclosure="always")` reproduces the reference model; add `pathogens=` the reference model's eight (it has no `hpv_other`), as the regression test and §12 do.
- **PrEP/doxyPEP efficacy** is always looked up as the 2026 product (`INTERVENTION_ERA`). Earlier-era use is flagged `anachronistic`. PrEP efficacy is looked up **per act**, so anal exposure gets the MSM drug-level estimate.
- **Site-specific prevalence** (v0.5). Each act has an *exposure site* (yours; doxyPEP applies there) and a *partner source site* (`partner_source_sites` in `strategies.yaml`). If a pool has act-keyed `prevalence` rows for a pathogen (currently CT/NG/HPV in `msm`), partner sites are independent infections, and `Model.per_partner_risk` enumerates their states. Otherwise there is one any-site infection per partner, which is the reference-model behaviour.
- **Pools and native strategies.** Strategies may carry `pools:`. `Model.native(strategy, era, pool)` and `Model.native_strategies(pool)` give each pool's decade ideals.
- Behaviour lookups (`p_partnership_includes_*`, fractions) pass the pool, so `msm` rows override `all`.

## Network model in one paragraph

People are grouped into **types**: side (`msm`: one side; `het`: women and men, who partner with each other) × activity class (bands of new partners a year) × behaviour (`unscreened`, `annual`, `quarterly`, `quarterly_doxy` in `network.yaml`). For each pathogen and parameter draw, `Network.solve(system, era)` finds the prevalence of every type and site that is consistent with that type's acquisition rate: `λ = κ × exposure × P(one standard partnership with a random partner infects the site)` and `π = λD/(1 + λD)`, where *D* is untreated duration under the type's testing interval. **Exposure is `(new partners)^γ`**, not the partner count (see decisions). Mixing: a share ε within one's own class (`like_with_like`), the rest in proportion to exposure offered. κ is one multiplier per pathogen and system, solved in every draw so population prevalence equals that draw's survey prevalence. Per-partnership transmission comes from the strategy model (`Model.partnership_transmission`), so both models share inputs and draws. Chlamydia and gonorrhea are per site; syphilis and trichomoniasis are one infection per person. The **ego layer** (`Equilibrium.annual_risk`, `.person`, `.per_partner`, `.ongoing_partner`, `.closed_group_member`) gives one person's risk by their partner count and by their partners' class, behaviour and days since a negative test. `Equilibrium.validate(cohort)` compares with `validation_targets.csv`.

Things to know before changing it:

- **Risk is counted per person.** `person()["lam"]` is by site; `lam_any` is the rate of infection at one site or more, and `annual_risk`, `ongoing_partner` and `closed_group_member` use the any-site transmission. Summing site rates overstates risk, because one partnership can infect several sites.
- **No steps at class boundaries.** In the ego layer, whom a person meets is interpolated between the activity classes that bracket their partner count (`Structure.class_weights`), so risk is continuous in partner count.
- **Solver.** Sides are updated Gauss–Seidel (simultaneous updates oscillate in the two-sided system). κ multiplies the acquisition *rate* and is found by normalised power iteration; a hazard exponent on transmission could not always reach the target.
- **Pair rule.** A partnership's condom use is the mean of the two people's (`condom_use_scale` in `Model.per_act_prob`); doxyPEP is the recipient's. `own` in the ego methods may be a network behaviour (pair rule applies) or any strategy name from `strategies.yaml` (own condom use applies).
- **Calibrated prevalence is near threshold**, so prevalence responds about tenfold to changes in transmission. Simulated and solved prevalence only agree closely far from threshold (`NetOptions(elasticity=1.0, calibrate=False)`, used by the test and §10) or after re-fitting κ (`abm.refit`, which also returns that elasticity). Don't treat a 2× gap at fixed calibrated inputs as a bug without checking the κ factor that closes it.
- **Agent-based check** (`abm.simulate`, `abm.refit`): one parameter draw, same inputs, no separate calibration, no headline numbers. Variants: `spacing_days` (encounters spread over time) and `treat_all_sites`.
- `NetOptions(elasticity=, assortativity=, overrides={...})` fix inputs for scans and tests. `analysis.sensitivity(network, output)` works because `Network` has `.model`.
- The reachability test solves every network system and era, so network rows count as consulted.

## Decisions the user has made (don't relitigate)

- **Network model (v0.13, user's decisions):** a type-based equilibrium model, checked by an agent-based simulation that borrows its parameters; curable infections first (chlamydia, gonorrhea, syphilis, trichomoniasis), then the rest; partner traits compared are their partner count, testing recency, prevention use, and new vs ongoing partners including closed groups. It lives in its own notebook; the original notebook is "the prevention strategy model".

- The strategy model is individual risk only, with population parameters held fixed. Community effects belong to the network model.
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

## Network model: a finding that changed the design (not a user decision)

The plan had every partner add equal exposure. That fails every gradient check: PrEPX's hazard ratio for >50 vs 1–5 casual anal partners is 2.47 and the proportional model gives about 40. The model therefore has an **exposure elasticity γ** (`partner_exposure_elasticity`, PERT 0.2 / 0.28 / 0.4), fitted to the four PrEPX hazard ratios; NHANES, Natsal-3 and Health in Men, not used in the fit, prefer 0.23–0.36 (notebook Table 3.2). It is a cross-sectional pattern between people, with no mechanism, and says nothing certain about one person adding partners. With γ < 1, κ is about 4–9 and has no clean reading. Always state these caveats with network results.

## Working conventions

- **Cite primary sources (user's rule, v0.16).** Cite the study that produced a number, not a news item, abstract, summary, review or earlier research report that repeats it, and check the figure against the study itself (secondhand reports round and garble: aidsmap's 91.6% was Johnson 2018's 91%; an unsourced note had read a per-partnership range as per act). Use a review only for its own synthesis. When only a secondhand source is at hand, cite it, mark the source id with `+`, and add the primary to the queue below.
- **Prefer observed values to modelled ones (user's rule)** when the evidence is otherwise of similar quality. If the observed quantity is not the model's (e.g. per partnership vs per act), derive the model's quantity from it with the model's own assumptions, in `build_dataset.py`, and say so in the note (`basis="derived"`), as the syphilis per-act row does.
- **Read sources from the local copy first.** `.venv/bin/python safer-dataset/scripts/fetch_sources.py path <source_id>` prints a source's extracted text (`safer-dataset/cache/fulltext/<id>.txt`); grep it instead of fetching the paper again. When adding a source, add it to `SOURCES` in `build_dataset.py`, run `build_dataset.py`, then `fetch_sources.py --only <id>` (it resolves the DOI/PMID/PMCID and saves an open copy), then `build_dataset.py` again so `sources.csv` carries the links. Open routes only: no Sci-Hub or other unauthorised copies, and no browser-impersonating requests to get past publishers' bot checks. If no open copy exists, say so; `fetch_sources.py missing` lists what still needs one and where to save it (the user has library access and saves PDFs into `safer-dataset/incoming-papers/`, gitignored; identify each by its content, not its file name, then move it to its `save_as` path). The Internet Archive is an acceptable open route for a page that has gone.
- **Where copies live (user's decision).** A source with a DOI, PMID or PMCID can always be retrieved again, so its copy stays in the gitignored `safer-dataset/cache/`; never commit the cache. A web-only source (no identifier: agency pages, reports, news) is **mirrored** in `safer-dataset/mirror/`, which is committed, because pages change or vanish. `fetch_sources.py` puts each copy in the right place. Before mirroring, look for an identifier: MMWRs, NCHS data briefs and many reports are in PubMed.

- Charts follow the dataviz palette in `lib/safer/plots.py`. Colour follows the entity (fixed per strategy base; realistic adherence is hollow/dashed); the baseline is muted grey. No dual axes. Zeros on log axes are drawn as open-ended `<` markers at a floor, not dropped. §4 stacked bars are shares of the mean with the median total annotated (means add, medians don't).
- Network model results: "any STI" means any of the four curable infections until the other pathogens are added; say so. Prefer paired ratios between kinds of partner over absolute percentages, and report where validation fails (chlamydia and syphilis in PrEP cohorts) alongside any headline.
- When reporting strategy results, always give P(any) **with and without HPV**, since HPV dominates the any-infection measure. Quote 90% intervals or paired P(A beats B), not bare medians, and give both adherence levels where they disagree.
- **Every number in either notebook's "Findings so far" must come from a notebook cell** and cite its table (8.1, 9.1, 11.1, 11.3 …). Don't quote ratios of medians from separate tables; use `analysis.paired` (it works across variant runs).
- Treat grade-X / `assumed` inputs that rank high in the sensitivity analysis as research priorities, not findings.
- Dataset rows whose source ID ends in `+` were not re-verified against the original paper.

## Open items / likely next steps

**Network model** (the notebook's §12 TODO is the full list):

- Add the other pathogens: HPV first, then HSV-2, HIV and HBV (cumulative exposure; HIV partner status modelled directly). Then P(any) with and without HPV, and QALYs.
- Sorting by behaviour (PrEP users partnering with each other): the first candidate for the chlamydia and syphilis shortfall in PrEP cohorts.
- A mechanism for γ (acts per partner falling with partner count, ongoing partners, reporting error).
- Feed class-specific partner prevalence back into the strategy model as partner pools; that is the fix for the strategy model's top-priority item below.
- Calibrate MSM prevalence to the venue survey's sample, not the whole population. More validation targets (heterosexual cohorts with many partners, US MSM cohorts). Verify the two AMIS sources.
- Known misfits: rectal chlamydia and gonorrhea under-produced in MSM (network Table 4.2). v0.14's measured rectal durations made gonorrhea worse, so suspect rectal acquisition: anal per-act values, oral–anal sex not modelled. v0.16's receptive anal chlamydia per act (extrapolated from vaginal, mode 10%) narrowed the chlamydia gap only a little (3.2% → 3.9% against 6.7%; 4.0% at v0.18, gonorrhea 3.1% against 4.2%). Urethral gonorrhea too high in PrEPX and Health in Men.

**Sources still secondhand (primary-source queue, v0.17):**

- `report_syph_serology` (Tuddenham 2020 / Park 2020, CID 71 Suppl 1), `report_hbv_vaccine` (ACIP), `report_cdc_windows` (CDC window periods), `nis_teen_2018` and `nis_hbv_coverage` (marked "from memory": the NIS MMWRs).
- `cdc_hiv_2006_npr` → Campsmith 2010 JAIDS; `kff_hiv_basics` → the CDC surveillance it summarises; `hbv_china_model2025` → its ref [59]; `prep_demo_sites` (via aidsmap) → the US PrEP Demonstration Project and SPARK papers; `weller_davis2002` → the Cochrane review (10.1002/14651858.CD003255).
- `menza2026` is verified against its PubMed abstract only: the full text (PMC13537146) is embargoed until March 2027. Check the 46.9% (35.5–58.3%) against it then.
- The STD Surveillance 1996 report is not in CDC's archive. The 1996 chlamydia row's clinic-positivity figure now comes from the 1997 report (`cdc_std_1997`, mirrored: 2.0–11.2% among women 15–24); the 1996 gonorrhea and syphilis rates are in `cdc_nnds_1996` (PMID 9385877).
- Marked `+` in the v0.17 review (secondhand): `kirkcaldy2019` → Hui 2015 (Sex Transm Infect 91:365, PMID 25596192: the anal and oral gonorrhea per-act values are its model calibration, not measurements) and Holmes 1970; `chesson2021_cost` → the studies behind the symptomatic fractions used in CDC's 2018 incidence models; `chesson2016_syph_cea` → Farnham 2013 (JAIDS 64:e15, PMID 24047975: QALYs per HIV infection); `lewis2017_ct_clear` (women's chlamydia duration) → Price 2013 (Stat Med); `conners2023_hbv` → the NHANES analyses it cites (its refs 5, 6 and 57).
- `platt1983` (PMID 6417362), `fanfair2013` (PMID 24113408) and `niccolai2005` (PMID 16061540; free at PMC but not retrievable by script) are checked against their PubMed abstracts only. `lunny2015` measures self- against clinician-collected samples: cite a NAAT accuracy synthesis for `bacterial_test_sensitivity` (e.g. Cook 2005, Ann Intern Med 142:914).
- Many `SOURCES` citations still lack authors or carry the figure in the citation text; tidy them from PubMed when touching a source.

**v0.18 applied the review's five value corrections (user's decision):** MSM realistic condom use from NHBS last-anal-encounter tables (0.58 / 0.45 / 0.20 for 2006 / 2016 / 2026; the user's own figure for the share of last encounters that were anal, 75%, matched the measured 73–74%); condom effectiveness against gonorrhea (0.44) and chlamydia (0.50) on the risk-ratio scale; HSV-2 per act as a lognormal spanning Wald 2001 and Magaret 2016 (all four vaginal and anal rows, not only male to female, so the rows stay consistent); MSM anal 9v HPV prevalence 45.7% (Meites 2016); gonorrhea male-to-female range 0.21–0.79. Smaller open items are in the dataset README, "Open after the v0.17 review".

**Strategy model:**

**Top priority: the plausibility check (§12b) shows absolute incidence 3–10× too low for high-partner-number cohorts** (implied 30–55 partners/yr to match chlamydia, syphilis and HIV in PrEPX, the DoxyPEP control arm and iPrEx; the general-population POPI cohort matches at ~8, and since v0.18's HSV-2 per-act change so does Herpevac, at ~9 with a wide interval). The network model (v0.13) shows a riskier partner pool is not the main fix: partners of the most active people have only ~1.4–2× average prevalence (network Table 4.3), and it reaches cohort levels only through a ~4–9× multiplier on per-partnership transmission (Table 4.1). Likely fixes, in that light: per-act values for new rather than steady partners, encounters per new partner, repeat/ongoing partners, co-infection. Ratios between strategies may survive; absolute levels won't.

Research priorities (grade-X or C inputs that the sensitivity analysis ranks high; see §10): HPV per-act transmission (the cited couple rates imply far less than the mode); HSV-2 per-act transmission (v0.18: two measurements 30-fold apart, anal rows extrapolated; now the top driver of the MSM perfect-adherence QALY comparison); syphilis under-ascertainment and untreated duration, and its per-act transmission, which now rests on encounters per new partner (v0.16); QALYs lost per HIV infection by era; MSM partner urethral gonorrhea prevalence; oral exposure frequency; acts per partnership; doxyPEP and testing adherence (no rows yet); pre-NAAT test sensitivity; genital gonorrhea duration (still assumed); MSM realistic condom use.

Done in the review passes (v0.9–v0.11): fractional-act math, curable undiagnosed fraction, site-keyed natural history, no silent defaults, adherence split, cohort-vaccinated baseline, HBV in the 2006 ideal, comonotonic eras, three-factor decomposition, cited findings, config validation, plausibility check.


- MSM pool weak spots: urethral CT/NG prevalence (assumed), pre-2016 site prevalence (scaled), anal non-vaccine HPV, chronic HBV, HIV QALYs per infection in 2026. HIV dominates MSM burden, so PrEP efficacy for anal sex and HIV QALYs drive the MSM comparisons.
- `hpv_other`: type-specific US prevalence not retrieved (derived from NHANES disease-associated minus 9v); MSM anal prevalence assumed; CIN1/CIN2-3 split by type and the 9v/other incidence split are approximate. Its annual risk (~22–54% under 2026 strategies) inherits the grade-X HPV per-act values.
- Anal-specific HPV prior-exposure/QALY values for MSM. (A partner's site infections are independent; a one-off check found clustering them moves MSM gonorrhea risk 3–20% and QALY ratios not at all, so it is recorded in §13 rather than modelled. Sharing encounter counts across pathogens moves P(any) by ≤1.1%; also left out.)
- Firm up the inputs the sensitivity analysis flags. Heterosexual: cervicovaginal doxyPEP efficacy, chlamydia condom effectiveness, trichomoniasis prevalence (2026) and condom effectiveness. MSM: urethral gonorrhea prevalence, HIV QALYs, the syphilis infectious-prevalence factor. Both: HPV per-act, prior-exposure fractions.
- Validation (§12b) is a plausibility table against seven cohorts via `Model.detection_probability` and an implied partner rate; it is not a calibration. Next: more cohorts (Amsterdam Cohort, Health in Men, DISCOVER), partner-rate data for each cohort, and repeat-infection handling.
- Link testing to burden (the `qaly_duration_scaled` output is a conjectural upper bound).
- Oral sex (no barriers in any era, by design): the heterosexual pools have no separate throat (pharyngeal) prevalence, so oral exposure uses genital-based any-site prevalence. Add pharyngeal CT/NG (and syphilis/HPV where data exist) for `msw`/`wsm`. Kissing and oral–anal sex (rimming) are not modelled; kissing is a proposed route for pharyngeal gonorrhea in MSM. Oral per-act values (gonorrhea fellatio 30–80%) are weak.
- Correlated co-infection within a partner.
