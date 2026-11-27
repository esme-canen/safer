# Safer — project guide for Claude

Research project on "the New Safer Sex": how annual STI risk compares across safer-sex strategies (condoms, testing, HBV/HPV vaccines, PrEP, doxyPEP), and how today's options compare with what a careful person did in 1996, 2006 and 2016. Disease risk only; contraception is out of scope. See README.md for the framing.

## Layout

| Path | What | Who owns it |
|---|---|---|
| `safer-dataset/` | Parameter dataset (v0.4): `data/parameters.csv`, `data/sources.csv`, `data/strategies.yaml`, plus `scripts/build_dataset.py` (source of truth for the CSVs) and `scripts/reference_model.py` (original reference simulation). Its README documents the model and every assumption. | Built in a claude.ai research chat. **Expected to be refined or replaced wholesale.** Do not put new code here. |
| `lib/safer/` | Simulation library: `data.py` (load, validate, sample), `model.py` (Bernoulli model, `Run`), `analysis.py` (paired comparisons, sensitivity), `plots.py` (matplotlib helpers, palette). | This repo |
| `simulation.ipynb` | The analysis notebook: headline results, charts, sensitivity, model checks. Committed **with outputs**. | This repo |
| `tests/` | pytest suite, including a regression check against `safer-dataset/scripts/reference_output.csv`. | This repo |

`.gitignore` has a generic `lib/` rule from the Python template. `!/lib/` re-includes ours; keep that line.

## Environment

```bash
/opt/homebrew/bin/python3.13 -m venv .venv          # already created; Python 3.13
.venv/bin/pip install -e '.[dev]'                   # numpy scipy pandas matplotlib pyyaml + pytest/jupyter
.venv/bin/python -m pytest                          # ~10 s
.venv/bin/jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=1200 simulation.ipynb   # ~100 s
```

The shell's default `python3` belongs to an unrelated virtualenv and lacks numpy. Always use `.venv/bin/python`. The notebook imports the library by inserting `lib/` into `sys.path`, so it works without an editable install. pytest gets `lib` from `pyproject.toml`.

After changing library code or the dataset, re-execute the notebook so the committed outputs stay current. The notebook's **"Findings so far"** cell has hand-written numbers: update it when results move.

## Model in one paragraph

For each pathogen and each new partner: partner prevalence × undiagnosed fraction (people never knowingly have sex with a positive partner) × probability of transmission over the partnership's encounters. Per-act risk is reduced by condoms, PrEP and vaccines; doxyPEP is applied per exposure site. Annual risk is `1 − (1 − P)^N` over N new partners. Testing does not change acquisition. It changes expected days with an untreated curable STI, which is computed in closed form. Outputs: P(any), P(any excluding HPV), expected infections, QALYs lost, and untreated days, plus per-pathogen values.

Differences from `reference_model.py`, all deliberate:

- **Variability vs. uncertainty.** `acts_per_partnership` is between-partner variability, integrated by Gauss–Hermite quadrature with a one-encounter floor. `Options(acts="uncertainty", min_acts=0)` reproduces the reference behaviour.
- **Common random numbers.** Every cell (profile × era × strategy) uses the same parameter draws, so comparisons are paired: `analysis.paired`, `analysis.p_better_matrix`.
- **Sampling.** Each dataset row has its own seeded stream (sha256 of its key), so adding rows doesn't perturb other draws. Draws use Latin hypercube sampling and inverse CDFs.
- **Lookups.** `Dataset.match` uses the most-specific-row-wins rule and raises on ties. `Dataset.validate` also rejects duplicate key cells.
- **PrEP/doxyPEP efficacy** is always looked up as the 2026 product (`INTERVENTION_ERA`). Earlier-era use is flagged `anachronistic`.

## Decisions the user has made (don't relitigate)

- Individual risk only, with population parameters held fixed. A network/community model (a town where everyone adopts a strategy) is a **later**, separate model.
- Per-year risk with **2, 5 and 15 new partners/yr**. **Keep the per-act numbers.** A per-partnership simplification was considered and rejected.
- Transmission is keyed by **act and role** (`vaginal_receptive`, `fellatio_giving`, …), not by gender or orientation. Population enters only through the **partner pool** (`msw`, `wsm`, later `msm`). Host anatomy (`f`/`m`) is used only for biology: sequelae, clearance, symptoms, vaccine licensure.
- Strategies are **each decade's "responsible" ideal**, with "very good" condom use (~95% of acts, never oral): 1996 condoms; 2006 + yearly testing; 2016 + HBV/HPV vaccines; 2026 biomedical (high-adherence oral PrEP + doxyPEP + vaccines + quarterly testing, no condoms); 2026 biomedical + condoms. Plus a no-prevention baseline. The primary comparison is each strategy in its own era; the cross grid separates strategy from partner-pool effects.
- **HPV vaccine**: the licensed age band does not gate protection; it only flags off-label use. Effect = naive efficacy × type coverage × (1 − prior exposure at vaccination age). Default age 25.
- First version is heterosexual pools. **MSM pool and anal-centred profiles are the planned next extension.** DoxyPEP efficacy is extrapolated from MSM/TGW trials.

## Working conventions

- Charts follow the dataviz palette in `lib/safer/plots.py`. Colour follows the entity (fixed per strategy/pathogen); the baseline is muted grey. No dual axes.
- When reporting results, always give P(any) **with and without HPV**, since HPV dominates the any-infection measure. Quote 90% intervals or paired P(A beats B), not bare medians.
- Treat grade-X / `assumed` inputs that rank high in the sensitivity analysis as research priorities, not findings.
- Dataset rows whose source ID ends in `+` were not re-verified against the original paper.

## Open items / likely next steps

- MSM partner pool and anal-receptive / anal-insertive / versatile act profiles.
- Firm up the inputs the sensitivity analysis flags: cervicovaginal doxyPEP efficacy, chlamydia condom effectiveness, trichomoniasis prevalence (2026) and condom effectiveness, HPV per-act, prior-exposure fractions.
- Validate against cohort incidence (Amsterdam Cohort, Health in Men, PrEPX), which requires modelling detection.
- Link testing to burden (the `qaly_duration_scaled` output is a conjectural upper bound).
- Correlated co-infection within a partner; a network model.
