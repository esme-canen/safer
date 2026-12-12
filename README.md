# New Safer Sex

This is a project to research what some are calling The New Safer Sex. With technologies like HIV PrEP, DoxyPEP, the 9-strain HPV vaccine, the hepatitis B (and A) vaccine, and easy at-home testing, safer sex is no longer as simple as "use a condom."

Many people choose these newer interventions in place of using condoms some of the time, or they forego them altogether.

(Contraception is also becoming more complex, with IUDs, centchroman (in India), and sperm freezing and vasectomy becoming more common. That is a topic for a separate project though. We're only talking about disease risk).


## Repository layout

There are two analyses. Each has a short notebook with the results, an appendix notebook with the analysis behind them, and a document describing the model. Start with the two results notebooks: each opens with what the model can and cannot tell you and a summary of its findings.

| | Results | Supporting analysis | Model, limitations, open questions |
|---|---|---|---|
| **The prevention strategy model**: what you do when you have sex | [prevention_strategy.ipynb](prevention_strategy.ipynb) | [prevention_strategy_appendix.ipynb](prevention_strategy_appendix.ipynb) | [docs/strategy_model.md](docs/strategy_model.md) |
| **The network model**: how many partners you have and who they are | [network.ipynb](network.ipynb) | [network_appendix.ipynb](network_appendix.ipynb) | [docs/network_model.md](docs/network_model.md) |

- **The prevention strategy model** compares each decade's "ideal" safer-sex strategy (condoms, PrEP, doxyPEP, vaccines, testing) for heterosexual (receptive or insertive vaginal), MSM (receptive, insertive or versatile anal) and WSW (sex between women) scenarios, at perfect and realistic adherence. Its results notebook has the headline comparison, where the harm comes from, which infections, the share of risk from oral sex, a split of the change since 1996 into strategy and partner pool, and a check of its absolute levels against cohorts. Its appendix has every paired comparison, per-infection detail, sensitivity analysis, the variants and the model checks.
- **The network model** groups people by number of partners and by behaviour (screening, condoms, PrEP, doxyPEP), solves for the prevalence in each group, calibrates to survey prevalence, and is checked against cohorts and surveys. Its results notebook gives risk by your partner count, by your partners' partner count, routine and last test, and for ongoing partners and closed groups, for three populations (MSM, heterosexual women and men, WSW) and the same nine infections. Its appendix has the fit of its one free parameter, the calibration, every validation target, sensitivity analysis and a check by agent-based simulation.

The notebooks are generated: `scripts/make_strategy_notebook.py`, `scripts/make_strategy_appendix.py`, `scripts/make_network_notebook.py` and `scripts/make_network_appendix.py` hold every cell. A results notebook and its appendix run the same model on the same random draws, so their numbers agree.

Supporting code and data:

- `safer-dataset/`: the parameter dataset (distributions, evidence grades, citations), the network model's configuration and validation targets, and the original reference model. See its README for the model and assumptions.
- `lib/safer/`: the simulation library behind the notebooks (`model.py` and `analysis.py` for strategies; `network.py` and `abm.py` for the network model and its agent-based check).
- `tests/`: tests, including a regression check against the dataset's reference output.

```bash
/opt/homebrew/bin/python3.13 -m venv .venv && .venv/bin/pip install -e '.[dev]'
.venv/bin/python -m pytest
.venv/bin/python scripts/make_notebooks.py --execute           # regenerate and run all four notebooks in parallel (~5.5 min)
.venv/bin/python scripts/make_strategy_notebook.py --execute   # one notebook; likewise make_strategy_appendix.py, make_network_notebook.py, make_network_appendix.py
# --text-only: markdown changes only, keeps outputs; --quick: a fast check into *.quick.ipynb (not committed); any of these work with make_notebooks.py
.venv/bin/jupyter lab prevention_strategy.ipynb network.ipynb
```
