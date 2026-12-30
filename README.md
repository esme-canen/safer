# New Safer Sex

A note from Esmé:

This is a project to research what some are calling The New Safer Sex. With technologies like HIV PrEP, DoxyPEP, the 9-strain HPV vaccine, the hepatitis B vaccine, and easy, accurate at-home testing, safer sex is no longer as simple as "use a condom."

Many people choose these newer interventions in place of using condoms some of the time, or they forego them altogether. For example, PrEP has supplanted condom use within large segments of the gay (MSM) community for about a decade now.

Within the limits of the existing research, I'm attempting to answer two questions:

1. How much risk am I accepting by adopting a given safer sex strategy in 2026, and how does it compare to the risk I was comfortable accepting in previous decades?
2. How much risk am I accepting by having a given number of partners? As in, how much of a slut am I comfortable being, and with whom?

Performing any kind of personal cost-benefit calculation for these things requires a clear understanding of the benefits (easy) and the costs (the purpose of this project).

## What about pregnancy?

Contraception is also becoming more complex, with IUDs, SERMs, implants, and vasectomy (w/ sperm freezing) becoming more common. That is a topic for a later analysis though. For now we're only talking about disease risk.

## What about the gender binary?

I realize that sexual orientation and gender are way more complicated than heterosexual and homosexual, men and women. This analysis is structured in those terms because it's the form the research takes. Please apply it to your own life, body, and identity in whatever way fits you best.

## References

There's a big list of them in `safer-dataset/`, along with scripts to fetch and cache them. It is not possible to retrieve every reference this way though, since academic publishing is a catastrophe. The notebooks run fine without the full text of the papers, but they're super handy for understanding what is happening in-depth (or getting your agent to). If you want to contribute, contact me and I can share a Dropbox folder with the complete cache.

## AI

I did a much simpler version of this analysis when I got on PrEP a few years ago. Since then I have been meaning to produce something more rigorous, but it would have required weeks of work. Well, now I can have Claude do all the hard parts. So that is what you're seeing. I spent a few days iterating on the analysis with the robot, and checking its work.

Although I do research professionally these days, it is not in this field nor do I use many of these techniques. So, please take this all with a big grain of salt, understand the limitations, and please, please, give me your feedback and suggestions. PRs welcome!

FYI, everything below this point and pretty much everything else in here was written by Claude (a mix of Fable 5.2 and Opus 5.5).

## Repository layout

There are three analyses. Each has a short notebook with the results, an appendix notebook with the analysis behind them, and a document describing the model. Start with the results notebooks: each opens with what the model can and cannot tell you and a summary of its findings.

| | Results | Supporting analysis | Model, limitations, open questions |
|---|---|---|---|
| **The prevention strategy model**: what you do when you have sex | [prevention_strategy.ipynb](prevention_strategy.ipynb) | [prevention_strategy_appendix.ipynb](prevention_strategy_appendix.ipynb) | [docs/strategy_model.md](docs/strategy_model.md) |
| **The network model**: how many partners you have and who they are | [network.ipynb](network.ipynb) | [network_appendix.ipynb](network_appendix.ipynb) | [docs/network_model.md](docs/network_model.md) |
| **The scenario model**: how risk compares between described situations | [scenarios.ipynb](scenarios.ipynb) | [scenarios_appendix.ipynb](scenarios_appendix.ipynb) | [docs/scenario_model.md](docs/scenario_model.md) |

- **The prevention strategy model** compares each decade's "ideal" safer-sex strategy (condoms, PrEP, doxyPEP, vaccines, testing) for heterosexual (receptive or insertive vaginal), MSM (receptive, insertive or versatile anal) and WSW (sex between women) scenarios, at perfect and realistic adherence. Its results notebook sets out the four decades' strategies side by side, then has the headline comparison, which infections go up and down, where the harm comes from, what condoms, adherence and oral sex change, and a split of the change since 1996 into strategy and partner pool. It calculates one person's risk in the network model's populations, and shows the headline under a second, simpler calculation as a check. Its appendix has every paired comparison, per-infection detail, sensitivity analysis, the variants, the simpler calculation against cohorts and condom studies, and the model checks.
- **The network model** groups people by number of partners and by behaviour (screening, condoms, PrEP, doxyPEP), solves for the prevalence in each group, calibrates to survey prevalence, and is checked against cohorts and surveys. Its results notebook gives risk by your partner count, by your partners' partner count, routine and last test, and for ongoing partners and closed groups, for three populations (MSM, heterosexual women and men, WSW) and the same nine infections. Its appendix has the fit of its exposure parameter (one value for MSM, one for the others), the calibration, every validation target, sensitivity analysis and a check by agent-based simulation.
- **The scenario model** follows a small group of people described one by one: you, your ongoing partners and theirs. Partners outside the group come from the network model. Its results notebook compares dating with a couple who have outside partners, several ongoing partners, a new partner, a partner known to have herpes or HIV, and a new couple settling down, and shows what notifying partners of a positive test does. Results are ratios between situations, with a verdict in words that is sometimes "cannot say". Its appendix has every scenario, a check by simulation, what the results owe to the model's choices, and which questions about a person's situation change the answer. The model was tested once on studies of couples ([docs/scenario_tests.md](docs/scenario_tests.md)).

The notebooks are generated: `scripts/make_strategy_notebook.py`, `make_strategy_appendix.py`, `make_network_notebook.py`, `make_network_appendix.py`, `make_scenario_notebook.py` and `make_scenario_appendix.py` hold every cell. A results notebook and its appendix run the same model on the same random draws, so their numbers agree.

Supporting code and data:

- `safer-dataset/`: the parameter dataset (distributions, evidence grades, citations), the network model's configuration and validation targets, and the original reference model. See its README for the model and assumptions.
- `lib/safer/`: the simulation library behind the notebooks (`model.py` for transmission and the simple calculation; `network.py` and `abm.py` for the network model and its agent-based check; `person.py` for one person's risk by strategy in the network model's populations; `analysis.py` for comparisons; `scenario/` for the scenario model and its simulation).
- `tests/`: tests, including a regression check against the dataset's reference output.

```bash
/opt/homebrew/bin/python3.13 -m venv .venv && .venv/bin/pip install -e '.[dev]'
.venv/bin/python -m pytest
.venv/bin/python scripts/make_notebooks.py --execute           # regenerate and run all six notebooks, one after another (about 4 h)
.venv/bin/python scripts/make_strategy_notebook.py --execute   # one notebook; likewise the other five generators
# --text-only: markdown changes only, keeps outputs; --quick: a fast check into *.quick.ipynb (not committed); any of these work with make_notebooks.py
.venv/bin/jupyter lab prevention_strategy.ipynb network.ipynb scenarios.ipynb
```
