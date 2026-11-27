# New Safer Sex

This is a project to research what some are calling The New Safer Sex. With technologies like HIV PrEP, DoxyPEP, the 9-strain HPV vaccine, the hepatitis B (and A) vaccine, and easy at-home testing, safer sex is no longer as simple as "use a condom."

Many people choosing these newer interventions in place of using condoms in some situations, or sometimes altogether.

(Contraception is also becoming more complex, with IUDs, centchroman (in India), and sperm freezing and vasectomy becoming more common. That is a topic for a separate project though. We're only talking about disease risk).


## Repository layout

- `safer-dataset/`: the parameter dataset (distributions, evidence grades, citations) and its reference model. See its README for the model and assumptions.
- `simulation.ipynb`: the main analysis. It compares each decade's "ideal" safer-sex strategy for heterosexual (receptive/insertive vaginal) and MSM (receptive/insertive/versatile anal) scenarios, with charts, paired comparisons and sensitivity analysis.
- `lib/safer/`: the simulation library behind the notebook.
- `tests/`: tests, including a regression check against the dataset's reference output.

```bash
/opt/homebrew/bin/python3.13 -m venv .venv && .venv/bin/pip install -e '.[dev]'
.venv/bin/python -m pytest
.venv/bin/jupyter lab simulation.ipynb
```
