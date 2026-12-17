"""Do the model's condom inputs reproduce the condom studies? (dataset v0.34, condom_studies.yaml)

A study compares infection in people who say they always use condoms with infection in people who
don't. What it should see follows from the model's own inputs and four things about the study: how
often people had sex with an infected partner, how much of the comparison group's sex was
unprotected, and how many "always" reporters were not, and how much unprotected sex those had:

    risk(u) = E_n[1 - (1 - a (u + (1 - u) f))^n]
    ratio   = [(1 - s) risk(0) + s risk(u_s)] / risk(u_c)

with a the per-act transmission risk, f = 1 - `condom_effectiveness` (the share of condom uses that
leave the partner exposed), n the encounters with an infected partner, s the share misreporting, u_s
the share of their acts that were unprotected and u_c the comparison group's.

The chance that a partner is infected cancels if the groups' partners are alike. Each study is graded
by three questions about its design (`condom_studies.yaml`); weak ones are shown but not counted.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .data import _inverse_cdf, _stable_seed
from .model import Model

GRADES = ("strong", "fair", "weak")


def grade(study: dict) -> str:
    """strong, fair or weak: how many of the three design questions the study answers with a yes (3, 2, fewer)"""
    return GRADES[min(3 - sum(study["design"].values()), 2)]


def _pert(model: Model, key: str, spec) -> np.ndarray:
    """(D,) draws of a [low, mode, high] range, seeded by `key`"""
    D = model.opt.n_draws
    u = (np.random.default_rng(_stable_seed(str(model.opt.seed), "condom_studies", key)).permutation(D) + 0.5) / D
    return _inverse_cdf(dict(dist="pert", low=spec[0], mode=spec[1], high=spec[2]), u)


def _risk_ratio(effect: dict) -> tuple[float, float, float]:
    """(value, low, high) as a risk ratio; an odds ratio is converted with the comparison group's risk"""
    to = (lambda x: x / (1 - effect["baseline"] * (1 - x))) if effect["measure"] == "OR" else (lambda x: x)
    return tuple(to(effect[k]) for k in ("value", "low", "high"))


@dataclass
class CondomStudies:
    """Predicted and observed effect of consistent condom use, study by study, per draw.

    failure: (D,) share of uses that leave the partner exposed; None takes the model's input.
    misreporting: False predicts the studies as if every "always" reporter told the truth."""
    model: Model
    failure: np.ndarray | None = None
    misreporting: bool = True

    def __post_init__(self):
        cfg = self.model.ds.config["condom_studies"]
        self.studies = cfg["studies"]
        rep = cfg["reporting"]
        s = _pert(self.model, "share_misreporting", rep["share_misreporting"]["pert"])
        self.s = s if self.misreporting else np.zeros_like(s)
        self.u_s = _pert(self.model, "share_unprotected", rep["share_of_their_acts_unprotected"]["pert"])
        self.predicted = {name: self._predict(name, st) for name, st in self.studies.items()}

    def _predict(self, name, st) -> np.ndarray:
        m = self.model
        n1 = _pert(m, f"{name}|encounters", st["encounters"])
        n0 = _pert(m, f"{name}|comparison_encounters", st["comparison_encounters"]) if "comparison_encounters" in st else n1
        u_c = _pert(m, f"{name}|comparison_unprotected", st["comparison_unprotected"])
        out, total = 0.0, sum(st["mix"].values())
        for key, weight in st["mix"].items():
            pathogen, host, *act = key.split("|")
            act = act[0] if act else {"f": "vaginal_receptive", "m": "vaginal_insertive"}[host]
            a = m.draws.get("per_act", pathogen, act=act)
            f = 1 - m.condom_act_effectiveness(pathogen, act) if self.failure is None else self.failure

            def risk(u, median):
                n, w = m.encounter_nodes(median)
                return -np.expm1(np.log1p(-np.clip(a * (u + (1 - u) * f), 0, 1 - 1e-12))[:, None] * n) @ w
            out = out + weight / total * ((1 - self.s) * risk(0.0, n1) + self.s * risk(self.u_s, n1)) / risk(u_c, n0)
        return out

    def log_likelihood(self, grades=("strong", "fair")) -> np.ndarray:
        """(D,) log-likelihood of the studies of these grades: each observed ratio log-normal around the prediction"""
        ll = np.zeros(self.model.opt.n_draws)
        for name, st in self.studies.items():
            if grade(st) in grades:
                rr, lo, hi = _risk_ratio(st["effect"])
                ll -= 0.5 * ((np.log(self.predicted[name]) - np.log(rr)) / ((np.log(hi) - np.log(lo)) / 3.92)) ** 2
        return ll

    def table(self) -> pd.DataFrame:
        """One row per study: observed and predicted risk ratio, and whether the prediction's median lies within the
        observed 95% interval and the two intervals meet"""
        rows = []
        for name, st in self.studies.items():
            rr, lo, hi = _risk_ratio(st["effect"])
            p = self.predicted[name]
            med, p05, p95 = np.median(p), np.quantile(p, 0.05), np.quantile(p, 0.95)
            rows.append(dict(study=name, label=st["label"], grade=grade(st), **st["design"], observed=rr, obs_low=lo, obs_high=hi,
                             model=med, model_p05=p05, model_p95=p95, within=lo <= med <= hi, overlap=p05 <= hi and p95 >= lo))
        return pd.DataFrame(rows)


def failure_fit(model: Model, grades=("strong", "fair"), misreporting: bool = True, low: float = 0.01, high: float = 0.5) -> dict:
    """The share of condom uses that would have to fail for the model to reproduce the studies of these grades, starting from
    no view about it (uniform between `low` and `high`): posterior mean and 95% interval. A check on the measured input."""
    D = model.opt.n_draws
    f = low + (high - low) * (np.random.default_rng(_stable_seed(str(model.opt.seed), "condom_studies", "flat")).permutation(D) + 0.5) / D
    ll = CondomStudies(model, failure=f, misreporting=misreporting).log_likelihood(grades)
    w = np.exp(ll - ll.max())
    w /= w.sum()
    order = np.argsort(f)
    cdf = np.cumsum(w[order])
    return dict(mean=float(w @ f), low=float(np.interp(0.025, cdf, f[order])), high=float(np.interp(0.975, cdf, f[order])),
                fit=float(ll.max() + np.log(np.mean(np.exp(ll - ll.max())))))
