"""Individual annual STI risk: a Bernoulli partner model, per pathogen.

For pathogen k, a new partner from pool `pool` in era `e`:

    pi_k        = prevalence x undiagnosed_fraction          (syphilis: P&S rate/1e5 x factor)
    a_k,act     = per_act x (1 - u_group x condom_eff) x (1 - PrEP) x (1 - VE) x HIV multiplier
    l_site      = sum over acts at the site of  rate_act x log(1 - a_k,act)     (log-escape per encounter)
    P_site(n)   = 1 - exp(n x l_site)                         n = encounters with this partner
    P(n)        = 1 - prod_sites (1 - (1 - doxyPEP_site) x P_site(n))
    P_k         = pi_k x E_n,groups[ P(n) ]                   per-partner risk
    annual_k(N) = 1 - (1 - P_k)^N ;  expected infections = N x P_k

Uncertainty vs variability
--------------------------
Every dataset row is a distribution over a *fixed but unknown* quantity (parameter
uncertainty): one value per Monte Carlo draw, shared by all partners in that draw.
Two inputs instead describe how partnerships *differ from one another*, so they are
averaged over inside each draw rather than sampled across draws:

* which optional act groups (oral, anal) a partnership includes -- weights
  `p_partnership_includes_*` (the reference model did this too);
* the number of encounters per partnership, `acts_per_partnership` (lognormal).
  With ``acts="between_partner"`` (default) it is integrated by Gauss-Hermite
  quadrature, floored at one encounter. ``acts="uncertainty"`` reproduces the
  reference model, where all partners in a draw share one act count.

All strategies and eras are evaluated on the same draws (common random numbers),
so differences between strategies are paired.

Testing does not change acquisition here; it changes how long a curable infection
goes untreated. Expected untreated days per infection is computed in closed form
(see `expected_untreated_days`).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import product
from typing import NamedTuple

import numpy as np
import pandas as pd

from .data import Dataset, Draws, lognormal_params

CURABLE = ("gonorrhea", "chlamydia", "syphilis", "trichomoniasis")
HPV = "hpv9v"
INTERVENTION_ERA = "2026"   # efficacy of PrEP/doxyPEP products is that of the product as it exists today


@dataclass(frozen=True)
class Options:
    n_draws: int = 20000
    seed: int = 20261124
    lhs: bool = True
    acts: str = "between_partner"        # or "uncertainty" (reference-model behaviour)
    min_acts: float = 1.0                # floor on encounters per partnership (between_partner only)
    quad_nodes: int = 24
    era_coupling: str = "independent"    # or "comonotonic"
    overrides: dict = field(default_factory=dict)


class Cell(NamedTuple):
    profile: str
    pool: str
    era: str
    strategy: str


@dataclass
class CellResult:
    p_partner: np.ndarray        # (pathogen, draw) per-partner acquisition probability
    qaly: np.ndarray             # (pathogen, draw) discounted lifetime QALYs lost per infection
    days: np.ndarray             # (pathogen, draw) expected untreated days per infection (0 if not curable)
    days_unscreened: np.ndarray  # (pathogen, draw) same, with no screening (symptom-driven care only)


# ---------------------------------------------------------------- components
def expected_untreated_days(duration_days, p_symptomatic, days_to_treatment, sensitivity, interval):
    """E[min(C, T_detect)] with C ~ Exp(mean=duration_days) (natural clearance).

    Symptomatic (prob p_symptomatic): T = days_to_treatment.
        E = D (1 - exp(-t/D))
    Asymptomatic with screening every I days: T = U(0, I) + I*M, M ~ Geometric failures
    before the first positive test (success prob = sensitivity).
        E = D (1 - E[e^{-U/D}] E[e^{-IM/D}]),  E[e^{-U/D}] = D/I (1 - r),
        E[e^{-IM/D}] = s / (1 - (1-s) r),       r = e^{-I/D}
    Asymptomatic without screening: E = D.
    """
    D = np.asarray(duration_days, float)
    e_sym = D * -np.expm1(-days_to_treatment / D)
    if interval:
        r = np.exp(-interval / D)
        a = D / interval * -np.expm1(-interval / D)
        b = sensitivity / (1 - (1 - sensitivity) * r)
        e_asym = D * (1 - a * b)
    else:
        e_asym = D
    return p_symptomatic * e_sym + (1 - p_symptomatic) * e_asym


class Model:
    def __init__(self, ds: Dataset, options: Options = Options()):
        self.ds, self.opt = ds, options
        self.cfg = ds.config
        self.draws = Draws(ds, options.n_draws, options.seed, options.lhs, options.era_coupling, options.overrides)
        self.pathogens = ds.pathogens
        self.act_group = {a: g for g, acts in self.cfg["condom_act_groups"].items() for a in acts}
        self.act_site = {a: s for s, acts in self.cfg["exposure_sites"].items() for a in acts}
        self._acts_nodes()

    # -------------------------------------------------------- encounter-count distribution
    def _acts_nodes(self):
        g = self.draws.get
        if self.opt.acts == "uncertainty":
            self.n_nodes = g("acts_per_partnership")[:, None]          # (D, 1)
            self.n_weights = np.ones(1)
        elif self.opt.acts == "between_partner":
            i = self.ds.match("acts_per_partnership")
            mu, sigma = lognormal_params(self.ds.rows[i])
            x, w = np.polynomial.hermite.hermgauss(self.opt.quad_nodes)
            n = np.maximum(np.exp(mu + np.sqrt(2) * sigma * x), self.opt.min_acts)
            self.n_nodes = n[None, :]                                  # (1, K)
            self.n_weights = w / np.sqrt(np.pi)
        else:
            raise ValueError(self.opt.acts)

    # -------------------------------------------------------- strategy components
    def hpv_vaccine_effect(self, era, host) -> tuple[np.ndarray, bool]:
        """VE = efficacy_naive x type_coverage(era) x (1 - prior exposure at vaccination age).
        The licensed age band only sets the off-label flag; no product for this host/era -> 0."""
        g = self.draws.get
        age = self.draws.scalar("focal_age_at_hpv_vaccination")
        band = "le18" if age <= 18 else "19_26" if age <= 26 else "27_45"
        available = g("hpv_vaccine_available_to_host", HPV, era, host=host, default=0)[0] > 0
        max_age = g("hpv_vaccine_licensed_max_age", HPV, era, host=host, default=0)[0]
        if not available:
            return np.zeros(self.opt.n_draws), False
        ve = (g("hpv_vaccine_efficacy_naive", HPV) * g("hpv_vaccine_type_coverage", HPV, era)
              * (1 - g(f"hpv_prior_exposure_fraction_{band}", HPV)))
        return ve, bool(age > max_age)

    def condom_use(self, mode, era, group):
        if mode == "none":
            return None
        if mode == "always":
            return np.ones(self.opt.n_draws)
        return self.draws.get(f"condom_use_prob_{mode}", "all", era, act=group)

    def partner_prevalence(self, pathogen, era, pool):
        g = self.draws.get
        if pathogen == "syphilis":
            return g("ps_rate_per_100k", pathogen, era, pool) / 1e5 * g("infectious_prevalence_factor", pathogen)
        return g("prevalence", pathogen, era, pool) * g("undiagnosed_fraction", pathogen, era, pool)

    def per_partner_risk(self, pathogen, era, profile, pool, strategy) -> np.ndarray:
        g = self.draws.get
        s = self.cfg["strategies"][strategy]
        prof = self.cfg["act_profiles"][profile]
        host = prof["host"]

        mult = np.ones(self.opt.n_draws)
        if pathogen == "hiv":
            mult = mult * g("undiagnosed_infectivity_multiplier", "hiv")
            if s["prep"] != "none":
                mult = mult * (1 - g(f"prep_efficacy_{s['prep']}", "hiv", INTERVENTION_ERA))
        if s["vaccines"] == "era_available":
            if pathogen == "hbv":
                mult = mult * (1 - g("vaccine_efficacy", "hbv", era, host=host))
            elif pathogen == HPV:
                mult = mult * (1 - self.hpv_vaccine_effect(era, host)[0])

        def log_escape(act):
            a = np.clip(g("per_act", pathogen, act=act) * mult, 0, 1)
            group = self.act_group[act]
            u = self.condom_use(s["condoms"][group], era, group)
            if u is not None:
                a = a * (1 - u * g("condom_effectiveness", pathogen, act=act))
            return np.log1p(-np.clip(a, 0, 1 - 1e-12))

        def add(sites, act, rate):
            site = self.act_site[act]
            sites[site] = sites.get(site, 0) + rate * log_escape(act)

        main = {}
        add(main, prof["main"], 1.0)
        groups = []
        for grp in prof["groups"].values():
            frac = g(grp["frac"])
            sites = {}
            for act in grp["acts"]:
                add(sites, act, frac)
            groups.append((g(grp["p_include"]), sites))

        doxy = {}
        if s["doxypep"]:
            for site, acts in self.cfg["exposure_sites"].items():
                doxy[site] = g("doxypep_efficacy", pathogen, INTERVENTION_ERA, act=acts[0], default=0)[:, None]

        n = self.n_nodes
        p_inf = np.zeros(self.opt.n_draws)
        for mask in product((0, 1), repeat=len(groups)):
            w = np.ones(self.opt.n_draws)
            sites = dict(main)
            for on, (p_inc, g_sites) in zip(mask, groups):
                w = w * (p_inc if on else 1 - p_inc)
                if on:
                    for site, l in g_sites.items():
                        sites[site] = sites.get(site, 0) + l
            escape = 1.0
            for site, l in sites.items():
                p_site = -np.expm1(l[:, None] * n)                        # (D, K)
                if site in doxy:
                    p_site = p_site * (1 - doxy[site])
                escape = escape * (1 - p_site)
            p_inf = p_inf + w * ((1 - escape) @ self.n_weights)
        return self.partner_prevalence(pathogen, era, pool) * p_inf

    def untreated_days(self, pathogen, era, host, interval):
        g = self.draws.get
        if pathogen not in CURABLE:
            return np.zeros(self.opt.n_draws)
        if pathogen in ("chlamydia", "gonorrhea"):
            sens = g("bacterial_test_sensitivity", pathogen, era)
        elif pathogen == "syphilis":
            sens = g("syphilis_test_sensitivity", pathogen)
        else:
            sens = g("trich_test_sensitivity", pathogen, era)
        return expected_untreated_days(
            g("untreated_duration_years", pathogen, host=host) * 365.0,
            g("p_symptomatic", pathogen, host=host),
            g("days_to_treatment_if_symptomatic"),
            sens, interval)

    # -------------------------------------------------------- flags
    def native(self, strategy, era) -> bool:
        return self.cfg["strategies"][strategy]["native_era"] in (None, era)

    def anachronisms(self, strategy, era) -> list[str]:
        s, av = self.cfg["strategies"][strategy], self.cfg["availability"][era]
        out = []
        if s["prep"] != "none" and not av["prep"]:
            out.append("prep")
        if s["prep"] == "lenacapavir" and era != INTERVENTION_ERA:
            out.append("lenacapavir")
        if s["doxypep"] and not av["doxypep"]:
            out.append("doxypep")
        return out

    # -------------------------------------------------------- run
    def cells(self, eras=None, strategies=None, scenarios=None):
        eras = eras or self.ds.eras
        strategies = strategies or list(self.cfg["strategies"])
        scenarios = scenarios or [(sc["profile"], sc["partner_pool"]) for sc in self.cfg["scenarios"]["profiles"]]
        return [Cell(p, pool, e, s) for (p, pool) in scenarios for e in eras for s in strategies]

    def run(self, **kw) -> "Run":
        results = {}
        g = self.draws.get
        for c in self.cells(**kw):
            host = self.cfg["act_profiles"][c.profile]["host"]
            interval = self.cfg["strategies"][c.strategy]["testing_interval_days"]
            results[c] = CellResult(
                p_partner=np.stack([self.per_partner_risk(k, c.era, c.profile, c.pool, c.strategy)
                                    for k in self.pathogens]),
                qaly=np.stack([g("qaly_loss_per_infection", k, c.era, host=host) for k in self.pathogens]),
                days=np.stack([self.untreated_days(k, c.era, host, interval) for k in self.pathogens]),
                days_unscreened=np.stack([self.untreated_days(k, c.era, host, None) for k in self.pathogens]),
            )
        return Run(self, results)


# ---------------------------------------------------------------- outputs
METRICS = ("p_any", "p_any_ex_hpv", "infections", "qaly", "qaly_duration_scaled", "untreated_days")
SHORT_LABELS = {
    "p_any": "P(any infection)",
    "p_any_ex_hpv": "P(any infection), excl. HPV",
    "infections": "Expected infections",
    "qaly": "QALYs lost",
    "qaly_duration_scaled": "QALYs lost (testing-linked)",
    "untreated_days": "Untreated curable-STI days",
}
METRIC_LABELS = {
    "p_any": "P(≥1 infection in the year)",
    "p_any_ex_hpv": "P(≥1 infection), excluding HPV",
    "infections": "Expected infections per year",
    "qaly": "QALYs lost per year",
    "qaly_duration_scaled": "QALYs lost per year (curable burden scaled by time untreated)",
    "untreated_days": "Days per year with an untreated curable STI",
}


class Run:
    def __init__(self, model: Model, results: dict[Cell, CellResult]):
        self.model, self.results = model, results
        self.pathogens = model.pathogens

    def cell(self, profile, era, strategy, pool=None) -> Cell:
        for c in self.results:
            if c.profile == profile and c.era == era and c.strategy == strategy and pool in (None, c.pool):
                return c
        raise KeyError((profile, era, strategy, pool))

    def metrics(self, cell: Cell, partners: float) -> dict[str, np.ndarray]:
        """Per-draw outcome arrays for one cell at `partners` new partners per year."""
        r = self.results[cell]
        N = partners
        annual = -np.expm1(N * np.log1p(-r.p_partner))              # (pathogen, draw)
        expected = N * r.p_partner
        hpv = np.array([k == HPV for k in self.pathogens])
        curable = np.array([k in CURABLE for k in self.pathogens])
        with np.errstate(invalid="ignore", divide="ignore"):
            scale = np.where(curable[:, None], r.days / r.days_unscreened, 1.0)
        out = {
            "p_any": -np.expm1(np.log1p(-annual).sum(0)),
            "p_any_ex_hpv": -np.expm1(np.log1p(-annual[~hpv]).sum(0)),
            "infections": expected.sum(0),
            "qaly": (expected * r.qaly).sum(0),
            "qaly_duration_scaled": (expected * r.qaly * scale).sum(0),
            "untreated_days": (expected * r.days).sum(0),
        }
        for i, k in enumerate(self.pathogens):
            out[f"annual_{k}"] = annual[i]
            out[f"infections_{k}"] = expected[i]
            out[f"qaly_{k}"] = expected[i] * r.qaly[i]
        return out

    def summary(self, partners=(2, 5, 15), metrics=METRICS, quantiles=(0.05, 0.5, 0.95),
                native_only=False) -> pd.DataFrame:
        rows = []
        for c in self.results:
            native = self.model.native(c.strategy, c.era)
            if native_only and not native:
                continue
            for N in np.atleast_1d(partners):
                m = self.metrics(c, N)
                row = dict(c._asdict(), partners=N, native=native,
                           anachronistic=";".join(self.model.anachronisms(c.strategy, c.era)))
                for name in metrics:
                    for q in quantiles:
                        row[f"{name}_{_qname(q)}"] = float(np.quantile(m[name], q))
                    row[f"{name}_mean"] = float(m[name].mean())
                rows.append(row)
        return pd.DataFrame(rows)

    def pathogen_summary(self, partners=5, stat="mean") -> pd.DataFrame:
        """Long table: one row per cell x pathogen with annual risk, expected infections, QALYs."""
        f = np.mean if stat == "mean" else np.median
        rows = []
        for c in self.results:
            m = self.metrics(c, partners)
            for k in self.pathogens:
                rows.append(dict(c._asdict(), native=self.model.native(c.strategy, c.era), pathogen=k,
                                 annual=float(f(m[f"annual_{k}"])),
                                 infections=float(f(m[f"infections_{k}"])),
                                 qaly=float(f(m[f"qaly_{k}"]))))
        return pd.DataFrame(rows)


def _qname(q: float) -> str:
    return "median" if q == 0.5 else f"p{round(q * 100):02d}"
