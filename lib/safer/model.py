"""Individual annual STI risk: a Bernoulli partner model, per pathogen.

For pathogen k, a new partner from pool `pool` in era `e`:

    pi_k        = prevalence x undiagnosed_fraction          (syphilis: P&S rate/1e5 x factor)
    a_k,act     = per_act x (1 - u_group x condom_eff) x (1 - PrEP) x HIV multiplier
    l_site      = sum over acts at the site of  rate_act x log(1 - a_k,act)     (log-escape per encounter)
    P_site(n)   = 1 - exp(n x l_site)                         n = encounters with this partner
    P(n)        = 1 - prod_sites (1 - (1 - doxyPEP_site) x P_site(n))
    P_k         = pi_k x E_n,groups[ P(n) ]                   per-partner risk
    annual_k(N) = (1 - VE_k) x [1 - (1 - P_k)^N] ;  expected infections = (1 - VE_k) x N x P_k

Vaccines (HBV, HPV) act per person: a share VE_k of vaccinees is protected
(all-or-nothing), the rest face the unvaccinated risk. Trial efficacy is a per-person
incidence reduction, so it is not applied per act. ``vaccines="per_act"`` instead
multiplies a_k,act by (1 - VE), the reference model's treatment. HPV VE is efficacy in
type-naive recipients x type coverage: the outcome is a *new* vaccine-type infection,
so risk already acquired before vaccination is not counted (``hpv_prior_exposure=True``
restores the reference model's discount).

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
HPV = "hpv9v"                       # the vaccine-covered types; the vaccine acts on this pathogen only
HPV_TYPES = ("hpv9v", "hpv_other")  # all HPV pathogens, excluded together from p_any_ex_hpv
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
    vaccines: str = "per_person"         # or "per_act" (reference-model behaviour)
    hpv_prior_exposure: bool = False     # True: discount HPV VE by 9v-type risk acquired before vaccination
    pathogens: tuple | None = None       # restrict to these pathogens (e.g. the reference model's eight)
    status_disclosure: str = "by_strategy"  # or "always": every strategy excludes known-positive partners (reference)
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
    immune: np.ndarray           # (pathogen, draw) share protected by vaccination (per-person mode; else 0)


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
        self.pathogens = [k for k in ds.pathogens if self.opt.pathogens is None or k in self.opt.pathogens]
        self.act_group = {a: g for g, acts in self.cfg["condom_act_groups"].items() for a in acts}
        self.act_site = {a: s for s, acts in self.cfg["exposure_sites"].items() for a in acts}
        self.source_site = {a: s for s, acts in self.cfg.get("partner_source_sites", {}).items() for a in acts}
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
        """VE = efficacy_naive x type_coverage(era), the protection against *new* infections with
        vaccine types. With Options(hpv_prior_exposure=True) it is further multiplied by
        (1 - prior exposure at vaccination age), the reference model's treatment.
        The licensed age band only sets the off-label flag; no product for this host/era -> 0."""
        g = self.draws.get
        age = self.draws.scalar("focal_age_at_hpv_vaccination")
        band = "le18" if age <= 18 else "19_26" if age <= 26 else "27_45"
        available = g("hpv_vaccine_available_to_host", HPV, era, host=host, default=0)[0] > 0
        max_age = g("hpv_vaccine_licensed_max_age", HPV, era, host=host, default=0)[0]
        if not available:
            return np.zeros(self.opt.n_draws), False
        ve = g("hpv_vaccine_efficacy_naive", HPV) * g("hpv_vaccine_type_coverage", HPV, era)
        if self.opt.hpv_prior_exposure:
            ve = ve * (1 - g(f"hpv_prior_exposure_fraction_{band}", HPV))
        return ve, bool(age > max_age)

    def vaccine_effect(self, pathogen, era, host, strategy) -> np.ndarray:
        """Vaccine efficacy against `pathogen` for this strategy (0 if unvaccinated or no vaccine)."""
        D = self.opt.n_draws
        if self.cfg["strategies"][strategy]["vaccines"] != "era_available":
            return np.zeros(D)
        if pathogen == "hbv":
            return self.draws.get("vaccine_efficacy", "hbv", era, host=host)
        if pathogen == HPV:
            return self.hpv_vaccine_effect(era, host)[0]
        return np.zeros(D)

    def condom_use(self, mode, era, group):
        if mode == "none":
            return None
        if mode == "always":
            return np.ones(self.opt.n_draws)
        return self.draws.get(f"condom_use_prob_{mode}", "all", era, act=group)

    def discloses(self, strategy) -> bool:
        """Whether known-positive partners are excluded (a sexual-health conversation happens)."""
        return self.opt.status_disclosure == "always" or self.cfg["strategies"][strategy].get("status_disclosure", True)

    def diagnosed_partner_prevalence(self, pathogen, era, pool) -> np.ndarray:
        """Share of new partners who *know* they are infected, weighted by how much they still
        transmit (`diagnosed_relative_transmission`: chronic HSV-2/HBV near 1; HIV 0, since people
        with HIV are assumed always to disclose; curable infections 0, since they are treated).
        Counts only when there is no status conversation."""
        g = self.draws.get
        rel = g("diagnosed_relative_transmission", pathogen, era, pool, default=0)
        if not np.any(rel):
            return np.zeros(self.opt.n_draws)
        return g("prevalence", pathogen, era, pool) * (1 - g("undiagnosed_fraction", pathogen, era, pool)) * rel

    def partner_prevalence(self, pathogen, era, pool, act="all"):
        """Share of new partners with an undiagnosed infection (at the site `act` draws on,
        when the pool has site-specific rows)."""
        g = self.draws.get
        if pathogen == "syphilis":
            return g("ps_rate_per_100k", pathogen, era, pool) / 1e5 * g("infectious_prevalence_factor", pathogen)
        prev = g("prevalence", pathogen, era, pool, act=act)
        undx = g("undiagnosed_fraction", pathogen, era, pool)
        if self.ds.match("serology_specificity", pathogen, era, pool) is None:
            return prev * undx
        # Prevalence is seroprevalence: correct for assay error. Misclassification is all among the
        # never-diagnosed, so the diagnosed share (prev x (1 - undx)) stays as observed.
        fp = 1 - g("serology_specificity", pathogen, era, pool)
        true_prev = np.clip((prev - fp) / (g("serology_sensitivity", pathogen, era, pool) - fp), 0, 1)
        return np.clip(true_prev - prev * (1 - undx), 0, 1)

    def profile_acts(self, profile, pool) -> tuple[dict, list]:
        """({act: encounter rate} for the main act(s), [(p_include, {act: rate})] for the groups)."""
        g = self.draws.get
        prof = self.cfg["act_profiles"][profile]
        main_spec = prof["main"] if isinstance(prof["main"], dict) else {prof["main"]: 1.0}
        rate = lambda r: g(r, population=pool) if isinstance(r, str) else np.full(self.opt.n_draws, float(r))
        main = {a: rate(r) for a, r in main_spec.items()}
        groups = []
        for grp in prof["groups"].values():
            frac = rate(grp["frac"])
            groups.append((rate(grp["p_include"]), {a: frac for a in grp["acts"]}))
        return main, groups

    def source_sites(self, pathogen, era, pool, acts) -> dict[str, np.ndarray] | None:
        """Site-specific partner prevalence {source site: pi} if the pool has act-keyed
        prevalence rows for this pathogen, else None (one any-site infection per partner)."""
        if pathogen == "syphilis":
            return None
        rows = {a: self.ds.match("prevalence", pathogen, era, pool, act=a) for a in acts}
        specific = {a for a, i in rows.items() if i is not None and self.ds.rows[i]["act"] != "all"}
        if not specific:
            return None
        if specific != set(acts):
            raise LookupError(f"{pathogen}/{era}/{pool}: site-specific prevalence missing for "
                              f"{sorted(set(acts) - specific)}")
        out = {}
        for a in acts:
            out.setdefault(self.source_site[a], self.partner_prevalence(pathogen, era, pool, act=a))
        return out

    def per_partner_risk(self, pathogen, era, profile, pool, strategy) -> np.ndarray:
        """P(acquiring `pathogen` from one new partner).

        Each act has an exposure site (yours, for doxyPEP) and a source site (the
        partner's). In single-infection mode the partner is infected with probability
        pi and every act can transmit. In site mode each partner site j is infected
        independently with probability pi_j and only acts drawing on infected sites
        transmit. Both are evaluated by enumerating optional act groups and partner
        site states, then averaging over encounters per partnership."""
        g = self.draws.get
        s = self.cfg["strategies"][strategy]
        host = self.cfg["act_profiles"][profile]["host"]
        D = self.opt.n_draws

        base = np.ones(D)
        if self.opt.vaccines == "per_act":
            base = base * (1 - self.vaccine_effect(pathogen, era, host, strategy))
        # Partners unaware of their infection transmit differently per act: HIV (enriched for acute
        # infection) more, HSV-2 (no recognized outbreaks) less.
        mult_undx = base * g("undiagnosed_infectivity_multiplier", pathogen, default=1)

        def log_escape(act, mult):
            a = g("per_act", pathogen, act=act) * mult
            if pathogen == "hiv" and s["prep"] != "none":      # efficacy may differ by route
                a = a * (1 - g(f"prep_efficacy_{s['prep']}", "hiv", INTERVENTION_ERA, act=act))
            a = np.clip(a, 0, 1)
            group = self.act_group[act]
            u = self.condom_use(s["condoms"][group], era, group)
            if u is not None:
                a = a * (1 - u * g("condom_effectiveness", pathogen, act=act))
            return np.log1p(-np.clip(a, 0, 1 - 1e-12))

        main, groups = self.profile_acts(profile, pool)
        all_acts = list(main) + [a for _, acts in groups for a in acts]
        sites = self.source_sites(pathogen, era, pool, all_acts)
        if sites is None:
            sources = {"any": self.partner_prevalence(pathogen, era, pool)}
            src_of = lambda act: "any"
        else:
            sources = sites
            src_of = lambda act: self.source_site[act]

        doxy = {}
        if s["doxypep"]:
            for site, acts in self.cfg["exposure_sites"].items():
                doxy[site] = g("doxypep_efficacy", pathogen, INTERVENTION_ERA, act=acts[0], default=0)[:, None]

        def evaluate(sources: dict, mult: np.ndarray) -> np.ndarray:
            """Per-partner risk for partners infected at `sources` sites with per-act multiplier `mult`."""
            def accumulate(acts: dict) -> dict:
                """{(exposure site, source site): per-encounter log-escape}"""
                out = {}
                for act, r in acts.items():
                    k = (self.act_site[act], src_of(act))
                    out[k] = out.get(k, 0) + r * log_escape(act, mult)
                return out

            main_l = accumulate(main)
            group_l = [(p_inc, accumulate(acts)) for p_inc, acts in groups]
            n = self.n_nodes
            src_names = list(sources)
            risk = np.zeros(D)
            for mask in product((0, 1), repeat=len(group_l)):
                w = np.ones(D)
                L = dict(main_l)
                for on, (p_inc, gl) in zip(mask, group_l):
                    w = w * (p_inc if on else 1 - p_inc)
                    if on:
                        for k, l in gl.items():
                            L[k] = L.get(k, 0) + l
                for state in product((0, 1), repeat=len(src_names)):
                    if not any(state):
                        continue
                    infected = {src for src, on in zip(src_names, state) if on}
                    p_state = np.ones(D)
                    for src, on in zip(src_names, state):
                        p_state = p_state * (sources[src] if on else 1 - sources[src])
                    by_exposure = {}
                    for (exp_site, src), l in L.items():
                        if src in infected:
                            by_exposure[exp_site] = by_exposure.get(exp_site, 0) + l
                    if not by_exposure:     # infected sites none of these acts touch
                        continue
                    escape = 1.0
                    for exp_site, l in by_exposure.items():
                        p_site = -np.expm1(l[:, None] * n)                    # (D, K)
                        if exp_site in doxy:
                            p_site = p_site * (1 - doxy[exp_site])
                        escape = escape * (1 - p_site)
                    risk = risk + w * p_state * ((1 - escape) @ self.n_weights)
            return risk

        risk = evaluate(sources, mult_undx)
        if not self.discloses(strategy):
            # No status conversation: partners who know they are infected are in the pool too.
            # Single-infection mode only (site-specific pathogens are curable or HPV: no such partners).
            pi_dx = self.diagnosed_partner_prevalence(pathogen, era, pool)
            if np.any(pi_dx):
                if sites is not None:
                    raise NotImplementedError(f"{pathogen}: diagnosed partners with site-specific prevalence")
                risk = risk + evaluate({"any": pi_dx}, base)
        return risk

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
    def native(self, strategy, era, pool) -> bool:
        """True when `strategy` is the decade norm for this era and partner pool (the
        no-prevention baseline is native everywhere)."""
        st = self.cfg["strategies"][strategy]
        return st["native_era"] in (None, era) and pool in st.get("pools", [pool])

    def native_strategies(self, pool) -> dict[str, str]:
        """{strategy: native era} for the decade ideals of this pool, in config order."""
        return {k: st["native_era"] for k, st in self.cfg["strategies"].items()
                if st["native_era"] is not None and pool in st.get("pools", [pool])}

    def scenarios(self) -> list[tuple[str, str]]:
        return [(sc["profile"], sc["partner_pool"]) for sc in self.cfg["scenarios"]["profiles"]]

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
    def cells(self, eras=None, strategies=None, scenarios=None, native_only=False):
        eras = eras or self.ds.eras
        strategies = strategies or list(self.cfg["strategies"])
        scenarios = scenarios or self.scenarios()
        return [Cell(p, pool, e, s) for (p, pool) in scenarios for e in eras for s in strategies
                if not native_only or self.native(s, e, pool)]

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
                immune=np.stack([self.vaccine_effect(k, c.era, host, c.strategy) if self.opt.vaccines == "per_person"
                                 else np.zeros(self.opt.n_draws) for k in self.pathogens]),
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
        # Per-person vaccine protection is all-or-nothing: a share `immune` of vaccinees
        # cannot be infected, the rest face the unvaccinated per-partner risk.
        susceptible = 1 - r.immune
        annual = -np.expm1(N * np.log1p(-r.p_partner)) * susceptible  # (pathogen, draw)
        expected = N * r.p_partner * susceptible
        hpv = np.array([k in HPV_TYPES for k in self.pathogens])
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
            native = self.model.native(c.strategy, c.era, c.pool)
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
                rows.append(dict(c._asdict(), native=self.model.native(c.strategy, c.era, c.pool), pathogen=k,
                                 annual=float(f(m[f"annual_{k}"])),
                                 infections=float(f(m[f"infections_{k}"])),
                                 qaly=float(f(m[f"qaly_{k}"]))))
        return pd.DataFrame(rows)


def _qname(q: float) -> str:
    return "median" if q == 0.5 else f"p{round(q * 100):02d}"
