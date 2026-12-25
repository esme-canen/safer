"""Individual annual STI risk: a Bernoulli partner model, per pathogen.

For pathogen k, a new partner from pool `pool` in era `e`:

    pi_k        = prevalence x undiagnosed_fraction          (syphilis: diagnosis rate/1e5 x infections per diagnosis x untreated time)
    a_k,act     = per_act x (1 - u_group x condom_eff_act) x (1 - PrEP) x HIV multiplier
                  (condom_eff_act: what condoms prevent per act they are used for, slips and
                   breaks included; safer.condoms checks it against the condom studies)
    l_site      = sum over acts at the site of  log(1 - rate_act x a_k,act)     (log-escape per encounter)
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
(see `expected_untreated_days`) for each exposure site the infection may be at
(rectal and pharyngeal infections are mostly asymptomatic) and averaged with the
sites' shares of expected infections from `per_partner_risk_by_site`. A routine test
looks for trichomoniasis only for a share of the people who test (`Model.test_share`).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import product
from typing import NamedTuple

import numpy as np
import pandas as pd

from .data import Dataset, Draws, lognormal_params

CURABLE = ("gonorrhea", "chlamydia", "syphilis", "trichomoniasis")
TRICH = "trichomoniasis"            # curable, but a parasite: doxyPEP does nothing to it, and few routine tests look for it
BACTERIAL = tuple(k for k in CURABLE if k != TRICH)
HPV = "hpv9v"                       # the vaccine-covered types; the vaccine acts on this pathogen only
HPV_TYPES = ("hpv9v", "hpv_other")  # all HPV pathogens, excluded together from p_any_ex_hpv
# The notebooks' main count of infections leaves these out and shows them beside it: both are common, mostly without
# symptoms and seldom looked for. QALYs and untreated days count them as they do every infection.
COUNTED_APART = (*HPV_TYPES, TRICH)
# How people tend to think of the infections: curable; lifelong and usually mild (herpes); serious
# (HIV, and hepatitis B, which most adults clear but some carry for life); usually clears on its own,
# with cervical screening for what matters (HPV). HIV and hepatitis B are kept apart: hepatitis B is
# the commoner and far less harmful of the two, so a combined chance would mostly show hepatitis B
# and hide what PrEP does for HIV. The curable infections are two groups for the same reason: doxyPEP
# acts on the three bacterial ones and not on trichomoniasis, which is common enough among heterosexual
# people to hide that. Each group's metric is the chance of acquiring at least one of its infections
# in the year. The groups partition the nine pathogens; all but HPV together are p_any_ex_hpv, all but HPV
# and trichomoniasis p_any_ex_hpv_trich, and the two curable groups together are p_curable.
PATHOGEN_GROUPS = {
    "p_bacterial": BACTERIAL,
    "p_trich": (TRICH,),
    "p_herpes": ("hsv2",),
    "p_hiv": ("hiv",),
    "p_hbv": ("hbv",),
    "p_hpv": HPV_TYPES,
}

INTERVENTION_ERA = "2026"   # efficacy of PrEP/doxyPEP products is that of the product as it exists today


@dataclass(frozen=True)
class Options:
    n_draws: int = 20000
    seed: int = 20261124
    lhs: bool = True
    acts: str = "between_partner"        # or "uncertainty" (reference-model behaviour)
    min_acts: float = 1.0                # floor on encounters per partnership (between_partner only)
    quad_nodes: int = 24
    era_coupling: str = "comonotonic"    # rows that differ only by era share a quantile; or "independent"
    acts_median: float | None = None     # override the acts_per_partnership median (between_partner mode)
    acts_log_sd: float | None = None     # ... and its spread between partnerships, the standard deviation of log encounters
    vaccines: str = "per_person"         # or "per_act" (reference-model behaviour)
    hpv_prior_exposure: bool = False     # True: discount HPV VE by 9v-type risk acquired before vaccination
    pathogens: tuple | None = None       # restrict to these pathogens (e.g. the reference model's eight)
    status_disclosure: str = "by_strategy"  # or "always": every strategy excludes known-positive partners (reference)
    prep_hbv: bool = True                # oral PrEP (tenofovir + emtricitabine) also protects against HBV; False: HIV only (reference)
    overrides: dict = field(default_factory=dict)

    def __post_init__(self):
        allowed = {"acts": ("between_partner", "uncertainty"), "era_coupling": ("independent", "comonotonic"),
                   "vaccines": ("per_person", "per_act"), "status_disclosure": ("by_strategy", "always")}
        for name, values in allowed.items():
            if getattr(self, name) not in values:
                raise ValueError(f"Options.{name} must be one of {values}, got {getattr(self, name)!r}")
        if self.n_draws < 1 or self.quad_nodes < 2:
            raise ValueError("Options.n_draws must be >= 1 and quad_nodes >= 2")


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
    site_share: dict             # {pathogen: {exposure site: (draw,) share of expected infections at that site}}
    host: str = "m"


# ---------------------------------------------------------------- components
def _detection_terms(duration_days, days_to_treatment, sensitivity, interval):
    """P(detected before natural clearance) for a symptomatic and for an asymptomatic infection.

    C ~ Exp(mean = D) is the time to natural clearance and T the time to detection, so
    P(T < C) = E[e^{-T/D}]. Symptomatic: T = days_to_treatment. Asymptomatic with screening
    every I days: T = U(0, I) + I*M, M ~ Geometric failures before the first positive test
    (success prob = sensitivity), giving E[e^{-U/D}] = D/I (1 - r) and
    E[e^{-IM/D}] = s / (1 - (1-s) r) with r = e^{-I/D}. Asymptomatic without screening: 0."""
    D = np.asarray(duration_days, float)
    det_sym = np.exp(-days_to_treatment / D)
    if interval is not None:
        r = np.exp(-interval / D)
        a = D / interval * -np.expm1(-interval / D)
        b = sensitivity / (1 - (1 - sensitivity) * r)
        det_asym = a * b
    else:
        det_asym = np.zeros_like(D)
    return det_sym, det_asym


def expected_untreated_days(duration_days, p_symptomatic, days_to_treatment, sensitivity, interval):
    """E[min(C, T_detect)] = D (1 - P(detected before clearance)), with C ~ Exp(mean = D);
    see `_detection_terms` for the detection probabilities."""
    D = np.asarray(duration_days, float)
    det_sym, det_asym = _detection_terms(D, days_to_treatment, sensitivity, interval)
    return p_symptomatic * D * (1 - det_sym) + (1 - p_symptomatic) * D * (1 - det_asym)


def detection_probability(duration_days, p_symptomatic, days_to_treatment, sensitivity, interval):
    """P(an infection is diagnosed before it clears) under symptom-driven care plus screening
    every `interval` days (None = no screening). Used to compare the model with cohorts that
    count diagnoses."""
    det_sym, det_asym = _detection_terms(duration_days, days_to_treatment, sensitivity, interval)
    return p_symptomatic * det_sym + (1 - p_symptomatic) * det_asym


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
            if self.opt.acts_median is not None:
                mu = float(np.log(self.opt.acts_median))
            if self.opt.acts_log_sd is not None:
                sigma = float(self.opt.acts_log_sd)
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
        if not self.draws.scalar("hpv_vaccine_available_to_host", pathogen=HPV, era=era, host=host) > 0:
            return np.zeros(self.opt.n_draws), False
        max_age = self.draws.scalar("hpv_vaccine_licensed_max_age", pathogen=HPV, era=era, host=host)
        ve = g("hpv_vaccine_efficacy_naive", HPV) * g("hpv_vaccine_type_coverage", HPV, era)
        if self.opt.hpv_prior_exposure:
            ve = ve * (1 - g(f"hpv_prior_exposure_fraction_{band}", HPV))
        return ve, bool(age > max_age)

    VACCINE_OF = {"hbv": "hbv", HPV: "hpv"}

    def vaccine_effect(self, pathogen, era, host, strategy) -> np.ndarray:
        """Share of people on this strategy protected against `pathogen` by vaccination.

        `vaccines` is a list of chosen vaccines ([hbv, hpv]) giving the full vaccine efficacy,
        or `cohort`: the age-cohort coverage a person has without choosing anything
        (`vaccination_coverage`, for the no-prevention baseline) times efficacy."""
        D = self.opt.n_draws
        if pathogen not in self.VACCINE_OF:
            return np.zeros(D)
        vac = self.cfg["strategies"][strategy]["vaccines"]
        if pathogen == "hbv":
            ve = self.draws.get("vaccine_efficacy", "hbv", era, host=host)
        else:
            ve = self.hpv_vaccine_effect(era, host)[0]
        if vac == "cohort":
            return ve * self.draws.get("vaccination_coverage", pathogen, era, host=host)
        return ve if self.VACCINE_OF[pathogen] in vac else np.zeros(D)

    def condom_use(self, mode, era, group, pool):
        """Probability a condom is used for an act of `group`: None (no condoms), 1 (always), or the
        era- and pool-specific survey value (realistic)."""
        if mode == "none":
            return None
        if mode == "always":
            return np.ones(self.opt.n_draws)
        if mode != "realistic":
            raise ValueError(f"unknown condom mode {mode!r}")
        return self.draws.get("condom_use_prob_realistic", "all", era, population=pool, act=group)

    def discloses(self, strategy) -> bool:
        """Whether known-positive partners are excluded (a sexual-health conversation happens)."""
        return self.opt.status_disclosure == "always" or self.cfg["strategies"][strategy].get("status_disclosure", True)

    def diagnosed_partner_prevalence(self, pathogen, era, pool) -> np.ndarray:
        """Share of new partners who *know* they are infected, weighted by how much they still
        transmit (`diagnosed_relative_transmission`: chronic HSV-2/HBV near 1; HIV 0, since people
        with HIV are assumed always to disclose; curable infections 0, since they are treated).
        Counts only when there is no status conversation."""
        g = self.draws.get
        rel = g("diagnosed_relative_transmission", pathogen, era, pool)
        if not np.any(rel):
            return np.zeros(self.opt.n_draws)
        return self.observed_prevalence(pathogen, era, pool) * (1 - g("undiagnosed_fraction", pathogen, era, pool)) * rel

    def syphilis_incidence(self, era, pool, act="all") -> np.ndarray:
        """New syphilis infections per person a year in a pool: counted diagnoses (reported primary and
        secondary cases; for MSM, diagnoses of any stage reported by the men) x infections per counted
        diagnosis. A subgroup pool takes its parent's value times its prevalence ratio."""
        g = self.draws.get
        inc = (g("syphilis_diagnosis_rate_per_100k", "syphilis", era, pool, act=act) / 1e5
               * g("syphilis_infections_per_diagnosis", "syphilis", era, pool))
        sub = self.cfg.get("subgroup_pools", {}).get(pool)
        return inc * g(sub["prevalence_ratio"], "syphilis", era, pool) if sub else inc

    def syphilis_untreated_years(self) -> np.ndarray:
        """Expected time an infection stays infectious and untreated when care is prompted by symptoms
        only (the same natural history that sets untreated days)."""
        g = self.draws.get
        return expected_untreated_days(g("untreated_duration_years", "syphilis") * 365.0, g("p_symptomatic", "syphilis"),
                                       g("days_to_treatment_if_symptomatic"), 1.0, None) / 365.0

    def observed_prevalence(self, pathogen, era, pool, act="all") -> np.ndarray:
        """Prevalence as a survey measures it (seroprevalence for HSV-2, before assay correction).
        Syphilis has no prevalence survey: infectious untreated prevalence = incidence
        (`syphilis_incidence`) x the expected untreated time of an infection (v0.22; before, reported
        cases x 1.3 x the whole untreated duration). A subgroup pool (`subgroup_pools`, v0.21) takes
        its parent's value times its `prevalence_ratio` row."""
        g = self.draws.get
        if pathogen == "syphilis":
            return np.clip(self.syphilis_incidence(era, pool, act) * self.syphilis_untreated_years(), 0, 1)
        prev = g("prevalence", pathogen, era, pool, act=act)
        sub = self.cfg.get("subgroup_pools", {}).get(pool)
        if sub:
            prev = np.clip(prev * g(sub["prevalence_ratio"], pathogen, era, pool), 0, 1)
        return prev

    def partner_prevalence(self, pathogen, era, pool, act="all"):
        """Share of new partners with an undiagnosed infection (at the site `act` draws on,
        when the pool has site-specific rows)."""
        g = self.draws.get
        prev = self.observed_prevalence(pathogen, era, pool, act)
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
        pid = "syphilis_diagnosis_rate_per_100k" if pathogen == "syphilis" else "prevalence"
        rows = {a: self.ds.match(pid, pathogen, era, pool, act=a) for a in acts}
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

    GENITAL_SITE = {"m": "urethral", "f": "cervicovaginal"}

    @property
    def prep_pathogens(self) -> tuple:
        """Pathogens PrEP acts on: HIV, and HBV (tenofovir and emtricitabine are active against it;
        the dataset gives lenacapavir zero efficacy there) unless Options(prep_hbv=False)."""
        return ("hiv", "hbv") if self.opt.prep_hbv else ("hiv",)

    def per_partner_risk(self, pathogen, era, profile, pool, strategy) -> np.ndarray:
        """P(acquiring `pathogen` from one new partner)."""
        return self.per_partner_risk_by_site(pathogen, era, profile, pool, strategy)[0]

    def _risk_key(self, pathogen, era, profile, pool, strategy):
        """Everything per_partner_risk depends on, so strategies that differ only in components
        irrelevant to this pathogen (e.g. testing, or PrEP for a bacterial STI) share one computation."""
        s = self.cfg["strategies"][strategy]
        return (pathogen, era, profile, pool, tuple(sorted(s["condoms"].items())),
                s["prep"] if pathogen in self.prep_pathogens else None, s["doxypep"] if pathogen in CURABLE else None,
                self.discloses(strategy), tuple(s["vaccines"]) if (self.opt.vaccines == "per_act" and pathogen in self.VACCINE_OF) else None)

    def per_partner_risk_by_site(self, pathogen, era, profile, pool, strategy) -> tuple[np.ndarray, dict]:
        key = self._risk_key(pathogen, era, profile, pool, strategy)
        cache = self.__dict__.setdefault("_risk_cache", {})
        if key not in cache:
            cache[key] = self._per_partner_risk_by_site(pathogen, era, profile, pool, strategy)
        return cache[key]

    def condom_act_effectiveness(self, pathogen, act) -> np.ndarray:
        """Per-act condom effectiveness against `pathogen` for `act`: 1 minus the share of uses that leave the partner exposed.

        Since v0.34 every row is per act. Studies of consistent users measure a smaller effect over many acts; `condoms.py`
        checks that these rows reproduce it, with each study's encounters and over-reported condom use."""
        return self.draws.get("condom_effectiveness", pathogen, act=act)

    def per_act_prob(self, pathogen, era, pool, strategy, act, mult, condom_use_scale: float = 1.0) -> np.ndarray:
        """Transmission probability of one act, after PrEP (HIV per route, and HBV) and condoms, times
        the per-act multiplier `mult` (per-act vaccine effect, undiagnosed-partner infectivity).
        `condom_use_scale` multiplies the strategy's condom-use probability (the network model
        uses it for partnerships in which only one of the two people would use condoms)."""
        g = self.draws.get
        s = self.cfg["strategies"][strategy]
        a = g("per_act", pathogen, act=act) * mult
        if pathogen in self.prep_pathogens and s["prep"] != "none":      # efficacy may differ by route
            a = a * (1 - g(f"prep_efficacy_{s['prep']}", pathogen, INTERVENTION_ERA, act=act))
        a = np.clip(a, 0, 1)
        group = self.act_group[act]
        u = self.condom_use(s["condoms"][group], era, group, pool)
        if u is not None:
            a = a * (1 - condom_use_scale * u * self.condom_act_effectiveness(pathogen, act))
        return np.clip(a, 0, 1 - 1e-12)

    def encounter_log_escapes(self, pathogen, era, pool, strategy, acts: dict, mult, src_of,
                              condom_use_scale: float = 1.0) -> dict:
        """{(exposure site, partner source site): per-encounter log-escape} for a set of acts with
        their encounter rates. An act that occurs on a fraction `rate` of encounters contributes
        log(1 - rate * a), not rate * log(1 - a), which would treat a half-time act as half an
        exposure on every encounter and overstate risk."""
        out = {}
        for act, rate in acts.items():
            k = (self.act_site[act], src_of(act))
            a = self.per_act_prob(pathogen, era, pool, strategy, act, mult, condom_use_scale)
            out[k] = out.get(k, 0) + np.log1p(-np.clip(rate * a, 0, 1 - 1e-12))
        return out

    def doxypep_by_site(self, pathogen, strategy) -> dict:
        """{exposure site: doxyPEP efficacy (draw, 1)} for a strategy that uses doxyPEP, else {}."""
        if not self.cfg["strategies"][strategy]["doxypep"]:
            return {}
        return {site: self.draws.get("doxypep_efficacy", pathogen, INTERVENTION_ERA, act=acts[0])[:, None]
                for site, acts in self.cfg["exposure_sites"].items()}

    def risk_from_log_escapes(self, main_l: dict, group_l: list, sources: dict, doxy: dict,
                              nodes=None, weights=None) -> tuple[np.ndarray, dict]:
        """Per-partner risk and expected infections per exposure site, given per-encounter
        log-escapes for the main acts and for each optional act group (with its inclusion
        probability), the partner's infected-site probabilities, and doxyPEP efficacy per
        exposure site. Enumerates which groups the partnership includes and which partner sites
        are infected, applies doxyPEP to each exposed site's infection probability, and averages
        over the encounter-count distribution (quadrature nodes `n_nodes`, weights `n_weights`,
        or the `nodes` / `weights` given, e.g. a single encounter)."""
        D = self.opt.n_draws
        n = self.n_nodes if nodes is None else nodes
        n_weights = self.n_weights if weights is None else weights
        src_names = list(sources)
        risk = np.zeros(D)
        site_inf = {}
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
                    site_inf[exp_site] = site_inf.get(exp_site, 0) + w * p_state * (p_site @ n_weights)
                risk = risk + w * p_state * ((1 - escape) @ n_weights)
        return risk, site_inf

    def _per_partner_risk_by_site(self, pathogen, era, profile, pool, strategy) -> tuple[np.ndarray, dict]:
        """(P(acquiring `pathogen` from one new partner), {exposure site: expected site infections}).
        The per-site values are the expected number of your sites infected by one partner; they
        can sum to more than the total when several sites are exposed, and are used as weights
        for site-specific natural history.

        Each act has an exposure site (yours, for doxyPEP) and a source site (the partner's).
        In single-infection mode the partner is infected with probability pi and every act can
        transmit. In site mode each partner site j is infected independently with probability
        pi_j and only acts drawing on infected sites transmit. Partners unaware of their
        infection and (in strategies without a status conversation) partners who know are two
        separate groups with their own prevalence and per-act multiplier."""
        g = self.draws.get
        host = self.cfg["act_profiles"][profile]["host"]
        D = self.opt.n_draws

        base = np.ones(D)
        if self.opt.vaccines == "per_act":
            base = base * (1 - self.vaccine_effect(pathogen, era, host, strategy))
        # Partners unaware of their infection transmit differently per act: HIV (enriched for acute
        # infection) more, HSV-2 (no recognized outbreaks) less.
        mult_undx = base * g("undiagnosed_infectivity_multiplier", pathogen)

        main, groups = self.profile_acts(profile, pool)
        all_acts = list(main) + [a for _, acts in groups for a in acts]
        sites = self.source_sites(pathogen, era, pool, all_acts)
        if sites is None:
            sources = {"any": self.partner_prevalence(pathogen, era, pool)}
            src_of = lambda act: "any"
        else:
            sources = sites
            src_of = lambda act: self.source_site[act]
        doxy = self.doxypep_by_site(pathogen, strategy)

        def evaluate(sources, mult):
            main_l = self.encounter_log_escapes(pathogen, era, pool, strategy, main, mult, src_of)
            group_l = [(p_inc, self.encounter_log_escapes(pathogen, era, pool, strategy, acts, mult, src_of))
                       for p_inc, acts in groups]
            return self.risk_from_log_escapes(main_l, group_l, sources, doxy)

        risk, by_site = evaluate(sources, mult_undx)
        if not self.discloses(strategy):
            # No status conversation: partners who know they are infected are in the pool too.
            # Single-infection mode only (site-specific pathogens are curable or HPV: no such partners).
            pi_dx = self.diagnosed_partner_prevalence(pathogen, era, pool)
            if np.any(pi_dx):
                if sites is not None:
                    raise NotImplementedError(f"{pathogen}: diagnosed partners with site-specific prevalence")
                risk_dx, by_site_dx = evaluate({"any": pi_dx}, base)
                risk = risk + risk_dx
                for k, v in by_site_dx.items():
                    by_site[k] = by_site.get(k, 0) + v
        return risk, by_site

    def encounter_nodes(self, median, log_sd=None) -> tuple[np.ndarray, np.ndarray]:
        """Quadrature nodes (D, K) and weights (K,) for an encounter-count distribution with its own
        median per draw (`median`, (D,) or a number) and its own spread (`log_sd`, likewise; default
        the spread of the `acts_per_partnership` row), with the same one-encounter floor. For the
        network model, where the number of encounters with a new partner depends on how many partners
        the two people have."""
        if self.opt.acts != "between_partner":
            raise ValueError("encounter_nodes needs Options(acts='between_partner')")
        return self._lognormal_nodes(median, log_sd)

    def _lognormal_nodes(self, median, log_sd=None) -> tuple[np.ndarray, np.ndarray]:
        """(D, K) encounter counts and (K,) weights: lognormal with this median and log-sd (default: the
        `acts_per_partnership` row's), floored at Options.min_acts."""
        sigma = lognormal_params(self.ds.rows[self.ds.match("acts_per_partnership")])[1] if log_sd is None else log_sd
        sigma = np.broadcast_to(np.asarray(sigma, float), (self.opt.n_draws,))
        x, w = np.polynomial.hermite.hermgauss(self.opt.quad_nodes)
        med = np.broadcast_to(np.asarray(median, float), (self.opt.n_draws,))
        return np.maximum(med[:, None] * np.exp(np.sqrt(2) * sigma[:, None] * x[None, :]), self.opt.min_acts), w / np.sqrt(np.pi)

    def partnership_transmission(self, pathogen, era, profile, pool, strategy, by_site: bool,
                                 condom_use_scale: float = 1.0, encounters: float | None = None, median=None, log_sd=None) -> dict:
        """Transmission over one partnership given that the partner is infected, for the network
        model: {partner source site: (P(you are infected at any site), {your exposure site: P})}.

        `by_site=True` treats each of the partner's anatomic sites as a separate infection and
        returns one entry per source site, with only that site infected; `by_site=False` gives
        one entry, "any" (a single infection every act can transmit). Same engine as
        `per_partner_risk` (acts, optional act groups, the encounter-count distribution,
        condoms, doxyPEP per exposure site), with partner prevalence set to 1.
        `encounters` fixes the number of encounters (e.g. 1 for a per-encounter probability);
        `median` ((D,) or a number) moves the encounter-count distribution's median, and
        `log_sd` replaces its spread."""
        D = self.opt.n_draws
        main_l, group_l, doxy, names = self.partnership_micro(pathogen, era, profile, pool, strategy, by_site, condom_use_scale)
        if encounters is not None and median is not None:
            raise ValueError("give encounters or median, not both")
        nodes, weights = (None, None) if encounters is None else (np.full((1, 1), float(encounters)), np.ones(1))
        if median is not None:
            nodes, weights = self.encounter_nodes(median, log_sd)
        out = {}
        for src in names:
            sources = {s: (np.ones(D) if s == src else np.zeros(D)) for s in names}
            out[src] = self.risk_from_log_escapes(main_l, group_l, sources, doxy, nodes, weights)
        return out

    def partnership_micro(self, pathogen, era, profile, pool, strategy, by_site: bool, condom_use_scale: float = 1.0):
        """The per-encounter ingredients of one partnership, for `partnership_transmission` and the
        agent-based check: (main log-escapes {(exposure site, source site): (D,)}, [(P(group
        included), group log-escapes)], doxyPEP efficacy by exposure site, source-site names)."""
        mult = np.ones(self.opt.n_draws) * self.draws.get("undiagnosed_infectivity_multiplier", pathogen)
        main, groups = self.profile_acts(profile, pool)
        all_acts = list(main) + [a for _, acts in groups for a in acts]
        src_of = (lambda act: self.source_site[act]) if by_site else (lambda act: "any")
        main_l = self.encounter_log_escapes(pathogen, era, pool, strategy, main, mult, src_of, condom_use_scale)
        group_l = [(p_inc, self.encounter_log_escapes(pathogen, era, pool, strategy, acts, mult, src_of, condom_use_scale))
                   for p_inc, acts in groups]
        return main_l, group_l, self.doxypep_by_site(pathogen, strategy), list(dict.fromkeys(src_of(a) for a in all_acts))

    def untreated_days(self, pathogen, era, host, interval, site_share=None, pool="all", asked=None):
        """Expected untreated days per infection, averaged over the exposure sites the infection
        may be at (weights `site_share`; default: the host's genital site). Natural history and
        test sensitivity are looked up by site through the `act` key (the site's first act);
        `pool` is the scenario's pool, for the share symptomatic and the duration (see `_natural_history_at`).
        `asked`: see `_untreated_days_at`."""
        if pathogen not in CURABLE:
            return np.zeros(self.opt.n_draws)
        if not site_share:
            site_share = {self.GENITAL_SITE[host]: np.ones(self.opt.n_draws)}
        out = np.zeros(self.opt.n_draws)
        for site, share in site_share.items():
            if not np.any(share):
                continue
            out = out + share * self._untreated_days_at(pathogen, era, host, interval, site, pool, asked)
        return out

    def test_share(self, pathogen, era, host) -> np.ndarray | None:
        """(draw,) share of people who test whose routine tests look for this infection, or None when
        every routine test does. Only trichomoniasis has a share (`trich_test_share`, by sex): a chlamydia
        and gonorrhea panel leaves it out unless whoever orders the test adds it. It is a fixed trait of the
        person (their clinician), not a chance at each visit: a person's routine tests all include it or none do."""
        return self.draws.get("trich_test_share", pathogen, era, host=host) if pathogen == TRICH else None

    def asked_interval(self, strategy) -> float | None:
        """Days between the trichomoniasis tests a person on `strategy` asks for when their routine tests
        leave it out (`trich_test_interval_days`, optional in a strategy); None: they do not ask."""
        return self.cfg["strategies"][strategy].get("trich_test_interval_days")

    def _natural_history_at(self, pathogen, era, host, site, pool="all"):
        """(duration days, p_symptomatic, days to treatment, test sensitivity) at an exposure site.
        The share symptomatic and the duration may be keyed by pool: urethral chlamydia among MSM
        is far more often symptomatic than the general-population value (v0.23, MSM clinics) and
        is given the duration measured among MSM at the rectum (v0.30)."""
        g = self.draws.get
        act = self.cfg["exposure_sites"][site][0]
        if pathogen in ("chlamydia", "gonorrhea"):
            sens = g("bacterial_test_sensitivity", pathogen, era, act=act)
        elif pathogen == "syphilis":
            sens = g("syphilis_test_sensitivity", pathogen)
        else:
            sens = g("trich_test_sensitivity", pathogen, era)
        return (g("untreated_duration_years", pathogen, population=pool, host=host, act=act) * 365.0,
                g("p_symptomatic", pathogen, population=pool, host=host, act=act), g("days_to_treatment_if_symptomatic"), sens)

    def _untreated_days_at(self, pathogen, era, host, interval, site, pool="all", asked=None):
        """Expected untreated days of an infection at one site for someone tested every `interval` days.
        Where only a share of people's routine tests look for the infection (`test_share`), the person is
        that share tested on schedule and the rest tested for it every `asked` days (None: never)."""
        nh = self._natural_history_at(pathogen, era, host, site, pool)
        share = self.test_share(pathogen, era, host)
        if share is None:
            return expected_untreated_days(*nh, interval)
        if interval is None:                      # no routine testing: only the tests asked for
            return expected_untreated_days(*nh, asked)
        return share * expected_untreated_days(*nh, interval) + (1 - share) * expected_untreated_days(*nh, asked)

    def detection_probability(self, pathogen, era, host, interval, site_share=None, pool="all") -> np.ndarray:
        """P(an acquired infection is diagnosed before it clears) under this testing interval,
        site-weighted like `untreated_days`. Chronic infections (HIV, HSV-2, HBV, HPV) are taken
        as always detectable by the serology or typing a cohort uses, so they return 1. For a cohort's
        protocol, which tests for what it counts: `test_share` does not apply."""
        if pathogen not in CURABLE:
            return np.ones(self.opt.n_draws)
        if not site_share:
            site_share = {self.GENITAL_SITE[host]: np.ones(self.opt.n_draws)}
        out = np.zeros(self.opt.n_draws)
        for site, share in site_share.items():
            if not np.any(share):
                continue
            out = out + share * detection_probability(*self._natural_history_at(pathogen, era, host, site, pool), interval)
        return out

    @staticmethod
    def site_shares(by_site: dict) -> dict:
        """Normalise expected site infections to shares (zeros where nothing is transmitted)."""
        total = sum(by_site.values()) if by_site else 0
        if not by_site or not np.any(total):
            return {}
        with np.errstate(invalid="ignore", divide="ignore"):
            return {k: np.where(total > 0, v / total, 0.0) for k, v in by_site.items()}

    # -------------------------------------------------------- flags
    def native(self, strategy, era, pool) -> bool:
        """True when `strategy` is the decade norm for this era and partner pool (the
        no-prevention baseline is native everywhere)."""
        st = self.cfg["strategies"][strategy]
        return st["native_era"] in (None, era) and pool in st.get("pools", [pool])

    def native_strategies(self, pool, adherence=None) -> dict[str, str]:
        """{strategy: native era} for the decade ideals of this pool, in config order, both
        adherence levels unless `adherence` ("perfect" | "realistic") is given."""
        return {k: st["native_era"] for k, st in self.cfg["strategies"].items()
                if st["native_era"] is not None and pool in st.get("pools", [pool])
                and (adherence is None or st.get("adherence") == adherence)}

    def strategy_base(self, strategy) -> str:
        return self.cfg["strategies"][strategy].get("base", strategy)

    def strategy_adherence(self, strategy) -> str | None:
        return self.cfg["strategies"][strategy].get("adherence")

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

    def qaly_per_infection(self, era, host) -> np.ndarray:
        """(pathogen, draw) QALYs lost per infection for an era and host; cached, since it depends
        on neither strategy nor pool."""
        g = self.draws.get
        cache = self.__dict__.setdefault("_qaly_cache", {})
        if (era, host) not in cache:
            cache[(era, host)] = np.stack([g("qaly_loss_per_infection", k, era, host=host) for k in self.pathogens])
        return cache[(era, host)]

    def run(self, cells=None, **kw) -> "Run":
        """Evaluate a grid of cells (`eras`, `strategies`, `scenarios`, `native_only`, as in
        `cells()`), or exactly the `cells` given. Every cell uses the same draws, so a run of a
        few cells is paired with a full run of the same model."""
        if cells is not None and kw:
            raise ValueError("give either cells or grid arguments, not both")
        results = {}
        for c in (self.cells(**kw) if cells is None else cells):
            host = self.cfg["act_profiles"][c.profile]["host"]
            interval, asked = self.cfg["strategies"][c.strategy]["testing_interval_days"], self.asked_interval(c.strategy)
            risks = {k: self.per_partner_risk_by_site(k, c.era, c.profile, c.pool, c.strategy) for k in self.pathogens}
            shares = {k: self.site_shares(by_site) for k, (_, by_site) in risks.items()}
            results[c] = CellResult(
                p_partner=np.stack([risks[k][0] for k in self.pathogens]),
                qaly=self.qaly_per_infection(c.era, host),
                days=np.stack([self.untreated_days(k, c.era, host, interval, shares[k], c.pool, asked) for k in self.pathogens]),
                days_unscreened=np.stack([self.untreated_days(k, c.era, host, None, shares[k], c.pool) for k in self.pathogens]),
                site_share=shares, host=host,
                immune=np.stack([self.vaccine_effect(k, c.era, host, c.strategy) if self.opt.vaccines == "per_person"
                                 else np.zeros(self.opt.n_draws) for k in self.pathogens]),
            )
        return Run(self, results)


# ---------------------------------------------------------------- outputs
METRICS = ("p_any", "p_any_ex_hpv", "p_any_ex_hpv_trich", "p_curable", *PATHOGEN_GROUPS, "infections", "qaly", "qaly_duration_scaled", "untreated_days")
SHORT_LABELS = {
    "p_any": "P(any infection)",
    "p_any_ex_hpv": "P(any infection), excl. HPV",
    "p_any_ex_hpv_trich": "P(any), excl. HPV and trichomoniasis",
    "p_curable": "P(curable infection)",
    "p_bacterial": "P(chlamydia, gonorrhea or syphilis)",
    "p_trich": "P(trichomoniasis)",
    "p_herpes": "P(herpes, HSV-2)",
    "p_hiv": "P(HIV)",
    "p_hbv": "P(hepatitis B)",
    "p_hpv": "P(HPV)",
    "infections": "Expected infections",
    "qaly": "QALYs lost",
    "qaly_duration_scaled": "QALYs lost (testing-linked)",
    "untreated_days": "Untreated curable-STI days",
}
METRIC_LABELS = {
    "p_any": "P(≥1 infection in the year)",
    "p_any_ex_hpv": "P(≥1 infection), excluding HPV",
    "p_any_ex_hpv_trich": "P(≥1 infection), excluding HPV and trichomoniasis",
    "p_curable": "P(≥1 curable infection: chlamydia, gonorrhea, syphilis, trichomoniasis)",
    "p_bacterial": "P(≥1 of chlamydia, gonorrhea, syphilis)",
    "p_trich": "P(trichomoniasis)",
    "p_herpes": "P(genital herpes, HSV-2)",
    "p_hiv": "P(HIV)",
    "p_hbv": "P(hepatitis B)",
    "p_hpv": "P(≥1 HPV infection, vaccine or other high-risk types)",
    "infections": "Expected infections per year",
    "qaly": "QALYs lost per year",
    "qaly_duration_scaled": "QALYs lost per year (curable burden scaled by time untreated)",
    "untreated_days": "Expected untreated curable-STI days from the year's infections",
}


def outcomes(pathogens, annual, expected, qaly_pi, days, days_unscreened) -> dict[str, np.ndarray]:
    """The outcome measures of one cell from its (pathogen, draw) arrays: chance of each infection in the
    year, expected infections, QALYs per infection, and untreated days per infection with the strategy's
    testing and with none."""
    hpv = np.array([k in HPV_TYPES for k in pathogens])
    apart = np.array([k in COUNTED_APART for k in pathogens])
    curable = np.array([k in CURABLE for k in pathogens])
    with np.errstate(invalid="ignore", divide="ignore"):
        scale = np.where(curable[:, None], days / days_unscreened, 1.0)
    out = {
        "p_any": -np.expm1(np.log1p(-annual).sum(0)),
        "p_any_ex_hpv": -np.expm1(np.log1p(-annual[~hpv]).sum(0)),
        "p_any_ex_hpv_trich": -np.expm1(np.log1p(-annual[~apart]).sum(0)),
        "p_curable": -np.expm1(np.log1p(-annual[curable]).sum(0)),
        "infections": expected.sum(0),
        "qaly": (expected * qaly_pi).sum(0),
        "qaly_duration_scaled": (expected * qaly_pi * scale).sum(0),
        "untreated_days": (expected * days).sum(0),
    }
    for name, group in PATHOGEN_GROUPS.items():
        member = np.array([k in group for k in pathogens])
        out[name] = -np.expm1(np.log1p(-annual[member]).sum(0))
    for i, k in enumerate(pathogens):
        out[f"annual_{k}"] = annual[i]
        out[f"infections_{k}"] = expected[i]
        out[f"qaly_{k}"] = expected[i] * qaly_pi[i]
        if curable[i]:
            out[f"untreated_days_{k}"] = expected[i] * days[i]
    return out


class Run:
    def __init__(self, model: Model, results: dict[Cell, CellResult]):
        self.model, self.results = model, results
        self.pathogens = model.pathogens
        self._index = {}
        for c in results:
            self._index.setdefault((c.profile, c.era, c.strategy, c.pool), c)
            self._index.setdefault((c.profile, c.era, c.strategy, None), c)
        self._metrics_cache: dict = {}

    def cell(self, profile, era, strategy, pool=None) -> Cell:
        try:
            return self._index[(profile, era, strategy, pool)]
        except KeyError:
            raise KeyError((profile, era, strategy, pool)) from None

    def metrics(self, cell: Cell, partners: float, qaly_era: str | None = None) -> dict[str, np.ndarray]:
        """Per-draw outcome arrays for one cell at `partners` new partners per year. `qaly_era`
        re-weights infections with another era's QALYs per infection (for decompositions).
        Results are cached; callers must not modify the returned arrays."""
        key = (cell, float(partners), qaly_era)
        if key not in self._metrics_cache:
            if len(self._metrics_cache) > 256:
                self._metrics_cache.clear()
            self._metrics_cache[key] = self._metrics(cell, partners, qaly_era)
        return self._metrics_cache[key]

    def _metrics(self, cell: Cell, partners: float, qaly_era: str | None) -> dict[str, np.ndarray]:
        r = self.results[cell]
        N = partners
        qaly_pi = r.qaly if qaly_era is None else self.model.qaly_per_infection(qaly_era, r.host)
        # Per-person vaccine protection is all-or-nothing: a share `immune` of vaccinees
        # cannot be infected, the rest face the unvaccinated per-partner risk.
        susceptible = 1 - r.immune
        annual = -np.expm1(N * np.log1p(-r.p_partner)) * susceptible  # (pathogen, draw)
        expected = N * r.p_partner * susceptible
        return outcomes(self.pathogens, annual, expected, qaly_pi, r.days, r.days_unscreened)

    def summary(self, partners=None, metrics=METRICS, quantiles=(0.05, 0.5, 0.95),
                native_only=False) -> pd.DataFrame:
        """One row per cell x partner count (default: the scenario grid in strategies.yaml)."""
        partners = self.model.cfg["scenarios"]["new_partners_per_year"] if partners is None else partners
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

    def pathogen_summary(self, partners=5, stat="mean", native_only=False) -> pd.DataFrame:
        """Long table: one row per cell x pathogen with annual risk, expected infections, QALYs."""
        f = np.mean if stat == "mean" else np.median
        rows = []
        for c in self.results:
            if native_only and not self.model.native(c.strategy, c.era, c.pool):
                continue
            m = self.metrics(c, partners)
            for k in self.pathogens:
                rows.append(dict(c._asdict(), native=self.model.native(c.strategy, c.era, c.pool), pathogen=k,
                                 annual=float(f(m[f"annual_{k}"])),
                                 infections=float(f(m[f"infections_{k}"])),
                                 qaly=float(f(m[f"qaly_{k}"]))))
        return pd.DataFrame(rows)


def _qname(q: float) -> str:
    return "median" if q == 0.5 else f"p{round(q * 100):02d}"
