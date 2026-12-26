"""Network model: STI risk by how many partners you have and who they are.

The prevention strategy model (`model.py`) gives every new partner the survey prevalence
of an average *person*. Partners are not average people: someone with twenty partners a
year is twenty times as likely to be your partner as someone with one, and more likely to
be infected. This module makes partner prevalence depend on the partner.

People are grouped into types: side x activity class x behaviour (see data/network.yaml).

    side       who they are (MSM; women and men, who partner with each other; or WSW)
    class a    new partners per year, population share w_a
    behaviour  screening interval, condoms, doxyPEP

For each curable pathogen and each parameter draw the model solves for the prevalence in
every type that is consistent with that type's own acquisition rate:

    mixing      J = (1 - eps) rho (x) rho' + eps C      rho_a = w_a c_a / sum (share of exposure
                offered by class a, c_a defined below); C pairs like with like (the comonotone coupling, diagonal when
                both sides have the same rho). eps = 0 is proportionate mixing, eps = 1 fully
                assortative. A partner of someone in class a is in a' with probability J[a, a'] / rho_a.
    exposure    c_a = (new partners per year)^gamma: someone with N new partners a year has the
                exposure of N^gamma new partnerships. gamma = 1 would make every partner add
                equal exposure; cohorts and surveys show far less (partner_exposure_elasticity:
                one value for MSM, about 0.3, and one for the other systems, about 0.5).
                c_a is used both for acquiring and for offering partnerships (rho above).
                `NetOptions(caught_once=True)` gives the infections a system lists under `caught_once`
                (HSV-2, HIV, hepatitis B) gamma = 1, since a partner can give you them only once
                (`Equilibrium.st_of`). It was the default from v0.32 to v0.35.
    partnership what one new partnership is depends on what the system's classes count (v0.28,
                `new_partner_encounters` in network.yaml). MSM: one-time partners, so one
                encounter. Heterosexual and WSW (v0.36): the encounters a survey finds for someone
                with N new partners, a mean of (new_partner_encounters_per_year +
                encounters_per_new_partner x N) / N with each, very unequally spread (lognormal,
                new_partner_encounters_log_sd), the smaller of the two people's.
                `NetOptions(budget=False)`: the strategy model's partnership for everyone.
    roles       In those two systems people in the lowest class are settled: most have one
                established partner and no new one, by the survey's definition of the class, so
                such couples are exclusive and can give each other nothing new. Everyone else is
                dating: new partners only. `NetOptions(overlap=True)` adds the established partners
                that some people who are dating also have.
    acquisition lam[t, x] = kappa * (c_a * E_partner type t' [ 1 - prod_j (1 - pi[t', j] * T[x <- j] ) ]
                                     + ongoing[t, x])
                T[x <- j]: probability that a partnership infects your site x given the partner's
                site j is infected, from `Model.partnership_transmission` (same acts, condoms and
                doxyPEP as the strategy model).
                ongoing: where the system lists `ongoing` partnership kinds (MSM: main, casual;
                v0.28), each of the n partners of a kind that class a holds passes on what he
                catches from his own new partners, with probability h D / (1 + h D) (h: the
                partnership's transmission hazard, D: how long his infection lasts). First order:
                what reaches a partner through his other ongoing partners is left out.
                `NetOptions(ongoing=False)`: new partners only.
    prevalence  pi[t, x] = lam D / (1 + lam D), D = expected untreated duration at site x under
                the type's screening (`expected_untreated_days`).
    calibration kappa, a multiplier on the acquisition rate, is set so that population prevalence
                equals that draw's survey prevalence (the `prevalence` rows the strategy model
                uses): one multiplier for every site and sex that has a survey value (v0.19;
                `NetOptions(calibrate="total")` fits a single one per pathogen and system to the
                total, which leaves the split between sites and sexes as a check). kappa = 1 means
                the inputs reproduce the surveys unaided; kappa far from 1 means partner numbers,
                per-partnership transmission or durations are off, or that the infection is
                sustained by something the classes leave out.

Chlamydia and gonorrhea are tracked per anatomic site (sites are independent infections, as
in the strategy model), and so is HPV where the pool has site-specific prevalence (MSM);
the others are one infection per person ("any").

Infections that a course of treatment does not end (v0.19) use the same equations with
three additions:

    duration    D is the time an infection stays counted in prevalence
                (`prevalent_years_per_infection`): clearance for HPV; for HSV-2 and HIV the
                ratio of people living with the infection to new infections a year.
    immunity    a share v of each type is protected by vaccination (HPV vaccine types, HBV):
                pi = (1 - v) lam D / (1 + lam D), and lam is the rate among the unprotected.
    who         only some prevalent infections can reach a new partner. A partner type's
    transmits   prevalence is weighted by `source weights`: people unaware of their infection,
                plus (in the population, where not everyone asks) people who know: HSV-2 and
                HBV by `diagnosed_relative_transmission`, HIV by the share of the diagnosed who
                are not virally suppressed. HIV's undiagnosed fraction is spread across testing
                behaviours in proportion to their time from infection to diagnosis. A person
                who has a sexual-health conversation meets only the unaware (`conversation`).
    imported    where an infection is not sustained by sex within the system (HBV; HIV among
                heterosexual people), prevalence is the survey value in every type and the
                multiplier is the geometric mean of the system's fitted ones.

What is deliberately simple: partnerships are instantaneous here (the agent-based check in
`abm.py` relaxes that); behaviour does not affect whom you meet within an activity class;
there is no age structure; a partnership's condom use is the mean of the two people's.
"""

from __future__ import annotations

import functools
import hashlib
import multiprocessing as mp
import os
import pathlib
import pickle
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from scipy.stats import poisson

from .data import Dataset, _inverse_cdf, _stable_seed
from .model import COUNTED_APART, CURABLE, HPV_TYPES, Model, Options, detection_probability, expected_untreated_days


def _internal(doxypep: bool = False, prep: str = "none") -> str:
    """Name of the internal strategy for a recipient with this doxyPEP and PrEP use (realistic
    condoms, scaled per partnership by the pair rule)."""
    return f"net__condoms{'_doxy' if doxypep else ''}{'' if prep == 'none' else '_' + prep}"


_COND, _COND_DOXY = _internal(False), _internal(True)


@dataclass(frozen=True)
class NetOptions:
    n_draws: int = 4000
    seed: int = 20261124
    assortativity: float | None = None     # fix eps instead of sampling the mixing_assortativity row
    elasticity: float | dict | None = None  # fix gamma instead of sampling partner_exposure_elasticity (1 = exposure proportional to
                                           # partners); a dict fixes it per system ({"het": 0.6}) and samples the rest
    calibrate: bool | str = "targets"      # "targets" (or True): one kappa per surveyed site and sex, so every survey
                                           # prevalence is reproduced; "total": one kappa per pathogen and system, fitted
                                           # to the sum over sites and sexes (the split is then a check); False: kappa = 1
    sorting: float = 0.0                   # share of partnerships formed within one's own behaviour group (PrEP-style
                                           # quarterly care vs everyone else); 0 = behaviour does not affect whom you meet
    survey_elasticity: float = 0.0         # venue surveys over-sample active people: survey prevalence is matched with
                                           # classes weighted by share x (new partners)^this (MSM system only); 0 = everyone equally
    saturation: float | None = None        # alternative exposure curve, tried in v0.22 and left off: N / (N + this) instead of
                                           # N^gamma (proportional for few partners, levelling off beyond this many a year)
    incidence_targets: bool = True         # calibrate syphilis to new infections a year (v0.22); False: to the prevalence derived from them
    local_calibration: bool = True         # compare a cohort that reports its own setting's prevalence with a model calibrated
                                           # to it (v0.22); False: with the survey-calibrated model
    partial_swabs: bool = True             # only a share of people's routine tests sample the sites a system lists under
                                           # partial_swab_sites (v0.23); False: every test covers every site
    # How many encounters a partnership has (December 2026; network appendix §A2). Each system says what its partner
    # counts measure, in network.yaml.
    budget: bool = True                    # encounters with a new partner follow the system's `new_partner_encounters`: a
                                           # number (MSM: one-time partners, one encounter each), or `by_partner_count` (what
                                           # a survey finds for that many new partners, `Structure.encounters`, the smaller of
                                           # the two people's).
                                           # False (the model before v0.28): the acts_per_partnership row for every partnership
    overlap: bool = False                  # established partners held alongside new ones, as the survey finds them, in systems that
                                           # list the kind under `overlap` (heterosexual, WSW; v0.36). False: people are either
                                           # settled or dating
    ongoing: bool = True                   # the system's `ongoing` partnership kinds are held alongside new partners
                                           # (ongoing_partners_<kind>_<class> each, <kind>_partnership_encounters_per_year),
                                           # each partner passing on what they catch from their own new partners.
                                           # False (the model before v0.28): new partners only
    turnover: float | dict | None = None   # rate a year at which people change activity class (v0.29): they are redistributed over
                                           # the classes in proportion to class shares and take their infections with them. None:
                                           # the activity_class_turnover_per_year row, in systems with `class_turnover: true` in
                                           # network.yaml (heterosexual, WSW). A number fixes it in every system, a dict by system
                                           # (systems left out keep their own setting); 0 is the model before v0.29
    caught_once: bool = False              # True: infections a system lists under `caught_once` (heterosexual, WSW: HSV-2, HIV, HBV)
                                           # count distinct partners, gamma = 1, whatever `elasticity` says: one partner can give them
                                           # to you only once. The default from v0.32 to v0.35; with encounters as the survey finds them
                                           # (v0.36) herpes by lifetime partners fits far better on the same curve as the rest
    visit_events: bool = True              # a cohort whose hazard ratio came from a time-to-event analysis of "any STI"
                                           # (`hazard_ratio_counts: visits` in network.yaml: PrEPX) is compared on the chance of a
                                           # visit with one diagnosis or more (v0.29). False: on summed diagnosis rates
    max_iter: int = 3000
    damp_after: int = 2000                 # from this iteration on, each prevalence update is averaged with the last one. A few
                                           # draws far from the calibrated model (γ = 1 with ongoing partners) settle into a
                                           # two-state cycle; averaging ends it and leaves the fixed point where it was
    kappa_step: float = 0.7                # share of each correction applied to a multiplier per iteration (targets mode)
    tol: float = 1e-8
    overrides: dict = field(default_factory=dict)
    model: dict = field(default_factory=dict)   # other choices of the strategy model (model.Options), e.g. {"prep_hbv": False}


@dataclass
class Structure:
    """Who is in a system: sides, classes, behaviours, and how they mix (arrays end in a draw axis)."""
    system: str
    era: str
    sides: list
    partner: dict        # side -> partner side
    classes: list
    behaviours: dict     # side -> [behaviour names with a non-zero share]
    share: dict          # side -> (A, D) class shares
    rate: dict           # side -> (A, D) exposure rate: (new partners per year)^gamma, balanced between sides
    partners: dict       # side -> (A, D) new partners per year as reported (before gamma and balancing)
    gamma: np.ndarray    # (D,) exposure elasticity
    beh: dict            # side -> (A, B, D) behaviour shares within class
    mix: dict            # side -> (A, A', D) P(partner's class | own class)
    joint: np.ndarray    # (A, A', D) share of partnerships between class a of sides[0] and a' of its partner side
    eps: np.ndarray      # (D,)
    half: float | None = None   # NetOptions.saturation
    enc: dict | None = None     # side -> (A, D) median encounters with a new partner, by class
    enc_fixed: float | None = None  # every new partnership has exactly this many encounters
    budget: tuple | None = None     # ((D,) encounters a year with new partners, (D,) extra for each of them)
    enc_sd: np.ndarray | None = None    # (D,) standard deviation of log encounters between new partnerships
    ongoing: dict | None = None     # kind -> side -> (A, D) ongoing partners of that kind per person
    ongoing_rate: dict | None = None    # kind -> (D,) encounters a year in one such partnership
    mix_ongoing: dict | None = None     # kind -> side -> (A, A', D) P(an ongoing partner's class | own class)
    exclusive: dict = field(default_factory=dict)   # kind -> index of the class whose members, as partners of that kind, have no one else
    turnover: np.ndarray | None = None  # (D,) rate a year at which people change activity class; None: they do not

    def mean_encounters(self, partners):
        """Mean encounters in the first year with each new partner of someone who has this many a year:
        (d1 + d2 x partners) / partners. Below one a year, the mean of someone with one: a person who
        meets someone every few years does not have more sex with them for it."""
        d1, d2 = self.budget
        n = np.maximum(partners, 1.0)
        return (d1 + d2 * n) / n

    def encounters(self, partners):
        """The median that goes with `mean_encounters`: partnerships are lognormal with log-sd `enc_sd`,
        so most are brief and a few hold most of the sex."""
        return self.mean_encounters(partners) * np.exp(-self.enc_sd ** 2 / 2)

    def curve(self, partners):
        """Exposure, in standard partnerships a year, of someone with this many new partners a year
        (before balancing between sides): N^gamma, or N / (N + half) with `NetOptions.saturation`."""
        return partners ** self.gamma if self.half is None else partners / (partners + self.half)

    def weight(self, side) -> np.ndarray:
        """(A, B, D) population share of each type within its side."""
        return self.share[side][:, None, :] * self.beh[side]

    def class_of(self, cfg_classes: dict, partners: float) -> int:
        for i, c in enumerate(self.classes):
            upper = cfg_classes[c]["upper"]
            if upper is None or partners <= upper:
                return i
        return len(self.classes) - 1

    def class_weights(self, side, partners: float) -> np.ndarray:
        """(A, D) weights placing someone with `partners` new partners a year between the two
        activity classes whose partner counts bracket theirs (linear in log partners; all the
        weight on the lowest or highest class outside the range). Used for whom they meet, so
        that risk does not jump at a class boundary."""
        logp = np.log(self.partners[side])                                         # (A, D), increasing in a
        A, D = logp.shape
        x = np.log(partners)
        lo = np.clip((logp <= x).sum(0) - 1, 0, A - 2)
        cols = np.arange(D)
        t = np.clip((x - logp[lo, cols]) / (logp[lo + 1, cols] - logp[lo, cols]), 0.0, 1.0)
        w = np.zeros((A, D))
        w[lo, cols], w[lo + 1, cols] = 1 - t, t
        return w


def _tilted(share: np.ndarray, overall: np.ndarray, log_or: np.ndarray) -> np.ndarray:
    """(A, D) per-class probabilities whose population mean is `overall`, with the odds rising
    by exp(log_or) per class step. Solves the intercept by bisection, per draw."""
    A, D = share.shape
    if not np.any(overall > 0):
        return np.zeros((A, D))
    step = np.arange(A)[:, None] * log_or[None, :]
    lo, hi = np.full(D, -40.0), np.full(D, 40.0)
    for _ in range(60):
        mid = (lo + hi) / 2
        mean = (share / (1 + np.exp(-(mid[None, :] + step)))).sum(0)
        too_high = mean > overall
        hi = np.where(too_high, mid, hi)
        lo = np.where(too_high, lo, mid)
    return np.where(overall[None, :] > 0, 1 / (1 + np.exp(-(((lo + hi) / 2)[None, :] + step))), 0.0)


def like_with_like(rho_a: np.ndarray, rho_b: np.ndarray) -> np.ndarray:
    """(A, A', D) the most assortative joint distribution with marginals rho_a and rho_b (classes
    in increasing order): each class is paired with the classes at the same rank."""
    Fa = np.cumsum(rho_a, 0)
    Fb = np.cumsum(rho_b, 0)
    Fa0 = np.concatenate([np.zeros_like(Fa[:1]), Fa[:-1]])
    Fb0 = np.concatenate([np.zeros_like(Fb[:1]), Fb[:-1]])
    return np.clip(np.minimum(Fa[:, None], Fb[None]) - np.maximum(Fa0[:, None], Fb0[None]), 0, None)


class Network:
    """The type-based equilibrium model. `solve(system, era)` returns an `Equilibrium`."""

    def __init__(self, ds: Dataset, options: NetOptions = NetOptions()):
        self.opt = options
        self.net = ds.config["network"]
        extra = {}
        for name, b in self.net["behaviours"].items():
            extra[f"net_{name}"] = self._strategy(b["label"], b["condoms"], b["testing_interval_days"], b["doxypep"], b["prep"])
            extra[_internal(b["doxypep"], b["prep"])] = self._strategy("internal", "realistic", None, b["doxypep"], b["prep"])
        for doxy in (False, True):
            extra.setdefault(_internal(doxy), self._strategy("internal", "realistic", None, doxy))
        self._source = ds       # as given: what another process needs to build the same network (`solve_many`)
        self.ds = ds.with_strategies(extra)
        self._strategies = frozenset(self.ds.config["strategies"])     # before any what-if strategy is added (`PersonRun.add_strategies`)
        self.model = Model(self.ds, Options(n_draws=options.n_draws, seed=options.seed, overrides=options.overrides, **options.model))
        self.g = self.model.draws.get
        self.D = options.n_draws
        self._structures: dict = {}
        self._solutions: dict = {}

    @staticmethod
    def _strategy(label, condoms, interval, doxypep, prep="none") -> dict:
        # vaccines: cohort = the era's coverage x efficacy, as in the strategy model's baseline
        return dict(label=label, native_era=None, condoms={"vaginal": condoms, "anal": condoms, "oral": "none", "barrier": "none"},
                    vaccines="cohort", testing_interval_days=interval, prep=prep, doxypep=doxypep)

    # ------------------------------------------------------------ who is in the system
    def structure(self, system: str, era: str, caught_once: bool = False) -> Structure:
        """Who is in a system and how they mix. `caught_once`: the version for infections a partner can
        give you only once, where exposure is the number of distinct partners (gamma = 1)."""
        key = (system, era, caught_once)
        if key in self._structures:
            return self._structures[key]
        g, D = self.g, self.D
        sysm = self.net["systems"][system]
        sides = list(sysm["sides"])
        classes = list(sysm["classes"])
        partner = {s: sysm["sides"][s]["partner_side"] for s in sides}
        share, rate = {}, {}
        for s in sides:
            pop = sysm["sides"][s]["population"]
            w = np.stack([g(f"activity_share_{c}", population=pop) for c in classes])
            share[s] = w / w.sum(0)
            rate[s] = np.stack([g(f"new_partners_per_year_{c}", population=pop) for c in classes])
        partners = dict(rate)
        # Exposure rises less than proportionally with partner count: someone with N new partners a
        # year has the exposure of N^gamma new partnerships (partner_exposure_elasticity, by population).
        fixed = self.opt.elasticity.get(system) if isinstance(self.opt.elasticity, dict) else self.opt.elasticity
        gamma = g("partner_exposure_elasticity", population=sysm["sides"][sides[0]]["population"]) if fixed is None else np.full(D, float(fixed))
        half = self.opt.saturation
        if caught_once:
            gamma, half = np.ones(D), None
        rate = {s: (rate[s] ** gamma if half is None else rate[s] / (rate[s] + half)) for s in sides}
        if len(sides) == 2:
            # Men report more partners than women. Scale both sides to the geometric mean so that
            # every partnership has one person on each side (equal numbers of men and women).
            a, b = sides
            ta, tb = (share[a] * rate[a]).sum(0), (share[b] * rate[b]).sum(0)
            rate[a], rate[b] = rate[a] * np.sqrt(tb / ta), rate[b] * np.sqrt(ta / tb)
        eps = g("mixing_assortativity") if self.opt.assortativity is None else np.full(D, float(self.opt.assortativity))
        rho = {s: share[s] * rate[s] / (share[s] * rate[s]).sum(0) for s in sides}
        a, b = sides[0], partner[sides[0]]
        joint = (1 - eps) * rho[a][:, None] * rho[b][None] + eps * like_with_like(rho[a], rho[b])     # (A, A', D)
        mix = {a: joint / rho[a][:, None]}
        if b != a:
            mix[b] = np.swapaxes(joint, 0, 1) / rho[b][:, None]
        # Behaviour: screening rises with activity; quarterly screeners are a subset of screeners.
        log_or = np.log(g("screening_class_or"))
        beh, names = {}, {}
        for s in sides:
            pop = sysm["sides"][s]["population"]
            screened = _tilted(share[s], g("screened_share", era=era, population=pop), log_or)
            quarterly = np.minimum(_tilted(share[s], g("quarterly_share", era=era, population=pop), log_or), screened)
            doxy = g("doxypep_share_of_quarterly", era=era) if (era == "2026" and np.any(quarterly > 0)) else np.zeros(D)
            parts = {"unscreened": 1 - screened, "annual": screened - quarterly,
                     "quarterly": quarterly * (1 - doxy), "quarterly_doxy": quarterly * doxy}
            names[s] = [n for n in self.net["behaviours"] if np.any(parts[n] > 0)]
            beh[s] = np.stack([parts[n] for n in names[s]], axis=1)
        st = Structure(system, era, sides, partner, classes, names, share, rate, partners, gamma, beh, mix, joint, eps, half)
        rule = sysm.get("new_partner_encounters")
        if self.opt.budget and rule is not None:
            if rule == "by_partner_count":
                st.budget = (g("new_partner_encounters_per_year"), g("encounters_per_new_partner"))
                st.enc_sd = g("new_partner_encounters_log_sd")
                st.enc = {s: st.encounters(partners[s]) for s in sides}
            else:
                st.enc_fixed = float(rule)
        overlap = sysm.get("overlap", []) if self.opt.overlap else []
        kinds = (sysm.get("ongoing", []) if self.opt.ongoing else []) + overlap
        st.exclusive = {kind: classes.index(sysm["exclusive_class"]) for kind in overlap}
        if kinds:
            # Ongoing partnerships of each kind form between classes in proportion to the number each
            # class holds, with the same like-with-like share as new partnerships.
            st.ongoing, st.ongoing_rate, st.mix_ongoing = {}, {}, {}
            for kind in kinds:
                n = {s: np.stack([g(f"ongoing_partners_{kind}_{c}", population=sysm["sides"][s]["population"]) for c in classes])
                     for s in sides}
                if len(sides) == 2:
                    na, nb = (share[a] * n[a]).sum(0), (share[b] * n[b]).sum(0)
                    n[a], n[b] = n[a] * np.sqrt(nb / na), n[b] * np.sqrt(na / nb)
                ro = {s: share[s] * n[s] / (share[s] * n[s]).sum(0) for s in sides}
                jo = (1 - eps) * ro[a][:, None] * ro[b][None] + eps * like_with_like(ro[a], ro[b])
                st.mix_ongoing[kind] = {a: jo / ro[a][:, None]}
                if b != a:
                    st.mix_ongoing[kind][b] = np.swapaxes(jo, 0, 1) / ro[b][:, None]
                st.ongoing[kind] = n
                st.ongoing_rate[kind] = g(f"{kind}_partnership_encounters_per_year", population=sysm["sides"][sides[0]]["population"])
        fixed = self.opt.turnover.get(system) if isinstance(self.opt.turnover, dict) else self.opt.turnover
        if fixed is not None:
            st.turnover = np.full(D, float(fixed)) if float(fixed) > 0 else None
        elif sysm.get("class_turnover"):
            st.turnover = g("activity_class_turnover_per_year", population=sysm["sides"][sides[0]]["population"])
        self._structures[key] = st
        return st

    # ------------------------------------------------------------ pieces from the strategy model
    def side_cfg(self, system, side) -> dict:
        return self.net["systems"][system]["sides"][side]

    def host(self, system, side) -> str:
        return self.model.cfg["act_profiles"][self.side_cfg(system, side)["profile"]]["host"]

    def by_site(self, k, system) -> bool:
        return k in self.net["systems"][system]["site_pathogens"]

    def imported(self, k, system) -> bool:
        return k in self.net["systems"][system].get("imported", [])

    def caught_once(self, k, system) -> bool:
        return self.opt.caught_once and k in self.net["systems"][system].get("caught_once", [])

    def compartments(self, k, system, side) -> list:
        """Where an infection with `k` can sit in a person on this side: the exposure sites their
        acts touch, or ["any"] for a pathogen tracked as one infection per person."""
        if not self.by_site(k, system):
            return ["any"]
        acts = self.profile_acts(system, side)
        return [site for site, site_acts in self.model.cfg["exposure_sites"].items() if any(a in site_acts for a in acts)]

    def profile_acts(self, system, side) -> list:
        prof = self.model.cfg["act_profiles"][self.side_cfg(system, side)["profile"]]
        main = prof["main"] if isinstance(prof["main"], dict) else {prof["main"]: 1.0}
        return list(main) + [a for grp in prof["groups"].values() for a in grp["acts"]]

    def _site(self, system, side, comp) -> str:
        return self.model.GENITAL_SITE[self.host(system, side)] if comp in ("any", "genital") else comp

    def natural_history(self, k, system, side, comp, era):
        """(duration days, P(symptomatic), days to treatment, test sensitivity) at a compartment."""
        return self.model._natural_history_at(k, era, self.host(system, side), self._site(system, side, comp),
                                              self.net["systems"][system]["sides"][side]["partner_pool"])

    def swab_share(self, system, side, comp, era, behaviour) -> np.ndarray | None:
        """(D,) share of people with `behaviour` whose routine tests sample compartment `comp`, or None
        when every test does (the system lists no `partial_swab_sites`, the site is not one of them,
        or the behaviour has no routine testing)."""
        sysm, b = self.net["systems"][system], self.net["behaviours"][behaviour]
        if not self.opt.partial_swabs or comp not in sysm.get("partial_swab_sites", []) or not b["swabs"]:
            return None
        return self.g(f"swab_share_{b['swabs']}", era=era, population=sysm["sides"][side]["partner_pool"])

    def test_coverage(self, k, system, side, comp, era, behaviour) -> np.ndarray | None:
        """(D,) share of people with `behaviour` whose routine tests can find infection `k` at compartment
        `comp`, or None when all of them do: the share whose tests sample the site (`swab_share`) and, for
        trichomoniasis, the share whose tests look for it at all (`Model.test_share`). Each is a fixed
        trait of the person."""
        if k not in CURABLE:
            return None
        c = self.swab_share(system, side, comp, era, behaviour)
        if self.net["behaviours"][behaviour]["testing_interval_days"] is not None:
            t = self.model.test_share(k, era, self.host(system, side))
            if t is not None:
                c = t if c is None else c * t
        return c

    def behaviour_parts(self, k, system, side, comp, era, behaviour) -> list:
        """A population type with `behaviour`, as seen at compartment `comp`: a list of
        (share (D,), duration in years (D,), P(an infection is diagnosed) (D,)). One part, unless
        only a share c of the type's routine tests can find the infection there (`test_coverage`): then the
        type is c people tested for it on the behaviour's schedule and 1 - c people never tested for it."""
        interval = self.net["behaviours"][behaviour]["testing_interval_days"]
        tested = (self.duration_years(k, system, side, comp, era, interval), self.detection(k, system, side, comp, era, interval))
        c = self.test_coverage(k, system, side, comp, era, behaviour)
        if c is None:
            return [(np.ones(self.D), *tested)]
        return [(c, *tested), (1 - c, self.duration_years(k, system, side, comp, era, None), self.detection(k, system, side, comp, era, None))]

    def duration_years(self, k, system, side, comp, era, interval) -> np.ndarray:
        """(D,) years an infection stays counted in prevalence: untreated duration under the
        testing interval for curable infections; `prevalent_years_per_infection` otherwise."""
        if k in CURABLE:
            return expected_untreated_days(*self.natural_history(k, system, side, comp, era), interval) / 365.0
        if self.imported(k, system):
            return np.full(self.D, np.nan)                  # prevalence is not solved from a duration
        return self.g("prevalent_years_per_infection", k, era)

    def detection(self, k, system, side, comp, era, interval) -> np.ndarray:
        """(D,) P(an acquired infection is diagnosed); 1 for infections a cohort finds by serology or typing."""
        if k not in CURABLE:
            return np.ones(self.D)
        return detection_probability(*self.natural_history(k, system, side, comp, era), interval)

    def test_sensitivity(self, k, system, side, comp, era) -> np.ndarray:
        """(D,) chance that one routine test finds an infection that is there: the assay's sensitivity,
        times the share of routine tests that look for the infection at all (trichomoniasis: `Model.test_share`)."""
        if k not in CURABLE:
            return np.ones(self.D)
        sens, share = self.natural_history(k, system, side, comp, era)[3], self.model.test_share(k, era, self.host(system, side))
        return sens if share is None else sens * share

    def immune_share(self, k, system, side, era, strategy) -> np.ndarray:
        """(D,) share protected by vaccination for a person on `strategy` (a network behaviour's
        strategy gives the era's cohort coverage x efficacy, as the strategy model's baseline does)."""
        return self.model.vaccine_effect(k, era, self.host(system, side), strategy)

    def population_immune_share(self, k, system, side, era) -> np.ndarray:
        """(D,) share of the whole side protected by vaccination. The dataset's coverage rows
        describe a 25-year-old of each era; the population spans `population_ages`, so this is
        the average over its birth cohorts of (coverage x efficacy) in the era each cohort was
        25, interpolated linearly between eras and held at the last era's value for cohorts not
        yet 25. Zero in an era whose own 25-year-olds have none."""
        if k not in self.model.VACCINE_OF:
            return np.zeros(self.D)
        host, strat = self.host(system, side), f"net_{next(iter(self.net['behaviours']))}"
        eras = sorted(self.ds.eras, key=int)
        years = np.array([int(e) for e in eras], float)
        vals = np.stack([self.model.vaccine_effect(k, e, host, strat) for e in eras])              # (E, D)
        if not np.any(vals[eras.index(era)]):
            return np.zeros(self.D)
        young, old = self.net["population_ages"]
        grid = np.linspace(int(era) - (old - 25), int(era) + (25 - young), 69)                    # era in which each cohort is 25
        w = np.stack([np.interp(grid, years, np.eye(len(eras))[i]) for i in range(len(eras))])     # (E, G) interpolation weights
        return (w.mean(1)[:, None] * vals).sum(0)

    def total_prevalence(self, k, era, pop, act="all") -> np.ndarray:
        """(D,) everyone carrying the infection, aware of it or not: what a survey measures. HSV-2
        seroprevalence is corrected for assay error as in the strategy model."""
        g = self.g
        if k in CURABLE or k in HPV_TYPES:
            return self.model.partner_prevalence(k, era, pop, act=act)
        prev = self.model.observed_prevalence(k, era, pop)
        if self.ds.match("serology_specificity", k, era, pop) is None:
            return prev
        fp = 1 - g("serology_specificity", k, era, pop)
        return np.clip((prev - fp) / (g("serology_sensitivity", k, era, pop) - fp), 0, 1)

    def source_weights(self, k, era, pop) -> tuple[np.ndarray, np.ndarray]:
        """((D,) unaware, (D,) aware): how much of a type's prevalence can reach a new partner,
        relative to the transmission `log_escape` gives (which is for an unaware partner).
        Unaware: the undiagnosed share. Aware: counted in the population's transmission only, not
        for someone who has a sexual-health conversation. HIV's unaware share is spread over
        testing behaviours afterwards (`Equilibrium._weights`)."""
        g, one, zero = self.g, np.ones(self.D), np.zeros(self.D)
        if k in CURABLE or k in HPV_TYPES:
            return one, zero                                  # the calibration target is already the undiagnosed prevalence
        total = np.maximum(self.total_prevalence(k, era, pop), 1e-12)
        unaware = np.clip(self.model.partner_prevalence(k, era, pop) / total, 0, 1)
        if k == "hiv":
            aware = (1 - unaware) * g("hiv_diagnosed_unsuppressed_share", k, era) * g("hiv_unsuppressed_relative_transmission", k)
        else:
            aware = (1 - unaware) * g("diagnosed_relative_transmission", k, era, pop) / g("undiagnosed_infectivity_multiplier", k)
        return unaware, aware

    def log_escape(self, k, system, side, era, strategy=_COND, condom_scale=1.0, encounters=None, any_site=False, median=None,
                   log_sd=None, profile=None) -> np.ndarray:
        """(X, J, D) log(1 - T[x <- j]) for a person on `side` using `strategy`, from partners on the
        partner side; x over this side's compartments, j over the partner side's. `any_site`
        gives (1, J, D) instead: T = P(infected at one site or more), which is what a person's
        risk of acquiring the infection needs (site probabilities overlap within a partnership).
        `profile`: one person's own act profile in place of the side's (a man who is only ever
        receptive, say). Sites those acts do not touch, his or the partner's, transmit nothing."""
        sd = self.side_cfg(system, side)
        out = self.model.partnership_transmission(k, era, profile or sd["profile"], sd["partner_pool"], strategy, self.by_site(k, system),
                                                  condom_scale, encounters, median, log_sd)
        xs = ["any"] if any_site else self.compartments(k, system, side)
        js = self.compartments(k, system, sd["partner_side"])
        if set(out) != set(js) and not (profile and set(out) <= set(js)):
            raise LookupError(f"{k}/{system}/{side}: partner sites {sorted(out)} do not match {js}")
        T = np.zeros((len(xs), len(js), self.D))
        for ji, j in enumerate(js):
            if j not in out:
                continue
            risk, by_exposure = out[j]
            for xi, x in enumerate(xs):
                T[xi, ji] = risk if x == "any" else by_exposure.get(x, 0.0)
        return np.log1p(-np.clip(T, 0, 1 - 1e-12))

    def survey_prevalence(self, k, system, era) -> dict:
        """{side: {compartment: (D,) survey prevalence}}: the calibration targets. Site-specific
        where the pool has site-keyed rows (MSM chlamydia, gonorrhea and HPV), else the genital
        site. Curable infections: the undiagnosed prevalence the strategy model uses; chronic
        ones: everyone carrying the infection (`total_prevalence`)."""
        out = {}
        for side in self.net["systems"][system]["sides"]:
            pop = self.side_cfg(system, side)["population"]
            comps = self.compartments(k, system, side)
            # this side's own sites are the source sites of the acts their partners perform
            partner_acts = self.profile_acts(system, self.side_cfg(system, side)["partner_side"])
            sites = self.model.source_sites(k, era, pop, partner_acts) if self.by_site(k, system) else None
            if sites is not None:
                out[side] = {c: sites[c] for c in comps if c in sites}
            else:
                comp = "any" if comps == ["any"] else self._site(system, side, "genital")
                out[side] = {comp: self.total_prevalence(k, era, pop)}
        return out

    def survey_incidence(self, k, system, era) -> dict | None:
        """{side: {"any": (D,) new infections per person a year}} where the data to calibrate to are
        an incidence, not a prevalence: syphilis (v0.22), which has case counts and no prevalence
        survey. None otherwise. Used by `calibrate="targets"`; the single-multiplier mode still uses
        the prevalence that `survey_prevalence` derives from it."""
        if k != "syphilis" or self.imported(k, system):
            return None
        return {side: {"any": self.model.syphilis_incidence(era, self.side_cfg(system, side)["population"])}
                for side in self.net["systems"][system]["sides"]}

    def local_targets(self, cohort: str) -> dict:
        """{(pathogen, site, sex): (D,) prevalence} measured in a cohort's own setting (rows of
        validation_targets.csv with measure `local_prevalence_pct`): PERT draws over the reported
        interval, with their own seeded stream."""
        out = {}
        for t in self.ds.targets:
            if t["cohort"] != cohort or t["measure"] != "local_prevalence_pct":
                continue
            rng = np.random.default_rng([self.opt.seed, _stable_seed("local", cohort, t["pathogen"], t["site"], t["sex"])])
            u = np.clip((rng.permutation(self.D) + rng.random(self.D)) / self.D, 1e-12, 1 - 1e-12)
            row = dict(dist="pert", low=t["low"], mode=t["value"], high=t["high"])
            out[(t["pathogen"], t["site"], t["sex"])] = _inverse_cdf(row, u) / 100.0
        return out

    # ------------------------------------------------------------ solve
    def solve(self, system: str, era: str = "2026", local: str | None = None) -> "Equilibrium":
        """The equilibrium of a system and era. `local` names a validation cohort that reports its
        own setting's prevalence: the infections it reports are then calibrated to those values
        instead of the dataset's survey rows (only those infections are solved)."""
        key = (system, era, local)
        if key not in self._solutions:
            # The dataset rows this solve consults are noted on the solution, so that a process that takes it over
            # (`_adopt`) records them as consulted too, in the same order: the sensitivity analysis lists those rows.
            draws = self.model.draws
            seen, draws.used = draws.used, {}
            try:
                st = self.structure(system, era)
                once = self.structure(system, era, True) if self.opt.caught_once and self.net["systems"][system].get("caught_once") else None
                eq = Equilibrium(self, st, once)
                ks = self.net["systems"][system]["pathogens"]
                if local is not None:
                    eq.local, eq.local_cohort = self.local_targets(local), local
                    ks = [k for k in ks if any(key[0] == k for key in eq.local)]
                for k in sorted(ks, key=lambda k: self.imported(k, system)):      # imported ones borrow the fitted multipliers
                    eq._solving = True
                    try:
                        eq._solve(k)
                    finally:
                        eq._solving, eq._pass = False, {}
                eq._rows = list(draws.used)
            finally:
                for i, x in draws.used.items():
                    seen.setdefault(i, x)
                draws.used = seen
            self._solutions[key] = eq
        return self._solutions[key]

    def cohort_populations(self, cohorts=None) -> list:
        """The populations `Equilibrium.validate` needs for the cohorts named (all of them by default), as
        jobs for `solve_many`: (network, system, era, local), each once."""
        jobs = []
        for name in (self.net["cohorts"] if cohorts is None else cohorts):
            c = self.net["cohorts"][name]
            local = self.opt.local_calibration and any(t["cohort"] == name and t["measure"] == "local_prevalence_pct" for t in self.ds.targets)
            # validate() is asked of the survey-calibrated population, which passes a locally calibrated cohort on
            for job in ((self, c["system"], c["era"], None), (self, c["system"], c["era"], name if local else None)):
                if job not in jobs:
                    jobs.append(job)
        return jobs

    def _adopt(self, eq: "Equilibrium", local: str | None = None) -> "Equilibrium":
        """Take in an equilibrium solved by another process for a network built like this one."""
        eq.network, eq.net = self, self.net
        for i in eq._rows:
            self.model.draws.row(i)
        eq.st = self.structure(eq.system, eq.era)
        if eq.st_once is not None:
            eq.st_once = self.structure(eq.system, eq.era, True)
        self._solutions[(eq.system, eq.era, local)] = eq
        return eq

    def _solve_key(self, system: str, era: str, local: str | None) -> str:
        """Names a solution by everything it depends on: the dataset's contents, the options, the library's
        code and the numerical libraries' versions. Two solves with the same name give the same arrays."""
        if not hasattr(self, "_content_hash"):
            src = self._source
            self._content_hash = hashlib.sha256(pickle.dumps((src.rows, src.config, src.targets, self.opt), protocol=4)).hexdigest()
        text = "|".join([_code_hash(), self._content_hash, system, era, str(local)])
        return hashlib.sha256(text.encode()).hexdigest()[:32]


@functools.lru_cache(maxsize=None)
def _code_hash() -> str:
    import platform, scipy
    h = hashlib.sha256(f"{platform.python_version()} numpy {np.__version__} scipy {scipy.__version__} pandas {pd.__version__}".encode())
    for f in sorted(pathlib.Path(__file__).parent.glob("*.py")):
        h.update(f.name.encode() + b"\0" + f.read_bytes())
    return h.hexdigest()


def _solve_job(ds: Dataset, opt: NetOptions, system: str, era: str, local: str | None, path: str | None = None):
    """One population solved in a worker process. With `path` the result is written there (and the
    path returned), so the parent and other processes read it from disk."""
    eq = Network(ds, opt).solve(system, era, local)
    return _detached(eq) if path is None else _save(eq, path)


def _detached(eq: "Equilibrium") -> "Equilibrium":
    """A shallow copy without its network, which is not sent between processes: the receiving one
    attaches its own (`Network._adopt`)."""
    out = object.__new__(Equilibrium)
    out.__dict__ = {**eq.__dict__, "network": None, "net": None}
    return out


def _save(eq: "Equilibrium", path: str) -> str:
    tmp = f"{path}.{os.getpid()}.tmp"       # written whole, then renamed: a reader never sees part of a file
    with open(tmp, "wb") as f:
        pickle.dump(_detached(eq), f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, path)
    return path


def solve_many(jobs: list, workers: int | None = None, shared: bool = False) -> list:
    """Solve several populations in separate processes and return their equilibria in order.

    `jobs` is a list of (network, system, era) or (network, system, era, local). Each population
    is solved by the same code on the same inputs as `network.solve(system, era, local)` and is
    stored in its network, so later calls to `solve` find it: the arrays are identical to solving
    one after another. SAFER_WORKERS sets the number of processes (1 solves everything in this
    process); the default is half the machine's cores, since each solve holds a few hundred MB.

    `shared=True`: if SAFER_SOLVE_CACHE names a directory, solutions are read from it and written
    to it, named by everything they depend on (`Network._solve_key`), so several programs that
    need the same populations solve them once (`scripts/make_notebooks.py`)."""
    jobs = [tuple(j) + (None,) * (4 - len(j)) for j in jobs]
    cache = os.environ.get("SAFER_SOLVE_CACHE") if shared else None
    todo, paths = [], {}
    for nw, system, era, local in jobs:
        key = (id(nw), system, era, local)
        if (system, era, local) in nw._solutions or key in paths:
            continue
        path = None
        if cache:
            os.makedirs(cache, exist_ok=True)
            path = os.path.join(cache, nw._solve_key(system, era, local) + ".pkl")
            if os.path.exists(path):
                with open(path, "rb") as f:
                    nw._adopt(pickle.load(f), local)
                continue
        paths[key] = path
        todo.append((nw, system, era, local))
    workers = min(len(todo), workers or int(os.environ.get("SAFER_WORKERS", 0)) or max(1, (os.cpu_count() or 2) // 2))
    if workers <= 1:
        for nw, system, era, local in todo:
            eq = nw.solve(system, era, local)
            path = paths[(id(nw), system, era, local)]
            if path:
                _save(eq, path)
    elif todo:
        # the slowest first (most pathogens solved, i.e. not imported), so a long solve is not left to the end
        def weight(job):
            nw, system, era, local = job
            return -sum(not nw.imported(k, system) for k in nw.net["systems"][system]["pathogens"]) * nw.D
        order = sorted(range(len(todo)), key=lambda i: weight(todo[i]))
        with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn")) as ex:
            futures = {i: ex.submit(_solve_job, todo[i][0]._source, todo[i][0].opt, *todo[i][1:], paths[(id(todo[i][0]),) + todo[i][1:]])
                       for i in order}
            for i in range(len(todo)):
                nw, system, era, local = todo[i]
                out = futures[i].result()
                if isinstance(out, str):
                    with open(out, "rb") as f:
                        out = pickle.load(f)
                nw._adopt(out, local)
    return [nw._solutions[(system, era, local)] for nw, system, era, local in jobs]


def _condoms(net, behaviour) -> float:
    return 1.0 if net["behaviours"][behaviour]["condoms"] == "realistic" else 0.0


class Equilibrium:
    """Solved prevalence and acquisition rates for one system and era.

    Per pathogen k and side s: `prev[k][s]` and `lam[k][s]` have shape (A, B, X, D): class,
    behaviour, compartment, draw. `prev` is everyone carrying the infection (what a survey
    counts); `lam` is the acquisition rate of a susceptible, unvaccinated person. `kappa[k]` is
    the calibration multiplier per draw (`kap[k][s]`, (X, D), by compartment: all equal unless
    calibrated to each survey target). `w[k][s]` = (unaware, aware) source weights and
    `immune[k][s]` the share protected by vaccination."""

    def __init__(self, network: Network, st: Structure, st_once: Structure | None = None):
        self.network, self.st, self.st_once = network, st, st_once
        self.system, self.era = st.system, st.era
        self.net = network.net
        self.cfg_classes = self.net["systems"][st.system]["classes"]
        self.prev, self.lam, self.kappa, self.kap, self.comps, self.iterations = {}, {}, {}, {}, {}, {}
        self.w, self.immune, self.undx_years = {}, {}, {}
        self._L, self._dur, self._Q = {}, {}, {}
        self.residual = {}      # pathogen -> last iteration's largest change (solved infections only, not imported ones)
        self.inflow = {}        # pathogen -> side -> (A, B, X, D) acquisition rate from all ongoing partners (NetOptions.ongoing)
        self._cache = {}
        self._pass, self._solving = {}, False   # `_pass_on` tables kept while one pathogen is being solved
        self._rows = []                         # dataset rows consulted while solving (indices, in order)
        self.converged = True
        self.local, self.local_cohort = {}, None      # prevalence measured in a cohort's own setting (Network.solve(local=))

    @property
    def pathogens(self) -> list:
        return list(self.prev)

    def st_of(self, k=None) -> Structure:
        """The structure infection `k` spreads on: exposure, mixing and encounters per partnership differ
        for infections caught at most once per partner (`Network.structure(caught_once=True)`); who is in
        each class does not. No `k`: the one most infections use."""
        return self.st_once if k is not None and self.st_once is not None and self.network.caught_once(k, self.system) else self.st

    # -------------------------------------------------------- pieces of the fixed point
    def _recipient(self, b) -> str:
        """Internal strategy for a person with network behaviour b (their doxyPEP and PrEP)."""
        bh = self.net["behaviours"][b]
        return _internal(bh["doxypep"], bh["prep"])

    def _pair_median(self, side, own, a2, k=None) -> np.ndarray:
        """(D,) median encounters in a new partnership between a person on `side` (`own`:
        ("class", index), or a number of new partners a year) and a partner in class a2: the
        smaller of the two people's (the busier one sets the limit)."""
        st = self.st_of(k)
        mine = st.enc[side][own[1]] if isinstance(own, tuple) else st.encounters(np.asarray(own, float))
        return np.minimum(mine, st.enc[st.partner[side]][a2])

    def _pair_L(self, k, side, b, b2, any_site=False, pair=None) -> np.ndarray:
        """log(1 - T) for a person with behaviour b on `side` and a partner with behaviour b2:
        the partnership's condom use is the mean of the two, doxyPEP and PrEP are the recipient's.
        `pair` = (own class index or partner count, partner's class index) with a sex-act budget."""
        scale = (_condoms(self.net, b) + _condoms(self.net, b2)) / 2
        strat = self._recipient(b)
        key = (k, side, scale, strat, any_site, pair if pair is None or not isinstance(pair[0], np.ndarray) else (pair[0].tobytes(), pair[1]))
        if key not in self._L:
            median = None if pair is None else self._pair_median(side, *pair, k)
            self._L[key] = self.network.log_escape(k, self.system, side, self.era, strat, scale, any_site=any_site, median=median,
                                                   encounters=self.st.enc_fixed, log_sd=self.st.enc_sd)
        return self._L[key]

    def _parts(self, k, side) -> tuple:
        """(share, duration in years, P(diagnosed)), each (P, B, X, D): every behaviour and compartment
        as one or two parts (`Network.behaviour_parts`; a missing second part has share 0)."""
        if (k, side) not in self._dur:
            nw = self.network
            cells = [[nw.behaviour_parts(k, self.system, side, x, self.era, b) for x in self.comps[k][side]]
                     for b in self.st.behaviours[side]]
            zero = np.zeros(nw.D)
            part = lambda p, i: np.stack([np.stack([(c[p][i] if p < len(c) else (zero if i == 0 else c[0][i])) for c in row]) for row in cells])
            n = max(len(c) for row in cells for c in row)
            self._dur[(k, side)] = tuple(np.stack([part(p, i) for p in range(n)]) for i in range(3))
        return self._dur[(k, side)]

    def _durations(self, k, side) -> np.ndarray:
        """(B, X, D) mean years an infection stays in prevalence, by behaviour and compartment."""
        w, dur, _ = self._parts(k, side)
        return (w * dur).sum(0)

    def _part_prevalence(self, k, side, lam) -> np.ndarray:
        """(P, A, B, X, D) prevalence among the unprotected in each part of each type at acquisition
        rates `lam`: lam D / (1 + lam D). Where people change activity class (`Structure.turnover`,
        rate mu), they leave a class at rate mu and arrive carrying the side's mean prevalence
        ybar: (lam D + mu D ybar) / (1 + lam D + mu D), with ybar solved exactly (the expression is
        linear in it). An infection that lasts long compared with 1 / mu is then spread almost
        evenly over the classes."""
        w, dur, _ = self._parts(k, side)
        x = lam[None] * dur[:, None]
        mu = self.st.turnover
        if mu is None:
            return x / (1 + x)
        m = mu * dur[:, None]
        W = w[:, None] * self.st.weight(side)[None, :, :, None, :]                           # (P, A, B, X, D) share of the side
        ybar = (W * x / (1 + x + m)).sum((0, 1, 2)) / (1 - (W * m / (1 + x + m)).sum((0, 1, 2)))   # (X, D)
        return (x + m * ybar) / (1 + x + m)

    def _prevalence(self, k, side, lam) -> np.ndarray:
        """(A, B, X, D) prevalence among the unprotected at acquisition rates `lam`, averaged over
        each type's parts (see `_part_prevalence`)."""
        w = self._parts(k, side)[0]
        return (w[:, None] * self._part_prevalence(k, side, lam)).sum(0)

    def _diagnosis_rate(self, k, side) -> np.ndarray:
        """(A, B, X, D) diagnoses per person a year at each compartment, at the solved rates."""
        w, dur, det = self._parts(k, side)
        y = self._part_prevalence(k, side, self.lam[k][side])
        return (w[:, None] * self.lam[k][side][None] * (1 - y) * det[:, None]).sum(0)

    def _pair_T(self, k, side, b, b2) -> np.ndarray:
        """(X, J, D) transmission over one new partnership; with a sex-act budget (A, A', X, J, D),
        by the two people's classes."""
        key = ("T", k, side, b, b2)
        if key not in self._cache:
            if self.st.enc is None:
                self._cache[key] = -np.expm1(self._pair_L(k, side, b, b2))
            else:
                A = range(len(self.st.classes))
                self._cache[key] = -np.expm1(np.stack([np.stack([self._pair_L(k, side, b, b2, pair=(("class", a), a2)) for a2 in A]) for a in A]))
        return self._cache[key]

    def _pass_on(self, k, side, own, b2, weight2, any_site=False, kind=None, profile=None) -> np.ndarray:
        """(X, J, D) probability that an ongoing partner with behaviour b2 who becomes infected at
        site j passes it to your site x before it stops being transmissible: h D / (1 + h D), with
        h the hazard per year over the encounters of an ongoing partnership and D the time the
        partner's infection can transmit (duration x the share of carriers who can transmit,
        `weight2`). `own`: a network behaviour or a strategy name."""
        st, s2, nw = self.st, self.st.partner[side], self.network
        if own in self.net["behaviours"]:
            scale, strat = (_condoms(self.net, own) + _condoms(self.net, b2)) / 2, self._recipient(own)
        else:
            scale, strat = 1.0, own
        key = ("encounter1", k, side, strat, scale, any_site, kind, profile)
        # The fixed point asks for the same table at every iteration (the weights change only for HIV), so the
        # last one is kept while a pathogen is being solved (`_solve` empties `_pass`). Callers must not change it.
        kept = self._pass.get((key, b2))
        if kept is not None and (kept[0] is weight2 or np.array_equal(kept[0], weight2)):
            return kept[1]
        if key not in self._L:
            self._L[key] = -nw.log_escape(k, self.system, side, self.era, strat, scale, encounters=1, any_site=any_site, profile=profile) \
                * (st.ongoing_rate[kind] if kind is not None else nw.g("ongoing_encounters_per_year"))
        b2i = st.behaviours[s2].index(b2)
        dur = self._durations(k, s2)[b2i] * np.broadcast_to(weight2, (1, len(st.behaviours[s2]), 1, nw.D))[0, b2i]   # (J, D)
        x = self._L[key] * dur[None]
        out = x / (1 + x)
        if self._solving:
            self._pass[(key, b2)] = (weight2, out)
        return out

    def _ongoing_inflow(self, k, side, inc2, weight2, own=None, own_class=None, any_site=False, counts="population",
                        profile=None) -> np.ndarray:
        """Acquisition rate from all of a person's ongoing partners, before the calibration
        multiplier: each partner's new infections a year from their own new partners (`inc2`,
        (A', B', J, D)) times the chance each is passed on, summed over the system's kinds of
        ongoing partnership and the number of each that the person holds. What a partner catches
        from their other ongoing partners is left out: with a multiplier it compounds along chains
        of partners, and without one some survey targets cannot be reached (both were tried).
        (A, B, X, D) for the population's types; for one person (`own`, with `own_class` (A, D)
        weights) (X, D). `counts`: "population" (the numbers held in the person's class), the name
        of a kind (those of that kind only: "casual"), or a number of ongoing partners, split between
        kinds as in the population."""
        st, s2 = self.st_of(k), self.st.partner[side]
        offered, done = {}, {}

        def from_partners(b_own, site_flag, kind):
            # behaviours with the same condom use, doxyPEP and PrEP get the same table: computed once per call
            like = (_condoms(self.net, b_own), self._recipient(b_own)) if b_own in self.net["behaviours"] else b_own
            if (like, site_flag, kind) in done:
                return done[(like, site_flag, kind)]
            if kind not in offered:
                inc = inc2
                if kind in st.exclusive:                                                   # these partners have no one else
                    inc = inc2.copy()
                    inc[st.exclusive[kind]] = 0.0
                offered[kind] = [st.beh[s2][:, b2i][:, None, :] * inc[:, b2i] for b2i in range(len(st.behaviours[s2]))]
            acc = 0.0
            for b2i, b2 in enumerate(st.behaviours[s2]):
                acc = acc + np.einsum("ajd,xjd->axd", offered[kind][b2i],
                                      self._pass_on(k, side, b_own, b2, weight2, site_flag, kind, profile))
            done[(like, site_flag, kind)] = acc
            return acc                                                                     # (A', X, D)

        total = 0.0
        for kind, n in st.ongoing.items():
            if isinstance(counts, str) and counts not in ("population", kind):
                continue
            mix = st.mix_ongoing[kind][side]
            if own is None:
                per = np.stack([np.einsum("aed,exd->axd", mix, from_partners(b, False, kind)) for b in st.behaviours[side]], axis=1)
                total = total + n[side][:, None, None, :] * per
            elif isinstance(counts, str):
                total = total + np.einsum("ad,ad,aed,exd->xd", own_class, n[side], mix, from_partners(own, any_site, kind))
            else:
                held = sum((st.share[side] * m[side]).sum(0) for m in st.ongoing.values())
                split = float(counts) * (st.share[side] * n[side]).sum(0) / held                  # (D,)
                total = total + split * np.einsum("ad,aed,exd->xd", own_class, mix, from_partners(own, any_site, kind))
        return total

    def _in_prep_care(self, b) -> bool:
        return self.net["behaviours"][b]["prep"] != "none"

    def _sorted_weights(self, side, b) -> np.ndarray:
        """(A', B', D) who a person with behaviour b meets in the sorted share of partnerships:
        partner types in the same behaviour group (PrEP-style care or not), in proportion to the
        exposure they offer. Falls back to everyone if the group is empty on the partner side."""
        st, s2 = self.st, self.st.partner[side]
        key = ("sorted", side, self._in_prep_care(b))
        if key not in self._cache:
            offer = (st.share[s2] * st.rate[s2])[:, None, :] * st.beh[s2]                        # (A', B', D)
            same = np.array([self._in_prep_care(b2) == self._in_prep_care(b) for b2 in st.behaviours[s2]], float)[None, :, None]
            grp = offer * same
            tot = grp.sum((0, 1))
            self._cache[key] = np.where(tot > 0, grp / np.maximum(tot, 1e-300), offer / offer.sum((0, 1)))
        return self._cache[key]

    def _partner_exposure(self, k, side, b, src2) -> tuple[np.ndarray, np.ndarray]:
        """For a person with behaviour b: ((A', X, D) probability that one partnership with a
        partner from each class a' infects each of their compartments, averaged over that
        class's behaviours; (X, D) the same for a partner drawn from their own behaviour group).
        With a sex-act budget both gain a leading axis for the person's own class.
        `src2` (A', B', J, D) is the partner side's prevalence that can transmit."""
        st, s2 = self.st_of(k), self.st.partner[side]
        sort = self._sorted_weights(side, b) if self.network.opt.sorting else None
        acc, srt = 0.0, 0.0
        for b2i, b2 in enumerate(st.behaviours[s2]):
            if st.enc is not None:
                # sex-act budget: transmission depends on both classes; (A, A', X, D)
                P = 1 - np.prod(1 - src2[:, b2i][None, :, None] * self._pair_T(k, side, b, b2), axis=3)
                acc = acc + st.beh[s2][:, b2i][None, :, None, :] * P
                if sort is not None:
                    srt = srt + (sort[:, b2i][None, :, None, :] * P).sum(1)                         # (A, X, D)
                continue
            P = 1 - np.prod(1 - src2[:, b2i][:, None] * self._pair_T(k, side, b, b2)[None], axis=2)   # (A', X, D)
            acc = acc + st.beh[s2][:, b2i][:, None, :] * P
            if sort is not None:
                srt = srt + (sort[:, b2i][:, None, :] * P).sum(0)
        return acc, srt

    def _weights(self, k, side, pi) -> tuple[np.ndarray, np.ndarray]:
        """((1|A, 1|B, 1, D) unaware, same shape aware) source weights for the types of `side`,
        given their prevalence `pi`. HIV: the pool's undiagnosed fraction is spread over testing
        behaviours in proportion to their time from infection to diagnosis."""
        nw, st = self.network, self.st
        pop = nw.side_cfg(self.system, side)["population"]
        u, aware = nw.source_weights(k, self.era, pop)
        if k != "hiv":
            return u[None, None, None, :], aware[None, None, None, :]
        g = nw.g
        window = g("hiv_test_window_days", "hiv") / 365.0
        unscreened = g("hiv_years_to_diagnosis_unscreened", "hiv")
        rel = np.stack([unscreened if self.net["behaviours"][b]["testing_interval_days"] is None
                        else self.net["behaviours"][b]["testing_interval_days"] / 730.0 + window for b in st.behaviours[side]])   # (B, D)
        pos = st.weight(side) * pi[:, :, 0, :]                                             # (A, B, D) people with HIV
        mean_rel = (pos * rel[None]).sum((0, 1)) / np.maximum(pos.sum((0, 1)), 1e-300)
        ub = np.clip(u * rel / mean_rel, 0, 1)                                             # (B, D)
        per_aware = aware / np.maximum(1 - u, 1e-12)                                       # weight of one diagnosed person
        # years an infection stays undiagnosed, by behaviour: the undiagnosed share of the years it is counted in prevalence
        self.undx_years[(k, side)] = (ub * g("prevalent_years_per_infection", k, self.era))[None, :, None, :]
        return ub[None, :, None, :], ((1 - ub) * per_aware)[None, :, None, :]

    def _survey_weight(self, k, side) -> np.ndarray:
        """(A, B, D) weights with which a survey samples the types of `side` (sums to 1): their
        population shares, tilted towards active classes for venue-surveyed infections when
        `survey_elasticity` is set."""
        st, opt = self.st, self.network.opt
        w = st.weight(side)
        if opt.survey_elasticity and k in self.net["systems"][self.system].get("venue_surveyed", []):
            w = w * (st.partners[side] ** opt.survey_elasticity)[:, None, :]
            w = w / w.sum((0, 1))
        return w

    def _rates(self, k, side, src2, kap) -> tuple[np.ndarray, np.ndarray]:
        """((A, B, X, D) acquisition rate, (B, A', X, D) per-partnership table) given the partner
        side's transmitting prevalence and the multiplier `kap` (X, D)."""
        st, eta = self.st_of(k), self.network.opt.sorting
        tables = [self._partner_exposure(k, side, b, src2) for b in st.behaviours[side]]
        Q = np.stack([t[0] for t in tables])                                               # (B, A', X, D); budget: (B, A, A', X, D)
        if st.enc is not None:
            mixed = np.einsum("aed,baexd->abxd", st.mix[side], Q)
            if eta:
                mixed = (1 - eta) * mixed + eta * np.stack([t[1] for t in tables], axis=1)
            return kap[None, None] * st.rate[side][:, None, None, :] * mixed, Q
        mixed = np.einsum("aed,bexd->abxd", st.mix[side], Q)
        if eta:
            mixed = (1 - eta) * mixed + eta * np.stack([t[1] for t in tables])[None]
        return kap[None, None] * st.rate[side][:, None, None, :] * mixed, Q

    def _solve(self, k):
        nw, st, opt = self.network, self.st, self.network.opt
        D = nw.D
        mode = {True: "targets", False: None}.get(opt.calibrate, opt.calibrate)
        if mode not in (None, "total", "targets"):
            raise ValueError(f"NetOptions.calibrate: {opt.calibrate!r}")
        self.comps[k] = {s: nw.compartments(k, self.system, s) for s in st.sides}
        target = self._localise(k, nw.survey_prevalence(k, self.system, self.era))
        inc_target = nw.survey_incidence(k, self.system, self.era) if (mode == "targets" and opt.incidence_targets) else None
        t_idx = {s: [self.comps[k][s].index(c) for c in target[s]] for s in st.sides}
        self.immune[k] = imm = {s: nw.population_immune_share(k, self.system, s, self.era) for s in st.sides}
        shape = lambda s: (len(st.classes), len(st.behaviours[s]), len(self.comps[k][s]), D)
        if nw.imported(k, self.system):
            return self._solve_imported(k, target, shape)
        t_sum = np.maximum(sum(sum(target[s].values()) for s in st.sides), 1e-12)
        n_targets = sum(len(v) for v in t_idx.values())
        pi = {s: np.broadcast_to(t_sum / n_targets, shape(s)).copy() for s in st.sides}
        sw = {s: self._survey_weight(k, s) for s in st.sides}
        logk = {s: np.zeros((len(self.comps[k][s]), D)) for s in st.sides}
        # with ongoing partners each side's rate also carries the other side's multiplier: smaller steps
        k_step = opt.kappa_step if st.ongoing is None else min(opt.kappa_step, 0.2)
        lam_new = {s: np.zeros(shape(s)) for s in st.sides}        # rates from new partners (the ongoing-partner term needs the other side's)
        inflow = {s: np.zeros(shape(s)) for s in st.sides}         # rate from all ongoing partners (multiplier included)
        for it in range(opt.max_iter):
            new, lam, Q = {}, {}, {}
            for s in st.sides:
                # Gauss-Seidel: the second side sees the first side's update. Updating both sides
                # at once would oscillate in a two-sided system.
                s2 = st.partner[s]
                pi2 = new.get(s2, pi[s2])
                wu, wa = self._weights(k, s2, pi2)
                lam[s], Q[s] = self._rates(k, s, pi2 * (wu + wa), np.exp(logk[s]))
                if st.ongoing is not None:
                    # Ongoing partners: each passes on what they catch from their own new partners.
                    # The other side's rate from new partners is this iteration's if it is already
                    # computed (Gauss-Seidel), else the last one's. The multiplier applies, as to
                    # new partners, so every target stays reachable.
                    lam_new[s] = lam[s]
                    sus2 = np.maximum((1 - imm[s2]) - pi2, 0.0)                          # share of partners who can be infected
                    inflow[s] = np.exp(logk[s])[None, None] * self._ongoing_inflow(k, s, lam_new[s2] * sus2, wu + wa)
                    lam[s] = lam[s] + inflow[s]
                new[s] = (1 - imm[s]) * self._prevalence(k, s, lam[s])
            if mode == "total":
                # Normalised power iteration: rescale prevalence to the survey total and move kappa
                # by the same factor. At the fixed point the factor is 1 and pi = F(kappa, pi).
                level = sum((sw[s][:, :, None, :] * new[s])[:, :, t_idx[s]].sum((0, 1, 2)) for s in st.sides)
                f = t_sum / np.maximum(level, 1e-300)
                logk = {s: np.clip(logk[s] + np.log(f), -30, 30) for s in st.sides}
                new = {s: np.clip(new[s] * f, 0, 0.999) for s in st.sides}
                step = np.abs(np.log(f)).max()
            elif mode == "targets":
                # The same, one factor per surveyed compartment; compartments with no survey value
                # take the mean log multiplier of those that have one.
                step, fitted, factors = 0.0, [], []
                for s in st.sides:
                    for xi, c in zip(t_idx[s], target[s]):
                        if inc_target is not None:
                            # calibrate to incidence: new infections per person a year, lam x (1 - prevalence)
                            level = (sw[s] * lam[s][:, :, xi] * (1 - new[s][:, :, xi])).sum((0, 1))
                            goal = inc_target[s][c]
                        else:
                            level, goal = (sw[s] * new[s][:, :, xi]).sum((0, 1)), target[s][c]
                        lf = np.log(np.maximum(goal, 1e-12) / np.maximum(level, 1e-300))
                        logk[s][xi] = np.clip(logk[s][xi] + k_step * lf, -30, 30)
                        new[s][:, :, xi] = np.clip(new[s][:, :, xi] * np.exp(lf), 0, 0.999)
                        step = max(step, np.abs(lf).max())
                        fitted.append(logk[s][xi])
                        factors.append(lf)
                mean, mean_lf = np.mean(fitted, axis=0), np.mean(factors, axis=0)
                for s in st.sides:
                    for xi in set(range(len(self.comps[k][s]))) - set(t_idx[s]):
                        logk[s][xi] = mean
                        # Carry the unsurveyed compartments along with the surveyed ones (the factor is 1
                        # at the fixed point). Left alone they lag an iteration behind, and a loop
                        # through them (pharynx to urethra and back) can keep the iteration cycling.
                        new[s][:, :, xi] = np.clip(new[s][:, :, xi] * np.exp(mean_lf), 0, 0.999)
            else:
                step = 0.0
            change = max(step, max(np.abs(new[s] - pi[s]).max() for s in st.sides))
            pi = new if it < opt.damp_after else {s: 0.5 * (new[s] + pi[s]) for s in st.sides}
            if change < opt.tol:
                break
        self.prev[k], self.lam[k], self._Q[k], self.iterations[k] = pi, lam, Q, it + 1
        self.inflow[k] = inflow
        self.kap[k] = {s: np.exp(logk[s]) for s in st.sides}
        fitted = [logk[s][xi] for s in st.sides for xi in t_idx[s]]
        self.kappa[k] = np.exp(np.mean(fitted, axis=0))
        self.w[k] = {s: self._weights(k, s, pi[s]) for s in st.sides}
        self.residual[k] = float(change)
        self.converged = self.converged and change < opt.tol * 100

    def _localise(self, k, target: dict) -> dict:
        """Replace survey targets by the cohort's own where it reports them (`self.local`). A site
        the cohort did not measure is scaled by the geometric mean of local / survey over the
        sites it did measure, for the same infection and side."""
        if not self.local:
            return target
        sex_of = {"f": "women", "m": "men"}
        out = {}
        for s, comps in target.items():
            mine = {site: v for (kk, site, sex), v in self.local.items() if kk == k and sex_of.get(sex, s) == s}
            names = {c: ("genital" if c == self.network._site(self.system, s, "genital") and "genital" in mine else c) for c in comps}
            measured = [c for c in comps if names[c] in mine]
            if not measured:
                out[s] = comps
                continue
            scale = np.exp(np.mean([np.log(mine[names[c]] / np.maximum(comps[c], 1e-12)) for c in measured], axis=0))
            out[s] = {c: (mine[names[c]] if c in measured else np.clip(comps[c] * scale, 0, 1)) for c in comps}
        return out

    def _solve_imported(self, k, target, shape):
        """An infection not sustained within the system: every type has the survey prevalence,
        and acquisition uses the geometric mean of the multipliers fitted for the other infections."""
        nw, st = self.network, self.st
        if any(self.comps[k][s] != ["any"] for s in st.sides):
            raise NotImplementedError(f"{k}: imported infections are one per person")
        fitted = [np.log(v) for j, v in self.kappa.items() if not nw.imported(j, self.system)]
        kappa = np.exp(np.mean(fitted, axis=0)) if (fitted and nw.opt.calibrate) else np.ones(nw.D)
        pi = {s: np.broadcast_to(target[s]["any"], shape(s)).copy() for s in st.sides}
        self.w[k] = {s: self._weights(k, s, pi[s]) for s in st.sides}
        self.kap[k] = {s: kappa[None, :] for s in st.sides}
        lam, Q = {}, {}
        for s in st.sides:
            s2 = st.partner[s]
            lam[s], Q[s] = self._rates(k, s, pi[s2] * (self.w[k][s2][0] + self.w[k][s2][1]), self.kap[k][s])
        self.prev[k], self.lam[k], self.kappa[k], self._Q[k], self.iterations[k] = pi, lam, kappa, Q, 1

    # -------------------------------------------------------- population summaries
    def _comp_index(self, k, side, comp) -> int:
        xs = self.comps[k][side]
        if xs == ["any"]:
            return 0
        return xs.index(self.network._site(self.system, side, comp) if comp == "genital" else comp)

    def class_prevalence(self, k, side, comp=None) -> np.ndarray:
        """(A, D) prevalence by activity class, averaged over behaviours; one compartment, or
        P(infected at any compartment) treating sites as independent."""
        p = (self.st.beh[side][:, :, None, :] * self.prev[k][side]).sum(1)                 # (A, X, D)
        if comp is not None:
            return p[:, self._comp_index(k, side, comp)]
        return 1 - np.prod(1 - p, axis=1)

    def population_prevalence(self, k, side, comp=None, classes=None, surveyed=False) -> np.ndarray:
        """(D,) prevalence over the whole side, or over the listed classes. `surveyed` weights
        classes the way the survey sampled them (`NetOptions.survey_elasticity`)."""
        idx = list(range(len(self.st.classes))) if classes is None else [self.st.classes.index(c) for c in classes]
        w = (self._survey_weight(k, side).sum(1) if surveyed else self.st.share[side])[idx]
        return (w * self.class_prevalence(k, side, comp)[idx]).sum(0) / w.sum(0)

    def population_incidence(self, k, side, comp=None) -> np.ndarray:
        """(D,) new infections per person a year over the whole side at one compartment (default:
        the first), counting the people who can be infected: acquisition rate x (1 - prevalence).
        This is what syphilis is calibrated to (`Network.survey_incidence`)."""
        xi = 0 if comp is None else self._comp_index(k, side, comp)
        return (self._survey_weight(k, side) * self.lam[k][side][:, :, xi] * (1 - self.prev[k][side][:, :, xi])).sum((0, 1))

    def partner_prevalence(self, k, side, comp=None) -> np.ndarray:
        """(A, D) prevalence among the *partners* of people in each class of `side` (drawn in
        proportion to the partnerships they offer, plus like-with-like mixing)."""
        s2 = self.st.partner[side]
        return np.einsum("aed,ed->ad", self.st_of(k).mix[side], self.class_prevalence(k, s2, comp))

    def undiagnosed_fraction(self, k, side) -> np.ndarray:
        """(B, D) share of people carrying `k` who are unaware of it, by behaviour."""
        wu = self.w[k][side][0]
        return np.broadcast_to(wu, (1, len(self.st.behaviours[side]), 1, self.network.D))[0, :, 0]

    # -------------------------------------------------------- one person
    def _strategy_of(self, own) -> str:
        return f"net_{own}" if own in self.net["behaviours"] else own

    def _own(self, k, side, own, any_site=False, partners=None, profile=None):
        """([L (X, J, D) for each partner behaviour], own testing interval). With `any_site`,
        X is one row: infection at one site or more. With a sex-act budget each L is
        (A', X, J, D), by the partner's class, for someone with `partners` new partners a year
        (a number, or ("class", index)). `profile`: the person's own act profile (`Network.log_escape`)."""
        st, s2 = self.st_of(k), self.st.partner[side]
        A = range(len(st.classes))
        if profile is not None and own in self.net["behaviours"]:
            raise ValueError("profile= needs a strategy from strategies.yaml, not a network behaviour")
        if st.enc is not None and partners is None:
            raise ValueError("with a sex-act budget, give the person's number of new partners")
        if own in self.net["behaviours"]:
            if st.enc is None:
                Ls = [self._pair_L(k, side, own, b2, any_site) for b2 in st.behaviours[s2]]
            else:
                Ls = [np.stack([self._pair_L(k, side, own, b2, any_site, pair=(partners, a2)) for a2 in A]) for b2 in st.behaviours[s2]]
            return Ls, self.net["behaviours"][own]["testing_interval_days"]
        interval = self.network.model.cfg["strategies"][own]["testing_interval_days"]
        if st.enc is None:
            key = ("strategy", k, side, own, any_site, profile)
            if key not in self._L:
                self._L[key] = self.network.log_escape(k, self.system, side, self.era, own, any_site=any_site, encounters=st.enc_fixed,
                                                       profile=profile)
            return [self._L[key]] * len(st.behaviours[s2]), interval
        key = ("strategy", k, side, own, any_site, profile, partners.tobytes() if isinstance(partners, np.ndarray) else partners)
        if key not in self._L:
            self._L[key] = np.stack([self.network.log_escape(k, self.system, side, self.era, own, any_site=any_site,
                                                             median=self._pair_median(side, partners, a2, k), log_sd=st.enc_sd,
                                                             profile=profile) for a2 in A])
        return [self._L[key]] * len(st.behaviours[s2]), interval

    def _partner_state(self, k, side, days_since_test=None, conversation=True) -> np.ndarray:
        """(A', B', J, D) the partner side's prevalence that can reach you. `conversation`: you ask,
        so partners who know they carry a lasting infection are left out. `days_since_test`: the
        partner tested negative that many days ago. Curable infections: the test cleared what it
        detected, and prevalence relaxes back to the type's usual level at rate lam + 1/D. HIV:
        only infections acquired since about one window period before the test can be there. HPV,
        HSV-2 and hepatitis B are not part of a routine test, so the date changes nothing."""
        s2 = self.st.partner[side]
        pi = self.prev[k][s2]
        wu, wa = self.w[k][s2]
        usual = pi * (wu if conversation else wu + wa)
        if days_since_test is None:
            return usual
        nw = self.network
        if k in CURABLE:
            sens = np.stack([nw.test_sensitivity(k, self.system, s2, x, self.era) for x in self.comps[k][s2]])    # (J, D)
            dur = self._durations(k, s2)[None]                                                                    # (1, B', J, D)
            rate = self.lam[k][s2] + 1 / dur
            return pi + ((1 - sens[None, None]) * pi - pi) * np.exp(-rate * days_since_test / 365.0)
        if k == "hiv":
            window = nw.g("hiv_test_window_days", "hiv") / 365.0
            return pi * wu * -np.expm1(-(days_since_test / 365.0 + window) / np.maximum(self.undx_years[(k, s2)], 1e-9))
        return pi * wu

    def per_partner(self, k, side, own, own_class=None, partner_class=None, partner_behaviour=None,
                    days_since_test=None, any_site=False, conversation=True, partners=None, profile=None) -> np.ndarray:
        """(X, D) probability that one standard partnership infects each of your compartments
        (before the calibration multiplier and the exposure rate; `person` applies both).
        `any_site`: (1, D), the probability that it infects you at one site or more.

        `own`: a behaviour from network.yaml (the partnership's condom use is then the mean of
        yours and the partner's, as in the population model) or any strategy name (your own
        condom use applies). The partner is drawn from `partner_class` if given, else by the
        mixing of `own_class` (a class name or index, or (A, D) weights over classes as from
        `Structure.class_weights`); their behaviour is `partner_behaviour` if given, else the
        mix in their class. See `_partner_state` for `days_since_test` and `conversation`.
        `profile` (strategy names only): your own act profile from strategies.yaml in place of the
        side's, e.g. `receptive_anal`; partners stay as the population has them."""
        st, s2 = self.st_of(k), self.st.partner[side]
        if st.enc is not None and partners is None:
            # the person's own encounter budget: their class's, when no partner count is given
            if own_class is None or isinstance(own_class, np.ndarray):
                raise ValueError("with a sex-act budget, give partners= (new partners a year)")
            partners = ("class", st.classes.index(own_class) if isinstance(own_class, str) else int(own_class))
        elif st.enc is not None and not isinstance(partners, tuple):
            partners = np.asarray(partners, float) if np.ndim(partners) else float(partners)
        Ls, _ = self._own(k, side, own, any_site, partners, profile)
        src2 = self._partner_state(k, side, days_since_test, conversation)
        b2s = range(len(st.behaviours[s2])) if partner_behaviour is None else [st.behaviours[s2].index(partner_behaviour)]
        T = lambda b2i: -np.expm1(Ls[b2i]) if st.enc is not None else -np.expm1(Ls[b2i])[None]              # (A' | 1, X, J, D)
        Pb = {b2i: 1 - np.prod(1 - src2[:, b2i][:, None] * T(b2i), axis=2) for b2i in b2s}                   # (A', X, D)
        if partner_behaviour is None:
            by_class = sum(st.beh[s2][:, b2i][:, None, :] * Pb[b2i] for b2i in b2s)
        else:
            by_class = Pb[b2s[0]]
        if partner_class is not None:
            return by_class[st.classes.index(partner_class)]
        if own_class is None:
            raise ValueError("give own_class (to draw partners by mixing) or partner_class")
        if isinstance(own_class, np.ndarray):
            P = np.einsum("ad,aed,exd->xd", own_class, st.mix[side], by_class)
        else:
            a = st.classes.index(own_class) if isinstance(own_class, str) else own_class
            P = np.einsum("ed,exd->xd", st.mix[side][a], by_class)
        eta = self.network.opt.sorting
        if eta and partner_behaviour is None and own in self.net["behaviours"]:
            sort = self._sorted_weights(side, own)
            P = (1 - eta) * P + eta * sum((sort[:, b2i][:, None, :] * Pb[b2i]).sum(0) for b2i in b2s)
        return P

    def exposure(self, side, partners: float, k=None) -> np.ndarray:
        """(D,) exposure rate of someone with `partners` new partners a year, in standard
        partnerships a year: partners^gamma, times the side's balancing factor."""
        st = self.st_of(k)
        balance = st.rate[side][0] / st.curve(st.partners[side][0])
        return st.curve(partners) * balance

    def person(self, k, side, partners: float, own, interval="own", test_era=None, ongoing=0.0, **who) -> dict:
        """Someone with `partners` new partners a year who does not have the infection: acquisition
        rate `lam` (X, D) by site, `lam_any` (D,) the rate of acquiring it at one site or more
        (less than the sum over sites, because one partnership can infect several sites at once),
        `immune` the share protected by their vaccination, and for curable infections own
        prevalence `prev`, new infections per year `incidence` = lam (1 - prev) and `diagnosed` =
        incidence x P(diagnosed before clearing) under their testing interval (`interval` overrides
        it, e.g. a cohort's schedule; `test_era` takes the tests' sensitivity from another era, for
        a cohort whose assays were ahead of their time). Whom they meet is interpolated between the
        activity classes that bracket their partner count."""
        nw = self.network
        kinds = {kind for s in self.net["systems"].values() for kind in s.get("ongoing", []) + s.get("overlap", [])}
        if isinstance(ongoing, str) and ongoing not in kinds | {"population"}:
            raise ValueError(f"ongoing={ongoing!r}: give 'population', a number or one of {sorted(kinds)}")
        own_interval = (self.net["behaviours"][own] if own in self.net["behaviours"] else nw.model.cfg["strategies"][own])["testing_interval_days"]
        interval = own_interval if interval == "own" else interval
        who.setdefault("own_class", self.st.class_weights(side, partners))
        if self.st.enc is not None:
            who.setdefault("partners", np.asarray(partners, float) if np.ndim(partners) else float(partners))
        expo, kap = self.exposure(side, partners, k), self.kap[k][side]
        P = self.per_partner(k, side, own, **who)
        lam = expo * kap * P
        tot = P.sum(0)
        k_eff = np.where(tot > 0, (kap * P).sum(0) / np.maximum(tot, 1e-300), kap.mean(0))
        # With one multiplier per site there is no unique any-site rate: use the multiplier averaged
        # over sites by their share of transmission, kept between the largest site rate and their sum.
        lam_any = expo * k_eff * self.per_partner(k, side, own, any_site=True, **who)[0]
        held = self.st.ongoing or {}
        if held and ongoing and (not isinstance(ongoing, str) or ongoing == "population" or ongoing in held) and k in self.inflow:
            # ongoing partners: "population" (as many of each kind as the person's class holds), one kind of
            # them by name ("casual": someone with no main partner) or a number, each passing on what they catch from their own new partners. Not for imported
            # infections, whose level is set by the survey alone.
            s2 = self.st.partner[side]
            wu, wa = self.w[k][s2]
            wt = wu if who.get("conversation", True) else wu + wa
            sus2 = np.maximum((1 - self.immune[k][s2]) - self.prev[k][s2], 0.0)
            inc2 = np.maximum(self.lam[k][s2] - self.inflow[k][s2], 0.0) * sus2          # the partners' infections from new partners
            cw = who["own_class"] if isinstance(who["own_class"], np.ndarray) else np.eye(len(self.st.classes))[
                self.st.classes.index(who["own_class"]) if isinstance(who["own_class"], str) else who["own_class"]][:, None] * np.ones(nw.D)
            lam = lam + kap * self._ongoing_inflow(k, side, inc2, wt, own, cw, counts=ongoing, profile=who.get("profile"))
            lam_any = lam_any + k_eff * self._ongoing_inflow(k, side, inc2, wt, own, cw, any_site=True, counts=ongoing, profile=who.get("profile"))[0]
        lam_any = np.clip(lam_any, lam.max(0), lam.sum(0))
        xs = self.comps[k][side]
        out = dict(lam=lam, lam_any=lam_any, sites=xs,
                   immune=nw.immune_share(k, self.system, side, self.era, self._strategy_of(own)))
        if k in CURABLE:
            dur = np.stack([nw.duration_years(k, self.system, side, x, test_era or self.era, interval) for x in xs])
            det = np.stack([nw.detection(k, self.system, side, x, test_era or self.era, interval) for x in xs])
            prev = lam * dur / (1 + lam * dur)
            out.update(prev=prev, incidence=lam * (1 - prev), diagnosed=lam * (1 - prev) * det)
        else:
            out.update(prev=np.zeros_like(lam), incidence=lam, diagnosed=lam)
        return out

    def annual_risk(self, side, partners: float, own, pathogens=None, **who) -> dict:
        """{pathogen: (D,) probability of acquiring it at least once in a year; "any": any of
        them; "any_ex_hpv": any but HPV; "any_ex_hpv_trich": any but HPV and trichomoniasis; "hpv":
        any HPV; "curable": any of the curable ones; "infections", "infections_ex_hpv",
        "infections_ex_hpv_trich", "infections_curable": expected infections; "qaly": QALYs lost, and
        "qaly_<pathogen>"}. Acquisition only, for someone who does not
        already carry the infection, counted per person: an infection at several sites from one
        partnership is one infection (rate `lam_any`). Vaccination protects a share of people
        entirely (`immune`), as in the strategy model."""
        g, host = self.network.g, self.network.host(self.system, side)
        out = {}
        groups = {"any": lambda k: True, "any_ex_hpv": lambda k: k not in HPV_TYPES, "any_ex_hpv_trich": lambda k: k not in COUNTED_APART,
                  "hpv": lambda k: k in HPV_TYPES, "curable": lambda k: k in CURABLE}
        log_escape = {name: np.zeros(self.network.D) for name in groups}
        count = {name: np.zeros(self.network.D) for name in groups}
        qaly = np.zeros(self.network.D)
        for k in pathogens or self.pathogens:
            p = self.person(k, side, partners, own, **who)
            lam, sus = p["lam_any"], 1 - p["immune"]
            out[k] = sus * -np.expm1(-lam)
            out[f"qaly_{k}"] = sus * lam * g("qaly_loss_per_infection", k, self.era, host=host)
            qaly = qaly + out[f"qaly_{k}"]
            for name, member in groups.items():
                if member(k):
                    log_escape[name] = log_escape[name] + np.log1p(-out[k])
                    count[name] = count[name] + sus * lam
        for name in groups:
            out[name] = -np.expm1(log_escape[name])
        out.update(infections=count["any"], infections_ex_hpv=count["any_ex_hpv"],
                   infections_ex_hpv_trich=count["any_ex_hpv_trich"], infections_curable=count["curable"], qaly=qaly)
        return out

    def _encounter_hazard(self, k, side, own) -> np.ndarray:
        """(B', J, D): rate per year at which an ongoing partner whose site j is infected infects
        you (at any site): encounters a year x per-encounter log-escape. The calibration
        multiplier is not applied (v0.19): it makes up for what the count of new partners leaves
        out, ongoing partners among it, and here the encounters are counted directly."""
        st, s2, nw = self.st, self.st.partner[side], self.network
        r = nw.g("ongoing_encounters_per_year")
        out = []
        for b2 in st.behaviours[s2]:
            if own in self.net["behaviours"]:
                scale, strat = (_condoms(self.net, own) + _condoms(self.net, b2)) / 2, self._recipient(own)
            else:
                scale, strat = 1.0, own
            key = ("encounter", k, side, strat, scale)
            if key not in self._L:
                self._L[key] = -nw.log_escape(k, self.system, side, self.era, strat, scale, encounters=1, any_site=True)[0] * r
            out.append(self._L[key])
        return np.stack(out)

    def ongoing_partner(self, k, side, own, partner_class, partner_behaviour) -> np.ndarray:
        """(D,) probability per year of acquiring `k` from one ongoing partner of this type who
        keeps their usual number of other partners. Curable infections: each new infection they
        pick up (rate lam' (1 - pi') per site) may be passed on before it is treated or clears.
        Lasting infections (HPV, HSV-2, HIV, HBV), first year together: they may already carry
        it without knowing, or acquire it during the year."""
        st, s2 = self.st, self.st.partner[side]
        a2, b2 = st.classes.index(partner_class), st.behaviours[s2].index(partner_behaviour)
        h = self._encounter_hazard(k, side, own)[b2]                              # (J, D)
        prev2, lam2 = self.prev[k][s2][a2, b2], self.lam[k][s2][a2, b2]           # (J, D)
        if k in CURABLE:
            x = h * self._durations(k, s2)[b2]
            return -np.expm1(-(x / (1 + x) * lam2 * (1 - prev2)).sum(0))
        src = self._partner_state(k, side)[a2, b2]
        hs = np.maximum(h, 1e-12)
        during = 1 + np.expm1(-hs) / hs                                           # mean of 1 - exp(-h (1 - s)) over the year
        new = lam2 * np.maximum((1 - self.immune[k][s2]) - prev2, 0.0)          # prevalence is a share of the whole type
        return 1 - np.prod(1 - src * -np.expm1(-h), axis=0) * np.exp(-(new * during).sum(0))

    def closed_group_member(self, k, side, own, partner_class, partner_behaviour, tested=True) -> np.ndarray:
        """(D,) probability of acquiring `k` from one member of a closed group (nobody has outside
        partners): only an infection they brought in can reach you. `tested` = they tested
        negative on entry, so only infections the test missed remain (the routine panel:
        chlamydia, gonorrhea, syphilis and HIV, and trichomoniasis for the share of people whose
        panel includes it; for HPV, HSV-2 and hepatitis B nothing changes). Curable infections:
        ever, before it clears. Lasting ones: in the first year."""
        st, s2, nw = self.st, self.st.partner[side], self.network
        a2, b2 = st.classes.index(partner_class), st.behaviours[s2].index(partner_behaviour)
        h = self._encounter_hazard(k, side, own)[b2]                              # (J, D)
        if k in CURABLE:
            resid = self.prev[k][s2][a2, b2]
            if tested:
                resid = resid * (1 - np.stack([nw.test_sensitivity(k, self.system, s2, x, self.era) for x in self.comps[k][s2]]))
            x = h * self._durations(k, s2)[b2]
            return 1 - np.prod(1 - x / (1 + x) * resid, axis=0)
        resid = self._partner_state(k, side, days_since_test=0 if tested else None)[a2, b2]
        return 1 - np.prod(1 - resid * -np.expm1(-h), axis=0)

    # -------------------------------------------------------- validation against cohorts
    def _band_partners(self, t) -> float:
        """New partners a year of the person who stands for a partner band: its geometric mean (half the
        upper end for a band from 0), or `open_band_factor` x the lower end of an open one, per year of
        the recall period (a lifetime count is spread over the cohort's `years_active`)."""
        lo, hi = float(t["partners_low"]), t["partners_high"]
        rep = lo * self.net["open_band_factor"] if not hi else np.sqrt(lo * float(hi)) if lo else float(hi) / 2
        months = t["recall_months"] or 12 * self.net["cohorts"][t["cohort"]]["years_active"]
        return rep * 12.0 / float(months)

    def reported(self, side, low: int, high: int | None, months: float) -> np.ndarray:
        """(A, D) activity classes of the people on `side` who would report between `low` and `high`
        new partners (`high` None: `low` or more) over `months`: class share x the Poisson chance of
        that count at the class's rate. A count over a short period says little about someone's
        rate: most people with no new partner in three months are not in the lowest class."""
        mean = self.st.partners[side] * months / 12.0
        p = poisson.sf(low - 1, mean) if high is None else poisson.cdf(high, mean) - poisson.cdf(low - 1, mean)
        w = self.st.share[side] * p
        return w / w.sum(0)

    def validate(self, cohort: str) -> pd.DataFrame:
        """Observed vs modelled for one cohort (see data/validation_targets.csv and the cohort's
        entry in network.yaml). Returns one row per target with the model's median and 90%
        interval; the per-draw values are in the `draws` column."""
        nw, st = self.network, self.st
        c = self.net["cohorts"][cohort]
        if (c["system"], c["era"]) != (self.system, self.era):
            raise ValueError(f"cohort {cohort} is {c['system']}/{c['era']}, not {self.system}/{self.era}")
        targets = [t for t in nw.ds.targets if t["cohort"] == cohort]
        has_local = nw.opt.local_calibration and any(t["measure"] == "local_prevalence_pct" for t in targets)
        if self.local_cohort != (cohort if has_local else None):
            # a cohort that reports its own setting's prevalence is compared with a model calibrated to it
            return nw.solve(self.system, self.era, local=cohort if has_local else None).validate(cohort)
        bands = [(self._band_partners(t), float(t["value"]) / 100) for t in targets if t["measure"] == "cohort_share"]

        def diagnosed(k, site, partners, what="diagnosed"):
            """(D,) diagnoses per year at one site, or at any site. Sites infected by the same
            partnership are found at the same visit and count once, so the any-site rate is
            the sum over sites scaled by (rate of infection at any site) / (sum of site rates)."""
            p = self.person(k, c["side"], partners, c["behaviour"], interval=c["testing_interval_days"], conversation=False,
                            test_era=c.get("test_era"), ongoing="population")
            if site != "any":
                return p[what][p["sites"].index(site)]
            return p[what].sum(0) * p["lam_any"] / p["lam"].sum(0)

        def population_diagnosed(k):
            """(D,) share of the whole population diagnosed at least once in a year, each type under
            its own testing: 1 - exp(-diagnoses a year), summed over sites (an infection at two sites
            found at one visit counts twice, so this is slightly high)."""
            share = 0.0
            for s in st.sides:
                rate = self._diagnosis_rate(k, s).sum(2)                                                   # (A, B, D)
                share = share + (st.weight(s) * -np.expm1(-rate)).sum((0, 1)) / len(st.sides)
            return share

        rows = []
        for t in targets:
            if t["measure"] == "cohort_share":
                continue
            band = t["partners_low"] != ""
            n = self._band_partners(t) if band else None
            ks = t["pathogen"].split(";")
            draws = None
            if t["measure"] == "prevalence_pct":
                lo, hi = float(t["partners_low"]), float(t["partners_high"] or np.inf)
                cls = [cl for cl, spec in self.cfg_classes.items()
                       if (spec["past_year"][1] or np.inf) >= lo and spec["past_year"][0] <= hi]
                sides = {"f": ["women"], "m": ["men"], "both": ["women", "men"]}[t["sex"]]
                any_of = lambda s: 1 - np.prod([1 - self.population_prevalence(k, s, "genital", cls) for k in ks], axis=0)
                draws = 100 * np.mean([any_of(s) for s in sides], axis=0)
            elif t["measure"] == "lifetime_prevalence_pct":
                # serology by lifetime partners, for a lifelong infection: someone who has had this many partners, evenly over
                # the years since they became sexually active, at today's prevalence among partners and with no status conversation
                side, yrs = {"f": "women", "m": "men"}[t["sex"]], c["years_active"]
                p = self.person(ks[0], side, n, "unscreened", conversation=False, ongoing="population")
                draws = 100 * (1 - p["immune"]) * -np.expm1(-yrs * p["lam_any"])
            elif t["measure"] == "incidence_per_100py":
                if band:
                    draws = 100 * diagnosed(ks[0], t["site"], n)
                elif bands:
                    draws = 100 * sum(w * diagnosed(ks[0], t["site"], nb) for nb, w in bands)
            elif t["measure"] == "infections_per_100py":
                # every infection counted (frequent swabs tested afterwards), not only the diagnosed ones
                draws = 100 * sum(w * diagnosed(ks[0], t["site"], nb, "incidence") for nb, w in bands)
            elif t["measure"] == "diagnosed_past_year_pct":
                draws = 100 * population_diagnosed(ks[0])
            elif t["measure"] == "enrolment_prevalence_pct":
                # prevalence the cohort's members would have under the cohort's own testing schedule; they were
                # tested less often before enrolling, so the observed figure should be above this
                draws = 100 * sum(w * self.person(ks[0], c["side"], nb, c["behaviour"], interval=c["testing_interval_days"],
                                                  conversation=False, ongoing="population")["prev"][self.comps[ks[0]][c["side"]].index(t["site"])] for nb, w in bands)
            elif t["measure"] == "tested_prevalence_ratio":
                # prevalence among people with routine testing / among people without, as a survey samples them
                s = st.sides[0]
                w, x = self._survey_weight(ks[0], s), self._comp_index(ks[0], s, t["site"])
                routine = np.array([self.net["behaviours"][b]["testing_interval_days"] is not None for b in st.behaviours[s]])
                mean = lambda m: (w[:, m] * self.prev[ks[0]][s][:, m, x]).sum((0, 1)) / w[:, m].sum((0, 1))
                draws = mean(routine) / mean(~routine)
            elif t["measure"] == "population_infections_per_100py":
                # new infections per 100 people a year over a whole side (a national estimate, not a cohort)
                draws = 100 * self.population_incidence(ks[0], {"f": "women", "m": "men"}[t["sex"]], t["site"])
            elif t["measure"] == "local_prevalence_pct":
                sides = {"f": ["women"], "m": ["men"]}.get(t["sex"], list(st.sides))
                draws = 100 * np.mean([self.population_prevalence(ks[0], s, t["site"], surveyed=True) for s in sides], axis=0)
            elif t["measure"] == "quarterly_share":
                draws = 100 * sum(w * -np.expm1(-diagnosed(ks[0], "any", nb) / 4) for nb, w in bands)
            elif t["measure"] == "incidence_ratio":
                # New infections among people who report this many new partners over the recall period / among
                # those who report the cohort's reference count (none). Each group is a mix of the model's
                # activity classes (`reported`), every class at its own rate of new partners.
                side, x = c["side"], self._comp_index(ks[0], c["side"], t["site"])
                by_class = np.stack([self.person(ks[0], side, st.partners[side][a], c["behaviour"], interval=c.get("testing_interval_days"),
                                                 conversation=False, ongoing="population")["incidence"][x] for a in range(len(st.classes))])   # (A, D)
                months = float(t["recall_months"])
                group = lambda lo, hi: (by_class * self.reported(side, int(lo), int(hi) if hi not in ("", None) else None, months)).sum(0)
                ref_band = c["ratio_reference"]
                draws = group(t["partners_low"], t["partners_high"]) / group(*(ref_band[ks[0]] if isinstance(ref_band, dict) else ref_band))
            elif t["measure"] == "hazard_ratio":
                total = lambda m: sum(diagnosed(k, "any", m) for k in ks)
                if nw.opt.visit_events and c.get("hazard_ratio_counts") == "visits":
                    # one event per visit with a diagnosis or more, however many infections were found
                    visits = 365.0 / c["testing_interval_days"]
                    event = lambda m: -np.expm1(-total(m) / visits)
                    draws = event(n) / event(bands[0][0])
                else:
                    draws = total(n) / total(bands[0][0])
            num = lambda x: float(x) if x != "" else np.nan
            rows.append(dict(
                cohort=cohort, measure=t["measure"], pathogen="+".join(ks), site=t["site"], sex=t["sex"],
                band=(f"{t['partners_low']}–{t['partners_high']}" if t["partners_high"] else f"{t['partners_low']}+") if band else "all",
                partners_per_year=n if (band and t["measure"] not in ("prevalence_pct", "incidence_ratio")) else np.nan,
                observed=num(t["value"]), obs_low=num(t["low"]), obs_high=num(t["high"]),
                model=np.nan if draws is None else float(np.median(draws)),
                model_p05=np.nan if draws is None else float(np.quantile(draws, 0.05)),
                model_p95=np.nan if draws is None else float(np.quantile(draws, 0.95)), draws=draws))
        # Prevalence surveys by number of partners: the level depends on the setting's overall prevalence (for a
        # lifetime count, also on the years it is spread over), so the test is the ratio of each partner band to
        # the lowest one, or to the cohort's `prevalence_reference` band.
        ratio_of = {"prevalence_pct": "prevalence_ratio", "lifetime_prevalence_pct": "lifetime_prevalence_ratio"}
        ref = {}
        for r in rows:
            if r["measure"] in ratio_of and (r["band"] == c["prevalence_reference"] if "prevalence_reference" in c else (r["pathogen"], r["sex"]) not in ref):
                ref[(r["pathogen"], r["sex"])] = r
        for r in list(rows):
            if r["measure"] not in ratio_of or r is ref[(r["pathogen"], r["sex"])]:
                continue
            r0 = ref[(r["pathogen"], r["sex"])]
            se = np.hypot(*[(np.log(x["obs_high"]) - np.log(x["obs_low"])) / 3.92 for x in (r, r0)])
            obs, d = r["observed"] / r0["observed"], r["draws"] / r0["draws"]
            rows.append(dict(r, measure=ratio_of[r["measure"]], band=f"{r['band']} vs {r0['band']}", observed=obs, obs_low=obs * np.exp(-1.96 * se),
                             obs_high=obs * np.exp(1.96 * se), model=float(np.median(d)), model_p05=float(np.quantile(d, 0.05)),
                             model_p95=float(np.quantile(d, 0.95)), draws=d))
        return pd.DataFrame(rows)


def gradient_weights(table: pd.DataFrame) -> tuple[np.ndarray, float]:
    """Importance weights over draws from a cohort's hazard-ratio targets, and the effective
    sample size. Each observed log hazard ratio is taken as normal around the model's, with the
    standard error implied by its 95% interval."""
    hr = table[(table.measure == "hazard_ratio") & table.obs_low.notna()]
    logw = 0.0
    for _, r in hr.iterrows():
        se = (np.log(r.obs_high) - np.log(r.obs_low)) / (2 * 1.96)
        logw = logw - 0.5 * ((np.log(r.observed) - np.log(r.draws)) / se) ** 2
    w = np.exp(logw - np.max(logw))
    w = w / w.sum()
    return w, float(1 / (w ** 2).sum())
