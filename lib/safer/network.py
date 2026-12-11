"""Network model: STI risk by how many partners you have and who they are.

The prevention strategy model (`model.py`) gives every new partner the survey prevalence
of an average *person*. Partners are not average people: someone with twenty partners a
year is twenty times as likely to be your partner as someone with one, and more likely to
be infected. This module makes partner prevalence depend on the partner.

People are grouped into types: side x activity class x behaviour (see data/network.yaml).

    side       who they are (MSM; or women and men, who partner with each other)
    class a    new partners per year, population share w_a
    behaviour  screening interval, condoms, doxyPEP

For each curable pathogen and each parameter draw the model solves for the prevalence in
every type that is consistent with that type's own acquisition rate:

    mixing      J = (1 - eps) rho (x) rho' + eps C      rho_a = w_a c_a / sum (share of exposure
                offered by class a, c_a defined below); C pairs like with like (the comonotone coupling, diagonal when
                both sides have the same rho). eps = 0 is proportionate mixing, eps = 1 fully
                assortative. A partner of someone in class a is in a' with probability J[a, a'] / rho_a.
    exposure    c_a = (new partners per year)^gamma: someone with N new partners a year has the
                exposure of N^gamma standard partnerships. gamma = 1 would make every partner add
                equal exposure; cohorts show far less (partner_exposure_elasticity, about 0.28).
                c_a is used both for acquiring and for offering partnerships (rho above).
    acquisition lam[t, x] = kappa * c_a * E_partner type t' [ 1 - prod_j (1 - pi[t', j] * T[x <- j] ) ]
                T[x <- j]: probability that a partnership infects your site x given the partner's
                site j is infected, from `Model.partnership_transmission` (same acts, encounter
                counts, condoms and doxyPEP as the strategy model).
    prevalence  pi[t, x] = lam D / (1 + lam D), D = expected untreated duration at site x under
                the type's screening (`expected_untreated_days`).
    calibration kappa, one multiplier on the acquisition rate per pathogen and system, is set so that
                population prevalence equals that draw's survey prevalence (the `prevalence` rows the
                strategy model uses). kappa = 1 means the inputs reproduce the surveys unaided;
                kappa far from 1 means partner numbers, per-partnership transmission or durations
                are off, or that the infection is sustained by something the classes leave out.

Chlamydia and gonorrhea are tracked per anatomic site (sites are independent infections, as
in the strategy model); syphilis and trichomoniasis are one infection per person ("any").

What is deliberately simple: partnerships are instantaneous here (the agent-based check in
`abm.py` relaxes that); behaviour does not affect whom you meet within an activity class;
there is no age structure; a partnership's condom use is the mean of the two people's.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .data import Dataset
from .model import Model, Options, detection_probability, expected_untreated_days

_COND, _COND_DOXY = "net__condoms", "net__condoms_doxy"     # internal strategies: realistic condoms, without / with doxyPEP


@dataclass(frozen=True)
class NetOptions:
    n_draws: int = 4000
    seed: int = 20261124
    assortativity: float | None = None     # fix eps instead of sampling the mixing_assortativity row
    elasticity: float | None = None        # fix gamma instead of sampling partner_exposure_elasticity (1 = exposure proportional to partners)
    calibrate: bool = True                 # fit kappa to survey prevalence; False keeps kappa = 1
    max_iter: int = 3000
    tol: float = 1e-8
    overrides: dict = field(default_factory=dict)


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
            extra[f"net_{name}"] = self._strategy(b["label"], b["condoms"], b["testing_interval_days"], b["doxypep"])
        extra[_COND] = self._strategy("internal", "realistic", None, False)
        extra[_COND_DOXY] = self._strategy("internal", "realistic", None, True)
        self.ds = ds.with_strategies(extra)
        self.model = Model(self.ds, Options(n_draws=options.n_draws, seed=options.seed, overrides=options.overrides))
        self.g = self.model.draws.get
        self.D = options.n_draws
        self._structures: dict = {}
        self._solutions: dict = {}

    @staticmethod
    def _strategy(label, condoms, interval, doxypep) -> dict:
        return dict(label=label, native_era=None, condoms={"vaginal": condoms, "anal": condoms, "oral": "none"},
                    vaccines=[], testing_interval_days=interval, prep="none", doxypep=doxypep)

    # ------------------------------------------------------------ who is in the system
    def structure(self, system: str, era: str) -> Structure:
        key = (system, era)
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
        # year has the exposure of N^gamma standard partnerships (see partner_exposure_elasticity).
        gamma = g("partner_exposure_elasticity") if self.opt.elasticity is None else np.full(D, float(self.opt.elasticity))
        rate = {s: rate[s] ** gamma for s in sides}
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
        st = Structure(system, era, sides, partner, classes, names, share, rate, partners, gamma, beh, mix, joint, eps)
        self._structures[key] = st
        return st

    # ------------------------------------------------------------ pieces from the strategy model
    def side_cfg(self, system, side) -> dict:
        return self.net["systems"][system]["sides"][side]

    def host(self, system, side) -> str:
        return self.model.cfg["act_profiles"][self.side_cfg(system, side)["profile"]]["host"]

    def by_site(self, k) -> bool:
        return k in self.net["site_pathogens"]

    def compartments(self, k, system, side) -> list:
        """Where an infection with `k` can sit in a person on this side: the exposure sites their
        acts touch, or ["any"] for a pathogen tracked as one infection per person."""
        if not self.by_site(k):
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
        return self.model._natural_history_at(k, era, self.host(system, side), self._site(system, side, comp))

    def duration_years(self, k, system, side, comp, era, interval) -> np.ndarray:
        return expected_untreated_days(*self.natural_history(k, system, side, comp, era), interval) / 365.0

    def detection(self, k, system, side, comp, era, interval) -> np.ndarray:
        return detection_probability(*self.natural_history(k, system, side, comp, era), interval)

    def log_escape(self, k, system, side, era, strategy=_COND, condom_scale=1.0, encounters=None, any_site=False) -> np.ndarray:
        """(X, J, D) log(1 - T[x <- j]) for a person on `side` using `strategy`, from partners on the
        partner side; x over this side's compartments, j over the partner side's. `any_site`
        gives (1, J, D) instead: T = P(infected at one site or more), which is what a person's
        risk of acquiring the infection needs (site probabilities overlap within a partnership)."""
        sd = self.side_cfg(system, side)
        out = self.model.partnership_transmission(k, era, sd["profile"], sd["partner_pool"], strategy, self.by_site(k),
                                                  condom_scale, encounters)
        xs = ["any"] if any_site else self.compartments(k, system, side)
        js = self.compartments(k, system, sd["partner_side"])
        if set(out) != set(js):
            raise LookupError(f"{k}/{system}/{side}: partner sites {sorted(out)} do not match {js}")
        T = np.zeros((len(xs), len(js), self.D))
        for ji, j in enumerate(js):
            risk, by_exposure = out[j]
            for xi, x in enumerate(xs):
                T[xi, ji] = risk if x == "any" else by_exposure.get(x, 0.0)
        return np.log1p(-np.clip(T, 0, 1 - 1e-12))

    def survey_prevalence(self, k, system, era) -> dict:
        """{side: {compartment: (D,) survey prevalence}}: the calibration targets. Site-specific
        where the pool has site-keyed rows (MSM chlamydia and gonorrhea), else the genital site."""
        out = {}
        for side in self.net["systems"][system]["sides"]:
            pop = self.side_cfg(system, side)["population"]
            comps = self.compartments(k, system, side)
            # this side's own sites are the source sites of the acts their partners perform
            partner_acts = self.profile_acts(system, self.side_cfg(system, side)["partner_side"])
            sites = self.model.source_sites(k, era, pop, partner_acts) if self.by_site(k) else None
            if sites is not None:
                out[side] = {c: sites[c] for c in comps if c in sites}
            else:
                comp = "any" if comps == ["any"] else self._site(system, side, "genital")
                out[side] = {comp: self.model.partner_prevalence(k, era, pop)}
        return out

    # ------------------------------------------------------------ solve
    def solve(self, system: str, era: str = "2026") -> "Equilibrium":
        key = (system, era)
        if key not in self._solutions:
            st = self.structure(system, era)
            eq = Equilibrium(self, st)
            for k in self.net["systems"][system]["pathogens"]:
                eq._solve(k)
            self._solutions[key] = eq
        return self._solutions[key]


def _condoms(net, behaviour) -> float:
    return 1.0 if net["behaviours"][behaviour]["condoms"] == "realistic" else 0.0


class Equilibrium:
    """Solved prevalence and acquisition rates for one system and era.

    Per pathogen k and side s: `prev[k][s]` and `lam[k][s]` have shape (A, B, X, D): class,
    behaviour, compartment, draw. `kappa[k]` is the calibration multiplier per draw."""

    def __init__(self, network: Network, st: Structure):
        self.network, self.st = network, st
        self.system, self.era = st.system, st.era
        self.net = network.net
        self.cfg_classes = self.net["systems"][st.system]["classes"]
        self.prev, self.lam, self.kappa, self.comps, self.iterations = {}, {}, {}, {}, {}
        self._L, self._dur, self._Q = {}, {}, {}
        self._cache = {}

    @property
    def pathogens(self) -> list:
        return list(self.prev)

    # -------------------------------------------------------- the fixed point
    def _pair_L(self, k, side, b, b2, any_site=False) -> np.ndarray:
        """log(1 - T) for a person with behaviour b on `side` and a partner with behaviour b2:
        the partnership's condom use is the mean of the two, doxyPEP is the recipient's."""
        scale = (_condoms(self.net, b) + _condoms(self.net, b2)) / 2
        doxy = self.net["behaviours"][b]["doxypep"]
        key = (k, side, scale, doxy, any_site)
        if key not in self._L:
            self._L[key] = self.network.log_escape(k, self.system, side, self.era, _COND_DOXY if doxy else _COND, scale,
                                                   any_site=any_site)
        return self._L[key]

    def _durations(self, k, side) -> np.ndarray:
        """(B, X, D) expected untreated years by behaviour and compartment."""
        if (k, side) not in self._dur:
            nw = self.network
            self._dur[(k, side)] = np.stack([
                np.stack([nw.duration_years(k, self.system, side, x, self.era, self.net["behaviours"][b]["testing_interval_days"])
                          for x in self.comps[k][side]]) for b in self.st.behaviours[side]])
        return self._dur[(k, side)]

    def _pair_T(self, k, side, b, b2) -> np.ndarray:
        key = ("T", k, side, b, b2)
        if key not in self._cache:
            self._cache[key] = -np.expm1(self._pair_L(k, side, b, b2))
        return self._cache[key]

    def _partner_exposure(self, k, side, b, pi2) -> np.ndarray:
        """(A', X, D): for a person with behaviour b, the probability that one partnership with a
        partner from each class a' infects each of their compartments, averaged over that class's
        behaviours. `pi2` (A', B', J, D) is the partner side's prevalence."""
        st, s2 = self.st, self.st.partner[side]
        acc = 0.0
        for b2i, b2 in enumerate(st.behaviours[s2]):
            P = 1 - np.prod(1 - pi2[:, b2i][:, None] * self._pair_T(k, side, b, b2)[None], axis=2)   # (A', X, D)
            acc = acc + st.beh[s2][:, b2i][:, None, :] * P
        return acc

    def _solve(self, k):
        nw, st, opt = self.network, self.st, self.network.opt
        D = nw.D
        self.comps[k] = {s: nw.compartments(k, self.system, s) for s in st.sides}
        target = nw.survey_prevalence(k, self.system, self.era)
        t_idx = {s: [self.comps[k][s].index(c) for c in target[s]] for s in st.sides}
        t_sum = np.maximum(sum(sum(target[s].values()) for s in st.sides), 1e-12)
        n_targets = sum(len(v) for v in t_idx.values())
        pi = {s: np.broadcast_to(t_sum / n_targets, (len(st.classes), len(st.behaviours[s]), len(self.comps[k][s]), D)).copy()
              for s in st.sides}
        dur = {s: self._durations(k, s) for s in st.sides}
        logk = np.zeros(D)
        for it in range(opt.max_iter):
            kap = np.exp(logk)
            new, lam, Q = {}, {}, {}
            for s in st.sides:
                # Gauss-Seidel: the second side sees the first side's update. Updating both sides
                # at once would oscillate in a two-sided system.
                pi2 = new.get(st.partner[s], pi[st.partner[s]])
                Q[s] = np.stack([self._partner_exposure(k, s, b, pi2) for b in st.behaviours[s]])   # (B, A', X, D)
                lam[s] = kap * st.rate[s][:, None, None, :] * np.einsum("aed,bexd->abxd", st.mix[s], Q[s])
                new[s] = lam[s] * dur[s][None] / (1 + lam[s] * dur[s][None])
            if opt.calibrate:
                # Normalised power iteration: rescale prevalence to the survey total and move kappa
                # by the same factor. At the fixed point the factor is 1 and pi = F(kappa, pi).
                level = sum((st.weight(s)[:, :, None, :] * new[s])[:, :, t_idx[s]].sum((0, 1, 2)) for s in st.sides)
                f = t_sum / np.maximum(level, 1e-300)
                logk = np.clip(logk + np.log(f), -30, 30)
                new = {s: np.clip(new[s] * f, 0, 0.999) for s in st.sides}
                change = max(np.abs(np.log(f)).max(), max(np.abs(new[s] - pi[s]).max() for s in st.sides))
            else:
                change = max(np.abs(new[s] - pi[s]).max() for s in st.sides)
            pi = new
            if change < opt.tol:
                break
        self.prev[k], self.lam[k], self.kappa[k], self._Q[k], self.iterations[k] = pi, lam, np.exp(logk), Q, it + 1
        self.converged = getattr(self, "converged", True) and change < opt.tol * 100

    # -------------------------------------------------------- population summaries
    def class_prevalence(self, k, side, comp=None) -> np.ndarray:
        """(A, D) prevalence by activity class, averaged over behaviours; one compartment, or
        P(infected at any compartment) treating sites as independent."""
        p = (self.st.beh[side][:, :, None, :] * self.prev[k][side]).sum(1)                 # (A, X, D)
        if comp is not None:
            return p[:, self.comps[k][side].index(self.network._site(self.system, side, comp) if comp == "genital" else comp)]
        return 1 - np.prod(1 - p, axis=1)

    def population_prevalence(self, k, side, comp=None, classes=None) -> np.ndarray:
        """(D,) prevalence over the whole side, or over the listed classes."""
        idx = list(range(len(self.st.classes))) if classes is None else [self.st.classes.index(c) for c in classes]
        w = self.st.share[side][idx]
        return (w * self.class_prevalence(k, side, comp)[idx]).sum(0) / w.sum(0)

    def partner_prevalence(self, k, side, comp=None) -> np.ndarray:
        """(A, D) prevalence among the *partners* of people in each class of `side` (drawn in
        proportion to the partnerships they offer, plus like-with-like mixing)."""
        s2 = self.st.partner[side]
        return np.einsum("aed,ed->ad", self.st.mix[side], self.class_prevalence(k, s2, comp))

    # -------------------------------------------------------- one person
    def _own(self, k, side, own, any_site=False):
        """([L (X, J, D) for each partner behaviour], own testing interval). With `any_site`,
        X is one row: infection at one site or more."""
        st, s2 = self.st, self.st.partner[side]
        if own in self.net["behaviours"]:
            Ls = [self._pair_L(k, side, own, b2, any_site) for b2 in st.behaviours[s2]]
            return Ls, self.net["behaviours"][own]["testing_interval_days"]
        key = ("strategy", k, side, own, any_site)
        if key not in self._L:
            self._L[key] = self.network.log_escape(k, self.system, side, self.era, own, any_site=any_site)
        return [self._L[key]] * len(st.behaviours[s2]), self.network.model.cfg["strategies"][own]["testing_interval_days"]

    def _partner_state(self, k, side, days_since_test=None) -> np.ndarray:
        """(A', B', J, D) prevalence in the partner side's types, optionally `days_since_test`
        days after a negative test: the test clears detected infections, then prevalence
        relaxes back towards the type's usual level at rate lam + 1/D."""
        s2 = self.st.partner[side]
        pi = self.prev[k][s2]
        if days_since_test is None:
            return pi
        nw = self.network
        sens = np.stack([nw.natural_history(k, self.system, s2, x, self.era)[3] for x in self.comps[k][s2]])      # (J, D)
        dur = self._durations(k, s2)[None]                                                                        # (1, B', J, D)
        rate = self.lam[k][s2] + 1 / dur
        return pi + ((1 - sens[None, None]) * pi - pi) * np.exp(-rate * days_since_test / 365.0)

    def per_partner(self, k, side, own, own_class=None, partner_class=None, partner_behaviour=None,
                    days_since_test=None, any_site=False) -> np.ndarray:
        """(X, D) probability that one standard partnership infects each of your compartments
        (before the calibration multiplier and the exposure rate; `person` applies both).
        `any_site`: (1, D), the probability that it infects you at one site or more.

        `own`: a behaviour from network.yaml (the partnership's condom use is then the mean of
        yours and the partner's, as in the population model) or any strategy name (your own
        condom use applies). The partner is drawn from `partner_class` if given, else by the
        mixing of `own_class` (a class name or index, or (A, D) weights over classes as from
        `Structure.class_weights`); their behaviour is `partner_behaviour` if given, else the
        mix in their class."""
        st, s2 = self.st, self.st.partner[side]
        Ls, _ = self._own(k, side, own, any_site)
        pi2 = self._partner_state(k, side, days_since_test)
        b2s = range(len(st.behaviours[s2])) if partner_behaviour is None else [st.behaviours[s2].index(partner_behaviour)]
        acc, wsum = 0.0, 0.0
        for b2i in b2s:
            P = 1 - np.prod(1 - pi2[:, b2i][:, None] * -np.expm1(Ls[b2i])[None], axis=2)          # (A', X, D)
            w = st.beh[s2][:, b2i][:, None, :] if partner_behaviour is None else 1.0
            acc, wsum = acc + w * P, wsum + w
        by_class = acc if partner_behaviour is None else acc / wsum
        if partner_class is not None:
            P = by_class[st.classes.index(partner_class)]
        elif own_class is None:
            raise ValueError("give own_class (to draw partners by mixing) or partner_class")
        elif isinstance(own_class, np.ndarray):
            P = np.einsum("ad,aed,exd->xd", own_class, st.mix[side], by_class)
        else:
            a = st.classes.index(own_class) if isinstance(own_class, str) else own_class
            P = np.einsum("ed,exd->xd", st.mix[side][a], by_class)
        return P

    def exposure(self, side, partners: float) -> np.ndarray:
        """(D,) exposure rate of someone with `partners` new partners a year, in standard
        partnerships a year: partners^gamma, times the side's balancing factor."""
        st = self.st
        balance = st.rate[side][0] / st.partners[side][0] ** st.gamma
        return partners ** st.gamma * balance

    def person(self, k, side, partners: float, own, interval="own", **who) -> dict:
        """Someone with `partners` new partners a year: acquisition rate `lam` (X, D) by site, own
        prevalence `prev`, new infections per year `incidence` = lam (1 - prev), and
        `diagnosed` = incidence x P(diagnosed before clearing) under their testing interval
        (`interval` overrides it, e.g. a cohort's schedule). Whom they meet is interpolated
        between the activity classes that bracket their partner count. `lam_any` (D,) is the rate of
        acquiring the infection at one site or more: less than the sum over sites, because one
        partnership can infect several sites at once."""
        nw = self.network
        _, own_interval = self._own(k, side, own)
        interval = own_interval if interval == "own" else interval
        who.setdefault("own_class", self.st.class_weights(side, partners))
        scale = self.exposure(side, partners) * self.kappa[k]
        lam = scale * self.per_partner(k, side, own, **who)
        lam_any = scale * self.per_partner(k, side, own, any_site=True, **who)[0]
        xs = self.comps[k][side]
        dur = np.stack([nw.duration_years(k, self.system, side, x, self.era, interval) for x in xs])
        det = np.stack([nw.detection(k, self.system, side, x, self.era, interval) for x in xs])
        prev = lam * dur / (1 + lam * dur)
        return dict(lam=lam, lam_any=lam_any, prev=prev, incidence=lam * (1 - prev), diagnosed=lam * (1 - prev) * det, sites=xs)

    def annual_risk(self, side, partners: float, own, pathogens=None, **who) -> dict:
        """{pathogen: (D,) probability of acquiring it at least once in a year, "any": any of
        them, "infections": expected infections}. Acquisition only, counted per person: an
        infection at several sites from one partnership is one infection (rate `lam_any`)."""
        out, total = {}, 0.0
        for k in pathogens or self.pathogens:
            lam = self.person(k, side, partners, own, **who)["lam_any"]
            out[k] = -np.expm1(-lam)
            total = total + lam
        out["any"], out["infections"] = -np.expm1(-total), total
        return out

    def _episode_transmission(self, k, side, own) -> np.ndarray:
        """(B', A', J, D): P(an ongoing partner's infection at site j reaches you, at any site,
        before it is treated or clears). Encounters happen at rate r a year, each with
        per-encounter log-escape l; the episode lasts Exp(mean D'): P = -l r D' / (1 - l r D')."""
        st, s2, nw = self.st, self.st.partner[side], self.network
        r = nw.g("ongoing_encounters_per_year")
        dur2 = self._durations(k, s2)                                              # (B', J, D)
        out = []
        for b2i, b2 in enumerate(st.behaviours[s2]):
            if own in self.net["behaviours"]:
                scale = (_condoms(self.net, own) + _condoms(self.net, b2)) / 2
                strat = _COND_DOXY if self.net["behaviours"][own]["doxypep"] else _COND
            else:
                scale, strat = 1.0, own
            key = ("encounter", k, side, strat, scale)
            if key not in self._L:
                self._L[key] = nw.log_escape(k, self.system, side, self.era, strat, scale, encounters=1, any_site=True)[0]
            x = -self.kappa[k] * self._L[key] * r * dur2[b2i]                     # (J, D)
            out.append(np.broadcast_to((x / (1 + x))[None], (len(st.classes),) + x.shape))
        return np.stack(out)

    def ongoing_partner(self, k, side, own, partner_class, partner_behaviour) -> np.ndarray:
        """(D,) probability per year of acquiring `k` from one ongoing partner of this type who
        keeps their usual number of other partners: each new infection they pick up (rate
        lam' (1 - pi') per site) may be passed on before it is treated or clears."""
        st, s2 = self.st, self.st.partner[side]
        a2, b2 = st.classes.index(partner_class), st.behaviours[s2].index(partner_behaviour)
        inc2 = self.lam[k][s2][a2, b2] * (1 - self.prev[k][s2][a2, b2])            # (J, D)
        P = self._episode_transmission(k, side, own)[b2, a2]                       # (J, D)
        return -np.expm1(-(P * inc2).sum(0))

    def closed_group_member(self, k, side, own, partner_class, partner_behaviour, tested=True) -> np.ndarray:
        """(D,) probability of acquiring `k` from one member of a closed group (nobody has outside
        partners): only an infection they brought in can reach you. `tested` = they tested
        negative on entry, so only infections the test missed remain."""
        st, s2, nw = self.st, self.st.partner[side], self.network
        a2, b2 = st.classes.index(partner_class), st.behaviours[s2].index(partner_behaviour)
        resid = self.prev[k][s2][a2, b2]                                           # (J, D)
        if tested:
            sens = np.stack([nw.natural_history(k, self.system, s2, x, self.era)[3] for x in self.comps[k][s2]])
            resid = resid * (1 - sens)
        P = self._episode_transmission(k, side, own)[b2, a2]                       # (J, D)
        return 1 - np.prod(1 - P * resid, axis=0)

    # -------------------------------------------------------- validation against cohorts
    def _band_partners(self, t) -> float:
        lo, hi = float(t["partners_low"]), t["partners_high"]
        rep = np.sqrt(lo * float(hi)) if hi else lo * self.net["open_band_factor"]
        return rep * 12.0 / float(t["recall_months"])

    def validate(self, cohort: str) -> pd.DataFrame:
        """Observed vs modelled for one cohort (see data/validation_targets.csv and the cohort's
        entry in network.yaml). Returns one row per target with the model's median and 90%
        interval; the per-draw values are in the `draws` column."""
        nw, st = self.network, self.st
        c = self.net["cohorts"][cohort]
        if (c["system"], c["era"]) != (self.system, self.era):
            raise ValueError(f"cohort {cohort} is {c['system']}/{c['era']}, not {self.system}/{self.era}")
        targets = [t for t in nw.ds.targets if t["cohort"] == cohort]
        bands = [(self._band_partners(t), float(t["value"]) / 100) for t in targets if t["measure"] == "cohort_share"]

        def diagnosed(k, site, partners):
            """(D,) diagnoses per year at one site, or at any site. Sites infected by the same
            partnership are found at the same visit and count once, so the any-site rate is
            the sum over sites scaled by (rate of infection at any site) / (sum of site rates)."""
            p = self.person(k, c["side"], partners, c["behaviour"], interval=c["testing_interval_days"])
            if site != "any":
                return p["diagnosed"][p["sites"].index(site)]
            return p["diagnosed"].sum(0) * p["lam_any"] / p["lam"].sum(0)

        rows = []
        for t in targets:
            if t["measure"] == "cohort_share":
                continue
            band = bool(t["partners_low"])
            n = self._band_partners(t) if band else None
            ks = t["pathogen"].split(";")
            draws = None
            if t["measure"] == "prevalence_pct":
                lo, hi = float(t["partners_low"]), float(t["partners_high"] or np.inf)
                cls = [cl for cl, spec in self.cfg_classes.items()
                       if (spec["past_year"][1] or np.inf) >= lo and spec["past_year"][0] <= hi]
                sides = {"f": ["women"], "m": ["men"], "both": ["women", "men"]}[t["sex"]]
                draws = 100 * np.mean([self.population_prevalence(ks[0], s, "genital", cls) for s in sides], axis=0)
            elif t["measure"] == "incidence_per_100py":
                if band:
                    draws = 100 * diagnosed(ks[0], t["site"], n)
                elif bands:
                    draws = 100 * sum(w * diagnosed(ks[0], t["site"], nb) for nb, w in bands)
            elif t["measure"] == "quarterly_share":
                draws = 100 * sum(w * -np.expm1(-diagnosed(ks[0], "any", nb) / 4) for nb, w in bands)
            elif t["measure"] == "hazard_ratio":
                total = lambda m: sum(diagnosed(k, "any", m) for k in ks)
                draws = total(n) / total(bands[0][0])
            num = lambda x: float(x) if x != "" else np.nan
            rows.append(dict(
                cohort=cohort, measure=t["measure"], pathogen="+".join(ks), site=t["site"], sex=t["sex"],
                band=(f"{t['partners_low']}–{t['partners_high']}" if t["partners_high"] else f"{t['partners_low']}+") if band else "all",
                partners_per_year=n if (band and t["measure"] != "prevalence_pct") else np.nan,
                observed=num(t["value"]), obs_low=num(t["low"]), obs_high=num(t["high"]),
                model=np.nan if draws is None else float(np.median(draws)),
                model_p05=np.nan if draws is None else float(np.quantile(draws, 0.05)),
                model_p95=np.nan if draws is None else float(np.quantile(draws, 0.95)), draws=draws))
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
