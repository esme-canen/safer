"""Agent-based check of the network model's equilibrium.

This simulation is not calibrated and produces no headline numbers. It takes one parameter
draw of a solved `Equilibrium` (types, mixing, exposure rates, the calibration multiplier,
per-encounter transmission, natural history) and simulates individual people, so that:

1. **Verification.** With every partnership's encounters at one instant and each site treated
   on its own, it should reproduce the equilibrium prevalence by class within Monte Carlo
   error. That tests the fixed-point maths, and the equilibrium's two shortcuts: independent
   sites within a person, and combining a partner's infected sites as independent.
2. **Structure.** `spacing_days` spreads a partnership's encounters over time, so partnerships
   overlap and a partner can be infected or cured partway through; `treat_all_sites` clears
   every site when any one is diagnosed, as in real care. Neither is in the equilibrium model.

It cannot validate against reality: it shares the equilibrium model's inputs.

Each step: (1) infections that have run their course clear; (2) people due a screening test
are tested; (3) partnerships form at the classes' exposure rates, paired by the mixing matrix;
(4) due encounters happen. A partnership has n encounters (drawn from the strategy model's
encounter-count nodes) and includes each optional act group with its probability; doxyPEP
protects a site for a whole partnership with its efficacy as a probability, which reproduces
the strategy model's (1 - efficacy) x P(site infected) in expectation.
"""

from __future__ import annotations

import multiprocessing as mp
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace

import numpy as np
import pandas as pd

from .network import _COND, _COND_DOXY, Equilibrium, _condoms


@dataclass(frozen=True)
class AbmOptions:
    population: int = 20000        # people per side
    years: float = 40.0
    burn_in: float = 15.0
    dt_days: float = 7.0
    spacing_days: float = 0.0      # 0: all of a partnership's encounters at once (the equilibrium's assumption)
    treat_all_sites: bool = False  # a diagnosis at one site clears every site
    seed: int = 1


def _micro(eq: Equilibrium, k: str, side: str, d: int) -> dict:
    """Per-encounter log-escapes at draw d for each (condom scale, doxyPEP) a recipient on `side`
    can have: {(scale, doxy): (L_main (X, J), L_groups (G, X, J), p_groups (G,), doxy (X,))}."""
    nw, st = eq.network, eq.st
    sd = nw.side_cfg(eq.system, side)
    xs, js = eq.comps[k][side], eq.comps[k][sd["partner_side"]]
    out = {}
    for b in st.behaviours[side]:
        for b2 in st.behaviours[sd["partner_side"]]:
            scale = (_condoms(eq.net, b) + _condoms(eq.net, b2)) / 2
            doxy = eq.net["behaviours"][b]["doxypep"]
            if (scale, doxy) in out:
                continue
            main_l, group_l, dox, _ = nw.model.partnership_micro(k, eq.era, sd["profile"], sd["partner_pool"],
                                                                 _COND_DOXY if doxy else _COND, nw.by_site(k, eq.system), scale)

            def arr(L):
                a = np.zeros((len(xs), len(js)))
                for (x, j), v in L.items():
                    xi = 0 if xs == ["any"] else xs.index(x)
                    a[xi, js.index(j)] += v[d]       # one infection per person: every exposure site feeds "any"
                return a
            # A systemic pathogen has one compartment but several exposure sites, each with its own
            # doxyPEP efficacy; the simulation uses the main act's site for it (a small simplification).
            site_of = lambda x: nw._site(eq.system, side, x)
            out[(scale, doxy)] = (arr(main_l), np.stack([arr(L) for _, L in group_l]) if group_l else np.zeros((0, len(xs), len(js))),
                                  np.array([p[d] for p, _ in group_l]),
                                  np.array([float(dox[site_of(x)][d, 0]) if dox else 0.0 for x in xs]))
    return out


def simulate(eq: Equilibrium, k: str, draw: int, opt: AbmOptions = AbmOptions(), kappa_scale: float = 1.0) -> pd.DataFrame:
    """Simulate pathogen `k` at parameter draw `draw`. Returns one row per side x class x
    compartment with the simulated and the equilibrium prevalence (behaviours pooled).
    `kappa_scale` multiplies the calibration multiplier (see `refit`)."""
    nw, st, d = eq.network, eq.st, draw
    if any(np.ptp(v[:, d]) > 1e-9 * v[:, d].max() for v in eq.kap[k].values()):
        raise ValueError("the simulation scales the partnership rate by one multiplier: solve with NetOptions(calibrate='total')")
    if st.enc is not None or st.enc_fixed is not None or st.ongoing is not None:
        raise NotImplementedError("the simulation has neither the sex-act budget nor ongoing partners (NetOptions.budget, .ongoing)")
    if st.turnover is not None:
        raise NotImplementedError("the simulation has no movement between activity classes (NetOptions(turnover=0))")
    rng = np.random.default_rng([opt.seed, draw])
    N = opt.population
    sides = st.sides
    A = len(st.classes)
    dt = opt.dt_days / 365.0
    nodes = np.atleast_2d(nw.model.n_nodes)
    nodes = nodes[min(d, nodes.shape[0] - 1)]
    n_w = nw.model.n_weights / nw.model.n_weights.sum()

    # ---- people
    cls, beh, inf, end, screenable, swabbed, next_test, interval, nat = {}, {}, {}, {}, {}, {}, {}, {}, {}
    for s in sides:
        X = len(eq.comps[k][s])
        cls[s] = rng.choice(A, size=N, p=st.share[s][:, d])
        q = st.beh[s][:, :, d]
        u = rng.random(N)
        beh[s] = (u[:, None] > np.cumsum(q[cls[s]], axis=1)).sum(1).clip(0, q.shape[1] - 1)
        iv = np.array([eq.net["behaviours"][b]["testing_interval_days"] or np.inf for b in st.behaviours[s]])
        interval[s] = iv[beh[s]] / 365.0
        next_test[s] = np.where(np.isfinite(interval[s]), rng.random(N) * np.where(np.isfinite(interval[s]), interval[s], 1.0), np.inf)
        nh = [nw.natural_history(k, eq.system, s, x, eq.era) for x in eq.comps[k][s]]
        nat[s] = dict(dur=np.array([h[0][d] for h in nh]) / 365.0, p_sym=np.array([h[1][d] for h in nh]),
                      treat=np.array([h[2][d] for h in nh]) / 365.0, sens=np.array([h[3][d] for h in nh]))
        p0 = eq.prev[k][s][cls[s], beh[s], :, d]                       # start at the equilibrium
        inf[s] = rng.random((N, X)) < p0
        sym = rng.random((N, X)) < nat[s]["p_sym"]
        end[s] = np.where(inf[s], rng.exponential(nat[s]["dur"], (N, X)), 0.0)
        screenable[s] = ~sym
        # sites that only some people's routine tests sample, and trichomoniasis, which only some people's tests
        # look for: a fixed trait of the agent, per site
        cov = np.array([[1.0 if (c := nw.test_coverage(k, eq.system, s, x, eq.era, b)) is None else c[d] for x in eq.comps[k][s]]
                        for b in st.behaviours[s]])
        swabbed[s] = rng.random((N, X)) < cov[beh[s]]
    micro = {s: _micro(eq, k, s, d) for s in sides}
    # per-encounter log-escape tables by (recipient behaviour, partner behaviour): the pair's mean
    # condom use and the recipient's doxyPEP pick the entry of `micro`
    pair_L = {}
    for s in sides:
        s2 = st.partner[s]
        tab = [[micro[s][((_condoms(eq.net, b) + _condoms(eq.net, b2)) / 2, eq.net["behaviours"][b]["doxypep"])][:2]
                for b2 in st.behaviours[s2]] for b in st.behaviours[s]]
        pair_L[s] = (np.array([[t[0] for t in row] for row in tab]), np.array([[t[1] for t in row] for row in tab]))
    members = {s: [np.flatnonzero(cls[s] == a) for a in range(A)] for s in sides}

    def infect(s, who, x, t):
        """New infections at compartment x for the people `who` on side s at time t."""
        n = len(who)
        if n == 0:
            return
        h = nat[s]
        sym = rng.random(n) < h["p_sym"][x]
        clear = rng.exponential(h["dur"][x], n)
        inf[s][who, x] = True
        # + U(0, dt): the infection happened somewhere inside the step, so on average it is
        # present at duration / dt later steps (without this it would be half a step short)
        end[s][who, x] = t + np.where(sym, np.minimum(clear, h["treat"][x]), clear) + rng.random(n) * dt
        screenable[s][who, x] = ~sym
        if opt.treat_all_sites and sym.any():      # symptomatic care treats every site, a few days later
            w = who[sym]
            end[s][w] = np.where(inf[s][w], np.minimum(end[s][w], end[s][w, x][:, None]), end[s][w])

    def encounters(sr, r, sq, qq, n_enc, masks, prot, t, src_inf):
        """`n_enc` encounters at once from sources qq (side sq, infection state `src_inf` (M, J))
        to recipients r (side sr)."""
        if len(r) == 0:
            return
        X = len(eq.comps[k][sr])
        LM, LG = pair_L[sr]
        br, bq = beh[sr][r], beh[sq][qq]
        L = LM[br, bq] + np.einsum("mg,mgxj->mxj", masks.astype(float), LG[br, bq])     # (m, X, J)
        expo = np.einsum("mxj,mj->mx", L, src_inf.astype(float))
        p = -np.expm1(n_enc[:, None] * expo)
        hit = (rng.random((len(r), X)) < p) & ~prot & ~inf[sr][r]
        for x in range(X):
            who = np.unique(r[hit[:, x]])
            infect(sr, who, x, t)

    def doxy_protection(s, r, partner_beh_idx, s2):
        """(M, X) bool: doxyPEP protects this site for this partnership."""
        X = len(eq.comps[k][s])
        prot = np.zeros((len(r), X), bool)
        for bi, b in enumerate(st.behaviours[s]):
            if not eq.net["behaviours"][b]["doxypep"]:
                continue
            sel = np.flatnonzero(beh[s][r] == bi)
            if len(sel):
                key = next(kk for kk in micro[s] if kk[1])
                prot[sel] = rng.random((len(sel), X)) < micro[s][key][3]
        return prot

    # ---- partnership supply: kappa x exposure rate, paired by the joint class distribution
    s_a = sides[0]
    s_b = st.partner[s_a]
    two_sided = s_b != s_a
    supply = (st.share[s_a][:, d] * st.rate[s_a][:, d]).sum() * eq.kappa[k][d] * kappa_scale * N   # partnership ends offered by side a per year
    per_year = supply if two_sided else supply / 2
    J = st.joint[:, :, d].ravel()
    J = J / J.sum()
    G = len(micro[s_a][next(iter(micro[s_a]))][2])
    p_groups = micro[s_a][next(iter(micro[s_a]))][2]

    active = dict(ia=np.zeros(0, int), ib=np.zeros(0, int), left=np.zeros(0), masks=np.zeros((0, G), bool),
                  pa=np.zeros((0, len(eq.comps[k][s_a])), bool), pb=np.zeros((0, len(eq.comps[k][s_b])), bool), due=np.zeros(0))
    steps = int(round(opt.years / dt))
    burn = int(round(opt.burn_in / dt))
    acc = {s: np.zeros((A, len(eq.comps[k][s]))) for s in sides}
    t = 0.0
    for step in range(steps):
        t = step * dt
        for s in sides:
            inf[s] &= end[s] > t                                           # natural clearance and symptomatic care
            due = np.flatnonzero(next_test[s] <= t)
            if len(due):
                found = inf[s][due] & screenable[s][due] & swabbed[s][due] & (rng.random(inf[s][due].shape) < nat[s]["sens"])
                if opt.treat_all_sites:
                    found = np.where(found.any(1)[:, None], inf[s][due], found)
                inf[s][due] = inf[s][due] & ~found
                next_test[s][due] += interval[s][due]
            if step >= burn:                                               # prevalence is read before this step's new infections
                for x in range(inf[s].shape[1]):
                    acc[s][:, x] += np.bincount(cls[s], weights=inf[s][:, x], minlength=A)
        # new partnerships
        M = rng.poisson(per_year * dt)
        pair = rng.choice(len(J), size=M, p=J)
        ca, cb = pair // A, pair % A
        ia, ib = np.empty(M, int), np.empty(M, int)
        for a in range(A):
            ma, mb = np.flatnonzero(ca == a), np.flatnonzero(cb == a)
            if len(ma):
                ia[ma] = rng.choice(members[s_a][a], len(ma)) if len(members[s_a][a]) else -1
            if len(mb):
                ib[mb] = rng.choice(members[s_b][a], len(mb)) if len(members[s_b][a]) else -1
        ok = (ia >= 0) & (ib >= 0) & ((ia != ib) | two_sided)
        ia, ib = ia[ok], ib[ok]
        M = len(ia)
        n_enc = nodes[rng.choice(len(nodes), size=M, p=n_w)]
        masks = rng.random((M, G)) < p_groups
        pa, pb = doxy_protection(s_a, ia, None, s_b), doxy_protection(s_b, ib, None, s_a)
        if opt.spacing_days <= 0:
            src_b, src_a = inf[s_b][ib], inf[s_a][ia]                      # both directions use the state before the partnership
            encounters(s_a, ia, s_b, ib, n_enc, masks, pa, t, src_b)
            encounters(s_b, ib, s_a, ia, n_enc, masks, pb, t, src_a)
        else:
            # whole encounters, with the fractional part as a probability of one more
            whole = np.floor(n_enc) + (rng.random(M) < (n_enc - np.floor(n_enc)))
            keep = whole > 0
            active = dict(ia=np.concatenate([active["ia"], ia[keep]]), ib=np.concatenate([active["ib"], ib[keep]]),
                          left=np.concatenate([active["left"], whole[keep]]), masks=np.concatenate([active["masks"], masks[keep]]),
                          pa=np.concatenate([active["pa"], pa[keep]]), pb=np.concatenate([active["pb"], pb[keep]]),
                          due=np.concatenate([active["due"], np.full(int(keep.sum()), t)]))
            now = np.flatnonzero(active["due"] <= t)
            if len(now):
                one = np.ones(len(now))
                src_b, src_a = inf[s_b][active["ib"][now]], inf[s_a][active["ia"][now]]
                encounters(s_a, active["ia"][now], s_b, active["ib"][now], one, active["masks"][now], active["pa"][now], t, src_b)
                encounters(s_b, active["ib"][now], s_a, active["ia"][now], one, active["masks"][now], active["pb"][now], t, src_a)
                active["left"][now] -= 1
                active["due"][now] += opt.spacing_days / 365.0
                alive = active["left"] > 0
                active = {key: v[alive] for key, v in active.items()}
    rows = []
    n_steps = steps - burn
    for s in sides:
        counts = np.bincount(cls[s], minlength=A)
        for xi, x in enumerate(eq.comps[k][s]):
            eq_cls = (st.beh[s][:, :, d] * eq.prev[k][s][:, :, xi, d]).sum(1)
            for a, c in enumerate(st.classes):
                rows.append(dict(side=s, site=x, cls=c, people=int(counts[a]), simulated=acc[s][a, xi] / max(counts[a], 1) / n_steps,
                                 equilibrium=float(eq_cls[a])))
            rows.append(dict(side=s, site=x, cls="all", people=N, simulated=acc[s][:, xi].sum() / N / n_steps,
                             equilibrium=float((st.share[s][:, d] * eq_cls).sum())))
    return pd.DataFrame(rows)


def refit(eq: Equilibrium, k: str, draw: int, opt: AbmOptions = AbmOptions(), iterations: int = 7,
          low: float = 0.3, high: float = 2.0) -> tuple[float, pd.DataFrame, float]:
    """Re-calibrate the simulation: find the factor on kappa at which the simulated population
    prevalence (summed over sides and compartments) equals the equilibrium's.

    Bisection on the log scale brackets the root; because each evaluation is a noisy simulation,
    the factor is then read off a straight-line fit of log(prevalence ratio) on log(factor)
    through the evaluations nearest the root. Returns (factor, a fresh simulation at that factor
    with another seed, the fitted slope). The slope is the elasticity of prevalence to kappa:
    the percentage change in prevalence per 1% change in transmission.

    Comparing class patterns at equal population prevalence is the fair test of a structural
    variant, because prevalence at fixed inputs is very sensitive to structure while kappa is
    fitted anyway."""
    def ratio(r):
        tot = r[r.cls == "all"]
        return max(tot.simulated.sum() / tot.equilibrium.sum(), 1e-9)

    lo, hi, evals = np.log(low), np.log(high), []
    for _ in range(iterations):
        mid = (lo + hi) / 2
        y = float(np.log(ratio(simulate(eq, k, draw, opt, float(np.exp(mid))))))
        evals.append((mid, y))
        lo, hi = (lo, mid) if y > 0 else (mid, hi)
    near = sorted(evals, key=lambda e: abs(e[1]))[:4]
    slope, intercept = np.polyfit([e[0] for e in near], [e[1] for e in near], 1)
    root = float(np.clip(-intercept / slope, min(e[0] for e in near), max(e[0] for e in near))) if slope > 0 else (lo + hi) / 2
    final = simulate(eq, k, draw, replace(opt, seed=opt.seed + 1), float(np.exp(root)))
    return float(np.exp(root)), final, float(slope)


def run_parallel(calls: list, workers: int | None = None) -> list:
    """Run independent simulations in separate processes and return their results in order.

    `calls` is a list of (function, args, kwargs), e.g. (simulate, (eq, k, d, opt), {}). Each
    simulation seeds its own random stream from its options and draw, so the results are the
    same as running the calls one after another. SAFER_ABM_WORKERS sets the number of
    processes (1 runs everything in this process)."""
    workers = workers or int(os.environ.get("SAFER_ABM_WORKERS", 0)) or min(len(calls), os.cpu_count() or 1)
    if workers <= 1:
        return [f(*a, **kw) for f, a, kw in calls]
    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn")) as ex:
        futures = [ex.submit(f, *a, **kw) for f, a, kw in calls]
        return [fu.result() for fu in futures]
