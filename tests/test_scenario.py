"""The scenario model. First its engine (`safer.scenario.engine`), which needs no population: made-up rates
against closed forms, and against the same chains written out state by state in this file, one draw at a time.
Then the description and the run on a population (`describe`, `run`): identities with the network model and the
strategy model, on a `Network` of this module's own (a shared one would hand the strategies registered here to
`tests/test_person.py`'s `PersonRun`, which takes every name the network did not start with for a what-if strategy)."""
import ast
import copy
import hashlib
import itertools
import pathlib
import pickle
import random
from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp

import safer
from safer import Cell, Dataset, Network, NetOptions, PersonRun
from safer.model import CURABLE, HPV_TYPES
from safer.scenario import Partnership, Person, Prevention, Scenario, ScenarioRun, Status, check, describe, engine
from safer.scenario.engine import GroupRates, Seed
from safer.scenario.run import edge_name, strategy_name, strategy_spec

D = 30


# ------------------------------------------------------------------------------------------------------------------
# Made-up groups
# ------------------------------------------------------------------------------------------------------------------

def close(a, b, rtol, atol=0.0):
    """`np.allclose` with no absolute tolerance unless one is given: numpy's default, 1e-8, would pass a small risk that is wrong."""
    return np.allclose(a, b, rtol=rtol, atol=atol)


def rows(x, n, D=D):
    """(n, D) from one number for everyone, or a list with one entry per member, each a number or (D,)."""
    return np.array([np.broadcast_to(v, (D,)) for v in (x if isinstance(x, list) else [x] * n)], dtype=float)


def make_group(n, edges, rho, *, ages=None, delta=0.0, inflow=0.0, prior=0.0, tell=False, D=D):
    """`GroupRates` without seeds. edges: {(i, j): hazard a year} both ways, or (into i, into j); ages: years by pair,
    0 (new) where left out."""
    eta, age = np.zeros((n, n, D)), np.full((n, n), np.nan)
    for (i, j), h in edges.items():
        eta[i, j], eta[j, i] = h if isinstance(h, tuple) else (h, h)
        age[i, j] = age[j, i] = (ages or {}).get((i, j), 0.0)
    return GroupRates(n=n, tell=tell, eta=eta, rho=rows(rho, n, D), delta=rows(delta, n, D), age=age, inflow=rows(inflow, n, D),
                      prior=rows(prior, n, D), seeds=[])


def person_seed(rates, j, stock=0.0, flow=0.0):
    """The seed of a person with one compartment: their own lumped rates, entering when their oldest partnership began."""
    full = lambda x: np.broadcast_to(np.asarray(x, dtype=float), (rates.D,))
    return Seed(member=j, site="any", h=rates.eta[:, j], rho=rates.rho[j], delta=rates.delta[j], stock=full(stock), flow=full(flow),
                entered=float(np.nanmax(rates.age[j])))


def site_seed(rates, j, h_factor, rho, delta=0.0, stock=0.0, flow=0.0):
    """A seed with rates of its own: the person's hazards times `h_factor`, ending at `rho`, diagnosed at `delta`."""
    full = lambda x: np.broadcast_to(np.asarray(x, dtype=float), (rates.D,))
    return Seed(member=j, site="site", h=rates.eta[:, j] * h_factor, rho=full(rho), delta=full(delta), stock=full(stock), flow=full(flow),
                entered=float(np.nanmax(rates.age[j])))


def seeded(rates, *seeds):
    return replace(rates, seeds=list(seeds))


def random_group(rng, n, *, tell=False, age=0.0, extra=(), D=D):
    """A random tree on n members (each joins an earlier one), with the pairs in `extra` added; every rate random by draw."""
    pairs = [(int(rng.integers(0, i)), i) for i in range(1, n)] + list(extra)
    edges = {pair: (rng.uniform(0.2, 8, D), rng.uniform(0.2, 8, D)) for pair in pairs}
    rho = [rng.uniform(0.5, 4, D) for _ in range(n)]
    return make_group(n, edges, rho, ages={pair: age for pair in pairs}, delta=[r * rng.uniform(0, 0.9, D) for r in rho],
                      inflow=[rng.uniform(0, 0.5, D) for _ in range(n)], prior=[0.0] + [rng.uniform(0, 0.5, D) for _ in range(n - 1)], tell=tell, D=D)


# ------------------------------------------------------------------------------------------------------------------
# The chains written out state by state, one draw, for comparison
# ------------------------------------------------------------------------------------------------------------------

def dense_joint(eta, rho, delta, inflow, tell=False):
    """Generator of the joint chain for one draw: state m is the set of infected members, bit i for member i."""
    n = len(rho)
    Q = np.zeros((1 << n, 1 << n))
    for m in range(1 << n):
        for i in range(n):
            if not (m >> i) & 1:
                Q[m, m | (1 << i)] += inflow[i] + sum(eta[i, l] for l in range(n) if (m >> l) & 1)
            elif tell:
                Q[m, m & ~(1 << i)] += rho[i] - delta[i]
                Q[m, 0] += delta[i]
            else:
                Q[m, m & ~(1 << i)] += rho[i]
    np.fill_diagonal(Q, 0.0)
    np.fill_diagonal(Q, -Q.sum(1))
    return Q


def dense_pi(Q):
    """Stationary distribution of one generator: the balance equations but one, and sum(pi) = 1."""
    A = np.vstack([Q.T[:-1], np.ones(len(Q))])
    return np.linalg.solve(A, np.r_[np.zeros(len(Q) - 1), 1.0])


def joint_of(rates, d, **change):
    """`dense_joint` of draw d of a group."""
    return dense_joint(rates.eta[:, :, d], rates.rho[:, d], rates.delta[:, d], change.get("inflow", rates.inflow[:, d]), rates.tell)


def dense_reach_chain(eta, rho, delta, tell, seed=None):
    """The reach chain for one draw. A state is (is the seed alive, the set of others infected as ordinary members);
    you are not a state. seed: (member, hazards (n,), rho, delta). Returns the position of each state, the generator
    among them, and the rate at which each infects you."""
    n = len(rho)
    others = list(range(1, n))
    states = [(False, frozenset(c)) for r in range(1, n) for c in itertools.combinations(others, r)]
    if seed is not None:
        j, h, rho_s, delta_s = seed
        states += [(True, frozenset(c)) for r in range(n - 1) for c in itertools.combinations([i for i in others if i != j], r)]
    at = {s: a for a, s in enumerate(states)}
    Q, hit = np.zeros((len(states), len(states))), np.zeros(len(states))
    for (alive, m), a in at.items():
        force = lambda i: sum(eta[i, l] for l in m) + (h[i] if alive else 0.0)
        leaving = hit[a] = force(0)
        for i in others:
            if i in m:
                leaving += rho[i]
                if (alive, m - {i}) in at:                              # found or not, the person is cleared; found with telling, everyone is
                    Q[a, at[(alive, m - {i})]] += rho[i] - (delta[i] if tell else 0.0)
            elif not (alive and i == j):
                leaving += force(i)
                Q[a, at[(alive, m | {i})]] += force(i)
        if alive:
            leaving += rho_s
            if m:
                Q[a, at[(False, m)]] += rho_s - (delta_s if tell else 0.0)
        Q[a, a] = -leaving
    return at, Q, hit


def dense_reach(rates, d, seed, hazards_on=None):
    """Reach of one seed in draw d, and the pieces: positions, generator, chance of reaching you from every state.
    hazards_on: (n, n) bool, the partnerships that carry a hazard (all by default)."""
    on = np.ones((rates.n, rates.n)) if hazards_on is None else hazards_on
    at, Q, hit = dense_reach_chain(rates.eta[:, :, d] * on, rates.rho[:, d], rates.delta[:, d], rates.tell,
                                   (seed.member, seed.h[:, d] * on[:, seed.member], seed.rho[d], seed.delta[d]))
    x = np.linalg.solve(-Q, hit)
    return x[at[(True, frozenset())]], at, Q, x


def expm_series(A):
    """exp(A) for one small matrix, by a Taylor series of A / 2**k squared back up: independent of the engine's. k brings
    the largest row sum under 1/16, and no further: every squaring doubles the rounding error."""
    squarings = max(0, int(np.ceil(np.log2(max(np.abs(A).sum(1).max(), 1e-300)))) + 4)
    X = A / 2.0 ** squarings
    term = out = np.eye(len(A))
    for k in range(1, 12):
        term = term @ X / k
        out = out + term
    for _ in range(squarings):
        out = out @ out
    return out


def dense_replay(rates, d, seed, years=1.0):
    """The replay of one seed in draw d, written out. History is cut where the seed's person entered and where a
    partnership began after that; on each stretch the reach chain of the partnerships that existed, with HIT and
    "nobody infected" as two more states, is stepped with `expm_series` of [[G, I], [0, 0]], whose upper right block
    is the integral of exp(G u) that the flow needs. Returns logV0, K, A0, A1."""
    n, ages = rates.n, np.nan_to_num(rates.age, nan=-1.0)
    cuts = sorted({float(a) for a in ages.ravel() if 0 < a < seed.entered} | ({seed.entered} - {0.0}), reverse=True)
    stretches = [(began, began - until) for began, until in zip(cuts, cuts[1:] + [0.0])] + [(0.0, years)]
    v = w = None
    logV0 = A0 = 0.0
    for began, lasts in stretches:
        on = ages >= began
        at, Q, hit = dense_reach_chain(rates.eta[:, :, d] * on, rates.rho[:, d], np.zeros(n), False,
                                       (seed.member, seed.h[:, d] * on[:, seed.member], seed.rho[d], 0.0))
        N, first = len(at), at[(True, frozenset())]
        G = np.zeros((N + 2, N + 2))                                            # the chain's states, then HIT, then nobody infected
        G[:N, :N], G[:N, N], G[:N, N + 1] = Q, hit, -Q.sum(1) - hit
        both = np.zeros((2 * N + 4, 2 * N + 4))
        both[:N + 2, :N + 2], both[:N + 2, N + 2:] = G, np.eye(N + 2)
        stepped = expm_series(both * lasts)
        if v is None:
            v, w = np.eye(N + 2)[first], np.zeros(N + 2)
        v, w = v @ stepped[:N + 2, :N + 2], w @ stepped[:N + 2, :N + 2] + stepped[first, N + 2:]
        if began > 0:                                                           # today, or an earlier cut: condition on not reached so far
            A0 = w[N]
            v[N] = 0.0
            logV0 += np.log(v.sum())
            v = v / v.sum()
    return logV0, v[N], A0, w[N]


def hypo(a, b, t):
    """Chance that two steps in a row, at rates a then b, are both done by t."""
    return 1 - (b * np.exp(-a * t) - a * np.exp(-b * t)) / (b - a)


def hypo_years(a, b, t):
    """The integral of `hypo` from 0 to t."""
    return t + (b * np.expm1(-a * t) / a - a * np.expm1(-b * t) / b) / (b - a)


def pattern(rates, years=1.0):
    """What `year_risk` takes for one pattern: the replay's tables and the seeds' stock and flow."""
    return dict(engine.replay(rates, years), stock=np.array([s.stock for s in rates.seeds]).reshape(-1, rates.D),
                flow=np.array([s.flow for s in rates.seeds]).reshape(-1, rates.D))


# ------------------------------------------------------------------------------------------------------------------
# The engine against closed forms
# ------------------------------------------------------------------------------------------------------------------

def test_pair_reach_is_h_over_h_plus_rho_and_telling_does_not_change_it():
    """In a pair the reach of a seed is h / (h + rho) = x / (1 + x) from that seed's own hazard and duration, whatever
    the partner's lumped rates and your own are, and with telling too: you are not yet infected at the first hit."""
    rng = np.random.default_rng(11)
    h, back, rho = rng.uniform(0.1, 30, D), rng.uniform(0.1, 30, D), [rng.uniform(0.3, 20, D), rng.uniform(0.3, 20, D)]
    for tell in (False, True):
        base = make_group(2, {(0, 1): (h, back)}, rho, delta=[r * rng.uniform(0, 1, D) for r in rho], tell=tell)
        own_rho = rng.uniform(0.3, 20, D)
        rates = seeded(base, site_seed(base, 1, 0.4, own_rho, delta=0.7 * own_rho), person_seed(base, 1))
        got = engine.reach(rates)
        x = 0.4 * h / own_rho
        assert close(got[0], 0.4 * h / (0.4 * h + own_rho), rtol=1e-12) and close(got[0], x / (1 + x), rtol=1e-12)
        assert close(got[1], h / (h + rho[1]), rtol=1e-12)
    assert engine.reach(base).shape == (0, D)


def test_one_person_alone_has_the_closed_form_prevalence_count_and_first_passage():
    """A chain of one: prevalence lam D / (1 + lam D), infections a year lam / (1 + lam D), first passage 1 - exp(-lam)."""
    rng = np.random.default_rng(12)
    lam, dur = rng.uniform(0.01, 3, D), rng.uniform(0.05, 2, D)
    rates = make_group(1, {}, [1 / dur], inflow=[lam])
    st = engine.stationary(rates)
    assert st["pi"].shape == (2, D)
    assert close(st["pi"][1], lam * dur / (1 + lam * dur), rtol=1e-12)
    assert close(st["per_year"], lam / (1 + lam * dur), rtol=1e-12)
    assert close(st["omega"], lam * dur, rtol=1e-12)
    assert close(engine.first_passage(rates), -np.expm1(-lam), rtol=1e-12)
    assert close(engine.first_passage(rates, years=2.5), -np.expm1(-2.5 * lam), rtol=1e-12)


def test_the_stationary_pair_matches_a_generator_written_out_by_hand_and_balances():
    """A pair's stationary distribution solves the four balance equations written here, with and without telling; in
    any group without telling your infections a year equal the rate at which your infections end, so they cannot
    pass one per duration; and with no inflow anywhere nobody is ever infected."""
    rng = np.random.default_rng(13)
    a, b = rng.uniform(0.2, 9, D), rng.uniform(0.2, 9, D)                      # into you from the partner, into the partner from you
    r0, r1, f0, f1 = rng.uniform(0.5, 4, D), rng.uniform(0.5, 4, D), rng.uniform(0, 0.5, D), rng.uniform(0, 0.5, D)
    d0, d1 = r0 * rng.uniform(0, 1, D), r1 * rng.uniform(0, 1, D)
    zero = np.zeros(D)
    for tell in (False, True):
        rates = make_group(2, {(0, 1): (a, b)}, [r0, r1], delta=[d0, d1], inflow=[f0, f1], tell=tell)
        both_cured = d0 + d1 if tell else zero
        # rows: nobody, you only, the partner only, both; columns the same
        Q = np.array([[-(f0 + f1), f0, f1, zero],
                      [r0, -(r0 + f1 + b), zero, f1 + b],
                      [r1, zero, -(r1 + f0 + a), f0 + a],
                      [both_cured, r1 - (d1 if tell else 0), r0 - (d0 if tell else 0), -(r0 + r1)]])       # (4, 4, D)
        balance = np.moveaxis(Q, 2, 0).swapaxes(1, 2).copy()                   # (D, 4, 4): row j is what flows into state j
        balance[:, 3] = 1.0
        want = np.linalg.solve(balance, np.array([0.0, 0.0, 0.0, 1.0])[:, None])[..., 0].T
        got = engine.stationary(rates)
        assert close(got["pi"], want, rtol=1e-12, atol=1e-15)
        assert close(got["per_year"], want[0] * f0 + want[2] * (f0 + a), rtol=1e-12)
        assert close(got["omega"], (1 - want[0]) / want[0], rtol=1e-10)
    for n in (2, 3, 4, 5):
        rates = random_group(rng, n)
        got = engine.stationary(rates)
        assert close(got["pi"].sum(0), 1.0, rtol=1e-12)
        assert close(got["per_year"], got["infected"][0] * rates.rho[0], rtol=1e-10)
        assert np.all(got["per_year"] < rates.rho[0])
        still = engine.stationary(replace(rates, inflow=np.zeros((n, D))))
        assert close(still["pi"][0], 1.0, 0, atol=1e-12) and close(still["pi"][1:], 0.0, 0, atol=1e-12)
        assert close(still["per_year"], 0.0, 0, atol=1e-12) and close(still["omega"], 0.0, 0, atol=1e-12)


def test_three_in_a_line_lasting_is_the_hypoexponential():
    """You - A - B, new, nothing ends, B carries it: you are reached within the year when B has infected A and A you,
    1 - (b exp(-a) - a exp(-b)) / (b - a). And a triangle is its own closed form, the same whichever of the two
    partners is numbered first."""
    rng = np.random.default_rng(14)
    a, b = rng.uniform(0.05, 3, D), rng.uniform(3.5, 9, D)                     # B to A, A to you
    line = make_group(3, {(0, 1): (b, rng.uniform(0, 5, D)), (1, 2): (a, rng.uniform(0, 5, D))}, 0.0)
    got = engine.replay(seeded(line, person_seed(line, 2)))
    assert close(got["K"][0], 1 - (b * np.exp(-a) - a * np.exp(-b)) / (b - a), rtol=1e-10)
    assert np.array_equal(got["logV0"], np.zeros((1, D))) and np.array_equal(got["A0"], np.zeros((1, D)))

    c1, c2, g = rng.uniform(0.05, 2, D), rng.uniform(0.05, 2, D), rng.uniform(2.5, 6, D)     # A to you, B to you, A to B
    back = rng.uniform(0, 5, D)
    triangle = make_group(3, {(0, 1): (c1, back), (0, 2): (c2, back), (2, 1): (g, back)}, 0.0)
    relabelled = make_group(3, {(0, 2): (c1, back), (0, 1): (c2, back), (1, 2): (g, back)}, 0.0)
    escape = np.exp(-(c1 + g)) + g * np.exp(-(c1 + c2)) * (1 - np.exp(-(g - c2))) / (g - c2)    # A alone all year, or B joined in at some point
    first = engine.replay(seeded(triangle, person_seed(triangle, 1)))["K"][0]
    assert close(first, 1 - escape, rtol=1e-10)
    assert close(engine.replay(seeded(relabelled, person_seed(relabelled, 2)))["K"][0], first, rtol=1e-10)


def test_carry_matches_the_worked_three_person_case_and_first_passage_at_small_inflow():
    """You and B are new, B and C established, C has outside partners. `carry` for C's seed is the time the pair B-C
    spends in each of its states (only C, both, only B) times the reach from that state once you are there, six
    closed forms. It is 0 when no partnership is new; `flow * carry` is what the pair holds today reaching you, ever,
    to first order in the inflow; and with telling it can be negative, which the engine does not clip."""
    rng = np.random.default_rng(15)
    u, a, a2 = rng.uniform(0.3, 6, D), rng.uniform(0.3, 6, D), rng.uniform(0.3, 6, D)       # B to you, C to B, B to C
    rB, rC = rng.uniform(0.5, 3, D), rng.uniform(0.5, 3, D)
    edges, ages = {(0, 1): (u, rng.uniform(0.3, 6, D)), (1, 2): (a, a2)}, {(1, 2): 10.0}
    base = make_group(3, edges, [rng.uniform(0.5, 3, D), rB, rC], ages=ages)
    k = rB + rC - a2 * rC / (a2 + rB)
    t_c = 1 / (a + rC - a * rB / k)                                                          # years with only C infected, from C's seed, B-C alone
    t_bc = t_c * a / k
    t_b = t_bc * rC / (a2 + rB)
    x_bc = (u + rC * u / (u + a2 + rB)) / (u + rB + rC - rB * a / (a + rC) - rC * a2 / (u + a2 + rB))   # reach from "both", you now in the group
    x_c = a / (a + rC) * x_bc
    x_b = (u + a2 * x_bc) / (u + a2 + rB)
    rates = seeded(base, person_seed(base, 2))
    assert close(engine.carry(rates)[0], t_c * x_c + t_bc * x_bc + t_b * x_b, rtol=1e-10)

    settled = make_group(3, edges, [1.0, rB, rC], ages={(0, 1): 4.0, (1, 2): 10.0})
    assert np.array_equal(engine.carry(seeded(settled, person_seed(settled, 2))), np.zeros((1, D)))
    fresh = make_group(3, edges, [1.0, rB, rC])
    assert np.array_equal(engine.carry(seeded(fresh, person_seed(fresh, 2))), np.zeros((1, D)))

    f = 0.001
    open_ = make_group(3, edges, [1.0, rB, rC], ages=ages, inflow=[0.0, 0.0, f])
    open_ = seeded(open_, person_seed(open_, 2, flow=f * (1 - (f / rC) / (1 + f / rC))))
    exact = engine.first_passage(open_, start=engine.today(open_)["start"], years=None, inflow=False)
    assert close(open_.seeds[0].flow * engine.carry(open_)[0], exact, rtol=0.01)
    assert not close(open_.seeds[0].flow * engine.carry(open_)[0], exact, rtol=1e-5)        # first order, not exact

    # you - A and A - B established, A - C new, C diagnosed fast: with telling, C gets everyone treated before B's infection reaches you
    telling = make_group(4, {(0, 1): 2.0, (1, 2): 3.0, (1, 3): 40.0}, [1.0, 1.0, 1.0, 20.0], ages={(0, 1): 5.0, (1, 2): 5.0},
                         delta=[0.0, 0.0, 0.0, 19.0], tell=True, D=2)
    telling = seeded(telling, person_seed(telling, 2), person_seed(telling, 3))
    old = np.nan_to_num(telling.age) > 0
    _, at, Q_old, x_old = dense_reach(telling, 0, telling.seeds[0], hazards_on=old)
    _, _, _, x = dense_reach(telling, 0, telling.seeds[0])
    years = np.linalg.solve(-Q_old.T, np.eye(len(at))[at[(True, frozenset())]])
    got, of_the_newcomer = engine.carry(telling)
    assert close(got, years @ (x - x_old), rtol=1e-10)
    assert close(got, -0.39, 0, atol=0.01)
    assert not of_the_newcomer.any()                                           # C was not in the group before the day: C's part is the stock
    reach_without, reach_with = engine.reach(telling.without([3]))[0], engine.reach(telling)[0]
    assert close(reach_without, 0.636, 0, atol=1e-3) and close(reach_with, 0.104, 0, atol=1e-3)


def test_replay_of_a_pair_is_the_closed_form_with_and_without_removal():
    """A pair together T years, hazard h, removal mu: S(t) = h / (h + mu) (1 - exp(-(h + mu) t)) is the chance of having
    been reached by t; the replay's logV0 is log(1 - S(T)), K is (S(T + 1) - S(T)) / (1 - S(T)), and A is the integral
    of S. A partner known to carry it gives 1 - exp(-h) at every T and h, also where S(T) is 1 to the last digit; and
    where nothing, or less than a normal double can hold, survives a stretch, the replay raises."""
    rng = np.random.default_rng(16)
    h = rng.uniform(0.02, 3, D)
    A = lambda t, mu: h / (h + mu) * (t + np.expm1(-(h + mu) * t) / (h + mu))
    # 1 - S(t) and (S(T + years) - S(T)) / (1 - S(T)), each written without the subtraction that loses the digits
    unreached = lambda t, mu: (mu + h * np.exp(-(h + mu) * t)) / (h + mu)
    this_year = lambda T, mu, years=1.0: h * -np.expm1(-(h + mu) * years) / (mu * np.exp((h + mu) * T) + h)

    def pair(hazard, mu, T, D=D):
        base = make_group(2, {(0, 1): hazard}, mu, ages={(0, 1): T}, D=D)
        return seeded(base, person_seed(base, 1, stock=1.0))

    for mu in (0.0, 0.5, rng.uniform(0.1, 2, D)):
        for T in (0, 2, 10):
            got = engine.replay(pair(h, mu, T))
            assert close(np.exp(got["logV0"][0]), unreached(T, mu), rtol=1e-10)
            assert close(got["K"][0], this_year(T, mu), rtol=1e-10)
            assert close(got["A0"][0], A(T, mu), rtol=1e-10, atol=1e-15)
            assert close(got["A1"][0], A(T + 1, mu), rtol=1e-10)
        assert close(engine.replay(pair(h, mu, 2), years=8 / 12)["K"][0], this_year(2, mu, 8 / 12), rtol=1e-10)

    for hazard, T in [(0.03, 0), (0.03, 10), (4.0, 10), (1.5, 30), (50.0, 10), (3.0, 2), (h, 30), (1e-9, 0), (1e-9, 10)]:
        known = pair(hazard, 0.0, T)
        tables = pattern(known)
        risk = -np.expm1(-engine.year_risk([tables], np.ones((1, D)))["first"])
        assert np.all(np.isfinite(tables["K"])) and np.all(np.isfinite(risk))
        assert close(tables["K"][0], -np.expm1(-hazard), rtol=1e-10)
        assert close(risk, -np.expm1(-hazard), rtol=1e-10)                # also at one in a billion: the risk is not formed as 1 - escape
        assert close(tables["logV0"][0], -hazard * T, rtol=1e-10, atol=1e-15)
    for hazard in (100.0, 72.0):                                           # exp(-1000) is 0; exp(-720) is there, below the smallest normal number
        with pytest.raises(FloatingPointError, match="member 1"):
            engine.replay(pair(hazard, 0.0, 10))

    # telling acts on curable infections only: the replay reads neither `tell` nor the deltas
    quiet = make_group(3, {(0, 1): h, (1, 2): 2 * h}, 0.5, ages={(0, 1): 2.0, (1, 2): 2.0})
    quiet = seeded(quiet, person_seed(quiet, 2))
    told = replace(quiet, tell=True, delta=0.4 * quiet.rho, seeds=[replace(quiet.seeds[0], delta=0.4 * quiet.seeds[0].rho)])
    for name, table in engine.replay(quiet).items():
        assert np.array_equal(engine.replay(told)[name], table), name

    # the flow tables are the integral of the chance of having been reached: three in a line, by quadrature
    a, b, T = 0.8, 2.1, 2.0
    line = make_group(3, {(0, 1): b, (1, 2): a}, 0.0, ages={(0, 1): T, (1, 2): T}, D=1)
    got = engine.replay(seeded(line, person_seed(line, 2)))
    assert abs(got["A0"][0, 0] - quad(lambda t: hypo(a, b, t), 0, T, epsabs=1e-14)[0]) < 1e-12
    assert abs(got["A1"][0, 0] - quad(lambda t: hypo(a, b, t), 0, T + 1, epsabs=1e-14)[0]) < 1e-12


def test_the_back_dated_prior_reaches_todays_figure_and_stays_within_the_stated_distance_of_the_exact_pair():
    """`backdate` gives the entry value from which stock and inflow arrive at today's figure p: carried == p where
    neither limit binds, above p where the entry is floored at 0, below where it is capped at p. And the replay run
    from it, against the exact two-person process integrated here (partner susceptible or infected, you not yet
    reached), keeps the distances written down beforehand, back-dated and not."""
    rng = np.random.default_rng(17)
    p, a = rng.uniform(0.05, 0.6, 400), 10.0
    for rho in (0.0, 0.5):
        grow = a if rho == 0 else np.expm1(rho * a) / rho
        f = np.maximum(rho * p + rng.uniform(-0.5, 1.5, 400) * p / grow, 0.0)  # around what the stock loses: below, a little above, far above
        got = engine.backdate(p, f, rho, a)
        raw = p - (f - rho * p) * grow
        free, floored, capped = (raw >= 0) & (raw <= p), raw < 0, raw > p
        assert free.sum() > 20 and floored.sum() > 20 and (capped.sum() > 20 or rho == 0)
        assert np.all(got["entry"] >= 0) and np.all(got["entry"] <= p)
        assert close(got["carried"][free], p[free], rtol=1e-12)
        assert np.all(got["carried"][floored] > p[floored]) and np.all(got["entry"][floored] == 0)
        assert np.all(got["carried"][capped] < p[capped]) and np.all(got["entry"][capped] == p[capped])
        new = engine.backdate(p, f, rho, 0.0)
        assert np.array_equal(new["entry"], p) and np.array_equal(new["carried"], p)
    assert close(engine.backdate(0.13, 0.02 * (1 - 0.13), 0.0, 10.0)["carried"], 0.174, rtol=1e-3)
    assert close(engine.backdate(0.40, 0.05 * (1 - 0.05 / 0.55), 0.5, 10.0)["carried"], 0.093, rtol=1e-3)

    def exact(p_entry, lam, h, a, rho):
        """P(reached in (a, a + 1] | not by a): the partner catches it at lam while susceptible, loses it at rho, passes it at h."""
        rhs = lambda t, y: [-lam * y[0] + rho * y[1], lam * y[0] - (rho + h) * y[1]]
        sol = solve_ivp(rhs, [0, a + 1], [1 - p_entry, p_entry], t_eval=[a, a + 1], rtol=1e-11, atol=1e-14)
        return 1 - sol.y[:, 1].sum() / sol.y[:, 0].sum()

    def replayed(p_entry, f, h, a, rho):
        base = make_group(2, {(0, 1): h}, rho, ages={(0, 1): a}, D=1)
        rates = seeded(base, person_seed(base, 1, stock=p_entry, flow=f))
        return -np.expm1(-engine.year_risk([pattern(rates)], np.ones((1, 1)))["first"])[0]

    # today's figure, the partner's rate from outside, the hazard to you, years together, removal;
    # then what was written down: entry, carried, not back-dated / exact, back-dated / exact
    table = [(0.13, 0.008, 0.03, 10, 0.0, 0.060, 0.130, 1.46, 0.98),
             (0.13, 0.008, 0.03, 2, 0.0, 0.116, 0.130, 1.10, 1.00),
             (0.13, 0.02, 0.03, 10, 0.0, 0.0, 0.174, 1.53, 0.94),
             (0.13, 0.008, 0.4, 10, 0.0, 0.060, 0.130, 0.94, 0.88),
             (0.25, 0.25 * 0.5 / 0.75, 1.4, 10, 0.5, 0.25, 0.250, 0.78, 0.78),
             (0.40, 0.05, 1.4, 10, 0.5, 0.40, 0.093, 0.92, 0.92)]
    for p, lam, h, a, rho, entry, carried, plain, dated in table:
        f = lam * (1 - (lam / (lam + rho) if rho > 0 else p))                 # the inflow at the person's present partner count
        got = engine.backdate(p, f, rho, a)
        assert abs(got["entry"] - entry) < 6e-4 and abs(got["carried"] - carried) < 6e-4
        level = lam / (lam + rho)                                             # the exact process's own entry value that carries p today, if there is one
        truth = exact(float(np.clip(level + (p - level) * np.exp((lam + rho) * a), 0.0, p)), lam, h, a, rho)
        assert abs(replayed(p, f, h, a, rho) / truth - plain) < 0.01
        assert abs(replayed(float(got["entry"]), f, h, a, rho) / truth - dated) < 0.01


def test_a_protected_relay_passes_nothing_on_and_the_patterns_give_the_exact_line():
    """You - A - B, lasting, B carried it with chance p when the group formed T years ago, A protected with chance v
    (all or nothing). Enumerating the two patterns, each weighed by its chance of not having reached you so far, is
    the exact (1 - v) p (S(T + 1) - S(T)) / (1 - (1 - v) p S(T)); with an inflow to B as well, each pattern's chance of
    not having reached you so far holds exp(-flow x A), in `U0` and in the weights; and a person on treatment who may or
    may not be suppressed is the same kind of two-way alternative."""
    rng = np.random.default_rng(18)
    a, b, p, f = rng.uniform(0.05, 1.2, D), rng.uniform(1.5, 4, D), rng.uniform(0.05, 0.9, D), rng.uniform(0.02, 0.3, D)
    for T in (0, 2, 10):
        base = make_group(3, {(0, 1): b, (1, 2): a}, 0.0, ages={(0, 1): T, (1, 2): T})
        whole = seeded(base, person_seed(base, 2, stock=p))
        cut = whole.without([1])
        assert cut.n == 1 and cut.seeds == []
        S0, S1 = hypo(a, b, T), hypo(a, b, T + 1)
        for v in (0.0, 1.0, rng.uniform(0.1, 0.9, D)):
            v = np.broadcast_to(v, (D,))
            got = engine.year_risk([pattern(cut), pattern(whole)], [v, 1 - v])
            assert close(-np.expm1(-got["first"]), (1 - v) * p * (S1 - S0) / (1 - (1 - v) * p * S0), rtol=1e-10, atol=1e-300)
            assert close(got["U0"], v + (1 - v) * (1 - p * S0), rtol=1e-12)
            assert close(got["intro"], (1 - v) * p * (S1 - S0) / (1 - (1 - v) * p * S0), rtol=1e-10, atol=1e-300)
        alone = engine.year_risk([pattern(whole)], np.ones((1, D)))
        assert close(-np.expm1(-alone["first"]), p * (S1 - S0) / (1 - p * S0), rtol=1e-10)
        # B also catches it at f a year since the group formed: each pattern's chance of not having reached you holds exp(-f A)
        v = rng.uniform(0.1, 0.9, D)
        flowing = seeded(base, person_seed(base, 2, stock=p, flow=f))
        u0, u1 = (1 - p * S0) * np.exp(-f * hypo_years(a, b, T)), (1 - p * S1) * np.exp(-f * hypo_years(a, b, T + 1))
        got = engine.year_risk([pattern(flowing.without([1])), pattern(flowing)], [v, 1 - v])
        assert close(got["U0"], v + (1 - v) * u0, rtol=1e-12)
        assert close(got["first"], -np.log((v + (1 - v) * u1) / (v + (1 - v) * u0)), rtol=1e-10)
        in_the_year = p * (S1 - S0) / (1 - p * S0) + f * (hypo_years(a, b, T + 1) - hypo_years(a, b, T))
        assert close(got["intro"], (1 - v) * u0 * in_the_year / (v + (1 - v) * u0), rtol=1e-10)
        nobody = engine.year_risk([pattern(cut)], np.ones((1, D)))
        assert np.array_equal(nobody["first"], np.zeros(D)) and np.array_equal(nobody["U0"], np.ones(D))

    untreated, suppressed, share, T = rng.uniform(0.02, 0.5, D), rng.uniform(0.0005, 0.01, D), rng.uniform(0.5, 0.95, D), 2.0
    tables = []
    for hazard in (untreated, suppressed):
        base = make_group(2, {(0, 1): hazard}, 0.0, ages={(0, 1): T})
        tables.append(pattern(seeded(base, person_seed(base, 1, stock=1.0))))
    w = np.array([1 - share, share])
    reached = lambda t: np.array([-np.expm1(-untreated * t), -np.expm1(-suppressed * t)])
    got = engine.year_risk(tables, w)
    assert close(-np.expm1(-got["first"]), (w * (reached(T + 1) - reached(T))).sum(0) / (1 - (w * reached(T)).sum(0)), rtol=1e-10)
    assert close(got["U0"], (w * (1 - reached(T))).sum(0), rtol=1e-12)

    # a pair, the partner carrying it with chance p on entering and catching it at f a year since: U0 = (1 - p S(T)) exp(-f A(T))
    h = rng.uniform(0.05, 1.5, D)
    base = make_group(2, {(0, 1): h}, 0.0, ages={(0, 1): T})
    got = engine.year_risk([pattern(seeded(base, person_seed(base, 1, stock=p, flow=f)))], np.ones((1, D)))
    years_reaching = lambda t: t + np.expm1(-h * t) / h
    assert close(got["U0"], (1 - p * -np.expm1(-h * T)) * np.exp(-f * years_reaching(T)), rtol=1e-12)
    # and the cumulative hazard keeps its digits where the risk is 1 to the last one: an inflow of 80 a year, nothing carried in
    got = engine.year_risk([pattern(seeded(base, person_seed(base, 1, flow=80.0)))], np.ones((1, D)))
    assert close(got["first"], 80 * (years_reaching(T + 1) - years_reaching(T)), rtol=1e-10) and np.any(got["first"] > 40)


def test_lumped_clearance_is_the_reciprocal_of_the_mean_duration():
    """With weights proportional to entry x duration, sum(q / dur) is 1 / sum(e dur) for e normalised; the lasting form
    is proportional to entry alone; weights are uniform where nothing can enter; one compartment has weight 1 even
    where its duration is nan; and with several sites a nan duration counts for nothing at a site that cannot be
    infected and raises at one that can, never uniform weights."""
    rng = np.random.default_rng(19)
    e, dur = rng.uniform(0, 1, (3, D)), rng.uniform(0.04, 1.4, (3, D))
    q = engine.site_weights(e, dur)
    assert close(q.sum(0), 1.0, rtol=1e-12)
    assert close((q / dur).sum(0), 1 / (e / e.sum(0) * dur).sum(0), rtol=1e-12)
    assert close(engine.site_weights(e), e / e.sum(0), rtol=1e-12)
    nothing = e.copy()
    nothing[:, :5] = 0.0
    for got in (engine.site_weights(nothing, dur), engine.site_weights(nothing)):
        assert np.array_equal(got[:, :5], np.full((3, 5), 1 / 3))
        assert close(got[:, 5:].sum(0), 1.0, rtol=1e-12)
    one = engine.site_weights(np.zeros((1, D)), np.full((1, D), np.nan))
    assert np.array_equal(one, np.ones((1, D)))
    assert np.array_equal(engine.site_weights(np.full((1, D), 0.3), np.full((1, D), np.nan)), np.ones((1, D)))
    assert np.all(np.isfinite((one * rng.uniform(1, 9, (1, D))).sum(0)))
    # several sites: a duration is not read at a site that cannot be infected, and a missing one at a site that can is refused
    closed = np.array([[0.0, 0.2], [0.3, 0.5], [0.0, 0.0]])
    missing = np.array([[0.1, 0.04], [0.2, 0.5], [np.nan, np.nan]])
    assert close(engine.site_weights(closed, missing), [[0.0, 0.2 * 0.04 / 0.258], [1.0, 0.25 / 0.258], [0.0, 0.0]], rtol=1e-12)
    with pytest.raises(ValueError, match="site_weights"):
        engine.site_weights(np.array([[0.2], [0.5], [0.3]]), np.array([[0.04], [0.5], [np.nan]]))


def test_reach_is_bounded_and_monotone():
    """Reach is a probability with and without telling. Without telling, more encounters, more inflow and one more
    partnership never lower the flow-times-reach total, and the same inflow one hop further out never adds more."""
    rng = np.random.default_rng(20)
    for n in (3, 4, 5):
        factor, own = rng.uniform(0.2, 3, (n, D)), rng.uniform(0.3, 6, (n, D))
        flow = rng.uniform(0, 0.4, (n, D))
        nonpartner = rng.uniform(0.2, 8, D)

        def with_seeds(rates):
            both = lambda j: (site_seed(rates, j, factor[j], own[j], 0.5 * own[j], flow=flow[j]), person_seed(rates, j))
            return seeded(rates, *[s for j in range(1, n) for s in both(j)])

        for tell in (True, False):
            rates = with_seeds(random_group(rng, n, tell=tell))
            R = engine.reach(rates)
            assert R.shape == (2 * (n - 1), D) and np.all(R >= 0) and np.all(R <= 1 + 1e-12)
        total = lambda r: sum(s.flow * R for s, R in zip(r.seeds, engine.reach(r)))
        apart = next((i, j) for i in range(n) for j in range(i + 1, n) if np.isnan(rates.age[i, j]))
        eta = rates.eta.copy()
        eta[apart], eta[apart[::-1]] = nonpartner, 0.6 * nonpartner
        age = rates.age.copy()
        age[apart] = age[apart[::-1]] = 0.0
        joined = with_seeds(replace(rates, eta=eta, age=age, seeds=[]))
        busier = with_seeds(replace(rates, eta=1.7 * rates.eta, seeds=[]))
        assert np.all(engine.reach(joined) >= R - 1e-12) and np.any(engine.reach(joined) > R + 1e-6)
        assert np.all(engine.reach(busier) >= R - 1e-12) and np.any(engine.reach(busier) > R + 1e-6)
        assert np.all(total(joined) >= total(rates) - 1e-12) and np.all(total(busier) >= total(rates) - 1e-12)
        more = seeded(rates, *[replace(s, flow=1.3 * s.flow) for s in rates.seeds])
        assert np.all(total(more) >= total(rates))
    h, rho = rng.uniform(0.2, 9, D), rng.uniform(0.4, 5, D)
    line = make_group(4, {(0, 1): h, (1, 2): h, (2, 3): h}, [rho] * 4)
    R = engine.reach(seeded(line, *[person_seed(line, j) for j in (1, 2, 3)]))
    assert np.all(R[1] < R[0]) and np.all(R[2] < R[1])


def test_what_has_no_way_to_you_is_never_below_zero():
    """A direction of a partnership with no hazard (an act that passes an infection one way only) leaves seeds that
    cannot reach you beside seeds that can. Their reach, and everything built on it, is at or above 0 and not the
    -1e-14 a linear solve leaves: a risk -log1p(-stock x reach) is never negative. You - A - B - C established, B unable
    to infect A, and D, new, who can infect you; forty random groups in which a third of the directions carry
    nothing, for the replay's tables; and the joint chain with a member who can never be infected."""
    rng = np.random.default_rng(120)
    h, zero = lambda: rng.uniform(0.2, 20, D), np.zeros(D)
    for tell in (False, True):
        base = make_group(5, {(0, 1): (h(), h()), (1, 2): (zero, h()), (2, 3): (h(), h()), (0, 4): (h(), zero)}, [rng.uniform(0.3, 4, D) for _ in range(5)],
                          ages={(0, 1): 3.0, (1, 2): 6.0, (2, 3): 6.0}, delta=[0.0] + [rng.uniform(0, 0.3, D) for _ in range(4)], tell=tell)
        rates = seeded(base, *[person_seed(base, j) for j in (1, 2, 3, 4)])
        R, lumped = engine.reach(rates), engine.reach_lumped(rates)
        assert np.all(R[[0, 3]] > 0.01) and np.all(R >= 0) and np.all(R[1:3] < 1e-12) and np.all(R <= 1)
        assert np.all(lumped >= 0) and np.all(lumped[2:4] < 1e-12) and np.all(lumped <= 1)
        assert np.all(-np.log1p(-0.2 * R) >= 0)
        if not tell:
            assert np.all(engine.carry(rates) >= 0)
        assert np.all(engine.replay(rates)["logV0"] <= 0)
        only_they = np.zeros((16, D))
        only_they[[2, 4, 6]] = 1 / 3                        # B, C or both infected: neither has a way to you
        ever = engine.first_passage(rates, start=only_they, years=None, inflow=False)
        assert np.all(ever >= 0) and np.all(ever < 1e-12)
        assert np.all(engine.first_passage(rates, start=only_they, inflow=False) >= 0)

    for _ in range(40):
        n = int(rng.integers(3, 6))
        base = random_group(rng, n, extra=[(1, n - 1)])
        eta, age = base.eta.copy(), base.age.copy()
        eta[rng.random((n, n)) < 0.35] = 0.0
        for i, j in zip(*np.nonzero(np.triu(~np.isnan(age)))):
            age[i, j] = age[j, i] = rng.choice([0.0, 2.0, 10.0])
        base = replace(base, eta=eta, age=age, rho=base.rho * rng.choice([0.0, 0.3, 1.0]))
        tables = engine.replay(seeded(base, *[person_seed(base, j) for j in range(1, n)]))
        assert np.all(tables["logV0"] <= 0) and np.all(tables["K"] >= 0) and np.all(tables["K"] <= 1)
        assert np.all(tables["A0"] >= 0) and np.all(tables["A1"] >= tables["A0"])

    # the joint chain: a member whom nobody can infect, and who has no outside partners, is infected none of the time
    for n in (3, 4, 5):
        rates = random_group(rng, n)
        eta, inflow = rates.eta.copy(), rates.inflow.copy()
        eta[n - 1], inflow[n - 1] = 0.0, 0.0
        st = engine.stationary(replace(rates, eta=eta, inflow=inflow))
        assert np.all(st["pi"] >= 0) and np.all(st["infected"] >= 0) and np.all(st["infected"][n - 1] < 1e-12)


def test_path_product_equals_reach_for_a_pair_and_is_below_it_on_a_line():
    """The product of h / (h + rho) along the path is a pair's reach exactly. On a line it is below the chain: a relay
    who clears it can be infected again by a source that outlasts them, and the product leaves that second chance out.
    With two ways round it adds the paths, and never passes 1; in a group of five every path that visits nobody twice
    is counted once."""
    rng = np.random.default_rng(21)
    h, rho, own = rng.uniform(0.2, 20, D), [rng.uniform(0.3, 6, D) for _ in range(3)], rng.uniform(0.3, 6, D)
    pair = make_group(2, {(0, 1): h}, rho[:2])
    pair = seeded(pair, site_seed(pair, 1, 0.5, own), person_seed(pair, 1))
    assert close(engine.path_product(pair), engine.reach(pair), rtol=1e-12)
    assert close(engine.path_product(pair)[0], 0.5 * h / (0.5 * h + own), rtol=1e-12)

    g = rng.uniform(0.2, 20, D)
    line = make_group(3, {(0, 1): h, (1, 2): g}, rho)
    line = seeded(line, site_seed(line, 2, 0.5, own), person_seed(line, 1))
    got = engine.path_product(line)
    assert close(got[0], 0.5 * g / (0.5 * g + own) * h / (h + rho[1]), rtol=1e-12)
    assert np.all(got[0] < engine.reach(line)[0])
    assert close(got[1], h / (h + rho[1]), rtol=1e-12)

    step = lambda hazard, r: hazard / (hazard + r)
    triangle = make_group(3, {(0, 1): h, (1, 2): g, (0, 2): 3 * h}, rho)
    triangle = seeded(triangle, person_seed(triangle, 2))
    two_ways = step(3 * h, rho[2]) + step(g, rho[2]) * step(h, rho[1])
    assert np.any(two_ways > 1) and np.any(two_ways < 1)
    assert close(engine.path_product(triangle)[0], np.minimum(two_ways, 1.0), rtol=1e-12)

    # five in a line, you - 1 - 2 - 3 - 4, and 2 - 4 as well: every path that visits nobody twice, each step by its own rates
    into = {pair: rng.uniform(0.05, 2, D) for pair in [(0, 1), (1, 2), (2, 3), (3, 4), (2, 4)]}        # the hazard into the lower-numbered of the two
    rho5 = [rng.uniform(2, 6, D) for _ in range(5)]
    five = make_group(5, {pair: (hazard, rng.uniform(0.05, 2, D)) for pair, hazard in into.items()}, rho5)
    five = seeded(five, person_seed(five, 4), person_seed(five, 3))
    home = step(into[1, 2], rho5[2]) * step(into[0, 1], rho5[1])                                      # from 2 to you
    back = five.eta[4, 3]                                                                             # from 3 out to 4, and then 4 to 2
    got = engine.path_product(five)
    assert close(got[0], (step(into[2, 4], rho5[4]) + step(into[3, 4], rho5[4]) * step(into[2, 3], rho5[3])) * home, rtol=1e-12)
    assert close(got[1], (step(into[2, 3], rho5[3]) + step(back, rho5[3]) * step(into[2, 4], rho5[4])) * home, rtol=1e-12)


def test_todays_distribution_is_the_stationary_one_when_nothing_is_new_and_the_priors_when_everything_is():
    """Every partnership established: today's distribution is the joint stationary one given you uninfected, and `p`
    the chance of that. Every partnership new: the product of the joining members' priors, and p = 1. You and B new,
    B and C established: the stationary distribution of the pair B-C alone, written out here. Two established couples
    that only a new partnership joins are each at their own stationary state, with telling too."""
    rng = np.random.default_rng(22)
    for n, tell in [(2, False), (3, True), (4, False), (4, True)]:
        rates = random_group(rng, n, tell=tell, age=3.0, extra=[(1, 3)] if n == 4 else [])
        got = engine.today(rates)
        assert got["start"].shape == (2 ** (n - 1), D)
        for d in (0, 7, D - 1):
            pi = dense_pi(joint_of(rates, d))
            assert close(got["p"][d], pi[0::2].sum(), rtol=1e-10)
            assert close(got["start"][:, d], pi[0::2] / pi[0::2].sum(), rtol=1e-10, atol=1e-15)

        new = random_group(rng, n, tell=tell)
        got = engine.today(new)
        for u in range(2 ** (n - 1)):
            want = np.prod([new.prior[j] if u >> (j - 1) & 1 else 1 - new.prior[j] for j in range(1, n)], axis=0)
            assert close(got["start"][u], want, rtol=1e-12)
        assert np.array_equal(got["p"], np.ones(D))

    # a new partnership between two people who each have an established one has carried nothing yet
    triangle = make_group(3, {pair: (rng.uniform(0.2, 8, D), rng.uniform(0.2, 8, D)) for pair in [(0, 1), (0, 2), (1, 2)]},
                          [rng.uniform(0.5, 4, D) for _ in range(3)], ages={(0, 1): 3.0, (0, 2): 3.0}, inflow=[rng.uniform(0, 0.5, D) for _ in range(3)],
                          prior=[0.0, 0.3, 0.3])
    got = engine.today(triangle)
    apart = triangle.eta.copy()
    apart[1, 2] = apart[2, 1] = 0.0
    for d in (0, D - 1):
        pi = dense_pi(joint_of(replace(triangle, eta=apart), d))
        assert close(got["start"][:, d], pi[0::2] / pi[0::2].sum(), rtol=1e-10) and close(got["p"][d], pi[0::2].sum(), rtol=1e-10)

    a, a2, rB, rC, f = rng.uniform(0.3, 6, D), rng.uniform(0.3, 6, D), rng.uniform(0.5, 3, D), rng.uniform(0.5, 3, D), rng.uniform(0.01, 0.5, D)
    rates = make_group(3, {(0, 1): 2.0, (1, 2): (a, a2)}, [1.0, rB, rC], ages={(1, 2): 10.0}, inflow=[0.3, 0.0, f], prior=[0.0, 0.4, 0.4])
    zero = np.zeros(D)
    # rows: neither, B only, C only, both. You are not there yet: your own inflow and the hazards of the new partnership play no part.
    Q = np.array([[-f, zero, f, zero],
                  [rB, -(rB + a2 + f), zero, a2 + f],
                  [rC, zero, -(rC + a), a],
                  [zero, rC, rB, -(rB + rC)]])
    balance = np.moveaxis(Q, 2, 0).swapaxes(1, 2).copy()
    balance[:, 3] = 1.0
    want = np.linalg.solve(balance, np.array([0.0, 0.0, 0.0, 1.0])[:, None])[..., 0].T
    got = engine.today(rates)
    assert close(got["start"], want, rtol=1e-11) and np.array_equal(got["p"], np.ones(D))

    # You - A and B - C established, A - B new, telling: the two couples have not met, so each is at its own stationary
    # state and a diagnosis in one clears nobody in the other. One chain over all four would have it do so.
    apart = random_group(rng, 4, tell=True, age=4.0)
    edges = {(0, 1): 4.0, (2, 3): 4.0, (1, 2): 0.0}
    eta, age = np.zeros((4, 4, D)), np.full((4, 4), np.nan)
    for (i, j), years in edges.items():
        eta[i, j], eta[j, i], age[i, j], age[j, i] = rng.uniform(0.2, 8, D), rng.uniform(0.2, 8, D), years, years
    apart = replace(apart, eta=eta, age=age)
    got = engine.today(apart)
    for d in (0, D - 1):
        couple = lambda i, j: dense_pi(dense_joint(apart.eta[np.ix_([i, j], [i, j], [d])][..., 0], apart.rho[[i, j], d], apart.delta[[i, j], d],
                                                   apart.inflow[[i, j], d], tell=True))
        yours, theirs = couple(0, 1), couple(2, 3)
        want = np.array([yours[2 * (u & 1)] / yours[0::2].sum() * theirs[u >> 1] for u in range(8)])
        assert close(got["p"][d], yours[0::2].sum(), rtol=1e-10) and close(got["start"][:, d], want, rtol=1e-10)
        old = np.nan_to_num(apart.age) > 0
        as_one = dense_pi(dense_joint(apart.eta[:, :, d] * old, apart.rho[:, d], apart.delta[:, d], apart.inflow[:, d], tell=True))
        assert not close(got["start"][:, d], as_one[0::2] / as_one[0::2].sum(), rtol=0.01)


def test_first_passage_matches_a_long_simulated_path():
    """Three in a line with telling and everyone's outside partners on: first passage, infections a year and the share
    of time infected from the chain, against one 150,000-year path simulated event by event here. On the path,
    first passage is the share of moments at which you are uninfected that are followed by an infection within a year."""
    eta = np.zeros((3, 3))
    eta[0, 1], eta[1, 0], eta[1, 2], eta[2, 1] = 1.7, 2.5, 2.5, 2.5
    rho, delta, inflow = np.array([1.2, 0.9, 1.4]), np.array([0.5, 0.3, 0.6]), np.array([0.15, 0.1, 0.4])
    rates = make_group(3, {(0, 1): (1.7, 2.5), (1, 2): 2.5}, list(rho), ages={(0, 1): 5.0, (1, 2): 5.0}, delta=list(delta), inflow=list(inflow),
                       tell=True, D=2)
    st = engine.stationary(rates)

    Q = dense_joint(eta, rho, delta, inflow, tell=True)
    moves = [[(m2, Q[m, m2]) for m2 in range(8) if m2 != m and Q[m, m2] > 0] for m in range(8)]
    rnd = random.Random(23)
    t, m, end = 0.0, 0, 150000.0
    caught, cleared = [], []
    while t < end:
        t += rnd.expovariate(-Q[m, m])
        pick = rnd.random() * -Q[m, m]
        for m2, rate in moves[m]:
            pick -= rate
            if pick < 0:
                break
        if m2 & 1 and not m & 1:
            caught.append(t)
        elif m & 1 and not m2 & 1:
            cleared.append(t)
        m = m2
    caught, cleared = np.array(caught), np.array(cleared)
    grid = np.arange(10.0, end - 2, 0.37)
    last_caught, last_cleared = np.searchsorted(caught, grid) - 1, np.searchsorted(cleared, grid) - 1
    infected = (last_caught >= 0) & (caught[np.maximum(last_caught, 0)] > np.where(last_cleared >= 0, cleared[np.maximum(last_cleared, 0)], -1.0))
    within_a_year = caught[np.minimum(last_caught + 1, len(caught) - 1)] <= grid + 1.0
    assert abs(within_a_year[~infected].mean() / engine.first_passage(rates)[0] - 1) < 0.03
    assert abs(len(caught) / end / st["per_year"][0] - 1) < 0.03
    assert abs(infected.mean() / st["infected"][0, 0] - 1) < 0.03


def test_first_passage_is_the_headline_where_there_is_no_group_and_is_between_zero_and_one():
    """Alone, first passage is 1 - exp(-inflow). In random groups it is a probability and rises with your own inflow;
    with telling and a start of its own it is the generator written out here, for a year, without the inflows, and
    "ever" (which needs them off). Nothing else is monotone: given that you are uninfected today, a higher hazard from A to you can LOWER it (you are
    then uninfected mostly when the group is clean). One such case is pinned so that nobody "fixes" it."""
    rng = np.random.default_rng(24)
    lam = rng.uniform(0.01, 3, D)
    alone = make_group(1, {}, [rng.uniform(0.5, 4, D)], inflow=[lam])
    assert close(engine.first_passage(alone), -np.expm1(-lam), rtol=1e-12)
    for n, tell, age in [(2, False, 3.0), (3, True, 3.0), (4, False, 0.0), (5, True, 3.0), (4, True, 0.0)]:
        rates = random_group(rng, n, tell=tell, age=age)
        fp = engine.first_passage(rates)
        assert np.all(fp >= 0) and np.all(fp <= 1)
        inflow = rates.inflow.copy()
        inflow[0] = 2 * inflow[0] + 0.05
        assert np.all(engine.first_passage(replace(rates, inflow=inflow)) > fp)

    # with telling, from a start of its own: one year with the inflows, 0.7 years without them, and "ever" without them,
    # against the transient part of the generator written out in this file
    rates = random_group(rng, 4, tell=True, age=3.0, extra=[(1, 3)])
    assert np.all(rates.inflow.sum(0) > 0.1)
    start = rng.dirichlet(np.ones(8), D).T
    year, part, ever = (engine.first_passage(rates, start=start), engine.first_passage(rates, start=start, years=0.7, inflow=False),
                        engine.first_passage(rates, start=start, years=None, inflow=False))
    for d in (0, 13, D - 1):
        on, off = joint_of(rates, d), joint_of(rates, d, inflow=np.zeros(4))
        assert close(year[d], 1 - start[:, d] @ expm_series(on[0::2, 0::2]) @ np.ones(8), rtol=1e-9)
        assert close(part[d], 1 - start[:, d] @ expm_series(0.7 * off[0::2, 0::2]) @ np.ones(8), rtol=1e-9)
        hit = off[np.arange(0, 16, 2), np.arange(1, 16, 2)]
        assert close(ever[d], start[1:, d] @ np.linalg.solve(-off[0::2, 0::2][1:, 1:], hit[1:]), rtol=1e-9)
    assert np.all(ever > part) and not close(year, engine.first_passage(rates, start=start, inflow=False), rtol=0.01)
    with pytest.raises(ValueError, match="inflow=False"):
        engine.first_passage(rates, years=None)

    def line(hazard_to_you):
        return make_group(3, {(0, 1): (hazard_to_you, 4.0), (1, 2): 4.0}, 1.0, ages={(0, 1): 5.0, (1, 2): 5.0}, inflow=[0.0, 0.0, 0.2], D=1)

    def by_hand(rates):
        Q = joint_of(rates, 0)
        pi = dense_pi(Q)
        start, among = pi[0::2] / pi[0::2].sum(), Q[0::2, 0::2]
        return 1 - start @ expm_series(among) @ np.ones(4)

    low, high = engine.first_passage(line(4.0))[0], engine.first_passage(line(16.0))[0]
    assert abs(low - 0.290) < 1e-3 and abs(high - 0.246) < 1e-3
    assert close(low, by_hand(line(4.0)), rtol=1e-9) and close(high, by_hand(line(16.0)), rtol=1e-9)
    assert engine.stationary(line(16.0))["per_year"][0] > engine.stationary(line(4.0))["per_year"][0]


def test_time_infected_is_the_closed_form_alone_and_the_stationary_share_in_a_group():
    """`stationary`'s `infected` is lam D / (1 + lam D) for a chain of one, and in a pair and a line of three the
    share of the stationary distribution in which that member is infected, from a generator written out here.
    Shortening your own infections lowers your time infected while your infections a year go UP: you are uninfected,
    and exposed to your partner, for more of the year."""
    rng = np.random.default_rng(50)
    lam, dur = rng.uniform(0.01, 3, D), rng.uniform(0.05, 2, D)
    alone = engine.stationary(make_group(1, {}, [1 / dur], inflow=[lam]))
    assert alone["infected"].shape == (1, D) and close(alone["infected"][0], lam * dur / (1 + lam * dur), rtol=1e-12)
    for n, tell in [(2, False), (2, True), (3, False), (3, True)]:
        edges = {(i, i + 1): (rng.uniform(0.2, 8, D), rng.uniform(0.2, 8, D)) for i in range(n - 1)}
        rho = [rng.uniform(0.5, 4, D) for _ in range(n)]
        rates = make_group(n, edges, rho, ages={pair: 4.0 for pair in edges}, delta=[0.6 * r for r in rho],
                           inflow=[rng.uniform(0, 0.5, D) for _ in range(n)], tell=tell)
        got = engine.stationary(rates)
        for d in (0, 11, D - 1):
            pi = dense_pi(joint_of(rates, d))
            assert close(got["pi"][:, d], pi, rtol=1e-10, atol=1e-15)
            for i in range(n):
                assert close(got["infected"][i, d], sum(pi[m] for m in range(1 << n) if m >> i & 1), rtol=1e-10)
    pair = lambda own_duration: engine.stationary(make_group(2, {(0, 1): 3.0}, [1 / own_duration, 1.0], ages={(0, 1): 5.0}, inflow=[0.0, 0.3], D=1))
    slow, quick = pair(1.0), pair(0.25)
    assert quick["infected"][0, 0] < slow["infected"][0, 0] and quick["per_year"][0] > slow["per_year"][0]
    assert abs(slow["per_year"][0] - 0.33) < 0.005 and abs(quick["per_year"][0] - 0.48) < 0.005
    assert abs(slow["infected"][0, 0] - 0.33) < 0.005 and abs(quick["infected"][0, 0] - 0.12) < 0.005


# ------------------------------------------------------------------------------------------------------------------
# The engine beyond the closed forms: groups, sites and histories against chains written out here
# ------------------------------------------------------------------------------------------------------------------

def test_group_reach_and_carry_are_the_chain_written_out_state_by_state():
    """In groups of three to five, with seeds that have rates of their own and with and without telling, `reach` is
    the absorbing probability of the reach chain written out in this file, and `carry` the time the chain without
    the new partnerships spends in each state times the reach that the new partnerships add from there. The groups
    have established partnerships among the others and a new one that opens a way to you, so that both parts of
    `carry` count: the time while the seed lasts, and the time after it has ended with others still infected."""
    rng = np.random.default_rng(101)
    after_the_seed = []
    for n, tell, new in [(3, False, [(0, 1)]), (3, True, [(0, 1)]), (4, False, [(0, 1)]), (4, True, [(1, 3)]), (5, True, [(0, 1), (1, 4)])]:
        base = random_group(rng, n, tell=tell, age=6.0, extra=[(1, n - 1), (2, n - 1)] if n > 3 else [(1, 2)])
        age = base.age.copy()
        for pair in new:
            age[pair] = age[pair[::-1]] = 0.0
        base = replace(base, age=age)
        own = rng.uniform(0.3, 6, (n, D))
        both = lambda j: (site_seed(base, j, rng.uniform(0.2, 3, D), own[j], 0.5 * own[j]), person_seed(base, j))
        rates = seeded(base, *[s for j in range(1, n) for s in both(j)])
        R, C = engine.reach(rates), engine.carry(rates)
        old = np.nan_to_num(rates.age) > 0
        for d in (0, D - 1):
            for s, seed in enumerate(rates.seeds):
                want, at, _, x = dense_reach(rates, d, seed)
                assert close(R[s, d], want, rtol=1e-10)
                _, _, Q_old, x_old = dense_reach(rates, d, seed, hazards_on=old)
                years = np.linalg.solve(-Q_old.T, np.eye(len(at))[at[(True, frozenset())]])
                if old[seed.member].any():
                    assert close(C[s, d], years @ (x - x_old), rtol=1e-9, atol=1e-13)
                    after_the_seed.append(sum(years[a] * (x[a] - x_old[a]) for (alive, _), a in at.items() if not alive))
                else:
                    assert C[s, d] == 0
        assert np.any(C != 0)
    assert np.mean(np.abs(after_the_seed) > 1e-3) > 0.5


def test_lumped_reach_is_the_seeds_for_one_compartment_and_the_weighted_form_for_several():
    """`reach_lumped` is the reach of a person taken as one state. For a person with one compartment that is the seed's
    reach; for a pair whose partner has three sites lumped with weights q proportional to e x dur it is
    sum(e x) / sum(e (1 + x)), x = h x dur, not the by-site x / (1 + x)."""
    rng = np.random.default_rng(102)
    rates = random_group(rng, 4, extra=[(1, 3)])
    rates = seeded(rates, *[person_seed(rates, j) for j in (1, 2, 3)])
    lumped = engine.reach_lumped(rates)
    assert np.array_equal(lumped[0], np.zeros(D)) and close(lumped[1:], engine.reach(rates), rtol=1e-12)

    e, dur, h = rng.uniform(0.1, 1, (3, D)), rng.uniform(0.04, 1.4, (3, D)), rng.uniform(1, 30, (3, D))
    q = engine.site_weights(e, dur)
    pair = make_group(2, {(0, 1): ((q * h).sum(0), 1.0)}, [rng.uniform(0.5, 4, D), (q / dur).sum(0)])
    x = h * dur
    assert close(engine.reach_lumped(pair)[1], (e * x).sum(0) / (e * (1 + x)).sum(0), rtol=1e-12)


def test_replay_follows_partnerships_of_different_ages():
    """You - A - B, lasting: A and B together ten years, you and A two, B the seed. For eight years B can only infect
    A; from then A, once infected, infects you. The closed form for not having been reached by today and for this
    year, and the flow tables as the integral over when B caught it. A seed starts when its own person entered:
    A's ten years ago, and that of C, your other partner of two years, two years ago."""
    a, b, c = 0.35, 1.3, 0.6                                                   # B to A, A to you, C to you
    line = make_group(4, {(0, 1): b, (1, 2): a, (0, 3): c}, 0.0, ages={(0, 1): 2.0, (1, 2): 10.0, (0, 3): 2.0}, D=3)
    got = engine.replay(seeded(line, person_seed(line, 2), person_seed(line, 1), person_seed(line, 3)))

    def unreached(since, until):
        """You have not been reached `until` years after you and A met, B having caught it `since` years before that (negative: after)."""
        if since <= 0:
            return 1 - hypo(a, b, max(until + since, 0.0))
        return -np.expm1(-a * since) * np.exp(-b * until) + np.exp(-a * since) * (1 - hypo(a, b, until))

    assert close(got["logV0"][0], np.log(unreached(8, 2)), rtol=1e-10)
    assert close(got["K"][0], 1 - unreached(8, 3) / unreached(8, 2), rtol=1e-10)
    for name, until in (("A0", 2.0), ("A1", 3.0)):
        want = quad(lambda t: 1 - unreached(8 - t, until), 0, 8 + until, points=[8.0], epsabs=1e-13)[0]
        assert close(got[name][0], want, rtol=1e-10)
    # A's own seed starts when A's oldest partnership did, and waits for you
    assert close(got["logV0"][1], -2 * b, rtol=1e-10) and close(got["K"][1], -np.expm1(-b), rtol=1e-10)
    assert close(got["A0"][1], 8 * -np.expm1(-2 * b) + 2 + np.expm1(-2 * b) / b, rtol=1e-10)     # caught in the eight years before you, or since
    assert close(got["logV0"][2], -2 * c, rtol=1e-10) and close(got["K"][2], -np.expm1(-c), rtol=1e-10)
    assert close(got["A0"][2], 2 + np.expm1(-2 * c) / c, rtol=1e-10) and close(got["A1"][2], 3 + np.expm1(-3 * c) / c, rtol=1e-10)

    # You and A ten years, you and C two: A's seed can reach you in both stretches of its history (eight years, then two),
    # so the surviving shares of the stretches multiply and the flow table is read at the end of the last one
    two = make_group(3, {(0, 1): b, (0, 2): c}, 0.0, ages={(0, 1): 10.0, (0, 2): 2.0}, D=2)
    got = engine.replay(seeded(two, person_seed(two, 1)))
    assert close(got["logV0"][0], -10 * b, rtol=1e-10) and close(got["K"][0], -np.expm1(-b), rtol=1e-10)
    assert close(got["A0"][0], 10 + np.expm1(-10 * b) / b, rtol=1e-10) and close(got["A1"][0], 11 + np.expm1(-11 * b) / b, rtol=1e-10)


def test_replay_in_a_group_with_removal_is_the_chain_written_out_stretch_by_stretch():
    """The replay where infections end and the group has three or more people: the seed can end while others it
    infected carry on, and they are infected again. You - A - B, A and B together ten years, you and A two, B's seed
    a site's (hazards and removal of its own) and A's the person's; and four people with partnerships of four ages.
    All four tables against `dense_replay`, which builds each stretch's chain state by state."""
    rng = np.random.default_rng(106)
    for n, ages in [(3, {(0, 1): 2.0, (1, 2): 10.0}), (4, {(0, 1): 10.0, (1, 2): 2.0, (0, 3): 5.0, (2, 3): 0.0})]:
        edges = {pair: (rng.uniform(0.2, 3, D), rng.uniform(0.2, 3, D)) for pair in ages}
        base = make_group(n, edges, [rng.uniform(0.2, 1.5, D) for _ in range(n)], ages=ages)
        rates = seeded(base, site_seed(base, 2, rng.uniform(0.3, 2.5, D), rng.uniform(0.2, 1.5, D)), person_seed(base, 1))
        for years in (1.0, 0.6):
            got = engine.replay(rates, years)
            for s, seed in enumerate(rates.seeds):
                for d in (0, D - 1):
                    for name, want in zip(("logV0", "K", "A0", "A1"), dense_replay(rates, d, seed, years)):
                        assert close(got[name][s, d], want, rtol=1e-9), (n, name, s, d)


def test_draws_are_worked_in_blocks_and_every_block_is_filled():
    """The engine holds generators for a block of draws at a time (`CHUNK`, or `chunk=`). Blocks of 7 give what one
    block gives, and past the first block of the default size the answers are still the chain's."""
    rng = np.random.default_rng(107)
    rates = random_group(rng, 3, tell=True, age=3.0)
    rates = seeded(rates, person_seed(rates, 1), person_seed(rates, 2))
    whole, parts = engine.replay(rates), engine.replay(rates, chunk=7)
    assert all(np.array_equal(whole[name], parts[name]) for name in whole)
    assert np.array_equal(engine.first_passage(rates), engine.first_passage(rates, chunk=7))
    assert len(engine._blocks(30, 7)) == 5

    many = engine.CHUNK + 5
    big = random_group(rng, 2, tell=True, age=3.0, D=many)
    lasting = replace(big, rho=np.zeros((2, many)))
    st, fp, tables = engine.stationary(big), engine.first_passage(big), engine.replay(seeded(lasting, person_seed(lasting, 1)))
    for d in (engine.CHUNK - 1, engine.CHUNK, many - 1):
        Q = joint_of(big, d)
        pi = dense_pi(Q)
        assert close(st["pi"][:, d], pi, rtol=1e-10)
        assert close(fp[d], 1 - pi[0::2] / pi[0::2].sum() @ expm_series(Q[0::2, 0::2]) @ np.ones(2), rtol=1e-9)
        assert close(tables["K"][0, d], -np.expm1(-big.eta[0, 1, d]), rtol=1e-10)


def test_just_treated_starts_from_the_others_as_they_are_when_you_are_infected():
    """`today(given="just_treated")`: the others as the joint stationary distribution has them at a moment when you are
    infected, and nobody infected with telling, since everyone is then cleared with you."""
    rng = np.random.default_rng(104)
    rates = random_group(rng, 3, age=4.0)
    got = engine.today(rates, given="just_treated")
    for d in (0, D - 1):
        pi = dense_pi(joint_of(rates, d))
        assert close(got["p"][d], pi[1::2].sum(), rtol=1e-10)
        assert close(got["start"][:, d], pi[1::2] / pi[1::2].sum(), rtol=1e-10)
    told = engine.today(replace(rates, tell=True), given="just_treated")
    assert np.array_equal(told["start"][0], np.ones(D)) and not told["start"][1:].any()
    with pytest.raises(ValueError, match="given"):
        engine.today(rates, given="yesterday")


def test_without_removes_the_named_members_and_whoever_they_joined_to_you():
    """`GroupRates.without`: you - A - B and you - C. Without A, B is no longer joined to you and goes too; C keeps
    their rates and seed under a new number. The rates given are not changed, and you cannot be removed."""
    rng = np.random.default_rng(105)
    rates = make_group(4, {(0, 1): rng.uniform(1, 2, D), (1, 2): rng.uniform(1, 2, D), (0, 3): (rng.uniform(1, 2, D), rng.uniform(1, 2, D))},
                       [rng.uniform(1, 2, D) for _ in range(4)], ages={(0, 3): 2.0}, inflow=[rng.uniform(0, 1, D) for _ in range(4)],
                       delta=[rng.uniform(0, 1, D) for _ in range(4)], prior=[0.0] + [rng.uniform(0, 1, D) for _ in range(3)])
    rates = seeded(rates, person_seed(rates, 1), person_seed(rates, 2), person_seed(rates, 3))
    kept = rates.eta.copy()
    cut = rates.without([1])
    assert cut.n == 2 and [s.member for s in cut.seeds] == [1] and cut.D == D
    assert np.array_equal(cut.eta[0, 1], rates.eta[0, 3]) and np.array_equal(cut.eta[1, 0], rates.eta[3, 0])
    assert np.array_equal(cut.rho, rates.rho[[0, 3]]) and np.array_equal(cut.inflow, rates.inflow[[0, 3]])
    assert np.array_equal(cut.delta, rates.delta[[0, 3]]) and np.array_equal(cut.prior, rates.prior[[0, 3]])
    assert cut.age[0, 1] == 2.0 and np.array_equal(cut.seeds[0].h, rates.seeds[2].h[[0, 3]])
    assert close(engine.reach(cut)[0], engine.reach(rates)[2], rtol=1e-12)
    assert rates.without([2]).n == 3 and rates.without([]).n == 4
    assert np.array_equal(rates.eta, kept)
    with pytest.raises(ValueError, match="you"):
        rates.without([0])
    with pytest.raises(ValueError, match="inflow"):
        replace(rates, inflow=rates.inflow[:3])


def test_a_protected_member_stays_in_the_group_and_everyone_keeps_their_standing():
    """`GroupRates.protected`: someone who can neither catch the infection nor pass it on is the same process as
    their absence, and `reach` and `replay` give the same either way. Today's distribution does not: it reads who is
    established from the partnerships. You and B new, B and C together ten years, C protected: B has had outside
    partners all along and carries it with the chance of a person alone at steady state, where `without` leaves B
    with new partnerships only and the prior 0 of an established member. And in a pair of ten years whose other
    member is protected, the chance that you are uninfected today is yours alone, not 1."""
    rng = np.random.default_rng(108)
    h = lambda: rng.uniform(0.3, 3, D)
    rho, f = [rng.uniform(0.3, 2, D) for _ in range(3)], [rng.uniform(0.05, 0.5, D) for _ in range(3)]
    base = make_group(3, {(0, 1): (h(), h()), (1, 2): (h(), h())}, rho, ages={(1, 2): 10.0}, inflow=f)
    rates = seeded(base, person_seed(base, 1, stock=0.3, flow=0.1), person_seed(base, 2, stock=0.3, flow=0.1))
    kept_eta, kept_h = rates.eta.copy(), rates.seeds[0].h.copy()
    idle = rates.protected([2])
    assert idle.n == 3 and np.array_equal(idle.age, rates.age, equal_nan=True) and [s.member for s in idle.seeds] == [1]
    assert not idle.eta[2].any() and not idle.eta[:, 2].any() and not idle.inflow[2].any() and not idle.seeds[0].h[2].any()
    assert np.array_equal(idle.eta[:2, :2], rates.eta[:2, :2]) and np.array_equal(idle.inflow[:2], rates.inflow[:2])
    assert np.array_equal(rates.eta, kept_eta) and np.array_equal(rates.seeds[0].h, kept_h)
    with pytest.raises(ValueError, match="you"):
        rates.protected([0])

    carries = f[1] / (f[1] + rho[1])                                           # B alone at steady state
    got = engine.today(idle)
    assert close(got["start"], [1 - carries, carries, np.zeros(D), np.zeros(D)], rtol=1e-12, atol=1e-15) and np.array_equal(got["p"], np.ones(D))
    assert not engine.today(rates.without([2]))["start"][1].any()             # why `without` is not the form for the joint chain
    fp = engine.first_passage(idle)
    for d in (0, D - 1):
        Q = dense_joint(rates.eta[:2, :2, d], rates.rho[:2, d], np.zeros(2), rates.inflow[:2, d])       # you and B: C plays no part
        assert close(fp[d], 1 - np.array([1 - carries[d], carries[d]]) @ expm_series(Q[0::2, 0::2]) @ np.ones(2), rtol=1e-9)

    lasting = replace(rates, rho=np.zeros((3, D)), seeds=[replace(s, rho=np.zeros(D)) for s in rates.seeds])
    assert close(engine.reach(idle), engine.reach(rates.without([2])), rtol=1e-12)
    for name, table in engine.replay(lasting.without([2])).items():
        assert close(engine.replay(lasting.protected([2]))[name], table, rtol=1e-12), name
    cut_off = rates.protected([1])                                             # B is protected: C stays, with no way to you
    assert [s.member for s in cut_off.seeds] == [2] and not engine.reach(cut_off).any()
    assert not engine.replay(lasting.protected([1]))["K"].any()

    pair = make_group(2, {(0, 1): (h(), h())}, rho[:2], ages={(0, 1): 10.0}, inflow=f[:2], prior=[0.0, 0.4]).protected([1])
    got = engine.today(pair)
    assert close(got["p"], rho[0] / (rho[0] + f[0]), rtol=1e-12) and close(got["start"], [np.ones(D), np.zeros(D)], rtol=1e-12, atol=1e-15)
    assert close(engine.first_passage(pair), -np.expm1(-f[0]), rtol=1e-12)
    joining = make_group(2, {(0, 1): (h(), h())}, rho[:2], inflow=f[:2], prior=[0.0, 0.4]).protected([1])
    assert not joining.prior.any() and not engine.today(joining)["start"][1].any()


# ------------------------------------------------------------------------------------------------------------------
# On a population: the description, the outside rate, and dating (a scenario with no named group)
# ------------------------------------------------------------------------------------------------------------------

BIO = "ideal_2026_biomedical_perfect"
# act profile, partner pool, system, side, and the place's own routine (`OWN` in the network notebook)
PLACES = [("versatile_anal", "msm", "msm", "men", "quarterly"), ("receptive_vaginal", "msw", "het", "women", "unscreened"),
          ("insertive_vaginal", "wsm", "het", "men", "unscreened"), ("wsw", "wsw", "wsw", "women", "unscreened")]
places = pytest.mark.parametrize("profile,pool,system,side,own", PLACES, ids=[f"{p[2]}-{p[3]}" for p in PLACES])
# `PersonRun`'s name for each key of `Equilibrium.annual_risk` (tests/test_person.py)
PERSONRUN_KEYS = [("p_any", "any"), ("p_any_ex_hpv", "any_ex_hpv"), ("p_any_ex_hpv_trich", "any_ex_hpv_trich"), ("p_hpv", "hpv"),
                  ("p_curable", "curable"), ("infections", "infections"), ("qaly", "qaly")]


@pytest.fixture(scope="module")
def nw():
    return Network(Dataset.load(), NetOptions(n_draws=200))


@pytest.fixture(scope="module")
def run(nw):
    return ScenarioRun(nw)


@pytest.fixture(scope="module")
def person_run(nw):
    return PersonRun(nw)


def dating(system, side, routine, partners, **you):
    """You, your new partners and nobody named. The name says everything in it: a run refuses two scenarios of one name."""
    return Scenario(f"dating {system} {side} {routine} {partners} {sorted(you.items())}", "Dating", system,
                    (Person("you", routine, partners=partners, side=side, **you),))


def same_rate(got, want):
    return np.array_equal(got["lam"], want["lam"]) and np.array_equal(got["lam_any"], want["lam_any"]) and got["sites"] == want["sites"]


def clearance_of_a_behaviour(nw, eq, k, side, b):
    """(D,) rate at which an infection ends in someone with network behaviour b, whichever site it is at: one over
    the mean years it lasts, each site counted by how readily one encounter without a condom infects it. Written
    with the network's own strategy for the behaviour (its doxyPEP and PrEP, condoms scaled to none)."""
    if k in HPV_TYPES:
        return 1 / nw.g("prevalent_years_per_infection", k, "2026")
    years = eq._durations(k, side)[eq.st.behaviours[side].index(b)]                                                     # (X, D)
    enters = -np.expm1(nw.log_escape(k, eq.system, side, "2026", eq._recipient(b), 0.0, encounters=1)).sum(1)          # (X, D)
    return enters.sum(0) / (enters * years).sum(0)


def course_of_a_behaviour(nw, eq, k, side, b):
    """((X, D) years a curable infection lasts at each site of someone with network behaviour b, (X, D) the chance that
    it ends in a diagnosis): the population type as `Network.behaviour_parts` has it, the people whose routine tests
    can find the infection at the site and the rest."""
    cells = [nw.behaviour_parts(k, eq.system, side, x, "2026", b) for x in eq.comps[k][side]]
    return tuple(np.stack([sum(share * part[i] for share, *part in cell) for cell in cells]) for i in (0, 1))


def sites_of_a_behaviour(nw, eq, k, side, b):
    """(X, D) where an infection caught inside a named group sits, at a random moment of it, in someone with network
    behaviour b: each site by how readily one encounter without a condom infects it (the network's own strategy for
    the behaviour: its doxyPEP and PrEP), and for a curable infection times the years it lasts there."""
    enters = -np.expm1(nw.log_escape(k, eq.system, side, "2026", eq._recipient(b), 0.0, encounters=1)).sum(1)          # (X, D)
    if len(enters) == 1:
        return np.ones_like(enters)
    held = enters * course_of_a_behaviour(nw, eq, k, side, b)[0] if k in CURABLE else enters
    return held / held.sum(0)


def entry_by_site(nw, eq, k, side, strategy, profile):
    """(X, D) how readily each site of someone described by a strategy and an act profile is infected in one encounter
    of the strategy's own, its condoms scaled to none."""
    return -np.expm1(nw.log_escape(k, eq.system, side, "2026", strategy, 0.0, encounters=1, profile=profile)).sum(1)


def years_of_a_strategy(nw, eq, k, side, pool, strategy):
    """(X, D) years a curable infection lasts at each site of someone described by a strategy: the strategy model's
    untreated days there (`Model._untreated_days_at`)."""
    spec, host = nw.model.cfg["strategies"][strategy], nw.host(eq.system, side)
    return np.stack([nw.model._untreated_days_at(k, "2026", host, spec["testing_interval_days"], nw._site(eq.system, side, x), pool,
                                                 spec.get("trich_test_interval_days")) for x in eq.comps[k][side]]) / 365


def sites_of_a_strategy(nw, eq, k, side, pool, strategy, profile):
    """(X, D) `sites_of_a_behaviour` for someone described by a strategy and an act profile."""
    enters = entry_by_site(nw, eq, k, side, strategy, profile)
    if len(enters) == 1:
        return np.ones_like(enters)
    held = enters * years_of_a_strategy(nw, eq, k, side, pool, strategy) if k in CURABLE else enters
    return held / held.sum(0)


def clearance_of_a_strategy(nw, eq, k, side, pool, strategy, profile):
    """(D,) `clearance_of_a_behaviour` for someone described by a strategy and an act profile."""
    years = years_of_a_strategy(nw, eq, k, side, pool, strategy)                    # (X, D)
    if len(years) == 1:
        return 1 / years[0]
    enters = entry_by_site(nw, eq, k, side, strategy, profile)
    return enters.sum(0) / (enters * years).sum(0)


@places
def test_dating_is_annual_risk_bit_for_bit(nw, run, profile, pool, system, side, own):
    """With no named group the headline is `Equilibrium.annual_risk`, every key and every bit: at 2, 5 and 15 partners,
    for MSM with casual partners and without, and with the new partners described by class, behaviour or a test date.
    The keys are exactly `describe.output_keys`. First passage is then the headline, and infections per year and days
    infected are those of a chain of one: the closed forms, and `engine.stationary` on you alone."""
    eq = nw.solve(system, "2026")
    st = eq.st
    whos = [{"partner_class": st.classes[-2]}, {"partner_behaviour": st.behaviours[st.partner[side]][-1]}, {"days_since_test": 30}]
    cases = [(N, ongoing, {}) for N in (2, 5, 15) for ongoing in ((0.0, "casual") if system == "msm" else (0.0,))] + [(5, 0.0, who) for who in whos]
    for N, ongoing, who in cases:
        sc = dating(system, side, own, N, ongoing=ongoing, who=tuple(sorted(who.items())))
        got, want = run.risk(sc), eq.annual_risk(side, N, own, ongoing=ongoing, **who)
        assert set(got) == set(describe.output_keys(nw.ds, system)) > set(want)
        assert run.metrics(sc, 99) is got
        for key in want:
            assert np.array_equal(got[key], want[key]), (key, N, ongoing, who)
        for name in ("any", "any_ex_hpv_trich", "hpv", *eq.pathogens):
            assert np.array_equal(got[f"fp_{name}"], got[name]), name

        chain, parts = [k for k in eq.pathogens if k in CURABLE or k in HPV_TYPES], run.parts(sc)
        assert {key for key in got if key.startswith("days_infected_")} == {f"days_infected_{k}" for k in chain} | {"days_infected_ex_trich"}
        for k in chain:
            p = eq.person(k, side, N, own, ongoing=ongoing, **who)
            new, rho = p["lam_any"], clearance_of_a_behaviour(nw, eq, k, side, own)
            alone = engine.stationary(make_group(1, {}, [rho], inflow=[new], D=nw.D))
            assert np.array_equal(parts["new"][k], new) and close(parts["overlap"][k], alone["omega"], rtol=1e-10)
            assert close(got[f"days_infected_{k}"], (1 - p["immune"]) * 365 * new / (new + rho), rtol=1e-12)
            assert close(got[f"days_infected_{k}"], (1 - p["immune"]) * 365 * alone["infected"][0], rtol=1e-10)
            assert close(got[f"infections_{k}"], (1 - p["immune"]) * new, rtol=1e-12)
            if k in CURABLE:
                assert close(got[f"per_year_{k}"], new / (1 + new / rho), rtol=1e-12) and close(got[f"per_year_{k}"], alone["per_year"], rtol=1e-10)
        for total, members in (("", CURABLE), ("_ex_trich", CURABLE[:3])):
            mine = [k for k in eq.pathogens if k in members]
            assert close(got["per_year" + total], sum(got[f"per_year_{k}"] for k in mine), rtol=1e-12)
            assert close(got["days_infected" + total], sum(got[f"days_infected_{k}"] for k in mine), rtol=1e-12)
        assert np.all(got["days_infected"] > 0) and np.all(got["days_infected"] < 365 * len(CURABLE))


@places
def test_dating_with_a_decade_ideal_is_personrun(nw, run, person_run, profile, pool, system, side, own):
    """With a strategy as the routine and the act profile given, dating is `PersonRun`'s network calculation: for the
    2026 biomedical ideal, an ideal with condoms and yearly tests, the baseline in which nobody asks partners about
    herpes or hepatitis B, and for MSM the receptive and insertive profiles. And where an infection has one site, the
    share of the year infected, as odds, is the strategy model's untreated days per year: the durations of someone
    described by a strategy are its own, trichomoniasis off most people's panel included. Where it has several, days
    infected and infections per year are the chain of one whose clearance is one over the mean years an infection
    lasts, each site counted by how readily that strategy's person, with that act profile, is infected there. All
    are evaluated in one run, so a table kept for one strategy or profile and handed to another shows wherever the
    two differ in the sites' shares: the act profiles among MSM, and for women with male partners doxyPEP, whose
    effect at the cervicovaginal site is its own (for men it is one number at every site, and the shares stay)."""
    eq = nw.solve(system, "2026")
    you = {"ongoing": "casual"} if system == "msm" else {}
    cases = [(s, profile) for s in (BIO, "ideal_2006_realistic", "none")] + ([(BIO, prof) for prof in ("receptive_anal", "insertive_anal")] if system == "msm" else [])
    for strategy, prof in cases:
        got = run.risk(dating(system, side, strategy, 5, profile=prof, **you))
        want = person_run.metrics(person_run.cell(prof, "2026", strategy, pool), 5)
        for theirs, mine in PERSONRUN_KEYS:
            assert close(got[mine], want[theirs], rtol=1e-9), (mine, strategy, prof)
        for k in eq.pathogens:
            for theirs, mine in ((f"annual_{k}", k), (f"infections_{k}", f"infections_{k}"), (f"qaly_{k}", f"qaly_{k}")):
                assert close(got[mine], want[theirs], rtol=1e-9), (mine, strategy, prof)
            if k in CURABLE and eq.comps[k][side] == ["any"]:
                infected = got[f"days_infected_{k}"] / 365
                assert close(365 * infected / (1 - infected), want[f"untreated_days_{k}"], rtol=1e-9), (k, strategy)
            if k in CURABLE:
                # no curable infection has a vaccine, so the expected acquisitions a year are the rate itself
                new, rho = got[f"infections_{k}"], clearance_of_a_strategy(nw, eq, k, side, pool, strategy, prof)
                assert close(got[f"days_infected_{k}"], 365 * new / (new + rho), rtol=1e-10), (k, strategy, prof)
                assert close(got[f"per_year_{k}"], new * rho / (new + rho), rtol=1e-10), (k, strategy, prof)
    for k in (k for k in eq.pathogens if k in CURABLE and len(eq.comps[k][side]) > 1):
        share = {case: (lambda e: e / e.sum(0))(entry_by_site(nw, eq, k, side, *case)) for case in cases}
        moved = [case for case in cases[1:] if not close(share[case], share[cases[0]], rtol=1e-3)]
        assert moved == {"msm men": cases[3:], "het women": cases[1:3]}.get(f"{system} {side}", []), (k, moved)
    assert np.any(run.risk(dating(system, side, "none", 5, profile=profile, **you))["hsv2"] > run.risk(dating(system, side, BIO, 5, profile=profile, **you))["hsv2"])


@places
def test_simple_dating_is_personrun_simple(nw, run, person_run, profile, pool, system, side, own):
    """The second calculation of a scenario with no named group is the strategy model's (`PersonRun.simple`), for a
    network behaviour (as the strategy `net_<behaviour>`) and for a strategy, also below one partner a year. It has
    one partner pool and no ongoing partners, so whom you meet and an MSM man's casual partners change nothing in it;
    and it is a different calculation from the network's."""
    second = run.simple()
    assert second.calculation == "simple" and second._H is run._H and second.scenarios == run.scenarios
    extras = dict(who=(("days_since_test", 30),), **({"ongoing": "casual"} if system == "msm" else {}))
    for routine, strategy, more in ((own, f"net_{own}", {}), (BIO, BIO, {"profile": profile})):
        cell = Cell(profile, pool, "2026", strategy)
        theirs = person_run.simple([cell])
        for N in (0.4, 2, 15):
            sc = dating(system, side, routine, N, **more)
            got, want = second.risk(sc), theirs.metrics(cell, N)
            assert set(got) == set(run.risk(sc))
            for name, mine in PERSONRUN_KEYS + [(f"annual_{k}", k) for k in nw.solve(system, "2026").pathogens]:
                assert close(got[mine], want[name], rtol=1e-12), (mine, routine, N)
            assert not close(got["any"], run.risk(sc)["any"], rtol=1e-3)
            if N >= 1:
                described = second.risk(dating(system, side, routine, N, **more, **extras))
                assert all(np.array_equal(described[key], got[key]) for key in got)


@places
def test_outside_rate_with_the_persons_own_budget_is_person(nw, run, profile, pool, system, side, own):
    """Where a new partnership's encounters follow the partner count (heterosexual people, WSW), the rate of someone
    in a named group repeats `Equilibrium.person` with another encounter budget. Given the person's own count as the
    budget it is `person`'s arrays, for a behaviour and for a strategy with a profile whose person does not ask
    partners. With the budget of five, two outside partners are briefer than a dating person's two, and fifteen are
    the person's own. Someone with no outside partners has no rate and keeps their vaccination. Among MSM a new
    partnership is one encounter, and being in a group changes nothing."""
    eq = nw.solve(system, "2026")
    silent = lambda k: dict(profile=profile, conversation=k not in ("hsv2", "hbv"))          # the baseline strategy asks nobody
    if eq.st.enc is None:
        for k in eq.pathogens:
            assert same_rate(run.outside(k, system, side, 2, own, in_group=True, ongoing="casual"), eq.person(k, side, 2, own, ongoing="casual"))
        return
    for N in (1, 2, 5, 15):
        own_budget = ScenarioRun(nw, couple_budget=N)
        for k in eq.pathogens:
            assert same_rate(own_budget.outside(k, system, side, N, own, in_group=True), eq.person(k, side, N, own)), (k, N)
            assert same_rate(own_budget.outside(k, system, side, N, "none", in_group=True, profile=profile), eq.person(k, side, N, "none", **silent(k))), (k, N)
    for k in eq.pathogens:
        two, fifteen = eq.person(k, side, 2, own), eq.person(k, side, 15, own)
        couple = run.outside(k, system, side, 2, own, in_group=True)
        assert same_rate(run.outside(k, system, side, 2, own, in_group=False), two)
        assert np.all(couple["lam_any"] <= two["lam_any"]) and np.all(couple["lam"] <= two["lam"]) and couple["lam_any"].mean() < 0.97 * two["lam_any"].mean(), k
        assert same_rate(run.outside(k, system, side, 15, own, in_group=True), fifteen)
        assert same_rate(ScenarioRun(nw, couple_budget=None).outside(k, system, side, 2, own, in_group=True), two)
        for routine, more in ((own, {}), (BIO, {"profile": profile})):
            nobody, one = run.outside(k, system, side, 0, routine, in_group=True, **more), eq.person(k, side, 1, routine, **more)
            assert nobody["lam"].shape == one["lam"].shape and not nobody["lam"].any() and not nobody["lam_any"].any()
            assert np.array_equal(nobody["immune"], one["immune"]) and nobody["sites"] == one["sites"]
    assert run.outside("hbv", system, side, 0, BIO, in_group=True, profile=profile)["immune"].min() > 0.5
    with pytest.raises(ValueError, match="profile"):
        run.outside("hsv2", system, side, 0, own, in_group=True, profile=profile)


@places
def test_below_one_partner_a_year_is_linear_and_continuous_at_one(nw, run, profile, pool, system, side, own):
    """Someone with a fifth of an outside partner a year has a fifth of the rate at one a year, exactly, dating or in a
    group; at one partner the rate is `Equilibrium.person`'s, so nothing jumps there. `below_one="power"` is the
    population's rule, `person` at 0.2, which is well above a fifth. In a group it keeps the encounter budget where
    there is one: the exposure and the partners of someone with a fifth of a partner a year, in partnerships with the
    encounters of someone who has five, which is below the population's rate at 0.2 (longer partnerships) and above
    a fifth of the budgeted rate at one; among MSM it is `person` at 0.2. A whole scenario below one partner a year
    has that share of the expected infections at one."""
    eq = nw.solve(system, "2026")
    power = ScenarioRun(nw, below_one="power")
    for k in eq.pathogens:
        for in_group in (False, True):
            one, fifth = (run.outside(k, system, side, N, own, in_group=in_group) for N in (1, 0.2))
            assert np.array_equal(fifth["lam"], one["lam"] * 0.2) and np.array_equal(fifth["lam_any"], one["lam_any"] * 0.2)
            assert np.array_equal(fifth["immune"], one["immune"])
        dating_one, dating_fifth = (run.outside(k, system, side, N, own, in_group=False) for N in (1, 0.2))
        assert same_rate(dating_one, eq.person(k, side, 1, own)) and same_rate(power.outside(k, system, side, 1, own, in_group=False), dating_one)
        populations = power.outside(k, system, side, 0.2, own, in_group=False)
        assert same_rate(populations, eq.person(k, side, 0.2, own))
        assert np.all(dating_fifth["lam_any"] < populations["lam_any"]) and np.median(dating_fifth["lam_any"] / populations["lam_any"]) < 0.7, k
        grouped, grouped_one = power.outside(k, system, side, 0.2, own, in_group=True), run.outside(k, system, side, 1, own, in_group=True)
        if eq.st.enc is None:
            assert same_rate(grouped, populations)
        else:
            # exposure and whom they meet as at a fifth of a partner a year, each partnership with the encounters of someone who has five
            lam = eq.exposure(side, 0.2, k) * eq.kap[k][side] * eq.per_partner(k, side, own, own_class=eq.st.class_weights(side, 0.2), partners=5.0)
            assert np.array_equal(grouped["lam"], lam)
            assert np.array_equal(grouped["lam_any"], ScenarioRun._with_budget(eq, k, side, 0.2, own, 5.0, {})[1])
            assert np.all(grouped["lam"].max(0) <= grouped["lam_any"]) and np.all(grouped["lam_any"] <= grouped["lam"].sum(0))
            assert np.all(grouped["lam_any"] < populations["lam_any"]) and np.all(grouped["lam_any"] > 1.1 * 0.2 * grouped_one["lam_any"]), k
    half, whole = (run.risk(dating(system, side, own, N)) for N in (0.5, 1))
    assert close(half["infections"], 0.5 * whole["infections"], rtol=1e-12) and close(half["qaly"], 0.5 * whole["qaly"], rtol=1e-12)
    assert np.all(half["any"] < whole["any"])
    with pytest.raises(ValueError, match="below_one"):
        ScenarioRun(nw, below_one="square")


@places
def test_your_own_testing_shortens_your_time_infected_and_leaves_first_acquisitions_alone(nw, run, profile, pool, system, side, own):
    """Testing every three months changes no headline key and no first-passage key (both are for someone who does not
    carry the infection); it lowers the days of the year you are infected, and raises infections per year, because
    more of the year is spent uninfected and exposed. For syphilis, with one site, days infected is the closed form
    on `Network.duration_years` at that interval. HPV is not on the panel. Tests that swab only the usual share of
    people at the rectum and throat (MSM) leave more days than tests that look everywhere and fewer than none;
    elsewhere that choice changes nothing. Your own vaccination lowers your days with vaccine-type HPV by the
    protected share."""
    pieces = lambda **more: Prevention(condoms="realistic", **more)
    untested, tested, vaccinated = pieces(), pieces(testing_interval_days=91), pieces(vaccines=("hbv", "hpv"))
    risk = lambda routine: run.risk(dating(system, side, routine, 5))
    rate = lambda k, routine: run.outside(k, system, side, 5, strategy_name(routine), in_group=False, profile=profile)["lam_any"]
    a, b, c = risk(untested), risk(tested), risk(pieces(testing_interval_days=91, swabs="usual"))
    assert all(np.array_equal(a[key], b[key]) for key in a if not key.startswith(("per_year", "days_infected")))
    assert np.all(b["days_infected"] < a["days_infected"]) and np.all(b["days_infected_ex_trich"] < a["days_infected_ex_trich"])
    assert np.all(b["per_year"] >= a["per_year"]) and np.any(b["per_year"] > a["per_year"])
    for routine, got, interval in ((untested, a, None), (tested, b, 91)):
        lam, years = rate("syphilis", routine), nw.duration_years("syphilis", system, side, "any", "2026", interval)
        assert close(got["days_infected_syphilis"], 365 * lam * years / (1 + lam * years), rtol=1e-12)
        assert close(got["per_year_syphilis"], lam / (1 + lam * years), rtol=1e-12)
    assert np.array_equal(a["days_infected_hpv_other"], b["days_infected_hpv_other"])
    if nw.net["systems"][system].get("partial_swab_sites"):
        for k in ("chlamydia", "gonorrhea"):
            assert np.all(b[f"days_infected_{k}"] < c[f"days_infected_{k}"]) and np.all(c[f"days_infected_{k}"] < a[f"days_infected_{k}"]), k
        assert np.array_equal(b["days_infected_syphilis"], c["days_infected_syphilis"])
    else:
        assert all(np.array_equal(b[key], c[key]) for key in b)
    v = risk(vaccinated)
    x = rate("hpv9v", vaccinated) * nw.g("prevalent_years_per_infection", "hpv9v", "2026")
    immune = nw.immune_share("hpv9v", system, side, "2026", strategy_name(vaccinated))
    assert close(v["days_infected_hpv9v"], (1 - immune) * 365 * x / (1 + x), rtol=1e-12)
    assert np.all(v["days_infected_hpv9v"] <= a["days_infected_hpv9v"]) and v["days_infected_hpv9v"].mean() < 0.9 * a["days_infected_hpv9v"].mean()
    assert np.array_equal(v["days_infected_hpv_other"], a["days_infected_hpv_other"])


def test_strategy_names_come_from_contents_and_are_never_redefined(nw, run):
    """The same pieces give one strategy name and different pieces two; what is registered for them is `strategy_spec`;
    registering again, from another run or under a name already taken, leaves the entry as it was (the population's
    tables are keyed by name); every name the scenario layer adds starts `net__scn_`, which keeps it out of
    `PersonRun`'s own cells. Pieces that compare equal are one strategy however a number in them is written (91 from
    a YAML file, 91.0 from code, numpy's 91 from a sweep), and a scenario equal to one the run has is evaluated as
    the run's own. And pieces that spell out a strategy of strategies.yaml give that strategy's numbers."""
    a, b = Prevention(condoms="realistic", testing_interval_days=91), Prevention(condoms="realistic", testing_interval_days=91, doxypep=True)
    assert strategy_name(a) == strategy_name(Prevention(condoms="realistic", testing_interval_days=91)) != strategy_name(b)
    for same in (91.0, np.int64(91), np.float64(91)):
        respelt = Prevention(condoms="realistic", testing_interval_days=same, trich_test_interval_days=same)
        assert respelt == replace(a, trich_test_interval_days=91) and strategy_name(respelt) == strategy_name(replace(a, trich_test_interval_days=91))
        assert strategy_spec(respelt) == strategy_spec(replace(a, trich_test_interval_days=91))
    assert strategy_name(a) != strategy_name(replace(a, testing_interval_days=91.5)) != strategy_name(replace(a, testing_interval_days=None))
    assert edge_name("always", False, "none") != edge_name("realistic", False, "none") != edge_name("realistic", True, "oral_typical")
    known = nw.model.cfg["strategies"]
    run.add(dating("msm", "men", a, 5))
    kept, as_it_was = known[strategy_name(a)], copy.deepcopy(known[strategy_name(a)])
    assert kept == strategy_spec(a) and kept["condoms"]["anal"] == "realistic" and kept["condoms"]["oral"] == "none" and kept["testing_interval_days"] == 91
    other = ScenarioRun(nw)
    other.add(dating("msm", "men", a, 2), dating("msm", "men", b, 2))
    other.risk(dating("msm", "men", b, 2))
    assert other._register(strategy_name(a), {"label": "something else"}) == strategy_name(a)
    assert known[strategy_name(a)] is kept and kept == as_it_was
    assert known[strategy_name(b)] == strategy_spec(b) and known[strategy_name(b)]["doxypep"] is True
    added = [s for s in known if s not in nw._strategies]
    assert {strategy_name(a), strategy_name(b), edge_name("always", True, "none")} <= set(added) and all(s.startswith("net__scn_") for s in added)
    assert known[edge_name("always", True, "none")] == Network._strategy("scenario edge", "always", None, True, "none")
    assert not [c for c in PersonRun(nw).results if c.strategy in added]

    # a fresh run is given the integer spelling and asked for the other: one scenario, one result, and nothing new registered
    whole, decimal = (replace(dating("msm", "men", Prevention(condoms="always", testing_interval_days=days), 5), name="tested every 61 days") for days in (61, 61.0))
    assert whole == decimal and hash(whole) == hash(decimal)
    third = ScenarioRun(nw)
    third.add(whole)
    registered = set(known)
    assert third.risk(decimal) is third.risk(whole) and third.parts(decimal) is third.parts(whole) and third.scenarios[whole.name] is whole
    assert set(known) - registered == {edge_name("always", False, "none")} - registered

    spelt = Prevention(condoms="none", testing_interval_days=90, prep="oral_high_adherence", doxypep=True, vaccines=("hbv", "hpv"), trich_test_interval_days=90)
    for profile, pool, system, side, own in PLACES:
        got, want = (run.risk(dating(system, side, routine, 5, profile=profile)) for routine in (spelt, BIO))
        assert all(np.array_equal(got[key], want[key]) for key in want), system


def imported_names(source: str) -> set:
    """Every part of every module or name a Python source imports: `from .scenario import x` gives {"scenario", "x"}."""
    found = set()
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            for name in [alias.name for alias in node.names] + ([node.module] if isinstance(node, ast.ImportFrom) and node.module else []):
                found |= set(name.split("."))
    return found


def test_no_module_in_the_solve_hash_imports_the_scenario_package():
    """The solve cache hashes `lib/safer/*.py` and not the subpackage, so an edit to the scenario code re-solves
    nothing. That holds only while none of those modules imports it: a population would then depend on code its key
    does not see."""
    for source in ("from .scenario import run", "from . import scenario", "import safer.scenario.engine as e", "from safer.scenario.run import ScenarioRun"):
        assert "scenario" in imported_names(source)
    hashed = sorted(pathlib.Path(safer.__file__).parent.glob("*.py"))
    assert {"network.py", "model.py", "data.py", "person.py", "__init__.py"} <= {f.name for f in hashed}
    for f in hashed:
        assert "scenario" not in imported_names(f.read_text()), f.name


def test_evaluating_scenarios_leaves_the_population_as_it_was():
    """A fresh run (which has kept nothing, so it makes every call into the population) leaves the population's own
    caches, its solve key and the dataset the key is made from as they were, with and without a named partner (an
    established one, and a new one with a test date, whose prior needs the type's durations), in both calculations
    where a scenario has both, and with the
    multipliers off the population keeps its `kap`: the same object and the same numbers, while the result moves,
    to `PersonRun(calibrated=False)`'s. The library's own call does leave a table behind; that is what the run
    takes out. And a network built with an option that changes what a scenario would name or count is refused.

    On a network of this test's own, which nothing else has called into: a table that another test's call left in
    the population (the durations of an imported infection among WSW are worked out on first use) would be in the
    list taken beforehand, and a run that left the same one behind would pass."""
    nw = Network(Dataset.load(), NetOptions(n_draws=50))
    caches = lambda eq: {name: set(getattr(eq, name)) for name in ("_L", "_cache", "_dur")}
    content = lambda: hashlib.sha256(pickle.dumps((nw._source.rows, nw._source.config, nw._source.targets, nw.opt), protocol=4)).hexdigest()
    fresh_pieces = Prevention(condoms="realistic", testing_interval_days=77)           # registered by no other test
    assert strategy_name(fresh_pieces) not in nw.model.cfg["strategies"]
    for profile, pool, system, side, own in PLACES:
        eq = nw.solve(system, "2026")
        before, key, source, kap, numbers = caches(eq), nw._solve_key(system, "2026", None), content(), eq.kap, copy.deepcopy(eq.kap)
        partner = (eq.st.classes[2], eq.st.behaviours[eq.st.partner[side]][-1])
        scenarios = [dating(system, side, own, 5), dating(system, side, BIO, 3.3, profile=profile), dating(system, side, fresh_pieces, 0.5),
                     dating(system, side, own, 7, who=(("days_since_test", 10),)), typed_pair(nw, system, side, own, *partner, you={"partners": 2}),
                     typed_pair(nw, system, side, BIO, *partner, together="new", status=Status(tested_days_ago=30))]
        fresh, uncalibrated = ScenarioRun(nw), ScenarioRun(nw, calibrated=False)
        plain = [fresh.risk(sc) for sc in scenarios]
        bare = [uncalibrated.risk(sc) for sc in scenarios]
        fresh.simple().risk(scenarios[1])
        assert caches(eq) == before and nw._solve_key(system, "2026", None) == key and content() == source
        assert nw.solve(system, "2026") is eq and eq.kap is kap
        assert all(np.array_equal(kap[k][s], numbers[k][s]) for k in kap for s in kap[k]) and any(np.any(kap[k][s] != 1) for k in kap for s in kap[k])
        assert not close(bare[0]["any"], plain[0]["any"], rtol=1e-6)

        eq.person("hsv2", side, 3.3, BIO, profile=profile)
        left = set(eq._L) - before["_L"]
        assert left
        for table in left:
            del eq._L[table]
    assert strategy_name(fresh_pieces) in nw.model.cfg["strategies"]

    uncalibrated, theirs = ScenarioRun(nw, calibrated=False), PersonRun(nw, calibrated=False)
    for profile, pool, system, side, own in PLACES:
        got = uncalibrated.risk(dating(system, side, BIO, 5, profile=profile, **({"ongoing": "casual"} if system == "msm" else {})))
        want = theirs.metrics(theirs.cell(profile, "2026", BIO, pool), 5)
        for name, mine in PERSONRUN_KEYS:
            assert close(got[mine], want[name], rtol=1e-9), (mine, system, side)
    ds = Dataset.load()
    for option in ("caught_once", "overlap", "budget"):
        with pytest.raises(ValueError, match=option):
            ScenarioRun(Network(ds, NetOptions(n_draws=4, **{option: option != "budget"})))


def test_a_description_built_from_the_dataclasses_is_checked_before_it_is_evaluated(nw, run):
    """`check` finds nothing in a couple and in a dating scenario that are well formed, and names each fault of a
    broken one beside the scenario's name. `ScenarioRun.add` runs it, and adds what only the population's structure
    shows (a behaviour the system does not hold in 2026), so a `Scenario` built from the dataclasses does not reach
    the arithmetic unchecked, a description that cannot key a cache (a list or a dict in it) included; and a run
    does not take two different scenarios under one name, whether the first is in the run already or earlier in the
    same call, nor a scenario filed under a name that is not its own."""
    ds = nw.ds
    you = Person("you", "unscreened", side="women")
    partner = Person("partner", Prevention(condoms="realistic"), partners=2, side="men")
    together = Partnership("you", "partner", "established", "none", "long")
    couple = Scenario("couple", "A couple", "het", (you, partner), (together,), tell=False)
    man = Person("you", "quarterly")
    typed = Person("partner", "quarterly", partners=None, cls="p2_4", ongoing="population")
    pair = Scenario("pair", "Two men", "msm", (man, typed), (Partnership("you", "partner", "casual", "routine", "new"),), tell=True)
    women = Scenario("women", "Two women", "wsw", (Person("you", "unscreened"), Person("partner", "annual")), (Partnership("you", "partner"),), tell=False)
    with_partner = lambda sc, **changes: replace(sc, people=(sc.people[0], replace(sc.people[1], **changes)))
    with_you = lambda sc, **changes: replace(sc, people=(replace(sc.people[0], **changes), *sc.people[1:]))
    with_pair = lambda sc, **changes: replace(sc, partnerships=(replace(sc.partnerships[0], **changes),))
    numpys = with_pair(with_partner(couple, partners=np.int64(2), routine=Prevention(testing_interval_days=np.int64(91))), encounters=np.float64(80))
    for fine in (couple, pair, women, numpys, dating("msm", "men", "quarterly", 5, ongoing="casual", who=(("partner_class", "p5_9"),))):
        assert check(ds, fine) == [] and check(nw._source, fine) == [], fine.name       # the network's dataset, or the one it was given

    chain = tuple(Person(f"p{i}", "unscreened", side="men" if i % 2 else "women") for i in range(1, 7))
    seven = replace(couple, people=(you, *chain), partnerships=tuple(Partnership(a.name, b.name) for a, b in zip((you, *chain), chain)))
    nan, inf = float("nan"), float("inf")
    broken = [
        (replace(couple, tell=None), "does not state `tell`"),
        (seven, "at most 6"),
        (with_partner(couple, routine=Prevention(prep="oral_typical"), status=Status(hiv="suppressed")), "does not take PrEP"),
        (replace(couple, people=[you, partner]), "people is a tuple of Person"),
        (replace(couple, people=(you, "partner")), "people is a tuple of Person"),
        (replace(couple, partnerships=[together]), "partnerships a tuple of Partnership"),
        (with_you(couple, who={"days_since_test": 30}), "person you is not hashable"),
        (with_you(couple, who=(("partner_behaviour", ["annual"]),)), "person you is not hashable"),
        (with_partner(couple, routine=Prevention(vaccines=["hbv"])), "person partner is not hashable"),
        (with_pair(couple, together=["long"]), "partnership you-partner is not hashable"),
        (replace(couple, reference=["dating"]), "the scenario is not hashable"),
        (with_you(couple, who=frozenset({("days_since_test", 30)})), "who is not a tuple"),
        (replace(couple, tell="yes"), "tell 'yes'"),
        (replace(dating("msm", "men", "quarterly", 5), tell=0), "tell 0"),
        (with_partner(couple, status=None), "status None is not a Status"),
        (with_partner(couple, partners=nan), "not a finite number"),
        (with_partner(couple, partners=inf), "not a finite number"),
        (with_partner(couple, partners=True), "not a finite number"),
        (with_partner(couple, partners_before=inf), "partners_before"),
        (with_partner(couple, routine=Prevention(testing_interval_days=inf)), "testing_interval_days inf"),
        (with_partner(couple, routine=Prevention(trich_test_interval_days=nan)), "trich_test_interval_days nan"),
        (with_you(couple, who=(("days_since_test", nan),)), "days_since_test"),
        (with_partner(couple, status=Status(tested_days_ago=inf)), "tested_days_ago"),
        (with_pair(couple, encounters=inf), "positive number"),
        (with_pair(couple, condoms=nan), "share of acts"),
        (with_pair(couple, together=inf), "together inf"),
        (dating("msm", "men", "quarterly", 5, ongoing=nan), "ongoing nan"),
        (with_partner(couple, status=Status(hiv="cured")), "status hiv"),
        (with_partner(couple, status=Status(hsv2="maybe")), "status hsv2"),
        (with_partner(couple, status=Status(tested_days_ago=0)), "not new"),
        (with_you(couple, status=Status(hsv2="positive")), "you have none"),
        (replace(couple, system="poly"), "system 'poly'"),
        (replace(couple, people=(you, partner, Person("stranger", "unscreened", side="men"))), "person stranger: has no path"),
        (replace(couple, people=(you, partner, partner)), "two people are named 'partner'"),
        (replace(couple, people=(partner, you)), "first person must be `you`"),
        (with_pair(couple, b="nobody"), "no person is named 'nobody'"),
        (with_pair(couple, b="you"), "same person twice"),
        (replace(couple, partnerships=(together, replace(together, a="partner", b="you"))), "partnered already"),
        (with_partner(couple, side="women"), "are not partners"),
        (with_partner(couple, side=None), "side None"),
        (with_partner(couple, routine="unscreened", profile="insertive_vaginal"), "not a network behaviour"),
        (with_partner(couple, profile="receptive_anal"), "pool"),
        (with_partner(couple, profile="sideways"), "not an act profile"),
        (with_partner(couple, routine="weekly"), "routine 'weekly'"),
        (with_partner(couple, routine="net_annual"), "routine 'net_annual'"),
        (with_partner(couple, routine=Prevention(prep="oral_magic")), "prep_efficacy_oral_magic"),
        (with_partner(couple, routine=Prevention(condoms="sometimes")), "condoms 'sometimes'"),
        (with_partner(couple, routine=Prevention(vaccines=("flu",))), "vaccines"),
        (with_partner(couple, routine=Prevention(testing_interval_days=0)), "testing_interval_days 0"),
        (with_partner(couple, routine=Prevention(swabs="some")), "swabs"),
        (with_partner(couple, partners=-1), "negative"),
        (with_partner(couple, partners=None), "not a finite number"),
        (with_partner(couple, partners_before=-2), "partners_before"),
        (with_partner(couple, ongoing="casual"), "no unnamed ongoing partners"),
        (with_partner(couple, who=(("days_since_test", 5),)), "only you"),
        (with_you(couple, who=(("partner_class", "p99"),)), "partner_class"),
        (with_you(couple, who=(("partner_age", 30),)), "who is not a tuple"),
        (with_you(couple, who=("days_since_test", 30)), "who is not a tuple"),
        (with_you(couple, cls="p2"), "you cannot be described as a population type"),
        (with_partner(couple, cls="p2"), "needs a network behaviour"),
        (with_pair(couple, encounters="main"), "encounters 'main'"),
        (with_pair(couple, encounters=0), "positive number"),
        (with_pair(couple, condoms=1.5), "share of acts"),
        (with_pair(couple, condoms="often"), "condoms 'often'"),
        (with_pair(couple, together="forever"), "together 'forever'"),
        (with_pair(couple, together=-1), "together -1"),
        (replace(couple, measure="per_year_hsv2"), "measure"),
        (with_pair(women, condoms="always"), "between women"),
        (with_pair(women, condoms=0.5), "between women"),
        (dating("msm", "men", "quarterly", 0, ongoing="casual"), "name the ongoing partners instead"),
        (dating("msm", "men", "quarterly", 0.5, ongoing=2), "name the ongoing partners instead"),
        (dating("msm", "men", "quarterly", 5, ongoing="main"), "ongoing 'main'"),
        (replace(dating("msm", "men", "quarterly", 5), measure="fp_trichomoniasis"), "measure"),
        (with_partner(pair, partners=0), "partners: 0 with ongoing: population"),
        (with_partner(pair, partners=3), "with cls, partners is null"),
        (with_partner(pair, ongoing="casual"), "with cls, ongoing is 0 or population"),
        (with_partner(pair, cls="p99"), "cls 'p99'"),
        (with_partner(pair, partners_before=5), "with cls, partners_before is not read"),
        (with_partner(pair, partners_before=0), "with cls, partners_before is not read"),
        (with_pair(pair, encounters="main"), "counts the main partner twice"),
        (with_pair(pair, encounters="established"), "encounters 'established'"),
        (with_partner(with_you(pair, routine=BIO, profile="receptive_anal"), routine=BIO, cls=None, partners=1, ongoing=0, profile="receptive_anal"), "do not fit"),
        (with_partner(with_you(pair, routine=BIO, profile="insertive_anal"), routine=BIO, cls=None, partners=1, ongoing=0), "do not fit"),
    ]
    for sc, fault in broken:
        errors = check(ds, sc)
        assert any(fault in e and e.startswith(f"scenario {sc.name}: ") for e in errors), (fault, errors)
    fits = with_partner(with_you(pair, routine=BIO, profile="receptive_anal"), routine=BIO, cls=None, partners=1, ongoing=0, profile="insertive_anal")
    assert check(ds, fits) == []

    for sc, fault in broken[:8]:                # no `tell`; seven people; an HIV status with PrEP; and five that cannot key a cache
        for refused in (lambda: run.add(sc), lambda: run.risk(sc), lambda: run.parts(sc), lambda: ScenarioRun(nw, {sc.name: sc})):
            with pytest.raises(ValueError, match="scenario validation failed") as raised:
                refused()
            assert fault in str(raised.value) and f"scenario {sc.name}: " in str(raised.value)
    assert "couple" not in run.scenarios
    with pytest.raises(ValueError, match="scenario validation failed") as raised:
        run.risk(dating("msm", "men", "quarterly", nan))
    assert "not a finite number" in str(raised.value)
    with pytest.raises(ValueError, match="holds no quarterly women"):
        run.risk(dating("het", "women", "quarterly", 5))
    with pytest.raises(ValueError, match="holds no quarterly partners"):
        run.add(dating("wsw", "women", "unscreened", 5, who=(("partner_behaviour", "quarterly"),)))
    first = dating("het", "women", "unscreened", 4)
    run.add(first, first)
    with pytest.raises(ValueError, match="another scenario of that name"):
        run.add(replace(first, label="Not the same"))
    assert run.scenarios[first.name] is first and run.risk(first.name) is run.risk(first)
    assert run.risk(dating("het", "women", "unscreened", np.int64(4))) is run.risk(first)          # equal to `first`, so the run's own

    # two of one name in one call: neither is taken in, nor the well-formed one that came with them, in a run or in a new one
    second, third = dating("het", "women", "unscreened", 6), dating("het", "women", "unscreened", 9)
    twin = replace(third, name=second.name)
    for refused in (lambda: run.add(third, second, twin), lambda: run.add(third, twin, second), lambda: ScenarioRun(nw).add(second, twin)):
        with pytest.raises(ValueError, match="scenario validation failed") as raised:
            refused()
        assert f"scenario {second.name}: another scenario of that name" in str(raised.value)
    assert second.name not in run.scenarios and third.name not in run.scenarios
    with pytest.raises(ValueError, match="filed under 'alias'") as raised:
        ScenarioRun(nw, {"alias": first})
    assert f"scenario {first.name}: " in str(raised.value)
    held = ScenarioRun(nw, {first.name: first, second.name: second})
    assert held.scenarios == {first.name: first, second.name: second} and held.simple().scenarios == held.scenarios


# ------------------------------------------------------------------------------------------------------------------
# On a population: named partners described as population types (an activity class and a behaviour)
# ------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def unremoved(nw):
    """Lasting infections replayed with nothing ending: the reading in which a new pair is the network model's own."""
    return ScenarioRun(nw, lasting="history_no_removal")


def typed(nw, system, side, cls, behaviour, name="partner", **more):
    """A partner of someone on `side`, described as a population type; keeps the type's own outside partners unless told otherwise."""
    return Person(name, behaviour, cls=cls, side=nw.net["systems"][system]["sides"][side]["partner_side"], **{"partners": None, **more})


def typed_pair(nw, system, side, own, cls, behaviour, *, together="long", encounters="ongoing", condoms="routine", tell=False, you=None, **partner):
    """You (no outside partners unless `you` gives some) and one partner described as a population type, in a partnership
    with the encounters `Equilibrium._encounter_hazard` reads and the condom use of the two routines unless told
    otherwise. The name says everything in it: a run refuses two scenarios of one name."""
    name = f"pair {system} {side} {own} {cls} {behaviour} {together} {encounters} {condoms} {tell} {sorted((you or {}).items())} {sorted(partner.items(), key=str)}"
    return Scenario(name, "A pair", system, (Person("you", own, side=side, **(you or {})), typed(nw, system, side, cls, behaviour, **partner)),
                    (Partnership("you", "partner", encounters, condoms, together),), tell=tell)


def types_of(eq, side):
    """Two classes and every behaviour the partner side holds: the partner types the identities are checked for."""
    return [(cls, b) for cls in (eq.st.classes[1], eq.st.classes[-2]) for b in eq.st.behaviours[eq.st.partner[side]]]


def lasting_of(eq):
    return [k for k in eq.pathogens if k not in CURABLE]


def years_to_hiv_diagnosis(nw, behaviour):
    """(D,) years from infection to diagnosis under a behaviour's testing, as `Equilibrium._weights` has them."""
    interval = nw.net["behaviours"][behaviour]["testing_interval_days"]
    return nw.g("hiv_years_to_diagnosis_unscreened", "hiv") if interval is None else interval / 730.0 + nw.g("hiv_test_window_days", "hiv") / 365.0


def removal_of(nw, k, behaviour):
    """(D,) rate a year at which a lasting infection of unknown status stops being a source: HPV clears, HIV is diagnosed."""
    if k in HPV_TYPES:
        return 1 / nw.g("prevalent_years_per_infection", k, "2026")
    return 1 / years_to_hiv_diagnosis(nw, behaviour) if k == "hiv" else np.zeros(nw.D)


def reached_by(h, mu, t):
    """A pair, one site: the chance that a partner who carried it from the start (hazard h a year to you, removed at
    rate mu) has reached you by year t, and the expected reaches by then per unit of the partner's inflow a year."""
    total = h + mu
    share = np.divide(h, total, out=np.zeros_like(h), where=total > 0)
    gone = -np.expm1(-total * t)
    return share * gone, share * (t - np.divide(gone, total, out=np.full_like(h, t), where=total > 0))


def group_joins_your_own_partners(nw, run, eq, sc, side, own, N):
    """Whether every headline key of a scenario with a named group is put together from its parts as stated: for each
    infection, the chance that you are not protected times one minus the escape from your own outside partners'
    hazard (the rate of someone in a group with N outside partners) plus the group's; the expected first
    acquisitions, the same share times your own rate plus the group's introductions; QALYs, those times the loss per
    infection; and the groups of infections from their members. Asserts, and returns True."""
    risk, parts, host = run.risk(sc), run.parts(sc), nw.host(eq.system, side)
    for k in eq.pathogens:
        new, sus = parts["new"][k], parts["susceptible"][k]
        assert np.array_equal(new, run.outside(k, eq.system, side, N, own, in_group=True)["lam_any"]) and np.all(new > 0), k
        assert np.all(parts["group"][k] >= 0) and parts["group"][k].any() and parts["group_intro"][k].any(), k
        assert close(risk[k], sus * -np.expm1(-(new + parts["group"][k])), rtol=1e-12), k
        assert close(risk[f"infections_{k}"], sus * (new + parts["group_intro"][k]), rtol=1e-12), k
        assert close(risk[f"qaly_{k}"], sus * (new + parts["group_intro"][k]) * nw.g("qaly_loss_per_infection", k, "2026", host=host), rtol=1e-12), k
    members = {"": eq.pathogens, "_ex_hpv": [k for k in eq.pathogens if k not in HPV_TYPES],
               "_ex_hpv_trich": [k for k in eq.pathogens if k not in HPV_TYPES and k != "trichomoniasis"]}
    for name, ks in members.items():
        assert close(risk["infections" + name], sum(risk[f"infections_{k}"] for k in ks), rtol=1e-12), name
        assert close(risk["any" + name], 1 - np.prod([1 - risk[k] for k in ks], axis=0), rtol=1e-12), name
    assert close(risk["qaly"], sum(risk[f"qaly_{k}"] for k in eq.pathogens), rtol=1e-12)
    assert close(risk["infections_curable"], sum(risk[f"infections_{k}"] for k in eq.pathogens if k in CURABLE), rtol=1e-12)
    return True


@places
def test_a_typed_established_open_partner_is_ongoing_partner_for_curable_infections(nw, run, profile, pool, system, side, own):
    """One established partner of a population type who keeps the type's outside partners gives you, of each curable
    infection, what `Equilibrium.ongoing_partner` gives: for two classes and every behaviour the partner side holds,
    and with your routine a network behaviour (the partnership's condom use is then the mean of the two) or a
    strategy (then your own): the two branches of `_encounter_hazard`. With no outside partners of your own it is
    your whole risk. The seeds say why: at each of the partner's sites, the type's new infections a year times
    h D / (1 + h D), and no stock (an established partner's state is the group's own). An MSM partner without the
    population's unnamed ongoing partners brings only what his new partners give him, which is less."""
    eq = nw.solve(system, "2026")
    st, s2 = eq.st, eq.st.partner[side]
    keeps = "population" if system == "msm" else 0
    for mine in (own, BIO):
        for cls, b in types_of(eq, side):
            a2, b2 = st.classes.index(cls), st.behaviours[s2].index(b)
            sc = typed_pair(nw, system, side, mine, cls, b, ongoing=keeps)
            risk, parts = run.risk(sc), run.parts(sc)
            for k in (k for k in eq.pathogens if k in CURABLE):
                want = eq.ongoing_partner(k, side, mine, cls, b)
                assert close(-np.expm1(-parts["group"][k]), want, rtol=1e-9), (k, mine, cls, b)
                assert close(risk[k], want, rtol=1e-9) and not parts["new"][k].any() and np.any(want > 0), (k, mine, cls, b)
                seeds = parts["seeds"][k]
                x = eq._encounter_hazard(k, side, mine)[b2] * eq._durations(k, s2)[b2]
                assert [(s["member"], s["site"]) for s in seeds] == [("partner", site) for site in eq.comps[k][s2]]
                for y, seed in enumerate(seeds):
                    assert not seed["stock"].any() and close(seed["reach"], (x / (1 + x))[y], rtol=1e-12), (k, y)
                    assert np.array_equal(seed["flow"], eq.lam[k][s2][a2, b2][y] * (1 - eq.prev[k][s2][a2, b2][y])), (k, y)
                assert close(parts["group_intro"][k], sum(s["flow"] * s["reach"] for s in seeds), rtol=1e-12)
    if system == "msm":
        cls, b = types_of(eq, side)[0]
        a2, b2 = st.classes.index(cls), st.behaviours[s2].index(b)
        alone, among = (run.parts(typed_pair(nw, system, side, own, cls, b, ongoing=ongoing)) for ongoing in (0, "population"))
        for k in ("chlamydia", "gonorrhea", "syphilis"):
            new_only = np.maximum(eq.lam[k][s2][a2, b2] - eq.inflow[k][s2][a2, b2], 0.0) * (1 - eq.prev[k][s2][a2, b2])
            assert all(np.array_equal(seed["flow"], new_only[y]) for y, seed in enumerate(alone["seeds"][k]))
            assert np.all(alone["group"][k] < among["group"][k])


@places
def test_a_typed_new_open_partner_is_ongoing_partner_for_lasting_infections_where_nobody_is_vaccinated(nw, run, unremoved, profile, pool, system, side, own):
    """A new partner of a population type gives you, of each lasting infection, `ongoing_partner`'s first year together
    (what they may carry already, and what they acquire during the year), when the group's history is replayed with
    nothing ending and in the draws in which nobody of the partner's side is vaccinated. With HPV clearing and HIV
    diagnosed along the way (the default) the same pair gives less of those, and the same of HSV-2, which never ends."""
    eq = nw.solve(system, "2026")
    s2 = eq.st.partner[side]
    keeps = "population" if system == "msm" else 0
    checked = set()
    for mine in (own, BIO):
        for cls, b in types_of(eq, side):
            sc = typed_pair(nw, system, side, mine, cls, b, together="new", ongoing=keeps)
            parts, removed = unremoved.parts(sc), run.parts(sc)
            for k in lasting_of(eq):
                free = eq.immune[k][s2] == 0
                want = eq.ongoing_partner(k, side, mine, cls, b)
                assert close(-np.expm1(-parts["group"][k])[free], want[free], rtol=1e-7, atol=1e-14), (k, mine, cls, b)
                if free.all():
                    checked.add(k)
                    assert np.all(want > 0) and np.all(removed["group"][k] <= parts["group"][k] * (1 + 1e-9)), (k, mine, cls, b)
            assert np.array_equal(removed["group"]["hsv2"], parts["group"]["hsv2"])
            for k in ("hpv_other", "hiv"):
                assert removed["group"][k].mean() < 0.999 * parts["group"][k].mean(), (k, cls, b)
    assert checked == {"hpv_other", "hsv2", "hiv"}


@places
def test_a_vaccinated_new_open_partner_is_the_all_or_nothing_expression_and_never_above_ongoing_partner(nw, run, unremoved, profile, pool, system, side, own):
    """For hepatitis B and vaccine-type HPV a new partner is protected entirely, with the chance v of their type, or not
    at all, and then carries and catches what the type's unprotected members do: the risk is v x 0 + (1 - v) x the
    risk from an unprotected partner, written out here. `ongoing_partner` spreads the type's prevalence over
    everyone, which is never less: the two differ, and the scenario is the lower in every draw."""
    eq = nw.solve(system, "2026")
    st, s2 = eq.st, eq.st.partner[side]
    keeps = "population" if system == "msm" else 0
    for mine in (own, BIO):
        for cls, b in types_of(eq, side):
            a2, b2 = st.classes.index(cls), st.behaviours[s2].index(b)
            parts = unremoved.parts(typed_pair(nw, system, side, mine, cls, b, together="new", ongoing=keeps))
            for k in ("hbv", "hpv9v"):
                v = eq.immune[k][s2]
                h, src = eq._encounter_hazard(k, side, mine)[b2], eq._partner_state(k, side)[a2, b2]
                prev2, lam2 = eq.prev[k][s2][a2, b2], eq.lam[k][s2][a2, b2]
                hs = np.maximum(h, 1e-12)
                during = 1 + np.expm1(-hs) / hs
                escaped = np.prod(1 - src / (1 - v) * -np.expm1(-h), axis=0) * np.exp(-(lam2 * np.maximum(1 - prev2 / (1 - v), 0) * during).sum(0))
                got, leaky = -np.expm1(-parts["group"][k]), eq.ongoing_partner(k, side, mine, cls, b)
                assert np.all(v > 0) and np.all(v < 1)
                assert close(got, 1 - (v + (1 - v) * escaped), rtol=1e-7, atol=1e-14), (k, mine, cls, b)
                assert np.all(got <= leaky + 1e-12) and (k == "hbv" or got.mean() < 0.99 * leaky.mean()), (k, mine, cls, b)


@places
def test_a_typed_member_of_a_new_closed_group_is_closed_group_member(nw, run, unremoved, profile, pool, system, side, own):
    """A new partner of a population type with no outside partners gives you `closed_group_member`: only what they
    brought, a curable infection ever before it clears and a lasting one in the first year, and after a negative
    test on the day only what the test missed (lasting infections replayed with nothing ending, in the draws in
    which nobody of the partner's side is vaccinated). A test lowers chlamydia and leaves herpes as it was. Two such
    partners who are not each other's are independent: one minus the product of escaping each."""
    eq = nw.solve(system, "2026")
    s2 = eq.st.partner[side]
    by_run = lambda k: run if k in CURABLE else unremoved
    for cls, b in types_of(eq, side):
        group = {}
        for tested in (False, True):
            sc = typed_pair(nw, system, side, own, cls, b, together="new", partners=0, status=Status(tested_days_ago=0 if tested else None))
            for k in eq.pathogens:
                free = eq.immune[k][s2] == 0
                group[k, tested] = by_run(k).parts(sc)["group"][k]
                want = eq.closed_group_member(k, side, own, cls, b, tested)
                assert close(-np.expm1(-group[k, tested])[free], want[free], rtol=1e-7, atol=1e-14), (k, cls, b, tested)
                assert not by_run(k).parts(sc)["new"][k].any() and all(not seed["flow"].any() for seed in by_run(k).parts(sc)["seeds"][k])
        assert np.all(group["chlamydia", True] < group["chlamydia", False]) and np.array_equal(group["hsv2", True], group["hsv2", False])
    first, second = types_of(eq, side)[0], types_of(eq, side)[-1]
    people = (Person("you", own, side=side), typed(nw, system, side, *first, name="a", partners=0), typed(nw, system, side, *second, name="b", partners=0))
    two = Scenario(f"two closed {system} {side}", "Two new partners", system, people,
                   (Partnership("you", "a", "ongoing", "routine", "new"), Partnership("you", "b", "ongoing", "routine", "new")), tell=False)
    for k in eq.pathogens:
        free = eq.immune[k][s2] == 0
        each = [eq.closed_group_member(k, side, own, cls, b, False) for cls, b in (first, second)]
        got = -np.expm1(-by_run(k).parts(two)["group"][k])
        assert close(got[free], (1 - (1 - each[0]) * (1 - each[1]))[free], rtol=1e-7, atol=1e-14), k
        assert [seed["member"] for seed in by_run(k).parts(two)["seeds"][k]] == ["a"] * len(eq.comps[k][s2]) + ["b"] * len(eq.comps[k][s2])


@places
def test_an_exclusive_long_couple_has_no_curable_risk_and_the_closed_form_lasting_risk(nw, run, profile, pool, system, side, own):
    """Ten years together and no outside partners on either side: nothing curable comes in, so every curable figure is
    exactly zero, in both readings, per year and in days infected. What is left is a lasting infection the partner
    has carried since before and has not yet passed on. For each of the partner's sites that is the pair's closed
    form, p (S(11) - S(10)) / (1 - p S(10)), with HPV clearing and HIV diagnosed along the way, the sites and the
    partner's two alternatives (protected or not) combined by the chance that each has not reached you so far, and
    times the chance that you yourself are not protected. For hepatitis B that is the chance given that you have not
    been reached, which is below the share of people like you who are not protected. For vaccine-type HPV it is that
    share itself: HPV clears, so not having been reached is not being uninfected today, and nobody knows it of
    themselves."""
    eq = nw.solve(system, "2026")
    st, s2 = eq.st, eq.st.partner[side]
    for cls, b in types_of(eq, side):
        a2, b2 = st.classes.index(cls), st.behaviours[s2].index(b)
        sc = typed_pair(nw, system, side, own, cls, b, partners=0)
        risk, parts = run.risk(sc), run.parts(sc)
        curable = [k for k in eq.pathogens if k in CURABLE]
        nothing = [f"{stem}{k}" for k in curable for stem in ("", "fp_", "per_year_", "days_infected_", "infections_", "qaly_")]
        for key in nothing + ["curable", "infections_curable", "per_year", "per_year_ex_trich", "days_infected", "days_infected_ex_trich"]:
            assert not risk[key].any(), (key, cls, b)
        for k in lasting_of(eq):
            v, v0 = eq.immune[k][s2], nw.immune_share(k, system, side, "2026", f"net_{own}")
            h, p = eq._encounter_hazard(k, side, own)[b2], eq._partner_state(k, side)[a2, b2] / (1 - v)
            mu = removal_of(nw, k, b)
            before, after = reached_by(h, mu, 10.0)[0], reached_by(h, mu, 11.0)[0]
            this_year = 1 - np.prod(1 - p * (after - before) / (1 - p * before), axis=0)     # reached this year, if the partner is not protected
            unreached = v + (1 - v) * np.prod(1 - p * before, axis=0)                        # U0: not reached so far, over the partner's two alternatives
            group = (1 - v) * np.prod(1 - p * before, axis=0) * this_year / unreached
            mine = 1 - v0 if k in HPV_TYPES else (1 - v0) * unreached / (v0 + (1 - v0) * unreached)
            assert close(risk[k], mine * group, rtol=1e-9, atol=1e-14), (k, cls, b)
            assert close(parts["susceptible"][k], mine, rtol=1e-12) and close(-np.expm1(-parts["group"][k]), group, rtol=1e-9, atol=1e-14), (k, cls, b)
            assert np.array_equal(risk[f"fp_{k}"], risk[k]) or k in HPV_TYPES
            assert all(np.array_equal(seed["entry"], seed["stock"]) for seed in parts["seeds"][k])          # no inflow: nothing to back-date
            if k == "hbv":
                some = group > 0
                assert np.all((v0 > 0) & (v0 < 1) & (unreached < 1)) and np.all(risk[k][some] < ((1 - v0) * group)[some]) and some.any(), (cls, b)
            elif k == "hpv9v":                               # the pair has not reached you with a chance below 1, and your share stays
                assert np.all((v0 > 0) & (v0 < 1) & (unreached < 1)) and np.array_equal(parts["susceptible"][k], 1 - v0), (cls, b)
            else:
                assert not v0.any() and not v.any() and np.array_equal(parts["susceptible"][k], np.ones(nw.D)), k
        assert np.all(risk["hsv2"] > 0) and np.all(risk["any"] < 0.2)


def test_a_behaviour_the_population_does_not_hold_is_refused_when_the_scenario_is_added(nw):
    """Heterosexual people and WSW hold no quarterly testers in 2026, so there is no solved type to read such a person
    from: as your routine or as a typed partner's behaviour it is refused when the scenario is added, by name, and
    the run takes nothing in. Among MSM the same behaviour is a type, and the scenario is evaluated."""
    fresh = ScenarioRun(nw)
    for system, side in (("het", "women"), ("het", "men"), ("wsw", "women")):
        theirs = nw.net["systems"][system]["sides"][side]["partner_side"]
        cls = nw.solve(system, "2026").st.classes[2]
        for refused, who in ((dating(system, side, "quarterly", 5), f"quarterly {side}"),
                             (typed_pair(nw, system, side, "unscreened", cls, "quarterly"), f"quarterly {theirs}"),
                             (typed_pair(nw, system, side, "quarterly", cls, "annual"), f"quarterly {side}")):
            for add in (lambda: fresh.add(refused), lambda: fresh.risk(refused), lambda: ScenarioRun(nw, {refused.name: refused})):
                with pytest.raises(ValueError, match="scenario validation failed") as raised:
                    add()
                assert f"scenario {refused.name}: " in str(raised.value) and f"the {system} system holds no {who}" in str(raised.value)
    assert not fresh.scenarios
    held = typed_pair(nw, "msm", "men", "quarterly", "p5_9", "quarterly")
    fresh.add(held, dating("msm", "men", "quarterly", 5))
    assert set(fresh.scenarios) == {held.name, dating("msm", "men", "quarterly", 5).name} and np.all(fresh.risk(held)["any"] > 0)


def test_named_ongoing_partners_reproduce_the_populations_inflow_before_kappa(nw):
    """What the population's unnamed main and casual partners give an MSM man, before the multiplier, is what the same
    partners give him as named ones. For each kind, class and behaviour, one pair: he has no outside partners, the
    partner is that type without unnamed ongoing partners of his own, the partnership has the kind's encounters, and
    lasting infections are read as the population reads them for ongoing partners (`lasting="steady"`). The pairs'
    expected introductions, weighted by how many partners of each kind a man of his class holds and by who they are,
    are `Equilibrium._ongoing_inflow`. The identity is on the expected introductions, which are linear: for
    vaccine-type HPV the protected and unprotected alternatives then add up to the population's share. Hepatitis B
    is imported, the population has no such term for it, and the steady reading has no figure."""
    eq = nw.solve("msm", "2026")
    st, own = eq.st, "quarterly"
    steady = ScenarioRun(nw, lasting="steady")
    cw = st.class_weights("men", 5.0)                                                       # the reference man: (A, D)
    parts = {}
    for kind in st.ongoing:
        for a2, cls in enumerate(st.classes):
            for b in st.behaviours["men"]:
                alone = {"partners": 0} if st.exclusive.get(kind) == a2 else {}              # as partners of that kind they have no one else
                parts[kind, a2, b] = steady.parts(typed_pair(nw, "msm", "men", own, cls, b, encounters=kind, **alone))
    assert len(parts) == 48
    for k in ("chlamydia", "gonorrhea", "syphilis", "hsv2", "hiv", "hpv9v", "hpv_other"):
        wu, _ = eq.w[k]["men"]
        inc2 = np.maximum(eq.lam[k]["men"] - eq.inflow[k]["men"], 0.0) * np.maximum((1 - eq.immune[k]["men"]) - eq.prev[k]["men"], 0.0)
        want = eq._ongoing_inflow(k, "men", inc2, wu, own, cw, any_site=True, counts="population")[0]
        got = sum(cw[a] * st.ongoing[kind]["men"][a] * st.mix_ongoing[kind]["men"][a, a2] * st.beh["men"][a2, b2] * parts[kind, a2, b]["group_intro"][k]
                  for kind in st.ongoing for a in range(len(st.classes)) for a2 in range(len(st.classes)) for b2, b in enumerate(st.behaviours["men"]))
        assert close(got, want, rtol=1e-9) and np.all(want > 0), k
        assert all(np.array_equal(p["group"][k], p["group_intro"][k]) for p in parts.values()), k
    assert all(np.isnan(p["group"]["hbv"]).all() for p in parts.values())
    with pytest.raises(ValueError, match="lasting='steady' has no rates for hbv, which the msm system imports"):
        steady.group_rates(typed_pair(nw, "msm", "men", own, "p2_4", "annual", encounters="main"), "hbv")
    main, casual = (parts[kind, 2, "annual"]["group_intro"]["chlamydia"] for kind in ("main", "casual"))
    assert np.all(main > casual)                                                             # more encounters a year, more of it passed on


@places
def test_a_pairs_first_passage_infections_per_year_and_days_infected_are_its_joint_chain(nw, run, profile, pool, system, side, own):
    """For a curable infection in an established open pair, with outside partners of your own, the arrays handed to
    the engine are the population's: your any-site rate from outside and the partner's by site and summed; at each
    site the rate at which a type's infection ends, one over the years it lasts, and the part of that rate that is a
    diagnosis; each person taken as one state, with every site counted by where an infection sits (how readily it
    enters there times how long it stays): the clearance, the diagnosis rate, and the hazard between the two, which
    by the partner's site is the one `ongoing_partner` uses and by yours its mirror. First passage, infections per
    calendar year, days infected and the overlap index are then the four-state chain of who is infected, written out
    here draw by draw, started from its own stationary state given that you are uninfected. The headline is put
    together from your own outside partners and the group (`group_joins_your_own_partners`). Telling leaves the reach
    reading as it was (the first hit comes before anyone's diagnosis can matter to you) and lowers days infected: it
    clears the partner who would reinfect you, and you when the partner is found. Infections per year move either
    way: the time it frees is time exposed to your own outside partners. In a new pair the start is what the
    partner's type carries today, and infections per year, which describe the arrangement once it has lasted, are
    the established pair's."""
    eq = nw.solve(system, "2026")
    st, s2 = eq.st, eq.st.partner[side]
    cls, b = st.classes[2], st.behaviours[s2][-1]
    a2, b2 = st.classes.index(cls), st.behaviours[s2].index(b)
    scs = {tell: typed_pair(nw, system, side, own, cls, b, tell=tell, you={"partners": 2}) for tell in (False, True)}
    for k in (k for k in eq.pathogens if k in CURABLE):
        for tell, sc in scs.items():
            risk, parts, rates = run.risk(sc), run.parts(sc), run.group_rates(sc, k)
            assert rates.n == 2 and rates.tell is tell and rates.age[0, 1] == rates.age[1, 0] == 10 and not rates.prior.any()
            assert np.array_equal(rates.inflow[0], run.outside(k, system, side, 2, own, in_group=True)["lam_any"]) and np.all(rates.inflow[0] > 0)
            from_new = np.maximum(eq.lam[k][s2][a2, b2] - eq.inflow[k][s2][a2, b2], 0.0) if k in eq.inflow else eq.lam[k][s2][a2, b2]
            assert np.array_equal(rates.inflow[1], from_new.sum(0))            # the partner has no unnamed ongoing partners
            assert close(rates.rho[0], clearance_of_a_behaviour(nw, eq, k, side, own), rtol=1e-10)
            assert close(rates.rho[1], clearance_of_a_behaviour(nw, eq, k, s2, b), rtol=1e-10)
            sits = [sites_of_a_behaviour(nw, eq, k, s, behaviour) for s, behaviour in ((side, own), (s2, b))]               # (X, D) you, (J, D) the partner
            for i, (s, behaviour) in enumerate(((side, own), (s2, b))):
                years, found = course_of_a_behaviour(nw, eq, k, s, behaviour)
                assert np.all(found > 0) and np.all(found < 1)
                assert close(rates.rho[i], (sits[i] / years).sum(0), rtol=1e-10) and close(rates.delta[i], (sits[i] * found / years).sum(0), rtol=1e-10), (k, i)
                if i == 1:
                    by_site = [(seed.rho, 1 / years[y], seed.delta, found[y] / years[y]) for y, seed in enumerate(rates.seeds)]
                    assert all(close(rho, ends, rtol=1e-12) and close(delta, diagnosed, rtol=1e-12) for rho, ends, delta, diagnosed in by_site), k
            into_you = eq._encounter_hazard(k, side, own)[b2]                               # (J, D), by the partner's site
            into_partner = eq._encounter_hazard(k, s2, b)[st.behaviours[side].index(own)]   # (X, D), by your site: the mirror call
            assert [seed.site for seed in rates.seeds] == eq.comps[k][s2] and all(np.array_equal(seed.h[0], into_you[y]) for y, seed in enumerate(rates.seeds))
            assert close(rates.eta[0, 1], (sits[1] * into_you).sum(0), rtol=1e-10) and close(rates.eta[1, 0], (sits[0] * into_partner).sum(0), rtol=1e-10), k
            for d in (0, 61, nw.D - 1):
                Q = joint_of(rates, d)
                pi = dense_pi(Q)
                free = pi[[0, 2]] / (pi[0] + pi[2])                                         # the partner's state today, given you uninfected
                passage = 1 - (free @ expm_series(Q[np.ix_([0, 2], [0, 2])])).sum()
                assert close(risk[f"fp_{k}"][d], passage, rtol=1e-8) and close(parts["first_passage"][k][d], passage, rtol=1e-8), (k, tell, d)
                assert close(risk[f"per_year_{k}"][d], pi[0] * rates.inflow[0, d] + pi[2] * (rates.inflow[0, d] + rates.eta[0, 1, d]), rtol=1e-9), (k, tell, d)
                assert close(risk[f"days_infected_{k}"][d], 365 * (pi[1] + pi[3]), rtol=1e-9) and close(parts["overlap"][k][d], (1 - pi[0]) / pi[0], rtol=1e-9)
        quiet, told = (run.risk(sc) for sc in scs.values())
        assert close(told[k], quiet[k], rtol=1e-12) and np.all(told[k] > 0)
        assert np.all(told[f"days_infected_{k}"] < quiet[f"days_infected_{k}"]) and not close(told[f"per_year_{k}"], quiet[f"per_year_{k}"], rtol=1e-6), k
    assert close(quiet["per_year"], sum(quiet[f"per_year_{k}"] for k in eq.pathogens if k in CURABLE), rtol=1e-12)
    assert not close(quiet["fp_any_ex_hpv_trich"], quiet["any_ex_hpv_trich"], rtol=1e-3)                 # the two readings are different quantities
    assert all(group_joins_your_own_partners(nw, run, eq, sc, side, own, 2) for sc in scs.values())

    new = typed_pair(nw, system, side, own, cls, b, together="new", you={"partners": 2})
    for k in (k for k in eq.pathogens if k in CURABLE):
        rates, carries = run.group_rates(new, k), 1 - np.prod(1 - eq._partner_state(k, side)[a2, b2], axis=0)
        assert np.array_equal(rates.prior[1], carries) and not rates.prior[0].any() and np.all(carries > 0)
        assert all(np.array_equal(seed.stock, eq._partner_state(k, side)[a2, b2][y]) for y, seed in enumerate(rates.seeds))
        for d in (0, 61, nw.D - 1):
            within = joint_of(rates, d)[np.ix_([0, 2], [0, 2])]
            passage = 1 - (np.array([1 - carries[d], carries[d]]) @ expm_series(within)).sum()
            assert close(run.risk(new)[f"fp_{k}"][d], passage, rtol=1e-8), (k, d)
        assert np.array_equal(run.risk(new)[f"per_year_{k}"], quiet[f"per_year_{k}"])              # a year of the arrangement once it has lasted
    assert group_joins_your_own_partners(nw, run, eq, new, side, own, 2)


@places
def test_first_passage_for_hpv_is_the_joint_chain_with_each_alternative_counted_by_being_uninfected_today(nw, run, unremoved, profile, pool, system, side, own):
    """HPV clears, so "uninfected today" includes having been reached and cleared, and its first passage comes from
    the joint chain: everyone, you included, clears at the population's rate, nobody is diagnosed, and the hazard
    between the two counts each site of the source by how readily it is infected. For the vaccine types the partner
    is protected or not: each alternative counts by the chance that you are uninfected today in it. With the partner
    protected the chain is you alone with your own outside partners. Your own protection is the share of people like
    you, in first passage, in days infected (the alternatives' shares of time) and in the headline, as it is with no
    named group; for hepatitis B, which is never lost, it is that share given that the pair has not reached you. The
    joint chain clears whatever the replay is told, while the headline follows the replay; and the headline is not
    the first-passage figure. The headline of every infection, lasting ones too, is put together from your own
    outside partners and the pair (`group_joins_your_own_partners`)."""
    eq = nw.solve(system, "2026")
    st, s2 = eq.st, eq.st.partner[side]
    cls, b = st.classes[2], st.behaviours[s2][0]
    sc = typed_pair(nw, system, side, own, cls, b, you={"partners": 2})
    risk = run.risk(sc)
    for k in HPV_TYPES:
        v, v0 = eq.immune[k][s2], nw.immune_share(k, system, side, "2026", f"net_{own}")
        base = run.group_rates(sc, k)
        assert np.array_equal(base.rho, np.broadcast_to(1 / nw.g("prevalent_years_per_infection", k, "2026"), (2, nw.D))) and not base.delta.any()
        into_you = eq._encounter_hazard(k, side, own)[st.behaviours[s2].index(b)]                  # (J, D), by the partner's site
        into_partner = eq._encounter_hazard(k, s2, b)[st.behaviours[side].index(own)]              # (X, D), by yours
        assert close(base.eta[0, 1], (sites_of_a_behaviour(nw, eq, k, s2, b) * into_you).sum(0), rtol=1e-10), k
        assert close(base.eta[1, 0], (sites_of_a_behaviour(nw, eq, k, side, own) * into_partner).sum(0), rtol=1e-10), k
        alternatives = [(base, 1 - v)]
        if k == "hpv9v":
            protected = run.group_rates(sc, k, ((1, "protected"),))
            assert np.all(v > 0) and np.all(v0 > 0) and not protected.seeds and not protected.eta.any() and not protected.inflow[1].any()
            assert close(engine.first_passage(protected), -np.expm1(-base.inflow[0]), rtol=1e-10)
            alternatives.append((protected, v))
        else:
            assert not v.any() and not v0.any()
        free = sum(w * engine.today(z)["p"] for z, w in alternatives)
        hit = sum(w * engine.today(z)["p"] * engine.first_passage(z) for z, w in alternatives)
        assert close(risk[f"fp_{k}"], (1 - v0) * hit / free, rtol=1e-10) and np.array_equal(run.parts(sc)["susceptible"][k], 1 - v0), k
        assert close(run.parts(sc)["first_passage"][k], hit / free, rtol=1e-10) and np.all(free < 1) and np.all(hit > 0)
        assert close(risk[f"days_infected_{k}"], (1 - v0) * 365 * sum(w * engine.stationary(z)["infected"][0] for z, w in alternatives), rtol=1e-10), k
        assert f"per_year_{k}" not in risk and not close(risk[f"fp_{k}"], risk[k], rtol=1e-2)
        assert not unremoved.group_rates(sc, k).rho.any() and close(unremoved.risk(sc)[f"fp_{k}"], risk[f"fp_{k}"], rtol=1e-12)
        assert not close(unremoved.risk(sc)[k], risk[k], rtol=1e-3)
    assert close(risk["fp_hpv"], 1 - (1 - risk["fp_hpv9v"]) * (1 - risk["fp_hpv_other"]), rtol=1e-12)
    assert np.all(run.parts(sc)["susceptible"]["hbv"] < 1 - nw.immune_share("hbv", system, side, "2026", f"net_{own}"))
    assert group_joins_your_own_partners(nw, run, eq, sc, side, own, 2)
    with pytest.raises(ValueError, match="'suppressed' is not 'protected'"):
        run.group_rates(sc, "hiv", ((1, "suppressed"),))
    with pytest.raises(ValueError, match="has no named group"):
        run.group_rates(dating(system, side, own, 5), "hsv2")


@places
def test_a_partner_across_whom_almost_nothing_passes_leaves_every_figure_where_dating_alone_has_it(nw, run, profile, pool, system, side, own):
    """A named partner with one encounter in a billion years is no partner. New or of ten years, with outside partners
    or without: every key is dating alone's (at five outside partners, where the encounters with each are the same in
    a named group as outside one). First passage for vaccine-type HPV is among them: your own protection there is
    the share of people like you, as with no named group, and a partnership of ten years does not change what is
    taken as known of you."""
    eq = nw.solve(system, "2026")
    cls, b = eq.st.classes[2], eq.st.behaviours[eq.st.partner[side]][-1]
    alone = run.risk(dating(system, side, own, 5))
    for together in ("new", "long"):
        for outside in ({}, {"partners": 0}):
            got = run.risk(typed_pair(nw, system, side, own, cls, b, together=together, encounters=1e-9, condoms="none", you={"partners": 5}, **outside))
            assert set(got) == set(alone)
            for key in alone:
                assert close(got[key], alone[key], rtol=1e-6, atol=1e-12), (key, together, outside)


@places
def test_a_partner_of_ten_years_does_not_lower_your_risk_of_hpv_from_your_own_outside_partners(nw, run, profile, pool, system, side, own):
    """Your own protection against vaccine-type HPV is the share of people like you, whoever your partner is: HPV
    clears, so that a partner of ten years has not reached you is not being uninfected today, and it is known of
    nobody. With five outside partners of your own, a partner of ten years, with outside partners or without, leaves
    your headline for vaccine-type HPV at or above dating alone's in every draw, and the partner with outside
    partners above it and at or above the partner without. Hepatitis B is never lost: there, not having been reached
    is being uninfected today, and the chance that you are unprotected is below the share."""
    eq = nw.solve(system, "2026")
    cls, b = eq.st.classes[2], eq.st.behaviours[eq.st.partner[side]][-1]
    alone = run.risk(dating(system, side, own, 5))
    closed, opened = (typed_pair(nw, system, side, own, cls, b, you={"partners": 5}, **outside) for outside in ({"partners": 0}, {}))
    share = {k: 1 - nw.immune_share(k, system, side, "2026", f"net_{own}") for k in ("hpv9v", "hbv")}
    for sc in (closed, opened):
        assert np.array_equal(run.parts(sc)["susceptible"]["hpv9v"], share["hpv9v"]) and np.all(share["hpv9v"] < 1)
        assert np.all(run.parts(sc)["susceptible"]["hbv"] < share["hbv"])
        assert np.all(run.risk(sc)["hpv9v"] >= alone["hpv9v"])
    assert np.all(run.risk(opened)["hpv9v"] > alone["hpv9v"]) and np.all(run.risk(opened)["hpv9v"] >= run.risk(closed)["hpv9v"])


@places
def test_your_diagnosis_rate_follows_your_routine_and_pieces_that_spell_out_a_behaviour_are_that_behaviour(nw, run, profile, pool, system, side, own):
    """How your own curable infection ends in a named group when your routine is a strategy or pieces: at each site
    one over the years it lasts under your tests, and the part of that rate that is a diagnosis, each site counted
    by where an infection sits in you. For the 2026 biomedical ideal, whose tests look at every site and for
    trichomoniasis every time, that is `Network.detection` over `Network.duration_years` at its interval. Pieces
    that spell out a network behaviour (its tests, PrEP and doxyPEP, swabs for the usual share of people) end an
    infection as the population's type does, trichomoniasis off most people's panel included. Where a system swabs
    the rectum and throat of only a share of people (MSM), tests that look everywhere end more chlamydia and
    gonorrhea in a diagnosis and leave syphilis as it was; elsewhere the choice changes nothing. And asking for the
    trichomoniasis test at every visit ends more of it in a diagnosis: the person whose panel leaves it out is then
    tested as often as the rest."""
    eq = nw.solve(system, "2026")
    cls, b = eq.st.classes[2], eq.st.behaviours[eq.st.partner[side]][-1]
    curable, host = [k for k in eq.pathogens if k in CURABLE], nw.host(system, side)
    yours = lambda routine, k: run.group_rates(typed_pair(nw, system, side, routine, cls, b, you={"partners": 2}), k)
    lumped = lambda sits, years, found: ((sits / years).sum(0), (sits * found / years).sum(0))          # clearance and diagnosis rate of the person as one state

    interval = nw.model.cfg["strategies"][BIO]["testing_interval_days"]
    assert nw.model.cfg["strategies"][BIO]["trich_test_interval_days"] == interval
    for k in curable:
        years, found = (np.stack([at(k, system, side, x, "2026", interval) for x in eq.comps[k][side]]) for at in (nw.duration_years, nw.detection))
        rho, delta = lumped(sites_of_a_strategy(nw, eq, k, side, pool, BIO, profile), years, found)
        got = yours(BIO, k)
        assert close(got.rho[0], rho, rtol=1e-10) and close(got.delta[0], delta, rtol=1e-10) and np.all(delta > 0) and np.all(delta < rho), k

    for name in ("annual", "quarterly_doxy"):
        behaviour = nw.net["behaviours"][name]
        spelt = Prevention(condoms=behaviour["condoms"], testing_interval_days=behaviour["testing_interval_days"], prep=behaviour["prep"],
                           doxypep=behaviour["doxypep"], swabs="usual")
        everywhere, asking = replace(spelt, swabs="all"), replace(spelt, trich_test_interval_days=behaviour["testing_interval_days"])
        for k in curable:
            rho, delta = lumped(sites_of_a_behaviour(nw, eq, k, side, name), *course_of_a_behaviour(nw, eq, k, side, name))
            got, full, asked = (yours(routine, k) for routine in (spelt, everywhere, asking))
            assert close(got.rho[0], rho, rtol=1e-10) and close(got.delta[0], delta, rtol=1e-10), (k, name)
            if nw.net["systems"][system].get("partial_swab_sites") and k != "syphilis":
                assert np.all(full.delta[0] > got.delta[0]) and np.all(full.rho[0] > got.rho[0]), (k, name)
            else:
                assert np.array_equal(full.delta[0], got.delta[0]) and np.array_equal(full.rho[0], got.rho[0]), (k, name)
            if k == "trichomoniasis":
                days = behaviour["testing_interval_days"]
                years, found = (at(k, system, side, "any", "2026", days) for at in (nw.duration_years, nw.detection))
                assert eq.comps[k][side] == ["any"] and np.all(nw.model.test_share(k, "2026", host) < 1)
                assert close(asked.rho[0], 1 / years, rtol=1e-12) and close(asked.delta[0], found / years, rtol=1e-12) and np.all(asked.delta[0] > got.delta[0]), name
            else:
                assert np.array_equal(asked.delta[0], got.delta[0]), (k, name)


@places
def test_the_hazard_across_a_named_partnership_follows_its_condoms_and_each_recipients_own_protection(nw, run, profile, pool, system, side, own):
    """The hazard from a partner's site into you is the partnership's encounters a year times one encounter's
    log-escape for you, with the partnership's condoms and your own doxyPEP and PrEP: no condom, always, a share of
    acts, the population's use, or what the two routines give (between two network behaviours the mean of theirs;
    with a strategy, the strategy's own). The other direction has the same condoms and the partner's own protection;
    where the routines decide and you have a strategy, your condoms hold both ways. Taken as one state, each person
    passes it on at the hazards from their sites, each site counted by where an infection sits in them. Encounters
    are a number or one of the dataset's rows by name. The strategy registered for a partnership's encounters holds
    what its name says: that condom mode, the recipient's doxyPEP and PrEP, and nothing else; with the population's
    condom use it is the network's own strategy for a recipient of that behaviour."""
    eq = nw.solve(system, "2026")
    st, s2 = eq.st, eq.st.partner[side]
    cls, b = st.classes[2], st.behaviours[s2][-1]
    net, behaviours, strategies = nw.net, nw.net["behaviours"], nw.model.cfg["strategies"]
    edge = lambda mode, routine: edge_name(mode, routine["doxypep"], routine["prep"])
    both_condoms = (0.0 if behaviours[own]["condoms"] == "none" else 1.0) / 2 + (0.0 if behaviours[b]["condoms"] == "none" else 1.0) / 2
    kinds = {"msm": ("main", "casual"), "het": ("established",), "wsw": ("established",)}[system]
    rows = {30: np.full(nw.D, 30.0), "ongoing": nw.g("ongoing_encounters_per_year"),
            **{kind: nw.g(f"{kind}_partnership_encounters_per_year", population=net["systems"][system]["sides"][side]["population"]) for kind in kinds}}
    assert all(not np.array_equal(rows[kind], rows["ongoing"]) for kind in kinds)
    with_condoms = {"msm": "ideal_2026_biomedical_condoms_perfect", "het": "ideal_2006_realistic"}.get(system)
    cases, edges = [], []       # your routine, the partnership's condoms, then (strategy, scale) into you and into the partner; (mode, recipient) of each edge
    for condoms, mode, scale in (("none", "always", 0.0), ("always", "always", 1.0), (0.3, "always", 0.3), ("realistic", "realistic", 1.0)):
        if system != "wsw" or condoms == "none":
            for mine in (own, BIO):
                spec = behaviours[mine] if mine == own else strategies[mine]
                cases.append((mine, condoms, (edge(mode, spec), scale), (edge(mode, behaviours[b]), scale)))
                edges += [(mode, spec), (mode, behaviours[b])]
    cases.append((own, "routine", (eq._recipient(own), both_condoms), (eq._recipient(b), both_condoms)))
    cases.append((BIO, "routine", (BIO, 1.0), (edge("always", behaviours[b]), 0.0)))                # the 2026 biomedical ideal has no condoms
    if with_condoms is not None:
        mode = strategies[with_condoms]["condoms"]["anal" if system == "msm" else "vaginal"]
        assert mode == {"msm": "always", "het": "realistic"}[system]
        cases.append((with_condoms, "routine", (with_condoms, 1.0), (edge(mode, behaviours[b]), 1.0)))
    seen = {}
    for mine, condoms, to_you, to_partner in cases:
        for encounters, a_year in rows.items() if (mine, condoms) == (own, "none") else [("ongoing", rows["ongoing"])]:
            sc = typed_pair(nw, system, side, mine, cls, b, condoms=condoms, encounters=encounters)
            for k in eq.pathogens:
                rates = run.group_rates(sc, k)
                want = -nw.log_escape(k, system, side, "2026", *to_you, encounters=1, any_site=True)[0] * a_year              # (J, D), by the partner's site
                back = -nw.log_escape(k, system, s2, "2026", *to_partner, encounters=1, any_site=True)[0] * a_year            # (X, D), by yours
                assert all(close(seed.h[0], want[y], rtol=1e-12) and not seed.h[1].any() for y, seed in enumerate(rates.seeds)), (k, mine, condoms, encounters)
                sits = sites_of_a_behaviour(nw, eq, k, side, own) if mine == own else sites_of_a_strategy(nw, eq, k, side, pool, mine, profile)
                assert close(rates.eta[1, 0], (sits * back).sum(0), rtol=1e-10), (k, mine, condoms, encounters)
                assert close(rates.eta[0, 1], (sites_of_a_behaviour(nw, eq, k, s2, b) * want).sum(0), rtol=1e-10), (k, mine, condoms, encounters)
                if (mine, condoms) == (own, "realistic"):
                    internal = -nw.log_escape(k, system, side, "2026", eq._recipient(own), 1.0, encounters=1, any_site=True)[0] * a_year
                    assert close(want, internal, rtol=1e-12), k
                seen[k, mine, condoms, encounters] = rates.seeds[0].h[0]
    for mode, spec in edges:
        assert strategies[edge(mode, spec)] == Network._strategy("scenario edge", mode, None, spec["doxypep"], spec["prep"]), (mode, spec["label"])
    assert {mode for mode, _ in edges} == ({"always"} if system == "wsw" else {"always", "realistic"}) and any(spec["doxypep"] for _, spec in edges)
    assert close(seen["hsv2", own, "none", 30] * rows["ongoing"], seen["hsv2", own, "none", "ongoing"] * 30.0, rtol=1e-12)
    if system != "wsw":                 # condoms lower the hazard by their share of acts; between women there are none
        none, some, every = (seen["hsv2", own, condoms, "ongoing"] for condoms in ("none", 0.3, "always"))
        assert np.all(every < some) and np.all(some < none)
    hiv_bio, hiv_own = seen["hiv", BIO, "none", "ongoing"], seen["hiv", own, "none", "ongoing"]
    assert np.all(hiv_bio <= hiv_own) and (system == "wsw" or hiv_bio.mean() < 0.5 * hiv_own.mean())      # PrEP is the recipient's own


@places
def test_an_open_established_pair_replays_its_history_from_a_back_dated_entry(nw, run, profile, pool, system, side, own):
    """A partner of two or ten years who keeps outside partners, for the lasting infections without a vaccine: at each
    of the partner's sites, what they carried on entering is the stock from which their inflow, less removal, brings
    them to the population's figure today (floored at nothing, never above today's figure), and your risk this year
    is the pair's closed form given that you have not been reached so far: the stock's term and the inflow's, with
    HPV clearing and HIV diagnosed. With `backdate=False` the population's figure is the entry stock itself, which
    is never less. The seeds carry today's figure, the entry stock and what the dynamics make the partner carry
    today: today's figure wherever neither limit binds."""
    eq = nw.solve(system, "2026")
    st, s2 = eq.st, eq.st.partner[side]
    cls, b = st.classes[2], st.behaviours[s2][-1]
    a2, b2 = st.classes.index(cls), st.behaviours[s2].index(b)
    keeps, flat = "population" if system == "msm" else 0, ScenarioRun(nw, backdate=False)
    for together, T in (("years", 2.0), ("long", 10.0)):
        sc = typed_pair(nw, system, side, own, cls, b, together=together, ongoing=keeps)
        for k in ("hpv_other", "hsv2", "hiv"):
            h, mu = eq._encounter_hazard(k, side, own)[b2], removal_of(nw, k, b)
            p, f = eq._partner_state(k, side)[a2, b2], eq.lam[k][s2][a2, b2] * np.maximum(1 - eq.prev[k][s2][a2, b2], 0.0)
            grow = np.where(mu > 0, np.expm1(mu * T) / np.where(mu > 0, mu, 1.0), T)
            unclipped = p - (f - mu * p) * grow
            (S0, A0), (S1, A1) = reached_by(h, mu, T), reached_by(h, mu, T + 1)
            closed = lambda stock: (np.log1p(-stock * S0) - np.log1p(-stock * S1) + f * (A1 - A0)).sum(0)
            entry = np.clip(unclipped, 0.0, p)
            assert close(run.parts(sc)["group"][k], closed(entry), rtol=1e-9, atol=1e-13), (k, together)
            assert close(flat.parts(sc)["group"][k], closed(p), rtol=1e-9, atol=1e-13), (k, together)
            assert np.all(run.parts(sc)["group"][k] <= flat.parts(sc)["group"][k] * (1 + 1e-9)) and np.all(f > 0)
            for y, (seed, plain) in enumerate(zip(run.parts(sc)["seeds"][k], flat.parts(sc)["seeds"][k])):
                assert np.array_equal(seed["stock"], p[y]) and close(seed["entry"], entry[y], rtol=1e-12, atol=1e-300) and np.array_equal(plain["entry"], p[y])
                assert "carried" not in plain and np.all(seed["carried"] >= 0)
                inside = (unclipped[y] > 0) & (unclipped[y] < p[y])
                assert close(seed["carried"][inside], p[y][inside], rtol=1e-9) and np.all(seed["carried"][unclipped[y] < 0] > p[y][unclipped[y] < 0])
        assert run.parts(sc)["flags"] == []


@places
def test_a_star_with_an_established_and_a_new_partner_is_its_two_pairs_and_one_joint_chain(nw, run, profile, pool, system, side, own):
    """You with two outside partners a year, a partner of ten years who has outside partners, and a new partner who has
    none and tested negative 30 days ago; the two are not each other's. Neither reaches you through the other, so
    what the group adds, as a hazard and as expected introductions, is the two pairs' added up, for every
    infection. One partnership that is not new makes the group established: your chance of being unprotected
    against hepatitis B is the old pair's (the new one has not had time to reach you), and with two partners of
    some years it is weighed by the product of the two pairs' chances of not having reached you. For a curable
    infection the joint chain has eight states: it starts from the old pair at its own stationary state, given you
    uninfected, times what the new partner's type carries 30 days after a negative test; infections per year and
    days infected are those of the eight states once the arrangement has lasted. With telling and without."""
    eq = nw.solve(system, "2026")
    st, s2, nan = eq.st, eq.st.partner[side], float("nan")
    (cls_old, b_old), (cls_new, b_new) = (st.classes[3], st.behaviours[s2][0]), (st.classes[1], st.behaviours[s2][-1])
    you = Person("you", own, side=side, partners=2)
    old, new = typed(nw, system, side, cls_old, b_old, name="old"), typed(nw, system, side, cls_new, b_new, name="new", partners=0, status=Status(tested_days_ago=30))
    since, begun = Partnership("you", "old", "ongoing", "routine", "long"), Partnership("you", "new", 40.0, "none", "new")
    for tell in (False, True):
        star, with_old, with_new = (Scenario(f"star {system} {side} {tell} {len(people)} {people[-1].name}", "A star", system, people, joined, tell=tell)
                                    for people, joined in (((you, old, new), (since, begun)), ((you, old), (since,)), ((you, new), (begun,))))
        risk, whole, first, second = run.risk(star), run.parts(star), run.parts(with_old), run.parts(with_new)
        for k in eq.pathogens:
            assert close(whole["group"][k], first["group"][k] + second["group"][k], rtol=1e-9, atol=1e-15), (k, tell)
            assert close(whole["group_intro"][k], first["group_intro"][k] + second["group_intro"][k], rtol=1e-9, atol=1e-15), (k, tell)
            assert close(whole["susceptible"][k], first["susceptible"][k], rtol=1e-12) and np.array_equal(second["susceptible"][k], 1 - whole["immune"][k]), (k, tell)
        assert np.all(whole["susceptible"]["hbv"] < 1 - whole["immune"]["hbv"])
        assert group_joins_your_own_partners(nw, run, eq, star, side, own, 2)
        for k in (k for k in eq.pathogens if k in CURABLE):
            rates = run.group_rates(star, k)
            by_site = eq._partner_state(k, side, 30, True)[st.classes.index(cls_new), st.behaviours[s2].index(b_new)]     # (J, D): 30 days after the test
            carries = 1 - np.prod(1 - by_site, axis=0)
            assert rates.n == 3 and np.array_equal(rates.age, [[nan, 10, 0], [10, nan, nan], [0, nan, nan]], equal_nan=True)
            assert not rates.prior[:2].any() and np.array_equal(rates.prior[2], carries) and np.all(carries > 0)
            assert [seed.member for seed in rates.seeds] == [1] * len(by_site) + [2] * len(by_site)
            for y, (theirs, mine) in enumerate(zip(rates.seeds[:len(by_site)], rates.seeds[len(by_site):])):
                assert theirs.flow.any() and not theirs.stock.any(), k                  # the old partner: what they catch, and no stock
                assert not mine.flow.any() and np.array_equal(mine.stock, by_site[y]), k    # the new one: what they carry on the day
            free = [0, 2, 4, 6]                             # the states with you uninfected: bit 1 the old partner, bit 2 the new one
            for d in (0, 61, nw.D - 1):
                Q = joint_of(rates, d)
                before = dense_pi(dense_joint(rates.eta[:2, :2, d], rates.rho[:2, d], rates.delta[:2, d], rates.inflow[:2, d], tell))       # you and the old partner
                has = before[2] / (before[0] + before[2])
                start = np.array([(1 - has) * (1 - carries[d]), has * (1 - carries[d]), (1 - has) * carries[d], has * carries[d]])
                passage = 1 - (start @ expm_series(Q[np.ix_(free, free)])).sum()
                assert close(risk[f"fp_{k}"][d], passage, rtol=1e-8), (k, tell, d)
                pi = dense_pi(Q)
                into_you = [rates.inflow[0, d] + sum(rates.eta[0, l, d] for l in (1, 2) if m >> l & 1) for m in free]
                assert close(risk[f"per_year_{k}"][d], pi[free] @ into_you, rtol=1e-9), (k, tell, d)
                assert close(risk[f"days_infected_{k}"][d], 365 * pi[1::2].sum(), rtol=1e-9), (k, tell, d)

    other = typed(nw, system, side, cls_new, b_new, name="other")
    some_years = Partnership("you", "other", 40.0, "none", "years")
    both, with_other = (Scenario(f"two of some years {system} {side} {len(people)}", "A star", system, people, joined, tell=False)
                        for people, joined in (((you, old, other), (since, some_years)), ((you, other), (some_years,))))
    v0 = run.parts(both)["immune"]["hbv"]
    # a pair's chance of not having reached you, from your chance of being unprotected in it: s = (1 - v0) U / (v0 + (1 - v0) U)
    unreached = lambda sc: (lambda share: v0 * share / ((1 - v0) * (1 - share)))(run.parts(sc)["susceptible"]["hbv"])
    together = unreached(with_old) * unreached(with_other)
    assert close(run.parts(both)["susceptible"]["hbv"], (1 - v0) * together / (v0 + (1 - v0) * together), rtol=1e-9)
    assert np.all(together < unreached(with_old)) and np.all(together < unreached(with_other))


def test_a_named_group_beyond_typed_partners_of_your_own_is_refused_until_it_is_built(nw, run):
    """What the arithmetic for named groups does not cover yet is refused by name, never evaluated as something else:
    a partner described by attributes, a partnership between two of your partners, and the simple calculation of
    any named group. A scenario with no named group still has both calculations."""
    woman = Person("you", "unscreened", side="women")
    described = Scenario("described partner", "A couple", "het", (woman, Person("partner", Prevention(condoms="realistic"), partners=2, side="men")),
                         (Partnership("you", "partner", "established", "none", "long"),), tell=False)
    a, b = typed(nw, "msm", "men", "p2_4", "annual", name="a"), typed(nw, "msm", "men", "p5_9", "quarterly", name="b")
    triangle = Scenario("triangle", "Three men", "msm", (Person("you", "quarterly"), a, b),
                        (Partnership("you", "a"), Partnership("you", "b"), Partnership("a", "b")), tell=False)
    pair = typed_pair(nw, "het", "women", "unscreened", "p2", "annual")
    unbuilt = ((described, "person partner is described by attributes", run), (triangle, "partnership a-b is between two named partners", run),
               (pair, "the simple calculation of a named group", run.simple()))
    for sc, why, calculation in unbuilt:
        for refused in (lambda: calculation.risk(sc), lambda: calculation.parts(sc), lambda: calculation.group_rates(sc, "hsv2")):
            with pytest.raises(NotImplementedError, match="cannot be evaluated yet") as raised:
                refused()
            assert str(raised.value).startswith(f"scenario {sc.name}: ") and why in str(raised.value)
    assert np.all(run.risk(pair)["hsv2"] > 0) and np.all(run.simple().risk(dating("het", "women", "unscreened", 5))["any"] > 0)
