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
import re
import sys
import time
import warnings
from dataclasses import replace
from decimal import ROUND_HALF_UP, Decimal

import numpy as np
import pandas as pd
import pytest
import yaml
from scipy.fft import dct
from scipy.integrate import quad, solve_ivp

from test_notification_engine import hiv_followed

import safer
from safer import Cell, Dataset, Network, NetOptions, PersonRun
from safer.model import CURABLE, HPV_TYPES, detection_probability, expected_untreated_days
from safer.scenario import (Input, Level, Notification, Partnership, Person, Prevention, Scenario, ScenarioRun, Status, check, compare, describe, engine,
                            load, load_inputs, reading_gap, screen, sim, threshold, validate)
from safer.scenario.engine import GroupRates, Seed, SiteRates
from safer.scenario.run import _levels_left, edge_name, outcome, share_of_perfect, strategy_name, strategy_spec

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
                if (alive, m - {i}) in at:                              # found or not, the person is cleared; found with notification, everyone is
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

def test_pair_reach_is_h_over_h_plus_rho_and_notification_does_not_change_it():
    """In a pair the reach of a seed is h / (h + rho) = x / (1 + x) from that seed's own hazard and duration, whatever
    the partner's lumped rates and your own are, and with notification too: you are not yet infected at the first hit."""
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
    """A pair's stationary distribution solves the four balance equations written here, with and without notification; in
    any group without notification your infections a year equal the rate at which your infections end, so they cannot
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
    to first order in the inflow; and with notification it can be negative, which the engine does not clip."""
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

    # you - A and A - B established, A - C new, C diagnosed fast: with notification, C gets everyone treated before B's infection reaches you
    group = make_group(4, {(0, 1): 2.0, (1, 2): 3.0, (1, 3): 40.0}, [1.0, 1.0, 1.0, 20.0], ages={(0, 1): 5.0, (1, 2): 5.0},
                         delta=[0.0, 0.0, 0.0, 19.0], tell=True, D=2)
    group = seeded(group, person_seed(group, 2), person_seed(group, 3))
    old = np.nan_to_num(group.age) > 0
    _, at, Q_old, x_old = dense_reach(group, 0, group.seeds[0], hazards_on=old)
    _, _, _, x = dense_reach(group, 0, group.seeds[0])
    years = np.linalg.solve(-Q_old.T, np.eye(len(at))[at[(True, frozenset())]])
    got, of_the_newcomer = engine.carry(group)
    assert close(got, years @ (x - x_old), rtol=1e-10)
    assert close(got, -0.39, 0, atol=0.01)
    assert not of_the_newcomer.any()                                           # C was not in the group before the day: C's part is the stock
    reach_without, reach_with = engine.reach(group.without([3]))[0], engine.reach(group)[0]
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

    # notification acts on curable infections only: the replay reads neither `tell` nor the deltas
    quiet = make_group(3, {(0, 1): h, (1, 2): 2 * h}, 0.5, ages={(0, 1): 2.0, (1, 2): 2.0})
    quiet = seeded(quiet, person_seed(quiet, 2))
    notified = replace(quiet, tell=True, delta=0.4 * quiet.rho, seeds=[replace(quiet.seeds[0], delta=0.4 * quiet.seeds[0].rho)])
    for name, table in engine.replay(quiet).items():
        assert np.array_equal(engine.replay(notified)[name], table), name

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
    """Reach is a probability with and without notification. Without notification, more encounters, more inflow and one more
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
    that only a new partnership joins are each at their own stationary state, with notification too."""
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

    # You - A and B - C established, A - B new, everyone notified: the two couples have not met, so each is at its own stationary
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
    """Three in a line with notification and everyone's outside partners on: first passage, infections a year and the share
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
    with notification and a start of its own it is the generator written out here, for a year, without the inflows, and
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

    # with notification, from a start of its own: one year with the inflows, 0.7 years without them, and "ever" without them,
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
    """In groups of three to six, the most a group can have, with seeds that have rates of their own and with and without notification, `reach` is
    the absorbing probability of the reach chain written out in this file, and `carry` the time the chain without
    the new partnerships spends in each state times the reach that the new partnerships add from there. The groups
    have established partnerships among the others and a new one that opens a way to you, so that both parts of
    `carry` count: the time while the seed lasts, and the time after it has ended with others still infected."""
    rng = np.random.default_rng(101)
    after_the_seed = []
    for n, tell, new in [(3, False, [(0, 1)]), (3, True, [(0, 1)]), (4, False, [(0, 1)]), (4, True, [(1, 3)]), (5, True, [(0, 1), (1, 4)]),
                         (6, False, [(0, 1)]), (6, True, [(0, 1), (1, 5)])]:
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


def test_replay_keeps_its_digits_over_a_history_of_decades():
    """A pair together 30, 60 and 120 years with nothing ending, hazard x years from 20 to 80: exp(-20) to exp(-80) of the
    chance is left unreached, and the tables are the closed form's. One matrix exponential over the whole of such a
    history is right to about 1e-16 of the total only, which is more than what is left. And the line you - A - B, you
    and A together 25 years, A and B 60: a history worked in pieces carries in each of them the partnerships that
    existed then."""
    rng = np.random.default_rng(108)
    for T in (30.0, 60.0, 120.0):
        h = rng.uniform(20, 80, 400) / T
        base = make_group(2, {(0, 1): h}, 0.0, ages={(0, 1): T}, D=400)
        got = engine.replay(seeded(base, person_seed(base, 1)))
        assert close(got["logV0"][0], -h * T, rtol=1e-10) and close(got["K"][0], -np.expm1(-h), rtol=1e-10), T
        assert close(got["A0"][0], T + np.expm1(-h * T) / h, rtol=1e-10) and close(got["A1"][0], T + 1 + np.expm1(-h * (T + 1)) / h, rtol=1e-10), T

    a, b = 0.03, 0.4                                                           # B to A, A to you
    line = make_group(3, {(0, 1): b, (1, 2): a}, 0.0, ages={(0, 1): 25.0, (1, 2): 60.0}, D=2)
    got = engine.replay(seeded(line, person_seed(line, 2)))
    unreached = lambda t: -np.expm1(-a * 35) * np.exp(-b * t) + np.exp(-a * 35) * (1 - hypo(a, b, t))       # A had it from B when you met, or not
    assert close(got["logV0"][0], np.log(unreached(25)), rtol=1e-10) and close(got["K"][0], 1 - unreached(26) / unreached(25), rtol=1e-10)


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
    infected, and nobody infected with notification, since everyone is then cleared with you."""
    rng = np.random.default_rng(104)
    rates = random_group(rng, 3, age=4.0)
    got = engine.today(rates, given="just_treated")
    for d in (0, D - 1):
        pi = dense_pi(joint_of(rates, d))
        assert close(got["p"][d], pi[1::2].sum(), rtol=1e-10)
        assert close(got["start"][:, d], pi[1::2] / pi[1::2].sum(), rtol=1e-10)
    notified = engine.today(replace(rates, tell=True), given="just_treated")
    assert np.array_equal(notified["start"][0], np.ones(D)) and not notified["start"][1:].any()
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
# The joint chain over sites
# ------------------------------------------------------------------------------------------------------------------

def made_up_sites(rng, sites, ages, *, tell=False, treats="site", D=3, hazard=(0.05, 20.0), rho=(0.3, 20.0), inflow=(0.005, 0.5)):
    """`SiteRates` with random rates, some hazards and inflows none at all. sites: how many each person has; ages: {(i, j): years}."""
    n, owner = len(sites), np.repeat(np.arange(len(sites)), sites)
    S, age = len(owner), np.full((n, n), np.nan)
    for (i, j), years in ages.items():
        age[i, j] = age[j, i] = years
    between = lambda low_high, *shape: np.exp(rng.uniform(*np.log(low_high), shape))
    some = lambda share, *shape: rng.random((*shape, 1)) < share
    eta = between(hazard, S, S, D) * ~np.isnan(age)[np.ix_(owner, owner)][..., None] * some(0.85, S, S)
    ends = between(rho, S, D)
    comes = between(inflow, S, D) * some(0.75, S)
    comes[-1] = between(inflow, D)
    joining = np.array([i > 0 and not (age[i] > 0).any() for i in range(n)])[owner]
    return SiteRates(n=n, tell=tell, treats=treats, owner=owner, eta=eta, rho=ends, delta=ends * rng.uniform(0, 1, (S, D)) * some(0.8, S), inflow=comes,
                     prior=rng.uniform(0, 0.5, (S, D)) * joining[:, None], age=age)


def by_elimination(Q):
    """Stationary distribution of one generator, whose every state has a way to a lower one, by eliminating states from the
    last to the first (Grassmann, Taksar and Heyman): nothing is ever subtracted, so it holds however rarely the first is visited."""
    A, N = np.array(Q), len(Q)
    np.fill_diagonal(A, 0.0)
    for k in range(N - 1, 0, -1):
        A[:k, k] /= A[k, :k].sum()
        A[:k, :k] += np.outer(A[:k, k], A[k, :k])
    pi = np.ones(N)
    for k in range(1, N):
        pi[k] = pi[:k] @ A[:k, k]
    return pi / pi.sum()


def written_out(z, d, given="uninfected", years=1.0):
    """What `engine.site_chain` gives for draw d, from the chain written out: a state is the frozenset of infected sites."""
    owner, everyone = z.owner.tolist(), list(range(z.S))
    eta, rho, delta, inflow, prior = z.eta[..., d], z.rho[:, d], z.delta[:, d], z.inflow[:, d], z.prior[:, d]
    of = lambda s, i: any(owner[a] == i for a in s)

    def into(a, s, on):
        return inflow[a] + sum(eta[a, b] for b in s if on(owner[a], owner[b]))

    def chain(sites, on=lambda i, j: True):
        states = [frozenset(c) for r in range(len(sites) + 1) for c in itertools.combinations(sites, r)]           # fewer sites first
        at, Q = {s: q for q, s in enumerate(states)}, np.zeros((1 << len(sites),) * 2)
        for s in states:
            for a in sites:
                if a not in s:
                    Q[at[s], at[s | {a}]] += into(a, s, on)
                    continue
                treated = s if z.tell else {b for b in s if owner[b] == owner[a]} if z.treats == "person" else {a}
                Q[at[s], at[s - {a}]] += rho[a] - delta[a]
                Q[at[s], at[s - treated]] += delta[a]
        np.fill_diagonal(Q, 0.0)
        np.fill_diagonal(Q, -Q.sum(1))
        return states, Q

    def long_run(*what):
        states, Q = chain(*what)
        return dict(zip(states, by_elimination(Q)))

    pi, always = long_run(everyone), lambda i, j: True
    hit = lambda s: sum(into(a, s, always) for a in everyone if owner[a] == 0)
    out = dict(pi=[sum(p for s, p in pi.items() if all(of(s, i) == bool(m >> i & 1) for i in range(z.n))) for m in range(1 << z.n)],
               infected=[sum(p for s, p in pi.items() if of(s, i)) for i in range(z.n)], per_year=sum(p * hit(s) for s, p in pi.items() if not of(s, 0)))
    out["omega"] = sum(out["pi"][1:]) / out["pi"][0]
    if given == "just_treated":
        out["p"], start = out["infected"][0], {}
        for s, p in pi.items():
            if of(s, 0):
                left = frozenset() if z.tell else frozenset(a for a in s if owner[a] != 0)
                start[left] = start.get(left, 0.0) + p / out["p"]
    else:
        out["p"], start, placed, old = 1.0, {frozenset(): 1.0}, set(), z.age > 0
        for i in range(z.n):
            if i in placed:
                continue
            piece = {i}
            while more := {j for a in piece for j in range(z.n) if old[a, j]} - piece:         # everyone i has been linked to before today
                piece |= more
            placed |= piece
            theirs = [a for a in everyone if owner[a] in piece]
            if old[i].any():
                part = long_run(theirs, lambda i, j: old[i, j])
            else:                                               # joining, or you with nobody so far: each site by itself
                part = {frozenset(c): np.prod([prior[a] if a in c else 1 - prior[a] for a in theirs]) for r in range(len(theirs) + 1) for c in itertools.combinations(theirs, r)}
            if i == 0:
                part = {s: p for s, p in part.items() if not of(s, 0)}
                out["p"] = sum(part.values())
                part = {s: p / out["p"] for s, p in part.items()}
            start = {s | t: p * q for s, p in start.items() for t, q in part.items()}
    states, Q = chain([a for a in everyone if owner[a] != 0])
    stays = expm_series((Q - np.diag([hit(s) for s in states])) * years).sum(1)
    out["first_passage"] = 1 - sum(start.get(s, 0.0) * x for s, x in zip(states, stays))
    return out


TELLS_TREATS = [(False, "site"), (False, "person"), (True, "site")]


@pytest.mark.parametrize("tell,treats", TELLS_TREATS, ids=["a site", "a person", "everyone"])
def test_the_chain_over_sites_is_its_states_written_out(tell, treats, monkeypatch):
    """One person with three sites; a couple; three in a line; you with a partner of some years and a new one; four in a line of whom the last two were together
    before; three each the others' partner, one or two of the three partnerships new. With each rule for what a diagnosis clears: who is infected at a random moment, your infections a year, the
    crowding index and first passage, from today and from the day you have been treated, against `written_out`, whether the
    equations are solved as matrices or by iteration; for the couple, first passage also over a quarter and over three years. The same
    problem without its idle sites (`reduced`) has the same answer for you. With someone protected it is that of the group written out without their sites."""
    monkeypatch.setattr(engine, "RESIDUAL", 1e-12)
    rng = np.random.default_rng(7)
    groups = [([3], {}), ([2, 3], {(0, 1): 2.0}), ([2, 1, 2], {(0, 1): 2.0, (1, 2): 2.0}), ([2, 2, 1], {(0, 1): 2.0, (0, 2): 0.0}),
              ([1, 2, 1, 2], {(0, 1): 0.0, (1, 2): 0.0, (2, 3): 5.0}), ([2, 1, 2], {(0, 1): 1.0, (1, 2): 0.0, (0, 2): 0.0}), ([1, 2, 2], {(0, 1): 3.0, (1, 2): 3.0, (0, 2): 0.0})]
    for sites, ages in groups:
        z = made_up_sites(rng, sites, ages, tell=tell, treats=treats)
        for given in ("uninfected", "just_treated"):
            want = [written_out(z, d, given) for d in range(z.D)]
            for dense in (6, 0):
                monkeypatch.setattr(engine, "DENSE", dense)
                got, less = engine.site_chain(z, given=given), engine.site_chain(z.reduced(), given=given)
                for d, x in enumerate(want):
                    for name, value in x.items():
                        assert close(got[name][..., d], value, rtol=1e-8), (sites, name, given, dense)
                    yours = [(less["infected"][0, d], x["infected"][0]), (less["pi"][0, d], x["pi"][0]), *((less[name][d], x[name]) for name in ("per_year", "omega", "p", "first_passage"))]
                    assert all(close(a, b, rtol=1e-8) for a, b in yours), (sites, given, dense)
                for years in (0.25, 3.0) if len(sites) == 2 else ():
                    assert close(engine.site_chain(z, years, given)["first_passage"][0], written_out(z, 0, given, years)["first_passage"], rtol=1e-8), (years, given, dense)
            if len(sites) == 3:
                theirs = z.owner != 1
                without = replace(z, owner=z.owner[theirs], eta=z.eta[np.ix_(theirs, theirs)], **{name: getattr(z, name)[theirs] for name in ("rho", "delta", "inflow", "prior")})
                got, want = engine.site_chain(z.protected([1]).reduced(), given=given), written_out(without, 0, given)
                assert all(close(got[name][0], want[name], rtol=1e-8) for name in ("per_year", "omega", "p", "first_passage")), (sites, given)
    with pytest.raises(ValueError, match="'cured'"):
        engine.site_chain(z, given="cured")


def lived_through(z, d, years=1.0, reaches=None):
    """What `engine.site_chain` gives for draw d of a group followed from the day it began (`z.start`), from one chain written out over
    everybody's sites. Someone who has not joined yet is in it with nothing: no infection, no partner and nobody outside. The day they
    join, today or before, their sites are infected or not with their chances. With `reaches` ((S,), the chance that an infection at each site reaches you), also
    `left` and `here`, what `engine.left_over` gives: the same group with nobody from outside, given you uninfected today; and `held` and
    `held_here`, what `engine.held_today` gives."""
    owner, S = z.owner.tolist(), z.S
    eta, rho, delta = z.eta[..., d], z.rho[:, d], z.delta[:, d]
    old, days = z.age > 0, sorted({a for a in z.age.ravel() if a > 0}, reverse=True)
    joined = [np.nanmax([0.0, *z.age[i][old[i]]]) for i in range(z.n)]
    states = [tuple(a for a in range(S) if m >> a & 1) for m in range(1 << S)]
    sick, free = np.array([any(owner[a] == 0 for a in s) for s in states]), np.array([all(owner[a] for a in s) for s in states])

    def chain(force, here, inflow):
        """The generator while the partnerships `force` are in force and the people `here` have joined."""
        links = [{i} for i in range(z.n)]
        for _ in range(z.n):
            links = [set().union(*(links[j] for j in range(z.n) if j == i or force[i, j])) for i in range(z.n)]
        Q = np.zeros((1 << S,) * 2)
        for m, s in enumerate(states):
            for a in range(S):
                if a not in s:
                    Q[m, m | 1 << a] += inflow[a] * (owner[a] in here) + sum(eta[a, b] for b in s if force[owner[a], owner[b]])
                    continue
                treated = [b for b in s if owner[b] in links[owner[a]]] if z.tell else [b for b in s if owner[b] == owner[a]] if z.treats == "person" else [a]
                Q[m, m ^ 1 << a] += rho[a] - delta[a]
                Q[m, m & ~sum(1 << b for b in treated)] += delta[a]
        np.fill_diagonal(Q, 0.0)
        np.fill_diagonal(Q, -Q.sum(1))
        return Q

    def today(inflow):
        weights, here = np.eye(1 << S)[0], set()
        for began, ended in zip(days, [*days[1:], 0.0]):
            weights, here = comes_in(weights, {i for i in range(z.n) if joined[i] == began}, z.start[:, d]), here | {i for i in range(z.n) if joined[i] == began}
            weights = weights @ expm_series(chain(z.age >= began, here, inflow) * (began - ended))
        return weights

    def comes_in(weights, who, chance):
        for a in (a for a in range(S) if owner[a] in who):
            turned = np.zeros(len(weights))
            for m in range(len(weights)):
                turned[m] += weights[m] * (1 - chance[a])
                turned[m | 1 << a] += weights[m] * chance[a]
            weights = turned
        return weights

    now = comes_in(today(z.inflow[:, d]), {i for i in range(z.n) if joined[i] == 0}, z.prior[:, d])
    Q, N = chain(z.age >= 0, range(z.n), z.inflow[:, d]), 1 << S
    mean = (now @ expm_series(np.block([[Q * years, np.eye(N)], [np.zeros((N, 2 * N))]]))[:N, N:])
    has = np.array([sum({1 << owner[a] for a in s}) for s in states])
    into = Q[np.ix_(free, sick)].sum(1)
    out = dict(pi=[mean[has == g].sum() for g in range(1 << z.n)], infected=[mean[has >> i & 1 == 1].sum() for i in range(z.n)], per_year=mean[free] @ into, p=now[free].sum())
    out["omega"] = sum(out["pi"][1:]) / out["pi"][0]
    out["first_passage"] = 1 - (now[free] / out["p"] @ expm_series(Q[np.ix_(free, free)] * years)).sum()
    if reaches is not None:
        left = today(np.zeros(S)) * free
        left = left / left.sum()
        out["left"] = sum(w * (1 - np.prod([1 - reaches[a] for a in s])) for w, s in zip(left, states))
        out["here"] = [sum(w for w, s in zip(left, states) if a in s) for a in range(S)]

        def ever(weights, force):
            """The chance that what is there, given you uninfected, ever reaches you with these partnerships in force and nothing arriving."""
            Q, some = chain(force, (), z.inflow[:, d]), free & (np.arange(1 << S) > 0)
            return weights[some] / weights[free].sum() @ np.linalg.solve(-Q[np.ix_(some, some)], Q[np.ix_(some, sick)].sum(1))

        there = today(z.inflow[:, d])                           # whoever joins today is still without anything
        out["held"] = ever(there, z.age >= 0) - (ever(there, old) - ever(left, old) if old[0].any() else 0.0)
        out["held_here"] = [sum(w for w, s in zip(there * free / there[free].sum(), states) if a in s) for a in range(S)]
    return out


def begun(z, rng):
    """The same group with a chance of carrying it at each site on joining for everyone, you too: before today, or today."""
    before = (z.age > 0).any(1)[z.owner][:, None]
    return replace(z, start=rng.uniform(0, 0.5, z.rho.shape) * before, prior=np.where((z.owner == 0)[:, None] & ~before, np.random.default_rng(1).uniform(0, 0.5, z.rho.shape), z.prior))


@pytest.mark.parametrize("tell,treats", TELLS_TREATS, ids=["a site", "a person", "everyone"])
def test_a_group_followed_from_its_beginning_is_its_states_written_out(tell, treats, monkeypatch):
    """A couple; three in a line where you came second or last, or where you or the person next to you begins with someone today; two couples who
    met later; two couples joined today by you and one of the other; three each the others' partner, on three different days; and a couple and a line that begin today, whose year starts from
    what everyone carries today, you too. With each rule for what a diagnosis clears: who is infected over the
    coming year, your infections, the crowding index, the chance that you are uninfected today and first passage, what is left of
    what people brought, and what the established people hold on the day someone new comes in, are those of the chain written out in `lived_through`, whether a step of the chain is a pass for each site or one
    sparse matrix. So they are for a time of three years, and for the group with someone protected."""
    rng = np.random.default_rng(11)
    groups = [([2, 3], {(0, 1): 2.0}), ([2, 1, 2], {(0, 1): 1.0, (1, 2): 4.0}), ([2, 1, 2], {(0, 1): 4.0, (1, 2): 0.5}), ([1, 2, 2], {(0, 1): 0.0, (1, 2): 3.0}),
              ([2, 2, 1], {(0, 1): 2.0, (1, 2): 0.0}), ([1, 2, 1, 2], {(0, 1): 2.0, (1, 2): 0.7, (2, 3): 5.0}), ([2, 1, 2], {(0, 1): 1.0, (1, 2): 3.0, (0, 2): 0.2}),
              ([1, 2, 1, 1], {(0, 1): 1.0, (0, 2): 0.0, (2, 3): 2.5}), ([2, 3], {(0, 1): 0.0}), ([1, 2, 2], {(0, 1): 0.0, (1, 2): 0.0})]
    for sites, ages in groups:
        z = begun(made_up_sites(rng, sites, ages, tell=tell, treats=treats), rng)
        reaches = rng.uniform(0, 1, (z.S, z.D)) * (z.owner > 0)[:, None]
        want = [lived_through(z, d, reaches=reaches[:, d]) for d in range(z.D)]
        for dense in (6, 0):
            monkeypatch.setattr(engine, "DENSE", dense)
            got, less, left, held = engine.site_chain(z), engine.site_chain(z.reduced()), engine.left_over(z, [reaches, 0 * reaches]), engine.held_today(z)
            for d, x in enumerate(want):
                assert all(close(got[name][..., d], x[name], rtol=1e-8, atol=1e-12) for name in got), (sites, ages, dense)
                assert all(close(less[name][d], x[name], rtol=1e-8) for name in ("p", "per_year", "omega", "first_passage")), (sites, ages, dense)
                assert close(left["reached"][:, d], [x["left"], 0.0], rtol=1e-8) and close(left["here"][:, d], x["here"], rtol=1e-8, atol=1e-12), (sites, ages, dense)
                if 0.0 in ages.values():
                    assert close(held["reached"][d], x["held"], rtol=1e-7, atol=1e-9) and close(held["here"][:, d], x["held_here"], rtol=1e-8, atol=1e-12), (sites, ages, dense)
            assert all(close(engine.site_chain(z, 3.0)[name][..., 0], x, rtol=1e-8, atol=1e-12) for name, x in lived_through(z, 0, 3.0).items()), (sites, ages, dense)
        if len(sites) == 3:
            idle = replace(z, start=z.start * (z.owner != 1)[:, None], eta=z.eta * ((z.owner != 1) & (z.owner[:, None] != 1))[..., None],
                           inflow=z.inflow * (z.owner != 1)[:, None], prior=z.prior * (z.owner != 1)[:, None])
            got, want = engine.site_chain(z.protected([1]).reduced()), lived_through(idle, 0)
            assert all(close(got[name][0], want[name], rtol=1e-8) for name in ("per_year", "omega", "p", "first_passage")), (sites, ages)


def test_a_group_followed_for_long_is_the_long_run_and_one_that_begins_today_has_its_first_passage():
    """After 500 years nothing is left of the start, and every figure is the long run's (except the ones that take you as uninfected today, which
    are the same question of both). With every partnership new there is nothing to follow, and first passage is the same: it takes you as uninfected today,
    whatever you carry (`p` is the chance that you are). And
    with nobody passing anything on, and nothing from outside, what each site had on joining runs out at its own rate, from the day its own person joined.
    Many thousand times the length of the shortest infection is no harder. And where nobody else can have it (a partner protected by a
    vaccine), you alone are left, and first passage is that of your own rate from outside."""
    rng = np.random.default_rng(12)
    for sites, tell in (([2, 3], False), ([2, 1, 3], True), ([2, 2, 3], False)):
        ages = {(i, i + 1): 500.0 + i for i in range(len(sites) - 1)}
        z = begun(made_up_sites(rng, sites, ages, tell=tell, rho=(0.5, 20.0)), rng)
        old, new = engine.site_chain(z), engine.site_chain(replace(z, start=None))
        assert all(close(old[name], new[name], rtol=1e-6) for name in new), sites
        assert not engine.left_over(z, [np.full((z.S, z.D), 0.5)])["reached"].max() > 1e-9
        today = made_up_sites(rng, sites, dict.fromkeys(ages, 0.0), tell=tell)
        one, other = engine.site_chain(today), engine.site_chain(replace(today, start=np.zeros(today.rho.shape)))
        assert close(one["first_passage"], other["first_passage"], rtol=1e-8) and close([one["p"], other["p"]], 1.0, rtol=1e-12)
        yours = begun(today, np.random.default_rng(2))
        third = engine.site_chain(yours)
        assert close(one["first_passage"], third["first_passage"], rtol=1e-8) and close(third["p"], np.prod(1 - yours.prior[yours.owner == 0], axis=0), rtol=1e-12)
    z = begun(made_up_sites(rng, [2, 2], {(0, 1): 3000.0}, rho=(0.5, 200.0)), rng)
    old, new = engine.site_chain(z), engine.site_chain(replace(z, start=None))
    assert all(close(old[name], new[name], rtol=1e-6) for name in new)
    only = engine.site_chain(z.protected([1]))
    assert close(only["first_passage"], -np.expm1(-z.inflow[:2].sum(0)), rtol=1e-9)
    z = begun(made_up_sites(rng, [1, 2, 1], {(0, 1): 0.4, (1, 2): 1.5}), rng)
    z = replace(z, eta=0 * z.eta, inflow=0 * z.inflow)
    since = np.array([0.4, 1.5, 1.5, 1.5])[:, None]
    left = z.start * np.exp(-z.rho * since)
    got = engine.site_chain(z)
    each = left * -np.expm1(-z.rho) / z.rho
    assert close(got["infected"][[0, 2]], each[[0, 3]], rtol=1e-9, atol=1e-13) and close(got["p"], 1 - left[0], rtol=1e-12) and not got["per_year"].any() and not got["first_passage"].any()
    assert close(engine.left_over(z, [np.ones((4, z.D))])["here"], left * (z.owner > 0)[:, None], rtol=1e-9, atol=1e-13)


def test_nobody_is_lost_in_a_group_that_is_followed_and_your_infections_balance():
    """The chances add up to 1. With one site a person, what you catch in a year less what ends in it is what your chance of being infected
    goes up by, from today to a year from now, which is the today of the same group a year older."""
    rng = np.random.default_rng(13)
    for ages in ({(0, 1): 0.3}, {(0, 1): 2.0, (1, 2): 6.0}, {(0, 1): 3.0, (1, 2): 1.0, (0, 2): 0.1}):
        n = 1 + max(map(max, ages))
        z = begun(made_up_sites(rng, [1] * n, ages, D=5), rng)
        got, later = engine.site_chain(z), engine.site_chain(replace(z, age=z.age + 1))
        assert close(got["pi"].sum(0), 1.0, rtol=1e-12) and np.all(got["pi"] >= 0)
        assert close(got["per_year"] - z.rho[0] * got["infected"][0], got["p"] - later["p"], rtol=1e-7, atol=1e-11), ages


def test_a_series_whose_terms_swell_is_worked_in_shorter_pieces(monkeypatch):
    """A ring of three in which each infects only the next, fast: the chain's rates are then far from real numbers, and the terms of
    the series grow. The answer is the chain's written out all the same, whatever size is let through."""
    rng = np.random.default_rng(14)
    z = made_up_sites(rng, [1, 1, 1], {(0, 1): 2.0, (1, 2): 2.0, (0, 2): 2.0}, D=2, rho=(0.5, 1.0))
    eta = np.zeros(z.eta.shape)
    eta[1, 0], eta[2, 1], eta[0, 2] = 60.0, 60.0, 60.0
    z = begun(replace(z, eta=eta), rng)
    want, refused = lived_through(z, 1), series_refused(monkeypatch)
    for most in (1e4, 3.0):
        monkeypatch.setattr(engine, "SWELL", most)
        got = engine.site_chain(z)
        assert all(close(got[name][..., 1], x, rtol=1e-7, atol=1e-11) for name, x in want.items()), most
    assert refused


def series_refused(monkeypatch):
    """A list that gets an entry each time the time is cut into shorter pieces from now on: whether something leaves the chain that was followed, as it does
    for first passage, where your being infected ends it."""
    refused, open_, pieces, series = [], [], engine._pieces, engine._series

    def in_pieces(moves, *given):
        open_.append(bool(np.any(moves.leaves)))
        return pieces(moves, *given)

    def watched(*given):
        try:
            return series(*given)
        except engine._Swells:
            refused.append(open_[-1])
            raise

    monkeypatch.setattr(engine, "_pieces", in_pieces)
    monkeypatch.setattr(engine, "_series", watched)
    return refused


def test_first_passage_is_right_when_the_coming_year_is_worked_in_shorter_pieces(monkeypatch):
    """Your partner and theirs have three sites each and pass it back and forth fast, and most infections end by a diagnosis that clears the whole
    person: the terms then grow in the chain that your infection ends as well. Nothing keeps that chain's sum at 1, so a mean over the year that
    is put together wrongly from its pieces shows. So it is with the sites solved as matrices and without, and where the time is cut only because the
    series would need too many points."""
    monkeypatch.setattr(engine, "THREADS", 1)
    refused = series_refused(monkeypatch)
    owner, eta = np.array([0, 1, 1, 1, 2, 2, 2]), np.zeros((7, 7, 2))
    eta[0, 1:4] = 0.5
    eta[1:4, 4:], eta[4:, 1:4] = [50.0, 100.0], [50.0, 100.0]
    delta = np.full((7, 2), [50.0, 200.0])
    age = np.full((3, 3), np.nan)
    age[0, 1] = age[1, 0] = age[1, 2] = age[2, 1] = 2.0
    z = SiteRates(n=3, tell=False, treats="person", owner=owner, eta=eta, rho=delta + 5, delta=delta, inflow=np.full((7, 2), 0.05), prior=np.zeros((7, 2)),
                  age=age, start=np.full((7, 2), 0.1))
    fewer = z.part(np.array([0, 1, 2, 4, 5]))
    for group, dense, most, points in ((z, 6, 1e4, 1 << 15), (fewer, 0, 5.0, 1 << 15), (z.part(draws=[0]), 6, 1e300, 32)):
        monkeypatch.setattr(engine, "DENSE", dense)
        monkeypatch.setattr(engine, "SWELL", most)
        monkeypatch.setattr(engine, "POINTS", points)
        refused.clear()
        got = engine.site_chain(group)
        assert True in refused, (group.S, most, points)
        for d in range(group.D):
            want = lived_through(group, d)
            assert all(close(got[name][..., d], want[name], rtol=1e-7, atol=1e-11) for name in got), (group.S, most, points, d)


def test_a_group_of_thousands_of_years_is_followed_without_a_series_that_never_ends(monkeypatch):
    """The number of points grows with the square root of rate x time, not faster: rounding in the points must not look like more of the series. After 1,000 and
    20,000 years at a rate of about 300 a year the group is at its long run."""
    set_up = []
    monkeypatch.setattr(engine, "dct", lambda f, axis: set_up.append(len(f)) or dct(f, axis=axis))
    rng = np.random.default_rng(16)
    for years, most in ((1000.0, 1 << 13), (20000.0, 1 << 15)):
        z = begun(made_up_sites(rng, [2, 2], {(0, 1): years}, rho=(0.5, 150.0)), rng)
        old, new = engine.site_chain(z), engine.site_chain(replace(z, start=None))
        assert all(close(old[name], new[name], rtol=1e-6) for name in new) and max(set_up) <= most, years


def test_what_the_established_part_holds_is_counted_once_what_came_from_outside_by_carry_and_what_was_brought_by_what_is_left():
    """You begin today with someone who has a partner of some years, who has one of his own; and with someone in the middle of such a line. What
    the established people hold today came from outside since they joined (flow x `carry`, back to that day and no further) or was
    brought by one of them (`left_over`). For small rates and chances the two add up to all there is, which is the whole group followed with both. Taking
    `carry` back for ever, as for a group in its long run, counts too much. For a group of 3,000 years the two forms of `carry` are the same.

    That is with the chance that a set of infected people reaches you, as `carry` has it. `left_over` takes each one's own chance as independent
    of the others', which is more where two of them have it from one, or lose it together: up to a tenth more here, and up to a half
    more where everyone is notified of a diagnosis. It is never less."""
    rng = np.random.default_rng(15)
    for ages in ({(0, 1): 0.0, (1, 2): 1.0}, {(0, 1): 0.0, (1, 2): 0.7, (2, 3): 2.0}, {(0, 1): 0.0, (1, 2): 2.0, (2, 3): 0.7}, {(0, 1): 0.0, (1, 2): 1.5, (1, 3): 0.4}):
        n, edges = 1 + max(map(max, ages)), {pair: tuple(rng.uniform(1, 5, (2, D))) for pair in ages}
        for tell in (False, True):
            small, brought = rng.uniform(1e-6, 3e-6, (n, D)), rng.uniform(1e-6, 3e-6, (n, D))
            small[0] = brought[0] = 0.0
            rates = make_group(n, edges, rng.uniform(0.3, 1.5, (n, D)).tolist(), ages=ages, inflow=list(small), tell=tell)
            rates = replace(rates, delta=0.5 * rates.rho)
            rates = seeded(rates, *(person_seed(rates, j, flow=small[j]) for j in range(1, n)))
            z = SiteRates(n=n, tell=tell, treats="site", owner=np.arange(n), eta=rates.eta, rho=rates.rho, delta=rates.delta, inflow=rates.inflow, prior=rates.prior,
                          age=rates.age, start=brought)
            together = np.zeros((1 << n, D))                        # the chance that a set of infected people reaches you
            for d in range(D):
                Q, sets = joint_of(rates, d, inflow=np.zeros(n)), np.arange(2, 1 << n, 2)
                together[sets, d] = np.linalg.solve(-Q[np.ix_(sets, sets)], Q[np.ix_(sets, sets + 1)].sum(1))
            holds = lambda group: (engine._followed(group)[0] * together).sum(0)
            all_there, left = holds(z), holds(replace(z, inflow=0 * z.inflow))
            since, ever = engine.carry(rates, since_joining=True), engine.carry(rates)
            assert close((small[1:] * since).sum(0) + left, all_there, rtol=1e-4) and np.all(left > 0), (ages, tell)
            apart = engine.left_over(z, [engine.reach_lumped(rates)])["reached"][0]
            assert np.all((apart / left > 1) & (apart / left < (1.6 if tell else 1.15))), (ages, tell)
            assert np.all((small[1:] * ever).sum(0) + left > 1.01 * all_there), (ages, tell)
            old = replace(rates, age=np.where(rates.age > 0, 3000.0, rates.age), seeds=[replace(seed, entered=3000.0) for seed in rates.seeds])
            assert close(engine.carry(old, since_joining=True), engine.carry(old), rtol=1e-8, atol=1e-12), (ages, tell)


def test_only_the_sites_that_nothing_can_infect_are_left_out():
    """Four in a line; the infection comes in at the far end only, three steps from you, and nothing infects one site of the person
    next to you. That site goes and no other, and your figures are those of the group written out with all six."""
    z = made_up_sites(np.random.default_rng(4), [1, 2, 2, 1], {(0, 1): 2.0, (1, 2): 2.0, (2, 3): 2.0}, D=2)
    beside = abs(z.owner[:, None] - z.owner) == 1
    eta = np.where(beside[..., None], np.maximum(z.eta, 1.0), 0.0)
    eta[2] = 0.0
    z = replace(z, eta=eta, inflow=z.inflow * (z.owner == 3)[:, None])
    less = z.reduced()
    got, want = engine.site_chain(less), written_out(z, 1)
    assert less.owner.tolist() == [0, 1, 2, 2, 3] and np.array_equal(less.rho, z.rho[[0, 1, 3, 4, 5]])
    assert all(close(got[name][1], want[name], rtol=1e-6) for name in ("per_year", "omega", "p", "first_passage")) and want["first_passage"] > 0.001


def test_with_one_site_a_person_the_chain_over_sites_is_the_lumped_one():
    """Groups of two to five, some partnerships new, notifying and not: every figure is the lumped functions'."""
    rng = np.random.default_rng(3)
    for n, tell in itertools.product((2, 3, 5), (False, True)):
        rates = random_group(rng, n, tell=tell, age=3.0)
        age = np.where(rates.age == rates.age[0, 1] if n == 2 else np.arange(n * n).reshape(n, n) % (n + 1) == 1, rates.age * 0, rates.age)
        age = np.fmin(age, age.T)
        rates = replace(rates, age=age, prior=rates.prior * ~(age > 0).any(1)[:, None])
        z = SiteRates(n=n, tell=tell, treats="person", owner=np.arange(n), **{name: getattr(rates, name) for name in ("eta", "rho", "delta", "inflow", "prior", "age")})
        got, steady = engine.site_chain(z), engine.stationary(rates)
        assert (age == 0).any() and all(close(got[name], steady[name], rtol=1e-9) for name in steady), (n, tell)
        assert close(got["p"], engine.today(rates)["p"], rtol=1e-9) and close(got["first_passage"], engine.first_passage(rates), rtol=1e-9), (n, tell)
        again = engine.today(rates, "just_treated")
        treated = engine.site_chain(z, given="just_treated")
        assert close(treated["p"], again["p"], rtol=1e-9) and close(treated["first_passage"], engine.first_passage(rates, start=again["start"]), rtol=1e-9)


def test_an_infection_that_hardly_ever_leaves_a_group_is_not_misread():
    """Three people with seven sites who pass it on readily and are infected for years: it is somewhere in the group all but one part in 1e3 to 1e17
    of the time, and you are uninfected for less than 1e-7 of it at the lowest. At its working tolerance the iteration has days infected, infections a
    year and first passage to one part in a million of the chain written out, which subtracts nothing. The index is right where it is
    a number, and is infinite only where it is beyond 1e7. Draws in which nothing comes in are clean; an inflow of 1e-9 a year gives its
    small figures; and where you are clean too seldom for the figures to be read, that is an error and no figure, by iteration and with matrices."""
    rng, ages = np.random.default_rng(5), {(0, 1): 2.0, (1, 2): 2.0}
    seen = []
    for rho, faster in (((1.0, 4.0), 1), ((0.3, 1.0), 1), ((0.03, 0.1), 1), ((0.001, 0.002), 30)):         # in the last you recover far faster than they do
        z = made_up_sites(rng, [3, 2, 2], ages, hazard=(5.0, 60.0), rho=rho, D=2)
        z = replace(z, rho=z.rho * np.where(z.owner == 0, faster, 1)[:, None])
        got = engine.site_chain(z)
        for d in range(z.D):
            want = written_out(z, d)
            seen.append((want["omega"], want["p"], np.isinf(got["omega"][d])))
            assert all(close(got[name][d], want[name], rtol=1e-6) for name in ("per_year", "p", "first_passage")) and close(got["infected"][0, d], want["infected"][0], rtol=1e-8), seen[-1]
            assert want["omega"] > 1e7 and got["pi"][0, d] == 0 if np.isinf(got["omega"][d]) else close(got["omega"][d], want["omega"], rtol=0.05), seen[-1]
    index, free, infinite = zip(*seen)
    assert min(index) < 1e8 and max(index) > 1e17 and min(free) < 1e-7 and any(infinite) and not all(infinite)

    z = made_up_sites(rng, [3, 2, 2], ages, D=3)
    rare = replace(z, inflow=z.inflow * np.array([1.0, 0.0, 1e-9]))
    got, want = engine.site_chain(rare), written_out(rare, 2)
    assert all(not got[name][..., 1].any() for name in ("infected", "per_year", "omega", "first_passage")) and got["p"][1] == 1 and got["pi"][0, 1] == 1
    assert all(close(got[name][..., 2], want[name], rtol=1e-6) for name in ("infected", "per_year", "omega", "p")) and want["omega"] < 1e-6
    assert abs(got["first_passage"][2] - want["first_passage"]) < 1e-12                # `written_out` takes it from 1

    for sites in ([3, 2, 2], [2, 2, 2]):
        held = made_up_sites(rng, sites, ages, hazard=(1e3, 1e4), rho=(0.01, 0.02), D=2)
        with pytest.raises(FloatingPointError, match=f"{sum(sites)} sites, .*needed" if sum(sites) > engine.DENSE else f"{sum(sites)} sites, solved to .* not enough"):
            engine.site_chain(held)
    with pytest.raises(ValueError, match="no rate of ending"):
        engine.site_chain(replace(z, rho=z.rho * np.array([1.0, 0.0, 1.0]), delta=0 * z.delta))


def test_the_chain_over_sites_works_draws_in_blocks_and_problems_that_are_alike_have_one_key(monkeypatch):
    """Draws come back in their own order whatever the blocks, with matrices (blocks of 7) and by iteration (blocks of 500, two at a time),
    each as if it were alone. Two problems that differ in who of two alike partners is protected, or in the treatment rule
    where everyone has one site, are one; one rate, or what a new partner may carry, changed in one draw, a partnership that is not new, notification, the
    treatment rule, or a site that is someone else's makes another."""
    rng = np.random.default_rng(2)
    few, many = made_up_sites(rng, [2, 1, 2], {(0, 1): 2.0, (1, 2): 0.0}, D=30), made_up_sites(rng, [3, 2, 2], {(0, 1): 2.0, (0, 2): 0.0}, D=520)
    whole = engine.site_chain(few)
    monkeypatch.setattr(engine, "CHUNK", 7)
    assert all(close(x, whole[name], rtol=1e-8) for name, x in engine.site_chain(few).items())
    whole, some = engine.site_chain(many), [0, 77, 400, 519]
    assert all(close(x, whole[name][..., some], rtol=1e-6) for name, x in engine.site_chain(many.part(draws=some)).items())

    star = made_up_sites(rng, [1, 2, 2], {(0, 1): 0.0, (0, 2): 0.0})
    twins = replace(star, eta=star.eta.copy(), **{name: getattr(star, name)[[0, 1, 2, 1, 2]] for name in ("rho", "delta", "inflow", "prior")})
    twins.eta[0, 3:], twins.eta[3:, 0] = twins.eta[0, 1:3], twins.eta[1:3, 0]
    keys = {i: twins.protected([i]).reduced().key() for i in (1, 2)}
    assert keys[1] == keys[2] != twins.reduced().key() and twins.protected([1]).reduced().S == 3
    one = twins.protected([1]).reduced()
    changed = [replace(one, **{name: getattr(one, name) * (1 + 1e-12 * (np.arange(one.D) == 1))}) for name in ("eta", "rho", "delta", "inflow", "prior")]
    changed += [replace(twins, **other).protected([1]).reduced() for other in (dict(age=twins.age + 2.0), dict(tell=True), dict(treats="person"))]
    changed += [replace(one, owner=np.array([0, 0, 1]))]
    assert one.owner.tolist() == [0, 1, 1] and one.prior[1:, 1].all()
    assert len({keys[1], *(z.key() for z in changed)}) == 1 + len(changed)
    plain = made_up_sites(rng, [1, 1], {(0, 1): 2.0})
    assert plain.reduced().key() == replace(plain, treats="person").reduced().key()
    with pytest.raises(ValueError, match="member 0 is you"):
        star.protected([0])
    with pytest.raises(ValueError, match="ascending order.*treats='couple'"):
        replace(star, owner=star.owner[::-1], treats="couple")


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
def lumped(run):
    """The same run with the joint chain in which a person is one state, whatever sites they are infected at, and with every group
    taken to have lasted for ever (`start="long_run"`). Two kinds of test take it. The ones that write the chain's four or eight states out
    by hand solve for the long run. The others hold a named partner against the network model's own figures (`ongoing_partner`,
    `closed_group_member`), which know of no beginning: a partner there is a member of a population at rest. A couple of ten or two years
    in the default run also has what is left of what the two brought, which those figures don't, so there the identities hold
    for the part that comes from outside partners only (`test_what_was_brought_is_added_to_the_network_models_figure`)."""
    return run.variant(joint="lumped", start="long_run")


@pytest.fixture(scope="module")
def forever(run):
    """The same run with every group taken to have lasted for ever, for what holds in the long run only."""
    return run.variant(start="long_run")


@pytest.fixture(scope="module")
def person_run(nw):
    return PersonRun(nw)


def dating(system, side, routine, partners, **you):
    """You, your new partners and nobody named. The name says everything in it: a run refuses two scenarios of one name."""
    return Scenario(f"dating {system} {side} {routine} {partners} {sorted(you.items())}", "Dating", system,
                    (Person("you", routine, partners=partners, side=side, **you),))


def same_rate(got, want):
    return np.array_equal(got["lam"], want["lam"]) and np.array_equal(got["lam_any"], want["lam_any"]) and got["sites"] == want["sites"]


def odds_alone(rate, by_site, years):
    """(D,) the odds that someone with no named partner is infected at some site at a random moment: each site by itself infected
    at its share of the any-site rate (`by_site` (X, D), in which shares) and for `years` (X, D) at a time, 1 + lam D to 1."""
    lam = rate * by_site / by_site.sum(0)
    return np.prod(1 + lam * years, axis=0) - 1


def with_failure(nw, k, system, side, dur, det, fails=True):
    """(years, the chance that an infection ends in a diagnosis) after the share of courses of treatment that leave the
    person infected (`treatment_failure_share`, dataset v0.53; the scenario model alone). A failed course clears nothing
    and the infection goes on at the same rates, so each diagnosis is a coin of its own: the years are multiplied by
    1/(1 - det f) and the share of endings that are a diagnosis becomes det (1 - f)/(1 - det f). Written from the
    dataset's note; `ScenarioRun._with_failure` is the code under test. `fails=False`: as if treatment always worked."""
    if not fails or k not in CURABLE:
        return dur, det
    f = nw.g("treatment_failure_share", k, "2026", host=nw.host(system, side))
    kept = 1 - det * f
    return dur / kept, det * (1 - f) / kept


def clearance_of_a_behaviour(nw, eq, k, side, b, fails=True):
    """(D,) rate at which an infection ends in someone with network behaviour b, whichever site it is at: one over
    the mean years it lasts, each site counted by how readily one encounter without a condom infects it. Written
    with the network's own strategy for the behaviour (its doxyPEP and PrEP, condoms scaled to none)."""
    if k in HPV_TYPES:
        return 1 / nw.g("prevalent_years_per_infection", k, "2026")
    years = course_of_a_behaviour(nw, eq, k, side, b, fails)[0]                                                        # (X, D)
    enters = -np.expm1(nw.log_escape(k, eq.system, side, "2026", eq._recipient(b), 0.0, encounters=1)).sum(1)          # (X, D)
    return enters.sum(0) / (enters * years).sum(0)


def course_of_a_behaviour(nw, eq, k, side, b, fails=True):
    """((X, D) years a curable infection lasts at each site of someone with network behaviour b, (X, D) the chance that
    it ends in a diagnosis): the population type as `Network.behaviour_parts` has it, the people whose routine tests
    can find the infection at the site and the rest, and then the courses of treatment that fail (`with_failure`)."""
    cells = [nw.behaviour_parts(k, eq.system, side, x, "2026", b) for x in eq.comps[k][side]]
    dur, det = (np.stack([sum(share * part[i] for share, *part in cell) for cell in cells]) for i in (0, 1))
    return with_failure(nw, k, eq.system, side, dur, det, fails)


def sites_of_a_behaviour(nw, eq, k, side, b, fails=True):
    """(X, D) where an infection caught inside a named group sits, at a random moment of it, in someone with network
    behaviour b: each site by how readily one encounter without a condom infects it (the network's own strategy for
    the behaviour: its doxyPEP and PrEP), and for a curable infection times the years it lasts there."""
    enters = -np.expm1(nw.log_escape(k, eq.system, side, "2026", eq._recipient(b), 0.0, encounters=1)).sum(1)          # (X, D)
    if len(enters) == 1:
        return np.ones_like(enters)
    held = enters * course_of_a_behaviour(nw, eq, k, side, b, fails)[0] if k in CURABLE else enters
    return held / held.sum(0)


def entry_by_site(nw, eq, k, side, strategy, profile):
    """(X, D) how readily each site of someone described by a strategy and an act profile is infected in one encounter
    of the strategy's own, its condoms scaled to none."""
    return -np.expm1(nw.log_escape(k, eq.system, side, "2026", strategy, 0.0, encounters=1, profile=profile)).sum(1)


def years_of_a_strategy(nw, eq, k, side, pool, strategy, fails=True):
    """(X, D) years a curable infection lasts at each site of someone described by a strategy: the strategy model's
    untreated days there (`Model._untreated_days_at`), and then the courses of treatment that fail (`with_failure`),
    whose chance of a diagnosis comes from `under_tests` at the strategy's own interval."""
    spec, host = nw.model.cfg["strategies"][strategy], nw.host(eq.system, side)
    years = np.stack([nw.model._untreated_days_at(k, "2026", host, spec["testing_interval_days"], nw._site(eq.system, side, x), pool,
                                                  spec.get("trich_test_interval_days")) for x in eq.comps[k][side]]) / 365
    if not fails or k not in CURABLE:
        return years
    det = under_tests(nw, eq, k, side, spec["testing_interval_days"], spec.get("trich_test_interval_days"), fails=False)[1]
    return with_failure(nw, k, eq.system, side, years, det)[0]


def sites_of_a_strategy(nw, eq, k, side, pool, strategy, profile, fails=True):
    """(X, D) `sites_of_a_behaviour` for someone described by a strategy and an act profile."""
    enters = entry_by_site(nw, eq, k, side, strategy, profile)
    if len(enters) == 1:
        return np.ones_like(enters)
    held = enters * years_of_a_strategy(nw, eq, k, side, pool, strategy, fails) if k in CURABLE else enters
    return held / held.sum(0)


def clearance_of_a_strategy(nw, eq, k, side, pool, strategy, profile, fails=True):
    """(D,) `clearance_of_a_behaviour` for someone described by a strategy and an act profile."""
    years = years_of_a_strategy(nw, eq, k, side, pool, strategy, fails)             # (X, D)
    if len(years) == 1:
        return 1 / years[0]
    enters = entry_by_site(nw, eq, k, side, strategy, profile)
    return enters.sum(0) / (enters * years).sum(0)


@places
def test_dating_is_annual_risk_bit_for_bit(nw, run, lumped, profile, pool, system, side, own):
    """With no named group the headline is `Equilibrium.annual_risk`, every key and every bit: at 2, 5 and 15 partners,
    for MSM with casual partners and without, and with the new partners described by class, behaviour or a test date.
    The keys are exactly `describe.output_keys`. First passage is then the headline, and infections per year and days
    infected are those of a chain of one, in which each of your sites is infected and cleared by itself (`odds_alone`); lumped, you are one
    state, with the closed form and `engine.stationary` on you alone. At five partners: where a diagnosis treats the person, the chain
    of one is written out; and an infection with more sites than are allowed is worked lumped, and is said to be."""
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
            new, rho, share = p["lam_any"], clearance_of_a_behaviour(nw, eq, k, side, own), (1 - p["immune"]) * 365
            years = course_of_a_behaviour(nw, eq, k, side, own)[0] if k in CURABLE else np.broadcast_to(1 / rho, p["lam"].shape)
            odds = odds_alone(new, p["lam"], years)
            assert np.array_equal(parts["new"][k], new) and close(parts["overlap"][k], odds, rtol=1e-10) and parts["joint"][k] == "sites"
            assert close(got[f"days_infected_{k}"], share * odds / (1 + odds), rtol=1e-10)
            assert close(got[f"infections_{k}"], (1 - p["immune"]) * new, rtol=1e-12)
            if k in CURABLE:
                assert close(got[f"per_year_{k}"], new / (1 + odds), rtol=1e-10)
            alone, once = engine.stationary(make_group(1, {}, [rho], inflow=[new], D=nw.D)), lumped.risk(sc)
            assert close(lumped.parts(sc)["overlap"][k], alone["omega"], rtol=1e-10) and lumped.parts(sc)["joint"][k] == "lumped"
            assert close(once[f"days_infected_{k}"], share * new / (new + rho), rtol=1e-12) and close(alone["infected"][0], new / (new + rho), rtol=1e-10)
            if k in CURABLE:
                assert close(once[f"per_year_{k}"], new / (1 + new / rho), rtol=1e-12) and close(alone["per_year"], once[f"per_year_{k}"], rtol=1e-10)
            if (N, ongoing, who) == (5, 0.0, {}):
                X, nothing = len(p["lam"]), np.zeros(p["lam"].shape)
                found = course_of_a_behaviour(nw, eq, k, side, own)[1] if k in CURABLE else nothing
                z = SiteRates(n=1, tell=False, treats="person", owner=np.zeros(X, int), eta=np.zeros((X, X, nw.D)), rho=1 / years, delta=found / years,
                              inflow=new * p["lam"] / p["lam"].sum(0), prior=nothing, age=np.full((1, 1), np.nan))
                person, few = run.variant(treats="person"), run.variant(most_sites=2)
                for d in (0, 61):
                    by_hand = written_out(z, d)
                    assert close(person.risk(sc)[f"days_infected_{k}"][d], share[d] * by_hand["infected"][0], rtol=1e-9) and close(person.parts(sc)["overlap"][k][d], by_hand["omega"], rtol=1e-9)
                    assert k not in CURABLE or close(person.risk(sc)[f"per_year_{k}"][d], by_hand["per_year"], rtol=1e-9)
                assert (X > 1 and k in CURABLE) == (not close(person.risk(sc)[f"days_infected_{k}"], got[f"days_infected_{k}"], rtol=1e-4)), k
                other, note = (lumped, "lumped: 3 sites, limit 2") if X == 3 else (run, "sites")
                assert few.parts(sc)["joint"][k] == note and np.array_equal(few.risk(sc)[f"days_infected_{k}"], other.risk(sc)[f"days_infected_{k}"])
        for total, members in (("", CURABLE), ("_ex_trich", CURABLE[:3])):
            mine = [k for k in eq.pathogens if k in members]
            assert close(got["per_year" + total], sum(got[f"per_year_{k}"] for k in mine), rtol=1e-12)
            assert close(got["days_infected" + total], sum(got[f"days_infected_{k}"] for k in mine), rtol=1e-12)
        assert np.all(got["days_infected"] > 0) and np.all(got["days_infected"] < 365 * len(CURABLE))


@places
def test_dating_with_a_decade_ideal_is_personrun(nw, run, lumped, person_run, profile, pool, system, side, own):
    """With a strategy as the routine and the act profile given, dating is `PersonRun`'s network calculation: for the
    2026 biomedical ideal, an ideal with condoms and yearly tests, the baseline in which nobody asks partners about
    herpes or hepatitis B, and for MSM the receptive and insertive profiles. And where an infection has one site, the
    share of the year infected, as odds, is the strategy model's untreated days per year: the durations of someone
    described by a strategy are its own, trichomoniasis off most people's panel included. Where it has several, days
    infected and infections per year are those of sites infected and cleared each by itself, in the shares and for the years of
    that strategy's person with that act profile; lumped, they are the chain of one whose clearance is one over the mean years an
    infection lasts, each site counted by how readily that person is infected there. All
    are evaluated in one run, so a table kept for one strategy or profile and handed to another shows wherever the
    two differ in the sites' shares: the act profiles among MSM, and for women with male partners doxyPEP, whose
    effect at the cervicovaginal site is its own (for men it is one number at every site, and the shares stay)."""
    eq = nw.solve(system, "2026")
    you = {"ongoing": "casual"} if system == "msm" else {}
    cases = [(s, profile) for s in (BIO, "ideal_2006_realistic", "none")] + ([(BIO, prof) for prof in ("receptive_anal", "insertive_anal")] if system == "msm" else [])
    for strategy, prof in cases:
        got, once = (calculation.risk(dating(system, side, strategy, 5, profile=prof, **you)) for calculation in (run, lumped))
        want = person_run.metrics(person_run.cell(prof, "2026", strategy, pool), 5)
        for theirs, mine in PERSONRUN_KEYS:
            assert close(got[mine], want[theirs], rtol=1e-9), (mine, strategy, prof)
        for k in eq.pathogens:
            for theirs, mine in ((f"annual_{k}", k), (f"infections_{k}", f"infections_{k}"), (f"qaly_{k}", f"qaly_{k}")):
                assert close(got[mine], want[theirs], rtol=1e-9), (mine, strategy, prof)
            if k in CURABLE and eq.comps[k][side] == ["any"]:
                infected = got[f"days_infected_{k}"] / 365
                # `PersonRun` has treatment always work, so its untreated days are these times the years the courses that fail add
                longer = (years_of_a_strategy(nw, eq, k, side, pool, strategy) / years_of_a_strategy(nw, eq, k, side, pool, strategy, fails=False))[0]
                assert close(365 * infected / (1 - infected), want[f"untreated_days_{k}"] * longer, rtol=1e-9), (k, strategy)
            if k in CURABLE:
                # no curable infection has a vaccine, so the expected acquisitions a year are the rate itself
                new, rho = got[f"infections_{k}"], clearance_of_a_strategy(nw, eq, k, side, pool, strategy, prof)
                odds = odds_alone(new, eq.person(k, side, 5, strategy, profile=prof, **you)["lam"], years_of_a_strategy(nw, eq, k, side, pool, strategy))
                assert close(got[f"days_infected_{k}"], 365 * odds / (1 + odds), rtol=1e-10), (k, strategy, prof)
                assert close(got[f"per_year_{k}"], new / (1 + odds), rtol=1e-10), (k, strategy, prof)
                assert close(once[f"days_infected_{k}"], 365 * new / (new + rho), rtol=1e-10), (k, strategy, prof)
                assert close(once[f"per_year_{k}"], new * rho / (new + rho), rtol=1e-10), (k, strategy, prof)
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
    has that share of the expected infections at one. A setting with a value it cannot have is refused."""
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
    for name, value in (("below_one", "square"), ("couple_budget", 0), ("calculation", "both"), ("lasting", None), ("backdate", "no")):
        with pytest.raises(ValueError, match=f"{name}="):
            ScenarioRun(nw, **{name: value})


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
    assert all(np.array_equal(a[key], b[key]) for key in a if not key.startswith(("per_year", "days_infected", "days_unaware")))
    assert np.all(b["days_unaware_hiv"] < a["days_unaware_hiv"])
    assert np.all(b["days_infected"] < a["days_infected"]) and np.all(b["days_infected_ex_trich"] < a["days_infected_ex_trich"])
    assert np.all(b["per_year"] >= a["per_year"]) and np.any(b["per_year"] > a["per_year"])
    for routine, got, interval in ((untested, a, None), (tested, b, 91)):
        lam, years = rate("syphilis", routine), nw.duration_years("syphilis", system, side, "any", "2026", interval)
        years = with_failure(nw, "syphilis", system, side, years, nw.detection("syphilis", system, side, "any", "2026", interval))[0]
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
    outside = run.outside("hpv9v", system, side, 5, strategy_name(vaccinated), in_group=False, profile=profile)["lam"]
    x = odds_alone(rate("hpv9v", vaccinated), outside, nw.g("prevalent_years_per_infection", "hpv9v", "2026"))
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
    established one, and a new one with a test date, whose prior needs the type's durations; described as a
    population type, and by what they do), in both calculations where a scenario has both, and with the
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
                     typed_pair(nw, system, side, BIO, *partner, together="new", status=Status(tested_days_ago=30)),
                     described_pair(nw, system, side, own, partner[1], 3), described_pair(nw, system, side, BIO, fresh_pieces, 2, together="new",
                                                                                          status=Status(tested_days_ago=30))]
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


def test_evaluating_one_scenario_of_each_family_leaves_the_population_as_it_was(ds):
    """The same for the scenario file: one scenario of each family in each place, and one of each kind of known status, in both
    calculations. On a network of this test's own, for the reason given above."""
    nw, scenarios = Network(ds, NetOptions(n_draws=4)), load(ds)
    caches = lambda eq: {name: set(getattr(eq, name)) for name in ("_L", "_cache", "_dur")}
    systems = ("msm", "het", "wsw")
    kept = {system: (caches(nw.solve(system, "2026")), nw._solve_key(system, "2026", None), nw.solve(system, "2026").kap) for system in systems}
    run, families = ScenarioRun(nw), set()
    for name in ("dating_few", "couple_both_known_2", "group_two_open_tests_tell", "status_hsv2_suppressive_condoms", "status_hiv_on_treatment_prep", "newpartner_tested_7", "newcouple_tested"):
        for sc in (sc for key, sc in scenarios.items() if key.split("@")[0] == name):
            run.risk(sc)
            families.add(sc.family)
    simple = run.simple()
    for name in run.scenarios:
        simple.risk(name)
    assert families == {0, 1, 2, 3, 4}
    for system in systems:
        eq = nw.solve(system, "2026")
        assert (caches(eq), nw._solve_key(system, "2026", None)) == kept[system][:2] and eq.kap is kept[system][2], system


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
    """Lasting infections replayed with nothing ending: the reading in which a new pair is the network model's own. The joint chain is
    the long run's, as in `lumped`, which it is held against."""
    return ScenarioRun(nw, lasting="history_no_removal", joint="lumped", start="long_run")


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


def flagged_as(flag, parts):
    """The infections a scenario carries the flag `flag` for ("entry floored" or "overlap"), in the order they are listed."""
    return [said.removeprefix(f"{flag}: ") for said in parts["flags"] if said.startswith(f"{flag}: ")]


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


def hiv_from_a_partner(h, mu, lam, unaware, aware, T):
    """A pair of `T` years, HIV: your cumulative hazard this year, given that you have not caught it so far. On joining the partner had it without knowing (`unaware`), or had been
    diagnosed (`aware`), or was clear, and is infected at rate `lam` until they are once; it is found at rate mu, for good, and reaches you at rate h until then."""
    leaves, clear = h + mu, 1 - unaware - aware
    been = lambda rate, t: -np.expm1(-rate * t) / rate                          # years, of the first t, before something that comes at this rate
    by = lambda t: h * (unaware * been(leaves, t) + clear * lam / (leaves - lam) * (been(lam, t) - been(leaves, t)))
    return -np.log1p(-(by(T + 1) - by(T)) / (1 - by(T)))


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
def test_a_typed_established_open_partner_is_ongoing_partner_for_curable_infections(nw, lumped, profile, pool, system, side, own):
    """One established partner of a population type who keeps the type's outside partners gives you, of each curable
    infection, what `Equilibrium.ongoing_partner` gives: for two classes and every behaviour the partner side holds,
    and with your routine a network behaviour (the partnership's condom use is then the mean of the two) or a
    strategy (then your own): the two branches of `_encounter_hazard`. With no outside partners of your own it is
    your whole risk. The seeds say why: at each of the partner's sites, the type's new infections a year times
    h D / (1 + h D), and no stock (an established partner's state is the group's own). An MSM partner without the
    population's unnamed ongoing partners brings only what his new partners give him, which is less. The network model has treatment
    always work, so this is the run without the courses that fail (`treatment_fails`); with them the partner stays infectious longer and
    more of each infection reaches you."""
    eq = nw.solve(system, "2026")
    st, s2 = eq.st, eq.st.partner[side]
    keeps = "population" if system == "msm" else 0
    failing, lumped = lumped, lumped.variant(treatment_fails=False)
    for mine in (own, BIO):
        for cls, b in types_of(eq, side):
            a2, b2 = st.classes.index(cls), st.behaviours[s2].index(b)
            sc = typed_pair(nw, system, side, mine, cls, b, ongoing=keeps)
            risk, parts = lumped.risk(sc), lumped.parts(sc)
            worse = failing.risk(sc)
            for k in (k for k in eq.pathogens if k in CURABLE):
                want = eq.ongoing_partner(k, side, mine, cls, b)
                assert np.all(worse[k] > risk[k]), (k, mine, cls, b)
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
        alone, among = (lumped.parts(typed_pair(nw, system, side, own, cls, b, ongoing=ongoing)) for ongoing in (0, "population"))
        for k in ("chlamydia", "gonorrhea", "syphilis"):
            new_only = np.maximum(eq.lam[k][s2][a2, b2] - eq.inflow[k][s2][a2, b2], 0.0) * (1 - eq.prev[k][s2][a2, b2])
            assert all(np.array_equal(seed["flow"], new_only[y]) for y, seed in enumerate(alone["seeds"][k]))
            assert np.all(alone["group"][k] < among["group"][k])


@places
def test_a_typed_new_open_partner_is_ongoing_partner_for_lasting_infections_where_nobody_is_vaccinated(nw, lumped, unremoved, profile, pool, system, side, own):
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
            parts, removed = unremoved.parts(sc), lumped.parts(sc)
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
def test_a_typed_member_of_a_new_closed_group_is_closed_group_member(nw, lumped, unremoved, profile, pool, system, side, own):
    """A new partner of a population type with no outside partners gives you `closed_group_member`: only what they
    brought, a curable infection ever before it clears and a lasting one in the first year, and after a negative
    test on the day only what the test missed (lasting infections replayed with nothing ending, in the draws in
    which nobody of the partner's side is vaccinated). A test lowers chlamydia and leaves herpes as it was. Two such
    partners who are not each other's are independent: one minus the product of escaping each. The network model's own figures have
    treatment always work, so the curable infections are read from the run without the courses that fail (`treatment_fails`)."""
    eq = nw.solve(system, "2026")
    s2 = eq.st.partner[side]
    lumped = lumped.variant(treatment_fails=False)
    by_run = lambda k: lumped if k in CURABLE else unremoved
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
def test_an_exclusive_long_couple_has_no_curable_risk_and_the_closed_form_lasting_risk(nw, run, forever, profile, pool, system, side, own):
    """Ten years together and no outside partners on either side: nothing curable comes in, so in the long run every curable figure is
    exactly zero, in both readings, per year and in days infected (`start="long_run"`; followed from the day the two met there is
    something left after ten years, `test_a_closed_couple_still_has_some_of_what_the_two_brought`). What is left is a lasting infection the partner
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
        risk, parts, met = forever.risk(sc), forever.parts(sc), run.risk(sc)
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
            assert np.array_equal(met[k], risk[k]), k         # a lasting infection's headline is the replay's, whatever is made of the curable ones
        assert np.all(risk["hsv2"] > 0) and np.all(risk["any"] < 0.2)


@places
@pytest.mark.parametrize("together", [0.5, "long"])
def test_a_closed_couple_still_has_some_of_what_the_two_brought(nw, run, forever, profile, pool, system, side, own, together):
    """You and a partner with nobody outside. The day you met each of you carried what people with your own past do, your partner by their type and you by
    the partners you had before. For an infection with one site that is two people, written out: followed through the years by a chain of four states,
    the chance L that your partner has it today and you don't, given that you don't, times the chance that it passes to you before it
    ends. That is the couple's whole curable risk this year, and all of the difference from the long run, which has none. Your own past
    counts: with none of the infection of your own there is less, and it is what `partners_before` says and not the
    partners you have now (chlamydia among WSW is the exception: it is brought in from outside the system, at one prevalence for everyone). In the
    simple calculation each of you carried the survey figure."""
    eq = nw.solve(system, "2026")
    st, s2 = eq.st, eq.st.partner[side]
    cls, b = types_of(eq, side)[-1]
    pair = lambda **you: typed_pair(nw, system, side, own, cls, b, partners=0, together=together, you=you)
    sc, years = pair(partners=0, partners_before=5), {"long": 10.0}.get(together, together)
    one_site = [k for k in eq.pathogens if k in CURABLE and len(eq.comps[k][side]) == len(eq.comps[k][s2]) == 1]
    assert "syphilis" in one_site
    risk, parts, none, other = run.risk(sc), run.parts(sc), run.risk(pair(partners=0, partners_before=0)), run.simple()
    for k in one_site:
        rates, sites = run.group_rates(sc, k), run.site_rates(sc, k)
        mine = (st.class_weights(side, 5)[:, None, None] * eq._partner_state(k, s2)).sum(0)[st.behaviours[side].index(own), 0]
        theirs = eq._partner_state(k, side)[st.classes.index(cls), st.behaviours[s2].index(b), 0]
        assert close(sites.start, [mine, theirs], rtol=1e-12)
        into_you, into_them, (r0, r1) = rates.eta[0, 1], rates.eta[1, 0], rates.rho
        for d in range(0, nw.D, 23):
            Q = np.array([[0, 0, 0, 0], [r0[d], -r0[d] - into_them[d], 0, into_them[d]], [r1[d], 0, -r1[d] - into_you[d], into_you[d]], [0, r1[d], r0[d], -r0[d] - r1[d]]])
            m, t = np.array([mine[d], theirs[d]]), expm_series(Q * years)
            today = np.array([(1 - m[0]) * (1 - m[1]), m[0] * (1 - m[1]), (1 - m[0]) * m[1], m[0] * m[1]]) @ t
            left = today[2] / (today[0] + today[2]) * into_you[d] / (into_you[d] + r1[d])
            assert close(parts["left_over"][k][d], left, rtol=1e-6, atol=1e-13) and close(risk[k][d], left, rtol=1e-6, atol=1e-13), (k, d)
        surveyed = other.site_rates(sc, k).start
        assert close(surveyed[0], other._carries(sc, k, sc.people[0])[1], rtol=1e-12) and np.all(surveyed > 0)
    for k in (k for k in eq.pathogens if k in CURABLE):
        assert not forever.risk(sc)[k].any() and not forever.parts(sc)["left_over"][k].any() and np.all(risk[k] >= 0), k
        assert np.all(none[k] <= risk[k] + 1e-13), k
    # men who have both been tested every quarter for ten years have nothing left, to rounding
    if (system, together) != ("msm", "long"):
        assert np.all(risk["chlamydia"] > 1e-12) and np.all(none["curable"] < risk["curable"])


@places
def test_what_was_brought_is_added_to_the_network_models_figure(nw, run, forever, profile, pool, system, side, own):
    """A partner of a population type, for ten or for two years, with outside partners: of a curable infection the headline is the network model's
    figure for an ongoing partner (`ongoing_partner`, the long run) and, as one more thing to escape, what is left of what the two brought.
    A person who joins today brings the same as before, and what an established person has caught from outside is counted back to the day
    they joined and no further: so someone new to you who has a partner of two years has caught less than in the long run, and has some left.
    That is seen in `carry`, which the default run reads only for a group with too many sites (`most_sites`): it otherwise has what the pair holds
    today itself, `held_today`, in place of both. The network model has treatment always work, so both runs here are without the courses
    that fail (`treatment_fails`)."""
    eq = nw.solve(system, "2026")
    s2, keeps = eq.st.partner[side], "population" if system == "msm" else 0
    run, forever = run.variant(treatment_fails=False), forever.variant(treatment_fails=False)
    for cls, b in types_of(eq, side):
        for together in ("years", "long"):
            sc = typed_pair(nw, system, side, own, cls, b, ongoing=keeps, together=together, you={"partners": 2})
            met, ever = run.parts(sc), forever.parts(sc)
            for k in (k for k in eq.pathogens if k in CURABLE):
                left = met["left_over"][k]
                assert np.all((left >= 0) & (left < 1)) and np.array_equal(met["new"][k], ever["new"][k]), k
                assert close(-np.expm1(-ever["group"][k]), eq.ongoing_partner(k, side, own, cls, b), rtol=1e-7, atol=1e-14), (k, cls, b)
                assert close(met["group"][k], ever["group"][k] - np.log1p(-left), rtol=1e-12) and close(met["group_intro"][k], ever["group_intro"][k] + left, rtol=1e-12), (k, cls, b)
    people = (Person("you", own, side=side), Person("a", QUARTERLY[system], partners=2, side=s2), Person("b", QUARTERLY[system], partners=2, side=side))
    line = Scenario(f"a new partner with one of two years {system} {side}", "", system, people,
                    (Partnership("you", "a", together="new"), Partnership("a", "b", together="years")), tell=False)
    few = run.variant(most_sites=1)
    for k in (k for k in eq.pathogens if k in CURABLE):
        exact, met, ever = run.parts(line), few.parts(line), forever.parts(line)
        sites = few.site_rates(line, k).S
        assert exact["day_read"][k] == "sites" and met["day_read"][k] == f"first order: {sites} sites, limit 1" and ever["day_read"][k] is None and not any("carry" in one for one in exact["seeds"][k]), k
        year = sum(one["flow"] * one["reach"] - np.log1p(-one["stock"] * one["reach"]) for one in exact["seeds"][k])
        assert close(exact["group"][k], year - np.log1p(-exact["held_today"][k]), rtol=1e-12) and np.all(exact["held_today"][k] > 0), k
        shorter = [np.all(one["carry"] <= two["carry"] * (1 + 1e-9)) and close(one["reach"], two["reach"], rtol=1e-12) for one, two in zip(met["seeds"][k], ever["seeds"][k])]
        assert all(shorter) and np.median(met["left_over"][k]) > 0 and any(np.all(one["carry"] < two["carry"]) for one, two in zip(met["seeds"][k], ever["seeds"][k])), k


def test_the_path_figure_of_an_established_group_has_what_people_brought(filed):
    """`group_path` where a partner of some years has a partner of their own: the year's arrivals by their path products, and, as one more thing to
    escape, what is left of what everyone brought, by the same path products: the chain with nobody from outside, written out."""
    sc, k = filed.scenarios["group_open_2hop@het_women"], "trichomoniasis"
    parts, z = filed.parts(sc), filed.site_rates(sc, k)
    flow, stock, path, reach = (np.stack([seed[name] for seed in parts["seeds"][k]]) for name in ("flow", "stock", "path", "reach"))
    assert not stock.any() and z.S == 3 and np.all(path <= reach) and np.any(path[1] < reach[1])
    for d in range(filed.network.D):
        left = lived_through(z, d, reaches=np.array([0.0, *path[:, d]]))["left"]
        year = (flow * path).sum(0)[d]
        assert left > 1e-6 * year and close(parts["group_path"][k][d], year - np.log1p(-left), rtol=1e-9), d


def test_a_group_that_begins_today_has_the_headline_of_the_long_run_and_a_year_of_its_own(run, forever, filed):
    """Every scenario of the file in which nothing is from before today. With nobody named, every array is the same number for number as in the
    long-run reading: the network model's figure. A named group that begins today has the same headline, number for number, because nobody has a past in it,
    and the same first passage. Its infections a year and its days infected are those of the coming year, from what everyone carries
    today, as an established group's are, and no longer what they would come to if the arrangement lasted for ever: a closed couple has some
    and not 0. (Until dataset v0.49 they were the long run's, and could not be set beside an established group's.) In every other scenario the headline moves too."""
    first = [sc for name, sc in filed.scenarios.items() if name.endswith(("@het_women", "@msm"))]
    old = [any(describe.age(ps) > 0 for ps in sc.partnerships) for sc in first]
    assert sum(old) >= 20 and len(old) - sum(old) >= 20
    met = ScenarioRun(filed.network, filed.scenarios)
    ever = met.variant(start="long_run")
    ahead = lambda key: key.startswith(("per_year", "days_infected"))
    for sc, past in zip(first, old):
        one, two = met.risk(sc), ever.risk(sc)
        assert set(one) == set(two), sc.name
        if past or not sc.partnerships:
            assert all(np.array_equal(one[key], two[key]) for key in one) == (not past), sc.name
            continue
        assert all(np.array_equal(one[key], two[key]) for key in one if not key.startswith("fp_") and not ahead(key)), sc.name
        assert all(close(one[key], two[key], rtol=1e-6, atol=1e-12) for key in one if key.startswith("fp_")), sc.name
        assert not np.array_equal(one["days_infected"], two["days_infected"]), sc.name
        if sc.name.startswith(("newcouple_untested", "group_closed_untested")):
            assert not two["days_infected"].any() and np.all(one["days_infected"] > 0) and np.all(one["per_year"] > 0), sc.name


def test_the_coming_year_of_a_group_that_begins_today_is_its_states_written_out(run, filed):
    """Curable infections and other high-risk HPV in a new couple and in a line of three that begin today, from the file: days infected, infections a year, the
    crowding index and first passage are those of the chain written out from what `site_rates` says each carries today, you too. Someone who meets a new partner
    is infected for at least as many days as with a partner who has nothing, and a couple who met two weeks ago has nearly the
    same year ahead as one that meets today."""
    for name in ("newcouple_untested@het_women", "newpartner_untested@msm", "newpartner_tested_7@het_men"):
        sc = filed.scenarios[name]
        risk, parts = filed.risk(sc), filed.parts(sc)
        for k in (k for k in ("chlamydia", "syphilis", "trichomoniasis", "hpv_other") if k in risk):
            z = filed.site_rates(sc, k).reduced()
            assert np.all(z.prior[z.owner == 0] > 0) and not z.start.any(), (name, k)
            if z.S > 6:
                continue
            want, mine = lived_through(z, 1), 1 - parts["immune"][k][1]
            assert close([risk[f"days_infected_{k}"][1], parts["overlap"][k][1], parts["first_passage"][k][1]], [365 * mine * want["infected"][0], want["omega"], want["first_passage"]], rtol=1e-7), (name, k)
            assert k not in CURABLE or close(risk[f"per_year_{k}"][1], want["per_year"], rtol=1e-7), (name, k)
    new = filed.scenarios["newcouple_untested@het_women"]
    # with each person one state from the start, what they carry today is the chance that it is at any of their sites
    by_person = filed.variant(joint="lumped")
    risk, parts = by_person.risk(new), by_person.parts(new)
    for k in ("chlamydia", "gonorrhea"):
        z, g = by_person.site_rates(new, k), by_person.group_rates(new, k)
        anywhere = lambda chance: np.stack([1 - np.prod(1 - chance[z.owner == i], axis=0) for i in range(g.n)])
        one = SiteRates(n=g.n, tell=g.tell, treats="site", owner=np.arange(g.n), eta=g.eta, rho=g.rho, delta=g.delta, inflow=g.inflow, prior=anywhere(z.prior), age=g.age, start=anywhere(z.start))
        want = lived_through(one, 1)
        assert parts["joint"][k] == "lumped" and z.S > g.n and np.all(anywhere(z.prior) > 0), k
        assert close([risk[f"days_infected_{k}"][1], risk[f"per_year_{k}"][1], parts["overlap"][k][1], parts["first_passage"][k][1]],
                     [365 * want["infected"][0], want["per_year"], want["omega"], want["first_passage"]], rtol=1e-7), k
    days = [run.risk(replace(new, name=f"{new.name} {years}", partnerships=(replace(new.partnerships[0], together=years),)))["days_infected"] for years in ("new", 1e-4, 0.5)]
    assert close(days[0], days[1], rtol=0.01) and not close(days[0], days[2], rtol=0.01)


def test_someone_new_who_has_a_partner_brings_what_the_two_hold_today(run, forever, filed):
    """`newpartner_has_partner`: the couple you join is followed from the day it began, every site a state, and the headline counts the chance that anything it
    holds today reaches you: the chain written out over all three, in both calculations, and where everyone is notified of a diagnosis. The figure
    it replaces, `carry` with what was left over, was first order and took each person as one state: for gonorrhea in a woman and in a man
    it is well under this one. With `start="long_run"` it is still what is read. HPV's headline is the replay's under either."""
    for place, others in (("het_men", ("chlamydia", "gonorrhea", "syphilis")), ("wsw", ("trichomoniasis",))):
        sc = filed.scenarios[f"newpartner_has_partner@{place}"]
        for which in (filed, filed.simple()):
            for tell in (False, True):
                group = replace(sc, name=f"{sc.name} {tell}", tell=tell)
                parts = which.parts(group)
                for k in others:
                    z = which.site_rates(group, k)
                    want = lived_through(z, 2, reaches=np.zeros(z.S))
                    yours = int(np.sum(z.owner == 0))
                    assert close(parts["held_today"][k][2], want["held"], rtol=1e-7) and close([seed["held"][2] for seed in parts["seeds"][k]], want["held_here"][yours:], rtol=1e-8), (place, k, tell)
                    # the expected first acquisitions: the year's arrivals and what is there on the day, each by its chance of reaching you
                    seeds, g = parts["seeds"][k], which.group_rates(group, k)
                    flow, stock, reach = (np.stack([seed[name] for seed in seeds])[:, 2] for name in ("flow", "stock", "reach"))
                    assert close(parts["group_intro"][k][2], (flow * reach).sum() + (stock * reach).sum() + want["held"], rtol=1e-7), (place, k, tell)
                    # and the headline with each person one state from the start, what they hold on the day too
                    anywhere = lambda chance: np.stack([1 - np.prod(1 - chance[z.owner == i], axis=0) for i in range(g.n)])
                    one = SiteRates(n=g.n, tell=tell, treats="site", owner=np.arange(g.n), eta=g.eta, rho=g.rho, delta=g.delta, inflow=g.inflow, prior=anywhere(z.prior), age=g.age, start=anywhere(z.start))
                    person, held = engine.reach_lumped(g)[:, 2], lived_through(one, 2, reaches=np.zeros(g.n))["held"]
                    lumped = sum(f * person[seed.member] for f, seed in zip(flow, g.seeds)) - np.log1p(-held) - np.log1p(-g.prior[:, 2] * person).sum()
                    assert close(parts["group_lumped"][k][2], lumped, rtol=1e-7), (place, k, tell)
    for place in ("het_women", "het_men"):
        sc = filed.scenarios[f"newpartner_has_partner@{place}"]
        first_order = run.variant(most_sites=1).parts(sc)
        lines = [sum(seed["flow"] * seed["carry"] for seed in first_order["seeds"]["gonorrhea"]) + first_order["left_over"]["gonorrhea"], run.parts(sc)["held_today"]["gonorrhea"]]
        assert np.all(lines[0] < 0.8 * lines[1]), place
        assert all("carry" in seed and "held" not in seed for seed in forever.parts(sc)["seeds"]["gonorrhea"]) and not forever.parts(sc)["held_today"]["gonorrhea"].any()
    for name in ("newpartner_has_partner@wsw", "newpartner_has_partner@msm"):
        assert all(np.array_equal(run.risk(filed.scenarios[name])[k], forever.risk(filed.scenarios[name])[k]) for k in HPV_TYPES) and not set(HPV_TYPES) & set(run.parts(filed.scenarios[name])["day_read"])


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
    is imported, the population has no such term for it, and the steady reading has no figure. The population's partners have no beginning, so it is the long-run reading."""
    eq = nw.solve("msm", "2026")
    st, own = eq.st, "quarterly"
    steady = ScenarioRun(nw, lasting="steady", joint="lumped", start="long_run", treatment_fails=False)   # it reproduces the population's own inflow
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
def test_a_pairs_first_passage_infections_per_year_and_days_infected_are_its_joint_chain(nw, lumped, profile, pool, system, side, own):
    """The lumped joint chain. For a curable infection in an established open pair, with outside partners of your own, the arrays handed to
    the engine are the population's: your any-site rate from outside and the partner's by site and summed; at each
    site the rate at which a type's infection ends, one over the years it lasts, and the part of that rate that is a
    diagnosis; each person taken as one state, with every site counted by where an infection sits (how readily it
    enters there times how long it stays): the clearance, the diagnosis rate, and the hazard between the two, which
    by the partner's site is the one `ongoing_partner` uses and by yours its mirror. First passage, infections per
    calendar year, days infected and the overlap index are then the four-state chain of who is infected, written out
    here draw by draw, started from its own stationary state given that you are uninfected. The headline is put
    together from your own outside partners and the group (`group_joins_your_own_partners`). Notification leaves the reach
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
            risk, parts, rates = lumped.risk(sc), lumped.parts(sc), lumped.group_rates(sc, k)
            assert rates.n == 2 and rates.tell is tell and rates.age[0, 1] == rates.age[1, 0] == 10 and not rates.prior.any()
            assert np.array_equal(rates.inflow[0], lumped.outside(k, system, side, 2, own, in_group=True)["lam_any"]) and np.all(rates.inflow[0] > 0)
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
        quiet, notified = (lumped.risk(sc) for sc in scs.values())
        assert close(notified[k], quiet[k], rtol=1e-12) and np.all(notified[k] > 0)
        assert np.all(notified[f"days_infected_{k}"] < quiet[f"days_infected_{k}"]) and not close(notified[f"per_year_{k}"], quiet[f"per_year_{k}"], rtol=1e-6), k
    assert close(quiet["per_year"], sum(quiet[f"per_year_{k}"] for k in eq.pathogens if k in CURABLE), rtol=1e-12)
    assert not close(quiet["fp_any_ex_hpv_trich"], quiet["any_ex_hpv_trich"], rtol=1e-3)                 # the two readings are different quantities
    assert all(group_joins_your_own_partners(nw, lumped, eq, sc, side, own, 2) for sc in scs.values())

    new = typed_pair(nw, system, side, own, cls, b, together="new", you={"partners": 2})
    for k in (k for k in eq.pathogens if k in CURABLE):
        rates, carries = lumped.group_rates(new, k), 1 - np.prod(1 - eq._partner_state(k, side)[a2, b2], axis=0)
        assert np.array_equal(rates.prior[1], carries) and not rates.prior[0].any() and np.all(carries > 0)
        assert all(np.array_equal(seed.stock, eq._partner_state(k, side)[a2, b2][y]) for y, seed in enumerate(rates.seeds))
        for d in (0, 61, nw.D - 1):
            within = joint_of(rates, d)[np.ix_([0, 2], [0, 2])]
            passage = 1 - (np.array([1 - carries[d], carries[d]]) @ expm_series(within)).sum()
            assert close(lumped.risk(new)[f"fp_{k}"][d], passage, rtol=1e-8), (k, d)
        assert np.array_equal(lumped.risk(new)[f"per_year_{k}"], quiet[f"per_year_{k}"])              # a year of the arrangement once it has lasted
    assert group_joins_your_own_partners(nw, lumped, eq, new, side, own, 2)


@places
def test_first_passage_for_hpv_is_the_joint_chain_with_each_alternative_counted_by_being_uninfected_today(nw, lumped, unremoved, profile, pool, system, side, own):
    """The lumped joint chain. HPV clears, so "uninfected today" includes having been reached and cleared, and its first passage comes from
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
    risk = lumped.risk(sc)
    for k in HPV_TYPES:
        v, v0 = eq.immune[k][s2], nw.immune_share(k, system, side, "2026", f"net_{own}")
        base = lumped.group_rates(sc, k)
        assert np.array_equal(base.rho, np.broadcast_to(1 / nw.g("prevalent_years_per_infection", k, "2026"), (2, nw.D))) and not base.delta.any()
        into_you = eq._encounter_hazard(k, side, own)[st.behaviours[s2].index(b)]                  # (J, D), by the partner's site
        into_partner = eq._encounter_hazard(k, s2, b)[st.behaviours[side].index(own)]              # (X, D), by yours
        assert close(base.eta[0, 1], (sites_of_a_behaviour(nw, eq, k, s2, b) * into_you).sum(0), rtol=1e-10), k
        assert close(base.eta[1, 0], (sites_of_a_behaviour(nw, eq, k, side, own) * into_partner).sum(0), rtol=1e-10), k
        alternatives = [(base, 1 - v)]
        if k == "hpv9v":
            protected = lumped.group_rates(sc, k, ((1, "protected"),))
            assert np.all(v > 0) and np.all(v0 > 0) and not protected.seeds and not protected.eta.any() and not protected.inflow[1].any()
            assert close(engine.first_passage(protected), -np.expm1(-base.inflow[0]), rtol=1e-10)
            alternatives.append((protected, v))
        else:
            assert not v.any() and not v0.any()
        free = sum(w * engine.today(z)["p"] for z, w in alternatives)
        hit = sum(w * engine.today(z)["p"] * engine.first_passage(z) for z, w in alternatives)
        assert close(risk[f"fp_{k}"], (1 - v0) * hit / free, rtol=1e-10) and np.array_equal(lumped.parts(sc)["susceptible"][k], 1 - v0), k
        assert close(lumped.parts(sc)["first_passage"][k], hit / free, rtol=1e-10) and np.all(free < 1) and np.all(hit > 0)
        assert close(risk[f"days_infected_{k}"], (1 - v0) * 365 * sum(w * engine.stationary(z)["infected"][0] for z, w in alternatives), rtol=1e-10), k
        assert f"per_year_{k}" not in risk and not close(risk[f"fp_{k}"], risk[k], rtol=1e-2)
        assert not unremoved.group_rates(sc, k).rho.any() and close(unremoved.risk(sc)[f"fp_{k}"], risk[f"fp_{k}"], rtol=1e-12)
        assert not close(unremoved.risk(sc)[k], risk[k], rtol=1e-3)
    assert close(risk["fp_hpv"], 1 - (1 - risk["fp_hpv9v"]) * (1 - risk["fp_hpv_other"]), rtol=1e-12)
    assert np.all(lumped.parts(sc)["susceptible"]["hbv"] < 1 - nw.immune_share("hbv", system, side, "2026", f"net_{own}"))
    assert group_joins_your_own_partners(nw, lumped, eq, sc, side, own, 2)
    with pytest.raises(ValueError, match="of each member on treatment, .*, and of nobody else"):
        lumped.group_rates(sc, "hiv", ((1, "suppressed"),))
    with pytest.raises(ValueError, match="alternative 'immune' is not 'protected', 'suppressed' or 'untreated'"):
        lumped.group_rates(sc, "hbv", ((1, "immune"),))
    with pytest.raises(ValueError, match="has no named group"):
        lumped.group_rates(dating(system, side, own, 5), "hsv2")


@places
def test_a_partner_across_whom_almost_nothing_passes_leaves_every_figure_where_dating_alone_has_it(nw, run, forever, profile, pool, system, side, own):
    """A named partner with one encounter in a billion years is no partner. New or of ten years, with outside partners
    or without: every key is dating alone's (at five outside partners, where the encounters with each are the same in
    a named group as outside one). First passage for vaccine-type HPV is among them: your own protection there is
    the share of people like you, as with no named group, and a partnership of ten years does not change what is
    taken as known of you.

    With a named partner, new or of ten years, you are followed from the day you met, with what you carried then, where you alone are taken as you are in the
    long run. So the default run's infections a year, days infected and crowding index are dating alone's only once the years have
    made you forget the start: they are not in the first year or after ten, and are after a thousand. (Until dataset v0.49 a new partner left them alone, because a group
    that begins today had the long run's.)"""
    eq = nw.solve(system, "2026")
    cls, b = eq.st.classes[2], eq.st.behaviours[eq.st.partner[side]][-1]
    alone = run.risk(dating(system, side, own, 5))
    for together in ("new", "long"):
        for outside in ({}, {"partners": 0}):
            pair = lambda together: typed_pair(nw, system, side, own, cls, b, together=together, encounters=1e-9, condoms="none", you={"partners": 5}, **outside)
            ever, met, after = forever.risk(pair(together)), run.risk(pair(together)), run.risk(pair(1000.0))
            assert set(ever) == set(met) == set(alone)
            # with a partner of some years your HIV is followed from the day you met; alone you carry today what people like you do
            for key in alone if together == "new" else alone.keys() - {"days_unaware_hiv"}:
                assert close(ever[key], alone[key], rtol=1e-6, atol=1e-12), (key, together, outside)
                assert key == "days_unaware_hiv" or close(after[key], alone[key], rtol=1e-6, atol=1e-12), (key, outside)
                if not key.startswith(("per_year", "days_infected")):
                    assert close(met[key], alone[key], rtol=1e-6, atol=1e-12), (key, together, outside)
            assert not close(met["days_infected_hpv_other"], alone["days_infected_hpv_other"], rtol=1e-3)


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
        years, found = with_failure(nw, k, system, side, years, found)       # the courses of treatment that fail, as the scenario model has them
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
                years, found = with_failure(nw, k, system, side, *(at(k, system, side, "any", "2026", days) for at in (nw.duration_years, nw.detection)))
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
    HPV clearing, and for HIV that of a partner who catches it once and is diagnosed for good (`hiv_from_a_partner`); a partner on PrEP joins without knowing of it. With `backdate=False` the population's figure is the entry stock itself, which
    is never less. The seeds carry today's figure, the entry stock and what the dynamics make the partner carry
    today: today's figure wherever neither limit binds, and what is left of the entry stock plus the inflow since
    where nothing was back-dated. The pair is flagged for exactly the infections, vaccine or none, of which the partner
    carries more than 1.25 times the population's figure (median over draws, at some site): after ten years, HPV in the
    three places other than MSM, and HIV in a woman who tests once a year. The list goes by infection, in the system's
    order, and for one infection gives this flag before "overlap"."""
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
            if k == "hiv":
                knew = np.zeros_like(p)                     # nobody in a named group has HIV without having said so (28 December 2026)
                closed = lambda stock: hiv_from_a_partner(h[0], mu, eq.lam[k][s2][a2, b2][0], stock[0], knew[0], T)
            entry = np.clip(unclipped, 0.0, p)
            assert close(run.parts(sc)["group"][k], closed(entry), rtol=1e-9, atol=1e-13), (k, together)
            assert close(flat.parts(sc)["group"][k], closed(p), rtol=1e-9, atol=1e-13), (k, together)
            # someone who had HIV on joining and was found since is out of it, so more of it then can mean less of it now
            assert (k == "hiv" or np.all(run.parts(sc)["group"][k] <= flat.parts(sc)["group"][k] * (1 + 1e-9))) and np.all(f > 0)
            for y, (seed, plain) in enumerate(zip(run.parts(sc)["seeds"][k], flat.parts(sc)["seeds"][k])):
                assert np.array_equal(seed["stock"], p[y]) and close(seed["entry"], entry[y], rtol=1e-12, atol=1e-300) and np.array_equal(plain["entry"], p[y])
                since = np.where(mu > 0, -np.expm1(-mu * T) / np.where(mu > 0, mu, 1.0), T)         # years' worth of inflow still there
                assert close(plain["carried"], p[y] * np.exp(-mu * T) + f[y] * since, rtol=1e-12) and np.all(seed["carried"] >= 0)
                inside = (unclipped[y] > 0) & (unclipped[y] < p[y])
                assert close(seed["carried"][inside], p[y][inside], rtol=1e-9) and np.all(seed["carried"][unclipped[y] < 0] > p[y][unclipped[y] < 0])
        flags = []
        for k in lasting_of(eq):
            unprotected, mu = 1 - eq.immune[k][s2], removal_of(nw, k, b)                             # an unprotected partner's figures
            p, f = eq._partner_state(k, side)[a2, b2] / unprotected, eq.lam[k][s2][a2, b2] * (1 - eq.prev[k][s2][a2, b2] / unprotected)
            grow, since = (np.where(mu > 0, sign * np.expm1(sign * mu * T) / np.where(mu > 0, mu, 1.0), T) for sign in (1, -1))
            ratio = np.median((np.clip(p - (f - mu * p) * grow, 0.0, p) * np.exp(-mu * T) + f * since) / p, axis=1).max()
            assert np.all(p > 0) and abs(ratio - 1.25) > 1e-6, (k, together)
            flags += [k] if ratio > 1.25 else []
        said = run.parts(sc)
        assert flagged_as("entry floored", said) == flags, together
        crowded = [k for k in said["overlap"] if np.median(said["overlap"][k]) > 0.2]
        assert said["flags"] == [f"{flag}: {k}" for k in eq.pathogens for flag, which in (("entry floored", flags), ("overlap", crowded)) if k in which], together
    assert "hpv_other" in crowded                                   # so outside MSM it has both flags at ten years
    assert ("hpv_other" in flags) == (system != "msm") and ("hiv" in flags) == ((system, side) == ("het", "men"))


@places
def test_a_star_with_an_established_and_a_new_partner_is_its_two_pairs_and_one_joint_chain(nw, lumped, profile, pool, system, side, own):
    """You with two outside partners a year, a partner of ten years who has outside partners, and a new partner who has
    none and tested negative 30 days ago; the two are not each other's. Neither reaches you through the other, so
    what the group adds, as a hazard and as expected introductions, is the two pairs' added up, for every
    infection (HIV can come once, so there the introductions are the chance of it). One partnership that is not new makes the group established: your chance of being unprotected
    against hepatitis B is the old pair's (the new one has not had time to reach you), and with two partners of
    some years it is weighed by the product of the two pairs' chances of not having reached you. For a curable
    infection the lumped joint chain has eight states: it starts from the old pair at its own stationary state, given you
    uninfected, times what the new partner's type carries 30 days after a negative test; infections per year and
    days infected are those of the eight states once the arrangement has lasted. With notification and without."""
    eq = nw.solve(system, "2026")
    st, s2, nan = eq.st, eq.st.partner[side], float("nan")
    (cls_old, b_old), (cls_new, b_new) = (st.classes[3], st.behaviours[s2][0]), (st.classes[1], st.behaviours[s2][-1])
    you = Person("you", own, side=side, partners=2)
    old, new = typed(nw, system, side, cls_old, b_old, name="old"), typed(nw, system, side, cls_new, b_new, name="new", partners=0, status=Status(tested_days_ago=30))
    since, begun = Partnership("you", "old", "ongoing", "routine", "long"), Partnership("you", "new", 40.0, "none", "new")
    for tell in (False, True):
        star, with_old, with_new = (Scenario(f"star {system} {side} {tell} {len(people)} {people[-1].name}", "A star", system, people, joined, tell=tell)
                                    for people, joined in (((you, old, new), (since, begun)), ((you, old), (since,)), ((you, new), (begun,))))
        risk, whole, first, second = lumped.risk(star), lumped.parts(star), lumped.parts(with_old), lumped.parts(with_new)
        for k in eq.pathogens:
            for part in ("group", "group_intro"):
                if k == "hiv" and tell:                     # a notice from one partner goes through you to the other
                    assert np.all(whole[part][k] < first[part][k] + second[part][k])
                elif (k, part) == ("hiv", "group_intro"):
                    assert close(whole[part][k], -np.expm1(-whole["group"][k]), rtol=1e-9)
                else:
                    assert close(whole[part][k], first[part][k] + second[part][k], rtol=1e-9, atol=1e-15), (k, tell)
            assert close(whole["susceptible"][k], first["susceptible"][k], rtol=1e-12) and np.array_equal(second["susceptible"][k], 1 - whole["immune"][k]), (k, tell)
        assert np.all(whole["susceptible"]["hbv"] < 1 - whole["immune"]["hbv"])
        assert group_joins_your_own_partners(nw, lumped, eq, star, side, own, 2)
        for k in (k for k in eq.pathogens if k in CURABLE):
            rates = lumped.group_rates(star, k)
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
    v0 = lumped.parts(both)["immune"]["hbv"]
    # a pair's chance of not having reached you, from your chance of being unprotected in it: s = (1 - v0) U / (v0 + (1 - v0) U)
    unreached = lambda sc: (lambda share: v0 * share / ((1 - v0) * (1 - share)))(lumped.parts(sc)["susceptible"]["hbv"])
    together = unreached(with_old) * unreached(with_other)
    assert close(lumped.parts(both)["susceptible"]["hbv"], (1 - v0) * together / (v0 + (1 - v0) * together), rtol=1e-9)
    assert np.all(together < unreached(with_old)) and np.all(together < unreached(with_other))


# ------------------------------------------------------------------------------------------------------------------
# On a population: named partners described by what they do (outside partners a year, a routine)
# ------------------------------------------------------------------------------------------------------------------

# someone who tests every three months and uses condoms with outside partners as people do, in each system (MSM: on PrEP,
# as the place's own routine is), the behaviour the system holds that is nearest them, and a couple's encounters
QUARTERLY = {"msm": Prevention(condoms="realistic", prep="oral_typical", testing_interval_days=91),
             "het": Prevention(condoms="realistic", testing_interval_days=91), "wsw": Prevention(condoms="realistic", testing_interval_days=91)}
NEAREST = {"msm": "quarterly", "het": "annual", "wsw": "annual"}
COUPLE = {"msm": "main", "het": "established", "wsw": "established"}


def described_pair(nw, system, side, own, routine, partners, *, together="long", encounters="ongoing", condoms="none", tell=False, you=None, **partner):
    """You (no outside partners unless `you` gives some) and one partner described by what they do: a routine and
    outside partners a year. No condoms between the two unless told otherwise. The name says everything in it."""
    said = (system, side, own, routine, partners, together, encounters, condoms, tell, sorted((you or {}).items()), sorted(partner.items(), key=str))
    theirs = Person("partner", routine, partners=partners, side=nw.net["systems"][system]["sides"][side]["partner_side"], **partner)
    return Scenario(f"described {said}", "A pair", system, (Person("you", own, side=side, **(you or {})), theirs),
                    (Partnership("you", "partner", encounters, condoms, together),), tell=tell)


def among_people_like(eq, k, side, behaviour, partners, figure):
    """(X, D) the population's figure for the unprotected people like a described person on `side`. `figure`: the
    side's (A, B, X, D) share of each type (its prevalence, or what its members can pass on unknowingly), read for
    one behaviour, between the two activity classes whose partner counts bracket `partners` new partners a year
    (the lowest class for someone with none), over the side's unprotected share."""
    of_class = figure[:, eq.st.behaviours[side].index(behaviour)]                                   # (A, X, D)
    among = of_class[0] if partners == 0 else (eq.st.class_weights(side, partners)[:, None, :] * of_class).sum(0)
    return np.clip(among / np.maximum(1 - eq.immune[k][side], 1e-12), 0, 1)


def under_tests(nw, eq, k, side, days, asked=None, fails=True):
    """((X, D) years a curable infection lasts at each site of someone on `side` whose tests, every `days`, look at
    every site, (X, D) the chance that it ends in a diagnosis): `Network.duration_years` and `Network.detection`.
    Trichomoniasis is on the routine panel of a share of people only; the rest, and anyone with no routine tests,
    are tested for it when they ask: every `asked` days, or never."""
    at = lambda every: np.stack([[course(k, eq.system, side, x, "2026", every) for x in eq.comps[k][side]] for course in (nw.duration_years, nw.detection)])
    panel = nw.model.test_share(k, "2026", nw.host(eq.system, side))
    dur, det = at(days) if panel is None else at(asked) if days is None else panel * at(days) + (1 - panel) * at(asked)
    return with_failure(nw, k, eq.system, side, dur, det, fails)


def test_a_described_persons_prior_is_chosen_per_infection_and_a_stated_past_of_zero_is_used(nw, lumped):
    """What a described person carries is the population's figure for people like them (`_partner_state`), with no
    formula added: one behaviour the side holds, between the activity classes that bracket a partner count.

    The behaviour is chosen per infection. An HIV prior is first of all about PrEP, taken or not, whichever kind;
    then the testing interval counts, by its distance in logs, and no testing is like no testing only; then
    doxyPEP. So among MSM a man who tests every three months without PrEP carries HIV as the yearly testers do and
    everything else as the quarterly testers do; a man on PrEP who never tests, HIV as the quarterly testers and
    the rest as the untested; tests every 200 days are nearer a year than three months; and with doxyPEP he is the
    quarterly testers who take it, while with doxyPEP, PrEP and tests once a year he is the yearly testers, who take
    neither (the interval counts before doxyPEP), but for HIV. A heterosexual partner who tests every three months
    carries what the yearly testers carry: the side holds no quarterly testers.

    The partner count is the one until they joined: a stated past of none puts all the weight on the lowest class,
    whatever they do now, and an unstated past is their present. What they still catch is at the present count: the
    rate from outside times the share of people like them now who do not carry it. One partner every two years, now
    or until they joined, is between the two lowest classes, not in the lowest, and catches at half the rate of one
    a year. A negative test some days ago is read as the population model reads it."""
    eq, het = nw.solve("msm", "2026"), nw.solve("het", "2026")
    assert eq.st.behaviours["men"] == ["unscreened", "annual", "quarterly", "quarterly_doxy"] and het.st.behaviours["men"] == ["unscreened", "annual"]
    # what the people like someone on `side` can pass on unknowingly: `_partner_state` is asked from the other side
    carried = lambda eq, k, side, b, partners, days=None: among_people_like(eq, k, side, b, partners, eq._partner_state(k, eq.st.partner[side], days, True))
    cases = [(Prevention(condoms="realistic", testing_interval_days=91), {"hiv": "annual"}, "quarterly"),
             (Prevention(condoms="realistic", prep="oral_typical"), {"hiv": "quarterly"}, "unscreened"),
             (Prevention(prep="lenacapavir"), {"hiv": "quarterly"}, "unscreened"),
             (Prevention(testing_interval_days=200), {}, "annual"),
             (Prevention(prep="oral_high_adherence", doxypep=True, testing_interval_days=91), {}, "quarterly_doxy"),
             (Prevention(prep="oral_typical", testing_interval_days=91), {}, "quarterly"),
             # the interval counts before doxyPEP: on PrEP and doxyPEP with yearly tests, the yearly testers but for HIV
             (Prevention(prep="oral_typical", doxypep=True, testing_interval_days=365), {"hiv": "quarterly_doxy"}, "annual"),
             (Prevention(), {}, "unscreened")]
    for pieces, by_infection, otherwise in cases:
        seeds = lumped.parts(described_pair(nw, "msm", "men", "quarterly", pieces, 5, together="new"))["seeds"]
        for k in eq.pathogens:
            behaviour = by_infection.get(k, otherwise)
            want = carried(eq, k, "men", behaviour, 5)
            assert [(seed["member"], seed["site"]) for seed in seeds[k]] == [("partner", site) for site in eq.comps[k]["men"]]
            assert all(np.array_equal(seed["stock"], want[y]) for y, seed in enumerate(seeds[k])), (pieces, k)
            if k in ("chlamydia", "hiv"):           # being one behaviour's figure is a statement: the others' differ
                others = [b for b in eq.st.behaviours["men"] if b != behaviour and not (k == "hiv" and {b, behaviour} == {"quarterly", "quarterly_doxy"})]
                assert all(not close(carried(eq, k, "men", b, 5), want, rtol=1e-3) for b in others), (pieces, k)

    quarterly = QUARTERLY["het"]
    for pieces, behaviour in ((quarterly, "annual"), (Prevention(condoms="realistic"), "unscreened")):
        seeds = lumped.parts(described_pair(nw, "het", "women", "unscreened", pieces, 5, together="new"))["seeds"]
        for k in het.pathogens:
            want = carried(het, k, "men", behaviour, 5)
            assert all(np.array_equal(seed["stock"], want[y]) for y, seed in enumerate(seeds[k])), (pieces, k)
    assert not close(carried(het, "chlamydia", "men", "annual", 5), carried(het, "chlamydia", "men", "unscreened", 5), rtol=1e-3)

    # outside partners a year now, until they joined as stated, and the count the prior is then read at
    for partners, before, past, days in ((5, 0, 0, None), (5, None, 5, None), (5, 2, 2, None), (0, 5, 5, None), (0, None, 0, None), (5, 0, 0, 30), (5, None, 5, 30),
                                         (0.5, None, 0.5, None), (5, 0.5, 0.5, None)):
        tested = {} if days is None else {"status": Status(tested_days_ago=days)}
        seeds = lumped.parts(described_pair(nw, "het", "women", "unscreened", quarterly, partners, together="new", partners_before=before, **tested))["seeds"]
        for k in het.pathogens:
            want = carried(het, k, "men", "annual", past, days)
            free = np.maximum(1 - among_people_like(het, k, "men", "annual", partners, het.prev[k]["men"]), 0.0)
            lam = lumped.outside(k, "het", "men", partners, strategy_name(quarterly), in_group=True, profile="insertive_vaginal")["lam"]
            for y, seed in enumerate(seeds[k]):
                assert np.array_equal(seed["stock"], want[y]) and np.array_equal(seed["flow"], lam[y] * free[y]), (k, partners, before, days)
                assert seed["flow"].any() == (partners > 0)
    lowest, at_five = (carried(het, "chlamydia", "men", "annual", N) for N in (0, 5))
    assert np.array_equal(lowest, het._partner_state("chlamydia", "women")[0, 1]) and np.all(lowest < at_five)
    assert np.all(carried(het, "chlamydia", "men", "annual", 5, 30) < at_five)
    # one partner every two years is above the lowest class's count in every draw, so the weights and the rate both say so
    half = lambda k: lumped.outside(k, "het", "men", 0.5, strategy_name(quarterly), in_group=True, profile="insertive_vaginal")["lam"]
    one = lambda k: lumped.outside(k, "het", "men", 1, strategy_name(quarterly), in_group=True, profile="insertive_vaginal")["lam"]
    assert np.all(het.st.class_weights("men", 0.5)[0] < 1) and not close(carried(het, "chlamydia", "men", "annual", 0.5), lowest, rtol=1e-3)
    assert close(half("chlamydia"), 0.5 * one("chlamydia"), rtol=1e-12) and np.all(one("chlamydia") > 0)


@places
def test_a_described_established_open_pair_is_flow_times_x_over_one_plus_x_from_the_persons_own_durations(nw, lumped, profile, pool, system, side, own):
    """A partner of ten years described by what they do (two outside partners a year, condoms with them as people use
    them, tests every three months), for every curable infection: each infection they catch at a site reaches you
    with chance x / (1 + x), x the hazard across the partnership times the years it lasts there, and they catch
    them at the rate of someone in a group with two outside partners (`outside`), times the share of people like
    them who do not carry it: the nearest behaviour the system holds, at their partner count. The hazard is the
    couple's encounters a year times one encounter without a condom, with your own protection. The years are the
    described person's own: `Network.duration_years` at their interval, at every site; for trichomoniasis the
    panel's share of people at that interval and the rest untested (the strategy model's rule), unless the person
    asks for the test, and someone with no routine tests who asks is tested for it as often as they ask.

    The arrays the joint chain takes are theirs too: what they catch, summed over sites; the rate at which their
    infection ends and the part that is a diagnosis, each site counted by where an infection sits in them; and the
    hazards between the two, into them with their own protection. A new partner of the same description also
    brings what people like them carry on the day. An MSM man who also keeps casual partners, unnamed, catches
    more, and one with an act profile of his own catches what those acts give him. With swabs for the usual share
    of people only, among MSM an infection of the rectum or throat lasts as it does in the population's quarterly
    testers, so more of chlamydia and gonorrhea reaches you and syphilis is as it was; elsewhere every test looks
    everywhere and nothing changes."""
    eq = nw.solve(system, "2026")
    s2 = eq.st.partner[side]
    theirs, pieces, kind = nw.side_cfg(system, s2), QUARTERLY[system], COUPLE[system]
    curable = [k for k in eq.pathogens if k in CURABLE]
    a_year = nw.g(f"{kind}_partnership_encounters_per_year", population=nw.side_cfg(system, side)["population"])
    pair = lambda routine, **more: described_pair(nw, system, side, own, routine, 2, encounters=kind, **more)

    def reading(k, routine, like, years, **outside):
        """What the pair's reach reading is made of, written out: (the group's hazard (D,), the partner's new infections
        a year (J, D), x / (1 + x) (J, D), the hazard into you (J, D), their rate from outside (J, D))."""
        lam = lumped.outside(k, system, s2, 2, strategy_name(routine), in_group=True, profile=theirs["profile"], **outside)["lam"]
        flow = lam * np.maximum(1 - among_people_like(eq, k, s2, like, 2, eq.prev[k][s2]), 0.0)
        h = -nw.log_escape(k, system, side, "2026", eq._recipient(own), 0.0, encounters=1, any_site=True)[0] * a_year
        reach = h * years / (1 + h * years)
        return (flow * reach).sum(0), flow, reach, h, lam

    sc = pair(pieces)
    risk, parts = lumped.risk(sc), lumped.parts(sc)
    for k in curable:
        years, found = under_tests(nw, eq, k, s2, 91)
        assert close(years, years_of_a_strategy(nw, eq, k, s2, theirs["partner_pool"], strategy_name(pieces)), rtol=1e-12), k
        want, flow, reach, h, lam = reading(k, pieces, NEAREST[system], years)
        assert close(parts["group"][k], want, rtol=1e-9) and close(risk[k], -np.expm1(-want), rtol=1e-9) and want.any() and not parts["new"][k].any(), k
        assert [(seed["member"], seed["site"]) for seed in parts["seeds"][k]] == [("partner", site) for site in eq.comps[k][s2]]
        for y, seed in enumerate(parts["seeds"][k]):
            assert np.array_equal(seed["flow"], flow[y]) and not seed["stock"].any() and close(seed["reach"], reach[y], rtol=1e-12), (k, y)

        rates = lumped.group_rates(sc, k)
        sits = sites_of_a_strategy(nw, eq, k, s2, theirs["partner_pool"], strategy_name(pieces), theirs["profile"])                   # (J, D)
        # into the partner, by your site: one encounter without a condom for someone with their protection and their acts
        back = -nw.log_escape(k, system, s2, "2026", strategy_name(pieces), 0.0, encounters=1, any_site=True, profile=theirs["profile"])[0] * a_year
        assert np.array_equal(rates.inflow[1], lam.sum(0)) and not rates.inflow[0].any() and not rates.prior.any(), k
        assert close(rates.rho[1], (sits / years).sum(0), rtol=1e-10) and close(rates.delta[1], (sits * found / years).sum(0), rtol=1e-10), k
        assert close(rates.eta[0, 1], (sits * h).sum(0), rtol=1e-10) and close(rates.eta[1, 0], (sites_of_a_behaviour(nw, eq, k, side, own) * back).sum(0), rtol=1e-10), k
        assert all(close(seed.rho, 1 / years[y], rtol=1e-12) and close(seed.delta, found[y] / years[y], rtol=1e-12) for y, seed in enumerate(rates.seeds)), k

        new = pair(pieces, together="new")
        brought = among_people_like(eq, k, s2, NEAREST[system], 2, eq._partner_state(k, side))
        assert close(lumped.parts(new)["group"][k], want - np.log1p(-brought * reach).sum(0), rtol=1e-9) and np.all(brought > 0), k
        assert np.array_equal(lumped.group_rates(new, k).prior[1], 1 - np.prod(1 - brought, axis=0)), k

    if "trichomoniasis" in curable:
        k, panel = "trichomoniasis", nw.model.test_share("trichomoniasis", "2026", nw.host(system, s2))
        at = lambda days: nw.duration_years(k, system, s2, "any", "2026", days)[None]
        assert eq.comps[k][s2] == ["any"] and np.all(panel > 0) and np.all(panel < 1)
        assert close(under_tests(nw, eq, k, s2, 91, fails=False)[0], panel * at(91) + (1 - panel) * at(None), rtol=1e-12)
        asks, only_asks = replace(pieces, trich_test_interval_days=91), Prevention(condoms="realistic", trich_test_interval_days=91)
        asked = lambda days: with_failure(nw, k, system, s2, at(days), nw.detection(k, system, s2, "any", "2026", days)[None])[0]
        for routine, like, years in ((asks, NEAREST[system], asked(91)), (only_asks, "unscreened", asked(91))):
            got = lumped.parts(pair(routine))["group"][k]              # the run registers the routine's pieces as a strategy when it takes the scenario in
            want = reading(k, routine, like, years)[0]
            assert close(got, want, rtol=1e-9) and want.any(), routine
        assert np.all(lumped.parts(pair(asks))["group"][k] < parts["group"][k])

    usual = lumped.parts(pair(replace(pieces, swabs="usual")))["group"]
    if system == "msm":
        casual = lumped.parts(pair(pieces, ongoing="casual"))
        for k in curable:
            years = course_of_a_behaviour(nw, eq, k, s2, "quarterly")[0]
            assert close(usual[k], reading(k, replace(pieces, swabs="usual"), "quarterly", years)[0], rtol=1e-9), k
            assert np.array_equal(usual[k], parts["group"][k]) if k == "syphilis" else np.all(usual[k] > parts["group"][k]), k
            want, flow, *_ = reading(k, pieces, "quarterly", under_tests(nw, eq, k, s2, 91)[0], ongoing="casual")
            assert close(casual["group"][k], want, rtol=1e-9) and all(np.array_equal(seed["flow"], flow[y]) for y, seed in enumerate(casual["seeds"][k])), k
            assert np.all(casual["group"][k] > parts["group"][k]), k
        # each with their own acts: the partner receptive, and you insertive, on the 2026 biomedical ideal
        roles = Scenario("described msm, one receptive and one insertive", "A pair", "msm",
                         (Person("you", BIO, profile="insertive_anal"), Person("partner", pieces, partners=2, profile="receptive_anal")),
                         (Partnership("you", "partner", kind, "none", "long"),), tell=False)
        apart = lumped.parts(roles)["group"]
        for k in curable:
            lam = lumped.outside(k, "msm", "men", 2, strategy_name(pieces), in_group=True, profile="receptive_anal")["lam"]
            flow = lam * np.maximum(1 - among_people_like(eq, k, "men", "quarterly", 2, eq.prev[k]["men"]), 0.0)
            h = -nw.log_escape(k, "msm", "men", "2026", BIO, 0.0, encounters=1, any_site=True, profile="insertive_anal")[0] * a_year
            x = h * under_tests(nw, eq, k, "men", 91)[0]
            assert close(apart[k], (flow * x / (1 + x)).sum(0), rtol=1e-9) and not close(apart[k], parts["group"][k], rtol=1e-2), k
    else:
        assert all(np.array_equal(usual[k], parts["group"][k]) for k in curable)


def same_rates(a, b):
    """Whether two `GroupRates` hold the same arrays, seed by seed."""
    whole = all(np.array_equal(getattr(a, name), getattr(b, name), equal_nan=True) for name in ("eta", "rho", "delta", "age", "inflow", "prior"))
    seeds = [x.member == y.member and x.site == y.site and x.entered == y.entered and
             all(np.array_equal(getattr(x, name), getattr(y, name)) for name in ("h", "rho", "delta", "stock", "flow")) for x, y in zip(a.seeds, b.seeds)]
    return a.n == b.n and a.tell == b.tell and whole and len(a.seeds) == len(b.seeds) and all(seeds)


@places
def test_a_described_partner_whose_description_spells_out_a_population_type_gives_that_types_pair(nw, run, unremoved, profile, pool, system, side, own):
    """A partner described by a network behaviour as the routine, no outside partners now, and a past below the lowest
    activity class's partner count (none) or above the highest's is a member of that class with that behaviour and
    no outside partners. The arrays handed to the engine are the type's, for every infection, and so is every
    figure of an infection without a vaccine, bit for bit: new, new and tested negative on the day, or of ten
    years; with outside partners of your own. (With outside partners now, a class's partner count differs from draw
    to draw, so one description is a type in one draw only: the next test.)

    One thing differs, for hepatitis B and vaccine-type HPV. The chance that a described person is protected is
    their own vaccination: for a behaviour, a 25-year-old's of 2026; for pieces, what they state. A type's is the
    population's protected share over its birth cohorts. What an unprotected one carries is the population's
    figure over the population's unprotected share either way. So in a new pair with nothing ending, and no
    outside partners of yours, your risk is the chance that you are not protected, times the chance that they are
    not, times the chance that what an unprotected one carries reaches you within the year."""
    eq = nw.solve(system, "2026")
    st, s2 = eq.st, eq.st.partner[side]
    vaccine = ("hbv", "hpv9v")
    assert np.all(st.partners[s2][-1] < 1e4) and all(np.all(eq.immune[k][s2] > 0) for k in vaccine)
    for cls, past in ((st.classes[0], 0), (st.classes[-1], 1e4)):
        for b in st.behaviours[s2]:
            for together, days in (("new", None), ("new", 0), ("long", None)):
                more = {"together": together, "you": {"partners": 2}, **({} if days is None else {"status": Status(tested_days_ago=days)})}
                person = described_pair(nw, system, side, own, b, 0, encounters="ongoing", condoms="routine", partners_before=past, **more)
                member = typed_pair(nw, system, side, own, cls, b, partners=0, **more)
                got, want = run.risk(person), run.risk(member)
                for k in eq.pathogens:
                    assert same_rates(run.group_rates(person, k), run.group_rates(member, k)), (k, cls, b, together, days)
                    if k not in vaccine:
                        keys = [key for key in want if key == k or key.endswith(f"_{k}")]
                        assert len(keys) >= 4 and all(np.array_equal(got[key], want[key]) for key in keys), (k, cls, b, together, days)
                assert np.all(got["hsv2"] > 0)

    stated = {"vaccinated": Prevention(vaccines=("hbv", "hpv")), "cohort": Prevention(), "not vaccinated": Prevention(vaccines=())}
    for k in vaccine:
        v0, lowest = nw.immune_share(k, system, side, "2026", f"net_{own}"), lambda b: among_people_like(eq, k, s2, b, 0, eq._partner_state(k, side))
        within_a_year = lambda carried, h: 1 - np.prod(1 - carried * -np.expm1(-h), axis=0)             # (J, D) -> (D,)
        chances = {}
        for b2, b in enumerate(st.behaviours[s2]):
            reaches = within_a_year(lowest(b), eq._encounter_hazard(k, side, own)[b2])
            person = described_pair(nw, system, side, own, b, 0, together="new", encounters="ongoing", condoms="routine", partners_before=0)
            member = typed_pair(nw, system, side, own, st.classes[0], b, together="new", partners=0)
            cohort = nw.immune_share(k, system, s2, "2026", f"net_{b}")
            assert close(unremoved.risk(person)[k], (1 - v0) * (1 - cohort) * reaches, rtol=1e-7, atol=1e-14), (k, b)
            assert close(unremoved.risk(member)[k], (1 - v0) * (1 - eq.immune[k][s2]) * reaches, rtol=1e-7, atol=1e-14), (k, b)
            assert not close(cohort, eq.immune[k][s2], rtol=1e-2)
        h = -nw.log_escape(k, system, side, "2026", eq._recipient(own), 0.0, encounters=1, any_site=True)[0] * 40.0
        for name, pieces in stated.items():
            sc = described_pair(nw, system, side, own, pieces, 0, together="new", encounters=40.0, partners_before=0)
            got = unremoved.risk(sc)[k]
            chances[name] = nw.immune_share(k, system, s2, "2026", strategy_name(pieces))
            assert close(got, (1 - v0) * (1 - chances[name]) * within_a_year(lowest("unscreened"), h), rtol=1e-7, atol=1e-14), (k, name)
        assert not chances["not vaccinated"].any() and np.all(chances["cohort"] > 0) and np.all(chances["vaccinated"] > chances["cohort"]), k


@places
def test_a_described_partner_with_a_classes_own_partner_count_in_one_draw_is_that_type_in_that_draw(nw, profile, pool, system, side, own):
    """A partner described by a network behaviour and the number of outside partners a class has in one draw is, in
    that draw, a member of that class with that behaviour who keeps its outside partners: what they carry and the
    share of them who carry it are the type's exactly, and for the curable infections and HPV so is what they catch
    from outside, and with it the group's hazard on you and your chance of being infected within the year. Checked
    with no encounter budget for a couple and the population's own rule below one partner a year, the two places
    where a described person is deliberately not the type; and not for HSV-2, HIV and hepatitis B, where the
    population's types are also infected by partners who know they carry it and a described person asks."""
    eq, free = nw.solve(system, "2026"), ScenarioRun(nw, couple_budget=None, below_one="power")
    st, s2 = eq.st, eq.st.partner[side]
    same_catch = [k for k in eq.pathogens if k in CURABLE or k in ("hpv9v", "hpv_other")]
    no_vaccine = [k for k in same_catch if k != "hpv9v"]
    for i, a in enumerate((0, 1, len(st.classes) - 2)):
        for j, b in enumerate(st.behaviours[s2]):
            member = typed_pair(nw, system, side, own, st.classes[a], b, together="new")
            want, type_parts = free.risk(member), free.parts(member)
            for d in ((0, nw.D - 1)[(i + j) % 2],):                                # the first draw and the last, in turn
                count = float(st.partners[s2][a][d])
                person = described_pair(nw, system, side, own, b, count, together="new", encounters="ongoing", condoms="routine")
                got, parts = free.risk(person), free.parts(person)
                for k in eq.pathogens:
                    theirs, mine = free.group_rates(member, k), free.group_rates(person, k)
                    assert np.array_equal(mine.prior[1, d], theirs.prior[1, d]) and theirs.prior[1, d] > 0, (k, a, b, d)
                    for x, y in zip(parts["seeds"][k], type_parts["seeds"][k]):
                        assert x["stock"][d] == y["stock"][d], (k, a, b, d)
                        if k in same_catch:
                            assert close(x["flow"][d], y["flow"][d], rtol=1e-7, atol=1e-300), (k, a, b, d)
                    if k in same_catch:
                        assert close(mine.inflow[1, d], theirs.inflow[1, d], rtol=1e-7, atol=1e-300) and (theirs.inflow[1, d] > 0) == (count > 0), (k, a, b, d)
                    if k in no_vaccine:
                        assert close(parts["group"][k][d], type_parts["group"][k][d], rtol=1e-7) and close(got[f"fp_{k}"][d], want[f"fp_{k}"][d], rtol=1e-7), (k, a, b, d)
                # a count is one class's in one draw only: elsewhere the same description is between two classes
                assert not close(parts["group"]["chlamydia"], type_parts["group"]["chlamydia"], rtol=1e-3)


@places
def test_a_described_partner_of_ten_years_is_replayed_from_what_people_like_them_carry_and_their_own_rates(nw, lumped, profile, pool, system, side, own):
    """A partner of ten years described by what they do (two outside partners a year, tests every three months, no
    PrEP), for the lasting infections without a vaccine. What they carry today is the population's figure for
    people like them at their partner count: among MSM the yearly testers' for HIV and the quarterly testers' for
    the rest. What they catch is `outside`'s rate times the share of people like them who do not carry it. With
    their past not stated it is taken to be like their present: what they carried on entering is the stock from
    which that inflow, less removal, brings them to today's figure (floored at nothing, never above it), and the
    seed says what the dynamics then make them carry: today's figure for herpes, which is inside the bounds in every
    draw, and less than today's figure where the entry was held at it, as it is for HIV, whose tests remove more
    than they catch. With their past stated (five partners a year until they
    joined) the figure at that count is what they carried on entering, unchanged, as it is with `backdate=False`,
    and what they carry today is what is left of it plus what they caught since.
    Your risk this year is the pair's closed form given that you have not been reached so far. HIV is found, for good, at
    the rate of their own tests, every 91 days, whichever behaviour stands for what they carry; nobody among the people like
    them had it and knew when they joined, because a named partner who has not said that they have HIV does not have it
    knowingly (28 December 2026).

    The steady reading has no figure for someone who is not a population type: the lasting infections are nan
    there, the curable ones are as they are, and there are no rates to hand out. So it is with the described
    partner beside a population type, whichever is named first; the type alone has a figure."""
    eq = nw.solve(system, "2026")
    s2, T = eq.st.partner[side], 10.0
    theirs, pieces = nw.side_cfg(system, s2), Prevention(condoms="realistic", testing_interval_days=91)
    like = lambda k: ("annual" if k == "hiv" else "quarterly") if system == "msm" else "annual"
    ends = {"hsv2": np.zeros(nw.D), "hpv_other": 1 / nw.g("prevalent_years_per_infection", "hpv_other", "2026"),
            "hiv": 1 / (91 / 730.0 + nw.g("hiv_test_window_days", "hiv") / 365.0)}
    flat, groups, entered_as_today = ScenarioRun(nw, backdate=False, joint="lumped", start="long_run"), {}, {}
    for before in (None, 5):
        sc = described_pair(nw, system, side, own, pieces, 2, encounters=40.0, partners_before=before)
        parts = lumped.parts(sc)
        for k, mu in ends.items():
            lam = lumped.outside(k, system, s2, 2, strategy_name(pieces), in_group=True, profile=theirs["profile"])["lam"]
            f = lam * np.maximum(1 - among_people_like(eq, k, s2, like(k), 2, eq.prev[k][s2]), 0.0)
            p = among_people_like(eq, k, s2, like(k), 2 if before is None else before, eq._partner_state(k, side))
            h = -nw.log_escape(k, system, side, "2026", eq._recipient(own), 0.0, encounters=1, any_site=True)[0] * 40.0
            grow = np.where(mu > 0, np.expm1(mu * T) / np.where(mu > 0, mu, 1.0), T)
            unclipped = p - (f - mu * p) * grow
            entry = np.clip(unclipped, 0.0, p) if before is None else p
            (S0, A0), (S1, A1) = reached_by(h, mu, T), reached_by(h, mu, T + 1)
            closed = lambda stock: (np.log1p(-stock * S0) - np.log1p(-stock * S1) + f * (A1 - A0)).sum(0)
            if k == "hiv":
                # nobody in a named group has HIV without having said so (28 December 2026): the share who know is taken to be people who know themselves to be uninfected
                knew = np.zeros_like(p)
                closed = lambda stock: hiv_from_a_partner(h[0], mu, lam[0], stock[0], knew[0], T)
            assert close(parts["group"][k], closed(entry), rtol=1e-9, atol=1e-13) and np.all(f > 0) and np.all(p > 0), (k, before)
            assert close(flat.parts(sc)["group"][k], closed(p), rtol=1e-9, atol=1e-13), (k, before)
            for y, seed in enumerate(parts["seeds"][k]):
                assert np.array_equal(seed["stock"], p[y]) and np.array_equal(seed["flow"], f[y]), (k, before, y)
                since = np.where(mu > 0, -np.expm1(-mu * T) / np.where(mu > 0, mu, 1.0), T)         # years' worth of inflow still there
                assert close(seed["entry"], entry[y], rtol=1e-12, atol=1e-300), (k, before, y)
                assert close(seed["carried"], entry[y] * np.exp(-mu * T) + f[y] * since, rtol=1e-9), (k, before, y)
                if before is None:
                    inside, capped = (unclipped[y] > 0) & (unclipped[y] < p[y]), unclipped[y] > p[y]
                    assert close(seed["carried"][inside], p[y][inside], rtol=1e-9) and np.all(seed["carried"][unclipped[y] < 0] > p[y][unclipped[y] < 0])
                    # never raised above today's figure: what they catch is then less than what is removed, and they carry less
                    assert np.all(seed["carried"][capped] < p[y][capped]) and (capped.any() if k == "hiv" else inside.all() if k == "hsv2" else True), (k, y)
            groups[k, before], entered_as_today[k, before] = parts["group"][k], flat.parts(sc)["group"][k]
    # herpes never ends, so what the partner carried ten years ago still counts: the stated past and the back-dating both show
    assert not close(groups["hsv2", None], groups["hsv2", 5], rtol=1e-3) and np.array_equal(groups["hsv2", 5], entered_as_today["hsv2", 5])
    assert np.all(groups["hsv2", None] <= entered_as_today["hsv2", None] * (1 + 1e-9)) and not close(groups["hsv2", None], entered_as_today["hsv2", None], rtol=1e-3)

    steady, sc = ScenarioRun(nw, lasting="steady", joint="lumped", start="long_run"), described_pair(nw, system, side, own, pieces, 2, encounters=40.0, partners_before=None)
    got, usual = steady.risk(sc), lumped.risk(sc)
    for k in eq.pathogens:
        if k in CURABLE:
            assert all(np.array_equal(got[key], usual[key]) for key in (k, f"fp_{k}", f"per_year_{k}", f"days_infected_{k}")) and got[k].any(), k
        else:
            assert np.isnan(got[k]).all() and np.isnan(got[f"fp_{k}"]).all() and np.isnan(got[f"infections_{k}"]).all(), k
    with pytest.raises(ValueError, match="lasting='steady' has no rates for hsv2, with person partner, who is not described as a population type"):
        steady.group_rates(sc, "hsv2")
    assert steady.group_rates(sc, next(k for k in eq.pathogens if k in CURABLE)).n == 2
    a = typed(nw, system, side, eq.st.classes[1], eq.st.behaviours[s2][0], name="a")
    you, partner, since = sc.people[0], sc.people[1], (Partnership("you", "a", 40.0, "none", "long"), sc.partnerships[0])
    alone = Scenario(f"steady, a type alone {system} {side}", "A pair", system, (you, a), since[:1], tell=False)
    assert np.all(steady.risk(alone)["hsv2"] > 0)
    for people, joined in (((you, a, partner), since), ((you, partner, a), since[::-1])):
        both = Scenario(f"steady, a type and a described partner {system} {side} {[q.name for q in people]}", "A star", system, people, joined, tell=False)
        assert np.isnan(steady.risk(both)["hsv2"]).all() and steady.risk(both)["chlamydia"].any()
        with pytest.raises(ValueError, match="with person partner, who is not described as a population type"):
            steady.group_rates(both, "hsv2")


# ------------------------------------------------------------------------------------------------------------------
# On a population: groups of three to six, the curable infections
# ------------------------------------------------------------------------------------------------------------------

def line_from_the_far_end(seed, into_a, into_you, a_to_b, b_to_a, a, b, tell):
    """You - a - b, with one infection at one of b's sites and nothing more arriving: the five states written out (that
    infection alone; with a infected too; a alone; b alone, infected again as one state; a and b), each rate (D,).
    `seed`, `a`, `b`: (rate at which it ends, the part of that which is a diagnosis) of the infection at b's site and
    of a and b as one state each; `into_a` from b's site, `b_to_a` from b as one state. With `tell` a diagnosis ends
    everything. Returns the chance that it reaches you, the chance that it does from b as one state, and `carry`
    for you - a new and a - b old: the years a and b alone spend in each state times the chance from there."""
    S, SA, A, B, AB = range(5)
    moves = lambda ends: ends[0] - ends[1] if tell else ends[0]                 # it ends and nobody else is treated
    go = np.zeros((len(into_a), 5, 5))
    go[:, S, SA], go[:, SA, S], go[:, SA, A] = into_a, moves(a), moves(seed)
    go[:, A, AB], go[:, B, AB], go[:, AB, B], go[:, AB, A] = a_to_b, b_to_a, moves(a), moves(b)
    stay = np.stack([into_a + seed[0], a[0] + seed[0], a_to_b + a[0], b_to_a + b[0], a[0] + b[0]], axis=1)     # leaving, you apart
    hit = np.stack([0 * into_you, into_you, into_you, 0 * into_you, into_you], axis=1)
    apart = stay[:, :, None] * np.eye(5) - go
    x = np.linalg.solve(apart + hit[:, :, None] * np.eye(5), hit[..., None])[..., 0]
    years = np.linalg.solve(apart.swapaxes(1, 2), np.broadcast_to(np.eye(5)[S][:, None], (len(into_a), 5, 1)))[..., 0]
    return x[:, S], x[:, B], (years * x).sum(1)


@places
def test_a_line_of_three_is_the_chain_written_out_from_the_population_and_from_the_runs_own_rates(nw, lumped, profile, pool, system, side, own):
    """You - a - b: a tests every three months, takes doxyPEP and has nobody else, b never tests and has three outside
    partners a year. What reaches you of a curable infection is b's new infections at each site times the chance
    that one gets through a, from the five states written out in `line_from_the_far_end`, with notification and
    without. The rates in it are built here from the population: how long an infection lasts in each under their own
    tests and how often it ends in a diagnosis, where one caught inside the group sits, the hazard each way across
    each partnership with its own encounters and the recipient's own doxyPEP, b's rate from outside and the share of
    people like b who do not carry it. The arrays the run hands the engine give the same.

    Together for two years, that is all. Where you and a are new and a and b have been together ten years, what a and
    b hold between them on the day is added (`carry`), and nobody brings a stock. `group_lumped` takes b as one state
    from the start; `group_path` is the two chances of passing it on multiplied, with neither second chances nor
    `carry`, so without notification it is the lower."""
    eq = nw.solve(system, "2026")
    s2, kind = eq.st.partner[side], COUPLE[system]
    tests, never = replace(QUARTERLY[system], doxypep=True), replace(QUARTERLY[system], testing_interval_days=None)
    people = (Person("you", own, side=side), Person("a", tests, side=s2), Person("b", never, partners=3, side=side))
    you_a = nw.g(f"{kind}_partnership_encounters_per_year", population=nw.side_cfg(system, side)["population"])
    acts = {s: nw.side_cfg(system, s)["profile"] for s in (side, s2)}

    def hazard(k, s, strategy, encounters, **acts_of):
        """(sites of the partner, D) into someone on side s, by the partner's site: no condoms, their own protection."""
        return -nw.log_escape(k, system, s, "2026", strategy, 0.0, encounters=1, any_site=True, **acts_of)[0] * encounters

    for tell in (False, True):
        settled, begun = (Scenario(f"line of three {system} {side} {together} {tell}", "A line", system, people,
                                   (Partnership("you", "a", kind, "none", together), Partnership("a", "b", 40.0, "none", before)), tell=tell)
                          for together, before in (("years", "years"), ("new", "long")))
        risk, old, new = lumped.risk(settled), lumped.parts(settled), lumped.parts(begun)
        for k in (k for k in eq.pathogens if k in CURABLE):
            (years_a, found_a), (years_b, found_b) = under_tests(nw, eq, k, s2, 91), under_tests(nw, eq, k, side, None)
            sits_a, sits_b = (sites_of_a_strategy(nw, eq, k, s, nw.side_cfg(system, s)["partner_pool"], strategy_name(p), acts[s])
                              for s, p in ((s2, tests), (side, never)))
            a, b = (((sits / years).sum(0), (sits * found / years).sum(0)) for sits, years, found in ((sits_a, years_a, found_a), (sits_b, years_b, found_b)))
            into_you = (sits_a * hazard(k, side, eq._recipient(own), you_a)).sum(0)
            into_a = hazard(k, s2, strategy_name(tests), 40.0, profile=acts[s2])                                    # by b's site
            into_b = (sits_a * hazard(k, side, strategy_name(never), 40.0, profile=acts[side])).sum(0)
            lam = lumped.outside(k, system, side, 3, strategy_name(never), in_group=True, profile=acts[side])["lam"]
            flow = lam * np.maximum(1 - among_people_like(eq, k, side, "unscreened", 3, eq.prev[k][side]), 0.0)
            chain = [line_from_the_far_end((1 / years_b[y], found_b[y] / years_b[y]), into_a[y], into_you, into_b, (sits_b * into_a).sum(0), a, b, tell)
                     for y in range(len(flow))]
            reach, one_state, carry = (np.stack(x) for x in zip(*chain))

            assert flow.any() and np.all(reach > 0) and np.all(carry > 0), k
            assert close(old["group"][k], (flow * reach).sum(0), rtol=1e-9) and close(risk[k], -np.expm1(-(flow * reach).sum(0)), rtol=1e-9), (k, tell)
            assert close(new["group"][k], (flow * (reach + carry)).sum(0), rtol=1e-9), (k, tell)
            assert close(old["group_lumped"][k], (flow * one_state).sum(0), rtol=1e-9) and close(new["group_lumped"][k], (flow * (one_state + carry)).sum(0), rtol=1e-9), k
            through = into_a / (into_a + 1 / years_b) * into_you / (into_you + a[0])
            for parts in (old, new):
                assert close(parts["group_path"][k], (flow * through).sum(0), rtol=1e-9), k
                from_a, from_b = ([seed for seed in parts["seeds"][k] if seed["member"] == name] for name in ("a", "b"))
                assert not any(seed["flow"].any() for seed in from_a) and not any(seed["stock"].any() for seed in from_a + from_b), k
                for y, seed in enumerate(from_b):
                    assert close(seed["flow"], flow[y], rtol=1e-12) and close(seed["reach"], reach[y], rtol=1e-9) and close(seed["path"], through[y], rtol=1e-9), (k, y)
                    assert close(seed["carry"], carry[y], rtol=1e-9) if parts is new else not seed["carry"].any(), (k, y)
            assert tell or np.all(old["group_path"][k] < old["group"][k]), k

            for sc, parts in ((settled, old), (begun, new)):
                r = lumped.group_rates(sc, k)
                assert r.n == 3 and r.tell is tell and np.isnan(r.age[0, 2]) and not r.eta[0, 2].any() and not r.eta[2, 0].any(), k
                got = 0.0
                for seed in (seed for seed in r.seeds if seed.member == 2):
                    one, _, held = line_from_the_far_end((seed.rho, seed.delta), seed.h[1], r.eta[0, 1], r.eta[2, 1], r.eta[1, 2],
                                                         (r.rho[1], r.delta[1]), (r.rho[2], r.delta[2]), tell)
                    got = got + seed.flow * (one + (held if sc is begun else 0.0))
                assert close(parts["group"][k], got, rtol=1e-9), (k, tell)


def groups_of_three_to_six(eq, side, own, most=None):
    """{(name, tell): Scenario}: a line of three together two years; a new partner who has a partner of ten years; you and a
    partner of ten years, a, who has another of ten years, x, and starts seeing someone new, n, who tests; and, with
    notification only, a long line of `most` people (six, the most a group can have, for a woman with men, and otherwise five: six
    take 2 s), in which you are new to the first of the others, together ten years."""
    system, s2, kind, tests = eq.system, eq.st.partner[side], COUPLE[eq.system], QUARTERLY[eq.system]
    never = replace(tests, testing_interval_days=None)
    you, a, b, x, n = (Person("you", own, side=side), Person("a", never, partners=2, side=s2), Person("b", never, side=s2),
                       Person("x", never, partners=2, side=side), Person("n", tests, partners=5, side=side))
    six = (you, *(Person(f"p{i}", tests, partners=1, side=s2 if i % 2 else side) for i in range(1, most or (6 if (system, side) == ("het", "women") else 5))))
    groups = {"line": ((you, b, x), (Partnership("you", "b", "ongoing", "none", "years"), Partnership("b", "x", "ongoing", "none", "years"))),
              "newpartner_has_partner": ((you, b, x), (Partnership("you", "b", "ongoing", "none", "new"), Partnership("b", "x", kind, "none", "long"))),
              "a starts seeing n": ((you, a, x, n), (Partnership("you", "a", kind, "none", "long"), Partnership("a", "x", 40.0, "none", "long"),
                                                     Partnership("a", "n", 40.0, "none", "new"))),
              "a long line": (six, tuple(Partnership(p.name, q.name, 40.0, "none", "long" if i else "new") for i, (p, q) in enumerate(zip(six, six[1:]))))}
    # the engine's own test has six people without notification
    return {(name, tell): Scenario(f"engine {name} {system} {side} {tell}", "A group", system, people, joined, tell=tell)
            for (name, (people, joined)), tell in itertools.product(groups.items(), (False, True)) if tell or name != "a long line"}


@places
def test_a_groups_headline_is_the_engines_reach_and_carry_on_the_runs_own_rates(nw, lumped, profile, pool, system, side, own):
    """What a named group adds of a curable infection, put together here from `engine.reach` and `engine.carry` on the
    arrays `group_rates` gives: each seed's flow times (reach + carry), and -log(1 - stock x reach) for what someone
    brought on the day. For a line of three together two years (no stock, no carry); for a new partner who has a
    partner of ten years (carry); for you and a partner of ten years, a, who has another partner of ten years, x,
    and starts seeing someone new, n, who tests: a and x have a flow and a carry, n a flow and a stock (there
    notification makes n's tests everyone's, and some of the carry is below zero); and for a line of six (five in two of
    the places), the most a group can have, in which you are new to the first of people who have been together ten years. The expected acquisitions count the
    stock as stock x reach; the lumped and the path figures are the same sums with `engine.reach_lumped` and with
    `engine.path_product`; and the seeds in `parts` hold what the sums are made of."""
    eq = nw.solve(system, "2026")
    for (name, tell), sc in groups_of_three_to_six(eq, side, own).items():
        people = sc.people
        parts, lowered = lumped.parts(sc), False
        for k in (k for k in eq.pathogens if k in CURABLE):
            rates = lumped.group_rates(sc, k)
            R, C, path, person = engine.reach(rates), engine.carry(rates), engine.path_product(rates), engine.reach_lumped(rates)
            flow, stock = np.stack([s.flow for s in rates.seeds]), np.stack([s.stock for s in rates.seeds])
            of = np.array([s.member for s in rates.seeds])
            assert np.all(R + C >= 0)                       # here no seed is held at zero (the next test has one that is)
            brought = -np.log1p(-stock * R).sum(0)
            assert close(parts["group"][k], (flow * R).sum(0) + (flow * C).sum(0) + brought, rtol=1e-12), (name, k, tell)
            assert close(parts["group_intro"][k], (flow * (R + C) + stock * R).sum(0), rtol=1e-12), (name, k, tell)
            assert close(parts["group_lumped"][k], (flow * (person[of] + C)).sum(0) - np.log1p(-rates.prior * person).sum(0), rtol=1e-12), (name, k, tell)
            assert close(parts["group_path"][k], (flow * path).sum(0) - np.log1p(-stock * path).sum(0), rtol=1e-12), (name, k, tell)
            assert close(lumped.risk(sc)[k], -np.expm1(-parts["group"][k]), rtol=1e-12) and np.all(parts["group"][k] > 0), (name, k, tell)
            assert [(s["member"], s["site"]) for s in parts["seeds"][k]] == [(people[s.member].name, s.site) for s in rates.seeds]
            for seed, *want in zip(parts["seeds"][k], R, C, path, flow, stock):
                assert all(np.array_equal(seed[what], value) for what, value in zip(("reach", "carry", "path", "flow", "stock"), want)), (name, k, tell)
            named = lambda member, figure: figure[of == [p.name for p in people].index(member)]
            if name == "line":
                assert not C.any() and not stock.any()
            elif name == "newpartner_has_partner":
                assert np.all(named("x", C) > 0) and not stock.any()
            elif name == "a long line":
                assert rates.n == (6 if side == "women" and system == "het" else 5) and np.all(C > 0) and not stock.any()
                # they are described alike, so what they catch from outside is alike by side, however far they are from you
                for member, like in (("p3", "p1"), ("p4", "p2"), *([("p5", "p1")] if rates.n == 6 else [])):
                    assert np.array_equal(named(member, flow), named(like, flow)) and named(member, flow).any(), (member, k)
            else:
                assert named("a", C).any() and named("x", C).any() and not named("n", C).any(), k
                assert named("n", stock).any() and not named("a", stock).any() and not named("x", stock).any(), k
                lowered |= bool(np.any(C < -1e-3))
                assert tell or np.all(C >= 0), k
        assert lowered == (tell and name == "a starts seeing n"), name


def test_a_seed_whose_carry_is_below_minus_its_reach_counts_for_nothing_and_never_against_you():
    """You - A and A - B together five years, A - C new, C diagnosed fast, with everyone notified: C gets everyone treated before
    B's infection reaches you, so B's carry (-0.39) is below minus B's reach (0.10). The infections B catches then
    count for nothing: the group's hazard is what C brought on the day and what C catches, and not less for B having
    outside partners. With C diagnosed at a tenth of that rate the carry is still below zero and lowers B's part.

    It is each seed that counts for nothing, not the person: with B infected at two sites, one where the sum is below
    zero (-0.20) and one where it is above (0.08), the second counts in full, though the two together are below zero.
    Reach and carry are those of the chain written out state by state."""
    def written_out(rates, seed):
        reach, at, _, x = dense_reach(rates, 0, seed)
        _, _, Q_old, x_old = dense_reach(rates, 0, seed, hazards_on=np.nan_to_num(rates.age) > 0)
        return reach, np.linalg.solve(-Q_old.T, np.eye(len(at))[at[(True, frozenset())]]) @ (x - x_old)

    for fast, held in ((19.0, True), (1.9, False)):
        base = make_group(4, {(0, 1): 2.0, (1, 2): 3.0, (1, 3): 40.0}, [1.0, 1.0, 1.0, fast + 1], ages={(0, 1): 5.0, (1, 2): 5.0},
                          delta=[0.0, 0.0, 0.0, fast], prior=[0.0, 0.0, 0.0, 0.2], tell=True, D=2)
        rates = seeded(base, person_seed(base, 2, flow=0.3), person_seed(base, 3, stock=0.2, flow=0.1))
        (reach_b, carry), reach_c = written_out(rates, rates.seeds[0]), dense_reach(rates, 0, rates.seeds[1])[0]
        assert carry < 0 and (reach_b + carry < 0) == held
        of_b = 0.0 if held else 0.3 * (reach_b + carry)
        got = ScenarioRun._reach_reading(rates, ScenarioRun._reach_tables(rates))
        assert close(got["first"], of_b + 0.1 * reach_c - np.log1p(-0.2 * reach_c), rtol=1e-10) and close(got["intro"], of_b + 0.3 * reach_c, rtol=1e-10)
        assert close(got["lumped"], got["first"], rtol=1e-10)                       # one compartment each: a person is their seed
        assert close(got["carry"][0], carry, rtol=1e-10) and close(got["reach"][0], reach_b, rtol=1e-10)      # reported as they are

    base = make_group(4, {(0, 1): 5.71, (1, 2): 0.71, (1, 3): 38.8}, [1.0, 1.0, 1.0, 21.1], ages={(0, 1): 5.0, (1, 2): 5.0},
                      delta=[0.0, 0.0, 0.0, 20.1], tell=True, D=2)
    rates = seeded(base, site_seed(base, 2, 1.07, 0.48, flow=0.3), site_seed(base, 2, 8.65, 8.47, flow=0.3))
    slow, quick = (sum(written_out(rates, seed)) for seed in rates.seeds)
    assert slow < -0.1 and quick > 0.05 and slow + quick < 0
    got = ScenarioRun._reach_reading(rates, ScenarioRun._reach_tables(rates))
    assert close(got["first"], 0.3 * quick, rtol=1e-10) and close(got["intro"], 0.3 * quick, rtol=1e-10)


@places
def test_a_closed_group_has_no_curable_risk_once_established_and_only_what_was_brought_when_new(nw, run, forever, profile, pool, system, side, own):
    """You, a and b, all without outside partners now and with five a year before, a and b partners of each other too
    where the system allows it (among heterosexual people b is a's other partner). Together for ever: no curable
    infection, by any measure (`start="long_run"`), and still a risk of herpes, which someone may have carried from before. New: only what
    a and b carried on the day, the population's figure for people like them at five partners a year, each site's
    times the chance that it reaches you through the group (the chain written out state by state). Together two years and followed
    from the day it began, there is some of what the three brought left: more than nothing by every measure, and less, in the median, than on the first day."""
    eq = nw.solve(system, "2026")
    s2, routine = eq.st.partner[side], QUARTERLY[system]
    people = (Person("you", own, side=side), Person("a", routine, partners_before=5, side=s2), Person("b", routine, partners_before=5, side=side))
    pairs = [("you", "a"), ("a", "b")] + ([("you", "b")] if s2 == side else [])
    closed, new = (Scenario(f"closed group {system} {side} {together}", "A closed group", system, people,
                            tuple(Partnership(p, q, "ongoing", "none", together) for p, q in pairs), tell=False) for together in ("years", "new"))
    risk, parts, met = forever.risk(closed), forever.parts(closed), run.risk(closed)
    for k in (k for k in eq.pathogens if k in CURABLE):
        assert not any(risk[key].any() for key in (k, f"infections_{k}", f"fp_{k}", f"per_year_{k}", f"days_infected_{k}")), k
        assert not any(parts[what][k].any() for what in ("group", "group_intro", "group_lumped", "group_path")), k
        assert all(np.all(met[key] > 0) for key in (k, f"infections_{k}", f"fp_{k}", f"per_year_{k}", f"days_infected_{k}")), k
        assert np.median(met[k] / run.risk(new)[k]) < 0.9 and np.array_equal(run.parts(closed)["group"][k], -np.log1p(-run.parts(closed)["left_over"][k])), k
        rates, got = run.group_rates(new, k), run.parts(new)
        assert not any(seed["flow"].any() or seed["carry"].any() for seed in got["seeds"][k]), k
        stock = np.concatenate([among_people_like(eq, k, s, NEAREST[system], 5, eq._partner_state(k, eq.st.partner[s])) for s in (s2, side)])
        assert len(stock) == len(rates.seeds) and all(np.array_equal(seed["stock"], stock[y]) for y, seed in enumerate(got["seeds"][k])), k
        for d in (0, nw.D - 1):
            reach = np.array([dense_reach(rates, d, seed)[0] for seed in rates.seeds])
            assert close(got["group"][k][d], -np.log1p(-stock[:, d] * reach).sum(), rtol=1e-9) and got["group"][k][d] > 0, (k, d)
            assert np.all(reach > 0) and close(got["group_intro"][k][d], stock[:, d] @ reach, rtol=1e-9), (k, d)
    assert not risk["curable"].any() and not risk["per_year"].any() and np.all(risk["hsv2"] > 0)


@places
def test_a_partnership_across_which_nothing_passes_changes_nothing(nw, run, forever, profile, pool, system, side, own):
    """You with two partners, a and b, who are also each other's, two years all of it. With one encounter between a and b
    in a billion years that partnership joins nobody to you, and every result is that of the two without it, for
    every infection, with notification and without. With 100 encounters a year it is not. Among heterosexual people three
    cannot all be partners: there b is a's other partner and not yours, and without that partnership b is not in the
    group, so the results are those of you and a. One thing still crosses it when people notify: a diagnosis of anyone
    in the group gets everyone treated, b's own infections included. The headline does not see that (it follows one
    infection at a time, and none of b's comes near you), but the joint chain of a curable infection does: you are
    infected on fewer days, and less often within the year. That is for the long run (`start="long_run"`): followed from
    the day it began, the headline has it too, because what the people brought is then also cleared by b's diagnoses."""
    eq = nw.solve(system, "2026")
    s2, all_three = eq.st.partner[side], eq.st.partner[side] == side
    people = (Person("you", own, partners=1, side=side), Person("a", QUARTERLY[system], partners=3, side=s2),
              Person("b", replace(QUARTERLY[system], testing_interval_days=None), partners=1, side=side))
    yours = (Partnership("you", "a", "ongoing", "none", "years"),) + ((Partnership("you", "b", 40.0, "none", "years"),) if all_three else ())
    for tell in (False, True):
        make = lambda name, *more: Scenario(f"a and b {name} {system} {side} {tell}", "Three people", system,
                                            people if more or all_three else people[:2], yours + more, tell=tell)
        apart, nothing, together = make("apart"), *(make(name, Partnership("a", "b", encounters, "none", "years"))
                                                    for name, encounters in (("in name", 1e-9), ("together", 100.0)))
        which = forever if tell and not all_three else run
        without, idle, joined = (which.risk(sc) for sc in (apart, nothing, together))
        lasting = (*(k for k in eq.pathogens if k not in CURABLE), "hpv")
        treated = {key for key in without if tell and not all_three and key.startswith(("fp_", "per_year", "days_infected"))
                   and not key.endswith(lasting)}
        # HIV has it in the headline too: b's diagnosis finds a's infection, and yours
        found = {key for key in without if tell and not all_three and (key.endswith("hiv") or key.removeprefix("fp_").startswith(("any", "infections")) or key == "qaly")}
        for key in without:
            assert key in treated | found or close(idle[key], without[key], rtol=1e-6), (key, tell)
        assert not found or np.all(idle["hiv"] < without["hiv"]) and np.all(idle["days_unaware_hiv"] < without["days_unaware_hiv"])
        for key in (key for key in treated if not key.startswith("per_year")):
            assert np.all(idle[key] < without[key]), key
        for k in eq.pathogens:
            if which is forever and k in CURABLE:
                left, alone = (run.parts(sc)["left_over"][k] for sc in (nothing, apart))
                assert np.all(left < alone + (1e-13 if k == "syphilis" else 0)), k          # of syphilis nothing is left after two years, to rounding
            assert (k == "hiv" and found or close(which.parts(nothing)["group"][k], which.parts(apart)["group"][k], rtol=1e-6)) and without[k].any(), (k, tell)
        assert all(not close(joined[key], without[key], rtol=1e-3) for key in ("chlamydia", "fp_chlamydia", "days_infected_chlamydia", "hsv2")), tell


@places
def test_a_partner_whose_old_partner_is_protected_still_holds_what_they_caught_before_you_met(nw, profile, pool, system, side, own):
    """Lasting infections read as curable ones (`lasting="steady"`), vaccine-type HPV: you start seeing b, who has a
    partner of ten years, c; all types, b with the type's outside partners. If c is protected, b is a pair with
    you: an infection of b's reaches you with chance h / (h + rho), and b has had it for 1 / rho years' worth of
    catching on the day you met, so it counts 1 + 1 / rho times. b was in an established partnership whether or not
    c can catch anything. If b is protected nothing reaches you. The rest is the engine on nobody protected, each
    pattern by its chance. The seeds in `parts` are those of nobody protected.

    A new partner with nobody else brings only what they carried on the day. This reading is linear in it: the
    group's hazard is the expected acquisitions, stock x h / (h + rho) summed over sites, times the chance that
    they are not protected, where a curable infection's would be -log(1 - stock x reach)."""
    eq, steady, k = nw.solve(system, "2026"), ScenarioRun(nw, lasting="steady", joint="lumped"), "hpv9v"
    s2 = eq.st.partner[side]
    b = typed(nw, system, side, eq.st.classes[2], eq.st.behaviours[s2][0], name="b")
    c = Person("c", eq.st.behaviours[side][0], cls=eq.st.classes[1], side=side, partners=0)
    sc = Scenario(f"steady, a protected third {system} {side}", "A line", system, (Person("you", own, side=side), b, c),
                  (Partnership("you", "b", 40.0, "none", "new"), Partnership("b", "c", "ongoing", "none", "long")), tell=False)
    parts, rates = steady.parts(sc), steady.group_rates(sc, k)
    protected = {s: eq.immune[k][s] for s in (side, s2)}
    of_b = [seed for seed in rates.seeds if seed.member == 1]
    alone = sum(seed.flow * seed.h[0] / (seed.h[0] + seed.rho) * (1 + 1 / seed.rho) for seed in of_b)
    both = sum(seed.flow * (R + C) for seed, R, C in zip(rates.seeds, engine.reach(rates), engine.carry(rates)))
    assert np.all(protected[side] > 0) and np.all(protected[s2] > 0) and np.all(alone > 0) and not close(alone, both, rtol=1e-2)
    want = (1 - protected[s2]) * (protected[side] * alone + (1 - protected[side]) * both)
    assert close(parts["group_intro"][k], want, rtol=1e-9) and close(parts["group"][k], want, rtol=1e-9)
    assert [(seed["member"], seed["site"]) for seed in parts["seeds"][k]] == [(sc.people[seed.member].name, seed.site) for seed in rates.seeds]
    for seed, R, C in zip(parts["seeds"][k], engine.reach(rates), engine.carry(rates)):
        assert np.array_equal(seed["reach"], R) and np.array_equal(seed["carry"], C) and np.all(R > 0)

    alone = typed_pair(nw, system, side, own, eq.st.classes[2], eq.st.behaviours[s2][0], together="new", encounters=40.0, condoms="none", partners=0)
    parts, rates = steady.parts(alone), steady.group_rates(alone, k)
    arrives = [seed.stock * seed.h[0] / (seed.h[0] + seed.rho) for seed in rates.seeds]
    assert np.all(sum(arrives) > 0) and not close(sum(arrives), -sum(np.log1p(-x) for x in arrives), rtol=1e-3)
    want = (1 - protected[s2]) * sum(arrives)
    assert close(parts["group_intro"][k], want, rtol=1e-9) and close(parts["group"][k], want, rtol=1e-9)


@places
def test_notification_never_raises_the_reach_of_any_seed(nw, lumped, profile, pool, system, side, own):
    """You - a - b and you - c, everyone with outside partners. When a diagnosis of anyone gets everyone treated, an
    infection in a or b reaches you less often: the relay, or whoever was infected beside it, is found and it ends
    everywhere. One that starts in c does not depend on it: c passes it to nobody but you, and is a source until
    their own infection ends either way. What a and b catch, the path products and everything about the lasting
    infections stay as they were."""
    eq = nw.solve(system, "2026")
    s2, never = eq.st.partner[side], replace(QUARTERLY[system], testing_interval_days=None)
    people = (Person("you", own, side=side), Person("a", QUARTERLY[system], partners=1, side=s2), Person("b", never, partners=2, side=side),
              Person("c", never, partners=1, side=s2))
    joined = tuple(Partnership(p, q, "ongoing", "none", "years") for p, q in (("you", "a"), ("a", "b"), ("you", "c")))
    quiet, notified = (lumped.parts(Scenario(f"notifying {system} {side} {tell}", "Four people", system, people, joined, tell=tell)) for tell in (False, True))
    for k in eq.pathogens:
        if k == "hiv":
            assert np.all(notified["group"][k] < quiet["group"][k])
            continue
        if k not in CURABLE:
            assert np.array_equal(notified["group"][k], quiet["group"][k]) and quiet["group"][k].any(), k
            continue
        for before, after in zip(quiet["seeds"][k], notified["seeds"][k]):
            assert np.array_equal(before["flow"], after["flow"]) and np.array_equal(before["path"], after["path"]), k
            if before["member"] == "c":
                assert close(after["reach"], before["reach"], rtol=1e-12) and np.all(before["reach"] > 0), k
            else:
                assert np.all(after["reach"] <= before["reach"] * (1 + 1e-12)) and after["reach"].mean() < before["reach"].mean() * (1 - 1e-6), (k, before["member"])
        assert np.all(notified["group"][k] < quiet["group"][k]), k


# ------------------------------------------------------------------------------------------------------------------
# On a population: groups of three, the lasting infections
# ------------------------------------------------------------------------------------------------------------------

def what_they_bring(nw, run, eq, k, side, person, years, backdate=True):
    """What a described person on `side`, who joined the group `years` ago, brings of a lasting infection, by site,
    each (X, D), from the population's figures (`lam` and `today` of a curable one too):

        lam        acquisitions a year from outside partners, by someone who does not carry it
        today      share of people like them who carry it, at their partner count (at the one until they joined, if stated)
        flow       acquisitions a year from outside partners, by someone who may already carry it
        entry      what they carried on joining: the stock from which `flow`, less what ends, arrives at `today`, not
                   below nothing nor above `today`; `today` itself if their past is stated, or without back-dating
        carried    what is left of the entry stock today, plus what is left of what came in since
        aware      share of people with their past who carry it and know; nobody on PrEP does
        ends       (D,) rate a year at which it stops counting: HPV clears, HIV is found by their own tests, the rest stays

    Among MSM the person takes PrEP, so the behaviour that stands for them is the quarterly testers' for HIV
    whatever their tests; for the rest, and in the other systems, the one with tests or the one without."""
    pieces, tested = person.routine, person.routine.testing_interval_days is not None
    like = NEAREST[eq.system] if tested or (eq.system == "msm" and k == "hiv") else "unscreened"
    lam = run.outside(k, eq.system, side, person.partners, strategy_name(pieces), in_group=True, profile=nw.side_cfg(eq.system, side)["profile"])["lam"]
    flow = lam * np.maximum(1 - among_people_like(eq, k, side, like, person.partners, eq.prev[k][side]), 0.0)
    past = person.partners if person.partners_before is None else person.partners_before
    today = among_people_like(eq, k, side, like, past, eq._partner_state(k, eq.st.partner[side]))
    if k == "hiv":
        found = pieces.testing_interval_days / 730.0 + nw.g("hiv_test_window_days", "hiv") / 365.0 if tested else nw.g("hiv_years_to_diagnosis_unscreened", "hiv")
        ends = 1 / found
    else:
        ends = 1 / nw.g("prevalent_years_per_infection", k, "2026") if k in HPV_TYPES else np.zeros(nw.D)
    if k in HPV_TYPES or k == "hiv":
        grow, left, since = np.expm1(np.minimum(ends * years, 700)) / ends, np.exp(-ends * years), (1 - np.exp(-ends * years)) / ends
    else:
        grow, left, since = years, 1.0, years
    entry = np.clip(today - (flow - ends * today) * grow, 0.0, today) if backdate and person.partners_before is None else today
    # nobody in a named group has HIV without having said so (28 December 2026), so nothing stands here; the share of people like them who know is above 0 among those not on PrEP
    aware = np.zeros_like(today)
    return dict(lam=lam, today=today, flow=flow, entry=entry, carried=entry * left + flow * since, ends=ends, aware=aware)


def across_a_group(nw, eq, k, people, encounters):
    """You (people[0], on a network behaviour) and described people, no condoms, each with their own protection:
    ({(i, j): (X_j, D) the hazard a year into i across their partnership, by j's site}, [(X, D) for each person: where
    an infection caught inside the group sits]). encounters: {(i, j): a year}, each partnership once."""
    you, *named = people
    recipient = [(you.side, eq._recipient(you.routine), {}),
                 *((p.side, strategy_name(p.routine), {"profile": nw.side_cfg(eq.system, p.side)["profile"]}) for p in named)]

    def into(i, a_year):
        s, strategy, more = recipient[i]
        return -nw.log_escape(k, eq.system, s, "2026", strategy, 0.0, encounters=1, any_site=True, **more)[0] * a_year

    sits = [sites_of_a_behaviour(nw, eq, k, you.side, you.routine),
            *(sites_of_a_strategy(nw, eq, k, s, nw.side_cfg(eq.system, s)["partner_pool"], name, more["profile"]) for s, name, more in recipient[1:])]
    return {ends: into(ends[0], a_year) for (i, j), a_year in encounters.items() for ends in ((i, j), (j, i))}, sits


def line_by_hand(nw, run, eq, k, side, own, a, b, encounters, together):
    """`GroupRates` of a lasting infection k for the replay of you - a - b (`across_a_group`), built here from the
    population. encounters, together: (you and a, a and b), a year and in years."""
    s2 = eq.st.partner[side]
    h, sits = across_a_group(nw, eq, k, (Person("you", own, side=side), a, b), dict(zip(((0, 1), (1, 2)), encounters)))
    joined = (max(together), together[1])                                                       # a with the older of their two partnerships
    brings = [what_they_bring(nw, run, eq, k, s, p, years) for s, p, years in zip((s2, side), (a, b), joined)]
    lumped = {pair: (sits[pair[1]] * hazard).sum(0) for pair, hazard in h.items()}
    base = make_group(3, {(0, 1): (lumped[0, 1], lumped[1, 0]), (1, 2): (lumped[1, 2], lumped[2, 1])},
                      [removal_of(nw, k, own), brings[0]["ends"], brings[1]["ends"]], ages=dict(zip(((0, 1), (1, 2)), together)), D=nw.D)
    seeds = []
    for j, their, years in ((1, brings[0], joined[0]), (2, brings[1], joined[1])):
        for y in range(len(their["today"])):
            by_site = np.zeros((3, nw.D))
            for i in range(3):
                if (i, j) in h:
                    by_site[i] = h[i, j][y]
            seeds.append(Seed(member=j, site=eq.comps[k][(side, s2, side)[j]][y], h=by_site, rho=their["ends"], delta=np.zeros(nw.D),
                              stock=their["entry"][y], flow=their["flow"][y], entered=float(years)))
    return seeded(base, *seeds)


def line_that_stays(rates):
    """You - a - b in closed form for an infection that never ends and has one site: for a's seed and b's, (chance that it has
    reached you by today, by a year from today; expected reaches by then per unit of inflow a year since that person
    joined), each (D,). Of the older of the two partnerships' years, `alone` came before both existed: b infects a
    then, and a waits for you (nothing passes to you before you have met a; a has nobody to infect before a met b)."""
    into_a, into_you = rates.eta[1, 2], rates.eta[0, 1]
    you_a, a_b = rates.age[0, 1], rates.age[1, 2]
    alone, out = max(a_b - you_a, 0.0), []
    for name in ("a", "b"):
        by, expected = [], []
        for more in (0.0, 1.0):
            if name == "a":
                passed, years = reached_by(into_you, 0.0 * into_you, you_a + more)              # from a, once you have met
                by.append(passed)
                expected.append(alone * passed + years)
            else:
                both = min(you_a, a_b) + more
                waiting = -np.expm1(-into_a * alone)            # a had it from b when you met
                clean = waiting / into_a                        # of the years before, those a was free of it, b having it from the start
                passed, steps = -np.expm1(-into_you * both), hypo(into_a, into_you, both)
                by.append(waiting * passed + (1 - waiting) * steps)
                expected.append((alone - clean) * passed + clean * steps + hypo_years(into_a, into_you, both))
        out.append((*by, *expected))
    return out


def risk_given_not_reached(seeds):
    """(cumulative hazard this year, expected acquisitions this year, chance of not having been reached so far) from one
    pattern's seeds, each (stock, flow, reached by today, reached by a year from today, expected reaches by each per unit of
    flow): every seed there or not, and not known to have reached you."""
    hazard = intro = log_free = 0.0
    for p, f, S0, S1, A0, A1 in seeds:
        now = p * (S1 - S0) / (1 - p * S0)                                      # there, not through to you yet, and through within the year
        hazard, intro, log_free = hazard - np.log1p(-now) + f * (A1 - A0), intro + now + f * (A1 - A0), log_free + np.log1p(-p * S0) - f * A0
    return hazard, intro, np.exp(log_free)


def from_the_dense_replay(rates, d, seeds):
    """`risk_given_not_reached` in draw d of a group whose infection can end, from `dense_replay`."""
    tables = [(seed, dense_replay(rates, d, seed)) for seed in seeds]
    return risk_given_not_reached([(seed.stock[d], seed.flow[d], -np.expm1(log_v), 1 - np.exp(log_v) * (1 - within), A0, A1)
                                   for seed, (log_v, within, A0, A1) in tables])


def from_the_chain_of_diagnoses(rates, d, brings):
    """`risk_given_not_reached` in draw d of a group for HIV, from the chain written out in test_notification_engine.py: everyone clear, unaware or found for good. `brings`: `what_they_bring`
    of each person but you. The introductions are the chance of the one there can be."""
    of = lambda name: np.stack([np.zeros(rates.D)] + [x[name][0] for x in brings])
    start = np.stack([np.zeros(rates.D)] + [seed.stock for seed in rates.seeds])
    got = hiv_followed(replace(rates, inflow=of("lam")), start, None, d, 1.0, of("aware"))
    risk = 1 - got["clear_later"] / got["clear_now"]
    return -np.log1p(-risk), risk, got["clear_now"]


@places
def test_a_line_of_three_replays_lasting_infections_from_the_day_each_partnership_began(nw, lumped, profile, pool, system, side, own):
    """You - a - b, both with outside partners and no stated past: together two years; you and a new and a and b ten years
    (an established part with a new partnership); you and a two years and a and b ten; the other way round; and you and
    a two years and a and b new, where b brings on the day what people like b carry.
    Each of a and b carried on joining the group what brings them to the population's figure today, a having joined
    with the older of their two partnerships. Herpes stays for good: b's reaches you in two steps, b to a and a to
    you, whose times are hypoexponential from the day both partnerships existed, and a may have had it from b by
    then. HPV clears, and HIV is found by each person's own tests, for good: there the chain is written out state by state,
    stretch by stretch. Your risk this year is what is still to come, given that nothing has reached you so far.
    The rates are built here from the population; the arrays the run hands the engine give the same."""
    eq = nw.solve(system, "2026")
    s2, kind, tests = eq.st.partner[side], COUPLE[system], QUARTERLY[system]
    a, b = Person("a", tests, partners=1, side=s2), Person("b", replace(tests, testing_interval_days=None), partners=3, side=side)
    you_a = nw.g(f"{kind}_partnership_encounters_per_year", population=nw.side_cfg(system, side)["population"])
    for together in ((2.0, 2.0), (0.0, 10.0), (2.0, 10.0), (10.0, 2.0), (2.0, 0.0)):
        sc = Scenario(f"lasting line {system} {side} {together}", "A line", system, (Person("you", own, side=side), a, b),
                      (Partnership("you", "a", kind, "none", together[0]), Partnership("a", "b", 40.0, "none", together[1])), tell=False)
        parts, risk = lumped.parts(sc), lumped.risk(sc)
        for k in ("hsv2", "hpv_other", "hiv"):
            hand, own_rates = line_by_hand(nw, lumped, eq, k, side, own, a, b, (you_a, 40.0), together), lumped.group_rates(sc, k)
            assert [(s.member, s.site, s.entered) for s in own_rates.seeds] == [(s.member, s.site, s.entered) for s in hand.seeds], (k, together)
            assert np.all([s.flow > 0 for s in hand.seeds]) and np.all([s.stock > 0 for s in own_rates.seeds if s.entered == 0]), (k, together)
            for rates in (hand, own_rates):
                if k == "hsv2":
                    draws = slice(None)
                    first, intro, free = risk_given_not_reached([(s.stock, s.flow, *figures) for s, figures in zip(rates.seeds, line_that_stays(rates))])
                else:
                    draws = [0, nw.D - 1]
                    brings = [what_they_bring(nw, lumped, eq, k, s, p, years) for s, p, years in ((s2, a, max(together)), (side, b, together[1]))] if k == "hiv" else None
                    first, intro, free = np.transpose([from_the_chain_of_diagnoses(rates, d, brings) if brings else from_the_dense_replay(rates, d, rates.seeds) for d in draws])
                assert close(parts["group"][k][draws], first, rtol=1e-8, atol=1e-13) and np.all(first > 0), (k, together)
                assert close(parts["group_intro"][k][draws], intro, rtol=1e-8, atol=1e-13), (k, together)
                assert close(risk[k][draws], -np.expm1(-first), rtol=1e-8, atol=1e-13), (k, together)
                assert np.all(free < 1) if together[0] else close(free, 1.0, rtol=1e-12), (k, together)        # nothing reaches you before you meet


@places
def test_two_vaccinated_partners_are_four_patterns_weighed_by_not_having_reached_you(nw, lumped, profile, pool, system, side, own):
    """You - a - b, a vaccinated against hepatitis B and HPV, b as a 25-year-old of 2026 is, both with outside partners.
    A vaccine protects a person entirely or not at all, so there are four cases: nobody protected; a protected, who
    then neither carries it nor passes b's on, so nothing reaches you; b protected, which leaves you and a; both. Each
    counts by its chance times the chance that the group has not reached you so far in it. The result is that mixture,
    written out: from the two-step closed form for hepatitis B, which stays, and from the chain state by state for
    vaccine-type HPV, which clears. Your own protection against hepatitis B is weighed in the same way; against HPV it
    is the share of people like you. Together two years, and you and a new with a and b together ten."""
    eq = nw.solve(system, "2026")
    s2, routine = eq.st.partner[side], replace(QUARTERLY[system], vaccines=("hbv", "hpv"))
    a, b = Person("a", routine, partners=2, side=s2), Person("b", replace(routine, testing_interval_days=None, vaccines="cohort"), partners=3, side=side)
    for together in ((2.0, 2.0), (0.0, 10.0)):
        sc = Scenario(f"two vaccinated {system} {side} {together}", "A line", system, (Person("you", own, side=side), a, b),
                      (Partnership("you", "a", 60.0, "none", together[0]), Partnership("a", "b", 40.0, "none", together[1])), tell=False)
        parts, risk = lumped.parts(sc), lumped.risk(sc)
        for k in ("hbv", "hpv9v"):
            va, vb = (nw.immune_share(k, system, s, "2026", strategy_name(p.routine)) for s, p in ((s2, a), (side, b)))
            assert np.all((va > 0) & (va < 1) & (vb > 0) & (vb < 1)) and not close(va, vb, rtol=1e-2), k
            chances = {(): (1 - va) * (1 - vb), (1,): va * (1 - vb), (2,): (1 - va) * vb, (1, 2): va * vb}
            patterns = lumped._patterns(lumped._rates(sc, k)["immune"])
            assert len(patterns) == 4 and close(sum(w for _, w in patterns), 1.0, rtol=1e-12), k
            assert all(close(w, chances[gone], rtol=1e-12) for gone, w in patterns) and {gone for gone, _ in patterns} == set(chances), k

            line = line_by_hand(nw, lumped, eq, k, side, own, a, b, (60.0, 40.0), together)
            draws = np.arange(nw.D) if k == "hbv" else np.array([0, nw.D - 1])
            if k == "hbv":
                figures = [(s.stock, s.flow, *f) for s, f in zip(line.seeds, line_that_stays(line))]
                nobody, b_protected = risk_given_not_reached(figures), risk_given_not_reached(figures[:1])          # a's own does not depend on b
            else:
                pair = make_group(2, {(0, 1): (line.eta[0, 1], line.eta[1, 0])}, list(line.rho[:2]), ages={(0, 1): together[0]}, D=nw.D)
                # b's years with a still count for when a joined; b, protected, takes nothing from a and gives nothing back
                of_a = [replace(s, h=s.h[:2]) for s in line.seeds if s.member == 1]
                nobody = np.transpose([from_the_dense_replay(line, d, line.seeds) for d in draws])
                b_protected = np.transpose([from_the_dense_replay(pair, d, of_a) for d in draws])
            w = {gone: chance[draws] for gone, chance in chances.items()}
            still, blocked = [(w[()], nobody), (w[(2,)], b_protected)], w[(1,)] + w[(1, 2)]                   # blocked: nothing reaches you, for certain
            free = blocked + sum(chance * u for chance, (_, _, u) in still)
            reached = sum(chance * u * -np.expm1(-hazard) for chance, (hazard, _, u) in still) / free
            assert close(parts["group"][k][draws], -np.log1p(-reached), rtol=1e-8, atol=1e-13) and np.all(reached > 0), (k, together)
            assert close(parts["group_intro"][k][draws], sum(chance * u * count for chance, (_, count, u) in still) / free, rtol=1e-8, atol=1e-13), (k, together)
            v0 = nw.immune_share(k, system, side, "2026", f"net_{own}")[draws]
            unprotected = (1 - v0) * free / (v0 + (1 - v0) * free) if k == "hbv" else 1 - v0
            assert close(parts["susceptible"][k][draws], unprotected, rtol=1e-10) and np.all(v0 > 0), (k, together)
            assert close(risk[k][draws], unprotected * reached, rtol=1e-8, atol=1e-13), (k, together)
            assert np.all(reached < -np.expm1(-nobody[0])) and np.all(free < 1) == (together[0] > 0), (k, together)


@places
def test_the_run_back_dates_an_unstated_past_and_leaves_a_stated_one_alone(nw, lumped, profile, pool, system, side, own):
    """You and a ten years, a and b two, a with outside partners and no stated past, b with as many and five a year until
    they joined. For herpes and hepatitis B, which stay, a carried on joining, ten years ago, today's figure less ten years of
    what a catches, at least nothing, and carries that plus the ten years today. b carried the population's figure at
    five partners a year, unchanged, and carries that plus two years' worth today: the back-dating would have made it less.
    HPV and HIV end along the way. With `backdate=False` a too carried today's figure on joining, and carries more today.
    Where nothing ends (`history_no_removal`) HPV is back-dated as herpes is."""
    eq = nw.solve(system, "2026")
    s2, tests, flat, endless = eq.st.partner[side], QUARTERLY[system], ScenarioRun(nw, backdate=False, joint="lumped"), ScenarioRun(nw, lasting="history_no_removal", joint="lumped")
    a, b = Person("a", tests, partners=2, side=s2), Person("b", tests, partners=2, partners_before=5, side=side)
    sc = Scenario(f"two pasts {system} {side}", "A line", system, (Person("you", own, side=side), a, b),
                  (Partnership("you", "a", 40.0, "none", "long"), Partnership("a", "b", 40.0, "none", "years")), tell=False)
    lumped.add(sc)                                             # their pieces are known to the network from here on
    for k in lasting_of(eq):
        theirs = {(name, dated): what_they_bring(nw, lumped, eq, k, s, p, years, backdate=dated)
                  for name, s, p, years in (("a", s2, a, 10.0), ("b", side, b, 2.0)) for dated in (True, False)}
        for calculation, dated in ((lumped, True), (flat, False)):
            seeds = calculation.parts(sc)["seeds"][k]
            for name in ("a", "b"):
                want, got = theirs[name, dated], [seed for seed in seeds if seed["member"] == name]
                assert len(got) == len(want["today"]) and np.all(want["flow"] > 0), (k, name)
                for y, seed in enumerate(got):
                    assert np.array_equal(seed["stock"], want["today"][y]) and np.array_equal(seed["flow"], want["flow"][y]), (k, name, dated)
                    assert close(seed["entry"], want["entry"][y], rtol=1e-10, atol=1e-16) and close(seed["carried"], want["carried"][y], rtol=1e-10), (k, name, dated)
            for seed, handed in zip(seeds, calculation.group_rates(sc, k).seeds):
                assert np.array_equal(handed.stock, seed["entry"]) and handed.entered == (10.0 if seed["member"] == "a" else 2.0), (k, dated)
        for calculation in (lumped, flat):
            assert all(np.array_equal(seed["entry"], seed["stock"]) for seed in calculation.parts(sc)["seeds"][k] if seed["member"] == "b"), k
        if k in ("hsv2", "hbv"):
            p, f = theirs["a", True]["today"], theirs["a", True]["flow"]
            (from_a, from_b), (plain, _) = lumped.parts(sc)["seeds"][k], flat.parts(sc)["seeds"][k]
            assert close(from_a["entry"], np.clip(p - 10 * f, 0, p)[0], rtol=1e-10, atol=1e-16) and close(from_a["carried"], np.maximum(p, 10 * f)[0], rtol=1e-10), k
            assert close(from_b["carried"], from_b["stock"] + 2 * from_b["flow"], rtol=1e-12) and np.all(from_a["entry"] < plain["entry"]), k
            assert close(plain["carried"], (p + 10 * f)[0], rtol=1e-12), k
        elif k in HPV_TYPES:
            for seed in (seed for seed in endless.parts(sc)["seeds"][k] if seed["member"] == "a"):
                assert close(seed["entry"], np.clip(seed["stock"] - 10 * seed["flow"], 0, seed["stock"]), rtol=1e-10, atol=1e-16), k


@places
def test_a_scenario_is_flagged_for_the_infections_a_named_person_carries_more_of_than_the_population(nw, lumped, profile, pool, system, side, own):
    """The flag "entry floored: <k>" as the committed rules state it: some named person, at some site, for whom the median
    over draws of what they carry today over the population's figure for people like them is above 1.25. In a line of
    three whose far end, b, has outside partners it is expected here, infection by infection, from b's figures and a's
    built from the population. It fires for herpes where b joined so long ago that outside partners alone bring
    more than the population's figure (years made up for it, among MSM more than anyone lives), and there the entry
    stock is nothing in most draws. After fewer years herpes is flagged only without back-dating, which counts what b
    caught since on top of the figure. Nobody is flagged who is new, or who has no outside partners, whether or not
    their past is stated. No curable infection is ever flagged, and a scenario with nobody named has no such flag.
    Nothing is changed in a flagged scenario: the headline is the group's hazard as it stands."""
    eq = nw.solve(system, "2026")
    s2, tests, flat = eq.st.partner[side], QUARTERLY[system], ScenarioRun(nw, backdate=False, joint="lumped")
    a = Person("a", tests, side=s2)
    some, too_many = (60.0, 200.0) if system == "msm" else (10.0, 60.0)
    cases = {"too many years": (5, None, too_many), "some years": (5, None, some), "new": (5, None, 0.0), "closed": (0, None, 10.0), "closed since": (0, 5, 10.0)}
    flagged = {}
    for (name, (partners, before, years)), (calculation, dated) in itertools.product(cases.items(), ((lumped, True), (flat, False))):
        b = Person("b", tests, partners=partners, partners_before=before, side=side)
        sc = Scenario(f"flag {name} {system} {side}", "A line", system, (Person("you", own, side=side), a, b),
                      (Partnership("you", "a", 5.0, "none", "years"), Partnership("a", "b", 5.0, "none", years)), tell=False)
        got, want = flagged_as("entry floored", calculation.parts(sc)), []
        for k in lasting_of(eq):
            ratios = [np.median(their["carried"] / their["today"], axis=1).max()
                      for their in (what_they_bring(nw, lumped, eq, k, s, p, since, backdate=dated) for s, p, since in ((s2, a, max(years, 2.0)), (side, b, years)))]
            assert all(abs(ratio - 1.25) > 1e-6 for ratio in ratios), (name, k)
            want += [k] if max(ratios) > 1.25 else []
        assert got == want, (name, dated)
        flagged[name, dated] = got
        for k in lasting_of(eq):
            assert close(calculation.risk(sc)[k], calculation.parts(sc)["susceptible"][k] * -np.expm1(-calculation.parts(sc)["group"][k]), rtol=1e-12), k
        if name == "too many years" and dated:
            entry = next(seed["entry"] for seed in calculation.parts(sc)["seeds"]["hsv2"] if seed["member"] == "b")
            assert np.mean(entry == 0) > 0.5
    assert "hsv2" in flagged["too many years", True] and "hsv2" in flagged["some years", False] and "hsv2" not in flagged["some years", True]
    assert all(not flagged[name, dated] for name in ("new", "closed", "closed since") for dated in (True, False)), flagged
    assert flagged_as("entry floored", lumped.parts(dating(system, side, own, 5))) == []


def test_the_flag_takes_the_median_over_the_draws_in_which_the_population_carries_it():
    """The rule's edges, on made-up seeds: the median and not the mean, above 1.25 and not at it, any one seed of
    several, only the draws in which the population's figure is above 0, no flag where there are none, and none for
    a seed that is read by reach and has no `carried`."""
    seed = lambda p, ratio: dict(stock=np.array(p), carried=np.array(p) * np.array(ratio))
    flagged = ScenarioRun._carries_more
    even = [0.5, 0.25, 0.5, 0.25]
    # medians 1.28 and 1.25; the mean of the second is 3.1
    assert flagged([seed(even, [1.0, 1.5, 1.5, 1.0 + 0.0625])]) and not flagged([seed(even, [1.0, 1.25, 1.25, 9.0])])
    assert flagged([seed(even, [1.0] * 4), seed(even, [1.5] * 4)]) and flagged([seed(even, [1.5] * 4), seed(even, [1.0] * 4)])
    assert not flagged([seed(even, [1.0] * 4), seed(even, [0.5] * 4)])
    # three draws in which nobody like them carries it, and an inflow all the same: they do not count
    nobody = dict(stock=np.array([0.0, 0.0, 0.0, 0.5, 0.5]), carried=np.array([0.1, 0.1, 0.1, 0.5, 0.5]))
    assert not flagged([nobody]) and flagged([dict(nobody, carried=np.array([0.0, 0.0, 0.0, 0.75, 0.75]))])
    assert not flagged([dict(stock=np.zeros(3), carried=np.ones(3))])
    assert not flagged([dict(stock=np.array(even))]) and not flagged([])


# ------------------------------------------------------------------------------------------------------------------
# On a population: a named partner known to have herpes or HIV
# ------------------------------------------------------------------------------------------------------------------

NO_PREP = Prevention(condoms="realistic", testing_interval_days=91)         # a person with HIV takes none


def known_pair(nw, system, side, own, status, *, together="years", partners=2, routine=NO_PREP, encounters=40.0, **how):
    """You and one described partner with `status`, who has outside partners unless told otherwise: what they catch from them of an
    infection they have already must not count."""
    return described_pair(nw, system, side, own, routine, partners, together=together, encounters=encounters, status=Status(**status), **how)


def hazard_unknowing(nw, system, side, k, own, encounters=40.0, multiplied=None):
    """(D,) the hazard a year from an infected partner who does not know, no condoms, to someone on a network behaviour."""
    return -(multiplied or nw).log_escape(k, system, side, "2026", f"net_{own}", 0.0, encounters=1, any_site=True)[0, 0] * encounters


@places
def test_a_known_status_hazard_follows_the_stated_rule(nw, run, ds, profile, pool, system, side, own):
    """A partner known to have herpes passes it on at the hazard of one who does not know times d / u, the population's own weight for
    a diagnosed partner who is in the pool; one with untreated HIV at that hazard over u, the multiplier for people who do not
    know. u comes out: a table built without it gives the same within 2%. They have had it since they joined: carried for certain,
    never ending, nothing coming in and nothing passed to them, no figure back-dated. So your risk is 1 - exp(-hazard), in
    both calculations and both readings, however long you have been together, and after a recent negative test for other things. Every other
    infection is as with a partner of whom nothing is known."""
    s2 = nw.net["systems"][system]["sides"][side]["partner_side"]
    u, d = (lambda k: nw.g("undiagnosed_infectivity_multiplier", k)), nw.g("diagnosed_relative_transmission", "hsv2", "2026", nw.side_cfg(system, s2)["population"])
    unaware, aware = nw.source_weights("hsv2", "2026", nw.side_cfg(system, s2)["population"])
    assert close(aware / (1 - unaware), d / u("hsv2"), rtol=1e-12)
    without = Network(ds, NetOptions(n_draws=nw.D, overrides={"undiagnosed_infectivity_multiplier": 1.0}))
    check = run.simple()
    for k, status, weight in (("hsv2", {"hsv2": "positive"}, d), ("hiv", {"hiv": "untreated"}, np.ones(nw.D))):
        h = hazard_unknowing(nw, system, side, k, own)
        assert close(h, run.group_rates(known_pair(nw, system, side, own, {}), k).eta[0, 1], rtol=1e-12)
        for together, tested in (("years", {}), ("long", {}), ("new", {}), ("new", {"tested_days_ago": 7})):
            sc, nothing = (known_pair(nw, system, side, own, {**x, **tested}, together=together) for x in (status, {}))
            for calculation in (run, check):
                rates, unknown = calculation.group_rates(sc, k), calculation.group_rates(nothing, k)
                seed, = rates.seeds
                assert close(rates.eta[0, 1] * u(k), h * weight, rtol=1e-12) and np.array_equal(seed.h[0], rates.eta[0, 1])
                assert close(rates.eta[0, 1], hazard_unknowing(nw, system, side, k, own, multiplied=without) * weight, rtol=0.02)
                assert not rates.eta[1, 0].any() and unknown.eta[1, 0].all() and not seed.rho.any() and not rates.rho[1].any()
                assert np.all(seed.stock == 1) and not seed.flow.any() and not rates.inflow[1].any() and np.array_equal(rates.rho[0], unknown.rho[0])
                risk, parts, other = calculation.risk(sc), calculation.parts(sc), calculation.risk(nothing)
                assert close(risk[k], -np.expm1(-h * weight / u(k)), rtol=1e-9) and np.array_equal(risk[f"fp_{k}"], risk[k])
                note, = parts["seeds"][k]
                assert note["known"] == status[k] and np.all(note["stock"] == 1) and np.all(note["entry"] == 1) and np.all(note["carried"] == 1)
                assert (k == "hiv" or close(note["reach"], risk[k], rtol=1e-12)) and f"entry floored: {k}" not in parts["flags"]
                for other_k in parts["new"]:
                    if other_k != k:
                        assert np.array_equal(risk[other_k], other[other_k]) and np.array_equal(risk[f"fp_{other_k}"], other[f"fp_{other_k}"]), other_k
                        assert all("known" not in seed for seed in parts["seeds"][other_k])


@places
def test_therapy_never_raises_the_hazard(nw, run, profile, pool, system, side, own):
    """Herpes: on suppressive therapy the smaller of the trial's ratio and what the population gives a diagnosed partner, so never
    above therapy not stated and equal to it in the draws where the trial's ratio is the larger. HIV: suppressed, exactly none; on
    treatment and untreated, in that order in every draw. On treatment is suppressed with the measured share and untreated otherwise, each
    weighed by not having infected you so far: written out for a new partner, two years and ten. Two such partners are two such
    chances, independent of each other. The simple calculation gives the same for all three. Your PrEP lowers the risk from a new one. After some years it need not: not to have been infected
    without PrEP says more about the partner being suppressed than not to have been infected on it."""
    s2 = nw.net["systems"][system]["sides"][side]["partner_side"]
    g, h = nw.g, hazard_unknowing(nw, system, side, "hsv2", own) / nw.g("undiagnosed_infectivity_multiplier", "hsv2")
    d, trial = g("diagnosed_relative_transmission", "hsv2", "2026", nw.side_cfg(system, s2)["population"]), g("suppressive_therapy_relative_transmission", "hsv2")
    on, off = (run.group_rates(known_pair(nw, system, side, own, {"hsv2": x}), "hsv2").eta[0, 1] for x in ("positive_suppressive", "positive"))
    assert np.all(on <= off) and np.any(on == off) and np.mean(on < off) > 0.5
    assert close(on, h * np.where(trial < d, trial, d), rtol=1e-12)

    check = run.simple()
    untreated = hazard_unknowing(nw, system, side, "hiv", own) / g("undiagnosed_infectivity_multiplier", "hiv")
    suppressed, share = 0.0 * untreated, g("hiv_on_treatment_suppressed_share", "hiv", "2026")
    for together, years in (("new", 0), ("years", 2), ("long", 10)):
        scenarios = {x: known_pair(nw, system, side, own, {"hiv": x}, together=together, encounters=40.0) for x in ("suppressed", "on_treatment", "untreated")}
        low, mid, high = (run.risk(sc)["hiv"] for sc in scenarios.values())
        assert np.all(low == 0) and np.all(0 < mid) and np.all(mid < high)
        assert close(high, -np.expm1(-untreated), rtol=1e-9)
        for x, sc in scenarios.items():             # nothing comes in from outside, so the simple calculation has the same, the share included
            assert np.array_equal(check.risk(sc)["hiv"], run.risk(sc)["hiv"]) and np.array_equal(check.risk(sc)["fp_hiv"], run.risk(sc)["hiv"]), x
        still = share * np.exp(-suppressed * years), (1 - share) * np.exp(-untreated * years)
        assert close(mid, (still[0] * -np.expm1(-suppressed) + still[1] * -np.expm1(-untreated)) / sum(still), rtol=1e-9), together
        both = scenarios["on_treatment"]
        both = replace(both, name=f"two {both.name}", people=(*both.people, replace(both.people[1], name="second")),
                       partnerships=(*both.partnerships, replace(both.partnerships[0], b="second")))
        assert close(run.risk(both)["hiv"], 1 - (1 - mid) ** 2, rtol=1e-9) and len(run.parts(both)["seeds"]["hiv"]) == 2
        with_prep, without = (replace(scenarios["on_treatment"], name=f"{x} {scenarios['on_treatment'].name}",
                                      people=(Person("you", replace(NO_PREP, prep=x), side=side), scenarios["on_treatment"].people[1])) for x in ("oral_typical", "none"))
        lower = run.risk(with_prep)["hiv"] < run.risk(without)["hiv"]
        if together == "new":
            assert np.all(lower)
        elif (system, together) == ("msm", "long"):
            assert not np.any(lower)
        for x, sc in scenarios.items():
            assert np.array_equal(run.risk(sc)["hsv2"], run.risk(scenarios["untreated"])["hsv2"])
    sc = scenarios["on_treatment"]
    assert run.parts(sc)["seeds"]["hiv"][0]["known"] == "on_treatment"
    assert close(run.group_rates(sc, "hiv", ((1, "suppressed"),)).eta[0, 1], suppressed, rtol=1e-12) and close(run.group_rates(sc, "hiv", ((1, "untreated"),)).eta[0, 1], untreated, rtol=1e-12)
    for refused, pattern in ((sc, ()), (sc, ((2, "suppressed"),)), (sc, ((1, "suppressed"), (1, "untreated"))), (scenarios["suppressed"], ((1, "suppressed"),))):
        with pytest.raises(ValueError, match="'suppressed' or 'untreated' for hiv"):
            run.group_rates(refused, "hiv", pattern)
    with pytest.raises(ValueError, match="'cured' is not"):
        run.group_rates(sc, "hiv", ((1, "cured"),))


def test_someone_whose_hiv_is_suppressed_does_not_pass_it_on(nw, run):
    """The project owner's decision: one row, 0, for everyone. With a suppressed partner and no other source of HIV your risk of it
    is exactly zero in every place and draw and in both calculations, by either reading, with PrEP or without, with condoms or without, however often you
    have sex, new or after ten years, and when they have herpes as well. You can still have brought it yourself (`days_unaware_hiv`). Other infections are as with someone whose HIV
    is untreated. A second source is not hidden by it: someone on treatment beside them, or outside partners."""
    row, = [x for x in nw.ds.rows if x["param_id"] == "hiv_suppressed_relative_transmission"]
    assert [row[x] for x in ("pathogen", "population", "era", "act")] == ["hiv", "all", "all", "all"] and float(row["mode"]) == 0 and not row["low"] and not row["high"]
    assert not nw.g("hiv_suppressed_relative_transmission", "hiv", "2026").any()
    check = run.simple()
    for profile, pool, system, side, own in PLACES:
        for prep, condoms, encounters, together in (("none", "none", 60.0, "new"), ("none", "none", 500.0, "long"), ("oral_typical", "always", 5.0, "years")):
            sc = known_pair(nw, system, side, own, {"hiv": "suppressed"}, together=together, encounters=encounters)
            sc = replace(sc, name=f"{sc.name} {prep} {condoms}", people=(replace(sc.people[0], routine=replace(NO_PREP, prep=prep)), sc.people[1]),
                         partnerships=(replace(sc.partnerships[0], condoms="none" if system == "wsw" else condoms),))
            herpes = replace(sc, name=f"{sc.name} herpes", people=(sc.people[0], replace(sc.people[1], status=Status(hiv="suppressed", hsv2="positive"))))
            untreated = replace(sc, name=f"{sc.name} untreated", people=(sc.people[0], replace(sc.people[1], status=Status(hiv="untreated"))))
            for which in (run, check):
                for x in (sc, herpes):
                    risk = which.risk(x)
                    assert {"hiv", "fp_hiv", "infections_hiv"} <= set(risk) and not any(risk[name].any() for name in risk if name.split("_")[-1] == "hiv" and name != "days_unaware_hiv"), x.name
                assert all(np.array_equal(which.risk(sc)[k], which.risk(untreated)[k]) for k in ("chlamydia", "hsv2", "syphilis")) and np.all(which.risk(untreated)["hiv"] > 0)
        third = Person("third", NO_PREP, side=sc.people[1].side, status=Status(hiv="on_treatment"))
        both = replace(sc, name=f"{sc.name} and another", people=(*sc.people, third), partnerships=(*sc.partnerships, replace(sc.partnerships[0], b="third")))
        only = replace(both, name=f"{sc.name} the other", people=(sc.people[0], third), partnerships=both.partnerships[1:])
        assert np.all(run.risk(both)["hiv"] > 0) and close(run.risk(both)["hiv"], run.risk(only)["hiv"], rtol=1e-9)
        outside = replace(sc, name=f"{sc.name} and outside", people=(replace(sc.people[0], partners=2), sc.people[1]))
        assert np.any(run.risk(outside)["hiv"] > 0)


@places
def test_what_a_known_partner_gives_someone_else_is_passed_on_as_by_someone_who_does_not_know(nw, lumped, profile, pool, system, side, own):
    """You - a - b, b known to have herpes, or HIV and suppressed. b's weight is on what a catches and on nothing a passes on: a does
    not know. a cannot give it to b. For herpes in closed form from the day both partnerships began; for HIV, which a's own tests
    find, from the chain written out (not among MSM, where `what_they_bring` takes everyone to be on PrEP). b with HIV that is not
    surely suppressed is refused: `test_hiv_that_may_not_be_suppressed_is_refused_behind_someone_whose_status_is_not_known`."""
    eq, s2 = nw.solve(system, "2026"), nw.net["systems"][system]["sides"][side]["partner_side"]
    a, b = Person("a", NO_PREP, partners=1, side=s2), Person("b", NO_PREP, partners=3, side=side)
    for k, status in (("hsv2", Status(hsv2="positive")), *([] if system == "msm" else [("hiv", Status(hiv="suppressed"))])):
        weight = nw.g("diagnosed_relative_transmission", k, "2026", nw.side_cfg(system, side)["population"]) if k == "hsv2" else np.zeros(nw.D)     # suppressed: nothing
        weight = weight / nw.g("undiagnosed_infectivity_multiplier", k)
        for together in ((2.0, 2.0), (0.0, 10.0)):
            sc = Scenario(f"known at the far end {k} {system} {side} {together}", "A line", system, (Person("you", own, side=side), a, replace(b, status=status)),
                          (Partnership("you", "a", 60.0, "none", together[0]), Partnership("a", "b", 40.0, "none", together[1])), tell=False)
            lumped.add(sc)
            hand = line_by_hand(nw, lumped, eq, k, side, own, a, b, (60.0, 40.0), together)
            eta, nobody = hand.eta.copy(), np.zeros(nw.D)
            eta[1, 2], eta[2, 1] = eta[1, 2] * weight, 0.0
            of_a, of_b = hand.seeds
            brings = [what_they_bring(nw, lumped, eq, k, s2, a, max(together)), dict.fromkeys(("lam", "aware"), nobody[None])]
            seeds = (replace(of_a, h=of_a.h * np.array([1.0, 0.0, 0.0])[:, None]), replace(of_b, h=of_b.h * weight, rho=nobody, stock=nobody + 1, flow=nobody))
            hand = seeded(replace(hand, eta=eta), *seeds)
            if k == "hsv2":
                draws = slice(None)
                want, *_ = risk_given_not_reached([(s.stock, s.flow, *figures) for s, figures in zip(hand.seeds, line_that_stays(hand))])
            else:
                draws = [0, nw.D - 1]
                want = np.array([from_the_chain_of_diagnoses(hand, i, brings)[0] for i in draws])
            assert close(lumped.parts(sc)["group"][k][draws], want, rtol=1e-8, atol=1e-13), (k, together)


@places
def test_hiv_that_may_not_be_suppressed_is_refused_behind_someone_whose_status_is_not_known(nw, run, profile, pool, system, side, own):
    """You - a - b. With b's HIV untreated the group is refused, on treatment too, wherever b is in it: what "status not known" says of a, whom b has had the time to infect, is not settled. With b
    suppressed it is evaluated, and b adds exactly nothing to your risk. A known HIV status of a's own is no reason to refuse; nor is herpes, which no diagnosis ends."""
    s2 = nw.net["systems"][system]["sides"][side]["partner_side"]
    a, b = Person("a", NO_PREP, partners=0, partners_before=0, side=s2), lambda **status: Person("b", NO_PREP, side=side, status=Status(**status))

    def line(name, far, near=a, more=(), together=10.0):
        return Scenario(f"{name} {system} {side}", "A line", system, (Person("you", own, side=side), near, far),
                        (Partnership("you", "a", 80.0, "none", 2.0), Partnership("a", "b", 80.0, "none", together), *more), tell=False)

    refused = [line(x, b(hiv=x)) for x in ("untreated", "on_treatment")] + [line("herpes too", b(hiv="untreated", hsv2="positive"))]
    refused += [line("a's herpes", b(hiv="untreated"), replace(a, status=Status(hsv2="positive")))]
    if system != "het":
        refused.append(line("triangle", b(hiv="untreated"), more=(Partnership("you", "b", 80.0, "none", 2.0),)))
    for sc in refused:
        assert [e for e in check(nw.ds, sc) if "person b: HIV status" in e and "than you, a, whose HIV status is not known" in e], sc.name
        with pytest.raises(ValueError, match="b may have infected a, and whether a would know by now and have told you is not settled"):
            run.risk(sc)
    allowed = line("suppressed", b(hiv="suppressed"))
    for sc in (allowed, line("herpes", b(hsv2="positive")), line("both", b(hiv="untreated"), replace(a, status=Status(hiv="on_treatment")))):
        assert check(nw.ds, sc) == [], sc.name

    rates = run.group_rates(allowed, "hiv")
    assert not rates.eta[1, 2].any() and np.all(rates.eta[0, 1] > 0)
    couple = replace(allowed, name=f"without b {system} {side}", people=allowed.people[:2], partnerships=(replace(allowed.partnerships[0], together=10.0),))
    seen = replace(allowed, name=f"as long {system} {side}", partnerships=(replace(allowed.partnerships[0], together=10.0), allowed.partnerships[1]))
    assert close(run.risk(seen)["hiv"], run.risk(couple)["hiv"], rtol=1e-9) and np.all(run.risk(seen)["hiv"] > 0)


@pytest.mark.parametrize("profile,pool,system,side,own", PLACES[1:2], ids=["het-women"])
def test_the_herpes_spread_read_as_couples_who_differ_is_one_risk_that_falls_with_the_years(nw, run, profile, pool, system, side, own):
    """`couples_differ`, off unless asked for: with a partner known to have herpes the year's risk is the mean over draws of
    S(T + 1) - S(T) over the mean of 1 - S(T), S(t) = 1 - exp(-hazard x t), the same in every draw. It falls with the years
    together, where the usual reading does not move. Nothing else is read that way: not HIV, not herpes with nothing known, no
    other infection."""
    differ = run.variant(couples_differ=True)
    h = run.group_rates(known_pair(nw, system, side, own, {"hsv2": "positive"}, encounters=150.0), "hsv2").eta[0, 1]
    found = []
    for years in (0.0, 2.0, 10.0):
        sc = known_pair(nw, system, side, own, {"hsv2": "positive"}, encounters=150.0, together=years)
        want = np.mean(np.exp(-h * years) - np.exp(-h * (years + 1))) / np.mean(np.exp(-h * years))
        got, usual = differ.risk(sc), run.risk(sc)
        assert close(got["hsv2"], want, rtol=1e-9) and np.ptp(got["hsv2"]) == 0 and close(got["infections_hsv2"], want, rtol=1e-9)
        assert close(usual["hsv2"], -np.expm1(-h), rtol=1e-9) and np.array_equal(got["hiv"], usual["hiv"]) and np.array_equal(got["chlamydia"], usual["chlamydia"])
        found.append(want)
        for status in ({}, {"hiv": "on_treatment"}):
            other = known_pair(nw, system, side, own, status, encounters=150.0, together=years)
            assert all(np.array_equal(x, run.risk(other)[key]) for key, x in differ.risk(other).items())
    assert found[0] > 1.05 * found[1] > 1.05**2 * found[2]


def test_the_reference_without_casual_partners_keeps_what_is_known_of_a_named_partner(nw, run):
    """`like_for_like` takes your unnamed casual partners out and nothing else: your risk of HIV from a partner on treatment is then
    that of the same couple described without casual partners, status and all."""
    pair = lambda casual: replace(known_pair(nw, "msm", "men", "quarterly", {"hiv": "on_treatment"}, you=dict(partners=5, ongoing=casual)), name=f"like for like {casual}")
    for which in (run, run.simple()):
        bare, without, nothing = which.like_for_like(pair("casual")), which.risk(pair(0.0)), which.risk(replace(pair(0.0), name="nothing known", people=(
            pair(0.0).people[0], replace(pair(0.0).people[1], status=Status()))))
        assert all(np.array_equal(bare[key], without[key]) for key in without) and np.all(bare["hiv"] > nothing["hiv"])
    assert np.all(run.risk(pair("casual"))["hiv"] > run.like_for_like(pair("casual"))["hiv"])


def test_a_known_status_has_no_figure_in_the_steady_reading(nw):
    """`lasting="steady"` counts the years an infection can be passed on in people who do not know: none for a partner who does. The
    other infection of the same partner, described as a population type, has its figure."""
    steady = ScenarioRun(nw, lasting="steady", joint="lumped")
    sc, plain = (typed_pair(nw, "msm", "men", "quarterly", "p2_4", "annual", status=Status(**status)) for status in ({"hsv2": "positive"}, {}))
    assert np.isnan(steady.risk(sc)["hsv2"]).all() and np.array_equal(steady.risk(sc)["hiv"], steady.risk(plain)["hiv"]) and np.isfinite(steady.risk(plain)["hsv2"]).all()
    with pytest.raises(ValueError, match="no rates for hsv2, which person partner is known to have"):
        steady.group_rates(sc, "hsv2")


@pytest.mark.parametrize("name, place, known", [("known_hsv2", "het_women", {"hsv2": "positive"}), ("known_hiv", "msm", {"hiv": "on_treatment"})])
def test_an_input_that_is_a_known_status_is_judged_on_levels_and_a_base_that_carry_it(ds, nw, name, place, known, monkeypatch):
    """`screen` on the file's two inputs that are a partner's status: the largest effect F is taken between the levels with
    their statuses, and the width W, the gap D between the calculations and the reading gap E are those of the base with its
    status, each worked out here from the risks themselves. Without a status every level is the same partner, whose F is 1, and the base's
    risk is that of its reference. The simple calculation, which has a say in the direction, is asked for the same levels, and the
    reading gap for that base: neither shows in the numbers here, so what is asked for is noted."""
    run = ScenarioRun(nw, load(ds), joint="lumped")
    entry = next(x for x in load_inputs(ds) if x.name == name)
    levels, base = [dict(level.scenarios)[place] for level in entry.levels], dict(entry.bases)[place]
    assert base.people[1].status == Status(**known) and len({sc.people[1].status for sc in levels}) == len(levels) >= 3
    risks = [run.risk(sc)[entry.measure] for sc in levels]
    with np.errstate(divide="ignore"):
        effect = max(np.exp(abs(np.log(np.median(y / x)))) for x, y in itertools.combinations(risks, 2))
    r = run.risk(base)[entry.measure] / run.risk(run.scenarios[base.reference])[entry.measure]
    width = np.quantile(r, 0.95) / np.quantile(r, 0.05)
    check, reference = run.simple(), run.scenarios[base.reference]
    one_place = replace(entry, bases=((place, base),))
    row = screen(run, check, one_place).iloc[0]
    assert close([row.F, row.W], [effect, width], rtol=1e-9) and row.F > 1.5 and row.W > 1.5
    gap = np.median(r / (check.risk(base)[entry.measure] / check.risk(reference)[entry.measure]))
    assert close(row.D, np.exp(abs(np.log(gap))), rtol=1e-9) and row["T"] == max(row.W, row.D) and row.direction == "higher"
    asked, given, risk = [], [], check.risk
    monkeypatch.setattr(check, "risk", lambda sc: asked.append(sc) or risk(sc))
    monkeypatch.setattr(sys.modules["safer.scenario.run"], "reading_gap", lambda which, sc: given.append(sc) or reading_gap(which, sc))
    assert screen(run, check, one_place).iloc[0].E == reading_gap(run, base)["E"] == 1 and given == [base] and all(sc in asked for sc in levels)


# ------------------------------------------------------------------------------------------------------------------
# On a population: groups of three to six, the joint chain and the flag for several infections at once
# ------------------------------------------------------------------------------------------------------------------

def chained_in(eq):
    """The infections the joint chain is solved for: the ones that end and can come back unnoticed."""
    return [k for k in eq.pathogens if k in CURABLE or k in HPV_TYPES]


def group_by_hand(nw, run, eq, k, people, encounters, together, tell):
    """`GroupRates`, no seeds, of a curable infection or HPV for the joint chain of you (people[0], on a network behaviour)
    and described people, everyone's outside partners on, built here from the population: each person one state, whose
    infection sits where it enters times how long it stays, ends as their own tests have it (HPV: clears, and is never
    diagnosed), and comes from outside at your any-site rate or a named person's rates by site, summed. Someone whose
    partnerships are all new carries on the day what people like them carry, at any site. encounters, together:
    {(i, j): a year, or years so far}, each partnership once."""
    you, *named = people
    h, sits = across_a_group(nw, eq, k, people, encounters)
    brings = [what_they_bring(nw, run, eq, k, p.side, p, 0.0) for p in named]
    if k in CURABLE:
        courses = [course_of_a_behaviour(nw, eq, k, you.side, you.routine), *(under_tests(nw, eq, k, p.side, p.routine.testing_interval_days) for p in named)]
        rho = [(q / years).sum(0) for q, (years, _) in zip(sits, courses)]
        delta = [(q * found / years).sum(0) for q, (years, found) in zip(sits, courses)]
    else:
        rho, delta = [removal_of(nw, k, you.routine)] * len(people), 0.0
    inflow = [run.outside(k, eq.system, you.side, you.partners, you.routine, in_group=True)["lam_any"], *(their["lam"].sum(0) for their in brings)]
    joins = [all(years == 0 for ends, years in together.items() if i in ends) for i in range(1, len(people))]
    prior = [0.0, *((1 - np.prod(1 - their["today"], axis=0)) * new for their, new in zip(brings, joins))]
    lumped = {(i, j): (sits[j] * hazard).sum(0) for (i, j), hazard in h.items()}
    return make_group(len(people), {(i, j): (lumped[i, j], lumped[j, i]) for i, j in encounters}, rho, delta=delta, inflow=inflow, prior=prior,
                      ages=together, tell=tell, D=nw.D)


def same_group(handed, hand):
    """Whether the rates the run hands the engine for the joint chain are those built by hand, for every person and partnership."""
    return (all(close(getattr(handed, name), getattr(hand, name), rtol=1e-10) for name in ("eta", "rho", "delta", "inflow", "prior"))
            and np.array_equal(handed.age, hand.age, equal_nan=True) and handed.n == hand.n and handed.tell is hand.tell)


def year_of_a_line(rates, d, protected=()):
    """Draw d of you - a - b with the members in `protected` neither catching it nor passing it on, the eight states
    written out: (the chance that you are uninfected today; that you are infected within a year, given that; your
    infections a year, the share of time you are infected and the share of time nobody is, once the arrangement has
    lasted). Today, whoever has a partnership that is not new is at the stationary state of the established part
    by itself, and whoever joins today carries it with their prior."""
    on = np.array([i not in protected for i in range(3)], dtype=float)
    eta, rho, delta, inflow, prior = rates.eta[:, :, d] * np.outer(on, on), rates.rho[:, d], rates.delta[:, d], rates.inflow[:, d] * on, rates.prior[:, d] * on
    chain = lambda members: dense_joint(eta[np.ix_(members, members)], rho[members], delta[members], inflow[members], rates.tell)
    Q, free = chain([0, 1, 2]), [0, 2, 4, 6]                        # the states with you uninfected: neither, a, b, both
    pi = dense_pi(Q)
    you_a, a_b = rates.age[0, 1], rates.age[1, 2]
    if you_a > 0 and a_b > 0:
        p, start = pi[free].sum(), pi[free] / pi[free].sum()
    elif a_b > 0:                                                   # a and b have been together; you join them today, uninfected
        p, start = 1.0, dense_pi(chain([1, 2]))
    else:                                                           # you and a have been together; b joins a today
        before = dense_pi(chain([0, 1]))
        p, has = before[0] + before[2], before[2] / (before[0] + before[2])
        start = np.array([(1 - has) * (1 - prior[2]), has * (1 - prior[2]), (1 - has) * prior[2], has * prior[2]])
    passage = 1 - (start @ expm_series(Q[np.ix_(free, free)])).sum()
    into_you = inflow[0] + np.array([0.0, eta[0, 1], 0.0, eta[0, 1]])
    return p, passage, pi[free] @ into_you, pi[1::2].sum(), pi[0]


@places
def test_a_line_of_threes_first_passage_infections_per_year_and_days_infected_are_eight_states_written_out(nw, lumped, profile, pool, system, side, own):
    """The lumped joint chain. You - a - b, all three with outside partners, a tested every three months and vaccinated against HPV, b never tested
    and vaccinated as a 25-year-old of 2026 is. For the curable infections and HPV: the rates built here from the
    population are the ones the run hands the engine, and first passage, infections per year, days infected and the
    crowding index are those of the eight states of who is infected, written out draw by draw (`year_of_a_line`).

    Together two years, with notification and without; you new to a, with a and b together ten years, where the day starts
    from what a and b hold between them, without you; and b new to a, with you and a together two years, where it
    starts from you and a, given you uninfected, and what people like b carry. For vaccine-type HPV there are four
    cases of who is protected: each counts by its chance and, for first passage, by the chance that you are uninfected
    today in it. Your own protection is the share of people like you, and is not in the index. Notification does nothing
    to HPV."""
    eq = nw.solve(system, "2026")
    s2, tests = eq.st.partner[side], QUARTERLY[system]
    you = Person("you", own, partners=2, side=side)
    a = Person("a", replace(tests, vaccines=("hbv", "hpv")), partners=1, side=s2)
    b = Person("b", replace(tests, testing_interval_days=None), partners=3, side=side)
    for together, tell in (((2.0, 2.0), False), ((2.0, 2.0), True), ((0.0, 10.0), True), ((2.0, 0.0), False)):
        sc = Scenario(f"joint line {system} {side} {together} {tell}", "A line", system, (you, a, b),
                      (Partnership("you", "a", 60.0, "none", together[0]), Partnership("a", "b", 40.0, "none", together[1])), tell=tell)
        risk, parts = lumped.risk(sc), lumped.parts(sc)
        for k in chained_in(eq):
            hand = group_by_hand(nw, lumped, eq, k, (you, a, b), {(0, 1): 60.0, (1, 2): 40.0}, {(0, 1): together[0], (1, 2): together[1]}, tell)
            assert same_group(lumped.group_rates(sc, k), hand), (k, together)
            assert np.all(hand.inflow > 0) and hand.prior.any() == (together[1] == 0), (k, together)
            described = ((side, f"net_{own}"), (s2, strategy_name(a.routine)), (side, strategy_name(b.routine)))
            v0, va, vb = (nw.immune_share(k, system, s, "2026", name) for s, name in described)
            assert all(np.all(v > 0) == (k == "hpv9v") and v.any() == (k == "hpv9v") for v in (v0, va, vb)), k
            chances = {(): (1 - va) * (1 - vb), (1,): va * (1 - vb), (2,): (1 - va) * vb, (1, 2): va * vb}
            for d in (0, nw.D - 1):
                w, *figures = np.transpose([(chance[d], *year_of_a_line(hand, d, gone)) for gone, chance in chances.items() if chance[d] > 0])
                free, passage, per_year, infected, nobody = figures
                within = (w * free) @ passage / (w @ free)
                assert close(parts["first_passage"][k][d], within, rtol=1e-8), (k, together, tell)
                assert close(risk[f"fp_{k}"][d], (1 - v0[d]) * within, rtol=1e-8), (k, together, tell)
                assert close(risk[f"days_infected_{k}"][d], (1 - v0[d]) * 365 * (w @ infected), rtol=1e-8), (k, together, tell)
                assert close(parts["overlap"][k][d], (1 - w @ nobody) / (w @ nobody), rtol=1e-8), (k, together, tell)
                assert (close(risk[f"per_year_{k}"][d], w @ per_year, rtol=1e-8) if k in CURABLE else f"per_year_{k}" not in risk), (k, together, tell)


def protected_cases(nw, sc, k):
    """[(pattern as `group_rates` takes it, (D,) its chance)] of who is protected among the named people of a scenario of
    described people: everyone not protected for an infection without a vaccine."""
    shares = {i: nw.immune_share(k, sc.system, describe.side_of(nw.ds, sc, p), "2026", strategy_name(p.routine)) for i, p in enumerate(sc.people) if i}
    can = [i for i, v in shares.items() if v.any()]
    return [(tuple((i, "protected") for i in gone), np.prod([shares[i] if i in gone else 1 - shares[i] for i in shares], axis=0))
            for r in range(len(can) + 1) for gone in itertools.combinations(can, r)]


def joint_chain_by_the_engine(nw, run, sc, k):
    """(first passage given that you are not protected, your infections a year, the share of time you are infected,
    the odds that anyone is), each (D,), from the engine's joint chain on the arrays `group_rates` gives, over the
    cases of who is protected."""
    hit = free = per_year = infected = nobody = 0.0
    for pattern, w in protected_cases(nw, sc, k):
        rates = run.group_rates(sc, k, pattern)
        p, steady = engine.today(rates)["p"], engine.stationary(rates)
        hit, free = hit + w * p * engine.first_passage(rates), free + w * p
        per_year, infected, nobody = per_year + w * steady["per_year"], infected + w * steady["infected"][0], nobody + w * steady["pi"][0]
    return hit / free, per_year, infected, (1 - nobody) / nobody


@places
def test_run_level_first_passage_and_infections_per_year_are_the_engines_on_the_runs_own_rates(nw, lumped, profile, pool, system, side, own):
    """In the groups of three, four and six of `groups_of_three_to_six`, with notification and without: first passage, infections per
    year, days infected and the crowding index of every curable infection and of HPV are the engine's lumped joint chain on
    the arrays `group_rates` gives. For vaccine-type HPV (three and four people here; six in the next test) every case
    of who is protected among the named people is worked on its own; each counts by its chance and, for first
    passage, by the chance that you are uninfected today in it, and your own protection is the share of people like
    you. HSV-2, HIV and hepatitis B never leave: first passage is the headline. For HPV it is not, in an established
    group. The groups of infections and the sums over the curable ones are put together from their members.

    For the groups of four and six those arrays are themselves the ones built here from the population, for every
    person and partnership in them (the line-of-three test does the same for three)."""
    eq = nw.solve(system, "2026")
    couple = nw.g(f"{COUPLE[system]}_partnership_encounters_per_year", population=nw.side_cfg(system, side)["population"])
    for (name, tell), sc in groups_of_three_to_six(eq, side, own).items():
        risk, parts = lumped.risk(sc), lumped.parts(sc)
        at = {p.name: i for i, p in enumerate(sc.people)}
        encounters = {(at[ps.a], at[ps.b]): couple if ps.encounters == COUPLE[system] else ps.encounters for ps in sc.partnerships}
        together = {(at[ps.a], at[ps.b]): {"new": 0.0, "long": 10.0}.get(ps.together) for ps in sc.partnerships}
        for k in chained_in(eq):
            if len(sc.people) > 3:
                hand = group_by_hand(nw, lumped, eq, k, sc.people, encounters, together, tell)
                assert same_group(lumped.group_rates(sc, k), hand) and np.all(hand.inflow[1:] > 0), (name, k, tell)
                assert [bool(prior.any()) for prior in hand.prior] == [p.name == "n" for p in sc.people], (name, k)
            if k == "hpv9v" and name == "a long line":
                continue                                    # 16 or 32 cases
            first, per_year, infected, odds = joint_chain_by_the_engine(nw, lumped, sc, k)
            share = 1 - nw.immune_share(k, system, side, "2026", f"net_{own}")
            assert len(protected_cases(nw, sc, k)) == (2 ** (len(sc.people) - 1) if k == "hpv9v" else 1) and np.all(first > 0), (name, k)
            assert close(parts["first_passage"][k], first, rtol=1e-10) and close(risk[f"fp_{k}"], share * first, rtol=1e-10), (name, k, tell)
            assert close(risk[f"days_infected_{k}"], share * 365 * infected, rtol=1e-10) and close(parts["overlap"][k], odds, rtol=1e-9), (name, k, tell)
            if k in CURABLE:
                assert close(risk[f"per_year_{k}"], per_year, rtol=1e-10) and np.array_equal(parts["per_year"][k], risk[f"per_year_{k}"]), (name, k, tell)
        assert all(np.array_equal(risk[f"fp_{k}"], risk[k]) for k in ("hsv2", "hiv", "hbv")), name
        assert name != "line" or all(not close(risk[f"fp_{k}"], risk[k], rtol=0.01) for k in HPV_TYPES), tell
        main = [k for k in eq.pathogens if k not in (*HPV_TYPES, "trichomoniasis")]
        for group, members in (("any", eq.pathogens), ("hpv", HPV_TYPES), ("any_ex_hpv_trich", main)):
            assert close(risk[f"fp_{group}"], 1 - np.prod([1 - risk[f"fp_{k}"] for k in members], axis=0), rtol=1e-10), (name, group)
        for total, members in (("", CURABLE), ("_ex_trich", CURABLE[:3])):
            for figure in ("per_year", "days_infected"):
                assert close(risk[figure + total], sum(risk[f"{figure}_{k}"] for k in eq.pathogens if k in members), rtol=1e-12), (name, figure)


def test_six_people_are_evaluated_for_every_infection_within_half_a_minute(nw, monkeypatch):
    """The most a group can be: a line of six MSM, every named man perhaps vaccinated, which makes 32 cases of who is
    protected for hepatitis B and for vaccine-type HPV. At 200 draws all their infections take about 2.5 s on the
    machine this was written on; half a minute is what is allowed. Every figure is a number, every chance is
    between 0 and 1, nobody is infected for more than the year, and vaccine-type HPV, with three sites a man too many for the chain over
    sites, is the lumped joint chain over the 32 cases, which `parts` says; syphilis, with one site a man, keeps the other.
    The engine's lumped functions, which the figures for vaccine-type HPV are held against, are the long run's: that is a second run."""
    eq, fresh, over_sites = nw.solve("msm", "2026"), ScenarioRun(nw), engine.site_chain
    sc = groups_of_three_to_six(eq, "men", "quarterly", most=6)["a long line", True]

    def allowed(rates, *more, **options):
        assert rates.S <= 12, "18 sites would take hours and 4 GB"
        return over_sites(rates, *more, **options)

    monkeypatch.setattr(engine, "site_chain", allowed)
    began = time.perf_counter()
    risk, parts = fresh.risk(sc), fresh.parts(sc)
    assert time.perf_counter() - began < 30
    assert set(risk) == set(describe.output_keys(nw.ds, "msm")) and all(np.all(np.isfinite(v)) and np.all(v >= 0) for v in risk.values())
    assert all(np.all(v <= 1) for key, v in risk.items() if key in (*eq.pathogens, "any", "hpv", "curable") or key.startswith(("fp_", "any_")))
    assert all(np.all(risk[f"days_infected_{k}"] <= 365) and np.all(parts["overlap"][k] > 0) for k in chained_in(eq))
    assert len(protected_cases(nw, sc, "hpv9v")) == 32 and parts["joint"] == {k: "sites" if k == "syphilis" else "lumped: 18 sites, limit 12" for k in chained_in(eq)}
    share = 1 - nw.immune_share("hpv9v", "msm", "men", "2026", "net_quarterly")
    ever = fresh.variant(start="long_run")
    risk, parts = ever.risk(sc), ever.parts(sc)
    first, _, infected, odds = joint_chain_by_the_engine(nw, ever, sc, "hpv9v")
    assert close(risk["fp_hpv9v"], share * first, rtol=1e-10) and close(risk["days_infected_hpv9v"], share * 365 * infected, rtol=1e-10)
    assert close(parts["overlap"]["hpv9v"], odds, rtol=1e-9)


@places
def test_a_scenario_is_flagged_for_the_infections_that_are_often_somewhere_in_the_group(nw, lumped, profile, pool, system, side, own):
    """The flag "overlap: <k>" as the committed rules state it: the median over draws of the odds that the infection is
    somewhere in the group at a random moment is above 0.2.

    Checked with the lumped chain, whose odds have a closed form here. With nobody named the group is you, and the odds are your rate from outside partners times the years an infection
    lasts. Below one partner a year the rate is proportional to the count, so the count at which the median for
    vaccine-type HPV is 0.2 is known: a thousandth above it the scenario is flagged, for that infection only, and a
    thousandth below it not, though among MSM the mean over draws is above 0.2 there too.

    In a group of three between whom nothing passes, all with outside partners, each is infected independently of the
    others, so nobody is for the product of the three shares of time; a named person who is protected is never infected.
    The odds are above those of any one of the three, and the flags are for exactly the infections whose median is above
    0.2, in the system's order. Nobody with outside partners: the infection is never there, and nothing is flagged."""
    eq = nw.solve(system, "2026")
    s2, tests = eq.st.partner[side], QUARTERLY[system]
    at_one = eq.person("hpv9v", side, 1.0, own)["lam_any"] / removal_of(nw, "hpv9v", own)
    just = 0.2 / np.median(at_one)
    assert just < 0.99 and (system != "msm" or np.mean(at_one * just) > 0.21)
    below, above = (lumped.parts(dating(system, side, own, float(just * factor))) for factor in (0.999, 1.001))
    assert below["flags"] == [] and above["flags"] == ["overlap: hpv9v"]
    assert close(above["overlap"]["hpv9v"], at_one * just * 1.001, rtol=1e-10)

    you, a = Person("you", own, partners=15, side=side), Person("a", tests, partners=2, side=s2)
    b = Person("b", replace(tests, testing_interval_days=None), partners=30, side=side)
    apart = Scenario(f"three apart {system} {side}", "A line", system, (you, a, b),
                     (Partnership("you", "a", 1e-9, "none", "years"), Partnership("a", "b", 1e-9, "none", "years")), tell=False)
    parts, want = lumped.parts(apart), []
    for k in chained_in(eq):
        rates = group_by_hand(nw, lumped, eq, k, (you, a, b), {(0, 1): 1e-9, (1, 2): 1e-9}, {(0, 1): 2.0, (1, 2): 2.0}, False)
        odds = rates.inflow / rates.rho                                                         # (3, D) each person's own
        protected = [np.zeros(nw.D), *(nw.immune_share(k, system, s, "2026", strategy_name(p.routine)) for s, p in ((s2, a), (side, b)))]
        nobody = np.prod([v + (1 - v) / (1 + x) for v, x in zip(protected, odds)], axis=0)
        index = (1 - nobody) / nobody
        assert close(parts["overlap"][k], index, rtol=1e-6) and np.all(index > odds[0]) and abs(np.median(index) - 0.2) > 1e-4, k
        want += [k] if np.median(index) > 0.2 else []
    assert flagged_as("overlap", parts) == want and set(HPV_TYPES) <= set(want) and len(want) < len(chained_in(eq))

    closed = lumped.parts(described_pair(nw, system, side, own, tests, 0))
    assert not any(closed["overlap"][k].any() for k in chained_in(eq)) and closed["flags"] == []


def test_an_infection_the_reading_has_no_figure_for_is_not_flagged(nw):
    """With `lasting="steady"` HPV has no figure in a pair with a described partner: the crowding index is nan in every draw,
    which is not above 0.2, and nothing warns. The curable infections keep their index and their flag: chlamydia in
    an untested heterosexual pair in which he has thirty partners a year."""
    sc = described_pair(nw, "het", "women", "unscreened", Prevention(condoms="realistic"), 30)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        parts = ScenarioRun(nw, lasting="steady", joint="lumped").parts(sc)
    assert all(np.all(np.isnan(parts["overlap"][k])) for k in HPV_TYPES) and np.median(parts["overlap"]["chlamydia"]) > 0.2
    assert "chlamydia" in flagged_as("overlap", parts) and not set(HPV_TYPES) & set(flagged_as("overlap", parts))


# ------------------------------------------------------------------------------------------------------------------
# On a population: the simple calculation of a named group
# ------------------------------------------------------------------------------------------------------------------

def surveyed(nw, eq, k, side):
    """An average person on `side`, from the dataset's readings the strategy model uses: ((X, D) the share who carry
    infection k at each site, 0 at a site no survey covers, (D,) the share of carriers who do not know), as shares of
    the people whom no vaccination protects."""
    pop, m, comps = nw.side_cfg(eq.system, side)["population"], nw.model, eq.comps[k][side]
    unprotected = 1 - nw.population_immune_share(k, eq.system, side, "2026")
    if k not in CURABLE and k not in HPV_TYPES:                                 # surveys count everyone who carries it; `partner_prevalence`, those who do not know
        total = nw.total_prevalence(k, "2026", pop)
        return total[None] / unprotected, m.partner_prevalence(k, "2026", pop) / total
    if eq.system == "msm" and len(comps) > 1:
        # a site's survey is filed under an act in which a partner catches the infection from there
        catches = {"urethral": "anal_receptive", "rectal": "anal_insertive", "pharyngeal": "fellatio_receiving"}
        found = [m.partner_prevalence(k, "2026", pop, act=catches[x]) for x in comps]
    else:
        found = [m.partner_prevalence(k, "2026", pop) if x in ("any", "cervicovaginal", "urethral") else np.zeros(nw.D) for x in comps]
    return np.stack(found) / unprotected, np.ones(nw.D)


def simple_partner(nw, eq, k, side, strategy, profile=None):
    """(X, D) infections that one outside partner brings to each site of someone on `side`, in the strategy model. `profile`:
    their acts, the side's own unless given."""
    cfg = nw.side_cfg(eq.system, side)
    P, by_site = nw.model.per_partner_risk_by_site(k, "2026", profile or cfg["profile"], cfg["partner_pool"], strategy)
    return P[None] if len(eq.comps[k][side]) == 1 else np.stack([by_site[x] for x in eq.comps[k][side]])


@places
def test_a_named_partner_in_the_simple_calculation_is_an_average_person_whose_partners_add_equally(nw, lumped, profile, pool, system, side, own):
    """What a named partner brings in the simple calculation, written out from the strategy model's own figures. From
    outside: their partners a year times what one of them brings to each site, whatever the activity classes say, so
    five times as much with ten partners as with two. What they carry: the survey's figure for their side, less those who know,
    whatever their partner count, routine or population type; divided, like the network calculation's, by the share of
    the side that no vaccination protects. After a negative test: of a curable infection, what the test missed and what has
    come since, at the rate they caught it until they joined (five partners a year, stated, against two now); of HIV,
    what came since a window period before the test; the rest is not looked for.

    A new pair is then its closed form: each curable infection they brought or catch reaches you with chance x / (1 + x);
    herpes, brought and caught, as in `reached_by`. First passage, infections per year and days infected are the
    engine's lumped joint chain on those rates. A population type is read as someone with the class's partner count, and with no
    unnamed ongoing partners. A partner with acts of his own (MSM, receptive only, with you insertive only) catches what
    those acts bring, not yours."""
    eq, second = nw.solve(system, "2026"), lumped.simple()
    s2, tests, strategy = eq.st.partner[side], QUARTERLY[system], strategy_name(QUARTERLY[system])
    untested, tested = (described_pair(nw, system, side, own, tests, 2, together="new", partners_before=5, **more)
                        for more in ({}, {"status": Status(tested_days_ago=30)}))
    many = described_pair(nw, system, side, own, tests, 10, together="new")
    cls, behaviour = eq.st.classes[-2], eq.st.behaviours[s2][-1]
    whole, alone = (typed_pair(nw, system, side, own, cls, behaviour, together="new", **more) for more in ({}, {"partners": 0}))
    of_type = eq.st.partners[s2][eq.st.classes.index(cls)]
    parts, after, more_partners, by_type, closed = (second.parts(sc) for sc in (untested, tested, many, whole, alone))
    risk = second.risk(untested)
    for k in eq.pathogens:
        (carry, unaware), each = surveyed(nw, eq, k, s2), simple_partner(nw, eq, k, s2, strategy)
        stock, flow = carry * unaware, 2 * each * (1 - carry)
        left = np.exp(-(5 * each + 1 / under_tests(nw, eq, k, s2, 91)[0]) * 30 / 365) if k in CURABLE else None
        if k in CURABLE:
            finds = np.stack([nw.test_sensitivity(k, system, s2, x, "2026") for x in eq.comps[k][s2]])
            retested = stock * (1 - finds * left)
        elif k == "hiv":
            retested = stock * -np.expm1(-(30 / 365 + nw.g("hiv_test_window_days", "hiv") / 365) / years_to_hiv_diagnosis(nw, "quarterly"))
        else:
            retested = stock
        in_type = simple_partner(nw, eq, k, s2, f"net_{behaviour}") * of_type * (1 - carry)
        for y in range(len(carry)):
            seed, later, busier, typical, once = (p["seeds"][k][y] for p in (parts, after, more_partners, by_type, closed))
            assert close(seed["stock"], stock[y], rtol=1e-10) and close(seed["flow"], flow[y], rtol=1e-10), k
            assert close(later["stock"], retested[y], rtol=1e-10) and np.array_equal(later["flow"], seed["flow"]), k
            assert np.array_equal(busier["stock"], seed["stock"]) and close(busier["flow"], 5 * seed["flow"], rtol=1e-12), k
            assert close(typical["stock"], stock[y], rtol=1e-10) and close(typical["flow"], in_type[y], rtol=1e-10), k
            assert np.array_equal(once["stock"], typical["stock"]) and not once["flow"].any(), k
        assert flow.any() and stock.any() and (np.all(retested <= stock) and (retested < stock).any()) == (k in CURABLE or k == "hiv"), k
        assert close(second.group_rates(untested, k).inflow[1], 2 * each.sum(0), rtol=1e-12), k

        h = -nw.log_escape(k, system, side, "2026", eq._recipient(own), 0.0, encounters=1, any_site=True)[0] * nw.g("ongoing_encounters_per_year")
        if k in CURABLE:
            x = h * under_tests(nw, eq, k, s2, 91)[0]
            want = (flow * x / (1 + x)).sum(0) - np.log1p(-stock * x / (1 + x)).sum(0)
        elif k == "hsv2":
            reached, during = reached_by(h[0], np.zeros(nw.D), 1.0)
            want = -np.log1p(-stock[0] * reached) + flow[0] * during
        else:
            continue
        assert close(parts["group"][k], want, rtol=1e-9) and not parts["new"][k].any(), k
    for k in chained_in(eq):
        first, per_year, infected, odds = joint_chain_by_the_engine(nw, second, untested, k)
        share = 1 - nw.immune_share(k, system, side, "2026", f"net_{own}")
        assert close(risk[f"fp_{k}"], share * first, rtol=1e-10) and close(risk[f"days_infected_{k}"], share * 365 * infected, rtol=1e-10), k
        assert close(parts["overlap"][k], odds, rtol=1e-9) and (k not in CURABLE or close(risk[f"per_year_{k}"], per_year, rtol=1e-10)), k

    if system == "msm":
        receptive = second.parts(described_pair(nw, system, side, tests, tests, 2, together="new", you={"profile": "insertive_anal"}, profile="receptive_anal"))["seeds"]
        for k in eq.pathogens:
            carry, _ = surveyed(nw, eq, k, s2)
            theirs, usual = (2 * simple_partner(nw, eq, k, s2, strategy, acts) * (1 - carry) for acts in ("receptive_anal", None))
            assert close(np.stack([seed["flow"] for seed in receptive[k]]), theirs, rtol=1e-10) and not close(theirs, usual, rtol=0.01), k


@places
def test_the_two_calculations_share_their_group_tables_and_agree_where_nothing_comes_in(nw, forever, profile, pool, system, side, own):
    """The simple calculation changes where infections come from and nothing else. What the engine makes of a group's
    hazards is worked out once for both runs: the second one adds no table, and every seed's reach, carry and path is the
    same array. In a closed group no curable infection comes in, and in the long run every figure for one is exactly
    zero in both: neither calculation makes up an inflow. After ten years there is something left of what the people brought, which is each
    calculation's own; lasting infections, brought long ago, differ, by what the partner carried on joining. In the same group
    with outside partners the curable ones differ too."""
    eq, mine = nw.solve(system, "2026"), ScenarioRun(nw)
    other = mine.simple()
    assert other._tables is mine._tables and other._H is mine._H and other.variant(couple_budget=None)._tables is mine._tables
    s2, tests = eq.st.partner[side], QUARTERLY[system]

    def line(partners, together):
        return Scenario(f"two calculations {system} {side} {partners} {together}", "A line", system,
                        (Person("you", own, side=side), Person("a", tests, partners=partners, side=s2), Person("b", tests, partners=partners, side=side)),
                        (Partnership("you", "a", "ongoing", "none", together), Partnership("a", "b", "ongoing", "none", "long")), tell=False)

    keys = [key for key in describe.output_keys(nw.ds, system) if any(k in key for k in (*CURABLE, "curable", "per_year"))]
    for sc in (line(0, "long"), line(2, "long"), line(2, "new")):
        first, known = mine.risk(sc), {key: {name: x.copy() for name, x in table.items()} for key, table in mine._tables.items()}
        second = other.risk(sc)
        assert set(mine._tables) == set(known) and all(np.array_equal(mine._tables[key][name], x) for key, table in known.items() for name, x in table.items())
        for k in eq.pathogens:
            for one, two in zip(mine.parts(sc)["seeds"][k], other.parts(sc)["seeds"][k]):
                assert all(np.array_equal(one[name], two[name]) for name in ("reach", "carry", "path") if name in one) and (k == "hiv" or one["reach"].any()), k
        if sc.people[1].partners == 0:
            assert not any(which.risk(sc)[key].any() for which in (forever, forever.simple()) for key in keys)
            assert all(np.all(first[key] > 0) and np.all(second[key] > 0) for key in ("chlamydia", "per_year"))
            assert not close(first["per_year"], second["per_year"], rtol=0.01)
        else:
            assert all(not close(first[k], second[k], rtol=0.01) for k in eq.pathogens if k in CURABLE)
        assert not close(first["hsv2"], second["hsv2"], rtol=0.01)
    # a run that reads lasting infections another way shares the hazards and not what was made of them
    still = mine.variant(lasting="history_no_removal", joint="lumped").risk(line(2, "long"))["hpv_other"]
    assert np.array_equal(still, ScenarioRun(nw, lasting="history_no_removal", joint="lumped").risk(line(2, "long"))["hpv_other"])
    assert not close(still, mine.risk(line(2, "long"))["hpv_other"], rtol=0.01)


# ------------------------------------------------------------------------------------------------------------------
# The rules for reading the results (docs/scenario_model.md)
# ------------------------------------------------------------------------------------------------------------------

class MadeUp:
    """What the rules ask of a `ScenarioRun`, returning given arrays: {scenario's name: {key of `risk`: (D,)}}. alike: the same for
    a scenario without your unnamed ongoing partners, where that differs. variants: {options: another MadeUp}."""

    def __init__(self, figures, scenarios=(), alike=None, parts=None, variants=None):
        self.figures, self.scenarios = figures, {sc.name: sc for sc in scenarios}
        self.alike, self.made_parts, self.variants = alike or {}, parts or {}, variants or {}
        self.couple_budget = 5.0

    def risk(self, sc):
        return {key: x.copy() for key, x in self.figures[sc.name].items()}

    def metrics(self, sc, partners=None):
        return self.risk(sc)

    def like_for_like(self, sc):
        return self.alike.get(sc.name) or self.risk(sc)

    def parts(self, sc):
        return self.made_parts[sc.name]

    def variant(self, **options):
        return self.variants[tuple(sorted(options.items()))]


def made_up(name, ongoing=0.0, reference=None, measure="infections_ex_hpv_trich"):
    return Scenario(name, name, "msm", (Person("you", "quarterly", partners=2, ongoing=ongoing),), measure=measure, reference=reference)


STEPS = np.linspace(-1, 1, 201)             # 201 draws; a quantity m * w**STEPS has median m and 90% interval m * w**-0.9 to m * w**0.9


def test_the_verdict_table():
    """Every row of the committed verdict table, on made-up draws whose ratio has a known median m and 90% interval m / w to
    m x w. The band is 1.1 either side of 1: 1.02 against 0.98 is "about the same", not "cannot say". An interval that
    crosses 1 in either calculation makes a shared direction "likely". From the network calculation alone the verdict is
    its own direction and interval."""
    level = np.exp(np.random.default_rng(1).normal(size=201))               # b's figure, any: the ratio is taken draw by draw
    a, b = made_up("a"), made_up("b")
    of = lambda m, w: MadeUp({"a": {"infections_ex_hpv_trich": level * m * w ** (STEPS / 0.9)}, "b": {"infections_ex_hpv_trich": level}})
    narrow, wide = 1.05, 3.0
    for network, simple, want in (
            ((1.0, 1.0), (1.0, 1.0), "about the same"), ((1.02, narrow), (0.98, narrow), "about the same"), ((1.09, wide), (0.92, wide), "about the same"),
            ((0.5, narrow), (0.5, narrow), "lower"), ((0.5, wide), (0.5, narrow), "likely lower"), ((0.5, narrow), (0.5, wide), "likely lower"),
            ((2.0, narrow), (2.0, narrow), "higher"), ((2.0, wide), (2.0, narrow), "likely higher"), ((2.0, narrow), (2.0, wide), "likely higher"),
            ((0.9, narrow), (1.11, narrow), "cannot say"), ((2.0, narrow), (0.5, narrow), "cannot say"), ((2.0, wide), (0.5, wide), "cannot say"),
            ((1.0, narrow), (0.5, narrow), "lower or about the same"), ((0.5, narrow), (1.0, narrow), "lower or about the same"),
            ((1.09, narrow), (2.0, narrow), "higher or about the same"), ((2.0, narrow), (0.92, narrow), "higher or about the same"),
            ((0.5, narrow), None, "lower"), ((0.5, wide), None, "likely lower"), ((1.0, wide), None, "about the same"),
            ((2.0, wide), None, "likely higher"), ((2.0, narrow), None, "higher")):
        got = compare(of(*network), a, b, check=None if simple is None else of(*simple))
        assert got["verdict"] == want and got["calculations"] == ("network only" if simple is None else "both"), (network, simple)
        for name, figures in (("network", network), ("network_like", network), ("simple", simple)):
            m, w = figures or (np.nan, np.nan)
            assert np.allclose([got[f"{name}_ratio_{q}"] for q in ("median", "p05", "p95")], [m, m / w, m * w], rtol=1e-12, equal_nan=True), name
    assert compare(of(0.5, narrow), a, b)["metric"] == "infections_ex_hpv_trich" and compare(of(0.5, narrow), a, b)["network_p_a_better"] == 1.0
    # on another measure than a's own, when asked
    both = MadeUp({"a": {"infections_ex_hpv_trich": level, "infections": 3 * level}, "b": {"infections_ex_hpv_trich": level, "infections": level}})
    got = compare(both, a, b, "infections", check=both)
    assert got["metric"] == "infections" and got["verdict"] == "higher"
    assert close([got[f"{name}_ratio_median"] for name in ("network", "network_like", "simple")], 3.0, rtol=1e-12)


def test_a_comparison_without_a_ratio_is_not_applicable_and_a_simple_one_without_a_ratio_is_left_out():
    """The guards of the verdict rule. A measure that is zero in every draw in both scenarios, or in the reference alone, has
    no finite ratio: the verdict is "not applicable", nothing raises, and the numbers are nan. Where only the simple
    calculation has none, the verdict is the network's and says so. Draws without a finite ratio are left out of the rest."""
    a, b, key = made_up("a"), made_up("b"), "infections_ex_hpv_trich"
    some, none = np.linspace(1.0, 2.0, 201), np.zeros(201)
    of = lambda x, y: MadeUp({"a": {key: x}, "b": {key: y}})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for x in (none, some):
            got = compare(of(x, none), a, b, check=of(some, 2 * some))
            assert got["verdict"] == "not applicable" and all(np.isnan(got[f"network_{q}"]) for q in ("ratio_median", "ratio_p95", "diff_median", "p_a_better"))
            assert got["simple_ratio_median"] == 0.5
            got = compare(of(some, 2 * some), a, b, check=of(x, none))
            assert got["verdict"] == "lower" and got["calculations"] == "network only", x
            assert all(np.isnan(value) for name, value in got.items() if name.startswith("simple_")) and got["network_ratio_median"] == 0.5
        half = np.where(STEPS < 0, 0.0, some)
        assert compare(of(3 * half, half), a, b)["network_ratio_median"] == 3.0


def test_the_verdict_for_msm_takes_direction_and_interval_from_the_reference_without_his_casual_partners():
    """Against the reference man with casual partners the headline ratio is 0.6 in every draw, clearly lower. Against him without
    them it is 1.5, as in the simple calculation: the verdict is "higher", and the headline ratio is still reported.
    The interval is that comparison's too: where it crosses 1 the verdict is "likely higher". A scenario that has unnamed
    partners itself is judged on the network calculation alone, whatever the simple one says. By the letter of the
    committed rule that is still against the reference without his, so the verdict can go against the headline ratio."""
    key, level = "infections_ex_hpv_trich", np.linspace(1.0, 2.0, 201)
    b = made_up("b", ongoing="casual")
    for w, want in ((1.0, "higher"), (3.0, "likely higher")):
        network = MadeUp({"a": {key: 0.6 * level}, "b": {key: level}}, alike={"b": {key: 0.4 * level * w ** STEPS}})
        for simple, a, verdict, calculations in ((1.5, made_up("a"), want, "both"), (0.5, made_up("a"), "cannot say", "both"),
                                                 (0.5, made_up("a", ongoing="casual"), want, "network only")):
            got = compare(network, a, b, check=MadeUp({"a": {key: simple * level}, "b": {key: level}}))
            assert (got["verdict"], got["calculations"]) == (verdict, calculations), (w, simple)
            assert close(got["network_ratio_median"], 0.6, rtol=1e-12) and close(got["network_like_ratio_median"], 1.5, rtol=1e-12)
            assert close(got["simple_ratio_median"], simple, rtol=1e-12)
            # he is the lower in every draw against the reference as written, and against the other only where that ratio is below 1
            assert got["network_p_a_better"] == 1.0 and close(got["network_like_p_a_better"], np.mean(1.5 < w ** STEPS), rtol=1e-12)


def judged(run, check, levels, *, base=None, measure="infections_ex_hpv_trich", places=("here",)):
    """The one row of `screen` for an input whose levels are {name: made-up scenario's name} in one place."""
    entry = Input("made up", measure, tuple((place, base or made_up("base", reference="ref")) for place in places),
                  tuple(Level(name, tuple((place, made_up(of)) for place in places)) for name, of in levels.items()))
    return screen(run, check, entry).iloc[0]


def test_the_screening_statistics_handle_a_zero_level():
    """`screen` and `threshold` on given arrays. The levels' measure is 0, 1, 1.2 and 3 times a common factor, so with the zero
    level F is infinite and the input stays under both rules; among the others F is 3, and on them alone it is judged on
    that. W is the width of the 90% interval on the base scenario's ratio over the draws in which it is finite (the
    reference is 0 in 8 draws of 201). D is the median of the per-draw ratios of the two calculations' ratios, against the
    reference without unnamed partners: here 1.3, where the ratio of two medians is another number and the headline's own
    reference would give 1.54. Both readings of the base are zero in every draw, so E is 1.

    Where the simple calculation is 0 in every draw there is no D: the input is not judged under T, whatever its levels, the
    owner's column is still filled, and nothing raises. Fewer than nine tenths of the draws are as good as none, for D
    and for W, and without W there is no outcome under either rule.

    Two levels that are both zero are one level, with no effect between them. A level that is zero in most draws but not all has a
    median ratio of 0 to any other, and so an infinite effect, whichever of the two is listed first; the direction turns with the order."""
    key, rng = "infections_ex_hpv_trich", np.random.default_rng(2)
    level = np.exp(rng.normal(size=201))
    zero, mostly = rng.permutation(201) < 8, np.arange(201) < 120
    r, apart = 0.5 * 1.1 ** rng.permutation(STEPS), np.exp(rng.normal(size=201) * 0.2)          # the base over its reference; network over simple
    apart *= 1.3 / np.median(apart[~zero])
    nobody_there = np.where(zero, 0.0, level)
    ref, nothing = made_up("ref", ongoing="casual"), {"new": {}, "group_lumped": {}, "susceptible": {}}

    def run(base, reference=nobody_there, alike=None):
        figures = {"zero": 0 * level, "rarely": np.where(mostly, 0.0, level), "one": level, "near": 1.2 * level, "three": 3 * level, "base": base, "ref": reference}
        return MadeUp({name: {key: x, "any_ex_hpv_trich": 0 * level, "fp_any_ex_hpv_trich": 0 * level} for name, x in figures.items()}, [ref],
                      alike=None if alike is None else {"ref": {key: alike}}, parts={"base": nothing, "ref": nothing})

    network, simple = run(r * level, alike=nobody_there / 2), run(2 * r * level / apart)
    levels = {"none": "zero", "some": "one", "more": "near", "most": "three"}
    low, high = np.quantile(r[~zero], (0.05, 0.95))
    assert not close(np.median(2 * r[~zero]) / np.median((2 * r / apart)[~zero]), 1.3, rtol=1e-3)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        row = judged(network, simple, levels)
        assert close(row.W, high / low, rtol=1e-12) and close(row.D, 1.3, rtol=1e-12) and row["T"] == row.D and row.W_draws == row.D_draws == 193 / 201
        assert row.F == np.inf and close(row.F_nonzero, 3.0, rtol=1e-12) and row.owner == row.strict == "stays" and row.E == 1.0 and row.equal == ()
        assert row.owner_levels == row.strict_levels == (("none",), ("some",), ("more",), ("most",))           # 1.2 is above both square roots
        row = judged(network, simple, {name: of for name, of in levels.items() if of != "zero"})
        assert close(row.F, 3.0, rtol=1e-12) and row.F_nonzero == row.F and row.owner == row.strict == "stays"
        row = judged(network, simple, {"none": "zero", "nobody": "zero", "some": "one", "most": "three"})
        assert row.owner_levels == row.strict_levels == (("none", "nobody"), ("some",), ("most",)) and row.equal == (("none", "nobody"),)
        assert row.F == np.inf and close(row.F_nonzero, 3.0, rtol=1e-12) and judged(network, simple, {"none": "zero", "nobody": "zero"}).F == 1.0
        for some, way in ((("rarely", "one"), "higher"), (("one", "rarely"), "lower")):
            row = judged(network, simple, {of: of for of in some})
            assert row.F == row.F_nonzero == np.inf and row.owner == row.strict == "stays" and row.direction == way
            assert row.owner_levels == row.strict_levels == ((some[0],), (some[1],))

        few = np.where(rng.permutation(201) < 21, 0.0, level)                                   # 180 draws of 201 left, under nine tenths
        for absent, share in ((run(0 * level), 0.0), (run(r * level, reference=few), None)):
            for some, owner in ((levels, "stays"), ({"some": "one", "most": "three"}, "stays"), ({"some": "one"}, "fixed")):
                row = judged(network, absent, some)
                assert np.isnan(row.D) and np.isnan(row["T"]) and row.strict == "not judged" and row.strict_levels == ()
                assert close(row.W, high / low, rtol=1e-12) and row.owner == owner and (row.D_draws == share if share == 0 else 0.8 < row.D_draws < 0.9), some
        row = judged(run(r * level, reference=few), simple, levels)
        assert np.isnan(row.W) and row.W_draws == 180 / 201 and row.owner == row.strict == "not judged"


def test_the_share_of_what_perfect_notification_does():
    """(none - some) / (none - perfect) in each draw. Left out where perfect notification takes off less than a tenth of the days (exactly a tenth stays in),
    takes off nothing or adds some, and where there are no days at all. The share can be below 0 and above 1."""
    days = dict(none=[100, 100, 100, 100, 100, 100, 0, 100], some=[70, 40, 95, 95, 100, 90, 0, 110], perfect=[40, 0, 90, 91, 100, 120, 0, 50])
    run = MadeUp({name: {"days_infected_ex_trich": np.array(x, float), "days_infected_chlamydia": np.array(x[::-1], float)} for name, x in days.items()})
    three = [made_up(name) for name in days]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got, other = share_of_perfect(run, *three), share_of_perfect(run, *three, "days_infected_chlamydia")
    np.testing.assert_allclose(got, [0.5, 0.6, 0.5, np.nan, np.nan, np.nan, np.nan, -0.2], rtol=1e-12)
    np.testing.assert_array_equal(got, other[::-1])


def test_every_row_of_the_rule_for_inputs():
    """The committed table on made-up numbers. The base scenario's ratio is the same up to a 90% interval of width W = 4 in the
    network calculation, and the two calculations are a factor D = 9 apart, so T = 9: an input stays above 4 under the
    owner's rule and above 9 under T, has two levels, its first and its last, above 2 and above 3, and is fixed at or
    below that. F is the largest factor between any two levels, not that between the first and the last, whichever way
    it goes. Of an input that stays, a level is merged with the one before it when the two are less than the square
    root apart, so a run of small steps is one level however far its ends are apart. Where the calculations go
    opposite ways from the first level to the last, each beyond 1.1, the input is "cannot say" under both rules;
    where one of them stays within the band it is not. Levels that give the same numbers are named. Levels are merged on
    the network calculation, like F, and every factor is a median of per-draw ratios, not a ratio of medians."""
    key = "infections_ex_hpv_trich"
    level = np.exp(np.random.default_rng(3).normal(size=201))
    ref = made_up("ref")
    sizes = [1.0, 1.05, 1.5, 1.9, 2.1, 2.5, 3.1, 3.5, 4.2, 5.0, 8.0, 9.5, 12.0]
    name = lambda x: f"x{x}"

    def runs(simple_goes=lambda x: x):
        network = {name(x): {key: x * level} for x in sizes} | {"base": {key: level * 4 ** (STEPS / 1.8)}, "ref": {key: level}}
        for sc in ("base", "ref"):
            network[sc].update(any_ex_hpv_trich=level * 0, fp_any_ex_hpv_trich=level * 0)
        simple = {name(x): {key: simple_goes(x) * level} for x in sizes} | {"base": {key: level * 4 ** (STEPS / 1.8) / 9}, "ref": {key: level}}
        nothing = {"new": {}, "group_lumped": {}, "susceptible": {}}
        return MadeUp(network, [ref], parts={"base": nothing, "ref": nothing}), MadeUp(simple, [ref])

    network, simple = runs()
    row = lambda *xs, check=simple: judged(network, check, {f"level {i}": name(x) for i, x in enumerate(xs)})
    for x, owner, strict in ((1.05, "fixed", "fixed"), (1.9, "fixed", "fixed"), (2.1, "two levels", "fixed"), (3.1, "two levels", "two levels"),
                             (4.2, "stays", "two levels"), (8.0, "stays", "two levels"), (9.5, "stays", "stays")):
        for xs in ((1.0, x), (x, 1.0), (1.0, x, 1.0)):                      # up, down, and there and back
            got = row(*xs)
            assert close([got.F, got.W, got.D, got["T"]], [x, 4.0, 9.0, 9.0], rtol=1e-10), xs
            assert (got.owner, got.strict) == (owner, strict), xs
            for said, left in ((owner, got.owner_levels), (strict, got.strict_levels)):
                ends = (("level 0",), (f"level {len(xs) - 1}",))
                assert left == {"fixed": (), "two levels": ends, "stays": tuple((f"level {i}",) for i in range(len(xs)))}[said], xs

    # steps of 1.5, 1.7, 3.2 and 1.5: the third alone is above 2, and above 3; then steps of 2.5, 1.4 and 2.7, two above 2 and none above 3
    got = row(1.0, 1.5, 2.5, 8.0, 12.0)
    assert got.owner_levels == got.strict_levels == (("level 0", "level 1", "level 2"), ("level 3", "level 4"))
    got = row(1.0, 2.5, 3.5, 9.5)
    assert got.owner_levels == (("level 0",), ("level 1", "level 2"), ("level 3",)) and got.strict_levels == (("level 0", "level 1", "level 2", "level 3"),)
    assert row(1.0, 1.5, 2.5, 5.0).equal == () and row(1.0, 1.5, 1.0, 1.5).equal == (("level 0", "level 2"), ("level 1", "level 3"))

    _, down = runs(lambda x: 1 / x)
    _, hardly = runs(lambda x: 1 / x ** 0.02)
    for xs, way in (((1.0, 9.5), "higher"), ((9.5, 1.0), "lower"), ((1.0, 1.05), "same")):
        assert row(*xs).direction == way == row(*xs, check=hardly).direction
        got = row(*xs, check=down)
        assert got.direction == ("same" if way == "same" else "cannot say") and (got.owner, got.strict) == (("fixed",) * 2 if way == "same" else ("cannot say",) * 2)
        assert got.owner_levels == () and close(got.F, max(xs), rtol=1e-10)
    # steps the simple calculation takes for small ones, all below 2, are still the network's steps
    _, flatter = runs(lambda x: x ** 0.3)
    got = row(1.0, 1.5, 2.5, 8.0, 12.0, check=flatter)
    assert got.owner_levels == got.strict_levels == (("level 0", "level 1", "level 2"), ("level 3", "level 4"))
    # a level 1.05 times the first in the 101 draws in which that is not below its median, and 100 times in the rest
    skewed = level * np.where(level >= np.median(level), 1.05, 100.0)
    assert np.median(skewed) > 3 * np.median(level)
    for calculation in (network, simple):
        calculation.figures["skewed"] = {key: skewed}
    got = judged(network, simple, {"first": "x1.0", "skewed": "skewed"})
    assert close(got.F, 1.05, rtol=1e-12) and got.direction == "same" and got.owner == "fixed"
    got = judged(network, simple, {"first": "x1.0", "skewed": "skewed", "last": "x9.5"})
    assert got.owner == got.strict == "stays" and got.owner_levels == got.strict_levels == (("first", "skewed"), ("last",))
    # on the lines themselves: more than the square root is two levels, more than the limit stays; less than the square root is merged
    assert [outcome(F, 4.0) for F in (2.0, 2.001, 4.0, 4.001)] == ["fixed", "two levels", "two levels", "stays"]
    assert _levels_left(("one", "two"), (level, 2 * level), 4.0, "stays") == (("one",), ("two",))
    # the last level against the first, not the largest effect against the smallest
    assert row(1.0, 9.5, 1.05, check=down).direction == "same" and row(1.0, 9.5, 1.05, check=down).owner == "stays"


def test_an_input_is_judged_place_by_place_on_the_levels_each_place_has_and_with_each_levels_own_settings():
    """An input with three levels, one of which exists in one place only: a row for each place, and only the levels it has, in
    order. Each place has a base scenario and a reference of its own, and its W, D and reading gap are theirs: 4, 9 and 1.5 here, 2, 5
    and 3 there. Judged on another measure than its base's own, an input has that measure's W and D (3 and 1.5 here, 6 and
    1.2 there), which change what becomes of it, and no reading gap. A level that is a setting of the calculation is
    evaluated by a run with that setting, in both calculations; one with the run's own setting (a budget of five) by
    the run itself. An input of the simulation is refused, and so is a base without a reference, or whose reference the
    run does not have, by name."""
    key, other = "infections_ex_hpv_trich", "infections_hsv2"
    level = np.linspace(1.0, 2.0, 201)
    p = lambda x: -np.expm1(-x * level)
    wide = lambda w: level * w ** (STEPS / 1.8)                             # over `level`, a ratio whose 90% interval has width w
    bases = tuple((place, made_up(f"base {place}", reference=f"ref {place}")) for place in ("here", "there"))
    refs = [made_up(f"ref {place}") for place in ("here", "there")]
    nothing = {"new": {}, "group_lumped": {}, "susceptible": {}}
    parts = {sc.name: nothing for sc in (*refs, *(sc for _, sc in bases))}
    sizes = {"one": 1.0, "two": 2.0, "seven": 7.0}

    def figures(d_here, d_there, other_here, other_there):
        """The network calculation's with every argument 1; each argument is the factor D by which the simple one's ratio is smaller."""
        out = {name: {key: x * level, other: x * level} for name, x in sizes.items()}
        for place, W, d, other_W, other_d, first in (("here", 4, d_here, 3, other_here, 0.3), ("there", 2, d_there, 6, other_there, 0.6)):
            out[f"ref {place}"] = {key: level, other: level, "any_ex_hpv_trich": p(0.1), "fp_any_ex_hpv_trich": p(0.1)}
            out[f"base {place}"] = {key: wide(W) / d, other: wide(other_W) / other_d, "any_ex_hpv_trich": p(0.2), "fp_any_ex_hpv_trich": p(first)}
        return out

    network, simple = (MadeUp(figures(*apart), refs, parts=parts, variants={(("couple_budget", None),): MadeUp({"base here": {key: x * wide(4)}})})
                       for apart, x in (((1, 1, 1, 1), 3.0), ((9, 5, 1.5, 1.2), 0.5 / 9)))
    at = lambda name, *places: tuple((place, made_up(name)) for place in places)
    levels = (Level("one", at("one", "here", "there")), Level("seven", at("seven", "there")), Level("two", at("two", "here", "there")))
    table = screen(network, simple, Input("people", key, bases, levels))
    assert list(table.place) == ["here", "there"] and list(table.levels) == [("one", "two"), ("one", "seven", "two")]
    assert list(table.base) == ["base here", "base there"] and close(table.F, [2.0, 7.0], rtol=1e-12) and list(table.direction) == ["higher", "higher"]
    assert close(table.W, [4.0, 2.0], rtol=1e-10) and close(table.D, [9.0, 5.0], rtol=1e-10) and close(table["T"], [9.0, 5.0], rtol=1e-10)
    assert close(table.E, [1.5, 3.0], rtol=1e-9)
    table = screen(network, simple, Input("herpes", other, bases, levels))
    assert close(table.W, [3.0, 6.0], rtol=1e-10) and close(table.D, [1.5, 1.2], rtol=1e-10) and close(table["T"], [3.0, 6.0], rtol=1e-10)
    assert list(table.owner) == list(table.strict) == ["two levels", "stays"] and list(table.measure) == [other] * 2 and table.E.isna().all()
    for measure, W, D in ((None, 4.0, 9.0), (key, 4.0, 9.0), (other, 3.0, 1.5)):
        limits = threshold(network, simple, bases[0][1], measure)
        assert close([limits["W"], limits["D"], limits["T"]], [W, D, max(W, D)], rtol=1e-10), measure

    same = bases[:1]
    budget = Input("budget", key, same, (Level("five", same, options=(("couple_budget", 5),)), Level("as dating", same, options=(("couple_budget", None),))))
    row = screen(network, simple, budget).iloc[0]
    assert close(row.F, 3.0, rtol=1e-12) and row.direction == "cannot say" == row.owner         # three times in the network calculation, half in the simple one
    with pytest.raises(NotImplementedError, match="input dates: .*simulation"):
        screen(network, simple, Input("dates", key, same, (Level("together", same, sim=(("tests", "together"),)),)))
    lost = made_up("lost", reference="nobody of that name")
    for ask in (lambda sc: threshold(network, simple, sc), lambda sc: reading_gap(network, sc)):
        with pytest.raises(ValueError, match="scenario ref here: names no reference"):
            ask(refs[0])
        with pytest.raises(ValueError, match="scenario lost: its reference 'nobody of that name' is not in this run"):
            ask(lost)


def test_a_variant_of_a_run_keeps_its_other_settings(nw):
    """`simple()` changes the calculation and nothing else, and a variant of a simple run is a simple run: `screen` evaluates a level
    that is a setting with variants of both runs, and would otherwise set the network calculation beside itself. Every setting
    here differs from its default. On the population a variant gives the figures of a run built with the same settings, and a scenario of its own under
    a name the first run has is not mistaken for the first run's in the tables the two share."""
    settings = dict(calibrated=False, below_one="power", couple_budget=None, lasting="steady", backdate=False, joint="lumped", treats="person",
                    most_sites=5, couples_differ=True, chunk=50)
    held = lambda run: {name: getattr(run, name) for name in ("calculation", *settings)}
    run = ScenarioRun(nw, **settings)
    assert all(getattr(ScenarioRun(nw), name) != value for name, value in settings.items())
    assert held(run.simple()) == {**settings, "calculation": "simple"} == held(run.simple().variant()) and held(run) == {**settings, "calculation": "network"}
    assert held(run.simple().variant(couple_budget=3.0)) == {**settings, "calculation": "simple", "couple_budget": 3.0}

    sc = described_pair(nw, "het", "women", "unscreened", QUARTERLY["het"], 2, you={"partners": 1})
    mine, second = ScenarioRun(nw).variant(couple_budget=None), ScenarioRun(nw).simple().variant(couple_budget=None)
    for got, calculation in ((mine, "network"), (second, "simple")):
        want = ScenarioRun(nw, calculation=calculation, couple_budget=None).risk(sc)
        assert all(np.array_equal(got.risk(sc)[name], x) for name, x in want.items())
    assert not close(mine.risk(sc)["chlamydia"], second.risk(sc)["chlamydia"], rtol=0.01)
    # runs that share their tables may each have a scenario of one name: the tables are kept by what a scenario says
    rarer = replace(sc, partnerships=(replace(sc.partnerships[0], encounters=5.0),))
    first = ScenarioRun(nw)
    twin = first.variant()
    often, seldom = first.risk(sc)["chlamydia"], twin.risk(rarer)["chlamydia"]
    assert np.array_equal(seldom, ScenarioRun(nw).risk(rarer)["chlamydia"]) and not close(seldom, often, rtol=0.01)


def test_the_reading_gap_is_the_gap_between_the_readings_of_the_ratio():
    """`reading_gap` on given probabilities, as cumulative hazards. The reference with nobody named has one reading, so E is the
    scenario's own gap: first passage 0.6 against 0.4 is a factor of 1.5, and 1.5 whichever of the two is the larger.
    Where the reference is a group with a gap of 1.2 of its own, E is 1.5 / 1.2. `E_lump` is the same with the curable
    infections' hazards for lumped people: 0.2 + 0.1 for chlamydia and 0.2 for herpes against 0.4, a factor of 1.25; three in
    ten people like you are protected against chlamydia, so the hazard of the others is the larger. Both readings zero in
    every draw: E is 1. One of them alone: not computed where that is the headline, and infinite where it is first passage. A
    tenth of the draws without a finite number is allowed, and E is the median over the rest; more, and E is not
    computed, while the share is given."""
    level, D = np.linspace(0.5, 1.5, 201), 201
    p = lambda x: -np.expm1(-x * level)

    def of(head, first, lumped=None):
        """Herpes with a hazard of 0.2, and chlamydia with the rest of `head`: 0.1 + `lumped` with every person as one state,
        0.1 of it from your own partners. HPV is not in the main count."""
        out = {"chlamydia": p(head - 0.2), "hsv2": p(0.2), "hpv_other": p(3.0), "any_ex_hpv_trich": p(head), "fp_any_ex_hpv_trich": p(first)}
        # so that 0.7 x (1 - exp(-(new + group_lumped))) is the chance that goes with a hazard of 0.1 + `lumped`
        group = {} if lumped is None else {"chlamydia": -np.log1p(-p(0.1 + lumped) / 0.7) - 0.1 * level}
        return out, {"new": {k: 0.1 * level for k in ("chlamydia", "hsv2", "hpv_other")}, "group_lumped": group,
                     "susceptible": {"chlamydia": np.full(D, 0.7), "hsv2": np.ones(D), "hpv_other": np.ones(D)}}

    def gap(scenario, reference):
        sc, ref = made_up("s", reference="r"), made_up("r")
        made = {"s": scenario, "r": reference}
        run = MadeUp({name: x[0] for name, x in made.items()}, [sc, ref], parts={name: x[1] for name, x in made.items()})
        assert reading_gap(run, "s") == reading_gap(run, sc) or np.isnan(reading_gap(run, sc)["E"])
        return reading_gap(run, sc)

    alone = of(0.7, 0.7)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for scenario, reference, E, E_lump in ((of(0.4, 0.6, 0.2), alone, 1.5, 1.25), (of(0.6, 0.4, 0.3), alone, 1.5, 1.0),
                                               (of(0.4, 0.6, 0.1), of(0.5, 0.6, 0.45), 1.25, 1.5), (of(0.4, 0.6, 0.1), of(0.4, 0.6, 0.1), 1.0, 1.0)):
            got = gap(scenario, reference)
            assert close([got["E"], got["E_lump"], got["finite"]], [E, E_lump, 1.0], rtol=1e-9)
        zero = {key: 0 * level for key in alone[0]}, {**alone[1], "group_lumped": {}}
        assert gap(zero, alone)["E"] == 1.0
        one, name = of(0.4, 0.6), "any_ex_hpv_trich"
        got = gap(({**one[0], name: 0 * level}, one[1]), alone)
        assert np.isnan(got["E"]) and got["finite"] == 0
        assert gap(({**one[0], f"fp_{name}": 0 * level}, one[1]), alone)["E"] == np.inf
        varying = 1.5 * 1.3 ** STEPS                                        # draw by draw, first passage over the headline
        for missing, computed in ((20, True), (21, False)):
            some = np.where(np.arange(D) < missing, 0.0, 1.0)
            patchy = {key: x * some for key, x in {**one[0], f"fp_{name}": p(0.4 * varying)}.items()}, one[1]
            got, want = gap(patchy, alone), np.median(varying[missing:])
            assert got["finite"] == (D - missing) / D and (close(got["E"], want, rtol=1e-9) if computed else np.isnan(got["E"])), missing
        assert not close(np.median(varying[20:]), 1.5, rtol=0.01)


@places
def test_two_real_scenarios_are_compared_as_their_ratios_draw_by_draw(nw, run, profile, pool, system, side, own):
    """`compare`, `reading_gap` and `threshold` on a population: a new partner with five outside partners a year, and the partner's
    negative test a week ago, against someone dating with five new partners (an MSM man with casual ones as well). Every
    figure is put together here from the runs' own arrays: the ratios, their 90% intervals, and the verdict read off
    them; among MSM a third scenario, the dating man without his casual partners, evaluated by a run of its own, is the
    one that the verdict and D take. The run is not left with a scenario more for having been asked."""
    here, second = ScenarioRun(nw), None
    never = replace(QUARTERLY[system], testing_interval_days=None)
    reference = dating(system, side, own, 5, **({"ongoing": "casual"} if system == "msm" else {}))
    untested = replace(described_pair(nw, system, side, own, never, 5, together="new"), name="untested", reference=reference.name)
    tested = replace(described_pair(nw, system, side, own, never, 5, together="new", status=Status(tested_days_ago=7)), name="tested", reference="untested")
    couple = replace(described_pair(nw, system, side, own, never, 5), name="couple", reference="untested", measure="infections")
    here.add(reference, untested, tested, couple)
    second, bare, names = here.simple(), run.risk(dating(system, side, own, 5)), set(here.scenarios)
    for sc in (untested, tested, couple):
        ref, m = here.scenarios[sc.reference], sc.measure
        with_nobody = bare if ref is reference else here.risk(ref)
        ratios = {"network": here.risk(sc)[m] / here.risk(ref)[m], "network_like": here.risk(sc)[m] / with_nobody[m],
                  "simple": second.risk(sc)[m] / second.risk(ref)[m]}
        got = compare(here, sc.name, ref, check=second)
        for name, r in ratios.items():
            assert close([got[f"{name}_ratio_{q}"] for q in ("p05", "median", "p95")], np.percentile(r, (5, 50, 95)), rtol=1e-12), name
        assert close(got["simple_p_a_better"], np.mean(ratios["simple"] < 1), rtol=1e-12) and got["metric"] == m and got["calculations"] == "both"
        network, simple = ((np.median(ratios[name]) > 1.1) * 1 - (np.median(ratios[name]) < 1 / 1.1) for name in ("network_like", "simple"))
        sure = all(np.percentile(ratios[name], 5) > 1 or np.percentile(ratios[name], 95) < 1 for name in ("network_like", "simple"))
        word = {1: "higher", -1: "lower"}.get(network or simple)
        want = "about the same" if network == simple == 0 else "cannot say" if network * simple < 0 else f"{word} or about the same" if network * simple == 0 else word
        assert got["verdict"] == (want if sure or network * simple <= 0 else f"likely {want}")
        assert (system == "msm" and ref is reference) == (not close(got["network_ratio_median"], got["network_like_ratio_median"], rtol=0.1))

        limits = threshold(here, second, sc)
        low, high = np.percentile(ratios["network"], (5, 95))
        factor = lambda x: max(np.median(x), 1 / np.median(x))
        assert close(limits["W"], high / low, rtol=1e-12) and close(limits["D"], factor(ratios["network_like"] / ratios["simple"]), rtol=1e-12)
        assert limits["T"] == max(limits["W"], limits["D"]) and limits["W_draws"] == limits["D_draws"] == 1

        head = "any" if m == "infections" else "any_ex_hpv_trich"
        members = [k for k in nw.solve(system, "2026").pathogens if head == "any" or k not in (*HPV_TYPES, "trichomoniasis")]
        c = lambda x: -np.log1p(-x)

        def lumped(x):
            parts = here.parts(x)
            group = {**parts["group"], **parts["group_lumped"]}
            return sum(c(parts["susceptible"][k] * -np.expm1(-(parts["new"][k] + group.get(k, 0)))) for k in members)

        E, E_lump = (factor(of(sc) / c(here.risk(sc)[head]) / (of(ref) / c(here.risk(ref)[head]))) for of in (lambda x: c(here.risk(x)[f"fp_{head}"]), lumped))
        gap = reading_gap(here, sc.name)
        assert close([gap["E"], gap["E_lump"], gap["finite"]], [E, E_lump, 1.0], rtol=1e-9)
        assert (gap["E"] > 1.05) or sc is not couple                                           # an established couple against a new one: the readings do differ
    assert set(here.scenarios) == names
    # what the reference loses is your unnamed partners, not those of the people named with you
    if system == "msm":
        eq = nw.solve(system, "2026")
        yours, theirs, neither = (typed_pair(nw, system, side, own, eq.st.classes[-2], own, you={"partners": 1, "ongoing": mine}, ongoing=his)
                                  for mine, his in (("casual", "population"), (0.0, "population"), (0.0, 0.0)))
        got, want = ScenarioRun(nw).like_for_like(yours), run.risk(theirs)
        assert all(np.array_equal(got[name], x) for name, x in want.items())
        assert not close(want["chlamydia"], run.risk(neither)["chlamydia"], rtol=0.01) and not close(want["chlamydia"], run.risk(yours)["chlamydia"], rtol=0.01)
    one, rest = (replace(couple, name=f"one kind of HPV: {k}", measure=f"infections_{k}") for k in ("hpv9v", "hpv_other"))
    herpes = replace(couple, name="herpes", measure="infections_hsv2")
    here.add(one, rest, herpes)
    assert all(np.isnan(reading_gap(here, sc)["E_lump"]) and reading_gap(here, sc)["E"] > 1.05 for sc in (one, rest))
    assert close([reading_gap(here, herpes)[name] for name in ("E", "E_lump")], 1.0, rtol=1e-9)
    for refused, why in ((replace(couple, name="days", measure="days_infected"), "no headline probability"), (reference, "names no reference")):
        with pytest.raises(ValueError, match=why):
            reading_gap(here, refused)


@pytest.mark.parametrize("profile,pool,system,side,own", PLACES[1:2], ids=["het-women"])
def test_an_input_judged_on_a_population_is_the_ratios_of_its_levels(nw, profile, pool, system, side, own):
    """`screen` on two inputs of a couple whose partner has outside partners: how many (none, two, fifteen), and how much sex there
    is with each (a setting of the calculation, which the simple one does not have). F is the largest ratio between levels, from
    runs built here."""
    pair = lambda n, ref=None: replace(described_pair(nw, system, side, own, QUARTERLY[system], n, encounters="established"), name=f"theirs {n}", reference=ref,
                                       measure="infections")
    here, reference = ScenarioRun(nw), dating(system, side, own, 5)
    here.add(reference, *(pair(n, reference.name) for n in (0, 2, 15)))
    second, base = here.simple(), (("women", here.scenarios["theirs 2"]),)
    figure = lambda run, n: run.risk(here.scenarios[f"theirs {n}"])["infections"]
    row = screen(here, second, Input("how many", "infections", base, tuple(Level(str(n), (("women", here.scenarios[f"theirs {n}"]),)) for n in (0, 2, 15)))).iloc[0]
    assert close(row.F, np.median(figure(here, 15) / figure(here, 0)), rtol=1e-12) and row.direction == "higher"
    row = screen(here, second, Input("sex with each", "infections", base, tuple(Level(str(b), base, options=(("couple_budget", b),)) for b in (None, 5, 15)))).iloc[0]
    apart = np.median(figure(ScenarioRun(nw, here.scenarios, couple_budget=None), 2) / figure(ScenarioRun(nw, here.scenarios, couple_budget=15), 2))
    assert close(row.F, apart, rtol=1e-12) and row.F > 1.05 and row.direction == "lower" and row.equal == ()


# ------------------------------------------------------------------------------------------------------------------
# The scenario file (safer-dataset/data/scenarios.yaml) and the document that fixed it
# ------------------------------------------------------------------------------------------------------------------

DOCUMENT = pathlib.Path(__file__).parents[1] / "docs" / "scenario_model.md"
PLACE_OF = {"msm": ("msm", "men"), "het_women": ("het", "women"), "het_men": ("het", "men"), "wsw": ("wsw", "women")}


@pytest.fixture(scope="module")
def ds():
    return Dataset.load()


@pytest.fixture(scope="module")
def raw(ds):
    return yaml.safe_load((ds.root / "data" / "scenarios.yaml").read_text())


@pytest.fixture(scope="module")
def filed(ds):
    """Every scenario of the file in every place, on a network of four draws."""
    return ScenarioRun(Network(ds, NetOptions(n_draws=4)), load(ds))


def table_of(header):
    """The rows, each a list of cells, of the document's one table whose first line starts with `header`."""
    lines = [line.strip() for line in DOCUMENT.read_text().split("\n")]
    start, = [i for i, line in enumerate(lines) if line.startswith(header)]
    body = itertools.takewhile(lambda line: line.startswith("|"), lines[start + 2:])
    return [[cell.strip() for cell in line.strip("|").split("|")] for line in body]


def coded(text):
    """The names in backticks."""
    return re.findall(r"`(\w+)`", text)


def pieces_in_words(text, like):
    """`Prevention` from a cell of the routines table. like: {name: Prevention} of the rows above it, in the same column."""
    named = [name for name in coded(text) if name in like]
    base = like["tests_none"] if text.startswith("The same, with") else like[named[0]] if named else None
    said = {}
    for words, piece in (("Condoms as people use them", dict(condoms="realistic")), ("No condoms", dict(condoms="none")), ("Condoms always", dict(condoms="always")),
                         ("oral PrEP", dict(prep="oral_typical")), ("at high adherence", dict(prep="oral_high_adherence")), ("no PrEP", dict(prep="none")),
                         ("no routine tests", dict(testing_interval_days=None)), ("with doxyPEP", dict(doxypep=True)),
                         ("hepatitis B and HPV vaccines", dict(vaccines=("hbv", "hpv")))):
        if words in text:
            said.update(piece)
    days = re.search(r"tests every (\d+) days", text)
    if days:
        said["testing_interval_days"] = int(days[1])
    assert said, text
    return replace(base, **said) if base else Prevention(**said)


def routines_in_the_document():
    """{place: {name: Prevention}} from the routines table."""
    msm, others = {}, {}
    for name, for_msm, for_others in table_of("| Routine | MSM |"):
        name, = coded(name)
        msm[name] = pieces_in_words(for_msm, msm)
        others[name] = msm[name] if for_others.startswith("The same as for MSM") else pieces_in_words(for_others, others)
    return {place: msm if place == "msm" else others for place in PLACE_OF}


def places_in_the_document():
    """{place: (who, routine, sex a year in a couple, unnamed ongoing partners when dating)} from the places table."""
    out = {}
    for place, who, does, sex in table_of("| Place | Who |"):
        place, = coded(place)
        women = out.get("het_women")
        routine = women[1] if does == "As for women" else re.search(r"network model's `(\w+)` behaviour", does)[1]
        couple = women[2] if sex.startswith("As for women") else {"a main partner": "main", "an established couple": "established"}[
            re.search(r"figure for (a main partner|an established couple)", sex)[1]]
        out[place] = who, routine, couple, "casual" if "casual ongoing partners" in does else 0
    return out


def scenarios_in_the_document(net):
    """{name@place: Scenario} from the scenario table, with no label."""
    places, routines, out = places_in_the_document(), routines_in_the_document(), {}
    known = {"herpes, therapy not stated": dict(hsv2="positive"), "herpes, on suppressive therapy": dict(hsv2="positive_suppressive"),
             "HIV, suppressed": dict(hiv="suppressed"), "HIV, on treatment": dict(hiv="on_treatment")}
    for family, name, where, you, named, pairs, group, measure, reference in table_of("| Family | Name | Places |"):
        name, = coded(name)
        joined = [(a, b, *how) for some, *how in re.findall(r"((?:\w+–\w+, )*\w+–\w+): `(\w+)`, (none|condoms on half of acts \(0\.5\)), (new|2 y|10 y)", pairs)
                  for a, b in re.findall(r"(\w+)–(\w+)", some)]
        assert (pairs == "none") != bool(joined)
        for place in {"all": list(PLACE_OF), "not WSW": ["msm", "het_women", "het_men"]}.get(where) or coded(where):
            system, side = PLACE_OF[place]
            _, own, couple, dating_ongoing = places[place]
            sides = {"you": side}
            for a, b, *_ in joined:                                 # each row lists them walking out from you
                sides[b] = net["systems"][system]["sides"][sides[a]]["partner_side"]
            routine = lambda text: own if coded(text)[0] == "place" else routines[place][coded(text)[0]]
            casual = re.search(r"unnamed ongoing partners: `?(\w+)", you)
            people = [Person("you", routine(you), partners=int(re.match(r"\d+", you)[0]), side=side,
                             ongoing=0 if casual is None else dating_ongoing if casual[1] == "place" else casual[1])]
            described = list(re.finditer(r"(?<!\()\b((?:\w+, )*\w+): (?:each )?(\d+)(?: \(before: (\d+)\))?", named))
            for at, upto in zip(described, [*(m.start() for m in described[1:]), len(named)]):
                tested = re.search(r"tested negative (\d+) days ago", named[at.end():upto])
                days = 0 if "tested on joining" in group else int(tested[1]) if tested else None
                status = [how for words, how in known.items() if words in named[at.end():upto]]
                assert len(status) == (name.startswith("status_") and "no status" not in named), name
                for who in at[1].split(", "):                       # "a: 0; a2: 5; both `tests_none`": the routine that comes next is theirs
                    people.append(Person(who, routine(named[at.end():]), partners=int(at[2]), partners_before=int(at[3]) if at[3] else None, side=sides[who],
                                         status=Status(tested_days_ago=days, **(status[0] if status else {}))))
            assert {p.name for p in people} == set(sides) and group.startswith("closed") <= all(p.partners == 0 for p in people)
            together = {"new": "new", "2 y": "years", "10 y": "long"}
            out[f"{name}@{place}"] = Scenario(
                f"{name}@{place}", "", system, tuple(people),
                tuple(Partnership(a, b, couple if sex == "place" else sex, "none" if condoms == "none" else 0.5, together[y]) for a, b, sex, condoms, y in joined),
                tell="people tell" in group if joined else None, family=int(family), measure="infections_ex_hpv_trich" if measure == "main" else coded(measure)[0],
                reference=None if reference.startswith("none") else f"{coded(reference)[0]}@{place}")
    return out


# What differs between the file and the fixed tables, each named here and recorded in the document under "Changes made after the numbers
# were seen" (6 and 7). Nothing here is read from the file.
COUNTS = {"msm": dict(few=2, usual=5, many=15, before=5, before_low=2, before_high=15, sees_others=5, sees_others_low=2, sees_others_high=15),
          "het_women": dict(few=1, usual=2, many=5, before=1, before_low=0, before_high=5, sees_others=2, sees_others_low=1, sees_others_high=5),
          "het_men": dict(few=1, usual=2, many=5, before=1.5, before_low=0, before_high=5, sees_others=3, sees_others_low=1, sees_others_high=5),
          "wsw": dict(few=1, usual=2, many=5, before=1, before_low=0, before_high=5, sees_others=2, sees_others_low=1, sees_others_high=5)}
DATING = {"dating_2": ("dating_few", "few"), "dating_5": ("dating", "usual"), "dating_15": ("dating_many", "many")}      # old name: (new name, the count's word)
FOR_MSM_ONLY = {"couple_yours_5", "couple_theirs_known_5"}
SEES_OTHERS = {"group_open_1hop": "a", "group_open_2hop": "a2", "group_open_3hop": "a3", "group_two_open": "a b", "group_three_open": "a b c",
               "group_two_open_tests": "a b", "group_two_open_tests_tell": "a b", "group_two_open_tests_doxy": "a b",
               **dict.fromkeys(("newpartner_untested", "newpartner_tested_0", "newpartner_tested_7", "newpartner_tested_90", "newpartner_tested_365"), "partner")}


def after_the_numbers(wanted):
    """The document's scenarios with those changes made: new names and counts for dating, two scenarios for MSM only, and in every group
    the count of whoever sees others, and everyone's past, by the kind of person each is."""
    out = {}
    of = lambda p, system: COUNTS[next(place for place, kind in PLACE_OF.items() if kind == (system, p.side))]
    for name, sc in wanted.items():
        short, place = name.split("@")
        if short in FOR_MSM_ONLY and place != "msm":
            continue
        people = []
        for p in sc.people:
            sees = p.name in SEES_OTHERS.get(short, "").split()
            assert not sees or p.partners == 5 and p.partners_before is None, name                      # the document's five
            if short in DATING:
                p = replace(p, partners=of(p, sc.system)[DATING[short][1]])
            else:
                p = replace(p, partners=of(p, sc.system)["sees_others"] if sees else p.partners, partners_before=of(p, sc.system)["sees_others" if sees else "before"])
            people.append(p)
        new = lambda full: full and "@".join((DATING.get(full.split("@")[0], full.split("@"))[0], full.split("@")[1]))
        out[new(name)] = replace(sc, name=new(name), people=tuple(people), reference=new(sc.reference))
    return out


def inputs_after_the_numbers(committed):
    """The document's `screening:` block with the changes of (6) made: another base for the eight inputs judged on `dating_2`, the levels of six
    that are numbers of partners, and one more input. The two about notification come last, from the document's section on it (test_notification.py)."""
    out = copy.deepcopy(committed)
    entry = {x["input"]: x for x in out}
    dated = [x["input"] for x in out if x["base"] == "dating_2"]
    assert dated == ["your_partners_dating", "your_prep_dating", "your_doxypep", "your_vaccines", "your_act_profile", "new_partners_class", "new_partners_routine",
                     "new_partners_test_days_ago"]
    for name in dated:
        entry[name]["base"] = "dating_few"
    past = lambda word: dict(partners=word, partners_before=word)
    none = dict(partners=0, partners_before="before")
    entry["your_partners_dating"]["levels"] = {word: {"you": {"partners": word}} for word in ("few", "usual", "many")}
    entry["your_outside_partners"]["levels"]["five"] = {"places": ["msm"], **entry["your_outside_partners"]["levels"]["five"]}
    levels = entry["partner_outside_partners"]["levels"]
    levels["five"] = {"places": ["msm"], **levels["five"]}
    del levels["fifteen"]
    levels = entry["ongoing_partners"]["levels"]
    for level, who in (("two", "b"), ("three", "c")):
        assert levels[level]["people"] == {who: dict(partners=5, routine="tests_none")}
        levels[level]["people"] = {who: dict(past("sees_others"), routine="tests_none")}
    levels = entry["hops"]["levels"]
    levels["one"]["people"] = {"a": {"partners": "sees_others"}}
    levels["two"]["people"] = {"a": none, "a2": dict(past("sees_others"), routine="tests_none")}
    levels["three"]["people"] = {"a": none, "a2": dict(none, routine="tests_none"), "a3": dict(past("sees_others"), routine="tests_none")}
    entry["partner_partners_before"]["levels"] = {level: {"people": {"partner": {"partners_before": word}}}
                                                  for level, word in (("low", "before_low"), ("usual", "before"), ("high", "before_high"))}
    return out + [dict(input="ongoing_partner_sees_others", base="group_two_open", measure="infections_ex_hpv_trich",
                       levels={level: {"people": {"a": past(word), "b": past(word)}} for level, word in
                               (("low", "sees_others_low"), ("usual", "sees_others"), ("high", "sees_others_high"))}),
                  *(dict(input=name, base="group_two_open_tests_notify_usual", measure="days_infected_ex_trich",
                         levels={level: {"group": {"tell": {"setting": "usual", key: value}}} for level, value in levels.items()})
                    for name, key, levels in (("chance_of_notifying", "told", dict(lowest=0.25, highest=0.95)), ("treated_at_once", "treated_at_once", dict(never=0, always=1))))]


def unlike_the_document(ds, raw):
    """The names of what in a scenario file differs from docs/scenario_model.md, changes included; empty when nothing does. The document's
    tables are read here, cell by cell, into `Scenario` objects without the loader, and compared with what the loader makes of the
    file, everything but the label. The `screening:` block is compared key for key and in its order."""
    out = []
    say = lambda what, same: same or out.append(what)
    places = places_in_the_document()
    say("the places", list(places) == list(raw["places"]) == list(PLACE_OF))
    for name, place in raw["places"].items():
        say(f"place {name}", (place["system"], place["side"]) == PLACE_OF[name] and (
            place["label"], place["routine"], place["couple_encounters"], place.get("dating_ongoing", 0)) == places[name])
    routines = routines_in_the_document()
    say("the routines", list(routines["msm"]) == list(raw["routines"]) and len(raw["routines"]) == 13)
    for place, by_name in routines.items():
        for name, pieces in by_name.items():
            say(f"routine {name}@{place}", describe._routine(raw, name, place, pytest.fail) == pieces)

    say("the counts", raw["counts"] == COUNTS)
    wanted = after_the_numbers(scenarios_in_the_document(ds.config["network"]))
    got, _, errors = describe._read(ds, raw)
    assert not errors, errors
    fixed, later = list(raw["scenarios"])[:42], list(raw["scenarios"])[42:]             # the later ones have a section of their own, which test_notification.py reads
    say("the scenarios", [name for name in got if name.split("@")[0] in fixed] == list(wanted) and len(later) == 17)
    for name, sc in wanted.items():
        say(name, name in got and replace(got[name], label="") == sc and bool(got[name].label))
    for _, name, *_, group, _, _ in table_of("| Family | Name | Places |"):            # which the `Scenario` of a couple with no one else does not show
        name = DATING.get(coded(name)[0], coded(name))[0]
        say(f"{name}: closed", raw["scenarios"].get(name, {}).get("group", {}).get("closed", False) == group.startswith("closed"))

    block, = re.findall(r"```yaml\n(screening:\n.*?)```", DOCUMENT.read_text(), re.S)
    committed = yaml.safe_load(block)["screening"]
    assert len(committed) == 36
    in_order = lambda x: [(key, in_order(y)) for key, y in x.items()] if isinstance(x, dict) else [in_order(y) for y in x] if isinstance(x, list) else x
    inputs = inputs_after_the_numbers(committed)
    say("the inputs", [x["input"] for x in raw["screening"]] == [x["input"] for x in inputs])
    for here, there in zip(raw["screening"], inputs):
        # a level's people and their fields in any order; everything else, the levels among it, in the block's
        say(f"input {there['input']}", here == there and [key for key, _ in in_order(here["levels"])] == [key for key, _ in in_order(there["levels"])])
    # the table of inputs says what the block below it says
    rows = table_of("| # | Input (name in the block below) |")
    count = lambda text: "infections_ex_hpv_trich" if text == "main count" else "days_infected_ex_trich" if "days infected" in text else coded(text)[0]
    assert [(coded(name)[-1], coded(base)[0], count(measure)) for _, name, _, base, measure, _ in rows] == [(x["input"], x["base"], x["measure"]) for x in committed]
    return out


def test_the_scenario_file_is_the_committed_document(ds, raw):
    """The file's places, routines, scenarios and inputs are the ones docs/scenario_model.md fixed before any result, but for the changes
    named above (`after_the_numbers`, `inputs_after_the_numbers`). Any other difference shows, and so does a change that was not
    carried through: a number of partners, a past, a routine, a reference, how long a couple is together, a level, a name."""
    assert unlike_the_document(ds, raw) == []
    scenario = lambda x, name: x["scenarios"][name]
    level = lambda x, name: next(entry for entry in x["screening"] if entry["input"] == name)["levels"]
    for breaks, where in (
            (lambda x: x["counts"]["het_men"].update(before=1), {"the counts", "couple_exclusive@het_women", "newcouple_untested@het_men"}),
            (lambda x: scenario(x, "group_open_2hop")["people"]["a2"].update(partners=5), {"group_open_2hop@het_men"}),
            (lambda x: scenario(x, "group_open_2hop")["people"]["a"].update(partners_before="sees_others"), {"group_open_2hop@het_women"}),
            (lambda x: scenario(x, "couple_yours_1")["you"].pop("partners_before"), {f"couple_yours_1@{place}" for place in PLACE_OF}),
            (lambda x: scenario(x, "couple_yours_2")["you"].update(partners=1), {f"couple_yours_2@{place}" for place in PLACE_OF}),
            (lambda x: scenario(x, "status_unknown")["people"]["partner"].update(routine="tests_yearly"), {"status_unknown@msm"}),
            (lambda x: scenario(x, "couple_years")["partnerships"][0].update(together=3), {"couple_years@wsw"}),
            (lambda x: scenario(x, "newpartner_tested_7").update(reference="dating"), {"newpartner_tested_7@msm"}),
            (lambda x: scenario(x, "couple_exclusive")["group"].update(closed=False), {"couple_exclusive: closed"}),
            (lambda x: scenario(x, "couple_both_known_2")["places"].pop(), {"the scenarios", "couple_both_known_2@wsw"}),
            (lambda x: x["routines"]["prep_off"].update(testing_interval_days=90), {"routine prep_off@msm"}),
            (lambda x: x["places"]["wsw"].update(routine="annual"), {"place wsw"}),
            (lambda x: level(x, "partner_outside_partners")["half"]["people"]["partner"].update(partners=0.4), {"input partner_outside_partners"}),
            (lambda x: level(x, "your_partners_dating").update(few=level(x, "your_partners_dating").pop("few")), {"input your_partners_dating"}),
            (lambda x: x["screening"].pop(), {"the inputs"})):
        broken = copy.deepcopy(raw)
        breaks(broken)
        found = set(unlike_the_document(ds, broken))
        assert where <= found, (where, found)


# What a label says, phrase by phrase, and when that is true of a scenario. `x` has the scenario's parts (`parts_of`), `n` the number in the phrase
SHAPE = {"couple": ["you-partner"], "line of three": ["you-a", "a-a2"], "line of four": ["you-a", "a-a2", "a2-a3"], "two": ["you-a", "you-b"], "three": ["you-a", "you-b", "you-c"]}
NUMBER = {"no": 0, "one": 1, "1.5": 1.5, "two": 2, "three": 3, "five": 5, "fifteen": 15}
N = rf"({'|'.join(map(re.escape, NUMBER))})"
PHRASES = [(re.compile(text), true) for text, true in (
    (rf"Dating, {N} new partners? a year", lambda x, n: x.shape == [] and x.you.partners == n),
    ("A couple of many years", lambda x: x.shape == SHAPE["couple"] and x.together == {"long"}),
    ("A couple of two years", lambda x: x.shape == SHAPE["couple"] and x.together == {"years"}),
    ("A new couple", lambda x: x.shape == SHAPE["couple"] and x.together == {"new"}),
    ("neither with anyone else nor on PrEP", lambda x: x.alone and x.prep(x.you) == x.prep(x.partner) == "none"),
    ("neither with anyone else", lambda x: x.alone),
    (rf"you have {N} outside partners? a year", lambda x, n: x.you.partners == n and x.partner.partners == 0),
    ("casual partners you see again", lambda x: x.you.ongoing == "casual"),
    (rf"your partner has {N} outside partners? a year you do not know about", lambda x, n: x.partner.partners == n and x.you.partners == 0 and x.partner.routine == x.routine("affair")),
    (rf"your partner has {N} outside partners? a year", lambda x, n: x.partner.partners == n and x.you.partners == 0 and x.partner.routine != x.routine("affair")),
    (rf"each of you has {N} outside partners? a year", lambda x, n: x.you.partners == x.partner.partners == n),
    ("uses condoms with them as people do", lambda x: x.has_condoms and x.partner.routine.condoms == "realistic"),
    ("uses no condoms with them", lambda x: x.has_condoms and x.partner.routine.condoms == "none"),
    ("(?:your partner )?tests every three months", lambda x: x.tests(x.partner) == 91),
    ("all three of you test every three months", lambda x: [x.tests(p) for p in x.people] == [91] * 3),
    ("all four of you test every three months", lambda x: [x.tests(p) for p in x.people] == [91] * 4),
    ("all three of you test once a year", lambda x: [x.tests(p) for p in x.people] == [365] * 3),
    ("only one of the two tests, every three months", lambda x: [x.tests(p) for p in x.people] == [None, 91, None]),
    ("take doxyPEP", lambda x: all(p.routine.doxypep for p in x.people)),
    ("nobody tests", lambda x: not any(x.tests(p) for p in x.people)),
    ("a diagnosis of one treats everyone the same day", lambda x: x.sc.tell is True),
    ("partners notify each other, but seldom", lambda x: x.sc.tell == Notification("poor")),
    ("partners notify each other, as people usually do", lambda x: x.sc.tell == Notification("usual")),
    (rf"You and two new ongoing partners, each with {N} partners? a year until now", lambda x, n: x.shape == SHAPE["two"] and x.together == {"new"} and x.of("partners_before", "ab") == {n}),
    ("nobody has anyone else from now on", lambda x: x.alone),
    ("The same closed group, where both of your partners tested negative on the day it began", lambda x: x.is_like("group_closed_untested", tested=0)),
    (rf"An ongoing partner who has {N} outside partners? a year", lambda x, n: x.shape == ["you-a"] and x.together == {"years"} and x.of("partners", "a") == {n}),
    (rf"An ongoing partner whose other ongoing partner has {N} outside partners? a year", lambda x, n: x.shape == SHAPE["line of three"] and x.together == {"years"} and x.of("partners", ["a2"]) == {n}),
    (rf"An ongoing partner whose other partner has a partner with {N} outside partners? a year", lambda x, n: x.shape == SHAPE["line of four"] and x.together == {"years"} and x.of("partners", ["a3"]) == {n}),
    (rf"Two ongoing partners, each with {N} outside partners? a year", lambda x, n: x.shape == SHAPE["two"] and x.together == {"years"} and x.of("partners", "ab") == {n}),
    (rf"Three ongoing partners, each with {N} outside partners? a year", lambda x, n: x.shape == SHAPE["three"] and x.together == {"years"} and x.of("partners", "abc") == {n}),
    (rf"You start seeing someone who has a partner of many years, and that partner has {N} outside partners? a year",
     lambda x, n: x.shape == ["you-b", "b-c"] and [ps.together for ps in x.sc.partnerships] == ["new", "long"] and x.of("partners", "c") == {n}),
    ("your partner has not tested", lambda x: x.tests(x.partner) is None and x.partner.status == Status()),
    ("whether they have herpes is not known", lambda x: x.partner.status.hsv2 is None),
    ("whether your partner has HIV is not known", lambda x: x.partner.status.hiv is None),
    ("your partner has herpes(?: and|,) has not said whether they take medicine for it", lambda x: x.partner.status == Status(hsv2="positive")),
    ("your partner has herpes(?: and|,) takes daily medicine to suppress it", lambda x: x.partner.status == Status(hsv2="positive_suppressive")),
    ("your partner has HIV, which treatment suppresses", lambda x: x.partner.status == Status(hiv="suppressed")),
    ("your partner has HIV and is on treatment, whether it is suppressed is not known", lambda x: x.partner.status == Status(hiv="on_treatment")),
    ("you are not on PrEP", lambda x: x.prep(x.you) == "none"),
    ("you are on PrEP", lambda x: x.prep(x.you) == "oral_typical"),
    ("you use condoms half the time", lambda x: x.has_condoms and [ps.condoms for ps in x.sc.partnerships] == [0.5]),
    (rf"A new ongoing partner who has {N} outside partners? a year", lambda x, n: x.shape == SHAPE["couple"] and x.together == {"new"} and x.partner.partners == n),
    ("has not tested", lambda x: x.tests(x.partner) is None and x.partner.status == Status()),
    *((f"tested negative {when}", lambda x, days=days: x.partner.status == Status(tested_days_ago=days) and x.tests(x.partner) is None)
      for when, days in (("today", 0), ("a week ago", 7), ("three months ago", 90), ("a year ago", 365))),
    (rf"your partner had {N} partners? a year until now", lambda x, n: x.partner.partners_before == n),
    ("there is no one else from now on", lambda x: x.alone),
    ("The same new couple, where your partner tested negative on the day you began", lambda x: x.is_like("newcouple_untested", tested=0)),
    ("The same couple two years on", lambda x: x.is_like("newcouple_untested", together="years")),
    ("The same couple ten years on", lambda x: x.is_like("newcouple_untested", together="long")))]


class parts_of:
    """A scenario as the phrases of a label ask about it."""
    def __init__(self, ds, raw, all_, sc):
        self.ds, self.all, self.sc, self.people, self.you, self.place = ds, all_, sc, sc.people, sc.people[0], sc.name.split("@")[1]
        self.partner = next((p for p in sc.people if p.name == "partner"), None)
        self.shape, self.together = [f"{ps.a}-{ps.b}" for ps in sc.partnerships], {ps.together for ps in sc.partnerships}
        self.alone, self.has_condoms = all(p.partners == 0 for p in sc.people), sc.system != "wsw"
        self.routine = lambda name: describe._routine(raw, name, self.place, pytest.fail)

    def of(self, field, who):
        return {getattr(p, field) for p in self.people if p.name in list(who)}

    def said(self, p, field):
        """A field of a person's routine, whether that is written as pieces or is a network behaviour."""
        return getattr(p.routine, field) if isinstance(p.routine, Prevention) else {**self.ds.config["strategies"], **self.ds.config["network"]["behaviours"]}[p.routine].get(field)

    def tests(self, p):
        return self.said(p, "testing_interval_days")

    def prep(self, p):
        return self.said(p, "prep")

    def is_like(self, other, tested=None, together=None):
        """Whether it is the scenario `other` with nothing changed but this."""
        like = self.all[f"{other}@{self.place}"]
        people = like.people if tested is None else (like.people[0], *(replace(p, status=Status(tested_days_ago=tested)) for p in like.people[1:]))
        return self.people == people and self.sc.partnerships == tuple(ps if together is None else replace(ps, together=together) for ps in like.partnerships)


def wrong_labels(ds, raw):
    """{scenario: what is wrong with its label}: a phrase that is not in `PHRASES`, one that is not true of it, or a number of outside partners left unsaid."""
    out, scenarios = {}, describe._read(ds, raw)[0]
    for name, sc in scenarios.items():
        x, rest = parts_of(ds, raw, scenarios, sc), sc.label
        while rest:
            found = next(((m, true) for text, true in PHRASES if (m := text.match(rest))), None)
            if found is None:
                out[name] = f"unknown: {rest}"
                break
            if not found[1](x, *(NUMBER[g] for g in found[0].groups())):
                out[name] = f"not true: {found[0][0]}"
                break
            rest = re.sub("^(?:[;,] and |[;,] | and )", "", rest[found[0].end():])
        for p in sc.people:
            if p.partners and not any(NUMBER[word] == p.partners for word in re.findall(rf"\b{N}\b", sc.label)):
                out.setdefault(name, f"does not say that {p.name} has {p.partners}")
    return out


def test_every_label_says_what_the_scenario_is(ds, raw):
    """The label is what a reader sees in a table or a figure. Each is taken apart into phrases, and each phrase is held against the scenario: numbers of partners,
    who tests, condoms, a known infection, how long they are together, who is joined to whom. A phrase the test does not know fails, so a new one has to be given its meaning here.
    WSW have no condoms in the model, and no label of theirs speaks of any."""
    assert wrong_labels(ds, raw) == {}
    assert not any("condom" in sc.label for name, sc in load(ds).items() if name.endswith("@wsw"))
    scenario = lambda x, name: x["scenarios"][name]
    for name, label, places in (
            ("group_two_open_tests", "Two ongoing partners, each with {a.partners outside partner} a year; all three of you test every three months, and never tests", PLACE_OF),
            ("couple_yours_2", "A couple of many years; you have one outside partner a year", PLACE_OF),
            ("group_two_open", "Two ongoing partners, each with {you.partners outside partner} a year; nobody tests", PLACE_OF),
            ("group_two_open", "Two ongoing partners; nobody tests", PLACE_OF),
            ("group_two_open", "Two ongoing partners, each with {a.partners outside partner} a year; all three of you test every three months", PLACE_OF),
            ("newcouple_untested", "A new couple; your partner had {you.partners_before partner} a year until now and has not tested, and there is no one else from now on", ["het_women", "het_men"]),
            ("couple_theirs_affair_2", "A couple of many years; your partner has two outside partners a year you do not know about, and uses no condoms with them", ["wsw"]),
            ("status_hiv_suppressed", "A couple of two years, neither with anyone else; your partner has HIV and is on treatment, whether it is suppressed is not known, and you are not on PrEP",
             ["msm", "het_women", "het_men"]),
            ("group_two_open_yearly", "Two ongoing partners, each with {a.partners outside partner} a year; all three of you test every three months", PLACE_OF),
            ("group_two_open_yearly_notify_poor", "Two ongoing partners, each with {a.partners outside partner} a year; all three of you test once a year; partners notify each other, as people usually do", PLACE_OF),
            ("group_two_open_tests_notify_usual", "Two ongoing partners, each with {a.partners outside partner} a year; all three of you test every three months; a diagnosis of one treats everyone the same day", PLACE_OF),
            ("group_open_3hop", "An ongoing partner whose other ongoing partner has {a3.partners outside partner} a year", PLACE_OF)):
        broken = copy.deepcopy(raw)
        scenario(broken, name)["label"] = label
        assert set(wrong_labels(ds, broken)) == {f"{name}@{place}" for place in places}, label


def test_the_partner_counts_are_what_the_survey_supports_as_the_notes_claim(ds, raw):
    """The file's `counts` against nsfg_partner_counts.csv, claim by claim, for women and men with partners of the other sex: the usual
    number of someone dating, and of someone who sees others, is the survey's mean to the nearest whole number; few is the median; many, and
    each high value, is a number that some have and few reach; before is the mean for women, and for men lies between the survey's two means;
    outside partners of 1 and 2 bracket women's mean and end at men's. WSW have the women's numbers. The figures quoted in the
    file's comment and in the document's table are the survey's, and the document's table has the file's numbers."""
    t = pd.read_csv(ds.root / "data" / "nsfg_partner_counts.csv")
    group = {"dating": "not living with a partner, any new partner in the year", "before": "newest ongoing partner began 0-2 months ago",
             "sees_others": "two or more ongoing partners", "outside": "living with a partner, sex with an earlier partner went on 3+ months after a new one began"}
    live_in = t[t.group == "living with a partner, sex with whom began 0-6 months ago"].set_index(["sex", "quantity"])
    t = t[t.group == t.role.map(group)].set_index(["role", "sex", "quantity"])
    mean, even = "mean new partners a year", "mean new partners a year, if undescribed partners are new as often as described ones"
    at = lambda role, sex, what, column="value": float(t.loc[(role, sex, what), column])
    assert raw["counts"]["wsw"] == raw["counts"]["het_women"]
    for sex, place in (("f", "het_women"), ("m", "het_men")):
        n = raw["counts"][place]
        assert n["usual"] == round(at("dating", sex, mean)) and n["sees_others"] == round(at("sees_others", sex, mean))
        assert n["few"] == at("dating", sex, "median") and n["sees_others_low"] <= at("sees_others", sex, "median")
        assert n["many"] == n["before_high"] == n["sees_others_high"] == 5 and n["before_low"] == 0
        assert 0.04 < at("dating", sex, "share with five or more") < 0.10 and 0.03 < at("before", sex, "share with five or more") < 0.12
        assert 0.10 < at("sees_others", sex, "share with five or more") < 0.30 and at("before", sex, "share with none") > 0.40
    assert raw["counts"]["het_women"]["before"] == round(at("before", "f", mean)) and at("before", "m", even) < raw["counts"]["het_men"]["before"] < at("before", "m", mean)
    assert 1 < at("outside", "f", mean) < 2 == round(at("outside", "m", mean))

    comment = "\n".join(line for line in (ds.root / "data" / "scenarios.yaml").read_text().split("\n") if line.startswith("#"))
    table = table_of("| New partners a year | Women with male partners |")
    rows = {row[0]: row[1:] for row in reversed(table)}          # of the two lines "The same, low and high", the first
    quoted = {"dating": "Dating, usual (the reference)", "before": "Before a couple or a closed group began", "sees_others": "An ongoing or new partner who also sees others",
              "outside": "Outside partners of someone in a couple"}
    two = lambda x: str(Decimal(str(x)).quantize(Decimal("0.01"), ROUND_HALF_UP))
    for role, row in quoted.items():
        for sex in "fm":
            figure, low, high = (two(at(role, sex, mean, column)) for column in ("value", "low", "high"))
            assert figure in comment and f"{figure} ({low}–{high})" in rows[row][-1], (role, sex)
    for sex, share in (("f", "5.5%"), ("m", "9.6%")):
        assert f"{at('dating', sex, 'share with five or more'):.1%}" == share and share in comment and share in rows["Dating, many"][-1]
        low = f"{at('before', sex, 'share with none'):.0%}"
        assert low in comment and low in rows["The same, low and high"][-1]
    # the comment's sentences, with every figure put in from the survey's table, or for Rosenberg 2011 (read in the paper) from the counts it is behind
    share, five = lambda role, sex, what: f"{at(role, sex, what):.0%}", "share with five or more"
    said = " ".join(line.lstrip("# ") for line in comment.split("\n"))
    rosenberg = raw["counts"]["msm"]["usual"]
    assert rosenberg == raw["counts"]["msm"]["before"] == 5
    for sentence in (
            f"mean {two(at('dating', 'f', mean))} for women and {two(at('dating', 'm', mean))} for men, and 5.5% and 9.6% have five or more. The median is {at('dating', 'f', 'median'):g}.",
            f"{two(at('before', 'f', mean))} for women; for men {two(at('before', 'm', mean))}, or {two(at('before', 'm', even))} if the partners that the survey",
            f"It is lower, {live_in.value['f', mean]:.1f} and {live_in.value['m', mean]:.1f}, for couples who already live together",
            f"({share('before', 'f', 'share with none')} of women, {share('before', 'm', 'share with none')} of men), five or more is not ({share('before', 'f', five)} and {share('before', 'm', five)})",
            f"{two(at('sees_others', 'f', mean))} for women and {two(at('sees_others', 'm', mean))} for men",
            f"{two(at('outside', 'f', mean))} for women and {two(at('outside', 'm', mean))} for men; Rosenberg 2011: a median of 2)",
            f"a median of {rosenberg} casual partners among men with no main partner; 2 and 15 are assumed", "Rosenberg's median is 2 for men with a main partner"):
        assert sentence in said, sentence
    assert f"Rosenberg 2011, median {rosenberg} casual partners among men with no main partner" in rows["Dating, usual (the reference)"][-1]
    assert "Rosenberg 2011, median 2 casual partners among men with a main partner" in rows["Outside partners of someone in a couple"][-1]

    order = ("het_women", "het_men", "msm", "wsw")
    for (label, *cells), word in zip(table[:4], ("usual", "few", "many", "before")):
        assert [float(x) for x in cells[:4]] == [raw["counts"][place][word] for place in order], label
    for i, word in ((4, "before"), (6, "sees_others")):
        assert table[i][0] == "The same, low and high"
        assert [tuple(map(float, x.split(" and "))) for x in table[i][1:5]] == [(raw["counts"][p][f"{word}_low"], raw["counts"][p][f"{word}_high"]) for p in order]
    assert [float(x) for x in table[5][1:5]] == [raw["counts"][place]["sees_others"] for place in order]


def test_a_word_for_a_number_of_partners_is_the_persons_own_kinds_and_labels_say_the_number(ds, raw):
    """In a line you - a - b, written with the same word for all three, everyone has the number of their own side: a woman's
    male partner the men's, his other partner the women's again; a stated side counts for someone who has one. A plain number is
    left alone, and closing a group moves the number a word stands for into the past. In a label a number comes with its noun, one or
    several, in words where there is a word."""
    spec = dict(label="{b.partners outside partner}, {a.partners_before partner} and {you.partners new partner}", family=2, measure="infections",
                you=dict(partners=0, partners_before="before"), people=dict(a=dict(partners="sees_others", partners_before="before"), b=dict(partners="sees_others")),
                partnerships=[dict(between=["you", "a"], together="new"), dict(between=["a", "b"], together="new")], group=dict(tell=False))
    n = COUNTS
    for place, other, label in (("het_women", "het_men", "two outside partners, 1.5 partners and no new partners"), ("het_men", "het_women", "three outside partners, one partner and no new partners"),
                                ("msm", "msm", "five outside partners, five partners and no new partners")):
        sc = describe._expand(ds, raw, "made_up", place, spec, pytest.fail)
        assert [(p.partners, p.partners_before) for p in sc.people] == [
            (0, n[place]["before"]), (n[other]["sees_others"], n[other]["before"]), (n[place]["sees_others"], None)] and sc.label == label
        closed = describe._expand(ds, raw, "made_up", place, {**spec, "group": dict(closed=True, tell=False), "label": "x"}, pytest.fail)
        assert [(p.partners, p.partners_before) for p in closed.people] == [(0, n[place]["before"]), (0, n[other]["before"]), (0, n[place]["sees_others"])]
        plain = describe._expand(ds, raw, "made_up", place, {**spec, "people": dict(a=dict(partners=4), b=dict(partners=0.5)), "label": "x"}, pytest.fail)
        assert [p.partners for p in plain.people] == [0, 4, 0.5]
    assert "five" not in " ".join(sc.label for name, sc in load(ds).items() if not name.endswith("@msm") and not name.startswith("dating_many"))
    assert not any(set("{}") & set(sc.label) for sc in load(ds).values())


def test_validation_rejects_each_broken_description(ds, raw, tmp_path):
    """A copy of the file broken one way at a time: `validate` says what is wrong and where. The faults are those only the file can
    have (keys, names, places, references, the inputs' levels), and enough of `check`'s to show that every scenario and every level
    reaches it. The file itself has none, `load` raises with the whole list, and a name given twice, which YAML would let the last
    one win, is refused with its line."""
    assert validate(ds, raw) == []
    couple = lambda x: x["scenarios"]["couple_theirs_known_2"]
    level = lambda x, name: next(entry for entry in x["screening"] if entry["input"] == name)

    def with_people(x, n):
        spec = couple(x)
        spec["people"] = {f"p{i}": {"partners": 0, "routine": "tests_none"} for i in range(1, n)}
        chain = ["you", *spec["people"]]
        spec["partnerships"] = [dict(between=[a, b], together="long") for a, b in zip(chain, chain[1:])]

    cases = [
        # `check`'s own, met on the way
        (lambda x: couple(x)["group"].pop("tell"), "scenario couple_theirs_known_2@msm: has a partnership and does not state `tell`"),
        (lambda x: couple(x)["people"]["partner"].update(status={"hiv": "suppressed"}), "known_2@msm: person partner: an HIV status with a routine that has PrEP"),
        (lambda x: x["scenarios"]["couple_exclusive"]["partnerships"][0].update(condoms="always"), "exclusive@wsw: partnership you-partner: condoms in a partnership between women"),
        (lambda x: couple(x)["people"]["partner"].update(status={"tested_days_ago": 30}), "partnership that is not new"),
        (lambda x: couple(x)["group"].update(tested_on_joining=True), "partnership that is not new"),
        (lambda x: with_people(x, 7), "7 people; a named group has at most 6"),
        (lambda x: x["scenarios"]["dating"]["you"].update(partners=0), "person you: fewer than one outside partner a year with unnamed"),
        (lambda x: couple(x)["people"].update(partner=dict(partners=0, cls="p2_4", routine="quarterly", ongoing="population")), "partners: 0 with ongoing"),
        (lambda x: couple(x)["people"]["partner"].update(routine="place", profile="versatile_anal"), "person partner: a profile needs a strategy or pieces"),
        (lambda x: couple(x)["people"]["partner"].update(ongoing="place"), "person partner: ongoing 'place'"),
        (lambda x: couple(x)["people"].update(you={"partners": 0}), "two people are named 'you'"),
        (lambda x: couple(x)["people"].update(other={"partners": 0}), "person other: has no path of partnerships to you"),
        (lambda x: couple(x)["partnerships"].append(dict(between=["partner", "you"], together="new")), "partnered already"),
        (lambda x: couple(x)["partnerships"].append(dict(between=["you", "nobody"], together="new")), "no person is named 'nobody'"),
        (lambda x: couple(x)["people"]["partner"].update(routine="weekly"), "routine 'weekly' is neither"),
        (lambda x: couple(x)["people"]["partner"].update(routine=["place"]), "person partner is not hashable"),
        (lambda x: couple(x).update(measure="infection"), "measure 'infection' is not an output"),
        # the scenarios
        (lambda x: x.update(notes=1), "scenario file: unknown key 'notes'"),
        (lambda x: x.pop("reference"), "scenario file: does not state reference"),
        (lambda x: x.update(scenarios=[]), "scenarios: [] is not a mapping"),
        (lambda x: x["scenarios"].update(empty=None), "scenario empty: None is not a mapping"),
        (lambda x: couple(x).update(note="x"), "scenario couple_theirs_known_2: unknown key 'note'"),
        (lambda x: couple(x).pop("you"), "scenario couple_theirs_known_2: does not state you"),
        (lambda x: couple(x).pop("measure"), "scenario couple_theirs_known_2: does not state measure"),
        (lambda x: couple(x)["people"]["partner"].update(partner=2), "person partner: unknown key 'partner'"),
        (lambda x: couple(x)["people"]["partner"].pop("partners"), "person partner: does not state partners"),
        (lambda x: couple(x)["label"]["by_place"].pop("default"), "scenario couple_theirs_known_2@msm: label says nothing for msm and has no default"),
        (lambda x: couple(x)["label"]["by_place"].update(nowhere="x"), "scenario couple_theirs_known_2: label: by_place: unknown key 'nowhere'"),
        (lambda x: couple(x)["label"]["by_place"].update(wsw=3), "scenario couple_theirs_known_2: label 3 is not text"),
        (lambda x: couple(x)["label"].update(by_place="x"), "scenario couple_theirs_known_2: label: by_place: 'x' is not a mapping"),
        (lambda x: couple(x)["people"].update(partner=None), "person partner: None is not a mapping"),
        (lambda x: couple(x)["people"]["partner"].update(status={"hsv": "positive"}), "person partner: status: unknown key 'hsv'"),
        (lambda x: couple(x)["you"].update(who={"age": 30}), "person you: who: unknown key 'age'"),
        (lambda x: couple(x)["partnerships"][0].pop("together"), "partnership you-partner: does not state together"),
        (lambda x: couple(x)["partnerships"][0].update(since=3), "partnership you-partner: unknown key 'since'"),
        (lambda x: couple(x)["partnerships"][0].update(between=["you"]), "between ['you'] is not the names of two people"),
        (lambda x: couple(x)["group"].update(open=True), "group: unknown key 'open'"),
        (lambda x: couple(x)["group"].update(closed="yes"), "group: closed 'yes' is not true or false"),
        (lambda x: couple(x).update(places=["msm", "moon"]), "scenario couple_theirs_known_2: place 'moon'"),
        (lambda x: couple(x).update(places=[]), "scenario couple_theirs_known_2: has no place"),
        (lambda x: couple(x).update(reference="dating_6"), "scenario couple_theirs_known_2: reference 'dating_6' is not a scenario"),
        (lambda x: couple(x).update(reference="couple_yours_2_casual"), "reference couple_yours_2_casual is not evaluated in wsw"),
        (lambda x: couple(x).update(reference="couple_theirs_known_2"), "scenario couple_theirs_known_2: is its own reference"),
        (lambda x: x.update(reference="dating_6"), "scenario couple_theirs_known_2: reference 'dating_6' is not a scenario"),
        (lambda x: x["scenarios"]["dating"].update(places=7), "scenario dating: places: 7 is not a list"),
        (lambda x: couple(x)["places"].append("msm"), "scenario couple_theirs_known_2: a place is there twice"),
        (lambda x: couple(x).update(label=None), "scenario couple_theirs_known_2: label None is not text"),
        (lambda x: couple(x).update(family="one"), "scenario couple_theirs_known_2: family 'one' is not a whole number"),
        (lambda x: x["scenarios"]["newcouple_untested"]["people"]["partner"].update(partners="lots"), "scenario newcouple_untested@wsw: person partner: partners: 'lots' is neither a number nor a word of `counts`: few, usual, many,"),
        (lambda x: couple(x)["you"].update(partners_before="befor"), "scenario couple_theirs_known_2@het_men: person you: partners_before: 'befor' is neither"),
        (lambda x: level(x, "hops")["levels"]["two"]["people"]["a2"].update(partners="see_others"), "scenario group_open_1hop@msm: person a2: partners: 'see_others' is neither"),
        # the numbers of partners by kind of person, and labels
        (lambda x: x.pop("counts"), "scenario file: does not state counts"),
        (lambda x: x["counts"].pop("wsw"), "counts: does not state wsw"),
        (lambda x: x["counts"].update(moon={}), "counts: unknown key 'moon'"),
        (lambda x: x["counts"]["het_men"].pop("before"), "counts: het_men: does not state before"),
        (lambda x: x["counts"]["het_men"].update(before="1,5"), "counts: het_men: before: '1,5' is not a number from 0 up"),
        (lambda x: x["counts"]["msm"].update(few=-1), "counts: msm: few: -1 is not a number from 0 up"),
        (lambda x: x["places"]["het_men"].update(side="women"), "counts: 2 places are for women of the het system"),
        (lambda x: x["places"].pop("het_men"), "counts: unknown key 'het_men'"),
        (lambda x: x["scenarios"]["group_two_open"].update(label="Two, each with {d.partners partner}"), "scenario group_two_open@msm: label: {d.partners partner} has no number (nobody is named 'd')"),
        (lambda x: x["scenarios"]["dating"].update(label="Dating, {you.partners_before partner}"), "scenario dating@wsw: label: {you.partners_before partner} has no number (partners_before of you is None)"),
        (lambda x: x["scenarios"]["dating"].update(label="Dating, {you.partners}"), "scenario dating@wsw: label: 'Dating, {you.partners}' has a brace that is not"),
        (lambda x: x["scenarios"]["newcouple_untested"]["people"]["partner"].update(partners=None), "person partner: partners None is not a finite number"),
        (lambda x: x["scenarios"]["newcouple_untested"]["people"]["partner"].update(partners=-1), "person partner: partners is negative"),
        (lambda x: x.update(not_yet=[]), "scenario file: unknown key 'not_yet'"),
        # the places and the routines
        (lambda x: x["places"]["msm"].update(side="women"), "place msm: 'msm', 'women' is not a system and a side of it"),
        (lambda x: x["places"]["msm"].pop("routine"), "place msm: does not state routine"),
        (lambda x: x["places"]["msm"].update(pool="msm"), "place msm: unknown key 'pool'"),
        (lambda x: x["routines"].update(annual={"condoms": "none"}), "routine annual: is also the name of a network behaviour"),
        (lambda x: x["routines"].update({BIO: {"condoms": "none"}}), f"routine {BIO}: is also the name of a network behaviour or a strategy"),
        (lambda x: x["routines"].update(place={"condoms": "none"}), "routine place: is also the name"),
        (lambda x: x["routines"]["prep_off"].update(prepp="none"), "routine prep_off: unknown key 'prepp'"),
        (lambda x: x["routines"]["prep_off"].update(prep="oral_magic"), "routine prep_off: prep 'oral_magic'"),
        (lambda x: x["routines"]["vaccinated"]["by_place"]["msm"].update(vaccines=["flu"]), "routine vaccinated: msm: vaccines ('flu',)"),
        (lambda x: x["routines"]["prep_off"].update(vaccines={"hbv": True}), "routine prep_off: has a mapping or a list of lists in it"),
        (lambda x: x["routines"]["affair"].update(condoms="none"), "routine affair: unknown key 'condoms'"),
        (lambda x: x["routines"]["affair"]["by_place"].update(moon={}), "routine affair: by_place: unknown key 'moon'"),
        (lambda x: x["routines"]["affair"]["by_place"].pop("default"), "routine affair: says nothing for wsw, where it is used, and has no default"),
        # the inputs
        (lambda x: level(x, "telling").update(base="group_two"), "input telling: base 'group_two' is not a scenario"),
        (lambda x: level(x, "telling").update(input="hops"), "input hops: is there 2 times"),
        (lambda x: level(x, "telling").update(measure="days"), "input telling: measure 'days' is not an output"),
        (lambda x: level(x, "telling").update(measure="infections_trichomoniasis"), "input telling: measure 'infections_trichomoniasis' is not an output of the msm system"),
        (lambda x: level(x, "condoms_in_partnership").update(places=["het_men", "msm"], measure="infections_trichomoniasis"), "not an output of the msm system"),
        (lambda x: level(x, "telling").update(note="x"), "input telling: unknown key 'note'"),
        (lambda x: level(x, "telling").update(input=["telling"]), "input ['telling']: its name is not text"),
        (lambda x: level(x, "telling")["levels"].pop("telling"), "input telling: has fewer than two levels"),
        (lambda x: level(x, "your_partners_dating").update(base="dating"), "input your_partners_dating: base 'dating' is the file's reference"),
        (lambda x: level(x, "your_act_profile")["places"].append("msm"), "input your_act_profile: a place is there twice"),
        # a mapping stated where the base scenario has a plain value
        (lambda x: level(x, "your_partners_dating")["levels"]["usual"]["you"].update(partners={"x": 1}), "your_partners_dating=usual@msm: person you is not hashable"),
        (lambda x: level(x, "your_doxypep")["levels"]["doxy_on"]["you"].update(routine={"condoms": "none"}), "your_doxypep=doxy_on@msm: person you is not hashable"),
        (lambda x: level(x, "telling")["levels"].update(third={"places": ["msm"]}), "input telling: level third: changes nothing"),
        (lambda x: level(x, "telling")["levels"]["telling"].update(label="x"), "input telling: level telling: unknown key 'label'"),
        (lambda x: level(x, "telling")["levels"]["telling"]["group"].update(told=True), "input telling: level telling: group: unknown key 'told'"),
        (lambda x: level(x, "outside_encounters")["levels"]["five"]["options"].update(budget=5), "level five: options: unknown key 'budget'"),
        (lambda x: level(x, "outside_encounters")["levels"]["five"]["options"].update(calculation="simple"), "level five: options: unknown key 'calculation'"),
        (lambda x: level(x, "outside_encounters")["levels"]["five"]["options"].update(couple_budget=-5), "level five: options: couple_budget=-5: a positive number"),
        (lambda x: level(x, "outside_encounters")["levels"]["five"]["options"].update(couple_budget=[5]), "level five: options: couple_budget=[5]: a positive number"),
        (lambda x: level(x, "outside_encounters")["levels"]["five"]["options"].update(backdate="no"), "level five: options: backdate='no': one of"),
        (lambda x: level(x, "outside_encounters")["levels"]["five"]["options"].update(joint="lumped"), "level five: options: unknown key 'joint'"),
        (lambda x: level(x, "test_dates")["levels"]["together"]["sim"].update(dates=5), "level together: sim: unknown key 'dates'"),
        (lambda x: level(x, "test_dates")["levels"]["together"]["sim"].update(tests="weekly"), "level together: sim: tests='weekly': one of"),
        (lambda x: level(x, "test_dates")["levels"]["together"]["sim"].update(replicates=0), "level together: sim: unknown key 'replicates'"),
        (lambda x: level(x, "test_dates")["levels"]["together"]["sim"].update(seed=7), "level together: sim: unknown key 'seed'"),
        (lambda x: level(x, "new_partners_class")["levels"]["p2"]["places"].append("moon"), "level p2: place 'moon'"),
        (lambda x: level(x, "condoms_in_partnership")["levels"]["half"].update(places=["wsw"]), "level half: place wsw is not one of its input's"),
        (lambda x: x["scenarios"]["couple_yours_2"].update(places=["msm"]), "input your_condoms_outside: place het_women is not one of its base scenario's"),
        (lambda x: level(x, "condoms_in_partnership")["places"].append("wsw"), "input condoms_in_partnership: scenario condoms_in_partnership=half@wsw: "),
        (lambda x: level(x, "ongoing_partners")["levels"]["one"]["people"].update(z=None), "level one: takes out z, whom group_two_open does not have"),
        (lambda x: level(x, "hops")["levels"]["two"]["partnerships"][0].pop("together"), "level two: partnership a-a2: does not state together"),
        # a partner of known status: who they may be partnered with, a measure that counts another infection, a reading with no figure for it
        (lambda x: x["scenarios"]["group_open_2hop"]["people"]["a2"].update(status={"hiv": "on_treatment"}, routine="tests_none"), "group_open_2hop@het_men: person a2: HIV status 'on_treatment' with a partner other than you, a,"),
        (lambda x: x["scenarios"]["status_hiv_on_treatment"].update(measure="infections_hsv2"), "status_hiv_on_treatment@msm: measure 'infections_hsv2' counts hsv2 alone, and what is known of a partner is hiv"),
        (lambda x: level(x, "known_hsv2").update(measure="infections_hiv"), "input known_hsv2: measure 'infections_hiv' counts hiv alone, and what is known of a partner is hsv2"),
        (lambda x: level(x, "known_hsv2")["levels"]["positive"].update(options={"lasting": "steady"}), "input known_hsv2: level positive: options: lasting='steady' has no figure"),
        (lambda x: level(x, "known_hsv2")["levels"]["positive"].update(label="x"), "input known_hsv2: level positive: unknown key 'label'"),
        (lambda x: level(x, "known_hsv2")["levels"]["positive"]["people"]["partner"].update(status={"hsv": "positive"}), "level positive: person partner: status: unknown key 'hsv'"),
    ]
    for breaks, fault in cases:
        broken = copy.deepcopy(raw)
        breaks(broken)
        errors = validate(ds, broken)
        assert any(fault in e for e in errors), (fault, errors)

    broken = copy.deepcopy(raw)
    couple(broken)["group"].pop("tell")
    path = tmp_path / "scenarios.yaml"
    path.write_text(yaml.safe_dump(broken, sort_keys=False))
    for read in (load, load_inputs):
        with pytest.raises(ValueError, match="scenario validation failed") as raised:
            read(ds, path)
        assert all(f"couple_theirs_known_2@{place}: has a partnership" in str(raised.value) for place in PLACE_OF)
    path.write_text("places: {}\nscenarios:\n  dating: {label: one}\n  dating: {label: two}\n")
    with pytest.raises(ValueError, match="line 3: 'dating' is there twice"):
        load(ds, path)


def test_a_level_is_its_change_worked_into_the_base_scenario(ds, raw):
    """What each kind of change does, against scenarios written out here: a person taken out goes with their partnership; a person
    and a partnership are added, and give the group of the scenario that has them; a partnership is matched whichever way round its
    two people are named; null goes back to nothing stated; closing a group gives those who had outside partners a past of as many,
    keeps a past that is stated, and states none for the others or for a population type (in the file everyone has one). Whoever is given no routine has the
    place's. A level that says what the base says is the base itself."""
    scenarios, inputs = load(ds), {x.name: x for x in load_inputs(ds)}
    at = lambda name, level, place: dict(next(x for x in inputs[name].levels if x.name == level).scenarios)[place]
    alike = lambda a, b: (a.system, a.people, a.partnerships, a.tell) == (b.system, b.people, b.partnerships, b.tell)
    assert {x["input"] for x in raw["screening"]} == set(inputs) and len(inputs) == 39
    scenarios_of = {name: dict(x.bases) for name, x in inputs.items()}
    for place in PLACE_OF:
        assert alike(at("ongoing_partners", "one", place), scenarios[f"group_open_1hop@{place}"])
        assert at("ongoing_partners", "two", place) is dict(inputs["ongoing_partners"].bases)[place] == scenarios[f"group_two_open@{place}"]
        assert alike(at("ongoing_partners", "three", place), scenarios[f"group_three_open@{place}"])
        assert all(alike(at("hops", n, place), scenarios[f"group_open_{hops}hop@{place}"]) for n, hops in (("one", 1), ("two", 2), ("three", 3)))
        assert alike(at("partner_test_days_ago", "days_7", place), scenarios[f"newpartner_tested_7@{place}"])
        assert at("partner_test_days_ago", "never", place) == scenarios[f"newpartner_untested@{place}"]
        assert alike(at("tested_on_joining", "tested", place), scenarios[f"group_closed_tested@{place}"])
        assert alike(at("time_together", "long", place), scenarios[f"couple_long@{place}"])
        assert alike(at("known_hsv2", "unknown", place), scenarios[f"status_unknown@{place}"]) and at("known_hsv2", "positive", place) is scenarios_of["known_hsv2"][place]
        closed, open_ = at("closed_or_open", "closed", place), scenarios[f"group_open_1hop@{place}"]
        assert closed.people == (open_.people[0], replace(open_.people[1], partners=0)) and closed.partnerships == open_.partnerships
        assert closed.name == f"closed_or_open=closed@{place}" and closed.reference == f"dating@{place}"
    assert alike(at("your_unnamed_casual", "casual", "msm"), scenarios["couple_yours_2_casual@msm"])
    assert inputs["outside_encounters"].levels[0].options == (("couple_budget", None),) and inputs["test_dates"].levels[1].sim == (("tests", "staggered"),)
    assert [x.name for x in inputs["new_partners_class"].levels if "msm" in dict(x.scenarios)] == ["usual_mix", "p0_1", "p2_4", "p5_9", "p10_19", "p20_49", "p50plus"]

    spec = dict(people={"partner": dict(partners=2, status=dict(tested_days_ago=7, hsv2="positive"))},
                partnerships=[dict(between=["you", "partner"], condoms="always", together="new")])
    edited = describe._edited(spec, dict(people={"partner": {"status": {"tested_days_ago": None}}},
                                         partnerships=[dict(between=["partner", "you"], condoms=None, encounters=20)]))
    assert edited == dict(people={"partner": dict(partners=2, status=dict(hsv2="positive"))},
                          partnerships=[dict(between=["partner", "you"], together="new", encounters=20)])
    assert spec["people"]["partner"]["status"] == dict(tested_days_ago=7, hsv2="positive")                  # the base is left as it was

    spec = dict(label="", family=4, measure="infections", you=dict(partners=0, who=dict(partner_class="p5_9", days_since_test=7)), people=dict(a=dict(partners=3, partners_before=5), b=dict(partners=3), c=dict(partners=None, cls="p5_9")),
                partnerships=[dict(between=["you", who], together="new") for who in "abc"], group=dict(closed=True, tell=False))
    for place, own in (("msm", "quarterly"), ("het_women", "unscreened")):
        people = describe._expand(ds, raw, "made_up", place, spec, pytest.fail).people
        assert [(p.name, p.routine, p.partners, p.partners_before) for p in people] == [("you", own, 0, None), ("a", own, 0, 5), ("b", own, 0, 3), ("c", own, 0, None)]
        assert people[0].who == (("days_since_test", 7), ("partner_class", "p5_9"))         # in one order, however written: it keys the run's caches
        # everyone tested on joining: beside what is known of a partner, not in place of it
        known = {**spec, "people": {"a": {"partners": 0, "routine": "tests_none", "status": {"hsv2": "positive", "hiv": "suppressed"}}, "b": {"partners": 0}},
                 "partnerships": spec["partnerships"][:2], "group": dict(spec["group"], tested_on_joining=True)}
        assert [p.status for p in describe._expand(ds, raw, "made_up", place, known, pytest.fail).people] == [
            Status(), Status(hsv2="positive", hiv="suppressed", tested_days_ago=0), Status(tested_days_ago=0)]


def test_no_two_levels_of_a_stage_two_input_are_the_same_description_in_any_place(ds, filed):
    """An input's levels differ in every place it is judged in: in what they describe (the scenario, whatever its name, the settings of
    the calculation, those of the simulation), and in the number the network calculation gives, in some of four draws. In both
    calculations that number is finite and not negative in every draw: most levels are no scenario of the file, so nothing else
    evaluates them. The levels that are settings of the simulation have no number here.
    A headline has no joint chain in it, so those are read off the cheaper one."""
    sites, headline = ([run, run.simple()] for run in (filed, filed.variant(joint="lumped")))
    for x in load_inputs(ds):
        for place, base in x.bases:
            here = [(level, dict(level.scenarios)[place]) for level in x.levels if place in dict(level.scenarios)]
            assert len(here) >= 2 and base == filed.scenarios[base.name]
            for (one, a), (two, b) in itertools.combinations(here, 2):
                assert (replace(a, name=""), one.options, one.sim) != (replace(b, name=""), two.options, two.sim), (x.name, place, one.name, two.name)
            if not any(level.sim for level, _ in here):
                figures, checks = ([(run.variant(**dict(level.options)) if level.options else run).risk(sc)[x.measure] for level, sc in here]
                                   for run in (headline if x.measure.startswith("infections") else sites))
                assert np.isfinite(figures + checks).all() and np.min(figures + checks) >= 0, (x.name, place)
                for (m, one), (n, two) in itertools.combinations(enumerate(figures), 2):
                    assert not np.array_equal(one, two), (x.name, place, here[m][0].name, here[n][0].name)


def test_each_variation_of_usual_notification_changes_what_it_should(filed):
    """The five variations of the document, for the two groups it names, on days infected. In the couple nobody is there to pass a notice on to and the partner is
    a main one, so those three give the figures of *usual* to the last digit. With two partners, fewer people treated or notified leaves more days, and the
    chances of main partners fewer. Treating the whole person leaves fewer with notification and without. The bounds are those the document gives: nobody notified, and everyone."""
    measure, near = "days_infected_ex_trich", lambda x: x * (1 + 1e-9)
    for place in PLACE_OF:
        for name, perfect in (("couple_theirs_known_2", "couple_theirs_known_2_notify"), ("group_two_open_tests", "group_two_open_tests_tell")):
            usual, none, best = (filed.risk(f"{x}@{place}")[measure] for x in (f"{name}_notify_usual", name, perfect))
            found = {what: (filed.variant(**settings) if settings else filed).risk(sc) for what, (sc, settings) in describe.variations(filed.scenarios[f"{name}_notify_usual@{place}"]).items()}
            assert list(found) == ["passed_on_less", "not_passed_on", "nobody_at_once", "whole_person", "casual_as_main"]
            days = {what: x[measure] for what, x in found.items()}
            if name.startswith("couple"):
                as_usual = filed.risk(f"{name}_notify_usual@{place}")
                assert all(np.array_equal(found[what][key], x) for what in ("passed_on_less", "not_passed_on", "casual_as_main") for key, x in as_usual.items()), place
            else:
                assert (usual < days["passed_on_less"]).any() and (days["passed_on_less"] < days["not_passed_on"]).all() and (days["casual_as_main"] < usual).all(), place
            assert (usual < days["nobody_at_once"]).all() and (days["whole_person"] <= near(usual)).all(), (name, place)
            whole = filed.variant(treats="person").risk(f"{name}@{place}")[measure]
            assert all((x <= near(whole if what == "whole_person" else none)).all() and (near(x) >= best).all() for what, x in days.items()), (name, place)


def test_every_notebook_scenario_loads_and_evaluates_at_four_draws(ds, filed):
    """Every scenario of the file in every place, in both calculations: the outputs are exactly the ones its system has (no
    trichomoniasis among MSM), each a finite number in every draw, no probability is outside 0 to 1 and no count or number of days below 0
    or, for days, above 365 for one infection. Every scenario with a partnership says whether people notify."""
    names = list(load(ds))
    assert len(names) == 220
    for run in (filed, filed.simple()):
        for name in names:
            sc, risk = filed.scenarios[name], run.risk(name)
            ks = ds.config["network"]["systems"][sc.system]["pathogens"]
            assert set(risk) == set(describe.output_keys(ds, sc.system)) and {f"fp_{k}" for k in ks} <= set(risk)
            assert {key for key in risk if key.startswith("per_year_")} == {f"per_year_{k}" for k in ks if k in CURABLE} | {"per_year_ex_trich"}
            assert (sc.system == "msm") == (not any("trichomoniasis" in key for key in risk))
            for key, x in risk.items():
                assert x.shape == (4,) and np.isfinite(x).all() and (x >= 0).all(), (name, key)
                if key in ks or key.startswith(("any", "hpv", "curable", "fp_")):
                    assert (x <= 1).all(), (name, key)
                if key.startswith("days_infected_") and key != "days_infected_ex_trich":
                    assert (x <= 365).all(), (name, key)
            assert not sc.partnerships or isinstance(sc.tell, (bool, Notification))


# ------------------------------------------------------------------------------------------------------------------
# The independent simulation (`safer.scenario.sim`)
# ------------------------------------------------------------------------------------------------------------------
# Its error is known (each result has a standard error, `_se`), so every comparison is within `NEAR` of them, with the random
# numbers fixed by the seed. That says something only where the error is small: `power` asks how many standard errors a rate
# 10% off would move the expected value, and the tests want `FAR` of them: `NEAR` and two more. Neither depends on where
# this seed's results happen to lie, so another stream of random numbers would do as well.

NEAR, FAR = 4, 6
IN_LAW = dict(course="exponential", encounters="smooth")        # with `sim.lumped`: the joint chain in law


def made_up_spec(**given):
    """A spec for `simulate_rates` of people with one compartment each: silent infections of `years` years, never tested for,
    unless `given` says otherwise. `T1` and `encounters` say who is joined to whom."""
    n = given["n"]
    plain = dict(scenario="made up", infection="any", draw=0, sites=[["any"]] * n, T1={}, encounters={}, age=dict.fromkeys(given.get("encounters", {}), 2.0),
                 nat=[[(365.0 * years, 0.0, 0.0, 0.0)] for years in given.get("years", [1.0] * n)], mean=[[(1.0, 0.0)]] * n, interval=[None] * n,
                 covers=[[1.0]] * n, asked=[None] * n, inflow=[[0.0]] * n, prior=[[0.0]] * n, protected=[0.0] * n, alternatives=[None] * n, tell=False, lasting=False,
                 seeds=[(j, 0) for j in range(1, n)])
    return {**plain, **{name: x for name, x in given.items() if name != "years"}}


def apart(got, one, other):
    """How many of a result's standard errors lie between two values of it, {name: value}, at the name where they are most."""
    return max(abs(one[name] - other[name]) / got[f"{name}_se"] for name in one)


def near(got, want, within=NEAR):
    """Whether every result of the simulation named in `want` is within `within` standard errors of it."""
    return apart(got, {name: got[name] for name in want}, want) <= within


def power(results, formulas, rates, changes=(0.9, 1.1)):
    """How far the simulation's error lets a mistake be seen: for the rate and the direction hardest to see, how many standard
    errors one rate 10% off moves the expected value of `results`, each beside a formula {name: value} of the list `rates`."""
    off = lambda which, by: [x * (by if at == which else 1.0) for at, x in enumerate(rates)]
    return min(max(apart(got, formula(*off(which, by)), formula(*rates)) for got, formula in zip(results, formulas)) for which in range(len(rates)) for by in changes)


def one_seed(spec, at=0, **options):
    """Mode "seed" for one of a spec's seeds (its number): reach and its error; for a lasting infection by today and by the read-out."""
    got = sim.simulate_rates(dict(spec, seeds=[spec["seeds"][at]]), sim.SimOptions(**options))
    if not spec["lasting"]:
        return dict(reach=got["reach"][0], reach_se=got["reach_se"][0])
    return {f"{name}{end}": x for end in ("", "_se") for name, x in zip(("by_today", "by_then"), got[f"reach{end}"][0])}


def year_of_a_group(Q, you=lambda m: m & 1):
    """per_year, share_infected and first_passage of a joint chain's generator, for the states in which `you` are infected."""
    pi, sick = dense_pi(Q), np.array([bool(you(m)) for m in range(len(Q))])
    free, into = ~sick, Q[np.ix_(~sick, sick)].sum(1)
    held = expm_series(Q[np.ix_(free, free)])
    return dict(per_year=pi[free] @ into, share_infected=pi[sick].sum(), first_passage=1 - pi[free] @ held.sum(1) / pi[free].sum())


def path(spec, **options):
    return sim.simulate_rates(spec, sim.SimOptions(mode="path", **{"path_years": 1e6, **options}))


@pytest.mark.parametrize("ages", [{(0, 1): 0.7}, {(0, 1): 0.2, (1, 2): 1.5}, {(0, 1): 1.5, (1, 2): 0.2}, {(0, 1): 0.0, (1, 2): 0.8}, {(0, 1): 0.6, (1, 2): 0.0},
                                  {(0, 1): 0.0, (1, 2): 0.0}],
                         ids=["a couple", "you came second", "you came first", "you begin today", "someone joins today", "everything begins today"])
def test_the_simulation_of_groups_with_a_past_is_the_chain_over_time(ages):
    """A made-up couple, and lines of three whose partnerships began on different days, today among them. Each person carried it on the day they joined with a
    chance of more than a half. The simulation lives through every group from its first day to a year from now: your infections over that year,
    the share of it you are infected and first passage are the engine's, and so is the chance that what is left of what people brought
    reaches you, for one infection's reach at a time (a couple; with three, what is left is taken with the engine's own reaches,
    an approximation, so the exact chain of `lived_through` stands beside it). Where you join an established couple today, so is the chance that anything
    the two hold today reaches you, which is no approximation. The simulation would show it if the past, or what people carry today, were left out or the
    partnerships had begun on the same day."""
    n, rng = 1 + max(map(max, ages)), np.random.default_rng(31)
    edges = {pair: tuple(rng.uniform(0.6, 1.5, (2, D))) for pair in ages}
    brought = np.where(np.array([any(i in pair and age > 0 for pair, age in ages.items()) for i in range(n)])[:, None], rng.uniform(0.6, 0.9, (n, D)), 0.0)
    prior = [0.0 if brought[i].any() else 0.4 for i in range(n)]                            # you too, if you begin today
    rates = replace(make_group(n, edges, rng.uniform(1.0, 1.6, (n, D)).tolist(), ages=ages, inflow=list(rng.uniform(0.02, 0.1, (n, D))), prior=prior), delta=np.zeros((n, D)))
    z = SiteRates(n=n, tell=False, treats="site", owner=np.arange(n), eta=rates.eta, rho=rates.rho, delta=rates.delta, inflow=rates.inflow, prior=rates.prior, age=rates.age,
                  start=brought)
    figures = lambda group: (lambda x: dict(per_year=x["per_year"][1], share_infected=x["infected"][0][1], first_passage=x["first_passage"][1]))(engine.site_chain(group))
    spec = sim.lumped(rates, 1, start=brought)
    got = path(spec, replicates=16000, **IN_LAW)
    assert near(got, figures(z)) and got["years"] == 16000
    assert apart(got, figures(z), figures(replace(z, start=0 * brought, prior=0 * z.prior))) > FAR and apart(got, figures(z), figures(replace(z, start=None))) > FAR
    if not brought.any():
        assert "left_over" not in sim.simulate_rates(dict(spec, seeds=[]), sim.SimOptions(replicates=10, **IN_LAW))
        return
    if len(set(ages.values())) > 1 and min(ages.values()) > 0:
        same = replace(z, age=np.where(z.age > 0, max(ages.values()), z.age))
        assert apart(got, figures(z), figures(same)) > NEAR
    # what is left: from the states of today, and the chance that each set of infected people reaches you
    Q, sets = joint_of(rates, 1, inflow=np.zeros(n)), np.arange(2, 1 << n, 2)
    together = np.linalg.solve(-Q[np.ix_(sets, sets)], Q[np.ix_(sets, sets + 1)].sum(1))
    alone = engine._followed(replace(z, inflow=0 * z.inflow, prior=0 * z.prior))[0][:, 1]
    want = alone[sets] @ together / alone[::2].sum()
    left = sim.simulate_rates(dict(spec, seeds=[]), sim.SimOptions(replicates=30000, **IN_LAW))
    assert near(left, dict(left_over=want)) and apart(left, dict(left_over=want), dict(left_over=0.8 * want)) > FAR
    if ages[0, 1] == 0:
        held = dict(held_today=engine.held_today(z)["reached"][1])
        assert near(left, held) and apart(left, held, dict(held_today=0.8 * held["held_today"])) > FAR and held["held_today"] > want
    else:
        assert "held_today" not in left
    built = engine.left_over(z, [engine.reach_lumped(rates)])["reached"][0, 1]
    assert close(built, want, rtol=1e-9) if n == 2 else want * (1 - 1e-9) <= built < 1.15 * want


def test_the_simulation_of_one_person_alone_has_the_closed_forms_with_symptoms_tests_and_a_share_of_people_tested():
    """One person: infections arrive at `lam` a year; some show symptoms and are treated after a while, the rest clear or are
    found by a dated test that can miss them; and only some people's tests look for it. With D the untreated years of
    `model.expected_untreated_days`: lam / (1 + lam D) a year, infected lam D / (1 + lam D) of the time, each averaged over
    the two kinds of people, and first passage 1 - exp(-lam) whoever they are."""
    def alone(lam, days, symptoms, treat, finds, interval, covers):
        D = [expected_untreated_days(days, symptoms, treat, finds, every) / 365 for every in (interval, None)]
        mix = lambda f: covers * f(D[0]) + (1 - covers) * f(D[1])
        return dict(per_year=mix(lambda x: lam / (1 + lam * x)), share_infected=mix(lambda x: lam * x / (1 + lam * x)), first_passage=1 - np.exp(-lam))

    # nobody is tested; most have symptoms; all have, and wait for treatment; all are tested, by a poor test; a share are
    cases = [[0.5, 150.0, 0.0, 50.0, 0.5, 900.0, 0.0], [0.3, 2000.0, 0.9, 50.0, 0.5, 100.0, 0.0], [0.5, 1500.0, 1.0, 100.0, 0.5, 100.0, 0.0],
             [0.4, 3000.0, 0.0, 100.0, 0.3, 100.0, 1.0], [0.4, 500.0, 0.0, 1.0, 0.8, 60.0, 0.75]]
    person = lambda lam, days, symptoms, treat, finds, **tested: made_up_spec(n=1, nat=[[(days, symptoms, treat, finds)]], inflow=[[lam]], **tested)
    results = [path(person(*own[:5], interval=[own[5]], covers=[[own[6]]]), enough=30000) for own in cases]
    for got, own in zip(results, cases):
        assert near(got, alone(*own)) and got["infections_of_you"] == round(got["per_year"] * got["years"]), own
    assert power(results, [lambda *off, own=own: alone(*np.multiply(off, own)) for own in cases], [1.0] * 7) > FAR
    # the tests that someone whose routine tests do not look for it asks for
    for interval, covers in (None, 1.0), (500.0, 0.0):
        assert near(path(person(*cases[3][:5], interval=[interval], covers=[[covers]], asked=[100.0]), enough=3000), alone(*cases[3]))


def test_the_simulation_of_a_silent_untested_pair_with_poisson_encounters_agrees_with_the_closed_form():
    """Test 27. By seed: one infection of the partner reaches you with chance h / (h + rho), h the encounters a year times the
    chance in each (encounters at random times, of which a share transmit). As a path: the four states of the pair, solved here."""
    n, spec = 25.0, lambda into, rho, inflow: made_up_spec(
        n=2, years=[1 / x for x in rho], encounters={(0, 1): n}, inflow=[[x] for x in inflow], T1={(0, 1): np.array([[into[0] / n]]), (1, 0): np.array([[into[1] / n]])})
    got = one_seed(spec((0.5, 0.1), (1.0, 1.2), (0.0, 0.0)), encounters="poisson")
    assert got["reach_se"] < 0.007 and near(got, dict(reach=0.5 / 1.7))

    def pair(lam_you, lam_partner, into_you, into_partner, rho_you, rho_partner):
        return year_of_a_group(dense_joint(np.array([[0, into_you], [into_partner, 0]]), [rho_you, rho_partner], [0, 0], [lam_you, lam_partner]))

    results, formulas = [], []
    # the infections are your partner's; then they are yours, and come back to you
    for enough, own in (40000, [0.05, 0.5, 0.8, 1.0, 1.5, 1.0]), (45000, [0.06, 0.002, 7.0, 1.5, 1.5, 0.3]):
        lam_you, lam_partner, into_you, into_partner, *rho = own
        got = path(spec((into_you, into_partner), rho, (lam_you, lam_partner)), encounters="poisson", enough=enough)
        assert near(got, pair(*own)) and abs(got["per_year"] / pair(*own)["per_year"] - 1) < 0.05
        results.append(got)
        # what gets into the partner shows too little here: the next test has it
        formulas.append(lambda lam_you, lam_partner, into_you, rho_you, rho_partner, own=own: pair(*np.multiply(own, [lam_you, lam_partner, into_you, 1, rho_you, rho_partner])))
    assert power(results, formulas, [1.0] * 5) > FAR


def test_the_simulation_passes_an_infection_on_through_someone_else_at_the_given_rates():
    """One infection of the far end of a line, whose middle is the last by number (so it is passed the other way from the pairs
    above): the chance that it reaches you, against the reach chain written out here. What it shows is what gets into
    someone who is not you."""
    def line(into_middle, rho_far):
        return make_group(3, {(1, 2): (0.2, into_middle), (0, 2): (2.0, 0.1)}, [1.0, rho_far, 1.0], D=2)

    def far_end(*own):
        rates = line(*own)
        return dict(reach=dense_reach(rates, 1, person_seed(rates, 1))[0])

    own = [2.0, 1.0]
    got = one_seed(sim.lumped(line(*own), 1), replicates=30000, **IN_LAW)
    assert near(got, far_end(*own)) and power([got], [far_end], own) > FAR


def test_the_simulation_gives_the_same_numbers_for_the_same_seed():
    """Test 28, in both modes, and with a partnership that is new; another seed gives others."""
    rates = make_group(3, {(0, 1): (3.0, 5.0), (1, 2): 2.0}, [1.2, 0.9, 1.5], ages={(1, 2): 2.0}, delta=0.5, inflow=0.3, tell=True, D=2)
    for options in (dict(mode="seed", replicates=200), dict(mode="path", enough=100, replicates=100)):
        one, two, other = (sim.simulate_rates(sim.lumped(rates, 0), sim.SimOptions(**options, **IN_LAW, seed=seed)) for seed in (5, 5, 6))
        assert one == two and one != other


@pytest.mark.parametrize("tell", [False, True], ids=["nobody notified", "everyone notified"])
def test_the_simulation_with_the_chains_own_rates_is_the_joint_chain(tell):
    """Three people all joined to each other: `sim.lumped` with constant rates of ending and the smooth hazard is the
    eight-state chain written out here, with and without notification; its first passage where partnerships are new is the
    chain from the state on the day they begin."""
    pairs = {(0, 1): (3.0, 5.0), (1, 2): (4.0, 2.0), (0, 2): (1.0, 2.0)}
    group = lambda **more: make_group(3, pairs, [1.2, 0.9, 1.5], delta=[0.6, 0.5, 0.7], inflow=[0.3, 0.2, 0.4], tell=tell, D=2, **more)
    rates = group(ages=dict.fromkeys(pairs, 2.0))
    got = path(sim.lumped(rates, 1), enough=10000, **IN_LAW)
    assert near(got, year_of_a_group(joint_of(rates, 1))) and got["per_year_se"] < 0.02 * got["per_year"]
    assert apart(got, year_of_a_group(joint_of(rates, 1)), year_of_a_group(joint_of(replace(rates, tell=not tell), 1))) > FAR
    for j in (1, 2):
        got = one_seed(sim.lumped(rates, 1), j - 1, **IN_LAW)
        assert near(got, dict(reach=dense_reach(rates, 1, person_seed(rates, j))[0]))
    # you join a couple; someone who may carry it joins you and your partner; everyone is new to everyone
    for ages, prior in (({(1, 2): 5.0}, 0.0), ({(0, 1): 5.0}, [0.0, 0.0, 0.5]), ({}, [0.0, 0.3, 0.5])):
        rates = group(ages=ages, prior=prior)
        assert near(path(sim.lumped(rates, 1), enough=1, replicates=2500, **IN_LAW), dict(first_passage=engine.first_passage(rates)[1])), ages


def test_the_first_year_with_a_new_partner_is_simulated_from_what_they_carry():
    """You and someone new, and what is seen of it: what they carry (`prior`), the hazard and the length of the year; that they
    bring no infection that their outside partners gave them before; that who is protected carries nothing."""
    def carried(prior, h, year, lam=0.0, protected=0.0):
        """You and someone who carries it with chance `prior` and is infected from outside at `lam`; and the chance that you have it within `year` years."""
        rates = make_group(2, {(0, 1): (h, 0.5)}, [1.0, 0.1], prior=[0.0, prior], inflow=[0.0, lam], D=2)
        return rates, dict(first_passage=(1 - protected) * engine.first_passage(rates, years=year)[1])

    def first_year(rates, replicates=2500, **more):
        return path(dict(sim.lumped(rates, 1), **more), enough=1, replicates=replicates, **IN_LAW)

    rates, want = carried(0.9, 0.9, 1.0)
    got = first_year(rates, 24000)
    assert near(got, want) and close(want["first_passage"], 0.9 * 0.9 * (1 - np.exp(-1.0)), 1e-9)
    assert power([got], [lambda *own: carried(*own)[1]], [0.9, 0.9, 1.0]) > FAR
    rates, want = carried(0.0, 0.8, 1.0, lam=0.5)
    assert near(first_year(rates), want)
    rates, want = carried(0.9, 2.0, 1.0, protected=0.5)
    assert near(first_year(rates, protected=[0.0, 0.5]), want)


def test_only_those_joined_to_the_diagnosed_through_partnerships_in_force_are_notified():
    """Two couples, both of whom notify, on the day you, of one, begin with someone of the other. Your partner so far has it often and
    is diagnosed within weeks, which does nothing for the couple you do not know yet, one of whom has it for years."""
    pairs = {(0, 1): 0.1, (2, 3): 0.5, (0, 2): (3.0, 0.1)}
    rates = make_group(4, pairs, [10.0, 10.0, 0.3, 0.3], ages={(0, 1): 5.0, (2, 3): 5.0}, delta=[10.0, 10.0, 0.0, 0.0], inflow=[0.0, 6.0, 0.3, 0.1], tell=True, D=2)
    got = path(sim.lumped(rates, 1), enough=1, replicates=2500, **IN_LAW)
    assert near(got, dict(first_passage=engine.first_passage(rates)[1]))


def test_a_lasting_seed_with_a_history_agrees_between_simulation_and_replay():
    """Test 29: the chance of having been reached by today, and by a year from now, for a pair and for three in a line whose
    partnerships began on different days, with infections that never end and with ones that do."""
    groups = [make_group(2, {(0, 1): (0.3, 0.5)}, [0.0, 0.0], ages={(0, 1): 2.0}, D=2), make_group(2, {(0, 1): (0.8, 0.5)}, [0.5, 0.5], ages={(0, 1): 2.0}, D=2),
              make_group(3, {(0, 1): (0.3, 0.5), (1, 2): (0.4, 0.2)}, [0.0, 0.0, 0.0], ages={(0, 1): 2.0, (1, 2): 6.0}, D=2),
              make_group(3, {(0, 1): (0.9, 0.5), (1, 2): (0.7, 0.2)}, [0.5, 0.2, 0.3], ages={(0, 1): 3.0, (1, 2): 1.0}, D=2)]
    for rates in groups:
        rates = seeded(rates, *(person_seed(rates, j) for j in range(1, rates.n)))
        table = engine.replay(rates)
        unreached = np.exp(table["logV0"][:, 1])
        for at, (by_today, by_then) in enumerate(zip(1 - unreached, 1 - unreached * (1 - table["K"][:, 1]))):
            got = one_seed(sim.lumped(rates, 1, lasting=True), at, **IN_LAW)
            for name, want in dict(by_today=by_today, by_then=by_then).items():
                assert abs(got[name] - want) < max(NEAR * got[f"{name}_se"], 0.05 * want)

    def pair(h, rho, age, years):
        rates = make_group(2, {(0, 1): (h, 0.5)}, [0.0, rho], ages={(0, 1): age}, D=2)
        table = engine.replay(seeded(rates, person_seed(rates, 1)), years=years)
        unreached = np.exp(table["logV0"][0, 1])
        return rates, dict(by_today=1 - unreached, by_then=1 - unreached * (1 - table["K"][0, 1]))

    # where the answers move in step with the rates, within the error alone: an infection that never ends, and one that soon does
    for own, replicates, sees in (([0.5, 0.0, 0.5, 2.0], 25000, (0, 2, 3)), ([2.0, 2.0, 1.0, 1.0], 25000, (1,))):
        rates, want = pair(*own)
        got = one_seed(sim.lumped(rates, 1, lasting=True), years=own[3], replicates=replicates, **IN_LAW)
        assert near(got, want)
        assert power([got], [lambda *by: pair(*(x * dict(zip(sees, by)).get(at, 1.0) for at, x in enumerate(own)))[1]], [1.0] * len(sees)) > FAR


def test_regular_encounters_are_dated_and_each_has_its_chance():
    """A partner who carries for good, together for two years, 12 encounters a year each passing it on with chance 0.1: not
    reached by today with chance 0.9 ** 24, in a year from now 0.9 ** 36. A partner infected for D years on average, 10
    encounters a year that always pass it on: the first comes after a share u of a tenth of a year, any u alike, so you
    are reached with chance 10 D (1 - exp(-1 / (10 D)))."""
    spec = made_up_spec(n=2, nat=[[(np.inf, 0.0, 0.0, 0.0)]] * 2, T1={(0, 1): np.array([[0.1]]), (1, 0): np.array([[0.1]])}, encounters={(0, 1): 12.0}, lasting=True)
    got = sim.simulate_rates(spec, sim.SimOptions(replicates=10000))
    for x, se, times in zip(got["reach"][0], got["reach_se"][0], (24, 36)):
        assert abs(x - (1 - 0.9 ** times)) < NEAR * se
    spec = made_up_spec(n=2, years=[1.0, 0.05], T1={(0, 1): np.array([[1.0]]), (1, 0): np.array([[1.0]])}, encounters={(0, 1): 10.0})
    got = sim.simulate_rates(spec, sim.SimOptions())
    assert abs(got["reach"][0] - 0.5 * (1 - np.exp(-2))) < NEAR * got["reach_se"][0]


def test_a_protected_person_neither_catches_it_nor_passes_it_on():
    """A relay who is protected in a share v of cases lets the infection of the person behind them through in 1 - v of
    them. On a path, a partner who is protected in a share v of lives leaves you alone for v of the time."""
    sure = {pair: np.array([[1.0]]) for pair in ((0, 1), (1, 0), (1, 2), (2, 1))}
    line = made_up_spec(n=3, nat=[[(np.inf, 0.0, 0.0, 0.0)]] * 3, T1=sure, encounters={(0, 1): 12.0, (1, 2): 12.0}, lasting=True, protected=[0.0, 0.5, 0.6])
    assert one_seed(line, 0, replicates=200)["by_then"] == 1.0
    got = one_seed(line, 1, replicates=9000)
    assert near(got, dict(by_then=0.5)) and power([got], [lambda v: dict(by_then=1 - v)], [0.5]) > FAR
    # the seed's own person has the infection, so they are not protected: once cleared they can catch it again and give it back
    rates = make_group(3, {(0, 1): 0.5, (1, 2): 8.0}, 1.0, D=2)
    got = one_seed(dict(sim.lumped(rates, 1), protected=[0.0, 0.0, 1.0]), 1, **IN_LAW)
    assert near(got, dict(reach=dense_reach(rates, 1, person_seed(rates, 2))[0]))
    rates = make_group(2, {(0, 1): (4.0, 2.0)}, [1.0, 1.2], ages={(0, 1): 2.0}, inflow=[0.1, 0.5], D=2)
    got = path(dict(sim.lumped(rates, 1), protected=[0.0, 0.4]), enough=10000, **IN_LAW)
    pair, alone = year_of_a_group(joint_of(rates, 1)), dict(per_year=0.1 / 1.1, share_infected=0.1 / 1.1)
    assert near(got, {name: 0.6 * pair[name] + 0.4 * alone[name] for name in alone})


def test_someone_on_treatment_is_suppressed_or_not_for_the_whole_history():
    """A partner of two years on treatment: in three replicates of ten untreated, in the others passing on a tenth of the
    log-escape. With encounters at random times each case is an exponential wait, and the chance that you are reached is their
    mean: not the wait at the mean rate, and not the two chances the other way round."""
    p, a_year = 0.05, 20.0
    spec = lambda chance: made_up_spec(n=2, T1={(0, 1): np.array([[p]]), (1, 0): np.array([[0.0]])}, encounters={(0, 1): a_year}, lasting=True, years=[np.inf] * 2,
                                       alternatives=[None, [(chance, 1.0), (1 - chance, 0.1)]])
    hazards = np.array([p, 1 - (1 - p) ** 0.1]) * a_year
    want = lambda chance: {name: chance * -np.expm1(-hazards[0] * t) + (1 - chance) * -np.expm1(-hazards[1] * t) for name, t in (("by_today", 2), ("by_then", 3))}
    blended = {name: -np.expm1(-(0.3 * hazards[0] + 0.7 * hazards[1]) * t) for name, t in (("by_today", 2), ("by_then", 3))}
    got = one_seed(spec(0.3), encounters="poisson", replicates=6000)
    assert near(got, want(0.3)) and min(apart(got, want(0.3), want(0.7)), apart(got, want(0.3), blended)) > FAR


def test_test_dates_matter_as_a_hand_argument_says():
    """You and a partner who are both infected at once whenever one is, tested every 91 days by tests that miss nothing, and
    nothing clears by itself. Tested on the same day, both are cleared together and an outbreak lasts until the next date:
    notifying or not. With notification, two people's dates 91 / 2 days apart halve the wait, and dates at random leave the average
    between. Without notification, whoever is cleared first is infected again by the other, so there the same day is the best and
    evenly spaced dates the worst. With L infections a year from outside and a date every J years that clears everyone,
    you are uninfected from each date until the first infection after it: (1 - exp(-L J)) / L of the J years. Where everyone
    notifies, the two are joined through a third, who is never tested: they are notified, and count for nothing in how dates are spaced."""
    I, L = 91 / 365, 2.0
    def days(tests, tell, passes=1.0, **options):
        n, pairs = (3, [(0, 1), (1, 2)]) if tell and passes == 1 else (2, [(0, 1)])
        spec = made_up_spec(n=n, nat=[[(1e7, 0.0, 0.0, 1.0)]] * n, interval=[91.0, None, 91.0] if n == 3 else [91.0] * 2, inflow=[[L / n]] * n, tell=tell,
                            T1={pair: np.array([[passes]]) for a, b in pairs for pair in ((a, b), (b, a))}, encounters=dict.fromkeys(pairs, 500.0 if passes == 1 else 25.0))
        return path(spec, tests=tests, **options)

    clean = lambda J: -np.expm1(-L * J) / L
    any_two = 1 - quad(lambda u: clean(u * I) + clean((1 - u) * I), 0, 1)[0] / I                       # dates a share u of the interval apart, any u alike
    for tests, tell, want in (("together", False, 1 - clean(I) / I), ("together", True, 1 - clean(I) / I), ("alternating", True, 1 - clean(I / 2) / (I / 2)),
                              ("staggered", True, any_two)):
        got = days(tests, tell, enough=3000 if tests == "together" else 12000)
        assert abs(got["share_infected"] - want) < max(NEAR * got["share_infected_se"], 0.01 * want) and got["share_infected_se"] < 0.03 * want, (tests, tell)
    # an encounter every two weeks that passes it on half the time: how far apart the dates are is what counts. The three cover the same years
    same_years = dict(enough=None, path_years=5000.0)
    for tell, order in ((False, ("together", "staggered", "alternating")), (True, ("alternating", "staggered", "together"))):
        got = [days(tests, tell, 0.5, **same_years) for tests in order]
        for less, more in zip(got, got[1:]):
            assert more["share_infected"] - less["share_infected"] > NEAR * np.hypot(more["share_infected_se"], less["share_infected_se"]), tell
    # common random numbers: where nobody is tested the schedule changes nothing at all
    untested = made_up_spec(n=2, T1={(0, 1): np.array([[0.1]]), (1, 0): np.array([[0.1]])}, encounters={(0, 1): 25.0}, inflow=[[0.3]] * 2)
    assert path(untested, tests="together", enough=200) == path(untested, tests="staggered", enough=200) == path(untested, tests="alternating", enough=200)


def test_who_notifies_when_infections_end_by_symptoms_or_by_themselves():
    """With symptoms, tests and clearance as they come (`course="dated"`) and everyone notified: you and a partner; a share s of infections show symptoms
    and are treated at once, and with them everyone; the others end by themselves, and nobody hears of it. That is a
    chain of four states in which a share s of infections, yours included, leads straight to nobody infected."""
    lam, h, rho, s = [0.5, 0.8], [3.0, 1.5], [0.8, 0.5], 0.3
    def pair(symptoms_notify=True, clearance_notifies=False):
        Q, held, into = np.zeros((4, 4)), np.zeros((4, 4)), np.zeros(4)
        for m in range(4):
            for i in (0, 1):
                if m >> i & 1:
                    moves, yours = [(0 if clearance_notifies else m ^ 1 << i, rho[i])], False
                else:
                    force = lam[i] + (h[i] if m else 0.0)
                    moves, yours = [(m | 1 << i, (1 - s) * force), (0 if symptoms_notify else m, s * force)], i == 0
                for to, rate in moves:
                    Q[m, to] += rate
                    Q[m, m] -= rate
                    held[m, to] += 0.0 if yours else rate               # you have not been infected yet
                    held[m, m] -= rate
                    into[m] += rate if yours else 0.0
        pi, free = dense_pi(Q), [0, 2]
        still = expm_series(held[np.ix_(free, free)]).sum(1)
        return dict(per_year=pi @ into, share_infected=pi[1] + pi[3], first_passage=1 - pi[free] @ still / pi[free].sum())

    spec = made_up_spec(n=2, nat=[[(365 / x, s, 0.0, 0.0)] for x in rho], inflow=[[x] for x in lam], encounters={(0, 1): 100.0}, tell=True,
                        T1={(0, 1): np.array([[h[0] / 100]]), (1, 0): np.array([[h[1] / 100]])})
    got = path(spec, encounters="poisson", enough=10000)
    assert near(got, pair()) and min(apart(got, pair(), pair(*wrong)) for wrong in ((False, False), (True, True))) > FAR


def site_chain(spec, treats="site", encounters="poisson"):
    """Generator over the sets of infected SITES of a spec, each infection ending at its constant rate, a diagnosis clearing the site, the
    person or (with notification) everyone; encounters at random times, in one of which any number of sites can be infected, or the
    smooth hazard, in which one is at a time; and, for each state, whether you are infected."""
    sites = [(i, x) for i in range(spec["n"]) for x in range(len(spec["sites"][i]))]
    Q = np.zeros((1 << len(sites),) * 2)
    for m in range(len(Q)):
        on = {at for b, at in enumerate(sites) if m >> b & 1}
        for b, (i, x) in enumerate(sites):
            years, found = spec["mean"][i][x]
            if (i, x) not in on:
                Q[m, m | 1 << b] += spec["inflow"][i][x]
            else:
                Q[m, m ^ 1 << b] += (1 - found) / years
                cleared = [c for c, (j, _) in enumerate(sites) if spec["tell"] or c == b or treats == "person" and j == i]
                Q[m, m & ~sum(1 << c for c in cleared)] += found / years
        for (a, c), rate in spec["encounters"].items():
            into = {b: 1 - np.prod([1 - spec["T1"][i, j][x, y] for l, y in on if l == j]) for b, (i, x) in enumerate(sites)
                    for j in {a: [c], c: [a]}.get(i, []) if (i, x) not in on}
            into = {b: chance for b, chance in into.items() if chance > 0}
            if encounters == "smooth":
                for b, chance in into.items():
                    Q[m, m | 1 << b] -= rate * np.log1p(-chance)
                continue
            for hits in itertools.product((False, True), repeat=len(into)):
                if any(hits):
                    Q[m, m | sum(1 << b for b, hit in zip(into, hits) if hit)] += rate * np.prod([p if hit else 1 - p for p, hit in zip(into.values(), hits)])
    np.fill_diagonal(Q, 0.0)
    np.fill_diagonal(Q, -Q.sum(1))
    return Q, lambda m: m & (1 << len(spec["sites"][0])) - 1


def test_the_simulation_keeps_every_site_of_every_person():
    """You and a partner of two sites each, every site infecting every other, one encounter often infecting two, one of each
    person's sites the one that is found: with constant rates and encounters at random times the simulation is the chain
    over sets of infected sites written out here. So it is with each of the ways to be like the chain (`treats`, `encounters`)
    and with notification, and each of them is told from the first."""
    spec = made_up_spec(n=2, sites=[["one", "two"]] * 2, encounters={(0, 1): 4.0}, inflow=[[0.1, 0.2], [0.3, 0.3]], nat=None, covers=[[1.0, 1.0]] * 2,
                        T1={(0, 1): np.array([[0.6, 0.4], [0.3, 0.7]]), (1, 0): np.array([[0.5, 0.3], [0.3, 0.6]])},
                        mean=[[(0.5, 0.0), (0.25, 0.8)], [(1.0, 0.1), (0.4, 0.9)]])
    first = None
    for tell, options in ((False, {}), (False, dict(treats="person")), (False, dict(encounters="smooth")), (True, {})):
        given, options = dict(spec, tell=tell), dict(treats="site", encounters="poisson") | options
        got, want = path(given, course="exponential", enough=15000, **options), year_of_a_group(*site_chain(given, **options))
        first = first or want
        assert near(got, want) and (want is first or apart(got, want, first) > FAR), (tell, options)


def figures_of(run, sc, k, d):
    """What a run says of infection k in one draw, under the simulation's names."""
    risk = run.risk(sc)
    return dict(per_year=risk[f"per_year_{k}"][d], share_infected=risk[f"days_infected_{k}"][d] / 365, first_passage=risk[f"fp_{k}"][d])


def test_real_groups_with_every_site_kept_are_the_simulation_and_the_chain_written_out(forever, lumped, filed):
    """Gonorrhea in a couple (three sites of a woman and two of a man) and in a line of three, from the scenario file. First passage, infections a
    year and days infected as `ScenarioRun` gives them are the simulation's with constant rates and the smooth hazard, within its error, with a
    diagnosis treating the site and with it treating the person; and they are the chain written out from what `extract` hands over. The
    simulation would show a figure 15% off, and the lumped chain is far from it. With the couple's encounters at random times, one of
    which can infect several sites, it is the chain written out for that. All in the long
    run (`start="long_run"`); the same groups from the day they began are `test_a_real_group_followed_from_its_beginning_is_the_simulation`'s."""
    run = forever
    k, d = "gonorrhea", 70
    couple, line = (filed.scenarios[f"{name}@het_women"] for name in ("couple_yours_2", "group_open_2hop"))
    for sc, treats in ((couple, "site"), (couple, "person"), (line, "site")):
        spec, mine = sim.extract(run, sc, k, d), run if treats == "site" else run.variant(treats=treats)
        want = figures_of(mine, sc, k, d)
        exact = year_of_a_group(*site_chain(spec, treats=treats, encounters="smooth"))
        assert all(close(want[name], exact[name], rtol=1e-6) for name in exact), (sc.name, treats)
        if sc is couple:
            got = path(spec, enough=6000, treats=treats, **IN_LAW)
            assert near(got, want) and power([got], [lambda *by: {name: x * y for (name, x), y in zip(want.items(), by)}], [1.0] * 3, changes=(0.85, 1.15)) > FAR, treats
            assert apart(got, want, figures_of(lumped, sc, k, d)) > FAR, treats
    spec = sim.extract(run, couple, k, d)
    assert near(path(spec, enough=3000, course="exponential", encounters="poisson"), year_of_a_group(*site_chain(spec)))


def test_a_real_group_followed_from_its_beginning_is_the_simulation(run, forever, filed):
    """Chlamydia in a closed couple of a few weeks, a woman with three sites and a man with two, and in the scenario file's line of three with a partner of two
    years, and gonorrhea with a new partner who has a partner: `extract` hands over what each carried on joining, and the simulation, which lives through many such groups from the day they began,
    has the run's first passage, days infected, infections a year, what is left over, and what the new partner's couple holds. The long run is far from it."""
    k, d = "chlamydia", 70
    couple = filed.scenarios["couple_years@het_women"]
    couple = replace(couple, name="a couple of a few weeks", people=tuple(replace(p, partners_before=10) for p in couple.people),
                     partnerships=(replace(couple.partnerships[0], together=0.1),))
    # the line takes draw 30: how far the long run is from a group followed from its beginning depends on the draw, and at the v0.52 chlamydia
    # value (change 13) draw 70 is one where the two are close for this group, though half the draws still part them by well over FAR
    for sc, replicates, d in ((couple, 30000, d), (filed.scenarios["group_open_1hop@het_women"], 15000, 30)):
        spec, sites = sim.extract(run, sc, k, d), run.site_rates(sc, k)
        assert close([x for person in spec["start"] for x in person], sites.start[:, d], rtol=1e-12) and sim.extract(forever, sc, k, d)["start"] is None
        got = path(spec, replicates=replicates, **IN_LAW)
        assert near(got, figures_of(run, sc, k, d)) and apart(got, figures_of(run, sc, k, d), figures_of(forever, sc, k, d)) > FAR, sc.name
    d = 70
    spec = sim.extract(run, couple, k, d)
    left = sim.simulate_rates(dict(spec, seeds=[]), sim.SimOptions(replicates=30000, **IN_LAW))
    want = dict(left_over=run.parts(couple)["left_over"][k][d])
    assert near(left, want) and apart(left, want, dict(left_over=0.7 * want["left_over"])) > FAR
    k, sc = "gonorrhea", filed.scenarios["newpartner_has_partner@het_women"]
    spec = sim.extract(run, sc, k, d)
    got = path(spec, replicates=15000, **IN_LAW)
    assert near(got, figures_of(run, sc, k, d))
    held, want = sim.simulate_rates(dict(spec, seeds=[]), sim.SimOptions(replicates=20000, **IN_LAW)), run.parts(sc)["held_today"][k][d]
    assert near(held, dict(held_today=want)) and apart(held, dict(held_today=want), dict(held_today=0.6 * want)) > FAR


def test_hpv_among_men_is_the_chain_over_sites_over_the_cases_of_who_is_protected(forever, filed):
    """A couple of MSM, three sites each, for vaccine-type HPV: the figures are the chain written out, with the partner protected
    or not, each case by its chance and first passage also by the chance that you are uninfected today in it. With the partner
    not protected it is the couple's; with him protected, that of your own three sites and your outside partners, from the simulation's inputs: the
    couple is taken to have been together for ever, so today is a random moment. HPV clears in it whatever the replay is told."""
    run = forever
    k, d, sc = "hpv9v", 33, filed.scenarios["couple_yours_2@msm"]
    spec, risk, parts, column = sim.extract(run, sc, k, d), run.risk(sc), run.parts(sc), lambda xs: np.array(xs)[:, None]
    v, none = spec["protected"][1], np.zeros((3, 1))
    alone = written_out(SiteRates(n=1, tell=False, treats="site", owner=np.zeros(3, int), eta=np.zeros((3, 3, 1)), rho=column([1 / years for years, _ in spec["mean"][0]]),
                                  delta=none, inflow=column(spec["inflow"][0]), prior=none, age=np.full((1, 1), np.nan)), 0)
    open_, protected = written_out(run.site_rates(sc, k), d), dict(alone, p=alone["pi"][0])
    mix = lambda f: (1 - v) * f(open_) + v * f(protected)
    want, unprotected = mix(lambda x: x["p"] * x["first_passage"]) / mix(lambda x: x["p"]), 1 - parts["immune"][k][d]
    assert 0 < v < 1 and close(parts["first_passage"][k][d], want, rtol=1e-6) and close(risk[f"fp_{k}"][d], unprotected * want, rtol=1e-6)
    assert close(risk[f"days_infected_{k}"][d], unprotected * 365 * mix(lambda x: x["infected"][0]), rtol=1e-6)
    nobody = mix(lambda x: x["pi"][0])
    assert close(parts["overlap"][k][d], (1 - nobody) / nobody, rtol=1e-6)
    still = run.variant(lasting="history_no_removal")
    assert np.array_equal(still.risk(sc)[f"fp_{k}"], risk[f"fp_{k}"]) and not np.array_equal(still.risk(sc)[k], risk[k])


def test_which_joint_chain_a_result_comes_from_is_a_setting_and_is_said(nw, run, forever, lumped, filed, monkeypatch):
    """In the long run (`start="long_run"`) the headline has no joint chain in it: every key of it is the same with either chain and either rule for treatment, bit for bit, in a couple of some
    years and with a new partner who has a partner and everyone notifies; and the others move for an infection with several sites. A group with more sites than `most_sites` is worked lumped, for that infection
    and every case of who is protected in it, and `parts` says so. The same problem is solved once: HPV does not see how anyone
    tests, so a group that tests and one that does not share it. Settings that mean nothing are refused, and so is a lasting infection's chain;
    and where the equations cannot be solved, the error says for which scenario and infection.

    Followed from the day the couple met, the headline has what is left of what the two brought. That is always worked over sites, so it is the same with
    either joint chain, and another number where there are too many sites. Where a diagnosis treats the whole person it is less in nearly every
    draw, and not in all: you are then uninfected today more often without your partner being so."""
    met, run = run, forever
    sc = filed.scenarios["couple_yours_2@msm"]
    few, person = run.variant(most_sites=5), run.variant(treats="person")
    risk, chained = run.risk(sc), chained_in(nw.solve("msm", "2026"))
    behind = lambda key: key.startswith(("fp_", "per_year", "days_infected"))
    joining = groups_of_three_to_six(nw.solve("het", "2026"), "women", "unscreened")["newpartner_has_partner", True]
    for one, others in ((sc, (lumped, few, person)), (joining, (lumped, person))):
        assert all(np.array_equal(other.risk(one)[key], x) for other in others for key, x in run.risk(one).items() if not behind(key))
    assert not close(lumped.risk(joining)["fp_gonorrhea"], run.risk(joining)["fp_gonorrhea"], rtol=1e-3)
    assert run.parts(sc)["joint"] == dict.fromkeys(chained, "sites") and lumped.parts(sc)["joint"] == dict.fromkeys(chained, "lumped")
    several = [k for k in chained if k != "syphilis"]
    assert few.parts(sc)["joint"] == {**dict.fromkeys(several, "lumped: 6 sites, limit 5"), "syphilis": "sites"}
    assert few.parts(filed.scenarios["couple_exclusive@msm"])["joint"] == dict.fromkeys(chained, "sites")               # six, of which nothing can infect any
    for k in several:
        for key in (key for key in risk if behind(key) and key.endswith(f"_{k}")):
            assert np.array_equal(few.risk(sc)[key], lumped.risk(sc)[key]) and not close(few.risk(sc)[key], risk[key], rtol=1e-4), key
            assert close(person.risk(sc)[key], risk[key], rtol=1e-9) == (k in HPV_TYPES), key
        assert np.array_equal(few.parts(sc)["overlap"][k], lumped.parts(sc)["overlap"][k])
    assert np.all(person.risk(sc)["days_infected_gonorrhea"] < risk["days_infected_gonorrhea"])
    years = filed.scenarios["couple_years@het_women"]
    by_person = met.variant(joint="lumped")
    assert all(np.array_equal(by_person.risk(years)[key], x) for key, x in met.risk(years).items() if not behind(key))
    assert not close(by_person.risk(years)["fp_gonorrhea"], met.risk(years)["fp_gonorrhea"], rtol=1e-3)
    assert np.mean(met.variant(treats="person").risk(years)["gonorrhea"] < met.risk(years)["gonorrhea"]) > 0.95
    assert not close(met.variant(most_sites=2).risk(years)["gonorrhea"], met.risk(years)["gonorrhea"], rtol=1e-3)

    fresh, tests = ScenarioRun(nw, start="long_run"), [filed.scenarios[f"{name}@het_women"] for name in ("group_two_open", "group_two_open_tests")]
    first, solved = fresh.risk(tests[0]), len(fresh._solved)
    second = fresh.risk(tests[1])
    assert len(fresh._solved) - solved == len(CURABLE) and all(np.array_equal(first[f"fp_{k}"], second[f"fp_{k}"]) for k in HPV_TYPES)
    # three cases for the four of who is protected: which of the two partners it is makes no difference
    assert solved == len(CURABLE) + 1 + 3 and fresh.simple()._solved is fresh._solved
    for wrong in (dict(joint="both"), dict(treats="couple"), dict(most_sites=0), dict(most_sites=2.0), dict(start="new")):
        with pytest.raises(ValueError, match=next(iter(wrong))):
            ScenarioRun(nw, **wrong)
    with pytest.raises(ValueError, match="couple_yours_2@msm.*no joint chain is solved for hsv2"):
        run.site_rates(sc, "hsv2")
    monkeypatch.setattr(engine, "DENSE", 0)
    monkeypatch.setattr(engine, "STEPS", 0)
    with pytest.raises(FloatingPointError, match="scenario couple_yours_2@msm, (chlamydia|gonorrhea): .*6 sites"):
        ScenarioRun(nw, start="long_run").risk(sc)


def test_what_the_simulation_is_given_is_what_the_chain_is_given_and_plain(run, filed):
    """`extract` for every infection: numbers, lists and small arrays, no object of this package, under 100 kB; and, taken
    together by the closed forms, exactly the rates of `group_rates`. Two people whose tests are not all alike: one whose
    tests leave out the sites (MSM) or trichomoniasis (heterosexual) as the population's do, one who asks for trichomoniasis; and a man who is only ever receptive. And a partner known to have herpes, or HIV and on treatment:
    what is handed over then is the untreated rates, and beside them the chance of being suppressed and what that leaves."""
    def plain(x):
        if isinstance(x, dict):
            return all(plain(key) and plain(value) for key, value in x.items())
        return all(map(plain, x)) if isinstance(x, (list, tuple)) else x is None or type(x) in (str, int, float, bool) or type(x) is np.ndarray and x.dtype == float

    odd = Prevention(testing_interval_days=91, swabs="usual", prep="oral_typical"), Prevention(testing_interval_days=182, trich_test_interval_days=365, condoms="realistic")
    mine = [Scenario(f"extracted {system}", "", system, (Person("you", odd[0], partners=3, side=side), Person("a", odd[1], partners=2, side="men"),
                                                         Person("b", own, partners=1, side=side)),
                     (Partnership("you", "a", condoms=0.5), Partnership("a", "b", together="new")), tell=True) for _, _, system, side, own in PLACES[:2]]
    mine.append(Scenario("extracted roles", "", "msm", (Person("you", odd[0], partners=3, profile="receptive_anal"), Person("a", odd[1], profile="insertive_anal")),
                         (Partnership("you", "a"),), tell=False))
    d, clinics = 33, set()
    named = ("group_open_2hop@het_women", "group_two_open_tests_tell@msm", "newpartner_has_partner@wsw", "status_hsv2_suppressive_condoms@het_men", "status_hiv_on_treatment@msm")
    for sc in (*mine, *(filed.scenarios[name] for name in named)):
        for k in run.network.solve(sc.system, "2026").pathogens:
            treated = k == "hiv" and "on_treatment" in sc.name
            spec, rates = sim.extract(run, sc, k, d), run.group_rates(sc, k, ((1, "untreated"),) if treated else ())
            dated = k == "hiv"                                          # it has tests on dates, and where notices go round the chances in place of `tell`
            assert (spec["start"] is not None) == ((k in CURABLE or k in HPV_TYPES or dated) and bool(sc.partnerships)), (sc.name, k)
            assert treated or spec["alternatives"] == [None] * spec["n"]
            if treated:
                share, less = (run.network.g(row, "hiv", "2026", "msm")[d] for row in ("hiv_on_treatment_suppressed_share", "hiv_suppressed_relative_transmission"))
                assert less == 0
                assert spec["alternatives"][0] is None and close(spec["alternatives"][1], [(1 - share, 1.0), (share, less)], 1e-12)
            assert plain(spec) and len(pickle.dumps(spec)) < 1e5 and (spec["n"], isinstance(spec["tell"], dict) if dated else spec["tell"], spec["lasting"]) == (rates.n, rates.tell, k not in CURABLE)
            assert close([sum(lam) for lam in spec["inflow"]], rates.inflow[:, d], 1e-12)
            if k in CURABLE or k in HPV_TYPES:                          # and the chain over sites, site by site
                by_site, flat = run.site_rates(sc, k), lambda what: [x for person in spec[what] for x in person]
                start = np.cumsum([0, *map(len, spec["sites"])])
                assert by_site.owner.tolist() == [i for i, sites in enumerate(spec["sites"]) for _ in sites] and by_site.tell == rates.tell
                assert np.array_equal(by_site.age, rates.age, equal_nan=True) and close(by_site.inflow[:, d], flat("inflow"), 1e-12)
                years, found = np.transpose(flat("mean"))
                assert close(by_site.rho[:, d], 1 / years, 1e-12) and close(by_site.delta[:, d], found / years, 1e-12)
                assert (spec["start"] is None) == (by_site.start is None) and (spec["start"] is None or close(by_site.start[:, d], flat("start"), 1e-12))
                joining = np.array([not np.nanmax(rates.age[i]) > 0 for i in range(spec["n"])])[by_site.owner]      # you too: today is the first day
                assert close(by_site.prior[:, d], flat("prior") * joining, 1e-12)
                for i, j in itertools.product(range(spec["n"]), repeat=2):
                    want = -spec["encounters"][tuple(sorted((i, j)))] * np.log1p(-spec["T1"][i, j]) if (i, j) in spec["T1"] else 0.0
                    assert close(by_site.eta[start[i]:start[i + 1], start[j]:start[j + 1], d], want, 1e-9), (k, i, j)
            held, brought = run._rates(sc, k), [run._brings(sc, k, p) for p in sc.people]
            # site by site, what each brings: yours in the shares of the site rates. You are taken as not protected
            assert close(np.array(spec["inflow"][0]) * brought[0]["lam"][:, d].sum(), brought[0]["lam"][:, d] * rates.inflow[0, d], 1e-12)
            assert spec["protected"] == [0.0] + [held["immune"][j][d] for j in range(1, spec["n"])]
            for (j, x), seed, note in zip(spec["seeds"], rates.seeds, held["seeds"]):
                assert close(spec["inflow"][j][x] * (1 - brought[j]["prev"][x, d]), seed.flow[d], 1e-12)
                assert close(spec["prior"][j][x], note["stock"][d], 1e-12) or (k in CURABLE and seed.entered > 0)
            assert close([1 - np.prod(1 - np.array(spec["prior"][j])) for j in range(1, spec["n"]) if not np.nanmax(rates.age[j]) > 0],
                         [rates.prior[j, d] for j in range(1, spec["n"]) if not np.nanmax(rates.age[j]) > 0], 1e-12)
            # what you pass on, by your sites: the chain's hazard out of you is their mean, weighed by where you have it
            for i in np.flatnonzero(~np.isnan(rates.age[0])):
                each = -spec["encounters"][0, i] * np.log1p(-spec["T1"][i, 0]).sum(0)
                assert close(run._ends(sc, k, sc.people[0])["q"][:, d] @ each, rates.eta[i, 0, d], 1e-9)
            for i in range(spec["n"]):
                for x, nat in enumerate(spec["nat"][i]):
                    covers = 0.0 if spec["interval"][i] is None else spec["covers"][i][x]
                    clinics.add((k, i, 0 < covers < 1, spec["asked"][i] is not None))
                    mean = lambda form: covers * form(*nat, spec["interval"][i]) + (1 - covers) * form(*nat, spec["asked"][i])
                    if k in CURABLE:
                        # the rates the chain has, courses of treatment that fail included: this draw's share, written out again here
                        years, det = mean(expected_untreated_days) / 365, mean(detection_probability)
                        fails = run.network.g("treatment_failure_share", k, "2026", host=run.network.host(sc.system, describe.side_of(run.network.ds, sc, sc.people[i])))[d]
                        kept = 1 - det * fails
                        assert close(spec["mean"][i][x], [years / kept, det * (1 - fails) / kept], 1e-12), (sc.name, k)
                        assert close(spec["works"][i], 1 - fails, 1e-12), (sc.name, k)
                    else:
                        assert spec["nat"][i][x] == (365 * spec["mean"][i][x][0], 0, 0, 0)
            assert [(seed.member, seed.site) for seed in rates.seeds] == [(j, spec["sites"][j][x]) for j, x in spec["seeds"]]
            for seed, (j, x) in zip(rates.seeds, spec["seeds"]):
                years, found = spec["mean"][j][x]
                assert close([1 / years, found / years], [seed.rho[d], seed.delta[d]], 1e-12)
                for i in range(spec["n"]):
                    pair = tuple(sorted((i, j)))
                    # the chance of infecting some site in one encounter, against the chain's hazard a year
                    assert close(-spec["encounters"][pair] * np.log1p(-spec["T1"][i, j][:, x]).sum() if pair in spec["age"] else 0.0, seed.h[i, d], 1e-9)
                    assert pair not in spec["age"] or spec["age"][pair] == rates.age[i, j]
    assert {("trichomoniasis", 0, True, False), ("trichomoniasis", 1, True, True), ("chlamydia", 0, True, False), ("chlamydia", 1, False, False)} <= clinics


def whom_you_meet(run, filed):
    """(your rates from outside by site in the chain over sites, `sim.extract`'s, `Equilibrium.person`'s), chlamydia in draw 0, for an MSM couple in which
    your two outside partners a year are men who never test."""
    sc = filed.scenarios["couple_yours_2@msm"]
    sc = replace(sc, name="couple, untested outside partners", people=(replace(sc.people[0], who=(("partner_behaviour", "unscreened"),)), *sc.people[1:]))
    own = strategy_name(sc.people[0].routine) if isinstance(sc.people[0].routine, Prevention) else sc.people[0].routine
    want = run.network.solve("msm", "2026").person("chlamydia", "men", 2, own, partner_behaviour="unscreened",
                                                   **({} if own in run.network.net["behaviours"] else {"profile": run._profile(sc, sc.people[0])}))
    return run.site_rates(sc, "chlamydia").inflow[:3, 0], np.array(sim.extract(run, sc, "chlamydia", 0)["inflow"][0]), want["lam"][:, 0] * (want["lam_any"] / want["lam"].sum(0))[0]


def test_whom_you_meet_moves_where_you_are_infected_in_the_chain(run, filed):
    """With your outside partners described (`who`), your rate from them is spread over your sites as such partners infect you."""
    chain, simulation, want = whom_you_meet(run, filed)
    assert close(chain, want, 1e-12) and close(simulation.sum(), want.sum(), 1e-12)


def test_whom_you_meet_moves_where_you_are_infected_in_the_simulation(run, filed):
    """The simulation is handed the same split of your outside rate over your sites as the chain over sites."""
    chain, simulation, _ = whom_you_meet(run, filed)
    assert close(simulation, chain, 1e-9)


def test_a_lasting_infection_of_a_real_group_is_replayed_alike_by_encounters_and_by_rates(run, filed):
    """Three in a line for a year and a half, from the scenario file but meeting so seldom that nothing is near certain: herpes,
    and vaccine-type HPV with each named person protected or not. The replay's chance that the nearest and the farthest person's infection
    has reached you by today and within the year, against encounters on dates. A check of the wiring from end to end: it would see an
    error of about 10% in the nearest one's hazard and of 25% in the farthest one's; the rates themselves are compared above."""
    base, d = filed.scenarios["group_open_2hop@het_women"], 100
    for k, encounters in ("hsv2", 40.0), ("hpv9v", 8.0):
        sc = replace(base, name=f"line {k}", partnerships=tuple(replace(ps, encounters=encounters, together=1.5) for ps in base.partnerships))
        spec = sim.extract(run, sc, k, d)
        for at, (j, _) in enumerate(spec["seeds"]):
            other, want, nobody = 3 - j, {}, None                 # the seed's own person has it, so they are not protected
            for gone, chance in (((), 1 - spec["protected"][other]), (((other, "protected"),), spec["protected"][other])):
                rates = run.group_rates(sc, k, gone)
                table, row = engine.replay(rates), [seed.member for seed in rates.seeds].index(j)
                unreached = np.exp(table["logV0"][row, d])
                x = dict(by_today=1 - unreached, by_then=1 - unreached * (1 - table["K"][row, d]))
                nobody, want = nobody or x, {name: want.get(name, 0.0) + chance * x[name] for name in x}
            got = one_seed(spec, at, replicates=8000)
            assert near(got, want), (k, j, got, want)
            assert k == "hsv2" or j == 1 or apart(got, want, nobody) > FAR


def test_the_simulation_shares_no_arithmetic_with_the_engine_and_refuses_what_it_cannot_do(run, filed):
    source = pathlib.Path(sim.__file__).read_text()
    names = {node.attr for node in ast.walk(ast.parse(source)) if isinstance(node, ast.Attribute)} | {node.id for node in ast.walk(ast.parse(source)) if isinstance(node, ast.Name)}
    assert not names & {"engine", "reach_lumped", "carry", "replay", "stationary", "today", "first_passage", "year_risk", "expm", "linalg", "solve", "_ends", "_joint_chain"}
    assert not [name for name in imported_names(source) if "engine" in name or "scipy" in name]
    for wrong in (dict(mode="both"), dict(tests="weekly"), dict(encounters="steady"), dict(course="mean"), dict(treats="couple"), dict(replicates=0), dict(replicates=2.5), dict(enough=0),
                  dict(years=0), dict(path_years=float("nan")), dict(seed=-1)):
        with pytest.raises(ValueError, match=next(iter(wrong))):
            sim.SimOptions(**wrong)
    assert sim.SimOptions(enough=None).enough is None
    rates = make_group(2, {(0, 1): 1.0}, [0.0, 1.0], inflow=0.1, D=2)
    with pytest.raises(ValueError, match="lumped group.*no dated course"):
        sim.simulate_rates(sim.lumped(rates, 0))
    with pytest.raises(ValueError, match="never ends"):
        path(sim.lumped(rates, 0), **IN_LAW)
    sure = made_up_spec(n=2, T1={(0, 1): np.array([[1.0]]), (1, 0): np.array([[1.0]])}, encounters={(0, 1): 1.0})
    with pytest.raises(ValueError, match="no smooth hazard"):
        sim.simulate_rates(sure, sim.SimOptions(encounters="smooth"))
    with pytest.raises(ValueError, match="no named group"):
        sim.extract(run, filed.scenarios["dating@msm"], "chlamydia", 0)


# ------------------------------------------------------------------------------------------------------------------
# The notebooks' charts
# ------------------------------------------------------------------------------------------------------------------

def test_the_two_scenario_figure_helpers_draw_without_error():
    """Made-up intervals, with everything a cell can hold: a ratio of zero, one beyond either end of the axis, no simple calculation, a
    place without the row, a row with a reason for being empty, and a wide and a narrow axis."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from safer import plots
    from safer.plots import Interval
    from safer.scenario.figures import interval, ratio_figure, readings_figure
    q = interval([1.0, 2.0, 3.0, np.inf, np.nan])
    assert q[1] == 2 and np.isnan(interval([np.inf, np.nan])).all()
    places = {"msm": "MSM", "het_women": "Women", "wsw": "WSW"}
    zero, low, high = Interval(0, 0, 0.5), Interval(1e-9, 1e-8, 1e-7), Interval(0.5, 50, 5000)
    blocks = [("against something", [("a long label that has to be broken over more than one line of the chart", {
                  "msm": dict(network=q, simple=zero, like=low, note="higher or about the same*\n(†) ‡"), "het_women": dict(network=low, simple=None, like=q)}),
                                     ("another", {"msm": dict(network=high, simple=interval([np.nan])), "wsw": dict(absent="no such thing")})]),
              (None, [("without a heading", {"wsw": dict(network=q, simple=q)})])]
    for lo, hi in ((0.01, 30), (0.25, 5)):
        fig = ratio_figure(blocks, places, lo, hi, "Figure 0", ("a note", "another"))
        assert len(fig.axes) == len(places)
        labels = {t.get_text() for t in fig.legends[0].get_texts()}
        assert {"network calculation", "simple calculation (the check)", "MSM: the ratio the verdict uses (median)"} <= labels
        arrows = lambda ax: [line for line in ax.lines if line.get_marker() == "<" and line.get_markeredgecolor() == plots.INK]
        assert len(arrows(fig.axes[0])) == 1 and not arrows(fig.axes[1])          # the verdict's ratio (`low`) is off the axis: drawn at its end, not dropped
        fig.canvas.draw()
    fig = readings_figure([(None, [("a row", {p: dict(reach=q, first=high, note="gap") for p in places})])], places, 0.1, 10, "Figure 0")
    assert any("first-passage" in t.get_text() for t in fig.legends[0].get_texts())
    fig.canvas.draw()
    plt.close("all")


def test_a_scenario_with_no_risk_is_said_in_words_and_never_as_a_ratio(nw, run, filed):
    """Suppressed HIV, compared on HIV with someone who has some risk, with someone who has none, and the other way round: words, in the network
    calculation alone and with the simple one, and no "cannot say", "lower" or "not applicable". "No HIV risk from this partner" is for one
    named partner who is suppressed; any other scenario without risk has "no risk". The gap between the two readings is none, nothing is
    said to be over a limit, and other infections have their verdict as ever."""
    known = filed.scenarios["status_hiv_suppressed@het_women"]
    assert known.measure == "infections_hiv"
    run.add(*(sc for name, sc in filed.scenarios.items() if name.startswith("status_hiv_") and name.endswith("@het_women")))
    untreated = replace(known, name="untreated", people=(known.people[0], replace(known.people[1], status=Status(hiv="untreated"))))
    alone = Scenario("no partners", "", "het", (Person("you", NO_PREP, side="women"),), measure="infections_hiv")
    line = replace(known, name="a line", people=(*known.people, Person("b", NO_PREP, side="women", partners_before=0)), partnerships=(*known.partnerships, Partnership("partner", "b", 20.0, "none", "new")))
    assert {known.people[1].name, known.people[1].status.hiv} == {"partner", "suppressed"}
    for check_with in (None, run.simple()):
        said = lambda a, b, metric="infections_hiv": compare(run, a, b, metric, check_with)
        for b in (known.reference, untreated, known, alone):
            got = said(known, b)
            assert got["verdict"] == "no HIV risk from this partner" and got["calculations"] == ("network only" if check_with is None else "both"), b
            assert got["network_ratio_median"] == 0 if b not in (known, alone) else np.isnan(got["network_ratio_median"])
        assert said(alone, known.reference)["verdict"] == "no risk" == said(alone, known)["verdict"]
        up = said(untreated, known)
        assert up["verdict"] == "higher than no risk" and not np.isfinite(up["network_ratio_median"])
        assert said("status_hiv_on_treatment@het_women", known.reference)["verdict"] not in ("no risk", "no HIV risk from this partner", "not applicable")
        assert said(known, known.reference, "infections_chlamydia")["verdict"] not in ("no risk", "no HIV risk from this partner", "not applicable")
        assert said(line, known.reference)["verdict"] == "no risk"                 # b's HIV, if any, stops at someone who has it already
    limits, gap = threshold(run, run.simple(), known), reading_gap(run, known)
    assert gap["E"] == gap["E_lump"] == 1 and np.isnan([limits[x] for x in ("W", "D", "T")]).all()
    # as an input of a tool: a level without any risk is worth asking about, whatever the limit
    entry = next(x for x in load_inputs(nw.ds) if x.name == "known_hiv")
    entry = replace(entry, bases=tuple(x for x in entry.bases if x[0] == "het_women"))
    row = screen(run, run.simple(), entry).iloc[0]
    assert row.F == np.inf and 1 < row.F_nonzero < np.inf and row.owner == row.strict == "stays" and ("suppressed",) in row.owner_levels


def test_a_chart_shows_a_ratio_of_nothing_at_the_end_of_the_axis_and_a_reason_in_words():
    """A row without any risk is not dropped from a log axis: with a ratio of 0 in every draw an open arrowhead stands at the low end; with a
    reason (`absent`) the words are printed; and with no ratio at all (0 over 0) the chart says that there is none to draw."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from safer.plots import Interval
    from safer.scenario.figures import interval, ratio_figure
    nothing, none, places = Interval(0, 0, 0), interval([np.nan]), {"msm": "MSM"}
    chart = lambda cell: ratio_figure([(None, [("a row", {"msm": cell})])], places, 0.01, 10, "Figure 0").axes[0]
    ax = chart(dict(network=nothing, simple=nothing))
    ends = [line for line in ax.lines if line.get_marker() == "<"]
    assert len(ends) >= 1 and all(ax.get_xlim()[0] <= x <= ax.get_xlim()[1] for line in ends for x in line.get_xdata())
    assert "no HIV risk from this partner" in " ".join(t.get_text().replace("\n", " ") for t in chart(dict(absent="no HIV risk from this partner")).texts)
    assert "no ratio to draw" in " ".join(t.get_text() for t in chart(dict(network=none, simple=none)).texts)
    plt.close("all")


def test_the_appendix_figure_helpers_draw_without_error():
    """Made-up numbers, with values beyond the axes, points close enough to share a label, and a place without the row."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from safer.plots import Interval
    from safer.scenario.figures import gap_figure, inputs_figure, reach_figure, simulation_figure, variants_figure
    places, q = {"msm": "MSM", "wsw": "WSW"}, Interval(0.5, 1, 2)
    fig = variants_figure([("against something", [("a row", {p: dict(network=q, person=q, lumped=Interval(0, 0, 9), note="1\n1\n0") for p in places})])], places, ("network", "person", "lumped"), 0.1, 10, "Figure 0",
                          labels={"network": "the model's own"})
    assert "the model's own" in {t.get_text() for t in fig.legends[0].get_texts()}
    fig.canvas.draw()
    beyond = lambda ax, marker: sum(line.get_marker() == marker for line in ax.lines)
    fig = gap_figure([("msm", 1.3, 1.50, 5), ("msm", 1.3, 1.52, 2), ("msm", 1.2, 4.0, 3), ("msm", 2.0, 1.0, None), ("msm", 2070.0, 1.0, None), ("wsw", 400, 99.0, 1)], places, "Figure 0", ("a note",))
    assert {"2, 5", "3"} <= {t.get_text() for t in fig.axes[0].texts}
    assert beyond(fig.axes[0], ">") == 1 and beyond(fig.axes[1], "^") == 1        # a limit, and a gap, beyond the axis: drawn at its end
    fig.canvas.draw()
    for fig in (reach_figure({p: {"Chlamydia": ("k", [0.5, 0.2, 0.1])} for p in places}, places, ["1", "2", "3"], "Figure 0"),
                simulation_figure([("days", "msm", 1.0, 1.1, True), ("days", "wsw", 1.0, 2.0, False)], {"days": "days infected"}, places, "Figure 0"),
                inputs_figure([("an input", {"msm": dict(F=np.inf, W=2.0, T=3.0, note="stays / two"), "wsw": None}), ("another", {p: dict(F=1.0, W=1.5, T=99.0, note="fixed") for p in places})], places, "Figure 0")):
        fig.canvas.draw()
    plt.close("all")
