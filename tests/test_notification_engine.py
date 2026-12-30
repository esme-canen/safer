"""Notification in the arithmetic (`engine` and `run` with a `describe.Notification`), for the curable infections and HIV, against the rules of docs/scenario_model.md, "Partners
notifying each other: fixed before the numbers": the chains of one infection written out here state by state and draw by draw, with what a diagnosis
brings about taken from a list of every message (`test_notification.by_messages`) and not from `notification.patterns`; what has to hold exactly; the order of the
four settings; and what must not move. The groups of the first part are made up."""
import itertools
from dataclasses import replace

import numpy as np
import pytest
from scipy.linalg import expm
from test_notification import GROUPS, by_messages, joined

from safer import Dataset, Network, NetOptions
from safer.model import CURABLE
from safer.scenario import Notices, Notification, Partnership, Person, Prevention, ScenarioRun, Status, engine, load
from safer.scenario import notification
from safer.scenario import run as run_module
from safer.scenario.describe import prep_of
from safer.scenario.engine import GroupRates, Seed, SiteRates
from safer.scenario.notification import TESTED, TREATED, hiv_notices, notices_for

D = 3


def close(a, b, rtol=1e-8, atol=1e-11):
    return np.allclose(a, b, rtol=rtol, atol=atol)


# ------------------------------------------------------------------------------------------------------------------
# Made-up groups
# ------------------------------------------------------------------------------------------------------------------

def notices_among(n, pairs, rng, D=D, **fixed) -> Notices:
    both = joined(n, pairs)[..., None]
    of = lambda name, shape: np.full(shape, float(fixed[name])) if name in fixed else rng.random(shape)
    return Notices(*(both * of(name, (n, n, D)) for name in ("notified", "onward", "care")), at_once=of("at_once", (D,)))


def sites_of(rng, count, ages, treats="site", start=True, notices=None, finds=None, D=D, **fixed) -> SiteRates:
    """People with `count` sites each, partnerships `ages` {pair: years}; every rate made up. `notices` None: with chances made up too."""
    n, S, owner = len(count), sum(count), np.repeat(np.arange(len(count)), count)
    age = np.full((n, n), np.nan)
    for (i, j), years in ages.items():
        age[i, j] = age[j, i] = years
    old = np.array([np.nanmax([0.0, *age[i][age[i] > 0]]) > 0 for i in range(n)])[owner][:, None]
    rho, carries = 1 + 5 * rng.random((S, D)), 0.6 * rng.random((S, D))
    return SiteRates(n=n, tell=False, treats=treats, owner=owner, eta=6 * rng.random((S, S, D)) * ~np.isnan(age)[np.ix_(owner, owner)][..., None], rho=rho,
                     delta=rho * rng.random((S, D)), inflow=rng.random((S, D)), prior=carries * ~old, age=age, start=carries * old if start else None,
                     notices=notices_among(n, ages, rng, D, **fixed) if notices is None else notices, finds=rng.random((S, D)) if finds is None else np.full((S, D), finds))


def people_of(rng, n, ages, D=D, sites=2, **fixed) -> GroupRates:
    """The same with one state a person, and seeds with rates of their own at `sites` sites of everyone but you."""
    z = sites_of(rng, [1] * n, ages, D=D, **fixed)
    seeds = []
    for j in range(1, n):
        for y in range(sites):
            rho = 1 + 5 * rng.random(D)
            seeds.append(Seed(member=j, site=str(y), h=z.eta[:, j] * 2 * rng.random(D), rho=rho, delta=rho * rng.random(D), stock=rng.random(D), flow=rng.random(D),
                              entered=float(np.nanmax(z.age[j])), finds=rng.random(D)))
    return GroupRates(n=n, tell=False, eta=z.eta, rho=z.rho, delta=z.delta, age=z.age, inflow=z.inflow, prior=z.prior, seeds=seeds, notices=z.notices, finds=z.finds)


def without_notices(rates, tell=False):
    return replace(rates, notices=None, finds=None, tell=tell)


# ------------------------------------------------------------------------------------------------------------------
# The chains written out
# ------------------------------------------------------------------------------------------------------------------

def afterwards(ill, i, clears, patterns, owner, finds, treats) -> dict:
    """{who is infected after it: chance}, of the sites `ill`, when `clears` are cleared by a diagnosis of person i and the notice goes round."""
    out = {}
    for pattern, p in patterns.items():
        cases = [(frozenset(), p)]                          # the sites that the notice clears, and the chance
        for j, what in enumerate(pattern):
            theirs = [a for a in ill if owner[a] == j]
            if what == TREATED:
                cases = [(gone | set(theirs), q) for gone, q in cases]
            elif what == TESTED:
                new = []
                for found in itertools.product((True, False), repeat=len(theirs)):
                    chance = np.prod([finds[a] if yes else 1 - finds[a] for a, yes in zip(theirs, found)])
                    seen = {a for a, yes in zip(theirs, found) if yes}
                    new += [(gone | (set(theirs) if seen and treats == "person" else seen), q * chance) for gone, q in cases]
                cases = new
        for gone, q in cases:
            left = frozenset(ill) - clears - gone
            out[left] = out.get(left, 0.0) + q
    return out


def written(z, d, on, sites=None, outside=None) -> tuple:
    """(the states, frozensets of infected sites; the generator) of the chain over `sites` in draw d with the partnerships `on` in force. `outside`: the
    people whom their outside partners infect; everyone if None."""
    owner, sites = z.owner.tolist(), range(z.S) if sites is None else sites
    states = [frozenset(a for q, a in enumerate(sites) if m >> q & 1) for m in range(1 << len(sites))]
    at, Q = {s: m for m, s in enumerate(states)}, np.zeros((len(states),) * 2)
    notices = {i: by_messages(z.notices, i, on, d) for i in set(owner)}
    for s in states:
        for a in sites:
            if a not in s:
                Q[at[s], at[s | {a}]] += (z.inflow[a, d] if outside is None or owner[a] in outside else 0.0) + sum(z.eta[a, b, d] for b in s if on[owner[a], owner[b]])
                continue
            Q[at[s], at[s - {a}]] += z.rho[a, d] - z.delta[a, d]
            clears = {b for b in s if owner[b] == owner[a]} if z.treats == "person" else {a}
            for left, p in afterwards(s, owner[a], clears, notices[owner[a]], owner, z.finds[:, d], z.treats).items():
                Q[at[s], at[left]] += z.delta[a, d] * p
    np.fill_diagonal(Q, 0.0)
    np.fill_diagonal(Q, -Q.sum(1))
    return states, Q


def over(Q, years) -> tuple:
    """(exp(Q years), its mean over the years up to then)."""
    N = len(Q)
    E = expm(np.block([[Q, np.eye(N)], [np.zeros((N, 2 * N))]]) * years)
    return E[:N, :N], E[:N, N:] / years


def put_in(p, states, sites, chance) -> np.ndarray:
    """The chances `p` of the states when `sites`, which were not infected so far, come in infected with `chance`, each by itself."""
    at, out = {s: m for m, s in enumerate(states)}, np.zeros(len(p))
    for s, q in zip(states, p):
        for some in itertools.product((0, 1), repeat=len(sites)) if q else ():
            out[at[s | {a for a, yes in zip(sites, some) if yes}]] += q * np.prod([chance[a] if yes else 1 - chance[a] for a, yes in zip(sites, some)])
    return out


def history(z, d, outside=True) -> tuple:
    """(the states, the chance of each today) of a group followed from the day it began. `outside` false: nobody has an outside partner."""
    first = [np.nanmax([0.0, *z.age[i]]) for i in range(z.n)]
    days = sorted({a for a in first if a > 0} | {a for a in z.age.ravel() if a > 0}, reverse=True)
    states = written(z, d, joined(z.n, []))[0]
    p = np.eye(len(states))[0]
    for began, ended in zip(days, days[1:] + [0.0]):
        p = put_in(p, states, [a for a in range(z.S) if first[z.owner[a]] == began], z.start[:, d])
        p = p @ expm(written(z, d, z.age >= began, outside=[i for i in range(z.n) if outside and first[i] >= began])[1] * (began - ended))
    return states, put_in(p, states, [a for a in range(z.S) if first[z.owner[a]] == 0], z.prior[:, d])


def you(z, states) -> np.ndarray:
    return np.array([any(z.owner[a] == 0 for a in s) for s in states])


def for_ever(Q) -> np.ndarray:
    A = np.vstack([Q.T[:-1], np.ones(len(Q))])
    return np.linalg.solve(A, np.eye(len(Q))[-1])


SHAPES = {"a couple": ([2, 2], {(0, 1): 2.0}), "a couple, three sites and two": ([3, 2], {(0, 1): 1.0}), "a line of three": ([1, 2, 2], {(0, 1): 1.0, (1, 2): 3.0}),
          "you in the middle": ([2, 1, 2], {(0, 1): 2.0, (0, 2): 0.5}), "a line, the far one new": ([1, 2, 2], {(0, 1): 2.0, (1, 2): 0.0}),
          "a line, you new": ([2, 1, 2], {(0, 1): 0.0, (1, 2): 1.5}), "all new": ([1, 2, 2], {(0, 1): 0.0, (1, 2): 0.0}), "a triangle": ([1, 1, 2], {(0, 1): 1.0, (1, 2): 2.0, (0, 2): 0.0})}


@pytest.fixture(params=[6, 0], ids=["matrices", "iteration"])
def dense(request, monkeypatch):
    monkeypatch.setattr(engine, "DENSE", request.param)
    monkeypatch.setattr(engine, "RESIDUAL", 1e-12)


@pytest.mark.parametrize("treats", ["site", "person"])
@pytest.mark.parametrize("shape", SHAPES)
def test_the_joint_chain_over_sites_is_its_states_written_out(shape, treats, dense):
    """A group followed from the day it began, or from today: the state it is in today, the coming year's infections, days infected and crowding, and first passage."""
    count, ages = SHAPES[shape]
    z = sites_of(np.random.default_rng(3), count, ages, treats)
    got, less = engine.site_chain(z), engine.site_chain(z.reduced())
    now = engine.follow(z)
    for d in range(D):
        states, p = history(z, d)
        assert close(now[:, d], p)
        Q = written(z, d, ~np.isnan(z.age))[1]
        mean, mine = p @ over(Q, 1.0)[1], you(z, states)
        hazard = np.array([sum(z.inflow[a, d] + sum(z.eta[a, b, d] for b in s) for a in range(z.S) if z.owner[a] == 0) for s in states])
        want = dict(infected=mean[mine].sum(), per_year=(mean * hazard)[~mine].sum(), omega=1 / mean[0] - 1, p=p[~mine].sum())
        free = Q[np.ix_(~mine, ~mine)]
        want["first_passage"] = 1 - (p[~mine] @ expm(free)).sum() / want["p"]
        for x in (got, less):
            assert close(x["infected"][0, d], want["infected"]) and all(close(x[name][d], want[name]) for name in ("per_year", "omega", "p", "first_passage"))


@pytest.mark.parametrize("treats", ["site", "person"])
@pytest.mark.parametrize("shape", ["a couple", "a line of three", "you in the middle", "a line, you new"])
def test_the_long_run_is_the_same_chain_after_a_long_time(shape, treats, dense):
    count, ages = SHAPES[shape]
    z = sites_of(np.random.default_rng(4), count, ages, treats, start=False)
    got = engine.site_chain(z)
    for d in range(D):
        states, Q = written(z, d, ~np.isnan(z.age))
        pi, mine = for_ever(Q), you(z, states)
        assert close(got["infected"][0, d], pi[mine].sum()) and close(got["omega"][d], 1 / pi[0] - 1)
        old, sites = z.age > 0, [a for a in range(z.S) if z.age[z.owner[a]][~np.isnan(z.age[z.owner[a]])].max() > 0]
        among, Q_old = written(z, d, old, sites)
        start = dict(zip(among, for_ever(Q_old)))
        start = np.array([start.get(s, 0.0) for s in states])
        start = start if set(sites) == set(range(z.S)) else put_in(start, states, [a for a in range(z.S) if a not in sites], z.prior[:, d])
        start = start[~mine] / start[~mine].sum()
        assert close(got["first_passage"][d], 1 - (start @ expm(Q[np.ix_(~mine, ~mine)])).sum())


def ever(z, d, on, p) -> float:
    """The chance that you are ever infected, from the chances `p` of the states with you free, with nothing more from outside."""
    states, Q = written(z, d, on, outside=[])
    free = [m for m, mine in enumerate(you(z, states)) if not mine and m]
    return p[free] @ np.linalg.solve(-Q[np.ix_(free, free)], Q[np.ix_(free, you(z, states))].sum(1))


@pytest.mark.parametrize("treats", ["site", "person"])
@pytest.mark.parametrize("shape", [shape for shape, (_, ages) in SHAPES.items() if max(ages.values()) > 0])
def test_what_a_group_holds_today_is_its_history_written_out(shape, treats, dense):
    """`left_over`, with any chance of reaching you from each site, and `held_today` where partnerships are new."""
    count, ages = SHAPES[shape]
    rng = np.random.default_rng(5)
    z = sites_of(rng, count, ages, treats)
    reaches = rng.random((2, z.S, D))
    left = engine.left_over(z, reaches)
    day = 0.0 in ages.values()
    held = engine.held_today(z) if day else None
    old = z.age > 0
    joins = ~old.any(1)[z.owner]
    for d in range(D):
        still = replace(z, prior=0 * z.prior)
        states, p = history(still, d, outside=False)
        free = ~you(z, states)
        given = p * free / p[free].sum()
        for r, got in zip(reaches, left["reached"]):
            assert close(got[d], sum(q * (1 - np.prod([1 - r[a, d] for a in s])) for q, s in zip(given, states)))
        assert close(left["here"][:, d], [sum(q for q, s in zip(given, states) if a in s) for a in range(z.S)])
        if day:
            everything = history(still, d)[1]
            everything = everything * free / everything[free].sum()
            want = ever(z, d, ~np.isnan(z.age), everything)
            if old[0].any():
                want += ever(z, d, old, given) - ever(z, d, old, everything)
            assert close(held["reached"][d], want) and not held["here"][joins, d].any()


def reach_chain(rates, d, on, seed) -> tuple:
    """(the states: whether the seed is alive, and the others infected; the generator; the rate of reaching you) for one seed in draw d."""
    n, j = rates.n, seed.member
    states = [(alive, frozenset(c)) for alive in (True, False) for r in range(n) for c in itertools.combinations(range(1, n), r) if not (alive and j in c)]
    states.remove((False, frozenset()))
    at, Q, hit, notices = {s: a for a, s in enumerate(states)}, np.zeros((len(states),) * 2), np.zeros(len(states)), {i: by_messages(rates.notices, i, on, d) for i in range(1, n)}
    for (alive, m), a in at.items():
        ill = m | {j} if alive else m
        into = lambda i: sum(rates.eta[i, l, d] * on[i, l] for l in m) + (seed.h[i, d] * on[i, j] if alive else 0.0)
        finds = [seed.finds[d] if alive and i == j else rates.finds[i, d] for i in range(n)]
        hit[a] = into(0)
        Q[a, a] -= hit[a]
        def go(state, rate):
            Q[a, a] -= rate
            if state in at:
                Q[a, at[state]] += rate
        for i in range(1, n):
            if i not in ill:
                go((alive, m | {i}), into(i))
                continue
            rho, delta = (seed.rho[d], seed.delta[d]) if alive and i == j else (rates.rho[i, d], rates.delta[i, d])
            for left, rate in [(ill - {i}, rho - delta)] + [(left, delta * p) for left, p in afterwards(ill, i, {i}, notices[i], range(n), finds, "site").items()]:
                go((alive and j in left, frozenset(left - {j} if alive and j in left else left)), rate)
    return states, Q, hit


GROUPS_OF_PEOPLE = {"a couple": (2, {(0, 1): 2.0}), "a line of three": (3, {(0, 1): 1.0, (1, 2): 3.0}), "you in the middle": (3, {(0, 1): 2.0, (0, 2): 0.0}),
                    "a line, the far one new": (3, {(0, 1): 2.0, (1, 2): 0.0}), "a line, you new": (3, {(0, 1): 0.0, (1, 2): 1.5}),
                    "a line of four, a new link in it": (4, {(0, 1): 1.0, (1, 2): 0.0, (2, 3): 4.0}), "a triangle": (3, {(0, 1): 1.0, (1, 2): 2.0, (0, 2): 0.0})}


@pytest.mark.parametrize("shape", GROUPS_OF_PEOPLE)
def test_the_reach_is_its_states_written_out(shape):
    """`reach`, `reach_lumped` and both forms of `carry`. A test finds a live seed with the chance of the seed's own site."""
    n, ages = GROUPS_OF_PEOPLE[shape]
    rates = people_of(np.random.default_rng(6), n, ages)
    got, as_one, ways = engine.reach(rates), engine.reach_lumped(rates), {since: engine.carry(rates, since) for since in (False, True)}
    partners, old = ~np.isnan(rates.age), rates.age > 0
    for d in range(D):
        for s, seed in enumerate(rates.seeds):
            states, Q, hit = reach_chain(rates, d, partners, seed)
            x = np.linalg.solve(-Q, hit)
            assert close(got[s, d], x[states.index((True, frozenset()))])
            assert close(as_one[seed.member, d], x[states.index((False, frozenset([seed.member])))])
            if not (rates.age == 0).any() or not old[seed.member].any():
                assert not any(way[s].any() for way in ways.values())
                continue
            _, Q_old, hit_old = reach_chain(rates, d, old, seed)
            gain, start = x - np.linalg.solve(-Q_old, hit_old), np.eye(len(x))[0]
            assert states[0] == (True, frozenset()) and close(ways[False][s, d], np.linalg.solve(-Q_old.T, start) @ gain)
            days, time = sorted({a for a in rates.age[old] if a < seed.entered} | {seed.entered}, reverse=True), np.zeros(len(x))
            for began, ended in zip(days, days[1:] + [0.0]):
                E, mean = over(reach_chain(rates, d, rates.age >= began, seed)[1], began - ended)
                time = time @ E + (began - ended) * mean[0]
            assert close(ways[True][s, d], time @ gain)


@pytest.mark.parametrize("shape", GROUPS_OF_PEOPLE)
def test_the_lumped_joint_chain_is_the_one_over_sites_with_a_site_each(shape):
    n, ages = GROUPS_OF_PEOPLE[shape]
    rates = people_of(np.random.default_rng(7), n, ages)
    z = SiteRates(n=n, tell=False, treats="site", owner=np.arange(n), **{name: getattr(rates, name) for name in ("eta", "rho", "delta", "inflow", "prior", "age", "notices", "finds")})
    want, steady, now = engine.site_chain(z), engine.stationary(rates), engine.today(rates)
    assert close(steady["pi"], want["pi"]) and close(steady["per_year"], want["per_year"]) and close(now["p"], want["p"])
    assert close(engine.first_passage(rates), want["first_passage"])


# ------------------------------------------------------------------------------------------------------------------
# What has to hold exactly
# ------------------------------------------------------------------------------------------------------------------

def readings(rates) -> dict:
    """Everything the engine makes of a group, of either kind."""
    if isinstance(rates, GroupRates):
        out = dict(engine.stationary(rates), reach=engine.reach(rates), lumped=engine.reach_lumped(rates), fp=engine.first_passage(rates), today=engine.today(rates)["start"],
                   carry=engine.carry(rates), since=engine.carry(rates, True))
    else:
        out = engine.site_chain(rates)
        if rates.start is not None and (rates.age > 0).any():
            out.update(left=engine.left_over(rates, np.full((1, rates.S, rates.D), 0.3))["reached"])
            if (rates.age == 0).any():
                out.update(held=engine.held_today(rates)["reached"])
    return out


@pytest.mark.parametrize("start", [True, False], ids=["followed", "long run"])
@pytest.mark.parametrize("treats", ["site", "person"])
def test_with_nobody_notified_nothing_changes_to_the_last_digit(treats, start, dense):
    rng = np.random.default_rng(8)
    each = [sites_of(rng, *SHAPES[shape], treats, start=start, notified=0) for shape in SHAPES]
    for rates in each + [people_of(rng, *GROUPS_OF_PEOPLE[shape], notified=0) for shape in GROUPS_OF_PEOPLE]:
        want = readings(without_notices(rates))
        for name, x in readings(rates).items():
            assert np.array_equal(x, want[name]), name


SURE = dict(notified=1, onward=1, care=1, at_once=1)


def test_with_every_chance_at_1_it_is_a_diagnosis_that_treats_everyone(dense):
    """With a test that misses nothing and the whole person cleared; in a couple whatever the test misses."""
    rng = np.random.default_rng(9)
    for shape, (count, ages) in SHAPES.items():
        for start in (True, False):
            z = sites_of(rng, count, ages, "person", start=start, finds=0.4 if len(count) == 2 else 1.0, **SURE)
            want = readings(without_notices(z, tell=True))
            assert all(close(x, want[name], rtol=1e-7) for name, x in readings(z).items()), shape
    for shape, (n, ages) in GROUPS_OF_PEOPLE.items():
        rates = people_of(rng, n, ages, **SURE)
        if n > 2:
            rates = replace(rates, finds=np.ones(rates.finds.shape), seeds=[replace(seed, finds=np.ones(D)) for seed in rates.seeds])
        want = readings(without_notices(rates, tell=True))
        assert all(close(x, want[name], rtol=1e-7) for name, x in readings(rates).items()), shape


def test_the_more_people_are_notified_the_less_everyone_is_infected():
    """With the whole person cleared: from chance to chance, each at least as high as the last, in every draw."""
    rng = np.random.default_rng(10)
    for shape, (count, ages) in SHAPES.items():
        z = sites_of(rng, count, ages, "person", notified=0)
        notices = [notices_among(z.n, ages, rng)]
        half = lambda x: x / 2
        notices.insert(0, Notices(half(notices[0].notified), half(notices[0].onward), half(notices[0].care), half(notices[0].at_once)))
        figures = [engine.site_chain(x) for x in (without_notices(z), *(replace(z, notices=x) for x in notices), without_notices(z, tell=True))]
        for name in ("infected", "omega"):
            assert all(np.all(more[name] >= less[name] - 1e-10) for more, less in zip(figures, figures[1:])), (shape, name)


def test_two_groups_that_differ_only_in_notification_have_different_keys():
    rng = np.random.default_rng(11)
    z = sites_of(rng, *SHAPES["a line of three"])
    others = [without_notices(z), without_notices(z, tell=True), replace(z, finds=z.finds / 2)]
    for name in ("notified", "onward", "care", "at_once"):
        others.append(replace(z, notices=replace(z.notices, **{name: getattr(z.notices, name) / 2})))
    keys = [x.key() for x in (z, *others)] + [x.reduced().key() for x in (z, *others)]
    assert len(set(keys[:8])) == len(set(keys[8:])) == 8
    assert z.key() == replace(z).key()


def test_a_notice_goes_through_someone_who_cannot_have_the_infection(dense):
    """You, someone protected and a third in a line: the notice of the third's infections gets to you, in the chain without the second's sites too."""
    rng = np.random.default_rng(13)
    for treats in ("site", "person"):
        z = sites_of(rng, *SHAPES["you in the middle"], treats)
        z = replace(z, age=z.age[np.ix_([1, 0, 2], [1, 0, 2])], eta=0 * z.eta, notices=notices_among(3, [(0, 1), (1, 2)], rng, notified=0.9, onward=0.8, care=0.7)).protected([1])
        got, less, deaf = engine.site_chain(z), engine.site_chain(z.reduced()), engine.site_chain(without_notices(z))
        assert z.reduced().S == 4
        for d in range(D):
            states, p = history(z, d)
            infected = (p @ over(written(z, d, ~np.isnan(z.age))[1], 1.0)[1])[you(z, states)].sum()
            assert close(got["infected"][0, d], infected) and close(less["infected"][0, d], infected) and infected < 0.999 * deaf["infected"][0, d]


def test_the_replay_of_a_lasting_infection_does_not_read_notices():
    rates = people_of(np.random.default_rng(14), *GROUPS_OF_PEOPLE["a line of three"])
    want = engine.replay(without_notices(rates))
    for x in (rates, without_notices(rates, tell=True)):
        assert all(np.array_equal(got, want[name]) for name, got in engine.replay(x).items())


# HIV: a person is clear, unaware or found, and nobody is ever clear again
HIV_GROUPS = {**GROUPS_OF_PEOPLE, "a line of four": (4, {(0, 1): 2.0, (1, 2): 2.0, (2, 3): 2.0}), "all new": (3, {(0, 1): 0.0, (1, 2): 0.0}), "you alone": (1, {})}


def hiv_group(shape, seed=20, **fixed) -> tuple:
    """(`GroupRates`, the chance that each person carried it on joining without knowing, the `Notices`, the chance that they had it and knew): rates made up, slow enough for years of them to
    leave something to happen."""
    rng = np.random.default_rng(seed)
    n, ages = HIV_GROUPS[shape]
    rates = without_notices(people_of(rng, n, ages))
    return replace(rates, eta=rates.eta / 6, inflow=rates.inflow / 4, rho=rates.rho / 3), 0.4 * rng.random((n, D)), notices_among(n, ages, rng, **{"at_once": 0.0, **fixed}), 0.5 * rng.random((n, D))


def all_found(sent, i, unaware) -> dict:
    """{everyone found when i is diagnosed: chance}. What the notice of each of the `unaware` would bring about is settled beforehand, for all of them, in every combination; then whoever can be got
    to from i, from one notice to the next, is found."""
    out, unaware = {}, sorted(unaware)
    for notices in itertools.product(*(sent[j].items() for j in unaware)):
        goes, found = {j: those for j, (those, _) in zip(unaware, notices)}, {i}
        for _ in unaware:
            found |= {k for j in found for k in goes[j] if k in unaware}
        out[frozenset(found)] = out.get(frozenset(found), 0.0) + np.prod([p for _, p in notices])
    return out


def hiv_written(rates, notices, d, on, here) -> tuple:
    """(the states, a letter for each person: "c" clear, "u" unaware, "f" found; the generator) in draw d, with the partnerships `on` in force and the people `here` in the
    group. Notices from the list of every message."""
    n = rates.n
    states = ["".join(s) for s in itertools.product("cuf", repeat=n)]
    at, Q = {s: m for m, s in enumerate(states)}, np.zeros((3 ** n,) * 2)
    sent = {i: {} for i in range(n)}                        # {who goes to be tested and can be found: chance}, for one notice of each
    for i in range(n):
        for pattern, p in (by_messages(notices, i, on, d) if notices is not None else {(0,) * n: 1.0}).items():
            goes = frozenset(j for j, what in enumerate(pattern) if what == TESTED and rates.rho[j, d] > 0)
            sent[i][goes] = sent[i].get(goes, 0.0) + p
    found = {(i, ill): all_found(sent, i, ill) for size in range(1, n + 1) for ill in itertools.combinations(range(n), size) for i in ill}
    for s in states:
        for i in here:
            if s[i] == "c":
                Q[at[s], at[s[:i] + "u" + s[i + 1:]]] += rates.inflow[i, d] + sum(rates.eta[i, l, d] for l in range(n) if s[l] == "u" and on[i, l])
            elif s[i] == "u":
                for those, p in found[i, tuple(j for j, x in enumerate(s) if x == "u")].items():
                    Q[at[s], at["".join("f" if j in those else x for j, x in enumerate(s))]] += rates.rho[i, d] * p
    np.fill_diagonal(Q, -Q.sum(1))
    return states, Q


def hiv_followed(rates, start, notices, d, years, aware) -> dict:
    """The chance of each state today, in a year, and on average over it, everyone coming in on the day of their first partnership."""
    n = rates.n
    first = [np.nanmax([0.0, *rates.age[i]]) for i in range(n)]
    states, p = hiv_written(rates, notices, d, joined(n, []), [])[0], None
    p = np.eye(len(states))[0]

    def come_in(p, people):
        for i in people:
            new = np.zeros(len(p))
            for s, q in zip(states, p):
                for has, chance in (("c", 1 - start[i, d] - aware[i, d]), ("u", start[i, d]), ("f", aware[i, d])):
                    new[states.index(s[:i] + has + s[i + 1:])] += q * chance if s[i] == "c" else 0.0
            p = new
        return p

    days = sorted({a for a in rates.age.ravel() if a > 0}, reverse=True)
    for began, ended in zip(days, days[1:] + [0.0]):
        p = come_in(p, [i for i in range(n) if first[i] == began])
        p = p @ expm(hiv_written(rates, notices, d, rates.age >= began, [i for i in range(n) if first[i] >= began])[1] * (began - ended))
    now = come_in(p, [i for i in range(n) if first[i] == 0])
    later, mean = over(hiv_written(rates, notices, d, ~np.isnan(rates.age), range(n))[1], years)
    of = lambda p, letter: sum(q for s, q in zip(states, p) if s[0] == letter)
    return dict(clear_now=of(now, "c"), clear_later=of(now @ later, "c"), unaware=of(now @ mean, "u"))


@pytest.mark.parametrize("notify", [True, False])
@pytest.mark.parametrize("shape", HIV_GROUPS)
def test_the_chain_of_diagnoses_is_its_states_written_out(shape, notify):
    """`unaware_share` as it stands. `replay_found` from the same chain with you clear on joining and nobody outside for you: whatever happens after
    you are infected is in it too, and has to make no difference. Over two years as well as one, and with someone who is known to have it."""
    rates, start, notices, aware = hiv_group(shape)
    notices = notices if notify else None
    cases = [(rates, start, 1.0, aware), (rates, start, 2.0, None)]
    if rates.n > 1:
        known = np.arange(rates.n)[:, None] == 1            # the partner has it from the start, for good, and is not found by a notice
        cases.append((replace(rates, rho=np.where(known, 0.0, rates.rho), inflow=np.where(known, 0.0, rates.inflow)), np.where(known, 1.0, start), 1.0, np.where(known, 0.0, aware)))
    but_you = lambda x: np.where(np.arange(rates.n)[:, None] == 0, 0.0, x)
    for z, carried, years, aware in cases:
        share, risk = (f(z, carried, notices, years, aware=aware) for f in (engine.unaware_share, engine.replay_found))
        aware = np.zeros(carried.shape) if aware is None else aware             # None: nobody knew of any
        alone, from_clear = replace(z, inflow=but_you(z.inflow)), but_you(carried)
        for d in range(D):
            assert close(share[d], hiv_followed(z, carried, notices, d, years, aware)["unaware"], rtol=1e-9)
            want = hiv_followed(alone, from_clear, notices, d, years, but_you(aware))
            assert close(risk["logV0"][0, d], np.log(want["clear_now"]), rtol=1e-8, atol=1e-10)
            assert close(risk["K"][0, d], 1 - want["clear_later"] / want["clear_now"], rtol=1e-8, atol=1e-10)


@pytest.mark.parametrize("shape", HIV_GROUPS)
def test_a_notice_of_hiv_does_nothing_where_nobody_goes_and_never_changes_your_risk_in_a_couple(shape):
    """To the last digit. Otherwise your time without knowing is shorter in every draw, and in a group of three or more your risk is another one."""
    rates, start, notices, _ = hiv_group(shape)
    n = rates.n
    share, risk = (f(rates, start) for f in (engine.unaware_share, engine.replay_found))
    idle = replace(notices, care=np.zeros((n, n, D)))
    assert np.array_equal(engine.unaware_share(rates, start, idle), share)
    assert all(np.array_equal(x, risk[name]) for name, x in engine.replay_found(rates, start, idle).items())
    told = engine.replay_found(rates, start, notices)
    if n <= 2:
        assert all(np.array_equal(x, risk[name]) for name, x in told.items())
    else:
        assert not np.array_equal(told["K"], risk["K"])
    assert n == 1 or np.all(engine.unaware_share(rates, start, notices) < share)


def test_the_chance_of_not_being_reached_keeps_its_digits():
    """Ten years with a partner known to have HIV who passes it on 12 times a year: e^-120 are left unreached, and the year's hazard is still 12. Alone, someone who starts clear has a closed form."""
    age = np.array([[np.nan, 10.0], [10.0, np.nan]])
    pair = GroupRates(n=2, tell=False, eta=np.array([[[0.0], [12.0]], [[0.0], [0.0]]]), rho=np.array([[4.0], [0.0]]), delta=np.zeros((2, 1)), age=age, inflow=np.zeros((2, 1)),
                      prior=np.zeros((2, 1)), seeds=[])
    got = engine.replay_found(pair, np.array([[0.0], [1.0]]))
    assert close(got["logV0"], -120.0, rtol=1e-10) and close(1 - got["K"], np.exp(-12.0), rtol=1e-8)
    lam, rho = 0.03, 4.0
    one = GroupRates(n=1, tell=False, eta=np.zeros((1, 1, 1)), rho=np.array([[rho]]), delta=np.zeros((1, 1)), age=np.full((1, 1), np.nan), inflow=np.array([[lam]]), prior=np.zeros((1, 1)), seeds=[])
    share = lam / (rho - lam) * ((1 - np.exp(-lam)) / lam - (1 - np.exp(-rho)) / rho)
    assert close(engine.unaware_share(one, np.zeros((1, 1))), share, rtol=1e-10)


def test_what_is_refused():
    rng = np.random.default_rng(12)
    z, rates = sites_of(rng, *SHAPES["a couple"]), people_of(rng, *GROUPS_OF_PEOPLE["a couple"])
    for x in (z, rates):
        with pytest.raises(ValueError, match="not with `tell`"):
            replace(x, tell=True)
        with pytest.raises(ValueError, match="go together"):
            replace(x, finds=None)
        with pytest.raises(ValueError, match="wrong shape"):
            replace(x, finds=x.finds[:, :1])
    with pytest.raises(ValueError, match="use `protected`"):
        rates.without([1])
    for ask in (lambda: engine.today(rates, "just_treated"), lambda: engine.site_chain(z, given="just_treated")):
        with pytest.raises(ValueError, match="not worked out"):
            ask()


# ------------------------------------------------------------------------------------------------------------------
# The file's groups on a population
# ------------------------------------------------------------------------------------------------------------------

THREE_OR_MORE = ["group_two_open_tests", "group_two_open_yearly", "group_two_open_one_tests", "group_open_3hop_tests"]
FEW = ["group_two_open_tests@msm", "couple_theirs_known_2@het_women"]


def in_order(name) -> list:
    """A group of the file ("<group>@<place>") with nobody notified, and with poor, usual and perfect notification."""
    group, place = name.split("@")
    perfect = "_tell" if group == "group_two_open_tests" else "_notify"                 # the first group's was in the file before, under this name
    return [f"{group}{end}@{place}" for end in ("", "_notify_poor", "_notify_usual", perfect)]


@pytest.fixture(scope="module")
def network():
    return Network(Dataset.load(), NetOptions(n_draws=8))


@pytest.fixture(scope="module")
def scenarios(network):
    return load(network.ds)


@pytest.fixture(scope="module")
def runs(network, scenarios):
    run = ScenarioRun(network, scenarios)
    return {"network": run, "simple": run.simple(), "person": run.variant(treats="person"), "long run": run.variant(start="long_run"), "lumped": run.variant(joint="lumped"),
            "lumped, long run": run.variant(joint="lumped", start="long_run"), "few sites": run.variant(most_sites=3)}


def of_hiv(key) -> bool:
    """Whether a figure of `risk` has HIV in it, by itself or among others."""
    return key.endswith("hiv") or key.removeprefix("fp_") in ("any", "any_ex_hpv", "any_ex_hpv_trich", "infections", "infections_ex_hpv", "infections_ex_hpv_trich", "qaly")


def notifying(sc, name, **change):
    return replace(sc, name=f"{sc.name} {name}", tell=Notification("usual", **change))


@pytest.mark.parametrize("which", ["network", "simple", "person", "long run", "lumped", "lumped, long run", "few sites"])
def test_a_scenario_in_which_nobody_is_notified_is_the_one_without_notification(runs, scenarios, which):
    """Everything but HIV: someone diagnosed with that notifies their partners all the same."""
    for name in FEW:
        want, got = runs[which].risk(name), runs[which].risk(notifying(scenarios[name], "notified by nobody", told=0.0))
        assert all(np.array_equal(got[key], want[key]) for key in want if not of_hiv(key))


def test_a_scenario_in_which_everything_is_sure_is_the_one_with_perfect_notification(network, scenarios, monkeypatch):
    """The whole person is cleared. The test misses nothing in the group, and what it misses in the couple. With treatment that always works: `tell: true`
    is the bound in which the course works for everyone it is given to, where notices give each their own chance of failing (`ScenarioRun._works`)."""
    def sure(run, scenario):
        sc = run.scenarios[scenario]
        at = {p.name: i for i, p in enumerate(sc.people)}
        return notices_among(len(at), [(at[ps.a], at[ps.b]) for ps in sc.partnerships], None, run.network.D, **SURE)

    for module in (run_module, notification):
        monkeypatch.setattr(module, "notices_for", sure)
    for name in FEW:
        if name.startswith("group"):
            monkeypatch.setattr(ScenarioRun, "_finds", lambda self, sc, k, p: np.ones(self._ends(sc, k, p)["rho"].shape))
        else:
            monkeypatch.undo()
            for module in (run_module, notification):
                monkeypatch.setattr(module, "notices_for", sure)
        for options in ({}, {"calculation": "simple"}, {"joint": "lumped"}):
            run = ScenarioRun(network, {name: scenarios[name]}, treats="person", treatment_fails=False, **options)
            want, got = run.risk(replace(scenarios[name], name="perfect", tell=True)), run.risk(notifying(scenarios[name], "sure"))
            assert all(close(got[key], want[key], rtol=1e-6) for key in want), (name, options)
            assert all(np.array_equal(got[key], want[key]) for key in want if key.endswith("hiv"))         # there the two are one problem


@pytest.mark.parametrize("place", ["msm", "het_women", "het_men", "wsw"])
def test_the_four_settings_are_in_order(runs, scenarios, place):
    """Days infected with each curable infection, in every draw, with the whole person cleared: none, poor, usual, perfect."""
    for group in THREE_OR_MORE + ["couple_theirs_known_2"]:
        figures = [runs["person"].risk(name) for name in in_order(f"{group}@{place}")]
        for key in [f"days_infected_{k}" for k in CURABLE if f"days_infected_{k}" in figures[0]]:
            assert all(np.all(more[key] >= less[key] - 1e-9) for more, less in zip(figures, figures[1:])), (group, key)
            assert np.all(figures[0][key] > figures[2][key])


def test_the_lasting_infections_do_not_move(runs):
    """Herpes, hepatitis B and HPV, to the last digit under poor and usual notification, in either reading."""
    for which in ("network", "lumped"):
        for name in FEW:
            none, *others = [runs[which].risk(x) for x in in_order(name)]
            same = [key for key in none if any(k in key for k in ("hsv2", "hbv", "hpv9v", "hpv_other")) and "_ex_" not in key]
            assert len(same) > 12
            *between, perfect = others
            assert all(np.array_equal(none[key], x[key]) for key in same for x in between) and all(close(none[key], perfect[key], rtol=1e-12) for key in same)


HIV_RISK = ("hiv", "infections_hiv", "qaly_hiv", "fp_hiv")


@pytest.mark.parametrize("which", ["network", "simple", "lumped"])
def test_hiv_in_the_four_settings(runs, which):
    """In the couple your risk is the same to the last digit in every setting. In a group of three or more it falls. In both, the days in which you have it without
    knowing are fewer, the more people are notified."""
    run = runs[which]
    for name in FEW + ["couple_theirs_known_2@msm", "group_open_3hop_tests@wsw"]:
        names = in_order(name)
        risk = [run.risk(x) for x in names]
        days = [x["days_unaware_hiv"] for x in risk]
        assert all(np.all(more > less) for more, less in zip(days, days[1:])) and np.all(days[-1] > 0) and np.all(days[0] < 365), name
        for x in risk[1:]:
            if name.startswith("couple"):
                assert all(np.array_equal(x[key], risk[0][key]) for key in HIV_RISK)
            else:
                assert all(np.all(x[key] < risk[0][key]) and np.all(x[key] > 0.2 * risk[0][key]) for key in HIV_RISK)


def test_someone_diagnosed_with_hiv_notifies_everyone(runs, scenarios):
    """Whatever the setting says of being notified; `told` and `onward` act on passing it on. With nobody going the figures are those of nobody notified, to the last digit."""
    run, base = runs["network"], scenarios["group_two_open_tests@msm"]
    none = run.risk(base)
    for change, onward in (({}, None), (dict(told=0.0), 0.0), (dict(told=0.3), 0.3), (dict(told=0.3, onward=0.8), 0.8)):
        sc = notifying(base, f"hiv {change}", **change)
        run.risk(sc)
        got, usual = hiv_notices(run, sc), notices_for(run, sc)
        linked = np.zeros((3, 3))
        linked[0, 1:] = linked[1:, 0] = 1
        assert np.array_equal(got.notified, np.repeat(linked[..., None], run.network.D, 2)) and not got.at_once.any() and np.array_equal(got.care, usual.care)
        assert np.array_equal(got.onward, usual.onward if onward is None else linked[..., None] * np.full(run.network.D, onward))
    perfect = hiv_notices(run, "group_two_open_tests_tell@msm")
    assert all(np.array_equal(x, perfect.notified) for x in (perfect.onward, perfect.care)) and hiv_notices(run, base) is None
    alone = run.risk(notifying(base, "hiv, told by nobody else", told=0.0))["days_unaware_hiv"]
    assert np.all(alone < none["days_unaware_hiv"]) and np.all(alone > run.risk("group_two_open_tests_tell@msm")["days_unaware_hiv"])


def test_nobody_goes_to_be_tested_for_hiv(network, scenarios, monkeypatch):
    usual = hiv_notices
    monkeypatch.setattr(run_module, "hiv_notices", lambda run, sc: (lambda x: None if x is None else replace(x, care=np.zeros(x.care.shape)))(usual(run, sc)))
    run = ScenarioRun(network, scenarios)
    for name in FEW + ["group_open_3hop_tests@msm"]:
        none, *others = [run.risk(x) for x in in_order(name)]
        assert all(np.array_equal(x[key], none[key]) for x in others for key in (*HIV_RISK, "days_unaware_hiv"))


def test_your_risk_of_hiv_is_that_of_the_chain_of_diagnoses(runs, scenarios):
    """The chain on the run's own rates, and on what each person carried on joining as the population has it: unknowingly, since nobody in a named group has HIV without having said so
    (28 December 2026), not even someone who takes no PrEP and has no recent test, where the share of people like them who know used to be carried as `aware`. Your own outside
    partners come beside it. In the simple calculation too, and in a group that begins today."""
    you = replace(scenarios["group_open_3hop_tests_notify_usual@msm"].people[0], partners=2.0)
    line = replace(scenarios["group_open_3hop_tests_notify_usual@msm"], name="and yours", people=(you, *scenarios["group_open_3hop_tests_notify_usual@msm"].people[1:]))
    pair = scenarios["newpartner_has_partner@msm"]
    no_prep = replace(pair, name="without PrEP", people=(pair.people[0], *(replace(p, routine=Prevention(testing_interval_days=91)) for p in pair.people[1:])))
    for which in ("network", "simple"):
        run = runs[which]
        for sc in (line, scenarios["newpartner_has_partner@msm"], no_prep, scenarios["newpartner_tested_7@het_men"]):
            risk, rates = run.risk(sc)["hiv"], run.group_rates(sc, "hiv")
            start, aware = np.zeros((2, rates.n, run.network.D))
            for i, p in enumerate(sc.people[1:], 1):
                start[i] = run._carries(sc, "hiv", p)[1][0]
                aware[i] = run._nobody_keeps_a_diagnosis_quiet(sc, p)
            if sc is no_prep:
                # the share of people like them who know used to stand in `aware`, and does so no longer: without PrEP and without a recent test it was not nothing
                past = replace(sc.people[1], partners=sc.people[1].partners_before, status=Status())
                has, unaware = run._carries(sc, "hiv", past)
                assert np.all((has - unaware)[0] > 0) and prep_of(run.network.ds, sc.people[1].routine) == "none"
            assert not aware.any()
            missed = 1 - engine.replay_found(rates, start, hiv_notices(run, sc), aware=aware)["K"][0]
            assert close(risk, 1 - np.exp(-run.parts(sc)["new"]["hiv"]) * missed, rtol=1e-9), (which, sc.name)
            assert all("reach" not in seed for seed in run.parts(sc)["seeds"]["hiv"])


def test_where_nobody_is_ever_diagnosed_with_hiv(runs):
    """`lasting="history_no_removal"`: no notice goes out, so your risk is that of nobody notified, and the days in which you have it unknowingly have no figure, with a group or without.
    And the group's part of the risk is that of `replay`, not of the chain of diagnoses."""
    run = runs["network"].variant(lasting="history_no_removal")
    none, *others = [run.risk(x) for x in in_order("group_two_open_tests@msm")]
    assert all(np.array_equal(x[key], none[key]) for x in others for key in HIV_RISK)
    assert all(np.isnan(run.risk(x)["days_unaware_hiv"]).all() for x in ("dating@msm", *in_order("group_two_open_tests@msm")))
    for name in ("couple_theirs_known_2@msm", "group_two_open_tests@msm"):                 # what enters outside, entry by entry, as for herpes
        rates = run.group_rates(name, "hiv")
        seeds = {what: np.stack([getattr(seed, what) for seed in rates.seeds]) for what in ("stock", "flow")}
        assert close(run.parts(name)["group"]["hiv"], engine.year_risk([dict(engine.replay(rates), **seeds)], np.ones((1, rates.D)))["first"], rtol=1e-12)


def test_the_days_with_hiv_unknown_with_nobody_named_and_with_a_known_partner(runs, scenarios):
    """Alone: a chain of one from what people like you carry today, in closed form. With a partner on treatment: the mean over their being suppressed or not, which here
    is the only difference from one who is surely the one or the other; notices change nothing in a partner whose HIV is known."""
    run = runs["network"]
    dating = scenarios["dating@msm"]
    lam, rho, had = run.parts(dating)["new"]["hiv"], run._removal("hiv", dating.people[0].routine), run._carries(dating, "hiv", dating.people[0])[1][0]
    lost = lambda r: -np.expm1(-r) / r                      # the mean over a year of exp(-r t)
    assert close(run.risk(dating)["days_unaware_hiv"], 365 * (had * lost(rho) + (1 - had) * lam / (rho - lam) * (lost(lam) - lost(rho))), rtol=1e-9)
    pieces = Prevention(testing_interval_days=91)
    couple = scenarios["couple_theirs_known_2@msm"]
    of = {x: replace(couple, name=x, people=(replace(couple.people[0], routine=pieces), Person("partner", pieces, partners=0, status=Status(hiv=x)))) for x in ("suppressed", "on_treatment", "untreated")}
    days = {x: run.risk(sc)["days_unaware_hiv"] for x, sc in of.items()}
    share = run.network.g("hiv_on_treatment_suppressed_share", "hiv", "2026")
    assert close(days["on_treatment"], share * days["suppressed"] + (1 - share) * days["untreated"], rtol=1e-10) and np.all(days["untreated"] > days["suppressed"])
    for x, sc in of.items():
        for tell in (Notification("usual"), True):
            told = run.risk(replace(sc, name=f"{x} {tell}", tell=tell))
            assert all(np.array_equal(told[key], run.risk(sc)[key]) for key in (*HIV_RISK, "days_unaware_hiv")), (x, tell)
    # beside a second partner the one who is known still passes it on to you after a notice
    second = replace(of["untreated"], name="two", people=(*of["untreated"].people, Person("b", pieces, partners=5, partners_before=5)),
                     partnerships=(*couple.partnerships, replace(couple.partnerships[0], b="b")))
    risk = [run.risk(replace(second, name=f"two {tell}", tell=tell))["hiv"] for tell in (False, True)]
    assert np.all(risk[1] >= run.risk(of["untreated"])["hiv"]) and close(*risk, rtol=0.1)


def test_scenarios_that_differ_only_in_notification_are_never_taken_for_each_other(network, scenarios):
    """One run that has them all, in two orders, against a run of its own for each. The figures of any two differ."""
    base = scenarios["group_two_open_tests@msm"]
    each = [base, replace(base, name="perfect", tell=True), *(notifying(base, name, **change) for name, change in (
        ("usual", {}), ("some onward", dict(onward=0.45)), ("none onward", dict(onward=0.0)), ("nobody at once", dict(treated_at_once=0.0)), ("notified more", dict(told=0.9))))]
    each.append(replace(base, name="poor", tell=Notification("poor")))
    each.append(replace(base, name="as main", tell=Notification("usual"), partnerships=tuple(replace(ps, partner="main") for ps in base.partnerships)))
    alone = [ScenarioRun(network, {sc.name: sc}).risk(sc) for sc in each]
    for order in (each, each[::-1]):
        together = ScenarioRun(network, {sc.name: sc for sc in order})
        got = {sc.name: together.risk(sc) for sc in order}
        assert all(np.array_equal(got[sc.name][key], want[key]) for sc, want in zip(each, alone) for key in want)
    for a, b in itertools.combinations(alone, 2):
        assert not np.array_equal(a["days_infected_chlamydia"], b["days_infected_chlamydia"])


def test_a_test_taken_because_of_a_notice_looks_for_the_infection_everywhere(runs, scenarios):
    """At every site, with the assay's own sensitivity: a routine test looks for trichomoniasis in only a share of people. A person taken as
    one state is found with the average over their sites, by where the infection sits."""
    run, sc = runs["network"], scenarios["group_two_open_tests_notify_usual@het_women"]
    draws = run.network.model.draws
    trich, one = run.site_rates(sc, "trichomoniasis"), run.group_rates(sc, "trichomoniasis")
    assert np.array_equal(trich.finds, np.broadcast_to(draws.get("trich_test_sensitivity", "trichomoniasis", "2026"), trich.finds.shape)) and close(one.finds, trich.finds)
    assert np.all(run.network.test_sensitivity("trichomoniasis", "het", "women", "any", "2026") < 0.5 * trich.finds[0])
    sites, people = run.site_rates(sc, "gonorrhea"), run.group_rates(sc, "gonorrhea")
    assert all(np.array_equal(seed.finds, x) for seed, x in zip(people.seeds, sites.finds[sites.owner > 0]))
    for i, p in enumerate(sc.people):
        assert close(people.finds[i], (run._ends(sc, "gonorrhea", p)["q"] * sites.finds[sites.owner == i]).sum(0))
    assert people.notices is not None and not people.tell and run.group_rates(sc, "hpv9v").notices is None and run.group_rates(sc, "hsv2").notices is None


def test_the_scenario_without_your_unnamed_partners_notifies_too(runs, scenarios):
    """`like_for_like` works on a copy that is not in the run, with notification as in the original."""
    sc = scenarios["group_two_open_tests_notify_usual@msm"]
    dating = replace(sc, name="and new ones", people=(replace(sc.people[0], partners=2.0), *sc.people[1:]))
    more = replace(dating, name="and unnamed ones", people=(replace(dating.people[0], ongoing=1.0), *sc.people[1:]))
    got, want = runs["network"].like_for_like(more), runs["network"].risk(dating)
    assert all(np.array_equal(got[key], want[key]) for key in want)


@pytest.mark.parametrize("which", ["long run", "lumped", "lumped, long run", "few sites"])
def test_every_reading_of_a_group_takes_notification(runs, scenarios, which):
    """Between nobody and everyone in days infected; `partner has a partner` is the group with an established part and a new partnership."""
    new = scenarios["newpartner_has_partner@het_women"]
    of = [new, replace(new, name="new usual", tell=Notification("usual")), replace(new, name="new perfect", tell=True)]
    none, _, usual, perfect = in_order(FEW[0])
    for none, usual, perfect in ((none, usual, perfect), of):
        none, usual, perfect = (runs[which].risk(x)["days_infected_chlamydia"] for x in (none, usual, perfect))
        assert np.all(none > usual) and np.all(usual > perfect)
