"""Notification checked a third time: the arithmetic (`engine`, `run`) and the simulation (`sim`) against chains written here from the text of docs/scenario_model.md,
"Partners notifying each other: fixed before the numbers", and from nothing in the package or the other test files. The step numbers are the document's.

The chains are small and slow. A rate runs FROM the first index TO the second everywhere here (the engine's `eta` is the other way round), and almost
every number differs between the two directions of a partnership, so that a table read the wrong way round shows.

On the model's own scenarios the chain takes its numbers from what `sim.extract` hands to the simulation, and is compared with what the run
makes of the same scenario: the run and the simulation then have to agree on every input as well."""
import itertools
import math
from dataclasses import replace

import numpy as np
import pytest
from scipy.linalg import expm

from safer import Dataset, Network, NetOptions
from safer.model import CURABLE
from safer.scenario import ScenarioRun, engine, load, sim
from safer.scenario.notification import Notices

NOTHING, TREATED, TESTED = 0, 1, 2


# ------------------------------------------------------------------------------------------------------------------
# The chains
# ------------------------------------------------------------------------------------------------------------------

def comes_of(who, n, on, tell) -> dict:
    """{what happens to each person: chance} when person `who` is diagnosed and the partnerships `on`, pairs in both directions, are in force (7 to 13)."""
    out = {}

    def step(senders, heard, direct, p, fate):
        lines = [(i, j) for i in senders for j in range(n) if (i, j) in on and j not in heard]
        for sent in itertools.product((False, True), repeat=len(lines)):
            q, by = p, {}
            for (i, j), yes in zip(lines, sent):
                chance = tell["notified" if direct else "onward"][i][j]
                q *= chance if yes else 1 - chance
                if yes:
                    by.setdefault(j, []).append(tell["care"][i][j])
            if q == 0:
                continue
            if by:
                at_once = tell["at_once"] if direct else 0.0
                step(list(by), heard | set(by), False, q, {**fate, **{j: ((NOTHING, 1 - max(c)), (TREATED, max(c) * at_once), (TESTED, max(c) * (1 - at_once))) for j, c in by.items()}})
                continue
            for each in itertools.product(*fate.values()):
                r, what = q, [NOTHING] * n
                for j, (happens, chance) in zip(fate, each):
                    r, what[j] = r * chance, happens
                if r:
                    out[tuple(what)] = out.get(tuple(what), 0.0) + r

    step([who], {who}, True, 1.0, {})
    return out


def after(ill, who, gone, what, owner, finds, whole, works=None) -> dict:
    """{the sites still infected: chance}, when the sites `gone` of person `who` are cleared by a diagnosis and `what` comes of it for the others.
    `works` (by site, the same for every site of a person): the chance that the one course of treatment the notice brings about clears what it
    covers; it clears all of that or none of it."""
    ends = {frozenset(ill) - gone: 1.0}
    for j, happens in enumerate(what):
        theirs = [y for y in ill if owner[y] == j and j != who]
        if not theirs or happens == NOTHING:
            continue
        ok, new = 1.0 if works is None else works[theirs[0]], {}
        for hit in itertools.product((True, False), repeat=len(theirs)) if happens == TESTED else [(True,) * len(theirs)]:
            r = math.prod(finds[y] if yes else 1 - finds[y] for y, yes in zip(theirs, hit)) if happens == TESTED else 1.0
            found = set(theirs) if happens == TREATED or whole and any(hit) else {y for y, yes in zip(theirs, hit) if yes}
            for left, q in ends.items():
                for t, chance in ((left - found, q * r * ok), (left, q * r * (1 - ok))) if found else ((left, q * r),):
                    new[t] = new.get(t, 0.0) + chance
        ends = new
    return ends


class Curable:
    """A group with a curable infection: a state is a set of infected sites. `g`: n, owner (whose site each is), outside, clears, found (rates by site: from outside, of ending by itself, of being
    diagnosed), passes[y][x] (from site y to site x), age {(i, j): years}, start (by site: carried on the day the person's first partnership begins), tell (None, or
    notified, onward, care, at_once, finds). `whole`: a diagnosis clears the person and not the site; `whole_find`: so does a find because of a notice (the same if not given)."""

    def __init__(self, g, whole=False, whole_find=None):
        self.g, self.whole, self.whole_find, self.m = g, whole, whole if whole_find is None else whole_find, len(g["owner"])
        self.states = [frozenset(x for x in range(self.m) if s >> x & 1) for s in range(1 << self.m)]
        self.at = {s: k for k, s in enumerate(self.states)}
        self.you = np.array([any(g["owner"][x] == 0 for x in s) for s in self.states])

    def rates(self, on, here) -> np.ndarray:
        g, own, Q = self.g, self.g["owner"], np.zeros((len(self.states),) * 2)
        fates = [{(NOTHING,) * g["n"]: 1.0} if g["tell"] is None else comes_of(i, g["n"], on, g["tell"]) for i in range(g["n"])]
        finds = None if g["tell"] is None else g["tell"]["finds"]
        for s, k in self.at.items():
            for x in range(self.m):
                if x not in s:
                    Q[k, self.at[s | {x}]] += (g["outside"][x] if own[x] in here else 0.0) + sum(g["passes"][y][x] for y in s if (own[y], own[x]) in on)
                    continue
                Q[k, self.at[s - {x}]] += g["clears"][x]
                gone = {y for y in s if own[y] == own[x]} if self.whole else {x}
                for what, p in fates[own[x]].items():
                    for left, q in after(s, own[x], gone, what, own, finds, self.whole_find, g.get("works")).items():
                        Q[k, self.at[left]] += g["found"][x] * p * q
        np.fill_diagonal(Q, 0.0)
        np.fill_diagonal(Q, -Q.sum(1))
        return Q

    def come_in(self, p, people) -> np.ndarray:
        for x in (x for x in range(self.m) if self.g["owner"][x] in people):
            q = np.zeros(len(p))
            for s, k in self.at.items():
                q[k] += p[k] * (1 - self.g["start"][x])
                q[self.at[s | {x}]] += p[k] * self.g["start"][x]
            p = q
        return p


class HIV(Curable):
    """The same for HIV, a state being whether each person has never had it (0), has it unknowingly (1) or has been diagnosed (2). One site each; `found` is the whole rate of ending.
    Whoever is found because of a notice is a diagnosed person like any other, who always tells every partner (16): a notice about them goes round as well."""

    def __init__(self, g):
        self.g, self.m = g, g["n"]
        self.states = list(itertools.product((0, 1, 2), repeat=g["n"]))
        self.at = {s: k for k, s in enumerate(self.states)}
        self.you = np.array([s[0] == 1 for s in self.states])
        self.clear = np.array([s[0] == 0 for s in self.states])

    def rates(self, on, here) -> np.ndarray:
        g, Q = self.g, np.zeros((len(self.states),) * 2)
        fates = [{(NOTHING,) * g["n"]: 1.0} if g["tell"] is None else comes_of(i, g["n"], on, dict(g["tell"], notified=np.ones((g["n"],) * 2), at_once=0.0)) for i in range(g["n"])]   # 16, 17
        for s, k in self.at.items():
            for i in range(g["n"]):
                if s[i] == 0:
                    Q[k, self.at[(*s[:i], 1, *s[i + 1:])]] += (g["outside"][i] if i in here else 0.0) + sum(g["passes"][j][i] for j in range(g["n"]) if s[j] == 1 and (j, i) in on)
                elif s[i] == 1:
                    for left, p in self.told((*s[:i], 2, *s[i + 1:]), [i], fates).items():
                        Q[k, self.at[left]] += g["found"][i] * p
        np.fill_diagonal(Q, -Q.sum(1))
        return Q

    def told(self, s, about, fates) -> dict:
        """{state: chance} when the notices about the people in the list `about` have gone round, one after another, from the state s in which those people know."""
        if not about:
            return {s: 1.0}
        out, (who, *others) = {}, about
        for what, p in fates[who].items():
            new = [j for j, x in enumerate(s) if x == 1 and what[j] and self.g["found"][j] > 0]           # someone whose HIV is known has nothing to be found
            for left, q in self.told(tuple(2 if j in new else x for j, x in enumerate(s)), others + new, fates).items():
                out[left] = out.get(left, 0.0) + p * q
        return out

    def come_in(self, p, people) -> np.ndarray:
        """`aware` is the chance that someone had been diagnosed before they joined."""
        for i in people:
            q = np.zeros(len(p))
            for s, k in self.at.items():
                if p[k]:
                    for has, chance in enumerate((1 - self.g["start"][i] - self.g["aware"][i], self.g["start"][i], self.g["aware"][i])):
                        q[self.at[(*s[:i], has, *s[i + 1:])]] += p[k] * chance
            p = q
        return p


def until_today(chain) -> tuple:
    """(the chance of each state today, the rates from now on) of a group that has notified since the day it began (5)."""
    g = chain.g
    joined = [max(age for pair, age in g["age"].items() if i in pair) for i in range(g["n"])]
    force = lambda ago: {pair for a, b in (pair for pair, age in g["age"].items() if age >= ago) for pair in ((a, b), (b, a))}
    here = lambda ago: {i for i in range(g["n"]) if joined[i] >= ago}
    p = np.zeros(len(chain.states))
    p[0] = 1.0
    days = sorted({age for age in g["age"].values() if age > 0}, reverse=True)
    for ago, until in zip(days, days[1:] + [0.0]):
        p = chain.come_in(p, [i for i in range(g["n"]) if joined[i] == ago])
        p = p @ expm(chain.rates(force(ago), here(ago)) * (ago - until))
    return chain.come_in(p, [i for i in range(g["n"]) if joined[i] == 0]), chain.rates(force(0), here(0))


def lived(chain, years=1.0) -> dict:
    """The coming year: `days`, the share of it you are infected (HIV: and don't know), `infections` of you in it, and `first`, the chance of one if you don't have it today; `escaped`, that you don't."""
    p, Q = until_today(chain)
    N = len(p)
    mean = (np.r_[p, np.zeros(N)] @ expm(np.block([[Q, np.eye(N)], [np.zeros((N, 2 * N))]]) * years))[N:] / years
    clear = getattr(chain, "clear", ~chain.you)
    into = Q[:, chain.you].sum(1)
    stop = np.zeros((clear.sum() + 1,) * 2)                 # the last state is "you have been infected", so that a small chance keeps its digits
    stop[:-1, :-1], stop[:-1, -1] = Q[np.ix_(clear, clear)], into[clear]
    return dict(days=mean[chain.you].sum(), infections=(mean * into)[clear].sum(), escaped=p[clear].sum(), first=(np.r_[p[clear], 0] @ expm(stop * years))[-1] / p[clear].sum())


def reaches(chain, x) -> float:
    """The chance that one infection at site x ever gets to you, in a chain in which nothing arrives from outside."""
    Q = chain.rates({p for a, b in chain.g["age"] for p in ((a, b), (b, a))}, set())
    busy = [k for k in range(1, len(Q)) if not chain.you[k]]
    return np.linalg.solve(-Q[np.ix_(busy, busy)], Q[np.ix_(busy, chain.you)].sum(1))[busy.index(chain.at[frozenset({x})])]


# ------------------------------------------------------------------------------------------------------------------
# Made-up groups, and the same handed to the engine and to the simulation
# ------------------------------------------------------------------------------------------------------------------

# how many sites each person has, and how many years ago each partnership began
SHAPES = {"couple": ([2, 3], {(0, 1): 1.5}), "couple, a site each": ([1, 1], {(0, 1): 0.7}), "line": ([1, 2, 2], {(0, 1): 0.8, (1, 2): 2.0}), "line, you in the middle": ([2, 1, 2], {(0, 1): 1.0, (0, 2): 0.4}),
          "triangle": ([1, 2, 1], {(0, 1): 1.0, (1, 2): 0.5, (0, 2): 0.3}), "triangle, a side new": ([1, 1, 1], {(0, 1): 1.2, (1, 2): 0.6, (0, 2): 0.0}), "line, a site each": ([1, 1, 1], {(0, 1): 1.0, (1, 2): 1.0}),
          "line of four": ([1, 1, 1, 1], {(0, 1): 0.5, (1, 2): 1.0, (2, 3): 1.4}),
          "ring of four": ([1, 1, 1, 1], {(0, 1): 1.0, (1, 2): 1.0, (2, 3): 0.6, (0, 3): 0.6})}          # the smallest group in which someone can hear from two people at one step (11)


def group(shape, seed, notify=True, hiv=False) -> dict:
    """Numbers made up. What passes one way along a partnership is up to ten times what passes the other way, and so are the chances."""
    count, ages = SHAPES[shape]
    count = [1] * len(count) if hiv else count
    rng, n, m = np.random.default_rng(seed), len(count), sum(count)
    owner = [i for i, X in enumerate(count) for _ in range(X)]
    joined = np.zeros((n, n))
    for a, b in ages:
        joined[a, b] = joined[b, a] = 1
    lopsided = lambda k: np.where(rng.random((k, k)) < 0.5, 0.1, 1.0) * rng.uniform(0.6, 1.0, (k, k))
    chances = dict(notified=joined * lopsided(n), onward=joined * lopsided(n), care=joined * lopsided(n), at_once=rng.uniform(0.2, 0.8), finds=rng.uniform(0.3, 0.9, m))
    ends = rng.uniform(1.0, 3.0, m)
    found = ends * rng.uniform(0.5, 0.95, m)
    if hiv:
        ends, found, chances["finds"] = ends / 2, ends / 2, np.ones(m)
    return dict(n=n, owner=owner, age=ages, passes=3.0 * lopsided(m) * joined[np.ix_(owner, owner)], outside=rng.uniform(0.05, 0.5, m), clears=ends - found, found=found, start=rng.uniform(0.05, 0.4, m), aware=np.r_[0.0, rng.uniform(0.05, 0.4, n - 1)],
                tell=chances if notify else None)


def ages_of(g) -> np.ndarray:
    age = np.full((g["n"],) * 2, np.nan)
    for (a, b), years in g["age"].items():
        age[a, b] = age[b, a] = years
    return age


def notices_of(g, hiv=False):
    if g["tell"] is None:
        return None
    many = lambda name: np.array(g["tell"][name])[..., None]
    return Notices((~np.isnan(ages_of(g)))[..., None].astype(float) if hiv else many("notified"), many("onward"), many("care"), np.zeros(1) if hiv else np.array([g["tell"]["at_once"]]))


def for_the_engine(g, whole=False):
    owner, age = np.array(g["owner"]), ages_of(g)
    old, column = np.array([np.nanmax(age[i]) > 0 for i in owner]), lambda x: np.array(x)[:, None]
    return engine.SiteRates(n=g["n"], tell=False, treats="person" if whole else "site", owner=owner, eta=g["passes"].T[..., None], rho=column(g["clears"] + g["found"]), delta=column(g["found"]),
                            inflow=column(g["outside"]), prior=column(np.where(old, 0, g["start"])), start=column(np.where(old, g["start"], 0)), age=age, notices=notices_of(g),
                            finds=None if g["tell"] is None else column(g["tell"]["finds"]))


def one_state_each(g, hiv=False):
    """`GroupRates`, for a group with one site each."""
    n, column, age = g["n"], lambda x: np.array(x)[:, None], ages_of(g)
    seeds = [engine.Seed(member=j, site="any", h=g["passes"][j][:, None], rho=np.array([g["clears"][j] + g["found"][j]]), delta=np.array([g["found"][j]]), stock=np.zeros(1), flow=np.zeros(1),
                         entered=float(np.nanmax(age[j])), finds=None if g["tell"] is None or hiv else np.array([g["tell"]["finds"][j]])) for j in range(1, n)]
    return engine.GroupRates(n=n, tell=False, eta=g["passes"].T[..., None], rho=column(g["clears"] + g["found"]), delta=column(g["found"]), age=age, inflow=column(g["outside"]),
                             prior=np.zeros((n, 1)), seeds=seeds, notices=None if hiv else notices_of(g), finds=None if g["tell"] is None or hiv else column(g["tell"]["finds"]))


def for_the_simulation(g, hiv=False) -> dict:
    n, mine = g["n"], [[x for x, i in enumerate(g["owner"]) if i == j] for j in range(g["n"])]
    by_person = lambda x: [[float(x[y]) for y in own] for own in mine]
    old = [max(age for pair, age in g["age"].items() if i in pair) > 0 for i in range(n)]
    tell = False
    if g["tell"] is not None:
        tell = {name: np.array(g["tell"][name]).tolist() for name in ("notified", "onward", "care")}
        tell.update(at_once=0.0 if hiv else g["tell"]["at_once"], finds=by_person(g["tell"]["finds"]))
        if hiv:
            tell["notified"] = (~np.isnan(ages_of(g))).astype(float).tolist()
    ends = g["clears"] + g["found"]
    start = by_person(g["start"])
    spec = dict(scenario="made up", infection="hiv" if hiv else "curable", draw=0, n=n, sites=[[str(x) for x in own] for own in mine], nat=None, interval=[None] * n, covers=[[1.0] * len(own) for own in mine],
                asked=[None] * n, inflow=by_person(g["outside"]), prior=[x if not was else [0.0] * len(x) for x, was in zip(start, old)], start=[x if was else [0.0] * len(x) for x, was in zip(start, old)],
                protected=[0.0] * n, alternatives=[None] * n, tell=tell, lasting=hiv, seeds=[(j, y) for j in range(1, n) for y in range(len(mine[j]))],
                mean=[[(1 / ends[y], g["found"][y] / ends[y]) for y in own] for own in mine], T1={}, encounters={}, age={})
    if hiv:
        spec.update(window=0.0, aware=g["aware"].tolist())
    for (a, b), years in g["age"].items():
        spec["encounters"][a, b], spec["age"][a, b] = 20.0, years
        for i, j in ((a, b), (b, a)):
            spec["T1"][i, j] = -np.expm1(-g["passes"][np.ix_(mine[j], mine[i])].T / 20.0)
    return spec


THE_CHAINS_OWN = dict(encounters="smooth", course="exponential", process="short", delays="none")


@pytest.mark.parametrize("whole", [False, True], ids=["site", "person"])
@pytest.mark.parametrize("shape", SHAPES)
def test_the_joint_chain(shape, whole):
    """Days infected, infections and first passage in the coming year, with notices and without."""
    for seed in (1, 2):
        for notify in (True, False):
            g = group(shape, seed, notify)
            got, want = engine.site_chain(for_the_engine(g, whole)), lived(Curable(g, whole))
            assert np.allclose([got["infected"][0, 0], got["per_year"][0], got["first_passage"][0], got["p"][0]], [want[name] for name in ("days", "infections", "first", "escaped")], rtol=1e-8)


@pytest.mark.parametrize("shape", [shape for shape, (count, _) in SHAPES.items() if max(count) == 1])
def test_the_reach_reading(shape):
    for seed in (1, 2, 3):
        g = group(shape, seed)
        got, chain = engine.reach(one_state_each(g))[:, 0], Curable(g)
        assert np.allclose(got, [reaches(chain, j) for j in range(1, g["n"])], rtol=1e-9)


@pytest.mark.parametrize("shape", SHAPES)
def test_hiv_in_the_engine(shape):
    """The share of the year in which you have it unknowingly; and what the group makes of your risk, with your own outside partners left out and you clear on joining."""
    for seed in (1, 2):
        for notify in (True, False):
            g = group(shape, seed, notify, hiv=True)
            rates, start, notices, aware = one_state_each(g, hiv=True), g["start"][:, None], notices_of(g, hiv=True), g["aware"][:, None]
            assert np.isclose(engine.unaware_share(rates, start, notices, aware=aware)[0], lived(HIV(g))["days"], rtol=1e-9)
            but_you = lambda x: np.r_[0.0, x[1:]]
            want, got = lived(HIV(dict(g, start=but_you(g["start"]), outside=but_you(g["outside"])))), engine.replay_found(rates, start, notices, aware=aware)
            assert np.allclose([got["K"][0, 0], np.exp(got["logV0"][0, 0])], [want["first"], want["escaped"]], rtol=1e-9)


def agrees(got, names, want, most=0.03):
    """Each figure of the simulation within 4 standard errors of the chain's, and those small enough that an error of a tenth would show."""
    for name, x in zip(names, want):
        assert got[f"{name}_se"] < most * x, (name, got[name], x, got[f"{name}_se"])
        assert abs(got[name] - x) < 4 * got[f"{name}_se"], (name, got[name], x, got[f"{name}_se"])


@pytest.mark.parametrize("shape, whole", [("couple", False), ("couple", True), ("line", False), ("line", True), ("triangle", False), ("triangle, a side new", True), ("ring of four", True)])
def test_the_simulation(shape, whole):
    """The short process, with a diagnosis clearing the site or the person."""
    g = group(shape, 3)
    opt = sim.SimOptions(mode="path", replicates=12_000, treats="person" if whole else "site", **THE_CHAINS_OWN)
    want = lived(Curable(g, whole))
    agrees(sim.simulate_rates(for_the_simulation(g), opt), ("share_infected", "per_year", "first_passage"), [want[name] for name in ("days", "infections", "first")])


def test_what_a_find_clears_where_a_diagnosis_clears_the_person():
    """In the variant "the whole person", what a test finds because of a notice clears every site of the person, as a diagnosis does (docs/scenario_model.md, "Changes to this section"). In the arithmetic and in the
    simulation's short process; to clear the sites found and no more would give more days than either has."""
    g = group("couple", 3)
    g["tell"].update(at_once=0.0, finds=np.full(5, 0.5), notified=[[0, 0.9], [0.9, 0]], care=[[0, 0.9], [0.9, 0]])
    only_what_was_found, want = (lived(Curable(g, True, find)) for find in (False, True))
    assert np.isclose(engine.site_chain(for_the_engine(g, True))["infected"][0, 0], want["days"], rtol=1e-8)
    got = sim.simulate_rates(for_the_simulation(g), sim.SimOptions(mode="path", replicates=20_000, treats="person", **THE_CHAINS_OWN))
    agrees(got, ("share_infected",), (want["days"],))
    assert only_what_was_found["days"] > got["share_infected"] + 4 * got["share_infected_se"]


@pytest.mark.parametrize("shape", ["couple", "line, you in the middle", "triangle"])
def test_the_simulation_of_hiv(shape):
    g = group(shape, 4, hiv=True)
    want = lived(HIV(g))
    agrees(sim.simulate_rates(for_the_simulation(g, hiv=True), sim.SimOptions(mode="path", replicates=16_000, **THE_CHAINS_OWN)), ("share_infected", "per_year", "first_passage"),
           [want[name] for name in ("days", "infections", "first")])


def test_the_simulation_by_seed():
    g = group("line", 5)
    got, chain = sim.simulate_rates(for_the_simulation(g), sim.SimOptions(replicates=6000, **THE_CHAINS_OWN)), Curable(g)
    for x, (reach, se) in enumerate(zip(got["reach"], got["reach_se"]), 1):
        assert abs(reach - reaches(chain, x)) < 4 * se


# ------------------------------------------------------------------------------------------------------------------
# The full process, with days between the steps: cases worked by hand, from the front door
# ------------------------------------------------------------------------------------------------------------------

DAYS = dict(lowest=(0.0, 1.0, 5.0), usual=(2.0, 3.0, 7.0), highest=(14.0, 7.0, 8.0))         # to the notice, from there to being seen, from a test to treatment


def days_infected(n, pairs, shows, *, meet=0.0, replicates=100, tell=None, setting="usual", **options) -> tuple:
    """(your days infected in the coming year, the standard error). A group that begins today, in which everyone brings the infection. `shows`: {person: the days after which
    each infection of theirs shows and is treated}; everyone else's is silent and lasts. `meet`: encounters a year, each of which infects whoever isn't, for all pairs or by pair. Every chance is 1 unless `tell` has it."""
    meet = meet if isinstance(meet, dict) else dict.fromkeys(pairs, meet)
    ones = [[1.0] * n for _ in range(n)]
    chances = {**dict(notified=ones, onward=ones, care=ones, at_once=1.0, finds=[[1.0]] * n, delays=DAYS, own=setting), **(tell or {})}
    nobody = [[0.0]] * n
    spec = dict(scenario="by hand", infection="any", draw=0, n=n, sites=[["any"]] * n, nat=[[(1e9, 1.0 if i in shows else 0.0, shows.get(i, 0.0), 1.0)] for i in range(n)], mean=[[(1.0, 1.0)]] * n,
                interval=[None] * n, covers=[[1.0]] * n, asked=[None] * n, inflow=nobody, prior=[[1.0]] * n, start=nobody, protected=[0.0] * n, alternatives=[None] * n, tell=chances, lasting=False, seeds=[],
                T1={pair: np.full((1, 1), float(rate > 0)) for (a, b), rate in meet.items() for pair in ((a, b), (b, a))}, encounters=meet, age=dict.fromkeys(pairs, 0.0))
    got = sim.simulate_rates(spec, sim.SimOptions(mode="path", replicates=replicates, **options))
    return 365 * got["share_infected"], 365 * got["share_infected_se"]


@pytest.mark.parametrize("setting, direct, tested", [("usual", 2 + 3, 2 + 3 + 7), ("highest", 14 + 7, 14 + 7 + 8), ("lowest", 0 + 1, 0 + 1 + 5)])
def test_a_partner_is_treated_after_two_delays_or_three(setting, direct, tested):
    """Your partner is treated on day 6. You are on the spot, or a result later (7, 11, 12); at second hand always a result later, since a notice is passed on with no delay (8, 13)."""
    couple, line = [(0, 1)], [(0, 1), (1, 2)]
    of = lambda *args, **more: days_infected(*args, setting=setting, **more)[0]
    assert of(2, couple, {1: 6.0}) == pytest.approx(6 + direct)
    assert of(2, couple, {1: 6.0}, tell=dict(at_once=0.0)) == pytest.approx(6 + tested)
    assert of(3, line, {2: 6.0}) == pytest.approx(6 + tested)
    assert of(3, line, {1: 6.0}) == pytest.approx(6 + direct)
    assert of(3, line, {2: 6.0}, process="short") == pytest.approx(6) == of(2, couple, {1: 6.0}, delays="none")
    assert of(3, line, {2: 6.0}, tell=dict(finds=[[0.0]] * 3)) == pytest.approx(365)


def test_the_average_over_who_notifies_goes_and_is_treated_at_once():
    """1 notifies you with chance 0.8 and you go with 0.6; the other directions of the same tables are 0.1. Treated at once with 0.3 on day 11, otherwise found on day 18 with 0.5, else never."""
    one_way = lambda x: [[0.1, 0.1], [x, 0.1]]
    got, se = days_infected(2, [(0, 1)], {1: 6.0}, replicates=8000, tell=dict(notified=one_way(0.8), care=one_way(0.6), at_once=0.3, finds=[[0.5], [0.0]]))
    goes = 0.8 * 0.6
    want = goes * (0.3 * 11 + 0.7 * (0.5 * 18 + 0.5 * 365)) + (1 - goes) * 365
    assert se < 0.02 * want and abs(got - want) < 4 * se


def test_two_who_carry_on_pass_it_back_and_forth_and_two_who_pause_do_not():
    """You have sex every day, and it always passes. Your partner's infections show and are treated after 5.5 days; you hear the same day and are treated a day later.

    If you pause from the notice on, both are clear on day 6.5, for good. If you carry on, your partner has it again at the next encounter, on day 5.5 + u (u between 0 and 1). You are treated on day 6.5 and have it
    again on day 6.5 + u. Your partner's second one is treated 5.5 days after it began and comes back half a day later; you are treated on day 12 + u, clear for that half day, and so on every 6 days:
    in the year, on day 12 + u + 6 j for j from 0 to 58 (day 360 + u)."""
    pair = dict(setting="lowest", meet=365.0, replicates=400)
    assert days_infected(2, [(0, 1)], {1: 5.5}, **pair)[0] == pytest.approx(6.5)
    got, se = days_infected(2, [(0, 1)], {1: 5.5}, pause=False, **pair)
    assert se < 0.05 and abs(got - (365 - 0.5 - 59 * 0.5)) < 4 * se


# ------------------------------------------------------------------------------------------------------------------
# The model's own scenarios: what the run makes of them against the chain on what the simulation is given
# ------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def run():
    network = Network(Dataset.load(), NetOptions(n_draws=8))
    return ScenarioRun(network, load(network.ds))


def group_of(spec) -> dict:
    """A `sim.extract` as a group of this file, every infection ending at its mean rate."""
    n, hiv = spec["n"], spec["infection"] == "hiv"
    owner, flat = [i for i in range(n) for _ in spec["sites"][i]], lambda x: np.array([value for own in x for value in own], float)
    mine, passes = [[x for x, i in enumerate(owner) if i == j] for j in range(n)], np.zeros((len(owner),) * 2)
    for (i, j), chance in spec["T1"].items():
        passes[np.ix_(mine[j], mine[i])] = -spec["encounters"][min(i, j), max(i, j)] * np.log1p(-chance.T)
    years, diagnosed = flat([[a for a, _ in own] for own in spec["mean"]]), flat([[b for _, b in own] for own in spec["mean"]])
    diagnosed = np.ones(n) if hiv else diagnosed            # there it ends in nothing else
    return dict(n=n, owner=owner, age=spec["age"], passes=passes, outside=flat(spec["inflow"]), clears=(1 - diagnosed) / years, found=diagnosed / years, works=flat([[w] * len(own) for w, own in zip(spec["works"], spec["sites"])]), start=flat(spec["start"]) + flat(spec["prior"]) * (flat(spec["start"]) == 0), aware=spec.get("aware"),
                tell={**spec["tell"], "finds": flat(spec["tell"]["finds"])} if spec["tell"] else None)


@pytest.mark.parametrize("name", ["couple_theirs_known_2_notify_usual@het_men", "group_two_open_one_tests_notify_usual@het_women", "group_open_3hop_tests_notify_poor@het_men", "group_two_open_tests_notify_usual@wsw",
                                  "group_two_open_yearly_notify_poor@msm"])
def test_a_scenario_of_the_file(run, name):
    """Days infected, infections and first passage of each curable infection. Gonorrhea and chlamydia in three MSM have nine sites, 512 states."""
    sc, risk = run._scenario(name), run.risk(name)
    for k in CURABLE:
        if f"days_infected_{k}" not in risk:
            continue
        for d in (1, 5):
            want = lived(Curable(group_of(sim.extract(run, sc, k, d))))
            assert np.allclose([risk[f"days_infected_{k}"][d] / 365, risk[f"per_year_{k}"][d], risk[f"fp_{k}"][d]], [want[x] for x in ("days", "infections", "first")], rtol=1e-6), k


@pytest.mark.parametrize("name, k", [("group_two_open_one_tests_notify_usual@msm", "chlamydia"), ("group_open_3hop_tests_notify_usual@het_women", "gonorrhea")])
def test_the_reach_of_every_infection_in_a_scenario(run, name, k):
    """One infection at a time: it keeps its own site's rates, and its site's chance of being found, until it ends or is passed on; everyone it gets to is one state, with rates averaged over sites."""
    d, rates, spec = 5, run.group_rates(name, k), sim.extract(run, run._scenario(name), k, 5)
    n, on = rates.n, {pair for a, b in spec["age"] for pair in ((a, b), (b, a))}
    fates = [comes_of(i, n, on, spec["tell"]) for i in range(n)]
    found_here = [x for own in spec["tell"]["finds"][1:] for x in own]
    for seed, at_its_site, got in zip(rates.seeds, found_here, engine.reach(rates)[:, d]):
        j = seed.member
        states = [(alive, frozenset(ill)) for alive in (True, False) for size in range(n) for ill in itertools.combinations(range(1, n), size) if (alive or ill) and not (alive and j in ill)]
        at, leave, hit = {s: q for q, s in enumerate(states)}, np.zeros((len(states),) * 2), np.zeros(len(states))
        for (alive, ill), q in at.items():
            into = lambda i: sum(rates.eta[i, l, d] for l in ill) + (seed.h[i, d] if alive else 0.0)
            hit[q] = leave[q, q] = into(0)

            def go(state, rate):
                leave[q, q] += rate
                if state in at:
                    leave[q, at[state]] -= rate

            for i in range(1, n):
                it_is_the_seed, everyone = alive and i == j, ill | {j} if alive else ill
                if i not in everyone:
                    go((alive, ill | {i}), into(i))
                    continue
                rho, delta = (seed.rho[d], seed.delta[d]) if it_is_the_seed else (rates.rho[i, d], rates.delta[i, d])
                go((alive and not it_is_the_seed, ill - {i}), rho - delta)
                finds = [at_its_site if alive and l == j else rates.finds[l, d] for l in range(n)]
                works = None if rates.works is None else [rates.works[l, d] for l in range(n)]
                for what, p in fates[i].items():
                    for left, r in after(everyone, i, {i}, what, range(n), finds, False, works).items():
                        go((alive and j in left, left - {j} if alive else left), delta * p * r)
        assert np.isclose(got, np.linalg.solve(leave, hit)[at[True, frozenset()]], rtol=1e-9)


@pytest.mark.parametrize("name", ["couple_theirs_known_2_notify_poor@het_women", "group_two_open_tests_notify_usual@het_men", "group_two_open_one_tests_notify_usual@msm"])
def test_what_people_brought_and_still_have(run, name):
    """The headline's part from before today: whether something at a named person's sites reaches you, each site's infection by its own reach, given that you are uninfected and that nobody had outside partners. With
    every site a state; and with too many sites for that, each person one state, found with the average over their sites."""
    few, k, d = run.variant(most_sites=2), "chlamydia", 3
    spec, rates = sim.extract(run, run._scenario(name), k, d), few.group_rates(name, k)
    assert sum(map(len, spec["sites"])) > 2
    by_site = group_of(spec)
    lasts = lambda chances: 1 - math.prod(1 - x for x in chances)
    tell = dict(spec["tell"], finds=rates.finds[:, d])
    by_person = dict(by_site, owner=list(range(rates.n)), passes=rates.eta[..., d].T, clears=(rates.rho - rates.delta)[:, d], found=rates.delta[:, d], start=np.array([lasts(own) for own in spec["start"]]), tell=tell)
    for which, g, reach in ((run, by_site, [seed["reach"][d] for seed in run.parts(name)["seeds"][k]]), (few, by_person, engine.reach_lumped(rates)[1:, d])):
        chain = Curable(dict(g, outside=np.zeros(len(g["owner"]))))
        p, named = until_today(chain)[0], [x for x, i in enumerate(g["owner"]) if i > 0]
        reached = sum(q * lasts(reach[named.index(x)] for x in state) for q, state, mine in zip(p, chain.states, chain.you) if not mine) / p[~chain.you].sum()
        assert np.isclose(which.parts(name)["left_over"][k][d], reached, rtol=1e-6), which is few


@pytest.mark.parametrize("place", ["msm", "het_women", "het_men", "wsw"])
def test_hiv_in_the_scenarios_of_the_file(run, place):
    """The days in which you have it unknowingly, and your risk, with nobody notified too; in a group in which some partnerships begin today, and with a partner of yours whose HIV is known."""
    names = [f"{group}{end}" for group, perfect in (("group_two_open_tests", "_tell"), ("group_open_3hop_tests", "_notify"), ("couple_theirs_known_2", "_notify")) for end in ("", "_notify_poor", "_notify_usual", perfect)]
    names += ["newpartner_has_partner", "newpartner_tested_7", "group_open_2hop", "couple_both_known_2"] + ["status_hiv_suppressed"] * (place != "wsw")
    for name in names:
        name = f"{name}@{place}"
        for d in (2, 7):
            g = group_of(sim.extract(run, run._scenario(name), "hiv", d))
            assert np.isclose(run.risk(name)["days_unaware_hiv"][d], 365 * lived(HIV(g))["days"], rtol=1e-6)
            yours, g["outside"][0], g["start"][0] = g["outside"][0], 0.0, 0.0                   # your own outside partners are counted beside the group
            assert np.isclose(np.log1p(-run.risk(name)["hiv"][d]), np.log1p(-lived(HIV(g))["first"]) - yours, rtol=1e-6), (name, d)


@pytest.mark.parametrize("options", [dict(process="short"), dict(pause=False), dict(pause=True)], ids=["short", "nobody pauses", "you pause"])
def test_treatment_protects_against_nothing(options):
    """15. You have two partners who don't know each other. 2 is treated on day 6 and notifies you; nobody passes it on to 1, whose infection is silent, and with whom you have sex every day. You are treated,
    and have it again at the next encounter, half a day later on average: whether that was on day 6 or, after the delays, on day 11."""
    one_way = [[0.0] * 3, [0.0] * 3, [1.0, 0.0, 0.0]]
    got, se = days_infected(3, [(0, 1), (0, 2)], {2: 6.0}, meet={(0, 1): 365.0, (0, 2): 0.0}, replicates=400, tell=dict(notified=one_way, onward=[[0.0] * 3] * 3), **options)
    assert se < 0.05 and abs(got - 364.5) < 4 * se
