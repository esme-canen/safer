"""Scenario model, the group arithmetic: what a small named group does with the infections its members bring.

A scenario names a group of at most six people: you (member 0), your ongoing partners and theirs. For one
infection and every parameter draw at once, this module takes the group's rates as plain arrays and returns
what reaches you. It knows nothing of the population: `run.py` turns a scenario and the network model's
solved rates into the `GroupRates` and `Seed` below, and the tests use made-up rates.

Four chains, all continuous-time Markov chains over which named people are infected:

    reach chain   One infection (a seed: a named person's site) is put into the group and nothing more
                  arrives. You are not a state: the chain stops (HIT) when anyone infects you, or dies out.
                  `reach` is the chance that it stops at you, `carry` what the established part of the group
                  holds on the day a new partnership opens a way to you, to first order (`held_today`, on
                  `SiteRates`, has that as it is, with every site a state), `path_product` the first-order
                  figure a table could give. A pair gives h / (h + rho) = x / (1 + x), x = hazard x duration.
    replay        The same chain for an infection that lasts (HSV-2, hepatitis B, HPV), run through the
                  group's history: each partnership has an age, and between two ages the set of partnerships
                  is fixed. `replay` gives, for each seed, the chance that you have not been reached by
                  today and the chance that you are within the read-out period; `year_risk` combines seeds
                  and the patterns of who is protected; `backdate` gives what a person carried on entering and
                  `carried` what that makes them carry today.
    chain of diagnoses    For HIV: everyone at once, each clear, infected and unaware of it, or found, through the group's history as in the replay.
                  Someone found stays so, passes nothing on and can't be infected again. `replay_found` is your risk from the group, in the form
                  that `year_risk` takes, and `unaware_share` the time you have it without knowing.
    joint chain   Everyone, you included, with everyone's outside partners on. `site_chain`, on `SiteRates`: a
                  state is the set of infected body sites, 2**S of them, and one call gives your infections per
                  calendar year, the time you are infected, the crowding index and first passage (the chance that you
                  are infected at least once within a year, given that you are uninfected today). The lumped form,
                  on `GroupRates`: a state is the set of infected people, 2**n of them, each with rates averaged
                  over sites. `stationary`, `today` (who is infected today, given that you are not) and
                  `first_passage`. It is wrong for an infection that sits at several sites (gonorrhea above all),
                  and is kept for groups with too many sites and to say what the averaging does. With `SiteRates.start`
                  the group is followed from the day it began, or from today if that is the day; `left_over` and
                  `held_today` give what of that is still there and reaches you.

Conventions, everywhere:

    draws      D is the last axis of every rate. Generators are built as (draws, states, states), in blocks of
               `CHUNK` draws where they are large.
    members    0 is you. A set of members is a bitmask with bit i for member i.
    people     Apart from a live seed, which keeps its site, and from `site_chain`, where every site is kept, an
               infected person is one state, with rates lumped over sites by `site_weights`.
    hazards    eta[i, l] and Seed.h[i] are hazards a year into member i. They are 0 where there is no
               partnership; `age` says which partnerships exist (nan where there is none) and how old each is.
               A partnership of age 0 is new, any other is established.
    notifying  With `tell`, a diagnosis of anyone (rate delta, part of the removal rate rho) clears everyone, whatever `works` says: it is
               the bound in which the day's treatment works for everyone (the share of courses that fail is in delta already). With `notices`
               (`notification.Notices`), people are notified of it: at that moment each of the others is left alone, treated (cleared of
               everything) or tested, and then cleared of what the test finds, with the chances of `notification.patterns`, and of `works`
               where a course of treatment can fail. A notice goes along
               the partnerships in force, through you and through people who have nothing too. What it finds starts no further notice. With
               neither, a diagnosis clears what was diagnosed and nothing else, and `notices` is worked as that and what it changes, so that
               with nobody notified the figures are the same to the last digit. HIV differs: there what a notice finds is a diagnosis like any
               other and starts a notice of its own (`_found_in_turn`).
    protected  One `GroupRates` is one pattern of who is protected (all or nothing). A protected member is taken
               out with `GroupRates.without` for the reach chain and the replay, which then run on a smaller
               chain, and kept, unable to catch or pass anything, with `GroupRates.protected` for the joint chain,
               which reads from the partnerships who is established.

    rounding   A probability is returned within [0, 1] and a count at or above 0: a linear solve or a matrix
               exponential leaves -1e-15 where the answer is 0 (a seed that has no way to you), and a risk built
               on that would be negative.

Nothing here writes into an array it was given, and callers must not write into what it returns.
"""

from __future__ import annotations

import hashlib
import math
from collections import namedtuple
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np
from scipy.fft import dct
from scipy.linalg import expm
from scipy.sparse import coo_array, csr_array
from scipy.special import exprel, pdtrc

from .notification import LEFT, TESTED, TREATED, Notices, patterns

CHUNK = 1000        # draws per block where a generator is held for every draw: (1000, 64, 64) is 33 MB
LONGEST = 10.0      # years of history the replay takes in one matrix exponential (`replay`)

# The joint chain over sites
DENSE = 6           # up to this many sites its equations are solved as matrices, above it by iteration
AT_ONCE = 4         # draws followed through time together above `DENSE` sites (`_series`): as many as stay in fast memory
THREADS = 2         # blocks of draws worked at a time above `DENSE` sites; more did not make it faster
RESIDUAL = 1e-8     # what the iteration may leave of a right side that adds up to 1 (figures then hold to about 1e-6)
READABLE = 1e-4     # and the most it may leave, over what the figures about you are read from: the weight of the states with you uninfected
STEPS = 600         # iterations after which it gives up; the largest committed scenarios take 30 to 75
PULL = 3.0          # a year; any positive number gives the same answer (`_stationary`)
TAIL = 1e-9         # what the series for first passage may leave out
LEFT_OUT = 1e-13    # the same for the series that follows a group through time (`_advance`), out of weights that add up to 1
POINTS = 1 << 15    # how many terms that series may be set up for before the time is cut into shorter pieces
UNSETTLED = 1e-10   # the chance, that an infection has neither reached you nor died out, at which `_ever` stops following it
SWELL = 1e4         # and how large its terms may become before the time is cut into shorter pieces: digits lost to rounding


@dataclass(frozen=True, eq=False)
class Seed:
    """One way an infection enters the group: a named person's site, with that site's own rates while the
    infection it started lasts."""
    member: int
    site: str
    h: np.ndarray          # (n, D) hazard a year from this seed to each member (0 to itself and to non-partners)
    rho: np.ndarray        # (D,) rate at which it ends
    delta: np.ndarray      # (D,) the part of rho that is a diagnosis
    stock: np.ndarray      # (D,) chance that the person carried it on entering
    flow: np.ndarray       # (D,) rate a year at which the person catches it from outside partners
    entered: float         # years ago this person's first partnership began (the replay starts the seed there)
    finds: np.ndarray | None = None     # (D,) with `GroupRates.notices`: the chance that a test taken because of a notice finds it at this site
    works: np.ndarray | None = None     # (D,) the chance that the course of treatment a notice brings about clears this site; None: it always does


@dataclass(frozen=True, eq=False)
class GroupRates:
    """One infection in one group, all draws, one pattern of who is protected."""
    n: int
    tell: bool
    eta: np.ndarray        # (n, n, D) eta[i, l]: hazard a year from an infected l to i, you included in both places
    rho: np.ndarray        # (n, D) removal rate of an infected member, you included
    delta: np.ndarray      # (n, D) the part of rho that is a diagnosis
    age: np.ndarray        # (n, n) years each partnership has existed; nan where there is none
    inflow: np.ndarray     # (n, D) rate a year at which an uninfected member is infected from outside; the joint chain only
    prior: np.ndarray      # (n, D) chance that a joining member carries it today, at any site; 0 for you and established members
    seeds: list            # of Seed
    notices: Notices | None = None      # people notify each other with these chances; `tell` is then False
    finds: np.ndarray | None = None     # (n, D) with `notices`: the chance that a test taken because of a notice finds an infected member's infection
    works: np.ndarray | None = None     # (n, D) the chance that the course of treatment a notice brings about clears an infected member; None: it always does

    def __post_init__(self):
        n, D = self.rho.shape
        shapes = {"eta": (n, n, D), "rho": (n, D), "delta": (n, D), "age": (n, n), "inflow": (n, D), "prior": (n, D)}
        _check_notices(self, n)
        wrong = [f"{name} is {getattr(self, name).shape}, not {shape}" for name, shape in shapes.items() if getattr(self, name).shape != shape]
        wrong += [f"the seed at member {s.member}, {s.site}, has h of shape {s.h.shape}, not {(n, D)}" for s in self.seeds if s.h.shape != (n, D)]
        if n != self.n or wrong:
            raise ValueError(f"GroupRates for {self.n} members: " + "; ".join(wrong or [f"rho has {n} rows"]))

    @property
    def D(self) -> int:
        return self.rho.shape[1]

    def without(self, members) -> "GroupRates":
        """The group with these members removed, and with them anyone no longer joined to you through the
        partnerships that are left. Members keep their order and are renumbered; a seed of someone removed goes.

        For `reach` and `replay`, which is how a protected member is left out of a pattern on a smaller chain. Not
        for `today`, `first_passage` or `carry`: they read who is established from the ages that are left, and a
        member whose only established partnership was with someone removed would be taken as joining, with the
        prior 0 that established members carry. `protected` is the form for those."""
        gone = set(members)
        if 0 in gone:
            raise ValueError("member 0 is you and cannot be removed")
        if self.notices is not None:
            raise ValueError("without: notices go through people who can't have the infection too; use `protected`")
        keep = sorted(_joined(~np.isnan(self.age), 0, gone))
        number = {old: new for new, old in enumerate(keep)}
        return GroupRates(n=len(keep), tell=self.tell, eta=self.eta[np.ix_(keep, keep)], rho=self.rho[keep], delta=self.delta[keep],
                          age=self.age[np.ix_(keep, keep)], inflow=self.inflow[keep], prior=self.prior[keep],
                          seeds=[replace(s, member=number[s.member], h=s.h[keep]) for s in self.seeds if s.member in number])

    def protected(self, members) -> "GroupRates":
        """The group with these members protected, all or nothing: still in it, with every partnership and its age,
        but they neither catch the infection nor pass it on (no hazard into or out of them, no inflow, no prior,
        no seed). The process is the one `without` gives, and `reach` and `replay` give the same for the seeds
        that both keep. Everyone keeps their number, and who is established stays as described, you included, so
        this is the form for the joint chain (`today`, `first_passage`, `stationary`)."""
        idle = sorted(set(members))
        if 0 in idle:
            raise ValueError("member 0 is you: your own protection is not a pattern of the group")
        eta, inflow, prior = self.eta.copy(), self.inflow.copy(), self.prior.copy()
        eta[idle], eta[:, idle], inflow[idle], prior[idle] = 0.0, 0.0, 0.0, 0.0
        seeds = []
        for s in self.seeds:
            if s.member not in idle:
                h = s.h.copy()
                h[idle] = 0.0
                seeds.append(replace(s, h=h))
        return replace(self, eta=eta, inflow=inflow, prior=prior, seeds=seeds)


# ------------------------------------------------------------------------------------------------------------------
# Shared pieces
# ------------------------------------------------------------------------------------------------------------------

def _check_notices(rates, n) -> None:
    """Raises unless `rates` (of either kind) of n people has both `notices` and `finds`, of the right shapes and without `tell`, or neither.
    `works`, the chance that the course of treatment a notice brings about clears the site or person, is optional: None is treatment that always works.
    It is one course a person, so every site of theirs carries the same value and the course clears all it covers or none of it."""
    notices, finds = rates.notices, rates.finds
    S, D = rates.rho.shape
    if rates.works is not None and rates.works.shape != (S, D):
        raise ValueError(f"{type(rates).__name__}: `works` is {rates.works.shape}, not {(S, D)}")
    if notices is None and finds is None:
        return
    if notices is None or finds is None or rates.tell:
        raise ValueError(f"{type(rates).__name__}: `notices` and `finds` go together, and not with `tell`")
    if finds.shape != (S, D) or notices.at_once.shape != (D,) or any(x.shape != (n, n, D) for x in (notices.notified, notices.onward, notices.care)):
        raise ValueError(f"{type(rates).__name__} for {n} people: `finds` or an array of `notices` has the wrong shape")


def _notices_of(notices, people=slice(None), draws=slice(None)) -> Notices | None:
    """The chances among these people, renumbered in this order, in these draws."""
    if notices is None:
        return None
    of = lambda x: x[people][:, people][..., draws]
    return Notices(of(notices.notified), of(notices.onward), of(notices.care), notices.at_once[draws])


def _cleared(notices, finds, in_force, works=None) -> dict:
    """{i: {set: (D,) chance}}: with every person one state, the chance that the notice of a diagnosis of member i clears, of the others, those in
    the set (a bitmask) who are infected, and nobody else. The empty set is left out, and nobody is in it for whom nothing can come of the notice.
    `finds` (n, D): the chance that a test finds each person's infection. `works` (n, D) or None: the chance that the course of treatment that
    follows clears them, which is where treatment failure enters a notice (`ScenarioRun._with_failure`); None is treatment that always works.
    Empty without `notices`."""
    out = {}
    for i in range(len(in_force)) if notices is not None else ():
        out[i] = {}
        for pattern, chance in patterns(notices, i, in_force).items():
            cases = [(0, chance)]
            for j, what in enumerate(pattern):
                # treated at every site, or tested and then treated for what was found; either way the treatment may not work
                if what in (TREATED, TESTED):
                    c = (1.0 if works is None else works[j]) * (1.0 if what == TREATED else finds[j])
                    cases = [case for those, p in cases for case in ((those, p * (1 - c)), (those | 1 << j, p * c))]
            for those, p in cases:
                if those:
                    out[i][those] = out[i].get(those, 0.0) + p
    return out


def _joined(linked, i, gone=()) -> set:
    """The members joined to member i, i included, through the partnerships in `linked` ((n, n) bool) without
    passing through anyone in `gone`."""
    found, frontier = {i}, [i]
    while frontier:
        at = frontier.pop()
        for l in range(len(linked)):
            if linked[at, l] and l not in gone and l not in found:
                found.add(l)
                frontier.append(l)
    return found


def _blocks(D, chunk=CHUNK):
    """Slices of at most `chunk` draws that cover D."""
    return [slice(a, min(a + chunk, D)) for a in range(0, D, chunk)]


def _pressure(eta) -> np.ndarray:
    """(2**n, n, D): the hazard into each member from a set of infected members, sum over l in the set of eta[i, l]."""
    n, D = eta.shape[0], eta.shape[2]
    out = np.zeros((1 << n, n, D))
    for m in range(1, 1 << n):
        out[m] = out[m & (m - 1)] + eta[:, (m & -m).bit_length() - 1]
    return out


# One block of the reach chain for every draw. Q: (D, N, N) generator among the block's states, with the whole
# rate of leaving on the diagonal; hit, ext: (D, N) rates into HIT (someone infects you) and into "nobody infected";
# down: (D, N, No) rates from a seed block into the ordinary block (None for the ordinary block itself).
_Block = namedtuple("_Block", "Q hit ext down")


def _block(press, rho, delta, tell, seed=None, cleared=None) -> _Block:
    """The ordinary block of the reach chain (states: the non-empty sets of infected members other than you, the
    set with bitmask m at position (m >> 1) - 1), or with `seed = (member j, h (n, D), rho (D,), delta (D,))` that
    seed's block (states: the seed alive and a set of infected members without you and j, in increasing bitmask
    order, so "the seed alone" is state 0). `press` is `_pressure` of the hazards in force, `cleared` `_cleared` of the partnerships in force."""
    n, D = rho.shape
    n_ordinary = (1 << (n - 1)) - 1
    states = list(range(2, 1 << n, 2)) if seed is None else [m for m in range(0, 1 << n, 2) if not m & (1 << seed[0])]
    at = {m: a for a, m in enumerate(states)}
    N = len(states)
    Q, hit, ext = np.zeros((D, N, N)), np.zeros((D, N)), np.zeros((D, N))
    down = None if seed is None else np.zeros((D, N, n_ordinary))
    unfound = rho - delta if tell else rho                  # (n, D) rate at which a member's infection ends and nobody else is treated
    alive = 0 if seed is None else 1 << seed[0]

    def into(a, left):
        """The rate from state a to the one in which `left` are infected, the seed's person among them if the seed is alive."""
        if not left:
            return ext[:, a]
        return down[:, a, (left >> 1) - 1] if alive and not left & alive else Q[:, a, at[left ^ alive]]

    for a, m in enumerate(states):
        force = press[m] if seed is None else press[m] + seed[1]
        hit[:, a] = force[0]
        for i in range(1, n):
            bit = 1 << i
            if seed is not None and i == seed[0]:
                continue                                    # the seed's person is infected already, at the seed's site
            if not m & bit:
                Q[:, a, at[m | bit]] = force[i]
            elif (m ^ bit) in at:
                Q[:, a, at[m ^ bit]] = unfound[i]
            else:
                ext[:, a] += unfound[i]
        if seed is not None and m:
            down[:, a, (m >> 1) - 1] = seed[2] - seed[3] if tell else seed[2]
        elif seed is not None:
            ext[:, a] += seed[2] - seed[3] if tell else seed[2]
        if tell:                                            # a diagnosis clears everyone, a live seed too
            ext[:, a] += sum(delta[i] for i in range(1, n) if m >> i & 1) + (seed[3] if seed is not None else 0.0)
        for i, sent in (cleared or {}).items():             # of the diagnoses above, those whose notice clears someone else as well
            if (m | alive) >> i & 1:
                others = (m | alive) ^ 1 << i
                for those, chance in sent.items():
                    if others & those:
                        moved = chance * (seed[3] if alive == 1 << i else delta[i])
                        for left, rate in ((others, -moved), (others & ~those, moved)):
                            x = into(a, left)
                            x += rate
    Q[:, np.arange(N), np.arange(N)] = -(Q.sum(2) + hit + ext + (0.0 if down is None else down.sum(2)))
    return _Block(Q, hit, ext, down)


def _solve(A, b) -> np.ndarray:
    """A x = b for every draw: A (D, N, N), b (D, N), x (D, N)."""
    return np.linalg.solve(A, b[..., None])[..., 0]


def _seed_finds(rates, seed) -> np.ndarray | None:
    """`rates.finds` while the seed is alive: its person has the infection at the seed's site, and a test finds it there or not."""
    return None if rates.notices is None else np.concatenate([rates.finds[:seed.member], seed.finds[None], rates.finds[seed.member + 1:]])


def _seed_works(rates, seed) -> np.ndarray | None:
    """`rates.works` with the seed's own site in its person's row, as `_seed_finds` does for `finds`."""
    if rates.notices is None or rates.works is None or seed.works is None:
        return None
    return np.concatenate([rates.works[:seed.member], seed.works[None], rates.works[seed.member + 1:]])


def _absorbed(rates, on, seed=None, below=None):
    """The chance of reaching you from every state of one block of the reach chain with the partnerships `on` ((n, n) bool) in force: the
    block and x (D, N). The ordinary block when `seed` is None; a seed's block needs `below`, the ordinary block's x."""
    press = _pressure(rates.eta * on[:, :, None])
    if seed is None:
        block = _block(press, rates.rho, rates.delta, rates.tell, cleared=_cleared(rates.notices, rates.finds, on, rates.works))
        return block, _solve(-block.Q, block.hit)
    block = _block(press, rates.rho, rates.delta, rates.tell, (seed.member, seed.h * on[:, seed.member, None], seed.rho, seed.delta),
                   _cleared(rates.notices, _seed_finds(rates, seed), on, _seed_works(rates, seed)))
    return block, _solve(-block.Q, block.hit + (block.down @ below[..., None])[..., 0])


# ------------------------------------------------------------------------------------------------------------------
# The reach chain
# ------------------------------------------------------------------------------------------------------------------

def reach(rates: GroupRates) -> np.ndarray:
    """(S, D): for each seed, the chance that one infection at that person's site reaches you through the group
    before the outbreak it starts dies out, with nothing more arriving from outside. The seed's own first step is
    by site (its `h`, `rho`, `delta`); whoever it infects is one state per person, and the seed's person can be
    infected again as such once the seed has ended."""
    if not rates.seeds:
        return np.zeros((0, rates.D))
    partners = ~np.isnan(rates.age)
    _, below = _absorbed(rates, partners)
    return np.clip(np.stack([_absorbed(rates, partners, seed, below)[1][:, 0] for seed in rates.seeds]), 0.0, 1.0)


def reach_lumped(rates: GroupRates) -> np.ndarray:
    """(n, D): the reach of an infection in member j taken as one state, with j's lumped rates in place of a
    seed's (row 0, you, is 0). For a person with one compartment it is `reach` of that person's seed; the
    difference otherwise is what lumping does to the joint chain's figures."""
    out = np.zeros((rates.n, rates.D))
    if rates.n > 1:
        _, below = _absorbed(rates, ~np.isnan(rates.age))
        for j in range(1, rates.n):
            out[j] = below[:, (1 << (j - 1)) - 1]                 # the ordinary state "only j infected"
    return np.clip(out, 0.0, 1.0)


def carry(rates: GroupRates, since_joining: bool = False) -> np.ndarray:
    """(S, D): for each seed of a person with an established partnership, what one unit of that seed's inflow has
    left in the established part of the group on the day the new partnerships begin, counted by the reach that
    only the new partnerships open:

        sum over states of  (expected time the chain WITHOUT the new partnerships spends there, started from the seed)
                            x (reach from there with the new partnerships - reach from there without them)

    The time is all the time there is: the inflow is taken to have run for ever. With `since_joining` it runs from the day the
    seed's person joined, through the group's history, each partnership in force from its own day. What the person
    carried on that day is then nobody's flow, and is counted apart (`left_over`).

    To first order in the inflows, and with one state a person after the seed's first step. For gonorrhea in an old couple of several sites each that is much too
    little: by a factor of about two. `held_today` has the established part as it is, site by site, and is what a group followed from its first day is
    read with; this is for a group taken to have lasted for ever, and for an established part of too many sites. With `tell` or `notices` it is signed: a new partner who is diagnosed quickly gets the
    group treated, and where you are in the established part the figure can be negative, even below minus the seed's
    reach. That is not the size of what notification does: the term taken off assumes that the established part goes
    on as it was. Without either, a partnership more can only add reach, and it is at or above 0. It is 0 where no
    partnership is new, and for a seed of someone all of whose partnerships are new (they were not in the group
    before the day)."""
    out = np.zeros((len(rates.seeds), rates.D))
    old, partners = rates.age > 0, ~np.isnan(rates.age)
    if not out.size or not (rates.age == 0).any() or not old.any():
        return out
    _, below = _absorbed(rates, partners)
    ordinary, below_old = _absorbed(rates, old)
    for s, seed in enumerate(rates.seeds):
        if not old[seed.member].any():
            continue
        _, x = _absorbed(rates, partners, seed, below)
        block, x_old = _absorbed(rates, old, seed, below_old)
        start = np.zeros(x.shape)
        start[:, 0] = 1.0
        if since_joining:
            time_seed, time_ordinary = _time_since_joining(rates, seed)
        else:
            time_seed = _solve(-block.Q.swapaxes(1, 2), start)                                         # (D, Ns) years in each state of the seed's block
            time_ordinary = _solve(-ordinary.Q.swapaxes(1, 2), (time_seed[:, None, :] @ block.down)[:, 0])   # (D, No) and of the ordinary block
        out[s] = (time_seed * (x - x_old)).sum(1) + (time_ordinary * (below - below_old)).sum(1)
    return out if rates.tell or rates.notices is not None else np.maximum(out, 0.0)


def _time_since_joining(rates: GroupRates, seed: Seed) -> tuple:
    """((D, Ns), (D, No)): the expected time until today that an infection of `seed` has spent in each state of its own block and of
    the ordinary one, per unit of inflow a year since its person joined, without having reached you."""
    n_seed, D = 1 << (rates.n - 2), rates.D
    w = np.zeros((D, n_seed + (1 << (rates.n - 1)) - 1))
    for began, lasts in _stretches(rates, seed):
        for sl in _blocks(D):
            E = expm(_with_source(rates, seed, rates.age >= began, sl) * lasts)
            w[sl] = (w[sl][:, None, :] @ E[:, :w.shape[1], :w.shape[1]])[:, 0] + E[:, -1, :w.shape[1]]
    w = np.maximum(w, 0.0)
    return w[:, :n_seed], w[:, n_seed:]


def _stretches(rates: GroupRates, seed: Seed) -> list:
    """[(began this many years ago, lasts so many years)] from the day the seed's person joined to today. Between two of these
    days the set of partnerships is fixed; a stretch longer than `LONGEST` is cut into equal pieces."""
    starts = {float(a) for a in rates.age[rates.age > 0] if a < seed.entered} | ({float(seed.entered)} if seed.entered > 0 else set())
    starts = sorted(starts, reverse=True)
    stretches = []
    for a, b in zip(starts, starts[1:] + [0.0]):
        pieces = int(np.ceil((a - b) / LONGEST))
        stretches += [(a - piece * (a - b) / pieces, (a - b) / pieces) for piece in range(pieces)]
    return stretches


def _with_source(rates: GroupRates, seed: Seed, on, sl) -> np.ndarray:
    """(draws of `sl`, N + 1, N + 1): the reach chain of one seed with the partnerships `on` in force ((n, n) bool), as one generator over
    the seed's block, the ordinary block, HIT and "nobody infected", N states. One more state is a source that feeds "the
    seed alone" at rate 1 and never empties: its row of the exponential is the integral of expm(Q u) from the start
    state, which is what a steady flow adds."""
    j, c = seed.member, sl.stop - sl.start
    n_seed = 1 << (rates.n - 2)
    N = n_seed + (1 << (rates.n - 1)) - 1 + 2
    HIT = N - 2
    press = _pressure((rates.eta * on[:, :, None])[..., sl])
    cleared, cleared_seed = ({i: {those: p[sl] for those, p in sent.items()} for i, sent in _cleared(rates.notices, finds, on, works).items()}
                             for finds, works in ((rates.finds, rates.works), (_seed_finds(rates, seed), _seed_works(rates, seed))))
    ordinary = _block(press, rates.rho[:, sl], rates.delta[:, sl], rates.tell, cleared=cleared)
    block = _block(press, rates.rho[:, sl], rates.delta[:, sl], rates.tell, (j, (seed.h * on[:, j, None])[:, sl], seed.rho[sl], seed.delta[sl]), cleared_seed)
    G = np.zeros((c, N + 1, N + 1))
    G[:, :n_seed, :n_seed], G[:, :n_seed, n_seed:HIT] = block.Q, block.down
    G[:, :n_seed, HIT], G[:, :n_seed, HIT + 1] = block.hit, block.ext
    G[:, n_seed:HIT, n_seed:HIT] = ordinary.Q
    G[:, n_seed:HIT, HIT], G[:, n_seed:HIT, HIT + 1] = ordinary.hit, ordinary.ext
    G[:, N, 0] = 1.0
    return G


def path_product(rates: GroupRates) -> np.ndarray:
    """(S, D): for each seed, the sum over simple paths from its person to you of the product along the path of
    h / (h + rho), the chance that each person in turn passes it on before their own infection ends; at most 1.
    A pair's reach exactly. On longer paths it leaves out second chances (a relay who clears it and is infected
    again by a source that outlasts them) and ignores notification."""
    partners = ~np.isnan(rates.age)

    def passes(h, rho):
        return np.divide(h, h + rho, out=np.zeros(h.shape), where=h > 0)

    def onward(at, seen):
        if at == 0:
            return 1.0
        return sum((passes(rates.eta[i, at], rates.rho[at]) * onward(i, seen | {i}) for i in range(rates.n) if partners[i, at] and i not in seen),
                   np.zeros(rates.D))

    out = np.zeros((len(rates.seeds), rates.D))
    for s, seed in enumerate(rates.seeds):
        j = seed.member
        out[s] = sum((passes(seed.h[i], seed.rho) * onward(i, {j, i}) for i in range(rates.n) if partners[i, j]), np.zeros(rates.D))
    return np.minimum(out, 1.0)


def site_weights(e, dur=None) -> np.ndarray:
    """(X, D): where an infection caught inside the group sits at a random moment of it. `e` (X, D): how readily
    each of the person's sites is infected in one encounter. With `dur` (X, D), years an infection lasts at each
    site, the weights are proportional to e x dur (where it enters times how long it stays), which makes the
    lumped removal rate sum(q / dur) the reciprocal of the mean duration; with `dur=None` (a lasting infection,
    removed at one rate everywhere) proportional to e. Uniform in a draw where nothing can enter. A single
    compartment gets weight 1 and `dur` is not read: it may be nan there. With several sites `dur` is read only
    where the site can be infected, and a nan there is an error: the weights would have no meaning."""
    e = np.asarray(e, dtype=float)
    if e.shape[0] == 1:
        return np.ones(e.shape)
    w = e if dur is None else np.where(e > 0, e * dur, 0.0)
    total = w.sum(0)
    if np.isnan(total).any():
        raise ValueError("site_weights: nan at a site that can be infected (its entry, or the years an infection lasts there)")
    return np.where(total > 0, w / np.where(total > 0, total, 1.0), 1.0 / e.shape[0])


# ------------------------------------------------------------------------------------------------------------------
# Lasting infections: the replay
# ------------------------------------------------------------------------------------------------------------------

def replay(rates: GroupRates, years: float = 1.0, chunk: int = CHUNK) -> dict:
    """The reach chain run through the group's history, for an infection that lasts. Each seed starts
    `seed.entered` years ago; from then to today only the partnerships that existed carry a hazard (those with
    `age` at least the years before today at which a stretch of history begins), and for `years` after today all
    of them do. Each value is (S, D):

        logV0   log of the chance that you have not been reached by today, if the seed was there when its person entered
        K       the chance that you are reached within `years` from today, given that and that you have not been so far
        A0      expected reaches by today per unit of the person's inflow a year since entering
        A1      the same by `years` from today

    `rates.tell`, `rates.notices` and the deltas are not read: HIV, which people notify each other of, has a chain of its own (`replay_found`). The surviving share is read
    from the states that survive and renormalised at the end of every stretch, never formed as one minus the
    reached share, so a risk given "not reached so far" keeps its digits when almost nobody is unreached. That holds
    only while the exponential of a stretch is itself accurate to a share of each entry. Over some decades (from 30
    years in made-up pairs) it is accurate to about 1e-16 of the total only, and a surviving share near that is lost
    or comes out negative. So a stretch longer than `LONGEST` is worked in equal pieces. Where nothing survives a
    single piece in double precision (a hazard beyond about 70 a year over ten years), FloatingPointError."""
    rates = replace(rates, tell=False, notices=None, finds=None)
    S, D, n = len(rates.seeds), rates.D, rates.n
    out = {name: np.zeros((S, D)) for name in ("logV0", "K", "A0", "A1")}
    n_ordinary = (1 << (n - 1)) - 1
    for s, seed in enumerate(rates.seeds):
        N = (1 << (n - 2)) + n_ordinary + 2                 # the seed's block, the ordinary block, HIT, nobody infected
        HIT = N - 2
        # History is cut where the seed's person entered and wherever a partnership began after that; then the read-out.
        stretches = [*_stretches(rates, seed), (0.0, years)]
        for sl in _blocks(D, chunk):
            c = sl.stop - sl.start
            v = np.zeros((c, N))                            # stock: the chain's state given the seed was there on entering and you are unreached
            v[:, 0] = 1.0
            w = np.zeros((c, N))                            # flow: expected time in each state per unit of inflow since entering; HIT counts reaches
            for began, lasts in stretches:
                G = _with_source(rates, seed, rates.age >= began, sl)
                E = expm(G * lasts)
                v = (v[:, None, :] @ E[:, :N, :N])[:, 0]
                w = (w[:, None, :] @ E[:, :N, :N])[:, 0] + E[:, N, :N]
                if began > 0:
                    v[:, HIT] = 0.0                         # the reached share is dropped, not subtracted: what is left keeps its digits
                    unreached = v.sum(1)
                    if not np.all(unreached >= np.finfo(float).tiny):
                        raise FloatingPointError(f"replay: in some draw nothing is left unreached after {lasts:g} years of the seed at member {seed.member}, "
                                                 f"site {seed.site!r} (hazard x years beyond about 700 in one piece of the history)")
                    v /= unreached[:, None]
                    out["logV0"][s, sl] += np.minimum(np.log(unreached), 0.0)
                    out["A0"][s, sl] = np.maximum(w[:, HIT], 0.0)
            out["K"][s, sl], out["A1"][s, sl] = np.clip(v[:, HIT], 0.0, 1.0), np.maximum(w[:, HIT], out["A0"][s, sl])
    return out


def backdate(p, f, rho, a) -> dict:
    """What a person carried on entering, `a` years ago, such that the stock alone (dP/dt = f - rho P, the
    first-order dynamics of the replay) arrives at today's figure `p` today. `f`: the person's inflow a year;
    `rho`: the removal rate (0 where the infection never ends). All broadcast to (D,).

        entry    clip(p - (f - rho p) x grow, 0, p),  grow = a, or expm1(rho a) / rho with removal. Floored at 0
                 (the inflow alone gives more than p: the person entered clean) and never raised above p
                 (running a decaying stock backwards is ill-conditioned).
        carried  what those dynamics make the person carry today from `entry` (`carried`): p where neither limit
                 binds, above p where the floor does, below it where the cap does."""
    p, f, rho = np.broadcast_arrays(np.asarray(p, dtype=float), np.asarray(f, dtype=float), np.asarray(rho, dtype=float))
    ends = rho > 0
    grow = np.where(ends, np.expm1(np.minimum(rho * a, 700.0)) / np.where(ends, rho, 1.0), a)
    entry = np.clip(p - (f - rho * p) * grow, 0.0, p)
    return {"entry": entry, "carried": carried(entry, f, rho, a)}


def carried(entry, f, rho, a) -> np.ndarray:
    """(D,): what a person who carried `entry` on entering, `a` years ago, carries today under the first-order dynamics
    of the replay (dP/dt = f - rho P): what is left of the entry stock and what came in since. A sum of first-order
    terms, so with a large inflow it can pass 1."""
    entry, f, rho = np.broadcast_arrays(np.asarray(entry, dtype=float), np.asarray(f, dtype=float), np.asarray(rho, dtype=float))
    ends = rho > 0
    return np.where(ends, entry * np.exp(-rho * a) - f * np.expm1(-rho * a) / np.where(ends, rho, 1.0), entry + f * a)


def year_risk(patterns, weights) -> dict:
    """Your risk of a lasting infection over the read-out period, given that the group has not reached you so
    far, combined over seeds and over the patterns of who is protected (or which alternative a person on
    treatment is). `patterns`: one dict for each pattern, with `replay`'s four tables for that pattern's group and
    its seeds' `stock` and `flow`, each (S, D); S may be 0 (nobody is left: you are never reached). `weights`:
    (Z, D), the chance of each pattern before anything is known. Each value is (D,):

        first   -log( sum_z w_z U_z(1) / sum_z w_z U_z(0) ), the cumulative hazard of being reached in the period
        intro   expected first acquisitions per introduction, same conditioning
        U0      sum_z w_z U_z(0), the chance of not having been reached so far

    with U_z(0) = prod_s (1 - p_s + p_s V0_s) exp(-sum_s flow_s A0_s) and U_z(1) the same with V0 (1 - K) and A1.
    A pattern counts by w_z U_z(0): a group that has not reached you in ten years is more likely one in which the
    relay is protected. Everything is formed from the surviving shares and K themselves (for p == 1 the stock
    term is K: V0 cancels), so nothing is lost when almost nobody is unreached."""
    weights = np.asarray(weights, dtype=float)
    log_u0, hazard, count = [], [], []
    for z in patterns:
        p, v0 = z["stock"], np.exp(z["logV0"])
        with np.errstate(divide="ignore", invalid="ignore"):
            sure = p == 1
            log_stock = np.where(sure, z["logV0"], np.log1p(p * np.expm1(z["logV0"])))
            reached = np.where(sure, z["K"], p * v0 * z["K"] / (1 - p + p * v0))         # per stock seed: reached in the period, given not so far
            during = z["flow"] * (z["A1"] - z["A0"])
            log_u0.append((log_stock - z["flow"] * z["A0"]).sum(0))
            hazard.append((-np.log1p(-reached) + during).sum(0))
        count.append((reached + during).sum(0))
    log_u0, hazard, count = np.array(log_u0), np.array(hazard), np.array(count)
    top = np.where(weights > 0, log_u0, -np.inf).max(0)                                   # the largest among patterns that can occur
    post = np.where(weights > 0, weights * np.exp(np.minimum(log_u0 - top, 0.0)), 0.0)
    norm = post.sum(0)
    post = post / norm                                                                    # each pattern's chance given not reached so far
    risk, escape = (post * -np.expm1(-hazard)).sum(0), (post * np.exp(-hazard)).sum(0)
    with np.errstate(divide="ignore"):
        first = np.where(risk < 0.5, -np.log1p(-risk), -np.log(escape))                   # whichever of the two keeps its digits
    return {"first": first, "intro": (post * count).sum(0), "U0": norm * np.exp(top)}


# ------------------------------------------------------------------------------------------------------------------
# An infection that stays and is found: HIV, with being diagnosed a state of its own
# ------------------------------------------------------------------------------------------------------------------

CLEAR, UNAWARE, FOUND = 0, 1, 2         # a person in the chain of diagnoses. A state of the group is a number with a digit in base 3 for each of them, yours the lowest


def unaware_share(rates: GroupRates, start, notices: Notices | None = None, years: float = 1.0, aware=None) -> np.ndarray:
    """(D,): the share of the coming `years` in which you have it and don't know, in the chain of diagnoses:

        clear      infected at rate inflow[i] + the sum of eta[i, l] over the l who are unaware
        unaware    found at rate rho[i], the whole of it: there is no other way for this infection to end. With `notices`, everyone who is notified,
                   goes to be tested and is unaware is found at the same moment, and is diagnosed like the first: a notice of their own goes round, at
                   that moment too (`_found_in_turn`)
        found      for good. They infect nobody and can't be infected again

    `start` (n, D): the chance that each person, you too, carried it unaware on the day of their first partnership; `aware` (n, D): the chance that
    they had been found before that day (None: nobody had). Everyone else was clear. The group is followed from the day it began: a person's outside partners, and their tests, count from the day they join, and the infection and the
    notices pass along a partnership from the day it begins. You are not taken to be uninfected today.

    Someone whose `rho` is 0 is known to have it, and no notice finds them. `rates.tell`, `rates.notices`, the deltas and the seeds are not read."""
    return np.clip(_until_found(rates, start, notices, years, aware, alone=False)["unaware"], 0.0, 1.0)


def replay_found(rates: GroupRates, start, notices: Notices | None = None, years: float = 1.0, aware=None) -> dict:
    """The same chain for the group's part of your risk, given that it has not reached you so far: you start clear, your own outside partners
    are left out, and it stops when someone infects you. In the form of `replay`'s tables, for `year_risk`, with one row for the whole group, each (1, D):

        logV0   log of the chance that you have not been reached by today
        K       the chance that you are reached within `years` from today, given that
        stock, flow, A0, A1     1 and three zeros: what people carried on joining and what they caught since are both in the chain

    You can be notified and pass it on here too, but nothing is found in you, so in a couple the figures are the same with any `notices`, to the last digit."""
    not_you = lambda x: np.concatenate([np.zeros((1, rates.D)), x[1:]])
    out = _until_found(replace(rates, inflow=not_you(rates.inflow)), not_you(start), notices, years, None if aware is None else not_you(aware), alone=True)
    nothing = np.zeros((1, rates.D))
    return dict(logV0=out["logV0"][None], K=np.clip(out["K"], 0.0, 1.0)[None], stock=nothing + 1, flow=nothing, A0=nothing, A1=nothing)


def _until_found(rates, start, notices, years, aware, alone) -> dict:
    """The chain of `unaware_share` and, with `alone`, of `replay_found`: `unaware`, `logV0` and `K`, each (D,). Every term is positive, so the chance that you
    are unreached keeps its digits however small it is."""
    n, D = rates.n, rates.D
    aware = np.zeros((n, D)) if aware is None else aware
    yours = np.arange(3 ** n) % 3
    out = {name: np.zeros(D) for name in ("unaware", "logV0", "K")}
    days = sorted({float(a) for a in rates.age[rates.age > 0]}, reverse=True)
    for sl in _blocks(D):
        v = np.ones((1, sl.stop - sl.start))
        for i in range(n):
            v = np.concatenate([v * (1 - start[i, sl] - aware[i, sl]), v * start[i, sl], v * aware[i, sl]])
        for began, lasts in [*zip(days, (a - b for a, b in zip(days, days[1:] + [0.0]))), (0.0, years)]:
            move, fast = _finding(rates, rates.age >= began, began == 0, notices, sl, alone)
            pieces = max(1, math.ceil(fast * lasts / 50.0))
            for _ in range(pieces):
                v, spent = _moved(move, fast, v, lasts / pieces)
                if began == 0:
                    out["unaware"][sl] += spent[yours == UNAWARE].sum(0) / years
                elif alone:
                    v[yours == UNAWARE] = 0.0               # dropped, as in `replay`: what is left keeps its digits
                    unreached = v.sum(0)
                    out["logV0"][sl] += np.minimum(np.log(unreached), 0.0)
                    v /= unreached
        out["K"][sl] = v[yours == UNAWARE].sum(0)
    return out


def _found_in_turn(sent, telling, unaware, worked) -> dict:
    """{set: (D,) chance}: whom of the people `unaware` the notices of everyone in `telling` find between them, those of the people found on the way
    included (sets are bitmasks; the empty one is left out). `sent[i]` (`_cleared`): whom the notice of i alone finds. Each notice is about
    another person, so whether people hear it and go is a new chance each time, and the order in which the notices are taken makes no difference.
    `worked`: a dict for what has been worked out."""
    if not telling or not unaware:
        return {}
    if (telling, unaware) not in worked:
        i, first, out = telling.bit_length() - 1, {}, {}
        for those, p in sent.get(i, {}).items():
            if those & unaware:
                first[those & unaware] = first.get(those & unaware, 0.0) + p
        for new, p in {0: 1 - sum(first.values()), **first}.items():
            later = _found_in_turn(sent, telling ^ 1 << i | new, unaware & ~new, worked)
            for more, q in {0: 1 - sum(later.values()), **later}.items():
                if new | more:
                    out[new | more] = out.get(new | more, 0.0) + p * q
        worked[telling, unaware] = out
    return worked[telling, unaware]


def _finding(rates, on, everyone, notices, sl, alone) -> tuple:
    """(one step of the chain of diagnoses for the draws `sl`, a sparse matrix over (state, draw); how many such steps a year there are) with the partnerships
    `on` in force. `everyone`: all are in the group; otherwise those with a partnership in force. `alone`: nothing happens once you are infected."""
    n, c, number = rates.n, sl.stop - sl.start, 3 ** np.arange(rates.n)
    eta, inflow, rho = rates.eta[..., sl] * on[:, :, None], rates.inflow[:, sl], rates.rho[:, sl]
    sent, worked = _cleared(_notices_of(notices, draws=sl), np.where(rho > 0, 1.0, 0.0), on), {}
    moves = {}                                              # {(from, to): (draws,) rate}
    for state in range(3 ** n):
        who = state // number % 3
        ill = [i for i in range(n) if who[i] == UNAWARE]
        if alone and who[0] != CLEAR:
            continue
        for i in range(n):
            if who[i] == FOUND or not (everyone or on[i].any()):
                continue
            if who[i] == CLEAR:
                moves[state, state + number[i]] = inflow[i] + sum(eta[i, l] for l in ill)
                continue
            by_itself = state + number[i]
            moves[state, by_itself] = rho[i]
            for those, chance in _found_in_turn(sent, 1 << i, sum(1 << j for j in ill if j != i), worked).items():
                moves[state, by_itself] = moves[state, by_itself] - rho[i] * chance         # others are found with them
                together = state, by_itself + sum(number[j] for j in ill if those >> j & 1)
                moves[together] = moves.get(together, 0.0) + rho[i] * chance                # whichever of them was diagnosed first
    rate = np.maximum(np.array(list(moves.values())).reshape(-1, c), 0.0)           # -1e-17 where a notice is certain to find someone
    source, target = np.array(list(moves), int).reshape(-1, 2).T
    leaving = np.zeros((3 ** n, c))
    np.add.at(leaving, source, rate)
    fast = float(leaving.max()) or 1.0
    draw, states = np.arange(c), np.arange(3 ** n)
    place = lambda state: (state[:, None] * c + draw).ravel()
    entries = np.concatenate([rate.ravel() / fast, 1 - leaving.ravel() / fast])
    return csr_array((entries, (np.concatenate([place(target), place(states)]), np.concatenate([place(source), place(states)]))), shape=(3 ** n * c,) * 2), fast


def _moved(move, fast, v, span) -> tuple:
    """(the chances of the states `span` years after they were `v`, the years spent in each until then), both as `v`: the chain takes a Poisson number of
    the steps `move`, `fast` of them a year."""
    mean, m, term = fast * span, 0, v.ravel()
    weight = math.exp(-mean)
    now, spent = weight * term, pdtrc(0, mean) * term
    while pdtrc(m, mean) > LEFT_OUT * 1e-3:
        m += 1
        term = move @ term
        weight *= mean / m
        now += weight * term
        spent += pdtrc(m, mean) * term
    return now.reshape(v.shape), spent.reshape(v.shape) / fast


# ------------------------------------------------------------------------------------------------------------------
# The joint chain
# ------------------------------------------------------------------------------------------------------------------

def _joint(press, rho, delta, inflow, tell, cleared) -> np.ndarray:
    """(D, 2**n, 2**n) generator of the joint chain: state m is the set of infected members (bit i for member i,
    so you are bit 0), everyone's outside partners on. `cleared`: `_cleared`."""
    n, D = rho.shape
    M = 1 << n
    Q = np.zeros((D, M, M))
    for m in range(M):
        for i in range(n):
            bit = 1 << i
            if not m & bit:
                Q[:, m, m | bit] = inflow[i] + press[m, i]
            elif tell:
                Q[:, m, m ^ bit] += rho[i] - delta[i]
                Q[:, m, 0] += delta[i]                      # a diagnosis of anyone treats everyone, you too
            else:
                Q[:, m, m ^ bit] = rho[i]
        for i, sent in cleared.items():
            for those, chance in sent.items() if m >> i & 1 else ():
                others = m ^ 1 << i
                if others & those:                          # the notice of i's diagnosis clears someone else as well
                    Q[:, m, others] -= delta[i] * chance
                    Q[:, m, others & ~those] += delta[i] * chance
    Q[:, np.arange(M), np.arange(M)] = -Q.sum(2)
    return Q


def _generator(rates, people, on, sl, inflow=None) -> np.ndarray:
    """`_joint` of these people, with the partnerships `on` ((n, n) bool, of everyone) in force, for the draws `sl`."""
    within, inflow = np.ix_(people, people), rates.inflow if inflow is None else inflow
    notices, finds = _notices_of(rates.notices, people, sl), None if rates.notices is None else rates.finds[people][:, sl]
    return _joint(_pressure((rates.eta * on[:, :, None])[within][..., sl]), rates.rho[people][:, sl], rates.delta[people][:, sl], inflow[people][:, sl], rates.tell,
                  _cleared(notices, finds, on[within]))


def _pi(rates, people, on) -> np.ndarray:
    """(2**n, D) stationary distribution of the joint chain of these n people with the partnerships `on` in force: pi Q = 0 with one balance
    equation replaced by sum(pi) = 1."""
    n, D = len(people), rates.D
    M = 1 << n
    pi = np.empty((M, D))
    one = np.zeros((M, 1))
    one[-1] = 1.0
    for sl in _blocks(D):
        Q = _generator(rates, people, on, sl)
        Q[:, :, -1] = 1.0
        pi[:, sl] = np.linalg.solve(Q.swapaxes(1, 2), one)[..., 0].T
    return np.maximum(pi, 0.0)                              # rounding leaves -1e-17 in states that cannot occur


def stationary(rates: GroupRates) -> dict:
    """The whole group as described at a random moment, once the arrangement has lasted:

        pi         (2**n, D) chance of each set of infected members (bit i for member i; the even states have you uninfected)
        per_year   (D,) your infections per calendar year, reinfections included. By balance it is the rate at which
                   your infections end, so it cannot pass one infection per duration.
        omega      (D,) the overlap index: the odds that the infection is somewhere in the group
        infected   (n, D) each member's chance of being infected; row 0 is you, and 365 times it your days infected a year"""
    n, M = rates.n, 1 << rates.n
    pi = _pi(rates, range(n), ~np.isnan(rates.age))
    free = np.arange(0, M, 2)
    per_year = (pi[free] * (rates.inflow[0] + _pressure(rates.eta)[free, 0])).sum(0)
    infected = np.stack([pi[(np.arange(M) >> i) & 1 == 1].sum(0) for i in range(n)])
    with np.errstate(divide="ignore"):
        omega = pi[1:].sum(0) / pi[0]
    return {"pi": pi, "per_year": per_year, "omega": omega, "infected": infected}


def _not_with_notices(rates) -> None:
    if rates.notices is not None:
        raise ValueError("given='just_treated' is not worked out where people notify each other with some chance: who else is treated with you is not said")


def today(rates: GroupRates, given: str = "uninfected") -> dict:
    """Who else is infected today. `start` (2**(n-1), D): the chance of each set of infected OTHER members, the set
    with joint bitmask m at position m >> 1. `p` (D,): the chance of what is given.

    given="uninfected": you are uninfected today. Members with an established partnership are at the stationary
        state of the established part (new partnerships carrying nothing, every inflow on; if you are in it, given
        you uninfected, and `p` is the chance of that; `p` is 1 if you have no established partnership). Where
        the established part is in pieces that only new partnerships join, each piece is at its own stationary
        state: they have not met, so with `tell` a diagnosis in one clears nobody in another. Members all of
        whose partnerships are new carry it with chance `prior`, independently. Who is established is read from
        `rates.age`, so a pattern of who is protected must come from `GroupRates.protected`, not `without`.
        `start` is nan in a draw where `p` is 0: an infection of yours that never ends, with an inflow.
    given="just_treated": you were infected at a random moment and have just been cleared: the others as they are
        at such a moment, over the whole group as described, and nobody infected with `tell` (everyone is cleared
        with you). `p` is the chance of being infected at a random moment; without `tell`, `start` is nan in a
        draw where that is 0."""
    n, D = rates.n, rates.D
    if given == "just_treated":
        _not_with_notices(rates)
        pi = _pi(rates, range(n), ~np.isnan(rates.age))
        p = pi[1::2].sum(0)
        if rates.tell:
            start = np.zeros((1 << (n - 1), D))
            start[0] = 1.0
        else:
            with np.errstate(invalid="ignore"):
                start = pi[1::2] / p
        return {"start": start, "p": p}
    if given != "uninfected":
        raise ValueError(f"today: given={given!r} is not 'uninfected' or 'just_treated'")
    old = rates.age > 0
    sets = np.arange(1 << (n - 1)) << 1                     # the joint bitmask of each set of other members
    has = lambda i: sets >> i & 1                           # (2**(n-1),) 1 where member i is in the set
    p = np.ones(D)
    start = np.ones((len(sets), D))
    placed = set()
    for i in range(n):
        if not old[i].any() or i in placed:
            continue
        piece = sorted(_joined(old, i))                     # the members i has been linked to before today, i included
        placed.update(piece)
        among = _pi(rates, piece, old)
        if piece[0] == 0:
            p = among[0::2].sum(0)
            among, piece = among[0::2] / p, piece[1:]
        start = start * among[sum(has(l) << pos for pos, l in enumerate(piece))]
    for j in range(1, n):
        if not old[j].any():                                # joining: all of this member's partnerships are new
            start = start * np.where(has(j)[:, None] == 1, rates.prior[j], 1 - rates.prior[j])
    return {"start": start, "p": p}


def first_passage(rates: GroupRates, start=None, years: float | None = 1.0, inflow: bool = True, chunk: int = CHUNK) -> np.ndarray:
    """(D,): the chance that you are infected at least once within `years`, by anyone, starting uninfected with the
    others infected as `start` says ((2**(n-1), D), as `today` returns it; today's distribution by default).
    Everyone's outside partners are on, yours too, so it is your whole risk and not the group's part of it.
    `inflow=False` switches every inflow off; then `years=None` gives "ever": whether what is in the group today
    reaches you before it dies out, an absorbing probability.

    It is conditional on your being uninfected today, so it can fall when a hazard into you rises (you are then
    uninfected mostly when the group is clean). It rises with your own inflow."""
    if years is None and inflow:
        raise ValueError("first_passage: years=None (ever) needs inflow=False; with inflow you are infected sooner or later")
    start = today(rates)["start"] if start is None else start
    T = 1 << (rates.n - 1)
    free = np.arange(0, 2 * T, 2)
    arrives = rates.inflow if inflow else np.zeros(rates.inflow.shape)
    out = np.empty(rates.D)
    for sl in _blocks(rates.D, chunk):
        Q = _generator(rates, range(rates.n), ~np.isnan(rates.age), sl, arrives)
        among, hit = Q[:, free][:, :, free], Q[:, free, free + 1]          # the states with you uninfected; the rate at which each infects you
        if years is None:
            out[sl] = (start[1:, sl].T * _solve(-among[:, 1:, 1:], hit[:, 1:])).sum(1)
        else:
            G = np.zeros((among.shape[0], T + 1, T + 1))                   # the last state is "you have been infected", read as it is
            G[:, :T, :T], G[:, :T, T] = among, hit
            out[sl] = (start[:, sl].T * expm(G * years)[:, :T, T]).sum(1)
    return np.clip(out, 0.0, 1.0)


# ------------------------------------------------------------------------------------------------------------------
# The joint chain over sites
# ------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True, eq=False)
class SiteRates:
    """One infection in one group, all draws, one pattern of who is protected, with every body site of every person a
    state of its own: infected or not."""
    n: int                 # people
    tell: bool             # a diagnosis at any site of anyone clears every site of everyone
    treats: str            # without `tell`, what a diagnosis clears: the "site" it was made at, or every site of the "person"; with `notices`, a test's find too
    owner: np.ndarray      # (S,) whose site each is, in ascending order, so yours (0) come first
    eta: np.ndarray        # (S, S, D) eta[a, b]: hazard a year from an infected site b into site a; 0 within a person
    rho: np.ndarray        # (S, D) rate at which an infection there ends
    delta: np.ndarray      # (S, D) the part of rho that is a diagnosis
    inflow: np.ndarray     # (S, D) rate a year at which it is infected from outside, if uninfected
    prior: np.ndarray      # (S, D) chance that a joining person carries it there today; 0 for established people
    age: np.ndarray        # (n, n) as in `GroupRates`
    # (S, D) chance that an established person, you among them, carried it there on the day they joined; 0 for the others. The
    # group is then followed from the day it began, or, if that is today, from today. None: it is taken to have lasted for ever (`site_chain`)
    start: np.ndarray | None = None
    notices: Notices | None = None      # people notify each other with these chances; `tell` is then False. Among people, not sites
    works: np.ndarray | None = None     # (S, D) the chance that a course of treatment clears a site, the same for every site of a person; None: it always works
    finds: np.ndarray | None = None     # (S, D) with `notices`: the chance that a test taken because of a notice finds an infection there

    def __post_init__(self):
        S, D = self.rho.shape
        _check_notices(self, self.n)
        shapes = {"owner": (S,), "eta": (S, S, D), "delta": (S, D), "age": (self.n, self.n), "inflow": (S, D), "prior": (S, D)}
        if self.start is not None:
            shapes["start"] = (S, D)
        wrong = [f"{name} is {getattr(self, name).shape}, not {shape}" for name, shape in shapes.items() if getattr(self, name).shape != shape]
        if not wrong and S and (np.any(np.diff(self.owner) < 0) or self.owner[0] < 0 or self.owner[-1] >= self.n):
            wrong.append(f"owner is {self.owner.tolist()}, not people 0 to {self.n - 1} in ascending order")
        if self.treats not in ("site", "person"):
            wrong.append(f"treats={self.treats!r} is not 'site' or 'person'")
        if wrong:
            raise ValueError(f"SiteRates for {self.n} people, {S} sites: " + "; ".join(wrong))

    @property
    def S(self) -> int:
        return self.rho.shape[0]

    @property
    def D(self) -> int:
        return self.rho.shape[1]

    def part(self, sites=slice(None), draws=slice(None)) -> "SiteRates":
        """Only these sites, in ascending order, and these draws. Nobody is renumbered."""
        rows = {name: getattr(self, name)[sites][:, draws] for name in ("rho", "delta", "inflow", "prior", "start", "finds", "works") if getattr(self, name) is not None}
        return replace(self, owner=self.owner[sites], eta=self.eta[sites][:, sites][:, :, draws], notices=_notices_of(self.notices, draws=draws), **rows)

    def among(self, on) -> "SiteRates":
        """The group while only the partnerships `on` ((n, n) bool) are in force: nothing passes along any other, neither the infection nor a notice."""
        return replace(self, eta=self.eta * on[np.ix_(self.owner, self.owner)][:, :, None], age=np.where(on, self.age, np.nan))

    def protected(self, members) -> "SiteRates":
        """The group with these members protected, all or nothing, as `GroupRates.protected`: still in it, but no site of
        theirs is ever infected."""
        if 0 in members:
            raise ValueError("member 0 is you: your own protection is not a pattern of the group")
        idle = np.isin(self.owner, list(members))
        eta, inflow, prior = self.eta.copy(), self.inflow.copy(), self.prior.copy()
        eta[idle], eta[:, idle], inflow[idle], prior[idle] = 0.0, 0.0, 0.0, 0.0
        start = None if self.start is None else np.where(idle[:, None], 0.0, self.start)
        return replace(self, eta=eta, inflow=inflow, prior=prior, start=start)

    def reduced(self) -> "SiteRates":
        """The same problem, as far as you are concerned, in its shortest form: without the sites that nothing can infect
        in any draw (no inflow, no prior, no start, no hazard from a site that can be infected), the people who have no site left
        put last, and `treats` "site" where it makes no difference. The people stay, because who is established is read
        from their partnerships. Problems that differ only in who is called what become equal, with one `key`."""
        live = (self.inflow > 0).any(1) | (self.prior > 0).any(1)
        if self.start is not None:
            live |= (self.start > 0).any(1)
        way = (self.eta > 0).any(2)
        while (more := live | (way & live).any(1)).sum() > live.sum():
            live = more
        z = self.part(np.flatnonzero(live))
        busy = [i for i in range(self.n) if i == 0 or i in z.owner]
        order = busy + [i for i in range(self.n) if i not in busy]
        same = z.tell or not z.delta.any() or len(np.unique(z.owner)) == z.S
        return replace(z, owner=np.searchsorted(busy, z.owner), age=self.age[np.ix_(order, order)], treats="site" if same else self.treats,
                       notices=_notices_of(self.notices, order))

    def key(self) -> bytes:
        """A hash of everything `site_chain`'s answer depends on. Of the partnerships' ages that is only whether each is new, unless the
        group is followed from the day it began (`start`)."""
        kinds = np.where(np.isnan(self.age), 0, np.where(self.age > 0, 1, 2)) if self.start is None else np.nan_to_num(self.age, nan=-1.0)
        chances = () if self.notices is None else (self.notices.notified, self.notices.onward, self.notices.care, self.notices.at_once, self.finds)
        h = hashlib.blake2b(repr((self.n, self.S, self.D, self.tell, bool(chances), self.works is None, self.treats, self.owner.tolist(),
                                  kinds.tolist())).encode())
        for x in (self.eta, self.rho, self.delta, self.inflow, self.prior, *(() if self.start is None else (self.start,)),
                  *(() if self.works is None else (self.works,)), *chances):
            h.update(np.ascontiguousarray(x))
        return h.digest()


def site_chain(rates: SiteRates, years: float = 1.0, given: str = "uninfected") -> dict:
    """The joint chain of the whole group, a state for each set of infected body sites. From a state:

        site a uninfected    infected at rate inflow[a] + the sum of eta[a, b] over the infected sites b
        site a infected      ends unnoticed at rate rho[a] - delta[a], and is diagnosed at rate delta[a], which clears
                             site a (`treats="site"`), every site of its owner ("person") or, with `tell`, everything. With `notices`
                             it clears what it does without `tell`, and of the others what the notice of it does (`_Moves.hearing`)

    The first four are averages over time. With `rates.start` None they are for a group that has lasted for ever, in its
    long-run state. With `rates.start` given the group is followed from the day it began (`_followed`), and they are averages
    over the coming `years`, of the group as its history has left it. You are then not taken to be uninfected today, because
    in the long run you are not either: for a group that has been together long enough the two are the same numbers.
    Someone with no partnership before today, you too, comes in today, with `prior`. A group in which everything begins today has no
    history: its averages are over the coming years from what everyone carries today.

        pi         (2**n, D) chance of each set of infected people, someone infected at any site (bit i for person i). The
                   first, nobody, is 0 where it is too small to be told from 0 (an index beyond about 1e8 with more than `DENSE` sites)
        infected   (n, D) each person's chance of being infected at some site; row 0 is you
        per_year   (D,) your infections per calendar year, in spells: you count once on going from uninfected at every
                   site to infected, and not again until every site is clear. With `treats="site"`, someone treated at
                   one site often stays infected at another, and spells are few and long
        omega      (D,) the crowding index: the odds that the infection is somewhere in the group; infinite where pi[0] is 0

    and for the coming `years`:

        first_passage   (D,) the chance that some site of yours is infected at least once, starting from today
        p               (D,) the chance of what is `given` about today:
            "uninfected"     that you are uninfected at every site. Today is `today`'s, site by site: the established part
                             of the group at its own stationary state, or with `rates.start` where its history has brought
                             it, given that; a joining person carrying it at each site
                             with that site's `prior`, independently
            "just_treated"   that you are infected at a random moment (with `rates.start`, today). The others are as they are at such a moment, and
                             you have been cleared at every site, whatever `treats` says; with `tell`, everyone has.
                             first_passage is nan where p is 0, unless everyone is cleared

    Every site must have a rate of ending (`reduced` takes out the ones nothing infects, and makes the chain smaller).
    Draws are worked in blocks, sorted by speed, two blocks at a time above `DENSE` sites; the figures depend on the
    blocks only within the iteration's tolerance. FloatingPointError if the iteration does not get there."""
    if given not in ("uninfected", "just_treated"):
        raise ValueError(f"site_chain: given={given!r} is not 'uninfected' or 'just_treated'")
    if given == "just_treated":
        _not_with_notices(rates)
    if not np.all(rates.rho > 0):
        raise ValueError("site_chain: a site with no rate of ending (an infection that lasts for good has no joint chain)")
    return _in_blocks(rates, lambda draws: _site_chain(rates.part(draws=draws), years, given))


def _in_blocks(rates: SiteRates, work) -> dict:
    """{name: (..., D)} put together from what `work(draws)` gives for blocks of draws that are about as fast as each other."""
    order = np.argsort(rates.rho.sum(0) + rates.eta.sum((0, 1)), kind="stable")
    size = CHUNK if rates.S <= DENSE else int(np.clip((1 << 18) >> rates.S, 16, 500))
    parts = [order[at] for at in _blocks(rates.D, size)]
    if rates.S > DENSE and len(parts) > 1:
        with ThreadPoolExecutor(THREADS) as pool:
            done = list(pool.map(work, parts))
    else:
        done = list(map(work, parts))
    out = {name: np.empty((*x.shape[:-1], rates.D)) for name, x in done[0].items()}
    for draws, block in zip(parts, done):
        for name, x in block.items():
            out[name][..., draws] = x
    return out


def _site_chain(z: SiteRates, years, given) -> dict:
    """`site_chain` for one block of draws."""
    n, S, D = z.n, z.S, z.D
    others = np.flatnonzero(z.owner > 0)
    yours = S - len(others)                                                 # how many sites; they are the lowest bits
    hit = _sums(z.eta[:yours, others].sum(0), z.inflow[:yours].sum(0))      # (2**others, D) the hazard into you from each set of the others' sites
    if z.start is None:
        weights, found = _stationary(z)
        whole = weights / weights.sum(0)
    else:
        now, whole = _followed(z, years)
        found = np.ones(D, dtype=bool)
    clean = whole.reshape(1 << len(others), 1 << yours, D)[:, 0]            # the states in which you are uninfected
    m = np.arange(1 << S)
    who = sum(((m & sum(1 << int(a) for a in np.flatnonzero(z.owner == i))) != 0).astype(int) << i for i in range(n))
    pi = np.stack([whole[who == group].sum(0) for group in range(1 << n)])
    pi[0] = np.where(found, pi[0], 0.0)
    with np.errstate(divide="ignore"):
        omega = pi[1:].sum(0) / pi[0]
    out = dict(pi=pi, infected=np.stack([pi[np.arange(1 << n) >> i & 1 == 1].sum(0) for i in range(n)]), per_year=(clean * hit).sum(0), omega=omega)

    old = z.age > 0
    if given == "just_treated":
        sick = (whole if z.start is None else now).reshape(1 << len(others), 1 << yours, D)[:, 1:].sum(1)
        p = sick.sum(0)
        if z.tell:
            start = np.zeros(sick.shape)
            start[0] = 1.0
        else:
            start = np.divide(sick, p, out=np.full(sick.shape, np.nan), where=p > 0)
    elif z.start is not None:
        free = now.reshape(1 << len(others), 1 << yours, D)[:, 0]
        p = free.sum(0)
        start = free / p
    elif not np.any(z.age == 0) and n > 1:                                  # nothing is new: today is a random moment of the whole
        p = clean.sum(0)
        start = clean / p
    else:
        sets, bit = np.arange(1 << len(others)), {int(a): q for q, a in enumerate(others)}
        p, start, placed = np.ones(D), np.ones((len(sets), D)), set()
        for i in range(n):
            if i in placed or not old[i].any():
                continue
            piece = sorted(_joined(old, i))                                 # the people i has been linked to before today
            placed.update(piece)
            sites = np.flatnonzero(np.isin(z.owner, piece))
            among, _ = _stationary(z.among(old).part(sites))
            mine = yours if i == 0 else 0
            rest = among.reshape(-1, 1 << mine, D)[:, 0]                    # by the sets of the others' sites in the piece, you uninfected
            if i == 0:
                p = rest.sum(0) / among.sum(0)
            start = start * (rest / rest.sum(0))[sum(((sets >> bit[int(a)] & 1) << q for q, a in enumerate(sites[mine:])), np.zeros(len(sets), int))]
        for a in others:
            if not old[z.owner[a]].any():                                   # joining: all of this person's partnerships are new
                start = start * np.where((sets >> bit[int(a)] & 1)[:, None] == 1, z.prior[a], 1 - z.prior[a])
    moves = _Moves(z.part(others), leaving=hit)
    if z.start is None and not moves.heard:
        reached = (start * _passage(moves, hit, years)).sum(0)
    else:
        # the same from the other end, which is quicker: how long you have been uninfected in each state, times the hazard there
        reached = years * (_advance(moves, start, 0.0, years)[1] * hit).sum(0)
    return dict(out, p=p, first_passage=np.clip(reached, 0.0, 1.0))


def follow(rates: SiteRates, weights=None, years: float = 0.0) -> np.ndarray:
    """(2**S, D): the chance of each set of infected sites (bit a for site a). With no `weights`, today, in a group followed from the
    day it began (`_followed`; `rates.start` has to be given). With `weights` (2**S, D), so many `years` after the chances were
    those, with every partnership in force. The weights of a draw need not add up to 1, and may all be 0: their sum is kept."""
    if weights is None:
        if rates.start is None:
            raise ValueError("follow: needs the chances of carrying it on joining (`start`), or the chances of today's states (`weights`)")
        return _in_blocks(rates, lambda draws: dict(now=_followed(rates.part(draws=draws))[0]))["now"]
    whole = weights.sum(0)
    some = whole > 0                                        # not so in a draw of nothing, or of nan: worked as nobody infected, and multiplied back
    shares = np.divide(weights, whole, out=np.zeros(weights.shape), where=some)
    shares[0, ~some] = 1.0
    return _in_blocks(rates, lambda draws: dict(now=_advance(_Moves(rates.part(draws=draws)), shares[:, draws], years)[0]))["now"] * whole


def _followed(z: SiteRates, years: float = 0.0) -> tuple:
    """((2**S, D) the chance of each set of infected sites today, (2**S, D) the same averaged over the coming `years`, or None if 0), for
    a block of draws, from the day the group began:

        - The oldest partnership begins first, the others on their own days. A person joins the group on the day of their FIRST
          partnership with someone in it. That day each of their sites is infected with its chance in `z.start`,
          independently of the others and of everyone else.
        - From that day, and not before, `z.inflow` runs into them: what their outside partners bring while they are in the
          group. Someone with two partnerships is so exposed to it from the older one on, whatever the second one's age.
          What their outside partners gave them before that day is in `z.start`.
        - Two people pass it on to each other from the day their own partnership begins.
        - People not yet joined to each other through partnerships in force are followed apart, so with `tell` a diagnosis
          clears those joined to the diagnosed that day and nobody else, and `notices` go no further than to them.
        - Someone whose partnerships all begin today comes in today, infected with the chances in `z.prior`."""
    apart = []                                              # the pieces the group is in so far: (their people, their sites, the chance of each set of those)
    whole, mean = frozenset(range(z.n)), None
    days = sorted({float(a) for a in z.age[z.age > 0]}, reverse=True)
    for began, ended in zip(days, days[1:] + [0.0]):
        force = z.age >= began
        now, gone = [], set()
        for i in range(z.n):
            if i in gone or not force[i].any():
                continue
            people = frozenset(_joined(force, i))
            gone |= people
            before = [piece for piece in apart if piece[0] <= people]
            before += [_newcomer(z, j, z.start) for j in people - frozenset().union(*(piece[0] for piece in before))]
            sites, weights = _together(before, z.D)
            moves = _Moves(z.among(force).part(sites))
            last = people == whole and ended == 0 and not np.any(z.age == 0)              # as it is now it stays over the coming years
            weights, mean = _advance(moves, weights, began - ended, years if last else 0.0)
            now.append((people, sites, weights))
        apart = now
    here = frozenset().union(*(piece[0] for piece in apart))
    today = _together(apart + [_newcomer(z, j, z.prior) for j in range(z.n) if j not in here], z.D)[1]
    if years > 0 and mean is None:
        mean = _advance(_Moves(z), today, 0.0, years)[1]
    return today, mean


def _newcomer(z, person, chance) -> tuple:
    """(who, their sites, (2**sites, D) the chance of each set of them) for one person whose sites are infected with these chances, each by itself."""
    sites = np.flatnonzero(z.owner == person)
    return frozenset([person]), sites, _products(1 - chance[sites], chance[sites])


def _products(out, into) -> np.ndarray:
    """(2**S, D): over the S rows, the product of `into` for the rows in each set and `out` for the rows not in it."""
    got = np.ones((1, out.shape[1]))
    for a in range(len(out)):
        got = np.concatenate([got * out[a], got * into[a]])
    return got


def _together(pieces, D) -> tuple:
    """(sites in ascending order, (2**sites, D)): pieces (people, sites, weights) that know nothing of each other as one."""
    sites = np.sort(np.concatenate([np.zeros(0, int), *(piece[1] for piece in pieces)]))
    sets, got = np.arange(1 << len(sites)), np.ones((1 << len(sites), D))
    for _, own, weights in pieces:
        if len(own):
            got *= weights[sum((sets >> int(np.searchsorted(sites, a)) & 1) << q for q, a in enumerate(own))]
    return sites, got


def _advance(moves: "_Moves", weights, span: float, years: float = 0.0) -> tuple:
    """((2**S, D) the chance of each state `span` years after it was `weights`, (2**S, D) its average over the `years` after that, or None
    if 0). With Q the generator these are weights x f(Q) for f(x) = exp(span x) and the mean of exp(t x) over those years, and a
    function of Q is a sum of Chebyshev polynomials in it, each one move of the chain further than the last:

        f(x) = sum over j of c_j T_j(1 + 2 x / fast),    -fast <= x <= 0,

    with c_j read from f at as many points. About 8 sqrt(fast x time / 2) of them are needed, where following the chain move by
    move takes fast x time. The terms are not all positive, so their size is watched: what is left out is less than the
    coefficients left times the largest term so far, and if a term passes `SWELL` (a rate of the chain outside the range, or
    states that feed each other in a ring), or more than `POINTS` points would be needed, the time is halved and the series starts again. Halved often enough, any chain
    is within reach. Of a chain that nothing leaves the sum of the weights is kept to rounding."""
    if span + years == 0:
        return weights, None
    if moves.S == 0:                                         # one state, nobody infected, which only `leaving` ends
        stays = weights * np.exp(-moves.leaves * span)
        return stays, stays * exprel(-moves.leaves * years) if years else None
    # no rate of the chain is faster than either of these: twice the fastest state's leaving, and every site's own rates together
    fast = np.minimum(2 * moves.out.max(0), sum((moves.rho[a] + h.max((0, 1)) for a, h in enumerate(moves.into)), moves.leaves))
    fast = np.where(fast > 0, fast, 1.0)
    size = moves.D if moves.S <= DENSE else AT_ONCE
    done = [_pieces(moves, weights[:, sl], fast[sl], sl, span, years) for sl in _blocks(moves.D, size)]
    return tuple(None if one[0] is None else np.concatenate(one, axis=1) for one in zip(*done))


def _pieces(moves: "_Moves", weights, fast, draws, span, years) -> tuple:
    """`_advance` for the block of draws `draws`, in one piece of time or as many as it takes."""
    by_draw = moves.S > DENSE                                # a sparse matrix takes the draws one after another, so the weights are turned round for it
    ahead, closed = moves.ahead(2 / fast, draws), not np.any(moves.leaves)
    weights = np.ascontiguousarray(weights.T) if by_draw else weights
    pieces = 1
    while pieces <= 1 << 20:
        # so long a step of the span, then so long a step of the years after it. The last step of the one and the first of the other are
        # read off one series
        step, after = span / pieces, years / pieces
        go = lambda length: lambda x: np.exp(x * length)
        rest = lambda length: lambda x: go(length)(x) * exprel(x * after)
        now, mean = weights, None
        try:
            for _ in range(pieces - 1 if span else 0):
                now, = _series(ahead, now, fast, by_draw, [go(step)])
            now, *more = _series(ahead, now, fast, by_draw, [go(step)] + ([rest(step), go(step + after)] if years else [])[:1 if pieces == 1 else 2])
            if years:
                mean, *at = more
                for _ in range(pieces - 1):
                    one, *at = _series(ahead, at[0], fast, by_draw, [rest(0.0), go(after)])
                    mean = mean + one
        except _Swells:
            pieces *= 2
            continue
        # rounding leaves -1e-17 in states that cannot occur, and a sum of weights that is off by as little
        def tidy(x):
            x = np.maximum(x.T if by_draw else x, 0.0)
            return x * (whole / x.sum(0)) if closed else x
        whole = weights.sum(1 if by_draw else 0)
        return tidy(now), None if mean is None else tidy(mean / pieces)
    raise FloatingPointError(f"the joint chain over sites: {moves.S} sites, cannot be followed over {span + years:g} years")


class _Swells(ArithmeticError):
    """A term of `_series` has passed `SWELL`, or the series needs more than `POINTS` points: the time has to be cut."""


def _series(ahead, weights, fast, by_draw, wanted) -> list:
    """[weights x f(Q) for f in `wanted`] by `_advance`'s series, for one block of draws. Each f takes x (points, D); `ahead` is `_Moves.ahead`.
    The weights are (2**S, D), or with `by_draw` (D, 2**S)."""
    points, at_zero = 32, np.stack([f(np.zeros((1, fast.size)))[0] for f in wanted])
    while True:                                              # the coefficients, from the functions at the points where the polynomials are cosines
        # (cos(a) - 1) / 2, written so that it keeps its digits near 0. Over a long time f turns there, and an x that is off by 1e-16 x fast
        # would look like coefficients that never end
        x = -np.sin(np.pi * (np.arange(points) + 0.5) / points / 2)[:, None] ** 2 * fast
        c = np.stack([dct(f(x), axis=0) for f in wanted]) / points               # (wanted, points, D)
        largest = np.abs(c).max((0, 2))
        largest[largest < 1e-15] = 0.0                       # rounding
        c[:, 0] /= 2
        # enough points: the later coefficients are nothing, and the series is right at x = 0. Over many years f is 0 everywhere
        # but in a sliver there, which the points can miss altogether
        if not largest[points // 2:].any() and np.all(np.abs(c.sum(1) - at_zero) < 1e-9 * at_zero):
            break
        points *= 2
        if points > POINTS:
            raise _Swells
    left = np.cumsum(largest[::-1])[::-1]                    # the sum of the largest coefficients from each on
    states = 1 if by_draw else 0
    c = c[..., None] if by_draw else c
    before, term, room = None, weights, np.empty(weights.shape)
    out = [term * one[0] for one in c]
    size = most = np.abs(term).sum(states).max()
    for j in range(1, points):
        if left[j] * most <= LEFT_OUT * size:
            break
        # T_1 = X, T_(j + 1) = 2 X T_j - T_(j - 1), X = 1 + 2 Q / fast; `ahead` is 2 X
        new = ahead(term)
        if before is None:
            new *= 0.5
        else:
            new -= before
        before, term = term, new
        if j % 8 == 0:
            most = max(most, np.abs(term, out=room).sum(states).max())
            if not most <= SWELL * size:
                raise _Swells
        for x, one in zip(out, c):
            x += np.multiply(term, one[j], out=room)
    return out


def left_over(rates: SiteRates, reaches) -> dict:
    """What is left today of the infections that the established people brought on the days they joined, given that you are
    uninfected today, and whether it reaches you:

        reached    (M, D) the chance that it ever does, for each of the M rows of `reaches` (M, S, D): the chance that an
                   infection at each site reaches you before it has died out
        here       (S, D) the chance that it is at each site today; 0 at yours

    The group is followed from the day it began (`_followed`) with nobody's outside partners in it: every infection in it
    then goes back to one that somebody, you too, brought on joining. One you brought and still have rules the case out, because you are
    uninfected today. One you brought, gave to a partner and have lost counts by where it is now.

    With X the set of infected sites today, `reached` is 1 - E[product over a in X of (1 - reaches[a])]. Each site's
    infection is so taken to have its own chance to reach you, as `run` takes what a joining person brings: for a group that has
    lasted no time this is 1 - product of (1 - start x reach). It is exact for a pair in which a diagnosis clears the site
    it is made at. Where two people in a line both have it, the farther one's chance to reach you goes through the nearer, and taking the two
    as independent counts a little too much: at most 8% of what is left over in the committed scenarios of up to 10 sites. It can also be too
    little, 19% in one draw for gonorrhea in a line of four MSM (12 sites), probably because each reach keeps its site for the first step only. In made-up groups where
    everyone is notified of a diagnosis it was up to a half too much. Everything the group still holds counts as one infection: the
    parts of it may all go back to one."""
    if rates.start is None:
        raise ValueError("left_over: needs the chances of carrying it on joining (`start`)")
    reaches = np.asarray(reaches, dtype=float)
    out = dict(reached=np.zeros((len(reaches), rates.D)), here=np.zeros((rates.S, rates.D)))
    # the people whose partnerships all begin today bring something new, and what nothing can infect is left out
    here = np.array([np.any(rates.age[i] > 0) for i in rates.owner], dtype=bool)
    live = here & (rates.start > 0).any(1)
    way = (rates.eta > 0).any(2) & here[:, None] & (rates.age > 0)[np.ix_(rates.owner, rates.owner)]
    while (more := live | (way & live).any(1)).sum() > live.sum():
        live = more
    sites = np.flatnonzero(live)
    if not np.any(rates.owner[sites] > 0):
        return out
    z = rates.part(sites)
    z = replace(z, inflow=np.zeros(z.inflow.shape), prior=np.zeros(z.prior.shape))
    yours = int(np.sum(z.owner == 0))

    def work(draws):
        block = z.part(draws=draws)
        now = _followed(block)[0].reshape(-1, 1 << yours, block.D)[:, 0]
        now = now / now.sum(0)
        escape = [_products(np.ones((z.S - yours, block.D)), 1 - r[sites[yours:]][:, draws]) for r in reaches]
        sets = np.arange(len(now))
        there = np.stack([np.zeros(block.D)] * yours + [now[sets >> a & 1 == 1].sum(0) for a in range(z.S - yours)])
        return dict(reached=np.stack([(now * (1 - e)).sum(0) for e in escape]), here=there)

    got = _in_blocks(z, work)
    out["reached"], out["here"][sites] = np.clip(got["reached"], 0.0, 1.0), np.clip(got["here"], 0.0, 1.0)
    return out


def held_today(rates: SiteRates) -> dict:
    """What the established part of a group holds on the day new partnerships begin, brought on joining or caught outside since, given that
    you are uninfected that day, and whether it reaches you once they have begun:

        reached    (D,) the chance that it ever does, with nothing more arriving from outside and nothing brought by whoever joins today. If you join
                   today, that is all. If you are in the established part yourself, only what the new partnerships change counts for
                   what was caught outside: the chance that everything there reaches you with them, less the same without them, plus the chance
                   that what people brought on joining would have reached you without them
        here       (S, D) the chance that each site is infected today; 0 at yours

    Everyone established is followed from the day the group began (`_followed`), every site a state, and from today on the group is
    followed as it then is until nobody has the infection or you do. Nothing is taken as independent. With `tell` or `notices`, `reached` can be
    below 0 where you are in the established part yourself: a new partner who is soon diagnosed gets everyone treated."""
    if rates.start is None:
        raise ValueError("held_today: needs the chances of carrying it on joining (`start`)")
    others, D = np.flatnonzero(rates.owner > 0), rates.D
    yours, old = rates.S - len(others), rates.age > 0
    all_of_it = replace(rates, prior=np.zeros(rates.prior.shape))
    brought = replace(all_of_it, inflow=np.zeros(rates.inflow.shape))
    # without the new partnerships: the part you are in, which may be one of several (nobody here is notified of a diagnosis in another)
    joined = np.isin(rates.owner, sorted(_joined(old, 0)))
    before = rates.among(old).part(np.flatnonzero(joined))
    in_it = joined[others]

    def work(draws):
        def today(z):
            now = _followed(z.part(draws=draws))[0].reshape(-1, 1 << yours, len(draws))[:, 0]
            return now / now.sum(0)

        now = today(all_of_it)
        reached = _ever(rates.part(draws=draws), now)
        if old[0].any():
            sets, mine = np.arange(len(now)), before.part(draws=draws)
            at = sum(((sets >> int(a) & 1) << q for q, a in enumerate(np.flatnonzero(in_it))), np.zeros(len(sets), int))
            there = lambda now: np.stack([np.bincount(at, x, 1 << int(in_it.sum())) for x in now.T], axis=1)
            reached = reached - _ever(mine, there(now)) + _ever(mine, there(today(brought)))
        sets = np.arange(len(now))
        there = np.stack([np.zeros(len(draws))] * yours + [now[sets >> a & 1 == 1].sum(0) for a in range(len(others))])
        return dict(reached=reached, here=there)

    got = _in_blocks(rates, work)
    return dict(reached=np.clip(got["reached"], -1.0 if (rates.tell or rates.notices is not None) and old[0].any() else 0.0, 1.0), here=np.clip(got["here"], 0.0, 1.0))


def _ever(z: SiteRates, weights) -> np.ndarray:
    """(D,): the chance that an infection there today ever reaches you, with every partnership of `z` in force and nothing more arriving. `weights`
    (2**others, D): the chance of each set of infected sites of the other people. The group is followed over spans of time each twice as long as the one before, until the
    chance that it is not settled is below `UNSETTLED`."""
    others = np.flatnonzero(z.owner > 0)
    yours = z.S - len(others)
    rest = z.part(others)
    moves = _Moves(replace(rest, inflow=np.zeros(rest.inflow.shape)), leaving=_sums(z.eta[:yours, others].sum(0)))
    whole, years = weights.sum(0), 1.0
    while weights[1:].sum(0).max() > UNSETTLED:
        if years > 1 << 24:
            raise FloatingPointError(f"held_today: {z.S} sites, an infection that hardly ever dies out")
        weights, years = _advance(moves, weights, years)[0], 2 * years
    return whole - weights.sum(0)


def _sums(rates, base=0.0) -> np.ndarray:
    """(2**S, D): `base` plus the sum of `rates` (S, D) over each set of rows, the set with bitmask m at m."""
    S, D = rates.shape
    out = np.empty((1 << S, D))
    out[0] = base
    for a in range(S):
        out[1 << a:2 << a] = out[:1 << a] + rates[a]
    return out


class _Moves:
    """What the chain over the sites of `z` does in one step, for a block of draws, without a matrix: a vector over
    states is (2**S, D), and a site's infection or recovery is one pass over it, folded so that the site's bit is an axis
    of its own (`fold`). `leaving` (2**S, D): a further rate at which each state is left, for somewhere outside the chain."""

    def __init__(self, z: SiteRates, leaving=0.0):
        self.S, self.D, self.N, self.rho, self.leaves = z.S, z.D, 1 << z.S, z.rho, np.broadcast_to(leaving, (1 << z.S, z.D)).max(0)
        # (first site, how many, (2**how many, D) rate at which a diagnosis clears them all), for everyone with more than one
        # site to clear. A person's sites stand together
        self.whole = [(int(at), int(X), _sums(z.delta[at:at + X])) for at, X in zip(*np.unique(z.owner, return_index=True, return_counts=True)[1:])
                      if X > 1 and z.treats == "person" and not z.tell]
        alone = np.ones((z.S, 1), dtype=bool)                               # whether a diagnosis at the site clears it and no other
        for at, X, _ in self.whole:
            alone[at:at + X] = False
        self.back = np.where(alone & (not z.tell), z.rho, z.rho - z.delta)  # (S, D) rate at which an infection ends by itself alone
        self.everything = _sums(z.delta) if z.tell else None                # (2**S, D) rate at which a diagnosis clears everything
        # for each site, the hazard into it from every state in which it is uninfected, folded as that half of a vector is
        self.into = [_sums(np.delete(z.eta[a], a, axis=0), z.inflow[a]).reshape(self.N >> (a + 1), 1 << a, z.D) for a in range(z.S)]
        self.out = _sums(z.rho) + leaving                                   # (2**S, D) the whole rate of leaving each state
        for a, h in enumerate(self.into):
            self.fold(self.out, a)[:, 0] += h
        self.notices = None if z.notices is None else self.sent(z)
        self.heard = self.hearing()

    def sent(self, z) -> tuple | None:
        """What `hearing` needs of the notices of diagnoses; None if it never clears anything:

            ways      ((matrix from the chances of the states to M, back), the same) for the lower sites, and for the upper ones
            columns, starts, rates    the rows, one for each state, of the sparse matrix that takes M to its rate of change, with `rates` (D, entries)
        """
        m, in_force = np.arange(self.N), ~np.isnan(z.age)
        ones = [(i, a, 1) for a, i in enumerate(z.owner)] if z.treats == "site" else list(zip(*np.unique(z.owner, return_index=True, return_counts=True)))
        rows, columns, rates = [], [], []
        for i in np.unique(z.owner):
            others = np.flatnonzero(z.owner != i)
            some = np.zeros((1 << len(others), self.D))     # for each set of the others' sites, all infected: the chance that the notice clears one of them or more
            sets = np.arange(1 << len(others))
            for pattern, chance in patterns(z.notices, i, in_force).items():
                if not np.array(pattern)[z.owner[others]].any():
                    continue
                kept = np.ones((1 << len(others), self.D))  # that the notice leaves every infected site of this set where it is
                for j in np.unique(z.owner[others]):
                    if pattern[j] == LEFT:
                        continue
                    own = np.flatnonzero(z.owner[others] == j)              # where this person's sites sit in `others`
                    works = 1.0 if z.works is None else z.works[others[own[0]]]     # one course for the person, at every site it covers (`SiteRates.works`)
                    if pattern[j] == TREATED:                               # treated at every site they have, so the course is all that can fail
                        theirs = np.where(np.arange(1 << len(own))[:, None] > 0, 1 - works, 1.0)
                    else:                                                   # tested at every site and treated for what was found: nothing found, or the course failed
                        theirs = (1 - works) + works * _products(np.ones((len(own), self.D)), 1 - z.finds[others[own]])
                    kept = kept * theirs[sum(((sets >> int(q) & 1) << r for r, q in enumerate(own)), np.zeros(len(sets), int))]
                some += chance * (1 - kept)
            theirs = sum(((m >> a & 1) << q for q, a in enumerate(others)), np.zeros(self.N, int))
            for at, X in [(at, X) for owner, at, X in ones if owner == i] if some.any() else ():
                clear = m[m >> at & (1 << X) - 1 == 0]
                for u, diagnosed in enumerate(_sums(z.delta[at:at + X])[1:], 1):
                    rows, columns, rates = rows + [clear], columns + [clear | u << at], rates + [-diagnosed * some[theirs[clear]]]
        if not rows:
            return None
        rows, order = np.concatenate(rows), np.argsort(np.concatenate(rows), kind="stable")
        half = max((at for _, at, _ in ones if at <= DENSE), default=0) if self.S > DENSE else self.S
        ways = []
        for part in ([X for _, at, X in ones if at < half], [X for _, at, X in ones if at >= half]):
            there = back = np.ones((1, 1))
            for X in part:
                sums = np.eye(1 << X)
                sums[0] = 1.0                               # nothing said of these sites: any state of theirs
                there, back = np.kron(sums, there), np.kron(2 * np.eye(1 << X) - sums, back)
            ways.append((there, back))
        return ways, np.concatenate(columns)[order], np.cumsum([0, *np.bincount(rows, minlength=self.N)]), np.concatenate(rates)[order].T

    def hearing(self, draws=slice(None), dtype=float):
        """The function x -> what the notices of diagnoses change in the rates of `forward`, which without it is a chain in which nobody hears;
        None if it changes nothing. For the draws `draws` (a slice), and x (draws, 2**S) of this type: the draws come first here.

        For a set A of infected sites let M(A) be the chance that all of A are infected, whatever the others are. A diagnosis of site a that nobody
        hears of leaves all of A infected, if a is not in A, where all of A and a were infected before: M(A) gains delta[a] M(A and a). If the
        notice goes round, it does so only if it clears nothing in A. So the notice takes delta[a] M(A and a) times the chance that it clears something in A
        from M(A), and no other M is in that: one number for each A and a, where the states themselves would need one for each pair of a set and a
        smaller set. With `treats` "person" what is cleared together stays together: for each person M says which of their sites are infected,
        exactly, or says nothing of them."""
        if self.notices is None:
            return None
        ways, columns, starts, rates = self.notices
        (low, back_low), (high, back_high) = [[way.astype(dtype) for way in both] for both in ways]
        rates = rates[draws].astype(dtype)
        N, D, count = self.N, len(rates), np.arange(len(rates))[:, None]     # the function must not hold `self`, which holds it: nothing would be freed
        clears = csr_array((rates.ravel(), (columns + N * count).ravel(), np.append((starts[:-1] + starts[-1] * count).ravel(), starts[-1] * D)), shape=(D * N,) * 2)
        over = lambda x, low, high: high @ (x.reshape(-1, len(low)) @ low.T).reshape(D, len(high), len(low))
        return lambda x: over(clears @ over(x, low, high).ravel(), back_low, back_high).reshape(D, N)

    def fold(self, x, a) -> np.ndarray:
        """A view of a vector over states as (the sites above a, a uninfected or infected, the sites below a, D)."""
        return x.reshape(self.N >> (a + 1), 2, 1 << a, -1)

    def person(self, x, at, X) -> np.ndarray:
        """The same with the X sites from `at` on as one axis."""
        return x.reshape(self.N >> (at + X), 1 << X, 1 << at, -1)

    def matrix(self) -> np.ndarray:
        """(D, 2**S, 2**S) the generator, for a few sites; what `leaving` takes out is in its diagonal only."""
        Q, m = np.zeros((self.D, self.N, self.N)), np.arange(self.N)
        for a, h in enumerate(self.into):
            off = m[m >> a & 1 == 0]
            Q[:, off, off | 1 << a] = h.reshape(-1, self.D).T
            Q[:, off | 1 << a, off] = self.back[a][:, None]
        for at, X, rate in self.whole:
            u = m >> at & (1 << X) - 1
            on = m[u > 0]
            Q[:, on, on & ~((1 << X) - 1 << at)] += rate[u[on]].T
        if self.everything is not None:
            Q[:, m[1:], 0] += self.everything[1:].T
        Q[:, m, m] = -self.out.T
        for state in m if self.heard else ():
            Q[:, state] += self.heard(np.broadcast_to(m == state, (self.D, self.N)).astype(float))
        return Q

    def forward(self, x) -> np.ndarray:
        """(2**S, D): the rate at which the chance of each state changes when the chances are x (x Q)."""
        out, room = -x * self.out, np.empty((self.N >> 1) * self.D)
        for a, h in enumerate(self.into):
            have, get, flow = self.fold(x, a), self.fold(out, a), room.reshape(h.shape)
            get[:, 1] += np.multiply(have[:, 0], h, out=flow)
            get[:, 0] += np.multiply(have[:, 1], self.back[a], out=flow)
        for at, X, rate in self.whole:
            have, get = self.person(x, at, X), self.person(out, at, X)
            for u in range(1, 1 << X):
                get[:, 0] += have[:, u] * rate[u]
        if self.everything is not None:
            out[0] += (x * self.everything).sum(0)
        return out + self.heard(x.T).T if self.heard else out

    def ahead(self, scale, draws):
        """The function x -> 2 x + 2 scale x Q for vectors (2**S, len(draws)) of the draws `draws` (a slice), `scale` (len(draws),). Above `DENSE` sites
        it is one sparse matrix of all these draws, which is several times faster there than a pass for each site, and x is (len(draws), 2**S)."""
        if self.S <= DENSE:
            return lambda x: 2 * (x + scale * self.forward(x))
        D, N, m = draws.stop - draws.start, self.N, np.arange(self.N)
        # what flows into state m: from m itself, and for each site from m with that site the other way round
        entries = np.empty((D, N, self.S + 1))
        entries[:, :, 0] = 2 - 2 * (scale * self.out[:, draws]).T
        for a, h in enumerate(self.into):
            at = entries[:, :, a + 1].reshape(D, N >> (a + 1), 2, 1 << a)
            at[:, :, 1] = np.moveaxis(h[:, :, draws], 2, 0) * (2 * scale)[:, None, None]
            at[:, :, 0] = (2 * scale * self.back[a, draws])[:, None, None]
        comes = np.concatenate([m[:, None], m[:, None] ^ 1 << np.arange(self.S)], axis=1)
        columns = (comes[None] + N * np.arange(D)[:, None, None]).astype(np.int32)
        A = csr_array((entries.ravel(), columns.ravel(), np.arange(0, D * N * (self.S + 1) + 1, self.S + 1, dtype=np.int32)), shape=(D * N, D * N))
        more = [(m[m >> at & (1 << X) - 1 > 0], ~((1 << X) - 1 << at), lambda f, at=at, X=X, rate=rate: rate[f >> at & (1 << X) - 1][:, draws])
                for at, X, rate in self.whole]
        if self.everything is not None:
            more.append((m[1:], 0, lambda f: self.everything[f][:, draws]))
        for source, keeps, rate in more:                     # a diagnosis that clears several sites at once
            where = N * np.arange(D)[:, None]
            A = A + csr_array(coo_array(((rate(source).T * (2 * scale)[:, None]).ravel(), ((where + (source & keeps)).ravel(), (where + source).ravel())), shape=A.shape))
        heard = self.hearing(draws)
        if heard is None:
            return lambda x: (A @ x.ravel()).reshape(D, N)
        return lambda x: (A @ x.ravel()).reshape(D, N) + 2 * scale[:, None] * heard(x)

    def emptying(self, x) -> np.ndarray:
        """(D,): the flow from a vector of weights into the empty state. Every term is positive, but for what `notices` add."""
        flow = sum(x[1 << a] * self.back[a] for a in range(self.S))
        for at, X, rate in self.whole:
            flow = flow + (self.person(x, at, X)[0, :, 0] * rate).sum(0)
        if self.heard:
            return np.maximum(flow + self.heard(x.T)[:, 0], 0.0)
        return flow if self.everything is None else flow + (x * self.everything).sum(0)


def _stationary(z: SiteRates) -> tuple:
    """(weights (2**S, D) proportional to the chance of each state once the arrangement has lasted, (D,) whether the empty
    state's is large enough to be told from 0).

    On the states with someone infected, the weights x solve x A = b, where A has the rate of leaving each state less the
    moves between them, and b is what the inflows bring from the empty state. Where an infection hardly ever leaves
    the group that is close to singular in one direction, the size of x. So the shape is solved for first, without it:

        y A + PULL g sum(y) = g,    g = b / sum(b),    has y proportional to x, whatever PULL is, and nothing near singular;

    and the size comes from the balance of the empty state, as much flowing into it as out: beside y it weighs (flow of y
    into it) / sum(b). Nothing is divided by that flow, which may be too small to know. The figures about you are read from the states with
    you uninfected, so the iteration goes on until its error is small beside their weight, and gives up if it cannot."""
    S, D, N = z.S, z.D, 1 << z.S
    empty = np.zeros((N, D))
    empty[0] = 1.0
    if not z.inflow.any():
        return empty, np.ones(D, dtype=bool)
    moves, yours = _Moves(z), int(np.sum(z.owner == 0))
    arrives = z.inflow.sum(0)
    comes = arrives > 0
    per = np.divide(1.0, arrives, out=np.zeros(D), where=comes)
    single = [1 << a for a in range(S)]
    g = np.zeros((N, D))
    g[single] = z.inflow * per

    def allowed(y):
        """(D,): the most that may be left of g."""
        clean = y.reshape(N >> yours, 1 << yours, D)[:, 0].sum(0) + moves.emptying(y) * per
        return np.minimum(RESIDUAL, READABLE * np.maximum(clean, 0.0) / (1 + per))

    if S <= DENSE:
        A = -moves.matrix()[:, 1:, 1:].swapaxes(1, 2)
        A += PULL * g[1:].T[:, :, None]
        y = np.zeros((N, D))
        y[1:] = _solve(A, g[1:].T).T
        left = np.abs((A @ y[1:].T[..., None])[..., 0].T - g[1:]).sum(0)
        if np.any(left > allowed(y)):
            raise FloatingPointError(f"the joint chain over sites: {S} sites, solved to {left.max():.0e}, which is not enough")
    else:
        y, left = _iterate(moves, g, allowed)
    y = np.maximum(y, 0.0)
    flow = moves.emptying(y)
    y[0] = np.where(comes, flow * per, 1.0)
    return y, ~comes | (flow > left)


@lru_cache(maxsize=None)
def _levels(S) -> list:
    """For l = 1 to S: (the states with l sites infected, (count, l) the sites, (count, l) the state without each)."""
    m = np.arange(1 << S)
    on = (m[:, None] >> np.arange(S) & 1).astype(bool)
    out = []
    for l in range(1, S + 1):
        states = m[on.sum(1) == l]
        sites = np.nonzero(on[states])[1].reshape(-1, l)
        out.append((states, sites, states[:, None] ^ 1 << sites))
    return out


def _iterate(moves: _Moves, g, allowed) -> tuple:
    """(y, (D,) what is left): `_stationary`'s equations for the shape y, by GMRES on every draw of the block at once, until
    the sum of |what is left| is below `allowed(y)` in each. Every step is preceded by an exact solve for infections
    alone, which can be worked upward by the number of infected sites: it follows each state through its infections up to
    the next recovery. Steps are in single precision; each round of at most 30 solves for a correction to a thousandth, and
    what is left is formed anew in double."""
    N, D, S, single = moves.N, moves.D, moves.S, [1 << a for a in range(moves.S)]
    typed = {t: ([h.astype(t) for h in moves.into], moves.out.astype(t), moves.back.astype(t), [(at, X, rate.astype(t)) for at, X, rate in moves.whole],
                 (PULL * g[single]).astype(t), np.empty((N >> 1) * D, t), moves.hearing(dtype=t)) for t in (np.float64, np.float32)}

    def apply(x, out=None):
        """x A + PULL g sum(x), for x that is 0 at the empty state."""
        into, leaves, back, whole, pull, room, heard = typed[x.dtype.type]
        out = np.multiply(x, leaves, out=out)
        for a, h in enumerate(into):
            have, get, flow = moves.fold(x, a), moves.fold(out, a), room.reshape(h.shape)
            get[:, 1] -= np.multiply(have[:, 0], h, out=flow)
            get[:, 0] -= np.multiply(have[:, 1], back[a], out=flow)
        for at, X, rate in whole:
            have, get = moves.person(x, at, X), moves.person(out, at, X)
            for u in range(1, 1 << X):
                get[:, 0] -= have[:, u] * rate[u]
        if heard:
            out -= heard(x.T).T
        out[0] = 0
        out[single] += pull * x.sum(0)
        return out

    climb = []                                              # by level: the states, where each came from, the hazards of coming, 1 / the rate of leaving
    for l, (states, sites, fewer) in enumerate(_levels(S), 1):
        hazards = np.empty((*sites.shape, D), np.float32)
        for a, h in enumerate(moves.into):
            at = sites == a
            hazards[at] = h[fewer[at] >> (a + 1), fewer[at] & (1 << a) - 1]
        climb.append((states, fewer, hazards, (1 / moves.out[states]).astype(np.float32)))

    def upward(r, x):
        """x with x (out - infections) = r."""
        x[0] = 0
        for l, (states, fewer, hazards, stay) in enumerate(climb, 1):
            got = r[states]
            if l > 1:
                got += np.einsum("nld,nld->nd", x[fewer], hazards)
            x[states] = np.multiply(got, stay, out=got)

    rounds, root = 30, math.sqrt(N)                         # the sum of |r| is at most sqrt(N) times the length of r, which the steps follow
    V, Z, room = np.empty((rounds + 1, N, D), np.float32), np.empty((rounds, N, D), np.float32), np.empty((N, D), np.float32)
    dot = lambda a, b: np.einsum("nd,nd->d", a, b)
    y, steps = np.zeros((N, D)), 0
    while True:
        r = g - apply(y)
        left, most = np.abs(r).sum(0), allowed(y)
        if np.all(left <= most):
            return y, left
        if steps >= STEPS:
            raise FloatingPointError(f"the joint chain over sites: {S} sites, {left.max():.0e} left after {steps} steps where {most.min():.0e} is needed")
        length = np.sqrt(dot(r, r))
        np.divide(r, np.where(length > 0, length, 1.0), out=V[0], casting="same_kind")
        H, goal = np.zeros((D, rounds + 1, rounds)), np.maximum(most, 1e-3 * root * length)
        for j in range(rounds):
            upward(V[j], Z[j])
            w = apply(Z[j], V[j + 1])
            steps += 1
            for i in range(j + 1):
                H[:, i, j] = h = dot(V[i], w)
                w -= np.multiply(V[i], h, out=room)
            H[:, j + 1, j] = h = np.sqrt(dot(w, w))
            w /= np.where(h > 0, h, 1)
            if j % 3 == 2 or j == rounds - 1:               # the least-squares combination of the steps so far, and what it would leave
                target = np.zeros((D, j + 2, 1))
                target[:, 0, 0] = length
                Q, R = np.linalg.qr(H[:, :j + 2, :j + 1])
                diagonal = np.einsum("dii->di", R)
                R[:, range(j + 1), range(j + 1)] = np.where(np.abs(diagonal) > 1e-300, diagonal, 1.0)
                c = np.linalg.solve(R, Q.swapaxes(1, 2) @ target)
                if np.all(np.sqrt(((target - H[:, :j + 2, :j + 1] @ c) ** 2).sum((1, 2))) * root <= goal):
                    break
        for i in range(j + 1):
            y += np.multiply(Z[i], c[:, i, 0].astype(np.float32), out=room)


def _passage(moves: _Moves, hit, years) -> np.ndarray:
    """(2**S, D): the chance of being hit within `years` from each state of a chain that `hit` (2**S, D) takes out of it
    (`moves` was made with `leaving=hit`): the integral over time of expm(Q t) hit, as a sum over the number of moves of a
    chain that moves at one rate everywhere. Every term is positive; what is left out adds up to less than `TAIL`."""
    fast = moves.out.max(0)
    fast = np.where(fast > 0, fast, 1.0) * (1 + 1e-9)
    mean = fast * years
    count = np.arange(int(mean.max() + 9 * math.sqrt(mean.max()) + 40))
    more = pdtrc(count[:, None], mean)                      # (counts, D) chance of more than so many moves
    terms = np.flatnonzero((mean - np.cumsum(more, axis=0)).max(1) <= TAIL)     # each term is at most `more`, and all of them add up to `mean`
    terms = int(terms[0]) + 1 if len(terms) else len(count)
    stay, into, back = 1 - moves.out / fast, [h / fast for h in moves.into], moves.back / fast
    everything, whole = None if moves.everything is None else moves.everything / fast, [(at, X, rate / fast) for at, X, rate in moves.whole]
    v, out = hit / fast, np.zeros(hit.shape)
    new, room, half = np.empty(hit.shape), np.empty(hit.shape), np.empty((moves.N >> 1) * moves.D)
    for j in range(terms):
        out += np.multiply(v, more[j], out=room)
        np.multiply(v, stay, out=new)
        for a, h in enumerate(into):
            have, get, flow = moves.fold(v, a), moves.fold(new, a), half.reshape(h.shape)
            get[:, 0] += np.multiply(have[:, 1], h, out=flow)
            get[:, 1] += np.multiply(have[:, 0], back[a], out=flow)
        if everything is not None:
            new += np.multiply(everything, v[0], out=room)
        for at, X, rate in whole:
            have, get = moves.person(v, at, X), moves.person(new, at, X)
            for u in range(1, 1 << X):
                get[:, u] += have[:, 0] * rate[u]
        v, new = new, v
    return out
