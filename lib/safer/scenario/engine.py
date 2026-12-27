"""Scenario model, the group arithmetic: what a small named group does with the infections its members bring.

A scenario names a group of at most six people: you (member 0), your ongoing partners and theirs. For one
infection and every parameter draw at once, this module takes the group's rates as plain arrays and returns
what reaches you. It knows nothing of the population: `run.py` turns a scenario and the network model's
solved rates into the `GroupRates` and `Seed` below, and the tests use made-up rates.

Three chains, all continuous-time Markov chains over which named people are infected:

    reach chain   One infection (a seed: a named person's site) is put into the group and nothing more
                  arrives. You are not a state: the chain stops (HIT) when anyone infects you, or dies out.
                  `reach` is the chance that it stops at you, `carry` what the established part of the group
                  holds on the day a new partnership opens a way to you, `path_product` the first-order
                  figure a table could give. A pair gives h / (h + rho) = x / (1 + x), x = hazard x duration.
    replay        The same chain for an infection that lasts (HSV-2, HIV, hepatitis B, HPV), run through the
                  group's history: each partnership has an age, and between two ages the set of partnerships
                  is fixed. `replay` gives, for each seed, the chance that you have not been reached by
                  today and the chance that you are within the read-out period; `year_risk` combines seeds
                  and the patterns of who is protected; `backdate` gives what a person carried on entering and
                  `carried` what that makes them carry today.
    joint chain   Everyone, you included, with everyone's outside partners on: 2**n states. `stationary`
                  (infections per calendar year, time infected, the overlap index), `today` (who is infected
                  today, given that you are not) and `first_passage` (the chance that you are infected at
                  least once within a year, given that you are uninfected today).

Conventions, everywhere:

    draws      D is the last axis of every rate. Generators are built as (draws, states, states), in blocks of
               `CHUNK` draws where they are large.
    members    0 is you. A set of members is a bitmask with bit i for member i.
    people     Apart from a live seed, which keeps its site, an infected person is one state, with rates
               lumped over sites by `site_weights`.
    hazards    eta[i, l] and Seed.h[i] are hazards a year into member i. They are 0 where there is no
               partnership; `age` says which partnerships exist (nan where there is none) and how old each is.
               A partnership of age 0 is new, any other is established.
    telling    With `tell`, a diagnosis of anyone (rate delta, part of the removal rate rho) clears everyone.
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

from collections import namedtuple
from dataclasses import dataclass, replace

import numpy as np
from scipy.linalg import expm

CHUNK = 1000        # draws per block where a generator is held for every draw: (1000, 64, 64) is 33 MB
LONGEST = 10.0      # years of history the replay takes in one matrix exponential (`replay`)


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

    def __post_init__(self):
        n, D = self.rho.shape
        shapes = {"eta": (n, n, D), "rho": (n, D), "delta": (n, D), "age": (n, n), "inflow": (n, D), "prior": (n, D)}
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


def _block(press, rho, delta, tell, seed=None) -> _Block:
    """The ordinary block of the reach chain (states: the non-empty sets of infected members other than you, the
    set with bitmask m at position (m >> 1) - 1), or with `seed = (member j, h (n, D), rho (D,), delta (D,))` that
    seed's block (states: the seed alive and a set of infected members without you and j, in increasing bitmask
    order, so "the seed alone" is state 0). `press` is `_pressure` of the hazards in force."""
    n, D = rho.shape
    n_ordinary = (1 << (n - 1)) - 1
    states = list(range(2, 1 << n, 2)) if seed is None else [m for m in range(0, 1 << n, 2) if not m & (1 << seed[0])]
    at = {m: a for a, m in enumerate(states)}
    N = len(states)
    Q, hit, ext = np.zeros((D, N, N)), np.zeros((D, N)), np.zeros((D, N))
    down = None if seed is None else np.zeros((D, N, n_ordinary))
    unfound = rho - delta if tell else rho                  # (n, D) rate at which a member's infection ends and nobody else is treated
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
    Q[:, np.arange(N), np.arange(N)] = -(Q.sum(2) + hit + ext + (0.0 if down is None else down.sum(2)))
    return _Block(Q, hit, ext, down)


def _solve(A, b) -> np.ndarray:
    """A x = b for every draw: A (D, N, N), b (D, N), x (D, N)."""
    return np.linalg.solve(A, b[..., None])[..., 0]


def _absorbed(rates, eta, seed=None, h=None, below=None):
    """The chance of reaching you from every state of one block of the reach chain with hazards `eta` (and `h` from
    the seed): the block and x (D, N). The ordinary block when `seed` is None; a seed's block needs `below`, the
    ordinary block's x."""
    press = _pressure(eta)
    if seed is None:
        block = _block(press, rates.rho, rates.delta, rates.tell)
        return block, _solve(-block.Q, block.hit)
    block = _block(press, rates.rho, rates.delta, rates.tell, (seed.member, h, seed.rho, seed.delta))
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
    _, below = _absorbed(rates, rates.eta)
    return np.clip(np.stack([_absorbed(rates, rates.eta, seed, seed.h, below)[1][:, 0] for seed in rates.seeds]), 0.0, 1.0)


def reach_lumped(rates: GroupRates) -> np.ndarray:
    """(n, D): the reach of an infection in member j taken as one state, with j's lumped rates in place of a
    seed's (row 0, you, is 0). For a person with one compartment it is `reach` of that person's seed; the
    difference otherwise is what lumping does to the joint chain's figures."""
    out = np.zeros((rates.n, rates.D))
    if rates.n > 1:
        _, below = _absorbed(rates, rates.eta)
        for j in range(1, rates.n):
            out[j] = below[:, (1 << (j - 1)) - 1]                 # the ordinary state "only j infected"
    return np.clip(out, 0.0, 1.0)


def carry(rates: GroupRates) -> np.ndarray:
    """(S, D): for each seed of a person with an established partnership, what one unit of that seed's inflow has
    left in the established part of the group on the day the new partnerships begin, counted by the reach that
    only the new partnerships open:

        sum over states of  (expected time the chain WITHOUT the new partnerships spends there, started from the seed)
                            x (reach from there with the new partnerships - reach from there without them)

    To first order in the inflows. With `tell` it is signed: a new partner who is diagnosed quickly gets the
    group treated, and where you are in the established part the figure can be negative, even below minus the seed's
    reach. That is not the size of what telling does: the term taken off assumes that the established part goes
    on as it was. Without `tell`, a partnership more can only add reach, and it is at or above 0. It is 0 where no
    partnership is new, and for a seed of someone all of whose partnerships are new (they were not in the group
    before the day)."""
    out = np.zeros((len(rates.seeds), rates.D))
    old = rates.age > 0
    if not out.size or not (rates.age == 0).any() or not old.any():
        return out
    eta_old = rates.eta * old[:, :, None]
    _, below = _absorbed(rates, rates.eta)
    ordinary, below_old = _absorbed(rates, eta_old)
    for s, seed in enumerate(rates.seeds):
        if not old[seed.member].any():
            continue
        _, x = _absorbed(rates, rates.eta, seed, seed.h, below)
        block, x_old = _absorbed(rates, eta_old, seed, seed.h * old[:, seed.member, None], below_old)
        start = np.zeros(x.shape)
        start[:, 0] = 1.0
        time_seed = _solve(-block.Q.swapaxes(1, 2), start)                                         # (D, Ns) years in each state of the seed's block
        time_ordinary = _solve(-ordinary.Q.swapaxes(1, 2), (time_seed[:, None, :] @ block.down)[:, 0])   # (D, No) and of the ordinary block
        out[s] = (time_seed * (x - x_old)).sum(1) + (time_ordinary * (below - below_old)).sum(1)
    return out if rates.tell else np.maximum(out, 0.0)


def path_product(rates: GroupRates) -> np.ndarray:
    """(S, D): for each seed, the sum over simple paths from its person to you of the product along the path of
    h / (h + rho), the chance that each person in turn passes it on before their own infection ends; at most 1.
    A pair's reach exactly. On longer paths it leaves out second chances (a relay who clears it and is infected
    again by a source that outlasts them) and ignores telling."""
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

    `rates.tell` and the deltas are not read: telling acts on curable infections only. The surviving share is read
    from the states that survive and renormalised at the end of every stretch, never formed as one minus the
    reached share, so a risk given "not reached so far" keeps its digits when almost nobody is unreached. That holds
    only while the exponential of a stretch is itself accurate to a share of each entry. Over some decades (from 30
    years in made-up pairs) it is accurate to about 1e-16 of the total only, and a surviving share near that is lost
    or comes out negative. So a stretch longer than `LONGEST` is worked in equal pieces. Where nothing survives a
    single piece in double precision (a hazard beyond about 70 a year over ten years), FloatingPointError."""
    S, D, n = len(rates.seeds), rates.D, rates.n
    out = {name: np.zeros((S, D)) for name in ("logV0", "K", "A0", "A1")}
    quiet = np.zeros((n, D))
    n_ordinary = (1 << (n - 1)) - 1
    for s, seed in enumerate(rates.seeds):
        j = seed.member
        n_seed = 1 << (n - 2)
        N = n_seed + n_ordinary + 2                         # the seed's block, the ordinary block, HIT, nobody infected
        HIT = N - 2
        # History is cut where the seed's person entered and wherever a partnership began after that; then the read-out.
        starts = {float(a) for a in rates.age[rates.age > 0] if a < seed.entered} | ({float(seed.entered)} if seed.entered > 0 else set())
        starts = sorted(starts, reverse=True)
        stretches = []                                      # (began this long ago, lasts)
        for a, b in zip(starts, starts[1:] + [0.0]):
            pieces = int(np.ceil((a - b) / LONGEST))
            stretches += [(a - piece * (a - b) / pieces, (a - b) / pieces) for piece in range(pieces)]
        stretches.append((0.0, years))
        for sl in _blocks(D, chunk):
            c = sl.stop - sl.start
            v = np.zeros((c, N))                            # stock: the chain's state given the seed was there on entering and you are unreached
            v[:, 0] = 1.0
            w = np.zeros((c, N))                            # flow: expected time in each state per unit of inflow since entering; HIT counts reaches
            for began, lasts in stretches:
                on = rates.age >= began
                press = _pressure((rates.eta * on[:, :, None])[..., sl])
                ordinary = _block(press, rates.rho[:, sl], quiet[:, sl], False)
                block = _block(press, rates.rho[:, sl], quiet[:, sl], False, (j, (seed.h * on[:, j, None])[:, sl], seed.rho[sl], quiet[0, sl]))
                # One more state, a source that feeds "the seed alone" at rate 1 and never empties: its row of the
                # exponential is the integral of expm(Q u) from the start state, which is what the flow adds.
                G = np.zeros((c, N + 1, N + 1))
                G[:, :n_seed, :n_seed], G[:, :n_seed, n_seed:HIT] = block.Q, block.down
                G[:, :n_seed, HIT], G[:, :n_seed, HIT + 1] = block.hit, block.ext
                G[:, n_seed:HIT, n_seed:HIT] = ordinary.Q
                G[:, n_seed:HIT, HIT], G[:, n_seed:HIT, HIT + 1] = ordinary.hit, ordinary.ext
                G[:, N, 0] = 1.0
                E = expm(G * lasts)
                v = (v[:, None, :] @ E[:, :N, :N])[:, 0]
                w = (w[:, None, :] @ E[:, :N, :N])[:, 0] + E[:, N, :N]
                if began > 0:
                    v[:, HIT] = 0.0                         # the reached share is dropped, not subtracted: what is left keeps its digits
                    unreached = v.sum(1)
                    if not np.all(unreached >= np.finfo(float).tiny):
                        raise FloatingPointError(f"replay: in some draw nothing is left unreached after {lasts:g} years of the seed at member {j}, "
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
# The joint chain
# ------------------------------------------------------------------------------------------------------------------

def _joint(press, rho, delta, inflow, tell) -> np.ndarray:
    """(D, 2**n, 2**n) generator of the joint chain: state m is the set of infected members (bit i for member i,
    so you are bit 0), everyone's outside partners on."""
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
    Q[:, np.arange(M), np.arange(M)] = -Q.sum(2)
    return Q


def _pi(eta, rho, delta, inflow, tell) -> np.ndarray:
    """(2**n, D) stationary distribution of the joint chain: pi Q = 0 with one balance equation replaced by sum(pi) = 1."""
    n, D = rho.shape
    M = 1 << n
    pi = np.empty((M, D))
    one = np.zeros((M, 1))
    one[-1] = 1.0
    for sl in _blocks(D):
        Q = _joint(_pressure(eta[..., sl]), rho[:, sl], delta[:, sl], inflow[:, sl], tell)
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
    pi = _pi(rates.eta, rates.rho, rates.delta, rates.inflow, rates.tell)
    free = np.arange(0, M, 2)
    per_year = (pi[free] * (rates.inflow[0] + _pressure(rates.eta)[free, 0])).sum(0)
    infected = np.stack([pi[(np.arange(M) >> i) & 1 == 1].sum(0) for i in range(n)])
    with np.errstate(divide="ignore"):
        omega = pi[1:].sum(0) / pi[0]
    return {"pi": pi, "per_year": per_year, "omega": omega, "infected": infected}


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
        pi = _pi(rates.eta, rates.rho, rates.delta, rates.inflow, rates.tell)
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
        part = np.ix_(piece, piece)
        among = _pi((rates.eta * old[:, :, None])[part], rates.rho[piece], rates.delta[piece], rates.inflow[piece], rates.tell)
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
        Q = _joint(_pressure(rates.eta[..., sl]), rates.rho[:, sl], rates.delta[:, sl], arrives[:, sl], rates.tell)
        among, hit = Q[:, free][:, :, free], Q[:, free, free + 1]          # the states with you uninfected; the rate at which each infects you
        if years is None:
            out[sl] = (start[1:, sl].T * _solve(-among[:, 1:, 1:], hit[:, 1:])).sum(1)
        else:
            G = np.zeros((among.shape[0], T + 1, T + 1))                   # the last state is "you have been infected", read as it is
            G[:, :T, :T], G[:, :T, T] = among, hit
            out[sl] = (start[:, sl].T * expm(G * years)[:, :T, T]).sum(1)
    return np.clip(out, 0.0, 1.0)
