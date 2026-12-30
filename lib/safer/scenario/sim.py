"""Scenario model, the check: one infection in one named group, simulated person by person and event by event.

`engine` follows a group with rates: a partnership is a smooth hazard, an infected person is one state that ends at its
mean rate, and a test has no date. This module follows the same group with things that happen. It shares the engine's
inputs (what `ScenarioRun` hands over: `extract`) and none of its arithmetic, and produces no headline number.

    encounters     each partnership has them on dates. At each, every uninfected site of either person is infected with
                   the chance that one encounter with the partner's infected sites gives
    infections     one state for each site of each person, with a course of its own (`_Group.catch`): it shows symptoms,
                   and is treated some days later, or it is silent; it may clear by itself before it is found
    tests          on dates, every so many days from a day of the person's own (`SimOptions.tests`), and each finds a
                   silent infection with the test's sensitivity. Whether a person's routine tests look at a site is a
                   fixed trait of the person, as in the population model, not a chance at each test
    treatment      a diagnosis, by symptoms or by a test, clears the site it was made at and leaves the person's other sites as
                   they are, as in the population model, where each site has a course of its own (`treats="site"`)
    notification   with `tell` true, a diagnosis of one person clears every site of everyone the same day. In between nobody being notified and
                   that, people notify their partners, who notify theirs, and go, or don't go, to be seen: the process of docs/scenario_model.md,
                   "Partners notifying each other", whose steps are numbered as here. For the curable infections, in the "full" process each message, visit and result has its
                   day (`_Group.diagnosis`), and it departs from those steps in two ways: an infection found because of a notice is a
                   diagnosis like any other, with a notice of its own (against 14), and sites found at one moment give one notice (against 6)
    HIV            has tests on dates too: a person's first test that comes a window period or more after the infection finds it, and
                   someone who never tests is diagnosed after a random time. A diagnosis is for good: the person passes nothing on and can't catch it again (18). The same holds for someone who knows of their HIV when
                   they join. What follows a diagnosis happens at that moment, in the "full" process too (17), and someone found because of a notice notifies
                   every partner of their own diagnosis, as anyone diagnosed with HIV does (16).
                   Under a run's other settings of `lasting` nobody has such tests: HIV then ends at the run's constant rate, if at all, and can be caught again

Two modes. "seed" puts one infection into the group, lets nothing more arrive and counts how often it reaches you: the
engine's `reach`, or for a lasting infection its replay of the group's history. "path" follows the whole group with
everyone's outside partners on, for what the joint chain gives: your infections a year, the share of time you are
infected, and first passage.

A path is one of two things, as the run's `start` is. Where the group's beginning is described (`spec["start"]`), it is lived through many
times: each person comes in on the day of their first partnership, infected at each site or not by chance, and the group lives to
today and a year on. Mode "seed" then also lives through it with nobody's outside partners, for how often something brought on joining
reaches you after today. Where it is not, one group is followed for thousands of years.

Each of the differences from the chain can be switched off, to name the one a disagreement comes from:

    course="exponential"    each infection ends at the constant rate the chain uses
    encounters="smooth"     no encounters: each site is infected at the chain's hazard, encounters a year x log-escape.
                            ("poisson" is something else: encounters at random times, each still with its own chance)
    treats="person"         a diagnosis clears the whole person, as it does in the chain, where a person is one state
    `lumped`                the group built from the chain's own arrays, each person one state
    process="short"         what follows a diagnosis as the arithmetic has it, by the document's steps: all of it at the moment of the diagnosis,
                            a find because of a notice starting no notice of its own, and each body site diagnosed by itself

With the first two, `lumped` is the joint chain in law. With the first three and the sites kept, what is left is lumping alone.

Random numbers are drawn for a stretch of time before anything is simulated in it: a transmission is decided by its
encounter's own number and an infection's course by numbers of the event that started it. So two runs of a path with one
seed that differ only in their test dates have the same arrivals and the same luck at every encounter, and nothing is
spent on encounters that cannot matter: the next one that transmits is looked up. Times are in years, and today is 0.
Notification has random numbers of its own, which follow from the infection that was found (`_Group.notice_of`). So a run in which nobody is notified is
the run without notification, and two runs of a path that differ only in what follows a diagnosis have everything else in common, the luck of a
notice too where both have it. `waiting` compares such runs.

Two things it does not check:

    carried on joining      what someone brings to a new partnership starts a fresh course on the day, as the chain has it. An
                            infection found in progress is more often a silent one, or partly through its wait for
                            treatment; in the one case tried that moved the chance of passing it on by about 10%, either way.
                            For HIV with tests on dates, a course that starts on the day lasts as long on average as the arithmetic has it: a
                            window and half an interval between tests. An infection in progress would be found in less, 0.5 to 0.7
                            of that time. For someone who never tests it makes no difference
    traits over a path      the people of a path change every `LIFE` years, and an infection that is running then keeps the course
                            of the person who caught it. Where only a share of people's tests look at a site this overstates
                            the time infected: by 2% for infections of 2,000 days, by less in proportion for shorter ones
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, replace
from types import SimpleNamespace

import numpy as np

from ..model import CURABLE, HPV_TYPES
from . import describe
from .notification import notices_for, three_values
from .run import ERA

LIFE = 50.0             # years of a path after which people's fixed traits, test days and encounter days are drawn again
BURN_IN = 2             # stretches of LIFE left out at the start of a path, which starts with nobody infected
GRID = 0.5              # years between the moments of a path at which it is asked whether an infection follows within a year
SPACING = 2.0           # years between the days on which a new partnership is begun, for first passage
BLOCK = 2.0             # years for which encounters are drawn at a time while one outbreak is followed
BATCHES = 50            # stretches of equal length a path is cut into for its standard errors
FAILS = 991             # a stream of its own for whether a course of treatment works, out of the luck of the infection it covers
CHOICES = {"mode": ("seed", "path"), "encounters": ("regular", "poisson", "smooth"), "tests": ("staggered", "together", "alternating"),
           "course": ("dated", "exponential"), "treats": ("site", "person"), "process": ("full", "short"),
           "delays": (None, "usual", "lowest", "highest", "none")}


@dataclass(frozen=True)
class SimOptions:
    """How one infection in one group is simulated. The defaults are the simulation as it is meant; `encounters`, `course` and `treats`
    also have the chain's way of doing each thing, for finding out what a disagreement comes from (see the top of this file)."""
    mode: str = "seed"              # "seed": one infection present at the start, nothing arrives, you uninfected; many replicates
                                    # "path": the whole group with everyone's arrivals, you included; one long path
    replicates: int = 5000          # mode "seed": for each seed. Mode "path": the groups followed from the day they began; or, where that day is
                                    # not described and a partnership is new, the days on which it is begun
    enough: int | None = 2000       # mode "path": stop after this many infections of you; None: only at `path_years`. Stopping at a
                                    # count gives rates that are a little too high (2 to 3% at 400, under 1% at 4,000)
    path_years: float = 100_000.0   # mode "path": the longest path. With `enough=None` two runs cover the same years
    years: float = 1.0              # mode "seed", lasting infections: the read-out period, from today
    encounters: str = "regular"     # "regular": evenly spaced, each partnership from its own random day | "poisson":
                                    # at random times | "smooth": none, the chain's hazard
    tests: str = "staggered"        # "staggered": each person from their own random day | "together": the same days |
                                    # "alternating": evenly offset among those who test
    course: str = "dated"           # how an infection ends: "dated": symptoms, clearance and tests | "exponential": the chain's constant rate
    treats: str = "site"            # what a diagnosis clears without `tell`: the "site" it was made at | the "person", every site
    process: str = "full"           # what follows a diagnosis where people notify: the "full" process | the "short" one of the arithmetic, which has no days
    delays: str | None = None       # the days between its steps: "usual" | "lowest" | "highest" | "none", all on one day | None: those of the
                                    # scenario's setting, the usual ones for *usual* and the highest for *poor*
    pause: bool = True              # whether someone who was notified and will go to be seen has no sex in the group until they are treated or cleared
    seed: int = 1

    def __post_init__(self):
        wrong = wrong_options(**asdict(self))
        if wrong:
            raise ValueError("; ".join(wrong))


def wrong_options(**settings) -> list[str]:
    """What is wrong with the values of these fields of `SimOptions`, as messages; `describe.validate` asks the same of an input's levels."""
    wrong = [f"{name}={x!r}: one of {CHOICES[name]}" for name, x in settings.items() if name in CHOICES and x not in CHOICES[name]]
    whole = lambda x: isinstance(x, int) and not isinstance(x, bool)
    for name, x in settings.items():
        if name in ("replicates", "enough") and not (whole(x) and x > 0) and not (name == "enough" and x is None):
            wrong.append(f"{name}={x!r}: a positive whole number" + (", or None" if name == "enough" else ""))
        elif name in ("years", "path_years") and not (describe._number(x) and x > 0):
            wrong.append(f"{name}={x!r}: a positive number of years")
        elif name == "seed" and not (whole(x) and x >= 0):
            wrong.append(f"seed={x!r}: a whole number from 0 up")
        elif name == "pause" and not isinstance(x, bool):
            wrong.append(f"pause={x!r}: true or false")
    return wrong


# ------------------------------------------------------------------------------------------------------------------
# What the simulation is given
# ------------------------------------------------------------------------------------------------------------------

def extract(run, scenario, k: str, draw: int) -> dict:
    """Infection k in a scenario's named group at one parameter draw, as numbers, lists and small arrays: a few
    kilobytes to hand to a worker process, with no population behind them. People are numbered as in
    `ScenarioRun.group_rates`, you first; i and j are people, x and y their sites.

        n, sites[i]                 the people, and each one's compartments
        T1[(i, j)]                  (X_i, X_j) the chance that in one encounter site y of j infects site x of i, with the
                                    partnership's condoms, i's own doxyPEP and PrEP, and what is known of j's infection; 0 if i
                                    is known to have it already
        alternatives[i]             for someone on HIV treatment [(chance, scale), ...]: untreated, as T1 has it, or suppressed, with
                                    the log of each chance of escaping their infection times `scale` (1 or less). None for everyone else
        encounters[(i, j)], age[(i, j)]    a year; and the years the partnership has existed (one entry a pair, i < j)
        nat[i][x]                   (days an infection lasts untreated, chance of symptoms, days from symptoms to treatment, test
                                    sensitivity); for a lasting infection the days until it ends as a source and nothing else
        interval[i], covers[i][x], asked[i]    days between routine tests or None; the chance that i's routine tests look at site
                                    x; days between the tests asked for by someone whose routine tests do not (trichomoniasis)
        mean[i][x]                  (years an infection lasts, chance that it ends in a diagnosis) as the chain takes them, treatment
                                    that fails folded in (`ScenarioRun._with_failure`)
        works[i]                    the chance that a course of treatment given to i clears what it covers, at every site of theirs at once;
                                    1 where treatment always works. With `course="dated"` it is a coin at each treatment, and the diagnosis
                                    behind a failed one still goes round, which is what `mean` cannot hold
        inflow[i][x]                infections a year from i's outside partners. Yours are the any-site rate the chain has,
                                    shared among your sites as the site rates are: one outside infection is one event
        prior[i][x]                 the chance that i carries it on the day all their partnerships begin, if they are new
        start[i][x]                 the chance that i carried it on the day of their first partnership, if that was before today, else 0; `start`
                                    is None if the group is taken to have lasted for ever (the run's `start`) or the infection has no joint chain,
                                    but for HIV with tests on dates it is always given
        protected[i]                the chance that i is protected by vaccination; 0 for you: results are for someone who is not
        aware[i]                    only in HIV with tests on dates: the chance that i has HIV on joining and knows of it, beside the chance in `prior` or `start` that they
                                    have it and don't. 0 for everyone since 28 December 2026: nobody in a named group has HIV without having said so
                                    (`ScenarioRun._nobody_keeps_a_diagnosis_quiet`). The engine and this simulation still take any figure, and the tests give them their own
        tell                        False: nobody is notified | True: a diagnosis of one treats everyone the same day | the numbers of `_notification`, where people
                                    notify as *poor* or *usual* has it; False then for an infection that notices are not about (herpes, hepatitis B,
                                    HPV). For HIV the numbers with True as well, every chance 1
        lasting                     whether partnerships' ages matter (the group's history is followed)
        window                      only in HIV with tests on dates: the days after an infection in which a routine test misses it. `interval` then has the
                                    days between the person's tests, and `mean` the years to a diagnosis on average: infinite for someone whose
                                    HIV is known already, and so is never found
        seeds                       [(member, site number)] for mode "seed": every site of every named person
        scenario, infection, draw   the last seeds the random numbers, beside `SimOptions.seed`

    HIV has tests on dates where the run follows a diagnosis for good (`lasting="history"`), whether or not anyone is notified.

    Refuses what `ScenarioRun.group_rates` refuses. (`run` is a `ScenarioRun` of either calculation.) What the run makes of notification is not read: the
    rates are asked for as if nobody were notified."""
    sc = run._scenario(scenario)
    treated = run.on_treatment(sc, k)
    run._asked(sc, k, tuple((j, "untreated") for j in treated))              # refuses what cannot be followed
    rates, by_chance = run._rates(replace(sc, tell=False), k)["rates"], isinstance(sc.tell, describe.Notification)
    dated = k == "hiv" and run.lasting == "history"
    if k == "hiv" and run.lasting == "steady" and sc.tell is not False:
        raise ValueError(f"{sc.name}, hiv: tests on dates need the group's history, which lasting='steady' leaves out")
    nw, people, curable = run.network, sc.people, k in CURABLE
    sides = [describe.side_of(nw.ds, sc, p) for p in people]
    comps = run._population(sc.system).comps[k]
    at, number = (lambda x: float(x[draw])), {p.name: i for i, p in enumerate(people)}
    # what someone known to have the infection passes on, over what a partner who does not know would
    passes = lambda i, status: at(run._known_to_pass(sc, k, people[i], status))
    known = {i: passes(i, "untreated" if i in treated else run._known(p, k)) for i, p in enumerate(people) if run._known(p, k)}
    spec = dict(scenario=sc.name, infection=k, draw=int(draw), n=len(people), sites=[list(comps[side]) for side in sides], T1={}, encounters={}, age={}, nat=[],
                mean=[], works=[], interval=[], covers=[], asked=[], inflow=[], prior=[], start=[] if dated or (curable or k in HPV_TYPES) and run._from_today(sc) else None, protected=[],
                alternatives=[None] * len(people), tell=sc.tell is True, lasting=not curable and run.lasting != "steady")
    for ps in sc.partnerships:
        a, b = sorted((number[ps.a], number[ps.b]))
        spec["encounters"][a, b], spec["age"][a, b] = at(run._encounters(sc.system, ps)), float(describe.age(ps))
        for i, j in ((a, b), (b, a)):
            strategy, scale = run._edge_of(sc, ps, people[i], people[j])
            escape = run._one_encounter(k, sc.system, sides[i], strategy, scale, run._profile(sc, people[i]), False)
            spec["T1"][i, j] = -np.expm1(escape[..., draw] * (0.0 if i in known else known.get(j, 1.0)))
    for i in treated:
        share = at(nw.g("hiv_on_treatment_suppressed_share", k, ERA))
        spec["alternatives"][i] = [(1 - share, 1.0), (share, passes(i, "suppressed") / known[i])]
    for i, (p, side) in enumerate(zip(people, sides)):
        brings, sites = run._brings(sc, k, p), comps[side]
        # your own rate is the any-site rate the chain has, shared among your sites as the partners you meet (`who`) infect them
        lam = run._your_inflow(sc, k, rates.inflow[0])[:, draw] if i == 0 else brings["lam"][:, draw]
        if curable:
            dur, det = run._course(k, sc.system, side, p.routine)
            spec["nat"].append([tuple(map(at, nw.natural_history(k, sc.system, side, x, ERA))) for x in sites])
            spec["mean"].append([(at(years), at(found)) for years, found in zip(dur, det)])
            spec["works"].append(at(run._works(sc, k, p)[0]) if run.treatment_fails else 1.0)
            interval, covers, asked = _tests_of(run, sc, k, side, p.routine)
        else:
            years = 1 / at(rates.rho[i]) if rates.rho[i, draw] > 0 else math.inf
            spec["nat"].append([(365 * years, 0.0, 0.0, 0.0)] * len(sites))
            spec["mean"].append([(years, 0.0)] * len(sites))
            spec["works"].append(1.0)
            interval, covers, asked = run._spec(p.routine)["testing_interval_days"] if dated and years < math.inf else None, [None] * len(sites), None
        spec["interval"].append(None if interval is None else float(interval))
        spec["covers"].append([1.0 if c is None else at(c) for c in covers])
        spec["asked"].append(None if asked is None else float(asked))
        spec["inflow"].append(lam.tolist())
        spec["prior"].append(brings["prior"][:, draw].tolist())
        if spec["start"] is not None:
            before = any(p.name in (ps.a, ps.b) and describe.age(ps) > 0 for ps in sc.partnerships)
            spec["start"].append((brings["prior"][:, draw] if before else np.zeros(len(sites))).tolist())
        spec["protected"].append(at(brings["immune"]) if i > 0 else 0.0)
    spec["seeds"] = [(j, x) for j in range(1, spec["n"]) for x in range(len(spec["sites"][j]))]
    if curable and by_chance:
        spec["tell"] = _notification(run, sc, draw, [[sensitivity for *_, sensitivity in own] for own in spec["nat"]])
    if dated:
        # nobody in a named group has HIV without having said so (`ScenarioRun._nobody_keeps_a_diagnosis_quiet`)
        spec["window"], spec["aware"] = at(nw.g("hiv_test_window_days", "hiv")), [at(run._nobody_keeps_a_diagnosis_quiet(sc, p)) for p in people]
        if sc.tell is not False:
            sure = [[float((min(i, j), max(i, j)) in spec["encounters"]) for j in range(spec["n"])] for i in range(spec["n"])]
            chances = _notification(run, sc, draw, None) if by_chance else dict(onward=sure, care=sure)
            # the diagnosed person always notifies (16); nobody is treated without a test, which finds HIV however recent it is (17), but not what is known
            spec["tell"] = dict(notified=sure, onward=chances["onward"], care=chances["care"], at_once=0.0, finds=[[float(years < math.inf) for years, _ in own] for own in spec["mean"]])
    return spec


def notification_delays(run) -> tuple:
    """The days between the steps of notification, each (lowest, usual, highest), from the dataset's rows: from a diagnosis to the notice, from the notice
    to being seen, and from a test to its result and treatment."""
    return tuple(three_values(run, name) for name in ("days_to_notice", "days_notice_to_seen", "days_test_to_treatment"))


def _notification(run, sc, draw, finds) -> dict:
    """How people notify in a scenario, at one draw. i, who notifies, comes before j, who is notified:

        notified[i][j]  the chance that i notifies j of i's own diagnosis; onward[i][j], of someone else's
        care[i][j]      the chance that j goes to be seen, having heard it from i
        at_once         the chance that a direct partner who is seen is treated without waiting for a result
        finds[j][x]     the chance that a test taken because of a notice finds an infection of site x of j: the test's sensitivity there
        delays          {"lowest" | "usual" | "highest": the three delays of `notification_delays`, in days}; own: which of them are the setting's"""
    notices = notices_for(run, sc)
    return dict(notified=notices.notified[..., draw].tolist(), onward=notices.onward[..., draw].tolist(), care=notices.care[..., draw].tolist(), at_once=float(notices.at_once[draw]),
                finds=finds, delays=dict(zip(("lowest", "usual", "highest"), zip(*notification_delays(run)))), own="highest" if sc.tell.setting == "poor" else "usual")


def _tests_of(run, sc, k, side, routine) -> tuple:
    """(days between routine tests or None, [for each site the share (D,) of people with this routine whose routine tests
    find infection k there, or None for all], days between the tests the rest ask for): the inputs of `ScenarioRun._course`,
    before it takes their mean."""
    nw, sites = run.network, run._population(sc.system).comps[k][side]
    if describe.routine_kind(nw.ds, routine) == "behaviour":
        return nw.net["behaviours"][routine]["testing_interval_days"], [nw.test_coverage(k, sc.system, side, x, ERA, routine) for x in sites], None
    spec, system = run._spec(routine), nw.net["systems"][sc.system]
    interval, panel = spec["testing_interval_days"], nw.model.test_share(k, ERA, nw.host(sc.system, side))
    if panel is not None:
        return interval, [panel] * len(sites), spec.get("trich_test_interval_days")
    usual = isinstance(routine, describe.Prevention) and routine.swabs == "usual" and interval is not None and nw.opt.partial_swabs
    some = system.get("partial_swab_sites", []) if usual else []
    share = lambda: nw.g(f"swab_share_{'routine' if spec['prep'] == 'none' else 'prep_care'}", era=ERA, population=system["sides"][side]["partner_pool"])
    return interval, [share() if x in some else None for x in sites], None


def lumped(rates, draw: int, *, lasting: bool = False, start=None) -> dict:
    """The same group with each person one state, from the arrays the chain is given (`engine.GroupRates`) at one draw: a
    spec for `course="exponential"` and `encounters="smooth"`, with which the simulation has the chain's own rates. A
    partnership is given as many encounters a year as its larger hazard, and each the chance whose log-escape makes the hazard.
    `start` ((n, D), or None): what each person carried on the day of their first partnership, if that was before today."""
    n, at = rates.n, lambda x: float(x[draw])
    spec = dict(scenario="lumped group", infection="one state a person", draw=int(draw), n=n, sites=[["any"]] * n, T1={}, encounters={}, age={},
                nat=None, interval=[None] * n, covers=[[1.0]] * n, asked=[None] * n, inflow=[[at(x)] for x in rates.inflow], prior=[[at(x)] for x in rates.prior],
                start=None if start is None else [[at(x)] for x in start],
                protected=[0.0] * n, alternatives=[None] * n, tell=rates.tell, lasting=lasting, seeds=[(j, 0) for j in range(1, n)],
                mean=[[(1 / at(rho), at(delta) / at(rho)) if at(rho) > 0 else (math.inf, 0.0)] for rho, delta in zip(rates.rho, rates.delta)])
    for a in range(n):
        for b in range(a + 1, n):
            if not math.isnan(rates.age[a, b]):
                most = max(at(rates.eta[a, b]), at(rates.eta[b, a]))
                spec["encounters"][a, b], spec["age"][a, b] = most, float(rates.age[a, b])
                for i, j in ((a, b), (b, a)):
                    spec["T1"][i, j] = np.array([[-math.expm1(-at(rates.eta[i, j]) / most) if most > 0 else 0.0]])
    return spec


# ------------------------------------------------------------------------------------------------------------------
# The random numbers of a stretch of time, and the group that lives through it
# ------------------------------------------------------------------------------------------------------------------

def _people(spec, opt, rng) -> SimpleNamespace:
    """What stays with each person: `every[i][x]`, years between the tests that look at a site (None: never tested there),
    `day[i][x]`, one of the days on which they are tested, `immune[i]`, and `scale[i]`, of the log-escape from them. The same numbers are drawn whatever `opt.tests` is."""
    n = spec["n"]
    day, looks, vaccinated = rng.random(n), rng.random(n), rng.random(n)
    every = []
    for i in range(n):
        # one number a person: someone whose tests leave out one site that only some people's tests look at leaves out the others too
        days = [spec["interval"][i] if spec["interval"][i] is not None and looks[i] < c else spec["asked"][i] for c in spec["covers"][i]]
        every.append([None if d is None else d / 365.0 for d in days])
    if opt.tests != "staggered":
        testers, common = [i for i in range(n) if any(d is not None for d in every[i])], day[0]
        for place, i in enumerate(testers):
            day[i] = common if opt.tests == "together" else (common + place / len(testers)) % 1.0
    scale = [1.0] * n
    for i, choices in enumerate(spec["alternatives"]):
        if choices:                     # a number is drawn for nobody else, so other groups keep the random numbers they had
            scale[i] = float(rng.choice([x for _, x in choices], p=[chance for chance, _ in choices]))
    return SimpleNamespace(scale=scale, every=every, day=[[None if d is None else float(day[i]) * d for d in every[i]] for i in range(n)],
                           immune=(vaccinated < np.array(spec["protected"])).tolist())


def _stretch(spec, opt, rng, start, stop, links, arrive) -> SimpleNamespace:
    """The dates from `start` to `stop`, with every random number they need:

        arrivals    [(time, person, site, numbers for the course)] in order: infections from the outside partners of `arrive`
        links       for each partnership in force (pairs (a, b)): the times of its encounters (from the day it began, where the
                    group's history is followed), and for a and for b the numbers that decide whether an encounter infects each
                    site, (X, M), and what course that infection takes, (3, X, M)

    With `encounters="smooth"` the times are those at which one site would be infected if every site of the partner were: they
    come at the sum of the sites' largest hazards, each belongs to one site (the numbers of the others are infinite, or above their largest hazard), and that
    site is infected if its number is below its hazard as the partner is, on the same scale (`_Group._chances`)."""
    arrivals = []
    for i in arrive:
        for x, rate in enumerate(spec["inflow"][i]):
            times = rng.uniform(start, stop, rng.poisson(rate * (stop - start)))
            arrivals += [(t, i, x, c) for t, c in zip(times.tolist(), rng.random((len(times), 3)).tolist())]
    arrivals.sort()
    drawn = []
    for a, b in links:
        begins, rate = max(start, -spec["age"][a, b]) if spec["lasting"] else start, spec["encounters"][a, b]
        length, (X, Y) = max(stop - begins, 0.0), [len(spec["sites"][i]) for i in (a, b)]
        if opt.encounters == "smooth":
            most = np.concatenate([-np.log1p(-spec["T1"][i, j]).sum(1) for i, j in ((a, b), (b, a))])
            up_to = most.cumsum()
            times = np.sort(begins + length * rng.random(rng.poisson(rate * up_to[-1] * length)))
            above = up_to[-1] * rng.random(len(times)) - (up_to - most)[:, None]
            luck = np.where(above >= 0, above, math.inf)
        else:
            if opt.encounters == "poisson":
                times = np.sort(begins + length * rng.random(rng.poisson(rate * length)))
            else:
                times = begins + (rng.random() + np.arange(math.ceil(rate * length) + 1)) / rate if rate > 0 else np.zeros(0)
                times = times[times < stop]
            luck = rng.random((X + Y, len(times)))
        course = rng.random((3, X + Y, len(times)))
        drawn.append((a, b, times, (luck[:X], course[:, :X]), (luck[X:], course[:, X:])))
    return SimpleNamespace(arrivals=arrivals, links=drawn)


class _Group:
    """Who is infected where, and until when. `ends[i][x]` is None for an uninfected site; `found[i][x]` says whether the
    infection there ends in a diagnosis, and `luck[i][x]` is a random number of its own, from which those of its notice follow. `spells` lists [from, to]
    for each time you were infected at some site.

    Where people notify, also what is still to come of it: `coming`, [(time, method, its arguments)] in the order in which they were set; and for each person
    `visit`, the visit to come as (whether they are seen as a direct partner, the notice they go for) or None; `waiting`, whether a
    result is to come; `paused`, whether they have no sex in the group; and `last`, the time of their last diagnosis.

    `hiv`: whether this is HIV with tests on dates; then `knows[i]`, whether person i has been diagnosed with it, which is for good, and `aware[i]`,
    the chance that they had been when they joined."""

    def __init__(self, spec, opt, links):
        self.spec, self.opt, self.people = spec, opt, None
        self.works = spec.get("works") or [1.0] * spec["n"]
        # with `course="exponential"` the rates of `mean` hold treatment that fails already, so there is no coin to toss
        self.fails = opt.course == "dated" and any(w < 1.0 for w in self.works)
        self.ends = [[None] * len(sites) for sites in spec["sites"]]
        self.found = [[False] * len(sites) for sites in spec["sites"]]
        self.luck = [[None] * len(sites) for sites in spec["sites"]]
        self.spells, self.events, n = [], 0, spec["n"]
        self.coming, self.visit, self.waiting, self.paused, self.last = [], [None] * n, [False] * n, [False] * n, [-math.inf] * n
        self.hiv, self.knows, self.aware = spec.get("window") is not None, [False] * n, spec.get("aware") or [0.0] * n
        self.notification = spec["tell"] if isinstance(spec["tell"], dict) else None
        if self.notification and not self.hiv:
            delays = opt.delays or self.notification["own"]
            self.days = [0.0] * 3 if delays == "none" else [days / 365.0 for days in self.notification["delays"][delays]]
        self.link(links)

    def copy(self, links) -> _Group:
        """The same people in the same state, with these partnerships in force and nothing counted yet."""
        new = _Group(self.spec, self.opt, links)
        new.people = self.people
        new.ends, new.found, new.luck = ([list(x) for x in of] for of in (self.ends, self.found, self.luck))
        new.coming, new.visit, new.waiting, new.paused, new.last, new.knows = map(list, (self.coming, self.visit, self.waiting, self.paused, self.last, self.knows))
        return new

    def link(self, links) -> None:
        """These partnerships are in force: `partners[i]`, those i has. `treated_with[i]`: whom a diagnosis of i treats where all are treated the same day, everyone
        joined to i through them."""
        self.partners = [sorted({*(b for a, b in links if a == i), *(a for a, b in links if b == i)}) for i in range(self.spec["n"])]
        self.treated_with = [{i} for i in range(self.spec["n"])]
        for a, b in links:
            both = self.treated_with[a] | self.treated_with[b]
            for i in both:
                self.treated_with[i] = both

    def sick(self, i) -> bool:
        """Whether person i is infected at any site."""
        return any(end is not None for end in self.ends[i])

    def catch(self, people, i, x, t, numbers) -> None:
        """Site x of person i is infected at time t. The infection's end is settled here: natural clearance, unless symptoms
        (which are treated after some days) or, for a silent one, the first routine test that finds it come before."""
        first, second, third = numbers
        self.people = people
        if self.hiv:                                            # it ends in nothing but a diagnosis
            years, every = self.spec["mean"][i][x][0], people.every[i][x]
            if self.opt.course == "exponential" or every is None:
                end = t + _exponential(second, years)
            else:
                day = people.day[i][x]
                end = day + (math.floor((t + self.spec["window"] / 365.0 - day) / every) + 1) * every
            found = end < math.inf
        elif self.opt.course == "exponential":
            years, diagnosed = self.spec["mean"][i][x]
            end, found = t + _exponential(second, years), first < diagnosed
        else:
            days, symptomatic, to_treatment, sensitivity = self.spec["nat"][i][x]
            end, seen, every = t + _exponential(second, days / 365.0), math.inf, people.every[i][x]
            if first < symptomatic:
                seen = t + to_treatment / 365.0
            elif every is not None and sensitivity > 0:
                missed = 0 if third < sensitivity else int(math.log1p(-third) / math.log1p(-sensitivity))
                day = people.day[i][x]
                seen = day + (math.floor((t - day) / every) + 1 + missed) * every
            found = seen < end
            end = min(end, seen)
        if i == 0 and not self.sick(0):
            self.spells.append([t, math.inf])
        self.ends[i][x], self.found[i][x], self.luck[i][x] = end, found, second

    def clear(self, i, sites, t) -> None:
        """These sites of person i are uninfected from time t on, whatever they were."""
        was = self.sick(i)
        for x in sites:
            self.ends[i][x] = None
        if i == 0 and was and not self.sick(0):
            self.spells[-1][1] = t

    # what follows a diagnosis where people notify; the numbers are the steps of the document

    def notice_of(self, who, luck) -> SimpleNamespace:
        """The notice that person `who` was diagnosed, with a random number for all that can come of it: whether i notifies j, and for each person whether they
        go, whether they are treated at once, what a test finds at each site, and what the notice of their own result follows from. The numbers
        come from `luck`, a number of the infection that was found, and from nothing else that happened."""
        rng, n = np.random.default_rng([self.opt.seed, self.spec["draw"], int(luck * 2 ** 53)]), self.spec["n"]
        return SimpleNamespace(who=who, notifies=rng.random((n, n)).tolist(), goes=rng.random(n).tolist(), at_once=rng.random(n).tolist(), luck=rng.random(n).tolist(),
                               finds=[rng.random(len(sites)).tolist() for sites in self.spec["sites"]])

    def diagnosis(self, who, t, luck) -> set:
        """Person `who` was diagnosed at time t, and has been treated (6). The notice of it arrives some days later (7). In the short process, and always for HIV, all that comes of it
        happens now: whoever goes is treated, or tested and cleared at the sites where something is found. That is no further notice (14), but for HIV: there
        whoever is found notifies in their turn (16). Returns the others whose state changed."""
        changed = set()
        if self.opt.process == "short" or self.hiv:
            notice = self.notice_of(who, luck)
            for j, (direct, goes) in self.hear(notice).items():
                if goes:
                    at_once = direct and notice.at_once[j] < self.notification["at_once"]
                    sites = range(len(self.ends[j])) if at_once else self.finds(j, notice)
                    self.treat(j, sites, t, whole=len(sites) > 0)
                    changed.add(j)
                    if self.hiv and sites:
                        changed |= self.diagnosis(j, t, self.luck[j][sites[0]])
        elif self.last[who] < t:                                # several sites found at one moment are one diagnosis
            self.coming.append((t + self.days[0], _Group._arrives, (self.notice_of(who, luck),)))
        self.last[who] = t
        return changed

    def hear(self, notice) -> dict:
        """{j: (whether the diagnosed person notified them, whether they go to be seen)} for everyone who hears it, by the partnerships of this
        day: step by step, the first at which each hears settling it (7 to 11)."""
        out, now = {}, [notice.who]
        while now:
            direct, through = now == [notice.who], {}
            chance = self.notification["notified" if direct else "onward"]
            for i in now:
                for j in self.partners[i]:
                    if j != notice.who and j not in out and notice.notifies[i][j] < chance[i][j]:
                        through.setdefault(j, []).append(i)
            for j, senders in through.items():
                out[j] = direct, notice.goes[j] < max(self.notification["care"][i][j] for i in senders)
            now = list(through)
        return out

    def finds(self, j, notice) -> list:
        """The infected sites of person j that a test taken now because of this notice finds (13)."""
        return [x for x, end in enumerate(self.ends[j]) if end is not None and notice.finds[j][x] < self.notification["finds"][j][x]]

    def failing(self, i, sites, luck=None) -> list | None:
        """Whether the one course of treatment that covers these sites of person i fails, as the numbers for following each of them on if it did,
        or None if it works. It fails for every site it covers at once, since it is one course (`ScenarioRun._works`): the random number comes from
        `luck`, or from that of the first infection it covers, and from nothing else that happened."""
        if not self.fails or self.works[i] >= 1.0:
            return None
        luck = next((self.luck[i][x] for x in sites if self.ends[i][x] is not None), None) if luck is None else luck
        if luck is None:
            return None
        rng = np.random.default_rng([self.opt.seed, self.spec["draw"], int(luck * 2 ** 53), FAILS])
        return rng.random((len(self.ends[i]), 3)).tolist() if rng.random() > self.works[i] else None

    def treat(self, i, sites, t, whole, luck=None) -> bool:
        """Person i is treated at these sites; `whole`: at every one, if a diagnosis clears the person (6), which what a notice's test finds does too. They have no more reason to pause.
        HIV found there is known from now on (18). Returns whether the course failed: it then clears nothing of what it covered, and each of those
        sites is followed on as an infection caught now, which for a clearance at a constant rate is the same infection going on. The diagnosis
        behind a failed course still goes round, which is what the arithmetic cannot hold (`ScenarioRun._with_failure`)."""
        sites = list(range(len(self.ends[i]))) if whole and self.opt.treats == "person" else list(sites)
        failed = self.failing(i, sites, luck)
        if failed is None:
            self.clear(i, sites, t)
        else:
            for x in sites:
                if self.ends[i][x] is not None:
                    self.catch(self.people, i, x, t, failed[x])
        self.paused[i] = False
        self.knows[i] = self.knows[i] or self.hiv and len(sites) > 0
        return failed is not None

    def _arrives(self, t, notice) -> set:
        """The notice goes round, all on this day (9). Whoever will be seen pauses from now."""
        changed = set()
        for j, (direct, goes) in self.hear(notice).items():
            if self.waiting[j]:                                 # nothing changes for someone waiting for a result
                continue
            if self.visit[j]:                                   # a visit to come stands, as a direct partner's if either message was
                self.visit[j] = self.visit[j][0] or direct, self.visit[j][1]
            elif goes:
                self.visit[j] = direct, notice
                self.coming.append((t + self.days[1], _Group._seen, (j,)))
            else:
                continue
            self.paused[j] = self.opt.pause
            changed.add(j)
        return changed

    def _seen(self, t, j) -> set:
        """Person j is seen: a direct partner may be treated at every site, which is no diagnosis (12); anyone else is tested at every site (13)."""
        (direct, notice), self.visit[j] = self.visit[j], None
        if direct and notice.at_once[j] < self.notification["at_once"]:
            self.treat(j, range(len(self.ends[j])), t, whole=False)
        else:
            self.waiting[j] = True
            self.coming.append((t + self.days[2], _Group._result, (j, t, self.finds(j, notice), notice.luck[j])))
        return {j}

    def _result(self, t, j, taken, found, luck) -> set:
        """The result of the test that j took at time `taken`: what was found is treated, whatever has happened there since, and is a new
        diagnosis, unless j has been diagnosed since the test."""
        self.waiting[j] = self.paused[j] = False
        if found:
            self.treat(j, found, t, whole=True)
            if self.last[j] < taken:
                self.diagnosis(j, t, luck)
        return {j}

    def follow(self, people, stretch, t, stop, until=lambda group: False) -> float:
        """Live from time t to `stop`, or until `until(group)` holds after an event; returns the time reached."""
        ends, everyone, self.people = self.ends, self.notification is None and self.spec["tell"], people
        arrivals, coming = stretch.arrivals, 0
        while coming < len(arrivals) and arrivals[coming][0] < t:
            coming += 1
        upcoming, stale = [None] * len(stretch.links), set(range(self.spec["n"]))
        while True:
            for l, link in enumerate(stretch.links):
                if link[0] in stale or link[1] in stale:
                    upcoming[l] = self._next(people, link, t)
            over, who, where = min(((end, i, x) for i, sites in enumerate(ends) for x, end in enumerate(sites) if end is not None),
                                   default=(math.inf, 0, 0))
            arrival = arrivals[coming][0] if coming < len(arrivals) else math.inf
            passes, l = min(((when[0], l) for l, when in enumerate(upcoming) if when is not None), default=(math.inf, 0))
            step = min((when for when, *_ in self.coming), default=math.inf)
            now = min(over, step, arrival, passes)
            if now >= stop:
                return stop
            t, self.events = now, self.events + (now == over or now != step)        # what comes of a notice is not counted
            if now == over:
                diagnosed, luck = self.found[who][where], self.luck[who][where]
                stale = {who}
                if not diagnosed:
                    self.clear(who, [where], t)
                elif self.notification or self.hiv:
                    self.treat(who, [where], t, whole=True, luck=luck)
                    if self.notification:
                        stale |= self.diagnosis(who, t, luck)
                else:                                   # treated, with nobody notified; with `tell` everyone joined to them is cleared with them
                    covers = range(len(ends[who])) if everyone or self.opt.treats == "person" else [where]
                    if not self.treat(who, covers, t, whole=False, luck=luck) and everyone:
                        stale = set(self.treated_with[who])
                        for i in stale:
                            self.clear(i, range(len(ends[i])), t)
            elif now == step:
                at = next(at for at, (when, *_) in enumerate(self.coming) if when == now)
                _, happens, given = self.coming.pop(at)
                stale = happens(self, t, *given)
            elif now == arrival:
                _, i, x, numbers = arrivals[coming]
                coming += 1
                free = ends[i][x] is None and not people.immune[i] and not self.knows[i]
                stale = {i} if free else set()
                if free:
                    self.catch(people, i, x, t, numbers)
            else:
                a, b, _, *numbers = stretch.links[l]
                m = upcoming[l][1]
                # both ways at once, from who was infected before the encounter
                new = [(i, x, course[:, x, m].tolist()) for i, j, (luck, course) in ((a, b, numbers[0]), (b, a, numbers[1]))
                       for x, chance in self._chances(people, i, j) if luck[x, m] < chance]
                stale = {a, b}
                for i, x, course in new:
                    self.catch(people, i, x, t, course)
            if until(self):
                return t

    def _chances(self, people, i, j) -> list:
        """[(x, the chance that one encounter with person j as they are infects site x of person i)] for i's uninfected sites; with
        `encounters="smooth"` the log-escape of one encounter in place of the chance, the scale of the numbers it is compared with."""
        infected = [y for y, end in enumerate(self.ends[j]) if end is not None]
        if not infected or people.immune[i] or self.knows[i] or self.paused[i] or self.paused[j]:
            return []
        T1 = self.spec["T1"][i, j]
        escape = [(x, math.prod(1 - T1[x, y] for y in infected) ** people.scale[j]) for x, end in enumerate(self.ends[i]) if end is None]
        return [(x, -math.log(e) if self.opt.encounters == "smooth" else 1 - e) for x, e in escape]

    def _next(self, people, link, t):
        """(time, number) of the first encounter of a partnership after time t that infects anyone, if nobody's state changes
        before; None if there is none."""
        a, b, times, *numbers = link
        first, last = int(times.searchsorted(t, side="right")), len(times)
        for i, j, (luck, _) in ((a, b, numbers[0]), (b, a, numbers[1])):
            for x, chance in self._chances(people, i, j):
                hits = luck[x, first:last] < chance
                m = int(hits.argmax()) if len(hits) else 0
                if len(hits) and hits[m]:
                    last = first + m
        return (float(times[last]), last) if last < len(times) else None


def _exponential(u, mean) -> float:
    return math.inf if mean == math.inf else -mean * math.log1p(-u)


# ------------------------------------------------------------------------------------------------------------------
# The two modes
# ------------------------------------------------------------------------------------------------------------------

def simulate_rates(spec: dict, opt: SimOptions = SimOptions()) -> dict:
    """One infection in one group (`extract`, or `lumped`). Same spec and options, same numbers.

    mode "seed": for each of `spec["seeds"]`, `reach`, the share of replicates in which that one infection reaches you before
    it has died out, and `reach_se`. For a lasting infection the seed is there on the day its person's first partnership
    began, each partnership begins on its own day, and an entry is a pair: reached by today, and by `opt.years` from today.
    Also `replicates`. For a curable infection in a group whose beginning is described, also `left_over` and `left_over_se`: among the groups in
    which you are uninfected today, the share in which something that somebody brought on joining, you too, reaches you
    after today, with nobody's outside partners in it. (What someone joining today brings is their seeds'.) And if you join an established part
    today, `held_today` and `held_today_se`: the share in which anything that part holds today reaches you, its outside partners on until today.

    mode "path", each with `<key>_se`:

        per_year          your infections a year, counted when you go from uninfected to infected
        share_infected    the share of time you are infected, at any site
        first_passage     if the group's beginning is described: all three are over the year from today, the first two of every group and this
                          one, the share in which you are infected, of those in which you are uninfected today. In HIV with tests on dates
                          `share_infected` is the share of the year in which you have it without knowing, and someone diagnosed before today counts
                          in the first two, with none, and not in this one. Otherwise the
                          first two are of the long run, and this is the share of the moments at which you are uninfected that are followed by an infection of you within
                          a year. If every partnership is established: moments of the path. If one is new: the group as it was
                          before is followed (the new partnerships not in force), and on days `SPACING` apart, if you are
                          uninfected, a copy of it lives one year with them, whoever joins carrying what `prior` says

    and `infections_of_you`, `years` and `events` (of the path, its burn-in left out of the first two; or of all the groups, one
    year of each in the first two). Standard errors are from `BATCHES` stretches of the path, or of the groups. Fewer than 400 infections of you are too few to compare with anything."""
    who = f"{spec['scenario']}, {spec['infection']}"
    if not isinstance(spec["tell"], (bool, np.bool_, dict)):
        raise ValueError(f"{who}: `tell` is {type(spec['tell']).__name__}: False, True, or the numbers `extract` gives")
    if spec.get("window") is not None and (spec["tell"] is True or not spec["lasting"] or opt.mode == "path" and spec.get("start") is None):
        raise ValueError(f"{who}: HIV with tests on dates needs `lasting`, for a path `start`, and the chances of notification in place of `tell` true")
    if spec["nat"] is None and opt.course == "dated":
        raise ValueError(f"{who}: has no dated course, use course='exponential'")
    if opt.encounters == "smooth" and any((T1 >= 1).any() for T1 in spec["T1"].values()):
        raise ValueError(f"{who}: an encounter that always passes it on has no smooth hazard")
    rng = np.random.default_rng([opt.seed, spec["draw"]])
    if opt.mode == "seed":
        return _by_seed(spec, opt, rng)
    if any(years == math.inf for sites in spec["mean"] for years, _ in sites):
        raise ValueError(f"{who}: never ends, so mode 'path' has nothing to follow")
    return _path(spec, opt, rng) if spec.get("start") is None else _from_the_start(spec, opt, rng)


def _by_seed(spec, opt, rng) -> dict:
    """Mode "seed" of `simulate_rates`: every replicate is a new set of people, followed until you are infected, nobody is, or the
    read-out period ends."""
    links = list(spec["encounters"])
    settled = lambda group: group.sick(0) or not any(group.sick(i) for i in range(spec["n"]))
    reach, errors = [], []
    for j, y in spec["seeds"]:
        # the day of the person's first partnership, or for a curable infection just a day on which they catch it
        start = -max(age for pair, age in spec["age"].items() if j in pair) if spec["lasting"] else 0.0
        when = np.full(opt.replicates, math.inf)
        for r in range(opt.replicates):
            people, group = _people(spec, opt, rng), _Group(spec, opt, links)
            people.immune[j] = False                        # the question is about an infection that they have
            if group.hiv:
                group.knows = [i != j and rng.random() < aware for i, aware in enumerate(group.aware)]
            group.catch(people, j, y, start, rng.random(3).tolist())
            t = start
            while not settled(group) and t < (opt.years if spec["lasting"] else math.inf):
                stop = opt.years if spec["lasting"] else t + BLOCK
                if group.hiv:                               # notices go only where a partnership has begun (10)
                    group.link([pair for pair in links if -spec["age"][pair] <= t])
                    stop = min([-age for age in spec["age"].values() if -age > t], default=stop)
                t = group.follow(people, _stretch(spec, opt, rng, t, stop, links, ()), t, stop, settled)
            if group.sick(0):
                when[r] = t
        shares = [(when <= limit).mean() for limit in (0.0, opt.years)] if spec["lasting"] else [np.isfinite(when).mean()]
        # the error of a share a little inside (0, 1): none seen in 5,000 is not a chance of exactly 0
        se = [math.sqrt(p * (1 - p) / opt.replicates) for p in ((s * opt.replicates + 1) / (opt.replicates + 2) for s in shares)]
        reach.append(tuple(map(float, shares)) if spec["lasting"] else float(shares[0]))
        errors.append(tuple(se) if spec["lasting"] else se[0])
    out = dict(reach=reach, reach_se=errors, replicates=opt.replicates)
    yours = [age for pair, age in spec["age"].items() if 0 in pair]
    past = spec.get("start") is not None and not spec["lasting"] and any(age > 0 for age in spec["age"].values())
    for name, arrivals in (("left_over", False), ("held_today", True)):
        if not past or arrivals and max(yours) > 0:
            continue
        clean = reached = 0
        for r in range(opt.replicates):
            people, group, _ = _until_today(spec, opt, rng, arrivals=arrivals)
            if group.sick(0):
                continue
            clean, t = clean + 1, 0.0
            group.link(links)
            while not settled(group):
                t = group.follow(people, _stretch(spec, opt, rng, t, t + BLOCK, links, ()), t, t + BLOCK, settled)
            reached += group.sick(0)
        p = (reached + 1) / (clean + 2)
        out.update({name: reached / clean if clean else math.nan, f"{name}_se": math.sqrt(p * (1 - p) / clean) if clean else math.nan})
    return out


def _until_today(spec, opt, rng, arrivals=True) -> tuple:
    """(people, the group as it is today, the encounters and arrivals of the year from today or None if they are still to be drawn): one group lived
    through from the day of its oldest partnership. Each partnership begins on its own day. A person comes in on the day of their
    first, each of their sites infected with the chance in `spec["start"]`, and from that day their outside partners bring
    what they do (`arrivals`). In a group that begins today nobody has come in yet."""
    days = sorted({age for age in spec["age"].values() if age > 0}, reverse=True)
    people, group, here, on = _people(spec, opt, rng), _Group(spec, opt, ()), [], False
    for day, following in zip(days, [*days[1:], 0.0]):
        links = [pair for pair in spec["encounters"] if spec["age"][pair] >= day]
        group.link(links)
        came = sorted({i for pair in links for i in pair} - set(here))
        for i in came:
            _comes_in(spec["start"][i], people, group, i, -day, rng)
        here += came
        # the last stretch runs on through the coming year, unless a partnership begins today: nothing happens to the group today
        on = following == 0 and len(links) == len(spec["encounters"])
        stretch = _stretch(spec, opt, rng, -day, 1.0 if on else -following, links, here if arrivals else ())
        group.follow(people, stretch, -day, -following)
    return people, group, stretch if on else None


def _comes_in(chances, people, group, i, t, rng) -> None:
    """Person i joins the group at time t, each of their sites infected with its chance; a fresh infection. Or they have HIV and know of it."""
    for x, carries in enumerate(chances):
        there, *numbers = rng.random(4).tolist()
        if there < carries and not people.immune[i]:
            group.catch(people, i, x, t, numbers)
        elif group.hiv and there < carries + group.aware[i]:
            group.knows[i] = True


def _from_the_start(spec, opt, rng) -> dict:
    """Mode "path" of `simulate_rates` where the group's beginning is described: `opt.replicates` groups, each lived through to today and a year on.
    Whoever joins today, you too, comes in with what `spec["prior"]` says; whether you are uninfected today is asked after that."""
    free, follows, caught, infected, events = _year(spec, opt, rng)
    out = {}
    for name, top, bottom in (("per_year", caught, np.ones(opt.replicates)), ("share_infected", infected, np.ones(opt.replicates)),
                              ("first_passage", follows, free)):
        out.update(zip((name, f"{name}_se"), _ratio(_batches(top), _batches(bottom))))
    return dict(out, infections_of_you=int(caught.sum()), years=float(opt.replicates), events=events)


def _year(spec, opt, rng) -> tuple:
    """((R,), (R,), (R,), (R,), a number): for each of `_from_the_start`'s groups whether you are uninfected today, whether you are and are then
    infected within the year, your infections in it and the share of it you are infected; and the events of them all."""
    links = list(spec["encounters"])
    joining = [i for i in range(spec["n"]) if not any(i in pair and age > 0 for pair, age in spec["age"].items())]
    free, follows, caught, infected = (np.zeros(opt.replicates) for _ in range(4))
    events = 0
    for r in range(opt.replicates):
        people, group, year = _until_today(spec, opt, rng)
        if year is None:
            group.link(links)
            for i in joining:
                _comes_in(spec["prior"][i], people, group, i, 0.0, rng)
        free[r] = not group.sick(0) and not group.knows[0]
        if year is None:
            year = _stretch(spec, opt, rng, 0.0, 1.0, links, range(spec["n"]))
        group.follow(people, year, 0.0, 1.0)
        new = [spell for spell in group.spells if spell[0] > 0]
        caught[r], follows[r] = len(new), free[r] and len(new) > 0
        infected[r] = sum(min(end, 1.0) - max(began, 0.0) for began, end in group.spells if end > 0)
        events += group.events
    return free, follows, caught, infected, events


def _batches(x) -> np.ndarray:
    """(`BATCHES`,) the sums of (R,) numbers over stretches of equal length."""
    return np.bincount(np.arange(len(x)) * BATCHES // len(x), x, BATCHES)


def _path(spec, opt, rng) -> dict:
    """Mode "path" of `simulate_rates`: stretches of `LIFE` one after another, each with new people in the same state of infection."""
    links = list(spec["encounters"])
    group, t, start = _Group(spec, opt, links), 0.0, BURN_IN * LIFE
    end = start + max(math.ceil(opt.path_years / LIFE), 1) * LIFE
    before = 0                                              # infections of you in the burn-in
    while t < end and (opt.enough is None or t <= start or len(group.spells) - before < opt.enough):
        people = _people(spec, opt, rng)
        for i in range(spec["n"]):
            if people.immune[i]:                            # someone else has taken this one's place
                group.clear(i, range(len(group.ends[i])), t)
        group.follow(people, _stretch(spec, opt, rng, t, t + LIFE, links, range(spec["n"])), t, t + LIFE)
        t += LIFE
        if t == start:
            before = len(group.spells)
    spells = np.array(group.spells).reshape(-1, 2)
    caught, cleared = spells[:, 0], np.minimum(spells[:, 1], t)
    edges = np.linspace(start, t, BATCHES + 1)
    until = lambda moments: np.clip(np.subtract.outer(moments, caught), 0, cleared - caught).sum(1)       # time infected before each moment
    length = np.full(BATCHES, edges[1] - edges[0])
    out = dict(zip(("per_year", "per_year_se"), _ratio(np.histogram(caught, edges)[0], length)))
    out.update(zip(("share_infected", "share_infected_se"), _ratio(np.diff(until(edges)), length)))
    if all(age > 0 for age in spec["age"].values()):
        moments = np.arange(start, t - 1, GRID)
        last = np.searchsorted(caught, moments, side="right")                                              # how many infections of you began before
        free = (last == 0) | (np.r_[-math.inf, cleared][last] <= moments)
        follows = free & (np.r_[caught, math.inf][last] <= moments + 1)
    else:
        free, follows = _new_partnerships(spec, opt, rng)
    out.update(zip(("first_passage", "first_passage_se"), _ratio(_batches(follows), _batches(free))))
    return dict(out, infections_of_you=len(caught) - before, years=t - start, events=group.events)


def _new_partnerships(spec, opt, rng) -> tuple:
    """((M,) bool, (M,) bool): on each of `opt.replicates` days, whether you are uninfected on the day the new partnerships
    begin, and whether you are then infected within a year of it."""
    links = list(spec["encounters"])
    old = [pair for pair in links if spec["age"][pair] > 0]
    settled = sorted({i for pair in old for i in pair})
    joining = [i for i in range(1, spec["n"]) if i not in settled]
    before, t = _Group(spec, opt, old), 0.0
    free, follows = np.zeros(opt.replicates, dtype=bool), np.zeros(opt.replicates, dtype=bool)
    per_life, wait = round(LIFE / SPACING), round(BURN_IN * LIFE / SPACING)
    for day in range(wait + opt.replicates):
        if day % per_life == 0:
            people = _people(spec, opt, rng)
        before.follow(people, _stretch(spec, opt, rng, t, t + SPACING, old, settled), t, t + SPACING)
        t += SPACING
        if day < wait or before.sick(0):
            continue
        free[day - wait] = True
        group = before.copy(links)
        for i in joining:
            _comes_in(spec["prior"][i], people, group, i, t, rng)
        group.follow(people, _stretch(spec, opt, rng, t, t + 1, links, range(spec["n"])), t, t + 1, lambda g: g.sick(0))
        follows[day - wait] = group.sick(0)
    return free, follows


def _ratio(top, bottom) -> tuple:
    """(sum of `top` / sum of `bottom`, its standard error) from one number a batch of each: the spread over batches of what a
    batch's `top` is above its `bottom` times the ratio."""
    if bottom.sum() == 0:
        return math.nan, math.nan
    ratio = top.sum() / bottom.sum()
    return float(ratio), float(np.std(top - ratio * bottom, ddof=1) / bottom.mean() / math.sqrt(len(top)))


# ------------------------------------------------------------------------------------------------------------------
# What waiting between the steps of notification does
# ------------------------------------------------------------------------------------------------------------------

def waiting(specs, opt: SimOptions = SimOptions()) -> dict:
    """What the days between the steps of notification do, and the pause, in one scenario at one draw: `specs` has the scenario's `extract` for each
    infection, and each is followed by itself. {way: figures}, for the four ways

        none        nobody is notified
        short       the process of the arithmetic, everything at the moment of the diagnosis
        full        with days between the steps, and those who will be seen pausing until they are treated or cleared. An infection found
                    because of a notice gives one of its own here, so the days are not all that sets it apart from `short`
        no_pause    the same, and nobody pauses

    HIV with tests on dates can be given by itself. It has no days between the steps, so its last three are one run, and `days` are those on which you have it
    without knowing.

    The figures: `days`, your days infected in the coming year, and `infections`, your infections in it, both summed over the infections;
    `days_ratio` and `infections_ratio`, the same as a ratio to `none`; each with `<name>_se`, from the spread of `BATCHES` batches of the groups,
    for a ratio of both runs' batches together. And `seen`, how many infections of you they rest on: below 400 the errors are not to be believed.

    The ways have the same random events and differ only in what follows a diagnosis. `opt` gives `replicates`, the groups followed for each
    infection and way, the delays and everything else, but not `mode`, `process` and `pause`."""
    if any(not isinstance(spec["tell"], dict) or spec["start"] is None for spec in specs):
        raise ValueError(f"{specs[0]['scenario']}: this is for a group followed from the day it began, in which people notify as poor or usual has it")
    ways, sums = dict(none={}, short=dict(process="short"), full={}, no_pause=dict(pause=False)), {}
    for way, options in ways.items():
        mine = replace(opt, **{"mode": "path", "process": "full", "pause": True, **options})
        runs = [_year(dict(spec, tell=False) if way == "none" else spec, mine, np.random.default_rng([mine.seed, spec["draw"]])) for spec in specs]
        sums[way] = {"days": 365 * sum(_batches(x[3]) for x in runs), "infections": sum(_batches(x[2]) for x in runs)}
    groups, out = _batches(np.ones(opt.replicates)), {}
    for way, of in sums.items():
        out[way] = dict(seen=int(of["infections"].sum()))
        for name, x in of.items():
            out[way].update(zip((name, f"{name}_se", f"{name}_ratio", f"{name}_ratio_se"), _ratio(x, groups) + _ratio(x, sums["none"][name])))
    return out
