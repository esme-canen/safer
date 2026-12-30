"""Scenario model, read out as a study of couples would have measured it.

`ScenarioRun.risk` answers what a person wants to know. A study measures something else: whether both partners are infected on the day
they are examined, or how many new infections its own tests find. This module reads those figures out of the same rates. The rules it
follows are in docs/scenario_tests.md, and the numbers of rules below are that document's. `targets.py` reads the file of the studies'
figures and calls these functions.

    known_partner    A  your chance of catching herpes or HIV from a partner known to have it, within the follow-up, and as a rate
    concordance      B  the chance that your partner is infected on a day when you are
    follow_up        C  the chance that you are found infected again after treatment, by whether your partner was treated
                     D  the new infections the study's own tests would have counted
    infected         E  the chance that you are infected on the day of the test
    hpv              F  the chance of catching either HPV group within the follow-up
    inputs              the dataset rows behind a situation, with their sources (rule 8)

A situation is a `Scenario` of two people, you and one partner. Each function takes a `ScenarioRun` and gives arrays with one value per draw, in that
run's calculation: `both` gives the network and the simple one. For the curable infections (B to E):

  - The couple is followed from the day it met, whether it is entered as new or as established. On that day each of the two carries what
    people dating with their past carry (rule 33). Whatever happens afterwards happens at the rates of the joint chain over body sites.
  - A person is found infected if a site that was tested is infected (rule 32). The tests themselves miss nothing. An infection at another site
    is not found, and is still there and still passed on.
  - Treatment by the study clears every site of the person treated (rule 31), on that day. Neither the study's tests nor its treatment
    change anything in the rates. Symptoms are treated between the visits as they are in the model at any time.

  - Partners notify each other as the scenario's `tell` says, from the day they met, through the engine's own rates: at the moment of a diagnosis, by
    symptoms or a routine test. What the study's visits find is notified only if `Visits.notices` says so. The study's treatment on its first day never is.

Infections are taken to be independent of each other within a draw, as everywhere in the model."""

from __future__ import annotations

import copy
import math
from dataclasses import dataclass, replace

import itertools

import numpy as np
import pandas as pd

from ..data import Dataset
from ..model import CURABLE, HPV_TYPES
from ..network import Network
from . import describe, engine
from .describe import Notification, Prevention, Scenario
from .notification import LEFT, TESTED, TREATED, patterns
from .run import ScenarioRun, strategy_name, strategy_spec

DAYS = 365.0
STARTS = ("followed", "negative", "just_treated")
TREATS = ("nobody", "found", "both")
AFTER_POSITIVE = ("treated", "negative")
NOTICES = ("none", "later", "all")


@dataclass(frozen=True)
class StudyNotification(Notification):
    """A `Notification` for a study's couple in which the chance of going for care can be stated too, for a place and time with figures of its own. Only the
    read-outs of this module know of `care`: `ScenarioRun.risk` would take the setting's."""
    care: float | None = None               # the chance that someone who was notified goes to be seen; None: the setting's

    def __post_init__(self):
        if self.care is not None and not (describe._number(self.care) and 0 <= self.care <= 1):
            raise ValueError(f"tell: care {self.care!r} is not a chance between 0 and 1")


@dataclass(frozen=True)
class Visits:
    """How a study followed people.

    days      the days on which it tested, counted from its first day. A test on day 0 is an entry test
    start     you on the first day: "followed", as you are, so that the first positive test shows an old infection;
              "negative", tested then and free of the infection at the tested sites; or "just_treated", found infected at a
              tested site and treated. In the last two the next positive test is a new infection
    treats    who is treated at a visit after `start`: "nobody"; "found", each person whose own test is positive; or "both", the two of them
              if either is positive
    leave     you leave the study when you are found infected, so that you count once at most
    partner_tested    whether your partner is tested at the visits too. Read where the study treats
    share_tested      the chance that the tests of a visit are made, of both people or of neither, whatever was made before. A visit without
              tests finds nothing and treats nobody: for a study that counts such a visit as no infection
    after_positive    what has to come between two positive tests at the visits for the second to count: "treated", a treatment by the study or a negative
              test; or "negative", a negative test, even where the study treated. For a paper that leaves out the interval after a positive
              visit. After `start` "just_treated" the first positive test counts under either
    uncounted    the days among `days`, all before the first counted visit, on which the study tested and did not count what it found: a test of cure. A
              positive there is treated, or leaves, as at any visit. With `leave`, the figures are then for the people who are still there at the first
              counted visit, as the study's are
    notices   which of the infections found at the visits, and treated, the other of the two is notified of, as the scenario's `tell` has it: "none"; "later", those
              found after day 0, so not what someone came into the study with; or "all". One notice a person and visit, whatever sites were positive"""
    days: tuple
    start: str
    treats: str = "found"
    leave: bool = False
    partner_tested: bool = False
    share_tested: float = 1.0
    after_positive: str = "treated"
    uncounted: tuple = ()
    notices: str = "none"

    def __post_init__(self):
        wrong = []
        if not (isinstance(self.days, tuple) and self.days and all(describe._number(x) and x >= 0 for x in self.days)
                and all(a < b for a, b in zip(self.days, self.days[1:]))):
            wrong.append(f"days {self.days!r} is not a tuple of days from 0 up, each later than the one before")
        wrong += [f"{name} {x!r} is not one of {list(allowed)}" for name, x, allowed in (("start", self.start, STARTS), ("treats", self.treats, TREATS), ("after_positive", self.after_positive, AFTER_POSITIVE), ("notices", self.notices, NOTICES)) if x not in allowed]
        wrong += [f"{name} {x!r} is not true or false" for name, x in (("leave", self.leave), ("partner_tested", self.partner_tested)) if not isinstance(x, bool)]
        if not (describe._number(self.share_tested) and 0 < self.share_tested <= 1):
            wrong.append(f"share_tested {self.share_tested!r} is not a share above 0")
        if not wrong and not (isinstance(self.uncounted, tuple) and len(self.uncounted) < len(self.days) and self.uncounted == self.days[:len(self.uncounted)]):
            wrong.append(f"uncounted {self.uncounted!r} are not the first of the days {self.days}, with a counted one after them")
        if self.notices != "none" and self.treats == "nobody":
            wrong.append(f"notices {self.notices!r} of what the visits find, and nobody is notified or treated there (treats 'nobody')")
        if wrong:
            raise ValueError("Visits: " + "; ".join(wrong))


def every(days: float, until: float, first: float | None = None) -> tuple:
    """Evenly spaced test days up to `until`, for a study that says only how often it tested (rule 31): from `first`, or one interval after day 0."""
    if not (days > 0 and until > 0):
        raise ValueError(f"every {days!r} days until day {until!r}: both have to be above 0")
    start = days if first is None else first
    return tuple(float(start + i * days) for i in range(math.floor((until - start) / days + 1e-9) + 1))


def both(run: ScenarioRun, read) -> dict:
    """{"network": read(run), "simple": read(the simple calculation)}: the first is the one that counts (rule 29)."""
    if run.calculation != "network":
        raise ValueError("both: needs a run of the network calculation")
    return dict(network=read(run), simple=read(run.simple()))


# ------------------------------------------------------------------------------------------------------------------
# The couple
# ------------------------------------------------------------------------------------------------------------------

def _couple(run: ScenarioRun, scenario) -> Scenario:
    sc = run._scenario(scenario)
    if len(sc.people) != 2 or len(sc.partnerships) != 1:
        raise ValueError(f"scenario {sc.name}: a study of couples is read from two people and one partnership")
    return sc


def tested_sites(network: Network, sc: Scenario, infections, sites: dict) -> dict:
    """{(infection, 0 for you or 1 for your partner): a bool for each of the model's sites of theirs} from `sites`, {"you": names, "partner": names}, with
    the partner left out if nobody looks at their tests.

    A site is named as the model has it ("urethral", "rectal", "pharyngeal", "cervicovaginal"). An infection that is one state in a person has the
    site "any"; for all of those but syphilis, which is found in blood, the person's genital site means the same. ValueError for
    a site that the person does not have in the model with any of these infections, and for an infection with no tested site left (rule 32)."""
    out, unknown = {}, set(sites) - {"you", "partner"}
    if unknown or "you" not in sites:
        raise ValueError(f"scenario {sc.name}: the tested sites are given for 'you' and 'partner', not for {sorted(sites)}")
    for i, who in enumerate(("you", "partner")):
        if who not in sites:
            continue
        given, side, used = sites[who], describe.side_of(network.ds, sc, sc.people[i]), set()
        if isinstance(given, str) or not given or len(set(given)) != len(given):
            raise ValueError(f"scenario {sc.name}: the tested sites of {who}, {given!r}, are not a list of names, each once")
        for k in infections:
            has = network.compartments(k, sc.system, side)
            genital = network._site(sc.system, side, "any") if has == ["any"] and k != "syphilis" else None
            named = {name: "any" if name == genital else name for name in given}
            found = {name for name, x in named.items() if x in has}
            if not found:
                raise ValueError(f"scenario {sc.name}: {who} was tested for {k} at no site the model has for them ({has}): {list(given)}")
            used |= found
            out[k, i] = np.array([x in {named[name] for name in found} for x in has])
        if set(given) - used:
            raise ValueError(f"scenario {sc.name}: {who} (among {side}) has no site {sorted(set(given) - used)} in the model with {list(infections)}")
    return out


def _curable(run, sc, infections) -> tuple:
    infections = (infections,) if isinstance(infections, str) else tuple(infections)
    held = [k for k in run._population(sc.system).pathogens if k in CURABLE]
    wrong = [k for k in infections if k not in held]
    if wrong or not infections or len(set(infections)) != len(infections):
        raise ValueError(f"scenario {sc.name}: {list(infections)} are not curable infections of the {sc.system} system, each once ({held})")
    return infections


def _untested(run: ScenarioRun, sc: Scenario, who) -> Scenario:
    """The scenario with these people's own routine tests taken out, because the study's visits have taken their place. Not taken into the run."""
    people = list(sc.people)
    for i in who:
        routine = people[i].routine
        if run._spec(routine)["testing_interval_days"] is None and run._spec(routine).get("trich_test_interval_days") is None:
            continue
        if not isinstance(routine, Prevention):
            raise ValueError(f"scenario {sc.name}: person {people[i].name}: the study's visits replace their routine tests, which can be taken out of a "
                             f"routine written as pieces (Prevention) only, not of {routine!r}")
        without = replace(routine, testing_interval_days=None, trich_test_interval_days=None)
        run._register(strategy_name(without), strategy_spec(without))
        people[i] = replace(people[i], routine=without)
    return replace(sc, people=tuple(people))


def _rates(run: ScenarioRun, sc: Scenario, k, years, unscreened=()) -> engine.SiteRates:
    """The couple's rates for infection k with every body site of the two a state, for a couple that met `years` ago. Both bring what people dating with
    their past carry, a couple that met today too (`ScenarioRun` takes you as uninfected then, which a study does not know).

    Your outside partners infect each of your sites at that site's own rate, as your partner's do theirs. `ScenarioRun` scales yours so that the sites add
    up to the rate of catching it anywhere. A study looks at the sites it tested, and the couple is the same whichever of the two is called you.

    `unscreened`: infections that nobody's routine tests look for, whatever their interval."""
    if k in unscreened:
        sc = _untested(run, sc, (0, 1))
    z = run._by_site(sc, k, run._rates(sc, k))
    z = replace(z, inflow=np.concatenate([run._your_rates(sc, k), z.inflow[z.owner == 1]]))
    if isinstance(sc.tell, StudyNotification) and sc.tell.care is not None:
        z = replace(z, notices=replace(z.notices, care=np.where(np.eye(2, dtype=bool)[..., None], 0.0, np.broadcast_to(float(sc.tell.care), z.notices.care.shape))))
    brought = np.concatenate([run._carries(sc, k, p)[1] for p in sc.people])
    return replace(z, age=np.where(np.isnan(z.age), np.nan, float(years)), start=brought, prior=brought)


def _met(sc: Scenario, years) -> float:
    """Years since the couple met: as given, or as the scenario says."""
    years = describe.age(sc.partnerships[0]) if years is None else years
    if not (describe._number(years) and years >= 0):
        raise ValueError(f"scenario {sc.name}: {years!r} is not a number of years since the couple met")
    return float(years)


class _States:
    """The sets of infected sites of a couple, a bit for each site, and who is found infected in each."""

    def __init__(self, rates: engine.SiteRates, found: dict, k):
        self.m = np.arange(1 << rates.S)
        first = int(np.sum(rates.owner == 0))
        bits = lambda which, at: int(sum(1 << (at + x) for x in np.flatnonzero(which)))
        self.all = [bits(np.ones(first), 0), bits(np.ones(rates.S - first), first)]
        self.found = [(self.m & bits(found[k, i], at) > 0) if (k, i) in found else None for i, at in ((0, 0), (1, first))]
        self.sites = [np.flatnonzero(rates.owner == i) for i in (0, 1)]
        self.works = rates.works                # the chance that a treatment clears each site; None where it always does

    def cleared(self, weights, *who, sure=False) -> np.ndarray:
        """The weights after every site of these people has been treated; `who` holds (0 or 1, the states in which it happens).

        Where a share of treatments leave the infection where it is (`SiteRates.works`, from `ScenarioRun._with_failure`), the course
        either works, and clears every site it covers, or fails and leaves them all: it is one course for the person. This is what a
        study's own treatment does: it is given, and it works or it does not. `sure`: clear them whatever `works` says, for `tell`
        true, where the engine does the same (a diagnosis clears everyone, the treatment included; failure is in the rate of
        diagnosis already)."""
        if self.works is None or sure:
            to = self.m.copy()
            for i, where in who:
                to = np.where(where, to & ~self.all[i], to)
            out = np.zeros(weights.shape)
            np.add.at(out, to, weights)
            return out
        # who is treated is read from the state as it was, so the states are split by that before anything is cleared, and each
        # person's course works or not on its own
        out = np.zeros(weights.shape)
        for which in itertools.product((False, True), repeat=len(who)):
            mask = np.ones(len(self.m), bool)
            for (_, where), treated in zip(who, which):
                mask = mask & (where if treated else ~where)
            if not mask.any():
                continue
            parts = [(self.m.copy(), weights * mask[:, None])]
            for (i, _), treated in zip(who, which):
                if not treated or not len(self.sites[i]):
                    continue
                works = self.works[self.sites[i][0]]       # a person's sites share the chance: the row is theirs, not the site's
                parts = [p for to, part in parts for p in ((np.where(mask, to & ~self.all[i], to), part * works), (to, part * (1 - works)))]
            for to, part in parts:
                np.add.at(out, to, part)
        return out

    def notified(self, weights, i, rates) -> np.ndarray:
        """The weights after person i was found infected at a visit and the other of the two was notified of it as `rates` have it: left alone, treated at every site,
        or tested at every site and treated for what was found, as after any diagnosis (`notification.patterns`)."""
        j, everywhere = 1 - i, np.ones(len(self.m), bool)
        if rates.tell:
            return self.cleared(weights, (j, everywhere), sure=True)
        if rates.notices is None:
            return weights
        out = np.zeros(weights.shape)
        for pattern, chance in patterns(rates.notices, i, ~np.isnan(rates.age)).items():
            if pattern[j] == LEFT:
                out += chance * weights
            elif pattern[j] == TREATED:
                out += chance * self.cleared(weights, (j, everywhere))
            elif pattern[j] == TESTED:
                out += chance * self.tested(weights, j, rates)
        return out

    def tested(self, weights, j, rates) -> np.ndarray:
        """The weights after person j was tested at every site: each infected one is found with its chance, and cleared, or with `treats` "person" all of theirs are.
        What is found is cleared only if the course of treatment works, all of it at once (`cleared`, `SiteRates.works`); what is not found stays infected, as before."""
        has = {a: (self.m >> a & 1 > 0)[:, None] for a in np.flatnonzero(rates.owner == j)}
        if rates.treats == "person":
            missed = np.prod([np.where(here, 1 - rates.finds[a], 1.0) for a, here in has.items()], axis=0)
            return weights * missed + self.cleared(weights * (1 - missed), (j, np.ones(len(self.m), bool)))
        works = 1.0 if rates.works is None or not len(self.sites[j]) else rates.works[self.sites[j][0]]
        treated = weights * works                           # the course worked, and clears what the tests found
        for a, here in has.items():
            found = np.where(here, treated * rates.finds[a], 0.0)
            treated = treated - found
            np.add.at(treated, self.m & ~(1 << a), found)
        return treated + weights * (1 - works)


def _share(part, whole) -> np.ndarray:
    """part / whole, nan where whole is 0: nothing to take a share of."""
    return np.divide(part, whole, out=np.full(np.shape(whole), np.nan), where=np.asarray(whole) > 0)


# ------------------------------------------------------------------------------------------------------------------
# What each kind of study measures
# ------------------------------------------------------------------------------------------------------------------

def known_partner(run: ScenarioRun, scenario, years: float) -> dict:
    """Kind A. Your partner is known to have herpes or HIV (`Status`) and you have not caught it from them so far. Each (D,):

        chance      that you catch it from them within so many `years`, the rule's figure
        rate        the same in new infections per 100 couple-years: 100 x -log(1 - chance) / years
        any_source  the chance of catching it from them or from an outside partner of yours, to be shown beside it"""
    sc = _couple(run, scenario)
    known = [k for k in ("hsv2", "hiv") if run._known(sc.people[1], k)]
    if len(known) != 1:
        raise ValueError(f"scenario {sc.name}: the partner has to be known to have herpes or HIV, one of them")
    k = known[0]
    hazard, elsewhere, susceptible = _lasting(run, sc, k, years)
    return dict(chance=susceptible * -np.expm1(-hazard), rate=100 * hazard / years, any_source=susceptible * -np.expm1(-(hazard + elsewhere)))


def _lasting(run, sc, k, years) -> tuple:
    """((D,) the cumulative hazard from your partner over the coming `years`, given that they have not given it to you so far, (D,) the same from your outside
    partners, (D,) the chance that vaccination does not protect you) for an infection that is replayed."""
    if not (describe._number(years) and years > 0):
        raise ValueError(f"scenario {sc.name}: {years!r} is not a number of years of follow-up")
    if run.lasting == "steady":
        raise ValueError(f"scenario {sc.name}: lasting='steady' does not follow a couple")
    built = run._rates(sc, k)
    a_year, _, immune = run._new_partners(sc, k)
    return run._replayed(sc, k, built, run._alternatives(sc, k, built), years)[0]["first"], a_year * years, 1 - immune


def hpv(run: ScenarioRun, scenario, years: float) -> dict:
    """Kind F: {"chance": (D,)} that you catch either of the model's two HPV groups within so many `years`, from your partner or anyone else, and
    `by_infection`. The couple is followed from the day it began, and you have not caught it from this partner so far (rule 11, "F, which reading")."""
    sc, by = _couple(run, scenario), {}
    for k in (k for k in run._population(sc.system).pathogens if k in HPV_TYPES):
        hazard, elsewhere, susceptible = _lasting(run, sc, k, years)
        by[k] = susceptible * -np.expm1(-(hazard + elsewhere))
    return dict(chance=_any(by.values()), by_infection=by)


def _any(chances) -> np.ndarray:
    """The chance of at least one of several independent things. In logs, so that small chances keep their digits."""
    with np.errstate(divide="ignore"):                       # a chance of 1 is allowed
        return -np.expm1(sum(np.log1p(-x) for x in chances))


def concordance(run: ScenarioRun, scenario, infection: str, sites: dict, years: float | None = None, unscreened=()) -> dict:
    """Kind B, for one infection, so many `years` after the couple met (as the scenario has it, if not given). Each (D,):

        chance      that your partner is infected at a tested site, given that you are; nan where you never are
        you, partner, both    the chance that you are, that your partner is, and that both are on that day

    `unscreened`, here and below: infections that nobody's routine tests look for (`_rates`)."""
    sc = _couple(run, scenario)
    infection, = _curable(run, sc, infection)
    found = tested_sites(run.network, sc, (infection,), sites)
    if (infection, 1) not in found:
        raise ValueError(f"scenario {sc.name}: concordance needs the sites at which the partner was tested")
    rates = _rates(run, sc, infection, _met(sc, years), unscreened)
    now, states = engine.follow(rates), _States(rates, found, infection)
    you, partner = states.found
    out = dict(you=now[you].sum(0), partner=now[partner].sum(0), both=now[you & partner].sum(0))
    return dict(chance=_share(out["both"], out["you"]), **out)


def infected(run: ScenarioRun, scenario, infections, sites: dict, years: float | None = None, unscreened=()) -> dict:
    """Kind E: {"chance": (D,)} that you are infected at a tested site with one of these infections or more, so many `years` after the couple
    met, and `by_infection`."""
    sc = _couple(run, scenario)
    infections, by = _curable(run, sc, infections), {}
    found = tested_sites(run.network, sc, infections, sites)
    for k in infections:
        rates = _rates(run, sc, k, _met(sc, years), unscreened)
        by[k] = engine.follow(rates)[_States(rates, found, k).found[0]].sum(0)
    return dict(chance=_any(by.values()), by_infection=by)


def follow_up(run: ScenarioRun, scenario, infections, sites: dict, visits: Visits, partners_treated: float | None = None, index=None,
              years: float | None = None, before=None, unscreened=()) -> dict:
    """Kinds C and D: the couple is followed from the day it met to the study's first day, so many `years` later (as the scenario has it, if not
    given), and then through the study's tests of you.

    `partners_treated`, with `start="just_treated"`: the share of partners treated on the first day, every site of theirs. The others carry what
    the partner of someone infected carries in kind B, and the figures are the mixture of the two (rule 16). `index`: the infection or
    infections you were treated for, all those counted if not given. You start free of any other that is counted, at the tested sites.
    `before`: the couple as it was until the study's first day, where that differs from `scenario`, which then holds from that day on. For two groups that
    differ in something that happened during the study, and have the same past; or where partners notify each other differently from then on.

    With `start="just_treated"` nobody is notified of what you were treated for: `partners_treated` is what came of notifying them.

        ever        (D,) the chance that at least one new infection is counted: kind C's figure
        counted     (D,) the new infections counted, on average over people: kind D's figure. Several infections add up
        by_visit    (V, D) the same at each visit, an entry test among them
        by_infection    {infection: {"ever", "counted", "by_visit", and "at_risk" (V, D): the chance that you are tested at the visit and a positive
                    test would count}}, each infection as if it were the only one looked for. With `leave` and several infections they so
                    don't add up to `counted`. counted / the sum of at_risk is the risk for each interval that begins free of infection

    A positive test counts if you had tested negative since the last one, or the study had treated you (rule 31): not on an entry test, unless
    `start` says that you were tested or treated then, and with `after_positive="negative"` only after a negative test. Someone the study tests at its visits, and treats, has no routine tests of their
    own between them: the visits are their tests. Until the first day, and for a partner who is not tested, the scenario's routine holds.

    With `share_tested` below 1 and several infections, `ever` is nan and `leave` is refused: a visit without tests misses them all at once, and here
    each infection is followed by itself. `counted` adds up all the same."""
    sc = _couple(run, scenario)
    past = sc if before is None else _couple(run, before)
    if (past.system, past.partnerships, [p.side for p in past.people]) != (sc.system, sc.partnerships, [p.side for p in sc.people]):
        raise ValueError(f"scenario {sc.name}: the couple before the first day, {past.name}, is not the same two people in the same partnership")
    infections, met = _curable(run, sc, infections), _met(sc, years)
    treated = visits.start == "just_treated"
    if treated != (partners_treated is not None):
        raise ValueError(f"scenario {sc.name}: partners_treated goes with start='just_treated', and is needed there")
    if treated and not (describe._number(partners_treated) and 0 <= partners_treated <= 1):
        raise ValueError(f"scenario {sc.name}: partners_treated {partners_treated!r} is not a share")
    index = infections if index is None else (index,) if isinstance(index, str) else tuple(index)
    if not index or set(index) - set(infections):
        raise ValueError(f"scenario {sc.name}: the infections treated at the start, {list(index)}, are not among those counted, {list(infections)}")
    if visits.partner_tested and "partner" not in sites:
        raise ValueError(f"scenario {sc.name}: the partner is tested at the visits: at which sites?")
    together = visits.share_tested < 1 and len(infections) > 1
    if together and visits.leave:
        raise ValueError(f"scenario {sc.name}: visits without tests, with several infections and people who leave when found infected, are not supported")
    found = tested_sites(run.network, sc, infections, sites)
    during = sc if visits.treats == "nobody" else _untested(run, sc, (0, 1) if visits.partner_tested else (0,))
    # {whether the partner was treated on the first day: the share of people for whom it is so}
    cases = {True: partners_treated, False: 1 - partners_treated} if treated else {False: 1.0}
    walks = {case: {} for case, share in cases.items() if share > 0}
    for k in infections:
        rates = _rates(run, past, k, met, unscreened)
        after = rates if during is past else _rates(run, during, k, met, unscreened)
        states, now = _States(rates, found, k), engine.follow(rates)
        you = states.found[0]
        for case in walks:
            if visits.start == "followed":
                start = now
            elif not treated or k not in index:
                start = _given(now, ~you)
            elif case:
                # both were treated on the first day, each site of each: with treatment that always works that is "nobody is infected" for certain
                start = states.cleared(_given(now, you), (0, you), (1, np.ones(len(states.m), bool)))
            else:
                start = states.cleared(_given(now, you), (0, you))
            walks[case][k] = _walk(after, states, start, visits)
    first = len(visits.uncounted)

    def mixed(figure, of=infections):
        """The mixture over the partners treated and not: per person at the start, or, where people left at a visit that is not counted, per person still there after it."""
        total = sum(cases[case] * figure(case) for case in walks)
        if not (first and visits.leave):
            return total
        return _share(total, np.broadcast_to(sum(cases[case] * np.prod([walks[case][k]["still"][first] for k in of], axis=0) for case in walks), total.shape))

    def counted_with(case, k):
        """(V, D) the new infections k counted at each visit. Someone who has left, for whichever infection, is not there to be counted."""
        others = [walks[case][j]["still"] for j in infections if j != k] if visits.leave else []
        return walks[case][k]["by_visit"] * np.prod(others, axis=0) if others else walks[case][k]["by_visit"]

    def ever_counted(case):
        """(D,) the chance that at least one new infection of any kind is counted."""
        found = list(walks[case].values())
        if not visits.leave:
            return _any(x["ever"] for x in found)
        # they are counted at one visit at most: the chance that they are still there with none found, times that of a new one there
        there = np.prod([x["still"] for x in found], axis=0)
        return sum(here * _any(np.divide(x["by_visit"][v], x["still"][v], out=np.zeros(here.shape), where=x["still"][v] > 0) for x in found) for v, here in enumerate(there))

    by_visit = mixed(lambda case: sum(counted_with(case, k) for k in infections))
    by = {}
    for k in infections:
        by[k] = {name: mixed(lambda case: walks[case][k][name], (k,)) for name in ("ever", "by_visit", "at_risk")}
        by[k]["counted"] = by[k]["by_visit"].sum(0)
    return dict(ever=np.full(by_visit.shape[1], np.nan) if together else mixed(ever_counted), counted=by_visit.sum(0), by_visit=by_visit, by_infection=by)


def _given(weights, where) -> np.ndarray:
    """The chances of the states given that the couple is in one of `where`; nan in a draw where it never is."""
    kept = weights * where[:, None]
    return _share(kept, np.broadcast_to(kept.sum(0), kept.shape))


def _walk(rates: engine.SiteRates, states: _States, start, visits: Visits) -> dict:
    """One infection in the couple from the study's first day (`start` (2**S, D), the chance of each state) through its visits:

        ever      (D,) the chance that at least one new infection of yours is counted, as a share of everyone at the start
        by_visit  (V, D) the chance that one is counted at each visit
        at_risk   (V, D) the chance that you are tested there and a positive test would count
        still     (V, D) the chance that you have not left before it"""
    you, partner = states.found[0], states.found[1] if visits.partner_tested else np.zeros(len(states.m), bool)
    if visits.treats == "both":
        treated = [(0, you | partner), (1, you | partner)]
    else:
        treated = [(0, you), (1, partner)] if visits.treats == "found" else []

    def treat(seen, notify):
        """The weights `seen` after the visit's treatment and, if someone is notified of what was found, what came of that. Where both were found, both have been treated already."""
        if not notify:
            return states.cleared(seen, *treated)
        alone = [(0, you & ~partner), (1, partner & ~you)]
        return sum((states.notified(states.cleared(seen * which[:, None], *treated), i, rates) for i, which in alone), states.cleared(seen * (you == partner)[:, None], *treated))

    # the chances of the states, kept apart by (would a positive test count now, has one counted before)
    people = {(visits.start != "followed", False): start}
    out, last = dict(by_visit=[], at_risk=[], still=[]), 0.0
    for day in visits.days:
        people = {what: engine.follow(rates, w, (day - last) / DAYS) if day > last else w for what, w in people.items()}
        last, counted = day, day not in visits.uncounted
        zero = np.zeros(start.shape[1])
        out["still"].append(sum((w.sum(0) for w in people.values()), zero))
        made = visits.share_tested
        out["at_risk"].append(sum((made * w.sum(0) for (counts, _), w in people.items() if counts and counted), zero))
        out["by_visit"].append(sum((made * w[you].sum(0) for (counts, _), w in people.items() if counts and counted), zero))
        after = {what: (1 - made) * w for what, w in people.items()} if made < 1 else {}         # whose tests were not made: all as it was
        for (counts, before), w in people.items():
            for positive in (False, True):
                if positive and visits.leave:
                    continue
                what = (not positive or (bool(treated) and visits.after_positive == "treated"), before or (positive and counts and counted))
                seen = made * w * (you == positive)[:, None]
                after[what] = after.get(what, 0.0) + treat(seen, visits.notices == "all" or visits.notices == "later" and day > 0)
        people = after
    out = {name: np.stack(x) for name, x in out.items()}
    # who leaves on being found infected has been counted, if at all, once
    ever = out["by_visit"].sum(0) if visits.leave else sum((w.sum(0) for (_, before), w in people.items() if before), np.zeros(start.shape[1]))
    return dict(out, ever=ever)


# ------------------------------------------------------------------------------------------------------------------
# Putting figures together
# ------------------------------------------------------------------------------------------------------------------

def mixture(values, weights) -> np.ndarray:
    """The average of several (D,) arrays, draw by draw, in proportion to `weights` (rule 10 for the sexes, rule 16 for partners treated)."""
    weights = np.asarray(weights, dtype=float)
    if len(values) != len(weights) or not len(weights) or np.any(weights < 0) or not weights.sum() > 0:
        raise ValueError(f"mixture: {len(values)} values and the weights {weights.tolist()}")
    return sum(x * w for x, w in zip(values, weights) if w > 0) / weights.sum()


def ratio(group, against) -> np.ndarray:
    """group / against, draw by draw: infinite where only the second is 0, nan where both are (rule 28)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.asarray(group, dtype=float) / np.asarray(against, dtype=float)


# ------------------------------------------------------------------------------------------------------------------
# Which inputs a situation used
# ------------------------------------------------------------------------------------------------------------------

def inputs(run: ScenarioRun, scenario, infections, draws: int = 4) -> pd.DataFrame:
    """The dataset rows that the model reads for these infections in this couple, for rule 8: a row each, with

        row, label, param_id, quality, basis    as the dataset has it
        sources       the ids of the sources it cites, a tuple (without the "+" of a source not checked against the paper)
        infections    which of the infections read it
        couple        True if what is read out of the couple reads it, in either calculation
        population    True if solving the population that the outside partners and the couple's past come from reads it

    No figure of the model comes out of this, so it can be asked before any is looked at. How it is found: `Draws` notes every row it is asked
    for (`Draws.used`). But the tables kept by a run and its population hide rows that were read before. So the model is built again with
    `draws` draws and nothing kept, once for each infection in a population that has no other (for an infection imported into the system, with those
    whose multipliers it borrows), and the couple is read out in both calculations, with routine tests and without.

    Only rows of parameters.csv are listed. The numbers in the YAML files (act profiles, counts of partners) are not, nor are studies that a cited source pooled."""
    sc = _couple(run, scenario)
    infections = (infections,) if isinstance(infections, str) else tuple(infections)
    ds, read = run.network.ds, {}
    held = ds.config["network"]["systems"][sc.system]["pathogens"]
    if not infections or set(infections) - set(held):
        raise ValueError(f"scenario {sc.name}: {list(infections)} are not infections of the {sc.system} system ({held})")
    for k in infections:
        for part, rows in _rows_read(run, ds, sc, k, held, draws).items():
            for i in rows:
                read.setdefault(i, {}).setdefault(part, []).append(k)
    table = []
    for i in sorted(read):
        r = ds.rows[i]
        table.append(dict(row=i, label=ds.row_label(i), param_id=r["param_id"], quality=r["quality"], basis=r["basis"],
                          sources=tuple(s.rstrip("+") for s in r["sources"].split(";") if s), infections=tuple(k for k in infections if any(k in ks for ks in read[i].values())),
                          couple="couple" in read[i], population="population" in read[i]))
    return pd.DataFrame(table)


def cited(table: pd.DataFrame) -> dict:
    """{source id: [the labels of the rows that cite it]} from what `inputs` gives."""
    out = {}
    for r in table.itertuples():
        for s in r.sources:
            out.setdefault(s, []).append(r.label)
    return dict(sorted(out.items()))


def _rows_read(run, ds, sc, k, held, draws) -> dict:
    """{"population": rows, "couple": rows} read for infection k alone."""
    imported = ds.config["network"]["systems"][sc.system].get("imported", [])
    config = copy.deepcopy(ds.config)
    config["network"]["systems"][sc.system]["pathogens"] = [j for j in held if j == k or (k in imported and j not in imported)]
    alone = Network(Dataset(ds.root, ds.rows, ds.sources, config, ds._by_param, ds.targets), replace(run.network.opt, n_draws=draws))
    eq = alone.solve(sc.system, "2026")
    population = set(alone.model.draws.used)
    # what the couple reads: from the solved arrays on, with none of the tables that solving left
    for name in ("_L", "_cache", "_dur"):
        getattr(eq, name).clear()
    alone.model.draws.used = {}
    sc = replace(sc, measure="infections")
    settings = {name: getattr(run, name) for name in ("calibrated", "below_one", "couple_budget", "lasting", "backdate", "treats")}
    for calculation in ("network", "simple"):
        again = ScenarioRun(alone, {sc.name: sc}, calculation=calculation, **settings)
        again._rates(sc, k)
        if k in CURABLE:
            _rates(again, sc, k, _met(sc, None))
            if all(isinstance(p.routine, Prevention) for p in sc.people):
                again._rates(_untested(again, sc, (0, 1)), k)
        else:
            _lasting(again, sc, k, 1.0)
    return dict(population=population, couple=set(alone.model.draws.used))
