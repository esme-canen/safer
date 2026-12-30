"""Scenario model, the run: described situations evaluated on the network model's solved 2026 populations.

`ScenarioRun` takes a `Network` and scenarios (`describe.Scenario`) and returns, for each, per-draw arrays with
the keys of `Equilibrium.annual_risk`, so that `analysis.paired` and the existing tables work on them, and the
scenario model's own keys beside them:

    <k>, any, any_ex_hpv, ...   chance of acquiring it at least once in a year (the headline), as `annual_risk` has them
    infections*, qaly*          expected first acquisitions and QALYs lost; `infections_<k>` per infection
    fp_<k>, fp_any, ...         first passage: the chance of being infected at least once within a year, given
                                uninfected today
    per_year_<k>, per_year*     infections per calendar year, reinfections included (curable infections)
    days_infected_<k>, ...      days of the year spent infected (curable infections and HPV): the one measure on which
                                your own testing shows
    days_unaware_hiv            days of the year in which you have HIV and don't know it. Like days infected it does not take you as uninfected today

With no named group (family 0: you and your new partners) the headline is `Equilibrium.annual_risk`, bit for
bit; first passage is the headline; and infections per year and days infected are those of a chain of one, you
alone. For an infection with one site, caught at your outside rate lam and lasting D years: lam / (1 + lam D) and
lam D / (1 + lam D). With several, each site is caught and cleared by itself.

With a named group, each named person brings what they carried on joining (a stock) and what they catch from their
own outside partners (a flow), by site, and `engine` says how much of it reaches you:

    curable infections    the reach reading (the headline): flow x reach, and for someone all of whose partnerships
                          are new the stock, read as "ever". For one established partner of a population type it is
                          `Equilibrium.ongoing_partner`, for a new closed one `closed_group_member`. Where some
                          partnerships are new and some are not, what the established part of the group holds on
                          the day, brought or caught since, is counted by the chance that it reaches you by a way the new
                          partnerships open (`_held_today`: the part followed from its first day, every site a state). Beside it the
                          joint chain of the whole group, every body site of everyone infected or not
                          (`joint="sites"`): first passage, infections per year, days infected.
    a group with a past   where a partnership is from before today, the group is followed from the day it began (`start="met"`):
                          everyone, you too, carried on joining what people dating with their past carry, and it runs out or is
                          passed on until today. What is left of a curable infection in the named people, while you are uninfected,
                          is added to the headline by its reach (`_left_over`), and the joint chain starts from there. A named group that begins
                          today has no past, but its joint chain starts from what everyone carries today, so infections per year and days
                          infected are those of the coming year in both. An infection you brought
                          and still have is not one you catch; one that you brought, lost and get back from a partner is. "long_run":
                          the group has lasted for ever, nothing is left, and what an established part holds is read to first order (flow x carry).
    lasting infections    the group's history is replayed (`lasting="history"`): your risk this year given that you
                          have not been reached so far, with HPV cleared and HIV diagnosed along the way (HIV in a chain that has everyone at once, the
                          others one introduction at a time)
                          ("history_no_removal": neither; a new pair is then `ongoing_partner` exactly). "steady"
                          reads them as curable ones, which is what the population does for a man's ongoing partners.
    protection            a vaccine protects a person entirely or not at all, so each pattern of who is protected
                          among the named people is worked on its own and weighed by its chance, given that you have
                          not been reached so far. Your own protection against hepatitis B is weighed the same way
                          (`susceptible`). Against vaccine-type HPV it is the share of people like you who are
                          protected, in both readings, as with no named group: HPV clears, so "not reached so far"
                          is not "uninfected today", and nobody knows it of themselves.
    known status          a named partner known to have herpes or HIV (`describe.Status`) carried it when they joined and
                          still does: a stock of 1 that never ends, with no inflow and nothing passed to them. What
                          they pass on is the partnership's hazard times `_known_to_pass`: nothing, for HIV that is suppressed. For someone on
                          HIV treatment "suppressed" and "untreated" are two alternatives, weighed as vaccination patterns are. No joint
                          chain is solved for either infection, so the headline is first passage too.

A named person is described by what they do (outside partners a year, a routine, an act profile) or as a
population type (an activity class and a behaviour, `Person.cls`). A described person's rate from outside is
`outside`'s, with the encounters of someone in a group, and their infections last as their own routine has them.
What they carry is the population's figure for people like them: the behaviour nearest their routine
(`_nearest`), between the activity classes that bracket their partner count, until they joined
(`Person.partners_before`) for what they brought and now for what they still catch. A type is read from the
solved arrays as they stand.

The named people may be partnered with each other as well as with you: a group is any connected set of up to six
people. In the reach reading and the replay, an infection that enters at a named person's site keeps that site until it
ends, and whoever it infects on the way to you is one state per person; the joint chain keeps every site. With
`Scenario.tell` true a diagnosis of anyone clears everyone, which in a group of three or more also lowers the reach: a relay
is cleared before passing the infection on. With a `describe.Notification` a notice of it goes round the group, which leaves each of the
others alone, treated or tested, with the chances of `notification.notices_for`; at the moment of the diagnosis, and in every chain for the curable
infections. A test taken because of a notice looks for the infection it is about, at every site the model has for it.

HIV has a chain and rules of its own. Everyone is without it, has it unknowingly, or has been diagnosed, and someone diagnosed passes nothing on
and can't catch it again. With `lasting="history"` that chain is the group's history, whether or not anyone is notified: your risk (`engine.replay_found`)
and `days_unaware_hiv` (`engine.unaware_share`) both come from it. The diagnosed person notifies every named partner under any setting, `tell` true too
(`notification.hiv_notices`); whoever is notified and goes to be tested is found if they have it, and then notifies every partner of theirs in turn.

Two calculations, as in the strategy notebook. The network calculation takes what comes from outside partners from
the solved population (`outside`), with its multipliers kappa and its exposure elasticity gamma. The simple
calculation (`simple()`) takes it from `Model.per_partner_risk_by_site`: survey prevalence, every partner adding
equally, no kappa, no gamma. A named person's own infections come the same way in each (`_brings`,
`_brings_simple`). Everything inside the group is shared, so where the two agree that says nothing about the
hazard across a named partnership.

The rules for reading the results are functions at the end of the file, as docs/scenario_model.md fixed them before
any result ("Rules fixed before the numbers"): `compare` (a ratio, its interval and a verdict in words),
`reading_gap` (the reach reading against first passage), `threshold` (how uncertain a scenario's ratio already is)
and `screen` (which inputs a tool would offer); and from the document's section on notification, `share_of_perfect`.

The population is left as it was. `Equilibrium` keeps the tables its ego layer builds in `_L`, `_cache` and `_dur`,
keyed by strategy name and partner count; every call into it from here is followed by taking out what the call
added (`_background`). Strategies the scenario layer needs are registered in `network.model.cfg["strategies"]` under
names derived from their contents (`strategy_name`, `edge_name`) and never redefined, because those tables are keyed
by name. Nothing here writes into an array the network, the model or this class returned.
"""

from __future__ import annotations

import copy
import hashlib
import itertools
import json
import math
from dataclasses import asdict, replace
from types import SimpleNamespace

import numpy as np
import pandas as pd

from ..analysis import paired
from ..model import COUNTED_APART, CURABLE, HPV_TYPES, TRICH
from ..network import Network, _condoms
from ..person import KNOWN_AND_IN_POOL
from . import describe, engine
from .describe import Prevention, Scenario, Notification
from .notification import hiv_notices, notices_for

ERA = "2026"            # the only era a scenario is evaluated in
SETTINGS = ("calculation", "calibrated", "below_one", "couple_budget", "lasting", "backdate", "joint", "treats", "most_sites", "couples_differ", "start",
            "treatment_fails", "chunk")        # `ScenarioRun`'s own, each kept under its name

# `Equilibrium.annual_risk`'s groups of infections; the first-passage reading has three of them
GROUPS = {"any": lambda k: True, "any_ex_hpv": lambda k: k not in HPV_TYPES, "any_ex_hpv_trich": lambda k: k not in COUNTED_APART,
          "hpv": lambda k: k in HPV_TYPES, "curable": lambda k: k in CURABLE}
FP_GROUPS = ("any", "any_ex_hpv_trich", "hpv")
CARRIES_MORE = 1.25     # the flag "entry floored": what a named person carries today over the population's figure. Fixed before any result
CROWDED = 0.2           # the flag "overlap": the crowding index, the odds that an infection is somewhere in the group. Fixed before any result
BAND = 1.1              # the verdict: a median ratio within this factor of 1 is "same". Fixed before any result
WORTH_SHARING = 0.1     # `share_of_perfect`: the least that perfect notification must do, as a share of the measure with nobody notified. Fixed before any result
JUDGED = 0.9            # the share of draws that must give a finite number for E, W and D to be read. Fixed before any result


def _days(x) -> float | None:
    """A testing interval as the one number it is: 91, 91.0 and numpy's 91 are equal as pieces, and so one strategy."""
    return None if x is None else float(x)


def strategy_name(p: Prevention) -> str:
    """The name under which a person's pieces are registered as a strategy: derived from the contents, so pieces
    that compare equal always give the same name and different pieces never share one."""
    pieces = dict(asdict(p), testing_interval_days=_days(p.testing_interval_days), trich_test_interval_days=_days(p.trich_test_interval_days))
    return "net__scn_" + hashlib.sha256(json.dumps(pieces, sort_keys=True).encode()).hexdigest()[:10]


def strategy_spec(p: Prevention) -> dict:
    """A person's pieces as a concrete strategy (no `adherence` list, so `expand_strategies` leaves it alone)."""
    return dict(label="scenario", native_era=None, condoms={"vaginal": p.condoms, "anal": p.condoms, "oral": "none", "barrier": "none"},
                vaccines=p.vaccines if p.vaccines == "cohort" else list(p.vaccines), testing_interval_days=_days(p.testing_interval_days),
                prep=p.prep, doxypep=p.doxypep, trich_test_interval_days=_days(p.trich_test_interval_days), status_disclosure=p.status_disclosure)


def edge_name(mode: str, doxypep: bool, prep: str) -> str:
    """The name of the strategy for the encounters of a named partnership: condoms in `mode` ("always", scaled to the
    partnership's share of acts, or "realistic") and the recipient's own doxyPEP and PrEP."""
    return f"net__scn_edge_{mode}{'_doxy' if doxypep else ''}{'' if prep == 'none' else '_' + prep}"


def wrong_settings(**settings) -> list[str]:
    """What is wrong with the values of these settings of `ScenarioRun`, as messages; `describe.validate` asks the same of an input's levels."""
    allowed = {"calculation": ("network", "simple"), "below_one": ("linear", "power"), "lasting": ("history", "history_no_removal", "steady"),
               "backdate": (True, False), "joint": ("sites", "lumped"), "treats": ("site", "person"), "couples_differ": (True, False), "start": ("met", "long_run"),
               "treatment_fails": (True, False)}
    wrong = [f"{name}={x!r}: one of {allowed[name]}" for name, x in settings.items() if name in allowed and x not in allowed[name]]
    budget = settings.get("couple_budget")
    if budget is not None and not (describe._number(budget) and budget > 0):
        wrong.append(f"couple_budget={budget!r}: a positive number of new partners a year, or None")
    sites = settings.get("most_sites", 1)
    if not isinstance(sites, int) or isinstance(sites, bool) or sites < 1:
        wrong.append(f"most_sites={sites!r}: a positive whole number of body sites")
    return wrong


class ScenarioRun:
    """Scenarios evaluated on one `Network`; every result is per draw, and runs on one network are paired.

    scenarios      {name: Scenario}, each under its own `name`; more are taken in by `add`, or by asking for their result
    calculation    "network" or "simple": where what comes from outside partners is taken from (module docstring)
    calibrated     False: every multiplier kappa set to 1 in the rates of you and of described people, as
                   `PersonRun(calibrated=False)`; the populations stay as solved
    below_one      fewer than one outside partner a year: "linear", N times the rate at one partner a year (someone
                   with one outside partner every five years has, in a fifth of years, the year of someone with one),
                   or "power", the population's N^gamma
    couple_budget  heterosexual people and WSW: someone with a named partnership has, with each outside partner, the
                   encounters of a person with this many new partners a year, or their own count if that is higher.
                   None: the encounters of someone dating with their own count
    lasting        how a named group's lasting infections are read: "history" (the group's past is replayed; HPV clears
                   and HIV is diagnosed along the way), "history_no_removal" (the same with nothing ending) or "steady"
                   (as curable infections, each lasting the years the population counts it as transmissible in a
                   type: nan where it counts none, an imported infection or a partner who is not described as a type)
    backdate       what a named person carried on entering is set so that they carry the population's figure today;
                   False: the population's figure is what they carried on entering
    joint          the joint chain behind first passage, infections per year, days infected and the crowding index: "sites",
                   where every body site of everyone in the group is infected or not (`engine.site_chain`), or "lumped",
                   where every person is, with rates averaged over sites (`engine.stationary`, `today`, `first_passage`).
                   docs/scenario_model.md wrote its rules for the lumped one. The headline reads neither
    treats         joint="sites": what a diagnosis clears where nobody is notified: the "site" it was made at, as the
                   population model has it, where each site has a course of its own; or every site of the "person", as the
                   usual treatments do. With `tell` true it clears everyone either way; with a `Notification`, what a test taken because
                   of a notice finds is cleared in the same way
    treatment_fails   whether a share of the treatments of a curable infection leave the person infected
                   (`treatment_failure_share`, one row an infection): then a diagnosis clears nothing in them and the infection goes
                   on at the same rates, so it can be found again (`_with_failure`). False: treatment always works, as it does
                   everywhere else in the project, so that a described person's infections last exactly as long as those of the
                   population type they are read from. docs/scenario_model.md, change 14
    most_sites     joint="sites": the most body sites a group's chain may have for one infection. A larger group is worked
                   lumped, for that infection, and `parts` says so. Five heterosexual people in a line have 12 sites if you are a
                   man and 13 if you are a woman, so the same group can be worked differently in two places: say which chain
                   beside any figure compared across them. At 4,000 draws a chain of 12 sites takes about 10 s and each site more
                   about three times as long; memory is about 0.6 GB at 15 sites and 4 GB at 18, whatever the draws
    couples_differ    False: what varies between draws is uncertainty about one figure, as everywhere in the project. True: for
                   herpes in a group with a partner known to have it, the draws are read as couples who differ, so that the
                   ones with high hazards have mostly left "not infected so far". The year's risk is then one number,
                   the same in every draw, and falls with the years together (`_over_couples`)
    start          where a group with a partnership from before today stands today in a curable infection (and HPV, in the joint chain).
                   "met": it is followed from the day it began, when everyone, you too, carried what people dating with
                   their past carry (`Person.partners_before`), each from the day they joined. "long_run": nobody's past is
                   read, and the group is taken to have been as it is for ever, so that one without outside partners has
                   lost every curable infection. The two agree for a group that has been together long enough. For one that begins today
                   the headline and first passage are the same; infections per year, days infected and the crowding index are over the coming
                   year with "met", from what everyone carries today, and of the long run otherwise. With nobody named nothing depends on it
    chunk          draws per block where the engine holds a matrix for every draw

    `model` is the network's, so `analysis.sensitivity(run, x)` works."""

    def __init__(self, network: Network, scenarios: dict[str, Scenario] | None = None, *, calculation: str = "network", calibrated: bool = True,
                 below_one: str = "linear", couple_budget: float | None = 5.0, lasting: str = "history", backdate: bool = True,
                 joint: str = "sites", treats: str = "site", most_sites: int = 12, couples_differ: bool = False, start: str = "met",
                 treatment_fails: bool = True, chunk: int = 1000):
        # each changes what a scenario would name or count: a second structure for some infections, established partners in
        # the background that a scenario then names again, another definition of a new partnership. With them refused,
        # `eq.st_of(k)` is `eq.st` for every infection; the lines below that repeat `Equilibrium.person` read `eq.st`, as it does
        refused = [f"{name}={value}" for name, value in (("caught_once", True), ("overlap", True), ("budget", False))
                   if getattr(network.opt, name) == value]
        if refused:
            raise ValueError(f"the scenario model does not run on a network built with NetOptions({', '.join(refused)})")
        wrong = wrong_settings(calculation=calculation, below_one=below_one, couple_budget=couple_budget, lasting=lasting, backdate=backdate,
                               joint=joint, treats=treats, most_sites=most_sites, couples_differ=couples_differ, start=start,
                               treatment_fails=treatment_fails)
        if wrong:
            raise ValueError("; ".join(wrong))
        self.network, self.model = network, network.model
        self.calculation, self.calibrated, self.below_one, self.couple_budget = calculation, calibrated, below_one, couple_budget
        self.lasting, self.backdate, self.chunk = lasting, backdate, chunk
        self.joint, self.treats, self.most_sites, self.couples_differ, self.start = joint, treats, most_sites, couples_differ, start
        self.treatment_fails = treatment_fails
        self.scenarios: dict[str, Scenario] = {}
        self._results: dict = {}        # Scenario -> (risk, parts)
        self._bg: dict = {}             # outside rates
        self._H: dict = {}              # one-encounter log-escapes, and
        self._tables: dict = {}         # what the engine makes of a group's hazards: neither depends on the background, so `variant` shares both,
        self._solved: dict = {}         # and the joint chains over sites and what is left over, by `SiteRates.key`: two scenarios often come to the same one
        self._eq: dict = {}             # system -> the population as this run reads it
        misfiled = [f"scenario {sc.name}: filed under {key!r} (a scenario is asked for by its own name)" for key, sc in (scenarios or {}).items()
                    if key != sc.name]
        if misfiled:
            raise ValueError("scenario validation failed:\n  " + "\n  ".join(misfiled))
        self.add(*(scenarios or {}).values())

    def simple(self) -> "ScenarioRun":
        """The second calculation: the same network, scenarios and options, with the background from the strategy model."""
        return self.variant(calculation="simple")

    def variant(self, **options) -> "ScenarioRun":
        """A run on the same network with the same scenarios and settings, but for the ones given."""
        now = {name: getattr(self, name) for name in SETTINGS}
        other = ScenarioRun(self.network, self.scenarios, **{**now, **options})
        other._H, other._tables, other._solved = self._H, self._tables, self._solved
        return other

    # ---------------------------------------------------------------------------------------------- scenarios
    def add(self, *scenarios: Scenario) -> None:
        """Take scenarios in: each is checked (`describe.check`, and here what needs the population's structure) and
        the strategies its people's pieces need are registered. Raises ValueError with every message, each naming
        its scenario, and then takes none of them in. A name stands for one scenario: a different one under a name
        already in the run, or given twice in one call, is refused; the same one again changes nothing."""
        errors, named = [], dict(self.scenarios)
        for sc in scenarios:
            found = describe.check(self.network.ds, sc)
            found = found or self._not_held(sc)
            if not found and named.setdefault(sc.name, sc) != sc:
                found.append(f"scenario {sc.name}: another scenario of that name is in this run or in this call")
            errors += found
        if errors:
            raise ValueError("scenario validation failed:\n  " + "\n  ".join(errors))
        for sc in scenarios:
            for p in sc.people:
                if isinstance(p.routine, Prevention):
                    self._register(strategy_name(p.routine), strategy_spec(p.routine))
        self.scenarios.update(named)

    def _not_held(self, sc: Scenario) -> list[str]:
        """Messages for behaviours the system does not hold in 2026 (heterosexual people and WSW hold no quarterly
        testers): such a behaviour has no solved type to read a duration or a prior from."""
        st = self.network.structure(sc.system, ERA)
        out = []
        for p in sc.people:
            side = describe.side_of(self.network.ds, sc, p)
            if describe.routine_kind(self.network.ds, p.routine) == "behaviour" and p.routine not in st.behaviours[side]:
                out.append(f"scenario {sc.name}: person {p.name}: the {sc.system} system holds no {p.routine} {side} in {ERA}")
            b2 = dict(p.who).get("partner_behaviour")
            if b2 is not None and b2 not in st.behaviours[st.partner[side]]:
                out.append(f"scenario {sc.name}: person {p.name}: who: the {sc.system} system holds no {b2} partners in {ERA}")
        return out

    def _register(self, name: str, spec: dict) -> str:
        """Make a strategy known to the network's model under `name`, unless it is already: a name is never redefined."""
        self.model.cfg["strategies"].setdefault(name, spec)
        return name

    def _scenario(self, scenario: Scenario | str) -> Scenario:
        """The scenario of this run that is meant: by name, or one equal to the `Scenario` given, which is taken in
        first if the run does not have it. Always the run's own object, the one whose strategies were registered."""
        if isinstance(scenario, str):
            return self.scenarios[scenario]
        if self.scenarios.get(scenario.name) != scenario:
            self.add(scenario)
        return self.scenarios[scenario.name]

    # ---------------------------------------------------------------------------------------------- results
    def risk(self, scenario: Scenario | str) -> dict[str, np.ndarray]:
        """{key: (D,)} for one scenario (a `Scenario`, or the name of one in this run): `describe.output_keys`.
        Cached; do not modify the arrays."""
        return self._result(scenario)[0]

    def metrics(self, scenario: Scenario | str, partners=None) -> dict[str, np.ndarray]:
        """`risk(scenario)`. `partners` is ignored: it is there so that `analysis.paired(run, a, b, metric, None,
        run_b=other)` works as it stands."""
        return self.risk(scenario)

    def like_for_like(self, scenario: Scenario | str) -> dict[str, np.ndarray]:
        """`risk` of the scenario with your unnamed ongoing partners taken out: `risk(scenario)` itself where you have
        none. It is the reference the simple calculation, which has no such partners, compares with. The altered
        scenario is not taken into the run: it is nobody's to ask for by name."""
        sc = self._scenario(scenario)
        bare = replace(sc, people=(replace(sc.people[0], ongoing=0.0), *sc.people[1:])) if sc.people[0].ongoing != 0 else sc
        if bare not in self._results:
            self._results[bare] = self._evaluate(bare)
        return self._results[bare][0]

    def parts(self, scenario: Scenario | str) -> dict:
        """What a scenario's result is made of, per infection k, each (D,):

            new            cumulative hazard a year from your own outside partners
            immune         share of people like you protected by vaccination
            susceptible    the chance that you are not protected: `1 - immune`, or for hepatitis B with an established
                           partnership that chance given that the group has not reached you so far
            first_passage  chance of being infected within a year, given uninfected today and unprotected
            per_year       infections per calendar year (curable infections), in spells of being infected at some site: one more
                           each time you go from clear at every site to infected. With `treats="site"` someone treated
                           at one site is often still infected at another, so a spell can last far longer than one
                           infection, and there are fewer of them than of infected sites
            joint          which joint chain `first_passage`, `per_year`, `overlap` and the days infected come from (curable
                           infections and HPV): "sites", "lumped", or "lumped: 15 sites, limit 12" where the group has more
                           sites than `most_sites`. In "sites" your own outside rate is spread over your sites so that they
                           add up to the rate of catching it at any site, one site at a time, which keeps first passage equal to
                           the headline where nobody is named. One partner often infects two sites at once, and then
                           your days infected are too few: unscaled rates would give about 1.2 (chlamydia) to 1.4 times
                           (gonorrhea) as many for heterosexual people, and that is too many. Named people's are
                           unscaled, as the reach reading counts them
            overlap        the crowding index: the odds that the infection is somewhere in the group, you included, at a
                           random moment, if you are not protected (curable infections and HPV, the ones the joint
                           chain is solved for); with no named group the group is you alone. `per_year`, `overlap` and the days infected are
                           over the coming year for a named group (`start="met"`), from how it stands today: as its history has left it, or, for
                           one that begins today, with what everyone carries today, you too. They are those of an arrangement that has
                           lasted for you alone and with `start="long_run"`. A group followed for long enough comes to the same
                           numbers, which is why you are not taken to be uninfected today in them: in the long run you are
                           not either. The days infected so hold what is left of an infection you brought yourself;
                           `per_year` counts only new ones
            group          cumulative hazard a year that the named group adds to `new` (the reach reading)
            group_intro    expected first acquisitions a year from the group, per introduction
            group_lumped   curable infections: `group` with every named person taken as one state from the start, as
                           the lumped joint chain takes them, where `group` keeps the site at which an infection enters.
                           The headline rebuilt on it (`susceptible` x (1 - exp(-(`new` + `group_lumped`)))) against
                           the headline is the part of the gap between the two readings that lumping makes with
                           `joint="lumped"`. Equal to `group` for an infection with one compartment
            left_over      curable infections: the part of `group` that comes from what people carried on joining, you too, and is not from
                           anybody's outside partners since: the chance that some of it is in the named people today and
                           reaches you, given that you are uninfected today (`_left_over`). 0 with `start="long_run"`, and for a
                           group that begins today, where each `stock` says it. Where `held_today` is read it is in that, and not added
            held_today     curable infections, where some partnerships are new and some are not: the part of `group` that is what the
                           established part holds today, brought or caught since. It is the chance that any of it ever reaches you, given that
                           you are uninfected today, less, where you are in that part yourself, what its people caught and would have
                           given you anyway (`_held_today`). 0 for any other group, and where `day_read` is not "sites"
            day_read       curable infections: how `held_today` was come by: "sites", every body site of the group a state; or "first order: 15
                           sites, limit 12" where there are too many (`most_sites`), and each seed's `carry` and `left_over` stand in for it.
                           None where no partnership is new beside an established one, and with `start="long_run"`
            group_path     curable infections: what a table could give in place of the chain: `group` with each
                           seed's `path` in place of its `reach`, and of what an established part holds on the day only what
                           people brought (a path product has nothing for the rest)
            seeds          a list with, for each named person's site, a dict: `member` (the name), `site`, `stock`
                           (the chance that they carry it there today, if they are not protected), `flow` (their
                           acquisitions there a year from their own outside partners) and `reach` (the chance that
                           one such infection reaches you; for a replayed infection, within the year, given that it
                           was there when the person entered and has not reached you so far; HIV with `lasting="history"` has none, because
                           everyone is followed at once). For an infection
                           read by reach, `stock` is only what someone all of whose partnerships are new brought
                           on the day. It is 0 for anyone with an established partnership, which does not say that
                           they carry nothing today. In a group that is followed, `brought` is what they carried on the day they joined, and `left` the chance
                           that something they or anyone else brought is there today, given that you are uninfected. Where `day_read` is
                           "sites" there is also `held`: the chance that it is there today from any source, given the same (0 for someone
                           joining today). It says what they carry, and not what of that reaches you: `held_today` is one figure for the group.
                           Otherwise there is `carry` in its place, what the established part holds on
                           the day of what this seed brings in, per unit of `flow` and to first order, counted by the reach that only
                           the new partnerships open: 0 unless some partnerships are new and some are not, and it
                           can be below 0 with notification, which is a limit of the reading and no measurement of
                           what notification does (`_reach_reading`). Also `path` (`engine.path_product`). For a
                           replayed infection also `entry` (what they carried on entering) and `carried` (what
                           that and `flow`, less what has ended, make them carry today: `stock` itself where the
                           entry was back-dated and neither of its limits binds). And for an infection the person
                           is known to have, `known`: the status as the scenario gives it. Then `stock` is 1 and `flow` 0
            flags          warnings to print beside the scenario's row, in the order of the system's infections; they
                           change no figure. "entry floored: <k>" where a named person carries more of a lasting
                           infection today than the population does (`_carries_more`); "overlap: <k>" ("several at
                           once") where the median of `overlap` over draws is above `CROWDED`, with nobody named too

        The group's entries are empty where there is no named group."""
        return self._result(scenario)[1]

    def _result(self, scenario) -> tuple:
        sc = self._scenario(scenario)
        if sc not in self._results:
            self._results[sc] = self._evaluate(sc)
        return self._results[sc]

    def group_rates(self, scenario: Scenario | str, k, pattern=()) -> engine.GroupRates:
        """The plain arrays `engine` takes for infection k in a scenario's named group: member 0 is you, then the named
        people in the scenario's order, with one seed for each site of each named person. `pattern` is a tuple of
        (member's number, what is so of them). "protected", by vaccination: they stay in the group and neither
        catch the infection nor pass it on (`GroupRates.protected`, the form every function of the engine takes).
        Everyone else is taken as not protected, so their stock and flow are shares of the unprotected. For HIV,
        "suppressed" or "untreated" has to be said of each person on treatment, and of nobody else.

        The removal rates are the ones the reach chain and the replay use under this run's `lasting`. Under
        "history_no_removal" HPV therefore never ends in them (`rho` is 0). Under "steady" there are no rates for a lasting
        infection the system imports, or with a named person who is not described as a population type (the
        population counts no duration for either): ValueError.

        `fp_<k>` and `days_infected_<k>` come from these arrays with `joint="lumped"` only, HPV's clearance put back;
        otherwise from `site_rates`."""
        sc, gone, suppressed = self._asked(scenario, k, pattern)
        rates = self._rates(sc, k, suppressed)["rates"]
        return rates.protected(gone) if gone else rates

    def site_rates(self, scenario: Scenario | str, k, pattern=()) -> engine.SiteRates:
        """The arrays the joint chain over sites takes, for a curable infection or HPV: as `group_rates`, refusals included, with
        every site of every person, yours too, in place of the person (`_by_site`). HPV clears in them whatever `lasting` is."""
        sc, gone, _ = self._asked(scenario, k, pattern)
        if k not in CURABLE and k not in HPV_TYPES:
            raise ValueError(f"scenario {sc.name}: no joint chain is solved for {k}, which is never lost")
        rates = self._by_site(sc, k, self._rates(sc, k))
        return rates.protected(gone) if gone else rates

    def _asked(self, scenario, k, pattern) -> tuple:
        """(the scenario, [the protected members' numbers], (the numbers of those on HIV treatment taken as suppressed)) of a call
        for a named group's rates; raises where there are none, or the pattern does not fit the group."""
        sc = self._scenario(scenario)
        if not sc.partnerships:
            raise ValueError(f"scenario {sc.name}: has no named group")
        unknown = [what for _, what in pattern if what not in ("protected", "suppressed", "untreated")]
        if unknown:
            raise ValueError(f"scenario {sc.name}: pattern alternative {unknown[0]!r} is not 'protected', 'suppressed' or 'untreated'")
        said, treated = [member for member, what in pattern if what != "protected"], self._treated(sc, k)
        if sorted(said) != treated:
            raise ValueError(f"scenario {sc.name}: the pattern says 'suppressed' or 'untreated' for {k} of members {sorted(said)}; "
                             f"it has to say one of them of each member on treatment, {treated}, and of nobody else")
        missing = self._no_steady_figure(sc, k)
        if missing:
            raise ValueError(f"scenario {sc.name}: lasting='steady' has no rates for {k}, {missing}")
        return sc, sorted(member for member, what in pattern if what == "protected"), tuple(member for member, what in pattern if what == "suppressed")

    def on_treatment(self, scenario: Scenario | str, k) -> list:
        """The numbers of the named people on HIV treatment of whom nobody knows whether they are suppressed; empty for another infection."""
        return self._treated(self._scenario(scenario), k)

    def _treated(self, sc: Scenario, k) -> list:
        """`on_treatment` for a scenario that need not be in the run: `like_for_like` evaluates a copy under the name of the one it is made from."""
        return [j for j, p in enumerate(sc.people) if self._known(p, k) == "on_treatment"]

    def _evaluate(self, sc: Scenario) -> tuple:
        """(risk, parts) of one scenario. The headline keys are built line for line as `Equilibrium.annual_risk`
        builds them, sums accumulated from zeros in the order of the system's infections, and what a named group
        adds is added only where there is one: with none they are `annual_risk`'s arrays bit for bit."""
        nw, you = self.network, sc.people[0]
        eq = self._population(sc.system)
        side = describe.side_of(nw.ds, sc, you)
        g, host, D = nw.g, nw.host(sc.system, side), nw.D
        established = any(describe.age(ps) > 0 for ps in sc.partnerships)
        out, extra = {}, {}
        parts = {name: {} for name in ("new", "immune", "susceptible", "first_passage", "per_year", "joint", "overlap", "group", "group_intro",
                                       "group_lumped", "group_path", "left_over", "held_today", "day_read", "seeds")}
        parts["flags"] = []
        log_escape, count = ({name: np.zeros(D) for name in GROUPS} for _ in range(2))
        fp_log_escape = {name: np.zeros(D) for name in FP_GROUPS}
        qaly, per_year, per_year_ex_trich, days, days_ex_trich = (np.zeros(D) for _ in range(5))
        for k in eq.pathogens:
            hazard, intro, immune = self._new_partners(sc, k)
            sus, first = 1 - immune, hazard
            chained = k in CURABLE or k in HPV_TYPES             # the infections the joint chain is solved for
            if sc.partnerships:
                group = self._group(sc, k, immune)
                first, intro = hazard + group["first"], intro + group["intro"]
                # Your own protection is weighed by "not reached so far" only where that is "uninfected today": hepatitis B. HPV
                # clears, so for it the event is known of nobody, and after ten years with a partner who has outside partners it
                # would make you almost surely protected, against your own outside partners too: the share of people like you stays.
                if established and "unreached" in group and k not in HPV_TYPES:
                    sus = self._unprotected(immune, group["unreached"])
                parts["group"][k], parts["group_intro"][k], parts["seeds"][k] = group["first"], group["intro"], group["seeds"]
                if self._carries_more(group["seeds"]):
                    parts["flags"].append(f"entry floored: {k}")
                if k in CURABLE:
                    parts["group_lumped"][k], parts["group_path"][k] = group["lumped"], group["path"]
                    parts["left_over"][k], parts["held_today"][k], parts["day_read"][k] = group["left_over"], group["held_today"], group["day_read"]
            out[k] = sus * -np.expm1(-first)
            out[f"qaly_{k}"] = sus * intro * g("qaly_loss_per_infection", k, ERA, host=host)
            qaly = qaly + out[f"qaly_{k}"]
            extra[f"infections_{k}"] = sus * intro
            if k == "hiv":
                extra[f"days_unaware_{k}"] = 365.0 * self._unaware(sc)
            if sc.partnerships and chained:
                chain = group
                extra[f"fp_{k}"], parts["first_passage"][k] = group["fp"], group["first_passage"]
            else:
                # Given uninfected today, the chance within the year is the headline: with no named group nobody else's state
                # today matters, and HSV-2, HIV and hepatitis B are never lost, so "not reached so far" is "uninfected today".
                extra[f"fp_{k}"], parts["first_passage"][k] = out[k], -np.expm1(-first)
                if chained:
                    # the chain of one, infected for the share x / (1 + x) of the time
                    x, which = self._alone(sc, k, hazard)
                    chain = dict(infected=x / (1 + x), per_year=hazard / (1 + x), overlap=x, joint=which)
            for name, member in GROUPS.items():
                if member(k):
                    log_escape[name] = log_escape[name] + np.log1p(-out[k])
                    count[name] = count[name] + sus * intro
                    if name in FP_GROUPS:
                        fp_log_escape[name] = fp_log_escape[name] + np.log1p(-extra[f"fp_{k}"])
            parts["new"][k], parts["immune"][k], parts["susceptible"][k] = hazard, immune, sus
            if chained:
                parts["overlap"][k], parts["joint"][k] = chain["overlap"], chain["joint"]
                if np.median(chain["overlap"]) > CROWDED:            # nan, where the reading has no figure for the infection, is not above it
                    parts["flags"].append(f"overlap: {k}")
                extra[f"days_infected_{k}"] = (1 - immune) * (365.0 * chain["infected"])
                if k in CURABLE:
                    extra[f"per_year_{k}"] = parts["per_year"][k] = chain["per_year"]
                    per_year, days = per_year + extra[f"per_year_{k}"], days + extra[f"days_infected_{k}"]
                    if k != TRICH:
                        per_year_ex_trich, days_ex_trich = per_year_ex_trich + extra[f"per_year_{k}"], days_ex_trich + extra[f"days_infected_{k}"]
        for name in GROUPS:
            out[name] = -np.expm1(log_escape[name])
        out.update(infections=count["any"], infections_ex_hpv=count["any_ex_hpv"], infections_ex_hpv_trich=count["any_ex_hpv_trich"],
                   infections_curable=count["curable"], qaly=qaly)
        out.update(extra)
        out.update({f"fp_{name}": -np.expm1(fp_log_escape[name]) for name in FP_GROUPS})
        out.update(per_year=per_year, per_year_ex_trich=per_year_ex_trich, days_infected=days, days_infected_ex_trich=days_ex_trich)
        return out, parts

    @staticmethod
    def _carries_more(seeds) -> bool:
        """Whether some named person, at some site, carries more of a replayed infection today than the population's
        figure for people like them: the median of `carried` / `stock` above `CARRIES_MORE`, over the draws in which
        the population's figure is above 0. It happens where their outside partners alone, over the years since they
        joined, bring more than that figure, so that the entry was floored at 0; with `backdate=False`, also where
        the inflow is counted on top of the figure. For someone whose past is stated the figure is the one for that
        past. A warning only: nothing is corrected. `seeds`: `parts`' dicts; one read by reach has no `carried`."""
        for seed in seeds:
            some = seed["stock"] > 0
            if "carried" in seed and some.any() and np.median(seed["carried"][some] / seed["stock"][some]) > CARRIES_MORE:
                return True
        return False

    @staticmethod
    def _unprotected(immune, unreached) -> np.ndarray:
        """(D,) the chance that you are not protected by vaccination, given that the group has not reached you so far
        (`unreached`: the chance of that for someone who is not protected). Someone a group has not infected in ten
        years is more likely protected: you are one more two-way alternative, weighed as the named people's are.
        `1 - immune` itself where nobody is protected. Only for an infection that is never lost: there, not having
        been reached is being uninfected today."""
        some = immune > 0
        return np.where(some, (1 - immune) * unreached / np.where(some, immune + (1 - immune) * unreached, 1.0), 1 - immune)

    # ---------------------------------------------------------------------------------------------- the named group
    def _group(self, sc: Scenario, k, immune) -> dict:
        """What the scenario's named group does with infection k, each (D,):

            first, intro    the cumulative hazard a year that the group adds to your own outside partners' (the reach
                            reading), and the expected first acquisitions, per introduction
            lumped, path    curable infections: `first` with every person one state, and from path products (`_reach_reading`)
            left_over       curable infections: the chance that what is left of what people brought on joining reaches you (`_left_over`)
            held_today, day_read    curable infections: the chance that what an established part holds on the day new partnerships
                            begin reaches you by them (`_held_today`), and how that was read (`_way_to_read_the_day`), as `parts` has them
            unreached       replayed infections: the chance that the group has not reached you so far, if you are not protected
            seeds           `parts`' list of dicts

        and, for a curable infection or HPV, from the joint chain of the whole group, you included, with everyone's
        outside partners on:

            first_passage   the chance that you are infected within a year, given uninfected today and not protected
            fp              the same times the share of people like you who are not protected (`immune`: the protected
                            share, (D,)), as the headline of a scenario with no named group has it
            infected        the chance that you are infected at a random moment, if you are not protected
            per_year        your infections per calendar year, reinfections included
            overlap         the odds that the infection is somewhere in the group at a random moment
                            (these three over the coming year, or in the long run: `parts`, `overlap`)
            joint           which chain it was, as `parts` says it

        A vaccine protects a named person entirely or not at all: each pattern of who is protected is worked on its
        own and they are combined by their chances. Someone on HIV treatment is suppressed or untreated in the same way.
        No infection has both kinds of alternative."""
        D, curable = self.network.D, k in CURABLE
        if self._no_steady_figure(sc, k):
            nan = np.full(D, np.nan)
            return dict(first=nan, intro=nan, seeds=[], first_passage=nan, fp=nan, infected=nan, overlap=nan, joint=self.joint)
        built = self._rates(sc, k)
        base = built["rates"]
        patterns = self._alternatives(sc, k, built)
        weights = np.stack([w for _, w in patterns])

        # a lasting infection read as steady is read as the population's, which has no beginning
        followed = curable and self._followed(sc)

        def kept(gone, work, rates):
            key = (sc, k, gone, self.lasting, followed, self.treatment_fails)
            if key not in self._tables:
                self._tables[key] = work(rates)
            return self._tables[key]

        if curable or self.lasting == "steady":
            # a protected person stays in the group, idle: `engine.carry` reads from the partnerships who is established
            each = [(gone, base.protected(gone) if gone else base) for gone, _ in patterns]
            # what the established part holds on the day new partnerships begin: as it is, or to first order (`engine.carry`)
            way = self._way_to_read_the_day(sc, k, built) if followed else None
            tables = [kept((gone, way == "sites"), lambda rates: self._reach_tables(rates, since_joining=followed, carry=way != "sites"), rates) for gone, rates in each]
            left = self._left_over(sc, k, built, tables[0]) if followed else None
            held = self._held_today(sc, k, built) if way == "sites" else None
            read = [self._reach_reading(rates, table, left, held) for (_, rates), table in zip(each, tables)]
            intro = sum(w * r["intro"] for r, w in zip(read, weights))
            # No curable infection has a vaccine, so there is one pattern. The steady reading is linear in the introductions.
            out = dict(first=read[0]["first"], intro=intro, lumped=read[0]["lumped"], path=read[0]["path"]) if curable else dict(first=intro, intro=intro)
            if curable:
                out.update(left_over=np.zeros(D) if left is None else left["reached"][0], held_today=np.zeros(D) if held is None else held["reached"][0], day_read=way)
            per_seed = [dict(reach=r, path=p) for r, p in zip(read[0]["reach"], read[0]["path_product"])]
            for name, rows in (("carry", None if held is not None else read[0]["carry"]), ("held", None if held is None else held["here"]),
                               ("brought", None if left is None else left["brought"]), ("left", None if left is None else left["here"])):
                per_seed = per_seed if rows is None else [dict(seed, **{name: row}) for seed, row in zip(per_seed, rows)]
        else:
            year, tables = self._replayed(sc, k, built, patterns)
            out = dict(first=year["first"], intro=year["intro"], unreached=year["U0"])
            per_seed = [{}] * len(built["seeds"]) if self._by_diagnosis(k) else [dict(reach=r) for r in tables[0]["K"]]
        out["seeds"] = [dict(note, **more) for note, more in zip(built["seeds"], per_seed)]
        if curable or k in HPV_TYPES:
            out.update(self._joint_chain(sc, k, built, patterns, immune))
        return out

    def _alternatives(self, sc: Scenario, k, built) -> list:
        """`_patterns` of the group `built` (`_rates`): who is protected by vaccination, or for HIV which of the people on treatment are suppressed."""
        treated = {j: self.network.g("hiv_on_treatment_suppressed_share", k, ERA) for j in self._treated(sc, k)}
        return self._patterns({**built["immune"], **treated})

    def _replayed(self, sc: Scenario, k, built, patterns, years: float = 1.0) -> tuple:
        """(`engine.year_risk` over the coming `years`, the tables of each pattern that it was made from) for a replayed infection, given that the
        group has not reached you so far."""
        if self._by_diagnosis(k):
            groups, notices = self._hiv_groups(sc), hiv_notices(self, sc.name)
            tables = [engine.replay_found(rates, start, notices, years, aware) for rates, start, aware, _ in groups]
            return engine.year_risk(tables, np.stack([w for *_, w in groups])), tables
        # for the replay a protected person is left out, which makes the chain smaller; a suppressed one stays
        base, treated = built["rates"], bool(self._treated(sc, k))
        table = lambda rates, name: np.stack([getattr(seed, name) for seed in rates.seeds]) if rates.seeds else np.zeros((0, rates.D))
        tables = []
        for some, _ in patterns:
            rates = base if not some else self._rates(sc, k, some)["rates"] if treated else base.without(some)
            key = (sc, k, some, self.lasting, "replay", float(years), self.treatment_fails)
            if key not in self._tables:
                self._tables[key] = engine.replay(rates, years=years, chunk=self.chunk)
            tables.append(dict(self._tables[key], stock=table(rates, "stock"), flow=table(rates, "flow")))
        year = engine.year_risk(tables, np.stack([w for _, w in patterns]))
        if self.couples_differ and k == "hsv2" and any(self._known(p, k) for p in sc.people):
            year = self._over_couples(year)
        return year, tables

    def _by_diagnosis(self, k) -> bool:
        """Whether infection k is followed through a group's history in the chain in which someone diagnosed stays so (`engine.replay_found`): HIV, unless nobody is ever diagnosed."""
        return k == "hiv" and self.lasting == "history"

    def _hiv_groups(self, sc: Scenario) -> list:
        """What the chain of diagnoses takes: [(`_rates`' `GroupRates`, (n, D) the chance that each person carried HIV unknowingly on the day they joined, (n, D) the
        chance that they had it and knew (`_aware`), (D,) the chance of this alternative)], one for each alternative of who is suppressed among the people on treatment. You alone with nobody named."""
        first, out = self._rates(sc, "hiv"), []
        aware = None                                                # nobody in a named group has HIV without having said so: `_nobody_keeps_a_diagnosis_quiet`
        for some, w in self._alternatives(sc, "hiv", first) if sc.partnerships else [((), np.ones(self.network.D))]:
            rates = self._rates(sc, "hiv", some)["rates"] if some else first["rates"]
            clear = np.ones((rates.n, rates.D))
            clear[0] = np.prod(1 - self._carries(sc, "hiv", sc.people[0])[1], axis=0)
            for seed in rates.seeds:
                clear[seed.member] = clear[seed.member] * (1 - seed.stock)
            out.append((rates, 1 - clear, aware, w))
        return out

    def _nobody_keeps_a_diagnosis_quiet(self, sc: Scenario, p) -> np.ndarray:
        """(D,) the chance that a named person had HIV when they joined and knew of it: **zero, for everyone** (the project owner's decision of 28 December 2026). Someone who has
        not said that they have HIV does not know that they have it, or knows it to be negative; people who do know tell their partners, and the exceptions are too rare to model.

        Until that decision the figure was the share of people with this person's past who carry it less those who don't know, so that a named partner could be a carrier who knew and
        had not said so. That share is now taken to be people who know themselves to be uninfected. What anyone carries unknowingly (`_carries`' `prior`) is unchanged, which keeps the
        rule that a named person's entry is the population's own figure for people like them with no formula added.

        Kept as a method so that what it stands for is in one place, and because the engine and the simulation still take any figure: `tests/test_notification_engine.py` and
        `tests/test_notification_cross.py` give them their own."""
        return np.zeros(self.network.D)

    def _unaware(self, sc: Scenario) -> np.ndarray:
        """(D,) the share of the coming year in which you have HIV and don't know it (`engine.unaware_share`), from what you carried on joining, what your outside
        partners and the group bring, and until your own test or a notice finds it. A named group is followed from the day it began, whatever `start` is. With nobody named you
        carry today what people like you do, and the year is followed from there. nan for a named group with `lasting="steady"`, which has no days in it, and for
        everyone with "history_no_removal", where nothing ends the days: your own tests and a notice find nothing."""
        if self.lasting == "history_no_removal" or sc.partnerships and self.lasting == "steady":
            return np.full(self.network.D, np.nan)
        notices = hiv_notices(self, sc.name)
        return sum(w * engine.unaware_share(rates, start, notices, aware=aware) for rates, start, aware, w in self._hiv_groups(sc))

    @staticmethod
    def _over_couples(year: dict) -> dict:
        """`engine.year_risk`'s figures with the draws read as couples who differ and not as uncertainty about one figure. A draw
        counts by the chance that the group has not reached you so far in it, so with S(t) the chance that a known partner has
        reached you by year t, the risk is mean(S(T + 1) - S(T)) / mean(1 - S(T)): one number, in every draw. Whatever moves the
        hazard from draw to draw counts as a difference between couples: transmission, how often they have sex, therapy."""
        over = lambda x: np.full(len(x), np.average(x, weights=year["U0"]))
        return dict(year, first=-np.log1p(-over(-np.expm1(-year["first"]))), intro=over(year["intro"]))

    @staticmethod
    def _reach_tables(rates: engine.GroupRates, since_joining=False, carry=True) -> dict:
        """What the engine makes of the hazards and clearances of one group, whatever its people bring: `reach`, `carry` and
        `path_product`, each (S, D) with a row for each seed, and `person` (n, D), the reach of each member taken as one state.
        `since_joining`: `carry` counts what people caught from outside since they joined and nothing older. `carry` false: it is not worked out."""
        out = dict(reach=engine.reach(rates), path_product=engine.path_product(rates), person=engine.reach_lumped(rates))
        return dict(out, carry=engine.carry(rates, since_joining)) if carry else out

    @staticmethod
    def _reach_reading(rates: engine.GroupRates, tables: dict, left: dict | None = None, held: dict | None = None) -> dict:
        """The reach reading of one infection in one group, one pattern of who is protected (`tables`: the group's
        `_reach_tables`). Each (D,):

            first    the cumulative hazard a year that the group adds to your own outside partners'. Each seed counts
                     its person's new infections a year (`flow`) times the chance that one reaches you (`reach`).
                     What someone all of whose partnerships are new brought on
                     the day (`stock`) is one infection that reaches you or does not: -log(1 - stock x reach).
                     What is left today of what the established people brought when they joined (`left`, from
                     `_left_over`: L, the chance that it is in the named people and reaches you, given that you are uninfected
                     today) is one more: -log(1 - L). Where some partnerships are new and others are not, L is replaced by what
                     the established part holds today of everything, brought or caught since: the chance that it reaches you
                     by a way that the new partnerships open (`held`, from `_held_today`)
            intro    the same as expected first acquisitions: the stock counts stock x reach, and what is left over L
            lumped   `first` with a person's lumped reach (`engine.reach_lumped`) in place of each of their seeds',
                     and the chance that a joining person carries it at any site in place of the stock by site
            path     `first` from path products: `engine.path_product` in place of `reach`, and nothing for what the established part
                     has caught before today

        and (S, D), one row for each seed of `rates`: `reach`, `path_product` and, without `held`, `carry`.
        `carry` is what stands in for `held` in a group taken to have lasted for ever and in one whose established part has too many sites:
        `flow` times `carry` is added, what the established part holds of that seed's infections to first order.

        Nothing is counted twice, because every infection that can reach you from today on has one origin. Either someone caught
        it from an outside partner, or someone brought it on joining. The first kind is `flow`: the year's own arrivals by `reach`,
        and those from before today, in the established part, by `held` where a way to you opens today. (Where no way is new,
        the ones from before today that will still reach you stand against this year's that will reach you only later:
        the reading counts each arrival once, in the year it arrives.) The second kind is `stock` for someone who joins today
        and `left` for everyone else, worked out in a group with no arrivals at all; `held` has both kinds in it.

        With notification, where you are in the established part and someone in it starts seeing a person who is diagnosed soon, `held` and
        `carry` can be below 0. They then take off what the established part would have passed on had it stayed as it was, which is
        more than there is to take off once everyone is being treated. What the year's arrivals and `held` add up to counts for
        nothing where it is below 0, and so does a seed whose `reach` + `carry` is. The figure is too low there well before it
        reaches 0, and 0 is too low as well (the infections that reach you within the year are more than none), so in such a group
        the difference that notification makes is exaggerated and is not to be read as its effect."""
        D = rates.D
        table = lambda name: np.stack([getattr(seed, name) for seed in rates.seeds]) if rates.seeds else np.zeros((0, D))
        flow, stock = table("flow"), table("stock")
        reach, path, person = (tables[name] for name in ("reach", "path_product", "person"))
        by_member = person[[seed.member for seed in rates.seeds]]
        out = dict(path=(flow * path).sum(0) - np.log1p(-stock * path).sum(0), reach=reach, path_product=path)
        if held is not None:
            by_reach, by_person = held["reached"]
            year = lambda r, day: np.maximum((flow * r).sum(0) + day, 0.0)      # (D,) the year's arrivals and what is there today
            out.update(first=year(reach, -np.log1p(-by_reach)) - np.log1p(-stock * reach).sum(0), intro=year(reach, by_reach) + (stock * reach).sum(0),
                       lumped=year(by_member, -np.log1p(-by_person)) - np.log1p(-rates.prior * person).sum(0))
        else:
            carry = tables["carry"]
            arriving = lambda r: (flow * np.maximum(r + carry, 0.0)).sum(0)     # (D,) from the infections caught over the year
            out.update(first=arriving(reach) - np.log1p(-stock * reach).sum(0), intro=arriving(reach) + (stock * reach).sum(0),
                       lumped=arriving(by_member) - np.log1p(-rates.prior * person).sum(0), carry=carry)
        if left is not None:
            by_reach, by_person, by_path = left["reached"]
            out.update(path=out["path"] - np.log1p(-by_path))
            if held is None:
                out.update(first=out["first"] - np.log1p(-by_reach), intro=out["intro"] + by_reach, lumped=out["lumped"] - np.log1p(-by_person))
        return out

    def _followed(self, sc: Scenario) -> bool:
        """Whether the scenario's group is followed from the day it began: `start="met"`, and some partnership is from before today."""
        return self.start == "met" and any(describe.age(ps) > 0 for ps in sc.partnerships)

    def _from_today(self, sc: Scenario) -> bool:
        """Whether the joint chain reads the coming year, from what everyone carries today: `start="met"` and a named group, one that begins today too."""
        return self.start == "met" and bool(sc.partnerships)

    def _way_to_read_the_day(self, sc: Scenario, k, built) -> str | None:
        """How a followed group in which some partnerships are new is read for what its established part holds today: "sites", every body
        site of everyone a state (`_held_today`), or, if the group has too many, to first order (`engine.carry`), in the words of `parts`. None where
        no partnership is new."""
        if not (built["rates"].age == 0).any():
            return None
        return self._affordable(self._by_site(sc, k, built)).replace("lumped", "first order")

    def _held_today(self, sc: Scenario, k, built) -> dict:
        """What the established part of a followed group holds of a curable infection on the day new partnerships begin (`engine.held_today`):

            reached    (2, D) the chance that it ever reaches you, given that you are uninfected today: with every site a state, and with every person one
            here       (S, D) for each seed, the chance that the infection is there today, given the same; 0 for someone joining today

        If you join the established part today, every way to you is new, and this is the chance that anything in it reaches you. If you
        are in it yourself, what its people caught before today and would have given you anyway is not counted: this year's arrivals
        stand for that, as in a group in which nothing is new."""
        sites = self._by_site(sc, k, built)
        got = []
        for z in (sites, self._people_as_sites(built["rates"], sites)):
            z = replace(z, prior=np.zeros(z.prior.shape))                                   # not read
            key = ("held today", z.key())
            if key not in self._solved:
                self._solved[key] = engine.held_today(z)
            got.append(self._solved[key])
        return dict(reached=np.stack([x["reached"] for x in got]), here=got[0]["here"][int(np.sum(sites.owner == 0)):])

    def _left_over(self, sc: Scenario, k, built, tables) -> dict:
        """What is left today of a curable infection that the people of an established group (`_followed`) carried when they joined.

            reached    (3, D) L, the chance that some of it is in the named people today and reaches you, given that you are uninfected
                       today: with each site's `reach`, with the person's as one state, and with path products
            brought    (S, D) for each seed, the chance that they carried it there on the day they joined; 0 for someone joining today
            here       (S, D) for each seed, the chance that something brought is there today, given the same

        L = 1 - E[product over the sites X infected today of (1 - reach)], where X is what `engine.left_over` finds by following everyone, you
        too, from the day the group began with nobody's outside partners. The chain keeps every site, whatever
        `joint` is, so the headline does not depend on that setting; with more sites than `most_sites` a person is one state. It does depend
        on `treats`: treated at one site only, someone can keep the infection at another for years."""
        rates, sites = built["rates"], self._by_site(sc, k, built)
        reach, path, person = tables["reach"], tables["path_product"], tables["person"]
        yours, member = int(np.sum(sites.owner == 0)), [seed.member for seed in rates.seeds]
        brought = sites.start[yours:]
        if self._affordable(sites) == "sites":
            of_you = np.zeros((yours, rates.D))
            z, reaches = sites, [np.concatenate([of_you, r]) for r in (reach, person[member], path)]
        else:
            z, yours = self._people_as_sites(rates, sites), 1
            weigh = np.concatenate([e["q"] for e in built["ends"][1:]])
            by_person = np.stack([np.zeros(rates.D)] + [(weigh * path)[[at for at, j in enumerate(member) if j == i]].sum(0) for i in range(1, rates.n)])
            reaches = [person, person, by_person]
        z = replace(z, inflow=np.zeros(z.inflow.shape), prior=np.zeros(z.prior.shape))       # `left_over` reads neither
        key = ("left over", z.key(), hashlib.blake2b(np.ascontiguousarray(reaches)).digest())
        if key not in self._solved:
            self._solved[key] = engine.left_over(z, reaches)
        got = self._solved[key]
        here = got["here"][yours:] if len(got["here"]) == len(sites.owner) else got["here"][member]
        return dict(reached=got["reached"], brought=brought, here=here)

    @staticmethod
    def _people_as_sites(rates: engine.GroupRates, sites: engine.SiteRates) -> engine.SiteRates:
        """The group with each person one state, as the chain over sites takes it, for following it from the day it began: `rates`, and
        for what a person carried on joining, before today or today, the chance that it was at any of their sites (`sites`)."""
        start, prior = (np.stack([1 - np.prod(1 - chance[sites.owner == i], axis=0) for i in range(rates.n)]) for chance in (sites.start, sites.prior))
        return engine.SiteRates(n=rates.n, tell=rates.tell, treats="site", owner=np.arange(rates.n), eta=rates.eta, rho=rates.rho, delta=rates.delta,
                                inflow=rates.inflow, prior=prior, age=rates.age, start=start, notices=rates.notices, finds=rates.finds, works=rates.works)

    def _no_steady_figure(self, sc: Scenario, k) -> str | None:
        """Why infection k has no figure in this run's reading of a named group; None where it has one. `lasting="steady"`
        reads a lasting infection with the years the population counts it as able to transmit in a type: it counts
        none for an infection the system imports, and a named person who is not described as a type, or is known to have it,
        has none."""
        if k in CURABLE or self.lasting != "steady":
            return None
        if self.network.imported(k, sc.system):
            return f"which the {sc.system} system imports"
        described = [p.name for p in sc.people[1:] if p.cls is None]
        if described:
            return f"with person {described[0]}, who is not described as a population type (cls)"
        known = [p.name for p in sc.people if self._known(p, k)]
        return f"which person {known[0]} is known to have" if known else None

    def _joint_chain(self, sc, k, built, patterns, immune) -> dict:
        """The joint chain's part of `_group`: `first_passage`, `fp`, `infected`, `overlap`, `joint` and, for a curable infection,
        `per_year`. `built`: `_rates` of the group, with nobody protected; `patterns`: as `_patterns` gives them. Every
        pattern is worked with the same chain, chosen by the group in which nobody is protected."""
        which, rates = self.joint, built["rates"]
        by_site = self._by_site(sc, k, built) if which == "sites" or self._from_today(sc) else None
        if which == "sites":
            which = self._affordable(by_site)
        if which == "sites":
            rates, solve = by_site, lambda z: self._solve_sites(sc, k, z)
        else:
            solve = self._solve_lumped
            if k in HPV_TYPES and self.lasting == "history_no_removal":
                # the joint chain has no meaning for an infection that never ends: HPV clears in it whatever the replay is given
                rates = replace(rates, rho=np.broadcast_to(self._removal(k, None), rates.rho.shape))
            if self._from_today(sc):
                rates, solve = self._people_as_sites(rates, by_site), lambda z: self._solve_sites(sc, k, z)
        free, hit, infected, clean, busy, per_year = (np.zeros(rates.D) for _ in range(6))
        for gone, w in patterns:
            z = solve(rates.protected(gone) if gone else rates)         # everyone stays, so who is established reads as described
            free, hit = free + w * z["p"], hit + w * z["p"] * z["first_passage"]
            infected, per_year = infected + w * z["infected"], per_year + w * z["per_year"]
            clean, busy = clean + w * z["nobody"], busy + w * z["somebody"]
        with np.errstate(divide="ignore"):
            # each pattern of the named people counts by the chance that you are uninfected today in it
            first_passage, overlap = z["first_passage"] if len(patterns) == 1 else hit / free, busy / clean
        # Your own protection is not weighed by being uninfected today: with no named group it is not either (`fp_<k>` is the
        # headline there), and a partner across whom nothing passes must leave the figure where dating alone has it.
        out = dict(first_passage=first_passage, fp=(1 - immune) * first_passage, infected=infected, overlap=overlap, joint=which)
        return dict(out, per_year=per_year) if k in CURABLE else out

    def _affordable(self, rates: engine.SiteRates) -> str:
        """Which chain a group with these sites is worked with: "sites", or the note of `parts` on why it is the lumped one."""
        S = rates.reduced().S
        return "sites" if S <= self.most_sites else f"lumped: {S} sites, limit {self.most_sites}"

    def _solve_lumped(self, z: engine.GroupRates) -> dict:
        """What `_joint_chain` reads of one pattern of a group, each (D,): `p`, `first_passage` and `per_year` as the engine names them,
        `infected`, your share of time infected, and `nobody` and `somebody`, the shares of time in which nobody and somebody is."""
        now, steady = engine.today(z), engine.stationary(z)
        return dict(p=now["p"], first_passage=engine.first_passage(z, start=now["start"], chunk=self.chunk), infected=steady["infected"][0],
                    per_year=steady["per_year"], nobody=steady["pi"][0], somebody=steady["pi"][1:].sum(0))

    def _solve_sites(self, sc: Scenario, k, z: engine.SiteRates) -> dict:
        """The same from the chain over sites. Each problem is solved once: scenarios that differ in what an infection does not
        see (HPV and testing), and patterns that differ in who of two alike is protected, come to the same one."""
        z = z.reduced()
        key = z.key()
        if key not in self._solved:
            try:
                x = engine.site_chain(z)
            except FloatingPointError as problem:
                raise FloatingPointError(f"scenario {sc.name}, {k}: {problem}") from None
            self._solved[key] = dict(p=x["p"], first_passage=x["first_passage"], per_year=x["per_year"], infected=x["infected"][0],
                                     nobody=x["pi"][0], somebody=x["pi"][1:].sum(0))
        return self._solved[key]

    def _by_site(self, sc: Scenario, k, built: dict) -> engine.SiteRates:
        """The group of `built` (`_rates`) with every body site of everyone a state of its own, from the same rates before they
        are averaged over sites. A named person's rates from outside are by site and unscaled; yours are scaled (`_your_inflow`).
        With `start="met"`, everyone with a partnership from before today has a `start`: what people with their past carry
        (`_brings`' `prior`), which they carried on the day of their first partnership in the group. Everyone else has it as their `prior`,
        today. Yours is read as anyone else's: first passage then takes you as uninfected today, and the averages over the coming year do not."""
        if "by_site" in built:                                      # the headline and the joint chain both read it
            return built["by_site"]
        people, D, rates = sc.people, self.network.D, built["rates"]
        ends, count = built["ends"], [len(e["rho"]) for e in built["ends"]]
        at = np.cumsum([0, *count])
        of = [slice(a, b) for a, b in zip(at, at[1:])]
        eta, number = np.zeros((at[-1], at[-1], D)), {p.name: i for i, p in enumerate(people)}
        for ps in sc.partnerships:
            a, b = number[ps.a], number[ps.b]
            for i, j in ((a, b), (b, a)):
                eta[of[i], of[j]] = self._hazard(sc, k, ps, people[i], people[j], any_site=False)
        inflow, prior = np.zeros((at[-1], D)), np.zeros((at[-1], D))
        inflow[of[0]] = self._your_inflow(sc, k, rates.inflow[0])
        for j, brings in built["brings"].items():
            inflow[of[j]] = brings["lam"]
            if not np.nanmax(rates.age[j]) > 0:                 # joining: an established person's state on the day is the group's own
                prior[of[j]] = brings["prior"]
        start = np.zeros((at[-1], D)) if self._from_today(sc) else None
        for i in range(len(people)) if start is not None else ():
            if np.nanmax(rates.age[i]) > 0:
                start[of[i]] = built["brings"][i]["prior"] if i else self._carries(sc, k, people[0])[1]
            elif i == 0:
                prior[of[0]] = self._carries(sc, k, people[0])[1]
        rho = np.concatenate([e["rho"] for e in ends])
        if k in HPV_TYPES and self.lasting == "history_no_removal":
            rho = np.broadcast_to(self._removal(k, None), rho.shape)
        built["by_site"] = engine.SiteRates(n=len(people), tell=rates.tell, treats=self.treats, owner=np.repeat(np.arange(len(people)), count), eta=eta,
                                            rho=rho, delta=np.concatenate([e["delta"] for e in ends]), inflow=inflow, prior=prior, age=rates.age, start=start,
                                            notices=rates.notices, finds=None if rates.notices is None else np.concatenate(built["finds"]),
                                            works=None if built["works"] is None else np.concatenate(built["works"]))
        return built["by_site"]

    def _your_inflow(self, sc: Scenario, k, any_site) -> np.ndarray:
        """(X, D) the rate a year at which your outside partners infect each of your sites, scaled so that together they are the
        rate of catching it at one site or more (`any_site`): the chain infects one site at a time, and one outside
        infection is one event. A partner who infects two sites at once is so counted at one of them."""
        lam = self._your_rates(sc, k)
        total = lam.sum(0)
        return lam * np.divide(any_site, total, out=np.zeros(self.network.D), where=total > 0)

    def _your_rates(self, sc: Scenario, k) -> np.ndarray:
        """(X, D) the rate a year at which your outside partners infect each of your sites, unscaled: what a named person's `lam` is."""
        return self._from_outside(sc, k)["lam"] if self.calculation == "network" else self._brings(sc, k, sc.people[0])["lam"]

    def _alone(self, sc: Scenario, k, hazard) -> tuple:
        """((D,) the odds that you are infected with k at a random moment, with no named group; which chain says so, as `parts`
        has it). `hazard`: your rate from outside partners. One site, or lumped: the rate over the rate of ending."""
        ends = self._ends(sc, k, sc.people[0])
        X = len(ends["rho"])
        if self.joint == "sites" and X > 1:
            nobody = np.zeros((X, self.network.D))
            rates = engine.SiteRates(n=1, tell=False, treats=self.treats, owner=np.zeros(X, int), eta=np.zeros((X, X, self.network.D)), rho=ends["rho"],
                                     delta=ends["delta"], inflow=self._your_inflow(sc, k, hazard), prior=nobody, age=np.full((1, 1), np.nan))
            which = self._affordable(rates)
            if which == "sites":
                z = self._solve_sites(sc, k, rates)
                return z["somebody"] / z["nobody"], which
            return hazard / ends["lumped_rho"], which
        return hazard / ends["lumped_rho"], self.joint

    @staticmethod
    def _patterns(immune: dict) -> list:
        """[(members protected, a tuple of their numbers; (D,) the chance of exactly that)]: every pattern of who is
        protected among the named people who can be (`immune`: {member: (D,) chance}), nobody protected first. One
        pattern, with chance 1, for an infection without a vaccine. The same for who is suppressed among people on
        HIV treatment, with the chance of that."""
        can = [j for j, v in immune.items() if np.any(v > 0)]
        out = []
        for choice in itertools.product((False, True), repeat=len(can)):
            w = np.ones(next(iter(immune.values())).shape)
            for j, protected in zip(can, choice):
                w = w * (immune[j] if protected else 1 - immune[j])
            out.append((tuple(j for j, protected in zip(can, choice) if protected), w))
        return out

    @staticmethod
    def _known(p, k) -> str | None:
        """What is known of infection k in a person (`Status`, as the scenario gives it); None where nothing is, or k can have no status."""
        return getattr(p.status, k, None)

    def _known_to_pass(self, sc: Scenario, k, p, status) -> np.ndarray:
        """(D,) the hazard from person p, known to have infection k with this status, over the hazard from a partner who does not
        know (what `_hazard` gives: its one-encounter tables hold the multiplier for people who do not know).

            HSV-2    a partner who knows passes it on as the population's diagnosed people do (`Network.source_weights`).
                     On daily suppressive therapy: the smaller of that and the trial's ratio, never the product, because
                     the first already allows for some being on therapy
            HIV      suppressed: 0, whoever the partner is (the dataset's row, the project owner's decision). Untreated: as a
                     partner who does not know, without the multiplier for those who don't. The population's figure for diagnosed people is not
                     used: it stands for whom one meets, not for how much a named partner transmits"""
        g, population = self.network.g, self.network.side_cfg(sc.system, describe.side_of(self.network.ds, sc, p))["population"]
        if k == "hsv2":
            passed = g("diagnosed_relative_transmission", k, ERA, population)
            if status == "positive_suppressive":
                passed = np.minimum(passed, g("suppressive_therapy_relative_transmission", k, ERA))
        else:
            passed = g("hiv_suppressed_relative_transmission", k, ERA) if status == "suppressed" else np.ones(self.network.D)
        return passed / g("undiagnosed_infectivity_multiplier", k)

    def _rates(self, sc: Scenario, k, suppressed=()) -> dict:
        """Infection k in the scenario's named group, with nobody protected, and of the people on HIV treatment the members
        in `suppressed` taken as suppressed and the others as untreated:

            rates     `engine.GroupRates`: member 0 is you, then the named people in the scenario's order; one seed for
                      each site of each named person, in that order
            seeds     for each seed, what `parts` says of it apart from its reach
            immune    {member: (D,) chance that they are protected by vaccination}, the named people other than you
            ends      for each person `_ends` (nothing ends under "history_no_removal"), and
            brings    {member: `_brings`}, the named people: what the rates were put together from
            finds     where people notify with some chance, for each person `_finds`; None otherwise, and for a lasting infection:
                      HIV's notices are not in `rates` (`_replayed`)

        A curable infection (and a lasting one read as steady) is brought as a stock only by someone all of whose
        partnerships are new: an established person's state on the day is the group's own. A replayed infection is
        brought by everyone, on the day of their first partnership, as the stock from which they carry the
        population's figure today (`engine.backdate`), unless their past is stated or `backdate` is off. Someone known
        to have the infection entered with it for certain and keeps it: their stock is 1, which with nothing coming in and
        nothing ending is its own back-dated figure, and nobody can give it to them."""
        nw, eq, D = self.network, self._population(sc.system), self.network.D
        people, n = sc.people, len(sc.people)
        at = {p.name: i for i, p in enumerate(people)}
        replayed = k not in CURABLE and self.lasting != "steady"
        ends = [self._ends(sc, k, p) for p in people]
        if replayed and self.lasting == "history_no_removal":
            ends = [dict(e, rho=np.zeros_like(e["rho"]), lumped_rho=np.zeros(D)) for e in ends]
        known = {j: self._known(p, k) for j, p in enumerate(people) if self._known(p, k)}
        for j, status in known.items():
            status = status if status != "on_treatment" else "suppressed" if j in suppressed else "untreated"
            known[j] = self._known_to_pass(sc, k, people[j], status)
            ends[j] = dict(ends[j], rho=np.zeros_like(ends[j]["rho"]), lumped_rho=np.zeros(D))
        eta, age, H = np.zeros((n, n, D)), np.full((n, n), np.nan), {}
        for ps in sc.partnerships:
            a, b = at[ps.a], at[ps.b]
            age[a, b] = age[b, a] = describe.age(ps)
            for i, j in ((a, b), (b, a)):
                H[i, j] = self._hazard(sc, k, ps, people[i], people[j])                 # (X_j, D), by j's site
                if j in known or i in known:
                    H[i, j] = np.zeros_like(H[i, j]) if i in known else H[i, j] * known[j]
                eta[i, j] = (ends[j]["q"] * H[i, j]).sum(0)
        # by name: `like_for_like` evaluates a copy that is not in the run, with the same people and partnerships
        notices = notices_for(self, sc.name) if k in CURABLE and isinstance(sc.tell, Notification) else None
        finds = None if notices is None else [self._finds(sc, k, p) for p in people]
        works = [self._works(sc, k, p) for p in people] if self.treatment_fails and k in CURABLE else None
        brings = {j: self._brings(sc, k, people[j]) for j in range(1, n)}
        # your own rate is the any-site one; a named person's introductions are counted by site and summed, as `ongoing_partner` counts them
        inflow = np.stack([self._new_partners(sc, k)[0]] + [brings[j]["lam"].sum(0) for j in range(1, n)])
        prior, seeds, notes = np.zeros((n, D)), [], []
        for j in range(1, n):
            entered, joining = float(np.nanmax(age[j])), not np.nanmax(age[j]) > 0
            b, e = brings[j], ends[j]
            flow = b["lam"] * np.maximum(1 - b["prev"], 0.0)
            if joining:
                prior[j] = 1 - np.prod(1 - b["prior"], axis=0)
            for y, site in enumerate(eq.comps[k][describe.side_of(nw.ds, sc, people[j])]):
                h = np.zeros((n, D))
                for (i, source), hazard in H.items():
                    if source == j:
                        h[i] = hazard[y]
                today = b["prior"][y]
                note = dict(member=people[j].name, site=site, stock=today, flow=flow[y])
                if j in known:
                    note["known"] = self._known(people[j], k)
                if replayed:
                    dated = self.backdate and people[j].partners_before is None
                    stock = engine.backdate(today, flow[y], e["rho"][y], entered)["entry"] if dated else today
                    note.update(entry=stock, carried=engine.carried(stock, flow[y], e["rho"][y], entered))
                else:
                    stock = note["stock"] = today if joining else np.zeros(D)
                seeds.append(engine.Seed(member=j, site=site, h=h, rho=e["rho"][y], delta=e["delta"][y], stock=stock, flow=flow[y], entered=entered,
                                         finds=None if notices is None else finds[j][y], works=None if works is None else works[j][y]))
                notes.append(note)
        # a person taken as one state is found with the average over their sites, by where the infection sits
        rates = engine.GroupRates(n=n, tell=sc.tell is True, eta=eta, rho=np.stack([e["lumped_rho"] for e in ends]),
                                  delta=np.stack([e["lumped_delta"] for e in ends]), age=age, inflow=inflow, prior=prior, seeds=seeds, notices=notices,
                                  finds=None if notices is None else np.stack([(e["q"] * found).sum(0) for e, found in zip(ends, finds)]),
                                  works=None if works is None else np.stack([(e["q"] * ok).sum(0) for e, ok in zip(ends, works)]))
        return dict(rates=rates, seeds=notes, immune={j: brings[j]["immune"] for j in brings}, ends=ends, brings=brings, finds=finds, works=works)

    def _brings(self, sc: Scenario, k, p) -> dict:
        """What a named person has of infection k:

            lam      (X, D) rate a year at which they acquire it from their own outside partners, by site
            prev     (X, D) share of the unprotected people like them who carry it
            prior    (X, D) share of them who carry it and can pass it on unknowingly today; after a negative test
                     (`Status.tested_days_ago`), what the test missed and what has come since (`_partner_state`)
            immune   (D,) the chance that they are protected by vaccination

        A population type (class a, behaviour b) is read from the solved arrays as `Equilibrium.ongoing_partner` and
        `closed_group_member` read them. `lam` is the type's solved rate with the population's unnamed ongoing
        partners (`ongoing="population"`), the same without what those give (`Equilibrium.person`'s form for its
        partners), or zeros with no outside partners; `immune` is the type's protected share.

        A person described by what they do has `outside`'s rate for someone in a group with their partners a year,
        routine and profile, and their own vaccination. What they carry is the population's figure for people like
        them, with no formula added: the held behaviour nearest their routine (`_nearest`), between the activity
        classes that bracket a partner count: for `prior` the count until they joined (`partners_before`; their
        present one where that is not stated), for `prev` the present one.

        The population's `prev` and state are shares of everyone like the person, protected or not; dividing by the
        population's unprotected share gives what an unprotected one carries. The person's own vaccination enters
        once, as `immune`. All of this is the network calculation's; `_brings_simple` has the simple one's.

        Someone known to have the infection carries it and cannot catch it, in either calculation, whatever a recent
        test of theirs was negative for."""
        if self._known(p, k):
            X = len(self._population(sc.system).comps[k][describe.side_of(self.network.ds, sc, p)])
            nothing, certain = np.zeros((X, self.network.D)), np.ones((X, self.network.D))
            return dict(lam=nothing, prev=certain, prior=certain, immune=np.zeros(self.network.D))
        if self.calculation == "simple":
            return self._brings_simple(sc, k, p)
        nw, eq = self.network, self._population(sc.system)
        st, side = eq.st_of(k), describe.side_of(nw.ds, sc, p)
        prev, prior = self._carries(sc, k, p)
        if p.cls is not None:
            a, b = st.classes.index(p.cls), st.behaviours[side].index(p.routine)
            lam = eq.lam[k][side][a, b]
            if p.partners == 0:
                lam = np.zeros_like(lam)
            elif p.ongoing != "population" and k in eq.inflow:
                lam = np.maximum(lam - eq.inflow[k][side][a, b], 0.0)
            return dict(lam=lam, prev=prev, prior=prior, immune=eq.immune[k][side])
        own = p.routine if isinstance(p.routine, str) else strategy_name(p.routine)
        outside = self.outside(k, sc.system, side, p.partners, own, in_group=True, profile=self._profile(sc, p), ongoing=p.ongoing)
        return dict(lam=outside["lam"], prev=prev, prior=prior, immune=outside["immune"])

    def _carries(self, sc: Scenario, k, p) -> tuple:
        """(`prev`, `prior`) of `_brings`, for anyone in the group, you too: what is asked of you is what you carried on the day of your first
        partnership (`_by_site`), from your own `partners_before`, or your present partners where that is not stated."""
        if self.calculation == "simple":
            brings = self._brings_simple(sc, k, p)
            return brings["prev"], brings["prior"]
        nw, eq = self.network, self._population(sc.system)
        st, side = eq.st_of(k), describe.side_of(nw.ds, sc, p)
        # `_partner_state` is asked from the other side: it gives the state of the side its asker's partners are on
        state = self._background(eq, lambda: eq._partner_state(k, st.partner[side], p.status.tested_days_ago, True))
        unprotected = np.maximum(1 - eq.immune[k][side], 1e-12)
        if p.cls is not None:
            a, b = st.classes.index(p.cls), st.behaviours[side].index(p.routine)
            return np.clip(eq.prev[k][side][a, b] / unprotected, 0, 1), np.clip(state[a, b] / unprotected, 0, 1)
        b = self._nearest(sc.system, side, k, p.routine)
        past = p.partners if p.partners_before is None else p.partners_before       # a stated past of none is a statement, not "not stated"
        now, before = (self._class_weights(st, side, N)[:, None, :] for N in (p.partners, past))
        prev, prior = (now * eq.prev[k][side][:, b]).sum(0), (before * state[:, b]).sum(0)
        return np.clip(prev / unprotected, 0, 1), np.clip(prior / unprotected, 0, 1)

    def _brings_simple(self, sc: Scenario, k, p) -> dict:
        """`_brings` in the simple calculation, where a named person is an average member of their side who meets partners
        from one pool, every one adding equally:

            lam      N partners a year times the infections one of them brings to each site (`per_partner_risk_by_site`)
            prev     survey prevalence, whatever the person's partner count or routine; 0 at a site no survey covers
            prior    the same less the carriers who know (`Network.source_weights`). After a negative test, the two
                     formulas of `Equilibrium._partner_state` with these figures: of a curable infection, what the test
                     missed, relaxing back at the rate the person caught it while they acquired what the test looked
                     for (their partners until they joined) plus the rate at which it ends in them; of HIV, what came
                     since about one window period before the test
            immune   by their own vaccination

        A population type is read as what its members do: the class's own partner count, and the behaviour as a strategy.
        Unnamed ongoing partners are left out: this calculation has none."""
        nw, eq = self.network, self._population(sc.system)
        st, side = eq.st_of(k), describe.side_of(nw.ds, sc, p)
        if p.cls is not None:
            past = st.partners[side][st.classes.index(p.cls)]                       # (D,)
            now = past if p.partners is None else 0.0
        else:
            now, past = p.partners, p.partners if p.partners_before is None else p.partners_before
        P, by_site, strategy = self._per_partner(sc, k, p)
        comps, nothing = eq.comps[k][side], np.zeros(nw.D)
        # an infection with one compartment counts a partner once, however many of the person's sites they expose
        each = P[None] if len(comps) == 1 else np.stack([by_site.get(nw._site(sc.system, side, x), nothing) for x in comps])
        surveyed = nw.survey_prevalence(k, sc.system, ERA)[side]
        prev = np.stack([surveyed.get(x, nothing) for x in comps])
        prior = prev * nw.source_weights(k, ERA, nw.side_cfg(sc.system, side)["population"])[0]
        if p.status.tested_days_ago is not None:
            years = p.status.tested_days_ago / 365.0
            if k in CURABLE:
                finds = np.stack([nw.test_sensitivity(k, sc.system, side, x, ERA) for x in comps])
                prior = prior - finds * prior * np.exp(-(past * each + self._ends(sc, k, p)["rho"]) * years)
            elif k == "hiv":
                prior = prior * -np.expm1(-(years + nw.g("hiv_test_window_days", "hiv") / 365.0) * self._removal(k, p.routine))
        # as in the network calculation: the surveyed are protected or not, and what is asked for is what an unprotected one carries
        unprotected = np.maximum(1 - nw.population_immune_share(k, sc.system, side, ERA), 1e-12)
        return dict(lam=now * each, prev=np.clip(prev / unprotected, 0, 1), prior=np.clip(prior / unprotected, 0, 1),
                    immune=nw.immune_share(k, sc.system, side, ERA, strategy))

    def _nearest(self, system, side, k, routine) -> int:
        """The behaviour, among those the side holds (its number there), whose members stand for a person with this
        routine in what they carry of infection k. Chosen per infection: an HIV prior is first of all about PrEP
        (taken or not), then for every infection the testing interval (the distance in logs; no testing matches only
        no testing), then doxyPEP, then PrEP. So an MSM man who tests every three months without PrEP carries HIV as
        the yearly testers do and chlamydia as the quarterly testers do, and a heterosexual person who tests every
        three months carries what the yearly testers carry: their side holds no quarterly testers. The first of the
        held behaviours where two are as near."""
        spec, behaviours = self._spec(routine), self.network.net["behaviours"]
        interval, prep = spec["testing_interval_days"], spec["prep"] != "none"

        def apart(name) -> tuple:
            b = behaviours[name]
            theirs, differs = b["testing_interval_days"], (b["prep"] != "none") != prep
            if interval is None or theirs is None:
                tests = 0.0 if interval is None and theirs is None else math.inf
            else:
                tests = abs(math.log(interval) - math.log(theirs))
            return (differs and k == "hiv", tests, b["doxypep"] != spec["doxypep"], differs)

        held = self._population(system).st_of(k).behaviours[side]
        return min(range(len(held)), key=lambda i: apart(held[i]))

    @staticmethod
    def _class_weights(st, side, partners) -> np.ndarray:
        """(A, D) `Structure.class_weights`: someone with this many new partners a year, placed between the two activity
        classes that bracket the count. With none, all the weight on the lowest class (the population's own rule
        takes a logarithm)."""
        if partners == 0:
            return np.eye(len(st.classes))[0][:, None] * np.ones(st.partners[side].shape[1])
        return st.class_weights(side, partners)

    def _hazard(self, sc: Scenario, k, ps, i, j, any_site=True) -> np.ndarray:
        """(X_j, D) hazard a year, across partnership `ps`, that an infection at each site of person j infects person i
        at one site or more; with `any_site=False` (X_i, X_j, D), at each site of i. The encounters a year times one encounter's log-escape, as `Equilibrium._encounter_hazard`
        and `_pass_on` build theirs. One encounter times a rate, never a year's encounters at once: doxyPEP scales a
        site's probability over all the encounters it is given, which would cap a year with an infected partner at
        one minus its efficacy. The multiplier kappa is not applied: the encounters are counted directly. Nobody's
        vaccination is in it either: a protected person is taken out, pattern by pattern, and yours is a factor on the result."""
        strategy, scale = self._edge_of(sc, ps, i, j)
        L = self._one_encounter(k, sc.system, describe.side_of(self.network.ds, sc, i), strategy, scale, self._profile(sc, i), any_site)
        return -(L[0] if any_site else L) * self._encounters(sc.system, ps)

    def _edge_of(self, sc: Scenario, ps, i, j) -> tuple:
        """(strategy name, condom scale) for `Network.log_escape`: the encounters of partnership `ps` as they reach
        person i from person j. Condoms are the partnership's (`Partnership.condoms`); doxyPEP and PrEP are i's own.

            "none", "always", a share    the edge strategy with a condom at every act, scaled to 0, 1 or the share
            "realistic"                  the edge strategy with the population's condom use (era and pool)
            "routine"                    what the two routines give. Two network behaviours: the mean of their condom
                                         use, as the population pairs them (`Equilibrium._pair_L`). i with a strategy
                                         or pieces: i's own strategy as it stands (the other branch of
                                         `_encounter_hazard`). i with a behaviour and j with a strategy or pieces:
                                         j's condom use, so the partnership has the strategy person's both ways"""
        nw, condoms = self.network, ps.condoms
        if condoms == "routine":
            mine, theirs = (describe.routine_kind(nw.ds, p.routine) for p in (i, j))
            if mine != "behaviour":
                return (i.routine if mine == "strategy" else strategy_name(i.routine)), 1.0
            if theirs == "behaviour":
                return self._population(sc.system)._recipient(i.routine), (_condoms(nw.net, i.routine) + _condoms(nw.net, j.routine)) / 2
            # an edge strategy has one condom mode for vaginal and anal acts: take the one for the system's main act
            condoms = self._spec(j.routine)["condoms"]["anal" if sc.system == "msm" else "vaginal"]
        if condoms == "realistic":
            return self._edge("realistic", i.routine), 1.0
        return self._edge("always", i.routine), float({"none": 0.0, "always": 1.0}.get(condoms, condoms))

    def _encounters(self, system, ps) -> np.ndarray:
        """(D,) encounters a year in a named partnership: the number given, or by name the dataset's row: "ongoing" (the
        row `_encounter_hazard` reads), or a kind of partnership of the system ("main", "casual", "established"), read
        as `Network.structure` reads the kinds."""
        nw = self.network
        if not isinstance(ps.encounters, str):
            return np.full(nw.D, float(ps.encounters))
        if ps.encounters == "ongoing":
            return nw.g("ongoing_encounters_per_year")
        sides = nw.net["systems"][system]["sides"]
        return nw.g(f"{ps.encounters}_partnership_encounters_per_year", population=sides[next(iter(sides))]["population"])

    # ---------------------------------------------------------------------------------------------- from outside the group
    def _new_partners(self, sc: Scenario, k) -> tuple:
        """What your own outside partners bring you of infection k: (cumulative hazard a year of acquiring it at one
        site or more (D,), expected acquisitions a year (D,), share protected by your vaccination (D,)). In the
        network calculation the first two are the same rate, `outside`'s `lam_any`. In the simple calculation they
        are -N log(1 - P) and N P for N partners who each infect you with probability P, as `Run._metrics` has
        them; whom you meet (`who`) and unnamed ongoing partners are not in it: it has one partner pool."""
        nw, you = self.network, sc.people[0]
        side = describe.side_of(nw.ds, sc, you)
        if self.calculation == "network":
            p = self._from_outside(sc, k)
            return p["lam_any"], p["lam_any"], p["immune"]
        P, _, strategy = self._per_partner(sc, k, you)
        return -(you.partners * np.log1p(-P)), you.partners * P, self.model.vaccine_effect(k, ERA, nw.host(sc.system, side), strategy)

    def _from_outside(self, sc: Scenario, k) -> dict:
        """`outside` for you, as the scenario describes you."""
        you = sc.people[0]
        own = you.routine if isinstance(you.routine, str) else strategy_name(you.routine)
        return self.outside(k, sc.system, describe.side_of(self.network.ds, sc, you), you.partners, own, in_group=bool(sc.partnerships),
                            profile=self._profile(sc, you), ongoing=you.ongoing, who=you.who)

    def _per_partner(self, sc: Scenario, k, person) -> tuple:
        """The simple calculation's outside partner, for you or a named person: (the chance (D,) that one infects them with
        k, {exposure site: (D,) infections one brings to it}, the name of the person's strategy, a behaviour b as `net_<b>`)."""
        nw = self.network
        cfg = nw.side_cfg(sc.system, describe.side_of(nw.ds, sc, person))
        own = person.routine if isinstance(person.routine, str) else strategy_name(person.routine)
        strategy = f"net_{own}" if own in nw.net["behaviours"] else own
        return *self.model.per_partner_risk_by_site(k, ERA, person.profile or cfg["profile"], cfg["partner_pool"], strategy), strategy

    def _profile(self, sc: Scenario, person) -> str | None:
        """The act profile to hand the network for a person. With a strategy or pieces: theirs, or the side's, by name,
        as `PersonRun` passes it. With a network behaviour: None, the side's own, as the population's types have it
        (the network refuses a profile beside a behaviour)."""
        nw = self.network
        if describe.routine_kind(nw.ds, person.routine) == "behaviour":
            return None
        return person.profile or nw.side_cfg(sc.system, describe.side_of(nw.ds, sc, person))["profile"]

    def outside(self, k, system, side, N, own, *, in_group, profile=None, ongoing=0.0, who=()) -> dict:
        """The network calculation's rate at which someone on `side` of `system` with N outside (new) partners a year
        acquires infection k from them: `lam` (X, D) by site, `lam_any` (D,) at one site or more, `sites`, and
        `immune` (D,), the share protected by their vaccination. Cached; do not modify the arrays.

        `own`: a network behaviour, or a strategy name with the person's act `profile`. `ongoing`: an MSM man's
        unnamed ongoing partners, as `Equilibrium.person` takes them. `who` (a dict or its items): whom the new
        partners are, for `Equilibrium.per_partner`. `in_group`: the person has a named partnership, so the
        encounter budget `couple_budget` is in force where a system has one (heterosexual people, WSW).

            N >= 1, no budget in force    `Equilibrium.person`, the library's own call
            N >= 1, budget in force       the same rate with the encounters per partner of someone who has
                                          max(N, couple_budget) new partners a year (`_with_budget`)
            0 < N < 1                     "linear": N times the rate at one partner a year; "power": the rate at N itself
            N == 0                        zeros, and the vaccination all the same

        Not the simple calculation's rate, whichever calculation this run is."""
        who = tuple(sorted(dict(who).items()))
        key = (k, system, side, float(N), own, profile, ongoing, who, bool(in_group))
        if key not in self._bg:
            self._bg[key] = self._outside(k, system, side, N, own, bool(in_group), profile, ongoing, dict(who))
        return self._bg[key]

    def _outside(self, k, system, side, N, own, in_group, profile, ongoing, who) -> dict:
        nw, eq = self.network, self._population(system)
        behaviour = own in nw.net["behaviours"]
        if behaviour and profile is not None:
            raise ValueError("a profile needs a strategy name, not a network behaviour")
        sites = eq.comps[k][side]
        immune = nw.immune_share(k, system, side, ERA, eq._strategy_of(own))
        if N == 0:
            return dict(lam=np.zeros((len(sites), nw.D)), lam_any=np.zeros(nw.D), sites=sites, immune=immune)
        # someone with a network behaviour asks partners, as the population's types do; a strategy says whether its person does (`PersonRun.rates`)
        kw = who if behaviour else dict(who, profile=profile, conversation=self.model.discloses(own) or k not in KNOWN_AND_IN_POOL)
        budget = self.couple_budget if eq.st_of(k).enc is not None and in_group else None
        at = N if N >= 1 or self.below_one == "power" else 1.0
        if budget is None:
            p = self._background(eq, lambda: eq.person(k, side, at, own, ongoing=ongoing if eq.st.ongoing is not None else 0.0, **kw))
            lam, lam_any = p["lam"], p["lam_any"]
        else:
            lam, lam_any = self._background(eq, lambda: self._with_budget(eq, k, side, at, own, budget, kw))
        if at != N:
            lam, lam_any = lam * N, lam_any * N
        return dict(lam=lam, lam_any=lam_any, sites=sites, immune=immune)

    @staticmethod
    def _with_budget(eq, k, side, n, own, budget, kw) -> tuple:
        """(lam (X, D), lam_any (D,)) of `Equilibrium.person` for someone with n new partners a year whose partnerships
        have the encounters of someone with max(n, budget). `person` has a positional parameter named `partners`, so it
        cannot be handed another encounter budget; this repeats its lines for the rate (network.py:1349-1359, and the
        clip at 1374, which with `k_eff` defines `lam_any`). With budget <= n it is `person`'s arrays bit for bit."""
        args = dict(own_class=eq.st.class_weights(side, n), partners=float(max(n, budget)), **kw)
        expo, kap = eq.exposure(side, n, k), eq.kap[k][side]
        P = eq.per_partner(k, side, own, **args)
        lam = expo * kap * P
        tot = P.sum(0)
        k_eff = np.where(tot > 0, (kap * P).sum(0) / np.maximum(tot, 1e-300), kap.mean(0))
        lam_any = np.clip(expo * k_eff * eq.per_partner(k, side, own, any_site=True, **args)[0], lam.max(0), lam.sum(0))
        return lam, lam_any

    # ---------------------------------------------------------------------------------------------- the population
    def _population(self, system):
        """The solved 2026 population. With `calibrated=False`, a shallow copy whose multipliers are all 1 (the pattern
        of `PersonRun.equilibrium`): the copy shares the population's arrays and caches, and the population keeps its
        own `kap`."""
        if system not in self._eq:
            eq = self.network.solve(system, ERA)
            if not self.calibrated:
                eq = copy.copy(eq)
                eq.kap = {k: {s: np.ones_like(v) for s, v in by_side.items()} for k, by_side in eq.kap.items()}
            self._eq[system] = eq
        return self._eq[system]

    @staticmethod
    def _background(eq, call):
        """The result of one call into the population's ego layer, with every table the call left in the population's
        caches taken out again. The tables are keyed by strategy name and by partner count, each about 1 MB at 4,000
        draws, and a sweep over partner counts would keep them all; results are kept here instead (`_bg`)."""
        before = {name: set(getattr(eq, name)) for name in ("_L", "_cache", "_dur")}
        try:
            return call()
        finally:
            for name, keys in before.items():
                kept = getattr(eq, name)
                for key in [q for q in kept if q not in keys]:
                    del kept[key]

    # ---------------------------------------------------------------------------------------------- a person's own infection
    def _ends(self, sc: Scenario, k, p) -> dict:
        """How infection k sits in person p and how it ends there:

            q               (X, D) where an infection caught inside the group sits at a random moment of it (`engine.site_weights`)
            rho, delta      (X, D) rate a year at which an infection at each site ends, and the part of that rate that is a diagnosis
            lumped_rho, lumped_delta
                            (D,) the same for the person taken as one state, whatever site it is at: the sum over sites of q x the rate

        A curable infection lasts as the person's routine has it (`_course`), and the lumped rate is the reciprocal of
        the mean duration. A lasting one ends at one rate at every site (`_removal`) and never as a diagnosis: that HIV
        ends in nothing else is for its own chain to know (`engine.replay_found`). With `lasting="steady"` a lasting infection in a population type lasts the
        years the population counts it as able to transmit, its years in prevalence times the share of carriers who
        can (`Equilibrium._pass_on`'s duration); nan for an infection the system imports."""
        nw, eq = self.network, self._population(sc.system)
        side = describe.side_of(nw.ds, sc, p)
        X, D = len(eq.comps[k][side]), nw.D
        # how readily each site is infected in one encounter with no condom: the person's own doxyPEP and PrEP, nobody else's routine
        enters = lambda: -np.expm1(self._one_encounter(k, sc.system, side, self._edge("always", p.routine), 0.0, self._profile(sc, p), False)).sum(1)
        steady = k not in CURABLE and self.lasting == "steady" and p.cls is not None
        if k in CURABLE or steady:
            dur, det = self._course(k, sc.system, side, p.routine)
            if steady:
                behaviours = eq.st_of(k).behaviours[side]
                dur, det = dur * np.broadcast_to(eq.w[k][side][0], (1, len(behaviours), 1, D))[0, behaviours.index(p.routine)], np.zeros((X, D))
            q = engine.site_weights(enters(), dur) if X > 1 else np.ones((1, D))
            rho, delta = 1 / dur, det / dur
            return dict(q=q, rho=rho, delta=delta, lumped_rho=(q * rho).sum(0), lumped_delta=(q * delta).sum(0))
        ends = self._removal(k, p.routine)
        q = engine.site_weights(enters()) if X > 1 else np.ones((1, D))
        return dict(q=q, rho=np.broadcast_to(ends, (X, D)), delta=np.zeros((X, D)), lumped_rho=ends, lumped_delta=np.zeros(D))

    def _finds(self, sc: Scenario, k, p) -> np.ndarray:
        """(X, D) the chance that a test that looks for the curable infection k finds it at each of a person's sites. Someone who was notified, and so knows what
        to be tested for, gets such a test at every site, whatever their routine tests cover (`Network.test_sensitivity` is of a routine
        test, which looks for trichomoniasis in only a share of people)."""
        side = describe.side_of(self.network.ds, sc, p)
        return np.stack([self.network.natural_history(k, sc.system, side, x, ERA)[3] for x in self._population(sc.system).comps[k][side]])

    def _works(self, sc: Scenario, k, p) -> np.ndarray:
        """(X, D) the chance that a course of treatment given to a person because of a notice clears the infection: one less the share of treatments
        that fail (`_with_failure`), or 1 where treatment always works. It is one course, so it clears every site it covers or none of them, and the
        row is the person's: the same value stands at each of their sites. A notice's treatment is as likely to fail as any other; what differs is
        only that the person was not diagnosed first."""
        side = describe.side_of(self.network.ds, sc, p)
        X = len(self._population(sc.system).comps[k][side])
        f = self.network.g("treatment_failure_share", k, ERA, host=self.network.host(sc.system, side))
        return np.broadcast_to(1 - f, (X, self.network.D))

    def _removal(self, k, routine) -> np.ndarray:
        """(D,) rate a year at which a lasting infection, in someone who does not know of it, stops being a source.
        HSV-2 and hepatitis B: never. HPV clears, at the rate the population's own steady state uses, and the person
        can be infected again; `routine` is not read. HIV is diagnosed, after which the person is treated or says so,
        after the years the population model takes from infection to diagnosis under the routine's testing
        (`Equilibrium._weights`), and can't be infected again (`engine.replay_found`)."""
        g = self.network.g
        if k in HPV_TYPES:
            return 1 / g("prevalent_years_per_infection", k, ERA)
        if k != "hiv":
            return np.zeros(self.network.D)
        interval = self._spec(routine)["testing_interval_days"]
        return 1 / (g("hiv_years_to_diagnosis_unscreened", "hiv") if interval is None else interval / 730.0 + g("hiv_test_window_days", "hiv") / 365.0)

    def _edge(self, mode: str, routine) -> str:
        """The name, registered, of the strategy for the encounters of a named partnership as they reach someone with
        this routine: condoms in `mode`, and the recipient's own doxyPEP and PrEP (`edge_name`)."""
        spec = self._spec(routine)
        return self._register(edge_name(mode, spec["doxypep"], spec["prep"]),
                              Network._strategy("scenario edge", mode, None, spec["doxypep"], spec["prep"]))

    def _course(self, k, system, side, routine) -> tuple:
        """((X, D) years an infection lasts at each of a person's sites under their routine, (X, D) the chance that it
        ends in a diagnosis): means over symptomatic and silent infections and over whether the person's tests can
        find it, as the population model has them.

        A network behaviour: the solved type's, with the behaviour's own test coverage. A strategy or pieces: tests
        every `testing_interval_days` that cover every site, with two exceptions. Trichomoniasis is on the routine
        panel of only a share of people; the rest are tested for it when they ask (`trich_test_interval_days`), the
        rule of `Model._untreated_days_at`. With `swabs="usual"`, only the population's share of people who test have
        the sites swabbed that a system lists under `partial_swab_sites`."""
        nw, eq = self.network, self._population(system)
        if describe.routine_kind(nw.ds, routine) == "behaviour":
            w, dur, det = self._background(eq, lambda: eq._parts(k, side))
            b = eq.st_of(k).behaviours[side].index(routine)
            return self._with_failure(k, system, side, (w * dur).sum(0)[b], (w * det).sum(0)[b])
        spec, sysm = self._spec(routine), nw.net["systems"][system]
        interval, asked = spec["testing_interval_days"], spec.get("trich_test_interval_days")
        # (2, D): the years and the chance of a diagnosis at site x for someone tested there every `days`
        at = lambda x, days: np.stack([nw.duration_years(k, system, side, x, ERA, days), nw.detection(k, system, side, x, ERA, days)])
        panel = self.model.test_share(k, ERA, nw.host(system, side))
        usual = isinstance(routine, Prevention) and routine.swabs == "usual" and interval is not None and nw.opt.partial_swabs
        out = []
        for x in eq.comps[k][side]:
            if panel is not None:
                out.append(at(x, asked) if interval is None else panel * at(x, interval) + (1 - panel) * at(x, asked))
            elif usual and x in sysm.get("partial_swab_sites", []):
                care = "routine" if spec["prep"] == "none" else "prep_care"
                swabbed = nw.g(f"swab_share_{care}", era=ERA, population=sysm["sides"][side]["partner_pool"])
                out.append(swabbed * at(x, interval) + (1 - swabbed) * at(x, None))
            else:
                out.append(at(x, interval))
        dur, det = np.stack(out, axis=1)
        return self._with_failure(k, system, side, dur, det)

    def _with_failure(self, k, system, side, dur, det) -> tuple:
        """`_course`'s (years, chance of a diagnosis) with the share of treatments that leave the person infected
        (`treatment_fails`; `treatment_failure_share`, which is per infection and, for trichomoniasis, per sex).

        A failed treatment clears nothing, and the infection goes on at the same rates, so it can be found again. With
        clearance at rate c, diagnosis at rate d and a share f of treatments failing, each diagnosis is an independent
        coin, so the infection ends at rate c + (1 - f) d: the expected duration is multiplied by 1 / (1 - det x f) and
        the share of endings that are a diagnosis becomes det (1 - f) / (1 - det x f). Both stay below 1, and the rate of
        ending stays above the rate of ending in a diagnosis, which the engine needs (`GroupRates.delta` is part of `rho`).

        A diagnosis covers every site the treatment is given at, so failure is per course and not per site: one coin for the
        person (`_works`, `engine._cleared`, `engine._Moves.sent`). With `treats="person"` that is the whole of them, with
        `treats="site"` the site found.

        What this leaves out: in life a failed treatment is still a diagnosis, so the partner is still notified. Here the
        notice goes with the *successful* diagnoses alone, so notification does a little less than it should. The
        simulation has the exact process (`sim.py`, `_Group.failing`), so the two together say how much that costs."""
        if not self.treatment_fails or k not in CURABLE:
            return dur, det
        f = self.network.g("treatment_failure_share", k, ERA, host=self.network.host(system, side))
        kept = 1 - det * f                          # the share of the diagnosis rate that still ends the infection
        return dur / kept, det * (1 - f) / kept

    def _spec(self, routine) -> dict:
        """A routine of any kind as the strategy the network's model knows it by (a behaviour b as `net_<b>`)."""
        name = routine if isinstance(routine, str) else strategy_name(routine)
        return self.model.cfg["strategies"][f"net_{name}" if name in self.network.net["behaviours"] else name]

    def _one_encounter(self, k, system, side, strategy, scale, profile, any_site) -> np.ndarray:
        """`Network.log_escape` for one encounter, (X, J, D): the log of the chance that a recipient on `side` escapes
        infection at site x (with `any_site`, at every site: one row) when the partner's site j is infected. Kept; do not modify."""
        key = (k, system, side, strategy, scale, profile, any_site)
        if key not in self._H:
            self._H[key] = self.network.log_escape(k, system, side, ERA, strategy, scale, encounters=1, any_site=any_site, profile=profile)
        return self._H[key]


# ------------------------------------------------------------------------------------------------------------------
# Reading the results: the rules of docs/scenario_model.md, fixed before any result
# ------------------------------------------------------------------------------------------------------------------
# `run` is a run of the network calculation and `check` the same scenarios in the simple one (`run.simple()`). What the
# functions below ask of either is `scenarios`, `risk`, `metrics`, `like_for_like`, `parts` and `variant`.

STATISTICS = ("ratio_median", "ratio_p05", "ratio_p95", "diff_median", "diff_p05", "diff_p95", "p_a_better", "tie_share")
# the headline probability that goes with a measure that counts a group of infections; `infections_<k>` goes with <k>
HEADLINE = {"infections": "any", "infections_ex_hpv_trich": "any_ex_hpv_trich"}


def _described(run, scenario) -> Scenario:
    return run.scenarios[scenario] if isinstance(scenario, str) else scenario


def _reference(run, scenario: Scenario) -> Scenario:
    if scenario.reference is None:
        raise ValueError(f"scenario {scenario.name}: names no reference to be compared with")
    if scenario.reference not in run.scenarios:
        raise ValueError(f"scenario {scenario.name}: its reference {scenario.reference!r} is not in this run")
    return run.scenarios[scenario.reference]


def _no_risk(run, check, sc, metric) -> str | None:
    """What to say of a scenario whose measure is zero in every draw, in `run` and in `check` if there is one: there is no risk to compare,
    and no ratio should be read. None where it has some. HIV with one named partner, who is suppressed, says so of the partner."""
    if any(which.metrics(sc, None)[metric].any() for which in (run, check) if which is not None):
        return None
    named = sc.people[1:]
    return "no HIV risk from this partner" if metric.removeprefix("infections_") == "hiv" and len(named) == 1 and named[0].status.hiv == "suppressed" else "no risk"


def _finite_ratio(x, y) -> np.ndarray:
    """x / y in the draws in which it is a finite number, the ones `analysis.paired` keeps."""
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = x / y
    return ratio[np.isfinite(ratio)]


def _median_ratio(x, y) -> float:
    """median_d(x / y) over the finite draws. Where y is zero in every draw there is none: infinite, or 1 if x is zero as well."""
    if not y.any():
        return np.inf if x.any() else 1.0
    ratio = _finite_ratio(x, y)
    return float(np.median(ratio)) if len(ratio) else np.nan


def _change(x, y) -> float:
    """The ratio by which a measure goes from x to y, two levels of an input: median_d(y / x), or 1 / median_d(x / y) if that is
    the farther from 1. With an even number of draws the two differ a little, by where a median falls between two draws. They
    differ much for a level that is zero in some draws: those have no finite ratio over it and a ratio of 0 the other way
    round, so one way alone would make an effect depend on the order of the levels."""
    forth, back = _median_ratio(y, x), _median_ratio(x, y)
    return max((forth, 1 / back if back else np.inf), key=_factor)


def _factor(ratio) -> float:
    """A ratio as a factor of 1 or more, whichever way it goes: exp(|log ratio|), infinite for a ratio of 0."""
    with np.errstate(divide="ignore"):
        return float(np.exp(np.abs(np.log(ratio))))


def direction(ratio) -> str:
    """"lower", "same" or "higher": a median ratio against the band of `BAND` either side of 1."""
    return "lower" if ratio < 1 / BAND else "higher" if ratio > BAND else "same"


def verdict(network, simple=None) -> str:
    """The verdict in words on a ratio, from each calculation's (median, 5th percentile, 95th percentile). Without
    `simple` it rests on the network calculation alone. The two calculations share everything inside the group, so
    "cannot say" shows only that a result hangs on kappa, gamma and the activity classes."""
    if np.isnan(network[0]):
        return "not applicable"
    both = [network] if simple is None else [network, simple]
    ways = {direction(median) for median, _, _ in both}
    if ways == {"same"}:
        return "about the same"
    if ways == {"lower", "higher"}:
        return "cannot say"
    way = (ways - {"same"}).pop()
    if "same" in ways:
        return f"{way} or about the same"
    clear = all(p95 < 1 if way == "lower" else p05 > 1 for _, p05, p95 in both)
    return way if clear else f"likely {way}"


def compare(run, a, b, metric=None, check=None) -> dict:
    """Scenario a against scenario b (each a `Scenario` or a name in `run`) on `metric`, a's own measure unless given:

        network_<statistic>         the network calculation, a against b as written: the headline ratio. `STATISTICS`
                                    are `analysis.paired`'s: the per-draw ratio a / b (median, 5th and 95th percentile),
                                    the difference, the chance that a is the lower, the share of ties
        network_like_<statistic>    the same against b without your unnamed ongoing partners, which only MSM have: the
                                    person the simple calculation compares with. The same numbers where b has none. Only
                                    b loses them, as the committed rule says: where a has them too, the verdict can go
                                    the other way from the headline ratio
        simple_<statistic>          the simple calculation, if `check` is given
        verdict                     `verdict` of the last two, so of `network_like`, not of the headline ratio
        calculations                "both", or "network only" where the verdict has no simple calculation to rest on:
                                    none is given, it has no finite ratio, or a has unnamed ongoing partners itself,
                                    which that calculation leaves out

    A calculation with no finite ratio in any draw has nan for its statistics; if that is the network's, the verdict is
    "not applicable".

    Where a has no risk at all (`_no_risk`: zero in every draw of each calculation given) the verdict says that in place of a
    direction: "no HIV risk from this partner", or "no risk". The ratio is then 0, or nan where b has none either, and a reader should print
    the verdict instead. Where b alone has none, a is "higher than no risk", with no ratio."""
    a, b = _described(run, a), _described(run, b)
    metric = a.measure if metric is None else metric

    def statistics(which, against=None) -> dict:
        # `paired` takes quantiles of the finite ratios, which raises where there are none
        if not len(_finite_ratio(which.metrics(a, None)[metric], (against or which).metrics(b, None)[metric])):
            return dict.fromkeys(STATISTICS, np.nan)
        found = paired(which, a, b, metric, None, run_b=against)
        return {name: float(found[name]) for name in STATISTICS}

    alike = SimpleNamespace(metrics=lambda scenario, partners: run.like_for_like(scenario))
    found = {"network": statistics(run), "network_like": statistics(run, alike),
             "simple": dict.fromkeys(STATISTICS, np.nan) if check is None else statistics(check)}
    ratio = lambda name: tuple(found[name][q] for q in ("ratio_median", "ratio_p05", "ratio_p95"))
    words = _no_risk(run, check, a, metric) or (_no_risk(run, check, b, metric) and "higher than no risk")
    both = check is not None if words else a.people[0].ongoing == 0 and not np.isnan(found["simple"]["ratio_median"])
    return dict(metric=metric, **{f"{name}_{q}": value for name, of in found.items() for q, value in of.items()},
                verdict=words or verdict(ratio("network_like"), ratio("simple") if both else None), calculations="both" if both else "network only")


def share_of_perfect(run, none, some, perfect, measure="days_infected_ex_trich") -> np.ndarray:
    """(D,) how far a setting of notification gets, draw by draw: (none - some) / (none - perfect) on `measure`, the share of what perfect notification does that
    `some` does. The three are one group (each a `Scenario` or a name in `run`) with nobody notified, with the setting in question, and with everyone treated the same day.
    nan in a draw in which perfect notification lowers the measure by less than `WORTH_SHARING` of it: the share then means nothing. Say how many draws are left."""
    none, some, perfect = (run.risk(scenario)[measure] for scenario in (none, some, perfect))
    gain = none - perfect
    return np.divide(none - some, gain, out=np.full(len(gain), np.nan), where=(gain > 0) & (gain >= WORTH_SHARING * none))


def reading_gap(run, scenario) -> dict:
    """How far a scenario's ratio to its reference hangs on the reading of risk, on the headline probability that goes
    with the scenario's measure (`HEADLINE`), as a cumulative hazard c(x) = -log(1 - x):

        E         the factor by which the ratio would change if first passage replaced the reach reading: with
                  g = c(first passage) / c(headline), exp(|log median_d(g(scenario) / g(reference))|). To be compared with
                  `threshold`'s T for the same scenario on its own measure
        E_lump    what averaging body sites does by itself: the same with, in place of first passage, the
                  headline whose curable infections take every named person as one state (`parts`' `group_lumped`).
                  The same number whichever joint chain the run has, and a part of E only with `joint="lumped"`, the
                  chain the rule was written for (`run.variant(joint="lumped")`). Not computed for one kind of HPV
        finite    the share of draws in which g(scenario) / g(reference) is a finite number

    E is 1 where both readings of the scenario are zero in every draw. A figure with fewer than `JUDGED` of the draws
    is not computed: nan, which is a finding to be listed and not a rule that was met."""
    sc = _described(run, scenario)
    ref = _reference(run, sc)
    name = HEADLINE.get(sc.measure, sc.measure.removeprefix("infections_"))
    if not sc.measure.startswith("infections") or f"fp_{name}" not in run.risk(sc):
        raise ValueError(f"scenario {sc.name}: no headline probability goes with the measure {sc.measure!r}")

    def readings(which) -> tuple:
        """(headline, first passage, headline from lumped people) of one scenario, as cumulative hazards, each (D,)."""
        risk, parts = run.risk(which), run.parts(which)
        lumped = 0.0
        for k in parts["new"]:
            if GROUPS[name](k) if name in GROUPS else k == name:
                p = risk[k]
                if k in parts["group_lumped"]:
                    p = parts["susceptible"][k] * -np.expm1(-(parts["new"][k] + parts["group_lumped"][k]))
                lumped = lumped - np.log1p(-p)
        return -np.log1p(-risk[name]), -np.log1p(-risk[f"fp_{name}"]), lumped

    def gap(of_scenario, of_reference) -> tuple:
        ratio = of_scenario / of_reference
        finite = np.isfinite(ratio)
        return (_factor(np.median(ratio[finite])) if finite.mean() >= JUDGED else np.nan), float(finite.mean())

    with np.errstate(divide="ignore", invalid="ignore"):
        (head, first, lumped), (ref_head, ref_first, ref_lumped) = readings(sc), readings(ref)
        E, finite = gap(first / head, ref_first / ref_head)
        E_lump, _ = gap(lumped / head, ref_lumped / ref_head)
    if not head.any() and not first.any():
        E = E_lump = 1.0
    return dict(E=E, E_lump=np.nan if name in HPV_TYPES else E_lump, finite=finite)


def threshold(run, check, scenario, measure=None) -> dict:
    """How uncertain a scenario's ratio r to its reference already is, on `measure` (its own unless given):

        W              the width of the 90% interval on r in the network calculation: 95th over 5th percentile
        D              the factor between the two calculations: exp(|log median_d(r(network) / r(simple))|), where the
                       network's r is against the reference without your unnamed ongoing partners (`like_for_like`)
        T              the larger: what the reading gap E and an input's effect F are compared with
        W_draws, D_draws    the share of draws in which each has a finite number to take

    W or D, and T with it, is nan where that share is below `JUDGED`, or where r is zero almost everywhere and has no width."""
    sc = _described(run, scenario)
    ref, measure = _reference(run, sc), sc.measure if measure is None else measure
    with np.errstate(divide="ignore", invalid="ignore"):
        mine = run.risk(sc)[measure]
        written, alike = mine / run.risk(ref)[measure], mine / run.like_for_like(ref)[measure]
        simple = check.risk(sc)[measure] / check.risk(ref)[measure]
        apart = np.where(np.isfinite(simple), alike / simple, np.nan)          # a number over an infinite ratio is 0, and not a gap
        W_draws, D_draws = (float(np.isfinite(x).mean()) for x in (written, apart))
        W = D = np.nan
        if W_draws >= JUDGED:
            low, high = np.quantile(written[np.isfinite(written)], (0.05, 0.95))
            W = float(high / low)
        if D_draws >= JUDGED:
            D = _factor(np.median(apart[np.isfinite(apart)]))
    return dict(W=W, D=D, T=float(np.maximum(W, D)), W_draws=W_draws, D_draws=D_draws)


def outcome(F, limit) -> str:
    """What becomes of an input whose largest effect is F, against `limit` (W in the owner's rule, T in the stricter one).
    An infinite F, from a level at which the measure is zero, stays whatever the limit; without a limit nothing is judged."""
    if np.isnan(F) or np.isnan(limit):
        return "not judged"
    return "stays" if F == np.inf or F > limit else "two levels" if F > np.sqrt(limit) else "fixed"


def _levels_left(names, measured, limit, decided) -> tuple:
    """The levels a tool would offer, as a tuple of tuples of names: for an input that stays, each level merged with the
    one before it where the factor between the two is below the square root of `limit`; the first and the last for one with
    two levels; none for one that is fixed (it keeps the scenario's own value) or not judged. `measured`: (D,) for each."""
    if decided == "two levels":
        return (names[0],), (names[-1],)
    if decided != "stays":
        return ()
    groups = [[names[0]]]
    for name, x, before in zip(names[1:], measured[1:], measured):
        if _factor(_change(before, x)) < np.sqrt(limit):
            groups[-1].append(name)
        else:
            groups.append([name])
    return tuple(map(tuple, groups))


def screen(run, check, entry) -> pd.DataFrame:
    """One input of a tool (`describe.Input`) judged in every place it exists in, a row for each:

        F               the largest factor between the input's measure at two of its levels (median over draws, network
                        calculation); infinite where the measure is zero in every draw at some levels and not at others
        F_nonzero       the same among the levels at which it is not zero in every draw. For the table: with a zero level the
                        input stays, and its other levels are merged with their neighbours like those of any that stays
        W, D, T, W_draws, D_draws    `threshold` of the base scenario as it is written, on the input's measure
        E               the base scenario's `reading_gap`, where the input is judged on the scenario's own measure
        direction       which way the measure goes from the first level to the last: "lower", "same" or "higher", or
                        "cannot say" where the two calculations go opposite ways
        owner, strict   the outcome under the owner's rule (F against W) and under T: "stays", "two levels", "fixed",
                        "not judged"; or "cannot say", which is not offered whatever F is
        owner_levels, strict_levels    the levels left (`_levels_left`)
        equal           pairs of levels whose measure is the same number in every draw

    Levels are taken in the input's order, those that exist in the place. One with `options` is evaluated by a run with
    those settings, on the same draws. An input that exists only in the simulation is not judged here."""
    if any(level.sim for level in entry.levels):
        raise NotImplementedError(f"input {entry.name}: its levels are settings of the simulation, which judges it")
    runs, rows = {(): (run, check)}, []
    for place, base in entry.bases:
        levels = [(level, dict(level.scenarios)[place]) for level in entry.levels if place in dict(level.scenarios)]
        names, network, simple = [level.name for level, _ in levels], [], []
        for level, sc in levels:
            changed = tuple((name, value) for name, value in level.options if getattr(run, name) != value)
            if changed not in runs:
                runs[changed] = tuple(which.variant(**dict(changed)) for which in (run, check))
            for measured, which in zip((network, simple), runs[changed]):
                measured.append(which.risk(sc)[entry.measure])
        # `np.max`, which passes a nan on where `max` may lose it: the input is then not judged. 1 is no effect, for a single level
        largest = lambda xs: float(np.max([1.0, *(_factor(_change(x, y)) for x, y in itertools.combinations(xs, 2))]))
        F, limits = largest(network), threshold(run, check, base, entry.measure)
        ways = [direction(_change(xs[0], xs[-1])) for xs in (network, simple)]
        opposite = set(ways) == {"lower", "higher"}
        row = dict(input=entry.name, place=place, base=base.name, measure=entry.measure, levels=tuple(names), F=F,
                   F_nonzero=largest([x for x in network if x.any()]), **limits,
                   E=reading_gap(run, base)["E"] if entry.measure == base.measure else np.nan, direction="cannot say" if opposite else ways[0])
        for rule, limit in (("owner", limits["W"]), ("strict", limits["T"])):
            row[rule] = "cannot say" if opposite else outcome(F, limit)
            row[f"{rule}_levels"] = _levels_left(names, network, limit, row[rule])
        row["equal"] = tuple((m, n) for (m, x), (n, y) in itertools.combinations(zip(names, network), 2) if np.array_equal(x, y))
        rows.append(row)
    return pd.DataFrame(rows)
