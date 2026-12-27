"""Scenario model, the description: who is in a scenario, how they are joined, and what is known about each.

A scenario is one person ("you"), the people you have an ongoing partnership with, and theirs: a named group of
at most six. Everyone may also have outside partners, who are not named: they come from the network model's
solved population. The classes here only describe; `run.py` turns a description into rates.

    Prevention   the pieces of a strategy, for someone no strategies.yaml entry describes
    Status       what a named partner is known to carry, or a negative test
    Person       outside partners a year, routine, act profile; or a population type (`cls`)
    Partnership  two named people: encounters a year, condom use, how long they have been together
    Scenario     the people ("you" first), their partnerships, and whether a diagnosis is told to the group

All are frozen and hashable and none holds an array, so a scenario can key a cache.

`check(ds, scenario)` lists everything wrong with one `Scenario`, in the style of `Dataset._validate_network`
(a list of messages, empty when all is well). It lives here and not in `data.py`, which is in the solve hash.
`ScenarioRun.add` calls it, so no scenario reaches the arithmetic unchecked, however it was built. What can only
be seen with a solved population at hand (whether a system holds a behaviour in 2026) is checked there.
"""

from __future__ import annotations

import math
import numbers
from dataclasses import dataclass

from ..model import CURABLE, HPV_TYPES

TOGETHER = {"new": 0.0, "years": 2.0, "long": 10.0}      # years a partnership has existed. Claude's choice

MAX_PEOPLE = 6                                           # the joint chain has 2**n states
CONDOMS = ("none", "realistic", "always")                # condom modes of a strategy
VACCINES = ("hbv", "hpv")
SWABS = ("all", "usual")
HSV2_STATUS = ("positive", "positive_suppressive")
HIV_STATUS = ("suppressed", "on_treatment", "untreated")
ONGOING = ("casual", "population")                       # unnamed ongoing partners by name; otherwise a number
WHO = ("partner_class", "partner_behaviour", "days_since_test")
# a recipient's transmission table takes the partner's acts to mirror theirs
MIRROR = {"receptive_anal": "insertive_anal", "insertive_anal": "receptive_anal", "versatile_anal": "versatile_anal"}


@dataclass(frozen=True)
class Prevention:
    """The pieces of a strategy, for someone no strategies.yaml entry describes."""
    condoms: str = "none"                   # with OUTSIDE partners, vaginal and anal acts: "none" | "realistic" | "always"
    testing_interval_days: float | None = None
    prep: str = "none"                      # "none" | "oral_typical" | "oral_high_adherence" | "lenacapavir"
    doxypep: bool = False
    vaccines: str | tuple = "cohort"        # "cohort" or a tuple drawn from ("hbv", "hpv")
    trich_test_interval_days: float | None = None
    status_disclosure: bool = True          # asks outside partners (as every strategy but `none`)
    swabs: str = "all"                      # "all": tests cover every site | "usual": the share of people whose tests do


@dataclass(frozen=True)
class Status:
    """What is known about a named partner; never about you."""
    hsv2: str | None = None                 # None | "positive" | "positive_suppressive"
    hiv: str | None = None                  # None | "suppressed" | "on_treatment" | "untreated"
    tested_days_ago: float | None = None    # a negative routine panel that many days before today; only for a person
                                            #   all of whose partnerships are new


@dataclass(frozen=True)
class Person:
    """You, or someone in your named group."""
    name: str
    routine: str | Prevention               # a network behaviour, a strategy name (expanded), or pieces
    partners: float | None = 0.0            # outside (new) partners a year while in this group. With `cls`: None (the
                                            #   class's own) or 0 (none while in the group)
    partners_before: float | None = None    # until they joined. None: not stated (their past is taken to be like their present).
                                            #   Not with `cls`: the class is the person's past
    cls: str | None = None                  # described as a population type: an activity class name; `routine` is then a behaviour
    side: str | None = None                 # "women" | "men" in the heterosexual system; otherwise the system's one side
    profile: str | None = None              # act profile from strategies.yaml; default the side's
    ongoing: float | str = 0.0              # MSM only: UNNAMED ongoing partners as the population has them
                                            #   (0, "casual", "population", a number); with `cls`: 0 or "population"
    who: tuple = ()                         # "you" only: sorted items of {partner_class, partner_behaviour, days_since_test}
    status: Status = Status()


@dataclass(frozen=True)
class Partnership:
    """An ongoing partnership between two named people."""
    a: str
    b: str
    encounters: float | str = "ongoing"     # a year: a number, or "ongoing" | "main" | "casual" | "established" (a dataset row)
    condoms: float | str = "none"           # "none" | "realistic" | "always" | a share of acts in [0, 1] | "routine"
    together: float | str = "long"          # "new" | "years" | "long" | a number of years


@dataclass(frozen=True)
class Scenario:
    """One described situation, in one system."""
    name: str
    label: str
    system: str                             # "msm" | "het" | "wsw"
    people: tuple                           # Person; "you" first
    partnerships: tuple = ()
    tell: bool | None = None                # a diagnosis of one treats everyone in the group the same day. NO DEFAULT: a
                                            #   scenario with a partnership must state it; None only with no named group
    family: int = 0
    measure: str = "infections_ex_hpv_trich"   # the scenario's screening measure, fixed before the numbers
    reference: str | None = None


# ------------------------------------------------------------------------------------------------------------------
# Reading a description
# ------------------------------------------------------------------------------------------------------------------

def routine_kind(ds, routine) -> str | None:
    """What a person's `routine` is: "pieces" (a `Prevention`), "strategy" (an expanded name from strategies.yaml)
    or "behaviour" (a network behaviour); None if it is none of them. The network's own internal strategies
    (`net_...`, the scenario layer's among them) are not names a description may use."""
    if isinstance(routine, Prevention):
        return "pieces"
    if not isinstance(routine, str):
        return None
    if routine in ds.config["strategies"] and not routine.startswith("net_"):
        return "strategy"
    return "behaviour" if routine in ds.config["network"]["behaviours"] else None


def prep_of(ds, routine) -> str:
    """The PrEP a routine of any kind includes ("none" or the name of a `prep_efficacy_<name>` row)."""
    kind = routine_kind(ds, routine)
    if kind == "pieces":
        return routine.prep
    return (ds.config["strategies"] if kind == "strategy" else ds.config["network"]["behaviours"])[routine]["prep"]


def side_of(ds, scenario, person) -> str | None:
    """The side of the system a person is on: as stated, or the system's one side. None where a system has two
    sides and the person states none."""
    sides = ds.config["network"]["systems"][scenario.system]["sides"]
    return person.side if person.side is not None else next(iter(sides)) if len(sides) == 1 else None


def age(partnership) -> float:
    """Years a partnership has existed; 0 is new."""
    return TOGETHER[partnership.together] if isinstance(partnership.together, str) else float(partnership.together)


def output_keys(ds, system) -> tuple:
    """Every key of `ScenarioRun.risk` for a scenario in `system`: the keys of `Equilibrium.annual_risk`, then the
    scenario model's own. A system has no key for an infection it lacks (no trichomoniasis among MSM)."""
    ks = ds.config["network"]["systems"][system]["pathogens"]
    curable = [k for k in ks if k in CURABLE]
    chain = curable + [k for k in ks if k in HPV_TYPES]          # the infections the joint chain is solved for
    return (*ks, *(f"qaly_{k}" for k in ks), "any", "any_ex_hpv", "any_ex_hpv_trich", "hpv", "curable",
            "infections", "infections_ex_hpv", "infections_ex_hpv_trich", "infections_curable", "qaly",
            *(f"infections_{k}" for k in ks), *(f"fp_{k}" for k in ks), "fp_any", "fp_any_ex_hpv_trich", "fp_hpv",
            *(f"per_year_{k}" for k in curable), "per_year", "per_year_ex_trich",
            *(f"days_infected_{k}" for k in chain), "days_infected", "days_infected_ex_trich")


# ------------------------------------------------------------------------------------------------------------------
# Checking a description
# ------------------------------------------------------------------------------------------------------------------

def _number(x) -> bool:
    """A finite real number, numpy's among them, and not a boolean: nan and inf pass every comparison a check makes
    (`nan < 0` is False) and would then come out as nan in every result."""
    return isinstance(x, numbers.Real) and not isinstance(x, bool) and math.isfinite(x)


def _hashable(x) -> bool:
    try:
        hash(x)
    except TypeError:
        return False
    return True


def check(ds, scenario: Scenario) -> list[str]:
    """Everything wrong with one scenario, as a list of messages that each name it; empty when it can be evaluated.
    `ds`: the dataset, for the systems, sides, classes, behaviours, strategies and act profiles that exist."""
    errors = []
    say = lambda what: errors.append(f"scenario {scenario.name}: {what}")
    systems = ds.config["network"]["systems"]
    # a description keys the run's caches, and what follows looks its values up in dicts: nothing below is safe on a list or a dict
    if not (isinstance(scenario.people, tuple) and all(isinstance(p, Person) for p in scenario.people)
            and isinstance(scenario.partnerships, tuple) and all(isinstance(ps, Partnership) for ps in scenario.partnerships)):
        return [f"scenario {scenario.name}: people is a tuple of Person and partnerships a tuple of Partnership"]
    parts = [*((f"person {p.name}", p) for p in scenario.people), *((f"partnership {ps.a}-{ps.b}", ps) for ps in scenario.partnerships),
             ("the scenario", scenario)]
    unhashable = [what for what, x in parts if not _hashable(x)]
    if unhashable:
        return [f"scenario {scenario.name}: {unhashable[0]} is not hashable (`who` is a tuple of (key, value) items and a routine's "
                "vaccines a tuple: no field is a list or a dict)"]
    if scenario.system not in systems:
        return [f"scenario {scenario.name}: system {scenario.system!r} is not one of {sorted(systems)}"]

    names = [p.name for p in scenario.people]
    if names[:1] != ["you"]:
        say("the first person must be `you`")
    for name in sorted({n for n in names if names.count(n) > 1}):
        say(f"two people are named {name!r}")
    if len(names) > MAX_PEOPLE:
        say(f"{len(names)} people; a named group has at most {MAX_PEOPLE}")

    joined = []                                         # the partnerships between two different people of the scenario
    for ps in scenario.partnerships:
        pair = f"partnership {ps.a}-{ps.b}"
        unknown = [n for n in (ps.a, ps.b) if n not in names]
        if unknown:
            say(f"{pair}: no person is named {unknown[0]!r}")
        elif ps.a == ps.b:
            say(f"{pair}: names the same person twice")
        elif {ps.a, ps.b} in [{q.a, q.b} for q in joined]:
            say(f"{pair}: these two are partnered already")
        else:
            joined.append(ps)
    if scenario.tell is not None and not isinstance(scenario.tell, bool):
        say(f"tell {scenario.tell!r} is not true or false")
    elif scenario.partnerships and scenario.tell is None:
        say("has a partnership and does not state `tell`")
    reached, frontier = {"you"}, ["you"]
    while frontier:
        at = frontier.pop()
        for ps in joined:
            if at in (ps.a, ps.b):
                other = ps.b if at == ps.a else ps.a
                if other not in reached:
                    reached.add(other)
                    frontier.append(other)
    for name in dict.fromkeys(n for n in names if n not in reached):
        say(f"person {name}: has no path of partnerships to you")

    people = {p.name: p for p in reversed(scenario.people)}                 # the first of a name, where two share it
    for p in scenario.people:
        _check_person(ds, scenario, p, [ps for ps in joined if p.name in (ps.a, ps.b)], say)
    for ps in joined:
        _check_partnership(ds, scenario, ps, people[ps.a], people[ps.b], say)
    if scenario.measure not in output_keys(ds, scenario.system):
        say(f"measure {scenario.measure!r} is not an output of the {scenario.system} system")
    return errors


def _check_person(ds, scenario, p, partnerships, say) -> None:
    """`partnerships`: the ones this person is in."""
    net = ds.config["network"]
    sysm = net["systems"][scenario.system]
    me, you = f"person {p.name}", p.name == "you"
    kind = routine_kind(ds, p.routine)
    side = side_of(ds, scenario, p)

    if side not in sysm["sides"]:
        say(f"{me}: side {p.side!r} is not one of {list(sysm['sides'])}")
    if kind is None:
        say(f"{me}: routine {p.routine!r} is neither a strategy, a network behaviour nor pieces")
    elif kind == "pieces":
        _check_pieces(ds, p.routine, lambda what: say(f"{me}: routine: {what}"))

    if p.profile is not None:
        pairs = [(s["profile"], s["partner_pool"]) for s in ds.config["scenarios"]["profiles"]]
        if p.profile not in ds.config["act_profiles"]:
            say(f"{me}: profile {p.profile!r} is not an act profile")
        elif kind == "behaviour":
            say(f"{me}: a profile needs a strategy or pieces as the routine, not a network behaviour")
        elif side in sysm["sides"] and (p.profile, sysm["sides"][side]["partner_pool"]) not in pairs:
            say(f"{me}: profile {p.profile!r} is not one for partners from the {sysm['sides'][side]['partner_pool']} pool")

    if not (_number(p.ongoing) and p.ongoing >= 0) and p.ongoing not in ONGOING:
        say(f"{me}: ongoing {p.ongoing!r} is not 0, a number or one of {list(ONGOING)}")
    elif p.ongoing != 0 and not sysm.get("ongoing"):
        say(f"{me}: ongoing is set, and the {scenario.system} system has no unnamed ongoing partners")
    elif p.ongoing == "population" and any(ps.encounters == "main" for ps in partnerships):
        say(f"{me}: ongoing: population beside a named main partnership counts the main partner twice")

    if p.cls is not None:
        if p.cls not in sysm["classes"]:
            say(f"{me}: cls {p.cls!r} is not one of {list(sysm['classes'])}")
        if you:
            say(f"{me}: you cannot be described as a population type (cls)")
        if kind != "behaviour":
            say(f"{me}: a population type (cls) needs a network behaviour as the routine")
        if p.partners not in (None, 0):
            say(f"{me}: with cls, partners is null (the class's own) or 0")
        if p.partners_before is not None:
            say(f"{me}: with cls, partners_before is not read (the class is the person's past)")
        if p.ongoing not in (0, "population"):
            say(f"{me}: with cls, ongoing is 0 or population")
        elif p.partners == 0 and p.ongoing == "population":
            say(f"{me}: partners: 0 with ongoing: population (what the unnamed ongoing partners bring does not depend on new partners; name them)")
    elif not _number(p.partners):
        say(f"{me}: partners {p.partners!r} is not a finite number (null is for a population type, cls)")
    elif p.partners < 0:
        say(f"{me}: partners is negative")
    elif p.partners < 1 and p.ongoing != 0:
        say(f"{me}: fewer than one outside partner a year with unnamed ongoing partners (name the ongoing partners instead)")
    if p.partners_before is not None and not (_number(p.partners_before) and p.partners_before >= 0):
        say(f"{me}: partners_before {p.partners_before!r} is not null or a number from 0 up")

    if p.who and not you:
        say(f"{me}: who describes your own new partners; only you can have it")
    try:
        who = dict(p.who) if isinstance(p.who, tuple) else None
    except (TypeError, ValueError):
        who = None
    if who is None or len(who) != len(p.who) or set(who) - set(WHO):
        say(f"{me}: who is not a tuple of (key, value) items with keys from {list(WHO)}, each once")
        who = {}
    if side in sysm["sides"]:
        if "partner_class" in who and who["partner_class"] not in sysm["classes"]:
            say(f"{me}: who: partner_class {who['partner_class']!r} is not one of {list(sysm['classes'])}")
        if "partner_behaviour" in who and who["partner_behaviour"] not in net["behaviours"]:
            say(f"{me}: who: partner_behaviour {who['partner_behaviour']!r} is not a network behaviour")
    if "days_since_test" in who and not (_number(who["days_since_test"]) and who["days_since_test"] >= 0):
        say(f"{me}: who: days_since_test {who['days_since_test']!r} is not a number from 0 up")

    st = p.status
    if not isinstance(st, Status):
        say(f"{me}: status {st!r} is not a Status")
        return
    if you and st != Status():
        say(f"{me}: a status is what is known about a partner; you have none")
    if st.hsv2 is not None and st.hsv2 not in HSV2_STATUS:
        say(f"{me}: status hsv2 {st.hsv2!r} is not one of {list(HSV2_STATUS)}")
    if st.hiv is not None and st.hiv not in HIV_STATUS:
        say(f"{me}: status hiv {st.hiv!r} is not one of {list(HIV_STATUS)}")
    elif st.hiv is not None and kind is not None and prep_of(ds, p.routine) != "none":
        say(f"{me}: an HIV status with a routine that has PrEP (a person with HIV does not take PrEP)")
    if st.tested_days_ago is not None:
        if not (_number(st.tested_days_ago) and st.tested_days_ago >= 0):
            say(f"{me}: tested_days_ago {st.tested_days_ago!r} is not a number from 0 up")
        elif any(_together_ok(ps.together) and age(ps) > 0 for ps in partnerships):
            say(f"{me}: a test date (tested_days_ago, tested_on_joining) for someone with a partnership that is not new has no defined effect")


def _check_pieces(ds, p: Prevention, say) -> None:
    if p.condoms not in CONDOMS:
        say(f"condoms {p.condoms!r} is not one of {list(CONDOMS)}")
    if p.prep != "none" and (not isinstance(p.prep, str) or ds.match(f"prep_efficacy_{p.prep}", "hiv", "2026") is None):
        say(f"prep {p.prep!r}: no row prep_efficacy_{p.prep}")
    if p.vaccines != "cohort" and not (isinstance(p.vaccines, tuple) and set(p.vaccines) <= set(VACCINES)):
        say(f"vaccines {p.vaccines!r} is not cohort or a tuple drawn from {list(VACCINES)}")
    for name in ("testing_interval_days", "trich_test_interval_days"):
        value = getattr(p, name)
        if value is not None and not (_number(value) and value > 0):
            say(f"{name} {value!r} is not null or a positive number of days")
    if p.swabs not in SWABS:
        say(f"swabs {p.swabs!r} is not one of {list(SWABS)}")
    for name in ("doxypep", "status_disclosure"):
        if not isinstance(getattr(p, name), bool):
            say(f"{name} {getattr(p, name)!r} is not true or false")


def _together_ok(together) -> bool:
    return together in TOGETHER if isinstance(together, str) else _number(together) and together >= 0


def _check_partnership(ds, scenario, ps, a, b, say) -> None:
    sysm = ds.config["network"]["systems"][scenario.system]
    pair = f"partnership {ps.a}-{ps.b}"
    # which keyword names a row the system has: the system's own kinds of ongoing partnership, or the one any system can use
    kinds = ["ongoing", *sysm.get("ongoing", []), *sysm.get("overlap", [])]
    if isinstance(ps.encounters, str):
        if ps.encounters not in kinds:
            say(f"{pair}: encounters {ps.encounters!r} is not one of {kinds} in the {scenario.system} system")
    elif not (_number(ps.encounters) and ps.encounters > 0):
        say(f"{pair}: encounters {ps.encounters!r} is not a positive number a year")
    if isinstance(ps.condoms, str):
        if ps.condoms not in (*CONDOMS, "routine"):
            say(f"{pair}: condoms {ps.condoms!r} is not one of {[*CONDOMS, 'routine']} or a share of acts")
    elif not (_number(ps.condoms) and 0 <= ps.condoms <= 1):
        say(f"{pair}: condoms {ps.condoms!r} is not a share of acts between 0 and 1")
    if scenario.system == "wsw" and ps.condoms not in ("none", "routine"):
        say(f"{pair}: condoms in a partnership between women (no barriers in any WSW ideal: none or routine)")
    if not _together_ok(ps.together):
        say(f"{pair}: together {ps.together!r} is not one of {list(TOGETHER)} or a number of years from 0 up")

    sides = [side_of(ds, scenario, p) for p in (a, b)]
    if all(s in sysm["sides"] for s in sides):
        if sysm["sides"][sides[0]]["partner_side"] != sides[1]:
            say(f"{pair}: {sides[0]} and {sides[1]} are not partners in the {scenario.system} system")
        profiles = [p.profile or sysm["sides"][s]["profile"] for p, s in zip((a, b), sides)]
        if profiles[0] in MIRROR and profiles[1] != MIRROR[profiles[0]]:
            say(f"{pair}: act profiles {profiles[0]} and {profiles[1]} do not fit in one partnership")
