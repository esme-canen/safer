"""Scenario model, the description: who is in a scenario, how they are joined, and what is known about each.

A scenario is one person ("you"), the people you have an ongoing partnership with, and theirs: a named group of
at most six. Everyone may also have outside partners, who are not named: they come from the network model's
solved population. The classes here only describe; `run.py` turns a description into rates.

    Prevention   the pieces of a strategy, for someone no strategies.yaml entry describes
    Status       what a named partner is known to carry, or a negative test
    Person       outside partners a year, routine, act profile; or a population type (`cls`)
    Partnership  two named people: encounters a year, condom use, how long they have been together
    Notification how partners notify each other about a positive test, where it is neither nobody nor everyone
    Scenario     the people ("you" first), their partnerships, and whether partners are notified of a diagnosis
    Input        something a tool could ask for: the scenarios it is judged in, and its levels (`Level`)

All are frozen and hashable and none holds an array, so a scenario can key a cache.

`check(ds, scenario)` lists everything wrong with one `Scenario`, in the style of `Dataset._validate_network`
(a list of messages, empty when all is well). It lives here and not in `data.py`, which is in the solve hash.
`ScenarioRun.add` calls it, so no scenario reaches the arithmetic unchecked, however it was built. What can only
be seen with a solved population at hand (whether a system holds a behaviour in 2026) is checked there.

The scenarios themselves are in safer-dataset/data/scenarios.yaml, where one entry describes a situation for several
places (MSM, women with male partners, ...). `load(ds)` gives {"<scenario>@<place>": Scenario} and `load_inputs(ds)`
the inputs a tool could offer. A number of partners can be a word there ("before", "sees_others"), read from the file's `counts`
for the kind of person it is said of, and a label can have those numbers filled in. `validate(ds, raw)` lists everything wrong with the file as read, `check`'s messages on
every scenario it describes among them, and the two loaders raise with that list. `variations(scenario)` gives the ones of the document's section on
notification, which are not in the file.
"""

from __future__ import annotations

import math
import numbers
import re
from collections import Counter
from dataclasses import dataclass, fields, replace

import yaml

from ..model import CURABLE, HPV_TYPES

TOGETHER = {"new": 0.0, "years": 2.0, "long": 10.0}      # years a partnership has existed. Claude's choice

MAX_PEOPLE = 6                                           # the joint chain has 2**n states
CONDOMS = ("none", "realistic", "always")                # condom modes of a strategy
VACCINES = ("hbv", "hpv")
SWABS = ("all", "usual")
HSV2_STATUS = ("positive", "positive_suppressive")
HIV_STATUS = ("suppressed", "on_treatment", "untreated")
NOT_SURELY_SUPPRESSED = ("on_treatment", "untreated")    # `check`: not with a named partner, other than you, whose HIV status is not known
ONGOING = ("casual", "population")                       # unnamed ongoing partners by name; otherwise a number
WHO = ("partner_class", "partner_behaviour", "days_since_test")
SETTINGS = ("poor", "usual")                             # of `Notification`, whose values are the dataset's; false and true need none
PARTNER = {"main": "main", "established": "main", "ongoing": "casual", "casual": "casual"}     # what kind of partner each word for encounters means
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
    """What is known about a named partner; never about you. Someone known to have herpes or HIV has had it since they joined the
    group. A test date beside it is about the other infections."""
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
    partners_before: float | None = None    # until the day of their first partnership in the group; yours too. It says what they carried
                                            #   that day. None: not stated (their past is taken to be like their present). Yours is
                                            #   not read if all your partnerships are new. Not with `cls`: the class is the person's past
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
    partner: str | None = None              # "main" | "casual": read by `Notification` alone (`partner_kind`). None: what `encounters` says; to be stated
                                            #   where that is a number and the scenario has a `Notification`


@dataclass(frozen=True)
class Notification:
    """People notify their named partners about a positive test, who pass it on and go, or don't go, to be seen: the process of docs/scenario_model.md,
    "Partners notifying each other", for the curable infections and HIV. `notification.notices_for` and `hiv_notices` give the chances behind it. The two ends are not a `Notification`:
    a scenario's `tell` is False where nobody is notified and True where a diagnosis of one treats everyone the same day.

    It is neither true nor false, so code that knows only those two (`if sc.tell`, `bool(sc.tell)`) stops here and does not take it for True.
    Ask `sc.tell is True` and `isinstance(sc.tell, Notification)`."""
    setting: str                            # "poor": every chance at the lowest value of its row, the same in every draw | "usual": drawn
    told: float | None = None               # one chance for every partnership, in place of the setting's: of being notified by the diagnosed person, and of a notice being passed on.
                                            #   Someone diagnosed with HIV notifies every partner all the same
    onward: float | None = None             # the chance of passing a notice on, for every partnership; 0 is never. None: the same as of notifying
    treated_at_once: float | None = None    # the chance that a direct partner who is seen is treated without waiting for a result

    def __bool__(self):
        raise TypeError(f"a scenario in which people notify their partners ({self}) was read as true or false: what reads it knows only "
                        "`tell: false` and `tell: true`, and can't evaluate it")


@dataclass(frozen=True)
class Scenario:
    """One described situation, in one system."""
    name: str
    label: str
    system: str                             # "msm" | "het" | "wsw"
    people: tuple                           # Person; "you" first
    partnerships: tuple = ()
    tell: bool | Notification | None = None # False: nobody is notified | True: a diagnosis of one treats everyone in the group the same day |
                                            #   `Notification`, in between. NO DEFAULT: a scenario with a partnership must state it; None
                                            #   only with no named group. `notification` reads the words of a file
    family: int = 0
    measure: str = "infections_ex_hpv_trich"   # the scenario's screening measure, fixed before the numbers
    reference: str | None = None


@dataclass(frozen=True)
class Level:
    """One value of an input a tool could offer."""
    name: str
    scenarios: tuple                        # ((place, Scenario), ...): the base scenario at this level, in the places the level exists in
    options: tuple = ()                     # ((setting of `ScenarioRun`, value), ...), for a level that is a setting of the calculation
    sim: tuple = ()                         # the same for the simulation; such an input is judged there


@dataclass(frozen=True)
class Input:
    """An input a tool could offer, as `run.screen` judges it."""
    name: str
    measure: str                            # the count it is judged on, a key of `ScenarioRun.risk`
    bases: tuple                            # ((place, Scenario), ...): the base scenario as it is written, in each place the input is judged in
    levels: tuple                           # Level, in order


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


def partner_kind(partnership) -> str | None:
    """Whether the two are "main" or "casual" partners, for the chances of notification: as stated, or as the word for their encounters
    says; None where that is a number and nothing is stated."""
    return partnership.partner if partnership.partner is not None else PARTNER.get(partnership.encounters)


def notification(stated):
    """A `tell` as a YAML file states it, for `Scenario.tell`: "poor", "usual" or a mapping with `setting` and what differs from it
    becomes a `Notification`. Anything else is returned as it is: False, True and None are right already, and `check` refuses the rest."""
    if isinstance(stated, str) and stated in SETTINGS:
        return Notification(stated)
    if isinstance(stated, dict):
        errors = []
        if not _mapping(errors.append, "tell", stated, NOTIFICATION, ("setting",)):
            raise ValueError("; ".join(errors))
        return Notification(**stated)
    return stated


def variations(scenario) -> dict:
    """{name: (Scenario, {setting of `ScenarioRun`: value})}: the document's variations of a scenario whose `tell` is "usual", each with one thing changed.
    Compare each with nobody notified under the same setting of the run.

        passed_on_less      a notice is passed on with a chance of 0.45
        not_passed_on       it never is, so only the partners of the person diagnosed hear
        nobody_at_once      nobody is treated without a result
        whole_person        a diagnosis clears every site of the person: the scenario as it is, in a run with that setting
        casual_as_main      casual partners have the chances of main ones

    In a couple the first two and the last change nothing: there is nobody to pass a notice on to, and the partner is a main one."""
    if scenario.tell != Notification("usual"):
        raise ValueError(f"scenario {scenario.name}: the variations are of tell: usual, not of {scenario.tell}")
    name, at, place = scenario.name.partition("@")

    def changed(what, **change) -> tuple:
        return replace(scenario, name=f"{name}={what}{at}{place}", **change), {}

    return {"passed_on_less": changed("passed_on_less", tell=Notification("usual", onward=0.45)),
            "not_passed_on": changed("not_passed_on", tell=Notification("usual", onward=0)),
            "nobody_at_once": changed("nobody_at_once", tell=Notification("usual", treated_at_once=0)),
            "whole_person": (scenario, {"treats": "person"}),
            "casual_as_main": changed("casual_as_main", partnerships=tuple(replace(ps, partner="main") for ps in scenario.partnerships))}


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
            *(f"days_infected_{k}" for k in chain), "days_infected", "days_infected_ex_trich", *(f"days_unaware_{k}" for k in ks if k == "hiv"))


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
    if isinstance(scenario.tell, Notification):
        _check_notification(scenario.tell, joined, say)
    elif scenario.tell is not None and not isinstance(scenario.tell, bool):
        say(f"tell {scenario.tell!r} is not false, true, one of {list(SETTINGS)} or a mapping with `setting` (in Python, a `Notification`)")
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
        for b, a in ((people[ps.a], people[ps.b]), (people[ps.b], people[ps.a])):
            if a.name != "you" and _known_of(b).get("hiv") in NOT_SURELY_SUPPRESSED and "hiv" not in _known_of(a):
                say(f"person {b.name}: HIV status {b.status.hiv!r} with a partner other than you, {a.name}, whose HIV status is not known. {b.name} may have "
                    f"infected {a.name}, and whether {a.name} would know by now and have told you is not settled: state {a.name}'s status, or call "
                    f"{b.name} suppressed")
    if scenario.measure not in output_keys(ds, scenario.system):
        say(f"measure {scenario.measure!r} is not an output of the {scenario.system} system")
    elif problem := _counts_another(ds, scenario, scenario.measure):
        say(problem)
    return errors


def _known_of(p: Person) -> dict:
    """{infection: status} of the infections a person is known to have."""
    return {k: x for k in ("hsv2", "hiv") if (x := getattr(p.status, k, None)) is not None}


def _counts_another(ds, scenario, measure) -> str | None:
    """What is wrong with a measure that counts one infection where partners are known to have others only: the status would
    move nothing in it, without a word. None if nothing is, or nobody is known to have any."""
    known = {k for p in scenario.people for k in _known_of(p)}
    one = [k for k in ds.config["network"]["systems"][scenario.system]["pathogens"] if measure == k or measure.endswith(f"_{k}")]
    if known and one and one[0] not in known:
        return f"measure {measure!r} counts {one[0]} alone, and what is known of a partner is {', '.join(sorted(known))}"
    return None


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


def _check_notification(tell, partnerships, say) -> None:
    if tell.setting not in SETTINGS:
        say(f"tell: setting {tell.setting!r} is not one of {list(SETTINGS)} (nobody and everyone are `tell: false` and `tell: true`, without a mapping)")
    for name in ("told", "onward", "treated_at_once"):
        value = getattr(tell, name)
        if value is not None and not (_number(value) and 0 <= value <= 1):
            say(f"tell: {name} {value!r} is not a chance between 0 and 1")
    for ps in partnerships:
        if ps.partner is None and _number(ps.encounters):
            say(f"partnership {ps.a}-{ps.b}: encounters is a number, so it has to state `partner`, main or casual: how likely people are to "
                "notify and to go for care depends on it")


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
    if ps.partner is not None and ps.partner not in ("main", "casual"):
        say(f"{pair}: partner {ps.partner!r} is not main or casual")
    if not _together_ok(ps.together):
        say(f"{pair}: together {ps.together!r} is not one of {list(TOGETHER)} or a number of years from 0 up")

    sides = [side_of(ds, scenario, p) for p in (a, b)]
    if all(s in sysm["sides"] for s in sides):
        if sysm["sides"][sides[0]]["partner_side"] != sides[1]:
            say(f"{pair}: {sides[0]} and {sides[1]} are not partners in the {scenario.system} system")
        profiles = [p.profile or sysm["sides"][s]["profile"] for p, s in zip((a, b), sides)]
        if profiles[0] in MIRROR and profiles[1] != MIRROR[profiles[0]]:
            say(f"{pair}: act profiles {profiles[0]} and {profiles[1]} do not fit in one partnership")


# ------------------------------------------------------------------------------------------------------------------
# The scenario file
# ------------------------------------------------------------------------------------------------------------------

_names = lambda cls, *but: tuple(f.name for f in fields(cls) if f.name not in but)
FILE = ("places", "routines", "counts", "reference", "scenarios", "screening")
PLACE = ("label", "system", "side", "routine", "couple_encounters", "dating_ongoing")           # the last where a place has any
DESCRIPTION = ("you", "people", "partnerships", "group")        # what an input's level can change of its base scenario
SCENARIO = ("label", "family", "places", "measure", "reference", *DESCRIPTION)
PERSON, PARTNERSHIP = _names(Person, "name"), ("between", *_names(Partnership, "a", "b"))
GROUP = ("closed", "tested_on_joining", "tell")
NOTIFICATION = _names(Notification)
LEVEL = ("places", *DESCRIPTION, "options", "sim")
OPTIONS = ("below_one", "couple_budget", "lasting", "backdate")     # the settings of `ScenarioRun` a level can change: not which calculation
COUNTED = ("partners", "partners_before")       # the fields of a person that may be a word of the file's `counts`
FILLED = re.compile(r"\{(\w+)\.(" + "|".join(COUNTED) + r") ([^{}]+)\}")          # in a label: {who.field noun}, "{a.partners outside partner}"
IN_WORDS = {0: "no", 1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten", 15: "fifteen", 20: "twenty"}
SIM = ("tests",)                # of the simulation (`sim.SimOptions`): its test schedule. The rest belongs to the rule that judges such an input


class _Loader(yaml.SafeLoader):
    """Refuses a mapping with the same key twice (two people or two scenarios of one name), of which YAML would keep the
    last without a word."""

    def construct_mapping(self, node, deep=False):
        twice = [key for key, n in Counter(key.value for key, _ in node.value if isinstance(key.value, str)).items() if n > 1]
        if twice:
            raise ValueError(f"scenario file, line {node.start_mark.line + 1}: {twice[0]!r} is there twice")
        return super().construct_mapping(node, deep)


def load(ds, path=None) -> dict[str, Scenario]:
    """{"<scenario>@<place>": Scenario} from scenarios.yaml (`ds`'s own, or the file at `path`), in the file's order, a
    scenario's places together. Raises ValueError with everything `validate` finds."""
    return _from_file(ds, path)[0]


def load_inputs(ds, path=None) -> tuple:
    """The inputs a tool could offer (`Input`), from the file's `screening:` block, each level worked into its base scenario
    in every place it exists in."""
    return _from_file(ds, path)[1]


def validate(ds, raw) -> list[str]:
    """Everything wrong with a scenario file as YAML gives it, as a list of messages; empty when it can be loaded."""
    return _read(ds, raw)[2]


def _from_file(ds, path) -> tuple:
    with open(path or ds.root / "data" / "scenarios.yaml") as f:
        scenarios, inputs, errors = _read(ds, yaml.load(f, _Loader))
    if errors:
        raise ValueError("scenario validation failed:\n  " + "\n  ".join(errors))
    return scenarios, inputs


def _read(ds, raw) -> tuple:
    """({name@place: Scenario}, (Input, ...), [message, ...]) of a scenario file. A part that is not well formed is left
    out of the first two, with a message."""
    errors = []
    say = errors.append
    if not _mapping(say, "scenario file", raw, FILE, FILE) or not all(
            [*(_mapping(say, part, raw[part]) for part in ("places", "routines", "counts", "scenarios")), _list(say, "screening", raw["screening"])]):
        return {}, (), errors
    _check_places_and_routines(ds, raw, say)
    _check_counts(raw, say)
    if errors:                                  # nothing below can be read without them
        return {}, (), errors

    scenarios, sound = {}, set()
    for name, spec in raw["scenarios"].items():
        what = f"scenario {name}"
        # `all` of a list, here and below: every message, not the first
        if not (_mapping(say, what, spec, SCENARIO, ("label", "family", "places", "measure", "you")) and all(
                [_places(say, what, spec["places"], raw["places"]), _well_formed(say, what, spec)])):
            continue
        by_place = spec["label"].get("by_place") if isinstance(spec["label"], dict) and list(spec["label"]) == ["by_place"] else {"default": spec["label"]}
        if _mapping(say, f"{what}: label: by_place", by_place, (*raw["places"], "default")):
            for label in by_place.values():
                if not isinstance(label, str):
                    say(f"{what}: label {label!r} is not text")
        if not isinstance(spec["family"], int) or isinstance(spec["family"], bool):
            say(f"{what}: family {spec['family']!r} is not a whole number")
        ref = spec.get("reference", raw["reference"])
        if name != raw["reference"] or "reference" in spec:
            if not _in(ref, raw["scenarios"]):
                say(f"{what}: reference {ref!r} is not a scenario")
            elif ref == name:
                say(f"{what}: is its own reference")
            elif isinstance(raw["scenarios"][ref], dict) and isinstance(raw["scenarios"][ref].get("places"), list):     # else it has its own message
                for place in [p for p in spec["places"] if p not in raw["scenarios"][ref]["places"]]:
                    say(f"{what}: its reference {ref} is not evaluated in {place}")
        for place in spec["places"]:
            sc = _expand(ds, raw, name, place, spec, say)
            errors += check(ds, sc)
            scenarios[sc.name] = sc
        sound.add(name)
    inputs = [_input(ds, raw, entry, scenarios, sound, say) for entry in raw["screening"]]
    for name, n in Counter(str(entry.get("input")) for entry in raw["screening"] if isinstance(entry, dict)).items():
        if n > 1:
            say(f"input {name}: is there {n} times")
    return scenarios, tuple(x for x in inputs if x is not None), errors


# the shape of the file: each says what is wrong and returns whether what follows can read on

def _in(x, names) -> bool:
    return isinstance(x, str) and x in names


def _mapping(say, what, x, known=None, needed=()) -> bool:
    """Whether x is a mapping with every key of `needed` and none outside `known` (None: any)."""
    if not isinstance(x, dict):
        say(f"{what}: {x!r} is not a mapping")
        return False
    wrong = [f"unknown key {key!r}" for key in x if known is not None and key not in known]
    wrong += [f"does not state {key}" for key in needed if key not in x]
    for problem in wrong:
        say(f"{what}: {problem}")
    return not wrong


def _list(say, what, x) -> bool:
    if not isinstance(x, list):
        say(f"{what}: {x!r} is not a list")
    return isinstance(x, list)


def _places(say, what, places, among) -> bool:
    if not _list(say, f"{what}: places", places):
        return False
    wrong = [p for p in places if not _in(p, among)]
    if wrong or not places:
        say(f"{what}: place {wrong[0]!r} is not one of {list(among)}" if wrong else f"{what}: has no place")
    elif len(set(places)) < len(places):
        say(f"{what}: a place is there twice in {places}")
    return bool(places) and not wrong


def _well_formed(say, what, spec, edit=False) -> bool:
    """Whether the people, partnerships and group of a scenario can be read: which keys are there, not their values (`check`
    sees those). `edit`: they are what a level changes, so nothing need be stated and a person may be null."""
    fine = []
    people = spec.get("people", {})
    fine.append(_mapping(say, f"{what}: people", people))
    those = [("you", spec["you"])] if "you" in spec else []
    for name, p in those + [(n, p) for n, p in (people.items() if fine[0] else ()) if not (edit and p is None)]:
        me = f"{what}: person {name}"
        fine.append(_mapping(say, me, p, PERSON, () if edit else ("partners",)))
        if fine[-1]:
            fine += [_mapping(say, f"{me}: {part}", p[part], known) for part, known in (("who", WHO), ("status", _names(Status)))
                     if p.get(part) is not None]
    fine.append(_list(say, f"{what}: partnerships", spec.get("partnerships", [])))
    for ps in spec.get("partnerships", []) if fine[-1] else ():
        between = ps.get("between") if isinstance(ps, dict) else None
        named = isinstance(between, list) and len(between) == 2 and all(isinstance(x, str) for x in between)
        fine.append(_mapping(say, f"{what}: partnership {'-'.join(between) if named else ''}".rstrip(), ps, PARTNERSHIP,
                             ("between",) if edit else ("between", "together")))
        if fine[-1] and not named:
            say(f"{what}: partnership: between {between!r} is not the names of two people")
            fine.append(False)
    group = spec.get("group", {})
    fine.append(_mapping(say, f"{what}: group", group, GROUP))
    for key in ("closed", "tested_on_joining") if fine[-1] else ():         # `tell` is a field of `Scenario`
        if not isinstance(group.get(key, False), bool):
            say(f"{what}: group: {key} {group[key]!r} is not true or false")
            fine.append(False)
    if fine[-1] and isinstance(group.get("tell"), dict):
        fine.append(_mapping(say, f"{what}: group: tell", group["tell"], NOTIFICATION, () if edit else ("setting",)))
    return all(fine)


def _check_places_and_routines(ds, raw, say) -> None:
    net = ds.config["network"]
    for name, place in raw["places"].items():
        if _mapping(say, f"place {name}", place, PLACE, PLACE[:-1]):
            if not _in(place["system"], net["systems"]) or not _in(place["side"], net["systems"][place["system"]]["sides"]):
                say(f"place {name}: {place['system']!r}, {place['side']!r} is not a system and a side of it")
    for name, routine in raw["routines"].items():
        what = f"routine {name}"
        if name == "place" or name in net["behaviours"] or name in ds.config["strategies"]:
            say(f"{what}: is also the name of a network behaviour or a strategy, or `place`")
        written = {what: routine}
        if isinstance(routine, dict) and "by_place" in routine:
            by_place = routine["by_place"]
            if not (_mapping(say, what, routine, ("by_place",)) and _mapping(say, f"{what}: by_place", by_place, (*raw["places"], "default"))):
                continue
            written = {f"{what}: {place}": pieces for place, pieces in by_place.items()}
        for tag, pieces in written.items():
            if _mapping(say, tag, pieces, _names(Prevention)):
                if _hashable(_pieces(pieces)):
                    _check_pieces(ds, _pieces(pieces), lambda problem: say(f"{tag}: {problem}"))
                else:
                    say(f"{tag}: has a mapping or a list of lists in it")


def _check_counts(raw, say) -> None:
    """The numbers of partners by word, one table for each place: the numbers of the people who are "you" there."""
    counts = raw["counts"]
    if not _mapping(say, "counts", counts, tuple(raw["places"]), tuple(raw["places"])):
        return
    words = tuple(dict.fromkeys(word for table in counts.values() if isinstance(table, dict) for word in table))
    for place, table in counts.items():
        if _mapping(say, f"counts: {place}", table, None, words):
            for word, n in table.items():
                if not (_number(n) and n >= 0):
                    say(f"counts: {place}: {word}: {n!r} is not a number from 0 up")
    kinds = Counter((place.get("system"), place.get("side")) for place in raw["places"].values() if isinstance(place, dict))
    for kind, n in kinds.items():
        if n > 1:
            say(f"counts: {n} places are for {kind[1]} of the {kind[0]} system, so whose numbers they have is not settled")


# from the file to `Scenario`

def _count(raw, x, system, side, me, say):
    """A person's number of partners as the file states it: a number as it is, and a word of `counts` as the number of the place whose
    "you" they would be, by system and side: a woman's male partner has the men's. A word that is not there stays, with a message."""
    if not isinstance(x, str):
        return x
    place = next((name for name, p in raw["places"].items() if (p["system"], p["side"]) == (system, side)), None)
    if place is None:
        say(f"{me}: {x!r} cannot be read from `counts`, which has no {side} of the {system} system")
    elif x not in raw["counts"][place]:
        say(f"{me}: {x!r} is neither a number nor a word of `counts`: {', '.join(map(str, raw['counts'][place]))}")
    else:
        return raw["counts"][place][x]
    return x


def _filled(label, place, people, what, say) -> str:
    """A scenario's label in one place, its own or the `default` where it is written `by_place`: `{a.partners outside partner}` becomes person a's
    number there with its noun, "one outside partner", "three outside partners", "1.5 partners"."""
    if isinstance(label, dict) and isinstance(label.get("by_place"), dict):
        by_place = label["by_place"]
        if place not in by_place and "default" not in by_place:
            say(f"{what}: label says nothing for {place} and has no default")
        label = by_place.get(place, by_place.get("default"))
    if not isinstance(label, str):
        return label                            # refused already
    by_name = {p.name: p for p in people}

    def words(found) -> str:
        who, field, noun = found.groups()
        n = getattr(by_name[who], field) if who in by_name else None
        if not _number(n):
            say(f"{what}: label: {found[0]} has no number (" + (f"{field} of {who} is {n!r})" if who in by_name else f"nobody is named {who!r})"))
            return found[0]
        return f"{IN_WORDS.get(n, f'{n:g}')} {noun}{'' if n == 1 else 's'}"

    out = FILLED.sub(words, label)
    if set("{}") & set(FILLED.sub("", label)):
        say(f"{what}: label: {label!r} has a brace that is not {{person.partners noun}} or {{person.partners_before noun}}")
    return out


def _pieces(stated) -> Prevention:
    return Prevention(**{key: tuple(x) if isinstance(x, list) else x for key, x in stated.items()})


def _routine(raw, name, place, say):
    """What a person's `routine` in the file stands for in a place: the place's own, or `Prevention` for a name under
    `routines:`; any other name as it is, a strategy or a network behaviour (`check` knows)."""
    if name == "place":
        name = raw["places"][place]["routine"]
    if not _in(name, raw["routines"]):
        return name
    stated = raw["routines"][name]
    if "by_place" in stated:
        stated = stated["by_place"].get(place, stated["by_place"].get("default"))
        if stated is None:
            say(f"routine {name}: says nothing for {place}, where it is used, and has no default")
            return name
    return _pieces(stated)


def _expand(ds, raw, name, place, spec, say) -> Scenario:
    """The scenario `name` as described by `spec` (well formed), in one place: `place` read as the place's own value, a word for a number
    of partners as the number of that person's own kind, and the label filled in."""
    here, group = raw["places"][place], spec.get("group", {})
    or_place = lambda x, own: own if x == "place" else x
    partnerships = tuple(Partnership(*ps["between"], **{key: or_place(x, here["couple_encounters"]) if key == "encounters" else x
                                                        for key, x in ps.items() if key != "between"}) for ps in spec.get("partnerships", []))
    # everyone is on the side the person they were reached through has partners from, walking out from you
    sides, frontier = {"you": here["side"]}, ["you"]
    for at in frontier:
        for ps in partnerships:
            if at in (ps.a, ps.b) and (other := ps.b if at == ps.a else ps.a) not in sides:
                sides[other] = ds.config["network"]["systems"][here["system"]]["sides"][sides[at]]["partner_side"]
                frontier.append(other)

    def person(who, stated) -> Person:
        said = {"side": sides.get(who), "routine": "place", **stated}
        said["routine"] = _routine(raw, said["routine"], place, say)
        said["who"] = tuple(sorted((said.get("who") or {}).items()))
        said["status"] = Status(**(said.get("status") or {}))
        for key in COUNTED:
            said[key] = _count(raw, said.get(key), here["system"], said["side"], f"scenario {name}@{place}: person {who}: {key}", say)
        if who == "you":
            said["ongoing"] = or_place(said.get("ongoing", 0.0), here.get("dating_ongoing", 0.0))
        elif group.get("tested_on_joining"):
            said["status"] = replace(said["status"], tested_days_ago=0)
        n = said["partners"]
        if group.get("closed") and (said.get("cls") is not None if n is None else _number(n) and n > 0):    # `check` sees any other value
            # who had outside partners had them until they joined; for who has none anyway, no past is stated by this
            if said.get("partners_before") is None:
                said["partners_before"] = n
            said["partners"] = 0
        return Person(who, **said)

    reference = spec.get("reference", None if name == raw["reference"] else raw["reference"])
    people = (person("you", spec["you"]), *(person(n, p) for n, p in spec.get("people", {}).items()))
    return Scenario(f"{name}@{place}", _filled(spec["label"], place, people, f"scenario {name}@{place}", say), here["system"], people, partnerships, tell=notification(group.get("tell")), family=spec["family"],
                    measure=spec["measure"], reference=reference and f"{reference}@{place}")


def _merged(base, edit) -> dict:
    """`base` with what `edit` states in place of its own, mapping by mapping; null takes a key out. A mapping stated where the
    base has a plain value replaces it, for `check` to refuse."""
    out = dict(base) if isinstance(base, dict) else {}
    for key, x in edit.items():
        if x is None:
            out.pop(key, None)
        else:
            out[key] = _merged(out.get(key), x) if isinstance(x, dict) else x
    return out


def _edited(spec, edit) -> dict:
    """A scenario's `spec` with a level's changes: a person set to null leaves with their partnerships; a partnership is
    matched by the two people it is between, and added where the base has none between them."""
    out = _merged(spec, {key: edit[key] for key in ("you", "people", "group") if key in edit})
    gone = {name for name, p in edit.get("people", {}).items() if p is None}
    pairs = {frozenset(ps["between"]): ps for ps in spec.get("partnerships", []) if not gone & set(ps["between"])}
    for ps in edit.get("partnerships", []):
        pair = frozenset(ps["between"])
        pairs[pair] = _merged(pairs.get(pair), ps)
    return {**out, "partnerships": list(pairs.values())}


def _input(ds, raw, entry, scenarios, sound, say) -> Input | None:
    """One entry of `screening:`; None where it, or its base scenario, cannot be read. `sound`: the names
    of the scenarios that could be read."""
    from .run import wrong_settings             # which itself imports this module, as `sim` does
    from .sim import wrong_options
    what = f"input {entry.get('input') if isinstance(entry, dict) else repr(entry)}"
    if not _mapping(say, what, entry, ("input", "base", "measure", "places", "levels"), ("input", "base", "measure", "levels")):
        return None
    base, levels = entry["base"], entry["levels"]
    if not _mapping(say, f"{what}: levels", levels):
        return None
    fine = ["places" not in entry or _places(say, what, entry["places"], raw["places"])]
    if not isinstance(entry["input"], str):
        say(f"{what}: its name is not text")
    if len(levels) < 2:
        say(f"{what}: has fewer than two levels")
    for name, level in levels.items():
        tag = f"{what}: level {name}"
        fine.append(_mapping(say, tag, level, LEVEL))
        if fine[-1]:
            if not set(level) - {"places"}:
                say(f"{tag}: changes nothing (it needs one of {list(LEVEL[1:])})")
            options, sim = level.get("options", {}), level.get("sim", {})
            if _mapping(say, f"{tag}: options", options, OPTIONS):
                for problem in wrong_settings(**options):
                    say(f"{tag}: options: {problem}")
            else:
                fine.append(False)
            if _mapping(say, f"{tag}: sim", sim, SIM):
                for problem in wrong_options(**sim):
                    say(f"{tag}: sim: {problem}")
            else:
                fine.append(False)
            fine += ["places" not in level or _places(say, tag, level["places"], raw["places"]), _well_formed(say, tag, level, edit=True)]
    if not _in(base, raw["scenarios"]):
        say(f"{what}: base {base!r} is not a scenario")
    if base == raw["reference"]:
        say(f"{what}: base {base!r} is the file's reference, which has none itself")
    if not all(fine) or not _in(base, sound):
        return None

    spec = raw["scenarios"][base]
    places = entry.get("places", spec["places"])
    beyond = [f"{what}: place {p} is not one of its base scenario's, {spec['places']}" for p in places if p not in spec["places"]]
    beyond += [f"{what}: level {name}: place {p} is not one of its input's, {places}"
               for name, level in levels.items() for p in level.get("places", []) if p not in places]
    if beyond:
        for problem in beyond:
            say(problem)
        return None
    for system in dict.fromkeys(raw["places"][place]["system"] for place in places):
        if entry["measure"] not in output_keys(ds, system):
            say(f"{what}: measure {entry['measure']!r} is not an output of the {system} system")
    out = []
    for name, level in levels.items():
        tag = f"{what}: level {name}"
        for person in [n for n, p in level.get("people", {}).items() if p is None and n not in spec.get("people", {})]:
            say(f"{tag}: takes out {person}, whom {base} does not have")
        changed, expanded = _edited(spec, level), []
        if not _well_formed(say, tag, changed):
            continue
        for place in level.get("places", places):
            written = scenarios[f"{base}@{place}"]
            sc = replace(_expand(ds, raw, base, place, changed, say), name=f"{entry['input']}={name}@{place}")
            if replace(sc, name=written.name) == written:
                sc = written                    # the scenario's own value: the base itself, which a run has evaluated
            else:
                for message in check(ds, sc):
                    say(f"{what}: {message}")
            if level.get("options", {}).get("lasting") == "steady" and any(_known_of(p) for p in sc.people):
                say(f"{tag}: options: lasting='steady' has no figure for an infection that a partner is known to have ({place})")
            expanded.append((place, sc))
        out.append(Level(name, tuple(expanded), *(tuple(level.get(part, {}).items()) for part in ("options", "sim"))))
    # on the input's own measure, which `check` does not see
    problems = [_counts_another(ds, sc, entry["measure"]) for level in out for _, sc in level.scenarios]
    for problem in dict.fromkeys(x for x in problems if x):
        say(f"{what}: {problem}")
    return Input(entry["input"], entry["measure"], tuple((place, scenarios[f"{base}@{place}"]) for place in places), tuple(out))
