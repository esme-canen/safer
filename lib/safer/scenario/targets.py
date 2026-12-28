"""Scenario model, the studies of couples: the file of their figures, and what the model gives for each.

`load_targets(ds, path)` reads the file (safer-dataset/data/couple_targets.yaml unless a path is given) into `Target`s, one for each comparison that has a figure, or raises with
everything that is wrong with it. `model_value(run, target)` gives the model's figure for one, `target_inputs` the dataset rows it rests on.
The rules are those of docs/scenario_tests.md: a file is committed before any of its values is computed (rule 1), and nothing here can check that.

The file, as far as it is read. Every other key it may have is text for people, listed in `TEXT`; a key that is in neither place is an error.

    candidates:                         a list, one entry a study
    - id, study
      not_read | listed | comparisons   exactly one: a reason, a reason, or the comparisons
      visits:                           for kinds C and D
        test_days: [0, 91, 182]         counted from the study's first day; 0 is an entry test
        treats: found                   `readout.Visits`, as are the next two
        leave: false
        partner_tested: true
        <person>: {sampled: [...], model_sites: [...]}      the sites the study tested, by the model's names. "any" for blood
      start: {you: just_treated}        for kinds C and D: `readout.Visits.start`
      situations:
        <name>:
          system, couple_began          "new" or "established" (rule 15)
          encounters_a_year, condoms_in_couple, together_years      fields: {value, from, how}. Condoms may have `as_reported` (rule 19)
          tell                          how the two notify each other of a diagnosis: {before, during, from, how}, a setting each, or `during: {later_diagnoses: a setting}`
          people:                       two, by any names
            <person>: {kind, side, partners, partners_before, testing_interval_days, condoms_outside, vaccines, prep, doxypep, status}
          other_person: {partners}      the partners of whoever is not "you", where both take turns at being you
          repeats:                      rule 18: {encounters_a_year: [half, double], partners: {<person>: [half, five]}}, and tell and testing_interval_days, below
      comparisons:
      - id, kind, quantity, infections, role, rule, reason, situation
        you: [{person, weight, situation}]      who "you" are, and the weights of rule 10
        groups:                         the two groups of C, D, E and F: `group` over, or less, `against`
          group: {name, share_of_partners_treated, set: {<you | other | a person>: {partners: field}, couple: {together_years: field}}}
        index_infection                 what "you" were treated for, where that is not everything counted
        read: {sites: {<person>: [...]}, years}         the tested sites (B to E), the follow-up in years (A and F)
        observed: {value, low, high}    and from_odds_ratio: [value, low, high] with b, where they were converted (rule 22): checked against each other
        repeats: {partners_of_the_group: [half, five]}      and share_of_partners_treated, below
        blocked                         why no value can be computed
        role_provisional: true          until the list of inputs has settled the role (rule 8). No value is computed before that

A setting of `tell` is a name, `none`, `poor`, `usual` or `perfect`, or numbers: {setting: usual, told: 0.9, care: 0.7}. What isn't stated (`told`, `care`, `treated_at_once`) is the
setting's. `before` holds from the day the couple met until the study's first day. `during` holds from then on, for diagnoses by symptoms or a routine test and for what the
study's visits find; it is needed for kinds C and D and not read for B and E, whose people are tested once. With `later_diagnoses` nobody is notified of what is found on the first day.
Someone who was just treated needs that form (or none), because what came of notifying the partner is the share of partners treated. The two are always main partners. Nobody has a
routine test for trichomoniasis: `testing_interval_days` is for the other infections (the owner's decision).

Keys that may be left out, and what is done without being asked:

    batch: 2                        of a candidate, or of one of its comparisons, which then counts: the batch it was committed in (rules 1 and 5). 1 if not given
    share_tested: 0.8               in `visits`: the share of visits at which the tests were made (of both people, or of neither). A visit without tests finds
                                    nothing and treats nobody. For a study that counts such a visit as no infection. 1 if not given
    you: [{person, weight, index_infection: [...]}]     who "you" are and what you were treated for, where a study pools people first found with different
                                    infections: an entry for each such group of people, its weight their number. The same person may be there
                                    several times. In place of the comparison's index_infection. Each group's figure is the weighted mean of its entries
    after_positive: negative        in `visits`: a positive test after a positive one counts only if there was a negative test in between, even where the study
                                    treated (`readout.Visits`). For a paper that leaves out the interval after a positive visit. "treated" if not given
    uncounted_days: [7]             in `visits`: the first of the test_days, whose findings the study did not count (a test of cure). Positives are treated, or leave, as
                                    at the others (`readout.Visits`)
    observed_beside: [{name, value, low, high}]     other figures of the study for the same quantity, which the model's value is held against too. `result` and `report`
                                    say whether it agrees with them, beside the comparison, and never count it
    set_since_first_day: true       of a comparison of kind D that starts from a treatment: what the groups set holds from the study's first day on. Until then both groups
                                    have the situation's own numbers, so the same past. For groups that differ in what happened during the study. false if not
                                    given: a group's numbers hold from the day the couple met
    count_index_only: true          of a comparison of kind D that starts from a treatment: only the infections you were treated for are counted, for each entry of
                                    `you` its own, where the paper counts the return of the first infection only. Everyone's together have to be `infections`. false if
                                    not given: any of `infections` counts, whoever had which
    repeats: {share_of_partners_treated: [x, y]}    of a comparison with a share of partners treated: other shares, for `group` and for `against`, that are run beside
                                    it as the run "treated_other". They have to differ from the main ones
    apart: {<name>: reason}         `report` counts the tests once more without the comparisons that have this name, and once without any that have one. The names:
                                    `certain`, the outcome doesn't depend on the model's figures; `whose_report`, it is an inference whom the study's figure is about;
                                    `seen`, something close to the model's value had been seen before the entry was final.
                                    The reason is in words. It changes nothing in the role or the count of all tests
    readings: {<name>: share}       in `condoms_in_couple`: other readings of what the paper says about condoms, as shares of acts after rule 19's 0.85.
                                    Each that differs from `value` is run beside it, as the run "condoms_<name>"
    by_infection: {gonorrhea: {before, during, from, how}}      in `tell`: another setting for this infection. The infections of one comparison have to have the same
    repeats: {tell: [poor, perfect]}            of a situation: named settings that are run beside the one in force, as the runs "notification_<name>". Each takes the place of `before`, and of
                                    `during` where that is not none, `later_diagnoses` staying as it is
    repeats: {testing_interval_days: {<person>: [null, 365]}}       of a situation: other intervals, as the runs "testing_none" and "testing_365". Everyone who has the interval in their
                                    list gets it in that run. As for `tell`, what is the main value already is not run again
    partners_before                 needs no `repeats`. Every one that is `from: filled` is run again at the low and at the high number of `BEFORE_REPEATS`, all
                                    such people changed together: the runs "before_low" and "before_high"

A repeat (rules 18 and 19, the condom readings, `partners_before`, the shares of partners treated, notification, routine tests) never counts. If the model agrees with the study in the main run and not
in one of them, or the other way round, the comparison is marked "depends on an assumed value". The run "condoms_as_reported" is only shown (rule 19).

`result(run, target)` says whether the model agrees with the study (`agreement`, rules 24 to 28), and `report(results)` counts the results as rule 30 asks.
"""

from __future__ import annotations

from collections import Counter, namedtuple
from dataclasses import dataclass, replace

import numpy as np
import pandas as pd
import yaml

from ..model import CURABLE, HPV_TYPES
from ..network import NetOptions, Network
from . import readout
from .describe import SETTINGS, Notification, Partnership, Person, Prevention, Scenario, Status, _Loader, _number, check

ROLES = ("test", "consistency check", "listed")
QUANTITIES = {"A": ("rate", "share"), "B": ("concordance",), "C": ("difference",), "D": ("ratio",), "E": ("ratio",), "F": ("ratio",)}
FROM = ("paper", "derived", "filled", "group", "unruled")
TELL_FROM = ("paper", "derived", "usual row", "not applicable")         # of `tell`: "usual row", no better source for these people than the values of docs/scenario_model.md
TELL = {"none": False, **{name: Notification(name) for name in SETTINGS}, "perfect": True}         # a setting by name, as `Scenario.tell`
TELL_NUMBERS = ("told", "care", "treated_at_once")
PERSON = ("partners", "partners_before", "testing_interval_days", "condoms_outside", "vaccines", "prep", "doxypep", "status")
COUPLE = ("encounters_a_year", "condoms_in_couple", "together_years")
KINDS = {"woman": ("het", "women"), "man": ("het", "men"), "msm": ("msm", "men"), "wsw": ("wsw", "women")}
# what a field marked `filled` may be: the table under rule 15
BEFORE = {"woman": 1, "man": 1.5, "msm": 5, "wsw": 1}
BEFORE_REPEATS = {"woman": (0, 5), "man": (0, 5), "msm": (2, 15), "wsw": (0, 5)}       # the low and the high number of the scenario file's `counts`
FILLED = {"encounters_a_year": ("established", "main", "ongoing"), "condoms_in_couple": (0, "realistic"), "together_years": (2,), "partners": (0, 1, 2),
          "condoms_outside": ("realistic",), "vaccines": ([],)}
READ = {
    "file": ("candidates",),
    "candidate": ("id", "study", "not_read", "listed", "comparisons", "visits", "start", "situations", "batch"),
    "visits": ("test_days", "treats", "leave", "partner_tested", "share_tested", "after_positive", "uncounted_days"),
    "tested": ("model_sites",),
    "start": ("you",),
    "situation": ("system", "couple_began", *COUPLE, "tell", "people", "other_person", "repeats"),
    "tell": ("before", "during", "from", "how", "by_infection"),
    "person": ("kind", "side", *PERSON),
    "field": ("value", "from", "how", "as_reported", "readings"),
    "comparison": ("id", "kind", "quantity", "infections", "you", "role", "rule", "reason", "situation", "groups", "index_infection", "read", "observed", "repeats", "blocked", "role_provisional", "batch",
                   "count_index_only", "apart", "observed_beside", "set_since_first_day"),
    "group": ("name", "share_of_partners_treated", "set"),
    "read": ("sites", "years"),
    "observed": ("value", "low", "high", "from_odds_ratio", "b"),
}
TEXT = {
    "file": ("status", "legend", "loader", "fill_in", "pools", "open_readings", "untested_kinds"),
    "candidate": ("doi", "pmid", "table", "document_role", "copy", "design", "conditions", "conditions_note", "open", "quotes", "quotes_from", "shown_beside", "listed_beside",
                  "kind", "infections", "counted", "role", "companion", "figures"),
    "visits": ("tests", "test_days_how", "method", "treated", "positives", "counting", "not_counted"),
    "tested": ("sampled",),
    "start": ("how", "partner", "partner_treated", "partner_not_treated"),
    "situation": ("note",),
    "person": (),
    "field": ("open", "treated_as"),
    "tell": (),
    "comparison": ("counted_person", "open", "shown_beside", "split", "note", "readings_treated", "agreement", "counts_rebuilt", "shares_how", "group_note", "treated_how"),
    "group": (),
    "read": ("what", "day"),
    "observed": ("interval", "interval_note", "unit", "counts", "arithmetic", "bounds"),
}
APART = {"certain": "the outcome is certain, whatever the model's figures", "whose_report": "it is an inference whom the study's figure is about",
         "seen": "something close to the model's value was seen before the entry was final"}      # `report`
PLACES = {"MSM": ("msm", "men"), "women with male partners": ("het", "women"), "men with female partners": ("het", "men"), "WSW": ("wsw", "women")}
UNSCREENED = ("trichomoniasis",)         # nobody in a study's couple has a routine test for it (the owner's decision, 28 December 2026)
REPEATS = ("encounters_low", "encounters_high", "partners_low", "partners_high")      # rule 18: the first and the second of the two values given

# one part of a group's weighted mean: its weight, who of the couple is "you", the couple, what "you" had been treated for (kinds C and D, else empty), and
# the couple as it was until the study's first day, if that was different. `scenario.tell` says how the two notify each other from the first day on
Case = namedtuple("Case", "weight you scenario index before", defaults=(None,))


@dataclass(frozen=True)
class Target:
    """One comparison of the file."""
    id: str
    study: str                      # the id of its candidate
    kind: str                       # "A" to "F"
    quantity: str
    infections: tuple
    role: str
    reason: str
    provisional: bool
    value: float | None             # the observed figure with its interval, in `quantity`: shares, not percentages; rates per 100 couple-years
    low: float | None
    high: float | None
    # ((name of the run, ((name of the group, share of partners treated or None, (Case, ...)), ...)), ...): "main", which counts, then the repeats:
    # rule 18's, those of `partners_before`, rule 19's, the condom readings, notification and routine tests. One group in A and B; in the others `group`, then `against`
    runs: tuple
    sites: tuple = ()               # ((person, (site, ...)), ...)
    years: float | None = None      # A and F: the follow-up. B and E: from the day the couple met to the test
    visits: readout.Visits | None = None
    blocked: str | None = None      # why it has no `runs`
    batch: int = 1                  # the batch it was committed in
    index_only: bool = False        # only what "you" were treated for is counted, for each `Case` its own
    apart: tuple = ()               # the names in `APART` under which `report` counts once more without it
    beside: tuple = ()              # ((name, value, low, high), ...): other figures in the same quantity, never counted

    @property
    def variants(self) -> tuple:
        return tuple(name for name, _ in self.runs)

    def groups(self, variant="main") -> tuple:
        if variant not in self.variants:
            raise ValueError(f"target {self.id}: " + (f"cannot be computed: {self.blocked}" if self.blocked else f"no run {variant!r}, only {list(self.variants)}"))
        return dict(self.runs)[variant]


# ------------------------------------------------------------------------------------------------------------------
# The model's figure
# ------------------------------------------------------------------------------------------------------------------

def model_value(run, target: Target, variant: str = "main") -> dict:
    """The model's figure for a comparison, each (D,): `value`, in the target's quantity, and `group` and `against`, what it was made from (rule 12
    shows them). A share or a rate has `group` only. In `run`'s calculation: `readout.both` gives the two."""
    groups = target.groups(variant)
    if target.provisional:
        raise ValueError(f"target {target.id}: its role is provisional, and no value is computed before the role is settled (rule 8)")
    got = [readout.mixture([_figure(run, target, case, share) for case in cases], [case.weight for case in cases]) for _, share, cases in groups]
    if len(got) == 1:
        return dict(value=got[0], group=got[0])
    return dict(value=got[0] - got[1] if target.quantity == "difference" else readout.ratio(*got), group=got[0], against=got[1])


def _figure(run, target, case, share) -> np.ndarray:
    """What the kind of study reads out of one situation, (D,)."""
    sc = case.scenario
    if target.kind == "A":
        return readout.known_partner(run, sc, target.years)["rate" if target.quantity == "rate" else "chance"]
    if target.kind == "F":
        return readout.hpv(run, sc, target.years)["chance"]
    sites = _as_you(target, case.you)
    if target.kind == "B":
        return readout.concordance(run, sc, target.infections[0], sites, target.years, UNSCREENED)["chance"]
    if target.kind == "E":
        return readout.infected(run, sc, target.infections, sites, target.years, UNSCREENED)["chance"]
    got = readout.follow_up(run, sc, case.index if target.index_only else target.infections, sites, target.visits, share, case.index or None, before=case.before, unscreened=UNSCREENED)
    return got["ever" if target.kind == "C" else "counted"]


def _as_you(target, who) -> dict:
    """The tested sites as the read-outs take them, with this person as you."""
    return {"you" if name == who else "partner": list(sites) for name, sites in target.sites}


def target_inputs(run, target: Target) -> pd.DataFrame:
    """`readout.inputs` for every situation of the comparison that counts, put together: a row for each row of the dataset. It computes no value of the model
    that anyone sees, so it works for a provisional role, which is what it is for (rule 8)."""
    tables = [readout.inputs(run, sc, target.infections if target.kind != "F" else [k for k in HPV_TYPES if k in _pathogens(run.network.ds, sc.system)])
              for sc in dict.fromkeys(x for _, _, cases in target.groups() for case in cases for x in (case.scenario, case.before) if x is not None)]
    out = pd.concat(tables)
    fixed = {name: "first" for name in ("label", "param_id", "quality", "basis", "sources")}
    return out.groupby("row", as_index=False).agg({**fixed, "infections": lambda x: tuple(dict.fromkeys(k for ks in x for k in ks)), "couple": "any", "population": "any"})


# ------------------------------------------------------------------------------------------------------------------
# Whether it agrees with the study (rules 18, 19 and 24 to 30)
# ------------------------------------------------------------------------------------------------------------------

def risk_ratio(odds_ratio: float, b: float) -> float:
    """An odds ratio as a ratio of risks, `b` the share infected in the group it is taken against (rule 22)."""
    return odds_ratio / (1 - b + b * odds_ratio)


def spread(x) -> tuple:
    """The 5th, 50th and 95th percentile of the draws, straight lines between them as `np.quantile` has it. That gives nan beside an infinite draw, and a
    draw with risk in the first group only is larger than any number (rule 28): so is anything between it and the draw below."""
    x, out = np.sort(np.asarray(x, dtype=float)), []
    if not len(x) or np.isnan(x).any():
        raise ValueError("spread: no draws, or an undefined one among them")
    for q in (0.05, 0.5, 0.95):
        at = q * (len(x) - 1)
        i, past = int(at + 1e-9), at - int(at + 1e-9)
        out.append(x[i] if past < 1e-9 else np.inf if np.isinf(x[i + 1]) else x[i] + (x[i + 1] - x[i]) * past)
    return tuple(map(float, out))


def agreement(quantity: str, value: float, low: float, high: float, median: float) -> tuple:
    """(whether the model's `median` agrees with the study's `value`, with its interval `low` to `high`; the direction of a miss, "too high" or "too low",
    or None; and what more there is to say of the miss, or ""). In this order:

        a ratio of the model that is larger than any number never agrees (rule 28), nor one on the other side of 1 from the study's, or 1 itself (rule 24)
        where no factor can be taken, because the study's figure is 0 or less, or a share of everyone, the median has to lie in the study's interval,
        its ends included (rule 26)
        otherwise within a factor of two, ends included (rule 24), a share x first turned into -log(1 - x) (rule 25). A rate, a difference and a
        ratio are compared as they are"""
    if not all(np.isfinite(x) for x in (value, low, high)) or np.isnan(median):
        raise ValueError(f"agreement: {value!r} ({low!r} to {high!r}) against {median!r}: a figure is missing")
    if quantity == "ratio" and value == 1:
        raise ValueError("agreement: an observed ratio of exactly 1 is on neither side of 1, and rule 24 does not say what agrees with it")
    direction = "too high" if median > value else "too low"
    if quantity == "ratio" and np.isinf(median):
        return False, direction, "too large: no risk in the comparison group"
    if quantity == "ratio" and abs(median - 1) < 1e-9:
        return False, direction, "nothing in the model differs between the two groups"
    if quantity == "ratio" and (median > 1) != (value > 1):
        return False, direction, "on the other side of 1"
    share = quantity in ("concordance", "share")
    if value <= 0 or share and value >= 1:
        agrees = low <= median <= high
    else:
        size = (lambda x: np.inf if x >= 1 else -np.log1p(-x)) if share else lambda x: x
        agrees = 0.5 * (1 - 1e-12) <= size(median) / size(value) <= 2 * (1 + 1e-12)
    return (True, None, "") if agrees else (False, direction, "")


def result(run, target: Target) -> dict:
    """What the model gives for a comparison and whether that agrees with the study. `run` is a network calculation, the one that counts (rule 29). ValueError for a comparison
    that is blocked or whose role is provisional, as in `model_value`.

        id, study, kind, quantity, infections, role, batch, apart, observed (value, low, high)     as the file has them
        place       the population that "you" belong to; where the sexes are taken together, both
        network     the reading of the main run, which counts
        simple      the same in the simple calculation, shown beside it
        repeats     {the name of a run: its reading, in the network calculation}: shown, never counted (rules 18 and 19)
        changed_by  the repeats in which the model agrees and in the main run not, or the other way round. Condom use as reported is not among them:
                    rule 19 shows it and says no more
        depends     whether there are any: "depends on an assumed value" (rule 18)
        beside      {the name of another figure of the study: {"observed", "agrees", "miss", "why", "overlap"}}, the main run held against it: shown, never counted

    A reading is a dict:

        median, low, high       of the draws, the 5th and the 95th percentile (`spread`); nan if not computed
        group, against          the same three for each of the two groups, or for the one: the levels of rule 12
        left_out                the share of draws with no risk in either group, in which there is no ratio
        computed                False if that is more than one in ten: "not computed", which does not count as agreement (rule 28)
        agrees, miss, why       `agreement`; None if the study has no figure (a listed comparison)
        overlap                 whether the two intervals, 90% and the study's 95%, have a value in common, an end included (rule 27). It changes nothing in `agrees`"""
    values = readout.both(run, lambda r: model_value(r, target))
    repeats = {name: _reading(target, model_value(run, target, name)) for name in target.variants if name != "main"}
    network = _reading(target, values["network"])
    changed = tuple(name for name, x in repeats.items() if name != "condoms_as_reported" and x["agrees"] != network["agrees"])
    beside = {name: dict(observed=tuple(figure), **_against(target.quantity, figure, network)) for name, *figure in target.beside}
    return dict(id=target.id, study=target.study, kind=target.kind, quantity=target.quantity, infections=target.infections, role=target.role, batch=target.batch, apart=target.apart,
                place=_place(target), observed=(target.value, target.low, target.high), network=network, simple=_reading(target, values["simple"]),
                repeats=repeats, changed_by=changed, depends=bool(changed), beside=beside)


def _place(target) -> str:
    yous = {(case.scenario.system, case.scenario.people[0].side) for _, _, cases in target.groups() for case in cases}
    return " and ".join(name for name, place in PLACES.items() if place in yous)


def _reading(target, value) -> dict:
    """`result`'s dict for one run, from what `model_value` gives."""
    levels = {name: x for name, x in value.items() if name != "value"}
    if any(np.isnan(x).any() for x in levels.values()):
        raise ValueError(f"target {target.id}: the model has no figure in some draws, and rule 28 is about ratios without any risk only")
    defined = ~np.isnan(value["value"])                         # only a ratio of 0 to 0 is nan
    out = dict({name: spread(x) for name, x in levels.items()}, left_out=float(1 - defined.mean()), computed=bool(10 * np.sum(~defined) <= len(defined)))
    low, median, high = spread(value["value"][defined]) if out["computed"] else (np.nan,) * 3
    out.update(median=median, low=low, high=high)
    return dict(out, **_against(target.quantity, (target.value, target.low, target.high), out))


def _against(quantity, observed, reading) -> dict:
    """Whether the model's median, and its interval, agree and overlap with a figure of the study (value, low, high)."""
    value, low, high = observed
    if not reading["computed"]:
        return dict(agrees=False, miss=None, why="not computed", overlap=False)
    if value is None:
        return dict(agrees=None, miss=None, why="", overlap=None)
    agrees, miss, why = agreement(quantity, value, low, high, reading["median"])
    return dict(agrees=agrees, miss=miss, why=why, overlap=bool(reading["low"] <= high and low <= reading["high"]))


def report(results) -> dict:
    """The results put together as rule 30 asks, in tables:

        tests, checks, listed    a row for each comparison of that role: the study's figure, the model's, the simple calculation's beside it, and what `result` says
        beside                   a row for each other figure of a study that its comparison is held against (`observed_beside`), of any role
        counts                   the tests counted: all of them; by kind of study, A to F, "untested" where there is none; by place; by batch; and all of them once more
                                 without those the file sets apart (`apart`), under each name and under any. `comparisons` and the `studies` they come from,
                                 `agree`, `overlap`, the misses `too_high` and `too_low`, `not_computed`, and how many `depend` on an assumed value

    Consistency checks, listed comparisons and the figures beside are in no count."""
    results = list(results)
    twice = [x for x, n in Counter(r["id"] for r in results).items() if n > 1]
    if twice:
        raise ValueError(f"report: {twice} are there more than once")
    tests = [r for r in results if r["role"] == "test"]

    def count(by, which, some):
        got = [r["network"] for r in some]
        return dict(by=by, which=which, status="" if some else "untested", comparisons=len(some), studies=len({r["study"] for r in some}), agree=sum(x["agrees"] for x in got),
                    overlap=sum(x["overlap"] for x in got), too_high=sum(x["miss"] == "too high" for x in got), too_low=sum(x["miss"] == "too low" for x in got),
                    not_computed=sum(not x["computed"] for x in got), depend=sum(r["depends"] for r in some))

    counts = [count("all", "all tests", tests)] + [count("kind", kind, [r for r in tests if r["kind"] == kind]) for kind in QUANTITIES]
    for by in ("place", "batch"):
        counts += [count(by, which, [r for r in tests if r[by] == which]) for which in sorted({r[by] for r in tests})]
    for name, words in APART.items():
        if any(name in r["apart"] for r in tests):
            counts.append(count("without", words, [r for r in tests if name not in r["apart"]]))
    if any(r["apart"] for r in tests):
        counts.append(count("without", "any of these", [r for r in tests if not r["apart"]]))

    def row(r):
        shown = {name: r[name] for name in ("id", "study", "kind", "place", "batch", "infections", "quantity", "apart")}
        observed = dict(zip(("observed", "observed_low", "observed_high"), r["observed"]))
        model = {name: r["network"][name] for name in ("median", "low", "high", "agrees", "miss", "why", "overlap", "left_out")}
        return dict(shown, **observed, **model, simple=r["simple"]["median"], simple_agrees=r["simple"]["agrees"], depends=r["depends"], changed_by=r["changed_by"])

    columns = list(row(results[0])) if results else []
    table = lambda role: pd.DataFrame([row(r) for r in results if r["role"] == role], columns=columns)
    others = [dict(id=r["id"], role=r["role"], beside=name, **dict(zip(("observed", "observed_low", "observed_high"), x["observed"])), **{y: r["network"][y] for y in ("median", "low", "high")},
                   **{y: x[y] for y in ("agrees", "miss", "why", "overlap")}) for r in results for name, x in r["beside"].items()]
    return dict(tests=table("test"), checks=table("consistency check"), listed=table("listed"), beside=pd.DataFrame(others), counts=pd.DataFrame(counts))


# ------------------------------------------------------------------------------------------------------------------
# The file
# ------------------------------------------------------------------------------------------------------------------

_pathogens = lambda ds, system: ds.config["network"]["systems"][system]["pathogens"]


def load_targets(ds, path=None) -> list[Target]:
    """Every comparison of the file, listed ones and blocked ones too. ValueError with everything that is wrong."""
    path = ds.root / "data" / "couple_targets.yaml" if path is None else path
    with open(path) as f:
        raw = yaml.load(f, _Loader)
    targets, errors = _read(ds, raw)
    if errors:
        raise ValueError("couple targets: validation failed:\n  " + "\n  ".join(errors))
    return targets


class _Wrong(Exception):
    """A message about one part of the file, which can then not be read further."""


def _read(ds, raw) -> tuple:
    errors, targets = [], []
    try:
        _keys(raw, "file", "the file")
        if not isinstance(raw.get("candidates"), list):
            raise _Wrong("the file: candidates is not a list")
    except _Wrong as wrong:
        return [], [str(wrong)]
    network = Network(ds, NetOptions(n_draws=1))              # for the sites an infection has in a person; nothing is solved
    for n, entry in enumerate(raw["candidates"], 1):
        me = f"candidate {entry.get('id', n) if isinstance(entry, dict) else n}"
        try:
            _keys(entry, "candidate", me, need=("id", "study"), also=lambda key: key.startswith("quotes_"))
            which = [x for x in ("not_read", "listed", "comparisons") if x in entry]
            if len(which) != 1:
                raise _Wrong(f"{me}: has {which or 'none'} of not_read, listed and comparisons, and needs exactly one")
            if which != ["comparisons"]:
                if not isinstance(entry[which[0]], str):
                    raise _Wrong(f"{me}: {which[0]} is the reason, in words")
                continue
            if not (isinstance(entry["comparisons"], list) and entry["comparisons"]):
                raise _Wrong(f"{me}: comparisons is not a list")
            situations = _mapping(entry.get("situations"), f"{me}: situations")
        except _Wrong as wrong:
            errors.append(str(wrong))
            continue
        sound = {}
        for name, s in situations.items():
            try:
                _situation(s, f"{me}: situation {name}")
                sound[name] = s
            except _Wrong as wrong:
                errors.append(str(wrong))
        for c in entry["comparisons"]:
            at = f"comparison {c.get('id', '?') if isinstance(c, dict) else '?'} of {me}"
            try:
                targets.append(_comparison(ds, network, entry, sound, situations, c, at))
            except _Wrong as wrong:
                errors.append(str(wrong))
    for what, ids in (("candidate", [e.get("id") for e in raw["candidates"] if isinstance(e, dict)]), ("comparison", [t.id for t in targets])):
        errors += [f"{what} {x}: is there {n} times" for x, n in Counter(map(str, ids)).items() if n > 1]
    return targets, errors


def _mapping(x, at) -> dict:
    if not isinstance(x, dict):
        raise _Wrong(f"{at}: is not a mapping")
    return x


def _keys(x, what, at, need=(), also=lambda key: False) -> None:
    """Raises unless `x` is a mapping whose keys all belong to this part of the file, and has the ones it needs."""
    unknown = [key for key in _mapping(x, at) if key not in (*READ[what], *TEXT[what]) and not also(str(key))]
    missing = [key for key in need if key not in x]
    if unknown or missing:
        raise _Wrong(f"{at}: " + " and ".join([f"unknown {unknown}"] * bool(unknown) + [f"without {missing}"] * bool(missing)))


def _one_of(x, allowed, at):
    if not any(x == y and isinstance(x, bool) == isinstance(y, bool) for y in allowed):
        raise _Wrong(f"{at}: {x!r} is not one of {list(allowed)}")
    return x


def _numbers(x, n, at) -> list:
    if not (isinstance(x, list) and len(x) == n and all(_number(v) and v >= 0 for v in x)):
        raise _Wrong(f"{at}: {x!r} is not a list of {n} numbers from 0 up")
    return x


def _field(x, name, at, kind=None):
    """The value of a field {value, from, how}, after what can be checked of where it comes from."""
    at = f"{at}: {name}"
    _keys(x, "field", at, need=("value", "from"))
    _one_of(x["from"], FROM, f"{at}: from")
    if x["from"] in ("paper", "derived") and not isinstance(x.get("how"), str):
        raise _Wrong(f"{at}: comes from the paper and does not say how (`how`)")
    if set(x) & {"as_reported", "readings"} and name != "condoms_in_couple":
        raise _Wrong(f"{at}: as_reported and readings are for condoms_in_couple only")
    share = lambda v: _number(v) and 0 <= v <= 1
    if "readings" in x and not (all(isinstance(key, str) and key != "as_reported" for key in _mapping(x["readings"], f"{at}: readings")) and all(map(share, x["readings"].values()))):
        raise _Wrong(f"{at}: readings {x['readings']!r} are not names, none of them as_reported, each with a share of acts")
    if x["from"] == "filled":
        table = (BEFORE[kind],) if name == "partners_before" else (365 if kind == "msm" else None,) if name == "testing_interval_days" else FILLED.get(name)
        if table is None:
            raise _Wrong(f"{at}: is said to be filled in, and rule 15's table has no value for it")
        _one_of(x["value"], table, f"{at}: is said to be filled in from rule 15's table, and")
    return x["value"]


def _situation(s, at) -> None:
    _keys(s, "situation", at, need=("system", "couple_began", *COUPLE, "tell", "people"))
    _one_of(s["couple_began"], ("new", "established"), f"{at}: couple_began")
    for name in COUPLE:
        _field(s[name], name, at)
    _tell_field(s["tell"], f"{at}: tell")
    for k, x in _mapping(s["tell"].get("by_infection", {}), f"{at}: tell: by_infection").items():
        _one_of(k, tuple(CURABLE), f"{at}: tell: by_infection")
        _tell_field(x, f"{at}: tell: {k}")
        if "by_infection" in x:
            raise _Wrong(f"{at}: tell: {k}: has a by_infection of its own")
    years = s["together_years"]["value"]
    if not (_number(years) and years > 0):
        raise _Wrong(f"{at}: together_years {years!r} is not a number of years above 0")
    if len(_mapping(s["people"], f"{at}: people")) != 2 or {"you", "other", "couple", "other_person"} & set(s["people"]) - {"you"}:
        raise _Wrong(f"{at}: people are two, and none is called 'other', 'other_person' or 'couple'")
    for who, p in s["people"].items():
        me = f"{at}: {who}"
        _keys(p, "person", me, need=("kind", "side", *PERSON))
        _one_of(p["kind"], tuple(KINDS), f"{me}: kind")
        if (s["system"], p["side"]) != KINDS[p["kind"]]:
            raise _Wrong(f"{me}: a {p['kind']} is on the side {KINDS[p['kind']]}, not {(s['system'], p['side'])}")
        for name in PERSON:
            _field(p[name], name, me, p["kind"])
    if "other_person" in s and set(_mapping(s["other_person"], f"{at}: other_person")) != {"partners"}:
        raise _Wrong(f"{at}: other_person says its partners and nothing else")
    if "other_person" in s:
        _field(s["other_person"]["partners"], "partners", f"{at}: other_person", next(iter(s["people"].values()))["kind"])
    repeats = _mapping(s.get("repeats") or {}, f"{at}: repeats")
    if set(repeats) - {"encounters_a_year", "partners", "tell", "testing_interval_days"}:
        raise _Wrong(f"{at}: repeats: {sorted(repeats)} are not encounters_a_year, partners, tell and testing_interval_days")
    names = repeats.get("tell", [])
    if not (isinstance(names, list) and all(isinstance(x, str) and x in TELL for x in names) and len(set(names)) == len(names)):
        raise _Wrong(f"{at}: repeats: tell: {names!r} is not a list of some of {list(TELL)}")
    for who, x in _mapping(repeats.get("testing_interval_days", {}), f"{at}: repeats: testing_interval_days").items():
        _one_of(who, tuple(s["people"]), f"{at}: repeats: testing_interval_days")
        if not (isinstance(x, list) and x and all(v is None or _number(v) and v > 0 for v in x) and len(set(x)) == len(x)):
            raise _Wrong(f"{at}: repeats: testing_interval_days: {who}: {x!r} is not a list of numbers of days above 0 or null, each once")
    if "encounters_a_year" in repeats:
        _numbers(repeats["encounters_a_year"], 2, f"{at}: repeats: encounters_a_year")
    for who, x in _mapping(repeats.get("partners") or {}, f"{at}: repeats: partners").items():
        _one_of(who, (*s["people"], "other_person"), f"{at}: repeats: partners")
        _numbers(x, 2, f"{at}: repeats: partners: {who}")


def _setting(x, at):
    """A setting of notification as `Scenario.tell` has it, from its name or from numbers."""
    if isinstance(x, str) and x in TELL:
        return TELL[x]
    if not isinstance(x, dict) or set(x) - {"setting", *TELL_NUMBERS} or x.get("setting") not in SETTINGS or not set(x) & set(TELL_NUMBERS) or not all(
            _number(v) and 0 <= v <= 1 for name, v in x.items() if name != "setting"):
        raise _Wrong(f"{at}: {x!r} is not one of {list(TELL)}, or {{setting: one of {list(SETTINGS)}, and one or more chances of {list(TELL_NUMBERS)}}}")
    return readout.StudyNotification(**x)


def _during(x, at) -> tuple:
    """(the setting from the study's first day on, `readout.Visits.notices`) of what `during` says."""
    later = isinstance(x, dict) and set(x) == {"later_diagnoses"}
    tell = _setting(x["later_diagnoses"] if later else x, at)
    return tell, "none" if tell is False else "later" if later else "all"


def _tell_field(x, at) -> None:
    _keys(x, "tell", at, need=("before", "from"))
    _one_of(x["from"], TELL_FROM, f"{at}: from")
    before, during = _setting(x["before"], f"{at}: before"), _during(x.get("during", "none"), f"{at}: during")[0]
    if not isinstance(x.get("how"), str):
        raise _Wrong(f"{at}: does not say how (`how`)")
    if x["from"] in ("usual row", "not applicable"):
        row = TELL["usual" if x["from"] == "usual row" else "none"]
        if before != row or during not in (row, False):
            raise _Wrong(f"{at}: is said to be {x['from']!r} and has other values than that")


def _notification(s, infections, kind, at) -> tuple:
    """(the setting before the study's first day, the one from then on, `readout.Visits.notices`) for these infections in the situation `s`."""
    fields = [s["tell"].get("by_infection", {}).get(k, s["tell"]) for k in infections]
    said = {repr((_setting(x["before"], at), "during" in x and _during(x["during"], at))) for x in fields}
    if len(said) > 1:
        raise _Wrong(f"{at}: situation {s['name']}: tell: by_infection: the infections {infections} are counted together and differ")
    x, before = fields[0], _setting(fields[0]["before"], at)
    if kind in "AF" and before is not False:
        raise _Wrong(f"{at}: situation {s['name']}: tell: before: notification does nothing for {infections} here, so it is none")
    if kind not in "CD":
        return before, before, "none"
    if "during" not in x:
        raise _Wrong(f"{at}: situation {s['name']}: tell: a study that follows people needs `during`")
    return before, *_during(x["during"], at)


def _comparison(ds, network, entry, sound, situations, c, at) -> Target:
    _keys(c, "comparison", at, need=("id", "kind", "quantity", "infections", "you", "role", "reason", "situation", "observed"))
    kind = _one_of(c["kind"], tuple(QUANTITIES), f"{at}: kind")
    quantity, role = _one_of(c["quantity"], QUANTITIES[kind], f"{at}: quantity"), _one_of(c["role"], ROLES, f"{at}: role")
    infections = c["infections"]
    if not (isinstance(infections, list) and infections and len(set(map(str, infections))) == len(infections)):
        raise _Wrong(f"{at}: infections {infections!r} is not a list of infections, each once")
    if kind in "AB" and len(infections) > 1:
        raise _Wrong(f"{at}: kind {kind} is for one infection at a time (rule 7), not {infections}")
    allowed = ("hsv2", "hiv") if kind == "A" else tuple(HPV_TYPES) if kind == "F" else tuple(CURABLE)
    for k in infections:
        _one_of(k, allowed, f"{at}: infections of kind {kind}")
    if kind == "F" and set(infections) != set(HPV_TYPES):
        raise _Wrong(f"{at}: kind F counts both of the model's HPV groups, {list(HPV_TYPES)}")
    if not isinstance(c.get("role_provisional", False), bool):
        raise _Wrong(f"{at}: role_provisional is true or false")

    observed = c["observed"]
    _keys(observed, "observed", f"{at}: observed", need=("value", "low", "high"))
    value, low, high = (observed[name] for name in ("value", "low", "high"))
    if not (role == "listed" and value is None):
        _figures(quantity, value, low, high, f"{at}: observed")
    if "from_odds_ratio" in observed or "b" in observed:
        odds, b = _numbers(observed.get("from_odds_ratio"), 3, f"{at}: observed: from_odds_ratio"), observed.get("b")
        if quantity != "ratio" or not (_number(b) and 0 <= b < 1) or not all(_number(x) and abs(risk_ratio(y, b) - x) <= 0.0051 + 0.001 * x for x, y in zip((value, low, high), odds)):
            raise _Wrong(f"{at}: observed: {[value, low, high]} is not the odds ratio {odds} converted with b = {b!r} (rule 22)")
    beside = c.get("observed_beside", [])
    if not isinstance(beside, list) or not all(isinstance(x, dict) and set(x) == {"name", "value", "low", "high"} and isinstance(x["name"], str) for x in beside) or len({x["name"] for x in beside}) < len(beside):
        raise _Wrong(f"{at}: observed_beside {beside!r} is not a list of {{name, value, low, high}}, each name once")
    for x in beside:
        _figures(quantity, x["value"], x["low"], x["high"], f"{at}: observed_beside: {x['name']}")

    read = c.get("read") or {}
    _keys(read, "read", f"{at}: read")
    blocked = c.get("blocked")
    if blocked is not None and not isinstance(blocked, str):
        raise _Wrong(f"{at}: blocked is the reason, in words")
    base = dict(id=str(c["id"]), study=str(entry["id"]), kind=kind, quantity=quantity, infections=tuple(infections), role=role, reason=c["reason"],
                provisional=c.get("role_provisional", False), value=value, low=low, high=high, beside=tuple((x["name"], x["value"], x["low"], x["high"]) for x in beside), batch=c.get("batch", entry.get("batch", 1)))
    if not (isinstance(base["batch"], int) and not isinstance(base["batch"], bool) and base["batch"] >= 1):
        raise _Wrong(f"{at}: batch {base['batch']!r} is not a whole number from 1 up")
    apart = _mapping(c.get("apart", {}), f"{at}: apart")
    if set(apart) - set(APART) or not all(isinstance(x, str) and x.strip() for x in apart.values()):
        raise _Wrong(f"{at}: apart {apart!r} is not a reason in words for each of some of {list(APART)}")
    base["apart"] = tuple(apart)
    if blocked is None and role == "listed" and kind in "BCDE" and not read.get("sites"):
        blocked = "the study's sites are not known, or not in the model (rule 32)"
    if blocked is not None:
        return Target(**base, runs=(), blocked=blocked)

    # who "you" are, and in which situation
    if not (isinstance(c["you"], list) and c["you"]):
        raise _Wrong(f"{at}: you is a list of {{person, weight}}")
    yous = []
    for y in c["you"]:
        if set(_mapping(y, f"{at}: you")) - {"person", "weight", "situation", "index_infection"} or not (_number(y.get("weight")) and y["weight"] > 0):
            raise _Wrong(f"{at}: you: {y!r} is not {{person, weight above 0, and if not the comparison's, situation and index_infection}}")
        name = y.get("situation", c["situation"])
        if name not in sound:
            raise _Wrong(f"{at}: situation {name!r} " + ("has an error of its own" if name in situations else "is not there"))
        _one_of(y.get("person"), tuple(sound[name]["people"]), f"{at}: you: person")
        yous.append((y["person"], y["weight"], dict(sound[name], name=name)))

    groups = _groups(c, kind, yous, at)
    notify = [_notification(s, infections, kind, at) for _, _, s in yous]
    if len({notices for _, _, notices in notify}) > 1:
        raise _Wrong(f"{at}: the situations differ in which of the visits' findings are notified (tell: during)")
    visits, indices = _visits(entry, c, kind, infections, groups, notify[0][2], at)
    years = read.get("years")
    if (kind in "AF") != ("years" in read) or kind in "AF" and not (_number(years) and years > 0):
        raise _Wrong(f"{at}: read: years, a follow-up above 0, is for kinds A and F" + ("" if kind in "AF" else ": the others have test days, or the time together"))
    sites = _sites(entry, c, kind, yous, visits, at)
    if kind in "BE":
        together = {s["together_years"]["value"] for _, _, s in yous}
        if len(together) > 1:
            raise _Wrong(f"{at}: the situations differ in together_years")
        years = float(together.pop())
    if kind in "CD" and any(s["couple_began"] == "new" for _, _, s in yous):
        raise _Wrong(f"{at}: a follow-up of couples who had just met is not supported (couple_began: new)")

    names = ["main"]
    if any("encounters_a_year" in (s.get("repeats") or {}) for _, _, s in yous):
        names += REPEATS[:2]
    of_group = _mapping(c.get("repeats") or {}, f"{at}: repeats")
    if set(of_group) - {"partners_of_the_group", "share_of_partners_treated"}:
        raise _Wrong(f"{at}: repeats has {sorted(of_group)}, and only partners_of_the_group and share_of_partners_treated are known")
    if "partners_of_the_group" in of_group:
        _numbers(of_group["partners_of_the_group"], 2, f"{at}: repeats: partners_of_the_group")
    shares = [g.get("share_of_partners_treated") for g in groups.values()]
    if "share_of_partners_treated" in of_group:
        other = _numbers(of_group["share_of_partners_treated"], 2, f"{at}: repeats: share_of_partners_treated")
        if None in shares or max(other) > 1 or other == shares:
            raise _Wrong(f"{at}: repeats: share_of_partners_treated: {other} are not two shares, other than the main ones, {shares}")
    if "partners_of_the_group" in of_group or any("partners" in (s.get("repeats") or {}) for _, _, s in yous):
        names += REPEATS[2:]
    if "share_of_partners_treated" in of_group:
        names.append("treated_other")
    if any(p["partners_before"]["from"] == "filled" for _, _, s in yous for p in s["people"].values()):
        names += ["before_low", "before_high"]
    if any("as_reported" in s["condoms_in_couple"] for _, _, s in yous):
        names.append("condoms_as_reported")
    names += dict.fromkeys(f"condoms_{name}" for _, _, s in yous for name, x in s["condoms_in_couple"].get("readings", {}).items() if x != s["condoms_in_couple"]["value"])
    names += dict.fromkeys(f"notification_{name}" for (_, _, s), (before, during, _) in zip(yous, notify) for name in (s.get("repeats") or {}).get("tell", [])
                           if (before, during) != _repeated(TELL[name], during))
    names += dict.fromkeys(f"testing_{_interval(x)}" for _, _, s in yous for who, others in (s.get("repeats") or {}).get("testing_interval_days", {}).items()
                           for x in others if x != s["people"][who]["testing_interval_days"]["value"])
    since = c.get("set_since_first_day", False)
    if not isinstance(since, bool) or since and not (kind == "D" and visits.start == "just_treated"):
        raise _Wrong(f"{at}: set_since_first_day is true or false, and true only for kind D with start: you: just_treated")
    if since and any(_own_number(s, who, me)[1] is None for me, _, s in yous for who in s["people"]):
        raise _Wrong(f"{at}: set_since_first_day needs the situation's own number of partners for each of the two, for the time before")
    runs = []
    for variant in names:
        built = []
        for n, (which, g) in enumerate(groups.items()):
            name = lambda which, who, s: ".".join([base["id"], which, who, *([variant] * (variant != "main")), *([str(s["name"])] * (s["name"] != c["situation"]))])
            couple = lambda which, who, s, g, tell: _scenario(name(which, who, s), str(entry["study"]), s, who, g, of_group, kind, infections, variant, tell)
            cases = []
            for (who, w, s), index, (before, during, _) in zip(yous, indices, notify):
                if variant.startswith("notification_"):
                    before, during = _repeated(TELL[variant.removeprefix("notification_")], during)
                past = couple("before", who, s, {}, before) if since else couple(f"{which}.before", who, s, g, before) if before != during else None
                cases.append(Case(float(w), who, couple(which, who, s, g, during), index, past))
            cases = tuple(cases)
            built.append((g.get("name", which), of_group["share_of_partners_treated"][n] if variant == "treated_other" else shares[n], cases))
            for sc in dict.fromkeys(x for case in cases for x in (case.scenario, case.before) if x is not None):
                wrong = check(ds, sc) + [f"scenario {sc.name}: the {sc.system} system has no {k}" for k in infections if k not in _pathogens(ds, sc.system)]
                if wrong:
                    raise _Wrong(f"{at}: " + "; ".join(wrong))
        runs.append((variant, tuple(built)))
    index_only = c.get("count_index_only", False)
    if not isinstance(index_only, bool) or index_only and (kind != "D" or not indices[0] or {k for index in indices for k in index} != set(infections)):
        raise _Wrong(f"{at}: count_index_only is true or false, and true only for kind D with start: you: just_treated, where every infection counted is one that "
                     "some of `you` were treated for")
    target = Target(**base, runs=tuple(runs), sites=sites, years=years, visits=visits, index_only=index_only)
    if sites:
        for _, _, cases in target.groups():
            for case in cases:
                try:
                    readout.tested_sites(network, case.scenario, case.index if index_only else infections, _as_you(target, case.you))
                except ValueError as problem:
                    raise _Wrong(f"{at}: {problem}") from None
    return target


def _repeated(tell, during) -> tuple:
    """(before, during) in a repeat with the setting `tell`: nobody is notified during a study where nobody was in the main run."""
    return tell, during if during is False else tell


def _interval(days) -> str:
    return "none" if days is None else f"{days:g}"


def _figures(quantity, value, low, high, at) -> None:
    """Raises unless these can be a figure of a study with its interval."""
    if not (all(_number(x) for x in (value, low, high)) and low <= value <= high):
        raise _Wrong(f"{at}: {value!r} with the interval {low!r} to {high!r}")
    floor, top = {"concordance": (0, 1), "share": (0, 1), "difference": (-1, 1)}.get(quantity, (0, np.inf))
    if quantity == "ratio" and value == 1:
        raise _Wrong(f"{at}: a ratio of exactly 1 is on neither side of 1, and rule 24 does not say what agrees with it")
    if not (floor <= low and high <= top):
        raise _Wrong(f"{at}: {low} to {high} is not within {floor} to {top}: a {quantity}" + (" is a share, not a percentage" if top == 1 else ""))


def _groups(c, kind, yous, at) -> dict:
    """{"group": ..., "against": ...}, or one group that sets nothing for A and B."""
    if kind in "AB":
        if c.get("groups"):
            raise _Wrong(f"{at}: kind {kind} has no groups")
        return {"group": {}}
    groups = _mapping(c.get("groups"), f"{at}: groups")
    if set(groups) != {"group", "against"}:
        raise _Wrong(f"{at}: groups are `group` and `against`, not {sorted(groups)}")
    people = {name for _, _, s in yous for name in s["people"]}
    for which, g in groups.items():
        me = f"{at}: {which}"
        _keys(g, "group", me, need=("name",))
        for who, x in _mapping(g.get("set") or {}, f"{me}: set").items():
            what = "together_years" if who == "couple" else "partners"
            if who not in {"you", "other", "couple"} | people or set(_mapping(x, f"{me}: set: {who}")) != {what}:
                raise _Wrong(f"{me}: set: {who}: {sorted(x)}: a group sets the partners of `you`, `other` or a person, or the together_years of the `couple`")
            v = _field(x[what], what, f"{me}: set: {who}")
            if not (_number(v) and v >= 0):
                raise _Wrong(f"{me}: set: {who}: {v!r} is not a number from 0 up")
    differ = [set(g.get("set") or {}) for g in groups.values()]
    if kind == "C" and any(differ):
        raise _Wrong(f"{at}: the groups of kind C differ in share_of_partners_treated and set nothing")
    if kind != "C" and (not differ[0] or differ[0] != differ[1]):
        raise _Wrong(f"{at}: the two groups do not set the same thing: {[sorted(x) for x in differ]}")
    if (kind == "F") != any("couple" in x for x in differ):
        raise _Wrong(f"{at}: groups by together_years are kind F, and kind F's are by nothing else")
    return groups


def _visits(entry, c, kind, infections, groups, notices, at) -> tuple:
    """(`readout.Visits` or None, for each entry of `you` what they had been treated for: a tuple, empty where that is not asked)."""
    shares = [g.get("share_of_partners_treated") for g in groups.values()]
    own = ["index_infection" in x for x in (c, *c["you"])]
    nothing = [()] * len(c["you"])
    if kind not in "CD":
        if any(x is not None for x in shares) or any(own):
            raise _Wrong(f"{at}: kind {kind} follows nobody after a treatment: no share_of_partners_treated and no index_infection")
        return None, nothing
    v, start = entry.get("visits"), entry.get("start")
    people = {name for s in entry["situations"].values() for name in s["people"]}
    _keys(v, "visits", f"{at}: visits", need=("test_days", "treats", "leave", "partner_tested"), also=lambda key: key in people)
    _keys(start, "start", f"{at}: start", need=("you",))
    try:
        days = lambda x: tuple(map(float, x)) if isinstance(x, list) and all(map(_number, x)) else x
        visits = readout.Visits(days(v["test_days"]),
                                start["you"], v["treats"], v["leave"], v["partner_tested"], v.get("share_tested", 1.0),
                                v.get("after_positive", "treated"), days(v.get("uncounted_days", [])), notices)
    except ValueError as problem:
        raise _Wrong(f"{at}: {problem}") from None
    if visits.start == "just_treated" and notices == "all":
        raise _Wrong(f"{at}: tell: during: someone just treated told their partner, and share_of_partners_treated is what came of it: it has to be none or {{later_diagnoses: ...}}")
    if kind == "C" and visits.start != "just_treated":
        raise _Wrong(f"{at}: kind C starts from a treatment (start: you: just_treated)")
    if visits.share_tested < 1 and len(infections) > 1 and (kind == "C" or visits.leave):
        raise _Wrong(f"{at}: share_tested below 1 with several infections is supported for kind D with leave: false only")
    if visits.start != "just_treated":
        if any(x is not None for x in shares) or any(own):
            raise _Wrong(f"{at}: share_of_partners_treated and index_infection go with start: you: just_treated")
        return visits, nothing
    if not all(_number(x) and 0 <= x <= 1 for x in shares):
        raise _Wrong(f"{at}: share_of_partners_treated {shares}: a share for each group; a study that does not report it is listed (rule 16)")
    indices = [y.get("index_infection", c.get("index_infection", infections)) for y in c["you"]]
    for index in (*indices, c.get("index_infection", infections)):
        if not (isinstance(index, list) and index and all(k in infections for k in index) and len(set(index)) == len(index)):
            raise _Wrong(f"{at}: index_infection {index!r} is not a list of some of {infections}")
    return visits, [tuple(index) for index in indices]


def _sites(entry, c, kind, yous, visits, at) -> tuple:
    """((person, their tested sites), ...), checked against what the study is said to have tested."""
    given = (c.get("read") or {}).get("sites")
    if kind in "AF":
        if given:
            raise _Wrong(f"{at}: read: sites are for kinds B to E")
        return ()
    needed = {who for who, _, _ in yous}
    if kind == "B" or visits is not None and visits.partner_tested:
        needed |= {name for _, _, s in yous for name in s["people"]}
    if set(_mapping(given, f"{at}: read: sites")) != needed:
        raise _Wrong(f"{at}: read: sites are given for {sorted(given)}, and needed for {sorted(needed)}")
    for who, names in given.items():
        tested = ((entry.get("visits") or {}).get(who) or {}).get("model_sites") or []
        if not (isinstance(names, list) and names) or set(names) - set(tested):
            raise _Wrong(f"{at}: read: sites: {who}: {names!r} are not among the sites the study tested, `visits: {who}: model_sites`, {tested} (rule 32)")
    return tuple((who, tuple(names)) for who, names in given.items())


def _own_number(s, who, me):
    """(whose key in `repeats`, the number of partners that the situation itself gives this person, with `me` as you): whoever is not you, or has no number of their own, has the
    `other_person`'s where there is one."""
    whose = "other_person" if "other_person" in s and (who != me or s["people"][who]["partners"]["value"] is None) else who
    return whose, (s["other_person"] if whose == "other_person" else s["people"][whose])["partners"]["value"]


def _scenario(name, label, s, me, group, of_group, kind, infections, variant, tell) -> Scenario:
    """The situation `s` with the person `me` as you, one group's values, how the two notify each other, and what the run `variant` changes."""
    other = next(n for n in s["people"] if n != me)
    repeats, which = s.get("repeats") or {}, 0 if variant.endswith("_low") else 1
    moved = variant.startswith("partners_")

    def partners(who):
        for whom, x in (group.get("set") or {}).items():
            if whom in (who, "you" if who == me else "other"):
                now = x["partners"]["value"]
                return of_group["partners_of_the_group"][which] if moved and now and "partners_of_the_group" in of_group else now
        whose, now = _own_number(s, who, me)
        return repeats["partners"][whose][which] if moved and whose in repeats.get("partners", {}) else now

    def person(who, called):
        v = {name: s["people"][who][name]["value"] for name in PERSON}
        if variant.startswith("before_") and s["people"][who]["partners_before"]["from"] == "filled":
            v["partners_before"] = BEFORE_REPEATS[s["people"][who]["kind"]][which]
        if variant.startswith("testing_"):
            for days in repeats.get("testing_interval_days", {}).get(who, []):
                if variant == f"testing_{_interval(days)}":
                    v["testing_interval_days"] = days
        try:
            vaccines, status = v["vaccines"] if v["vaccines"] == "cohort" else tuple(v["vaccines"]), Status(**v["status"])
        except TypeError as problem:
            raise _Wrong(f"scenario {name}: {who}: vaccines or status: {problem}") from None
        routine = Prevention(condoms=v["condoms_outside"], testing_interval_days=v["testing_interval_days"], prep=v["prep"], doxypep=v["doxypep"], vaccines=vaccines)
        return Person(called, routine, partners=partners(who), partners_before=v["partners_before"], side=s["people"][who]["side"], status=status)

    encounters, condoms = s["encounters_a_year"]["value"], s["condoms_in_couple"]["value"]
    if variant.startswith("encounters_") and "encounters_a_year" in repeats:
        encounters = repeats["encounters_a_year"][which]
    if variant == "condoms_as_reported":
        condoms = s["condoms_in_couple"].get("as_reported", condoms)
    elif variant.startswith("condoms_"):
        condoms = s["condoms_in_couple"].get("readings", {}).get(variant.removeprefix("condoms_"), condoms)
    together = "new" if s["couple_began"] == "new" else s["together_years"]["value"]
    if "couple" in (group.get("set") or {}):
        together = group["set"]["couple"]["together_years"]["value"]
    return Scenario(name, label, s["system"], (person(me, "you"), person(other, "partner")), (Partnership("you", "partner", encounters, condoms, together, "main"),),
                    tell=tell, family=3 if kind == "A" else 1, measure=infections[0] if len(infections) == 1 else "infections")
