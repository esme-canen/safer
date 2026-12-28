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
          encounters_a_year, condoms_in_couple, together_years, tell      fields: {value, from, how}. Condoms may have `as_reported` (rule 19)
          people:                       two, by any names
            <person>: {kind, side, partners, partners_before, testing_interval_days, condoms_outside, vaccines, prep, doxypep, status}
          other_person: {partners}      the partners of whoever is not "you", where both take turns at being you
          repeats:                      rule 18: {encounters_a_year: [half, double], partners: {<person>: [half, five]}}
      comparisons:
      - id, kind, quantity, infections, role, rule, reason, situation
        you: [{person, weight, situation}]      who "you" are, and the weights of rule 10
        groups:                         the two groups of C, D, E and F: `group` over, or less, `against`
          group: {name, share_of_partners_treated, set: {<you | other | a person>: {partners: field}, couple: {together_years: field}}}
        index_infection                 what "you" were treated for, where that is not everything counted
        read: {sites: {<person>: [...]}, years}         the tested sites (B to E), the follow-up in years (A and F)
        observed: {value, low, high}
        repeats: {partners_of_the_group: [half, five]}
        blocked                         why no value can be computed
        role_provisional: true          until the list of inputs has settled the role (rule 8). No value is computed before that
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, replace

import numpy as np
import pandas as pd
import yaml

from ..model import CURABLE, HPV_TYPES
from ..network import NetOptions, Network
from . import readout
from .describe import Partnership, Person, Prevention, Scenario, Status, _Loader, _number, check

ROLES = ("test", "consistency check", "listed")
QUANTITIES = {"A": ("rate", "share"), "B": ("concordance",), "C": ("difference",), "D": ("ratio",), "E": ("ratio",), "F": ("ratio",)}
FROM = ("paper", "derived", "filled", "group", "unruled")
PERSON = ("partners", "partners_before", "testing_interval_days", "condoms_outside", "vaccines", "prep", "doxypep", "status")
COUPLE = ("encounters_a_year", "condoms_in_couple", "together_years", "tell")
KINDS = {"woman": ("het", "women"), "man": ("het", "men"), "msm": ("msm", "men"), "wsw": ("wsw", "women")}
# what a field marked `filled` may be: the table under rule 15
BEFORE = {"woman": 1, "man": 1.5, "msm": 5, "wsw": 1}
FILLED = {"encounters_a_year": ("established", "main", "ongoing"), "condoms_in_couple": (0, "realistic"), "together_years": (2,), "partners": (0, 1, 2),
          "condoms_outside": ("realistic",), "vaccines": ([],)}
READ = {
    "file": ("candidates",),
    "candidate": ("id", "study", "not_read", "listed", "comparisons", "visits", "start", "situations"),
    "visits": ("test_days", "treats", "leave", "partner_tested"),
    "tested": ("model_sites",),
    "start": ("you",),
    "situation": ("system", "couple_began", *COUPLE, "people", "other_person", "repeats"),
    "person": ("kind", "side", *PERSON),
    "field": ("value", "from", "how", "as_reported"),
    "comparison": ("id", "kind", "quantity", "infections", "you", "role", "rule", "reason", "situation", "groups", "index_infection", "read", "observed", "repeats", "blocked", "role_provisional"),
    "group": ("name", "share_of_partners_treated", "set"),
    "read": ("sites", "years"),
    "observed": ("value", "low", "high"),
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
    "field": ("open", "readings", "treated_as"),
    "comparison": ("counted_person", "open", "shown_beside", "split", "note", "readings_treated", "agreement", "counts_rebuilt", "shares_how", "group_note", "treated_how"),
    "group": (),
    "read": ("what", "day"),
    "observed": ("interval", "interval_note", "unit", "counts", "arithmetic", "from_odds_ratio", "b", "bounds"),
}
REPEATS = ("encounters_low", "encounters_high", "partners_low", "partners_high")      # rule 18: the first and the second of the two values given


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
    # ((name of the run, ((name of the group, share of partners treated or None, ((weight, who "you" are, Scenario), ...)), ...)), ...): "main", which
    # counts, then rule 18's repeats and rule 19's. One group in A and B; in the others `group`, then `against`
    runs: tuple
    sites: tuple = ()               # ((person, (site, ...)), ...)
    years: float | None = None      # A and F: the follow-up. B and E: from the day the couple met to the test
    visits: readout.Visits | None = None
    index: tuple = ()
    blocked: str | None = None      # why it has no `runs`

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
    got = [readout.mixture([_figure(run, target, sc, who, share) for _, who, sc in cases], [w for w, _, _ in cases]) for _, share, cases in groups]
    if len(got) == 1:
        return dict(value=got[0], group=got[0])
    return dict(value=got[0] - got[1] if target.quantity == "difference" else readout.ratio(*got), group=got[0], against=got[1])


def _figure(run, target, sc, who, share) -> np.ndarray:
    """What the kind of study reads out of one situation, (D,)."""
    if target.kind == "A":
        return readout.known_partner(run, sc, target.years)["rate" if target.quantity == "rate" else "chance"]
    if target.kind == "F":
        return readout.hpv(run, sc, target.years)["chance"]
    sites = _as_you(target, who)
    if target.kind == "B":
        return readout.concordance(run, sc, target.infections[0], sites, target.years)["chance"]
    if target.kind == "E":
        return readout.infected(run, sc, target.infections, sites, target.years)["chance"]
    got = readout.follow_up(run, sc, target.infections, sites, target.visits, share, target.index if target.visits.start == "just_treated" else None)
    return got["ever" if target.kind == "C" else "counted"]


def _as_you(target, who) -> dict:
    """The tested sites as the read-outs take them, with this person as you."""
    return {"you" if name == who else "partner": list(sites) for name, sites in target.sites}


def target_inputs(run, target: Target) -> pd.DataFrame:
    """`readout.inputs` for every situation of the comparison that counts, put together: a row for each row of the dataset. It computes no value of the model
    that anyone sees, so it works for a provisional role, which is what it is for (rule 8)."""
    tables = [readout.inputs(run, sc, target.infections if target.kind != "F" else [k for k in HPV_TYPES if k in _pathogens(run.network.ds, sc.system)])
              for _, _, cases in target.groups() for _, _, sc in cases]
    out = pd.concat(tables)
    fixed = {name: "first" for name in ("label", "param_id", "quality", "basis", "sources")}
    return out.groupby("row", as_index=False).agg({**fixed, "infections": lambda x: tuple(dict.fromkeys(k for ks in x for k in ks)), "couple": "any", "population": "any"})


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
    if "as_reported" in x and name != "condoms_in_couple":
        raise _Wrong(f"{at}: as_reported is for condoms_in_couple only")
    if x["from"] == "filled":
        table = (BEFORE[kind],) if name == "partners_before" else (365 if kind == "msm" else None,) if name == "testing_interval_days" else FILLED.get(name)
        if table is None:
            raise _Wrong(f"{at}: is said to be filled in, and rule 15's table has no value for it")
        _one_of(x["value"], table, f"{at}: is said to be filled in from rule 15's table, and")
    return x["value"]


def _situation(s, at) -> None:
    _keys(s, "situation", at, need=("system", "couple_began", *COUPLE, "people"))
    _one_of(s["couple_began"], ("new", "established"), f"{at}: couple_began")
    for name in COUPLE:
        _field(s[name], name, at)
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
    if set(repeats) - {"encounters_a_year", "partners"}:
        raise _Wrong(f"{at}: repeats: {sorted(repeats)} are not encounters_a_year and partners")
    if "encounters_a_year" in repeats:
        _numbers(repeats["encounters_a_year"], 2, f"{at}: repeats: encounters_a_year")
    for who, x in _mapping(repeats.get("partners") or {}, f"{at}: repeats: partners").items():
        _one_of(who, (*s["people"], "other_person"), f"{at}: repeats: partners")
        _numbers(x, 2, f"{at}: repeats: partners: {who}")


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
    if not (all(_number(x) for x in (value, low, high)) and low <= value <= high) and not (role == "listed" and value is None):
        raise _Wrong(f"{at}: observed: {value!r} with the interval {low!r} to {high!r}")
    floor, top = {"concordance": (0, 1), "share": (0, 1), "difference": (-1, 1)}.get(quantity, (0, np.inf))
    if value is not None and not (floor <= low and high <= top):
        raise _Wrong(f"{at}: observed: {low} to {high} is not within {floor} to {top}: a {quantity}" + (" is a share, not a percentage" if top == 1 else ""))

    read = c.get("read") or {}
    _keys(read, "read", f"{at}: read")
    blocked = c.get("blocked")
    if blocked is not None and not isinstance(blocked, str):
        raise _Wrong(f"{at}: blocked is the reason, in words")
    base = dict(id=str(c["id"]), study=str(entry["id"]), kind=kind, quantity=quantity, infections=tuple(infections), role=role, reason=c["reason"],
                provisional=c.get("role_provisional", False), value=value, low=low, high=high)
    if blocked is None and role == "listed" and kind in "BCDE" and not read.get("sites"):
        blocked = "the study's sites are not known, or not in the model (rule 32)"
    if blocked is not None:
        return Target(**base, runs=(), blocked=blocked)

    # who "you" are, and in which situation
    if not (isinstance(c["you"], list) and c["you"]):
        raise _Wrong(f"{at}: you is a list of {{person, weight}}")
    yous = []
    for y in c["you"]:
        if set(_mapping(y, f"{at}: you")) - {"person", "weight", "situation"} or not (_number(y.get("weight")) and y["weight"] > 0):
            raise _Wrong(f"{at}: you: {y!r} is not {{person, weight above 0, situation if not the comparison's}}")
        name = y.get("situation", c["situation"])
        if name not in sound:
            raise _Wrong(f"{at}: situation {name!r} " + ("has an error of its own" if name in situations else "is not there"))
        _one_of(y.get("person"), tuple(sound[name]["people"]), f"{at}: you: person")
        yous.append((y["person"], y["weight"], sound[name]))

    groups = _groups(c, kind, yous, at)
    visits, index = _visits(entry, c, kind, infections, groups, at)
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
    if set(of_group) - {"partners_of_the_group"}:
        raise _Wrong(f"{at}: repeats has {sorted(of_group)}, and only partners_of_the_group is known")
    if of_group:
        _numbers(of_group["partners_of_the_group"], 2, f"{at}: repeats: partners_of_the_group")
    if of_group or any("partners" in (s.get("repeats") or {}) for _, _, s in yous):
        names += REPEATS[2:]
    if any("as_reported" in s["condoms_in_couple"] for _, _, s in yous):
        names.append("condoms_as_reported")
    runs = []
    for variant in names:
        built = []
        for which, g in groups.items():
            cases = tuple((float(w), who, _scenario(f"{base['id']}.{which}.{who}" + ("" if variant == "main" else f".{variant}"), str(entry["study"]), s, who, g, of_group, kind, infections, variant))
                          for who, w, s in yous)
            built.append((g.get("name", which), g.get("share_of_partners_treated"), cases))
            for _, _, sc in cases:
                wrong = check(ds, sc) + [f"scenario {sc.name}: the {sc.system} system has no {k}" for k in infections if k not in _pathogens(ds, sc.system)]
                if wrong:
                    raise _Wrong(f"{at}: " + "; ".join(wrong))
        runs.append((variant, tuple(built)))
    target = Target(**base, runs=tuple(runs), sites=sites, years=years, visits=visits, index=index)
    if sites:
        for _, _, cases in target.groups():
            for _, who, sc in cases:
                try:
                    readout.tested_sites(network, sc, infections, _as_you(target, who))
                except ValueError as problem:
                    raise _Wrong(f"{at}: {problem}") from None
    return target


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


def _visits(entry, c, kind, infections, groups, at) -> tuple:
    """(`readout.Visits`, the index infections) of kinds C and D; (None, ()) of the others."""
    shares = [g.get("share_of_partners_treated") for g in groups.values()]
    if kind not in "CD":
        if any(x is not None for x in shares) or "index_infection" in c:
            raise _Wrong(f"{at}: kind {kind} follows nobody after a treatment: no share_of_partners_treated and no index_infection")
        return None, ()
    v, start = entry.get("visits"), entry.get("start")
    people = {name for s in entry["situations"].values() for name in s["people"]}
    _keys(v, "visits", f"{at}: visits", need=READ["visits"], also=lambda key: key in people)
    _keys(start, "start", f"{at}: start", need=("you",))
    try:
        visits = readout.Visits(tuple(map(float, v["test_days"])) if isinstance(v["test_days"], list) and all(map(_number, v["test_days"])) else v["test_days"],
                                start["you"], v["treats"], v["leave"], v["partner_tested"])
    except ValueError as problem:
        raise _Wrong(f"{at}: {problem}") from None
    if kind == "C" and visits.start != "just_treated":
        raise _Wrong(f"{at}: kind C starts from a treatment (start: you: just_treated)")
    if visits.start != "just_treated":
        if any(x is not None for x in shares) or "index_infection" in c:
            raise _Wrong(f"{at}: share_of_partners_treated and index_infection go with start: you: just_treated")
        return visits, ()
    if not all(_number(x) and 0 <= x <= 1 for x in shares):
        raise _Wrong(f"{at}: share_of_partners_treated {shares}: a share for each group; a study that does not report it is listed (rule 16)")
    index = c.get("index_infection", infections)
    if not (isinstance(index, list) and index and set(index) <= set(infections)):
        raise _Wrong(f"{at}: index_infection {index!r} is not a list of some of {infections}")
    return visits, tuple(index)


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


def _scenario(name, label, s, me, group, of_group, kind, infections, variant) -> Scenario:
    """The situation `s` with the person `me` as you, one group's values, and what the run `variant` changes."""
    other = next(n for n in s["people"] if n != me)
    repeats, which = s.get("repeats") or {}, 0 if variant.endswith("_low") else 1
    moved = variant.startswith("partners_")

    def partners(who):
        for whom, x in (group.get("set") or {}).items():
            if whom in (who, "you" if who == me else "other"):
                now = x["partners"]["value"]
                return of_group["partners_of_the_group"][which] if moved and now and of_group else now
        # whoever is not you, or has no number of their own
        whose = "other_person" if "other_person" in s and (who == other or s["people"][who]["partners"]["value"] is None) else who
        now = (s["other_person"] if whose == "other_person" else s["people"][whose])["partners"]["value"]
        return repeats["partners"][whose][which] if moved and whose in repeats.get("partners", {}) else now

    def person(who, called):
        v = {name: s["people"][who][name]["value"] for name in PERSON}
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
    together = "new" if s["couple_began"] == "new" else s["together_years"]["value"]
    if "couple" in (group.get("set") or {}):
        together = group["set"]["couple"]["together_years"]["value"]
    return Scenario(name, label, s["system"], (person(me, "you"), person(other, "partner")), (Partnership("you", "partner", encounters, condoms, together),),
                    tell=s["tell"]["value"], family=3 if kind == "A" else 1, measure=infections[0] if len(infections) == 1 else "infections")
