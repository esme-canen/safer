"""Scenario model, notification: what follows when someone in a named group is diagnosed and partners notify each other (docs/scenario_model.md,
"Partners notifying each other: fixed before the numbers", whose steps are numbered as here).

    Notices      the chances, one array for each kind of step, one value per draw
    notices_for  a scenario's `Notices`, from the dataset's rows (group "notification") and what its `Notification` states
    hiv_notices  the same for HIV, which has rules of its own
    three_values one of those rows as it is written: lowest, usual, highest
    patterns     what one diagnosis brings about for everyone else, in the arithmetic's version of the process: the chance of each case

A notice goes round at the moment of the diagnosis, in steps: first the partners whom the diagnosed person notifies, then those whom they notify, and so on. The
first step at which someone hears settles everything for them: through whom they heard, and so how likely they are to go and be seen, and
whether they are a direct partner.

`patterns` is written to be read, not to be fast. The simulation does not use it: it follows the messages one by one, so that it can check
it. Nothing here knows of dates, sites, tests or infections by name: what "tested" finds is for the reader of a pattern to say.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass

import numpy as np

from . import describe

LEFT, TREATED, TESTED = 0, 1, 2         # what a notice brings about for a person; the entries of a pattern


@dataclass(frozen=True)
class Notices:
    """How likely each step of notification is, in a group of n people over D draws. Member 0 is you, as everywhere in the engine, and i and j are
    members in the order of `Scenario.people`.

    In the first three the FIRST index is who notifies and the SECOND who is notified. (In the engine's `eta[i, j]` the infection goes the other
    way, from j to i.) The diagonal is 0, and so is every pair without a partnership. A partnership that is described and has not begun
    has its chances here: whether it is in force is for the reader to know (`patterns` takes it).

    Never change the arrays in place: rows of the dataset are shared between models."""
    notified: np.ndarray                # (n, n, D) i was diagnosed: the chance that they notify j
    onward: np.ndarray                  # (n, n, D) i has heard of someone else's diagnosis: the chance that they pass it on to j
    care: np.ndarray                    # (n, n, D) j has heard it from i: the chance that j goes to be seen
    at_once: np.ndarray                 # (D,) a direct partner is seen: the chance of treatment at every site without waiting; else a test


def three_values(run, name) -> tuple:
    """(lowest, usual, highest) of one row of the group "notification", as numbers. Reading them counts as using the row, as a draw does
    (`Draws.used`). For what is not drawn: the setting *poor*, and the simulation's delays."""
    draws = run.network.model.draws
    i = draws.ds.match(name)
    if i is None:
        raise KeyError(name)
    draws.row(i)
    return tuple(float(draws.ds.rows[i][x]) for x in ("low", "mode", "high"))


def notices_for(run, scenario) -> Notices | None:
    """The `Notices` of a scenario (one of the run's names, or a `Scenario`); None where its `tell` is False, True or None, which need no
    chances: nobody hears, or everyone is treated that day.

    *Usual* takes the rows' draws, *poor* the lowest value of each row in every draw. What the `Notification` states replaces them: `told` for
    the diagnosed person's own partners and for passing on, `onward` for passing on alone, `treated_at_once`. The chance of going for care is always the setting's.

    The chances are the same for every infection, and in both of the run's calculations."""
    sc = run._scenario(scenario)
    tell = sc.tell
    if not isinstance(tell, describe.Notification):
        return None
    n, D = len(sc.people), run.network.D

    def value(name) -> np.ndarray:
        return run.network.model.draws.get(name) if tell.setting == "usual" else np.full(D, three_values(run, name)[0])

    # a row that something stated replaces is not read, so it doesn't count as used
    stated_or = lambda x, name: value(name) if x is None else np.full(D, float(x))
    notified, onward, care = np.zeros((3, n, n, D))
    at = {p.name: i for i, p in enumerate(sc.people)}
    for ps in sc.partnerships:
        kind = describe.partner_kind(ps)
        for i, j in ((at[ps.a], at[ps.b]), (at[ps.b], at[ps.a])):
            notified[i, j] = stated_or(tell.told, f"partner_notified_{kind}")
            onward[i, j] = notified[i, j] if tell.onward is None else tell.onward
            care[i, j] = value(f"partner_care_{kind}")
    return Notices(notified, onward, care, stated_or(tell.treated_at_once, "partner_treated_at_once"))


def hiv_notices(run, scenario) -> Notices | None:
    """The `Notices` of a scenario for HIV; None where nobody is notified. The rules, by their number in the document:

        16      the diagnosed person notifies every named partner, whatever the setting. Passing it on, and going to be tested, have the chances
                of `notices_for`, so a stated `told` counts for passing on only
        17      nobody is treated on the spot. That a test finds HIV however recent it is, is for the reader to apply
        16, 14  someone found through a notice notifies every named partner too, by Claude's reading of the project owner's rule, against 14, which holds for the curable
                infections. That is a notice of its own (`patterns`, once for each person found): for the reader to follow too

    With `tell` true every chance is 1. Unlike the curable infections, HIV needs `Notices` there too: a notice reaches those in the
    group who are joined that day, and someone found stays found."""
    sc = run._scenario(scenario)
    if sc.tell is None or sc.tell is False:
        return None
    n, D = len(sc.people), run.network.D
    at, sure = {p.name: i for i, p in enumerate(sc.people)}, np.zeros((n, n, D))
    for ps in sc.partnerships:
        sure[at[ps.a], at[ps.b]] = sure[at[ps.b], at[ps.a]] = 1.0
    usual = notices_for(run, scenario)
    onward, care = (sure, sure) if usual is None else (usual.onward, usual.care)
    return Notices(sure, onward, care, np.zeros(D))


def patterns(notices: Notices, diagnosed: int, in_force) -> dict:
    """{pattern: (D,) its chance}, for one diagnosis of member `diagnosed`. A pattern is a tuple with an entry for each member:

        LEFT       nothing happens to them: they did not hear, or heard and did not go. Always so for the diagnosed person, who takes no
                   notice of the message coming back. (Their own treatment does not come of it: the reader sees to that.)
        TREATED    treated at every site, whatever they have
        TESTED     tested at every site; what is found is treated, and what is not found stays

    `in_force`: (n, n) booleans, symmetric: the partnerships that have begun. No notice passes along any other. The chances add up to 1. Patterns
    that have no chance in any draw are left out, so with nobody notified there is one pattern, everybody LEFT.

    The rules, by their number in the document:
        7       the diagnosed person notifies each partner with `notified`, independently
        8, 9    whoever hears passes it on with `onward`, whether or not they go to be seen; the first step at which they hear counts
        11      they go with the `care` of the partnership they heard it through, the highest where several notified them at that step
        12      a direct partner (notified by the diagnosed person) who goes is treated with `at_once`, and tested otherwise
        13      anyone else who goes is tested
        14      does not arise: this is one notice, over in a moment. For HIV, what it finds starts others (`engine._found_in_turn`)"""
    n, D = len(notices.notified), len(notices.at_once)
    in_force = np.asarray(in_force, bool)
    out = {}

    def outcomes(j, senders, chance) -> dict:
        """{None: did not hear, LEFT | TREATED | TESTED: heard, and this came of it} of one person at one step, over everyone who may
        notify them then."""
        senders = [i for i in senders if in_force[i, j]]
        got = {None: np.zeros(D), LEFT: np.zeros(D), TREATED: np.zeros(D), TESTED: np.zeros(D)}
        for do in itertools.product((False, True), repeat=len(senders)):         # which of them do
            p = np.ones(D)
            for i, does in zip(senders, do):
                p = p * (chance[i, j] if does else 1 - chance[i, j])
            if not any(do):
                got[None] += p
                continue
            goes = np.max([notices.care[i, j] for i, does in zip(senders, do) if does], axis=0)
            at_once = notices.at_once if senders == [diagnosed] else np.zeros(D)
            got[LEFT] += p * (1 - goes)
            got[TREATED] += p * goes * at_once
            got[TESTED] += p * goes * (1 - at_once)
        return {what: p for what, p in got.items() if p.any()}

    def step(pattern, heard, senders, p) -> None:
        """One step of the notice. `heard`: everyone who has it so far; `senders`: those who heard at the step before."""
        others = [j for j in range(n) if j not in heard]
        each = [outcomes(j, senders, notices.notified if senders == [diagnosed] else notices.onward) for j in others]
        for came in itertools.product(*each):                                   # what comes of it for each, independently
            q = p
            for one, what in zip(each, came):
                q = q * one[what]
            new = {j: what for j, what in zip(others, came) if what is not None}
            after = tuple(new.get(j, x) for j, x in enumerate(pattern))
            if new:
                step(after, heard | set(new), list(new), q)
            elif q.any():
                out[after] = out.get(after, 0.0) + q

    step((LEFT,) * n, {diagnosed}, [diagnosed], np.ones(D))
    return out
