"""The scenario model read out as a study of couples would have measured it (`safer.scenario.readout`), and the file of the studies' figures
(`safer.scenario.targets`). Every couple and every number here is made up: no study's situation may be evaluated before its figures are
committed (docs/scenario_tests.md, rule 1).

The check on the arithmetic is a chain written out here: it shares the couple's rates with the model (`ScenarioRun.site_rates`) and nothing of
how they are followed, tested and counted. A small simulation, which keeps each couple's list of test results and counts from
the list afterwards, checks the counting."""
import importlib.util
import itertools
import json
import re
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import yaml
from scipy.linalg import expm

from test_notification import by_messages
from safer import Dataset, Network, NetOptions
from safer.scenario import (Notification, Partnership, Person, Prevention, Scenario, ScenarioRun, Status, agreement, engine, load_targets, model_value, readout, report, result, target_inputs,
                            targets)
from safer.scenario.engine import SiteRates
from safer.scenario.notification import TESTED, TREATED
from safer.scenario.readout import StudyNotification, Visits, both, concordance, every, follow_up, hpv, infected, inputs, known_partner, mixture, ratio

GENITAL = {"women": "cervicovaginal", "men": "urethral"}


@pytest.fixture(scope="module")
def run():
    return ScenarioRun(Network(Dataset.load(), NetOptions(n_draws=60)))


def close(a, b, rtol=1e-9, atol=0.0):
    return np.allclose(a, b, rtol=rtol, atol=atol, equal_nan=True)


COUNT = itertools.count()


def couple(side="women", *, partners=(0.7, 1.3), before=(3.0, 4.0), encounters=33.0, condoms=0.2, together=1.7, tests=(None, None), tell=False, status=Status()):
    """A made-up couple; `side` is yours. The first of each pair is you."""
    system, other = {"women": ("het", "men"), "men": ("het", "women"), "msm": ("msm", "men"), "wsw": ("wsw", "women")}[side]
    condoms = "none" if system == "wsw" else condoms
    sides = {"msm": "men", "wsw": "women"}.get(side, side), other
    people = [Person(name, Prevention(condoms="none" if system == "wsw" else "realistic", testing_interval_days=days), partners=n, partners_before=past, side=s)
              for name, s, n, past, days in zip(("you", "partner"), sides, partners, before, tests)]
    people[1] = replace(people[1], status=status)
    return Scenario(f"made up {next(COUNT)}", "", system, tuple(people), (Partnership("you", "partner", encounters, condoms, together, "main"),), tell=tell)


# ------------------------------------------------------------------------------------------------------------------
# A couple written out by hand
# ------------------------------------------------------------------------------------------------------------------

def rates_of(run, sc, k):
    """The couple's rates, each person's outside partners infecting each site at its own rate: a named person's are so in `site_rates`, so yours are read from the same
    couple with your partner as you."""
    z, (you, partner) = run.site_rates(sc, k), sc.people
    turned = run.site_rates(replace(sc, name=f"{sc.name} turned", people=(replace(partner, name="you"), replace(you, name="partner"))), k)
    z = replace(z, inflow=np.concatenate([turned.inflow[turned.owner == 1], z.inflow[z.owner == 1]]))
    if getattr(sc.tell, "care", None) is not None:           # only the read-outs know of it
        z = replace(z, notices=replace(z.notices, care=np.full(z.notices.care.shape, sc.tell.care)))
    return z


class ByHand:
    """One infection in one draw of a couple: chances of (set of infected sites), as a dict of frozensets, moved by matrix exponentials."""

    def __init__(self, run, sc, k, d, untested=(), then=None):
        """`untested`: 0 and 1, whose routine tests stop on the study's first day. `then`: the couple as it is from that day on, if it changes."""
        z = rates_of(run, sc, k)
        self.owner, self.S = z.owner.tolist(), z.S
        self.states = [frozenset(c) for r in range(z.S + 1) for c in itertools.combinations(range(z.S), r)]
        self.at = {s: i for i, s in enumerate(self.states)}
        people = tuple(replace(p, routine=replace(p.routine, testing_interval_days=None)) if i in untested else p for i, p in enumerate((then or sc).people))
        later = rates_of(run, replace(then or sc, name=f"{(then or sc).name} {untested}", people=people), k)
        self.Q = {name: self.generator(x, d) for name, x in (("before", z), ("during", later))}
        self.heard = lambda s, i: self.notice(later, d, s, i)
        self.works, self.draw = later.works, d
        self.brought = np.concatenate([run._carries(sc, k, p)[1][:, d] for p in sc.people])

    def notice(self, z, d, s, i):
        """{state: chance} after the other of the two was notified of a diagnosis of person i, whose own infections in `s` are as they are left.

        Whoever is treated because of the notice is treated at the sites the document gives, and a share of courses of treatment leaves the
        infection where it was (`SiteRates.works`): the course clears every site it covers or none of them."""
        other, out = {b for b in s if self.owner[b] != i}, {}
        if z.tell:
            return {s - other: 1.0}
        subsets = lambda of: [set(c) for r in range(len(of) + 1) for c in itertools.combinations(sorted(of), r)]
        works = 1.0 if z.works is None else z.works[next(b for b in range(self.S) if self.owner[b] != i), d]
        for pattern, p in by_messages(z.notices, i, [[False, True], [True, False]], d).items() if z.notices is not None else [((0, 0), 1.0)]:
            if pattern[1 - i] == TREATED:                                                   # treated at every site, whatever they have
                given = [(other, p)]
            elif pattern[1 - i] == TESTED:
                given = []
                for some in subsets(other):                                                 # the sites found
                    q = p * np.prod([z.finds[b, d] if b in some else 1 - z.finds[b, d] for b in other])
                    given.append((other if some and z.treats == "person" else some, q))
            else:
                out[s] = out.get(s, 0.0) + p
                continue
            for sites, q in given:                                                          # the one course either clears those sites or leaves them
                for t, r in ((s - sites, q * works), (s, q * (1 - works))) if sites else ((s, q),):
                    out[t] = out.get(t, 0.0) + r
        return out

    def generator(self, z, d):
        Q = np.zeros((len(self.states),) * 2)
        for s in self.states:
            for a in range(self.S):
                if a not in s:
                    Q[self.at[s], self.at[s | {a}]] += z.inflow[a, d] + sum(z.eta[a, b, d] for b in s)
                    continue
                gone = s if z.tell else {b for b in s if self.owner[b] == self.owner[a]} if z.treats == "person" else {a}
                Q[self.at[s], self.at[s - {a}]] += z.rho[a, d] - z.delta[a, d]
                for t, p in self.notice(z, d, s - gone, self.owner[a]).items():
                    Q[self.at[s], self.at[t]] += z.delta[a, d] * p
        return Q - np.diag(Q.sum(1))

    def move(self, chances, years, when):
        x = np.zeros(len(self.states))
        for s, p in chances.items():
            x[self.at[s]] += p
        return dict(zip(self.states, x @ expm(self.Q[when] * years)))

    def met(self, years):
        start = {s: np.prod([p if a in s else 1 - p for a, p in enumerate(self.brought)]) for s in self.states}
        return self.move(start, years, "before")

    def without(self, s, who):
        return frozenset(a for a in s if self.owner[a] != who)

    def treated(self, s, who) -> dict:
        """{state: chance} after every site of the people in `who` has been treated: one course each, which clears every site of theirs
        or none of them (`SiteRates.works`). One state, for certain, where treatment always works."""
        if self.works is None or not any(self.owner[a] in who for a in s):
            return {frozenset(a for a in s if self.owner[a] not in who): 1.0}
        out = {}
        for which in itertools.product((False, True), repeat=len(who)):
            cured = {a for a in s if self.owner[a] in {w for w, ok in zip(who, which) if ok}}
            p = 1.0
            for w, ok in zip(who, which):
                works = self.works[next(b for b in range(self.S) if self.owner[b] == w), self.draw]
                p *= works if ok else 1 - works
            t = frozenset(s - cured)
            out[t] = out.get(t, 0.0) + p
        return out

    def study(self, years, start, looked, visits, treated=None):
        """(chance that one or more are counted, new infections counted) with `looked` (the tested sites of you, of your partner) through the visits. As shares of everyone at
        the start; `self.stayed` is the share who are there at the first visit that is counted."""
        now = self.met(years)
        found = lambda s, who: bool(s & looked[who])
        if start == "negative":
            now = {s: p for s, p in now.items() if not found(s, 0)}
        elif start == "just_treated":
            now = {s: p for s, p in now.items() if found(s, 0)}
        total = sum(now.values())
        # a history: (state, whether the next positive is new, how many have been counted, whether you are still there)
        people = {}
        for s, p in now.items():
            for t, q in (self.treated(s, (0, 1) if treated else (0,)) if start == "just_treated" else {s: 1.0}).items():
                key = (t, start != "followed", 0, True)
                people[key] = people.get(key, 0.0) + p * q / total
        last = 0.0
        for day in visits.days:
            if day == visits.days[len(visits.uncounted)]:
                self.stayed = sum(p for k, p in people.items() if k[3])
            moved = {}
            for key in {key[1:] for key in people}:
                for s, p in self.move({k[0]: p for k, p in people.items() if k[1:] == key}, (day - last) / 365, "during").items():
                    fresh, counted, there = key
                    if there:
                        mine, theirs = found(s, 0), visits.partner_tested and found(s, 1)
                        counted, fresh = counted + (mine and fresh and day not in visits.uncounted), not mine or visits.treats != "nobody" and visits.after_positive == "treated"
                        there = not (mine and visits.leave)
                        if visits.treats == "both" and (mine or theirs):
                            after = self.treated(s, (0, 1))
                        elif visits.treats == "found":
                            after = self.treated(s, tuple(w for w, yes in ((0, mine), (1, theirs)) if yes))
                        else:
                            after = {s: 1.0}
                        if mine != theirs and (visits.notices == "all" or visits.notices == "later" and day > 0):
                            for t, q in after.items():
                                for u, r in self.heard(t, 0 if mine else 1).items():
                                    moved[u, fresh, counted, there] = moved.get((u, fresh, counted, there), 0.0) + p * q * r
                            continue
                        if len(after) > 1 or next(iter(after)) != s:
                            for t, q in after.items():
                                moved[t, fresh, counted, there] = moved.get((t, fresh, counted, there), 0.0) + p * q
                            continue
                    moved[s, fresh, counted, there] = moved.get((s, fresh, counted, there), 0.0) + p
            people, last = moved, day
        return sum(p for k, p in people.items() if k[2]), sum(p * k[2] for k, p in people.items())


CASES = [("women", "chlamydia", ("cervicovaginal",), ("urethral",)), ("men", "gonorrhea", ("urethral", "pharyngeal"), ("cervicovaginal", "rectal")),
         ("msm", "chlamydia", ("urethral", "rectal"), ("rectal",)), ("women", "trichomoniasis", ("cervicovaginal",), ("urethral",)), ("wsw", "gonorrhea", ("any",), ("cervicovaginal",))]


@pytest.mark.parametrize("side,k,yours,theirs", CASES, ids=[f"{c[0]}-{c[1]}" for c in CASES])
def test_a_couple_followed_through_a_studys_visits_is_the_couple_written_out(run, side, k, yours, theirs):
    """Concordance, the share infected on a day, and what is counted at the visits, against `ByHand`: from each start, with each rule for who is
    treated, with and without leaving, the partner tested or not, with notification, with a diagnosis that clears the person, and in the simple calculation."""
    sites = {"you": yours, "partner": theirs}
    plain, notified = couple(side, tests=(200, 300)), couple(side, tests=(150, None), tell=True, together=0.4)
    every_visit = [Visits((0.0, 60.0, 200.0), "followed", "found", False, True), Visits((0.0, 91.0, 182.0), "followed", "nobody"), Visits((40.0, 150.0), "negative", "both", False, True),
                   Visits((40.0, 150.0), "just_treated", "found", True), Visits((30.0, 90.0, 400.0), "just_treated", "both", False, False), Visits((50.0, 220.0), "negative", "nobody", True, True),
                   Visits((0.0, 90.0, 200.0, 290.0), "followed", "found", False, True, 1.0, "negative"), Visits((40.0, 150.0, 260.0), "just_treated", "both", False, True, 1.0, "negative")]
    for which, sc in ((run, plain), (run, notified), (run.variant(treats="person"), plain), (run.simple(), plain)):
        has = readout.tested_sites(run.network, sc, [k], sites)
        first = len(has[k, 0])
        looked = [{int(a) for a in np.flatnonzero(has[k, 0])}, {first + int(a) for a in np.flatnonzero(has[k, 1])}]
        d = 7
        hand = ByHand(which, sc, k, d)
        for years in (None, 0.0, 6.0):
            now = hand.met(sc.partnerships[0].together if years is None else years)
            you, together = (sum(p for s, p in now.items() if all(s & looked[i] for i in who)) for who in ((0,), (0, 1)))
            got = concordance(which, sc, k, sites, years)
            assert close(got["chance"][d], together / you) and close(got["you"][d], you), (years, "concordance")
            assert close(infected(which, sc, k, sites, years)["chance"][d], you), (years, "infected")
        for visits in every_visit:
            hand = ByHand(which, sc, k, d, () if visits.treats == "nobody" else (0, 1) if visits.partner_tested else (0,))
            for treated in (True, False) if visits.start == "just_treated" else (None,):
                got = follow_up(which, sc, k, sites, visits, None if treated is None else float(treated))
                want = hand.study(sc.partnerships[0].together, visits.start, looked, visits, treated)
                assert close((got["ever"][d], got["counted"][d]), want, rtol=1e-8), (visits, treated)
                assert close(got["counted"], got["by_visit"].sum(0)) and np.all(got["ever"] <= got["counted"] * (1 + 1e-12))
                assert np.array_equal(got["counted"], got["by_infection"][k]["counted"])


@pytest.mark.parametrize("side,k,yours,theirs", CASES, ids=[f"{c[0]}-{c[1]}" for c in CASES])
def test_a_couple_who_notify_each_other_is_the_couple_written_out(run, side, k, yours, theirs):
    """The same against `ByHand` with partners who notify each other, the notices from the list of every message: before the study in one way and during it in another,
    of what the visits find or not, by a setting, by numbers and for certain, where a diagnosis clears the site or the person."""
    sites, numbers = {"you": yours, "partner": theirs}, StudyNotification("usual", told=0.7, care=0.45, treated_at_once=0.6)
    every_visit = [Visits((0.0, 60.0, 200.0), "followed", "found", False, True, notices="all"), Visits((0.0, 60.0, 200.0), "followed", "found", False, False, notices="later"),
                   Visits((40.0, 150.0), "just_treated", "found", False, False, notices="later"), Visits((9.0, 150.0, 260.0), "just_treated", "found", True, True, 1.0, "negative", (9.0,), "later"),
                   Visits((40.0, 150.0), "negative", "both", False, True, notices="all"), Visits((0.0, 91.0), "followed", "nobody")]
    d = 7
    for treats in ("site", "person"):
        which = run.variant(treats=treats)
        for before, during in ((Notification("usual"), Notification("usual")), (Notification("poor"), numbers), (numbers, True), (True, False)):
            past = couple(side, tests=(200, 90), tell=before)
            sc = replace(past, name=f"{past.name} during", tell=during)
            has = readout.tested_sites(run.network, sc, [k], sites)
            first = len(has[k, 0])
            looked = [{int(a) for a in np.flatnonzero(has[k, 0])}, {first + int(a) for a in np.flatnonzero(has[k, 1])}]
            now = ByHand(which, past, k, d).met(1.7)
            you, together = (sum(p for s, p in now.items() if all(s & looked[i] for i in who)) for who in ((0,), (0, 1)))
            assert close(concordance(which, past, k, sites)["chance"][d], together / you) and close(infected(which, past, k, sites)["chance"][d], you)
            for visits in every_visit:
                hand = ByHand(which, past, k, d, () if visits.treats == "nobody" else (0, 1) if visits.partner_tested else (0,), sc)
                for treated in (True, False) if visits.start == "just_treated" else (None,):
                    got = follow_up(which, sc, k, sites, visits, None if treated is None else float(treated), before=past)
                    want = np.array(hand.study(1.7, visits.start, looked, visits, treated)) / (hand.stayed if visits.leave else 1)
                    assert close((got["ever"][d], got["counted"][d]), want, rtol=1e-7), (treats, before, during, visits, treated)


def test_the_limits_of_notification_in_the_read_outs(run):
    """Nobody told is nobody notified. With everything sure, a diagnosis that clears the person and treatment that always works it is `tell: true`; where a course can fail,
    `tell: true` is the better of the two, since it is the bound in which the treatment works for everyone. What is found on day 0 is all that "later" leaves out. And of a couple
    in which the partner is notified of what you were found with, you are infected again less often."""
    sites, k, person = {"you": ("cervicovaginal",), "partner": ("urethral",)}, "gonorrhea", run.variant(treats="person", treatment_fails=False)
    sure = couple(tell=StudyNotification("usual", told=1.0, care=1.0, treated_at_once=1.0))
    versions = {name: replace(sure, name=f"{sure.name} {name}", tell=tell) for name, tell in (("nobody", False), ("not told", Notification("usual", told=0.0)), ("all", True), ("usual", Notification("usual")))}
    entry = lambda notices, first=0.0: Visits((first, 60.0, 200.0), "followed", "found", notices=notices)
    counted = lambda which, sc, visits: follow_up(which, sc, k, sites, visits)["counted"]
    for notices in readout.NOTICES:
        assert close(counted(run, versions["not told"], entry(notices)), counted(run, versions["nobody"], entry("none")), rtol=1e-12)
        assert close(counted(person, sure, entry(notices)), counted(person, versions["all"], entry(notices)))
        failing = run.variant(treats="person")
        assert np.all(counted(failing, sure, entry(notices)) > counted(failing, versions["all"], entry(notices)))
    assert np.array_equal(counted(run, versions["usual"], entry("all", 5.0)), counted(run, versions["usual"], entry("later", 5.0)))
    none, later, all_ = (counted(run, versions["usual"], entry(notices)) for notices in readout.NOTICES)
    assert np.all(all_ < later) and np.all(later < none)
    for wrong in (dict(notices="some"), dict(notices="all", treats="nobody")):
        with pytest.raises(ValueError, match="notices"):
            Visits((40.0,), "followed", **wrong)
    with pytest.raises(ValueError, match="care 1.2 is not a chance"):
        StudyNotification("usual", care=1.2)


def test_an_infection_nobody_is_screened_for_is_that_of_a_couple_without_routine_tests(run):
    """`unscreened`: trichomoniasis as if neither had routine tests, and chlamydia with the tests they have."""
    sites, tests = {"you": ("cervicovaginal",), "partner": ("urethral",)}, couple(tests=(100, 150))
    plain, trich = replace(tests, name="no tests", people=couple().people), "trichomoniasis"
    visits = Visits((0.0, 200.0), "followed", "nobody")
    for read in (lambda sc, k, **how: concordance(run, sc, k, sites, **how)["chance"], lambda sc, k, **how: follow_up(run, sc, k, sites, visits, **how)["counted"]):
        assert np.array_equal(read(tests, trich, unscreened=(trich,)), read(plain, trich)) and not close(read(tests, trich), read(plain, trich), rtol=1e-3)
        assert np.array_equal(read(tests, "chlamydia", unscreened=(trich,)), read(tests, "chlamydia"))
    got = infected(run, tests, [trich, "chlamydia"], sites, unscreened=(trich,))["by_infection"]
    assert close(got[trich], infected(run, plain, trich, sites)["chance"]) and close(got["chlamydia"], infected(run, tests, "chlamydia", sites)["chance"])


def test_a_couple_is_the_same_whichever_of_the_two_is_you(run):
    """Both infected, and each of them: the same numbers from either side, in both calculations."""
    sc = couple()
    you, partner = sc.people
    turned = replace(sc, name="turned", people=(replace(partner, name="you"), replace(you, name="partner")))
    hers, his = ("cervicovaginal", "rectal"), ("urethral",)
    for which in (run, run.simple()):
        for k in ("chlamydia", "gonorrhea"):
            a, b = concordance(which, sc, k, {"you": hers, "partner": his}), concordance(which, turned, k, {"you": his, "partner": hers})
            assert close(a["both"], b["both"]) and close(a["you"], b["partner"]) and close(a["partner"], b["you"])


def test_the_counting_agrees_with_couples_simulated_one_by_one(run):
    """Couples lived through event by event, each keeping its list of your test results. New infections are counted from the list when it is
    complete: a positive after a negative or a treatment. For kind C (treated yourself, the partner not) and kind D (an entry test, both tested and treated;
    and nobody treated). Within four standard errors."""
    k, d, sc, sites = "chlamydia", 11, couple("msm", encounters=60.0, partners=(6.0, 9.0), together=0.8), {"you": ("urethral", "rectal"), "partner": ("urethral", "rectal")}
    z = rates_of(run, sc, k)
    owner, eta, rho, inflow = z.owner, z.eta[..., d], z.rho[:, d], z.inflow[:, d]
    brought = np.concatenate([run._carries(sc, k, p)[1][:, d] for p in sc.people])
    looked, rng = [np.array([True, True, False, False, False, False]), np.array([False] * 3 + [True, True, False])], np.random.default_rng(4)
    works = np.ones(len(owner)) if z.works is None else z.works[:, d]
    cured = lambda who: rng.random() < works[np.flatnonzero(owner == who)[0]]   # one course for the person, at every site of theirs

    def live(sick, years):
        while True:
            rates = np.where(sick, rho, inflow + eta @ sick)
            years -= rng.exponential(1 / rates.sum())
            if years < 0:
                return sick
            a = rng.choice(len(rates), p=rates / rates.sum())
            sick[a] = not sick[a]

    def couples(visits, n):
        counts = []
        while len(counts) < n:
            sick = live(rng.random(6) < brought, 0.8)
            results, last = [], 0.0
            if visits.start == "just_treated":
                if not (sick & looked[0]).any():
                    continue
                results = ["treated"]                       # treated, whether or not it works: the counting goes by the study's record
                if cured(0):
                    sick[owner == 0] = False
            for day in visits.days:
                sick, last = live(sick, (day - last) / 365), day
                positive = [(sick & x).any() for x in looked]
                results.append("+" if positive[0] else "-")
                for who in (0, 1) if visits.partner_tested else (0,):
                    if positive[who] and visits.treats == "found":
                        if cured(who):
                            sick[owner == who] = False
                        results += ["treated"] * (who == 0)
            counts.append(sum(b == "+" and a in ("-", "treated") for a, b in zip(results, results[1:])))
        return np.array(counts)

    for visits, treated in ((Visits((50.0, 170.0), "just_treated"), 0.0), (Visits((0.0, 120.0, 240.0, 360.0), "followed", "found", False, True), None), (Visits((0.0, 60.0, 120.0, 180.0), "followed", "nobody"), None)):
        got, counts = follow_up(run, sc, k, sites, visits, treated), couples(visits, 2500)
        for want, x in ((got["ever"][d], counts > 0), (got["counted"][d], counts)):
            assert 0.02 < want and abs(x.mean() - want) < 4 * x.std() / np.sqrt(len(x)), (visits, want, x.mean())


# ------------------------------------------------------------------------------------------------------------------
# Cases with a known answer
# ------------------------------------------------------------------------------------------------------------------

def test_where_nothing_passes_between_the_two_each_is_alone(run):
    """Without transmission in the couple the partner's infection has nothing to do with yours, each follows the closed form of one site, a day-old couple
    carries what the two brought, and nobody is infected again by an untreated partner: with treatment that always works nobody is counted at all, and where a course
    can fail it is those whose own treatment on the first day failed, found still infected at a visit."""
    sites = {"you": ("cervicovaginal",), "partner": ("urethral",)}
    apart = couple(encounters=1e-9)
    z = run.site_rates(apart, "trichomoniasis")
    brought = [run._carries(apart, "trichomoniasis", p)[1][0] for p in apart.people]
    for years in (0.0, 0.3, 1.7, 20.0):
        got = concordance(run, apart, "trichomoniasis", sites, years)
        for i, name in enumerate(("you", "partner")):
            fast = z.inflow[i] + z.rho[i]
            assert close(got[name], z.inflow[i] / fast + (brought[i] - z.inflow[i] / fast) * np.exp(-fast * years), rtol=1e-6), (years, name)
        assert close(got["chance"], got["partner"], rtol=1e-6)
    alone = couple(encounters=1e-9, partners=(0.0, 2.0))
    visits, y = Visits((90.0, 180.0), "just_treated"), run.site_rates(alone, "chlamydia")
    assert follow_up(run.variant(treatment_fails=False), alone, "chlamydia", sites, visits, partners_treated=0.0)["ever"].max() < 1e-9
    again = follow_up(run, alone, "chlamydia", sites, visits, partners_treated=0.0)
    assert close(again["ever"], (1 - y.works[0]) * np.exp(-y.rho[0] * 90 / 365), rtol=1e-5)


def test_where_everything_passes_the_two_are_infected_together(run):
    """With so many encounters that an infection passes at once, one infected site each: the partner is infected whenever you are, and you are found infected
    again as often as the partner, untreated, still has it. That is one infection held by two people: it ends only when both are clear at once, so nearly never."""
    sites, sc = {"you": ("cervicovaginal",), "partner": ("urethral",)}, couple(encounters=2e4, condoms=0.0, partners=(0.0, 0.0))
    assert concordance(run, sc, "trichomoniasis", sites)["chance"].min() > 0.98
    assert follow_up(run, sc, "trichomoniasis", sites, Visits((90.0,), "just_treated"), partners_treated=0.0)["ever"].min() > 0.95
    # with both treated and nobody from outside there is nothing left to catch, unless one of the two courses of treatment failed: then it is held by both again
    visits = Visits((90.0,), "just_treated")
    cured = follow_up(run.variant(treatment_fails=False), sc, "trichomoniasis", sites, visits, partners_treated=1.0)
    assert not cured["ever"].any() and not cured["counted"].any()
    left = follow_up(run, sc, "trichomoniasis", sites, visits, partners_treated=1.0)["ever"]
    fails = 1 - np.prod(run.site_rates(sc, "trichomoniasis").works, axis=0)      # one site each, so one course each
    assert np.all(left <= fails + 1e-12) and np.all(left > 0.95 * fails)


def made_up(eta, rho, inflow, owner, D=2):
    S = len(owner)
    wide = lambda x: np.repeat(np.array(x, float)[..., None], D, axis=-1)
    return SiteRates(n=2, tell=False, treats="site", owner=np.array(owner), eta=wide(eta), rho=wide(rho), delta=np.zeros((S, D)), inflow=wide(inflow),
                     prior=np.zeros((S, D)), age=np.array([[np.nan, 1.0], [1.0, np.nan]]), start=np.zeros((S, D)))


def walked(rates, yours, theirs, start, visits):
    """`readout._walk` on made-up rates, from one certain set of infected sites."""
    found = {("k", i): np.array(x, bool) for i, x in enumerate((yours, theirs))}
    states = readout._States(rates, found, "k")
    weights = np.zeros((len(states.m), rates.D))
    weights[sum(1 << a for a in start)] = 1.0
    return readout._walk(rates, states, weights, visits)


def test_a_positive_test_counts_only_after_a_negative_or_a_treatment():
    """An infection that comes at once and never ends. Without treatment it is counted once, however often it is found, and not at all if it was there at an
    entry test. Treated each time, every positive test counts. With an end so fast that every test is negative, nothing does."""
    days = (0.0, 100.0, 200.0, 300.0)
    lasts = made_up([[0, 0], [0, 0]], [1e-12, 1e-12], [1e4, 0], [0, 1])
    count = lambda rates, sick, **how: walked(rates, [1], [1], sick, Visits(days, **how))["by_visit"][:, 0]
    assert close(count(lasts, [], start="followed", treats="nobody"), [0, 1, 0, 0], rtol=0, atol=1e-6)        # negative at entry, then one infection going on
    assert close(count(lasts, [0], start="followed", treats="nobody"), [0, 0, 0, 0], rtol=0, atol=1e-6)       # there at entry: never new
    assert close(count(lasts, [0], start="followed", treats="found"), [0, 1, 1, 1], rtol=0, atol=1e-6)        # treated at entry and each time
    assert close(count(lasts, [], start="negative", treats="found", leave=True), [0, 1, 0, 0], rtol=0, atol=1e-6)
    # where a negative test has to come in between, treatment or not, it is counted once too, and after a treatment at the start the first one is new
    apart = dict(treats="found", after_positive="negative")
    assert close(count(lasts, [], start="followed", **apart), [0, 1, 0, 0], rtol=0, atol=1e-6) and close(count(lasts, [0], start="followed", **apart), [0, 0, 0, 0], rtol=0, atol=1e-6)
    assert close(count(lasts, [], start="just_treated", **apart), [0, 1, 0, 0], rtol=0, atol=1e-6)
    assert close(count(made_up([[0, 0], [0, 0]], [1e6, 1e6], [1.0, 0], [0, 1]), [], start="followed", treats="nobody"), [0, 0, 0, 0], rtol=0, atol=1e-4)
    once = walked(lasts, [1], [1], [], Visits(days, "followed", "nobody"))
    assert close(once["ever"], 1.0, atol=1e-6) and close(once["at_risk"][:, 0], [0, 1, 0, 0], rtol=0, atol=1e-6) and close(once["still"], 1.0)


def test_an_infection_at_a_site_that_is_not_tested_is_not_counted_and_is_passed_on_and_treatment_clears_it():
    """You carry it at a second site, which nobody tests and from which only your partner catches it, and from them your first site does. With the way to your partner shut nothing
    is ever found. With it open it is. Once you are found and treated, the second site is clear as well: with the partner treated too, that is the end of it."""
    # sites: yours 0 (tested) and 1, your partner's 2. Hazards into the row from the column
    way = lambda out: [[0, 0, 500.0], [0, 0, 0], [0, out, 0]]
    never, entry = [1e-12] * 3, Visits((0.0, 100.0, 200.0), "followed", "found", False, True)
    shut, opened = (walked(made_up(way(out), never, [0, 0, 0], [0, 0, 1]), [1, 0], [1], [1], entry) for out in (0.0, 500.0))
    assert not shut["by_visit"].any() and close(opened["by_visit"][:, 0], [0, 1, 0], rtol=0, atol=1e-6)
    # the partner not treated: they infect you again each time
    assert close(walked(made_up(way(500.0), never, [0, 0, 0], [0, 0, 1]), [1, 0], [1], [1], replace(entry, partner_tested=False))["by_visit"][:, 0], [0, 1, 1], rtol=0, atol=1e-6)


def test_partners_treated_are_a_mixture_and_several_infections_are_put_together(run):
    """The figure at a share of partners treated is the straight mixture of the two cases; for several infections the new ones add up, and someone who leaves at the
    first is not there to be counted for another. An infection you were not treated for starts from your being free of it."""
    sites, sc, ks = {"you": ("cervicovaginal",), "partner": ("urethral",)}, couple(), ["chlamydia", "gonorrhea"]
    stays, leaves = Visits((40.0, 130.0), "just_treated"), Visits((40.0, 130.0), "just_treated", leave=True)
    for visits in (stays, leaves):
        all_, none, some = (follow_up(run, sc, ks, sites, visits, share) for share in (1.0, 0.0, 0.3))
        for name in ("ever", "counted", "by_visit"):
            assert close(some[name], 0.3 * all_[name] + 0.7 * none[name])
        assert close(some["ever"], mixture([all_["ever"], none["ever"]], [30, 70])) and np.all(none["ever"] > all_["ever"])
    a, b = (follow_up(run, sc, k, sites, leaves, 0.0)["by_visit"] for k in ks)
    left = follow_up(run, sc, ks, sites, leaves, 0.0)
    assert close(left["counted"], a[0] + b[0] + a[1] * (1 - b[0]) + b[1] * (1 - a[0]))
    assert close(left["ever"], 1 - (1 - a.sum(0)) * (1 - b.sum(0)))
    # with an entry test, an old infection of either kind ends the follow-up and nothing is counted
    entry = Visits((0.0, 60.0, 200.0), "followed", leave=True)
    got, there = follow_up(run, sc, ks, sites, entry), 1.0           # `there`: neither found so far, after day 0, 60 and 200
    for k in ks:
        _, new_60, new_200 = follow_up(run, sc, k, sites, entry)["by_visit"]
        free = 1 - infected(run, sc, k, sites)["chance"]
        there = there * np.array([free, free - new_60, free - new_60 - new_200])
    assert close(got["ever"], there[0] - there[2], rtol=1e-8) and np.all(got["ever"] < got["counted"])
    alone = [got["by_infection"][k]["ever"] for k in ks]
    assert np.all(1 - (1 - alone[0]) * (1 - alone[1]) > got["counted"])      # what each gives alone, put together, is more than can be counted
    one, other = (follow_up(run, sc, k, sites, stays, 0.0) for k in ks)
    got = follow_up(run, sc, ks, sites, stays, 0.0)
    assert close(got["counted"], one["counted"] + other["counted"]) and close(got["ever"], 1 - (1 - one["ever"]) * (1 - other["ever"]))
    first = follow_up(run, sc, ks, sites, stays, 0.0, index="chlamydia")
    assert close(first["by_infection"]["chlamydia"]["ever"], one["ever"])
    assert close(first["by_infection"]["gonorrhea"]["ever"], follow_up(run, sc, "gonorrhea", sites, Visits(stays.days, "negative"))["ever"])
    on_a_day = infected(run, sc, ks, sites)
    assert close(on_a_day["chance"], 1 - np.prod([1 - x for x in on_a_day["by_infection"].values()], axis=0))
    assert ratio([1.0, 0.0, 2.0], [0.0, 0.0, 4.0]).tolist()[::2] == [np.inf, 0.5] and np.isnan(ratio([0.0], [0.0])[0])


def test_visits_without_tests_are_the_sum_over_which_visits_had_them(run):
    """With tests made at 0.8 of the visits the figures are those of every pattern of visits with and without tests, each by its chance, against the couple written
    out: from an entry test, after a treatment, with people who leave, and where only a negative test makes the next positive new. New infections of several kinds add up,
    and the two figures that would need to know which visits were missed for both are refused."""
    sc, k, sites, d = couple(tests=(200, None)), "chlamydia", {"you": ("cervicovaginal",), "partner": ("urethral",)}, 5
    first = len(readout.tested_sites(run.network, sc, [k], sites)[k, 0])
    looked = [{0}, {first}]
    for visits, treated in ((Visits((0.0, 90.0, 200.0), "followed", "found", False, True, 0.8), None), (Visits((40.0, 150.0, 300.0), "just_treated", "found", True, False, 0.8), False),
                            (Visits((0.0, 90.0, 200.0), "followed", "found", False, True, 0.8, "negative"), None)):
        hand, want = ByHand(run, sc, k, d, (0, 1) if visits.partner_tested else (0,)), np.zeros(2)
        for made in itertools.product((True, False), repeat=3):
            days = tuple(day for day, there in zip(visits.days, made) if there)
            if days:
                want += 0.8 ** len(days) * 0.2 ** (3 - len(days)) * np.array(hand.study(1.7, visits.start, looked, replace(visits, days=days, share_tested=1.0), treated))
        got = follow_up(run, sc, k, sites, visits, None if treated is None else float(treated))
        assert close((got["ever"][d], got["counted"][d]), want, rtol=1e-8), visits
        every_time = follow_up(run, sc, k, sites, replace(visits, share_tested=1.0), None if treated is None else float(treated))
        assert np.all(got["counted"] < every_time["counted"])
        assert close(got["by_infection"][k]["at_risk"][0], 0.8 * every_time["by_infection"][k]["at_risk"][0])
    ks, visits = ["chlamydia", "gonorrhea"], Visits((0.0, 90.0), "followed", share_tested=0.8)
    both_of_them = follow_up(run, sc, ks, sites, visits)
    assert close(both_of_them["counted"], sum(follow_up(run, sc, k, sites, visits)["counted"] for k in ks)) and np.isnan(both_of_them["ever"]).all()
    with pytest.raises(ValueError, match="visits without tests, with several infections"):
        follow_up(run, sc, ks, sites, replace(visits, leave=True))


def test_what_a_test_of_cure_finds_is_not_counted_and_whoever_it_takes_out_is_in_no_share(run):
    """A first visit whose findings the study doesn't count. Positives leave there, and the figures are per person still in the study at the next visit: against the couple written out, with partners
    treated, not treated, and a mixture of the two, whose weights are the people who stayed. For two infections nobody stays who had either. Without leaving, the positives are
    treated, and nothing found that day is counted. The figure is lower than with that visit left out, because the quickest infections are gone."""
    sc, k, sites, d = couple(tests=(200, None)), "chlamydia", {"you": ("cervicovaginal",), "partner": ("urethral",)}, 5
    looked = [{0}, {len(readout.tested_sites(run.network, sc, [k], sites)[k, 0])}]
    for leave in (True, False):
        visits, hand = Visits((7.0, 40.0, 130.0), "just_treated", "found", leave, uncounted=(7.0,)), ByHand(run, sc, k, d, (0,))
        raw, stayed = {}, {}
        for treated in (True, False):
            raw[treated], stayed[treated] = np.array(hand.study(1.7, "just_treated", looked, visits, treated)), hand.stayed
        assert (stayed[False] < 0.99) == leave and stayed[False] <= stayed[True] + 1e-9   # both are 1 where nobody leaves, to rounding
        for share in (1.0, 0.4, 0.0):
            got, there = follow_up(run, sc, k, sites, visits, share), share * stayed[True] + (1 - share) * stayed[False]
            assert close((got["ever"][d], got["counted"][d]), (share * raw[True] + (1 - share) * raw[False]) / there, rtol=1e-8), (leave, share)
            assert not got["by_visit"][0].any() and close(got["counted"], got["by_visit"].sum(0)) and np.array_equal(got["counted"], got["by_infection"][k]["counted"])
            assert not got["by_infection"][k]["at_risk"][0].any() and (not leave or close(got["by_infection"][k]["at_risk"][1], 1.0))
    ks, visits = ("chlamydia", "gonorrhea"), Visits((7.0, 40.0, 130.0), "just_treated", "found", True, uncounted=(7.0,))
    one, other = (follow_up(run, sc, k, sites, visits, 0.0) for k in ks)
    both_, by_visit = follow_up(run, sc, ks, sites, visits, 0.0), [one["by_visit"], other["by_visit"]]
    assert close(both_["ever"], 1 - (1 - one["ever"]) * (1 - other["ever"]))
    assert close(both_["counted"], by_visit[0][1] + by_visit[1][1] + by_visit[0][2] * (1 - by_visit[1][1]) + by_visit[1][2] * (1 - by_visit[0][1]))
    for k, alone in zip(ks, (one, other)):                      # one infection's own figures are per person who didn't leave for that one
        assert all(close(both_["by_infection"][k][name], alone["by_infection"][k][name]) for name in ("ever", "by_visit", "at_risk", "counted")), k
    assert np.all(one["ever"] < follow_up(run, sc, ks[0], sites, Visits((40.0, 130.0), "just_treated", "found", True), 0.0)["ever"])
    for wrong in ((40.0,), (7.0, 130.0), (7.0, 40.0, 130.0), [7.0]):
        with pytest.raises(ValueError, match="uncounted"):
            Visits((7.0, 40.0, 130.0), "just_treated", uncounted=wrong)


def test_two_groups_that_differ_since_the_first_day_have_one_past(run):
    """`before`: the couple until the study's first day. What an untreated partner carries then is the same in both groups, and only what follows differs: against the couple written out. So someone who has had
    outside partners since the treatment is found infected again more often than someone who has had none, in every draw and at any share of partners treated. With outside
    partners all along it can be less often: their own infection then says less about the partner's (women with women, gonorrhea, half of the partners treated)."""
    sites, visits, d = {"you": ("cervicovaginal",), "partner": ("cervicovaginal",)}, Visits((53.0, 131.0), "just_treated", "found"), 5
    past = couple("wsw", partners=(0.9, 1.7), encounters=71.0)
    none, some = (replace(past, name=f"{past.name} {n}", people=(replace(past.people[0], partners=n), past.people[1])) for n in (0.0, 2.7))
    looked = [{0}, {len(readout.tested_sites(run.network, past, ["gonorrhea"], sites)["gonorrhea", 0])}]
    for treated in (True, False):
        want = ByHand(run, past, "gonorrhea", d, (0,), some).study(1.7, "just_treated", looked, visits, treated)
        got = follow_up(run, some, "gonorrhea", sites, visits, float(treated), before=past)
        assert close((got["ever"][d], got["counted"][d]), want, rtol=1e-8)
    for k in ("chlamydia", "gonorrhea"):
        for share in (0.0, 0.5, 0.9):
            since = ratio(*(follow_up(run, x, k, sites, visits, share, before=past)["counted"] for x in (some, none)))
            assert np.all(since > 1), (k, share)
    always = ratio(*(follow_up(run, x, "gonorrhea", sites, visits, 0.5)["counted"] for x in (some, none)))
    assert np.median(always) < 0.95
    assert all(np.array_equal(follow_up(run, some, "gonorrhea", sites, visits, 0.5)[name], follow_up(run, some, "gonorrhea", sites, visits, 0.5, before=some)[name]) for name in ("ever", "counted"))
    with pytest.raises(ValueError, match="not the same two people"):
        follow_up(run, some, "gonorrhea", sites, visits, 0.5, before=couple("wsw", encounters=70.0))


def test_the_studys_visits_take_the_place_of_routine_tests(run):
    """Someone the study tests and treats has no routine tests of their own during it; before the first day they do. The chain written out
    agrees with that, and not with routine tests going on. Where the study treats nobody they do go on. A routine that is a name can't have its tests taken out."""
    sites, k, often, d = {"you": ("cervicovaginal",), "partner": ("urethral",)}, "chlamydia", couple(tests=(30, 30)), 3
    looked = [{0}, {3}]
    for treats, right, wrong in (("found", (0, 1), ()), ("nobody", (), (0, 1))):
        visits = Visits((0.0, 180.0, 360.0), "followed", treats, False, True)
        got = follow_up(run, often, k, sites, visits)["counted"][d]
        by_hand = lambda untested: ByHand(run, often, k, d, untested).study(1.7, "followed", looked, visits)[1]
        assert close(got, by_hand(right)) and not close(got, by_hand(wrong), rtol=0.02)
    named = replace(often, name="by a name", people=(replace(often.people[0], routine="annual"), often.people[1]))
    with pytest.raises(ValueError, match="written as pieces"):
        follow_up(run, named, k, sites, Visits((0.0, 180.0), "followed"))


# ------------------------------------------------------------------------------------------------------------------
# Infections that last, and HPV
# ------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("side", ["women", "men", "msm"])
def test_the_chance_from_a_known_partner_is_the_closed_form(run, side):
    """Herpes at a constant hazard h: 1 - exp(-h T), whatever the years together, and 100 h new infections per 100 couple-years. HIV on treatment, suppressed or not with
    a known share, given that nothing has happened so far. None from a suppressed partner. For a year it is the part of the headline that comes from the group."""
    hsv2 = couple(side, status=Status(hsv2="positive"))
    h = run.group_rates(hsv2, "hsv2").eta[0, 1]
    for years in (0.4, 1.0, 3.5):
        got = known_partner(run, hsv2, years)
        assert close(got["chance"], -np.expm1(-h * years)) and close(got["rate"], 100 * h) and close(got["rate"], -100 * np.log1p(-got["chance"]) / years)
        new = run.parts(hsv2)["new"]["hsv2"]
        assert close(got["any_source"], -np.expm1(-(h + new) * years)) and new.min() > 0
    assert close(known_partner(run, hsv2, 1.0)["chance"], -np.expm1(-run.parts(hsv2)["group"]["hsv2"]))
    treated, T0, T = couple(side, status=Status(hiv="on_treatment"), together=2.0), 2.0, 1.3
    h, s = run.group_rates(treated, "hiv", ((1, "untreated"),)).eta[0, 1], run.network.g("hiv_on_treatment_suppressed_share", "hiv", "2026")
    so_far = (1 - s) * np.exp(-h * T0)
    assert close(known_partner(run, treated, T)["chance"], so_far * -np.expm1(-h * T) / (s + so_far), rtol=1e-7)
    assert not known_partner(run, couple(side, status=Status(hiv="suppressed")), T)["rate"].any()
    with pytest.raises(ValueError, match="known to have herpes or HIV"):
        known_partner(run, couple(side), 1.0)


def test_hpv_within_a_year_is_the_headline_and_grows_with_the_follow_up(run):
    """Kind F for one year is the run's own figure for HPV, in both calculations; newer couples have more of it than older ones."""
    young, old = couple(together=0.3, partners=(0.0, 0.0)), couple(together=8.0, partners=(0.0, 0.0))
    for which in (run, run.simple()):
        for sc in (young, old, couple("msm"), couple("wsw")):
            assert close(hpv(which, sc, 1.0)["chance"], which.risk(sc)["hpv"], rtol=1e-12)
        assert np.all(hpv(which, young, 2.0)["chance"] > hpv(which, young, 1.0)["chance"]) and np.all(hpv(which, young, 1.0)["chance"] > hpv(which, old, 1.0)["chance"])
    got = both(run, lambda r: hpv(r, young, 2.0)["chance"])
    assert set(got) == {"network", "simple"} and close(got["simple"], hpv(run.simple(), young, 2.0)["chance"])
    with pytest.raises(ValueError, match="network calculation"):
        both(run.simple(), lambda r: None)


# ------------------------------------------------------------------------------------------------------------------
# What is refused, and which inputs were read
# ------------------------------------------------------------------------------------------------------------------

def test_a_site_the_person_does_not_have_is_an_error(run):
    """And so is an infection that no tested site can show, a name for someone else's test, an infection that is not curable, and a scenario that is no couple."""
    sc, man = couple(), couple("men")
    ask = lambda sc, k, **sites: infected(run, sc, k, sites)
    for wrong, match in ((lambda: ask(sc, "chlamydia", you=["cervicovaginal", "urethral"]), "women. has no site .'urethral'."), (lambda: ask(man, "chlamydia", you=["rectal"]), "no site the model has"),
                         (lambda: ask(sc, "syphilis", you=["cervicovaginal"]), "syphilis at no site"), (lambda: ask(sc, "chlamydia", you=["any"]), "no site the model has"),
                         (lambda: ask(sc, "chlamydia", partner=["urethral"]), "'you' and 'partner'"), (lambda: ask(sc, "chlamydia", you="cervicovaginal"), "not a list of names"),
                         (lambda: ask(sc, "hsv2", you=["any"]), "not curable"), (lambda: ask(couple("msm"), "trichomoniasis", you=["urethral"]), "not curable"),
                         (lambda: concordance(run, sc, "chlamydia", {"you": ["cervicovaginal"]}), "partner was tested"),
                         (lambda: infected(run, sc, "chlamydia", {"you": ["cervicovaginal"]}, -1), "years since the couple met"),
                         (lambda: follow_up(run, sc, "chlamydia", {"you": ["cervicovaginal"]}, Visits((9.0,), "just_treated")), "partners_treated"),
                         (lambda: follow_up(run, sc, "chlamydia", {"you": ["cervicovaginal"]}, Visits((9.0,), "negative", partner_tested=True)), "at which sites"),
                         (lambda: hpv(run, Scenario("alone", "", "het", (sc.people[0],)), 1.0), "two people")):
        with pytest.raises(ValueError, match=match):
            wrong()
    # blood finds syphilis, a swab the others
    got = readout.tested_sites(run.network, couple("msm"), ["chlamydia", "syphilis"], {"you": ["rectal", "any"]})
    assert got["chlamydia", 0].tolist() == [False, True, False] and got["syphilis", 0].tolist() == [True]
    for days, how in (((), {}), ((3.0, 2.0), {}), ((-1.0,), {}), ((1.0,), {"treats": "all"}), ((1.0,), {"leave": 1}), ((1.0,), {"share_tested": 0}), ((1.0,), {"share_tested": 1.1}), ((1.0,), {"after_positive": "never"})):
        with pytest.raises(ValueError, match="Visits"):
            Visits(days, "negative", **how)
    assert every(91, 365) == (91.0, 182.0, 273.0, 364.0) and every(100, 300, first=0) == (0.0, 100.0, 200.0, 300.0)


def test_the_inputs_of_a_situation_are_the_rows_the_model_reads(run):
    """Asked infection by infection, the rows are together those that a network of its own notes as consulted when it solves the population and evaluates the couple. A row
    of another infection is not among one infection's, unless its multiplier is borrowed (chlamydia among WSW). Nothing the run holds changes."""
    ds = run.network.ds
    for side, ks in (("women", ("chlamydia", "gonorrhea", "syphilis", "trichomoniasis", "hpv9v", "hpv_other", "hsv2", "hiv", "hbv")), ("wsw", ("chlamydia",))):
        sc = couple(side, tests=(365, None))
        run.add(sc)
        before = list(run.network.model.draws.used)
        table = inputs(run, sc, [k for k in ks if k != "hbv"])
        assert list(run.network.model.draws.used) == before
        about = {k for i in table.row for k in ds.rows[i]["pathogen"].split(";")} - {"all"}
        if side == "wsw":
            assert {"trichomoniasis", "hsv2", "chlamydia"} <= about
            continue
        fresh = Network(ds, NetOptions(n_draws=4))
        again = ScenarioRun(fresh, {sc.name: sc})
        again.risk(sc), again.simple().risk(sc)
        harm = [i for i in fresh.model.draws.used if "qaly" in ds.rows[i]["param_id"] or ds.rows[i]["group"] in ("harm", "qaly")]
        full = set(fresh.model.draws.used) - set(harm)
        missed = {ds.row_label(i) for i in full - set(table.row) if ds.rows[i]["pathogen"] != "hbv"}
        assert not {x for x in missed if "hbv" not in x and "vaccin" not in x}, missed
        only = inputs(run, sc, "chlamydia")
        assert all("chlamydia" in ds.rows[i]["pathogen"].split(";") or ds.rows[i]["pathogen"] == "all" for i in only.row)
        assert set(only.row) == set(table.row[[("chlamydia" in x) for x in table.infections]])
        acts = only[only.param_id == "per_act"]
        assert len(acts) and acts.couple.all() and only[only.param_id.str.startswith("activity_share")].population.all()
        cited = readout.cited(only)
        assert set(cited) <= set(ds.sources) and any("per_act | chlamydia" in x for x in cited["althaus2012"]) if "althaus2012" in cited else True
    assert list(run.network.model.draws.used) == before


# ------------------------------------------------------------------------------------------------------------------
# The file of the studies' figures. Every study in it here is invented
# ------------------------------------------------------------------------------------------------------------------

def field(value, how="printed", source="paper", **more):
    return {"value": value, "from": source, "how": how, **more}


def person_field(kind, partners, before, tests=None, **more):
    return {"kind": kind, "side": {"woman": "women", "wsw": "women"}.get(kind, "men"), "partners": field(partners), "partners_before": field(before), "testing_interval_days": field(tests), "condoms_outside": field("realistic"),
            "vaccines": field([]), "prep": field("none"), "doxypep": field(False), "status": field({}), **more}


def made_up_file():
    """An invented study of each kind, with invented numbers that are nobody's."""
    situation = {"system": "het", "couple_began": "established", "encounters_a_year": field(40), "condoms_in_couple": field(0.17, as_reported=0.2), "together_years": field(1.5), "tell": {"before": "none", "during": "none", "from": "paper", "how": "invented"},
                 "people": {"woman": person_field("woman", 0.4, 2), "man": person_field("man", 0.6, 3)}, "repeats": {"encounters_a_year": [20, 80], "partners": {"woman": [0.2, 5], "man": [0.3, 5]}}}
    known = {**situation, "people": {"woman": person_field("woman", 0, 2), "man": person_field("man", 0.6, 3, status=field({"hsv2": "positive"}))}}
    men = {**situation, "system": "msm", "people": {"a": person_field("msm", 3, 6, 100), "b": person_field("msm", 2, 7, 100)}, "repeats": {"partners": {"a": [1.5, 5], "b": [1, 5]}}}
    observed = lambda value, low, high: {"value": value, "low": low, "high": high, "interval": "invented"}
    comparison = lambda id, kind, quantity, infections, you, figure, **more: {"id": id, "kind": kind, "quantity": quantity, "infections": infections, "you": you, "role": "test", "rule": 9, "reason": "invented",
                                                                             "situation": "main", "observed": figure, **more}
    woman, both_sexes, own = [{"person": "woman", "weight": 1}], [{"person": "woman", "weight": 30}, {"person": "man", "weight": 10}], lambda n: {"partners": field(n, source="group")}
    swabs = {"woman": {"sampled": ["swab"], "model_sites": ["cervicovaginal"]}, "man": {"sampled": ["urine"], "model_sites": ["urethral"]}}
    visits = {"test_days": [40, 160], "treats": "found", "leave": True, "partner_tested": False, "tests": "twice", **swabs}
    sites = {"woman": ["cervicovaginal"], "man": ["urethral"]}
    return {"status": "invented", "candidates": [
        {"id": "x1", "study": "Nobody 1900", "listed": "no figures"}, {"id": "x2", "study": "Nobody 1901", "not_read": "no copy"},
        {"id": "s1", "study": "Nobody 1902", "visits": visits, "start": {"you": "just_treated"}, "situations": {"main": situation, "known": known}, "comparisons": [
            comparison("a", "A", "rate", ["hsv2"], woman, observed(5, 2, 9), read={"years": 1.2}) | {"situation": "known"},
            comparison("b", "B", "concordance", ["chlamydia"], both_sexes, observed(0.5, 0.4, 0.6), read={"sites": sites}),
            comparison("c", "C", "difference", ["chlamydia", "gonorrhea"], woman, observed(0.1, -0.1, 0.2), read={"sites": {"woman": ["cervicovaginal"]}}, index_infection=["chlamydia"],
                       groups={"group": {"name": "fewer", "share_of_partners_treated": 0.3}, "against": {"name": "more", "share_of_partners_treated": 0.8}}),
            comparison("d", "D", "ratio", ["chlamydia"], woman, observed(2, 1, 4), read={"sites": {"woman": ["cervicovaginal"]}}, repeats={"partners_of_the_group": [1, 5]},
                       groups={"group": {"name": "has", "share_of_partners_treated": 0.6, "set": {"you": own(2)}}, "against": {"name": "none", "share_of_partners_treated": 0.6, "set": {"you": own(0)}}}),
            comparison("e", "E", "ratio", ["trichomoniasis", "chlamydia"], both_sexes, observed(2, 1, 4), read={"sites": sites}, repeats={"partners_of_the_group": [1, 5]},
                       groups={"group": {"name": "has", "set": {"other": own(2)}}, "against": {"name": "none", "set": {"other": own(0)}}}),
            comparison("f", "F", "ratio", ["hpv9v", "hpv_other"], woman, observed(3, 1, 9), read={"years": 0.5},
                       groups={"group": {"name": "newer", "set": {"couple": {"together_years": field(0.6, source="group")}}}, "against": {"name": "older", "set": {"couple": {"together_years": field(4, source="group")}}}}),
            comparison("shut", "C", "difference", ["chlamydia"], woman, observed(0.1, 0, 0.2), blocked="invented"),
            comparison("none", "E", "ratio", ["chlamydia"], woman, observed(None, None, None)) | {"role": "listed"}]},
        {"id": "s2", "study": "Nobody 1903", "visits": {"test_days": [0, 100, 200], "treats": "found", "leave": False, "partner_tested": True, "a": {"model_sites": ["rectal", "urethral", "any"]}, "b": {"model_sites": ["rectal", "any"]}},
         "start": {"you": "followed"}, "situations": {"main": men}, "comparisons": [
            comparison("m", "D", "ratio", ["chlamydia", "syphilis"], [{"person": "b", "weight": 1}], observed(2, 1, 4), read={"sites": {"a": ["rectal", "any"], "b": ["rectal", "any"]}},
                       groups={"group": {"name": "has", "set": {"b": own(2)}}, "against": {"name": "none", "set": {"b": own(0)}}})]}]}


def loaded(run, tmp_path, raw):
    path = tmp_path / "targets.yaml"
    path.write_text(yaml.safe_dump(raw, sort_keys=False))
    return {t.id: t for t in load_targets(run.network.ds, path)}


def test_a_file_of_figures_is_read_into_situations_and_each_kind_gives_its_quantity(run, tmp_path):
    """One invented comparison of each kind: the situation, the groups, the weights and the repeats are the ones written down, and the model's value is what the read-out for that kind
    gives when it is called by hand."""
    t = loaded(run, tmp_path, made_up_file())
    assert list(t) == ["a", "b", "c", "d", "e", "f", "shut", "none", "m"]
    main = lambda key, group=0, you=0: t[key].groups()[group][2][you][2]
    her, him = main("b"), main("b", you=1)
    assert [p.side for p in her.people] == ["women", "men"] == [p.side for p in him.people][::-1] and [p.partners for p in her.people] == [0.4, 0.6] == [p.partners for p in him.people][::-1]
    assert (her.partnerships[0].encounters, her.partnerships[0].condoms, her.partnerships[0].together, her.people[1].partners_before) == (40, 0.17, 1.5, 3)
    sites = {"you": ["cervicovaginal"], "partner": ["urethral"]}
    his = {"you": sites["partner"], "partner": sites["you"]}
    value = lambda key, **how: model_value(run, t[key], **how)
    assert close(value("a")["value"], known_partner(run, main("a"), 1.2)["rate"])
    assert close(value("b")["value"], (30 * concordance(run, her, "chlamydia", sites)["chance"] + 10 * concordance(run, him, "chlamydia", his)["chance"]) / 40)
    twice = Visits((40.0, 160.0), "just_treated", "found", True)
    c = [follow_up(run, main("c", i), ["chlamydia", "gonorrhea"], {"you": ["cervicovaginal"]}, twice, share, index="chlamydia")["ever"] for i, share in enumerate((0.3, 0.8))]
    assert close(value("c")["value"], c[0] - c[1]) and np.median(value("c")["value"]) > 0
    d = [follow_up(run, main("d", i), "chlamydia", {"you": ["cervicovaginal"]}, twice, 0.6)["counted"] for i in (0, 1)]
    assert close(value("d")["value"], d[0] / d[1]) and [main("d", i).people[0].partners for i in (0, 1)] == [2, 0]
    e = [mixture([infected(run, main("e", i, you), ["trichomoniasis", "chlamydia"], x)["chance"] for you, x in ((0, sites), (1, his))], [30, 10]) for i in (0, 1)]
    assert close(value("e")["value"], e[0] / e[1]) and close(value("e")["group"], e[0]) and [main("e", 0, you).people[1].partners for you in (0, 1)] == [2, 2]
    f = [hpv(run, main("f", i), 0.5)["chance"] for i in (0, 1)]
    assert close(value("f")["value"], f[0] / f[1]) and [main("f", i).partnerships[0].together for i in (0, 1)] == [0.6, 4]
    entry = Visits((0.0, 100.0, 200.0), "followed", "found", False, True)
    m = [follow_up(run, main("m", i), ["chlamydia", "syphilis"], {"you": ["rectal", "any"], "partner": ["rectal", "any"]}, entry)["counted"] for i in (0, 1)]
    assert close(value("m")["value"], m[0] / m[1]) and [p.partners for p in main("m").people] == [2, 3]
    # what is run again beside it
    assert t["d"].variants == ("main", "encounters_low", "encounters_high", "partners_low", "partners_high", "condoms_as_reported") and t["m"].variants == ("main", "partners_low", "partners_high", "condoms_as_reported")
    at = lambda key, variant, group=0: t[key].groups(variant)[group][2][0][2]
    assert [at("d", x).partnerships[0].encounters for x in t["d"].variants] == [40, 20, 80, 40, 40, 40] and at("d", "condoms_as_reported").partnerships[0].condoms == 0.2
    assert [[p.partners for p in at("d", x, g).people] for x in ("partners_low", "partners_high") for g in (0, 1)] == [[1, 0.3], [0, 0.3], [5, 5], [0, 5]]
    assert not close(value("d", variant="encounters_high")["value"], value("d")["value"], rtol=1e-3)
    with pytest.raises(ValueError, match="cannot be computed: invented"):
        value("shut")
    with pytest.raises(ValueError, match="sites are not known"):
        value("none")
    # the list of inputs can be had before the role is settled, and a value cannot
    raw = made_up_file()
    raw["candidates"][2]["comparisons"][3]["role_provisional"] = True
    waiting = loaded(run, tmp_path, raw)["d"]
    with pytest.raises(ValueError, match="provisional"):
        model_value(run, waiting)
    table = target_inputs(run, waiting)
    assert table.row.is_unique and set(table.row) == set(inputs(run, main("d"), "chlamydia").row) | set(inputs(run, main("d", 1), "chlamydia").row)


def test_how_the_two_notify_each_other_is_read_from_the_file(run, tmp_path):
    """The invented studies with notification: which setting holds before the first day and which from then on, what the visits' findings do, one infection with a setting of its own,
    and the repeats. The model's value is what the read-outs give by hand."""
    raw = made_up_file()
    s1, s2 = raw["candidates"][2:4]
    own = {"setting": "poor", "told": 0.9, "care": 0.7}
    s1["comparisons"] = [c for c in s1["comparisons"] if c["id"] in "abcde"]                                    # not hpv: notification does nothing for it
    main = s1["situations"]["main"] = yaml.safe_load(yaml.safe_dump(s1["situations"]["main"]))
    main["tell"] = {"before": "usual", "during": {"later_diagnoses": own}, "from": "derived", "how": "invented"}
    main["people"]["woman"]["testing_interval_days"] = field(200)
    main["repeats"] = {"tell": ["none", "usual", "poor", "perfect"], "testing_interval_days": {"woman": [None, 200, 365], "man": [None, 365]}}
    s2["situations"]["main"]["tell"] = {"before": "usual", "during": "usual", "from": "usual row", "how": "invented"}
    for c in (*s1["comparisons"], *s2["comparisons"]):                                                       # names of their own in the run that the tests share
        c["id"] = "n" + c["id"]
    read = lambda: {key.removeprefix("n"): x for key, x in loaded(run, tmp_path, raw).items()}
    t = read()
    case = lambda key, group=0, variant="main", you=0: t[key].groups(variant)[group][2][you]
    usual, theirs = Notification("usual"), StudyNotification(**own)
    # tested once, a treatment, a follow-up: only the last two have a time during the study
    assert (case("b").scenario.tell, case("b").before) == (usual, None) == (case("e").scenario.tell, case("e").before) and t["b"].visits is None
    assert (case("c").scenario.tell, case("c").before.tell, t["c"].visits.notices) == (theirs, usual, "later") == (case("d").scenario.tell, case("d").before.tell, t["d"].visits.notices)
    assert (case("m").scenario.tell, case("m").before, t["m"].visits.notices) == (usual, None, "all") and case("a").scenario.tell is False
    assert {case(key).scenario.partnerships[0].partner for key in "abcdem"} == {"main"}
    nobody = ("trichomoniasis",)
    sites = {"you": ["cervicovaginal"]}
    both = {**sites, "partner": ["urethral"]}
    later = Visits((40.0, 160.0), "just_treated", "found", True, notices="later")
    c = [follow_up(run, case("c", i).scenario, ["chlamydia", "gonorrhea"], sites, later, share, index="chlamydia", before=case("c", i).before, unscreened=nobody)["ever"] for i, share in enumerate((0.3, 0.8))]
    assert close(model_value(run, t["c"])["value"], c[0] - c[1])
    entry = Visits((0.0, 100.0, 200.0), "followed", "found", False, True, notices="all")
    m = [follow_up(run, case("m", i).scenario, ["chlamydia", "syphilis"], {"you": ["rectal", "any"], "partner": ["rectal", "any"]}, entry)["counted"] for i in (0, 1)]
    assert close(model_value(run, t["m"])["value"], m[0] / m[1])
    e = case("e").scenario                                  # her test every 200 days is not for trichomoniasis
    one = lambda **how: infected(run, e, ["trichomoniasis", "chlamydia"], both, **how)["chance"]
    his = infected(run, case("e", you=1).scenario, ["trichomoniasis", "chlamydia"], {"you": ["urethral"], "partner": ["cervicovaginal"]}, unscreened=nobody)["chance"]
    assert close(model_value(run, t["e"])["group"], (30 * one(unscreened=nobody) + 10 * his) / 40) and not close(one(), one(unscreened=nobody), rtol=1e-3)
    # the repeats: what is the main value already is not run again, and the form of `during` stays
    extra = lambda key: [x for x in t[key].variants if x.startswith(("notification", "testing"))]
    assert extra("b") == ["notification_none", "notification_poor", "notification_perfect", "testing_none", "testing_365"] and extra("c") == ["notification_none", "notification_usual", *extra("b")[1:]]
    assert extra("a") == extra("m") == []
    settings = lambda key, name: (case(key, 0, name).before or case(key, 0, name).scenario).tell
    assert [(settings("c", f"notification_{x}"), case("c", 0, f"notification_{x}").scenario.tell) for x in ("none", "usual", "poor", "perfect")] == [(x, x) for x in (False, usual, Notification("poor"), True)]
    tests = lambda name: [p.routine.testing_interval_days for p in case("b", 0, name).scenario.people]
    assert [tests(x) for x in ("main", "testing_none", "testing_365")] == [[200, None], [None, None], [365, 365]]
    assert len({float(np.median(model_value(run, t["b"], x)["value"])) for x in ("main", "notification_none", "notification_perfect", "testing_none")}) == 4
    # a setting for one infection only
    s1["comparisons"] = [s1["comparisons"][1], {**s1["comparisons"][1], "id": "nb2", "infections": ["gonorrhea"]}]
    main["tell"]["by_infection"] = {"gonorrhea": {"before": {"setting": "usual", "told": 0.95}, "from": "derived", "how": "invented"}}
    t = read()
    assert (case("b").scenario.tell, case("b2").scenario.tell) == (usual, StudyNotification("usual", told=0.95))
    assert close(model_value(run, t["b2"])["value"], (30 * concordance(run, case("b2").scenario, "gonorrhea", both)["chance"] + 10 * concordance(run, case("b2", you=1).scenario, "gonorrhea", {"you": ["urethral"], "partner": ["cervicovaginal"]})["chance"]) / 40)


def test_the_keys_that_may_be_left_out(run, tmp_path):
    """What a file can say beyond the plain figures: pasts that are filled in and so run again at a low and a high number, for each kind of person; other readings of condom use; people first
    found with different infections, and only the return of each one's own counted; visits without tests; batches; other shares of partners treated; comparisons set apart."""
    raw = made_up_file()
    one, two = raw["candidates"][2], raw["candidates"][3]
    couple_, men, c = one["situations"]["main"], two["situations"]["main"], {x["id"]: x for x in one["comparisons"]}
    filled = lambda value: {"value": value, "from": "filled"}
    couple_["people"]["woman"]["partners_before"], couple_["people"]["man"]["partners_before"] = filled(1), filled(1.5)
    men["people"]["a"]["partners_before"] = filled(5)                                        # the other one's past is the paper's, and stays
    couple_["condoms_in_couple"] = field(0.0, source="filled", readings={"others_none": 0.1, "others_half": 0.4, "the_same": 0.0})
    one["batch"], c["b"]["batch"] = 2, 3
    pooled = [{"person": "woman", "weight": 3, "index_infection": ["chlamydia"]}, {"person": "woman", "weight": 1, "index_infection": ["gonorrhea"]}]
    c["d"].update(infections=["chlamydia", "gonorrhea"], you=pooled, count_index_only=True, apart={"certain": "invented"})
    c["d"]["repeats"]["share_of_partners_treated"] = [0.3, 0.9]
    two["visits"].update(share_tested=0.8, after_positive="negative")
    one["visits"].update(test_days=[9, 40, 160], uncounted_days=[9])
    c["b"]["observed_beside"] = [{"name": "both together", "value": 0.3, "low": 0.2, "high": 0.4}]
    run = ScenarioRun(run.network)                          # a run holds one situation under a name, and these are changed ones
    t = loaded(run, tmp_path, raw)

    again = ("before_low", "before_high")
    assert t["d"].variants == ("main", "encounters_low", "encounters_high", "partners_low", "partners_high", "treated_other", *again, "condoms_others_none", "condoms_others_half")
    assert t["m"].variants == ("main", "partners_low", "partners_high", *again, "condoms_as_reported") and not set(again) & set(t["a"].variants)
    past = lambda key, variant: [p.partners_before for p in t[key].groups(variant)[0][2][0][2].people]
    assert [past("d", x) for x in ("main", *again)] == [[1, 1.5], [0, 0], [5, 5]] and [past("m", x) for x in ("main", *again)] == [[7, 5], [7, 2], [7, 15]]
    condoms = {x: t["d"].groups(x)[0][2][0][2].partnerships[0].condoms for x in t["d"].variants}
    assert {x: v for x, v in condoms.items() if v} == {"condoms_others_none": 0.1, "condoms_others_half": 0.4}
    assert [[share for _, share, _ in t["d"].groups(x)] for x in ("main", "treated_other", "before_low")] == [[0.6, 0.6], [0.3, 0.9], [0.6, 0.6]]
    assert {key: x.batch for key, x in t.items()} == {"m": 1, "b": 3, **dict.fromkeys(("a", "c", "d", "e", "f", "shut", "none"), 2)}
    assert t["d"].apart == ("certain",) and t["c"].apart == ()

    assert t["b"].beside == (("both together", 0.3, 0.2, 0.4),) and t["c"].beside == ()

    sites, twice, sc = {"you": ["cervicovaginal"]}, Visits((9.0, 40.0, 160.0), "just_treated", "found", True, uncounted=(9.0,)), [t["d"].groups()[i][2][0][2] for i in (0, 1)]
    own = [mixture([follow_up(run, x, k, sites, twice, 0.6)["counted"] for k in ("chlamydia", "gonorrhea")], [3, 1]) for x in sc]
    assert close(model_value(run, t["d"])["value"], own[0] / own[1])
    of_other = [mixture([follow_up(run, x, k, sites, twice, share)["counted"] for k in ("chlamydia", "gonorrhea")], [3, 1]) for x, share in zip(sc, (0.3, 0.9))]
    assert close(model_value(run, t["d"], "treated_other")["value"], of_other[0] / of_other[1])
    c["d"]["count_index_only"] = False                                                       # the return of either then counts, whichever they had
    either = loaded(run, tmp_path, raw)["d"]
    both_ = [mixture([follow_up(run, x, ["chlamydia", "gonorrhea"], sites, twice, 0.6, index=k)["counted"] for k in ("chlamydia", "gonorrhea")], [3, 1]) for x in sc]
    assert close(model_value(run, either)["value"], both_[0] / both_[1]) and not close(both_[0], own[0], rtol=0.01)
    # what the groups set since the first day only: until then both have the situation's own numbers, moved with the repeats, and the same past
    assert all(case.before is None for x in t.values() for _, groups in x.runs for _, _, cases in groups for case in cases)
    c["d"]["set_since_first_day"] = True
    since = loaded(run, tmp_path, raw)["d"]
    partners = lambda variant: [[tuple(p.partners for p in x.people) for x in (case.scenario, case.before)] for _, _, cases in since.groups(variant) for case in cases[:1]]
    assert partners("main") == [[(2, 0.6), (0.4, 0.6)], [(0, 0.6), (0.4, 0.6)]] and partners("partners_low") == [[(1, 0.3), (0.2, 0.3)], [(0, 0.3), (0.2, 0.3)]]
    assert since.groups()[0][2][0].before == since.groups()[1][2][0].before
    from_then = [mixture([follow_up(run, case.scenario, ["chlamydia", "gonorrhea"], sites, twice, 0.6, index=k, before=case.before)["counted"] for k in ("chlamydia", "gonorrhea")], [3, 1])
                 for case in (since.groups()[0][2][0], since.groups()[1][2][0])]
    assert close(model_value(run, since)["value"], from_then[0] / from_then[1]) and not close(from_then[0] / from_then[1], both_[0] / both_[1], rtol=1e-3)
    table = target_inputs(run, since)
    assert set(table.row) >= set(inputs(run, since.groups()[0][2][0].before, ["chlamydia", "gonorrhea"]).row)
    entry = Visits((0.0, 100.0, 200.0), "followed", "found", False, True, 0.8, "negative")
    m = [follow_up(run, t["m"].groups()[i][2][0][2], ["chlamydia", "syphilis"], {"you": ["rectal", "any"], "partner": ["rectal", "any"]}, entry)["counted"] for i in (0, 1)]
    assert t["m"].visits == entry and close(model_value(run, t["m"])["value"], m[0] / m[1])


def test_the_numbers_filled_in_for_the_past_are_the_scenario_files():
    """The number of partners before a couple met, and the low and the high one it is repeated at, are those of `counts` in scenarios.yaml."""
    ds = Dataset.load()
    counts = yaml.safe_load((ds.root / "data" / "scenarios.yaml").read_text())["counts"]
    row = lambda name: {kind: counts[place][name] for kind, place in (("woman", "het_women"), ("man", "het_men"), ("msm", "msm"), ("wsw", "wsw"))}
    assert row("before") == targets.BEFORE
    low, high = row("before_low"), row("before_high")
    assert {kind: (low[kind], high[kind]) for kind in low} == targets.BEFORE_REPEATS


# ------------------------------------------------------------------------------------------------------------------
# Whether the model agrees. Every number is invented
# ------------------------------------------------------------------------------------------------------------------

AGREE = [
    # quantity, the study's figure and interval, the model's median, agrees, direction, a word of the reason
    # a factor of two either way, ends included; rates and differences as they are (rules 24 and 25)
    ("rate", 10, 6, 15, 5, True, None, ""), ("rate", 10, 6, 15, 20, True, None, ""), ("rate", 10, 6, 15, 4.99, False, "too low", ""), ("rate", 10, 6, 15, 20.01, False, "too high", ""),
    ("rate", 70, 6, 90, 139, True, None, ""), ("difference", 0.1, -0.1, 0.2, 0.05, True, None, ""), ("difference", 0.1, 0.09, 0.11, 0.2, True, None, ""),
    ("difference", 0.6, 0.5, 0.7, 0.31, True, None, ""), ("difference", 0.6, 0.5, 0.7, 0.29, False, "too low", ""), ("difference", 0.1, -0.1, 0.2, -0.1, False, "too low", ""),
    # shares through -log(1 - x): for one half, from 1 - sqrt(1/2) = 0.2929 to 3/4 (rule 25)
    ("concordance", 0.5, 0.4, 0.6, 0.293, True, None, ""), ("concordance", 0.5, 0.4, 0.6, 0.75, True, None, ""), ("concordance", 0.5, 0.4, 0.6, 0.292, False, "too low", ""),
    ("concordance", 0.5, 0.4, 0.6, 0.751, False, "too high", ""), ("share", 0.5, 0.4, 0.6, 0.27, False, "too low", ""), ("share", 0.9, 0.8, 0.95, 1.0, False, "too high", ""),
    ("share", 0.9, 0.8, 0.95, 0.985, True, None, ""), ("share", 0.02, 0.01, 0.03, 0.0, False, "too low", ""),
    # no factor can be taken: inside the study's interval, ends included (rule 26)
    ("rate", 0, 0, 0.9, 0, True, None, ""), ("rate", 0, 0, 0.9, 0.9, True, None, ""), ("rate", 0, 0, 0.9, 0.91, False, "too high", ""), ("share", 0, 0, 0.1, 0.05, True, None, ""),
    ("concordance", 1, 0.8, 1, 0.8, True, None, ""), ("concordance", 1, 0.8, 1, 0.79, False, "too low", ""), ("concordance", 1, 0.8, 1, 1.0, True, None, ""),
    ("difference", -0.03, -0.1, 0.04, 0.04, True, None, ""), ("difference", -0.03, -0.1, 0.04, 0.05, False, "too high", ""), ("difference", -0.03, -0.1, 0.04, -0.2, False, "too low", ""),
    ("difference", 0, -0.05, 0.04, 0.03, True, None, ""),
    # a ratio also has to be on the study's side of 1, and 1 itself is on neither (rule 24)
    ("ratio", 1.2, 0.9, 1.6, 1.01, True, None, ""), ("ratio", 1.2, 0.9, 1.6, 2.4, True, None, ""), ("ratio", 1.2, 0.9, 1.6, 2.41, False, "too high", ""), ("ratio", 1.2, 0.9, 1.6, 0.99, False, "too low", "other side"),
    ("ratio", 1.01, 0.9, 1.6, 1.0, False, "too low", "nothing in the model differs"), ("ratio", 1.01, 0.9, 1.6, 1 - 1e-15, False, "too low", "nothing in the model differs"),
    ("ratio", 0.8, 0.5, 1.6, 0.4, True, None, ""), ("ratio", 0.8, 0.5, 1.6, 0.39, False, "too low", ""), ("ratio", 0.8, 0.5, 1.6, 1.3, False, "too high", "other side"), ("ratio", 0.8, 0.5, 1.6, 1.0, False, "too high", "nothing"),
    # larger than any number (rule 28)
    ("ratio", 3, 1, 9, np.inf, False, "too high", "too large: no risk in the comparison group"), ("ratio", 0.8, 0.5, 1.6, np.inf, False, "too high", "too large: no risk"),
]


@pytest.mark.parametrize("quantity,value,low,high,median,agrees,miss,why", AGREE)
def test_agreement_is_what_the_rules_say(quantity, value, low, high, median, agrees, miss, why):
    got = agreement(quantity, value, low, high, median)
    assert got[:2] == (agrees, miss) and (why in got[2] if why else got[2] == "")


def test_what_agreement_cannot_be_asked_and_percentiles_beside_infinite_draws():
    """A ratio of exactly 1 in a study, and a missing figure, are errors. Percentiles are `np.quantile`'s where every draw is a number; between a number and a draw without
    one they are larger than any number, and what lies below is untouched (rule 28). An odds ratio of 5 is a risk ratio of 2.5 where a quarter of the comparison group is infected (rule 22)."""
    for wrong in (("ratio", 1, 0.5, 2, 1.2), ("rate", None, 1, 2, 1), ("rate", 1, np.nan, 2, 1), ("rate", 1, 0.5, 2, np.nan)):
        with pytest.raises((ValueError, TypeError)):
            agreement(*wrong)
    x = np.random.default_rng(3).lognormal(size=137)
    assert close(targets.spread(x), np.quantile(x, [0.05, 0.5, 0.95]), rtol=1e-12)
    assert close(targets.spread([3.0, np.inf, 1.0, 2.0]), [1.15, 2.5, np.inf]) and targets.spread([np.inf, 1.0, 2.0, np.inf])[1:] == (np.inf, np.inf)
    assert targets.spread([*range(20), np.inf]) == (1, 10, 19) and targets.spread([*range(19), np.inf, np.inf]) == (1, 10, np.inf) and targets.spread([np.inf] * 3) == (np.inf,) * 3
    for wrong in ([], [1.0, np.nan]):
        with pytest.raises(ValueError, match="spread"):
            targets.spread(wrong)
    assert targets.risk_ratio(5, 0.25) == 2.5 and targets.risk_ratio(1, 0.3) == 1 and targets.risk_ratio(3, 0) == 3


def test_a_number_for_whoever_is_not_you_holds_before_the_first_day_too(run, tmp_path):
    """Where both people take turns at being you and the other has a number of partners of their own (`other_person`), the couple before the study's first day has it as well."""
    raw = made_up_file()
    s = raw["candidates"][2]
    s["situations"]["main"]["other_person"] = {"partners": field(1)}
    s["comparisons"][3].update(you=[{"person": "woman", "weight": 1}, {"person": "man", "weight": 1}], set_since_first_day=True, read={"sites": {"woman": ["cervicovaginal"], "man": ["urethral"]}})
    d = loaded(run, tmp_path, raw)["d"]
    assert [[tuple(p.partners for p in x.people) for x in (case.scenario, case.before)] for case in d.groups()[0][2]] == [[(2, 1), (0.4, 1)], [(2, 1), (0.6, 1)]]


def told(monkeypatch, run, target, main, simple=None, **repeats):
    """`result` for a comparison whose model draws are the ones given: (group, against) for a ratio, else the figure itself."""
    def value(which, asked, variant="main"):
        x = (main if simple is None else simple) if which.calculation == "simple" else {"main": main, **repeats}.get(variant, main)
        if target.quantity == "ratio":
            return dict(value=ratio(*x), group=np.array(x[0], float), against=np.array(x[1], float))
        return dict(value=np.array(x, float), group=np.array(x, float))
    monkeypatch.setattr(targets, "model_value", value)
    return result(run, target)


def test_a_result_says_whether_the_model_agrees_and_what_it_rests_on(run, tmp_path, monkeypatch):
    """On invented draws: the main run of the network calculation decides. Draws without any risk are left out up to one in ten, infinite ones are not; overlap is told
    beside, a shared end enough, and never changes the answer; a repeat that changes the answer, in either direction, marks the comparison, and condom use as reported doesn't."""
    raw = made_up_file()
    raw["candidates"][2]["comparisons"][-1]["read"] = {"sites": {"woman": ["cervicovaginal"]}}             # listed, with no figure
    raw["candidates"][2]["comparisons"][-1]["groups"] = raw["candidates"][2]["comparisons"][4]["groups"]
    raw["candidates"][2]["comparisons"][4]["you"] = [{"person": "man", "weight": 1}]
    raw["candidates"][2]["comparisons"][4]["read"] = {"sites": {"man": ["urethral"]}}
    raw["candidates"][2]["comparisons"][3]["repeats"]["share_of_partners_treated"] = [0.2, 0.2]
    raw["candidates"][2]["comparisons"][3]["observed_beside"] = [{"name": "crude", "value": 7, "low": 5, "high": 9}, {"name": "below", "value": 0.5, "low": 0.2, "high": 1.2}]
    t = loaded(run, tmp_path, raw)
    b, d = t["b"], t["d"]                                    # 0.5 (0.4 to 0.6), and a ratio of 2 (1 to 4)
    real = result(run, b)
    want = np.quantile(model_value(run, b)["value"], [0.05, 0.5, 0.95])
    assert close([real["network"][x] for x in ("low", "median", "high")], want, rtol=1e-12) and close(real["network"]["group"], want, rtol=1e-12) and "against" not in real["network"]
    assert close(real["simple"]["median"], np.median(model_value(run.simple(), b)["value"]), rtol=1e-12) and real["place"] == "women with male partners and men with female partners"
    assert set(real["repeats"]) == set(b.variants) - {"main"} and close(real["repeats"]["encounters_high"]["median"], np.median(model_value(run, b, "encounters_high")["value"]), rtol=1e-12)
    assert real["observed"] == (0.5, 0.4, 0.6) and real["role"] == "test" and real["batch"] == 1

    # the place is yours, not your partner's
    assert real["beside"] == {}
    ask = lambda target, *draws, **more: told(monkeypatch, run, target, *draws, **more)
    ten = lambda x: np.full(10, float(x))
    assert [ask(t[key], (ten(3), ten(1)))["place"] for key in ("d", "e", "m")] == ["women with male partners", "men with female partners", "MSM"]
    # agrees without overlap; overlaps, at the very end of the interval, and at either side, without agreeing
    got = ask(b, ten(0.7))["network"]
    assert got["agrees"] is True and got["overlap"] is False
    got = ask(d, (ten(4.0), [1.0] + [0.1] * 9))["network"]
    assert got["median"] == 40 and got["agrees"] is False and got["miss"] == "too high" and got["overlap"] is False
    for x, touches in ((4.0, True), (4.001, False), (1.0, True), (0.999, False)):
        assert ask(d, (ten(x), ten(1)))["network"]["overlap"] is touches, x
    got = ask(d, ([1.0] * 4 + [9.0] * 6, ten(1)))["network"]
    assert got["overlap"] is True and got["agrees"] is False
    # no risk in either group: one draw in ten may be left out, two may not. None in the comparison group: larger than any number
    got = ask(d, ([0.0] + [3.0] * 9, [0.0] + [1.0] * 9))["network"]
    assert got["agrees"] is True and got["median"] == 3 and close(got["left_out"], 0.1) and got["computed"] is True and got["against"][1] == 1
    got = ask(d, ([0.0] * 2 + [3.0] * 8, [0.0] * 2 + [1.0] * 8))["network"]
    assert got["agrees"] is False and got["computed"] is False and np.isnan(got["median"]) and got["why"] == "not computed" and got["miss"] is None and got["overlap"] is False
    got = ask(d, (ten(3), [0.0] * 6 + [1.0] * 4))["network"]
    assert got["agrees"] is False and got["median"] == np.inf and got["why"].startswith("too large: no risk") and got["overlap"] is True and got["left_out"] == 0
    got = ask(d, (ten(3), [0.0] * 4 + [1.0] * 6))["network"]
    assert got["agrees"] is True and got["high"] == np.inf and got["median"] == 3
    with pytest.raises(ValueError, match="no figure in some draws"):
        ask(d, ([np.nan] + [3.0] * 9, ten(1)))
    # the simple calculation and the repeats
    other = ask(d, (ten(3), ten(1)), (ten(9), ten(1)))
    assert other["network"]["agrees"] is True and other["simple"]["agrees"] is False and not other["depends"] and other["changed_by"] == ()
    far, near_, none = (ten(9), ten(1)), (ten(3), ten(1)), (ten(0), ten(0))
    assert ask(d, near_, partners_high=far, encounters_low=none)["changed_by"] == ("encounters_low", "partners_high") and ask(d, far, partners_low=near_)["depends"] is True
    assert ask(d, near_, treated_other=far)["changed_by"] == ("treated_other",) and ask(d, near_, treated_other=near_)["changed_by"] == ()
    # other figures of the study: the main run is held against each by the same rules, and they change nothing
    beside = ask(d, ([3.8] * 9 + [5.5], ten(1)))
    assert beside["network"]["agrees"] is True and list(beside["beside"]) == ["crude", "below"] and beside["beside"]["crude"]["observed"] == (7, 5, 9)
    assert [beside["beside"][x][y] for x in ("crude", "below") for y in ("agrees", "miss", "overlap")] == [True, None, False, False, "too high", False]
    assert ask(d, none)["beside"]["crude"] == dict(observed=(7, 5, 9), agrees=False, miss=None, why="not computed", overlap=False)
    shown = ask(d, near_, condoms_as_reported=far)
    assert shown["repeats"]["condoms_as_reported"]["agrees"] is False and shown["depends"] is False
    assert ask(d, far, partners_low=(ten(0.5), ten(1)))["depends"] is False                       # another miss changes nothing
    listed = ask(t["none"], near_)
    assert listed["network"]["agrees"] is None and listed["network"]["overlap"] is None and listed["network"]["median"] == 3 and not listed["depends"]
    monkeypatch.undo()
    with pytest.raises(ValueError, match="cannot be computed: invented"):
        result(run, t["shut"])
    with pytest.raises(ValueError, match="network calculation"):
        result(run.simple(), b)
    raw["candidates"][2]["comparisons"][3]["role_provisional"] = True
    with pytest.raises(ValueError, match="provisional"):
        result(run, loaded(run, tmp_path, raw)["d"])


def test_a_report_counts_the_tests_as_rule_30_says():
    """Seven invented results, counted by hand: tests only, by kind, place and batch, the studies beside the comparisons, the direction of every miss, and once more without what
    the file sets apart. Checks and listed ones have tables of their own; a kind with no test is untested."""
    def made(id, study, kind, role="test", agrees=True, miss=None, overlap=True, computed=True, place="MSM", batch=1, apart=(), changed=(), beside={}):
        reading = dict(median=1.0, low=0.5, high=2.0, agrees=agrees, miss=miss, why="", overlap=overlap, computed=computed, left_out=0.0)
        return dict(id=id, study=study, kind=kind, quantity="ratio", infections=("chlamydia",), role=role, batch=batch, apart=apart, place=place, observed=(1.5, 1.0, 2.0),
                    network=reading, simple=dict(reading, median=7.0, agrees=not agrees), repeats={}, changed_by=changed, depends=bool(changed), beside=beside)
    another = {"both": dict(observed=(0.3, 0.2, 0.4), agrees=False, miss="too high", why="", overlap=True)}
    results = [made("p", "s1", "B", beside=another), made("q", "s1", "B", agrees=False, miss="too high", place="WSW", changed=("partners_low", "treated_other")), made("r", "s2", "D", agrees=False, miss="too low", overlap=False, apart=("certain",)),
               made("s", "s3", "D", batch=2, apart=("whose_report",)), made("t", "s3", "D", agrees=False, overlap=False, computed=False),
               made("u", "s4", "A", role="consistency check"), made("v", "s5", "E", role="listed", agrees=None, overlap=None)]
    got = report(results)
    assert [got[name].id.tolist() for name in ("tests", "checks", "listed")] == [["p", "q", "r", "s", "t"], ["u"], ["v"]]
    assert got["tests"].observed_low.tolist() == [1.0] * 5 and got["tests"].simple.tolist() == [7.0] * 5 and got["tests"].changed_by[1] == ("partners_low", "treated_other")
    assert got["tests"].agrees.tolist() == [True, False, False, True, False] and got["tests"].simple_agrees.tolist() == [False, True, True, False, True]
    assert got["beside"].to_dict("records") == [dict(id="p", role="test", beside="both", observed=0.3, observed_low=0.2, observed_high=0.4, median=1.0, low=0.5, high=2.0, agrees=False, miss="too high", why="", overlap=True)]
    numbers = ["comparisons", "studies", "agree", "overlap", "too_high", "too_low", "not_computed", "depend"]
    counts = {(r.by, r.which): [getattr(r, x) for x in numbers] for r in got["counts"].itertuples()}
    assert counts == {
        ("all", "all tests"): [5, 3, 2, 3, 1, 1, 1, 1],
        ("kind", "A"): [0] * 8, ("kind", "B"): [2, 1, 1, 2, 1, 0, 0, 1], ("kind", "C"): [0] * 8, ("kind", "D"): [3, 2, 1, 1, 0, 1, 1, 0], ("kind", "E"): [0] * 8, ("kind", "F"): [0] * 8,
        ("place", "MSM"): [4, 3, 2, 2, 0, 1, 1, 0], ("place", "WSW"): [1, 1, 0, 1, 1, 0, 0, 1],
        ("batch", 1): [4, 3, 1, 2, 1, 1, 1, 1], ("batch", 2): [1, 1, 1, 1, 0, 0, 0, 0],
        ("without", targets.APART["certain"]): [4, 2, 2, 3, 1, 0, 1, 1], ("without", targets.APART["whose_report"]): [4, 3, 1, 2, 1, 1, 1, 1], ("without", "any of these"): [3, 2, 1, 2, 1, 0, 1, 1]}
    assert got["counts"].which[got["counts"].status == "untested"].tolist() == ["A", "C", "E", "F"]
    plain = report(results[:2])                              # nothing is set apart: no such rows
    assert "without" not in set(plain["counts"].by) and not len(plain["checks"]) and "median" in plain["checks"]
    assert report([])["counts"].comparisons.tolist() == [0] * 7
    with pytest.raises(ValueError, match="more than once"):
        report([results[0], results[0]])


@pytest.fixture(scope="module")
def script():
    """scripts/compare_couple_studies.py, as a module. Nothing here lets it near the studies' file."""
    spec = importlib.util.spec_from_file_location("compare_couple_studies", Path(__file__).resolve().parents[1] / "scripts" / "compare_couple_studies.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_comparison_is_refused_unless_the_model_is_as_it_was_when_the_freeze_began(script, tmp_path, monkeypatch):
    """Rule 2, in a repository made for this."""
    git = lambda *args: subprocess.run(["git", "-C", str(tmp_path), "-c", "user.name=x", "-c", "user.email=x@example.com", *args], check=True, capture_output=True, text=True).stdout.strip()
    model, rules = tmp_path / "lib" / "a.py", tmp_path / script.RULES
    for path in (model, tmp_path / "safer-dataset" / "data" / "p.csv", tmp_path / script.FROZEN[2], rules):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("one\n")
    monkeypatch.setattr(script, "ROOT", tmp_path)

    def commit(what):
        git("add", ".")
        git("commit", "-qm", what)
        return git("rev-parse", "HEAD")

    def refused(why):
        with pytest.raises(SystemExit, match=why):
            script.freeze()
    git("init", "-q")
    began = commit("freeze")
    refused("names none")
    rules.write_text(f"The freeze commit is `{began}`.\n")
    refused("not everything is committed")
    commit("name it")
    assert script.freeze() == began
    (tmp_path / "lib" / "new.py").write_text("")
    refused("not everything is committed")
    (tmp_path / "lib" / "new.py").unlink()
    model.write_text("two\n")
    changed = commit("change the model")
    refused("not what they were in the freeze commit")
    rules.write_text(f"The freeze commit is `{began}`. The freeze commit is `{changed}`.\n")
    commit("two are named")
    refused("has to name one")
    git("checkout", "-q", "-b", "side", began)
    rules.write_text("three\n")
    elsewhere = commit("side")
    git("checkout", "-q", "-")
    rules.write_text(f"The freeze commit is `{elsewhere}`.\n")
    commit("a commit of another branch")
    refused("not an ancestor")


def test_a_comparison_that_stops_with_an_error_counts_as_not_computed(script, run, tmp_path):
    """docs/scenario_tests.md, "How the comparison is run": it stays among the tests and is named above the counts, once among those not computed; a listed one is in no count."""
    raw = made_up_file()
    raw["candidates"][2]["comparisons"][1] |= {"role": "listed", "rule": 9}
    t = loaded(run, tmp_path, raw)
    failed = {"b": "error: invented", "d": "error: invented", "m": "error: invented", "shut": t["shut"].blocked}
    results = [script.stopped(t[id]) for id in ("b", "d", "m")]
    all_tests = report(results)["counts"].iloc[0]
    assert (all_tests.comparisons, all_tests.studies, all_tests.agree, all_tests.overlap, all_tests.not_computed) == (2, 2, 0, 0, 2)
    text = script.tables(raw, list(t.values()), results, {}, failed)
    part = lambda title: text.split(f"## {title}\n")[1].split("\n## ")[0]
    assert "**Counted as not computed, because they stopped with an error: d, m.**" in part("Tests counted (rule 30)")
    assert "| m | D | MSM | 1 | chlamydia, syphilis | ratio | 2 (1 to 4) | not computed | no: stopped with an error | no | not computed; agrees: no |" in part("Tests")
    assert [line.split(" | ")[0] for line in part("Not computed").splitlines() if line.startswith("| ")][2:] == ["| b", "| d", "| shut", "| m"]
    assert json.loads(json.dumps(results))[1]["place"] == "women with male partners"


def test_a_wrong_file_is_refused_with_what_is_wrong(run, tmp_path):
    """One break at a time, each with a message that names it."""
    def broken(where, value, match, drop=False, also=()):
        raw = yaml.safe_load(yaml.safe_dump(made_up_file()))
        for path, x in ((where, value), *also):
            at = raw["candidates"]
            for key in path[:-1]:
                at = at[key]
            if drop:
                del at[path[-1]]
            else:
                at[path[-1]] = x
        with pytest.raises(ValueError, match=match):
            loaded(run, tmp_path, raw)
    s1, main, c = 2, (2, "situations", "main"), lambda n: (2, "comparisons", n)
    broken((s1, "colour"), "red", "unknown .'colour'.")
    broken((s1, "listed"), "both", "needs exactly one")
    broken((s1, "id"), "x1", "candidate x1: is there 2 times")
    broken((*c(1), "id"), "a", "comparison a: is there 2 times")
    broken((*c(0), "role"), "trial", "role: 'trial' is not one of")
    broken((*c(0), "quantity"), "ratio", "quantity: 'ratio' is not one of")
    broken((*c(1), "infections"), ["chlamydia", "gonorrhea"], "one infection at a time")
    broken((*c(2), "infections"), ["hsv2"], "infections of kind C")
    # how the two notify each other
    tell = lambda x, match: broken((*main, "tell"), x, match)
    words = lambda before, during=None, source="paper", **more: {"before": before, "from": source, "how": "invented", **({} if during is None else {"during": during}), **more}
    later = {"later_diagnoses": "usual"}
    broken((*main, "tell"), {"value": False, "from": "unruled", "how": "as it was"}, "tell: unknown .'value'. and without .'before'.")
    tell(words("often", later), "before: 'often' is not one of")
    tell(words({"setting": "usual", "told": 95}, later), "before: .* is not one of")
    tell(words({"setting": "usual"}, later), "one or more chances")
    tell(words({"setting": "usual", "delay_told": 3}, later), "one or more chances")
    tell(words("usual", later, "filled"), "tell: from: 'filled' is not one of")
    tell(words("usual", later) | {"how": None}, "does not say how")
    tell(words("poor", later, "usual row"), "said to be 'usual row' and has other values")
    tell(words("usual", "none", "not applicable"), "said to be 'not applicable' and has other values")
    tell(words("none"), "a study that follows people needs `during`")
    tell(words("none", "usual"), "someone just treated told their partner")
    tell(words("usual", later), "tell: before: notification does nothing for .'hpv9v', 'hpv_other'. here")
    tell(words("none", "none", by_infection={"hiv": words("none")}), "by_infection: 'hiv' is not one of")
    tell(words("none", "none", by_infection={"gonorrhea": words("usual", "none")}), "are counted together and differ")
    broken((*main, "repeats", "tell"), ["usual", "now and then"], "repeats: tell: .* is not a list of some of")
    broken((*main, "repeats", "testing_interval_days"), {"woman": [0]}, "testing_interval_days: woman: .0. is not a list")
    broken((*main, "repeats", "testing_interval_days"), {"dog": [365]}, "testing_interval_days: 'dog' is not one of")
    broken((*c(1), "observed", "value"), 0.7, "observed: 0.7 with the interval")
    broken((*c(1), "observed", "high"), 60, "a share, not a percentage")
    broken((*c(1), "observed", "value"), None, "observed: None")
    broken((*c(1), "read", "sites", "man"), None, "needed for", drop=True)
    broken((*c(1), "read", "sites", "man"), ["pharyngeal"], "not among the sites the study tested")
    broken((s1, "visits", "man", "model_sites"), ["rectal"], "not among the sites the study tested")
    broken((*c(0), "read", "years"), None, "follow-up above 0")
    broken((*c(2), "groups", "against", "share_of_partners_treated"), None, "does not report it is listed")
    broken((*c(3), "groups", "against", "set"), {"other": {"partners": field(0)}}, "do not set the same thing")
    broken((*c(3), "groups", "group", "set", "you", "partners", "value"), -2, "not a number from 0 up")
    broken((*c(5), "groups", "group", "set"), {"you": {"partners": field(1)}}, "do not set the same thing")
    broken((*c(3), "situation"), "elsewhere", "'elsewhere' is not there")
    broken((*c(3), "you"), [{"person": "child", "weight": 1}], "'child' is not one of")
    broken((*c(3), "you"), [{"person": "woman", "weight": 0}], "weight above 0")
    broken((s1, "visits", "test_days"), [160, 40], "later than the one before")
    broken((s1, "visits", "treats"), None, "without .'treats'.", drop=True)
    broken((s1, "start", "you"), "followed", "kind C starts from a treatment")
    broken((*main, "couple_began"), "recently", "'recently' is not one of")
    broken((*main, "people", "man", "side"), "women", "a man is on the side")
    broken((*main, "people", "man", "partners"), {"value": 1}, "without .'from'.")
    broken((*main, "people", "man", "partners"), {"value": 1, "from": "paper"}, "does not say how")
    broken((*main, "people", "man", "partners_before"), {"value": 5, "from": "filled"}, "rule 15's table")
    broken((*main, "people", "man", "testing_interval_days"), {"value": 365, "from": "filled"}, "rule 15's table")
    broken((*main, "people", "man", "prep"), field("sometimes"), "prep 'sometimes'")
    broken((*main, "encounters_a_year"), field("often"), "encounters 'often'")
    broken((*main, "repeats", "partners"), {"man": [1]}, "list of 2 numbers")
    broken((3, "comparisons", 0, "read", "sites", "a"), ["urethral"], "syphilis at no site")
    # the keys that may be left out
    broken((s1, "batch"), 0, "batch 0 is not a whole number")
    broken((*c(3), "batch"), True, "batch True")
    broken((*c(3), "apart"), {"weak": "invented"}, "apart .* is not a reason in words")
    broken((*c(3), "apart"), {"certain": ""}, "apart .* is not a reason in words")
    broken((*c(3), "count_index_only"), "yes", "count_index_only is true or false")
    broken((*c(2), "count_index_only"), True, "true only for kind D")
    broken((3, "comparisons", 0, "count_index_only"), True, "true only for kind D with start: you: just_treated")
    broken((*c(3), "infections"), ["chlamydia", "gonorrhea"], "every infection counted", also=[((*c(3), "count_index_only"), True), ((*c(3), "index_infection"), ["chlamydia"])])
    broken((*c(3), "index_infection"), ["syphilis"], "index_infection .'syphilis'. is not a list of some of")
    broken((*c(3), "you"), [{"person": "woman", "weight": 1, "index_infection": ["syphilis"]}], "index_infection .'syphilis'. is not a list of some of")
    broken((*c(1), "you"), [{"person": "woman", "weight": 1, "index_infection": ["chlamydia"]}], "follows nobody after a treatment")
    broken((*c(3), "repeats", "share_of_partners_treated"), [0.6, 0.6], "not two shares, other than the main ones")
    broken((*c(3), "repeats", "share_of_partners_treated"), [0.6, 1.6], "not two shares, other than the main ones")
    broken((*c(3), "repeats", "share_of_partners_treated"), [0.6], "list of 2 numbers")
    broken((3, "comparisons", 0, "repeats"), {"share_of_partners_treated": [0.1, 0.2]}, "not two shares")
    broken((*c(3), "repeats", "condoms"), [0, 1], "only partners_of_the_group and share_of_partners_treated")
    broken((s1, "visits", "after_positive"), "never", "after_positive 'never' is not one of")
    broken((s1, "visits", "share_tested"), 0, "share_tested 0 is not a share above 0")
    broken((s1, "visits", "share_tested"), 0.8, "share_tested below 1 with several infections")
    broken((3, "visits", "leave"), True, "share_tested below 1 with several infections", also=[((3, "visits", "share_tested"), 0.8)])
    broken((s1, "visits", "uncounted_days"), [160], "uncounted .* are not the first of the days")
    broken((*c(2), "set_since_first_day"), True, "set_since_first_day is true or false")
    broken((3, "comparisons", 0, "set_since_first_day"), True, "true only for kind D with start: you: just_treated")
    broken((*c(3), "set_since_first_day"), True, "the situation's own number", also=[((*main, "people", "man", "partners", "value"), None), ((*c(4), "blocked"), "x"), ((*c(1), "blocked"), "x"), ((*c(2), "blocked"), "x"), ((*c(5), "blocked"), "x")])
    broken((*c(1), "observed_beside"), [{"name": "x", "value": 0.5}], "not a list of .name, value, low, high.")
    broken((*c(1), "observed_beside"), [{"name": "x", "value": 55, "low": 46, "high": 64}], "a share, not a percentage")
    broken((*main, "condoms_in_couple", "readings"), {"as_reported": 0.1}, "none of them as_reported")
    broken((*main, "condoms_in_couple", "readings"), {"others_none": 1.1}, "each with a share of acts")
    broken((*main, "encounters_a_year", "readings"), {"others_none": 0.1}, "for condoms_in_couple only")
    broken((*c(3), "observed"), {"value": 1, "low": 0.5, "high": 2}, "exactly 1 is on neither side of 1")
    broken((*c(3), "observed"), {"value": 2, "low": 1, "high": 4, "from_odds_ratio": [3, 1, 5], "b": 0.25}, "is not the odds ratio")
    broken((*c(3), "observed", "b"), 0.25, "from_odds_ratio: None is not a list")
    raw = made_up_file()                                     # 5 / (1 + 4 / 4) = 2.5, 3 / 1.5 = 2 and 9 / 3 = 3
    raw["candidates"][2]["comparisons"][3]["observed"] = {"value": 2.5, "low": 2, "high": 3, "from_odds_ratio": [5, 3, 9], "b": 0.25}
    assert loaded(run, tmp_path, raw)["d"].value == 2.5
    path = tmp_path / "twice.yaml"
    path.write_text("candidates: []\ncandidates: []\n")
    with pytest.raises(ValueError, match="is there twice"):
        load_targets(run.network.ds, path)
