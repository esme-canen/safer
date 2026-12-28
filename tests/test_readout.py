"""The scenario model read out as a study of couples would have measured it (`safer.scenario.readout`), and the file of the studies' figures
(`safer.scenario.targets`). Every couple and every number here is made up: no study's situation may be evaluated before its figures are
committed (docs/scenario_tests.md, rule 1).

The check on the arithmetic is a chain written out here: it shares the couple's rates with the model (`ScenarioRun.site_rates`) and nothing of
how they are followed, tested and counted. A small simulation, which keeps each couple's list of test results and counts from
the list afterwards, checks the counting."""
import itertools
import re
from dataclasses import replace

import numpy as np
import pytest
import yaml
from scipy.linalg import expm

from safer import Dataset, Network, NetOptions
from safer.scenario import Partnership, Person, Prevention, Scenario, ScenarioRun, Status, engine, load_targets, model_value, readout, target_inputs
from safer.scenario.engine import SiteRates
from safer.scenario.readout import Visits, both, concordance, every, follow_up, hpv, infected, inputs, known_partner, mixture, ratio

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
    return Scenario(f"made up {next(COUNT)}", "", system, tuple(people), (Partnership("you", "partner", encounters, condoms, together),), tell=tell)


# ------------------------------------------------------------------------------------------------------------------
# A couple written out by hand
# ------------------------------------------------------------------------------------------------------------------

def rates_of(run, sc, k):
    """The couple's rates, each person's outside partners infecting each site at its own rate: a named person's are so in `site_rates`, so yours are read from the same
    couple with your partner as you."""
    z, (you, partner) = run.site_rates(sc, k), sc.people
    turned = run.site_rates(replace(sc, name=f"{sc.name} turned", people=(replace(partner, name="you"), replace(you, name="partner"))), k)
    return replace(z, inflow=np.concatenate([turned.inflow[turned.owner == 1], z.inflow[z.owner == 1]]))


class ByHand:
    """One infection in one draw of a couple: chances of (set of infected sites), as a dict of frozensets, moved by matrix exponentials."""

    def __init__(self, run, sc, k, d, untested=()):
        """`untested`: 0 and 1, whose routine tests stop on the study's first day."""
        z = rates_of(run, sc, k)
        self.owner, self.S = z.owner.tolist(), z.S
        self.states = [frozenset(c) for r in range(z.S + 1) for c in itertools.combinations(range(z.S), r)]
        self.at = {s: i for i, s in enumerate(self.states)}
        people = tuple(replace(p, routine=replace(p.routine, testing_interval_days=None)) if i in untested else p for i, p in enumerate(sc.people))
        later = rates_of(run, replace(sc, name=f"{sc.name} {untested}", people=people), k)
        self.Q = {name: self.generator(x, d) for name, x in (("before", z), ("during", later))}
        self.brought = np.concatenate([run._carries(sc, k, p)[1][:, d] for p in sc.people])

    def generator(self, z, d):
        Q = np.zeros((len(self.states),) * 2)
        for s in self.states:
            for a in range(self.S):
                if a not in s:
                    Q[self.at[s], self.at[s | {a}]] += z.inflow[a, d] + sum(z.eta[a, b, d] for b in s)
                    continue
                gone = s if z.tell else {b for b in s if self.owner[b] == self.owner[a]} if z.treats == "person" else {a}
                Q[self.at[s], self.at[s - {a}]] += z.rho[a, d] - z.delta[a, d]
                Q[self.at[s], self.at[s - gone]] += z.delta[a, d]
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

    def study(self, years, start, looked, visits, treated=None):
        """(chance that one or more are counted, new infections counted) with `looked` (the tested sites of you, of your partner) through the visits."""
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
            if start == "just_treated":
                s = frozenset() if treated else self.without(s, 0)
            key = (s, start != "followed", 0, True)
            people[key] = people.get(key, 0.0) + p / total
        last = 0.0
        for day in visits.days:
            moved = {}
            for key in {key[1:] for key in people}:
                for s, p in self.move({k[0]: p for k, p in people.items() if k[1:] == key}, (day - last) / 365, "during").items():
                    fresh, counted, there = key
                    if there:
                        mine, theirs = found(s, 0), visits.partner_tested and found(s, 1)
                        counted, fresh = counted + (mine and fresh), not mine or visits.treats != "nobody"
                        there = not (mine and visits.leave)
                        if visits.treats == "both" and (mine or theirs):
                            s = frozenset()
                        elif visits.treats == "found":
                            s = self.without(s, 0) if mine else s
                            s = self.without(s, 1) if theirs else s
                    moved[s, fresh, counted, there] = moved.get((s, fresh, counted, there), 0.0) + p
            people, last = moved, day
        return sum(p for k, p in people.items() if k[2]), sum(p * k[2] for k, p in people.items())


CASES = [("women", "chlamydia", ("cervicovaginal",), ("urethral",)), ("men", "gonorrhea", ("urethral", "pharyngeal"), ("cervicovaginal", "rectal")),
         ("msm", "chlamydia", ("urethral", "rectal"), ("rectal",)), ("women", "trichomoniasis", ("cervicovaginal",), ("urethral",)), ("wsw", "gonorrhea", ("any",), ("cervicovaginal",))]


@pytest.mark.parametrize("side,k,yours,theirs", CASES, ids=[f"{c[0]}-{c[1]}" for c in CASES])
def test_a_couple_followed_through_a_studys_visits_is_the_couple_written_out(run, side, k, yours, theirs):
    """Concordance, the share infected on a day, and what is counted at the visits, against `ByHand`: from each start, with each rule for who is
    treated, with and without leaving, the partner tested or not, with telling, with a diagnosis that clears the person, and in the simple calculation."""
    sites = {"you": yours, "partner": theirs}
    plain, told = couple(side, tests=(200, 300)), couple(side, tests=(150, None), tell=True, together=0.4)
    every_visit = [Visits((0.0, 60.0, 200.0), "followed", "found", False, True), Visits((0.0, 91.0, 182.0), "followed", "nobody"), Visits((40.0, 150.0), "negative", "both", False, True),
                   Visits((40.0, 150.0), "just_treated", "found", True), Visits((30.0, 90.0, 400.0), "just_treated", "both", False, False), Visits((50.0, 220.0), "negative", "nobody", True, True)]
    for which, sc in ((run, plain), (run, told), (run.variant(treats="person"), plain), (run.simple(), plain)):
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
                sick[owner == 0], results = False, ["treated"]
            for day in visits.days:
                sick, last = live(sick, (day - last) / 365), day
                positive = [(sick & x).any() for x in looked]
                results.append("+" if positive[0] else "-")
                for who in (0, 1) if visits.partner_tested else (0,):
                    if positive[who] and visits.treats == "found":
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
    carries what the two brought, and nobody is infected again by an untreated partner."""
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
    again = follow_up(run, alone, "chlamydia", sites, Visits((90.0, 180.0), "just_treated"), partners_treated=0.0)
    assert again["ever"].max() < 1e-9


def test_where_everything_passes_the_two_are_infected_together(run):
    """With so many encounters that an infection passes at once, one infected site each: the partner is infected whenever you are, and you are found infected
    again as often as the partner, untreated, still has it. That is one infection held by two people: it ends only when both are clear at once, so nearly never."""
    sites, sc = {"you": ("cervicovaginal",), "partner": ("urethral",)}, couple(encounters=2e4, condoms=0.0, partners=(0.0, 0.0))
    assert concordance(run, sc, "trichomoniasis", sites)["chance"].min() > 0.98
    assert follow_up(run, sc, "trichomoniasis", sites, Visits((90.0,), "just_treated"), partners_treated=0.0)["ever"].min() > 0.95
    # with both treated and nobody from outside there is nothing left to catch
    cured = follow_up(run, sc, "trichomoniasis", sites, Visits((90.0,), "just_treated"), partners_treated=1.0)
    assert not cured["ever"].any() and not cured["counted"].any()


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
    for days, how in (((), {}), ((3.0, 2.0), {}), ((-1.0,), {}), ((1.0,), {"treats": "all"}), ((1.0,), {"leave": 1})):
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
    situation = {"system": "het", "couple_began": "established", "encounters_a_year": field(40), "condoms_in_couple": field(0.17, as_reported=0.2), "together_years": field(1.5), "tell": field(False, source="unruled"),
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


def test_a_wrong_file_is_refused_with_what_is_wrong(run, tmp_path):
    """One break at a time, each with a message that names it."""
    def broken(where, value, match, drop=False):
        raw = yaml.safe_load(yaml.safe_dump(made_up_file()))
        at = raw["candidates"]
        for key in where[:-1]:
            at = at[key]
        if drop:
            del at[where[-1]]
        else:
            at[where[-1]] = value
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
    path = tmp_path / "twice.yaml"
    path.write_text("candidates: []\ncandidates: []\n")
    with pytest.raises(ValueError, match="is there twice"):
        load_targets(run.network.ds, path)
