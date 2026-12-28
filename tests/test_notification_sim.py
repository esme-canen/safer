"""Partners notifying each other in the simulation (`safer.scenario.sim`): every step of docs/scenario_model.md, "Partners notifying each other: fixed before the
numbers", and the days and the pause that only the simulation has, on groups small enough to say beforehand what happens on which day. The numbers of the
steps are the document's, and every rate and chance is made up. Nothing is compared with the arithmetic, and no couple resembles a study's."""
import itertools
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import expm
from test_notification import by_messages, joined

from safer import Dataset, Network, NetOptions
from safer.model import CURABLE
from safer.scenario import Notices, Partnership, Person, Prevention, Scenario, ScenarioRun, Status, sim
from safer.scenario.describe import notification
from safer.scenario.notification import three_values

DELAYS = (2.0, 3.0, 7.0)        # days from a diagnosis to the notice, from there to being seen, from a test to its result
FOR_EVER = 1e9                  # days an infection lasts here if nobody treats it


# ------------------------------------------------------------------------------------------------------------------
# Groups lived through by hand
# ------------------------------------------------------------------------------------------------------------------

def chances_of(n, X=1, delays=DELAYS, **chances):
    """The numbers of notification (`sim._notification`). A chance is 1 unless it is given: one number, or {(who notifies, who is notified): number}, 0 for the others."""
    def table(x):
        return [[float(x.get((i, j), 0.0) if isinstance(x, dict) else x) for j in range(n)] for i in range(n)]
    finds = chances.get("finds", 1.0)
    return dict(**{name: table(chances.get(name, 1.0)) for name in ("notified", "onward", "care")}, at_once=float(chances.get("at_once", 1.0)),
                finds=[list(finds) if isinstance(finds, (list, tuple)) else [finds] * X for _ in range(n)],
                delays=dict(lowest=(0.0, 1.0, 5.0), usual=delays, highest=(14.0, 7.0, 8.0)), own="usual")


def spec_of(n, pairs, tell, X=1, **given):
    """A spec for the simulation: n people with X sites each. Every encounter infects every site; infections are silent and last for ever; nobody is tested; nothing
    comes from outside. `given` changes any of it."""
    plain = dict(scenario="made up", infection="any", draw=0, n=n, sites=[[f"site {x}" for x in range(X)]] * n, T1={way: np.ones((X, X)) for a, b in pairs for way in ((a, b), (b, a))},
                 encounters=dict.fromkeys(pairs, 52.0), age=dict.fromkeys(pairs, 2.0), nat=[[(FOR_EVER, 0.0, 0.0, 1.0)] * X] * n, mean=[[(1.0, 0.0)] * X] * n, interval=[None] * n,
                 covers=[[1.0] * X] * n, asked=[None] * n, inflow=[[0.0] * X] * n, prior=[[0.0] * X] * n, start=None, protected=[0.0] * n, alternatives=[None] * n, tell=tell,
                 lasting=False, seeds=[(j, x) for j in range(1, n) for x in range(X)])
    return {**plain, **given}


class Play:
    """A group lived through by hand. Days, not years. `sick`: {(person, site): the day on which that infection, there from the first, is diagnosed, or None if never}.
    `meet`: {pair: the days of their encounters}, each of which infects every site it can. `arrive`: [(day, person, site)] from outside.
    `window`: this is HIV with tests on dates, which miss it for so many days."""
    def __init__(self, n, pairs, sick, tell=None, meet=None, arrive=(), X=1, window=None, **options):
        self.X, tell = X, chances_of(n, X) if tell is None else tell
        self.group = sim._Group(spec_of(n, pairs, tell, X, window=window, lasting=window is not None), sim.SimOptions(**options), pairs)
        self.people, self.day = SimpleNamespace(scale=[1.0] * n, every=[[None] * X] * n, day=[[None] * X] * n, immune=[False] * n), 0.0
        self.notices, notice_of = [], self.group.notice_of                   # who was diagnosed, for every notice
        self.group.notice_of = lambda who, luck: self.notices.append(who) or notice_of(who, luck)
        for (i, x), day in sick.items():
            self.infect(i, x, day)
        silent = lambda m: np.full((3, X, m), 0.5)
        self.stretch = SimpleNamespace(arrivals=[(day / 365, i, x, (0.5, 0.5, 0.5)) for day, i, x in arrive],
                                       links=[(a, b, np.array(days) / 365, *[(np.zeros((X, len(days))), silent(len(days)))] * 2) for (a, b), days in (meet or {}).items()])

    def infect(self, i, x=0, day=None):
        if i == 0 and not self.group.sick(0):
            self.group.spells.append([self.day / 365, np.inf])
        self.group.ends[i][x], self.group.found[i][x], self.group.luck[i][x] = (FOR_EVER if day is None else day / 365), day is not None, 0.1 + 0.07 * i + 0.013 * x
        return self

    def to(self, day):
        """Live to the end of this moment: what happens on day `day` itself is over."""
        self.group.follow(self.people, self.stretch, self.day / 365, (day + 1e-6) / 365)
        self.day = day + 1e-6
        return self

    @property
    def sick(self):
        """Who is infected: the people's numbers, or with several sites (person, site)."""
        return {i if self.X == 1 else (i, x) for i, sites in enumerate(self.group.ends) for x, end in enumerate(sites) if end is not None}

    def cleared(self, *who, before, on):
        """Whether these people (or sites) are infected until day `on`, and not from then."""
        assert before < on
        return set(who) <= self.to(before).sick and self.to(on - 1e-3).sick >= set(who) and not set(who) & self.to(on).sick


COUPLE, LINE, STAR, TRIANGLE, RING = [(0, 1)], [(0, 1), (1, 2)], [(0, 1), (0, 2), (0, 3)], [(0, 1), (0, 2), (1, 2)], [(0, 1), (0, 2), (1, 3), (2, 3)]


def test_a_diagnosis_is_treated_that_day_and_the_partner_days_later():
    """Steps 6, 7, 11 and 12: diagnosed on day 10, your partner notifies you on day 12, and you are seen on day 15 and treated on the spot, at every site."""
    p = Play(2, COUPLE, {(1, 0): 10, (0, 0): None, (0, 1): None}, chances_of(2, 2, finds=0), X=2)            # whatever a test would find
    assert p.cleared((1, 0), before=9, on=10) and p.cleared((0, 0), (0, 1), before=11, on=15)
    assert p.group.spells == [[0.0, pytest.approx(15 / 365)]] and not p.to(1000).sick and p.notices == [1]        # and on the spot is no diagnosis
    # a chance of 0 at any of the three steps, and nothing comes of it, but for the treatment on the spot, in whose place there is a test
    for name in ("notified", "care"):
        assert Play(2, COUPLE, {(1, 0): 10, (0, 0): None}, chances_of(2, **{name: 0})).to(1000).sick == {0}, name
    # the days are the setting's own unless an option says otherwise
    for delays, day in ((None, 15), ("usual", 15), ("lowest", 11), ("highest", 31)):
        assert Play(2, COUPLE, {(1, 0): 10, (0, 0): None}, delays=delays).cleared(0, before=10, on=day), delays
    assert Play(2, COUPLE, {(1, 0): 10, (0, 0): None}, dict(chances_of(2), own="highest")).cleared(0, before=30, on=31)
    assert not Play(2, COUPLE, {(1, 0): 10, (0, 0): None}, delays="none").to(10).sick


@pytest.mark.parametrize("treats", ["site", "person"])
def test_a_diagnosis_clears_the_site_or_the_person(treats):
    """Step 6, for each of the ways to a diagnosis: symptoms or a routine test (which the simulation settles alike), and a test because of a notice."""
    p = Play(2, COUPLE, {(1, 0): 10, (1, 1): None, (0, 0): None, (0, 1): None}, chances_of(2, 2, at_once=0, finds=(1, 0), notified={(1, 0): 1}), X=2, treats=treats)
    left = lambda i: {(i, 1)} if treats == "site" else set()
    assert p.to(10).sick == left(1) | {(0, 0), (0, 1)} and p.to(21).sick == left(1) | {(0, 0), (0, 1)} and p.to(22).sick == left(1) | left(0)


def test_symptoms_and_routine_tests_are_diagnoses_and_an_infection_that_ends_by_itself_is_not():
    """Step 6, with the course settled by the simulation itself: on day 0 partner 1 catches it, with symptoms and treatment 6 days later, or silently and found by the test
    of day 20, or silently and over by itself before the test."""
    for numbers, days, over, seen in (((0.1, 0.9, 0.5), FOR_EVER, 6, 11), ((0.9, 0.9, 0.5), FOR_EVER, 20, 25), ((0.9, 0.1, 0.5), 60.0, -60 * np.log(0.9), None)):
        p = Play(2, COUPLE, {(0, 0): None})
        p.group.spec["nat"] = [[(days, 0.5, 6.0, 1.0)]] * 2
        p.people.every, p.people.day = [[None], [100 / 365]], [[None], [20 / 365]]
        p.group.catch(p.people, 1, 0, 0.0, numbers)
        assert p.cleared(1, before=1, on=over) and p.notices == ([1] if seen else [])
        assert p.cleared(0, before=over + 0.1, on=seen) if seen else p.to(900).sick == {0}


def test_sites_found_at_one_moment_give_one_notice():
    """And that the short process gives each site its own (6)."""
    two = {(1, 0): 10, (1, 1): 10, (0, 0): None}
    assert Play(2, COUPLE, two, chances_of(2, 2, notified=0), X=2).to(100).notices == [1]
    assert Play(2, COUPLE, {**two, (1, 1): 11}, chances_of(2, 2, notified=0), X=2).to(100).notices == [1, 1]
    assert Play(2, COUPLE, two, chances_of(2, 2, notified=0), X=2, process="short").to(100).notices == [1, 1]
    # two sites found by one test because of a notice are one too: 1's notice, and then 0's
    assert Play(2, COUPLE, {(1, 0): 10, (0, 0): None, (0, 1): None}, chances_of(2, 2, notified={(1, 0): 1}, at_once=0), X=2).to(100).notices == [1, 0]


def test_a_partner_is_one_on_the_day_the_message_arrives():
    """Steps 7 and 10: a partnership that begins between the diagnosis and the message carries it, one that begins a day later does not, and nobody is notified of the past."""
    for begins, hears in ((11, True), (13, False)):
        p = Play(2, COUPLE, {(1, 0): 10, (0, 0): None})
        p.group.link([])
        p.to(begins).group.link(COUPLE)
        assert (p.to(1000).sick == set()) == hears
    # passing on, too, goes by the partnerships of that day
    for begins, hears in ((11, True), (13, False)):
        p = Play(3, LINE, {(2, 0): 10, (0, 0): None})
        p.group.link([(1, 2)])
        p.to(begins).group.link(LINE)
        assert (p.to(1000).sick == set()) == hears


def test_a_notice_is_passed_on_at_once_by_whoever_hears_it():
    """Steps 8, 9 and 13: a line, its far end diagnosed on day 10. You hear on day 12 too, before your partner is seen, whether or not they go; you are tested on
    day 15 and treated on day 22."""
    for care in (1.0, {(1, 0): 1.0}):
        assert Play(3, LINE, {(2, 0): 10, (1, 0): None, (0, 0): None}, chances_of(3, notified={(2, 1): 1}, care=care)).cleared(0, before=21, on=22), care
    # the chance is that of passing on, not of notifying of one's own diagnosis, and the other way round
    assert Play(3, LINE, {(2, 0): 10, (0, 0): None}, chances_of(3, onward=0)).to(1000).sick == {0}
    assert Play(3, LINE, {(2, 0): 10, (1, 0): None, (0, 0): None}, chances_of(3, notified={(1, 0): 1, (0, 1): 1})).to(1000).sick == {0, 1}
    # of four in a line, the far end hears at the third step, the same day
    assert Play(4, [(0, 1), (1, 2), (2, 3)], {(3, 0): 10, (0, 0): None}).cleared(0, before=21, on=22)


def test_the_first_step_at_which_someone_hears_settles_it():
    """Step 9. In a triangle 2 is diagnosed and notifies both. You would not go for 2, and would for 1, from whom you hear it one step later: you don't go."""
    care = {(2, 0): 0, (1, 0): 1, (2, 1): 1, (0, 1): 1}
    assert Play(3, TRIANGLE, {(2, 0): 10, (0, 0): None}, chances_of(3, care=care)).to(1000).sick == {0}
    # if 2 doesn't notify you, you hear it from 1, go, and are tested and not treated on the spot
    assert Play(3, TRIANGLE, {(2, 0): 10, (0, 0): None}, chances_of(3, care=care, notified={(2, 1): 1})).cleared(0, before=21, on=22)
    # the notice comes back to the diagnosed person, and they don't go for it
    p = Play(3, TRIANGLE, {(2, 0): 10, (2, 1): None}, X=2, tell=chances_of(3, 2))
    assert p.to(1000).sick == {(2, 1)} and p.group.last[2] == pytest.approx(10 / 365)


def test_where_several_notify_someone_at_one_step_the_likelier_visit_counts():
    """Step 11, in a ring of four whose far side, 3, hears from both 1 and 2."""
    for sure in (1, 2):
        care = {(0, 1): 1, (0, 2): 1, (sure, 3): 1}
        assert Play(4, RING, {(0, 0): 10, (3, 0): None}, chances_of(4, care=care)).cleared(3, before=21, on=22)
        assert Play(4, RING, {(0, 0): 10, (3, 0): None}, chances_of(4, care=care, onward={(3 - sure, 3): 1})).to(1000).sick == {3}


def test_how_often_each_person_hears_and_goes():
    """Steps 7, 8, 11 and 12, with chances between 0 and 1 and every notice's own numbers: in the ring, how often 1 and 2 are both notified, and how often 3 goes,
    are the products written out here. Messages that were one draw a person, or shared between two steps, would show."""
    rng = np.random.default_rng(4)
    chances = {name: {way: float(rng.uniform(0.2, 0.9)) for a, b in RING for way in ((a, b), (b, a))} for name in ("notified", "onward", "care")}
    group = sim._Group(spec_of(4, RING, chances_of(4, at_once=0.4, finds=0.3, **chances)), sim.SimOptions(), RING)
    group.ends[1][0] = 1.0
    N, luck = 40000, rng.random(40000)
    notices = [group.notice_of(0, x) for x in luck]
    heard = [group.hear(notice) for notice in notices]
    first, on, care = (chances[x] for x in ("notified", "onward", "care"))
    a, b, x, y = first[0, 1], first[0, 2], on[1, 3], on[2, 3]
    direct = lambda h, j: j in h and h[j][0]
    want = {"both notified": (a * b, lambda h: direct(h, 1) and direct(h, 2)), "1 goes": (a * care[0, 1], lambda h: direct(h, 1) and h[1][1]),
            "3 goes": (a * b * (x * y * max(care[1, 3], care[2, 3]) + x * (1 - y) * care[1, 3] + (1 - x) * y * care[2, 3]) + a * (1 - b) * x * care[1, 3] + (1 - a) * b * y * care[2, 3],
                       lambda h: 3 in h and h[3][1]),
            "2 hears round the ring": (a * (1 - b) * x * on[3, 2], lambda h: 2 in h and not h[2][0])}
    for name, (p, holds) in want.items():
        assert abs(np.mean([holds(h) for h in heard]) - p) < 4 * np.sqrt(p * (1 - p) / N), name
    assert abs(np.mean([group.finds(1, notice) == [0] for notice in notices]) - 0.3) < 4 * np.sqrt(0.21 / N)
    assert abs(np.mean([notice.at_once[1] < 0.4 for notice in notices]) - 0.4) < 4 * np.sqrt(0.24 / N)
    # the numbers follow from the infection that was found, not from what else happened
    assert vars(group.notice_of(0, luck[0])) == vars(notices[0])


def test_what_a_test_because_of_a_notice_finds():
    """Step 13. Every site is tested, whatever the person's routine tests look at (here nobody has any). What was found on day 15 is cleared on day 22,
    whatever has happened there since; what was not found, or came later, stays."""
    tell = chances_of(2, 3, notified={(1, 0): 1}, at_once=0, finds=(1, 0, 1))
    p = Play(2, COUPLE, {(1, 0): 10, (0, 0): None, (0, 1): None}, tell, X=3)
    assert p.to(18).sick == {(0, 0), (0, 1)}
    p.group.clear(0, [0], p.day / 365)                      # it ends by itself, and site 0 is infected again on day 20; site 2 for the first time
    assert p.to(20).sick == {(0, 1)}
    assert p.infect(0, 0).infect(0, 2).to(21).sick == {(0, 0), (0, 1), (0, 2)} and p.to(22).sick == {(0, 1), (0, 2)}
    # what was found has ended by itself by the day of the result: it is a diagnosis all the same
    p = Play(2, COUPLE, {(1, 0): 10, (0, 0): None}, chances_of(2, notified={(1, 0): 1}, at_once=0)).to(18)
    p.group.clear(0, [0], p.day / 365)
    assert p.to(22).notices == [1, 0]
    # nothing found
    assert Play(2, COUPLE, {(1, 0): 10}, tell, X=3).to(100).notices == [1]


SECOND = dict(notified={(1, 0): 1, (0, 2): 1}, onward=0)            # 1 and 2 are your partners: 1 notifies you, you notify 2 of your own diagnoses, and nobody passes anything on
VEE = [(0, 1), (0, 2)]


def test_in_the_full_process_a_positive_result_gives_a_notice_of_its_own():
    """Unlike step 14: you are notified by 1, tested on day 15 and found on day 22; 2 hears of you on day 24 and is treated on day 27. If the test finds nothing, 2 hears nothing. If you
    are treated on the spot, neither."""
    p = Play(3, VEE, {(1, 0): 10, (0, 0): None, (2, 0): None}, chances_of(3, at_once=0, **SECOND))
    assert p.cleared(0, before=21, on=22) and p.notices == [1, 0] and p.cleared(2, before=33, on=34)         # 2 is tested too, on day 27
    for more in (dict(at_once=0, finds=0), dict(at_once=1)):
        p = Play(3, VEE, {(1, 0): 10, (0, 0): None, (2, 0): None}, chances_of(3, **SECOND, **more)).to(1000)
        assert p.notices == [1] and 2 in p.sick, more


def test_a_result_gives_no_notice_after_a_diagnosis_since_the_test():
    """The exception to that: your other site is diagnosed after the test of day 15, on day 18, and its notice is the last. The result still clears what was found.
    Diagnosed on day 14, before the test, the result gives a notice again."""
    for day, notices in ((18, [1, 0]), (14, [1, 0, 0])):
        p = Play(3, VEE, {(1, 0): 10, (0, 0): None, (0, 1): day}, chances_of(3, 2, at_once=0, **SECOND), X=2)
        assert p.cleared((0, 1), before=13, on=day) and p.cleared((0, 0), before=21, on=22) and p.to(1000).notices == notices


# ------------------------------------------------------------------------------------------------------------------
# Overlaps, which only the full process has
# ------------------------------------------------------------------------------------------------------------------

def test_a_visit_to_come_stands_and_there_is_no_second():
    """1 is diagnosed on day 10 and 2 on day 11, and both notify you. You are seen on day 15, not on day 16 too: infected again in between, you stay so."""
    p = Play(3, VEE, {(1, 0): 10, (2, 0): 11, (0, 0): None}, chances_of(3, onward=0))
    assert p.cleared(0, before=14, on=15) and not p.group.coming
    assert p.infect(0).to(1000).sick == {0} and p.notices == [1, 2]


@pytest.mark.parametrize("days", [(10, 11), (11, 10)], ids=["second hand first", "direct first"])
def test_either_message_from_the_diagnosed_person_makes_a_direct_partner(days):
    """2, 1 and you in a line. 2's notice comes to you by 1, at second hand, and 1's own directly. Whichever is first, you are seen on day 15 and treated on
    the spot. With 2's notice alone you are tested, and treated on day 22."""
    far, near = days
    tell = chances_of(3, notified={(2, 1): 1, (1, 0): 1}, onward={(1, 0): 1})
    assert Play(3, LINE, {(2, 0): far, (1, 0): near, (0, 0): None}, tell).cleared(0, before=14, on=15)
    assert Play(3, LINE, {(2, 0): 10, (0, 0): None}, tell).cleared(0, before=21, on=22)
    # even if you would not have gone for the second message by itself
    p = Play(3, LINE, {(2, 0): 10, (1, 0): 11, (0, 0): None}, tell).to(12)
    p.group.notification = dict(p.group.notification, care=[[0.0] * 3] * 3)
    assert p.cleared(0, before=14, on=15)


def test_a_notice_while_waiting_for_a_result_changes_nothing_for_that_person_and_is_passed_on():
    """You are tested on day 15. 2's notice comes on day 18: no second visit, so an infection caught on day 17 stays. But your partner 3 hears it from you and is
    tested on day 21."""
    p = Play(4, STAR, {(1, 0): 10, (2, 0): 16, (3, 0): None}, chances_of(4, notified={(1, 0): 1, (2, 0): 1}, onward={(0, 3): 1}, care={(1, 0): 1, (2, 0): 1}, at_once=0)).to(17)
    assert p.infect(0).to(1000).sick == {0, 3}                                      # 3 would not go
    p = Play(4, STAR, {(1, 0): 10, (2, 0): 16}, chances_of(4, notified={(1, 0): 1, (2, 0): 1}, onward={(0, 3): 1}, at_once=0)).to(17)
    p.infect(0).infect(3)                                                           # 3 heard 1's notice on day 12, and waits for a result too: nothing for them either
    assert p.to(1000).sick == {0, 3} and p.notices == [1, 2]
    # 3 joins you on day 17, so that 2's notice is the first they hear
    p = Play(4, STAR, {(1, 0): 10, (2, 0): 16, (3, 0): None}, chances_of(4, notified={(1, 0): 1, (2, 0): 1}, onward={(0, 3): 1}, at_once=0))
    p.group.link(STAR[:2])
    p.to(17).group.link(STAR)
    assert p.infect(0).cleared(3, before=27, on=28) and p.to(1000).sick == {0}


def test_a_diagnosis_before_a_visit_is_treated_and_notified_and_the_visit_still_comes():
    p = Play(3, VEE, {(1, 0): 10, (0, 0): 13, (0, 1): None, (2, 0): None}, chances_of(3, 2, **SECOND), X=2)
    assert p.cleared((0, 0), before=12, on=13) and p.cleared((0, 1), before=14, on=15)
    assert p.notices == [1, 0] and p.cleared((2, 0), before=17, on=18)


# ------------------------------------------------------------------------------------------------------------------
# The pause
# ------------------------------------------------------------------------------------------------------------------

def test_the_pause_stops_the_infection_both_ways_in_every_named_partnership():
    """You hear on day 12 and are treated on day 15. On day 13 you meet 1, who has just been treated and whom you would infect again; or 2, who would infect you."""
    for pause in (True, False):
        out = Play(3, VEE, {(1, 0): 10, (0, 0): None}, chances_of(3, **SECOND), meet={(0, 1): [13]}, pause=pause).to(14)
        into = Play(3, VEE, {(1, 0): 10, (2, 0): None}, chances_of(3, **SECOND), meet={(0, 2): [13]}, pause=pause).to(14)
        assert out.sick == ({0} if pause else {0, 1}) and into.sick == ({2} if pause else {0, 2})
        # in a partnership that begins during the pause as well
        p = Play(3, VEE, {(1, 0): 10, (2, 0): None}, chances_of(3, **SECOND), meet={(0, 2): [14]}, pause=pause)
        p.group.link(VEE[:1])
        p.to(13).group.link(VEE)
        assert p.to(14.5).sick == ({2} if pause else {0, 2})


@pytest.mark.parametrize("at_once, finds, until", [(1, 1, 15), (0, 1, 22), (0, 0, 22)], ids=["treated on the spot", "a positive result", "a negative result"])
def test_how_long_the_pause_lasts(at_once, finds, until):
    """From the message on day 12 to the treatment or the result. Your site 1 is infected from the first, and the test finds it or not. Before and after the pause, 2
    infects your site 0; treatment protects against nothing."""
    for day in (11, 12.5, until - 0.5, until + 0.5):
        p = Play(3, VEE, {(1, 0): 10, (2, 0): None, (0, 1): None}, chances_of(3, 2, at_once=at_once, finds=finds, **SECOND), meet={(0, 2): [day]}, X=2).to(day)
        assert ((0, 0) in p.sick) == (not 12 < day < until) and ((0, 1) in p.sick) == (day < until or not finds or day > until), day


def test_who_does_not_pause():
    # someone who was notified and will not go
    assert Play(3, VEE, {(1, 0): 10, (2, 0): None}, chances_of(3, **SECOND, care=0), meet={(0, 2): [13]}).to(14).sick == {0, 2}
    # the diagnosed person, whom 2 infects again the day after and a day later still, before and after the message to you
    for day in (11, 13):
        assert Play(3, LINE, {(1, 0): 10, (2, 0): None}, chances_of(3, notified={(1, 0): 1}, onward=0), meet={(1, 2): [day]}).to(14).sick == {1, 2}
    # sex with outside partners goes on, and they are never notified (1)
    assert Play(2, COUPLE, {(1, 0): 10}, arrive=[(13, 0, 0)]).to(14).sick == {0}
    assert Play(2, COUPLE, {(1, 0): 10}, arrive=[(10.5, 1, 0)]).to(1000).sick == {1}
    # someone treated in the meantime, after another diagnosis, has been treated: the pause is over, though the visit is still to come
    for day, caught in ((12.5, False), (14, True)):
        p = Play(3, VEE, {(1, 0): 10, (0, 0): 13, (2, 0): None}, chances_of(3, **SECOND), meet={(0, 2): [day]}).to(12.9)
        assert p.to(14.5).sick == ({0, 2} if caught else {2}) and p.cleared(*{0, 2} & p.sick - {2}, before=14.6, on=15)
    # who hears of another diagnosis before the visit pauses from then
    p = Play(3, VEE, {(1, 0): 10, (0, 0): 12.5, (2, 0): 11.5}, chances_of(3, **{**SECOND, "notified": {(1, 0): 1, (2, 0): 1}}), meet={(0, 2): [14]}).to(13)
    assert not p.group.paused[0] and p.infect(2).to(14.5).sick == {2} and p.group.paused[0]


# ------------------------------------------------------------------------------------------------------------------
# The short process, you as anyone else, the group's past, and the limits
# ------------------------------------------------------------------------------------------------------------------

def test_the_short_process_is_over_at_the_moment_of_the_diagnosis():
    """A line, its middle diagnosed on day 10. Your partner's other partner and you are treated or tested then and there; a test finds what it finds, and that is no further notice (14)."""
    p = Play(3, LINE, {(1, 0): 10, (0, 0): None, (0, 1): None, (2, 0): None}, chances_of(3, 2, at_once=0, finds=(1, 0)), X=2, process="short").to(10)
    assert p.sick == {(0, 1)} and p.notices == [1] and not p.group.coming and not any(p.group.paused)
    # treated on the spot only if notified by the diagnosed person
    assert Play(3, LINE, {(1, 0): 10, (0, 0): None}, chances_of(3, finds=0), process="short").to(10).sick == set()
    assert Play(3, LINE, {(2, 0): 10, (0, 0): None}, chances_of(3, finds=0), process="short").to(10).sick == {0}
    # you are found because of 1's notice and could notify 2: in the full process you do, and without delays all of it is one day's
    given = (3, VEE, {(1, 0): 10, (0, 0): None, (2, 0): None}, chances_of(3, at_once=0, **SECOND))
    assert Play(*given, process="short").to(1000).sick == {2} and not Play(*given, delays="none").to(10).sick
    # nobody pauses, and a visit chance of 0 is nobody seen
    assert Play(3, VEE, {(1, 0): 10, (2, 0): None}, chances_of(3, **SECOND), meet={(0, 2): [10.5]}, process="short").to(11).sick == {0, 2}
    assert Play(2, COUPLE, {(1, 0): 10, (0, 0): None}, chances_of(2, care=0), process="short").to(11).sick == {0}


def test_you_are_treated_like_everyone_else():
    """Step 2: one history of a line of four, with you at each place in it."""
    pairs, sick, meet = [(0, 1), (1, 2), (2, 3)], {(0, 0): 10, (1, 0): None, (3, 0): None}, {(1, 2): [11, 14], (2, 3): [16, 40], (0, 1): [13]}
    # 1 hears on day 12 and is tested on day 15, when 2, infected on day 11, has heard and is tested as well; both have results on day 22, and 3 too
    chances = dict(notified={(0, 1): 1, (1, 2): 1, (2, 1): 1}, onward={(1, 2): 1}, at_once=0)
    wanted = [(11, {1, 2, 3}), (21.9, {1, 2, 3}), (22, {3}), (39, {3}), (41, {2, 3})]
    for order in itertools.permutations(range(4)):
        ways = {name: {(order[i], order[j]): p for (i, j), p in x.items()} if isinstance(x, dict) else x for name, x in chances.items()}
        place = lambda pair: tuple(sorted(order[i] for i in pair))
        p = Play(4, [place(pair) for pair in pairs], {(order[i], x): day for (i, x), day in sick.items()}, chances_of(4, **ways), meet={place(pair): days for pair, days in meet.items()})
        for day, who in wanted:
            assert p.to(day).sick == {order[i] for i in who}, (order, day)


def test_a_group_that_notifies_has_done_so_since_it_began():
    """Step 5: a couple of two years. Your partner brought it, and is tested every 90 days; you never are. With nobody notified, you
    have it today unless that test came before the first encounter. With notification nearly nobody has it. If people notified in the coming year only, the two would be the same."""
    for tell, few in ((False, False), (chances_of(2), True)):
        spec = spec_of(2, COUPLE, tell, start=[[0.0], [1.0]], interval=[None, 90.0])
        rng = np.random.default_rng(3)
        sick = np.mean([sim._until_today(spec, sim.SimOptions(), rng)[1].sick(0) for _ in range(100)])
        assert sick < 0.1 if few else sick > 0.85


def busy(n, pairs, tell, **given):
    """A group in which everything goes on at once: two sites each, symptoms, tests that miss, clearance, arrivals, chances of infection between 0 and 1."""
    rng = np.random.default_rng(8)
    return spec_of(n, pairs, tell, X=2, **{**dict(T1={way: rng.uniform(0.1, 0.5, (2, 2)) for a, b in pairs for way in ((a, b), (b, a))}, nat=[[(200.0, 0.3, 6.0, 0.8), (300.0, 0.1, 9.0, 0.7)]] * n,
                                                  interval=[90.0] * n, covers=[[1.0, 0.6]] * n, inflow=[[0.6, 0.4]] * n, prior=[[0.1, 0.2]] * n, start=[[0.2, 0.2]] * n), **given})


@pytest.mark.parametrize("options", [dict(), dict(process="short"), dict(delays="none"), dict(delays="highest", pause=False), dict(treats="person"), dict(encounters="poisson", tests="together")],
                         ids=lambda x: " ".join(map(str, x.values())) or "as it is")
def test_with_nobody_notified_a_run_is_the_run_without_notification(options):
    """To the last digit, by seed and by path, from the day the group began or in the long run. The same holds where people would notify and nobody is ever diagnosed."""
    nobody, silent = chances_of(3, 2, notified=0), dict(nat=[[(200.0, 0.0, 6.0, 0.0)] * 2] * 3)
    for given, tell in ((dict(), nobody), (dict(start=None), nobody), (dict(start=None, age={(0, 1): 0.0, (1, 2): 1.0}), nobody), (silent, chances_of(3, 2))):
        for mode in (dict(replicates=40), dict(mode="path", replicates=150, path_years=300.0, enough=None)):
            assert sim.simulate_rates(busy(3, LINE, tell, **given), sim.SimOptions(**mode, **options)) == sim.simulate_rates(busy(3, LINE, False, **given), sim.SimOptions(**mode, **options))


def test_with_every_chance_at_one_a_run_is_the_one_in_which_everyone_is_treated():
    """To the last digit: with the variant "the whole person", a test that misses nothing and no delays, in the short process and the full one; in a couple whatever the test misses.
    With delays, or a test that misses, a group of three is another run. (Two people found at one moment are one event for
    `tell: true` and two in the full process, so the count of events is left out.)"""
    path = dict(mode="path", replicates=150, treats="person")
    for tests in ("staggered", "together"):
        figures = lambda got: {name: x for name, x in got.items() if name != "events"}
        perfect = lambda n, pairs, **given: figures(sim.simulate_rates(busy(n, pairs, True, **given), sim.SimOptions(**path, tests=tests)))
        for how in (dict(process="short"), dict(delays="none")):
            runs = lambda n, pairs, tell, **given: figures(sim.simulate_rates(busy(n, pairs, tell, **given), sim.SimOptions(**path, tests=tests, **how)))
            for given in (dict(), dict(age={(0, 1): 0.5, (1, 2): 1.5}), dict(age={(0, 1): 0.0, (1, 2): 1.5})):
                assert runs(3, LINE, chances_of(3, 2), **given) == perfect(3, LINE, **given), (how, given)
            assert runs(2, COUPLE, chances_of(2, 2, finds=0.3)) == perfect(2, COUPLE), how
            assert runs(3, LINE, chances_of(3, 2, finds=0.3)) != perfect(3, LINE), how
    assert sim.simulate_rates(busy(3, LINE, chances_of(3, 2)), sim.SimOptions(**path))["share_infected"] != perfect(3, LINE)["share_infected"]


def test_without_delays_the_pause_does_nothing_and_a_copy_of_a_group_lives_its_own_life():
    path = dict(mode="path", replicates=150)
    some = chances_of(3, 2, notified=0.6, onward=0.5, care=0.7, at_once=0.5, finds=0.8)
    runs = lambda **options: sim.simulate_rates(busy(3, LINE, some), sim.SimOptions(**path, **options))
    assert runs(delays="none") == runs(delays="none", pause=False) and runs() != runs(pause=False)
    # a new partnership in the long run is lived through in copies of the group (`_new_partnerships`)
    p = Play(3, VEE, {(1, 0): 10, (0, 0): None, (2, 0): None}).to(13)
    new = p.group.copy(VEE)
    assert new.partners == [[1, 2], [0], [0]] and new.paused == [True, False, True] and new.visit[0] and len(new.coming) == 2 and not new.spells
    new.spells.append([0.0, np.inf])
    new.follow(p.people, p.stretch, 13 / 365, 30 / 365)
    assert not new.sick(0) and p.sick == {0, 2} and p.group.visit[0] and len(p.group.coming) == 2 and p.cleared(0, before=14, on=15)


def test_a_couple_in_the_short_process_is_the_chain_written_out():
    """One site each, constant rates of ending and encounters at random times: four states. A diagnosis of either clears the other with the chance that they are notified, go,
    and are treated or found. In the long run and over the year, within the simulation's error."""
    inflow, rate, share, meets, T = (0.3, 0.5), (1.5, 1.0), (0.6, 0.7), 4.0, {(0, 1): 0.6, (1, 0): 0.4}
    chances = dict(notified={(0, 1): 0.7, (1, 0): 0.8}, care={(0, 1): 0.9, (1, 0): 0.6}, at_once=0.5, finds=0.5)
    def chain(notifying):
        Q = np.zeros((4, 4))                                    # bit 0: you, bit 1: your partner
        for i, j in ((0, 1), (1, 0)):
            me, both, other = 1 << i, 3, 1 << j
            clears = notifying * chances["notified"][i, j] * chances["care"][i, j] * (0.5 + 0.5 * 0.5)
            Q[0, me] += inflow[i]
            Q[other, both] += inflow[i] + meets * T[i, j]
            Q[me, 0] += rate[i]
            Q[both, other] += rate[i] * (1 - share[i] * clears)
            Q[both, 0] += rate[i] * share[i] * clears
        np.fill_diagonal(Q, -Q.sum(1))
        pi = np.linalg.lstsq(np.vstack([Q.T, np.ones(4)]), np.array([0, 0, 0, 0, 1.0]), rcond=None)[0]
        return dict(per_year=pi[0] * Q[0, 1] + pi[2] * Q[2, 3], share_infected=pi[1] + pi[3])
    spec = spec_of(2, COUPLE, chances_of(2, **chances), T1={way: np.array([[x]]) for way, x in T.items()}, encounters={(0, 1): meets}, inflow=[[x] for x in inflow],
                   mean=[[(1 / r, f)] for r, f in zip(rate, share)])
    got = sim.simulate_rates(spec, sim.SimOptions(mode="path", process="short", course="exponential", encounters="poisson", path_years=15000.0, enough=None))
    want, without = chain(1), chain(0)
    off = lambda x: [abs(got[name] - x[name]) / got[f"{name}_se"] for name in x]
    assert max(off(want)) < 4 and max(off(without)) > 8


# ------------------------------------------------------------------------------------------------------------------
# HIV
# ------------------------------------------------------------------------------------------------------------------

WINDOW = 18.0


def with_hiv(n, pairs, sick, tell=None, **more):
    """`Play` for HIV, with the setting in which delays and the pause would show if HIV had them."""
    return Play(n, pairs, sick, chances_of(n, at_once=0) if tell is None else tell, window=WINDOW, **{**dict(delays="highest"), **more})


def test_the_day_on_which_a_test_finds_hiv():
    """Tests on days 20, 110, 200: the first that is a window period or more after the infection finds it, each time and with a notice. Someone who never tests is
    diagnosed after a random time, and so is everyone with `course="exponential"`. HIV that is known of already is never found."""
    for caught, found in ((0, 20), (1.9, 20), (2.1, 110), (30, 110), (91.9, 110), (92.1, 200)):
        p = with_hiv(2, COUPLE, {})
        p.people.every, p.people.day = [[None], [90 / 365]], [[None], [20 / 365]]
        p.to(caught).group.catch(p.people, 1, 0, caught / 365, (0.5, 0.5, 0.5))
        assert p.cleared(1, before=caught, on=found) and p.notices == [1], caught
    for every, course in ((None, "dated"), (90 / 365, "exponential")):
        p = with_hiv(2, COUPLE, {}, course=course)
        p.group.spec["mean"], p.people.every, p.people.day = [[(0.4, 0.0)]] * 2, [[None], [every]], [[None], [20 / 365]]
        p.group.catch(p.people, 1, 0, 0.0, (0.99, 0.5, 0.5))
        assert p.cleared(1, before=1, on=0.4 * 365 * np.log(2)) and p.notices == [1]
    p = with_hiv(2, COUPLE, {(0, 0): None})
    p.group.spec["mean"] = [[(np.inf, 0.0)]] * 2
    p.group.catch(p.people, 1, 0, 0.0, (0.5, 0.5, 0.5))
    assert p.to(1e6).sick == {0, 1} and not p.notices
    # over all days of the infection, half an interval and the window: the years to a diagnosis that the arithmetic takes
    p, took = with_hiv(1, [], {}), []
    p.people.every, p.people.day = [[90 / 365]], [[20 / 365]]
    for caught in np.arange(0, 90, 0.5) + 0.25:
        p.group.catch(p.people, 0, 0, caught / 365, (0.5, 0.5, 0.5))
        took.append(p.group.ends[0][0] * 365 - caught)
    assert np.mean(took) == pytest.approx(WINDOW + 45) and min(took) >= WINDOW and max(took) < WINDOW + 90


@pytest.mark.parametrize("tell", [None, False], ids=["notified", "nobody notified"])
def test_someone_diagnosed_with_hiv_passes_nothing_on_and_cannot_catch_it_again(tell):
    """Step 18. 1 is diagnosed on day 10, and meets 2, who doesn't have it, on day 11 and 0, who has it and will not hear, on day 12; and is exposed outside on day 13."""
    tell = chances_of(3, at_once=0, care=0) if tell is None else tell
    p = with_hiv(3, LINE, {(1, 0): 10, (0, 0): None}, tell, meet={(1, 2): [11], (0, 1): [12]}, arrive=[(13, 1, 0)])
    assert p.to(9).sick == {0, 1} and p.to(10).sick == {0} and p.to(1000).sick == {0} and p.group.knows == [False, True, False]
    # for you too, the days on which you have it without knowing end there, and there are no more
    p = with_hiv(2, COUPLE, {(0, 0): 10, (1, 0): None}, chances_of(2, at_once=0, care=0) if tell else False, meet={(0, 1): [12]}, arrive=[(13, 0, 0)])
    assert not p.to(1000).group.sick(0) and p.group.spells == [[0.0, pytest.approx(10 / 365)]]
    # it is the diagnosis that does it: another infection comes back
    assert Play(3, LINE, {(1, 0): 10, (0, 0): None}, tell, meet={(0, 1): [12]}).to(1000).sick == {0, 1}


def test_the_notice_the_test_and_the_diagnosis_for_hiv_are_one_moment():
    """Steps 16 to 18, in the full process with the longest delays and a pause as in the short one: 1 is diagnosed on day 10, and you, infected the day before by 1, or
    long before, are found that moment, though a routine test would miss it."""
    for options in (dict(), dict(process="short"), dict(pause=False)):
        for sick, meet in (({(1, 0): 10}, {(0, 1): [9]}), ({(1, 0): 10, (0, 0): None}, {})):
            p = with_hiv(2, COUPLE, sick, meet=meet, **options)
            assert p.cleared(0, before=9.5, on=10) and p.group.knows == [True, True] and not p.group.coming and not any(p.group.paused) and p.notices == [1, 0]
    # notified and gone, or not gone: only who goes is found
    p = with_hiv(3, VEE, {(0, 0): 10, (1, 0): None, (2, 0): None}, chances_of(3, at_once=0, care={(0, 1): 1})).to(1000)
    assert p.sick == {2} and p.group.knows == [True, True, False]


def test_a_test_that_finds_nothing_protects_against_nothing():
    """Step 19. You are notified on day 10, go, and don't have it. 2, who has not been notified, gives it to you on day 11: you catch it and pass it on to 3."""
    p = with_hiv(4, STAR, {(1, 0): 10, (2, 0): None}, chances_of(4, at_once=0, notified={(1, 0): 1}, onward=0), meet={(0, 2): [11], (0, 3): [12]})
    assert p.to(10.5).group.knows == [False, True, False, False] and p.to(13).sick == {0, 2, 3}


def test_a_notice_of_hiv_is_passed_on_and_whoever_it_finds_notifies_every_partner():
    """Steps 8, 9 and 16, a line whose far end is diagnosed: you are found the same moment if your partner passes it on, whether or not they go. If nobody passes anything on, your partner is
    found, and notifies you of that. Someone who hears and doesn't go, or goes and doesn't have it, has nothing of their own to tell."""
    three, quiet = {(2, 0): 10, (1, 0): None, (0, 0): None}, lambda n, **more: chances_of(n, at_once=0, onward=0, **more)
    p = with_hiv(3, LINE, three, chances_of(3, at_once=0, care={(1, 0): 1})).to(10)
    assert p.sick == {1} and p.notices == [2, 0]
    for options in (dict(), dict(process="short")):
        p = with_hiv(3, LINE, three, quiet(3), **options).to(10)
        assert not p.sick and p.notices == [2, 1, 0] and p.group.knows == [True] * 3
    p = with_hiv(3, LINE, three, quiet(3, care={(1, 0): 1})).to(1000)
    assert p.sick == {0, 1} and p.notices == [2]
    p = with_hiv(3, LINE, {(2, 0): 10, (0, 0): None}, quiet(3)).to(1000)
    assert p.sick == {0} and p.notices == [2]
    # it goes on for as long as someone is found, each with one notice; and through you as through anyone
    p = with_hiv(4, [(0, 1), (1, 2), (2, 3)], {(3, 0): 10, (2, 0): None, (1, 0): None, (0, 0): None}, quiet(4)).to(10)
    assert not p.sick and p.notices == [3, 2, 1, 0]
    p = with_hiv(3, VEE, {(1, 0): 10, (0, 0): None, (2, 0): None}, quiet(3)).to(10)
    assert not p.sick and p.notices == [1, 0, 2]
    # a second notice is a second chance to go: 1 would not go for 2, and does for you, who were found because of 2
    p = with_hiv(3, TRIANGLE, three, quiet(3, care={(2, 0): 1, (0, 1): 1})).to(10)
    assert not p.sick and p.notices == [2, 0, 1]
    # of a curable infection nobody notifies of a find (14)
    p = Play(3, LINE, three, quiet(3), process="short").to(1000)
    assert p.sick == {0} and p.notices == [2]
    # someone diagnosed long ago passes a notice on like anyone, and it changes nothing for them; nor does it for someone whose HIV is known of
    p = with_hiv(3, LINE, {(1, 0): 5, (2, 0): 10, (0, 0): None}, chances_of(3, at_once=0, notified={(2, 1): 1}))
    assert p.cleared(0, before=9, on=10) and p.group.knows == [True] * 3
    p = with_hiv(3, LINE, three, dict(chances_of(3, at_once=0), finds=[[1.0], [0.0], [1.0]])).to(10)
    assert p.sick == {1} and p.group.knows == [True, False, True] and p.notices == [2, 0]


def test_each_notice_of_hiv_has_its_own_luck():
    """Step 16 in a triangle in which everyone has it. 2 is diagnosed and both others hear, and each goes with a chance of 0.5. If only one does, who is found, the other hears of that too and goes with 0.5 again:
    both are found half the time. With one luck for both notices it would be a quarter, as if a find gave none."""
    rng, N, both = np.random.default_rng(7), 4000, 0
    for luck in rng.random((N, 3)):
        p = with_hiv(3, TRIANGLE, {(2, 0): None, (1, 0): None, (0, 0): None}, chances_of(3, at_once=0, care=0.5))
        p.group.luck = [[float(x)] for x in luck]
        p.group.treat(2, [0], 0.0, whole=True)
        changed = p.group.diagnosis(2, 0.0, float(luck[2]))
        assert {i for i in (0, 1) if p.group.knows[i]} <= changed
        both += not p.sick
    assert abs(both / N - 0.5) < 4 * np.sqrt(0.25 / N)


def test_you_are_treated_like_everyone_else_for_hiv():
    """Step 2: one history of a line of four, with you at each place in it. 0 is found on day 10 and 1 with it; 2, infected by 1 on day 9, hears it and does not go, infects 3 on day 20,
    can't infect 1 again on day 21, and is found by a test on day 30, and 3 with them."""
    pairs, sick, meet = [(0, 1), (1, 2), (2, 3)], {(0, 0): 10, (1, 0): None}, {(1, 2): [9, 21], (2, 3): [20]}
    wanted = [(8, {0, 1}), (9.5, {0, 1, 2}), (10, {2}), (20.5, {2, 3}), (29, {2, 3}), (30, set())]
    for order in itertools.permutations(range(4)):
        place = lambda pair: tuple(sorted(order[i] for i in pair))
        care = {(order[i], order[j]): 1 for i, j in ((0, 1), (2, 1), (2, 3))}
        p = with_hiv(4, [place(pair) for pair in pairs], {(order[i], x): day for (i, x), day in sick.items()}, chances_of(4, at_once=0, care=care), meet={place(pair): days for pair, days in meet.items()})
        p.people.every[order[2]], p.people.day[order[2]] = [1.0], [30 / 365]
        for day, who in wanted:
            assert p.to(day).sick == {order[i] for i in who}, (order, day)


# you - 1 - 2, or a triangle: partnerships of different ages, and rates high enough for many infections in three years
HIV_GROUPS = {"line": {(0, 1): 2.0, (1, 2): 0.7}, "far pair first": {(0, 1): 0.6, (1, 2): 1.5}, "triangle": {(0, 1): 1.5, (0, 2): 0.8, (1, 2): 0.4}, "new today": {(0, 1): 0.0, (1, 2): 1.0}}
HAZARD = {(0, 1): 1.1, (1, 0): 0.8, (1, 2): 1.4, (2, 1): 0.9, (0, 2): 0.7, (2, 0): 1.2}                      # a year, into the first from the second
FOUND, OUTSIDE, BROUGHT = (0.8, 1.5, 1.1), (0.15, 0.4, 0.5), (0.1, 0.3, 0.4)                                  # diagnoses a year; infections a year; the chance of having it on joining and not knowing
AWARE = (0.0, 0.3, 0.25)                                                                                        # and of knowing


def hiv_spec(ages, tell, aware=AWARE):
    """The group for `encounters="smooth"` and `course="exponential"`, with which the simulation is the chain below."""
    each = {pair: max(HAZARD[pair], HAZARD[pair[::-1]]) for pair in ages}
    joining = [not any(i in pair and age > 0 for pair, age in ages.items()) for i in range(3)]
    return spec_of(3, list(ages), tell, window=WINDOW, aware=list(aware), lasting=True, age=ages, encounters=each, T1={way: np.array([[-np.expm1(-HAZARD[way] / each[pair])]]) for pair in ages for way in (pair, pair[::-1])},
                   mean=[[(1 / rate, 0.0)] for rate in FOUND], inflow=[[x] for x in OUTSIDE], prior=[[x] for x in BROUGHT], start=[[0.0 if new else x] for x, new in zip(BROUGHT, joining)])


class HivChain:
    """The same group written out: each person has never had it (0), has it without knowing (1) or has been diagnosed (2), before they joined or since. What a notice does is taken from
    every message listed (`by_messages`), and whoever it finds sends one too. `aware`: the chance that each knew on joining."""
    states = list(itertools.product((0, 1, 2), repeat=3))

    def __init__(self, ages, tell, aware=AWARE):
        self.ages, self.aware, table = ages, aware, (lambda name: np.array(tell[name])[..., None]) if tell else (lambda name: np.zeros((3, 3, 1)))
        self.notices, self.at = Notices(table("notified"), table("onward"), table("care"), np.zeros(1)), {s: a for a, s in enumerate(self.states)}

    def diagnosed(self, s, i, on) -> dict:
        """{the state after a diagnosis of i in state s, with all that follows: its chance}. `left`: states with the notices still to be sent."""
        out, left = {}, {(s[:i] + (2,) + s[i + 1:], (i,)): 1.0}
        while left:
            (now, senders), p = left.popitem()
            if not senders:
                out[now] = out.get(now, 0.0) + p
                continue
            for pattern, q in by_messages(self.notices, senders[0], on, 0).items():
                new = tuple(j for j in range(3) if now[j] == 1 and pattern[j])
                then = tuple(2 if j in new else x for j, x in enumerate(now)), senders[1:] + new
                left[then] = left.get(then, 0.0) + p * q
        return out

    def generator(self, t, outside=True, over=False):
        """(rates (27, 27) with the partnerships that have begun by time t, the rate at which you are infected in each state). `over`: nothing follows an infection of you."""
        begun = [pair for pair, age in self.ages.items() if -age <= t]
        here, on, Q, caught = {i for pair in begun for i in pair}, joined(3, begun), np.zeros((27, 27)), np.zeros(27)
        for s, a in self.at.items():
            if over and s[0]:
                continue
            for i in range(3):
                if s[i] == 0:
                    rate = (OUTSIDE[i] if outside and i in here else 0.0) + sum(HAZARD[i, j] for j in range(3) if on[i, j] and s[j] == 1)
                    Q[a, self.at[s[:i] + (1,) + s[i + 1:]]] += rate
                    caught[a] += rate * (i == 0)
                elif s[i] == 1:
                    for after, p in self.diagnosed(s, i, on).items():
                        Q[a, self.at[after]] += FOUND[i] * p
        return Q - np.diag(Q.sum(1)), caught

    def lived(self, p, t, stop, **how):
        """(the chances of the states at time `stop`, the time spent in each of them and the infections of you meanwhile)."""
        spent, infections, days = np.zeros(27), 0.0, sorted({-age for age in self.ages.values() if t < -age < stop} | {t, stop})
        for begin, end in zip(days, days[1:]):
            Q, caught = self.generator(begin, **how)
            both = expm(np.block([[Q, np.eye(27)], [np.zeros((27, 54))]]) * (end - begin))
            spent, infections, p = spent + p @ both[:27, 27:], infections + p @ both[:27, 27:] @ caught, p @ both[:27, :27]
        return p, spent, infections

    def year(self):
        """What a path gives, from the day the group began: each person comes in on their first day."""
        p, t, here = np.eye(27)[0], -max(self.ages.values()), set()
        for day in sorted({-age for age in self.ages.values()} | {0.0}):
            p, t = (self.lived(p, t, day)[0] if day > t else p), day
            came = {i for pair, age in self.ages.items() if -age <= t for i in pair} - here
            for i in came:
                p = sum(x * chance * np.eye(27)[self.at[s[:i] + (has,) + s[i + 1:]]] for s, x in zip(self.states, p) if x > 0
                        for has, chance in enumerate((1 - BROUGHT[i] - self.aware[i], BROUGHT[i], self.aware[i])))
            here |= came
        first = np.array(self.states)[:, 0]
        _, spent, infections = self.lived(p, 0.0, 1.0)
        free = np.where(first == 0, p, 0.0)
        return dict(per_year=infections, share_infected=spent[first == 1].sum(), first_passage=1 - self.lived(free, 0.0, 1.0, over=True)[0][first == 0].sum() / free.sum())

    def reach(self, j, years):
        """The chance that HIV that j has on their first day, unknowingly, reaches you by today, and by `years` from now, nothing coming from outside."""
        start = -max(age for pair, age in self.ages.items() if j in pair)
        p, other = np.zeros(27), 3 - j
        for has, chance in ((0, 1 - self.aware[other]), (2, self.aware[other])):
            p[self.at[tuple({j: 1, other: has}.get(i, 0) for i in range(3))]] = chance
        return [self.lived(p, start, stop, outside=False, over=True)[0][np.array(self.states)[:, 0] > 0].sum() if stop > start else 0.0 for stop in (0.0, years)]


SOME = dict(at_once=0, notified=1, onward={(0, 1): 0.7, (1, 0): 0.5, (1, 2): 0.8, (2, 1): 0.6, (0, 2): 0.4, (2, 0): 0.9}, care={(0, 1): 0.6, (1, 0): 0.8, (1, 2): 0.5, (2, 1): 0.7, (0, 2): 0.9, (2, 0): 0.4})
IN_LAW = dict(course="exponential", encounters="smooth")


@pytest.mark.parametrize("group", HIV_GROUPS)
def test_hiv_in_a_group_is_the_chain_written_out(group):
    """Your infections in the coming year, the share of it in which you have HIV without knowing, your risk if you are uninfected today, and how often what each of the others
    brought reaches you, within the simulation's error, with and without notices. The two chains differ by more than that; and so does one in which those who knew when they joined can catch it like anyone."""
    ages, far, unaware = HIV_GROUPS[group], 0.0, 0.0
    for tell in (chances_of(3, **SOME), False):
        spec, chain, other = hiv_spec(ages, tell), HivChain(ages, tell), HivChain(ages, False if tell else chances_of(3, **SOME))
        got, want = sim.simulate_rates(spec, sim.SimOptions(mode="path", replicates=12000, **IN_LAW)), chain.year()
        assert got["infections_of_you"] > 1000
        for name, x in want.items():
            assert abs(got[name] - x) < 4 * got[f"{name}_se"], (name, bool(tell))
            far = max(far, abs(got[name] - other.year()[name]) / got[f"{name}_se"])
            unaware = max(unaware, abs(got[name] - HivChain(ages, tell, (0.0,) * 3).year()[name]) / got[f"{name}_se"])
        got = sim.simulate_rates(spec, sim.SimOptions(replicates=6000, years=1.5, **IN_LAW))
        for j in (1, 2):
            for x, se, p in zip(got["reach"][j - 1], got["reach_se"][j - 1], chain.reach(j, 1.5)):
                assert abs(x - p) < 4 * se, (j, bool(tell))
    assert far > 8 and unaware > 8


@pytest.mark.parametrize("every", [90.0, 365.0, None])
def test_how_long_what_someone_carries_on_joining_lasts(every):
    """HIV that someone brings starts on the day they join, and is found, on average over test days, after the time that the arithmetic gives every infection: a window and half an interval; without tests, the years to a diagnosis.
    That is an approximation. Found in progress it would last less with tests: the mean square of an infection's length over twice its mean."""
    years = 1.2 if every is None else (WINDOW + every / 2) / 365
    spec, rng = spec_of(2, COUPLE, False, window=WINDOW, lasting=True, start=[[0.0], [1.0]], interval=[None, every], mean=[[(years, 0.0)]] * 2), np.random.default_rng(6)
    lasts = []
    for _ in range(6000):
        people, group = sim._people(spec, sim.SimOptions(), rng), sim._Group(spec, sim.SimOptions(), COUPLE)
        sim._comes_in(spec["start"][1], people, group, 1, -2.0, rng)
        lasts.append(group.ends[1][0] + 2.0)
    se = np.std(lasts) / np.sqrt(len(lasts))
    assert abs(np.mean(lasts) - years) < 4 * se
    in_progress = np.mean(np.square(lasts)) / (2 * np.mean(lasts)) / years
    assert (0.5 < in_progress < 0.7) if every else abs(in_progress - 1) < 0.1


def test_someone_who_knows_of_their_hiv_when_they_join_neither_catches_it_nor_passes_it_on():
    """By path and by seed. Your partner knows of theirs, or not: with nobody aware their outside partners give you HIV through them. In a line, a partner who knows stops what the far end brought; the one whose infection
    is followed doesn't know of it."""
    couple = lambda aware: hiv_spec({(0, 1): 2.0, (1, 2): 2.0}, False, aware)
    alone = dict(inflow=[[0.0], [3.0], [3.0]], start=[[0.0]] * 3)
    path = lambda aware: sim.simulate_rates(dict(couple(aware), **alone), sim.SimOptions(mode="path", replicates=300, **IN_LAW))
    assert path((0.0, 1.0, 0.0))["per_year"] == path((0.0, 1.0, 1.0))["share_infected"] == 0 < path((0.0, 0.0, 1.0))["per_year"]
    seed = lambda aware: [then for _, then in sim.simulate_rates(couple(aware), sim.SimOptions(replicates=400, **IN_LAW))["reach"]]
    first, second = seed((0.0, 1.0, 1.0))
    assert first > 0.2 and second == 0 < seed((0.0, 0.0, 1.0))[1]


def test_the_days_you_have_hiv_without_knowing_it():
    """A couple of two years, with tests on dates. Your partner brought HIV and is tested every 90 days; you never are, and are diagnosed after 1.5 years on average. Each encounter
    infects, and they come once a week, so you have it within a week: before any test finds your partner. With nobody notified, the days are those of that wait in its third year. With every notice sent and followed, none,
    and you have known of it since before today: you are not among those who are uninfected today."""
    spec = spec_of(2, COUPLE, False, window=WINDOW, lasting=True, start=[[0.0], [1.0]], interval=[None, 90.0], mean=[[(1.5, 0.0)], [(63 / 365, 0.0)]])
    options = sim.SimOptions(mode="path", replicates=4000)
    got = sim.simulate_rates(spec, options)
    week = np.mean([1.5 * (np.exp(-(2 - day / 365) / 1.5) - np.exp(-(3 - day / 365) / 1.5)) for day in np.linspace(0, 7, 50)])
    assert abs(got["share_infected"] - week) < 4 * got["share_infected_se"] and got["per_year"] == 0 and np.isnan(got["first_passage"])
    told = sim.simulate_rates(dict(spec, tell=chances_of(2, at_once=0)), options)
    assert told["share_infected"] == told["per_year"] == 0 and np.isnan(told["first_passage"])
    # the same from `waiting`, in days; HIV has no delays, so its last three are one run
    ways = sim.waiting([dict(spec, tell=chances_of(2, at_once=0, care=0.6))], options)
    assert ways["none"]["days"] == pytest.approx(365 * got["share_infected"], rel=1e-12) and ways["short"] == ways["full"] == ways["no_pause"]
    assert abs(ways["short"]["days_ratio"] - 0.4) < 4 * ways["short"]["days_ratio_se"]


def test_notices_of_hiv_go_by_the_partnerships_that_have_begun_by_seed_too():
    """Step 10. 1 brings HIV two years ago, infects 2 within a week, and is found by a test within 108 days; their notice can reach 2 only by 3. You join 2 half a year ago. If 3 was there before that test, 2 is found with 1
    and nothing reaches you; if 3 came with you, it does, always."""
    tell = chances_of(4, at_once=0, notified={(1, 3): 1}, onward={(3, 2): 1})
    for joins, reached in ((1.96, 0), (0.5, 1)):
        ages = {(1, 2): 2.0, (1, 3): 2.0 if joins > 1 else joins, (2, 3): joins, (0, 2): 0.5}
        spec = spec_of(4, list(ages), tell, window=WINDOW, lasting=True, age=ages, interval=[None, 90.0, None, None], mean=[[(1e9, 0.0)]] * 4, seeds=[(1, 0)])
        assert sim.simulate_rates(spec, sim.SimOptions(replicates=50))["reach"] == [(reached, reached)]


def busy_hiv(n, pairs, tell, **given):
    """A group with HIV with tests on dates in which everything goes on at once."""
    rng = np.random.default_rng(8)
    return spec_of(n, pairs, tell, **{**dict(window=WINDOW, lasting=True, T1={way: rng.uniform(0.02, 0.1, (1, 1)) for a, b in pairs for way in ((a, b), (b, a))}, interval=[None, 365.0, 90.0, 180.0][:n],
                                             mean=[[(x, 0.0)] for x in (1.2, 0.5 + WINDOW / 365, 45 / 365 + WINDOW / 365, 90 / 365 + WINDOW / 365)[:n]], inflow=[[0.2]] * n, prior=[[0.3]] * n,
                                             start=[[0.3]] * n), **given})


def test_what_has_to_hold_exactly_for_hiv():
    """With nobody going to be tested the runs are those with nobody notified, to the last digit, and delays, the pause and the process change nothing. In a couple in which only your partner has partners outside, your risk
    is the same whatever is notified, to the last digit, while the days you have it without knowing fall."""
    modes = (dict(replicates=60), dict(mode="path", replicates=300))
    for mode in modes:
        runs = lambda tell, **more: sim.simulate_rates(busy_hiv(3, LINE, tell), sim.SimOptions(**mode, **more))
        assert runs(chances_of(3, at_once=0, care=0)) == runs(False)
        some = chances_of(3, at_once=0, onward=0.5, care=0.7)
        assert runs(some) == runs(some, process="short") == runs(some, delays="highest", pause=False) and (mode is modes[0] or runs(some) != runs(False))
    couple = dict(inflow=[[0.0], [0.5]], start=[[0.0], [0.3]])
    for ages in ({(0, 1): 2.0}, {(0, 1): 0.0}):
        for mode in (dict(replicates=500), dict(mode="path", replicates=1500)):
            none, some, sure = (sim.simulate_rates(busy_hiv(2, COUPLE, tell, **couple, age=ages), sim.SimOptions(**mode)) for tell in (False, chances_of(2, at_once=0, care=0.5), chances_of(2, at_once=0)))
            if "mode" in mode:
                assert none["infections_of_you"] > 60 and none["share_infected"] > some["share_infected"] > sure["share_infected"]
            for name in ("reach", "per_year", "first_passage"):
                assert none.get(name) == some.get(name) == sure.get(name), name


# ------------------------------------------------------------------------------------------------------------------
# What is taken from a run, and what waiting does
# ------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def run():
    return ScenarioRun(Network(Dataset.load(), NetOptions(n_draws=4)))


def group_of(tell, name):
    """A made-up group: you, a main and a casual partner, one of whom sees others."""
    people = (Person("you", "annual", side="women", partners=0, partners_before=3), Person("m", "annual", side="men", partners=4, partners_before=3),
              Person("c", "unscreened", side="men", partners=1, partners_before=3))
    return Scenario(name, "", "het", people, (Partnership("you", "m", "established", "none", "years"), Partnership("you", "c", "ongoing", "none", "years")), tell=notification(tell))


def test_what_is_taken_from_a_run(run):
    """The numbers of notification are the dataset's, who notifies first; the rest is what it was with nobody notified. (HIV: the next test.)"""
    names = ("partner_notified_main", "partner_notified_casual", "partner_care_main", "partner_care_casual", "partner_treated_at_once")
    assert sim.notification_delays(run) == ((0, 2, 14), (1, 3, 7), (5, 7, 8)) == tuple(three_values(run, x) for x in ("days_to_notice", "days_notice_to_seen", "days_test_to_treatment"))
    lowest, draws = {x: three_values(run, x)[0] for x in names}, {x: float(run.network.model.draws.get(x)[2]) for x in names}
    quiet = group_of(False, "quiet")
    for name, tell, row, own in (("usual", "usual", draws, "usual"), ("poor", "poor", lowest, "highest"),
                                 ("stated", dict(setting="usual", told=0.3, onward=0.2, treated_at_once=0.1), draws, "usual")):
        sc = group_of(tell, name)
        for k in run._population("het").comps:
            if k == "hiv":
                continue
            got, without = sim.extract(run, sc, k, 2), sim.extract(run, quiet, k, 2)
            assert repr({**got, "scenario": "", "tell": ""}) == repr({**without, "scenario": "", "tell": ""}), k
            assert without["tell"] is False and sim.extract(run, group_of(True, "perfect"), k, 2)["tell"] is True
            if k not in CURABLE:
                assert got["tell"] is False
                continue
            notified = {kind: 0.3 if name == "stated" else row[f"partner_notified_{kind}"] for kind in ("main", "casual")}
            onward = {kind: 0.2 if name == "stated" else notified[kind] for kind in notified}
            care = {kind: row[f"partner_care_{kind}"] for kind in notified}
            table = lambda x: [[0.0, x["main"], x["casual"]], [x["main"], 0.0, 0.0], [x["casual"], 0.0, 0.0]]
            of = got["tell"]
            assert (of["notified"], of["onward"], of["care"]) == (table(notified), table(onward), table(care)) and of["own"] == own
            assert of["at_once"] == (0.1 if name == "stated" else row["partner_treated_at_once"])
            assert of["delays"] == dict(lowest=(0, 1, 5), usual=(2, 3, 7), highest=(14, 7, 8)) and of["finds"] == [[x[3] for x in sites] for sites in got["nat"]]


def test_nobody_in_a_group_has_hiv_without_having_said_so(run):
    """Nobody is counted as having HIV and knowing it on joining (the project owner's decision of 28 December 2026), whatever they do about PrEP, tests or saying so, and nor are you:
    someone who has not said that they have it does not know of it, or knows it to be negative. What a named person carries on joining is still the population's own figure for the
    people with their past who have it and do not know, in both calculations, and the people like them who know are not carried at all."""
    d = 2
    people = lambda routine="annual", **status: (Person("you", "annual", partners=0, partners_before=5), Person("a", routine, partners=2, partners_before=10, **status))
    joined = lambda which, name, together, **status: sim.extract(which, Scenario(name, "", "msm", people(**status), (Partnership("you", "a", "main", "none", together),), tell=False), "hiv", d)
    for which in (run, run.simple()):
        alike = Scenario("alike", "", "msm", (Person("you", "annual", partners=0), Person("a", "annual", partners=10)), (Partnership("you", "a", "main", "none", "years"),))
        brings = which._brings(alike, "hiv", alike.people[1])
        share, unknowing = (float(brings[x][0][d]) for x in ("prev", "prior"))
        got, new = joined(which, "joined", "years"), joined(which, "joins today", "new")
        assert got["aware"] == [0.0, 0.0] and got["aware"] == new["aware"]
        # what they carry unknowingly is the population's figure, and those of them who know are left out and not carried over to it
        assert got["start"][1][0] == pytest.approx(unknowing, rel=1e-12) and unknowing < share
        assert new["prior"][1] == got["start"][1] and new["start"][1] == [0.0]
        for status in (Status(tested_days_ago=30), Status(hiv="untreated")):
            assert joined(which, f"{status}", "new", status=status)["aware"] == [0.0, 0.0]
        for prep in ("none", "oral_typical"):
            routine = Prevention(testing_interval_days=91, prep=prep)
            assert joined(which, f"PrEP {prep}", "new", routine=routine)["aware"] == [0.0, 0.0]


def test_what_is_taken_from_a_run_for_hiv(run):
    """The dataset's window, each person's own interval, what each carried on joining, whether or not anyone is notified. None of it in a run in which nobody is ever diagnosed. The diagnosed person notifies every partner whatever the setting or the scenario says (16); the rest is the setting's, or 1 with `tell` true; and nobody is treated on the spot (17)."""
    g, d = lambda name: float(run.network.g(name, "hiv")[d]), 2
    never_found = sim.extract(run.variant(lasting="history_no_removal"), group_of(False, "quiet"), "hiv", d)
    assert "window" not in never_found and "aware" not in never_found and never_found["interval"] == [None] * 3 and never_found["start"] is None and never_found["mean"] == [[(np.inf, 0.0)]] * 3
    asked = sim.extract(run, group_of(False, "quiet"), "hiv", d)
    window, yearly, never = g("hiv_test_window_days"), 0.5 + g("hiv_test_window_days") / 365, g("hiv_years_to_diagnosis_unscreened")
    assert asked["window"] == window and asked["interval"] == [365.0, 365.0, None] and asked["tell"] is False
    assert [x for (x, _), in asked["mean"]] == pytest.approx([yearly, yearly, never], rel=1e-12) and asked["start"] == asked["prior"] and all(0 < x < 1 for x, in asked["start"])
    rest = lambda spec: repr({name: x for name, x in spec.items() if name not in ("scenario", "nat", "mean", "window", "aware", "interval", "start")})
    assert rest(asked) == rest(never_found)
    sure = [[0.0, 1.0, 1.0], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]
    for name, tell in (("perfect", True), ("usual", "usual"), ("poor", "poor"), ("told", dict(setting="usual", told=0.3)), ("one step", dict(setting="usual", onward=0))):
        sc = group_of(tell, name)
        got, other = sim.extract(run, sc, "hiv", d), sim.extract(run, sc, "chlamydia", d)["tell"]
        want = dict(onward=sure, care=sure) if tell is True else dict(onward=other["onward"], care=other["care"])
        assert got["tell"] == dict(want, notified=sure, at_once=0.0, finds=[[1.0]] * 3), name
        assert repr({**got, "scenario": "", "tell": ""}) == repr({**asked, "scenario": "", "tell": ""}), name
    assert sim.extract(run, group_of(dict(setting="usual", told=0.3), "again"), "hiv", d)["tell"]["onward"][1][0] == 0.3
    # someone whose HIV is known of has no tests and is never found; a partner who joins today brings what they carry today
    people = (Person("you", "annual", side="women", partners=0, partners_before=3), Person("m", Prevention(testing_interval_days=91), side="men", partners=0, partners_before=3, status=Status(hiv="suppressed")),
              Person("c", "annual", side="men", partners=1, partners_before=3))
    sc = Scenario("known", "", "het", people, (Partnership("you", "m", "established", "none", "years"), Partnership("you", "c", "ongoing", "none", "new")), tell=True)
    got = sim.extract(run, sc, "hiv", d)
    assert got["interval"] == [365.0, None, 365.0] and got["tell"]["finds"] == [[1.0], [0.0], [1.0]] and got["mean"][1][0][0] == np.inf
    assert got["start"][1] == [1.0] and got["start"][2] == [0.0] and got["start"][0] == got["prior"][0] and got["prior"][2][0] > 0
    assert len(sim.simulate_rates(got, sim.SimOptions(replicates=5))["reach"]) == 2
    pair = Scenario("types", "", "msm", (Person("you", "annual", partners=0), Person("m", "annual", cls="p2_4")), (Partnership("you", "m", "main", "none", "years"),), tell=True)
    with pytest.raises(ValueError, match="need the group's history"):
        sim.extract(run.variant(lasting="steady"), pair, "hiv", d)


def test_what_waiting_does_is_read_off_four_runs_that_differ_in_nothing_else():
    """Two infections, each followed by itself (4), and the figures are those of the runs themselves, summed over the infections. With nobody notified the
    four are one run."""
    some, opt = chances_of(3, 2, notified=0.8, onward=0.8, care=0.8, at_once=0.5, finds=0.8, delays=(14.0, 7.0, 8.0)), sim.SimOptions(replicates=300, seed=3)
    specs = [busy(3, LINE, some), busy(3, LINE, some, inflow=[[1.0, 0.1]] * 3)]
    same = sim.waiting([dict(spec, tell=chances_of(3, 2, notified=0)) for spec in specs], opt)
    assert list(same) == ["none", "short", "full", "no_pause"] and all(way == same["none"] for way in same.values())
    assert [same["full"][x] for x in ("days_ratio", "days_ratio_se", "infections_ratio", "infections_ratio_se")] == [1, 0, 1, 0]
    got, of = sim.waiting(specs, opt), {}
    for way, options in dict(none={}, short=dict(process="short"), full={}, no_pause=dict(pause=False)).items():
        runs = [sim.simulate_rates(dict(spec, tell=False) if way == "none" else spec, replace(opt, mode="path", **options)) for spec in specs]
        of[way] = dict(days=365 * sum(x["share_infected"] for x in runs), infections=sum(x["per_year"] for x in runs))
        assert got[way]["seen"] == sum(x["infections_of_you"] for x in runs)
        for name, x in of[way].items():
            assert got[way][name] == pytest.approx(x, rel=1e-12) and got[way][f"{name}_ratio"] == pytest.approx(x / of["none"][name], rel=1e-12)
    # three weeks late, and sex goes on: more days than with everything on one day, and still fewer than with nobody notified
    days, se = ({way: x[name] for way, x in got.items()} for name in ("days_ratio", "days_ratio_se"))
    assert days["short"] + 3 * se["short"] < days["no_pause"] < 1 - 3 * se["no_pause"] and days["none"] == 1 and se["none"] == 0
    # the error of one infection's days is the one the run itself gives
    one, run = sim.waiting(specs[:1], opt)["full"], sim.simulate_rates(specs[0], replace(opt, mode="path"))
    assert one["days_se"] == pytest.approx(365 * run["share_infected_se"], rel=1e-12) and one["infections_se"] == pytest.approx(run["per_year_se"], rel=1e-12)
    with pytest.raises(ValueError, match="followed from the day it began"):
        sim.waiting([busy(3, LINE, True)])


def test_what_the_simulation_refuses():
    for wrong in (dict(process="long"), dict(delays="late"), dict(pause="yes")):
        with pytest.raises(ValueError, match=next(iter(wrong))):
            sim.SimOptions(**wrong)
    with pytest.raises(ValueError, match="`tell` is str"):
        sim.simulate_rates(spec_of(2, COUPLE, "usual"))
    for wrong in (dict(tell=True), dict(lasting=False), dict(start=None)):
        with pytest.raises(ValueError, match="HIV with tests on dates needs"):
            sim.simulate_rates({**busy_hiv(2, COUPLE, False), **wrong}, sim.SimOptions(mode="path", replicates=10))
