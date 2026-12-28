"""Notification (`safer.scenario.notification`, and what `describe` reads of it): what one diagnosis brings about for everyone else, against an enumeration
of every message that can be sent; the chances behind it, against the dataset's rows; and the file's scenarios in which people notify, against the
section of docs/scenario_model.md that fixed them. Nothing here solves a population or evaluates a scenario."""
import copy
import itertools
import pathlib
import re
from dataclasses import replace

import numpy as np
import pytest
import yaml

from safer import Dataset, Network, NetOptions
from safer.scenario import Notices, Notification, Partnership, Person, Scenario, ScenarioRun, check, describe, load, load_inputs, notices_for, validate
from safer.scenario.describe import notification
from safer.scenario.notification import LEFT, TESTED, TREATED, patterns, three_values

D = 5
DOCUMENT = pathlib.Path(__file__).resolve().parents[1] / "docs" / "scenario_model.md"
GROUPS = {"pair": (2, [(0, 1)]), "line of three": (3, [(0, 1), (1, 2)]), "line of four": (4, [(0, 1), (1, 2), (2, 3)]),
          "triangle": (3, [(0, 1), (1, 2), (0, 2)]), "star": (4, [(0, 1), (0, 2), (0, 3)]), "ring of four": (4, [(0, 1), (0, 2), (1, 3), (2, 3)])}


@pytest.fixture(scope="module")
def ds():
    return Dataset.load()


@pytest.fixture(scope="module")
def run(ds):
    return ScenarioRun(Network(ds, NetOptions(n_draws=2000)))


def joined(n, pairs) -> np.ndarray:
    out = np.zeros((n, n), bool)
    for i, j in pairs:
        out[i, j] = out[j, i] = True
    return out


def made_up(n, pairs, seed=1, **fixed) -> Notices:
    """Chances that differ in every direction of every partnership and in every draw; `fixed` sets one of the four everywhere."""
    rng = np.random.default_rng(seed)
    both = joined(n, pairs)[..., None]
    chance = {name: both * (np.full((n, n, D), float(fixed[name])) if name in fixed else rng.random((n, n, D))) for name in ("notified", "onward", "care")}
    return Notices(**chance, at_once=np.full(D, float(fixed["at_once"])) if "at_once" in fixed else rng.random(D))


def by_messages(notices, diagnosed, in_force, d) -> dict:
    """The same in draw d with everything that is left to chance listed: whether each person would notify each partner, whether each
    would go to be seen, and whether each would be treated on the spot. Then the document's rules, with nothing left to chance."""
    n = len(notices.notified)
    messages = [(i, j) for i in range(n) for j in range(n) if in_force[i][j]]
    out = {}
    for sent in itertools.product((True, False), repeat=len(messages)):
        p, notifies = 1.0, {i: [] for i in range(n)}
        for (i, j), does in zip(messages, sent):
            chance = float((notices.notified if i == diagnosed else notices.onward)[i, j, d])
            p *= chance if does else 1 - chance
            if does:
                notifies[i].append(j)
        step, through, now = {diagnosed: 0}, {}, [diagnosed]          # when each person hears, and from whom at that step
        while now:
            hear = {}
            for i in now:
                for j in notifies[i]:
                    if j not in step:
                        hear.setdefault(j, []).append(i)
            for j, senders in hear.items():
                step[j], through[j] = step[now[0]] + 1, senders
            now = list(hear)
        heard = sorted(through)
        for what in itertools.product((LEFT, TREATED, TESTED), repeat=len(heard)):
            q, pattern = p, [LEFT] * n
            for j, x in zip(heard, what):
                goes = max(float(notices.care[i, j, d]) for i in through[j])
                at_once = float(notices.at_once[d]) if step[j] == 1 else 0.0
                q *= {LEFT: 1 - goes, TREATED: goes * at_once, TESTED: goes * (1 - at_once)}[x]
                pattern[j] = x
            out[tuple(pattern)] = out.get(tuple(pattern), 0.0) + q
    return out


@pytest.mark.parametrize("group", GROUPS)
def test_the_chances_of_every_pattern_are_those_of_every_message_listed(group):
    n, pairs = GROUPS[group]
    notices = made_up(n, pairs)
    for in_force in (joined(n, pairs), joined(n, pairs[1:]), joined(n, [])):              # everyone; the first partnership not begun; none
        for diagnosed in range(n):
            got = patterns(notices, diagnosed, in_force)
            np.testing.assert_allclose(sum(got.values()), np.ones(D), rtol=1e-13)
            assert all(p.shape == (D,) and (p >= 0).all() and pattern[diagnosed] == LEFT for pattern, p in got.items())
            for d in range(D):
                wanted = by_messages(notices, diagnosed, in_force, d)
                assert set(got) == {pattern for pattern, q in wanted.items() if q > 0}, (diagnosed, d)
                for pattern, p in got.items():
                    assert np.isclose(p[d], wanted[pattern], rtol=1e-12, atol=0), (diagnosed, d, pattern)


def test_where_two_notify_someone_at_one_step_the_likelier_visit_counts_and_a_later_message_changes_nothing():
    """Written out for a ring of four: 0 is diagnosed, 1 and 2 are partners of 0, and 3 is a partner of both."""
    notices = made_up(*GROUPS["ring of four"], seed=3)
    got = patterns(notices, 0, joined(*GROUPS["ring of four"]))
    a, b = notices.notified[0, 1], notices.notified[0, 2]
    from_1, from_2 = notices.onward[1, 3], notices.onward[2, 3]
    # through both at step 2; or through one, where the other, notified by 3 at step 3 alone, is one step too late to count for 3
    tested = (a * b * (from_1 * from_2 * np.maximum(notices.care[1, 3], notices.care[2, 3]) + from_1 * (1 - from_2) * notices.care[1, 3]
                       + (1 - from_1) * from_2 * notices.care[2, 3])
              + a * (1 - b) * from_1 * notices.care[1, 3] + (1 - a) * b * from_2 * notices.care[2, 3])
    np.testing.assert_allclose(sum(p for pattern, p in got.items() if pattern[3] == TESTED), tested, rtol=1e-12)
    assert not any(pattern[3] == TREATED for pattern in got)
    # 2 is treated on the spot only if 0 notified them: a notice that comes round through 1 and 3 brings a test
    treated = b * notices.care[0, 2] * notices.at_once
    np.testing.assert_allclose(sum(p for pattern, p in got.items() if pattern[2] == TREATED), treated, rtol=1e-12)


@pytest.mark.parametrize("group", GROUPS)
def test_the_limits_the_document_names(group):
    n, pairs = GROUPS[group]
    on = joined(n, pairs)
    for diagnosed in range(n):
        direct, others = on[diagnosed], [j for j in range(n) if j != diagnosed]
        # nobody is notified: nothing happens, whatever people would pass on
        got = patterns(made_up(n, pairs, notified=0), diagnosed, on)
        assert list(got) == [(LEFT,) * n] and (got[(LEFT,) * n] == 1).all()
        # nobody goes: the same
        got = patterns(made_up(n, pairs, care=0), diagnosed, on)
        assert list(got) == [(LEFT,) * n] and np.allclose(got[(LEFT,) * n], 1, rtol=1e-13)
        # every chance 1: direct partners are treated and everyone else is tested, which with a test that misses nothing treats everyone
        got = patterns(made_up(n, pairs, notified=1, onward=1, care=1, at_once=1), diagnosed, on)
        everyone = tuple(LEFT if j == diagnosed else TREATED if direct[j] else TESTED for j in range(n))
        assert list(got) == [everyone] and (got[everyone] == 1).all()
        # notices are not passed on: the direct partners alone, each by themselves
        notices = made_up(n, pairs, onward=0)
        got = patterns(notices, diagnosed, on)
        for j in others:
            seen = sum((p for pattern, p in got.items() if pattern[j] != LEFT), np.zeros(D))
            np.testing.assert_allclose(seen, notices.notified[diagnosed, j] * notices.care[diagnosed, j], rtol=1e-12)
        # nobody is treated without a result
        assert not any(TREATED in pattern for pattern in patterns(made_up(n, pairs, at_once=0), diagnosed, on))


def test_in_a_couple_passing_on_changes_nothing():
    n, pairs = GROUPS["pair"]
    notices = made_up(n, pairs)
    for diagnosed in (0, 1):
        one, two = (patterns(replace(notices, onward=x), diagnosed, joined(n, pairs)) for x in (notices.onward, 0 * notices.onward))
        assert set(one) == set(two) and all((one[x] == two[x]).all() for x in one)


# ------------------------------------------------------------------------------------------------------------------
# The chances, from the dataset
# ------------------------------------------------------------------------------------------------------------------

def group(tell, **of_the_first) -> Scenario:
    """You with a main partner a and a casual partner b, who has an ongoing partner c since today."""
    people = tuple(Person(name, "unscreened") for name in ("you", "a", "b", "c"))
    pairs = (Partnership("you", "a", **{"encounters": "main", **of_the_first}), Partnership("b", "you", "casual"), Partnership("b", "c", "ongoing", together="new"))
    return Scenario(f"made up {tell} {of_the_first}", "", "msm", people, pairs, tell=tell)


def test_the_chances_are_the_rows_for_each_kind_of_partner(ds, run):
    row = {name: ds.rows[ds.match(name)] for name in ("partner_notified_main", "partner_notified_casual", "partner_care_main", "partner_care_casual", "partner_treated_at_once")}
    drawn = lambda name: run.network.model.draws.get(name)
    lowest = lambda name: np.full(run.network.D, float(row[name]["low"]))
    for got, value in ((notices_for(run, group(notification("usual"))), drawn), (notices_for(run, group(notification("poor"))), lowest)):
        for i, j in itertools.product(range(4), repeat=2):
            kind = {(0, 1): "main", (0, 2): "casual", (2, 3): "casual"}.get((min(i, j), max(i, j)))
            notified, care = (value(f"partner_{x}_{kind}") if kind else np.zeros(run.network.D) for x in ("notified", "care"))
            assert np.array_equal(got.notified[i, j], notified) and np.array_equal(got.onward[i, j], notified) and np.array_equal(got.care[i, j], care), (i, j)
        assert np.array_equal(got.at_once, value("partner_treated_at_once"))
    assert np.ptp(drawn("partner_notified_main")) > 0.1                                      # so that the two differ
    assert three_values(run, "days_notice_to_seen") == (1, 3, 7)


def test_what_a_scenario_states_replaces_the_settings_chance(run):
    usual = notices_for(run, group(notification("usual")))
    on = usual.notified[..., 0] > 0
    onward = notices_for(run, group(Notification("usual", onward=0.45)))
    assert (onward.onward[on] == 0.45).all() and (onward.onward[~on] == 0).all() and np.array_equal(onward.notified, usual.notified)
    assert not notices_for(run, group(Notification("usual", onward=0))).onward.any()
    more = notices_for(run, group(Notification("usual", told=0.3)))
    assert (more.notified[on] == 0.3).all() and np.array_equal(more.onward, more.notified) and np.array_equal(more.care, usual.care)
    never = notices_for(run, group(Notification("poor", treated_at_once=1)))
    assert (never.at_once == 1).all() and np.array_equal(never.notified, notices_for(run, group(notification("poor"))).notified)
    # what kind of partner someone is can be stated, against the word for how often they meet or beside a number
    assert np.array_equal(notices_for(run, group(notification("usual"), partner="casual")).notified[0, 1], usual.notified[0, 2])
    assert np.array_equal(notices_for(run, group(notification("usual"), encounters=30, partner="main")).care[0, 1], usual.care[0, 1])
    for tell in (False, True):
        assert notices_for(run, group(tell)) is None


# ------------------------------------------------------------------------------------------------------------------
# The description, and the file
# ------------------------------------------------------------------------------------------------------------------

def test_a_notification_is_never_taken_for_true_or_false():
    """What knows only `tell: false` and `tell: true` stops at it, and does not evaluate it as everyone being treated."""
    with pytest.raises(TypeError, match="knows only `tell: false` and `tell: true`"):
        bool(notification("usual"))
    assert notification(False) is False and notification(True) is True and notification(None) is None
    assert notification("poor") == Notification("poor") and notification({"setting": "usual", "onward": 0.45}) == Notification("usual", onward=0.45)
    assert len({group(notification("usual")), group(notification("usual")), group(notification("poor")), group(True), group(False)}) == 4


def test_a_wrong_notification_is_refused_with_what_is_wrong(ds):
    for sc in (group(True, encounters=30), group(notification("usual")), group(notification("poor"), encounters=30, partner="casual"), group(Notification("usual", 0, 1, 0.5))):
        assert check(ds, sc) == []
    for sc, message in ((group("usually"), "tell 'usually' is not false, true"),
                        (group(Notification("perfect")), "tell: setting 'perfect' is not one of ['poor', 'usual']"),
                        (group(Notification(True)), "tell: setting True is not one of"),
                        (group(Notification("usual", told=1.2)), "tell: told 1.2 is not a chance between 0 and 1"),
                        (group(Notification("usual", onward=-0.1)), "tell: onward -0.1 is not a chance"),
                        (group(Notification("usual", treated_at_once="never")), "tell: treated_at_once 'never' is not a chance"),
                        (group(Notification("usual", told=float("nan"))), "tell: told nan is not a chance"),
                        (group(Notification("usual", told=True)), "tell: told True is not a chance"),
                        (group(Notification("usual"), encounters=30), "partnership you-a: encounters is a number, so it has to state `partner`, main or casual"),
                        (group(False, partner="steady"), "partnership you-a: partner 'steady' is not main or casual")):
        errors = check(ds, sc)
        assert len(errors) == 1 and message in errors[0], (message, errors)
    for stated, message in (({"onward": 0.45}, "does not state setting"), ({"setting": "usual", "care": 1}, "unknown key 'care'")):
        with pytest.raises(ValueError, match=message):
            notification(stated)


def test_the_file_takes_a_setting_or_one_with_something_changed(ds, tmp_path):
    raw = yaml.safe_load((ds.root / "data" / "scenarios.yaml").read_text())

    def edited(edit, **partnership):
        x = copy.deepcopy(raw)
        x["scenarios"]["couple_theirs_known_2"]["group"]["tell"] = edit
        x["scenarios"]["couple_theirs_known_2"]["partnerships"][0].update(partnership)
        return x

    (tmp_path / "x.yaml").write_text(yaml.safe_dump(edited({"setting": "usual", "onward": 0.45}, encounters=50, partner="main"), sort_keys=False))
    got = load(ds, tmp_path / "x.yaml")["couple_theirs_known_2@het_men"]
    assert got.tell == Notification("usual", onward=0.45) and describe.partner_kind(got.partnerships[0]) == "main"
    for x, message in ((edited({"setting": "usual", "delay": 3}), "scenario couple_theirs_known_2: group: tell: unknown key 'delay'"),
                       (edited({"told": 0.5}), "scenario couple_theirs_known_2: group: tell: does not state setting"),
                       (edited("sometimes"), "scenario couple_theirs_known_2@msm: tell 'sometimes' is not"),
                       (edited(["usual"]), "scenario couple_theirs_known_2@msm: the scenario is not hashable"),
                       (edited("poor", encounters=50), "scenario couple_theirs_known_2@wsw: partnership you-partner: encounters is a number")):
        assert any(message in error for error in validate(ds, x)), (message, validate(ds, x)[:3])


def test_the_scenarios_in_which_people_notify_are_the_documents(ds):
    """The three new groups are the document's block, word for word, and a version with notification is its group with four changes and nothing
    else: the name, `tell`, the end of the label and the reference. 17 new scenarios, 59 in all, 220 with their places."""
    section = DOCUMENT.read_text().split("\n## Partners notifying each other: fixed before the numbers\n")[1].split("\n## ")[0]
    block, = re.findall(r"```yaml\n(scenarios:\n.*?)```", section, re.S)
    fixed = yaml.safe_load(block)["scenarios"]
    raw = yaml.safe_load((ds.root / "data" / "scenarios.yaml").read_text())["scenarios"]
    assert all(raw[name] == spec for name, spec in fixed.items()) and len(fixed) == 3

    ends = [x.replace("\n", " ") for x in re.findall(r'"(; [^"]*)"', section)]
    settings = dict(zip(("poor", "usual", True), ends, strict=True))
    versions = []
    for name in ("group_two_open_tests", *fixed, "couple_theirs_known_2"):
        assert raw[name]["group"]["tell"] is False
        for setting, end in settings.items():
            if (name, setting) == ("group_two_open_tests", True):                       # there before, with its own label and reference
                continue
            wanted = copy.deepcopy(raw[name])
            wanted["group"]["tell"], wanted["reference"] = setting, name
            if isinstance(wanted["label"], str):
                wanted["label"] += end
            else:
                wanted["label"]["by_place"] = {place: text + end for place, text in wanted["label"]["by_place"].items()}
            versions.append(name + ("_notify" if setting is True else f"_notify_{setting}"))
            assert raw[versions[-1]] == wanted, versions[-1]
    new = [*fixed, *versions]
    assert len(new) == 17 and sorted(list(raw)[-17:]) == sorted(new) and len(raw) == 59
    scenarios = load(ds)
    assert len(scenarios) == 220
    for name in versions:
        for place in raw[name]["places"]:
            sc, without = scenarios[f"{name}@{place}"], scenarios[f"{name.split('_notify')[0]}@{place}"]
            assert replace(sc, name=without.name, label=without.label, tell=False, reference=without.reference) == without
            assert all(describe.partner_kind(ps) == ("main" if name.startswith("couple") else "casual") for ps in sc.partnerships)


def test_the_two_inputs_about_notification_are_at_the_lowest_and_the_highest_value(ds):
    """The document judges both from `group_two_open_tests_notify_usual`, on days infected, at the ends of its table. Everyone there is a casual partner, so the first
    takes the row for those. Nothing but `tell` changes."""
    inputs, scenarios = {x.name: x for x in load_inputs(ds)}, load(ds)
    for name, field, row in (("chance_of_notifying", "told", "partner_notified_casual"), ("treated_at_once", "treated_at_once", "partner_treated_at_once")):
        entry, low_high = inputs[name], [float(ds.rows[ds.match(row)][x]) for x in ("low", "high")]
        assert entry.measure == "days_infected_ex_trich" and len(entry.bases) == 4 and len(entry.levels) == 2
        for level, value in zip(entry.levels, low_high):
            assert dict(level.scenarios).keys() == dict(entry.bases).keys() and not level.options
            for place, sc in level.scenarios:
                base = scenarios[f"group_two_open_tests_notify_usual@{place}"]
                assert dict(entry.bases)[place] == base and replace(sc, name=base.name, tell=base.tell) == base
                assert sc.tell == Notification("usual", **{field: value}), (name, level.name)
                assert {describe.partner_kind(ps) for ps in sc.partnerships} == {"casual"}


def test_each_variation_changes_one_thing_about_usual_notification(ds, run):
    """Those of the document's sentence, in its order, for any scenario with `tell: usual`; and nothing else can be varied so."""
    for name in ("group_two_open_tests_notify_usual@msm", "couple_theirs_known_2_notify_usual@het_women"):
        sc = load(ds)[name]
        found, usual = describe.variations(sc), notices_for(run, sc)
        assert [settings for _, settings in found.values()] == [{}, {}, {}, {"treats": "person"}, {}] and len({x.name for x, _ in found.values()}) == 5
        for (what, (changed, _)), field, value in zip(found.items(), ("onward", "onward", "at_once", None, None), (0.45, 0, 0, None, None)):
            assert check(ds, changed) == [] and changed.name.endswith(name[name.index("@"):])
            assert replace(changed, name=sc.name, tell=sc.tell, partnerships=sc.partnerships) == sc, what
            got = notices_for(run, changed)
            for x in ("notified", "onward", "care", "at_once"):
                here, before = getattr(got, x), getattr(usual, x)
                if x == field:
                    assert set(np.unique(here[before > 0] if value else here)) == {value}, (what, x)
                elif what != "casual_as_main" or x == "at_once":
                    assert np.array_equal(here, before), (what, x)
        main = notices_for(run, found["casual_as_main"][0])
        for x, row in (("notified", "partner_notified_main"), ("onward", "partner_notified_main"), ("care", "partner_care_main")):
            assert np.array_equal(getattr(main, x)[0, 1], run.network.model.draws.get(row)), x
    for tell in (False, True, Notification("poor"), Notification("usual", onward=0)):
        with pytest.raises(ValueError, match="the variations are of tell: usual"):
            describe.variations(group(tell))
