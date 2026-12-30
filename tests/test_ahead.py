"""`solve_ahead`: scenarios evaluated in separate processes are the ones the run would have come to itself, to the last bit."""

import numpy as np
import pytest

from safer import Dataset, Network, NetOptions
from safer.scenario import ScenarioRun, load, solve_ahead

NAMES = ("group_two_open_tests_notify_usual@msm", "group_two_open_tests_notify_usual@het_women", "couple_theirs_known_2@wsw", "status_hsv2@het_men")


def same(a, b):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(map(same, a, b))
    if isinstance(a, np.ndarray):
        return np.array_equal(a, b, equal_nan=a.dtype.kind == "f")
    return a == b


@pytest.fixture(scope="module")
def nw():
    return Network(Dataset.load(), NetOptions(n_draws=40))


def test_the_results_are_the_runs_own(nw):
    scenarios = load(nw.ds)
    alone, ahead = ScenarioRun(nw, scenarios), ScenarioRun(nw, scenarios)
    settings = dict(treats="person", calculation="simple")
    alone_too, ahead_too = alone.variant(**settings), ahead.variant(**settings)
    solve_ahead([(ahead, name) for name in NAMES] + [(ahead_too, NAMES[1]), (ahead, NAMES[0])], workers=2)
    assert len(ahead._results) == len(NAMES) and len(ahead_too._results) == 1            # asked for twice, evaluated once
    for mine, theirs, names in ((alone, ahead, NAMES), (alone_too, ahead_too, NAMES[1:2])):
        for name in names:
            found = theirs._results[scenarios[name]]
            assert same(mine.risk(name), found[0]) and same(mine.parts(name), found[1]), name
            assert theirs.risk(name) is found[0]
    assert not same(ahead.risk(NAMES[1]), ahead_too.risk(NAMES[1]))                      # the settings went along


def test_one_worker_and_nothing_to_do(nw):
    run = ScenarioRun(nw, load(nw.ds))
    solve_ahead([(run, NAMES[3])], workers=1)
    kept = run._results[run.scenarios[NAMES[3]]]
    solve_ahead([(run, NAMES[3])])
    assert run._results[run.scenarios[NAMES[3]]] is kept


def test_runs_on_two_networks_are_refused(nw):
    other = Network(nw.ds, NetOptions(n_draws=40))
    scenarios = load(nw.ds)
    with pytest.raises(ValueError, match="different networks"):
        solve_ahead([(ScenarioRun(nw, scenarios), NAMES[3]), (ScenarioRun(other, scenarios), NAMES[3])])
