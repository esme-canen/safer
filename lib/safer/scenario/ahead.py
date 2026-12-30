"""Several scenarios of a run evaluated at once, in separate processes.

A scenario's result depends on the network, the run's settings and the scenario, and on no other scenario, so `solve_ahead` can hand each to a
worker and put what comes back where `ScenarioRun.risk` and `.parts` look for it. The arrays are those the run would have come to itself. It is
worth it for groups of four people and for notification that can fail, which take minutes each at 4,000 draws; for the rest starting the
workers costs more than it saves.

Each worker reads the one population its scenarios need from a file, and keeps one at a time. The memory is what limits how many there can be:
a few hundred MB for the population, and 1 to 2 GB while it follows a line of four men."""

from __future__ import annotations

import multiprocessing as mp
import os
import pickle
import tempfile
from concurrent.futures import ProcessPoolExecutor

from ..network import Network, _save
from .run import ERA, SETTINGS, ScenarioRun

_held: dict = {}            # in a worker: the network it read last, by the path of its population


def _network(source, options, path) -> Network:
    if path not in _held:
        _held.clear()
        nw = Network(source, options)
        with open(path, "rb") as f:
            nw._adopt(pickle.load(f))
        _held[path] = nw
    return _held[path]


def _evaluate(source, options, path, settings, scenario) -> tuple:
    return ScenarioRun(_network(source, options, path), **settings)._result(scenario)


def _weight(run, sc) -> tuple:
    """what makes a scenario slow, most first: its people, then their body sites, then notices that can fail. Those of one population stand together, so that a
    worker seldom has to read another"""
    return -len(sc.people), sc.system != "msm", sc.system, isinstance(sc.tell, bool)


def solve_ahead(jobs, workers: int | None = None) -> None:
    """Evaluate `jobs`, a list of (run, scenario or its name), in `workers` processes (three unless said; SAFER_WORKERS where it is set). Every
    result is then in its run, as if `run.risk` had been called. With one worker it is done here, one after another. The runs may differ in their
    settings and must share one network."""
    todo = {}
    for run, scenario in jobs:
        sc = run._scenario(scenario)
        if sc not in run._results:
            todo[id(run), sc] = (run, sc)
    if not todo:
        return
    networks = {id(run.network): run.network for run, _ in todo.values()}
    if len(networks) > 1:
        raise ValueError("solve_ahead: the runs are on different networks")
    nw = next(iter(networks.values()))
    workers = min(len(todo), workers or int(os.environ.get("SAFER_WORKERS", 0)) or 3)
    order = sorted(todo.values(), key=lambda x: _weight(*x))
    if workers <= 1:
        for run, sc in order:
            run._result(sc)
        return
    with tempfile.TemporaryDirectory() as folder:
        paths = {system: _save(nw.solve(system, ERA), os.path.join(folder, f"{system}.pkl")) for system in {sc.system for _, sc in order}}
        with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as pool:
            found = [(run, sc, pool.submit(_evaluate, nw._source, nw.opt, paths[sc.system], {s: getattr(run, s) for s in SETTINGS}, sc)) for run, sc in order]
            for run, sc, future in found:
                run._results[sc] = future.result()
