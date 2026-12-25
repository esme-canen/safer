"""One person's annual risk by strategy, read off the solved network populations.

`PersonRun` has the interface of `model.Run` (`cell`, `metrics`, `summary`, `pathogen_summary`), so the
strategy notebook's tables, `analysis.paired`, `analysis.decompose` and the plots work on either. The two
share inputs and draws and differ in the calculation:

- `Run`, the simple calculation: every new partner is a draw from a pool with survey prevalence, risk
  compounds over the partner count, and nothing is fitted to anything.
- `PersonRun`, the network calculation: partners have the prevalence of the people someone with that many
  partners meets, exposure rises more slowly than the partner count, a partnership has the encounters that
  partner count implies, MSM also have the ongoing casual partners usual for their partner count, and the level is
  calibrated to the survey prevalence (`network.Equilibrium.person`).

`PersonRun.simple()` gives the first for the same cells and draws, so every comparison can be shown both ways.

`PersonRun.precompute` works the person's rates out in separate processes, and keeps them on disk when
SAFER_SOLVE_CACHE names a directory, so that programs which need the same ones compute them once. The arrays
are the ones `rates` would give, and the dataset rows the calculation consults are recorded as consulted at
the moment `rates` is first asked for them, in the same order (the sensitivity tables list those rows).
"""

from __future__ import annotations

import copy
import hashlib
import multiprocessing as mp
import os
import pickle
import shutil
import tempfile
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from .model import METRICS, Cell, Run, outcomes
from .network import Network, _save

KNOWN_AND_IN_POOL = ("hsv2", "hbv")     # infections a partner may know about and still be in the pool when nobody asks


class PersonRun(Run):
    """The person is dating (v0.36): they have new partners and no settled relationship.

    `network`: a `Network`; its systems are solved when a cell first needs them. `ongoing`: what an MSM
    person has besides new (one-time) partners: "casual" (the ongoing casual partners usual for their
    partner count), "population" (main partners as well, the default before v0.36), 0 for none, or a number. `drop`: act groups left out of the person's own partnerships, for
    what-if runs (a group name from strategies.yaml such as "oral", or "main"); the population keeps them.
    `calibrated=False` leaves the calibration multipliers out of the person's risk (the populations stay as
    solved), and `always_ask=True` gives every strategy the sexual-health conversation; both are for
    showing what each contributes. Runs that share a `network` share its solved populations."""

    def __init__(self, network: Network, cells: list[Cell] | None = None, ongoing="casual", drop: tuple = (),
                 calibrated: bool = True, always_ask: bool = False):
        own = [s for s in network.model.cfg["strategies"] if not s.startswith("net_")]      # not the network's internal ones
        super().__init__(network.model, dict.fromkeys(network.model.cells(strategies=own) if cells is None else cells))
        self.network, self.ongoing, self.drop = network, ongoing, tuple(drop)
        self.calibrated, self.always_ask = calibrated, always_ask
        self._exposure: dict = {}
        self._ready: dict = {}          # worked out by `precompute`, not yet asked for: (cell, partners) -> result or its file
        self.place = {sd["partner_pool"]: (system, side) for system, cfg in network.net["systems"].items()
                      for side, sd in cfg["sides"].items()}

    def simple(self, cells: list[Cell] | None = None) -> Run:
        """The simple calculation for the same cells (or some of them), on the same draws."""
        return self.model.run(cells=list(self.results) if cells is None else cells)

    def equilibrium(self, cell: Cell):
        """(the solved population the cell's partners come from, the side of it the person is on)."""
        system, side = self.place[cell.pool]
        eq = self.network.solve(system, cell.era)
        if not self.calibrated:
            eq = copy.copy(eq)
            eq.kap = {k: {s: np.ones_like(v) for s, v in by_side.items()} for k, by_side in eq.kap.items()}
        return eq, side

    def add_strategies(self, extra: dict[str, dict]) -> None:
        """Make what-if strategies available to this run and its model (entries as in
        `Dataset.with_strategies`). They are for one person: the solved populations do not use them. They
        get no native era, so they never appear among the decade ideals."""
        cfg = self.model.ds.with_strategies(extra).config["strategies"]
        known = self.model.cfg["strategies"]           # shared by every run on this network, so another may have added some
        new = [s for s in cfg if s not in known or s in extra]
        known.update({s: {**cfg[s], "native_era": None} for s in new if s not in known})
        for c in self.model.cells(strategies=new):
            if self.model.native(c.strategy, c.era, c.pool):
                self.results[c] = None
                self._index[(c.profile, c.era, c.strategy, c.pool)] = c
                self._index.setdefault((c.profile, c.era, c.strategy, None), c)

    def _profile(self, name: str) -> str:
        """The person's act profile, less the act groups in `drop` (registered under its own name)."""
        profiles = self.model.cfg["act_profiles"]
        if not self.drop:
            return name
        new = f"{name} without {'+'.join(self.drop)}"
        if new not in profiles:
            prof = copy.deepcopy(profiles[name])
            for group in self.drop:
                if group == "main":
                    main = prof["main"] if isinstance(prof["main"], dict) else {prof["main"]: 1.0}
                    prof["main"] = dict.fromkeys(main, 0.0)
                else:
                    prof["groups"].pop(group, None)
            profiles[new] = prof
        return new

    def rates(self, cell: Cell, partners: float) -> tuple[np.ndarray, np.ndarray, list]:
        """(new infections a year in someone susceptible, (K, D); share protected by vaccination, (K, D);
        per pathogen, the share of infections at each exposure site) for `partners` new partners a year."""
        key = (cell, float(partners))
        if key in self._ready:
            # worked out in another process: from here on everything is as if it had been worked out now
            lam, immune, shares, rows = _load(self._ready.pop(key))
            self._profile(cell.profile)
            for i in rows:
                self.model.draws.row(i)
            self._exposure[key] = lam, immune, shares
        if key not in self._exposure:
            eq, side = self.equilibrium(cell)
            m, D = self.model, self.network.D
            asks, profile = self.always_ask or m.discloses(cell.strategy), self._profile(cell.profile)
            lam, immune, shares = [], [], []
            for k in self.pathogens:
                if k not in eq.pathogens:                      # not transmitted by this system's acts
                    lam.append(np.zeros(D)); immune.append(np.zeros(D)); shares.append({})
                    continue
                p = eq.person(k, side, partners, cell.strategy, profile=profile, conversation=asks or k not in KNOWN_AND_IN_POOL,
                              ongoing=self.ongoing if eq.st.ongoing is not None else 0.0)
                lam.append(p["lam_any"]); immune.append(p["immune"])
                by_site = {self.network._site(eq.system, side, x): p["lam"][i] for i, x in enumerate(p["sites"])}
                shares.append(m.site_shares(by_site) if p["sites"] != ["any"] else {})
            for old in [q for q in eq._L if q[0] == "strategy"]:     # large, and no other cell uses them
                del eq._L[old]
            self._exposure[key] = np.stack(lam), np.stack(immune), shares
        return self._exposure[key]

    def _rates_key(self, cell: Cell, partners: float) -> str:
        """Names a result by everything it depends on: the solved population (and so the dataset, the options,
        the code and the libraries), the cell, the partner count, this run's settings, and the strategy and act
        profile as configured, which a what-if run may have added."""
        system, _ = self.place[cell.pool]
        cfg = self.model.cfg
        parts = (self.network._solve_key(system, cell.era, None), tuple(cell), float(partners), self.ongoing, self.drop,
                 self.calibrated, self.always_ask, cfg["strategies"][cell.strategy], cfg["act_profiles"][cell.profile])
        return hashlib.sha256(pickle.dumps(parts, protocol=4)).hexdigest()[:32]

    def precompute(self, keys, workers: int | None = None) -> None:
        """Work out `rates` for many (cell, partners) pairs in separate processes, ahead of being asked.

        Each is computed by the same code on the same inputs as `rates(cell, partners)`, by a model that has done
        nothing else, so the arrays are identical and the rows it consults are all noted; `rates` then takes the
        result in when it is first asked for it. SAFER_WORKERS sets the number of processes (1: nothing is done
        here and `rates` computes as usual); the default is half the machine's cores. If SAFER_SOLVE_CACHE names
        a directory the results are kept there, so another program, or a later run, reads them."""
        keys = list(dict.fromkeys((c, float(n)) for c, n in keys))
        keys = [k for k in keys if k not in self._exposure and k not in self._ready]
        nw, cache = self.network, os.environ.get("SAFER_SOLVE_CACHE")
        # the solved population each cell is in, as a file the workers read: the directory's own, if it is there
        kept, groups = {}, {}
        for key in keys:
            g = (self.place[key[0].pool][0], key[0].era)
            if g not in kept:
                f = os.path.join(cache, nw._solve_key(*g, None) + ".pkl") if cache else None
                kept[g] = f if f and os.path.exists(f) else None
            # a result is kept only beside the population it was read off as that was when solved: one this program has
            # since used may let the calculation skip rows, and the note of rows consulted would then be short for others
            path = os.path.join(cache, f"person-{self._rates_key(*key)}.pkl") if kept[g] else None
            if path and os.path.exists(path):
                self._ready[key] = path
            else:
                groups.setdefault(g, []).append((key, path))
        todo = sum(len(part) for part in groups.values())
        workers = min(todo, workers or int(os.environ.get("SAFER_WORKERS", 0)) or max(1, (os.cpu_count() or 2) // 2))
        if workers <= 1 or todo < 4:
            return
        extra = {s: v for s, v in self.model.cfg["strategies"].items() if s not in nw._strategies}     # what-if strategies (`add_strategies`)
        settings = dict(ongoing=self.ongoing, drop=self.drop, calibrated=self.calibrated, always_ask=self.always_ask)
        tmp = None
        try:
            files = {}
            for g in groups:
                files[g] = kept[g]
                if files[g] is None:
                    tmp = tmp or tempfile.mkdtemp(prefix="safer-person-")
                    files[g] = _save(nw.solve(*g), os.path.join(tmp, f"{g[0]}-{g[1]}.pkl"))
            # a few cells of one population to a job
            jobs = [(files[g], part[i:i + 6]) for g, part in groups.items() for i in range(0, len(part), 6)]
            with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn")) as ex:
                futures = [(part, ex.submit(_rates_job, nw._source, nw.opt, f, settings, extra, part)) for f, part in jobs]
                for part, future in futures:
                    for (key, _), out in zip(part, future.result()):
                        self._ready[key] = out
        finally:
            if tmp:
                shutil.rmtree(tmp, ignore_errors=True)

    def summary(self, partners=None, metrics=METRICS, quantiles=(0.05, 0.5, 0.95), native_only=False):
        ns = self.model.cfg["scenarios"]["new_partners_per_year"] if partners is None else partners
        self.precompute([(c, n) for c in self.results if not native_only or self.model.native(c.strategy, c.era, c.pool)
                         for n in np.atleast_1d(ns)])
        return super().summary(partners, metrics, quantiles, native_only)

    def pathogen_summary(self, partners=5, stat="mean", native_only=False):
        self.precompute([(c, partners) for c in self.results if not native_only or self.model.native(c.strategy, c.era, c.pool)])
        return super().pathogen_summary(partners, stat, native_only)

    def _metrics(self, cell: Cell, partners: float, qaly_era: str | None) -> dict[str, np.ndarray]:
        lam, immune, shares = self.rates(cell, partners)
        m, ks = self.model, self.pathogens
        host = m.cfg["act_profiles"][cell.profile]["host"]
        interval, asked = m.cfg["strategies"][cell.strategy]["testing_interval_days"], m.asked_interval(cell.strategy)
        qaly_pi = m.qaly_per_infection(qaly_era or cell.era, host)
        days = np.stack([m.untreated_days(k, cell.era, host, interval, s, cell.pool, asked) for k, s in zip(ks, shares)])
        unscreened = np.stack([m.untreated_days(k, cell.era, host, None, s, cell.pool) for k, s in zip(ks, shares)])
        # all-or-nothing vaccines, as in the simple calculation
        return outcomes(ks, -np.expm1(-lam) * (1 - immune), lam * (1 - immune), qaly_pi, days, unscreened)


def _load(result):
    """A precomputed result: itself, or the file it was written to."""
    if isinstance(result, str):
        with open(result, "rb") as f:
            return pickle.load(f)
    return result


def _rates_job(ds, opt, eq_file: str, settings: dict, extra: dict, part: list) -> list:
    """`PersonRun.rates` for a few cells of one solved population, in a worker process. Each cell gets a network,
    a model and a copy of the population that have done nothing else, so that every dataset row its calculation
    consults is noted (a model that had already worked something out would not consult those rows again).
    Returns, per cell, (rates, immune share, site shares, rows consulted), or the file it was written to."""
    with open(eq_file, "rb") as f:
        raw = f.read()
    out = []
    for (cell, partners), path in part:
        nw = Network(ds, opt)
        nw._adopt(pickle.loads(raw))
        nw.model.cfg["strategies"].update(copy.deepcopy(extra))
        run = PersonRun(nw, cells=[], **settings)
        nw.model.draws.used = {}
        result = (*run.rates(cell, partners), list(nw.model.draws.used))
        if path:
            tmp = f"{path}.{os.getpid()}.tmp"       # written whole, then renamed: a reader never sees part of a file
            with open(tmp, "wb") as f:
                pickle.dump(result, f, protocol=pickle.HIGHEST_PROTOCOL)
            os.replace(tmp, path)
        out.append(path or result)
    return out
