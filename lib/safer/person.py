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
"""

from __future__ import annotations

import copy

import numpy as np

from .model import Cell, Run, outcomes
from .network import Network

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

    def _metrics(self, cell: Cell, partners: float, qaly_era: str | None) -> dict[str, np.ndarray]:
        lam, immune, shares = self.rates(cell, partners)
        m, ks = self.model, self.pathogens
        host = m.cfg["act_profiles"][cell.profile]["host"]
        interval = m.cfg["strategies"][cell.strategy]["testing_interval_days"]
        qaly_pi = m.qaly_per_infection(qaly_era or cell.era, host)
        days = np.stack([m.untreated_days(k, cell.era, host, interval, s, cell.pool) for k, s in zip(ks, shares)])
        unscreened = np.stack([m.untreated_days(k, cell.era, host, None, s, cell.pool) for k, s in zip(ks, shares)])
        # all-or-nothing vaccines, as in the simple calculation
        return outcomes(ks, -np.expm1(-lam) * (1 - immune), lam * (1 - immune), qaly_pi, days, unscreened)
