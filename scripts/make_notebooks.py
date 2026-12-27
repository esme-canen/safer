"""Regenerate all six notebooks.

    .venv/bin/python scripts/make_notebooks.py --execute     # all six, executed one after the other
    .venv/bin/python scripts/make_notebooks.py --quick       # all six quick runs (*.quick.ipynb), one after the other
    .venv/bin/python scripts/make_notebooks.py --text-only   # copy markdown into the executed notebooks, all at once

Each model has a main notebook and an appendix: prevention_strategy.ipynb and
prevention_strategy_appendix.ipynb, network.ipynb and network_appendix.ipynb, scenarios.ipynb and
scenarios_appendix.ipynb. Any flag is passed to the six generators, which run as separate processes.
The notebooks are independent, so the order changes no output. Those that execute run one at a time,
because several together need more memory than this machine's 16 GB. Each one's log is printed when it
finishes.

All six notebooks start from the same solved populations (the network model's, one per system and
decade), and the two strategy notebooks from the same person-level results, so those are worked out
here first, once, in parallel processes, and the notebooks read them from a directory
(`solve_many(..., shared=True)` in lib/safer/network.py, `PersonRun.precompute` in lib/safer/person.py).
Each file in it is named by the dataset's contents, the options, the library's code and the numerical
libraries' versions, so a notebook can only read what it would have computed.

The directory is kept between runs: .cache/solves/<version>/ (gitignored; about 2.5 GB after a full run;
`solve_cache` in nbgen.py keeps the last two versions of the dataset and code and removes older ones). A
run that changes neither the dataset nor lib/safer/ starts from it. Delete it at will. SAFER_SOLVE_CACHE
names another directory, or `off` to keep nothing (a temporary directory is then used for this run).
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from nbgen import solve_cache  # noqa: E402

T0 = time.time()
GENERATORS = ["make_strategy_notebook.py", "make_strategy_appendix.py", "make_network_notebook.py", "make_network_appendix.py",
              "make_scenario_notebook.py", "make_scenario_appendix.py"]


def solve_shared(quick: bool) -> None:
    """Solve the populations the notebooks' first cells ask for, into SAFER_SOLVE_CACHE, then the person-level
    results both strategy notebooks start from (the decade ideals at 2, 5 and 15 partners). The draw count
    and options must be the notebooks' own (their SETUP and RUN cells); if they are not, nothing is
    wrong, the notebooks just work them out for themselves."""
    sys.path.insert(0, str(HERE.parent / "lib"))
    from safer import Dataset, PersonRun
    from safer.network import Network, NetOptions, solve_many
    nw = Network(Dataset.load(), NetOptions(n_draws=300 if quick else 4000))
    jobs = [(nw, system, era) for system in nw.net["systems"] for era in nw.net["eras"]] + nw.cohort_populations()
    solve_many(jobs, shared=True)
    print(f"populations ready after {time.time() - T0:.0f} s", flush=True)
    run = PersonRun(nw)
    run.precompute([(c, n) for c in run.results if run.model.native(c.strategy, c.era, c.pool) for n in (2, 5, 15)],
                   workers=max(2, (os.cpu_count() or 4) - 2))        # nothing else is running yet


def main() -> int:
    args = sys.argv[1:]
    if any(a in ("-h", "--help") for a in args):
        print(__doc__)
        return 0
    t0 = time.time()
    made = None
    executes = "--execute" in args or "--quick" in args
    if executes:
        kept = solve_cache()
        if not kept:
            kept = made = tempfile.mkdtemp(prefix="safer-solves-")
        os.environ["SAFER_SOLVE_CACHE"] = kept
        solve_shared("--quick" in args)
        print(f"shared populations and person-level results ready after {time.time() - t0:.0f} s", flush=True)
    failed = []
    try:
        # executing notebooks go one at a time, to keep within the machine's memory; the rest take seconds and go together
        for group in [[g] for g in GENERATORS] if executes else [GENERATORS]:
            procs = {g: subprocess.Popen([sys.executable, str(HERE / g), *args], cwd=HERE.parent,
                                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                     for g in group}
            for g, p in procs.items():
                out, _ = p.communicate()
                print(f"===== {g} (exit {p.returncode}, {time.time() - t0:.0f} s since start) =====")
                print(out.rstrip(), flush=True)
                if p.returncode:
                    failed.append(g)
    finally:
        if made:
            shutil.rmtree(made, ignore_errors=True)
    if failed:
        print(f"failed: {', '.join(failed)}", file=sys.stderr)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
