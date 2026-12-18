"""Regenerate all four notebooks at the same time.

    .venv/bin/python scripts/make_notebooks.py --execute     # all four, executed in parallel
    .venv/bin/python scripts/make_notebooks.py --quick       # all four quick runs (*.quick.ipynb)
    .venv/bin/python scripts/make_notebooks.py --text-only   # copy markdown into the executed notebooks

Each model has a main notebook and an appendix: prevention_strategy.ipynb and
prevention_strategy_appendix.ipynb, network.ipynb and network_appendix.ipynb. Any flag is passed
to the four generators, which run as separate processes. The notebooks are independent, so
running them together changes no output. Each one's log is printed when it finishes, so they
don't interleave.

All four notebooks start from the same solved populations (the network model's, one per system and
decade), so those are solved here first, once, in parallel processes, and the notebooks read them
from a directory that is removed at the end (`solve_many(..., shared=True)` in lib/safer/network.py).
A solution is named by the dataset's contents, the options, the library's code and the numerical
libraries' versions, so a notebook can only read what it would have computed. To keep the directory
between runs, name one in SAFER_SOLVE_CACHE (about 1.5 GB a dataset version; delete it at will).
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
GENERATORS = ["make_strategy_notebook.py", "make_strategy_appendix.py", "make_network_notebook.py", "make_network_appendix.py"]


def solve_shared(quick: bool) -> None:
    """Solve the populations the notebooks' first cells ask for, into SAFER_SOLVE_CACHE. The draw count
    and options must be the notebooks' own (their SETUP and RUN cells); if they are not, nothing is
    wrong, the notebooks just solve for themselves."""
    sys.path.insert(0, str(HERE.parent / "lib"))
    from safer import Dataset
    from safer.network import Network, NetOptions, solve_many
    nw = Network(Dataset.load(), NetOptions(n_draws=300 if quick else 4000))
    jobs = [(nw, system, era) for system in nw.net["systems"] for era in nw.net["eras"]] + nw.cohort_populations()
    solve_many(jobs, shared=True)


def main() -> int:
    args = sys.argv[1:]
    if any(a in ("-h", "--help") for a in args):
        print(__doc__)
        return 0
    t0 = time.time()
    made = None
    if "--execute" in args or "--quick" in args:
        if not os.environ.get("SAFER_SOLVE_CACHE"):
            made = os.environ["SAFER_SOLVE_CACHE"] = tempfile.mkdtemp(prefix="safer-solves-")
        solve_shared("--quick" in args)
        print(f"shared populations solved in {time.time() - t0:.0f} s", flush=True)
    failed = []
    try:
        procs = {g: subprocess.Popen([sys.executable, str(HERE / g), *args], cwd=HERE.parent,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                 for g in GENERATORS}
        for g, p in procs.items():
            out, _ = p.communicate()
            print(f"===== {g} (exit {p.returncode}, {time.time() - t0:.0f} s since start) =====")
            print(out.rstrip())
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
