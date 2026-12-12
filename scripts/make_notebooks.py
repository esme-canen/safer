"""Regenerate both notebooks at the same time.

    .venv/bin/python scripts/make_notebooks.py --execute     # both, executed in parallel (~5 min, the strategy notebook's time)
    .venv/bin/python scripts/make_notebooks.py --quick       # both quick runs (*.quick.ipynb)
    .venv/bin/python scripts/make_notebooks.py --text-only   # copy markdown into both executed notebooks

Any flag is passed to `make_strategy_notebook.py` and `make_network_notebook.py`, which run as
separate processes. The notebooks are independent, so running them together changes no output.
Each one's log is printed when it finishes, so the two don't interleave.
"""

from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
GENERATORS = ["make_strategy_notebook.py", "make_network_notebook.py"]


def main() -> int:
    args = sys.argv[1:]
    if any(a in ("-h", "--help") for a in args):
        print(__doc__)
        return 0
    t0 = time.time()
    procs = {g: subprocess.Popen([sys.executable, str(HERE / g), *args], cwd=HERE.parent,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
             for g in GENERATORS}
    failed = []
    for g, p in procs.items():
        out, _ = p.communicate()
        print(f"===== {g} (exit {p.returncode}, {time.time() - t0:.0f} s since start) =====")
        print(out.rstrip())
        if p.returncode:
            failed.append(g)
    if failed:
        print(f"failed: {', '.join(failed)}", file=sys.stderr)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
