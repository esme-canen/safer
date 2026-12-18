"""Shared helper for the notebook generators (make_strategy_notebook.py, make_strategy_appendix.py,
make_network_notebook.py, make_network_appendix.py).

A notebook is generated from cell sources kept in its script: edit the script, not the .ipynb,
then regenerate it. Each generator takes:

    (no flag)     write the notebook without outputs
    --execute     write it and execute it in place (the committed version)
    --text-only   copy the script's markdown into the executed notebook, keeping every output;
                  refused if any code cell has changed, since its outputs would then be stale
    --quick       write and execute <name>.quick.ipynb (gitignored) with SAFER_QUICK=1, which the
                  notebooks read to use fewer draws and smaller simulations; for checking a
                  change while editing, never for committing

Solved populations and the person-level results read off them are kept between runs in .cache/solves/
(gitignored; `solve_cache` below), so a run that changes neither the dataset nor lib/safer/ starts from them.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import pathlib
import shutil
import subprocess
import sys

import nbformat as nbf

ROOT = pathlib.Path(__file__).resolve().parents[1]

QUICK_BANNER = ("> **Quick run** (`--quick`): fewer parameter draws and smaller simulations than the committed notebook. "
                "Numbers here are for checking that a change works, not for the findings.")


KEPT_VERSIONS = 2      # how many versions of the dataset and code keep their solved populations (about 2.5 GB each after a full run)


def solve_cache() -> str | None:
    """The directory where solved populations and person-level results are kept between runs, for the library's
    SAFER_SOLVE_CACHE: .cache/solves/<version>/, where the version names the model's data files and the code in
    lib/safer/. Everything in it is named by all it depends on (`Network._solve_key`), so nothing stale can be
    read; the version only decides what to delete. The directories of all but the last `KEPT_VERSIONS` versions
    used are removed. Delete .cache/solves/ at will.

    SAFER_SOLVE_CACHE set to a directory uses that one as it is; set to `off`, nothing is kept (returns None)."""
    given = os.environ.get("SAFER_SOLVE_CACHE")
    if given is not None:
        return None if given.strip().lower() in ("", "0", "off", "no", "none") else given
    h = hashlib.sha256()
    data = ROOT / "safer-dataset" / "data"
    for f in sorted([*(ROOT / "lib" / "safer").glob("*.py"), *(data / n for n in ("parameters.csv", "strategies.yaml", "network.yaml", "validation_targets.csv"))]):
        h.update(f.name.encode() + b"\0" + f.read_bytes())
    base = ROOT / ".cache" / "solves"
    here = base / h.hexdigest()[:16]
    here.mkdir(parents=True, exist_ok=True)
    os.utime(here)
    others = sorted((d for d in base.iterdir() if d.is_dir() and d != here), key=lambda d: d.stat().st_mtime, reverse=True)
    for old in others[KEPT_VERSIONS - 1:]:
        shutil.rmtree(old, ignore_errors=True)
    return str(here)


class Notebook:
    def __init__(self, filename: str):
        self.path = ROOT / filename
        self.cells = []

    def md(self, src: str):
        self.cells.append(nbf.v4.new_markdown_cell(src.strip("\n")))

    def code(self, src: str):
        self.cells.append(nbf.v4.new_code_cell(src.strip("\n")))

    def _new(self, cells) -> nbf.NotebookNode:
        return nbf.v4.new_notebook(cells=cells, metadata={
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python"}})

    def _text_only(self):
        """Refresh the markdown of the executed notebook from the script, keeping all outputs."""
        if not self.path.exists():
            sys.exit(f"{self.path.relative_to(ROOT)} does not exist: run with --execute")
        old = nbf.read(self.path, as_version=4)
        if [c.cell_type for c in old.cells] != [c.cell_type for c in self.cells]:
            sys.exit("cells were added, removed or reordered: run with --execute")
        changed_code = [i for i, (a, b) in enumerate(zip(old.cells, self.cells)) if a.cell_type == "code" and a.source != b.source]
        if changed_code:
            sys.exit(f"code cells {changed_code} changed: their outputs would be stale, so run with --execute")
        n = 0
        for a, b in zip(old.cells, self.cells):
            if a.cell_type == "markdown" and a.source != b.source:
                a.source = b.source
                n += 1
        nbf.write(old, self.path)
        print(f"updated {n} markdown cells in {self.path.relative_to(ROOT)}; outputs kept")

    def main(self, description: str, timeout: int = 1800):
        ap = argparse.ArgumentParser(description=description.splitlines()[0])
        mode = ap.add_mutually_exclusive_group()
        mode.add_argument("--execute", action="store_true", help="execute the notebook in place after writing it")
        mode.add_argument("--text-only", action="store_true", help="update the executed notebook's markdown only, keeping outputs")
        mode.add_argument("--quick", action="store_true", help="execute a quick version into <name>.quick.ipynb (not for committing)")
        args = ap.parse_args()
        if args.text_only:
            return self._text_only()
        path, cells, env = self.path, self.cells, dict(os.environ)
        if args.quick:
            path = self.path.with_suffix(".quick.ipynb")
            cells = [nbf.v4.new_markdown_cell(QUICK_BANNER)] + self.cells
            env["SAFER_QUICK"] = "1"
        if args.execute or args.quick:
            kept = solve_cache()
            env.pop("SAFER_SOLVE_CACHE", None)
            if kept:
                env["SAFER_SOLVE_CACHE"] = kept
        nbf.write(self._new(cells), path)
        print(f"wrote {path.relative_to(ROOT)} ({len(cells)} cells)")
        if args.execute or args.quick:
            jupyter = pathlib.Path(sys.executable).with_name("jupyter")
            subprocess.run([str(jupyter), "nbconvert", "--to", "notebook", "--execute", "--inplace",
                            f"--ExecutePreprocessor.timeout={timeout}", str(path)], check=True, cwd=ROOT, env=env)
