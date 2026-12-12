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
"""

from __future__ import annotations

import argparse
import os
import pathlib
import subprocess
import sys

import nbformat as nbf

ROOT = pathlib.Path(__file__).resolve().parents[1]

QUICK_BANNER = ("> **Quick run** (`--quick`): fewer parameter draws and smaller simulations than the committed notebook. "
                "Numbers here are for checking that a change works, not for the findings.")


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
        path, cells, env = self.path, self.cells, None
        if args.quick:
            path = self.path.with_suffix(".quick.ipynb")
            cells = [nbf.v4.new_markdown_cell(QUICK_BANNER)] + self.cells
            env = {**os.environ, "SAFER_QUICK": "1"}
        nbf.write(self._new(cells), path)
        print(f"wrote {path.relative_to(ROOT)} ({len(cells)} cells)")
        if args.execute or args.quick:
            jupyter = pathlib.Path(sys.executable).with_name("jupyter")
            subprocess.run([str(jupyter), "nbconvert", "--to", "notebook", "--execute", "--inplace",
                            f"--ExecutePreprocessor.timeout={timeout}", str(path)], check=True, cwd=ROOT, env=env)
