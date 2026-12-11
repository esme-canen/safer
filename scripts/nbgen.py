"""Shared helper for the notebook generators (make_strategy_notebook.py, make_network_notebook.py).

A notebook is generated from cell sources kept in its script: edit the script, not the .ipynb,
then regenerate and execute it.
"""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

import nbformat as nbf

ROOT = pathlib.Path(__file__).resolve().parents[1]


class Notebook:
    def __init__(self, filename: str):
        self.path = ROOT / filename
        self.cells = []

    def md(self, src: str):
        self.cells.append(nbf.v4.new_markdown_cell(src.strip("\n")))

    def code(self, src: str):
        self.cells.append(nbf.v4.new_code_cell(src.strip("\n")))

    def main(self, description: str, timeout: int = 1800):
        ap = argparse.ArgumentParser(description=description.splitlines()[0])
        ap.add_argument("--execute", action="store_true", help="execute the notebook in place after writing it")
        args = ap.parse_args()
        nb = nbf.v4.new_notebook(cells=self.cells, metadata={
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python"}})
        nbf.write(nb, self.path)
        print(f"wrote {self.path.relative_to(ROOT)} ({len(self.cells)} cells)")
        if args.execute:
            jupyter = pathlib.Path(sys.executable).with_name("jupyter")
            subprocess.run([str(jupyter), "nbconvert", "--to", "notebook", "--execute", "--inplace",
                            f"--ExecutePreprocessor.timeout={timeout}", str(self.path)], check=True, cwd=ROOT)
