"""Compare the scenario model with the studies of couples: every comparison of couple_targets.yaml, once, under the rules of docs/scenario_tests.md.

    .venv/bin/python scripts/compare_couple_studies.py [--draws 4000] [--out docs/scenario_tests_results.md]

It prints the tables of rules 24 to 30 and saves them in `--out`. Beside that file, with the ending .jsonl, it keeps every figure unrounded, a line for each
comparison, written as soon as it is known.

It refuses to start on the studies' file unless docs/scenario_tests.md names the commit that began the freeze, in the words "freeze commit is `<hash>`", that
commit is an ancestor of HEAD, and everything in `FROZEN` is committed and, but for the document, as it was in that commit (rule 2). It also refuses fewer
draws than `DRAWS`, and an output file that exists: the comparison is run once, and its result stands. A trial on an invented file calls `main(arguments, path)`.

Nothing is chosen here. What counts as agreement is in `safer.scenario.targets` (`result`, `report`), and the run has the default settings of
`ScenarioRun` and `NetOptions`, which are printed. How the run is done, and what happens if something goes wrong,
is settled in the document's section "How the comparison is run". A comparison that stops with an error counts as not computed, and the others go on."""

from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "lib"))
from safer import Dataset  # noqa: E402
from safer.network import NetOptions, Network, solve_many  # noqa: E402
from safer.scenario import ScenarioRun, load_targets, readout, report, result  # noqa: E402
from safer.scenario.run import ERA  # noqa: E402
from safer.scenario.targets import APART, _place, spread  # noqa: E402

STUDIES, RULES = ROOT / "safer-dataset" / "data" / "couple_targets.yaml", "docs/scenario_tests.md"
FROZEN = ("lib", "safer-dataset/data", "scripts/compare_couple_studies.py", RULES)
DRAWS = 4000
SETTINGS = ("calibrated", "below_one", "couple_budget", "lasting", "backdate", "treats", "couples_differ")


def freeze() -> str:
    """The commit that began the freeze. Stops the program unless the model and the studies are as they were then."""
    git = lambda *args: subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True, text=True)
    named = set(re.findall(r"freeze commit is `([0-9a-f]{7,40})`", (ROOT / RULES).read_text()))
    if len(named) != 1:
        sys.exit(f"refused: {RULES} has to name one freeze commit, and names {sorted(named) or 'none'}")
    commit, = named
    if git("merge-base", "--is-ancestor", commit, "HEAD").returncode:
        sys.exit(f"refused: the freeze commit {commit} is not an ancestor of HEAD")
    status = git("status", "--porcelain", "--", *FROZEN)
    if status.returncode or status.stdout:
        sys.exit(f"refused: not everything is committed:\n{status.stdout}{status.stderr}")
    if git("diff", "--quiet", commit, "HEAD", "--", *FROZEN[:-1]).returncode:
        sys.exit(f"refused: {', '.join(FROZEN[:-1])} are not what they were in the freeze commit {commit}")
    return commit


def any_source(run, target) -> tuple:
    """Kind A: the chance of catching the infection from anyone, in the target's quantity, to be shown beside the chance from the partner: 5th, 50th and 95th percentile."""
    (_, _, cases), = target.groups()
    chances = [readout.known_partner(run, case.scenario, target.years)["any_source"] for case in cases]
    return spread(readout.mixture([-100 * np.log1p(-x) / target.years if target.quantity == "rate" else x for x in chances], [case.weight for case in cases]))


def stopped(target) -> dict:
    """A comparison that stopped with an error, in the form of `result`: not computed, which does not count as agreement."""
    reading = dict(median=math.nan, low=math.nan, high=math.nan, left_out=math.nan, computed=False, agrees=False, miss=None, why="stopped with an error", overlap=False)
    return dict({name: getattr(target, name) for name in ("id", "study", "kind", "quantity", "infections", "role", "batch", "apart")}, place=_place(target),
                observed=(target.value, target.low, target.high), network=reading, simple=reading, repeats={}, changed_by=(), depends=False, beside={})


# ------------------------------------------------------------------------------------------------------------------
# Tables
# ------------------------------------------------------------------------------------------------------------------

def figure(value, low, high) -> str:
    one = lambda x: "larger than any number" if x == math.inf else f"{x:.3g}"
    return "none" if value is None else "not computed" if math.isnan(value) else f"{one(value)} ({one(low)} to {one(high)})"


of = lambda reading: figure(reading["median"], reading["low"], reading["high"])
words = lambda reading: "yes" if reading["agrees"] else "no: " + ", ".join(filter(None, (reading["miss"], reading["why"])))
yes = lambda x: "yes" if x else "no"


def plain(x) -> str:
    """What the file has under a key, as text."""
    return "; ".join(f"{name}: {plain(y)}" for name, y in x.items()) if isinstance(x, dict) else "; ".join(map(plain, x)) if isinstance(x, list) else str(x)


def table(rows) -> str:
    """A Markdown table of dicts with the same keys."""
    if not rows:
        return "None.\n"
    line = lambda cells: "| " + " | ".join(str(x).replace("|", "/").replace("\n", " ") for x in cells) + " |"
    return "\n".join([line(rows[0]), line(["---"] * len(rows[0])), *(line(r.values()) for r in rows)]) + "\n"


def tables(raw, targets, results, sources, failed) -> str:
    """Everything that is printed and saved, from the results, `any_source` and the errors, each by the comparison's id."""
    comparisons = {str(c["id"]): (entry, c) for entry in raw["candidates"] for c in entry.get("comparisons", [])}
    got, counts = {r["id"]: r for r in results}, report(results)["counts"]
    of_role = lambda role: [r for r in results if r["role"] == role]
    test_errors = [t.id for t in targets if t.role == "test" and t.id in failed and not t.blocked]
    apart = "; ".join(f"{meaning}: {', '.join(r['id'] for r in of_role('test') if name in r['apart']) or 'none'}" for name, meaning in APART.items())

    def row(r):
        agrees = {} if r["role"] == "listed" else {"agrees": words(r["network"]), "intervals overlap": yes(r["network"]["overlap"])}
        simple = of(r["simple"]) + ("" if r["role"] == "listed" else f"; agrees: {yes(r['simple']['agrees'])}")
        marks = {} if r["role"] == "listed" else {"marks": "; ".join(["depends on an assumed value"] * r["depends"] + [f"set apart: {x}" for x in r["apart"]])}
        return {"comparison": r["id"], "kind": r["kind"], "place": r["place"], "batch": r["batch"], "infections": ", ".join(r["infections"]), "quantity": r["quantity"],
                "study (95%)": figure(*r["observed"]), "model (90%)": of(r["network"]), **agrees, "simple calculation": simple, **marks}

    def repeat(r, name, x):
        change = "listed" if r["role"] == "listed" else "shown only (rule 19)" if name == "condoms_as_reported" else "yes" if name in r["changed_by"] else "no"
        return {"comparison": r["id"], "run": name, "model (90%)": of(x), "agrees": "listed" if r["role"] == "listed" else words(x), "changes the answer": change}

    without = [{"study": e["study"], "role": which.replace("_", " "), "reason": e[which], "figures": plain(e.get("figures", e.get("companion", "")))} for e in raw["candidates"] for which in ("listed", "not_read") if which in e]
    without += [{"study": x["id"], "role": "listed", "reason": x["reason"], "figures": x["figure"]} for e in raw["candidates"] for x in e.get("listed_beside", [])]
    papers = [{"study or comparison": e["study"], "interval": "", "figure": "", "beside it": plain(e["shown_beside"])} for e in raw["candidates"] if "shown_beside" in e]
    papers += [{"study or comparison": name, "interval": c["observed"].get("interval", ""), "figure": plain([c["observed"][x] for x in ("arithmetic", "bounds", "interval_note") if x in c["observed"]]),
                "beside it": plain(c.get("shown_beside", ""))} for name, (_, c) in comparisons.items()]
    parts = [
        ("Tests counted (rule 30)", (f"There is no pass mark. Comparisons from one study are not independent. Set apart in the last rows, {apart}." + f" **Counted as not computed, because they stopped with an error: {', '.join(test_errors)}.**" * bool(test_errors)),
         [{name.replace("_", " "): x for name, x in r.items()} for r in counts.to_dict("records")]),
        ("Tests", "The network calculation counts (rule 29). Agreement: rules 24 to 28.", [row(r) for r in of_role("test")]),
        ("Consistency checks", "Never added to the count of tests.", [row(r) for r in of_role("consistency check")]),
        ("Listed", "Shown with the reason they don't count. Whether the model agrees is not said for them.", [{**row(r), "reason": comparisons[r["id"]][1]["reason"]} for r in of_role("listed")]),
        ("The levels behind the ratios and differences (rule 12)", "Context, not counted.",
         [{"comparison": r["id"], **{f"model, {which}": f"{name}: {figure(*(r['network'][which][i] for i in (1, 0, 2)))}" for which, (name, _, _) in zip(("group", "against"), t.groups())},
           "study's counts": plain(comparisons[r["id"]][1]["observed"].get("counts", ""))} for t in targets if (r := got.get(t.id)) and "against" in r["network"]]),
        ("Other figures of a study for the same quantity", "Held against the model's main run. Not counted.",
         [{"comparison": r["id"], "figure": name, "study (95%)": figure(*x["observed"]), "model (90%)": of(r["network"]), "agrees": words(x), "intervals overlap": yes(x["overlap"])} for r in results for name, x in r["beside"].items()]),
        ("A known partner: from anyone, not only from them (kind A)", "Not counted.", [{"comparison": x, "from the partner": of(got[x]["network"]), "from anyone": figure(y[1], y[0], y[2])} for x, y in sources.items()]),
        ("Comparisons that depend on an assumed value (rule 18)", "", [{"comparison": r["id"], "role": r["role"], "agrees": words(r["network"]), "changed by": ", ".join(r["changed_by"])} for r in results if r["depends"] and r["role"] != "listed"]),
        ("Every repeat (rules 18 and 19)", "Not counted.", [repeat(r, name, x) for r in results for name, x in r["repeats"].items()]),
        ("Not computed", "Rule 28: a ratio without any risk in more than one draw in ten. Otherwise the reason is in the study, or the run stopped with an error.",
         [{"comparison": t.id, "role": t.role, "study (95%)": figure(t.value, t.low, t.high), "why": failed[t.id]} for t in targets if t.id in failed]
         + [{"comparison": r["id"], "role": r["role"], "study (95%)": figure(*r["observed"]), "why": f"rule 28: {r['network']['left_out']:.0%} of the draws left out"} for r in results if not r["network"]["computed"] and r["id"] not in failed]),
        ("Figures without a comparison", "", without),
        ("Where the studies' figures come from, and what the papers give beside them", "Context, not counted.", papers),
    ]
    return "\n".join(f"## {title}\n\n{text + chr(10) * 2 if text else ''}{table(rows)}" for title, text, rows in parts)


def main(argv=None, path=STUDIES) -> None:
    ask = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ask.add_argument("--draws", type=int, default=DRAWS)
    ask.add_argument("--out", type=Path, default=ROOT / "docs" / "scenario_tests_results.md")
    args = ask.parse_args(argv)
    raw, ids = yaml.safe_load(Path(path).read_text()), lambda x: {c["id"] for c in x["candidates"]}
    studies = bool(ids(raw) & ids(yaml.safe_load(STUDIES.read_text())))              # a copy of the studies' file is the studies' file
    began = freeze() if studies else "none: an invented file"
    lines = args.out.with_suffix(".jsonl")
    if studies and args.draws != DRAWS:
        sys.exit(f"refused: the studies are compared at {DRAWS} draws")
    if args.out.exists() or lines.exists():
        sys.exit(f"refused: {args.out} or {lines} is there already, and the comparison is run once")

    ds, clock = Dataset.load(), time.time()
    targets = load_targets(ds, path)
    if any(t.provisional for t in targets):
        sys.exit("refused: a role is provisional (rule 8)")
    network = Network(ds, NetOptions(n_draws=args.draws))
    systems = sorted({case.scenario.system for t in targets if t.runs for _, _, cases in t.groups() for case in cases})
    solved = dict(zip(systems, solve_many([(network, s, ERA) for s in systems])))
    head = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    run = ScenarioRun(network)
    settings = ", ".join(f"{name}={getattr(run, name)}" for name in SETTINGS)
    title = (f"# The scenario model against observed couples: the figures\n\nWritten by `scripts/compare_couple_studies.py` on {time.strftime('%d %B %Y')} from `{Path(path).name}`. The rules are in `{RULES}`. "
             f"Commit {head}; the freeze began with {began}. {args.draws} draws, seed {network.opt.seed}, {ERA} populations ({', '.join(f'{s} converged: {yes(e.converged)}' for s, e in solved.items())}). Settings of the run: {settings}.\n")

    results, sources, failed = [], {}, {t.id: t.blocked for t in targets if t.blocked}
    with open(lines, "x") as kept:
        for n, t in enumerate(targets, 1):
            if t.id in failed:
                continue
            run = ScenarioRun(network)                      # a new one each time: a run keeps every table it has made
            try:
                r = result(run, t)
                if t.kind == "A":
                    sources[t.id] = r["any_source"] = any_source(run, t)
            except Exception as problem:
                traceback.print_exc()
                failed[t.id] = f"error: {problem!r}"
                r = dict(stopped(t), error=failed[t.id])
            results.append(r)
            kept.write(json.dumps(r) + "\n")
            kept.flush()
            print(f"{n} of {len(targets)}: {t.id}, {time.time() - clock:.0f} s", file=sys.stderr, flush=True)
    text = f"{title}\n{tables(raw, targets, results, sources, failed)}"
    args.out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
