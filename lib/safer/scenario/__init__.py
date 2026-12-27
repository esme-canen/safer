"""The scenario model: one person's risk from a described situation (their new partners, their ongoing partners
and those partners' partners), as a layer on the network model's solved populations.

    describe   the description: `Prevention`, `Status`, `Person`, `Partnership`, `Scenario`, and `check`; and the scenarios
               themselves, read from safer-dataset/data/scenarios.yaml: `load`, `load_inputs`, `validate`
    engine     the group arithmetic, pure numpy on plain arrays, with no population
    run        `ScenarioRun`: scenarios evaluated on a `Network`, in two calculations; and the rules for reading the
               results: `compare`, `reading_gap`, `threshold`, `screen`
    sim        the check: the same group simulated person by person and event by event, from the same inputs and with none
               of the engine's arithmetic; the only place where a test has a date: `extract`, `simulate_rates`, `SimOptions`

So far a scenario can be evaluated with no named group (dating), or with a named group of up to six people, each
described by what they do or as a population type, partnered with you or with each other; nobody in it has a
known status yet. The package is outside the solve hash on purpose (`network._code_hash` reads `lib/safer/*.py`
only): nothing in `lib/safer/*.py` may import it."""

from . import engine, sim
from .describe import Input, Level, Partnership, Person, Prevention, Scenario, Status, check, load, load_inputs, validate
from .run import ScenarioRun, compare, reading_gap, screen, threshold

__all__ = ["Input", "Level", "Partnership", "Person", "Prevention", "Scenario", "ScenarioRun", "Status", "check", "compare", "engine",
           "load", "load_inputs", "reading_gap", "screen", "sim", "threshold", "validate"]
