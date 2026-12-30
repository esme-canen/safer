"""The scenario model: one person's risk from a described situation (their new partners, their ongoing partners
and those partners' partners), as a layer on the network model's solved populations.

    describe   the description: `Prevention`, `Status`, `Person`, `Partnership`, `Scenario`, and `check`; and the scenarios
               themselves, read from safer-dataset/data/scenarios.yaml: `load`, `load_inputs`, `validate`; `variations`, of a scenario in which people notify
    notification   partners notifying each other about a positive test: the chances of each step, `notices_for`, and what one diagnosis
               brings about for everyone else, `patterns`
    engine     the group arithmetic, pure numpy on plain arrays, with no population
    run        `ScenarioRun`: scenarios evaluated on a `Network`, in two calculations; and the rules for reading the
               results: `compare`, `share_of_perfect`, `reading_gap`, `threshold`, `screen`
    ahead      several scenarios evaluated at once, in separate processes: `solve_ahead`
    readout    a couple read out as a study would have measured it (docs/scenario_tests.md), and the dataset rows behind a situation
    targets    the file of those studies' figures, and what the model gives for each: `load_targets`, `model_value`; whether they agree: `result`, `report`
    sim        the check: the same group simulated person by person and event by event, from the same inputs and with none
               of the engine's arithmetic; the only place where a test, or a notice, has a date: `extract`, `simulate_rates`, `SimOptions`, `waiting`

A scenario has no named group (dating), or a named group of up to six people, each described by what they do or as a
population type, partnered with you or with each other; a named partner may be known to have herpes or HIV. The package is outside the solve hash on purpose (`network._code_hash` reads `lib/safer/*.py`
only): nothing in `lib/safer/*.py` may import it."""

from . import engine, notification, readout, sim
from .ahead import solve_ahead
from .describe import Input, Level, Notification, Partnership, Person, Prevention, Scenario, Status, check, load, load_inputs, validate, variations
from .notification import Notices, notices_for
from .run import ScenarioRun, compare, reading_gap, screen, share_of_perfect, threshold
from .targets import Target, agreement, load_targets, model_value, report, result, target_inputs

__all__ = ["Input", "Level", "Notices", "Notification", "Partnership", "Person", "Prevention", "Scenario", "ScenarioRun", "Status", "Target", "agreement", "check", "compare", "engine",
           "load", "load_inputs", "load_targets", "model_value", "notices_for", "notification", "reading_gap", "readout", "report", "result", "screen", "share_of_perfect", "sim", "solve_ahead",
           "target_inputs", "threshold", "validate", "variations"]
