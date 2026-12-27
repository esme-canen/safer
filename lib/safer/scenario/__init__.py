"""The scenario model: one person's risk from a described situation (their new partners, their ongoing partners
and those partners' partners), as a layer on the network model's solved populations.

    describe   the description: `Prevention`, `Status`, `Person`, `Partnership`, `Scenario`, and `check`
    engine     the group arithmetic, pure numpy on plain arrays, with no population
    run        `ScenarioRun`: scenarios evaluated on a `Network`

So far a scenario can be evaluated with no named group (dating), or with named partners who are each described as
a population type and partnered with you alone. The package is outside the solve hash on
purpose (`network._code_hash` reads `lib/safer/*.py` only): nothing in `lib/safer/*.py` may import it."""

from . import engine
from .describe import Partnership, Person, Prevention, Scenario, Status, check
from .run import ScenarioRun

__all__ = ["Partnership", "Person", "Prevention", "Scenario", "ScenarioRun", "Status", "check", "engine"]
