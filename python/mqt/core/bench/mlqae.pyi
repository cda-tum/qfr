# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

"""Maximum-likelihood quantum amplitude estimation benchmark and options."""

from collections.abc import Mapping, Sequence

import mqt.core.bench
import mqt.core.bench.qae
import mqt.core.mlir

class Options:
    """Parameters for one maximum-likelihood quantum amplitude estimation round."""

    def __init__(self, *, problem: mqt.core.bench.qae.Problem, round_index: int) -> None: ...
    @property
    def problem(self) -> mqt.core.bench.qae.Problem:
        """The state preparation and good-state set."""

    @property
    def round_index(self) -> int:
        """The zero-based round index, from 0 through 30.

        Round zero applies one Grover iteration. Each subsequent round doubles it.
        """

class MLQAE:
    """A validated benchmark for one maximum-likelihood quantum amplitude estimation round."""

    def __init__(self, options: Options) -> None: ...
    @property
    def options(self) -> Options:
        """The resolved benchmark parameters."""

    @property
    def output(self) -> mqt.core.bench.Output:
        """The logical output register."""

    def probability(self, outcome: str) -> float:
        """Return the ideal probability of an outcome."""

    def evaluate(self, counts: Mapping[str, int]) -> mqt.core.bench.Evaluation:
        """Compare sampled counts with the ideal distribution."""

    def generate(self) -> mqt.core.mlir.QCProgram:
        """Generate the benchmark as a QC program."""

    @property
    def instance_specification_json(self) -> str:
        """The canonical instance specification JSON."""

    @property
    def manifest_json(self) -> str:
        """The canonical manifest JSON."""

    @property
    def case_id(self) -> str:
        """The stable semantic case ID."""

    @staticmethod
    def from_instance_specification_json(json: str, *, source: str = "<instance-specification>") -> MLQAE:
        """Parse a strict benchmark instance specification."""

    @staticmethod
    def from_manifest_json(json: str, *, source: str = "<manifest>") -> MLQAE:
        """Parse a strict benchmark manifest."""

    @staticmethod
    def estimate(problem: mqt.core.bench.qae.Problem, batches: Sequence[Mapping[str, int]]) -> float:
        """Estimate the good-state probability from all rounds together.

        Pass one counts dictionary per round in order, starting with round zero.
        The circuits can be run independently. If several probabilities maximize the
        likelihood, the fit returns one of them. The likelihood search cost grows
        exponentially with the number of rounds.
        """
