# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

"""Iterative quantum amplitude estimation benchmark and options."""

from collections.abc import Mapping

import mqt.core.bench
import mqt.core.bench.qae
import mqt.core.mlir

class Options:
    """Parameters for one iterative quantum amplitude estimation round."""

    def __init__(self, *, problem: mqt.core.bench.qae.Problem, iterations: int = 0) -> None: ...
    @property
    def problem(self) -> mqt.core.bench.qae.Problem:
        """The state preparation and good-state set."""

    @property
    def iterations(self) -> int:
        """The number of Grover iterations, from zero through :math:`2^{31}-1`."""

class IQAE:
    """A validated benchmark for one iterative quantum amplitude estimation round."""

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
    def from_instance_specification_json(json: str, *, source: str = "<instance-specification>") -> IQAE:
        """Parse a strict benchmark instance specification."""

    @staticmethod
    def from_manifest_json(json: str, *, source: str = "<manifest>") -> IQAE:
        """Parse a strict benchmark manifest."""

class Estimation:
    """Choose successive IQAE rounds from their measured counts.

    Use fresh, independent batches of equal size. The final confidence interval
    has width at most twice epsilon.
    """

    def __init__(
        self, problem: mqt.core.bench.qae.Problem, *, epsilon: float, confidence: float = 0.95, max_batches: int = 100
    ) -> None: ...
    @property
    def next_round(self) -> IQAE | None:
        """The next circuit to execute, or None when estimation has ended."""

    @property
    def interval(self) -> tuple[float, float]:
        """The current lower and upper bounds on the probability."""

    def observe(self, counts: Mapping[str, int]) -> tuple[float, float]:
        """Update the probability bounds from the current round and return them.

        Raises:
            ValueError: The counts are invalid, the intervals are disjoint, the batch
                budget is exhausted, or estimation has already ended.
        """
