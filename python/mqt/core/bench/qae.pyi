# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

"""Quantum amplitude estimation benchmark and options."""

from collections.abc import Mapping, Sequence

import mqt.core.bench
import mqt.core.mlir

class Problem:
    """A good-state set and its total preparation probability."""

    def __init__(self, *, good_states: Sequence[str], amplitude: float) -> None: ...
    @property
    def good_states(self) -> list[str]:
        """The distinct big-endian bitstrings that count as good outcomes.

        Each bitstring has the same width, from 1 through 1023 bits. At least one
        basis state must remain outside the good set.
        """

    @property
    def amplitude(self) -> float:
        """The total probability of the good states before amplification, from zero through one."""

class Evaluation(mqt.core.bench.Evaluation):
    """Reference scores and the probability estimated from phase measurements."""

    @property
    def estimate(self) -> float:
        """The estimate from the most frequent pair of opposite phase bins. Ties select the lower probability."""

class Options:
    """Parameters for canonical quantum amplitude estimation."""

    def __init__(self, *, problem: Problem, precision: int) -> None: ...
    @property
    def problem(self) -> Problem:
        """The state preparation and good-state set."""

    @property
    def precision(self) -> int:
        """The number of phase bits, from 1 through 31."""

class QAE:
    """A validated benchmark for canonical quantum amplitude estimation."""

    def __init__(self, options: Options) -> None: ...
    @property
    def options(self) -> Options:
        """The resolved benchmark parameters."""

    @property
    def output(self) -> mqt.core.bench.Output:
        """The logical output register."""

    def probability(self, outcome: str) -> float:
        """Return the ideal probability of an outcome."""

    def evaluate(self, counts: Mapping[str, int]) -> Evaluation:
        """Estimate the good-state probability and compare the phase counts with the ideal distribution."""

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
    def from_instance_specification_json(json: str, *, source: str = "<instance-specification>") -> QAE:
        """Parse a strict benchmark instance specification."""

    @staticmethod
    def from_manifest_json(json: str, *, source: str = "<manifest>") -> QAE:
        """Parse a strict benchmark manifest."""
