# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

"""Quantum amplitude estimation benchmarks and workflows."""

from collections.abc import Callable, Mapping, Sequence

import mqt.core.bench
import mqt.core.mlir

class Problem:
    """A good-state set and its total preparation probability."""

    def __init__(self, *, good_states: Sequence[str], amplitude: float) -> None: ...
    @property
    def good_states(self) -> list[str]:
        """Distinct big-endian good states, all of the same width (1-63 bits). At least one state of each kind is required."""

    @property
    def amplitude(self) -> float:
        """The total good-state probability in [0, 1] before amplification."""

class Options:
    """Parameters for one QAE circuit.

    Supply exactly one of precision and iterations.
    """

    def __init__(self, *, problem: Problem, precision: int | None = None, iterations: int | None = None) -> None: ...
    @property
    def problem(self) -> Problem:
        """The state preparation and good-state set."""

    @property
    def precision(self) -> int | None:
        """The number of phase bits (1-31) for canonical QAE."""

    @property
    def iterations(self) -> int | None:
        """The Grover power from 0 through :math:`2^{31}-1` for an amplification experiment."""

class QAE:
    """A validated quantum amplitude estimation benchmark.

    Preparation is uniform within the good and bad states. The circuit measures
    phase bits for precision or data bits for iterations.
    """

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
    def from_instance_specification_json(json: str, *, source: str = "<instance-specification>") -> QAE:
        """Parse a strict benchmark instance specification."""

    @staticmethod
    def from_manifest_json(json: str, *, source: str = "<manifest>") -> QAE:
        """Parse a strict benchmark manifest."""

def phase_estimation(problem: Problem, run: Callable[[QAE], Mapping[str, int]], *, precision: int) -> float:
    """Estimate the good-state probability using quantum phase estimation.

    Pass a callback that returns counts for a QAE circuit with 1-31 phase bits.
    Counts for opposite phases are combined. Ties select the lower probability.
    """

def maximum_likelihood(problem: Problem, run: Callable[[QAE], Mapping[str, int]], *, rounds: int) -> float:
    """Estimate the good-state probability by maximizing the joint binomial likelihood.

    The callback returns counts for each of 1-31 rounds. Grover powers start at one
    and double each round. A single round can give several equally likely estimates.
    """

def iterative(
    problem: Problem,
    run: Callable[[QAE], Mapping[str, int]],
    *,
    epsilon: float,
    confidence: float = 0.95,
    max_batches: int = 100,
) -> tuple[float, float]:
    """Estimate a probability interval by adapting the Grover power to measured counts.

    Return lower and upper bounds at most twice epsilon apart. The stated confidence
    requires fresh, independent batches of equal size from the callback. Choose
    epsilon in (0, 0.5), confidence in (0, 1), and a positive batch budget.

    Raises:
        ValueError: The inputs are invalid, the confidence intervals are disjoint,
            or the batch budget is exhausted.
    """
