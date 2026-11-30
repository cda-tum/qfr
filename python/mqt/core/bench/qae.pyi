# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

"""Quantum amplitude estimation benchmark and options."""

import enum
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
    def estimate(self) -> float | None:
        """The estimate from the most frequent pair of opposite phase bins, or None for amplification rounds. Ties select the lower probability."""

class Method(enum.Enum):
    """Amplitude estimation method."""

    CANONICAL = 0

    MAXIMUM_LIKELIHOOD = 1

    ITERATIVE = 2

class Options:
    """Parameters for one amplitude estimation circuit."""

    def __init__(
        self,
        *,
        problem: Problem,
        method: Method = Method.CANONICAL,
        precision: int | None = None,
        round_index: int | None = None,
        iterations: int | None = None,
    ) -> None: ...
    @property
    def problem(self) -> Problem:
        """The state preparation and good-state set."""

    @property
    def method(self) -> Method:
        """The amplitude estimation method."""

    @property
    def precision(self) -> int | None:
        """The number of canonical phase bits, from 1 through 31."""

    @property
    def round_index(self) -> int | None:
        """The zero-based maximum-likelihood round, from 0 through 30."""

    @property
    def iterations(self) -> int | None:
        """The number of iterative QAE Grover iterations, from zero through :math:`2^{31}-1`."""

class QAE:
    """A validated benchmark for one quantum amplitude estimation circuit."""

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
        """Compare counts with the ideal distribution and decode the estimate for canonical QAE."""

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

    @staticmethod
    def estimate_maximum_likelihood(batches: Sequence[tuple[QAE, Mapping[str, int]]]) -> float:
        """Fit the good-state probability from maximum-likelihood rounds.

        Pass (round, counts) pairs in any order. Include each round of the same
        problem once, starting at round zero and leaving no gaps. If several
        probabilities maximize the likelihood, the fit returns one of them. The
        likelihood search cost grows exponentially with the number of rounds.
        """

class IterativeEstimation:
    """Choose successive IQAE rounds from their measured counts.

    Use fresh, independent batches of equal size. The final confidence interval
    has width at most twice epsilon.
    """

    def __init__(
        self, problem: Problem, *, epsilon: float, confidence: float = 0.95, max_batches: int = 100
    ) -> None: ...
    @property
    def next_round(self) -> QAE | None:
        """The next circuit to execute, or None when estimation has ended."""

    @property
    def interval(self) -> tuple[float, float]:
        """The current lower and upper bounds on the probability."""

    def observe(self, counts: Mapping[str, int]) -> tuple[float, float]:
        """Update the probability bounds from the current round and return them.

        Raises:
            ValueError: The counts are invalid or estimation has already ended.
                Disjoint intervals and batch exhaustion also raise this error and
                end estimation.
        """
