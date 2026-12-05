# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

"""Statistical postprocessing of amplitude estimation rounds."""

from __future__ import annotations

import pytest

from mqt.core.bench import qae


def test_estimation_from_saved_counts() -> None:
    """Fit independent rounds and advance an adaptive round from Python counts."""
    problem = qae.Problem(good_states=["10"], amplitude=0.5)
    rounds = [
        qae.QAE(qae.Options(problem=problem, method=qae.Method.MAXIMUM_LIKELIHOOD, round_index=i)) for i in range(2)
    ]
    assert qae.QAE.estimate_maximum_likelihood([(r, {"10": 256}) for r in rounds]) == pytest.approx(1.0)
    estimation = qae.IterativeEstimation(problem, epsilon=0.1)
    first = estimation.next_round
    assert isinstance(first, qae.QAE)
    assert estimation.observe({"10": 2048}) == estimation.interval
    assert estimation.next_round is None
    assert first.options.iterations == 0
