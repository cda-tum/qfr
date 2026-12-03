# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

"""Collect the PennyLane 2 suite when its optional SDK is installed.

Tests use a dynamic gates namespace while PennyLane 2 annotates APIs such as
QuantumScript and expval with Operator and registers Operator2 only at runtime.
"""

from importlib.util import find_spec

collect_ignore_glob = ["test_*.py"] if find_spec("pennylane2") is None else []
