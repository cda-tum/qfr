/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace mqt::bench {

/// A prepared state with uniform probability within its good and bad states.
struct QAEProblem {
  static constexpr size_t MAX_QUBITS = 63;
  /// Distinct big-endian good states of equal width, leaving at least one bad
  /// state.
  std::vector<std::string> goodStates;
  /// Total probability assigned to the good states before amplification.
  double amplitude;
};

} // namespace mqt::bench
