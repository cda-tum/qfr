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
#include <limits>
#include <string>
#include <vector>

namespace mqt::bench {

/// A prepared state with uniform probability within its good and bad states.
struct QAEProblem {
  /// Largest width for which the number of basis states fits in a double.
  static constexpr size_t MAX_QUBITS =
      std::numeric_limits<double>::max_exponent - 1;
  /// Distinct big-endian good states of equal width, leaving at least one bad
  /// state.
  std::vector<std::string> goodStates;
  /// Total probability assigned to the good states before amplification.
  double amplitude;
};

} // namespace mqt::bench
