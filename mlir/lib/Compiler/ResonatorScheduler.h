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

#include "mlir/Support/LLVM.h"

#include "llvm/ADT/ArrayRef.h"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace mlir::resonator {

struct Gate {
  uint64_t a;
  std::optional<uint64_t> b; ///< Second site of a virtual CZ, if present.
};

struct ScheduledGate {
  size_t index;
  std::optional<uint64_t> resident; ///< State held during this operation.
};

/// Schedule one-qubit gates and virtual CZs on a single shared resonator.
///
/// Both endpoints of each CZ must be valid residents. One-qubit gates retain
/// their order relative to every gate touching their site. The caller must
/// restore an idle bus at the end.
///
/// Based on Algorithms 1 and 2 of Hopf, Burgholzer, and Wille, “Quantum
/// Circuit Compilation for Superconducting Bus-Resonator Architectures,”
/// DATE 2026, https://doi.org/10.23919/DATE69613.2026.11539523.
[[nodiscard]] std::vector<ScheduledGate> schedule(ArrayRef<Gate> gates);

} // namespace mlir::resonator
