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

#include "mqt/Dialect/QCO/Transforms/Decomposition/Euler.h"

#include "llvm/ADT/SmallVector.h"

#include <cstdint>

namespace mlir::qco::decomposition {

/// One native operation selected by an Euler recipe.
struct SynthesisStep {
  enum class Kind : std::uint8_t { RZ, RY, RX, SX, SXdg, X, U, R };
  Kind kind;
  RotationParameter theta = 0.;
  RotationParameter phi = 0.;
  RotationParameter lambda = 0.;
};

/// Ordered native operations and their phase correction before emission.
struct Unitary1QEulerPlan {
  SmallVector<SynthesisStep, 5> steps;
  RotationParameter phase = 0.;
};

/// Plan a numeric local factor. All selected parameters are host doubles.
[[nodiscard]] Unitary1QEulerPlan
planNumericEulerAngles(OpBuilder& builder, Location loc,
                       const Matrix2x2& matrix,
                       const CompilerTarget::SynthesisBasis& basis);

/// Combine adjacent Z steps across a known Z-commuting layer.
void mergeEulerZFrame(Unitary1QEulerPlan& earlier, Unitary1QEulerPlan& later);

/// Emit a prepared numeric Euler plan and return its phase correction.
[[nodiscard]] SynthesizedUnitary1Q
emitNumericEulerPlan(OpBuilder& builder, Location loc, Value qubit,
                     const Unitary1QEulerPlan& plan,
                     const CompilerTarget::SynthesisBasis& basis);

} // namespace mlir::qco::decomposition
