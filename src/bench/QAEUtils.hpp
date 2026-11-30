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

#include "bench/Evaluation.hpp"
#include "bench/QAEProblem.hpp"

#include "llvm/Support/Error.h"

#include <cmath>
#include <cstddef>
#include <numbers>
#include <string_view>

namespace mqt::bench::detail {

inline constexpr double HALF_PI = std::numbers::pi / 2.;
inline double amplitudeAt(double angle) {
  const auto sine = std::sin(angle);
  return sine * sine;
}

/// Validate the preparation and sort its good states for lookup.
llvm::Error normalizeQAEProblem(QAEProblem& problem);
double amplifiedOutcomeProbability(const QAEProblem& problem, size_t iterations,
                                   std::string_view outcome);
size_t countGoodShots(const QAEProblem& problem, const Counts& counts);
} // namespace mqt::bench::detail
