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
#include "bench/mqt_core_bench_export.h"

#include "llvm/Support/Error.h"

#include <cstddef>
#include <string_view>

namespace mqt::bench {

/// Parameters for canonical quantum amplitude estimation.
struct QAEOptions {
  static constexpr size_t MAX_PRECISION = 31;
  QAEProblem problem;
  /// Number of measured phase bits, from 1 through 31.
  size_t precision;
};

/// Reference scores and the probability estimated from the measured phase bins.
struct QAEEvaluation : Evaluation {
  /// Probability from the most frequent pair of opposite phase bins.
  double estimate;
};

/// A validated benchmark for canonical quantum amplitude estimation.
class MQT_CORE_BENCH_EXPORT QAE final {
public:
  [[nodiscard]] static llvm::Expected<QAE> create(QAEOptions options);
  [[nodiscard]] const QAEOptions& options() const noexcept;
  [[nodiscard]] const Output& output() const noexcept;
  /// Return the ideal probability of a big-endian outcome of output().width
  /// bits.
  [[nodiscard]] double probability(std::string_view outcome) const;
  /// Decode the probability estimate and compare the counts with the reference.
  [[nodiscard]] llvm::Expected<QAEEvaluation>
  evaluate(const Counts& counts) const;

private:
  explicit QAE(QAEOptions options);
  QAEOptions options_;
  Output output_;
};

} // namespace mqt::bench
