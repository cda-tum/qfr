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
#include <cstdint>
#include <limits>
#include <optional>
#include <string_view>
#include <utility>

namespace mqt::bench {

/// Parameters for one iterative amplitude estimation round.
struct IQAEOptions {
  static constexpr size_t MAX_ITERATIONS = std::numeric_limits<int32_t>::max();
  QAEProblem problem;
  /// Number of Grover iterations before measuring the data register.
  size_t iterations = 0;
};

/// A validated benchmark for one iterative amplitude estimation round.
class MQT_CORE_BENCH_EXPORT IQAE final {
public:
  [[nodiscard]] static llvm::Expected<IQAE> create(IQAEOptions options);
  [[nodiscard]] const IQAEOptions& options() const noexcept;
  [[nodiscard]] const Output& output() const noexcept;
  /// Return the ideal probability of a big-endian outcome of output().width
  /// bits.
  [[nodiscard]] double probability(std::string_view outcome) const;
  /// Compare sampled outcomes with the ideal distribution.
  [[nodiscard]] llvm::Expected<Evaluation> evaluate(const Counts& counts) const;

private:
  friend class IQAEEstimation;
  explicit IQAE(IQAEOptions options);
  IQAEOptions options_;
  Output output_;
};

/// Select IQAE rounds from independent, equal-size batches of measurements.
class MQT_CORE_BENCH_EXPORT IQAEEstimation final {
public:
  [[nodiscard]] static llvm::Expected<IQAEEstimation>
  create(QAEProblem problem, double epsilon, double confidence = 0.95,
         size_t maxBatches = 100);
  /// Return the next circuit, or no circuit after success or budget exhaustion.
  [[nodiscard]] std::optional<IQAE> nextRound() const;
  /// Consume counts from the current round and update the confidence interval.
  [[nodiscard]] llvm::Expected<std::pair<double, double>>
  observe(const Counts& counts);
  /// Current lower and upper bounds on the good-state probability.
  [[nodiscard]] std::pair<double, double> interval() const;

private:
  IQAEEstimation(IQAE round, double epsilon, double logBound,
                 size_t maxBatches);
  IQAE round_;
  double epsilon_;
  double logBound_;
  size_t remaining_;
  double low_ = 0.;
  double high_;
  int64_t lobe_ = 0;
  size_t good_ = 0;
  size_t total_ = 0;
  size_t batchSize_ = 0;
};

} // namespace mqt::bench
