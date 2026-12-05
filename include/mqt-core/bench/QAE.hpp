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
#include "bench/mqt_core_bench_export.h"

#include "llvm/Support/Error.h"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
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

/// Amplitude estimation method used for one circuit.
enum class QAEMethod : uint8_t { Canonical, MaximumLikelihood, Iterative };

/// Parameters for one amplitude estimation circuit.
struct QAEOptions {
  static constexpr size_t MAX_PRECISION = 31;
  static constexpr size_t MAX_ROUND = 30;
  static constexpr size_t MAX_ITERATIONS = std::numeric_limits<int32_t>::max();
  QAEProblem problem;
  QAEMethod method = QAEMethod::Canonical;
  /// Number of measured phase bits for canonical QAE.
  std::optional<size_t> precision = std::nullopt;
  /// Zero-based maximum-likelihood round. Round zero applies one Grover
  /// iteration.
  std::optional<size_t> roundIndex = std::nullopt;
  /// Number of Grover iterations for iterative QAE. Defaults to zero.
  std::optional<size_t> iterations = std::nullopt;
};

/// Reference scores and the probability estimated from the measured phase bins.
struct QAEEvaluation : Evaluation {
  /// Probability decoded from phase bins, present only for canonical QAE.
  std::optional<double> estimate;
};

/// A validated amplitude estimation circuit.
class MQT_CORE_BENCH_EXPORT QAE final {
public:
  [[nodiscard]] static llvm::Expected<QAE> create(QAEOptions options);
  [[nodiscard]] const QAEOptions& options() const noexcept;
  [[nodiscard]] const Output& output() const noexcept;
  /// Grover iterations for an amplification round, or no value for canonical
  /// QAE.
  [[nodiscard]] std::optional<size_t> groverIterations() const noexcept;
  /// Return the ideal probability of a big-endian outcome of output().width
  /// bits.
  [[nodiscard]] double probability(std::string_view outcome) const;
  /// Score the measured counts and decode the estimate for canonical QAE.
  [[nodiscard]] llvm::Expected<QAEEvaluation>
  evaluate(const Counts& counts) const;

  /// Fit counts paired with their maximum-likelihood rounds in any order.
  /// Supply each round of the same problem once, from zero through the last
  /// round. Several probabilities can maximize the joint likelihood.
  [[nodiscard]] static llvm::Expected<double>
  estimateMaximumLikelihood(const std::vector<std::pair<QAE, Counts>>& batches);

private:
  friend class IQAEEstimation;
  explicit QAE(QAEOptions options);
  QAEOptions options_;
  Output output_;
};

/// Select iterative QAE rounds from independent, equal-size batches of
/// measurements.
class MQT_CORE_BENCH_EXPORT IQAEEstimation final {
public:
  [[nodiscard]] static llvm::Expected<IQAEEstimation>
  create(QAEProblem problem, double epsilon, double confidence = 0.95,
         size_t maxBatches = 100);
  /// Return the next circuit, or no circuit once estimation has ended.
  [[nodiscard]] std::optional<QAE> nextRound() const;
  /// Consume counts from the current round and update the confidence interval.
  [[nodiscard]] llvm::Expected<std::pair<double, double>>
  observe(const Counts& counts);
  /// Current lower and upper bounds on the good-state probability.
  [[nodiscard]] std::pair<double, double> interval() const;

private:
  IQAEEstimation(QAE round, double epsilon, double logBound, size_t maxBatches);
  QAE round_;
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
