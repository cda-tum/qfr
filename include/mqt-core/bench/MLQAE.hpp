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
#include <utility>
#include <vector>

namespace mqt::bench {

/// Parameters for one maximum-likelihood amplitude estimation round.
struct MLQAEOptions {
  static constexpr size_t MAX_ROUND = 30;
  QAEProblem problem;
  /// Zero-based round index. Round zero applies one Grover iteration and each
  /// subsequent round doubles it.
  size_t roundIndex;
};

/// A validated benchmark for one maximum-likelihood amplitude estimation round.
class MQT_CORE_BENCH_EXPORT MLQAE final {
public:
  [[nodiscard]] static llvm::Expected<MLQAE> create(MLQAEOptions options);
  [[nodiscard]] const MLQAEOptions& options() const noexcept;
  [[nodiscard]] const Output& output() const noexcept;
  /// Return the ideal probability of a big-endian outcome of output().width
  /// bits.
  [[nodiscard]] double probability(std::string_view outcome) const;
  /// Compare sampled outcomes with the ideal distribution.
  [[nodiscard]] llvm::Expected<Evaluation> evaluate(const Counts& counts) const;

  /// Fit counts paired with their rounds in any order. Supply each round of the
  /// same problem once, from zero through the last round. Several probabilities
  /// can maximize the joint likelihood.
  [[nodiscard]] static llvm::Expected<double>
  estimate(const std::vector<std::pair<MLQAE, Counts>>& batches);

private:
  explicit MLQAE(MLQAEOptions options);
  MLQAEOptions options_;
  Output output_;
};

} // namespace mqt::bench
