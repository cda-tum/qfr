/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "bench/QAE.hpp"

#include "bench/Evaluation.hpp"

#include "EvaluationUtils.hpp"
#include "QAEUtils.hpp"

#include "llvm/Support/Error.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numbers>
#include <string_view>
#include <system_error>
#include <utility>

namespace mqt::bench {

namespace {

double squared(double x) { return x * x; }

// Squared Fourier amplitude at a distance measured in phase bins.
double phasePeak(double peak, double bin, double bins) {
  const auto distance = std::remainder(peak - bin, bins);
  if (distance == 0.) {
    return 1.;
  }
  return squared(std::sin(std::numbers::pi * std::remainder(peak, 1.)) /
                 (bins * std::sin(std::numbers::pi * distance / bins)));
}

} // namespace

QAE::QAE(QAEOptions options)
    : options_(std::move(options)),
      output_{.name = "result", .width = options_.precision} {}

llvm::Expected<QAE> QAE::create(QAEOptions options) {
  if (auto error = detail::normalizeQAEProblem(options.problem)) {
    return error;
  }
  if (options.precision == 0 || options.precision > QAEOptions::MAX_PRECISION) {
    return llvm::createStringError(std::errc::invalid_argument,
                                   "QAE precision must be between 1 and 31");
  }
  return QAE(std::move(options));
}

const QAEOptions& QAE::options() const noexcept { return options_; }

const Output& QAE::output() const noexcept { return output_; }

double QAE::probability(std::string_view outcome) const {
  assert(outcome.size() == output_.width &&
         outcome.find_first_not_of("01") == std::string_view::npos);
  const auto amplitude = options_.problem.amplitude;
  // Work with the smaller class probability to retain precision near either
  // endpoint.
  const auto reflected = amplitude > 0.5;
  const auto theta =
      std::asin(std::sqrt(reflected ? 1. - amplitude : amplitude));

  const auto bins = uint64_t{1} << options_.precision;
  const auto index =
      *detail::parseBinaryValue(outcome) ^ (reflected ? bins / 2 : 0);
  const auto scale = static_cast<double>(bins);
  const auto peak =
      amplitude == 0.5 ? scale / 4. : scale * (theta / std::numbers::pi);
  return 0.5 * (phasePeak(peak, static_cast<double>(index), scale) +
                phasePeak(peak, -static_cast<double>(index), scale));
}

llvm::Expected<QAEEvaluation> QAE::evaluate(const Counts& counts) const {
  auto scores = detail::evaluate(*this, counts);
  if (!scores) {
    return scores.takeError();
  }
  const auto bins = uint64_t{1} << options_.precision;
  std::map<uint64_t, size_t> folded;
  for (const auto& [outcome, count] : counts) {
    const auto index = *detail::parseBinaryValue(outcome);
    folded[std::min(index, bins - index)] += count;
  }
  const auto peak = std::ranges::max_element(
      folded, {}, [](const auto& bin) { return bin.second; });
  return QAEEvaluation{
      *scores,
      detail::amplitudeAt(std::numbers::pi * static_cast<double>(peak->first) /
                          static_cast<double>(bins)),
  };
}

} // namespace mqt::bench
