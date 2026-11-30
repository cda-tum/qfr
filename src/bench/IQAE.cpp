/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "bench/IQAE.hpp"

#include "bench/Evaluation.hpp"
#include "bench/QAEProblem.hpp"

#include "EvaluationUtils.hpp"
#include "QAEUtils.hpp"

#include "llvm/Support/Error.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string_view>
#include <system_error>
#include <utility>

namespace mqt::bench {

IQAE::IQAE(IQAEOptions options)
    : options_(std::move(options)),
      output_{
          .name = "result",
          .width = options_.problem.goodStates.front().size(),
      } {}

llvm::Expected<IQAE> IQAE::create(IQAEOptions options) {
  if (auto error = detail::normalizeQAEProblem(options.problem)) {
    return error;
  }
  if (options.iterations > IQAEOptions::MAX_ITERATIONS) {
    return llvm::createStringError(
        std::errc::invalid_argument,
        "IQAE iterations must fit a signed 32-bit integer");
  }
  return IQAE(std::move(options));
}

const IQAEOptions& IQAE::options() const noexcept { return options_; }

const Output& IQAE::output() const noexcept { return output_; }

double IQAE::probability(std::string_view outcome) const {
  assert(outcome.size() == output_.width &&
         outcome.find_first_not_of("01") == std::string_view::npos);
  return detail::amplifiedOutcomeProbability(options_.problem,
                                             options_.iterations, outcome);
}

llvm::Expected<Evaluation> IQAE::evaluate(const Counts& counts) const {
  return detail::evaluate(*this, counts);
}

IQAEEstimation::IQAEEstimation(IQAE round, double epsilon, double logBound,
                               size_t maxBatches)
    : round_(std::move(round)), epsilon_(epsilon), logBound_(logBound),
      remaining_(maxBatches), high_(detail::HALF_PI) {}

llvm::Expected<IQAEEstimation> IQAEEstimation::create(QAEProblem problem,
                                                      double epsilon,
                                                      double confidence,
                                                      size_t maxBatches) {
  if (!std::isfinite(epsilon) || epsilon <= 0. || epsilon >= 0.5 ||
      !std::isfinite(confidence) || confidence <= 0. || confidence >= 1. ||
      maxBatches == 0) {
    return llvm::createStringError(
        std::errc::invalid_argument,
        "IQAE requires 0 < epsilon < 0.5, 0 < confidence < 1, and a positive "
        "batch budget");
  }
  // Budget one Hoeffding interval for every possible start and length of a
  // sequence of batches at a fixed power, including repeated looks at its
  // counts.
  const auto batches = static_cast<double>(maxBatches);
  const auto logBound = std::log(batches * (batches + 1.) / (1. - confidence));

  auto round = IQAE::create({.problem = std::move(problem)});
  if (!round) {
    return round.takeError();
  }
  return IQAEEstimation(std::move(*round), epsilon, logBound, maxBatches);
}

std::pair<double, double> IQAEEstimation::interval() const {
  return {detail::amplitudeAt(low_), detail::amplitudeAt(high_)};
}

std::optional<IQAE> IQAEEstimation::nextRound() const {
  if (remaining_ == 0) {
    return std::nullopt;
  }
  return round_;
}

llvm::Expected<std::pair<double, double>>
IQAEEstimation::observe(const Counts& counts) {
  if (remaining_ == 0) {
    return llvm::createStringError(std::errc::invalid_argument,
                                   "IQAE has no pending round");
  }
  auto shots = detail::validateCounts(counts, round_.output().width);
  if (!shots) {
    return shots.takeError();
  }
  if (batchSize_ != 0 && *shots != batchSize_) {
    return llvm::createStringError(
        std::errc::invalid_argument,
        "IQAE requires the same shot count in each batch");
  }
  if (*shots > std::numeric_limits<size_t>::max() - total_) {
    return llvm::createStringError(std::errc::value_too_large,
                                   "pooled IQAE shot count exceeds size_t");
  }
  const auto total = total_ + *shots;
  const auto good =
      good_ + detail::countGoodShots(round_.options().problem, counts);
  const auto fraction = static_cast<double>(good) / static_cast<double>(total);
  const auto radius = std::sqrt(logBound_ / (2. * static_cast<double>(total)));
  const auto frequency =
      (2 * static_cast<int64_t>(round_.options().iterations)) + 1;
  const auto unamplify = [&](double probability) {
    const auto angle = std::asin(std::sqrt(probability));
    const auto offset = lobe_ % 2 == 0 ? angle : detail::HALF_PI - angle;
    return ((static_cast<double>(lobe_) * detail::HALF_PI) + offset) /
           static_cast<double>(frequency);
  };
  const auto [lower, upper] = std::minmax({
      unamplify(std::max(0., fraction - radius)),
      unamplify(std::min(1., fraction + radius)),
  });
  const auto low = std::max(low_, lower);
  const auto high = std::min(high_, upper);
  if (low > high) {
    return llvm::createStringError(
        std::errc::invalid_argument,
        "IQAE observations give disjoint confidence intervals");
  }

  low_ = low;
  high_ = high;
  batchSize_ = *shots;
  --remaining_;
  const auto bounds = interval();
  if (bounds.second - bounds.first <= 2. * epsilon_) {
    remaining_ = 0;
    return bounds;
  }
  if (remaining_ == 0) {
    return llvm::createStringError(std::errc::result_out_of_range,
                                   "IQAE exhausted its batch budget before "
                                   "reaching the requested accuracy");
  }
  total_ = total;
  good_ = good;
  // Find the largest odd frequency that at least doubles the previous one
  // and keeps the amplified interval on one monotone branch of sin².
  constexpr auto maxFrequency =
      (2 * static_cast<int64_t>(IQAEOptions::MAX_ITERATIONS)) + 1;
  auto candidate = static_cast<int64_t>(std::min(
      static_cast<double>(maxFrequency), detail::HALF_PI / (high - low)));
  if (candidate % 2 == 0) {
    --candidate;
  }
  for (; candidate >= 2 * frequency; candidate -= 2) {
    const auto scale = static_cast<double>(candidate);
    const auto branch =
        static_cast<int64_t>(std::floor(scale * low / detail::HALF_PI));
    if (scale * high <= static_cast<double>(branch + 1) * detail::HALF_PI) {
      round_.options_.iterations = static_cast<size_t>(candidate / 2);
      lobe_ = branch;
      good_ = 0;
      total_ = 0;
      break;
    }
  }
  return bounds;
}

} // namespace mqt::bench
