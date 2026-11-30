/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "bench/MLQAE.hpp"

#include "bench/Evaluation.hpp"
#include "bench/QAEProblem.hpp"

#include "EvaluationUtils.hpp"
#include "QAEUtils.hpp"

#include "llvm/Support/Error.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace mqt::bench {

MLQAE::MLQAE(MLQAEOptions options)
    : options_(std::move(options)),
      output_{
          .name = "result",
          .width = options_.problem.goodStates.front().size(),
      } {}

llvm::Expected<MLQAE> MLQAE::create(MLQAEOptions options) {
  if (auto error = detail::normalizeQAEProblem(options.problem)) {
    return error;
  }
  if (options.roundIndex > MLQAEOptions::MAX_ROUND) {
    return llvm::createStringError(std::errc::invalid_argument,
                                   "MLQAE round must be between 0 and 30");
  }
  return MLQAE(std::move(options));
}

const MLQAEOptions& MLQAE::options() const noexcept { return options_; }

const Output& MLQAE::output() const noexcept { return output_; }

double MLQAE::probability(std::string_view outcome) const {
  assert(outcome.size() == output_.width &&
         outcome.find_first_not_of("01") == std::string_view::npos);
  return detail::amplifiedOutcomeProbability(
      options_.problem, size_t{1} << options_.roundIndex, outcome);
}

llvm::Expected<Evaluation> MLQAE::evaluate(const Counts& counts) const {
  return detail::evaluate(*this, counts);
}

namespace {

struct LikelihoodTerm {
  double frequency = 0.;
  size_t good = 0;
  size_t total = 0;
  // Next multiple of π/2 in this term's amplified angle.
  size_t boundary = 1;
};

double fitLikelihood(std::vector<LikelihoodTerm>& terms) {
  if (std::ranges::all_of(terms, [](const auto& t) { return t.good == 0; })) {
    return 0.;
  }
  if (std::ranges::all_of(terms,
                          [](const auto& t) { return t.good == t.total; })) {
    return 1.;
  }
  double bestScore = -std::numeric_limits<double>::infinity();
  double bestAngle = 0.;
  double left = 0.;
  while (left < 1.) {
    double right = 1.;
    for (const auto& t : terms) {
      right = std::min(right, static_cast<double>(t.boundary) / t.frequency);
    }
    // Between consecutive zeros of sine and cosine the joint log likelihood
    // is concave. Its decreasing derivative locates the maximum on this
    // interval.
    double low = left;
    double high = right;
    for (size_t step = 0; step < std::numeric_limits<double>::digits; ++step) {
      const auto mid = std::midpoint(low, high);
      if (mid == low || mid == high) {
        break;
      }
      double slope = 0.;
      for (const auto& t : terms) {
        const auto tangent =
            std::tan(detail::HALF_PI * std::remainder(mid * t.frequency, 2.));
        if (t.good != 0) {
          slope += t.frequency * static_cast<double>(t.good) / tangent;
        }
        if (t.total != t.good) {
          slope -=
              t.frequency * static_cast<double>(t.total - t.good) * tangent;
        }
      }
      if (slope > 0.) {
        low = mid;
      } else {
        high = mid;
      }
    }
    const auto candidate = std::midpoint(low, high);
    double score = 0.;
    for (auto& t : terms) {
      const auto angle =
          detail::HALF_PI * std::remainder(candidate * t.frequency, 2.);
      if (t.good != 0) {
        score +=
            static_cast<double>(t.good) * std::log(std::abs(std::sin(angle)));
      }
      if (t.good != t.total) {
        score += static_cast<double>(t.total - t.good) *
                 std::log(std::abs(std::cos(angle)));
      }
      if (static_cast<double>(t.boundary) / t.frequency == right) {
        ++t.boundary;
      }
    }
    if (score > bestScore) {
      bestScore = score;
      bestAngle = candidate;
    }
    left = right;
  }
  return detail::amplitudeAt(detail::HALF_PI * bestAngle);
}

} // namespace

llvm::Expected<double>
MLQAE::estimate(const std::vector<std::pair<MLQAE, Counts>>& batches) {
  if (batches.empty() || batches.size() > MLQAEOptions::MAX_ROUND + 1) {
    return llvm::createStringError(
        std::errc::invalid_argument,
        "MLQAE requires counts for 1 through 31 rounds");
  }
  const auto& problem = batches.front().first.options_.problem;
  std::vector<LikelihoodTerm> terms(batches.size());
  for (const auto& [round, counts] : batches) {
    const auto& [preparation, index] = round.options_;
    if (preparation.amplitude != problem.amplitude ||
        preparation.goodStates != problem.goodStates) {
      return llvm::createStringError(std::errc::invalid_argument,
                                     "MLQAE rounds must use the same problem");
    }
    if (index >= terms.size()) {
      return llvm::createStringError(
          std::errc::invalid_argument,
          "MLQAE rounds must be consecutive from zero");
    }
    if (terms[index].total != 0) {
      return llvm::createStringError(std::errc::invalid_argument,
                                     "duplicate MLQAE round index");
    }
    auto shots = detail::validateCounts(counts, round.output_.width);
    if (!shots) {
      return shots.takeError();
    }
    terms[index] = {
        .frequency = static_cast<double>((size_t{2} << index) + 1),
        .good = detail::countGoodShots(problem, counts),
        .total = *shots,
    };
  }
  return fitLikelihood(terms);
}

} // namespace mqt::bench
