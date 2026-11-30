/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "bench/Evaluation.hpp"
#include "bench/QAE.hpp"

#include "EvaluationUtils.hpp"

#include "llvm/Support/Error.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
#include <system_error>
#include <utility>
#include <vector>

namespace mqt::bench {
namespace {

constexpr double HALF_PI = std::numbers::pi / 2.;

struct Sample {
  QAE experiment;
  Counts counts;
  size_t shots;
};

llvm::Expected<Sample> sampleExperiment(QAEOptions options, QAERun run) {
  auto experiment = QAE::create(std::move(options));
  if (!experiment) {
    return experiment.takeError();
  }
  if (!run) {
    return llvm::createStringError(std::errc::invalid_argument,
                                   "QAE requires an execution callback");
  }
  auto counts = run(*experiment);
  if (!counts) {
    return counts.takeError();
  }
  auto total = detail::validateCounts(*counts, experiment->output().width);
  if (!total) {
    return total.takeError();
  }
  return Sample{std::move(*experiment), std::move(*counts), *total};
}

struct AmplificationCounts {
  size_t good;
  size_t total;
};

llvm::Expected<AmplificationCounts> samplePower(const QAEProblem& problem,
                                                size_t iterations, QAERun run) {
  auto sample =
      sampleExperiment({.problem = problem, .iterations = iterations}, run);
  if (!sample) {
    return sample.takeError();
  }
  const auto& states = sample->experiment.options().problem.goodStates;
  size_t good = 0;
  for (const auto& [bits, count] : sample->counts) {
    if (std::ranges::binary_search(states, bits)) {
      good += count;
    }
  }
  return AmplificationCounts{.good = good, .total = sample->shots};
}

struct LikelihoodTerm {
  double frequency;
  AmplificationCounts counts;
  // Next multiple of π/2 in this term's amplified angle.
  size_t boundary = 1;
};

double amplitudeAt(double angle) {
  const auto sine = std::sin(angle);
  return sine * sine;
}

double fitLikelihood(std::vector<LikelihoodTerm>& terms) {
  if (std::ranges::all_of(terms,
                          [](const auto& t) { return t.counts.good == 0; })) {
    return 0.;
  }
  if (std::ranges::all_of(terms, [](const auto& t) {
        return t.counts.good == t.counts.total;
      })) {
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
            std::tan(HALF_PI * std::remainder(mid * t.frequency, 2.));
        if (t.counts.good != 0) {
          slope += t.frequency * static_cast<double>(t.counts.good) / tangent;
        }
        if (t.counts.total != t.counts.good) {
          slope -= t.frequency *
                   static_cast<double>(t.counts.total - t.counts.good) *
                   tangent;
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
      const auto angle = HALF_PI * std::remainder(candidate * t.frequency, 2.);
      if (t.counts.good != 0) {
        score += static_cast<double>(t.counts.good) *
                 std::log(std::abs(std::sin(angle)));
      }
      if (t.counts.good != t.counts.total) {
        score += static_cast<double>(t.counts.total - t.counts.good) *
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
  return amplitudeAt(HALF_PI * bestAngle);
}

} // namespace

llvm::Expected<double> phaseEstimation(const QAEProblem& problem,
                                       size_t precision, QAERun run) {
  auto sample =
      sampleExperiment({.problem = problem, .precision = precision}, run);
  if (!sample) {
    return sample.takeError();
  }
  const auto bins = uint64_t{1} << precision;
  std::map<uint64_t, size_t> folded;
  for (const auto& [outcome, count] : sample->counts) {
    const auto index = *detail::parseBinaryValue(outcome);
    folded[std::min(index, bins - index)] += count;
  }
  const auto peak = std::ranges::max_element(
      folded, {}, [](const auto& bin) { return bin.second; });
  return amplitudeAt(std::numbers::pi * static_cast<double>(peak->first) /
                     static_cast<double>(bins));
}

llvm::Expected<double> maximumLikelihood(const QAEProblem& problem,
                                         size_t rounds, QAERun run) {
  if (rounds == 0 || rounds > QAEOptions::MAX_PRECISION) {
    return llvm::createStringError(std::errc::invalid_argument,
                                   "QAE rounds must be between 1 and 31");
  }
  std::vector<LikelihoodTerm> terms;
  for (size_t round = 0; round < rounds; ++round) {
    const auto power = size_t{1} << round;
    auto counts = samplePower(problem, power, run);
    if (!counts) {
      return counts.takeError();
    }
    terms.push_back({
        .frequency = (2. * static_cast<double>(power)) + 1.,
        .counts = *counts,
    });
  }
  return fitLikelihood(terms);
}

llvm::Expected<std::pair<double, double>>
iterativeAmplitudeEstimation(const QAEProblem& problem, double epsilon,
                             double confidence, size_t maxBatches, QAERun run) {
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
  double low = 0.;
  double high = HALF_PI;
  int64_t frequency = 1;
  int64_t lobe = 0;
  AmplificationCounts pooled{};
  std::optional<size_t> batchSize;
  for (size_t batch = 0; batch < maxBatches; ++batch) {
    // Find the largest odd frequency that at least doubles the previous one
    // and keeps the amplified interval on one monotone branch of sin².
    constexpr auto maxFrequency =
        (2 * static_cast<int64_t>(QAEOptions::MAX_ITERATIONS)) + 1;
    auto candidate = static_cast<int64_t>(
        std::min(static_cast<double>(maxFrequency), HALF_PI / (high - low)));
    if (candidate % 2 == 0) {
      --candidate;
    }
    for (; candidate >= 2 * frequency; candidate -= 2) {
      const auto scale = static_cast<double>(candidate);
      const auto branch =
          static_cast<int64_t>(std::floor(scale * low / HALF_PI));
      if (scale * high <= static_cast<double>(branch + 1) * HALF_PI) {
        frequency = candidate;
        lobe = branch;
        pooled = {};
        break;
      }
    }
    auto counts = samplePower(problem, static_cast<size_t>(frequency / 2), run);
    if (!counts) {
      return counts.takeError();
    }
    if (batchSize && *batchSize != counts->total) {
      return llvm::createStringError(
          std::errc::invalid_argument,
          "IQAE requires the same shot count in each batch");
    }
    batchSize = counts->total;
    if (counts->total > std::numeric_limits<size_t>::max() - pooled.total) {
      return llvm::createStringError(std::errc::value_too_large,
                                     "pooled IQAE shot count exceeds size_t");
    }
    pooled.good += counts->good;
    pooled.total += counts->total;
    const auto shots = static_cast<double>(pooled.total);
    const auto fraction = static_cast<double>(pooled.good) / shots;
    const auto radius = std::sqrt(logBound / (2. * shots));
    const auto unamplify = [&](double probability) {
      const auto angle = std::asin(std::sqrt(probability));
      const auto offset = lobe % 2 == 0 ? angle : HALF_PI - angle;
      return ((static_cast<double>(lobe) * HALF_PI) + offset) /
             static_cast<double>(frequency);
    };
    const auto [lower, upper] = std::minmax({
        unamplify(std::max(0., fraction - radius)),
        unamplify(std::min(1., fraction + radius)),
    });
    low = std::max(low, lower);
    high = std::min(high, upper);
    if (low > high) {
      return llvm::createStringError(
          std::errc::invalid_argument,
          "IQAE observations give disjoint confidence intervals");
    }
    const std::pair bounds{amplitudeAt(low), amplitudeAt(high)};
    if (bounds.second - bounds.first <= 2. * epsilon) {
      return bounds;
    }
  }
  return llvm::createStringError(
      std::errc::result_out_of_range,
      "IQAE exhausted its batch budget before reaching the requested accuracy");
}

} // namespace mqt::bench
