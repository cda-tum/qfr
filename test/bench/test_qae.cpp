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
#include "bench/JSON.hpp"
#include "bench/MLQAE.hpp"
#include "bench/QAE.hpp"
#include "bench/QAEProblem.hpp"

#include "JSONTestUtils.hpp"

#include "gtest/gtest.h"

#include "llvm/Support/Error.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace mqt::bench {
namespace {

QAEProblem problem() { return {.goodStates = {"10", "01"}, .amplitude = 0.25}; }

MLQAE makeRound(size_t index, QAEProblem preparation = problem()) {
  return llvm::cantFail(
      MLQAE::create({.problem = std::move(preparation), .roundIndex = index}));
}
} // namespace

TEST(QAE, ScoresBothGroverEigenphasesAndAmplifiedData) {
  const auto phase =
      llvm::cantFail(QAE::create({.problem = problem(), .precision = 2}));
  EXPECT_NEAR(phase.probability("00"), 3. / 16., 1e-14);
  EXPECT_NEAR(phase.probability("01"), 3. / 8., 1e-14);
  EXPECT_NEAR(phase.probability("10"), 1. / 16., 1e-14);
  EXPECT_NEAR(phase.probability("11"), 3. / 8., 1e-14);
  // A single query bit measures a Bernoulli variable with probability a.
  const auto tiny = llvm::cantFail(QAE::create({
      .problem = {.goodStates = {"0"}, .amplitude = 1e-34},
      .precision = 1,
  }));
  EXPECT_NEAR(tiny.probability("1"), 1e-34, 1e-49);
  const auto amplified =
      llvm::cantFail(MLQAE::create({.problem = problem(), .roundIndex = 0}));
  EXPECT_NEAR(amplified.probability("01"), 0.5, 1e-14);
  EXPECT_NEAR(llvm::cantFail(amplified.evaluate({{"01", 17}, {"10", 17}}))
                  .totalVariationDistance,
              0., 1e-14);
  for (const auto amplitude : {0., 1.}) {
    const auto exact = llvm::cantFail(QAE::create({
        .problem = {.goodStates = {"0"}, .amplitude = amplitude},
        .precision = 3,
    }));
    EXPECT_DOUBLE_EQ(exact.probability(amplitude == 0. ? "000" : "100"), 1.);
  }
}

TEST(QAE, CanonicalizesTheGoodSetAndDistinguishesExperimentPowers) {
  const auto parsed = llvm::cantFail(iqaeFromInstanceSpecificationJSON(
      R"({"schema_version":1,"benchmark":"iqae","parameters":{"good_states":["10","01"],"amplitude":0.25}})"));
  const auto sorted = llvm::cantFail(IQAE::create({
      .problem = {.goodStates = {"01", "10"}, .amplitude = 0.25},
  }));
  EXPECT_EQ(caseId(parsed), caseId(sorted));
  EXPECT_NE(caseId(parsed), caseId(llvm::cantFail(IQAE::create(
                                {.problem = problem(), .iterations = 1}))));
  EXPECT_EQ(toManifestJSON(
                llvm::cantFail(iqaeFromManifestJSON(toManifestJSON(parsed)))),
            toManifestJSON(sorted));
}

TEST(QAE, RejectsInvalidProblemsAndRoundParameters) {
  for (const auto& states : std::vector<std::vector<std::string>>{
           {},
           {""},
           {"1", "00"},
           {"x"},
           {"01", "01"},
           {"0", "1"},
           {std::string(QAEProblem::MAX_QUBITS + 1, '0')},
       }) {
    test::expectError(QAE::create({
                          .problem = {.goodStates = states, .amplitude = 0.4},
                          .precision = 1,
                      }),
                      std::errc::invalid_argument);
  }
  for (const auto amplitude :
       {-0.1, 1.1, std::numeric_limits<double>::quiet_NaN()}) {
    test::expectError(
        QAE::create({
            .problem = {.goodStates = {"0"}, .amplitude = amplitude},
            .precision = 1,
        }),
        std::errc::invalid_argument);
  }
  for (const auto precision : {0U, 32U}) {
    test::expectError(
        QAE::create({.problem = problem(), .precision = precision}),
        std::errc::invalid_argument);
  }
  test::expectError(MLQAE::create({
                        .problem = problem(),
                        .roundIndex = MLQAEOptions::MAX_ROUND + 1,
                    }),
                    std::errc::invalid_argument);
  test::expectError(IQAE::create({
                        .problem = problem(),
                        .iterations = IQAEOptions::MAX_ITERATIONS + 1,
                    }),
                    std::errc::invalid_argument);
}

TEST(QAE, ScoresSparseWideStates) {
  const std::string good(QAEProblem::MAX_QUBITS, '1');
  const auto round = llvm::cantFail(
      IQAE::create({.problem = {.goodStates = {good}, .amplitude = 0.25}}));
  EXPECT_DOUBLE_EQ(round.probability(good), 0.25);
  EXPECT_DOUBLE_EQ(round.probability(std::string(good.size(), '0')),
                   std::ldexp(0.75, -static_cast<int>(good.size())));
}

TEST(QAE, EstimatesFromMeasurementCounts) {
  const auto phase =
      llvm::cantFail(QAE::create({.problem = problem(), .precision = 3}));
  const auto estimate =
      llvm::cantFail(phase.evaluate({{"001", 5}, {"111", 5}, {"100", 9}}))
          .estimate;
  EXPECT_NEAR(estimate, (2. - std::sqrt(2.)) / 4., 1e-14);
  // Supply data for a different probability to detect use of the preparation
  // parameter.
  constexpr double measured = 0.78;
  const auto countsAt = [&](size_t power) {
    const auto angle = ((2. * static_cast<double>(power)) + 1.) *
                       std::asin(std::sqrt(measured));
    const auto good =
        static_cast<size_t>(std::round(4096. * std::pow(std::sin(angle), 2)));
    return Counts{
        {"01", good / 2},
        {"10", good - (good / 2)},
        {"00", 4096 - good},
    };
  };
  EXPECT_NEAR(llvm::cantFail(MLQAE::estimate({{makeRound(2), countsAt(4)},
                                              {makeRound(0), countsAt(1)},
                                              {makeRound(1), countsAt(2)}})),
              measured, 1e-4);
  auto estimation =
      llvm::cantFail(IQAEEstimation::create(problem(), 0.001, 0.99, 50));
  size_t lastPower = 0;
  ASSERT_EQ(estimation.nextRound()->options().iterations, 0U);
  while (const auto round = estimation.nextRound()) {
    lastPower = round->options().iterations;
    llvm::cantFail(estimation.observe(countsAt(lastPower)));
  }
  EXPECT_GT(lastPower, 0U);
  const auto [low, high] = estimation.interval();
  EXPECT_LE(low, measured);
  EXPECT_GE(high, measured);
  EXPECT_LE(high - low, 0.002);
}

TEST(QAE, ReportsExhaustedBudgetAndInvalidCounts) {
  auto estimation =
      llvm::cantFail(IQAEEstimation::create(problem(), 0.01, 0.95, 1));
  test::expectError(estimation.observe({{"1", 1}}),
                    std::errc::invalid_argument);
  EXPECT_TRUE(estimation.nextRound());
  test::expectError(estimation.observe({{"01", 1}}),
                    std::errc::result_out_of_range);
  EXPECT_FALSE(estimation.nextRound());
  test::expectError(MLQAE::estimate({{makeRound(0), {{"1", 1}}}}),
                    std::errc::invalid_argument);
}

TEST(MLQAE, RequiresConsecutiveRoundsOfTheSameProblem) {
  const Counts counts{{"01", 1}};
  const auto first = makeRound(0);
  test::expectError(MLQAE::estimate({}), std::errc::invalid_argument);
  test::expectError(MLQAE::estimate({{first, counts}, {first, counts}}),
                    std::errc::invalid_argument);
  test::expectError(MLQAE::estimate({{first, counts}, {makeRound(2), counts}}),
                    std::errc::invalid_argument);
  for (auto other : {
           QAEProblem{.goodStates = {"01"}, .amplitude = 0.25},
           QAEProblem{.goodStates = {"10", "01"}, .amplitude = 0.5},
       }) {
    test::expectError(
        MLQAE::estimate(
            {{first, counts}, {makeRound(1, std::move(other)), counts}}),
        std::errc::invalid_argument);
  }
}
} // namespace mqt::bench
