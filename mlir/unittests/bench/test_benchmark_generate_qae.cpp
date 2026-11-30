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
#include "bench/MLQAE.hpp"
#include "bench/QAE.hpp"
#include "bench/QAEProblem.hpp"
#include "mqt/bench/Generate.h"

#include "TestUtils.h"

#include "gtest/gtest.h"

#include "llvm/Support/Error.h"
#include "llvm/Support/LogicalResult.h"

namespace mqt::bench {

TEST(GenerateProgramTest, SamplesQAEStateBeforeAndAfterAmplification) {
  const QAEProblem problem{
      .goodStates = {"001", "100", "110"},
      .amplitude = 0.25,
  };
  test::expectSamplingMatchesReference(
      llvm::cantFail(IQAE::create({.problem = problem})));
  test::expectSamplingMatchesReference(
      llvm::cantFail(MLQAE::create({.problem = problem, .roundIndex = 0})));
}

TEST(GenerateProgramTest, PreservesQAEGroverPowersInJeff) {
  auto benchmark = llvm::cantFail(QAE::create({
      .problem = {.goodStates = {"0"}, .amplitude = 0.6},
      .precision = QAEOptions::MAX_PRECISION,
  }));
  auto program = generate(benchmark);
  ASSERT_TRUE(mlir::succeeded(program));
  EXPECT_LT(test::countOperations(program->module()), 200U);
  test::expectJeffRoundTrip(std::move(*program));
}
} // namespace mqt::bench
