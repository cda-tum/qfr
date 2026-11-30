/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "qdmi/Compiler.h"
#include "qdmi/client.h"
#include "qdmi/constants.h"

#include <array>
#include <cstdint>
#include <gmock/gmock.h>
#include <gtest/gtest.h>
#include <span>
#include <string_view>

namespace {
TEST(CompilerC, PreparedJobsRetainTheirSession) {
  MQT_Compiler compiler = nullptr;
  ASSERT_EQ(MQT_compiler_create("mqt.ddsim.default", &compiler), QDMI_SUCCESS);
  constexpr std::string_view source =
      "OPENQASM 2.0; include \"qelib1.inc\"; qreg q[1]; creg c[2]; "
      "x q[0]; measure q[0] -> c[1];";
  MQT_Program program = nullptr;
  ASSERT_EQ(MQT_compiler_compile_openqasm(compiler, source.data(),
                                          source.size(), nullptr, &program,
                                          nullptr, nullptr),
            QDMI_SUCCESS);
  const auto view = MQT_program_get_view(program);
  ASSERT_NE(view.rawBits, nullptr);
  EXPECT_EQ(view.rawWidth, 1);
  EXPECT_THAT(std::span(view.rawBits, view.width),
              testing::ElementsAre(SIZE_MAX, 0));

  const std::array pair{program, program};
  MQT_Jobs jobs = nullptr;
  ASSERT_EQ(MQT_compiler_prepare_jobs(compiler, pair.size(), pair.data(), 1,
                                      nullptr, &jobs),
            QDMI_SUCCESS);
  MQT_program_free(program);
  MQT_compiler_free(compiler);
  ASSERT_EQ(MQT_jobs_size(jobs), 1);
  auto* job = MQT_jobs_get(jobs, 0);
  QDMI_Job_Status state{};
  ASSERT_EQ(QDMI_job_check(job, &state), QDMI_SUCCESS);
  EXPECT_EQ(state, QDMI_JOB_STATUS_CREATED);
  ASSERT_EQ(QDMI_job_submit(job), QDMI_SUCCESS);
  ASSERT_EQ(QDMI_job_wait(job, 30), QDMI_SUCCESS);
  std::array<char, 2> bits{};
  ASSERT_EQ(QDMI_job_get_results(job, 1, QDMI_JOB_RESULT_SHOTS, bits.size(),
                                 bits.data(), nullptr),
            QDMI_SUCCESS);
  MQT_jobs_free(jobs);
  EXPECT_EQ(bits.front(), '1');
}
} // namespace
