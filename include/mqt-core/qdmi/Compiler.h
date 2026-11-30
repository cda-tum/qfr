/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

/// @file Compiler.h
/// MQT Core compiler C interface for QDMI devices.
///
/// Creation, compilation, and preparation return QDMI status codes.
/// Accessors take live, non-null handles. Free functions accept null.
/// Use the builtin QDMI driver from the same MQT Core installation for all
/// operations on borrowed native handles.

#pragma once

#include "qdmi/client.h"
#include "qdmi/mqt_core_compiler_export.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// NOLINTBEGIN(readability-identifier-naming)
typedef struct MQT_CompilerImpl* MQT_Compiler;
typedef struct MQT_ProgramImpl* MQT_Program;
typedef struct MQT_JobsImpl* MQT_Jobs;

typedef struct MQT_Bytes {
  const void* data;
  size_t size;
} MQT_Bytes;

/// Open a compiler session for a stable device ID registered with the builtin
/// QDMI driver. On failure the output handle is null.
MQT_CORE_COMPILER_EXPORT int MQT_compiler_create(const char* deviceId,
                                                 MQT_Compiler* compiler);
MQT_CORE_COMPILER_EXPORT void MQT_compiler_free(MQT_Compiler compiler);
/// Borrow the native device until the compiler is freed.
MQT_CORE_COMPILER_EXPORT QDMI_Device
MQT_compiler_get_device(MQT_Compiler compiler);

/// Compile sourceSize bytes of OpenQASM, excluding its terminating NUL.
/// A null format selects an executable
/// device format. On compilation failure, a supplied callback receives the
/// diagnostic for the duration of the callback, and the output program is null.
MQT_CORE_COMPILER_EXPORT int MQT_compiler_compile_openqasm(
    MQT_Compiler compiler, const char* source, size_t sourceSize,
    const QDMI_Program_Format* format, MQT_Program* program,
    void (*diagnostic)(const char*, void*), void* userData);
MQT_CORE_COMPILER_EXPORT void MQT_program_free(MQT_Program program);

/// Borrow the serialized payload and readout mapping until the program is
/// freed. Text payloads include their terminating NUL. Widths are SIZE_MAX
/// when unknown. rawBits[i] identifies the raw bit for logical bit i, where
/// bit zero is least significant and SIZE_MAX supplies zero. Null rawBits
/// denotes an identity mapping.
typedef struct MQT_ProgramView {
  QDMI_Program_Format format;
  MQT_Bytes payload;
  size_t width;
  size_t rawWidth;
  const size_t* rawBits;
} MQT_ProgramView;
MQT_CORE_COMPILER_EXPORT MQT_ProgramView
MQT_program_get_view(MQT_Program program);

/// Prepare programs from this compiler in input order for the specified shot
/// count. All must use the same format. If the device declines the batch,
/// prepare one job per program. An optional array of five byte spans supplies
/// CUSTOM1 through CUSTOM5. Use {NULL, 0} for unset parameters.
/// A successful group contains one job or count jobs in program order.
/// On error the output is null. A successful group owns its jobs and session
/// independently of the compiler and programs. Submit jobs with
/// QDMI_job_submit.
MQT_CORE_COMPILER_EXPORT int
MQT_compiler_prepare_jobs(MQT_Compiler compiler, size_t count,
                          const MQT_Program* programs, size_t shots,
                          const MQT_Bytes* custom, MQT_Jobs* jobs);
MQT_CORE_COMPILER_EXPORT void MQT_jobs_free(MQT_Jobs jobs);
MQT_CORE_COMPILER_EXPORT size_t MQT_jobs_size(MQT_Jobs jobs);
/// Borrow the job at a zero-based index below MQT_jobs_size until the group
/// is freed. Use the QDMI client interface to submit it and read its results.
MQT_CORE_COMPILER_EXPORT QDMI_Job MQT_jobs_get(MQT_Jobs jobs, size_t index);
// NOLINTEND(readability-identifier-naming)

#ifdef __cplusplus
}
#endif
