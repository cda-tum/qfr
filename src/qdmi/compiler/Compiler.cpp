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

#include "mqt/Compiler/Programs.h"
#include "mqt/Compiler/QDMIAdapter.h"
#include "qdmi/QDMI.hpp"
#include "qdmi/common/Common.hpp"

#include "qdmi/client.h"
#include "qdmi/constants.h"

#include "llvm/ADT/STLExtras.h"
#include "llvm/ADT/SmallVector.h"
#include "llvm/Support/Error.h"

#include <cstddef>
#include <cstdint>
#include <iterator>
#include <memory>
#include <new>
#include <optional>
#include <span>
#include <string>
#include <utility>

// These C entry points create and release the public opaque handles.
// NOLINTBEGIN(readability-identifier-naming, cppcoreguidelines-owning-memory)
struct MQT_CompilerImpl {
  qdmi::Device device;
};

struct MQT_ProgramImpl {
  qdmi::Device device;
  std::string storage;
  MQT_ProgramView view;
  llvm::SmallVector<size_t> bits;
};

struct MQT_JobsImpl {
  llvm::SmallVector<qdmi::Job, 1> jobs;
};

namespace {
/// Publish an owning handle only after construction succeeds.
template <class T, class Create>
int createHandle(T** out, Create create) noexcept {
  if (out == nullptr) {
    return QDMI_ERROR_INVALIDARGUMENT;
  }
  *out = nullptr;
  try {
    return create(*out);
  } catch (const std::bad_alloc&) {
    return QDMI_ERROR_OUTOFMEM;
  } catch (...) {
    return QDMI_ERROR_FATAL;
  }
}
} // namespace

int MQT_compiler_create(const char* deviceId, MQT_Compiler* compiler) {
  return createHandle(compiler, [&](MQT_Compiler& result) -> int {
    if (deviceId == nullptr) {
      return QDMI_ERROR_INVALIDARGUMENT;
    }
    auto device = qdmi::builtin_driver::openDevice(deviceId);
    if (!device) {
      return qdmi::toStatus(device.takeError());
    }
    result = new MQT_CompilerImpl{std::move(*device)};
    return QDMI_SUCCESS;
  });
}

void MQT_compiler_free(MQT_Compiler compiler) { delete compiler; }

QDMI_Device MQT_compiler_get_device(MQT_Compiler compiler) {
  return compiler->device;
}

int MQT_compiler_compile_openqasm(MQT_Compiler compiler, const char* source,
                                  size_t sourceSize,
                                  const QDMI_Program_Format* format,
                                  MQT_Program* program,
                                  void (*diagnostic)(const char*, void*),
                                  void* userData) {
  return createHandle(program, [&](MQT_Program& result) -> int {
    if (compiler == nullptr || source == nullptr || sourceSize == 0) {
      return QDMI_ERROR_INVALIDARGUMENT;
    }
    auto compiled = mlir::compileProgram(
        mlir::OpenQASMProgram{std::string(source, sourceSize)},
        compiler->device, format ? std::optional{*format} : std::nullopt);
    if (!compiled) {
      std::string message;
      const auto status = qdmi::toStatus(compiled.takeError(), message);
      if (diagnostic != nullptr) {
        diagnostic(message.c_str(), userData);
      }
      return status;
    }

    const auto selected = compiled->programFormat();
    const auto& layout = compiled->resultLayout();
    const auto width = layout ? layout->bits.size()
                              : compiled->resultWidth().value_or(SIZE_MAX);
    auto owner = std::make_unique<MQT_ProgramImpl>(
        compiler->device, std::move(*compiled).takePayload(), MQT_ProgramView{},
        llvm::SmallVector<size_t>{});
    auto bytes = qdmi::detail::programBytes(owner->storage, selected);
    if (!bytes) {
      return qdmi::toStatus(bytes.takeError());
    }
    if (layout) {
      llvm::transform(layout->bits, std::back_inserter(owner->bits),
                      [](auto bit) { return bit.value_or(SIZE_MAX); });
    }
    owner->view = {
        .format = selected,
        .payload = {.data = bytes->data(), .size = bytes->size()},
        .width = width,
        .rawWidth = layout ? layout->rawWidth : width,
        .rawBits = owner->bits.empty() ? nullptr : owner->bits.data(),
    };
    result = owner.release();
    return QDMI_SUCCESS;
  });
}

void MQT_program_free(MQT_Program program) { delete program; }

MQT_ProgramView MQT_program_get_view(MQT_Program program) {
  return program->view;
}

int MQT_compiler_prepare_jobs(MQT_Compiler compiler, size_t count,
                              const MQT_Program* programs, size_t shots,
                              const MQT_Bytes* custom, MQT_Jobs* jobs) {
  return createHandle(jobs, [&](MQT_Jobs& result) -> int {
    if (compiler == nullptr || count == 0 || programs == nullptr) {
      return QDMI_ERROR_INVALIDARGUMENT;
    }
    qdmi::JobParameters parameters{.shots = shots};
    if (custom != nullptr) {
      for (auto [slot, bytes] :
           llvm::zip_equal(parameters.custom,
                           std::span{custom, parameters.custom.size()})) {
        if ((bytes.data == nullptr) != (bytes.size == 0)) {
          return QDMI_ERROR_INVALIDARGUMENT;
        }
        if (bytes.data != nullptr) {
          slot =
              std::span{static_cast<const std::byte*>(bytes.data), bytes.size};
        }
      }
    }

    const std::span inputs(programs, count);
    if (inputs.front() == nullptr) {
      return QDMI_ERROR_INVALIDARGUMENT;
    }
    const auto format = inputs.front()->view.format;
    llvm::SmallVector<std::span<const std::byte>> payloads;
    for (const auto* program : inputs) {
      if (program == nullptr || program->device != compiler->device ||
          program->view.format != format) {
        return QDMI_ERROR_INVALIDARGUMENT;
      }
      payloads.push_back(std::as_bytes(
          std::span{program->storage.c_str(), program->view.payload.size}));
    }

    auto owner = std::make_unique<MQT_JobsImpl>();
    auto batch = compiler->device.tryPrepareJob(payloads, format, parameters);
    if (!batch) {
      return qdmi::toStatus(batch.takeError());
    }
    if (*batch) {
      owner->jobs.push_back(std::move(**batch));
    } else {
      if (count == 1) {
        return QDMI_ERROR_NOTSUPPORTED;
      }
      owner->jobs.reserve(count);
      for (const auto& payload : payloads) {
        auto job = compiler->device.tryPrepareJob(std::span{&payload, 1},
                                                  format, parameters);
        if (!job) {
          return qdmi::toStatus(job.takeError());
        }
        if (!*job) {
          return QDMI_ERROR_NOTSUPPORTED;
        }
        owner->jobs.push_back(std::move(**job));
      }
    }
    result = owner.release();
    return QDMI_SUCCESS;
  });
}

void MQT_jobs_free(MQT_Jobs jobs) { delete jobs; }

size_t MQT_jobs_size(MQT_Jobs jobs) { return jobs->jobs.size(); }

QDMI_Job MQT_jobs_get(MQT_Jobs jobs, size_t index) { return jobs->jobs[index]; }
// NOLINTEND(readability-identifier-naming, cppcoreguidelines-owning-memory)
