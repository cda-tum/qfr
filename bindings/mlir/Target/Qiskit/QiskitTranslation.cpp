/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "QiskitTranslation.h"

#include "mqt/Compiler/Target.h"
#include "mqt/Compiler/TargetEnvironment.h"

#include "llvm/ADT/ArrayRef.h"
#include "llvm/ADT/STLFunctionalExtras.h"
#include "llvm/ADT/StringRef.h"
#include "llvm/ADT/StringSet.h"
#include "llvm/Support/ErrorHandling.h"
#include "llvm/Support/JSON.h"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace mqt::bindings::qiskit {

mlir::CompilerTarget::OperationMatch findNativeGate(
    const mlir::CompilerTarget& target, llvm::StringRef base,
    llvm::StringRef concreteName,
    llvm::ArrayRef<mlir::CompilerTarget::SiteId> sites, size_t numParameters,
    llvm::function_ref<std::optional<double>(size_t)> parameterAt,
    size_t controls,
    llvm::function_ref<bool(const mlir::CompilerTarget::OperationCapability&)>
        filter) {
  const auto find = [&](llvm::StringRef name, size_t numControls) {
    return target.findOperation(name, sites.size(), numParameters, parameterAt,
                                sites, numControls, filter);
  };
  auto selected = find(base, controls);
  if (selected.capability == nullptr && !concreteName.empty() &&
      concreteName != base) {
    selected = find(concreteName, 0);
  }
  if (selected.capability == nullptr) {
    const auto family = controlledFamilyName(base, controls);
    if (!family.empty() && family != concreteName) {
      // Construct the Qiskit gate with this instruction's control count.
      selected = find(family, 0);
      selected.genericControls = true;
    }
  }
  return selected;
}

llvm::StringRef controlFlowCapability(ControlFlowKind kind) {
  using Capability = mlir::ProgramCapability;
  switch (kind) {
  case ControlFlowKind::IfElse:
    return Capability::FORWARD_BRANCHING;
  case ControlFlowKind::For:
    return Capability::COUNTED_ITERATION;
  case ControlFlowKind::While:
    return Capability::CONDITIONAL_LOOP;
  case ControlFlowKind::Switch:
    return Capability::MULTIWAY_BRANCHING;
  case ControlFlowKind::Box:
  case ControlFlowKind::Break:
  case ControlFlowKind::Continue:
    return {};
  }
  llvm_unreachable("unknown Qiskit control-flow kind");
}

void ParameterGroupRegistry::add(const ParameterGroup& group) {
  const auto [known, inserted] = groups.try_emplace(group.identity, group);
  if (inserted) {
    if (group.size > MAX_PARAMETER_GROUP_SIZE - totalSize) {
      throw std::runtime_error(
          "Qiskit circuit translation supports at most " +
          std::to_string(MAX_PARAMETER_GROUP_SIZE) +
          " elements across all distinct parameter vectors");
    }
    totalSize += group.size;
    return;
  }
  if (known->second.name != group.name || known->second.size != group.size) {
    throw std::runtime_error(
        "one Qiskit parameter group has conflicting metadata");
  }
}

void validateRegisterName(const llvm::StringRef name, llvm::StringSet<>& names,
                          const std::string_view kind) {
  if (name.contains('\0') || !llvm::json::isUTF8(name)) {
    throw std::runtime_error(
        "Qiskit register names must be UTF-8 without null characters");
  }
  if (name.empty() || !names.insert(name).second) {
    throw std::runtime_error("Qiskit requires unique, non-empty " +
                             std::string(kind) + " register names");
  }
}

uint32_t validateRegisterLayout(const std::vector<Register>& registers,
                                const uint32_t total,
                                const std::string_view kind) {
  llvm::StringSet<> names;
  for (const auto& reg : registers) {
    validateRegisterName(reg.name, names, kind);
    if (reg.bits.empty()) {
      throw std::runtime_error("Qiskit does not support empty " +
                               std::string(kind) + " registers");
    }
  }
  const auto loose = registers.empty() ? total : registers.front().bits.front();
  uint32_t expected = loose;
  for (const auto& reg : registers) {
    for (const auto bit : reg.bits) {
      if (bit >= total || bit != expected) {
        throw std::runtime_error("Qiskit circuit translation requires loose " +
                                 std::string(kind) +
                                 " bits before contiguous registers");
      }
      ++expected;
    }
  }
  if (expected != total) {
    throw std::runtime_error("Qiskit circuit translation requires loose " +
                             std::string(kind) +
                             " bits before contiguous registers");
  }
  return loose;
}

} // namespace mqt::bindings::qiskit
