/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#pragma once

#include "mlir/Dialect/Func/IR/FuncOps.h"
#include "mlir/Support/LLVM.h"

#include "llvm/ADT/SmallVector.h"

namespace mlir {
class CallGraph;
class ModuleOp;

namespace qc::detail {
struct GateFunctions {
  SmallVector<func::FuncOp> definitions;
  bool needsInlining = false;
};

/// Find the entry point, accepting a single unmarked function.
FailureOr<func::FuncOp> findEntryFunction(ModuleOp moduleOp);

/// Classify reachable functions, ordering gate definitions with callees first.
FailureOr<GateFunctions> findGateFunctions(const CallGraph& graph,
                                           func::FuncOp entry, bool version2);
} // namespace qc::detail
} // namespace mlir
