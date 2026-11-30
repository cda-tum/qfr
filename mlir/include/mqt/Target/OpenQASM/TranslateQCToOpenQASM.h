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

#include "mqt/Compiler/ProgramFormat.h"

#include "mlir/Support/LLVM.h"

#include <string>

namespace llvm {
class raw_ostream;
} // namespace llvm

namespace mlir {
class MLIRContext;
class ModuleOp;
class OpPassManager;

/// Add resource-preserving preparation for OpenQASM 2 or 3 to a caller's
/// pipeline. Supply the selected OpenQASM format and the input module's
/// context.
void populateOpenQASMExportPipeline(OpPassManager& pm, ProgramFormat output,
                                    MLIRContext& context);

namespace qc {

/// Register `mqt-prepare-openqasm-export` for textual pipelines.
void registerPrepareOpenQASMExportPass();

/// Write OpenQASM 2 or 3 from a prepared QC module.
///
/// Emission borrows the module. An attached `mqt.target_env` selects native
/// gate names, alias phase corrections, and payload limits. The output stream
/// receives text only after emission succeeds.
[[nodiscard]] LogicalResult emitOpenQASM(ModuleOp moduleOp,
                                         ProgramFormat format,
                                         llvm::raw_ostream& output);

/// Return the source for a prepared QC module.
[[nodiscard]] FailureOr<std::string> emitOpenQASM(ModuleOp moduleOp,
                                                  ProgramFormat format);

} // namespace qc
} // namespace mlir
