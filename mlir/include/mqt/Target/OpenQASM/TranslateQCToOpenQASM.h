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

#include "mlir/IR/OwningOpRef.h"
#include "mlir/Support/LLVM.h"

#include <memory>
#include <string>

namespace llvm {
class raw_ostream;
} // namespace llvm

namespace mlir {
class MLIRContext;
class ModuleOp;
class OpPassManager;
class Pass;

/// Add resource-preserving preparation for OpenQASM 2 or 3 to a caller's
/// pipeline. Supply the selected OpenQASM format and the input module's
/// context.
void populateOpenQASMExportPipeline(OpPassManager& pm, ProgramFormat output,
                                    MLIRContext& context);

namespace qc {

/// Create the pass that prepares a QC module for OpenQASM translation.
///
/// Inline called functions that cannot become gate definitions, fold array
/// views into their accesses, and lower the resulting affine index arithmetic.
/// Set @p openqasm2 to inline every defined function, because OpenQASM 2
/// output has no gate definitions.
[[nodiscard]] std::unique_ptr<Pass>
createPrepareOpenQASMExportPass(bool openqasm2);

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

/// Consume a QC module, prepare it for OpenQASM 3, and write the source.
LogicalResult translateQCToOpenQASM3(OwningOpRef<ModuleOp> moduleOp,
                                     llvm::raw_ostream& output);

/// Consume a QC module and return the OpenQASM 3 source.
FailureOr<std::string> translateQCToOpenQASM3(OwningOpRef<ModuleOp> moduleOp);

/// Consume a QC module and return OpenQASM 2 with bound parameters.
FailureOr<std::string> translateQCToOpenQASM2(OwningOpRef<ModuleOp> moduleOp);

// OwningOpRef implicitly accepts borrowed handles; reject accidental ownership.
LogicalResult translateQCToOpenQASM3(ModuleOp, llvm::raw_ostream&) = delete;
FailureOr<std::string> translateQCToOpenQASM3(ModuleOp) = delete;
FailureOr<std::string> translateQCToOpenQASM2(ModuleOp) = delete;

} // namespace qc
} // namespace mlir
