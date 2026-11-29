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

#include "mlir/IR/OwningOpRef.h"
#include "mlir/Support/LLVM.h"

#include <memory>
#include <string>

namespace llvm {
class raw_ostream;
} // namespace llvm

namespace mlir {
class ModuleOp;
class Pass;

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

/// Consume a verified QC module and translate it to portable OpenQASM.
///
/// An attached `mqt.target_env` selects native gate names and payload limits.
/// If the target drops global phases, translation discards the entry-point
/// phase and omits native alias phase corrections there.
///
/// Only builds with assertions verify the module again; programs and pass
/// pipelines already guarantee valid IR.
///
/// Calls must target gate definitions or external gates;
/// createPrepareOpenQASMExportPass inlines other functions. Gate definitions
/// and supported structured control flow are preserved. Static sites use
/// physical references. The module is consumed even on failure. Translation is
/// buffered: the output stream is unchanged if the module cannot be
/// translated.
LogicalResult translateQCToOpenQASM3(OwningOpRef<ModuleOp> moduleOp,
                                     llvm::raw_ostream& output);

/// Consume a QC module and translate it to an owned OpenQASM source string.
FailureOr<std::string> translateQCToOpenQASM3(OwningOpRef<ModuleOp> moduleOp);

/// Consume a verified QC module and emit OpenQASM 2 with bound parameters.
///
/// Prepare the module with `createPrepareOpenQASMExportPass(true)` and lower
/// loops and modifiers first. Measurements must write output registers.
/// Register-equality conditions are supported; other control flow, classical
/// assignments, and residual modifiers are rejected. Translation does not
/// compile or change device qubit indices.
FailureOr<std::string> translateQCToOpenQASM2(OwningOpRef<ModuleOp> moduleOp);
FailureOr<std::string> translateQCToOpenQASM2(ModuleOp) = delete;

// OwningOpRef implicitly accepts borrowed handles; reject accidental ownership.
LogicalResult translateQCToOpenQASM3(ModuleOp, llvm::raw_ostream&) = delete;
FailureOr<std::string> translateQCToOpenQASM3(ModuleOp) = delete;

} // namespace qc
} // namespace mlir
