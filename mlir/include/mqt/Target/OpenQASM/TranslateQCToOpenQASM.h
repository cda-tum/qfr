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

#include <memory>
#include <string>

namespace llvm {
class raw_ostream;
} // namespace llvm

namespace mlir {
class ModuleOp;
class Pass;

namespace qc {

/// Create the pass that inlines helper functions and folds array views for
/// OpenQASM export. OpenQASM 3 keeps reusable gate definitions; OpenQASM 2
/// inlines every defined function.
[[nodiscard]] std::unique_ptr<Pass>
createPrepareOpenQASMExportPass(bool openqasm2);

/// Write OpenQASM 2 or 3 from a prepared QC module.
///
/// The module must satisfy the QC program invariants, including a defined
/// `mqt.entry_point`. Emission borrows the module. An attached `mqt.target_env`
/// selects native gate names, alias phase corrections, and payload limits. The
/// output stream receives text only after emission succeeds.
[[nodiscard]] LogicalResult emitOpenQASM(ModuleOp moduleOp,
                                         ProgramFormat format,
                                         llvm::raw_ostream& output);

/// Return the source for a prepared QC module.
[[nodiscard]] FailureOr<std::string> emitOpenQASM(ModuleOp moduleOp,
                                                  ProgramFormat format);

} // namespace qc
} // namespace mlir
