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

#include "mqt/Compiler/Programs.h"

namespace mlir {
/// Prepare compiled QC for OpenQASM and remove idle resources.
void populateCompiledOpenQASMExportPipeline(OpPassManager& pm,
                                            ProgramFormat output,
                                            MLIRContext& context);

/// Prepare and export native QC using the selected output format.
///
/// The target environment, if any, is read from the module.
[[nodiscard]] FailureOr<CompilerProgram>
exportQCProgram(QCProgram qc, ProgramFormat output,
                const CompilationOptions& options = {});

} // namespace mlir
