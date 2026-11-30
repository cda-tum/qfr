// Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
// Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
// All rights reserved.
//
// SPDX-License-Identifier: MIT
//
// Licensed under the MIT License

include "mlir/Pass/PassBase.td"

def JeffToQCO : Pass<"jeff-to-qco", "mlir::ModuleOp"> {
  let summary = "Convert `jeff` operations to QCO operations";

  let description = [{
    Convert `jeff` programs to QCO, preserving functions, calls, and results.
    Only the entry point remains public. Calls use `func.call`, since `jeff`
    does not declare unitarity.

    The entry function must be a single block ending in `func.return`.
    Helpers cannot take mutable classical registers. Custom gates and
    Pauli-product rotations need a supported QCO mapping. Live or repeated
    array operands across mutating control flow must be numeric literals or
    zero arrays.

    Positive-width Boolean arrays become CBit registers. Other static arrays
    use stack memrefs, except that programs with other array arguments or
    results retain tensors. Copies preserve older live values; loop-carried
    memrefs must keep their incoming storage.

    Fixed-size registers labeled `mqt.static_qubits` become static qubits.
    Their accesses must use constant indices in the entry block.
  }];

  let dependentDialects = ["mlir::arith::ArithDialect",
                           "mlir::func::FuncDialect", "mlir::cbit::CBitDialect",
                           "mlir::math::MathDialect", "mlir::mqt::MQTDialect",
                           "mlir::scf::SCFDialect",
                           "mlir::memref::MemRefDialect",
                           "mlir::bufferization::BufferizationDialect",
                           "mlir::tensor::TensorDialect",
                           "mlir::qco::QCODialect",
                           "mlir::qtensor::QTensorDialect",
  ];
}
