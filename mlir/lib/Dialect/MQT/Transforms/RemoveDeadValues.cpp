/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "mqt/Dialect/MQT/Transforms/Passes.h"
#include "mqt/Dialect/QCO/IR/QCOOps.h"

#include "mlir/Dialect/SCF/IR/SCF.h"
#include "mlir/IR/BuiltinOps.h"
#include "mlir/IR/Operation.h"
#include "mlir/IR/Value.h"
#include "mlir/IR/Visitors.h"
#include "mlir/Interfaces/CallInterfaces.h"
#include "mlir/Interfaces/ControlFlowInterfaces.h"
#include "mlir/Interfaces/FunctionInterfaces.h"
#include "mlir/Pass/PassManager.h"
#include "mlir/Transforms/Passes.h"

#include "llvm/ADT/STLExtras.h"

namespace mlir::mqt {
#define GEN_PASS_DEF_REMOVEDEADVALUES
#include "mqt/Dialect/MQT/Transforms/Passes.h.inc"

// Check whether liveness can remove more than the preceding canonicalizer.
[[nodiscard]] static bool needsLiveness(ModuleOp moduleOp) {
  return moduleOp
      ->walk([](Operation* operation) {
        if (auto function = dyn_cast<FunctionOpInterface>(operation)) {
          return function.isExternal() ||
                         (function.isPublic() &&
                          function.getFunctionBody().hasOneBlock())
                     ? WalkResult::advance()
                     : WalkResult::interrupt();
        }
        if (isa<RegionBranchOpInterface>(operation)) {
          // Intervening cleanup may make a conditional result unused.
          if (isa<scf::IfOp, scf::IndexSwitchOp, qco::IfOp, qco::IndexSwitchOp>(
                  operation) &&
              llvm::none_of(operation->getResults(),
                            [](Value result) { return result.use_empty(); })) {
            return WalkResult::advance();
          }
          return WalkResult::interrupt();
        }
        return isa<CallOpInterface>(operation) ||
                       operation->getNumSuccessors() != 0
                   ? WalkResult::interrupt()
                   : WalkResult::advance();
      })
      .wasInterrupted();
}

namespace {
struct RemoveDeadValues final : impl::RemoveDeadValuesBase<RemoveDeadValues> {
  using RemoveDeadValuesBase::RemoveDeadValuesBase;
  OpPassManager pipeline_{ModuleOp::getOperationName()};

  RemoveDeadValues() { pipeline_.addPass(createRemoveDeadValuesPass()); }

  void getDependentDialects(DialectRegistry& registry) const override {
    pipeline_.getDependentDialects(registry);
  }

protected:
  void runOnOperation() override {
    if (!needsLiveness(getOperation())) {
      markAllAnalysesPreserved();
      return;
    }
    if (failed(runPipeline(pipeline_, getOperation()))) {
      signalPassFailure();
    }
  }
};
} // namespace
} // namespace mlir::mqt
