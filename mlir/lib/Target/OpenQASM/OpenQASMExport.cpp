/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "mqt/Compiler/TargetEnvironment.h"
#include "mqt/Dialect/MQT/IR/MQTAttributes.h"
#include "mqt/Dialect/MQT/IR/MQTDialect.h"
#include "mqt/Dialect/MQT/Transforms/Passes.h"
#include "mqt/Support/Passes.h"
#include "mqt/Target/OpenQASM/TranslateQCToOpenQASM.h"

#include "OpenQASMFunctions.h"

#include "mlir/Analysis/CallGraph.h"
#include "mlir/Conversion/AffineToStandard/AffineToStandard.h"
#include "mlir/Dialect/Affine/IR/AffineOps.h"
#include "mlir/Dialect/Affine/Transforms/Transforms.h"
#include "mlir/Dialect/Arith/IR/Arith.h"
#include "mlir/Dialect/Func/Extensions/InlinerExtension.h"
#include "mlir/Dialect/LLVMIR/Transforms/InlinerInterfaceImpl.h"
#include "mlir/Dialect/MemRef/IR/MemRef.h"
#include "mlir/Dialect/MemRef/Transforms/ComposeSubView.h"
#include "mlir/Dialect/MemRef/Transforms/Transforms.h"
#include "mlir/Dialect/SCF/IR/SCF.h"
#include "mlir/IR/BuiltinOps.h"
#include "mlir/IR/DialectRegistry.h"
#include "mlir/IR/PatternMatch.h"
#include "mlir/Interfaces/ViewLikeInterface.h"
#include "mlir/Pass/Pass.h"
#include "mlir/Pass/PassManager.h"
#include "mlir/Pass/PassRegistry.h"
#include "mlir/Support/LLVM.h"
#include "mlir/Transforms/DialectConversion.h"
#include "mlir/Transforms/GreedyPatternRewriteDriver.h"
#include "mlir/Transforms/Inliner.h"
#include "mlir/Transforms/RegionUtils.h"

#include "llvm/ADT/DenseSet.h"
#include "llvm/ADT/STLExtras.h"
#include "llvm/Support/CommandLine.h"
#include "llvm/Support/Error.h"
#include "llvm/Support/raw_ostream.h"

#include <memory>

namespace mlir {

namespace qc {
namespace {

class PrepareOpenQASMExportPass final
    : public PassWrapper<PrepareOpenQASMExportPass, OperationPass<ModuleOp>> {
public:
  MLIR_DEFINE_EXPLICIT_INTERNAL_INLINE_TYPE_ID(PrepareOpenQASMExportPass)

  PrepareOpenQASMExportPass() = default;
  PrepareOpenQASMExportPass(const PrepareOpenQASMExportPass& other)
      : PassWrapper(other) {}
  explicit PrepareOpenQASMExportPass(bool openqasm2) { openqasm2_ = openqasm2; }

  [[nodiscard]] StringRef getArgument() const override {
    return "mqt-prepare-openqasm-export";
  }
  [[nodiscard]] StringRef getDescription() const override {
    return "Inline helper functions and fold array views for OpenQASM export";
  }

  void getDependentDialects(DialectRegistry& registry) const override {
    registry.insert<affine::AffineDialect, arith::ArithDialect,
                    memref::MemRefDialect, scf::SCFDialect>();
    func::registerInlinerExtension(registry);
    LLVM::registerInlinerInterface(registry);
    if (!openqasm2_) {
      mqt::createPromoteClassicalMemory()->getDependentDialects(registry);
      mqt::createNormalizeGlobalPhases()->getDependentDialects(registry);
    }
  }

protected:
  void runOnOperation() override {
    const auto attemptedInlining = inlineHelpers();
    if (failed(attemptedInlining) || failed(foldArrayViews())) {
      signalPassFailure();
      return;
    }
    auto moduleOp = getOperation();
    if (!openqasm2_ && *attemptedInlining) {
      // Inlining can expose storage uses across the former call boundary.
      OpPassManager pipeline(ModuleOp::getOperationName());
      pipeline.addPass(mqt::createPromoteClassicalMemory());
      if (failed(runPipeline(pipeline, moduleOp))) {
        signalPassFailure();
        return;
      }
    }
    if (openqasm2_ || !moduleOp->hasAttr(mqt::TargetEnvAttr::name)) {
      return;
    }
    auto& environment = getAnalysis<TargetEnvironmentAnalysis>();
    if (!environment) {
      moduleOp.emitError(environment.error());
      signalPassFailure();
      return;
    }
    if (environment.environment().dropsGlobalPhases()) {
      // Expose phases inside inverse modifiers before discarding them.
      OpPassManager pipeline(ModuleOp::getOperationName());
      pipeline.addPass(
          mqt::createNormalizeGlobalPhases({.dropEntryPhase = true}));
      if (failed(runPipeline(pipeline, moduleOp))) {
        signalPassFailure();
        return;
      }
      if (auto entry = mqt::getEntryPointOrSingleFunction(moduleOp);
          entry && !entry.isExternal()) {
        // A discarded phase can leave an otherwise unexportable calculation.
        IRRewriter rewriter(&getContext());
        eliminateTriviallyDeadOps(rewriter, entry.getBody());
      }
    }
  }

private:
  /// Inline every called function that cannot become a gate definition.
  /// Return whether the inliner ran.
  [[nodiscard]] FailureOr<bool> inlineHelpers() {
    auto moduleOp = getOperation();
    auto functions = moduleOp.getOps<func::FuncOp>();
    if (!llvm::hasNItemsOrMore(
            functions.begin(), functions.end(), 2,
            [](func::FuncOp op) { return !op.isExternal(); })) {
      return false;
    }
    auto entry = detail::findEntryFunction(moduleOp);
    if (failed(entry)) {
      return failure();
    }
    auto& callGraph = getAnalysis<CallGraph>();
    auto found = detail::findGateFunctions(callGraph, *entry, openqasm2_);
    if (failed(found)) {
      return failure();
    }
    if (!found->needsInlining) {
      return false;
    }
    const DenseSet<Operation*> gates(found->definitions.begin(),
                                     found->definitions.end());
    const InlinerConfig config;
    Inliner inliner(
        moduleOp, callGraph, *this, getAnalysisManager(),
        [](Pass& pass, OpPassManager& pipeline, Operation* operation) {
          return cast<PrepareOpenQASMExportPass>(pass).runPipeline(pipeline,
                                                                   operation);
        },
        config,
        [&](const Inliner::ResolvedCall& call) {
          return !gates.contains(
              call.targetNode->getCallableRegion()->getParentOp());
        });
    if (failed(inliner.doInlining())) {
      return failure();
    }
    return true;
  }

  /// Rewrite array accesses through views to the underlying allocations.
  [[nodiscard]] LogicalResult foldArrayViews() {
    auto moduleOp = getOperation();
    const bool hasViews =
        moduleOp
            .walk([](Operation* op) {
              return isa<ViewLikeOpInterface, memref::DimOp, memref::RankOp>(op)
                         ? WalkResult::interrupt()
                         : WalkResult::advance();
            })
            .wasInterrupted();
    if (!hasViews) {
      return success();
    }
    RewritePatternSet patterns(&getContext());
    memref::populateComposeSubViewPatterns(patterns, &getContext());
    memref::populateFoldMemRefAliasOpPatterns(patterns);
    if (failed(applyPatternsGreedily(moduleOp, std::move(patterns)))) {
      return moduleOp.emitError("array view folding did not converge");
    }
    // Lower the introduced affine index arithmetic like lower-affine, whose
    // vector patterns cannot apply here and whose dependencies load vector.
    RewritePatternSet lowering(&getContext());
    populateAffineToStdConversionPatterns(lowering);
    affine::populateAffineExpandIndexOpsPatterns(lowering);
    ConversionTarget target(getContext());
    target.addLegalDialect<arith::ArithDialect, memref::MemRefDialect,
                           scf::SCFDialect>();
    return applyPartialConversion(moduleOp, target, std::move(lowering));
  }

  Option<bool> openqasm2_{
      *this, "openqasm2",
      llvm::cl::desc("Inline all defined functions for OpenQASM 2"),
      llvm::cl::init(false)};
};

} // namespace

void registerPrepareOpenQASMExportPass() {
  PassRegistration<PrepareOpenQASMExportPass>();
}

static LogicalResult prepareAndEmit(ModuleOp moduleOp, ProgramFormat format,
                                    llvm::raw_ostream& output) {
  if (failed(runWithPassManager(
          moduleOp,
          [&](OpPassManager& pm) {
            populateOpenQASMExportPipeline(pm, format, *moduleOp.getContext());
          },
          "failed to prepare OpenQASM export", {}, /*preservesLayout=*/true))) {
    return failure();
  }
  return emitOpenQASM(moduleOp, format, output);
}

static FailureOr<std::string> translate(ModuleOp moduleOp,
                                        ProgramFormat format) {
  std::string source;
  llvm::raw_string_ostream stream(source);
  if (failed(prepareAndEmit(moduleOp, format, stream))) {
    return failure();
  }
  return source;
}

LogicalResult translateQCToOpenQASM3(OwningOpRef<ModuleOp> moduleOp,
                                     llvm::raw_ostream& output) {
  return prepareAndEmit(*moduleOp, ProgramFormat::OpenQASM3, output);
}

FailureOr<std::string> translateQCToOpenQASM3(OwningOpRef<ModuleOp> moduleOp) {
  return translate(*moduleOp, ProgramFormat::OpenQASM3);
}

FailureOr<std::string> translateQCToOpenQASM2(OwningOpRef<ModuleOp> moduleOp) {
  return translate(*moduleOp, ProgramFormat::OpenQASM2);
}

} // namespace qc

void populateOpenQASMExportPipeline(OpPassManager& pm, ProgramFormat output,
                                    MLIRContext& context) {
  switch (output) {
  case ProgramFormat::OpenQASM3:
    pm.addPass(mqt::createPromoteClassicalMemory());
    pm.addPass(
        std::make_unique<qc::PrepareOpenQASMExportPass>(/*openqasm2=*/false));
    return;
  case ProgramFormat::OpenQASM2: {
    // OpenQASM 2 has no loops or modifiers.
    context.getOrLoadDialect<mqt::MQTDialect>();
    // Constant call arguments can supply loop bounds.
    pm.addPass(
        std::make_unique<qc::PrepareOpenQASMExportPass>(/*openqasm2=*/true));
    populateOpenQASM2PreparationPipeline(
        pm, llvm::cantFail(PayloadSpecification::forProgramFormat(output))
                .materialize(context));
    pm.addPass(mqt::createNormalizeGlobalPhases({.dropEntryPhase = true}));
    return;
  }
  default:
    llvm_unreachable("expected an OpenQASM output format");
  }
}

} // namespace mlir
