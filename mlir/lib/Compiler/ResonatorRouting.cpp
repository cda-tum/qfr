/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "ResonatorRouting.h"

#include "mqt/Compiler/TargetEnvironment.h"
#include "mqt/Dialect/MQT/IR/MQTAttributes.h"
#include "mqt/Dialect/MQT/IR/MQTDialect.h"
#include "mqt/Dialect/MQT/Utils/Modifiers.h"
#include "mqt/Dialect/QC/IR/QCDialect.h"
#include "mqt/Dialect/QC/IR/QCOps.h"

#include "ResonatorScheduler.h"
#include "TerminalReadout.h"

#include "mlir/Dialect/Func/IR/FuncOps.h"
#include "mlir/IR/Builders.h"
#include "mlir/IR/BuiltinOps.h"
#include "mlir/IR/Diagnostics.h"
#include "mlir/IR/DialectRegistry.h"
#include "mlir/IR/SymbolTable.h"
#include "mlir/Pass/Pass.h"
#include "mlir/Support/LLVM.h"

#include "llvm/ADT/ArrayRef.h"
#include "llvm/ADT/DenseMap.h"
#include "llvm/ADT/DenseSet.h"
#include "llvm/ADT/STLExtras.h"
#include "llvm/ADT/STLFunctionalExtras.h"
#include "llvm/ADT/SmallVector.h"
#include "llvm/ADT/StringRef.h"

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <utility>

namespace mlir {

// Return whether a symmetric CZ needs its operands reversed at these sites.
static std::optional<bool> reverseNativeCZ(const CompilerTarget& target,
                                           CompilerTarget::SiteId a,
                                           CompilerTarget::SiteId b) {
  if (target.supports(CompilerTarget::GateKind::CZ, std::array{a, b})) {
    return false;
  }
  if (target.supports(CompilerTarget::GateKind::CZ, std::array{b, a})) {
    return true;
  }
  return std::nullopt;
}

void forEachVirtualCZ(
    const CompilerTarget& target, ArrayRef<CompilerTarget::SiteId> sites,
    function_ref<void(CompilerTarget::SiteId, CompilerTarget::SiteId,
                      CompilerTarget::SiteId, bool)>
        visit) {
  const DenseSet<CompilerTarget::SiteId> placeable(sites.begin(), sites.end());
  for (const auto& move : target.operations()) {
    if (move.canonicalName() != "move" ||
        move.arity() != CompilerTarget::OperationCapability::Arity::fixed(2) ||
        move.numParameters() != 0) {
      continue;
    }
    for (const auto& tuple : move.siteTuples()) {
      const auto a = tuple.sites()[0];
      const auto r = tuple.sites()[1];
      if (!placeable.contains(a) || placeable.contains(r)) {
        continue;
      }
      target.forEachNeighbour(*target.vertexForSite(r), [&](size_t vertex) {
        const auto b = target.siteForVertex(vertex);
        if (a != b && placeable.contains(b)) {
          if (auto reverse = reverseNativeCZ(target, b, r)) {
            visit(a, b, r, *reverse);
          }
        }
      });
    }
  }
}

namespace {

using SiteId = CompilerTarget::SiteId;

struct Route {
  SiteId bus;
  bool busFirst;
};

using Routes = DenseMap<std::pair<SiteId, SiteId>, Route>;

} // namespace

static std::optional<std::array<qc::StaticOp, 2>> staticCZ(qc::CtrlOp ctrl) {
  if (ctrl.getNumControls() != 1 || ctrl.getNumTargets() != 1) {
    return std::nullopt;
  }
  auto unitary =
      mqt::getSoleBodyUnitary<qc::UnitaryOpInterface>(*ctrl.getBody());
  if (!unitary || !isa<qc::ZOp>(unitary.getOperation())) {
    return std::nullopt;
  }
  auto control = ctrl.getControl(0).getDefiningOp<qc::StaticOp>();
  auto target = ctrl.getTarget(0).getDefiningOp<qc::StaticOp>();
  if (control && target) {
    return std::array{control, target};
  }
  return std::nullopt;
}

static std::optional<resonator::Gate> starGate(Operation& op,
                                               const CompilerTarget& target,
                                               const Routes& routes,
                                               SiteId bus) {
  if (auto rotation = dyn_cast<qc::ROp>(op)) {
    auto q = rotation.getQubitIn().getDefiningOp<qc::StaticOp>();
    if (q && std::cmp_not_equal(q.getIndex(), bus)) {
      return resonator::Gate{q.getIndex(), std::nullopt};
    }
  }
  auto ctrl = dyn_cast<qc::CtrlOp>(op);
  // Keep eager classical computations inside modifiers in program order.
  if (!ctrl || !llvm::hasSingleElement(ctrl.getBody()->without_terminator())) {
    return std::nullopt;
  }
  auto sites = staticCZ(ctrl);
  if (!sites) {
    return std::nullopt;
  }
  const auto a = static_cast<SiteId>((*sites)[0].getIndex());
  const auto b = static_cast<SiteId>((*sites)[1].getIndex());
  if (!routes.contains({a, b}) || !routes.contains({b, a}) ||
      reverseNativeCZ(target, a, b)) {
    return std::nullopt;
  }
  return resonator::Gate{static_cast<uint64_t>(a), static_cast<uint64_t>(b)};
}

static void
emitStarSchedule(ArrayRef<resonator::Gate> gates, ArrayRef<Operation*> ops,
                 Operation& boundary, const Routes& routes, SiteId bus,
                 OpBuilder& builder,
                 function_ref<void(Location, Value, Value)> emitMove) {
  // All input SSA definitions dominate this boundary. Only result-free
  // gates move here. Constants and static site handles stay in place.
  builder.setInsertionPoint(&boundary);
  Value r = qc::StaticOp::create(builder, ops.front()->getLoc(),
                                 static_cast<uint64_t>(bus));
  std::optional<uint64_t> resident;
  Value residentQubit;
  for (const auto& step : resonator::schedule(gates)) {
    auto* gate = ops[step.index];
    const auto& [a, b] = gates[step.index];
    auto loc = gate->getLoc();
    if (resident != step.resident) {
      if (resident) {
        emitMove(loc, residentQubit, r);
      }
      resident = step.resident;
      if (resident) {
        // The scheduler loads a new resident at its first CZ.
        residentQubit = gate->getOperand(*resident == a ? 0 : 1);
        emitMove(loc, residentQubit, r);
      }
    }
    if (b) {
      const bool movesFirst = *resident == a;
      Value stationary = gate->getOperand(movesFirst ? 1 : 0);
      const auto route =
          routes.find({static_cast<SiteId>(*resident),
                       static_cast<SiteId>(movesFirst ? *b : a)});
      const bool busFirst = route->second.busFirst;
      gate->setOperands({busFirst ? r : stationary, busFirst ? stationary : r});
    }
    gate->moveBefore(&boundary);
  }
  if (resident) {
    emitMove(ops.back()->getLoc(), residentQubit, r);
  }
}

static void
scheduleStarBlock(Block& block, const CompilerTarget& target,
                  const Routes& routes, SiteId bus, OpBuilder& builder,
                  function_ref<void(Location, Value, Value)> emitMove) {
  SmallVector<resonator::Gate> gates;
  SmallVector<Operation*> ops;
  for (auto& op : block) {
    if (isa<qc::StaticOp>(op) || op.hasTrait<OpTrait::ConstantLike>()) {
      continue;
    }
    if (auto gate = starGate(op, target, routes, bus)) {
      gates.push_back(*gate);
      ops.push_back(&op);
      continue;
    }
    // A single CZ already has a closed, two-MOVE lowering.
    if (llvm::count_if(gates, [](const auto& g) { return g.b.has_value(); }) >
        1) {
      emitStarSchedule(gates, ops, op, routes, bus, builder, emitMove);
    }
    gates.clear();
    ops.clear();
  }
}

static void insertResonatorMoves(ModuleOp moduleOp,
                                 const CompilerTarget& target) {
  if (llvm::none_of(target.operations(), [](const auto& operation) {
        return operation.canonicalName() == "move";
      })) {
    return;
  }
  auto subset = target.placeableSiteSubset();
  const ArrayRef<SiteId> placeable =
      subset ? ArrayRef<SiteId>(*subset) : target.siteIds();
  Routes routes;
  DenseSet<SiteId> buses;
  forEachVirtualCZ(target, placeable, [&](auto a, auto b, auto r, bool first) {
    routes.try_emplace({a, b}, Route{r, first});
    buses.insert(r);
  });
  func::FuncOp move;
  OpBuilder builder(moduleOp.getContext());
  const auto emitMove = [&](Location loc, Value qubit, Value bus) {
    if (!move) {
      SmallVector<Type, 2> types(2, qc::QubitType::get(moduleOp.getContext()));
      move = func::FuncOp::create(moduleOp.getLoc(), "move",
                                  builder.getFunctionType(types, {}));
      move.setPrivate();
      move->setAttr(mqt::MQTDialect::SourceNameAttrHelper::getNameStr(),
                    builder.getStringAttr("move"));
      SymbolTable(moduleOp).insert(move);
    }
    func::CallOp::create(builder, loc, move, ValueRange{qubit, bus});
  };
  if (buses.size() == 1) {
    moduleOp.walk([&](func::FuncOp function) {
      for (auto& block : function.getBody()) {
        scheduleStarBlock(block, target, routes, *buses.begin(), builder,
                          emitMove);
      }
    });
  }
  moduleOp.walk([&](qc::CtrlOp ctrl) {
    auto sites = staticCZ(ctrl);
    if (!sites) {
      return;
    }
    auto [a, b] = *sites;
    if (auto reverse =
            reverseNativeCZ(target, static_cast<SiteId>(a.getIndex()),
                            static_cast<SiteId>(b.getIndex()))) {
      if (*reverse) {
        ctrl->setOperands({b.getResult(), a.getResult()});
      }
      return;
    }
    auto route = routes.find({a.getIndex(), b.getIndex()});
    if (route == routes.end()) {
      route = routes.find({b.getIndex(), a.getIndex()});
    }
    if (route == routes.end()) {
      return;
    }
    const auto [moving, stationary] = route->first;
    const auto [resonator, first] = route->second;
    builder.setInsertionPoint(ctrl);
    Value r = qc::StaticOp::create(builder, ctrl.getLoc(),
                                   static_cast<uint64_t>(resonator));
    Value m = a.getIndex() == moving ? a.getResult() : b.getResult();
    Value s = a.getIndex() == stationary ? a.getResult() : b.getResult();
    emitMove(ctrl.getLoc(), m, r);
    ctrl->setOperands({first ? r : s, first ? s : r});
    builder.setInsertionPointAfter(ctrl);
    emitMove(ctrl.getLoc(), m, r);
  });
  if (!routes.empty()) {
    scheduleTerminalReadout(moduleOp);
  }
}

namespace {

class LowerResonatorCZPass final
    : public PassWrapper<LowerResonatorCZPass, OperationPass<ModuleOp>> {
public:
  MLIR_DEFINE_EXPLICIT_INTERNAL_INLINE_TYPE_ID(LowerResonatorCZPass)

  [[nodiscard]] StringRef getArgument() const override {
    return "mqt-lower-resonator-cz";
  }

  [[nodiscard]] StringRef getDescription() const override {
    return "Schedule native MOVEs and CZs for virtual QC CZ gates";
  }

  void getDependentDialects(DialectRegistry& registry) const override {
    registry.insert<func::FuncDialect, mqt::MQTDialect, qc::QCDialect>();
  }

protected:
  void runOnOperation() override {
    auto moduleOp = getOperation();
    if (!moduleOp->hasAttr(mqt::TargetEnvAttr::name)) {
      return;
    }
    const auto& environment = getAnalysis<TargetEnvironmentAnalysis>();
    if (!environment) {
      moduleOp.emitError(environment.error());
      signalPassFailure();
      return;
    }
    insertResonatorMoves(moduleOp, environment.environment().target());
  }
};

} // namespace

std::unique_ptr<Pass> createLowerResonatorCZPass() {
  return std::make_unique<LowerResonatorCZPass>();
}

} // namespace mlir
