/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "mqt/Dialect/QC/IR/QCDialect.h"
#include "mqt/Dialect/QC/IR/QCOps.h"

#include "mlir/Dialect/Func/IR/FuncOps.h"
#include "mlir/Dialect/MemRef/IR/MemRef.h"
#include "mlir/Dialect/Utils/StaticValueUtils.h"
#include "mlir/IR/Block.h"
#include "mlir/IR/BlockSupport.h"
#include "mlir/IR/BuiltinTypeInterfaces.h"
#include "mlir/IR/BuiltinTypes.h"
#include "mlir/IR/Operation.h"
#include "mlir/IR/Region.h"
#include "mlir/IR/RegionGraphTraits.h"
#include "mlir/IR/TypeUtilities.h"
#include "mlir/IR/Value.h"
#include "mlir/IR/ValueRange.h"
#include "mlir/IR/Visitors.h"
#include "mlir/Interfaces/ControlFlowInterfaces.h"
#include "mlir/Interfaces/ViewLikeInterface.h"
#include "mlir/Support/LLVM.h"

#include "llvm/ADT/ArrayRef.h"
#include "llvm/ADT/DenseMap.h"
#include "llvm/ADT/DenseSet.h"
#include "llvm/ADT/GraphTraits.h"
#include "llvm/ADT/MapVector.h"
#include "llvm/ADT/SCCIterator.h"
#include "llvm/ADT/STLExtras.h"
#include "llvm/ADT/SmallVector.h"

#include <cstdint>
#include <iterator>

using namespace mlir;

namespace {

struct ReferenceSlot {
  memref::StoreOp initializer;
  bool replaced = false;
  SmallVector<Value> loads;
};

struct ReferenceBuffer {
  DenseMap<int64_t, ReferenceSlot> slots;
  llvm::SmallMapVector<Block*, Operation*, 2> lastCalls;

  [[nodiscard]] const ReferenceSlot* getSlot(ValueRange indices) const {
    auto index = getConstantIntValue(indices.front());
    if (!index) {
      return nullptr;
    }
    auto slot = slots.find(*index);
    if (slot == slots.end() || slot->second.replaced ||
        slot->second.initializer == nullptr) {
      return nullptr;
    }
    return &slot->second;
  }
};

class ReferenceAliases {
public:
  explicit ReferenceAliases(Operation* root) : root_(root) {}

  const ReferenceBuffer* getBuffer(Value storage);
  ArrayRef<Value> getStaticReferences(qc::StaticOp reference);
  Value getForwardedSource(BlockArgument argument);

private:
  Operation* root_;
  DenseMap<Value, ReferenceBuffer> buffers_;
  DenseMap<Value, Value> forwardedSources_;
  DenseMap<Operation*, DenseMap<uint64_t, SmallVector<Value>>> staticSites_;
};

} // namespace

const ReferenceBuffer* ReferenceAliases::getBuffer(Value storage) {
  auto allocation = storage.getDefiningOp<memref::AllocaOp>();
  if (!allocation || allocation.getType().getRank() != 1 ||
      !isa<qc::QubitType>(allocation.getType().getElementType())) {
    return nullptr;
  }

  auto [entry, inserted] = buffers_.try_emplace(storage);
  auto& buffer = entry->second;
  if (!inserted) {
    return &buffer;
  }

  for (auto* user : storage.getUsers()) {
    if (auto store = dyn_cast<memref::StoreOp>(user)) {
      // A load written back to its own slot preserves identity.
      if (auto load = store.getValue().getDefiningOp<memref::LoadOp>();
          load && load.getMemref() == storage &&
          isEqualConstantIntOrValue(load.getIndices().front(),
                                    store.getIndices().front())) {
        continue;
      }
      auto index = getConstantIntValue(store.getIndices().front());
      if (!index) {
        buffer.slots.clear();
        break;
      }
      auto& slot = buffer.slots[*index];
      if (!slot.initializer) {
        slot.initializer = store;
      } else {
        slot.replaced |= slot.initializer.getValue() != store.getValue();
      }
    } else if (auto load = dyn_cast<memref::LoadOp>(user)) {
      if (auto index = getConstantIntValue(load.getIndices().front())) {
        buffer.slots[*index].loads.push_back(load.getResult());
      }
    } else if (isa<func::CallOp>(user)) {
      // Calls in one block have the same CFG and region relationship to a
      // release. Only the last call can extend that block's use of the buffer.
      auto [last, added] = buffer.lastCalls.try_emplace(user->getBlock(), user);
      if (!added && last->second != user &&
          last->second->isBeforeInBlock(user)) {
        last->second = user;
      }
    }
  }
  return &buffer;
}

ArrayRef<Value> ReferenceAliases::getStaticReferences(qc::StaticOp reference) {
  auto function = reference->getParentOfType<func::FuncOp>();
  auto* scope = function ? function.getOperation() : root_;
  auto [entry, inserted] = staticSites_.try_emplace(scope);
  auto& sites = entry->second;
  if (inserted) {
    scope->walk([&](qc::StaticOp candidate) {
      if (candidate->getParentOfType<func::FuncOp>() == function) {
        sites[candidate.getIndex()].push_back(candidate.getQubit());
      }
    });
  }
  return sites[reference.getIndex()];
}

static bool isForwarded(BlockArgument argument) {
  return argument &&
         argument.getOwner() != &argument.getOwner()->getParent()->front();
}

// Trace block arguments to a single SSA source, including loop-carried copies.
Value ReferenceAliases::getForwardedSource(BlockArgument argument) {
  auto [entry, inserted] = forwardedSources_.try_emplace(argument);
  if (!inserted) {
    return entry->second;
  }

  Value origin;
  SmallVector<BlockArgument> pending{argument};
  DenseSet<Value> visited{argument};
  while (!pending.empty()) {
    auto current = pending.pop_back_val();
    for (auto& edge : current.getOwner()->getUses()) {
      auto branch = dyn_cast<BranchOpInterface>(edge.getOwner());
      if (!branch) {
        return {};
      }
      auto input = branch.getSuccessorOperands(
          edge.getOperandNumber())[current.getArgNumber()];
      if (auto previous = dyn_cast_if_present<BlockArgument>(input);
          isForwarded(previous)) {
        auto known = forwardedSources_.find(previous);
        if (previous != argument && known != forwardedSources_.end()) {
          input = known->second;
        } else {
          if (visited.insert(previous).second) {
            pending.push_back(previous);
          }
          continue;
        }
      }
      if (!input || (origin && origin != input)) {
        return {};
      }
      origin = input;
    }
  }
  entry->second = origin;
  return origin;
}

static Value getReleasedQuantumReference(Operation* operation) {
  if (operation->getNumOperands() != 1) {
    return {};
  }
  auto reference = operation->getOperand(0);
  if (isa<qc::DeallocOp>(operation) &&
      isa<qc::QubitType>(reference.getType())) {
    return reference;
  }
  if (isa<memref::DeallocOp>(operation)) {
    if (auto type = dyn_cast<MemRefType>(reference.getType());
        type && isa<qc::QubitType>(type.getElementType())) {
      return reference;
    }
  }
  return {};
}

static Value getQuantumViewSource(Operation* operation) {
  if (auto cast = dyn_cast_or_null<memref::CastOp>(operation)) {
    return cast.getSource();
  }
  if (auto view = dyn_cast_or_null<ViewLikeOpInterface>(operation)) {
    return view.getViewSource();
  }
  return {};
}

// A backedge through the allocation starts a fresh lifetime.
static DenseSet<Block*> reachableAfterRelease(Block* release,
                                              Block* allocation) {
  DenseSet<Block*> reached;
  SmallVector<Block*> pending(release->getSuccessors());
  while (!pending.empty()) {
    auto* block = pending.pop_back_val();
    if (block != allocation && reached.insert(block).second) {
      llvm::append_range(pending, block->getSuccessors());
    }
  }
  return reached;
}

namespace {

// Visiting siblings in the opposite order can distinguish separate CFG arms
// that both reach a common exit.
struct ReverseSuccessors : llvm::GraphTraits<Region*> {
  using ChildIteratorType = std::reverse_iterator<Block::succ_iterator>;

  static ChildIteratorType child_begin(Block* block) {
    return ChildIteratorType(block->succ_end());
  }
  static ChildIteratorType child_end(Block* block) {
    return ChildIteratorType(block->succ_begin());
  }
};

class ReleaseReachability {
public:
  explicit ReleaseReachability(Region* region) : region_(region) {
    // Successor components come first. Unreachable blocks have no rank.
    unsigned rank = 0;
    for (auto scc = llvm::scc_begin(region); !scc.isAtEnd(); ++scc) {
      Component component{.rank = ++rank, .cyclic = scc.hasCycle()};
      for (auto* block : *scc) {
        components_.try_emplace(block, component);
      }
    }
  }

  [[nodiscard]] bool reaches(Block* release, Block* allocation, Block* target) {
    auto from = components_.lookup(release);
    auto to = components_.lookup(target);
    if (from.rank != 0) {
      if (to.rank == 0 || from.rank < to.rank) {
        return false;
      }
      if (from.rank == to.rank) {
        if (!from.cyclic || components_.lookup(allocation).rank != from.rank) {
          return from.cyclic;
        }
      } else {
        // A second order pays off when different releases need exact searches.
        if (release_ != nullptr && release_ != release &&
            from.reverseRank == 0) {
          indexReverseOrder();
          from = components_.lookup(release);
          to = components_.lookup(target);
        }
        if (from.reverseRank < to.reverseRank) {
          return false;
        }
      }
    }
    // Keep only the most recent search per region to bound retained space.
    if (release_ != release || allocation_ != allocation) {
      release_ = release;
      allocation_ = allocation;
      reached_ = reachableAfterRelease(release, allocation);
    }
    return reached_.contains(target);
  }

private:
  void indexReverseOrder() {
    unsigned rank = 0;
    for (auto scc =
             llvm::scc_iterator<Region*, ReverseSuccessors>::begin(region_);
         !scc.isAtEnd(); ++scc) {
      ++rank;
      for (auto* block : *scc) {
        components_.find(block)->second.reverseRank = rank;
      }
    }
  }

  struct Component {
    unsigned rank = 0;
    unsigned reverseRank = 0;
    bool cyclic = false;
  };
  Region* region_;
  DenseMap<Block*, Component> components_;
  Block* release_ = nullptr;
  Block* allocation_ = nullptr;
  DenseSet<Block*> reached_;
};

} // namespace

static LogicalResult
verifyQuantumRelease(Operation* operation, Value reference,
                     ReferenceAliases& aliases,
                     DenseMap<Region*, ReleaseReachability>& reachable) {
  auto owner = reference;
  DenseSet<Value> ownerPath;
  for (;;) {
    if (!ownerPath.insert(owner).second) {
      return operation->emitOpError("cannot trace cyclic quantum references");
    }
    if (auto argument = dyn_cast<BlockArgument>(owner); isForwarded(argument)) {
      owner = aliases.getForwardedSource(argument);
      if (!owner) {
        return operation->emitOpError(
            "cannot determine ownership of the released reference across a "
            "control-flow merge");
      }
      continue;
    }
    auto* definition = owner.getDefiningOp();
    if (auto load = dyn_cast_or_null<memref::LoadOp>(definition)) {
      owner = load.getMemref();
      if (const auto* buffer = aliases.getBuffer(owner)) {
        if (const auto* slot = buffer->getSlot(load.getIndices())) {
          auto initializer = slot->initializer;
          owner = initializer.getValue();
        }
      }
    } else if (auto source = getQuantumViewSource(definition)) {
      owner = source;
    } else {
      break;
    }
  }
  if (auto argument = dyn_cast<BlockArgument>(owner);
      argument && isa<func::FuncOp>(argument.getOwner()->getParentOp()) &&
      argument.getOwner() == &argument.getOwner()->getParent()->front()) {
    return operation->emitOpError(
        "cannot deallocate a borrowed quantum argument");
  }
  if (auto* repeated = getEnclosingRepetitiveRegion(operation);
      repeated != nullptr && repeated != getEnclosingRepetitiveRegion(owner)) {
    return operation->emitOpError(
        "cannot deallocate a captured quantum reference in a repeated region");
  }

  auto* alloc = owner.getDefiningOp();
  auto* reset = isa_and_nonnull<qc::AllocOp, memref::AllocOp>(alloc)
                    ? alloc->getBlock()
                    : nullptr;
  const auto mayEnterBeforeRelease = [&](BlockArgument argument) {
    auto* block = argument.getOwner();
    auto* region = block->getParent();
    auto* release = region->findAncestorOpInRegion(*operation);
    if (!release || block == release->getBlock()) {
      return true;
    }
    // Only paths starting with this incoming alias can affect its lifetime.
    return release->getBlock() != reset && block->mightHaveTerminator() &&
           block->getNumSuccessors() != 0 &&
           reachable.try_emplace(region, region)
               .first->second.reaches(block, reset, release->getBlock());
  };
  const auto checkUse = [&](Operation* user) -> LogicalResult {
    if (user != operation && insideMutuallyExclusiveRegions(user, operation)) {
      return success();
    }
    for (auto* release = operation; release->getParentRegion() != nullptr;
         release = release->getParentOp()) {
      auto* region = release->getParentRegion();
      auto* ancestor = region->findAncestorOpInRegion(*user);
      if (ancestor == nullptr) {
        continue;
      }
      auto* block = release->getBlock();
      auto* target = ancestor->getBlock();
      bool follows = block == target && release != ancestor &&
                     release->isBeforeInBlock(ancestor);
      if (!follows && target != reset && !target->hasNoPredecessors() &&
          block->mightHaveTerminator() && block->getNumSuccessors() != 0) {
        auto& search = reachable.try_emplace(region, region).first->second;
        follows = search.reaches(block, reset, target);
      }
      if (follows) {
        return user->emitOpError("quantum reference used after deallocation");
      }
      break;
    }
    return success();
  };
  DenseSet<Value> checkedBuffers;
  DenseSet<Value> checkedStaticSites;
  SmallVector<Value> references{reference};
  DenseSet<Value> visited;
  while (!references.empty()) {
    auto current = references.pop_back_val();
    if (!visited.insert(current).second) {
      continue;
    }
    if (auto source = getQuantumViewSource(current.getDefiningOp())) {
      references.push_back(source);
    }
    if (auto load = current.getDefiningOp<memref::LoadOp>()) {
      if (failed(checkUse(load))) {
        return failure();
      }
      auto storage = load.getMemref();
      if (const auto* buffer = aliases.getBuffer(storage)) {
        if (const auto* slot = buffer->getSlot(load.getIndices())) {
          auto initializer = slot->initializer;
          references.push_back(initializer.getValue());
        }
      }
    }
    if (auto ref = current.getDefiningOp<qc::StaticOp>()) {
      auto sites = aliases.getStaticReferences(ref);
      if (checkedStaticSites.insert(sites.front()).second) {
        llvm::append_range(references, sites);
      }
    }
    if (auto argument = dyn_cast<BlockArgument>(current);
        isForwarded(argument)) {
      if (auto source = aliases.getForwardedSource(argument)) {
        references.push_back(source);
      }
    }
    for (auto& use : current.getUses()) {
      auto* user = use.getOwner();
      if (failed(checkUse(user))) {
        return failure();
      }
      if (auto branch = dyn_cast<BranchOpInterface>(user)) {
        if (auto argument =
                branch.getSuccessorBlockArgument(use.getOperandNumber());
            argument && (aliases.getForwardedSource(*argument) ||
                         mayEnterBeforeRelease(*argument))) {
          references.push_back(*argument);
        }
      }
      if (auto store = dyn_cast<memref::StoreOp>(user);
          store && store.getValue() == current) {
        auto storage = store.getMemref();
        if (const auto* buffer = aliases.getBuffer(storage)) {
          if (const auto* slot = buffer->getSlot(store.getIndices());
              slot != nullptr && slot->initializer == store) {
            llvm::append_range(references, slot->loads);
            if (checkedBuffers.insert(storage).second &&
                llvm::any_of(buffer->lastCalls, [&](const auto& entry) {
                  return failed(checkUse(entry.second));
                })) {
              return failure();
            }
          }
        }
      }
      // A register release affects its elements. An element release does not
      // affect other slots, so the slot traversal never enqueues its buffer.
      if (isa<memref::LoadOp>(user) || getQuantumViewSource(user)) {
        for (auto result : user->getResults()) {
          if (isa<qc::QubitType>(getElementTypeOrSelf(result.getType()))) {
            references.push_back(result);
          }
        }
      }
    }
  }
  return success();
}

bool mlir::qc::hasLocalRelease(Operation* allocation) {
  if (allocation->getNumResults() != 1) {
    return false;
  }
  auto reference = allocation->getResult(0);
  return llvm::any_of(reference.getUsers(), [&](Operation* user) {
    return user->getBlock() == allocation->getBlock() &&
           getReleasedQuantumReference(user) == reference;
  });
}

LogicalResult mlir::qc::verifyQuantumReleaseOrder(Operation* root) {
  ReferenceAliases aliases(root);
  DenseMap<Region*, ReleaseReachability> reachable;
  auto result = root->walk([&](Operation* operation) {
    auto reference = getReleasedQuantumReference(operation);
    return reference && failed(verifyQuantumRelease(operation, reference,
                                                    aliases, reachable))
               ? WalkResult::interrupt()
               : WalkResult::advance();
  });
  return success(!result.wasInterrupted());
}
