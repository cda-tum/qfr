/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "ResonatorScheduler.h"

#include "mlir/Support/LLVM.h"

#include "llvm/ADT/ArrayRef.h"
#include "llvm/ADT/DenseMap.h"
#include "llvm/ADT/DenseSet.h"
#include "llvm/ADT/SmallVector.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <optional>
#include <vector>

namespace mlir::resonator {

namespace {

using Patch = SmallVector<size_t>;

} // namespace

// Even patches hold single-site gates and odd patches hold commuting CZs.
static std::vector<Patch> buildPatches(ArrayRef<Gate> gates) {
  struct Layers {
    size_t lastSingle = 0;
    size_t nextSingle = 0;
  };
  DenseMap<uint64_t, Layers> layers;
  std::vector<Patch> patches;
  for (size_t i = 0; i < gates.size(); ++i) {
    const auto& [a, b] = gates[i];
    // Insert both sites before taking references into the dense map.
    if (b) {
      layers.try_emplace(*b);
    }
    auto& left = layers[a];
    auto layer = left.nextSingle;
    if (b) {
      auto& right = layers.at(*b);
      layer = std::max(left.lastSingle, right.lastSingle) + 1;
      left.nextSingle = std::max(left.nextSingle, layer + 1);
      right.nextSingle = std::max(right.nextSingle, layer + 1);
    } else {
      left.lastSingle = layer;
    }
    if (layer >= patches.size()) {
      patches.resize(layer + 1);
    }
    patches[layer].push_back(i);
  }
  return patches;
}

static void scheduleCZPatch(ArrayRef<Gate> gates, ArrayRef<size_t> patch,
                            const DenseSet<uint64_t>& bridges,
                            std::optional<uint64_t> resident,
                            std::vector<ScheduledGate>& output) {
  if (patch.size() == 1) {
    const auto index = patch.front();
    const auto& [a, b] = gates[index];
    // Both endpoints cover the edge. Reuse an occupied endpoint first,
    // then prefer one that can bridge the following rotation patch.
    if (resident != a && resident != b) {
      resident = !bridges.contains(a) && bridges.contains(*b) ? *b : a;
    }
    output.push_back({index, resident});
    return;
  }
  struct Bucket {
    // Keep entries in the per-site map compact. Most sites have few edges.
    SmallVector<size_t, 4> edges;
    size_t degree = 0;
  };
  DenseMap<uint64_t, Bucket> buckets;
  SmallVector<uint64_t> sites;
  for (size_t edge = 0; edge < patch.size(); ++edge) {
    const auto& [a, b] = gates[patch[edge]];
    for (const auto site : {a, *b}) {
      auto [it, inserted] = buckets.try_emplace(site);
      if (inserted) {
        sites.push_back(site);
      }
      it->second.edges.push_back(edge);
      ++it->second.degree;
    }
  }

  // Degrees only decrease. Lazy removal from degree lists visits at most
  // one stale entry per covered edge. Ties follow deterministic insertion
  // order, independent of the hash table's iteration order.
  // A high-degree patch can allocate many empty bins.
  std::vector<SmallVector<uint64_t, 2>> byDegree;
  for (const auto site : sites) {
    const auto degree = buckets.at(site).degree;
    if (degree >= byDegree.size()) {
      byDegree.resize(degree + 1);
    }
    byDegree[degree].push_back(site);
  }
  std::vector<bool> seen(patch.size());
  const auto cover = [&](uint64_t site) {
    auto& bucket = buckets.at(site);
    bucket.degree = 0;
    for (const auto edge : bucket.edges) {
      if (seen[edge]) {
        continue;
      }
      seen[edge] = true;
      const auto& [a, b] = gates[patch[edge]];
      const auto other = a == site ? *b : a;
      const auto degree = --buckets.at(other).degree;
      if (degree != 0) {
        byDegree[degree].push_back(other);
      }
    }
  };
  SmallVector<uint64_t> order;
  if (resident && buckets.contains(*resident)) {
    order.push_back(*resident);
    cover(*resident);
  }

  // Reserve a final bucket that can also start the next CZ patch.
  std::optional<uint64_t> last;
  size_t bestDegree = 0;
  for (const auto site : sites) {
    const auto degree = buckets.at(site).degree;
    if (degree > bestDegree && bridges.contains(site)) {
      last = site;
      bestDegree = degree;
    }
  }
  if (last) {
    cover(*last);
  }
  for (auto degree = byDegree.size() - 1; degree > 0; --degree) {
    for (const auto site : byDegree[degree]) {
      if (buckets.at(site).degree == degree) {
        order.push_back(site);
        cover(site);
      }
    }
  }
  if (last) {
    order.push_back(*last);
  }

  // An edge belongs to both endpoint buckets. Emit it at the first visited
  // endpoint, using its instruction index to distinguish repeated CZs.
  seen.assign(patch.size(), false);
  for (const auto site : order) {
    for (const auto edge : buckets.at(site).edges) {
      if (!seen[edge]) {
        output.push_back({patch[edge], site});
        seen[edge] = true;
      }
    }
  }
}

std::vector<ScheduledGate> schedule(ArrayRef<Gate> gates) {
  const auto patches = buildPatches(gates);
  std::vector<ScheduledGate> output;
  output.reserve(gates.size());
  std::optional<uint64_t> resident;
  for (size_t p = 0; p < patches.size(); ++p) {
    const auto& patch = patches[p];
    if (p % 2 == 0) {
      for (const auto index : patch) {
        if (resident == gates[index].a) {
          resident.reset();
        }
        output.push_back({index, resident});
      }
      continue;
    }
    DenseSet<uint64_t> bridges;
    if (p + 2 < patches.size()) {
      for (const auto index : patches[p + 2]) {
        bridges.insert(gates[index].a);
        bridges.insert(*gates[index].b);
      }
      for (const auto index : patches[p + 1]) {
        bridges.erase(gates[index].a);
      }
    }
    scheduleCZPatch(gates, patch, bridges, resident, output);
    resident = output.back().resident;
  }
  return output;
}

} // namespace mlir::resonator
