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

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <optional>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace mlir::resonator {

struct Gate {
  uint64_t a;
  std::optional<uint64_t> b; ///< Second site of a virtual CZ, if present.
};

struct ScheduledGate {
  size_t index;
  std::optional<uint64_t> resident; ///< State held during this operation.
};

namespace detail {

using Patch = std::vector<size_t>;

// Even patches hold single-site gates and odd patches hold commuting CZs.
inline std::vector<Patch> partition(std::span<const Gate> gates) {
  struct Layers {
    size_t lastSingle = 0;
    size_t nextSingle = 0;
  };
  std::unordered_map<uint64_t, Layers> layers;
  std::vector<Patch> patches;
  for (size_t i = 0; i < gates.size(); ++i) {
    const auto& [a, b] = gates[i];
    auto& left = layers[a];
    auto layer = left.nextSingle;
    if (b) {
      auto& right = layers[*b];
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

inline void scheduleCZs(std::span<const Gate> gates, const Patch& patch,
                        const std::unordered_set<uint64_t>& bridges,
                        std::optional<uint64_t> resident,
                        std::vector<ScheduledGate>& output) {
  struct Bucket {
    std::vector<size_t> edges;
    size_t degree = 0;
  };
  std::unordered_map<uint64_t, Bucket> buckets;
  std::vector<uint64_t> sites;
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
  std::vector<std::vector<uint64_t>> byDegree(patch.size() + 1);
  for (const auto site : sites) {
    byDegree[buckets.at(site).degree].push_back(site);
  }
  std::vector<bool> seen(patch.size());
  const auto cover = [&](const uint64_t site) {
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
  std::vector<uint64_t> order;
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
  for (auto degree = patch.size(); degree > 0; --degree) {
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

} // namespace detail

/// Schedule one-qubit gates and virtual CZs on a single shared resonator.
///
/// Both endpoints of each CZ must be valid residents. One-qubit gates retain
/// their order relative to every gate touching their site. The caller must
/// restore an idle bus at the end. Based on Hopf, Burgholzer
/// and Wille, DATE 2026, Algorithms 1 and 2 (doi:10.5281/zenodo.19644108).
[[nodiscard]] inline std::vector<ScheduledGate>
schedule(std::span<const Gate> gates) {
  const auto patches = detail::partition(gates);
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
    std::unordered_set<uint64_t> bridges;
    if (p + 2 < patches.size()) {
      for (const auto index : patches[p + 2]) {
        bridges.insert(gates[index].a);
        bridges.insert(*gates[index].b);
      }
      for (const auto index : patches[p + 1]) {
        bridges.erase(gates[index].a);
      }
    }
    detail::scheduleCZs(gates, patch, bridges, resident, output);
    resident = output.back().resident;
  }
  return output;
}

} // namespace mlir::resonator
