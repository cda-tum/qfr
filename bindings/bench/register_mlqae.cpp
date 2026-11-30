/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "bench/Evaluation.hpp"
#include "bench/JSON.hpp"
#include "bench/MLQAE.hpp"
#include "bench/QAEProblem.hpp"

#include "register_benchmark.hpp"

#include "nanobind/nanobind.h"
#include "nanobind/stl/map.h"         // NOLINT(misc-include-cleaner)
#include "nanobind/stl/pair.h"        // NOLINT(misc-include-cleaner)
#include "nanobind/stl/string.h"      // NOLINT(misc-include-cleaner)
#include "nanobind/stl/string_view.h" // NOLINT(misc-include-cleaner)
#include "nanobind/stl/vector.h"      // NOLINT(misc-include-cleaner)

#include <cstddef>
#include <utility>
#include <vector>

namespace mqt {

namespace nb = nanobind;
using namespace nb::literals;

// NOLINTNEXTLINE(misc-use-internal-linkage)
void registerMLQAE(const nb::module_& m) {
  nb::class_<bench::MLQAEOptions>(m, "Options",
                                  "Parameters for one maximum-likelihood "
                                  "quantum amplitude estimation round.")
      .def(nb::init<bench::QAEProblem, size_t>(), nb::kw_only(), "problem"_a,
           "round_index"_a)
      .def_ro("problem", &bench::MLQAEOptions::problem,
              "The state preparation and good-state set.")
      .def_ro("round_index", &bench::MLQAEOptions::roundIndex,
              R"pb(The zero-based round index, from 0 through 30.

Round zero applies one Grover iteration. Each subsequent round doubles it.)pb");
  auto benchmark = nb::class_<bench::MLQAE>(
      m, "MLQAE",
      "A validated benchmark for one maximum-likelihood quantum amplitude "
      "estimation round.");
  benchmark.def("__init__", benchmarkInit(&bench::MLQAE::create), "options"_a)
      .def_prop_ro("options", &bench::MLQAE::options,
                   nb::rv_policy::reference_internal,
                   "The resolved benchmark parameters.")
      .def_prop_ro("output", &bench::MLQAE::output,
                   nb::rv_policy::reference_internal,
                   "The logical output register.")
      .def("probability", benchmarkOutcome(&bench::MLQAE::probability),
           "outcome"_a, "Return the ideal probability of an outcome.")
      .def("evaluate", benchmarkMethod(&bench::MLQAE::evaluate), "counts"_a,
           "Compare sampled counts with the ideal distribution.");
  registerBenchmarkIO(benchmark, &bench::mlqaeFromInstanceSpecificationJSON,
                      &bench::mlqaeFromManifestJSON);
  benchmark.def_static(
      "estimate",
      [](const std::vector<std::pair<bench::MLQAE, bench::Counts>>& batches) {
        auto estimate = [&] {
          const nb::gil_scoped_release release;
          return bench::MLQAE::estimate(batches);
        }();
        return unwrapBenchmark(std::move(estimate));
      },
      "batches"_a,
      R"pb(Estimate the good-state probability from all rounds together.

Pass (round, counts) pairs in any order. Include each round of the same
problem once, starting at round zero and leaving no gaps. If several
probabilities maximize the likelihood, the fit returns one of them. The
likelihood search cost grows exponentially with the number of rounds.)pb");
}

} // namespace mqt
