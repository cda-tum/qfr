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
#include "bench/IQAE.hpp"
#include "bench/JSON.hpp"
#include "bench/QAEProblem.hpp"

#include "register_benchmark.hpp"

#include "nanobind/nanobind.h"
#include "nanobind/stl/map.h"         // NOLINT(misc-include-cleaner)
#include "nanobind/stl/optional.h"    // NOLINT(misc-include-cleaner)
#include "nanobind/stl/pair.h"        // NOLINT(misc-include-cleaner)
#include "nanobind/stl/string.h"      // NOLINT(misc-include-cleaner)
#include "nanobind/stl/string_view.h" // NOLINT(misc-include-cleaner)

#include <cstddef>

namespace mqt {

namespace nb = nanobind;
using namespace nb::literals;

// NOLINTNEXTLINE(misc-use-internal-linkage)
void registerIQAE(const nb::module_& m) {
  nb::class_<bench::IQAEOptions>(
      m, "Options",
      "Parameters for one iterative quantum amplitude estimation round.")
      .def(nb::init<bench::QAEProblem, size_t>(), nb::kw_only(), "problem"_a,
           "iterations"_a = 0)
      .def_ro("problem", &bench::IQAEOptions::problem,
              "The state preparation and good-state set.")
      .def_ro(
          "iterations", &bench::IQAEOptions::iterations,
          R"pb(The number of Grover iterations, from zero through :math:`2^{31}-1`.)pb");
  auto benchmark =
      nb::class_<bench::IQAE>(m, "IQAE",
                              "A validated benchmark for one iterative quantum "
                              "amplitude estimation round.");
  benchmark.def("__init__", benchmarkInit(&bench::IQAE::create), "options"_a)
      .def_prop_ro("options", &bench::IQAE::options,
                   nb::rv_policy::reference_internal,
                   "The resolved benchmark parameters.")
      .def_prop_ro("output", &bench::IQAE::output,
                   nb::rv_policy::reference_internal,
                   "The logical output register.")
      .def("probability", benchmarkOutcome(&bench::IQAE::probability),
           "outcome"_a, "Return the ideal probability of an outcome.")
      .def("evaluate", benchmarkMethod(&bench::IQAE::evaluate), "counts"_a,
           "Compare sampled counts with the ideal distribution.");
  registerBenchmarkIO(benchmark, &bench::iqaeFromInstanceSpecificationJSON,
                      &bench::iqaeFromManifestJSON);
  nb::class_<bench::IQAEEstimation>(
      m, "Estimation",
      R"pb(Choose successive IQAE rounds from their measured counts.

Use fresh, independent batches of equal size. The final confidence interval
has width at most twice epsilon.)pb")
      .def("__init__", benchmarkInit(&bench::IQAEEstimation::create),
           "problem"_a, nb::kw_only(), "epsilon"_a, "confidence"_a = 0.95,
           "max_batches"_a = 100)
      .def_prop_ro(
          "next_round", &bench::IQAEEstimation::nextRound,
          "The next circuit to execute, or None when estimation has ended.")
      .def_prop_ro("interval", &bench::IQAEEstimation::interval,
                   "The current lower and upper bounds on the probability.")
      .def(
          "observe",
          [](bench::IQAEEstimation& self, const bench::Counts& counts) {
            return unwrapBenchmark(self.observe(counts));
          },
          "counts"_a,
          R"pb(Update the probability bounds from the current round and return them.

Raises:
    ValueError: The counts are invalid, the intervals are disjoint, the batch
        budget is exhausted, or estimation has already ended.)pb");
}

} // namespace mqt
