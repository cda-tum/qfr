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
#include "bench/QAE.hpp"
#include "bench/QAEProblem.hpp"

#include "register_benchmark.hpp"

#include "nanobind/nanobind.h"
#include "nanobind/stl/map.h"         // NOLINT(misc-include-cleaner)
#include "nanobind/stl/string.h"      // NOLINT(misc-include-cleaner)
#include "nanobind/stl/string_view.h" // NOLINT(misc-include-cleaner)
#include "nanobind/stl/vector.h"      // NOLINT(misc-include-cleaner)

#include <cstddef>
#include <string>
#include <vector>

namespace mqt {

namespace nb = nanobind;
using namespace nb::literals;

// NOLINTNEXTLINE(misc-use-internal-linkage)
void registerQAE(const nb::module_& m) {
  nb::class_<bench::QAEProblem>(
      m, "Problem", "A good-state set and its total preparation probability.")
      .def(nb::init<std::vector<std::string>, double>(), nb::kw_only(),
           "good_states"_a, "amplitude"_a)
      .def_ro(
          "good_states", &bench::QAEProblem::goodStates,
          R"pb(The distinct big-endian bitstrings that count as good outcomes.

Each bitstring has the same width, from 1 through 1023 bits. At least one
basis state must remain outside the good set.)pb")
      .def_ro("amplitude", &bench::QAEProblem::amplitude,
              "The total probability of the good states before amplification, "
              "from zero through one.");
  nb::class_<bench::QAEEvaluation, bench::Evaluation>(
      m, "Evaluation",
      "Reference scores and the probability estimated from phase measurements.")
      .def_ro("estimate", &bench::QAEEvaluation::estimate,
              "The estimate from the most frequent pair of opposite phase "
              "bins. Ties select the lower probability.");
  nb::class_<bench::QAEOptions>(
      m, "Options", "Parameters for canonical quantum amplitude estimation.")
      .def(nb::init<bench::QAEProblem, size_t>(), nb::kw_only(), "problem"_a,
           "precision"_a)
      .def_ro("problem", &bench::QAEOptions::problem,
              "The state preparation and good-state set.")
      .def_ro("precision", &bench::QAEOptions::precision,
              R"pb(The number of phase bits, from 1 through 31.)pb");
  auto benchmark = nb::class_<bench::QAE>(
      m, "QAE",
      "A validated benchmark for canonical quantum amplitude estimation.");
  benchmark.def("__init__", benchmarkInit(&bench::QAE::create), "options"_a)
      .def_prop_ro("options", &bench::QAE::options,
                   nb::rv_policy::reference_internal,
                   "The resolved benchmark parameters.")
      .def_prop_ro("output", &bench::QAE::output,
                   nb::rv_policy::reference_internal,
                   "The logical output register.")
      .def("probability", benchmarkOutcome(&bench::QAE::probability),
           "outcome"_a, "Return the ideal probability of an outcome.")
      .def("evaluate", benchmarkMethod(&bench::QAE::evaluate), "counts"_a,
           "Estimate the good-state probability and compare the phase counts "
           "with the ideal distribution.");
  registerBenchmarkIO(benchmark, &bench::qaeFromInstanceSpecificationJSON,
                      &bench::qaeFromManifestJSON);
}

} // namespace mqt
