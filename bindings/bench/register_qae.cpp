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

#include "register_benchmark.hpp"

#include "nanobind/nanobind.h"
#include "nanobind/stl/function.h"    // NOLINT(misc-include-cleaner)
#include "nanobind/stl/map.h"         // NOLINT(misc-include-cleaner)
#include "nanobind/stl/optional.h"    // NOLINT(misc-include-cleaner)
#include "nanobind/stl/pair.h"        // NOLINT(misc-include-cleaner)
#include "nanobind/stl/string.h"      // NOLINT(misc-include-cleaner)
#include "nanobind/stl/string_view.h" // NOLINT(misc-include-cleaner)
#include "nanobind/stl/vector.h"      // NOLINT(misc-include-cleaner)

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace mqt {
namespace nb = nanobind;
using namespace nb::literals;

namespace {
template <auto estimate, class... Args>
auto runEstimator(const bench::QAEProblem& problem,
                  const std::function<bench::Counts(const bench::QAE&)>& run,
                  Args... args) {
  return runBenchmarkWorkflow(run, [&](bench::QAERun callback) {
    return estimate(problem, args..., callback);
  });
}

} // namespace

// NOLINTNEXTLINE(misc-use-internal-linkage)
void registerQAE(nb::module_& m) {
  nb::class_<bench::QAEProblem>(
      m, "Problem", "A good-state set and its total preparation probability.")
      .def(nb::init<std::vector<std::string>, double>(), nb::kw_only(),
           "good_states"_a, "amplitude"_a)
      .def_ro("good_states", &bench::QAEProblem::goodStates,
              "Distinct big-endian good states, all of the "
              "same width (1-63 bits). At least one state of each kind is "
              "required.")
      .def_ro(
          "amplitude", &bench::QAEProblem::amplitude,
          "The total good-state probability in [0, 1] before amplification.");
  nb::class_<bench::QAEOptions>(m, "Options",
                                R"pb(Parameters for one QAE circuit.

Supply exactly one of precision and iterations.)pb")
      .def(nb::init<bench::QAEProblem, std::optional<size_t>,
                    std::optional<size_t>>(),
           nb::kw_only(), "problem"_a, "precision"_a = nb::none(),
           "iterations"_a = nb::none())
      .def_ro("problem", &bench::QAEOptions::problem,
              "The state preparation and good-state set.")
      .def_ro("precision", &bench::QAEOptions::precision,
              "The number of phase bits (1-31) for canonical QAE.")
      .def_ro(
          "iterations", &bench::QAEOptions::iterations,
          R"pb(The Grover power from 0 through :math:`2^{31}-1` for an amplification experiment.)pb");
  auto qae = nb::class_<bench::QAE>(
      m, "QAE", R"pb(A validated quantum amplitude estimation benchmark.

Preparation is uniform within the good and bad states. The circuit measures
phase bits for precision or data bits for iterations.)pb");
  qae.def("__init__", benchmarkInit(&bench::QAE::create), "options"_a)
      .def_prop_ro("options", &bench::QAE::options,
                   nb::rv_policy::reference_internal,
                   "The resolved benchmark parameters.")
      .def_prop_ro("output", &bench::QAE::output,
                   nb::rv_policy::reference_internal,
                   "The logical output register.")
      .def("probability", benchmarkOutcome(&bench::QAE::probability),
           "outcome"_a, "Return the ideal probability of an outcome.")
      .def("evaluate", benchmarkMethod(&bench::QAE::evaluate), "counts"_a,
           "Compare sampled counts with the ideal distribution.");
  registerBenchmarkIO(qae, &bench::qaeFromInstanceSpecificationJSON,
                      &bench::qaeFromManifestJSON);

  m.def("phase_estimation", &runEstimator<bench::phaseEstimation, size_t>,
        "problem"_a, "run"_a, nb::kw_only(), "precision"_a,
        R"pb(Estimate the good-state probability using quantum phase estimation.

Pass a callback that returns counts for a QAE circuit with 1-31 phase bits.
Counts for opposite phases are combined. Ties select the lower probability.)pb");
  m.def(
      "maximum_likelihood", &runEstimator<bench::maximumLikelihood, size_t>,
      "problem"_a, "run"_a, nb::kw_only(), "rounds"_a,
      R"pb(Estimate the good-state probability by maximizing the joint binomial likelihood.

The callback returns counts for each of 1-31 rounds. Grover powers start at one
and double each round. A single round can give several equally likely estimates.)pb");
  m.def(
      "iterative",
      &runEstimator<bench::iterativeAmplitudeEstimation, double, double,
                    size_t>,
      "problem"_a, "run"_a, nb::kw_only(), "epsilon"_a, "confidence"_a = 0.95,
      "max_batches"_a = 100,
      R"pb(Estimate a probability interval by adapting the Grover power to measured counts.

Return lower and upper bounds at most twice epsilon apart. The stated confidence
requires fresh, independent batches of equal size from the callback. Choose
epsilon in (0, 0.5), confidence in (0, 1), and a positive batch budget.

Raises:
    ValueError: The inputs are invalid, the confidence intervals are disjoint,
        or the batch budget is exhausted.)pb");
}
} // namespace mqt
