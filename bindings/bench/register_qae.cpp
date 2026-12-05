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
#include "nanobind/stl/map.h"         // NOLINT(misc-include-cleaner)
#include "nanobind/stl/optional.h"    // NOLINT(misc-include-cleaner)
#include "nanobind/stl/pair.h"        // NOLINT(misc-include-cleaner)
#include "nanobind/stl/string.h"      // NOLINT(misc-include-cleaner)
#include "nanobind/stl/string_view.h" // NOLINT(misc-include-cleaner)
#include "nanobind/stl/vector.h"      // NOLINT(misc-include-cleaner)

#include <cstddef>
#include <optional>
#include <string>
#include <utility>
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
              "bins, or None for amplification rounds. Ties select the lower "
              "probability.");
  nb::enum_<bench::QAEMethod>(m, "Method", "Amplitude estimation method.")
      .value("CANONICAL", bench::QAEMethod::Canonical)
      .value("MAXIMUM_LIKELIHOOD", bench::QAEMethod::MaximumLikelihood)
      .value("ITERATIVE", bench::QAEMethod::Iterative);
  nb::class_<bench::QAEOptions>(
      m, "Options", "Parameters for one amplitude estimation circuit.")
      .def(nb::init<bench::QAEProblem, bench::QAEMethod, std::optional<size_t>,
                    std::optional<size_t>, std::optional<size_t>>(),
           nb::kw_only(), "problem"_a, "method"_a = bench::QAEMethod::Canonical,
           "precision"_a = nb::none(), "round_index"_a = nb::none(),
           "iterations"_a = nb::none())
      .def_ro("problem", &bench::QAEOptions::problem,
              "The state preparation and good-state set.")
      .def_ro("method", &bench::QAEOptions::method,
              "The amplitude estimation method.")
      .def_ro("precision", &bench::QAEOptions::precision,
              "The number of canonical phase bits, from 1 through 31.")
      .def_ro("round_index", &bench::QAEOptions::roundIndex,
              "The zero-based maximum-likelihood round, from 0 through 30.")
      .def_ro(
          "iterations", &bench::QAEOptions::iterations,
          R"pb(The number of iterative QAE Grover iterations, from zero through :math:`2^{31}-1`.)pb");
  auto benchmark = nb::class_<bench::QAE>(
      m, "QAE",
      "A validated benchmark for one quantum amplitude estimation circuit.");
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
           "Compare counts with the ideal distribution and decode the estimate "
           "for canonical QAE.");
  registerBenchmarkIO(benchmark, &bench::qaeFromInstanceSpecificationJSON,
                      &bench::qaeFromManifestJSON);
  benchmark.def_static(
      "estimate_maximum_likelihood",
      [](const std::vector<std::pair<bench::QAE, bench::Counts>>& batches) {
        auto estimate = [&] {
          const nb::gil_scoped_release release;
          return bench::QAE::estimateMaximumLikelihood(batches);
        }();
        return unwrapBenchmark(std::move(estimate));
      },
      "batches"_a,
      R"pb(Fit the good-state probability from maximum-likelihood rounds.

Pass (round, counts) pairs in any order. Include each round of the same
problem once, starting at round zero and leaving no gaps. If several
probabilities maximize the likelihood, the fit returns one of them. The
likelihood search cost grows exponentially with the number of rounds.)pb");
  nb::class_<bench::IQAEEstimation>(
      m, "IterativeEstimation",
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
    ValueError: The counts are invalid or estimation has already ended.
        Disjoint intervals and batch exhaustion also raise this error and
        end estimation.)pb");
}

} // namespace mqt
