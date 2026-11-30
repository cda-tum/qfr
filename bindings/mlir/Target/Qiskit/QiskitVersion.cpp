/*
 * Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
 * Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
 * All rights reserved.
 *
 * SPDX-License-Identifier: MIT
 *
 * Licensed under the MIT License
 */

#include "QiskitVersion.h"

#include "mqt/Compiler/NativeGates.h"
#include "mqt/Compiler/Target.h"

#include "Qiskit.h"
#include "Result.hpp"

// Keep the translation interface visible where the factory is instantiated.
#include "QiskitTranslation.h" // IWYU pragma: keep

#include "nanobind/nanobind.h"
#include "nanobind/stl/optional.h"
#include "nanobind/stl/string.h"

#include "llvm/ADT/ArrayRef.h"
#include "llvm/ADT/DenseSet.h"
#include "llvm/ADT/STLExtras.h"
#include "llvm/ADT/StringRef.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace mqt::bindings::qiskit {
namespace nb = nanobind;

llvm::StringRef
standardGateName(const mlir::CompilerTarget::OperationCapability& capability) {
  const auto name = capability.canonicalName();
  return name == "gphase" ? "global_phase" : name;
}

nb::object nativeGate(const std::string_view name, nb::handle standardGates,
                      const nb::list& parameters) {
  const auto alias = mlir::nativeGateAlias(mlir::canonicalOperationName(name));
  if (!alias || alias->numNativeParameters() != nb::len(parameters)) {
    return nb::none();
  }
  const auto circuit = nb::module_::import_("qiskit.circuit");
  nb::list arguments;
  size_t next = 0;
  for (const auto fixed : alias->parameters) {
    arguments.append(fixed ? nb::object(nb::float_(*fixed))
                           : nb::object(parameters[next++]));
  }
  const nb::object standard = standardGates[alias->canonicalName.data()];
  auto definition = circuit.attr("QuantumCircuit")(alias->numQubits);
  definition.attr("append")(standard.attr("base_class")(*arguments),
                            definition.attr("qubits"));
  definition.attr("global_phase") = alias->globalPhase;
  auto gate = circuit.attr("Gate")(nb::str(name.data(), name.size()),
                                   alias->numQubits, parameters);
  gate.attr("definition") = definition;
  return gate;
}

static nb::object
targetInstruction(const mlir::CompilerTarget::OperationCapability& capability,
                  const nb::dict& standard) {
  if (const auto alias = capability.nativeAlias()) {
    const auto circuit = nb::module_::import_("qiskit.circuit");
    const auto fixed = capability.fixedParameters();
    nb::list parameters;
    for (const auto [index, value] : llvm::enumerate(alias->parameters)) {
      if (value) {
        continue;
      }
      parameters.append(
          index < fixed.size() && fixed[index]
              ? nb::object(nb::float_(*fixed[index]))
              : circuit.attr("Parameter")("p" + std::to_string(index)));
    }
    return nativeGate(capability.name().str(), standard, parameters);
  }
  const auto name = standardGateName(capability);
  nb::object gate = standard.get(nb::str(name.data(), name.size()), nb::none());
  if (gate.is_none() ||
      nb::cast<size_t>(gate.attr("num_qubits")) != capability.arity().value() ||
      nb::len(nb::object(gate.attr("params"))) != capability.numParameters()) {
    return nb::none();
  }
  return gate;
}

nb::tuple targetProjection(nb::handle snapshot, const nb::dict& standard) {
  const auto& target = nb::cast<const mlir::CompilerTarget&>(snapshot);
  const auto subset = target.placeableSiteSubset();
  const auto placeable = subset ? llvm::ArrayRef(*subset) : target.siteIds();
  if (placeable.empty()) {
    return nb::make_tuple(0, nb::list(), nb::list());
  }
  llvm::DenseSet<mlir::CompilerTarget::SiteId> allowed;
  if (subset) {
    allowed.insert(placeable.begin(), placeable.end());
  }
  const auto placeableSite = [&](auto site) {
    return !subset || allowed.contains(site);
  };
  const auto& unit = target.durationUnit();
  const auto secondsPerTick = unit ? unit->seconds() : std::nullopt;
  const auto seconds =
      [secondsPerTick](std::optional<uint64_t> value) -> std::optional<double> {
    return value && secondsPerTick
               ? std::optional(static_cast<double>(*value) * *secondsPerTick)
               : std::nullopt;
  };
  const auto instructionProperties =
      nb::module_::import_("qiskit.transpiler").attr("InstructionProperties");
  nb::list_builder operations(target.operations().size());
  for (const auto& operation : target.operations()) {
    const auto calibration =
        [&](const mlir::CompilerTarget::SiteTuple* locus) -> nb::object {
      auto duration = locus ? locus->duration() : std::nullopt;
      auto fidelity = locus ? locus->fidelity() : std::nullopt;
      duration = duration ? duration : operation.duration();
      fidelity = fidelity ? fidelity : operation.fidelity();
      const auto time = seconds(duration);
      const auto error =
          fidelity ? std::optional(1. - *fidelity) : std::nullopt;
      return time || error ? instructionProperties(time, error) : nb::none();
    };
    nb::dict properties;
    if (operation.siteTuples().empty()) {
      properties[nb::none()] = calibration(nullptr);
    }
    for (const auto& placement : operation.siteTuples()) {
      if (!llvm::all_of(placement.sites(), placeableSite)) {
        continue;
      }
      nb::tuple_builder sites(placement.sites().size());
      for (const auto site : placement.sites()) {
        sites.put(site);
      }
      properties[sites.commit()] = calibration(&placement);
    }
    operations.put(nb::make_tuple(
        nb::cast(&operation, nb::rv_policy::reference_internal, snapshot),
        targetInstruction(operation, standard), std::move(properties)));
  }
  nb::list coherence;
  if (secondsPerTick) {
    for (const auto& site : target.sites()) {
      if (site.hasCoherenceTimes() && placeableSite(site.id())) {
        coherence.append(
            nb::make_tuple(site.id(), seconds(site.t1()), seconds(site.t2())));
      }
    }
  }
  const auto width =
      static_cast<uint64_t>(*std::ranges::max_element(placeable)) + 1;
  return nb::make_tuple(width, operations.commit(), coherence);
}

namespace {
using Factory = std::unique_ptr<VersionedTranslation> (*)();

struct Selection {
  Factory factory = nullptr;
  uint32_t minimum = 0;
};
} // namespace

[[nodiscard]] static Selection selectVersion(uint32_t version) {
  Selection selected;
  if ((version >> 24U) == 2U) {
#define MQT_QISKIT_VERSION(minor, patch, release, range)                       \
  {                                                                            \
    constexpr auto min =                                                       \
        (2U << 24U) | (minor##U << 16U) | (patch##U << 8U) | 0xf0U;            \
    if (version >= min && min > selected.minimum) {                            \
      selected = {createQiskit2_##minor, min};                                 \
    }                                                                          \
  }
#include "SupportedVersions.inc"
#undef MQT_QISKIT_VERSION
  }
  return selected;
}

bool supportsVersion(llvm::StringRef version) {
  uint32_t major = 0;
  uint32_t minor = 0;
  uint32_t patch = 0;
  if (version.consumeInteger(10, major) || !version.consume_front(".") ||
      version.consumeInteger(10, minor)) {
    return false;
  }
  if (version.consume_front(".") && version.consumeInteger(10, patch)) {
    return false;
  }
  if (major > 255 || minor > 255 || patch > 255) {
    return false;
  }
  const bool prerelease =
      version.consume_front("a") || version.consume_front("b") ||
      version.consume_front("rc") || version.consume_front(".dev");
  if (prerelease || version.consume_front(".post")) {
    unsigned serial = 0;
    if (version.consumeInteger(10, serial)) {
      return false;
    }
  }
  if (version.consume_front("+")) {
    if (version.empty() || version.find_first_not_of(
                               "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTU"
                               "VWXYZ0123456789.-") != llvm::StringRef::npos) {
      return false;
    }
  } else if (!version.empty()) {
    return false;
  }
  const auto stage = prerelease ? 0U : 0xf0U;
  return selectVersion((major << 24U) | (minor << 16U) | (patch << 8U) | stage)
             .factory != nullptr;
}

std::unique_ptr<VersionedTranslation> selectTranslation() {
  const auto qiskit = nb::module_::import_("qiskit");
  const auto version = nb::cast<uint32_t>(
      nb::module_::import_("qiskit._accelerate.capi").attr("API_VERSION"));
  const auto [factory, selectedMinimum] = selectVersion(version);
  if (factory != nullptr) {
    static bool warned = false;
    if (!warned && (version >> 16U) > (selectedMinimum >> 16U)) {
      const auto warning =
          nb::module_::import_("mqt.core").attr("UntestedVersionWarning");
      const auto adapter =
          "2." + std::to_string((selectedMinimum >> 16U) & 0xffU);
      const auto message =
          "Qiskit " + nb::cast<std::string>(qiskit.attr("__version__")) +
          " is newer than the newest tested version " + adapter +
          "; using the " + adapter +
          " adapter. Report problems at "
          "https://github.com/munich-quantum-toolkit/core/issues.";
      if (PyErr_WarnEx(warning.ptr(), message.c_str(), 1) < 0) {
        throw nb::python_error();
      }
      warned = true;
    }
    return factory();
  }
  throw std::runtime_error(
      "Qiskit circuit translation does not support installed version '" +
      nb::cast<std::string>(qiskit.attr("__version__")) +
      "'; supported versions: >=2.5.0,<3.0.0");
}

static nb::object resolveTarget(nb::handle source,
                                std::optional<std::string>* name = nullptr) {
  auto target = nb::borrow<nb::object>(source);
  if (nb::isinstance(
          source, nb::module_::import_("qiskit.providers").attr("BackendV2"))) {
    target = source.attr("target");
    if (name != nullptr && !*name) {
      *name = nb::cast<std::string>(source.attr("name"));
    }
  }
  if (!nb::isinstance(
          target, nb::module_::import_("qiskit.transpiler").attr("Target"))) {
    throw nb::type_error("Expected a Qiskit Target or BackendV2");
  }
  return target;
}

mlir::CompilerTarget importTarget(nb::handle target, nb::handle operationNames,
                                  const std::optional<std::string>& name) {
  auto targetName = name;
  const auto resolved = resolveTarget(target, &targetName);
  return selectTranslation()->importTarget(resolved, operationNames, targetName,
                                           false);
}

mlir::CompilerTarget::NativeOperations
importNativeOperations(nb::handle target, nb::handle operationNames) {
  return selectTranslation()->importNativeOperations(
      resolveTarget(target), operationNames, false, std::nullopt);
}

mlir::TargetEnvironment
importTargetEnvironment(nb::handle source, std::optional<size_t> nativeWidth,
                        bool strict) {
  using Target = mlir::CompilerTarget;
  if (nativeWidth == 0U) {
    throw nb::value_error("native_num_qubits must be positive");
  }
  const auto translation = selectTranslation();
  std::optional<std::string> name;
  const auto resolved = resolveTarget(source, nativeWidth ? nullptr : &name);
  auto target =
      nativeWidth
          ? unwrap(Target::forGateSet(translation->importNativeOperations(
                resolved, nb::none(), strict, nativeWidth)))
          : translation->importTarget(resolved, nb::none(), name, strict);
  return {target, translation->payloadSpecification(resolved)};
}

mlir::PayloadSpecification payloadSpecification() {
  return selectTranslation()->payloadSpecification(nb::none());
}

} // namespace mqt::bindings::qiskit
