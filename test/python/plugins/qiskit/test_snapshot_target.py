# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

"""Qiskit projections of the shared immutable compiler target."""

from __future__ import annotations

import json
from io import BytesIO
from types import SimpleNamespace

import numpy as np
import pytest
from qiskit import qpy, transpile
from qiskit.circuit import AnnotatedOperation, ControlModifier, Gate, QuantumCircuit
from qiskit.circuit.library import CU1Gate, CU3Gate, CXGate, MCPhaseGate, MCXGate, U1Gate
from qiskit.quantum_info import Operator

from mqt.core.mlir import (
    CompilerTarget,
    PayloadFormat,
    PayloadSpecification,
    ProgramCapability,
    TargetEnvironment,
    serialize_program,
)
from mqt.core.plugins.qiskit import QDMIBackend
from mqt.core.plugins.qiskit.exceptions import UnsupportedDeviceError, UnsupportedOperationError
from mqt.core.qdmi import ProgramFormat, open_ddsim_device
from mqt.core.qdmi.builtin_driver import open_device


def backend_for_snapshot(monkeypatch: pytest.MonkeyPatch, target: CompilerTarget) -> QDMIBackend:
    """Construct a backend from a prepared snapshot without another device query.

    Returns:
        A backend using the supplied target and OpenQASM payload contract.
    """
    environment = TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QASM3))
    monkeypatch.setattr(
        "mqt.core.plugins.qiskit.backend.Context", lambda _device: SimpleNamespace(environment=environment)
    )
    device = SimpleNamespace(name=lambda: "snapshot", version=lambda: "1.0", operations=list)
    return QDMIBackend(device)  # ty: ignore[invalid-argument-type] Only identity and snapshot lookup are used.


def serialize_native(target: CompilerTarget, circuit: QuantumCircuit) -> None:
    """Serialize a native circuit to OpenQASM 3 for a prepared snapshot."""
    serialize_program(
        circuit, target=TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QASM3))
    )


def test_snapshot_properties_variants_and_opaque_operations(monkeypatch: pytest.MonkeyPatch) -> None:
    """Calibration, aliases, constraints and physical holes survive projection."""
    capability = CompilerTarget.OperationCapability
    site_tuple = CompilerTarget.SiteTuple
    target = CompilerTarget(
        [CompilerTarget.Site(5), CompilerTarget.Site(1, t1=100), CompilerTarget.Site(2, t2=200)],
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            capability("prx", 1, 2, [[1], [2]]),
            capability("gphase", 0, 1),
            capability("measure", 1, 0, [[1], [2], [5]]),
            capability("mcx", CompilerTarget.OperationArity.variadic(2), 0),
            capability("native_family", CompilerTarget.OperationArity.variadic(1), 0),
            capability("rzz", 2, 1, [site_tuple([1, 2], duration=20, fidelity=0.99)], fixed_parameters=[0.5]),
            capability("rzz", 2, 1, [[2, 1]], fixed_parameters=[0.8]),
            capability("custom_native", 2, 1, [[1, 2]], parameter_bounds=[(-1.0, 1.0)]),
            capability("custom_native", 1, 1, [[1]], parameter_bounds=[(-1.0, 1.0)]),
        ]),
        duration_unit=CompilerTarget.DurationUnit("ns", 2.0),
    )
    backend = backend_for_snapshot(monkeypatch, target)
    assert "global_phase" in backend.target.operation_names
    assert backend.num_qubits == 3
    assert set(backend.target["r"]) == {(1,), (2,)}
    assert backend.target["rzz"][1, 2].duration == pytest.approx(40e-9)
    assert backend.target["rzz"][1, 2].error == pytest.approx(0.01)
    coherence = backend.target.qubit_properties
    assert coherence is not None
    assert coherence[1].t1 == pytest.approx(200e-9)
    assert coherence[0].t1 is None
    assert coherence[0].t2 is None
    assert coherence[2].t2 == pytest.approx(400e-9)
    assert backend.coupling_map is None
    circuit = QuantumCircuit(3)
    circuit.rzz(0.8, 2, 1)
    circuit.append(Gate("prx", 1, [0.5, 0.25]), [1])
    circuit.append(Gate("custom_native", 2, [0.2]), [1, 2])
    assert "native_family" not in backend.target.operation_names
    circuit.append(Gate("native_family", 2, []), [1, 2])
    serialize_native(target, circuit)
    single = QuantumCircuit(3)
    single.append(Gate("custom_native", 1, [0.2]), [1])
    serialize_native(target, single)
    circuit.append(Gate("custom_native", 2, [2.0]), [1, 2])
    with pytest.raises(UnsupportedOperationError, match="custom_native"):
        backend.run(circuit)


def test_native_controlled_u_variants(monkeypatch: pytest.MonkeyPatch) -> None:
    """Project the CU3 and CU1 signatures and preserve the device's native names."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        2,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            capability("cu", 2, 3),
            capability("cu3", 2, 3, canonical_name="receiver_rotation"),
            capability("cu1", 2, 1, [[1, 0]]),
            capability("x", 1, 0),
            capability("measure", 1, 0),
        ]),
    )
    backend = backend_for_snapshot(monkeypatch, target)
    assert isinstance(backend.target.operation_from_name("cu3"), CU3Gate)
    assert isinstance(backend.target.operation_from_name("cu1"), CU1Gate)
    circuit = QuantumCircuit(2)
    circuit.append(CU3Gate(0.1, 0.2, 0.3), [0, 1])
    circuit.append(CU1Gate(0.25), [1, 0])
    program = serialize_program(
        circuit,
        target=TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QIR_BASE_STRING)),
    )
    assert isinstance(program.payload, str)
    assert "call void @__quantum__qis__cu__body(" in program.payload
    assert "call void @__quantum__qis__cu1__body(" in program.payload
    qpy_environment = TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QPY))
    program = serialize_program(circuit, target=qpy_environment)
    assert isinstance(program.payload, bytes)
    (restored,) = qpy.load(BytesIO(program.payload))
    assert isinstance(restored.data[1].operation, CU1Gate)
    assert [restored.find_bit(qubit).index for qubit in restored.data[1].qubits] == [1, 0]
    np.testing.assert_allclose(Operator(restored).data, Operator(circuit).data, atol=1e-12)


def test_snapshot_star_target_requires_compiler(monkeypatch: pytest.MonkeyPatch) -> None:
    """Resonators never become Qiskit placement sites or native two-qubit edges."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        [CompilerTarget.Site(0), CompilerTarget.Site(1, t2=100), CompilerTarget.Site(2)],
        connectivity=CompilerTarget.Connectivity([(0, 1), (2, 1)]),
        native_operations=CompilerTarget.NativeOperations([
            capability("r", 1, 2, [[0], [2]]),
            capability("measure", 1, 0, [[0], [2]]),
            capability("move", 2, 0, [[0, 1], [2, 1]]),
            capability("cz", 2, 0, [[0, 1], [2, 1]]),
        ]),
        duration_unit=CompilerTarget.DurationUnit("ns", 1.0),
    )
    backend = backend_for_snapshot(monkeypatch, target)
    assert {"r", "measure", "barrier"} <= backend.target.operation_names
    assert not {"cz", "move"} & backend.target.operation_names
    coherence = backend.target.qubit_properties
    assert coherence is not None
    assert all(properties.t2 is None for properties in coherence)
    circuit = QuantumCircuit(3)
    circuit.cz(0, 2)
    with pytest.raises(UnsupportedOperationError, match=r"backend\.compile"):
        backend.run(circuit)


def test_snapshot_global_operations_stay_global(monkeypatch: pytest.MonkeyPatch) -> None:
    """Wide all-to-all devices retain global support without enumerating pairs."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        65535,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            capability("x", CompilerTarget.OperationArity.variadic(1), 0),
            capability("measure", 1, 0),
        ]),
    )
    backend = backend_for_snapshot(monkeypatch, target)
    assert backend.target["cx"] == {None: backend.target["cx"][None]}
    assert {"x", "cx", "ccx", "mcx"} <= backend.target.operation_names
    assert backend.coupling_map is None
    assert backend.num_qubits == 65535
    assert backend.target.qubit_properties is None


def test_snapshot_without_placeable_sites_is_rejected(monkeypatch: pytest.MonkeyPatch) -> None:
    """Measurement alone does not make a site computational."""
    target = CompilerTarget(
        1,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([CompilerTarget.OperationCapability("measure", 1, 0)]),
    )
    with pytest.raises(UnsupportedDeviceError, match="no sites"):
        backend_for_snapshot(monkeypatch, target)


@pytest.mark.parametrize("declared", [False, True])
def test_snapshot_control_flow_uses_payload_capabilities(monkeypatch: pytest.MonkeyPatch, *, declared: bool) -> None:
    """A payload's forward branching enables if_else without loop support."""
    target = CompilerTarget(
        1,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            CompilerTarget.OperationCapability("x", 1, 0),
            CompilerTarget.OperationCapability("measure", 1, 0),
        ]),
    )
    environment = TargetEnvironment(
        target,
        PayloadSpecification(
            PayloadFormat("openqasm", version="3.0"),
            [ProgramCapability(ProgramCapability.FORWARD_BRANCHING)] if declared else [],
            optional_capabilities_known=True,
        ),
    )
    monkeypatch.setattr(
        "mqt.core.plugins.qiskit.backend.Context", lambda _device: SimpleNamespace(environment=environment)
    )
    device = SimpleNamespace(name=lambda: "snapshot", version=lambda: "1.0")
    backend = QDMIBackend(device)  # ty: ignore[invalid-argument-type] Prepared snapshot fixture.
    assert ("if_else" in backend.target.operation_names) is declared
    assert "store" not in backend.target.operation_names
    assert not {"while_loop", "for_loop", "switch_case"} & backend.target.operation_names


def test_snapshot_fixed_mcx_keeps_its_arity(monkeypatch: pytest.MonkeyPatch) -> None:
    """A fixed native MCX does not advertise arbitrary control counts."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        4,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            capability("x", 1, 0),
            capability("measure", 1, 0),
            capability("mcx", 3, 0),
        ]),
    )
    backend = backend_for_snapshot(monkeypatch, target)
    circuit = QuantumCircuit(4)
    circuit.append(Gate("mcx", 3, []), [0, 1, 2])
    serialize_native(target, circuit)
    circuit.append(Gate("mcx", 4, []), [0, 1, 2, 3])
    with pytest.raises(UnsupportedOperationError, match="mcx"):
        backend.run(circuit)


def test_device_snapshot_retains_opaque_native_gates(monkeypatch: pytest.MonkeyPatch) -> None:
    """Real QDMI descriptors preserve provider gates and exact ordered placements."""
    signatures = [("gpi", 1, [0]), ("gpi2", 1, [1]), ("ms", 3, [0, 1]), ("xy", 1, [1, 0]), ("custom_native", 0, [0])]
    config = {
        "schema-version": 1,
        "name": "Opaque native gates",
        "numQubits": 2,
        "durationUnit": {"unit": "ns", "scaleFactor": 1},
        "qubitProperties": {"defaults": {}, "overrides": []},
        "couplings": [[0, 1], [1, 0]],
        "operations": [
            {"name": name, "numQubits": len(sites), "numParameters": parameters, "sites": [sites]}
            for name, parameters, sites in signatures
        ]
        + [
            {"name": "measure", "numQubits": 1, "numParameters": 0},
            {"name": "x", "numQubits": 1, "numParameters": 0},
        ],
    }
    device = open_device("mqt.sc.default", device_config=json.dumps(config))
    target = CompilerTarget.from_device(device)
    backend = backend_for_snapshot(monkeypatch, target)
    circuit = QuantumCircuit(2)
    for name, parameters, sites in signatures:
        assert name in backend.target.operation_names
        assert set(backend.target[name]) == {tuple(sites)}
        circuit.append(Gate(name, len(sites), [0.25] * parameters), sites)
    program = serialize_program(
        circuit, target=TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QASM3))
    )
    assert isinstance(program.payload, str)
    assert "gpi(0.25) $0;" in program.payload
    assert "ms(0.25, 0.25, 0.25) $0, $1;" in program.payload
    assert "xy(0.25) $1, $0;" in program.payload
    assert "custom_native $0;" in program.payload
    qir = serialize_program(
        circuit,
        target=TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QIR_BASE_STRING)),
    )
    assert isinstance(qir.payload, str)
    assert "declare void @__quantum__qis__gpi__body(double, ptr)" in qir.payload
    circuit.append(Gate("ms", 2, [0.25] * 3), [1, 0])
    with pytest.raises(UnsupportedOperationError, match="ms"):
        backend.run(circuit)


def test_snapshot_variant_names_preserve_native_names(monkeypatch: pytest.MonkeyPatch) -> None:
    """Fixed-parameter variants cannot shadow a device's real native gate."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        2,
        connectivity=CompilerTarget.Connectivity([(0, 1)]),
        native_operations=CompilerTarget.NativeOperations([
            capability("x", 1, 0),
            capability("measure", 1, 0),
            capability("rx", 1, 1, [[0]], fixed_parameters=[0.5]),
            capability("rx", 1, 1, [[1]], fixed_parameters=[0.8]),
            capability("rx_1", 1, 0, [[0]]),
            capability("rx", 1, 1, [[1]]),
            capability("cx", 2, 0, [[0, 1]]),
            capability("barrier", CompilerTarget.OperationArity.variadic(1), 0),
            capability("h", 2, 0, [[0, 1]]),
            capability("zz", 2, 0, [[0, 1]]),
        ]),
    )
    backend = backend_for_snapshot(monkeypatch, target)
    assert backend.target.instruction_supported("rx", (1,), parameters=[0.37])
    assert backend.target.operation_from_name("rx_1").params == []
    assert backend.target.operation_from_name("h").num_qubits == 2
    assert backend.target.operation_from_name("rzz").params == []
    assert "barrier" in backend.target.operation_names
    circuit = QuantumCircuit(2)
    circuit.rx(0.5, 0)
    circuit.rx(0.8, 1)
    circuit.append(Gate("rx_1", 1, []), [0])
    circuit.append(Gate("zz", 2, []), [0, 1])
    program = serialize_program(
        circuit, target=TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QASM3))
    )
    assert isinstance(program.payload, str)
    assert "zz $0, $1;" in program.payload
    coupling = backend.coupling_map
    assert coupling is not None
    assert set(coupling.get_edges()) == {(0, 1)}


def test_snapshot_projects_only_physical_durations(monkeypatch: pytest.MonkeyPatch) -> None:
    """Calibration values cannot be presented as seconds without physical units."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        1,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            capability("x", 1, 0, [CompilerTarget.SiteTuple([0], duration=20, fidelity=0.99)]),
            capability("measure", 1, 0),
        ]),
        duration_unit=CompilerTarget.DurationUnit("dt", 1.0),
    )
    properties = backend_for_snapshot(monkeypatch, target).target["x"][0,]
    assert properties.duration is None
    assert properties.error == pytest.approx(0.01)


def test_braket_aliases_global_duration_and_native_validation(monkeypatch: pytest.MonkeyPatch) -> None:
    """Native Braket spellings share compiler meaning and global calibration."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        2,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            capability("cnot", 2, 0),
            capability("v", 1, 0, duration=12),
            capability("phaseshift", 1, 1),
            capability("measure", 1, 0),
        ]),
        duration_unit=CompilerTarget.DurationUnit("ns", 1.0),
    )
    backend = backend_for_snapshot(monkeypatch, target)
    assert {"cx", "sx", "p"} <= backend.target.operation_names
    assert backend.target["sx"][None].duration == pytest.approx(12e-9)
    circuit = QuantumCircuit(2)
    circuit.sx(0)
    circuit.p(0.3, 0)
    circuit.cx(0, 1)
    serialize_native(target, circuit)


def test_ddsim_target_names_and_native_mcphase() -> None:
    """DDSIM advertises both phase spellings and accepts Qiskit's multi-controlled phase."""
    backend = QDMIBackend(open_ddsim_device(4))
    assert {"cp", "cu1"} <= backend.target.operation_names
    circuit = QuantumCircuit(4)
    circuit.mcp(0.3, [0, 1, 2], 3)
    assert transpile(circuit, backend, optimization_level=0).count_ops() == {"mcphase": 1}


@pytest.mark.parametrize("family", ["mcx", "mcp"])
def test_qpy_named_variadic_controls(monkeypatch: pytest.MonkeyPatch, family: str) -> None:
    """Serialize the projected multi-control family without a generic base gate."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        4,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            capability(family, CompilerTarget.OperationArity.variadic(4), int(family == "mcp")),
            capability("h", 1, 0),
            capability("measure", 1, 0),
        ]),
    )
    backend = backend_for_snapshot(monkeypatch, target)
    gate = MCXGate(3) if family == "mcx" else MCPhaseGate(0.3, 3)
    assert backend.target.operation_from_name(gate.name) is gate.base_class
    environment = TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QPY))
    circuit = QuantumCircuit(4)
    circuit.append(gate, [1, 2, 3, 0])
    program = serialize_program(circuit, target=environment)
    assert isinstance(program.payload, bytes)
    (restored,) = qpy.load(BytesIO(program.payload))
    assert restored.count_ops() == {gate.name: 1}
    np.testing.assert_allclose(Operator(restored).data, Operator(circuit).data, atol=1e-12)


@pytest.mark.parametrize(
    ("name", "parameters", "gate"),
    [
        ("p", 1, AnnotatedOperation(U1Gate(0.25), ControlModifier(1))),
        ("cx", 0, CXGate(ctrl_state=0)),
    ],
    ids=["plain-alias", "open-control"],
)
def test_native_control_matching_preserves_control_semantics(
    name: str, parameters: int, gate: Gate | AnnotatedOperation
) -> None:
    """A two-site plain alias and an opposite control state are both different operations."""
    target = CompilerTarget(
        2,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([CompilerTarget.OperationCapability(name, 2, parameters)]),
    )
    circuit = QuantumCircuit(2)
    circuit.append(gate, [0, 1])
    environment = TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QPY))
    with pytest.raises(ValueError, match=r"is not advertised .* qubits \(0, 1\)"):
        serialize_program(circuit, target=environment)


def test_sparse_global_gates_do_not_enumerate_placements(monkeypatch: pytest.MonkeyPatch) -> None:
    """A missing computational site does not expand global three-qubit support."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        127,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            capability("x", 1, 0),
            capability("measure", 1, 0, [[site] for site in range(126)]),
            capability("ccx", 3, 0),
        ]),
    )
    backend = backend_for_snapshot(monkeypatch, target)
    assert set(backend.target["ccx"]) == {None}


def test_native_pulse_requires_its_declared_native_name() -> None:
    """A one-parameter native pulse cannot be renamed to a two-parameter PRX."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        1,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            capability("prx", 1, 2),
            capability("measure", 1, 0),
        ]),
    )
    circuit = QuantumCircuit(1)
    circuit.append(Gate("gpi", 1, [0.25]), [0])
    with pytest.raises(ValueError, match=r"'gpi' with parameters \[0.25\] is not advertised"):
        serialize_program(
            circuit, target=TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QASM3))
        )


@pytest.mark.parametrize("name", ["gpi", "gpi2"])
@pytest.mark.parametrize("phase", [None, 0.25])
def test_native_r_alias_round_trip(monkeypatch: pytest.MonkeyPatch, name: str, phase: float | None) -> None:
    """Backend pulse definitions are recognized by strict native target import."""
    capability = CompilerTarget.OperationCapability
    target = CompilerTarget(
        1,
        connectivity=CompilerTarget.Connectivity.all_to_all(),
        native_operations=CompilerTarget.NativeOperations([
            capability(name, 1, 1, fixed_parameters=[phase]),
            capability("gphase", 0, 1),
            capability("measure", 1, 0),
        ]),
    )
    backend = backend_for_snapshot(monkeypatch, target)
    restored = TargetEnvironment.from_qiskit(backend.target, strict=True).target
    for original, actual in zip(
        sorted(target.operations, key=lambda op: op.name),
        sorted(restored.operations, key=lambda op: op.name),
        strict=True,
    ):
        assert actual.name == original.name
        assert actual.canonical_name == original.canonical_name
        assert actual.fixed_parameters == original.fixed_parameters
    circuit = QuantumCircuit(1)
    circuit.append(backend.target.operation_from_name(name), [0])
    if phase is None:
        circuit.assign_parameters([0.25], inplace=True)
    program = serialize_program(
        circuit,
        target=TargetEnvironment(target, PayloadSpecification.from_program_format(ProgramFormat.QPY)),
    )
    assert isinstance(program.payload, bytes)
    (decoded,) = qpy.load(BytesIO(program.payload))
    assert decoded.count_ops() == {name: 1}
    np.testing.assert_allclose(Operator(decoded).data, Operator(circuit).data, atol=1e-12)
