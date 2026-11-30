# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

"""QDMI Qiskit Backend.

Provides a Qiskit BackendV2-compatible interface to QDMI devices.
"""

from __future__ import annotations

__lazy_modules__ = {
    "mqt.core.mlir",
    "mqt.core.mlir._qdmi",
    "mqt.core.mlir._qiskit",
    "mqt.core.plugins.qiskit.exceptions",
    "mqt.core.plugins.qiskit.job",
    "mqt.core.qdmi",
    "mqt.core.qdmi.builtin_driver",
    "numbers",
    "qiskit.circuit",
    "qiskit.circuit.library",
    "qiskit.primitives",
    "qiskit.transpiler",
}

from numbers import Integral
from typing import TYPE_CHECKING, Any, cast

from qiskit.circuit import (
    Barrier,
    BreakLoopOp,
    ContinueLoopOp,
    ControlFlowOp,
    ControlledGate,
    ForLoopOp,
    Gate,
    IfElseOp,
    Parameter,
    QuantumCircuit,
    Store,
    SwitchCaseOp,
    WhileLoopOp,
)
from qiskit.circuit.library import (
    MCPhaseGate,
    MCXGate,
    get_standard_gate_name_mapping,
)
from qiskit.primitives import BackendEstimatorV2, BackendSamplerV2
from qiskit.providers import BackendV2, Options, QubitProperties
from qiskit.transpiler import InstructionProperties, Target

from mqt.core.mlir import (
    CompiledProgram,
    CompilerTarget,
    ProgramCapability,
    compile_program,
    serialize_program,
)
from mqt.core.mlir._qdmi import Context
from mqt.core.mlir._qiskit import UnsupportedNativeOperationError, target_instruction
from mqt.core.plugins.qiskit.exceptions import (
    CircuitValidationError,
    TranslationError,
    UnsupportedDeviceError,
    UnsupportedOperationError,
)
from mqt.core.plugins.qiskit.job import QDMIJob
from mqt.core.qdmi import open_ddsim_device
from mqt.core.qdmi.builtin_driver import open_device

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Mapping, Sequence
    from typing import Unpack

    from qiskit.circuit import Instruction
    from qiskit.circuit.parameterexpression import ParameterValueType
    from qiskit.transpiler import CouplingMap

    from mqt.core.mlir import CompilationOptions, TargetEnvironment
    from mqt.core.plugins.qiskit.provider import QDMIProvider
    from mqt.core.qdmi import Device as QDMIDevice
    from mqt.core.qdmi import Job as QDMIJobHandle
    from mqt.core.typing import QDMIJobParameters, QDMISessionParameters, QiskitEstimatorOptions, QiskitSamplerOptions

    ParametersType = Mapping[Parameter, ParameterValueType] | Iterable[ParameterValueType]
    SubmitPrograms = Callable[[Sequence[int], Sequence[CompiledProgram], int, TargetEnvironment], QDMIJobHandle | None]

__all__ = ["DDSIMBackend", "QDMIBackend"]

# DDSIM reads its job seed as a positive native int.
_MAX_SEED = 2**31 - 1


def __dir__() -> list[str]:
    return __all__


class QDMIBackend(BackendV2):
    """A Qiskit BackendV2 adapter for QDMI devices.

    The backend queries the device's supported gates and qubit placements to
    construct a :class:`~qiskit.transpiler.Target`. Compile a circuit for that
    target with Qiskit's transpiler, or use :meth:`compile`, before calling
    :meth:`run`. Running a circuit validates and submits it without further
    synthesis or routing.

    Use :meth:`from_device_id` to open a configured device, or
    :class:`~mqt.core.plugins.qiskit.provider.QDMIProvider` to discover devices
    available through the driver.

    Args:
        device: QDMI device wrapper.
        provider: The provider instance that created this backend.

    Examples:
        Open a backend by stable device ID:

        >>> backend = QDMIBackend.from_device_id("mqt.ddsim.default")
    """

    def __init__(
        self,
        device: QDMIDevice,
        provider: QDMIProvider | None = None,
        *,
        device_id: str | None = None,
    ) -> None:
        """Initialize the backend with a QDMI device wrapper.

        Args:
            device: QDMI device wrapper.
            provider: Provider instance that created this backend.
            device_id: Stable ID for the opened device, if known.

        Raises:
            UnsupportedDeviceError: If the device cannot be represented in Qiskit's Target model.
        """
        super().__init__(name=device.name(), provider=provider, backend_version=device.version())
        self._device = device
        self._device_id = device_id
        try:
            self._context = Context(device)
            self._environment = self._context.environment
        except ValueError as exc:
            raise UnsupportedDeviceError(str(exc)) from exc
        self.last_job: QDMIJob | None = None
        self._target = self._build_target()

    @classmethod
    def from_device_id(
        cls,
        device_id: str,
        *,
        provider: QDMIProvider | None = None,
        **session_parameters: Unpack[QDMISessionParameters],
    ) -> QDMIBackend:
        """Open a client-visible QDMI device and adapt it for Qiskit.

        Args:
            device_id: Stable ID reported by the QDMI driver.
            provider: Provider to associate with the backend.
            session_parameters: Optional device-session parameters for the MQT Core QDMI driver.

        Returns:
            A Qiskit backend for a fresh QDMI device session.
        """
        return cls(
            device=open_device(device_id, **session_parameters),
            provider=provider,
            device_id=device_id,
        )

    @property
    def device(self) -> QDMIDevice:
        """The QDMI device the backend runs on."""
        return self._device

    @property
    def device_id(self) -> str | None:
        """Stable QDMI device ID, if known."""
        return self._device_id

    def sampler(self, **options: Unpack[QiskitSamplerOptions]) -> BackendSamplerV2:
        """Construct Qiskit's native sampler with typed keyword options.

        Returns:
            A sampler that executes on this backend.
        """
        return BackendSamplerV2(backend=self, options=dict(options))

    def estimator(self, **options: Unpack[QiskitEstimatorOptions]) -> BackendEstimatorV2:
        """Construct Qiskit's native estimator with typed keyword options.

        Returns:
            An estimator that executes on this backend.
        """
        return BackendEstimatorV2(backend=self, options=dict(options))

    @property
    def target(self) -> Target:
        """The Target describing the capabilities of the backend."""
        return self._target

    @property
    def provider(self) -> Any | None:  # ruff:ignore[any-type]
        """The provider that created the backend."""
        return self._provider

    @property
    def max_circuits(self) -> int | None:
        """The maximum number of circuits that can be run in a single job."""
        return None

    @property
    def options(self) -> Options:
        """The backend options."""
        return self._options

    @classmethod
    def _default_options(cls) -> Options:
        """Return default backend options.

        Returns:
            Default options with shots=1024, memory=False, and max_retries=0.
        """
        return Options(shots=1024, memory=False, max_retries=0)

    def _job_parameters(self, options: Mapping[str, object]) -> QDMIJobParameters:  # ruff:ignore[no-self-use]
        """Validate and encode backend-specific execution options before submission.

        Subclasses declare supported options in :meth:`_default_options` and
        override this hook to map their values to QDMI custom job parameters.
        An override replaces this implementation and must handle every option
        it declares. The mapping contains resolved backend defaults and per-run
        overrides, excluding the base options ``shots``, ``memory``, and
        ``max_retries``. This hook runs once, before any job is submitted, and
        must not submit jobs or mutate backend options.

        Args:
            options: Effective execution options for every circuit in this run.

        Returns:
            Custom keyword arguments for :meth:`~mqt.core.qdmi.Device.submit_job`.

        Raises:
            CircuitValidationError: If an option has no submission mapping.
        """
        if options:
            msg = f"Unsupported execution options: {', '.join(sorted(options))}"
            raise CircuitValidationError(msg)
        return {}

    def _batch_submitter(self, job_parameters: QDMIJobParameters, count: int) -> SubmitPrograms:
        """Capture submission state for the programs of one run and their later retries.

        Returns:
            Callable that submits selected programs, returning None if the provider declines the group.
        """
        del count
        context = self._context
        return lambda _indices, programs, shots, destination: context.try_submit(
            programs, shots, destination=destination, **job_parameters
        )

    def _build_target(self) -> Target:
        """Project the shared device snapshot into Qiskit's physical positions.

        Returns:
            The placeable native operations and their calibration.

        Raises:
            UnsupportedDeviceError: If no computational sites remain.
            UnsupportedOperationError: If Qiskit cannot represent a capability.
        """
        snapshot = self._environment.target
        max_site_id = snapshot.max_site_id
        placeable = snapshot.placeable_sites
        if max_site_id is None or not placeable:
            msg = "The device has no sites with single-qubit gates and measurement."
            raise UnsupportedDeviceError(msg)
        self._native_width = max_site_id + 1
        width = self._native_width
        placeable_sites: set[int] | None = None
        if len(placeable) < width:
            placeable_sites = set(placeable)
            width = max(placeable) + 1
        self._placeable_sites = placeable_sites
        target = Target(description=f"QDMI device: {self.name}", num_qubits=width)
        standard = get_standard_gate_name_mapping()
        variants: dict[
            tuple[str, int | None, int, tuple[float | None, ...], tuple[tuple[float, float] | None, ...]],
            tuple[Instruction | type[Instruction], dict[tuple[int, ...] | None, InstructionProperties], str],
        ] = {}
        self._operation_aliases: dict[str, set[str]] = {}
        projections: list[
            tuple[CompilerTarget.OperationCapability, Instruction | type[Instruction], str, str | None]
        ] = []
        for capability in snapshot.operations:
            name = capability.canonical_name
            if name == "barrier":
                continue
            variadic = capability.arity.kind == CompilerTarget.OperationArityKind.VARIADIC
            gate: Instruction | type[Instruction] | None = target_instruction(capability, standard)
            if gate is None and variadic:
                gate = {"mcx": MCXGate, "mcp": MCPhaseGate}.get(name)
                if gate is None:
                    msg = f"Qiskit cannot represent variadic native operation {capability.name!r}."
                    raise UnsupportedOperationError(msg)
            elif gate is None:
                gate = Gate(
                    name, capability.arity.value, [Parameter(f"p{i}") for i in range(capability.num_parameters)]
                )
            name = ("mcphase" if gate is MCPhaseGate else name) if isinstance(gate, type) else gate.name
            projections.append((capability, gate, name, capability.name if capability.name != name else None))
            if variadic and not isinstance(gate, type):
                projections.extend(
                    (capability, controlled, controlled.name, None)
                    for controlled in standard.values()
                    if isinstance(controlled, ControlledGate)
                    and controlled.base_gate is not None
                    and controlled.base_gate.name == gate.name
                    and len(controlled.params) == capability.num_parameters
                    and controlled.ctrl_state == (1 << controlled.num_ctrl_qubits) - 1
                )
                if name in {"x", "p"}:
                    projections.append((
                        capability,
                        MCXGate if name == "x" else MCPhaseGate,
                        "mcx" if name == "x" else "mcphase",
                        None,
                    ))
        reserved_names = {name for _, _, name, _ in projections}
        projections.sort(key=lambda item: bool(item[0].fixed_parameters or item[0].parameter_bounds))
        next_suffix: dict[str, int] = {}
        unit = snapshot.duration_unit
        seconds_per_unit = {"s": 1.0, "ms": 1e-3, "us": 1e-6, "ns": 1e-9, "ps": 1e-12, "fs": 1e-15}
        seconds_per_tick = seconds_per_unit.get(unit.unit) if unit is not None else None
        scale_factor = unit.scale_factor if unit is not None else 1.0

        def seconds(duration: int | None) -> float | None:
            if duration is None:
                return None
            if seconds_per_tick is None:
                msg = "Cannot convert device timing metadata to seconds without a supported duration unit."
                raise UnsupportedOperationError(msg)
            return duration * scale_factor * seconds_per_tick

        for capability, projected_gate, name, reported_name in projections:
            gate = projected_gate
            fixed = capability.fixed_parameters
            bounds = capability.parameter_bounds
            if not isinstance(gate, type):
                offset = capability.num_parameters - len(gate.params)
                fixed = fixed[offset:]
                bounds = bounds[offset:]
            key = (
                name,
                None if isinstance(gate, type) else gate.num_qubits,
                capability.num_parameters,
                tuple(fixed),
                tuple(bounds),
            )
            if key not in variants:
                if not isinstance(gate, type):
                    gate = gate.copy()
                    if fixed:
                        gate.params = [
                            value if value is not None else parameter
                            for parameter, value in zip(gate.params, fixed, strict=True)
                        ]
                variant = name
                suffix = next_suffix.get(name, 0)
                if suffix:
                    variant = f"{name}_{suffix}"
                    while variant in reserved_names:
                        suffix += 1
                        variant = f"{name}_{suffix}"
                next_suffix[name] = suffix + 1
                variants[key] = (gate, {}, variant)
            _, properties, variant = variants[key]
            if reported_name is not None:
                self._operation_aliases.setdefault(variant, set()).add(reported_name)
            default_duration = capability.duration
            default_fidelity = capability.fidelity
            for placement in capability.site_tuples or [None]:
                locus = tuple(placement.sites) if placement is not None else None
                if locus in properties or (
                    locus is not None and placeable_sites is not None and not placeable_sites.issuperset(locus)
                ):
                    continue
                duration = placement.duration if placement is not None else None
                fidelity = placement.fidelity if placement is not None else None
                effective_fidelity = default_fidelity if fidelity is None else fidelity
                properties[locus] = InstructionProperties(
                    duration=seconds(default_duration if duration is None else duration),
                    error=None if effective_fidelity is None else 1.0 - effective_fidelity,
                )
        for (_, _, _, _, bounds), (gate, properties, name) in variants.items():
            if not properties:
                continue
            if isinstance(gate, type):
                target.add_instruction(gate, name=name)
            else:
                target.add_instruction(
                    gate,
                    {None: properties[None]} if None in properties else properties,
                    name=name,
                    angle_bounds=list(bounds) or None,
                )
        capabilities = {capability.capability_id for capability in self._environment.payload_specification.capabilities}
        for capability, name, instruction in (
            (ProgramCapability.FORWARD_BRANCHING, "if_else", IfElseOp),
            (ProgramCapability.COUNTED_ITERATION, "for_loop", ForLoopOp),
            (ProgramCapability.CONDITIONAL_LOOP, "while_loop", WhileLoopOp),
            (ProgramCapability.CONDITIONAL_LOOP, "break_loop", BreakLoopOp),
            (ProgramCapability.CONDITIONAL_LOOP, "continue_loop", ContinueLoopOp),
            (ProgramCapability.MULTIWAY_BRANCHING, "switch_case", SwitchCaseOp),
        ):
            if capability in capabilities:
                target.add_instruction(instruction, name=name)
        if ProgramCapability.CLASSICAL_ASSIGNMENT in capabilities:
            target.add_instruction(Store, name="store")
        target.add_instruction(Barrier, name="barrier")
        if timed_sites := snapshot.sites_with_coherence_times:
            properties = [QubitProperties()] * width
            for site in timed_sites:
                if placeable_sites is None or site.id in placeable_sites:
                    properties[site.id] = QubitProperties(t1=seconds(site.t1), t2=seconds(site.t2))
            target.qubit_properties = properties
        return target

    @property
    def coupling_map(self) -> CouplingMap | None:
        """Explicit coupling constraints, without expanding all-to-all devices."""
        if self._environment.target.connectivity_kind == CompilerTarget.ConnectivityKind.ALL_TO_ALL:
            return None
        return super().coupling_map

    def _check_native_width(self, circuit: QuantumCircuit) -> None:
        """Check the circuit fits in the device's physical address space.

        Raises:
            CircuitValidationError: If the circuit exceeds the addressable width.
        """
        if circuit.num_qubits > self._native_width:
            msg = (
                f"Circuit has {circuit.num_qubits} qubits, "
                f"but the native device has {self._native_width} addressable positions."
            )
            raise CircuitValidationError(msg)

    def validate_circuit(self, circuit: QuantumCircuit, *, native: bool = False) -> None:
        """Check the circuit against the backend's projected Qiskit target.

        Args:
            circuit: Native or unmapped circuit to check.
            native: Also check physical sites and parameter values.

        Raises:
            CircuitValidationError: If the circuit exceeds the device width.
            UnsupportedOperationError: If an instruction is not supported.
        """  # ruff:ignore[docstring-extraneous-exception] The width check raises CircuitValidationError.
        if native:
            self._check_native_width(circuit)
        names: dict[str, list[str]] = {}
        classes: list[tuple[type[Instruction], str]] = []
        for name in self.target.operation_names:
            gate = self.target.operation_from_name(name)
            if isinstance(gate, type):
                classes.append((gate, name))
            operation_name = name if isinstance(gate, type) else gate.name
            names.setdefault(operation_name, []).append(name)
            for reported in self._operation_aliases.get(name, ()):
                names.setdefault(reported, []).append(name)
        pending: list[tuple[QuantumCircuit, Sequence[int]]] = [(circuit, range(circuit.num_qubits))]
        while pending:
            block, indices = pending.pop()
            if not native and not block.has_control_flow_op() and names.keys() >= block.count_ops().keys():
                continue
            for instruction in block.data:
                operation = instruction.operation
                if operation.name == "barrier":
                    continue
                candidates = names.get(operation.name)
                if candidates is None:
                    candidates = [name for gate, name in classes if isinstance(operation, gate)]
                if not native and candidates and not isinstance(operation, ControlFlowOp):
                    continue
                qargs = tuple(indices[block.find_bit(bit).index] for bit in instruction.qubits)
                if isinstance(operation, ControlFlowOp):
                    if operation.name not in self._target.operation_names:
                        msg = f"Unsupported control flow operation: '{operation.name}'"
                        raise UnsupportedOperationError(msg)
                    pending.extend((body, qargs) for body in reversed(operation.blocks))
                    continue
                if (
                    native
                    and (self._placeable_sites is None or self._placeable_sites.issuperset(qargs))
                    and any(
                        self._target.instruction_supported(name, qargs=qargs, parameters=operation.params)
                        for name in candidates
                    )
                ):
                    continue
                msg = (
                    f"Operation '{operation.name}' with parameters {operation.params} "
                    f"is not advertised on native device qubits {qargs}. "
                    "Use backend.compile to compile and place logical circuits."
                )
                raise UnsupportedOperationError(msg)

    def _preprocess_circuit(self, circuit: QuantumCircuit) -> QuantumCircuit:  # ruff:ignore[no-self-use]
        """Rewrite a bound circuit before validation and conversion.

        Called once per circuit in :meth:`run`, after parameter binding and
        before operation-support validation and program conversion.
        Subclasses may override this to enforce receiver-specific input
        requirements. The default implementation returns the circuit unchanged.

        Args:
            circuit: The bound circuit to preprocess.

        Returns:
            The (possibly rewritten) circuit to use for validation and conversion.
        """
        return circuit

    def compile(
        self,
        circuits: QuantumCircuit | Sequence[QuantumCircuit],
        *,
        options: CompilationOptions | None = None,
    ) -> CompiledProgram | list[CompiledProgram]:
        """Compile circuits to the backend's native gates and execution format.

        Returns:
            One compiled program, or an ordered list for a sequence.
        """
        circuits = (
            self._preprocess_circuit(circuits)
            if isinstance(circuits, QuantumCircuit)
            else [self._preprocess_circuit(circuit) for circuit in circuits]
        )
        result = compile_program(circuits, target=self._environment, options=options)
        if isinstance(result, list):
            assert all(isinstance(program, CompiledProgram) for program in result)
            return cast("list[CompiledProgram]", result)
        assert isinstance(result, CompiledProgram)
        return result

    def run(
        self,
        run_input: QuantumCircuit | CompiledProgram | Sequence[QuantumCircuit | CompiledProgram],
        parameter_values: Sequence[ParametersType] | None = None,
        **options: Any,  # ruff:ignore[any-type]
    ) -> QDMIJob:
        """Submit native circuits without running compilation or routing.

        Use ``backend.run(backend.compile(circuit))`` when compilation is needed.
        Compiled programs are submitted unchanged. Serialization
        can normalize terminal measurements and retain their output mapping;
        it does not change the compiled quantum operations or placement.

        Args:
            run_input: Native circuits or compiled programs, individually or in a sequence.
            parameter_values: Optional parameter values to bind to the circuits. If provided, must be a sequence
                with one entry per circuit. Each entry can be either a dictionary mapping parameters to values,
                or a sequence of values in the order of circuit.parameters.
            **options: Execution options: nonnegative integer ``shots`` and ``max_retries``, and boolean ``memory``.
                Memory requires genuine QDMI SHOTS results. Simulator seeds are unsupported.
                Subclasses may declare additional options and encode them in ``_job_parameters``.

        Returns:
            Job handle for the execution. For multiple circuits, the job aggregates results from all circuits.

        Raises:
            CircuitValidationError: If circuit validation fails (e.g., invalid shots, unbound parameters,
                parameter_values length mismatch).
            UnsupportedOperationError: If a circuit contains unsupported operations.
            JobSubmissionError: If job submission to the device fails.
            TranslationError: If serialization of the native program fails.

        Examples:
            Run a single circuit with parameter values:

            >>> from qiskit.circuit import Parameter, QuantumCircuit
            >>> theta = Parameter("theta")
            >>> qc = QuantumCircuit(1)
            >>> qc.ry(theta, 0)
            >>> qc.measure_all()
            >>> job = backend.run(qc, parameter_values=[{theta: 1.5708}])

            Run multiple circuits with different parameter values:

            >>> qc1 = QuantumCircuit(1)
            >>> qc1.ry(theta, 0)
            >>> qc1.measure_all()
            >>> qc2 = QuantumCircuit(1)
            >>> qc2.ry(theta, 0)
            >>> qc2.measure_all()
            >>> job = backend.run([qc1, qc2], parameter_values=[{theta: 0.5}, {theta: 1.5}])
        """  # ruff:ignore[docstring-extraneous-exception] Job submission raises JobSubmissionError.
        self.last_job = None
        circuits = [run_input] if isinstance(run_input, (QuantumCircuit, CompiledProgram)) else run_input

        if not circuits:
            msg = "No circuits provided to run. At least one circuit is required."
            raise CircuitValidationError(msg)

        if parameter_values is not None and len(parameter_values) != len(circuits):
            msg = (
                f"Length of parameter_values ({len(parameter_values)}) must match "
                f"the number of circuits ({len(circuits)})"
            )
            raise CircuitValidationError(msg)

        # Native primitives pass an unset seed even to backends without a seed option.
        if "seed_simulator" not in self._options and options.get("seed_simulator") is None:
            options.pop("seed_simulator", None)
        if unsupported := options.keys() - self._options.keys():
            msg = f"Unsupported execution options: {', '.join(sorted(unsupported))}"
            raise CircuitValidationError(msg)

        shots_opt = options.get("shots", self._options.shots)
        if not isinstance(shots_opt, Integral) or isinstance(shots_opt, bool):
            msg = f"Invalid 'shots' value: {shots_opt!r}"
            raise CircuitValidationError(msg)
        shots = int(shots_opt)
        if shots < 0:
            msg = f"'shots' must be >= 0, got {shots}"
            raise CircuitValidationError(msg)
        memory = options.get("memory", self._options.memory)
        if not isinstance(memory, bool):
            msg = f"Invalid 'memory' value: {memory!r}"
            raise CircuitValidationError(msg)

        max_retries = options.get("max_retries", self._options.max_retries)
        if isinstance(max_retries, bool) or not isinstance(max_retries, Integral) or max_retries < 0:
            msg = f"max_retries must be a nonnegative integer, got {max_retries!r}."
            raise CircuitValidationError(msg)
        max_retries = int(max_retries)
        effective_options = {**dict(self._options), **options}
        job_parameters = self._job_parameters({
            name: value for name, value in effective_options.items() if name not in {"shots", "memory", "max_retries"}
        })
        prepared_programs: list[CompiledProgram] = []
        # Prepare every circuit before submitting any job, so validation cannot leave a partial batch.

        for idx, circuit in enumerate(circuits):
            if isinstance(circuit, CompiledProgram):
                if parameter_values is not None and parameter_values[idx] is not None:
                    msg = "Parameter bindings do not apply to compiled programs."
                    raise CircuitValidationError(msg)
                prepared_programs.append(circuit)
                continue
            if not isinstance(circuit, QuantumCircuit):
                msg = "run accepts QuantumCircuit or CompiledProgram inputs."
                raise CircuitValidationError(msg)
            bound_circuit = circuit
            if parameter_values is not None:
                try:
                    bound_circuit = circuit.assign_parameters(parameter_values[idx])
                    bound_circuit.name = circuit.name
                except Exception as exc:
                    msg = f"Failed to bind parameters for circuit {idx}: {exc}"
                    raise CircuitValidationError(msg) from exc

            # Validate circuit has no unbound parameters
            if bound_circuit.parameters:
                params = ", ".join(sorted(p.name for p in bound_circuit.parameters))
                msg = (
                    f"Circuit contains unbound parameters: {params}. Provide `parameter_values` or bind them manually."
                )
                raise CircuitValidationError(msg)

            bound_circuit = self._preprocess_circuit(bound_circuit)
            self._check_native_width(bound_circuit)
            try:
                prepared_programs.append(serialize_program(bound_circuit, target=self._environment))
            except UnsupportedNativeOperationError as exc:
                msg = f"{exc} Use backend.compile to compile and place logical circuits."
                raise UnsupportedOperationError(msg) from exc
            except Exception as exc:
                msg = f"Failed to serialize circuit {idx}: {exc}"
                raise TranslationError(msg) from exc

        job = QDMIJob(
            self,
            prepared_programs,
            shots=shots,
            memory=memory,
            max_retries=max_retries,
            job_parameters=job_parameters,
        )
        self.last_job = job
        job.submit()
        return job


class DDSIMBackend(QDMIBackend):
    """Sample circuits with explicit measurements on the MQT Core DD simulator.

    Use ``sampler()`` for Sampler V2 and ``estimator()`` for sampled
    Estimator V2. ``seed_simulator`` accepts ``None`` or a positive signed
    32-bit integer. ``max_workers=0`` selects automatic concurrency; use 1
    for serial sampling.

    Args:
        num_qubits: Maximum circuit width, from 1 to 65,535. None selects
            the full simulator capacity. Set this to the required width
            to limit target construction and transpiler circuit expansion.
    """

    def __init__(self, num_qubits: int | None = None) -> None:
        """Create a sampling backend with its own QDMI session."""
        device = open_ddsim_device(num_qubits)
        super().__init__(device, device_id=device.id)

    @classmethod
    def _default_options(cls) -> Options:
        options = super()._default_options()
        options.update_options(seed_simulator=None, max_workers=0)
        return options

    @staticmethod
    def _job_parameters(options: Mapping[str, object]) -> QDMIJobParameters:
        seed = options["seed_simulator"]
        if seed is not None:
            if isinstance(seed, bool) or not isinstance(seed, Integral) or seed not in range(1, _MAX_SEED + 1):
                msg = "seed_simulator must be None or an integer from 1 to 2147483647"
                raise ValueError(msg)
            seed = int(seed)
        workers = options["max_workers"]
        if isinstance(workers, bool) or not isinstance(workers, Integral) or int(workers) not in range(2**31):
            msg = "max_workers must be an integer from 0 to 2147483647 (0 selects automatic concurrency)"
            raise ValueError(msg)
        return {"custom1": seed, "custom3": int(workers)}

    def _batch_submitter(self, job_parameters: QDMIJobParameters, count: int) -> SubmitPrograms:
        """Give circuit ``i`` of a run the DDSIM seed ``seed_simulator + i`` in every job.

        Returns:
            Callable that submits consecutive programs with their seeds and declines other groups.

        Raises:
            ValueError: If the run needs a seed above the signed 32-bit range.
        """
        seed = job_parameters.get("custom1")
        if seed is None:
            return super()._batch_submitter(job_parameters, count)
        assert isinstance(seed, int)
        if seed + count - 1 > _MAX_SEED:
            msg = f"seed_simulator + number of circuits - 1 must not exceed {_MAX_SEED}, got {seed + count - 1}"
            raise ValueError(msg)
        context = self._context

        def submit(
            indices: Sequence[int], programs: Sequence[CompiledProgram], shots: int, destination: TargetEnvironment
        ) -> QDMIJobHandle | None:
            # DDSIM seeds program j of a job with custom1 + j.
            if any(index != indices[0] + offset for offset, index in enumerate(indices)):
                return None
            parameters: QDMIJobParameters = {**job_parameters, "custom1": seed + indices[0]}
            return context.try_submit(programs, shots, destination=destination, **parameters)

        return submit
