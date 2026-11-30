# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

"""Qiskit backend integration."""

import qiskit.circuit
import qiskit.transpiler

import mqt.core.mlir
import mqt.core.qdmi

class UnsupportedNativeOperationError(ValueError):
    """The device does not advertise this operation on the given qubits."""

def target_projection(
    target: mqt.core.mlir.CompilerTarget, standard: dict[str, qiskit.circuit.Instruction]
) -> tuple[
    int,
    list[
        tuple[
            mqt.core.mlir.CompilerTarget.OperationCapability,
            qiskit.circuit.Instruction | None,
            dict[tuple[int, ...] | None, qiskit.transpiler.InstructionProperties | None],
        ]
    ],
    list[tuple[int, float | None, float | None]],
]:
    """Project ordered placements and coherence times for Qiskit."""

class ResultDecodingError(ValueError):
    """The provider result violates its declared shot count or output layout."""

def readout(
    job: mqt.core.qdmi.Job,
    width: int,
    shots: int,
    program_index: int,
    layout: mqt.core.mlir.ResultLayout | None,
    *,
    memory: bool,
) -> dict[str, object]:
    """Return Qiskit hexadecimal counts and optional ordered memory.

    Args:
        job: Completed provider job whose results are read.
        width: Number of classical output bits. Zero yields empty counts and memory.
        shots: Expected number of shots.
        program_index: Program within a multi-program job.
        layout: Projection from provider output to logical classical bits.
        memory: Read ordered SHOTS and derive counts from those same samples.
            When false, read the provider histogram instead.

    Returns:
        A dictionary with ``counts`` and, when requested, ``memory``. Keys use
        lowercase hexadecimal strings without a machine-word width limit.

    Raises:
        ResultDecodingError: Results violate the declared shot count or layout.
        RuntimeError: The device cannot return the requested counts or shots.
    """
