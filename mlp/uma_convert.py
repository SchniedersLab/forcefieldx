#!/usr/bin/env python3
"""Export energy-only UMA potentials (mixed or float64 profile) for FFX.

The exported TorchScript module has a float64-only interface and computes only the total energy;
the caller (FFX, via DJL's gradient collector) differentiates it with respect to the positions
(forces) and a strain (virial). The UMA task (e.g. omc, omol) and a neutral singlet state
(charge 0, spin 1) are fixed at export. Importing this module does not parse arguments, load
weights, or write artifacts. See README-UMA.md for the contract.

FAIR-Chem declares torch pins that exclude DJL's libtorch 2.7.1; use the ``uma-djl`` environment
described in README-UMA.md (fairchem-core installed with --no-deps on torch 2.7.1).
Known checkpoints are pinned by SHA-256 (CHECKPOINT_SHA256); others require --allow-unpinned.
"""

import argparse
import copy
import hashlib
import importlib.metadata
import inspect
import json
import math
import os
import platform
import tempfile
import textwrap
import types
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import torch
import torch.nn as nn
from torch import Tensor

import fairchem.core.models.uma.escn_md as escn_md_module
import fairchem.core.models.uma.escn_moe as escn_moe_module
import fairchem.core.models.uma.common.rotation as uma_rotation
import fairchem.core.models.uma.common.quaternion.wigner_d_hybrid as uma_quaternion_wigner
import fairchem.core.models.uma.common.quaternion.wigner_d_custom_kernels as uma_quaternion_kernels
import fairchem.core.models.uma.nn.execution_backends as uma_execution_backends
import fairchem.core.models.uma.nn.embedding as uma_embedding
import fairchem.core.models.uma.nn.mole as uma_mole
import fairchem.core.models.uma.outputs as uma_outputs

from fairchem.core import pretrained_mlip
from fairchem.core.units.mlip_unit.api.inference import InferenceSettings


# ------------------------------------------------------------------
# Export constants
# ------------------------------------------------------------------

EXPORTER_VERSION = "3.0"
INTERFACE_VERSION = 1
# Network precision of each profile; the FFX interface is float64 for both.
PROFILES = {"mixed": torch.float32, "f64": torch.float64}
PROFILE_SUFFIXES = {"mixed": "mixed", "f64": "f64"}
# Positional tensor arguments of the exported ``forward``, in order. DJL's NDList path passes
# tensors positionally, so the order is part of the FFX contract.
FORWARD_ARGUMENTS = ("positions", "atomic_numbers", "cell", "edge_index", "cell_offsets", "strain")
PACKAGES = ("torch", "fairchem-core", "e3nn", "numpy", "ase")

ENERGY_UNITS = "eV"
VIRIAL_UNITS = "eV"
METADATA_FILENAME = "metadata.json"

# Neutral system, baked in at export (non-zero charge would need a new export). FAIR-Chem feeds
# charge and spin to the model for every task, but only the omol task is trained with them: other
# tasks (omc, omat, ...) are trained with spin 0, which is also the native default, so spin 1 would
# be out of distribution there (it changes omc energies by 0.005-0.15 eV). omol uses the neutral
# singlet, spin multiplicity 1.
FIXED_CHARGE = 0
TASK_SPIN = {"omol": 1}
DEFAULT_SPIN = 0


def fixed_spin(task_name: str) -> int:
    return TASK_SPIN.get(task_name, DEFAULT_SPIN)

# A zero cell input means "not periodic"; the graph substitutes this box (Angstrom).
ISOLATED_BOX = 50.0

# FAIR-Chem checkpoint files (resolved through its model cache), pinned by SHA-256.
CHECKPOINT_SHA256 = {
    "uma-s-1p2p1": "b2673b85037b075674c25f55c34ffe1ff1e15db924be977b10a184765df0d5ce",
    "uma-s-1p2p1-ft-d4rev": "7f69ae9952f5d534e2362c56fd8fb25cf2c59e7e562e35b60fe9fbea4bfaf9af",
}
DEFAULT_TASKS = {"uma-s-1p2p1": "omc", "uma-s-1p2p1-ft-d4rev": "omol"}

# Qualification budgets against the native float64 FAIR-Chem calculator. Energies are extensive, so
# they are per atom; forces are per component (eV/Angstrom); virial finite differences in eV.
QUALIFICATION = {
    "mixed": {"energy_per_atom": 1.0e-7, "force": 3.0e-4, "fd_step": 0.005, "fd_force": 0.005,
              "virial_step": 1.0e-3, "virial": 0.02},
    "f64": {"energy_per_atom": 1.0e-10, "force": 1.0e-9, "fd_step": 0.001, "fd_force": 1.0e-4,
            "virial_step": 1.0e-4, "virial": 1.0e-4},
}
# Operators allowed besides aten:: and prim::. FAIR-Chem wraps stages in profiler record_function
# ranges, which are traced as these ops (present in libtorch and harmless to evaluation).
ALLOWED_OPERATOR_PREFIXES = ("aten::", "prim::", "profiler::_record_function")
# Largest share of float64-typed nodes tolerated in a mixed network graph (the energy reduction).
MIXED_MAX_FLOAT64_NODE_FRACTION = 0.05


# ------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------

def sha256sum(filename) -> str:
    """Compute the SHA256 checksum of a file."""
    digest = hashlib.sha256()
    with open(filename, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def package_versions() -> Dict[str, str]:
    versions = {"python": platform.python_version()}
    for name in PACKAGES:
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = "unavailable"
    return versions


def report_model_dtypes(model: nn.Module) -> Dict[str, int]:
    """Count and print parameter and buffer dtypes."""

    dtype_counts: Dict[str, int] = {}

    for parameter in model.parameters():
        key = str(parameter.dtype)
        dtype_counts[key] = dtype_counts.get(key, 0) + 1

    for buffer in model.buffers():
        key = str(buffer.dtype)
        dtype_counts[key] = dtype_counts.get(key, 0) + 1

    print("\nModel dtype summary:")

    for dtype_name, count in sorted(dtype_counts.items()):
        print(f"  {dtype_name}: {count}")

    return dtype_counts


# DJL's tested MPS runtime does not implement aten::index_reduce_, even though
# native index_reduce_ passed the local Python CPU/MPS checks. Keep this scoped
# replacement on the composition path and preserve include_self's denominator.
def _composition_mean_without_index_reduce(
    values: torch.Tensor,
    batch_index: torch.Tensor,
    num_systems: int,
    include_self: bool,
) -> torch.Tensor:
    """Compute FAIR-Chem's composition mean using MPS-supported reductions."""

    sums = values.new_zeros((num_systems, values.shape[1]))
    sums.index_add_(0, batch_index, values)

    counts = values.new_zeros((num_systems, 1))
    counts.index_add_(
        0,
        batch_index,
        values.new_ones((batch_index.shape[0], 1)),
    )
    if include_self:
        counts = counts + 1.0

    return sums / counts.clamp(min=1.0)


def validate_no_index_reduce_torchscript(
    module,
    graph_name: str,
) -> None:
    """Reject TorchScript graphs containing index_reduce unsupported by DJL/MPS."""

    unsupported_nodes = []

    def collect_nodes(block) -> None:
        for node in block.nodes():
            if "index_reduce" in node.kind():
                unsupported_nodes.append(str(node))
            for child_block in node.blocks():
                collect_nodes(child_block)

    collect_nodes(module.inlined_graph)
    if unsupported_nodes:
        raise RuntimeError(
            f"The {graph_name} contains index_reduce, which is unsupported "
            "by the target DJL/MPS runtime: "
            + "; ".join(unsupported_nodes[:5])
        )

    print(f"Verified {graph_name}: no index_reduce operators.")



def infer_model_version(model_name: str) -> Optional[str]:
    """
    Infer a human-readable UMA version from common FAIR-Chem model names.

    Examples:
        uma-s-1p2p1 -> 1.2.1
        uma-m-1p1   -> 1.1
    """

    parts = model_name.split("-")

    for part in parts:
        if part.startswith("1p") or part.startswith("2p"):
            candidate = part.replace("p", ".")

            if all(
                token.isdigit()
                for token in candidate.split(".")
            ):
                return candidate

    return None


def build_available_task_metadata(predictor) -> Dict[str, List[str]]:
    """
    Summarize the available FAIR-Chem datasets and their task names.
    """

    result: Dict[str, List[str]] = {}

    dataset_to_tasks = getattr(
        predictor,
        "dataset_to_tasks",
        None,
    )

    if not isinstance(dataset_to_tasks, dict):
        return result

    for dataset_name, tasks in dataset_to_tasks.items():
        task_names: List[str] = []

        for task in tasks:
            name = getattr(task, "name", None)

            if name is not None:
                task_names.append(str(name))

        result[str(dataset_name)] = task_names

    return result


def _torchscript_safe_acos(
    value: torch.Tensor,
    eps: float = 1.0e-7,
) -> torch.Tensor:
    """Use FAIR-Chem's acos value and custom first derivative."""

    detached_value = value.detach()
    clamped_value = detached_value.clamp(-1.0 + eps, 1.0 - eps)
    denominator = torch.sqrt(1.0 - clamped_value.pow(2)).clamp(min=eps)
    return torch.acos(detached_value) - (value - detached_value) / denominator


def _torchscript_safe_atan2(
    y: torch.Tensor,
    x: torch.Tensor,
    eps: float = 1.0e-7,
) -> torch.Tensor:
    """Use FAIR-Chem's atan2 value and custom first derivatives."""

    detached_y = y.detach()
    detached_x = x.detach()
    denominator = (
        detached_x.pow(2) + detached_y.pow(2)
    ).clamp(min=eps)
    return (
        torch.atan2(detached_y, detached_x)
        + (y - detached_y) * (detached_x / denominator)
        - (x - detached_x) * (detached_y / denominator)
    )


def _patch_quaternion_source_function(
    source_module, function_name, source_replacements, aliases=()
):
    function_source = textwrap.dedent(
        inspect.getsource(getattr(source_module, function_name))
    )
    for original, replacement in source_replacements:
        if function_source.count(original) != 1:
            raise RuntimeError(
                f"Could not safely patch FAIR-Chem quaternion function "
                f"{function_name}; the installed source is unrecognized."
            )
        function_source = function_source.replace(original, replacement)

    namespace = dict(vars(source_module))
    exec(
        "from __future__ import annotations\n" + function_source,
        namespace,
    )
    patched_function = namespace[function_name]
    setattr(source_module, function_name, patched_function)
    for alias in aliases:
        setattr(alias, function_name, patched_function)
    return patched_function


def apply_uma_export_patches() -> None:
    """
    Apply the patches needed by the working UMA trace/export pathway.

    These patches prepare the UMA forward path for TorchScript and MPS export,
    including a scoped replacement for the composition mean reduction and a
    quaternion roll allocation that follows the input device at runtime.
    """

    # Keep FAIR-Chem's exact angle values and clamped first derivatives while
    # expressing the custom backward rules as ordinary traceable tensor ops.
    uma_rotation.Safeacos.apply = staticmethod(_torchscript_safe_acos)
    uma_rotation.Safeatan2.apply = staticmethod(_torchscript_safe_atan2)

    # Keep quaternion coefficient buffers on their module-managed device. The
    # traced q.device was a CPU constant, so passing it to .to() broke MPS use.
    for function_name, source_replacements in (
        (
            "quaternion_to_wigner_d_l2_einsum",
            (("C = C_l2.to(dtype=q.dtype, device=q.device)",
              "C = C_l2.to(dtype=q.dtype)"),),
        ),
        (
            "quaternion_to_wigner_d_matmul",
            (("C_cast = C.to(dtype=q.dtype, device=q.device)",
              "C_cast = C.to(dtype=q.dtype)"),),
        ),
        (
            "quaternion_to_wigner_d_l3l4_batched",
            (("C_cast = C_combined.to(dtype=q.dtype, device=q.device)",
              "C_cast = C_combined.to(dtype=q.dtype)"),),
        ),
    ):
        _patch_quaternion_source_function(
            uma_quaternion_kernels,
            function_name,
            source_replacements,
            aliases=(uma_quaternion_wigner,),
        )

    # Avoid tracing q.device as CPU in the quaternion Wigner output allocation.
    _patch_quaternion_source_function(
        uma_quaternion_wigner,
        "wigner_d_from_quaternion_hybrid",
        ((
            "D = torch.zeros(N, size, size, dtype=dtype, device=device)",
            "D = q.new_zeros((N, size, size))",
        ),),
    )

    quaternion_source = textwrap.dedent(
        inspect.getsource(uma_quaternion_wigner.axis_angle_wigner_hybrid)
    )
    cpu_pinned_roll = (
        "gamma = torch.rand(N, dtype=dtype, device=device) * 2 * math.pi"
    )
    if quaternion_source.count(cpu_pinned_roll) != 1:
        raise RuntimeError(
            "Could not safely patch the FAIR-Chem quaternion roll allocation; "
            "the installed axis_angle_wigner_hybrid source is unrecognized."
        )
    quaternion_source = quaternion_source.replace(
        cpu_pinned_roll,
        "gamma = torch.rand_like(edge_distance_vec[:, 0]) * 2 * math.pi",
    )
    quaternion_namespace = dict(vars(uma_quaternion_wigner))
    exec(
        "from __future__ import annotations\n" + quaternion_source,
        quaternion_namespace,
    )
    patched_quaternion_wigner = quaternion_namespace[
        "axis_angle_wigner_hybrid"
    ]
    uma_quaternion_wigner.axis_angle_wigner_hybrid = patched_quaternion_wigner
    escn_md_module.axis_angle_wigner_hybrid = patched_quaternion_wigner

    source = inspect.getsource(
        uma_rotation.eulers_to_wigner
    )

    # Keep the Wigner batch dimension input-derived: removing this rewrite
    # specialized the trace and failed the six-atom dynamic-size check.
    wigner_allocation = (
        "torch.zeros(len(alpha), size, size, "
        "device=alpha.device, dtype=alpha.dtype)"
    )
    if source.count(wigner_allocation) != 1:
        raise RuntimeError(
            "Could not safely patch the FAIR-Chem Wigner allocation; "
            "the installed eulers_to_wigner source is unrecognized."
        )

    source = source.replace(
        wigner_allocation,
        "alpha.new_zeros((alpha.shape[0], size, size))",
    )

    namespace = dict(vars(uma_rotation))
    exec(source, namespace)

    patched_function = namespace[
        "eulers_to_wigner"
    ]

    uma_rotation.eulers_to_wigner = patched_function
    escn_md_module.eulers_to_wigner = patched_function

    balance_source = textwrap.dedent(
        inspect.getsource(escn_md_module.balance_channels_batched)
    )
    # The destination must follow emb's device; without this rewrite MPS
    # index_add_ received a CPU target and MPS indices/values.
    system_sums_allocation = '''    system_sums = torch.zeros(
        num_systems, n_channels, device=emb.device, dtype=emb.dtype
    )'''
    if balance_source.count(system_sums_allocation) != 1:
        raise RuntimeError(
            "Could not safely patch the FAIR-Chem channel-balancing allocation; "
            "the installed balance_channels_batched source is unrecognized."
        )

    balance_source = balance_source.replace(
        system_sums_allocation,
        "    system_sums = emb.new_zeros((num_systems, n_channels))",
    )
    balance_namespace = dict(vars(escn_md_module))
    exec(
        "from __future__ import annotations\n" + balance_source,
        balance_namespace,
    )
    escn_md_module.balance_channels_batched = balance_namespace[
        "balance_channels_batched"
    ]

    reduction_source = textwrap.dedent(
        inspect.getsource(uma_outputs.reduce_node_to_system)
    )
    system_values_allocation = '''    system_values = torch.zeros(
        output_shape,
        device=node_values.device,
        dtype=torch.float64,
    )'''
    if reduction_source.count(system_values_allocation) != 1:
        raise RuntimeError(
            "Could not safely patch the FAIR-Chem system reduction allocation; "
            "the installed reduce_node_to_system source is unrecognized."
        )

    reduction_source = reduction_source.replace(
        system_values_allocation,
        "    system_values = node_values.new_zeros(output_shape, dtype=torch.float64)",
    )
    reduction_namespace = dict(vars(uma_outputs))
    exec(
        "from __future__ import annotations\n" + reduction_source,
        reduction_namespace,
    )
    uma_outputs.reduce_node_to_system = reduction_namespace[
        "reduce_node_to_system"
    ]

    backbone_forward_source = textwrap.dedent(
        inspect.getsource(escn_md_module.eSCNMDBackbone.forward)
    )
    # Derive x_message from pos: removing this rewrite left it CPU-pinned in
    # the trace, causing an addition failure with the MPS-resident embedding.
    x_message_allocation = '''        x_message = torch.zeros(
            data_dict["atomic_numbers"].shape[0],
            self.sph_feature_size,
            self.sphere_channels,
            device=data_dict["pos"].device,
            dtype=data_dict["pos"].dtype,
        )'''
    if backbone_forward_source.count(x_message_allocation) != 1:
        raise RuntimeError(
            "Could not safely patch the FAIR-Chem node embedding allocation; "
            "the installed eSCNMDBackbone.forward source is unrecognized."
        )

    backbone_forward_source = backbone_forward_source.replace(
        x_message_allocation,
        '''        x_message = data_dict["pos"].new_zeros(
            data_dict["atomic_numbers"].shape[0],
            self.sph_feature_size,
            self.sphere_channels,
        )''',
    )
    backbone_namespace = dict(vars(escn_md_module))
    exec(
        "from __future__ import annotations\n" + backbone_forward_source,
        backbone_namespace,
    )
    escn_md_module.eSCNMDBackbone.forward = backbone_namespace["forward"]

    # Edge-to-node index_add_ needs its destination on x_rotated's device;
    # removing this rewrite produced a CPU target with MPS indices and values.
    scatter_allocation = '''    new_embedding = torch.zeros(
        (num_nodes,) + x_rotated.shape[1:],
        dtype=x_rotated.dtype,
        device=x_rotated.device,
    )'''
    for backend_type in (
        uma_execution_backends.ExecutionBackend,
        uma_execution_backends.UMASFastGPUBackend,
    ):
        scatter_source = textwrap.dedent(
            inspect.getsource(
                backend_type.permute_wigner_inv_edge_to_node
            )
        )
        if scatter_source.count(scatter_allocation) != 1:
            raise RuntimeError(
                "Could not safely patch the FAIR-Chem edge-to-node allocation; "
                f"the installed {backend_type.__name__}."
                "permute_wigner_inv_edge_to_node source is unrecognized."
            )

        scatter_source = scatter_source.replace(
            scatter_allocation,
            '''    new_embedding = x_rotated.new_zeros(
        (num_nodes,) + x_rotated.shape[1:]
    )''',
        )
        scatter_namespace = dict(vars(uma_execution_backends))
        exec(
            "from __future__ import annotations\n" + scatter_source,
            scatter_namespace,
        )
        setattr(
            backend_type,
            "permute_wigner_inv_edge_to_node",
            scatter_namespace["permute_wigner_inv_edge_to_node"],
        )

    def _device_safe_dataset_emb_forward(self, dataset_names):
        children = dict(self.named_children())
        if len(children) == 1 and isinstance(next(iter(children.values())), nn.ModuleDict):
            emb_map = next(iter(children.values()))
        else:
            emb_map = children

        embs = []
        for name in dataset_names:
            emb_layer = emb_map[name]
            # Slice row 0 directly from weight so no device-bound index tensor is created
            embs.append(emb_layer.weight.squeeze(0))
        return torch.stack(embs)

    uma_embedding.DatasetEmbedding.forward = _device_safe_dataset_emb_forward

    # DJL/MPS rejects the upstream aten::index_reduce_ here. Rewriting only
    # this mean preserves the native tensor method for unrelated operations.
    mole_source = textwrap.dedent(
        inspect.getsource(
            escn_moe_module.eSCNMDMoeBackbone.set_MOLE_coefficients
        )
    )
    composition_reduction = '''            composition = composition_by_atom.new_zeros(
                csd_mixed_emb.shape[0],
                self.sphere_channels,
            ).index_reduce_(
                0,
                effective_batch_full,
                composition_by_atom,
                reduce="mean",
                include_self=comp_break_extensivity,
            )'''
    if mole_source.count(composition_reduction) != 1:
        raise RuntimeError(
            "Could not safely patch the FAIR-Chem composition reduction; "
            "the installed set_MOLE_coefficients source is unrecognized."
        )

    mole_source = mole_source.replace(
        composition_reduction,
        '''            composition = _composition_mean_without_index_reduce(
                composition_by_atom,
                effective_batch_full,
                csd_mixed_emb.shape[0],
                comp_break_extensivity,
            )''',
    )
    mole_namespace = dict(vars(escn_moe_module))
    mole_namespace["_composition_mean_without_index_reduce"] = (
        _composition_mean_without_index_reduce
    )
    exec(
        "from __future__ import annotations\n" + mole_source,
        mole_namespace,
    )
    escn_moe_module.eSCNMDMoeBackbone.set_MOLE_coefficients = (
        mole_namespace["set_MOLE_coefficients"]
    )

# ------------------------------------------------------------------
# Lightweight AtomicData implementation used while tracing
# ------------------------------------------------------------------

class TracedAtomicData(dict):
    """
    Lightweight dictionary with attribute access and a PyG-compatible get().
    """

    def __getattr__(self, key):
        try:
            return self[key]
        except KeyError as exc:
            raise AttributeError(key) from exc

    def __setattr__(self, key, value):
        self[key] = value

    def get(self, key, default=None):
        return super().get(key, default)


def build_traced_atomic_data(
    pos,
    atomic_numbers,
    cell,
    edge_index,
    cell_offsets,
    charge,
    spin,
    task_name,
):
    num_atoms = pos.shape[0]
    num_edges = edge_index.shape[1]

    batch = pos.new_zeros((num_atoms,), dtype=torch.long)
    natoms = pos.new_ones((1,), dtype=torch.long) * num_atoms
    nedges = pos.new_ones((1,), dtype=torch.long) * num_edges

    return TracedAtomicData(
        pos=pos,
        atomic_numbers=atomic_numbers.long(),
        cell=cell.unsqueeze(0),
        pbc=pos.new_ones((1, 3), dtype=torch.bool),
        natoms=natoms,
        batch=batch,
        edge_index=edge_index.long(),
        cell_offsets=cell_offsets.to(pos.dtype),
        nedges=nedges,
        charge=charge.long().view(1),
        spin=spin.long().view(1),
        fixed=pos.new_zeros((num_atoms,), dtype=torch.long),
        tags=pos.new_zeros((num_atoms,), dtype=torch.long),
        dataset=[task_name],
    )



def extract_energy_postprocessing(
    energy_task,
    export_dtype: torch.dtype,
    device: str,
) -> Tuple[torch.Tensor, torch.Tensor, Optional[torch.Tensor]]:
    """Return the selected FAIR-Chem task's denormalization and reference data."""

    if getattr(energy_task, "level", None) != "system" or getattr(
        energy_task, "property", None
    ) != "energy":
        raise RuntimeError("Selected UMA task is not a system-level energy task.")

    normalizer = getattr(energy_task, "normalizer", None)
    if normalizer is None:
        raise RuntimeError("Selected UMA energy task has no normalizer.")

    def scalar_buffer(value, name):
        if not isinstance(value, torch.Tensor) or value.numel() != 1:
            raise RuntimeError(
                f"FAIR-Chem energy normalizer {name} must be a scalar tensor."
            )
        value = value.detach().reshape(()).to(device=device, dtype=export_dtype)
        if not torch.isfinite(value).all().item():
            raise RuntimeError(
                f"FAIR-Chem energy normalizer {name} must be finite."
            )
        return value

    normalizer_rmsd = scalar_buffer(
        getattr(normalizer, "rmsd", None), "rmsd"
    )
    normalizer_mean = scalar_buffer(
        getattr(normalizer, "mean", None), "mean"
    )
    if normalizer_rmsd.item() <= 0.0:
        raise RuntimeError("FAIR-Chem energy normalizer rmsd must be positive.")

    element_reference_module = getattr(energy_task, "element_references", None)
    element_references = None
    if element_reference_module is not None:
        values = getattr(element_reference_module, "element_references", None)
        if not isinstance(values, torch.Tensor) or values.ndim != 1 or values.numel() == 0:
            raise RuntimeError(
                "FAIR-Chem energy element references must be a non-empty vector."
            )
        if not torch.isfinite(values).all().item():
            raise RuntimeError("FAIR-Chem energy element references must be finite.")
        element_references = values.detach().to(
            device=device,
            dtype=export_dtype,
        )

    return normalizer_rmsd, normalizer_mean, element_references


_PATCHES_APPLIED = False


def ensure_export_patches() -> bool:
    """Apply the (process-global, source-rewriting) FAIR-Chem patches once; True if newly applied."""
    global _PATCHES_APPLIED
    if _PATCHES_APPLIED:
        return False
    apply_uma_export_patches()
    _PATCHES_APPLIED = True
    return True


# ------------------------------------------------------------------
# Traced network and energy-only wrapper
# ------------------------------------------------------------------

class UMANetwork(nn.Module):
    """FAIR-Chem UMA network for torch.jit.trace: one system, task and neutral singlet fixed.

    Returns the raw (normalized) system energy, shape [1], reduced in float64 by FAIR-Chem's own
    node-to-system reduction. Denormalization and element references are applied in float64 by
    EnergyWithStrain.
    """

    def __init__(self, hydra_model: nn.Module, task_name: str, charge: int, spin: int):
        super().__init__()
        self.model = hydra_model
        self.task_name = task_name
        self.charge = int(charge)
        self.spin = int(spin)
        self.energy_key = f"{task_name}_energy"

    def forward(self, pos, atomic_numbers, cell, edge_index, cell_offsets):
        # new_zeros/new_ones follow atomic_numbers, so no device is pinned in the trace.
        charge = atomic_numbers.new_zeros((1,)) + self.charge
        spin = atomic_numbers.new_zeros((1,)) + self.spin
        data = build_traced_atomic_data(
            pos, atomic_numbers, cell, edge_index, cell_offsets, charge, spin, self.task_name)
        energy_out = self.model(data)[self.energy_key]
        if isinstance(energy_out, dict):
            energy_out = energy_out["energy"]
        return energy_out.reshape(-1)


class EnergyWithStrain(nn.Module):
    """Positional float64 interface: (positions, atomic_numbers, cell, edge_index, cell_offsets,
    strain) -> scalar total energy in eV.

    The symmetrized strain is applied to the positions and the cell (x' = x + x @ sym(strain)); the
    caller differentiates the energy with respect to positions (forces) and strain (virial). A zero
    cell denotes a non-periodic system. The network may run in float32 (mixed profile); the energy
    reduction, denormalization and element references are float64.
    """

    def __init__(self, network: nn.Module, network_float32: bool, normalizer_rmsd: Tensor,
                 normalizer_mean: Tensor, element_references: Optional[Tensor],
                 cutoff: float, max_atomic_number: int):
        super().__init__()
        self.network = network
        self.network_float32 = network_float32
        self.cutoff = float(cutoff)
        self.max_atomic_number = int(max_atomic_number)
        self.isolated_box = ISOLATED_BOX
        self.register_buffer("normalizer_rmsd", normalizer_rmsd.detach().clone().double())
        self.register_buffer("normalizer_mean", normalizer_mean.detach().clone().double())
        self.has_references = element_references is not None
        references = (element_references.detach().clone().double() if element_references is not None
                      else torch.zeros(1, dtype=torch.float64))
        self.register_buffer("element_references", references)

    def forward(self, positions: Tensor, atomic_numbers: Tensor, cell: Tensor, edge_index: Tensor,
                cell_offsets: Tensor, strain: Tensor) -> Tensor:
        if (positions.dtype != torch.float64 or cell.dtype != torch.float64
                or cell_offsets.dtype != torch.float64 or strain.dtype != torch.float64):
            raise ValueError("UMA expects float64 positions, cell, cell_offsets and strain")
        if atomic_numbers.dtype != torch.int64 or edge_index.dtype != torch.int64:
            raise ValueError("UMA expects int64 atomic_numbers and edge_index")
        if positions.dim() != 2 or positions.size(1) != 3:
            raise ValueError("UMA positions must have shape [N,3]")
        count = positions.size(0)
        if atomic_numbers.dim() != 1 or atomic_numbers.size(0) != count:
            raise ValueError("UMA atomic_numbers must have shape [N]")
        if cell.dim() != 2 or cell.size(0) != 3 or cell.size(1) != 3:
            raise ValueError("UMA cell must have shape [3,3]")
        if strain.dim() != 2 or strain.size(0) != 3 or strain.size(1) != 3:
            raise ValueError("UMA strain must have shape [3,3]")
        if edge_index.dim() != 2 or edge_index.size(0) != 2:
            raise ValueError("UMA edge_index must have shape [2,E]")
        if cell_offsets.dim() != 2 or cell_offsets.size(1) != 3 or cell_offsets.size(0) != edge_index.size(1):
            raise ValueError("UMA cell_offsets must have shape [E,3]")
        if count < 1:
            raise ValueError("UMA requires at least one atom")
        if bool((atomic_numbers < 1).any()) or bool((atomic_numbers > self.max_atomic_number).any()):
            raise ValueError("Unsupported element: UMA supports atomic numbers 1.." + str(self.max_atomic_number))
        if edge_index.size(1) > 0:
            if bool((edge_index < 0).any()) or bool((edge_index >= count).any()):
                raise ValueError("UMA edge_index refers to an atom outside the system")
        if not (bool(torch.isfinite(positions).all()) and bool(torch.isfinite(cell).all())
                and bool(torch.isfinite(strain).all())):
            raise ValueError("UMA positions, cell and strain must be finite")

        symmetric = 0.5 * (strain + strain.t())
        strained_positions = positions + torch.matmul(positions, symmetric)
        identity = torch.eye(3, dtype=cell.dtype, device=cell.device)
        has_cell = (cell.abs().sum() > 0).to(cell.dtype)
        box = cell + (1.0 - has_cell) * self.isolated_box * identity
        strained_box = box + torch.matmul(box, symmetric)

        edges = edge_index
        offsets = cell_offsets
        if edge_index.size(1) == 0:
            # FAIR-Chem injects a fake self-edge beyond the cutoff for graphs without edges; a
            # trace freezes that branch, so do it here: one self-edge of length cutoff + 1 along a.
            edges = torch.zeros((2, 1), dtype=torch.int64, device=positions.device)
            length = torch.linalg.norm(box[0]).detach()
            offsets = torch.zeros((1, 3), dtype=torch.float64, device=positions.device)
            offsets[0, 0] = (self.cutoff + 1.0) / length

        if self.network_float32:
            raw = self.network(strained_positions.to(torch.float32), atomic_numbers,
                               strained_box.to(torch.float32), edges, offsets.to(torch.float32))
        else:
            raw = self.network(strained_positions, atomic_numbers, strained_box, edges, offsets)
        energy = (raw.to(torch.float64) * self.normalizer_rmsd + self.normalizer_mean).sum()
        if self.has_references:
            energy = energy + self.element_references.index_select(0, atomic_numbers).sum()
        return energy


def audit_network(traced, profile: str) -> Dict[str, object]:
    """Check the traced network's precision and operators."""
    report: Dict[str, object] = {}
    network_dtype = PROFILES[profile]
    wrong = [name for name, tensor in traced.state_dict().items()
             if tensor.is_floating_point() and tensor.dtype != network_dtype]
    if wrong:
        raise ValueError(f"Network state tensors are not {network_dtype}: {wrong[:5]}")
    nodes: List = []

    def collect(block):
        for node in block.nodes():
            nodes.append(node)
            for child in node.blocks():
                collect(child)

    collect(traced.inlined_graph)
    double_nodes = sum(1 for node in nodes if any("Double" in str(out.type()) for out in node.outputs()))
    fraction = double_nodes / max(len(nodes), 1)
    report["graph_nodes"] = len(nodes)
    report["float64_typed_nodes"] = double_nodes
    if profile == "mixed" and fraction > MIXED_MAX_FLOAT64_NODE_FRACTION:
        raise ValueError(f"Mixed network graph has {double_nodes}/{len(nodes)} float64-typed nodes "
                         f"({fraction:.1%}); expected only the energy reduction")
    operators = torch.jit.export_opnames(traced)
    report["profiler_operators"] = sorted(op for op in operators if op.startswith("profiler::"))
    unsupported = [op for op in operators if not op.startswith(ALLOWED_OPERATOR_PREFIXES)]
    if unsupported:
        raise ValueError(f"Non-portable operators in network: {unsupported}")
    return report


def audit_graph(module) -> Dict[str, object]:
    """Reject Python/custom ops in the saved graph (wrapper and network)."""
    operators = torch.jit.export_opnames(module)
    unsupported = [op for op in operators if not op.startswith(ALLOWED_OPERATOR_PREFIXES)]
    if unsupported:
        raise ValueError(f"Non-portable operators in saved model: {unsupported}")
    return {"operators": len(operators)}


# ------------------------------------------------------------------
# Building the network
# ------------------------------------------------------------------

def default_task(model_name: str, task_name: Optional[str]) -> str:
    if task_name:
        return task_name
    if model_name in DEFAULT_TASKS:
        return DEFAULT_TASKS[model_name]
    raise ValueError(f"No default task for {model_name}; pass --task.")


def resolve_checkpoint_file(model_name: str):
    """FAIR-Chem's cached checkpoint for a registered model name."""
    return pretrained_mlip.resolve_checkpoint(model_name, pretrained_mlip.CACHE_DIR)


def check_pinned_checkpoint(model_name: str, path, allow_unpinned: bool = False) -> str:
    """Verify a known checkpoint against its pinned SHA-256; unknown ones need explicit approval."""
    digest = sha256sum(path)
    pinned = CHECKPOINT_SHA256.get(model_name)
    if pinned is None:
        if not allow_unpinned:
            raise ValueError(f"Model {model_name} is not pinned in CHECKPOINT_SHA256 (SHA-256 {digest}); "
                             "pass --allow-unpinned to export an unpinned checkpoint.")
    elif pinned != digest:
        raise ValueError(f"Checkpoint {model_name} differs from its pinned SHA-256 {pinned} (found {digest}).")
    return digest


def load_predictor(model_name: str, network_dtype=torch.float32, external_graph: bool = True):
    settings = InferenceSettings(
        tf32=False, activation_checkpointing=False, merge_mole=False, compile=False,
        external_graph_gen=external_graph, use_quaternion_wigner=True,
        base_precision_dtype=network_dtype)
    return pretrained_mlip.get_predict_unit(model_name, device="cpu", inference_settings=settings)


def tensor_dtypes(model) -> Dict[str, Dict[str, str]]:
    counts: Dict[str, int] = {}
    for tensor in list(model.parameters()) + list(model.buffers()):
        counts[str(tensor.dtype)] = counts.get(str(tensor.dtype), 0) + 1
    return {"counts": counts}


def prepare_network(predictor, task_name: str, profile: str):
    """Convert the loaded hydra model to the profile's network dtype and trace it.

    Returns (traced network, postprocessing tensors, hydra backbone, source dtypes).
    """
    network_dtype = PROFILES[profile]
    hydra_model = predictor.model
    if hasattr(hydra_model, "module"):
        hydra_model = hydra_model.module
    hydra_model.eval()
    energy_key = f"{task_name}_energy"
    if energy_key not in hydra_model.tasks:
        raise RuntimeError(f"Selected UMA task has no energy head named {energy_key!r}.")
    # Denormalization and element references come from the checkpoint before any dtype conversion
    # and are kept in float64 (the mixed profile does not round them through float32).
    normalizer_rmsd, normalizer_mean, element_references = extract_energy_postprocessing(
        hydra_model.tasks[energy_key], torch.float64, "cpu")
    source_dtypes = tensor_dtypes(hydra_model)

    hydra_model.to(device="cpu", dtype=network_dtype)

    def to_network_dtype(obj):
        if isinstance(obj, torch.Tensor):
            return obj.to(network_dtype) if obj.is_floating_point() and obj.dtype != network_dtype else obj
        if isinstance(obj, list):
            return [to_network_dtype(x) for x in obj]
        if isinstance(obj, tuple):
            return tuple(to_network_dtype(x) for x in obj)
        if isinstance(obj, dict):
            return {k: to_network_dtype(v) for k, v in obj.items()}
        return obj

    for module in hydra_model.modules():
        for attribute, value in list(vars(module).items()):
            if attribute in ("_parameters", "_buffers", "_modules"):
                continue
            setattr(module, attribute, to_network_dtype(value))
    for module in hydra_model.modules():
        for attribute, value in list(vars(module).items()):
            if attribute in ("_parameters", "_buffers", "_modules"):
                continue
            if isinstance(value, torch.Tensor):
                delattr(module, attribute)
                module.register_buffer(attribute, value)
    for parameter in hydra_model.parameters():
        parameter.requires_grad_(False)

    # Example inputs for tracing (a water molecule in a box; sizes are dynamic in the trace).
    pos = torch.tensor(((0.0, 0.0, 0.0), (0.96, 0.0, 0.0), (-0.24, 0.93, 0.0)), dtype=network_dtype)
    numbers = torch.tensor((8, 1, 1), dtype=torch.long)
    cell = torch.eye(3, dtype=network_dtype) * ISOLATED_BOX
    edge_index = torch.tensor(((0, 1, 0, 2, 1, 2), (1, 0, 2, 0, 2, 1)), dtype=torch.long)
    offsets = torch.zeros((6, 3), dtype=network_dtype)
    trace_inputs = (pos, numbers, cell, edge_index, offsets)

    preparation = build_traced_atomic_data(
        *trace_inputs, torch.zeros(1, dtype=torch.long) + FIXED_CHARGE,
        torch.zeros(1, dtype=torch.long) + fixed_spin(task_name), task_name)
    original_default_dtype = torch.get_default_dtype()
    try:
        # FAIR-Chem constructs merged Linear layers using the default dtype.
        torch.set_default_dtype(network_dtype)
        for head in hydra_model.output_heads.values():
            if hasattr(head, "merge_MOLE_model"):
                head.merge_MOLE_model(preparation)
    finally:
        torch.set_default_dtype(original_default_dtype)

    # One system per evaluation: keep the composition-dependent expert weights dynamic without
    # tracing the Python list of atom counts used by the general multi-system MOLE path.
    def single_system_mole_forward(module, x):
        with torch.autocast(device_type=module.weights.device.type, enabled=False):
            weights = torch.einsum(
                "eoi, be->boi", module.weights, module.global_mole_tensors.expert_mixing_coefficients)
        return uma_mole.linear_with_folded_batch(x, weights[0], bias=module.bias)

    for module in hydra_model.backbone.modules():
        if isinstance(module, uma_mole.MOLE):
            module.forward = types.MethodType(single_system_mole_forward, module)

    # The trace consumes energy only; the caller differentiates it. Disable internal head gradients
    # on copied configs: nested MLP_EFS_Head configs otherwise retain the stress-gradient branch.
    for output_head in hydra_model.output_heads.values():
        for head_module in output_head.modules():
            regress_config = getattr(head_module, "regress_config", None)
            if regress_config is not None:
                head_module.regress_config = copy.copy(regress_config)
                head_module.regress_config.forces = False
                head_module.regress_config.stress = False

    network = UMANetwork(hydra_model, task_name, FIXED_CHARGE, fixed_spin(task_name)).to(device="cpu", dtype=network_dtype).eval()
    traced = torch.jit.trace(network, trace_inputs, strict=False)
    validate_no_index_reduce_torchscript(traced, "traced network graph")
    return traced, (normalizer_rmsd, normalizer_mean, element_references), hydra_model.backbone, source_dtypes


# ------------------------------------------------------------------
# Metadata
# ------------------------------------------------------------------

def build_metadata(model_name, task_name, profile, output_model, checkpoint_sha, checkpoint_path,
                   backbone, predictor, postprocessing, source_dtypes, options) -> Dict[str, object]:
    normalizer_rmsd, normalizer_mean, element_references = postprocessing
    available = build_available_task_metadata(predictor)
    # The element reference table is indexed directly by Z, so it bounds the supported elements.
    max_elements = int(backbone.max_num_elements)
    if element_references is not None:
        max_elements = min(max_elements, int(element_references.numel()) - 1)
    mixed = profile == "mixed"
    network_dtype = "float32" if mixed else "float64"
    metadata = {
        "metadata_schema": "forcefieldx.ml_model_provenance",
        "metadata_schema_version": 2,
        "model_family": "UMA",
        "model_name": model_name,
        "model_version": infer_model_version(model_name),
        "source_model": model_name,
        "source_model_type": "FAIR-Chem pretrained model",
        "source_model_sha256": checkpoint_sha,
        "checkpoint_basename": Path(checkpoint_path).name,
        "output_model": Path(output_model).name,
        "architecture": type(backbone).__name__,
        "task_name": task_name,
        "task_selection_mode": "fixed_at_export",
        "fixed_charge": FIXED_CHARGE,
        "fixed_spin": fixed_spin(task_name),
        "available_tasks": list(available.keys()),
        "available_task_outputs": available,
        "chemistry_domain": "molecules, molecular crystals, inorganic materials, surfaces, catalysts, "
                            "and porous materials",
        "supports_organic_molecules": True,
        "supports_organic_crystals": True,
        "supports_biomolecules": True,
        "supports_inorganic_materials": True,
        "supports_metals": True,
        "supports_periodic_systems": True,
        "domain_metadata_basis": "task-level hints; not measured crystal accuracy",
        "cutoff_angstrom": float(backbone.cutoff),
        "max_neighbors": int(backbone.max_neighbors),
        "atomic_numbers": list(range(1, max_elements + 1)),
        "num_supported_elements": max_elements,
        "max_atomic_number": max_elements,
        "elements_note": "bounded by the element embedding and reference tables; training coverage "
                         "varies by task",
        "energy_units": ENERGY_UNITS,
        "gradient_units": "eV/Angstrom",
        "virial_units": VIRIAL_UNITS,
        "energy_convention": "FAIR-Chem normalized task energy denormalized as raw * rmsd + mean, "
                             "with checkpoint element references restored (float64)",
        "energy_normalizer_rmsd": float(normalizer_rmsd.item()),
        "energy_normalizer_mean": float(normalizer_mean.item()),
        "energy_element_references_restored": element_references is not None,
        "export_dtype": "float64",
        "precision_profile": profile,
        "network_dtype": network_dtype,
        "input_dtype": "float64",
        "energy_dtype": "float64",
        "force_dtype": "float64",
        "interface_version": INTERFACE_VERSION,
        "package_versions": package_versions(),
        "precision": {
            "profile": profile, "source_dtypes": source_dtypes, "network_dtype": network_dtype,
            "geometry_dtype": network_dtype, "input_dtype": "float64", "energy_dtype": "float64",
            "graph_energy_reduction_dtype": "float64",
            "normalizer_and_reference_dtype": "float64",
            "force_backward": ("caller autograd through the float32 network, gradient returned as "
                               "float64; not float64 network differentiation" if mixed
                               else "caller autograd at float64"),
        },
        "input_contract": {
            "forward_arguments": list(FORWARD_ARGUMENTS),
            "forward_signature": "forward(" + ", ".join(FORWARD_ARGUMENTS) + ") -> energy; "
                                 "positional tensors, no dict",
            "floating_dtype": "float64",
            "positions": "[N,3] float64, Cartesian Angstrom",
            "atomic_numbers": "[N] int64 atomic numbers Z (1..max_atomic_number)",
            "cell": "[3,3] float64 lattice vectors as rows in Angstrom; all zeros means non-periodic "
                    f"(the graph substitutes a {ISOLATED_BOX:g} Angstrom box)",
            "edge_index": "[2,E] int64; edge vector = pos[edge_index[0]] - pos[edge_index[1]] + "
                          "cell_offsets @ cell (row 0 is the neighbor j, row 1 the center i)",
            "cell_offsets": "[E,3] float64 integer lattice-image offsets; zero for non-periodic",
            "strain": "float64 [3,3]; zero for the undeformed system; symmetrized and applied as "
                      "x' = x + x @ sym(strain) to positions and cell; set requires_grad to obtain the virial",
            "one_system_per_evaluation": True,
            "empty_edge_list": "supported; a fake self-edge beyond the cutoff is added in the graph",
            "charge_spin": f"fixed at export: charge {FIXED_CHARGE}, spin {fixed_spin(task_name)} "
                           "(spin multiplicity; the training convention of the task)",
            "output": "float64 scalar total energy in eV; no derivatives are computed inside the graph",
            "forces": "caller takes -dE/dpositions (eV/Angstrom)",
            "virial": "dE/dstrain (eV, 3x3 symmetric), taken by the caller",
        },
        "reproduction": {
            "exporter_version": EXPORTER_VERSION, "exporter_sha256": sha256sum(__file__),
            "options": options,
            "backend": "torch.jit.trace network + torch.jit.script wrapper", "export_device": "cpu",
            "external_graph_generation": True, "tf32_enabled": False, "nitro_enabled": False,
            "use_quaternion_wigner": True, "merge_mole": False,
            "torch_default_dtype": str(torch.get_default_dtype()),
            "torch_threads": torch.get_num_threads(),
            "portability_note": "CPU export/audit is not CUDA execution qualification",
        },
    }
    return metadata


# ------------------------------------------------------------------
# Caller-side evaluation (what FFX does) and qualification
# ------------------------------------------------------------------

def zero_strain() -> Tensor:
    return torch.zeros((3, 3), dtype=torch.float64)


def forward_arguments(graph, positions=None, strain=None):
    return (graph["positions"] if positions is None else positions, graph["atomic_numbers"],
            graph["cell"], graph["edge_index"], graph["cell_offsets"],
            zero_strain() if strain is None else strain)


def energy_only(module, graph, positions=None, strain=None) -> Tensor:
    """Energy (eV) without autograd."""
    with torch.no_grad():
        return module(*forward_arguments(graph, positions, strain))


def energy_forces_virial(module, graph):
    """Energy, forces [N,3] = -dE/dpositions and virial [3,3] = dE/dstrain from one backward pass."""
    positions = graph["positions"].detach().clone().requires_grad_(True)
    strain = zero_strain().requires_grad_(True)
    energy = module(*forward_arguments(graph, positions, strain))
    grad_positions, grad_strain = torch.autograd.grad([energy], [positions, strain])
    assert grad_positions.dtype == torch.float64 and grad_strain.dtype == torch.float64
    return energy.detach(), -grad_positions.detach(), grad_strain.detach()


def read_ffx_xyz(path, atom_limit=None):
    """Read an FFX/Tinker XYZ whose second line holds the cell; ``atom_limit`` gives an isolated subset."""
    from ase import Atoms
    from ase.geometry import cellpar_to_cell
    lines = Path(path).read_text().splitlines()
    atom_count = int(lines[0].split()[0])
    cell_parameters = [float(value) for value in lines[1].split()[:6]]
    symbols = []
    positions = []
    for line in lines[2:2 + atom_count]:
        fields = line.split()
        symbols.append(fields[1])
        positions.append([float(value) for value in fields[2:5]])
    if atom_limit is not None:
        symbols = symbols[:atom_limit]
        positions = positions[:atom_limit]
    periodic = atom_limit is None
    return Atoms(symbols=symbols, positions=positions,
                 cell=cellpar_to_cell(cell_parameters) if periodic else None, pbc=periodic)


def system_graph(atoms, cutoff: float):
    """Positional inputs from an ASE neighbor list in UMA's edge convention.

    ASE gives (i, j, S) with vector r_j - r_i + S @ cell; UMA computes pos[row0] - pos[row1] +
    offsets @ cell, so row 0 is j and row 1 is i. Edges are strictly inside the cutoff.
    """
    from ase.neighborlist import neighbor_list
    periodic = bool(atoms.pbc.any())
    source, target, shifts = neighbor_list("ijS", atoms, cutoff, self_interaction=False)
    cell = np.asarray(atoms.cell.array if periodic else np.zeros((3, 3)), dtype=np.float64)
    vectors = atoms.positions[target] - atoms.positions[source] + shifts @ cell
    keep = np.einsum("ij,ij->i", vectors, vectors) < cutoff * cutoff
    return {"positions": torch.tensor(atoms.positions, dtype=torch.float64),
            "atomic_numbers": torch.tensor(atoms.get_atomic_numbers(), dtype=torch.int64),
            "cell": torch.tensor(cell, dtype=torch.float64),
            "edge_index": torch.tensor(np.stack([target[keep], source[keep]]), dtype=torch.int64),
            "cell_offsets": torch.tensor(shifts[keep], dtype=torch.float64)}


def native_calculator(model_name: str, task_name: str):
    """The native FAIR-Chem calculator in float64 with its own graph generation."""
    from fairchem.core import FAIRChemCalculator
    predictor = load_predictor(model_name, torch.float64, external_graph=False)
    return FAIRChemCalculator(predictor, task_name=task_name)


def native_evaluation(calculator, atoms):
    system = atoms.copy()
    system.calc = calculator
    return float(system.get_potential_energy()), np.asarray(system.get_forces())


def native_references(model_name: str, task_name: str, systems):
    """Native float64 energies and forces for the qualification systems (charge and spin set
    explicitly to the values baked into the export)."""
    calculator = native_calculator(model_name, task_name)
    results = {}
    for label, atoms in systems.items():
        system = atoms.copy()
        system.info["charge"] = FIXED_CHARGE
        system.info["spin"] = fixed_spin(task_name)
        results[label] = native_evaluation(calculator, system)
    return results


def verify_virial(module, graph, profile, label):
    """dE/dstrain against central differences of the energy."""
    budget = QUALIFICATION[profile]
    _, forces, virial = energy_forces_virial(module, graph)
    if not bool(torch.isfinite(virial).all()) or tuple(virial.shape) != (3, 3):
        raise AssertionError(f"{label} virial is not a finite 3x3 tensor")
    maximum_error = 0.0
    for row, column in ((0, 0), (1, 2), (2, 1), (2, 2)):
        energies = []
        for sign in (1, -1):
            strain = zero_strain()
            strain[row, column] = sign * budget["virial_step"]
            energies.append(float(energy_only(module, graph, strain=strain)))
        numerical = (energies[0] - energies[1]) / (2 * budget["virial_step"])
        error = abs(float(virial[row, column]) - numerical)
        maximum_error = max(maximum_error, error)
        if not math.isfinite(error) or error > budget["virial"]:
            raise AssertionError(f"{label} virial finite difference failed at ({row},{column}): "
                                 f"{error:.3g} eV (analytic {float(virial[row, column]):.9g}, "
                                 f"numerical {numerical:.9g})")
    return virial, forces, {"maximum_fd_error_ev": maximum_error}


def qualify(module, references, profile, systems, cutoff, reference_patched=False):
    """Check the reloaded artifact against native float64 FAIR-Chem results on real systems.

    Energies per atom, forces per component, force and virial finite differences, and for isolated
    systems the identity virial = sym(sum x (x) dE/dx). Returns a report.
    """
    budget = QUALIFICATION[profile]
    report = {"tested_device": "cpu", "reference": "native FAIR-Chem calculator float64",
              "reference_computed_with_export_patches": reference_patched,
              "tolerances": budget, "systems": {}}
    for label, atoms in systems.items():
        graph = system_graph(atoms, cutoff)
        count = len(atoms)
        native_energy, native_forces = references[label]
        energy, forces, _ = energy_forces_virial(module, graph)
        energy = float(energy)
        energy_error = abs(energy - native_energy)
        force_error = float(np.max(np.abs(forces.numpy() - native_forces)))
        if not math.isfinite(energy) or energy_error > budget["energy_per_atom"] * count \
                or force_error > budget["force"]:
            raise AssertionError(f"{label} export mismatch: |dE|={energy_error:.3g} eV "
                                 f"({energy_error / count:.3g} eV/atom), max |dF|={force_error:.3g} eV/angstrom")
        fd_error = 0.0
        step = budget["fd_step"]
        for atom_index, axis in ((0, 0), (count // 2, 1), (count - 1, 2)):
            values = []
            for sign in (1, -1):
                positions = graph["positions"].clone()
                positions[atom_index, axis] += sign * step
                values.append(float(energy_only(module, graph, positions)))
            numerical = -(values[0] - values[1]) / (2.0 * step)
            error = abs(numerical - float(forces[atom_index, axis]))
            fd_error = max(fd_error, error)
            if error > budget["fd_force"]:
                raise AssertionError(f"{label} force finite difference failed for atom {atom_index}, "
                                     f"axis {axis}: {error:.3g}")
        virial, _, virial_report = verify_virial(module, graph, profile, label)
        entry = {"atoms": count, "edges": int(graph["edge_index"].shape[1]), "energy": energy,
                 "energy_error_ev": energy_error, "max_force_error_ev_per_angstrom": force_error,
                 "max_force_fd_error_ev_per_angstrom": fd_error, "virial": virial_report}
        if not atoms.pbc.any():
            positions = graph["positions"].numpy()
            expected = positions.T @ (-forces.numpy())
            expected = 0.5 * (expected + expected.T)
            identity = float(np.max(np.abs(virial.numpy() - expected)))
            entry["isolated_virial_identity_error_ev"] = identity
            if identity > budget["virial"]:
                raise AssertionError(f"{label} isolated virial identity failed: {identity:.3g} eV")
        report["systems"][label] = entry
        print(f"{label}: {count} atoms, {entry['edges']} edges, E={energy:.9f} eV, "
              f"|dE(native)|={energy_error:.3g} eV, max|dF(native)|={force_error:.3g} eV/A, "
              f"virial FD {virial_report['maximum_fd_error_ev']:.3g} eV")
    return report


def default_qualification_xyz():
    environment = os.environ.get("FFX_ACETAMIDE_P1_XYZ")
    if environment:
        return Path(environment)
    return Path(__file__).resolve().parent.parent / "examples/acetamide.P1.xyz"


def load_artifact(path):
    extra_files = {METADATA_FILENAME: ""}
    module = torch.jit.load(str(path), map_location="cpu", _extra_files=extra_files).eval()
    return module, json.loads(extra_files[METADATA_FILENAME])


# ------------------------------------------------------------------
# Export driver
# ------------------------------------------------------------------

def default_output_path(model_name: str, task_name: str, profile: str) -> Path:
    if profile not in PROFILE_SUFFIXES:
        raise ValueError(f"Unknown precision profile: {profile}")
    parts = model_name.split("-")
    if len(parts) < 3 or parts[0].lower() != "uma":
        raise ValueError(f"Cannot derive an output name from {model_name}; pass an output path.")
    stem = "-".join([parts[0].upper(), parts[1].upper(), task_name.upper()] + parts[2:])
    return Path(f"{stem}_{PROFILE_SUFFIXES[profile]}.pt")


def check_destination(output_model, overwrite=False):
    if Path(output_model).exists() and not overwrite:
        raise FileExistsError(f"Refusing to overwrite {output_model}; use --force to approve replacement.")


def validate_export_paths(output_model):
    if not output_model.parent.is_dir():
        raise FileNotFoundError(f"Output directory does not exist: {output_model.parent}")


def export_model(model_name, output_model=None, precision="mixed", task_name=None, overwrite=False,
                 manifest=False, qualification_xyz=None, skip_qualification=False, allow_unpinned=False):
    """Load, trace, script, save, reload and qualify a single precision profile."""
    if precision not in PROFILES:
        raise ValueError(f"Unknown precision profile: {precision}")
    task_name = default_task(model_name, task_name)
    output_model = Path(output_model or default_output_path(model_name, task_name, precision))
    validate_export_paths(output_model)
    check_destination(output_model, overwrite)
    manifest_path = Path(str(output_model) + ".manifest.json")
    if manifest:
        check_destination(manifest_path, overwrite)
    checkpoint = resolve_checkpoint_file(model_name)
    checkpoint_sha = check_pinned_checkpoint(model_name, checkpoint.path, allow_unpinned)
    qualification_xyz = Path(qualification_xyz or default_qualification_xyz())
    if not skip_qualification and not qualification_xyz.is_file():
        raise FileNotFoundError(f"Qualification geometry does not exist: {qualification_xyz} "
                                "(set --qualification-xyz or --skip-qualification)")

    print(f"UMA export: {model_name} task={task_name} profile={precision} -> {output_model}")
    systems = None
    references = None
    reference_patched = False
    if not skip_qualification:
        systems = {"isolated": read_ffx_xyz(qualification_xyz, atom_limit=9),
                   "periodic": read_ffx_xyz(qualification_xyz)}
        # Native references first, before FAIR-Chem is patched for tracing.
        reference_patched = _PATCHES_APPLIED
        references = native_references(model_name, task_name, systems)
    ensure_export_patches()
    # Always load in float64 so normalizer/reference constants keep full precision; prepare_network
    # converts the network itself to the profile dtype.
    predictor = load_predictor(model_name, torch.float64, external_graph=True)
    if task_name not in getattr(predictor, "dataset_to_tasks", {}):
        raise ValueError(f"UMA task '{task_name}' is unavailable. "
                         f"Available tasks: {sorted(str(n) for n in predictor.dataset_to_tasks)}")
    traced, postprocessing, backbone, source_dtypes = prepare_network(predictor, task_name, precision)
    network_audit = audit_network(traced, precision)
    options = {"precision": precision, "model_name": model_name, "task": task_name,
               "output_model": output_model.name}
    metadata = build_metadata(model_name, task_name, precision, output_model, checkpoint_sha,
                              checkpoint.path, backbone, predictor, postprocessing, source_dtypes, options)
    wrapper = EnergyWithStrain(traced, precision == "mixed", *postprocessing,
                               cutoff=metadata["cutoff_angstrom"],
                               max_atomic_number=metadata["max_atomic_number"]).eval()
    compiled = torch.jit.script(wrapper)
    audit = audit_graph(compiled)
    audit["network"] = network_audit
    # Validate in the destination filesystem, then publish without an overwrite race. Failed
    # exports never leave a partial requested artifact behind.
    with tempfile.TemporaryDirectory(prefix=".uma-export-", dir=output_model.parent) as directory:
        staged = Path(directory) / output_model.name
        compiled.save(str(staged), _extra_files={METADATA_FILENAME: json.dumps(metadata, indent=2)})
        reloaded, embedded = load_artifact(staged)
        if embedded != metadata:
            raise ValueError("Embedded metadata changed during serialization.")
        report = {"graph_audit": audit, "torch_version": torch.__version__}
        if not skip_qualification:
            report["qualification"] = qualify(reloaded, references, precision, systems,
                                              metadata["cutoff_angstrom"], reference_patched)
        staged_manifest = Path(directory) / manifest_path.name
        if manifest:
            from datetime import datetime, timezone
            staged_manifest.write_text(json.dumps({
                "metadata": metadata, "artifact_sha256": sha256sum(staged), "validation": report,
                "export_timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            }, indent=2) + "\n")
        if overwrite:
            os.replace(staged, output_model)
        else:
            os.link(staged, output_model)
        if manifest:
            if overwrite:
                os.replace(staged_manifest, manifest_path)
            else:
                os.link(staged_manifest, manifest_path)
    return compiled, output_model, metadata


def resolve_precision(precision=None, default="mixed"):
    if precision is not None and precision not in PROFILES:
        raise ValueError(f"Unknown precision: {precision}")
    if default not in PROFILES:
        raise ValueError(f"Unknown default precision: {default}")
    return precision or default


# ------------------------------------------------------------------
# Command-line interface
# ------------------------------------------------------------------

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model_name", help="FAIR-Chem pretrained model name, for example "
                                           "'uma-s-1p2p1' or 'uma-s-1p2p1-ft-d4rev'")
    parser.add_argument("output_model", nargs="?",
                        help="Output (default: UMA-S-<TASK>-<version>_<profile>.pt in cwd)")
    parser.add_argument("--precision", choices=tuple(PROFILES), default="mixed",
                        help="mixed (float32 network, default) or f64; the FFX interface is float64 for both")
    parser.add_argument("--task", help="UMA task fixed at export (default: omc for uma-s-1p2p1, "
                                       "omol for uma-s-1p2p1-ft-d4rev)")
    parser.add_argument("--force", action="store_true", help="Explicitly approve replacing an existing artifact")
    parser.add_argument("--manifest", action="store_true", help="Write optional <output>.manifest.json")
    parser.add_argument("--qualification-xyz", type=Path,
                        help="FFX XYZ with cell on line 2 used for native parity checks "
                             "(default: examples/acetamide.P1.xyz in the FFX source tree)")
    parser.add_argument("--skip-qualification", action="store_true",
                        help="skip the native-parity, finite-difference and virial checks")
    parser.add_argument("--allow-unpinned", action="store_true",
                        help="allow a checkpoint whose SHA-256 is not pinned in CHECKPOINT_SHA256")
    args = parser.parse_args(argv)
    try:
        _, path, _ = export_model(
            args.model_name, args.output_model, args.precision, task_name=args.task,
            overwrite=args.force, manifest=args.manifest, qualification_xyz=args.qualification_xyz,
            skip_qualification=args.skip_qualification, allow_unpinned=args.allow_unpinned)
    except (FileNotFoundError, FileExistsError, ValueError, KeyError) as error:
        parser.error(str(error))
    print(f"Exported {path} ({args.precision}); SHA-256 {sha256sum(path)}")


if __name__ == "__main__":
    main()
