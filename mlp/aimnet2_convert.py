#!/usr/bin/env python3
"""Export a complete AIMNet2 energy-only model (forces and virial by caller autograd) for FFX tensor graphs."""

import argparse
import hashlib
import importlib.metadata
import itertools
import json
import math
import sys
import warnings
from unittest.mock import patch
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import torch
from torch import Tensor, nn
from torch.jit._script import script
from torch.jit._serialization import load, save
from torch.jit._trace import trace

from aimnet.calculators import AIMNet2Calculator
from aimnet import nbops
from aimnet.calculators.model_registry import get_model_path, try_resolve_registry_model_name

sys.path.insert(0, str(Path(__file__).resolve().parent))
import aimnet2_generate_references as references


MODEL_NAMES = ("aimnet2", "aimnet2-2025")
CHECKPOINT_SHA256 = {
    "aimnet2": "f0f7c054539ad3261bd36f9b11c56d12f87cb723e25bea7521755bbd3ec24e28",
    "aimnet2-2025": references.CHECKPOINT_SHA256,
}
ENSEMBLE_MEMBER = 0
SHORT_CUTOFF = 5.0
LONG_CUTOFF = 15.0
ENERGY_TOLERANCE_EV = 1.0e-4
REFERENCE_ENERGY_TOLERANCE_PER_ATOM_EV = 1.0e-5
FORCE_TOLERANCE_EV_PER_ANGSTROM = 1.0e-4
VIRIAL_MIXED_TOLERANCE_EV = 0.05
SUPPORTED_ATOMIC_NUMBERS = (1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 53)
DEFAULT_OUTPUT_NAMES = {
    "aimnet2": "AIMNet2",
    "aimnet2-2025": "AIMNet2-2025",
}
PRECISIONS = ("mixed", "f64")
PRECISION_SUFFIXES = {"mixed": "mixed", "f64": "f64"}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def cell_geometry(cell_parameters):
    return np.asarray(references.row_cell(cell_parameters), dtype=np.float64)


def perpendicular_widths(cell):
    a, b, c = cell
    volume = abs(float(np.dot(a, np.cross(b, c))))
    return np.asarray(
        [volume / np.linalg.norm(np.cross(b, c)),
         volume / np.linalg.norm(np.cross(c, a)),
         volume / np.linalg.norm(np.cross(a, b))],
        dtype=np.float64,
    )


def directed_edges(coordinates, cutoff, cell=None, periodic=False):
    """Independent brute-force directed-edge construction; image shift adds to j."""
    coordinates = np.asarray(coordinates, dtype=np.float64)
    atom_count = len(coordinates)
    rows = [[] for _ in range(atom_count)]
    cutoff2 = cutoff * cutoff

    if periodic:
        widths = perpendicular_widths(cell)
        limits = [int(math.ceil(cutoff / width)) + 1 for width in widths]
        translations = itertools.product(
            range(-limits[0], limits[0] + 1),
            range(-limits[1], limits[1] + 1),
            range(-limits[2], limits[2] + 1),
        )
    else:
        cell = np.eye(3, dtype=np.float64)
        translations = [(0, 0, 0)]

    for shift in translations:
        shift_vector = np.asarray(shift, dtype=np.float64) @ cell
        displacement = coordinates[None, :, :] + shift_vector - coordinates[:, None, :]
        distance2 = np.einsum("ijk,ijk->ij", displacement, displacement)
        inside = distance2 < cutoff2
        if shift == (0, 0, 0):
            np.fill_diagonal(inside, False)
        centers, neighbors = np.nonzero(inside)
        for center, neighbor in zip(centers.tolist(), neighbors.tolist()):
            rows[center].append((neighbor, shift))

    for row in rows:
        row.sort(key=lambda edge: (edge[0], edge[1][0], edge[1][1], edge[1][2]))
    return rows


def all_pair_edges(atom_count):
    return [[(neighbor, (0, 0, 0)) for neighbor in range(atom_count) if neighbor != center]
            for center in range(atom_count)]


def pack_edges(rows):
    atom_count = len(rows)
    row_width = max(1, max((len(row) for row in rows), default=0))
    neighbors = np.full((atom_count + 1, row_width), atom_count, dtype=np.int32)
    shifts = np.zeros((atom_count + 1, row_width, 3), dtype=np.int32)
    for center, row in enumerate(rows):
        for slot, (neighbor, image_shift) in enumerate(row):
            neighbors[center, slot] = neighbor
            shifts[center, slot] = image_shift
    return torch.from_numpy(neighbors), torch.from_numpy(shifts)


def graph_input(atomic_numbers, coordinates, charge, cell, pbc):
    atom_count = len(atomic_numbers)
    periodic = bool(np.asarray(pbc, dtype=np.bool_).all())
    cell = np.asarray(cell, dtype=np.float64)
    short_rows = directed_edges(coordinates, SHORT_CUTOFF, cell, periodic)
    long_rows = directed_edges(coordinates, LONG_CUTOFF, cell, periodic)
    full_rows = all_pair_edges(atom_count)

    nbmat, shifts = pack_edges(short_rows)
    nbmat_lr, shifts_lr = pack_edges(long_rows)
    nbmat_full, shifts_full = pack_edges(full_rows)
    nbmat_d3, shifts_d3 = pack_edges(long_rows)

    numbers = torch.tensor([*atomic_numbers, 0], dtype=torch.int32)
    coord = torch.from_numpy(np.vstack([coordinates, np.zeros((1, 3))]).astype(np.float64))
    pbc_tensor = torch.tensor(pbc, dtype=torch.bool)
    data = {
        "numbers": numbers,
        "coord": coord,
        "charge": torch.tensor([charge], dtype=torch.float32),
        "mol_idx": torch.zeros(atom_count + 1, dtype=torch.int64),
        "cell": torch.tensor(cell, dtype=torch.float64),
        "pbc": pbc_tensor,
        "nbmat": nbmat,
        "shifts": shifts,
        "nbmat_coulomb": nbmat_full,
        "shifts_coulomb": shifts_full,
        "nbmat_lr": nbmat_lr,
        "shifts_lr": shifts_lr,
        "nbmat_dftd3": nbmat_d3,
        "shifts_dftd3": shifts_d3,
    }
    return data, {"short": short_rows, "long": long_rows, "full": full_rows}


def floating_dtype(dtype):
    """Promote floating tensor dtypes while preserving integer and Boolean inputs."""
    if dtype in (torch.float16, torch.bfloat16, torch.float32, torch.float64):
        return torch.float64
    return dtype


def configure_calculator_precision(calculator, precision):
    """Configure the native calculator and all of its floating-point inputs."""
    if precision not in PRECISIONS:
        raise ValueError(f"Unknown precision profile: {precision}")
    if precision == "mixed":
        return

    calculator.model = calculator.model.to(dtype=torch.float64)
    calculator.model._required_keys_dtype = [
        floating_dtype(dtype) for dtype in calculator.model._required_keys_dtype
    ]
    calculator.model._optional_keys_dtype = [
        floating_dtype(dtype) for dtype in calculator.model._optional_keys_dtype
    ]
    calculator.keys_in = {key: floating_dtype(dtype) for key, dtype in calculator.keys_in.items()}
    calculator.keys_in_optional = {
        key: floating_dtype(dtype) for key, dtype in calculator.keys_in_optional.items()
    }
    if calculator.external_coulomb is not None:
        calculator.external_coulomb = calculator.external_coulomb.to(dtype=torch.float64)
    if calculator.external_dftd3 is not None:
        calculator.external_dftd3 = calculator.external_dftd3.to(dtype=torch.float64)

    floating_dtypes = {
        tensor.dtype
        for tensor in (*calculator.model.parameters(), *calculator.model.buffers())
        if tensor.is_floating_point()
    }
    if floating_dtypes != {torch.float64}:
        raise RuntimeError(f"Full-f64 AIMNet2 contains non-double model tensors: {floating_dtypes}")


def precision_tolerances(precision):
    if precision == "mixed":
        return ENERGY_TOLERANCE_EV, FORCE_TOLERANCE_EV_PER_ANGSTROM
    return 3.0e-5, 1.0e-5


def default_output_path(model_name, precision, directory=None):
    if model_name not in DEFAULT_OUTPUT_NAMES:
        raise ValueError(f"Unknown model name: {model_name}")
    if precision not in PRECISION_SUFFIXES:
        raise ValueError(f"Unknown precision profile: {precision}")
    directory = Path.cwd() if directory is None else Path(directory)
    return directory / f"{DEFAULT_OUTPUT_NAMES[model_name]}_{PRECISION_SUFFIXES[precision]}.pt"


def check_destination(input_model, output_model, overwrite=False):
    input_model = Path(input_model).resolve()
    output_model = Path(output_model).resolve()
    if input_model == output_model:
        raise ValueError("Output must not replace the source checkpoint.")
    if output_model.exists() and not overwrite:
        raise FileExistsError(f"Refusing to overwrite {output_model}; use --force to approve replacement.")


def native_edges(prepared, suffix, atom_count, coordinates, cell, periodic):
    matrix = prepared[f"nbmat{suffix}"].detach().cpu().numpy()
    shift_key = f"shifts{suffix}"
    shift_matrix = prepared.get(shift_key)
    shifts = shift_matrix.detach().cpu().numpy() if shift_matrix is not None else None
    wrap_shifts = np.zeros((atom_count, 3), dtype=np.int64)
    if periodic:
        native_coordinates = prepared["coord"].detach().cpu().numpy()[:atom_count]
        wrap_shifts = np.rint((native_coordinates - coordinates) @ np.linalg.inv(cell)).astype(np.int64)
        wrapped_coordinates = coordinates + wrap_shifts @ cell
        if not np.allclose(native_coordinates, wrapped_coordinates, atol=2.0e-5, rtol=0.0):
            raise RuntimeError("Native calculator coordinate normalization is not a whole-cell translation")
    result = set()
    for center in range(atom_count):
        for slot, neighbor in enumerate(matrix[center]):
            neighbor = int(neighbor)
            if neighbor >= atom_count:
                continue
            shift = (0, 0, 0) if shifts is None else tuple(int(v) for v in shifts[center, slot])
            if periodic:
                # Translate native image shifts from calculator-wrapped coordinates to input XYZ coordinates.
                shift = tuple(np.asarray(shift) + wrap_shifts[neighbor] - wrap_shifts[center])
            result.add((center, neighbor, shift))
    return result


def external_edges(rows):
    return {(center, neighbor, shift)
            for center, row in enumerate(rows)
            for neighbor, shift in row}


def verify_graph_parity(native, packed, atom_count, periodic, coordinates, cell):
    suffixes = (("", "short"), ("_lr", "long"), ("_dftd3", "long"))
    if periodic:
        suffixes += (("_coulomb", "long"),)
    else:
        # Isolated Coulomb is intentionally full range, not the finite graph.
        native_full = native_edges(native, "_coulomb", atom_count, coordinates, cell, False)
        expected_full = external_edges(packed["full"])
        if native_full != expected_full:
            raise RuntimeError(f"Isolated full-Coulomb edge mismatch: {len(native_full ^ expected_full)} directed edges")
    for suffix, name in suffixes:
        native_set = native_edges(native, suffix, atom_count, coordinates, cell, periodic)
        packed_set = external_edges(packed[name])
        if native_set != packed_set:
            raise RuntimeError(
                f"Native/external {name} graph mismatch: {len(native_set ^ packed_set)} directed edges"
            )


class PortableEnergy(nn.Module):
    """AIMNet2 core plus differentiable pure-tensor Coulomb and DFT-D3 terms."""

    def __init__(self, calculator):
        super().__init__()
        self.aimnet = calculator.model.eval().requires_grad_(False)
        self.coulomb = calculator.external_coulomb.eval().requires_grad_(False)
        self.dftd3 = calculator.external_dftd3.eval().requires_grad_(False)

    def forward(self, data: Dict[str, Tensor]) -> Tensor:
        result = self.aimnet(data)
        periodic_data = dict(result)
        periodic_data["nbmat_coulomb"] = result["nbmat_lr"]
        periodic_data["mask_ij_coulomb"] = result["mask_ij_lr"]
        periodic_data["shifts_coulomb"] = result["shifts_lr"]
        periodic_coulomb = self.coulomb._coul_dsf_torch(periodic_data)
        simple_coulomb = self.coulomb.coul_simple(result)
        coulomb_energy = torch.where(result["pbc"].all(), periodic_coulomb, simple_coulomb)

        dispersion_energy = self.dftd3._compute_energy_torch(result)
        return result["energy"].sum() + coulomb_energy.sum() + dispersion_energy.sum()


def functional_atom_mask(x, data, mask_value=0.0, inplace=True):
    """Equivalent packed-layout padding mask without TorchScript view mutation."""
    if nbops.get_nb_mode(data) != 1:
        raise ValueError("Export requires packed neighbor mode 1")
    return torch.cat([x[:-1], torch.full_like(x[:1], mask_value)], dim=0)


def _graph_nodes(block):
    """Yield nodes in a graph, including nodes nested in control-flow blocks."""
    for node in block.nodes():
        yield node
        for nested_block in node.blocks():
            yield from _graph_nodes(nested_block)


def _constant_string(value):
    node = value.node()
    if node.kind() == "prim::Constant" and "value" in node.attributeNames():
        if node.kindOf("value") == "s":
            return node.s("value")
    return None


def _fixed_device_constants(graph):
    return [node for node in _graph_nodes(graph)
            if node.kind() == "prim::Constant"
            and node.output().type().kind() == "DeviceObjType"]


def normalize_traced_device_constants(traced_model):
    """Replace trace-time devices with the device of the input coordinate tensor."""
    graph = traced_model.graph
    torch._C._jit_pass_inline(graph)
    device_constants = _fixed_device_constants(graph)
    if not device_constants:
        return 0

    data_input = next((value for value in graph.inputs()
                       if value.type().kind() == "DictType"), None)
    coordinate_node = None
    if data_input is not None:
        for node in graph.nodes():
            inputs = list(node.inputs())
            if (node.kind() == "aten::__getitem__" and len(inputs) == 2
                    and inputs[0] == data_input and _constant_string(inputs[1]) == "coord"):
                coordinate_node = node
                break
    if coordinate_node is None:
        raise RuntimeError(
            'Cannot make TorchScript device-portable: expected input data["coord"] tensor'
        )

    coordinate_device = graph.create("prim::device", [coordinate_node.output()])
    coordinate_device.output().setType(torch._C.DeviceObjType.get())
    coordinate_device.insertAfter(coordinate_node)

    replacement_count = 0
    for constant in device_constants:
        for use in list(constant.output().uses()):
            use.user.replaceInput(use.offset, coordinate_device.output())
            replacement_count += 1
        if not list(constant.output().uses()):
            constant.destroy()

    graph.lint()
    if _fixed_device_constants(graph):
        raise RuntimeError("TorchScript graph still contains fixed device constants after normalization")
    return replacement_count


def audit_portable_graph(graph_or_module):
    """Reject fixed device placement and operators requiring a Python/native extension."""
    graph = getattr(graph_or_module, "inlined_graph", graph_or_module)
    fixed_devices = _fixed_device_constants(graph)
    if fixed_devices:
        values = [node.s("value") for node in fixed_devices
                  if "value" in node.attributeNames() and node.kindOf("value") == "s"]
        raise RuntimeError(f"TorchScript graph contains fixed device constants: {values}")
    custom_ops = [node.kind() for node in _graph_nodes(graph)
                  if "nvalchemi" in node.kind().lower()
                  or "pythonop" in node.kind().lower()]
    if custom_ops:
        raise RuntimeError(f"Portable inference graph contains non-portable operators: {custom_ops}")


def audit_full_f64_graph(graph_or_module):
    """Reject explicit float32 casts in a full-f64 TorchScript graph."""
    graph = getattr(graph_or_module, "inlined_graph", graph_or_module)
    float32_casts = []
    for node in _graph_nodes(graph):
        if node.kind() in ("aten::float", "aten::half", "aten::bfloat16"):
            float32_casts.append(node.kind())
        elif node.kind() == "aten::to":
            schema = node.schema()
            dtype_index = 2 if "to.device(" in schema else 1
            inputs = list(node.inputs())
            if len(inputs) > dtype_index:
                dtype_node = inputs[dtype_index].node()
                if (dtype_node.kind() == "prim::Constant"
                        and "value" in dtype_node.attributeNames()
                        and dtype_node.kindOf("value") == "i"
                        and dtype_node.i("value") == 6):
                    float32_casts.append(str(node))
    if float32_casts:
        raise RuntimeError(f"Full-f64 TorchScript graph contains float32 casts: {float32_casts[:8]}")


# Positional tensor arguments of the exported ``forward``, in order, followed by ``strain``.
# DJL's NDList path passes tensors positionally, so the order is part of the FFX contract.
INPUT_ORDER = ("numbers", "coord", "charge", "mol_idx", "cell", "pbc", "nbmat", "shifts",
               "nbmat_lr", "shifts_lr", "nbmat_coulomb", "shifts_coulomb",
               "nbmat_dftd3", "shifts_dftd3")
STRAIN_INPUT = "strain"
FORWARD_ARGUMENTS = INPUT_ORDER + (STRAIN_INPUT,)


class EnergyWithStrain(nn.Module):
    """Energy-only float64 FFX interface for mixed or fully double AIMNet2 evaluation.

    ``forward`` takes plain tensor arguments (see ``FORWARD_ARGUMENTS``) and returns the total
    energy in eV as a float64 scalar. No derivative is taken inside the graph: the caller
    differentiates with respect to ``coord`` (forces = -dE/dcoord) and ``strain`` (virial = dE/dstrain)
    with its own autograd, e.g. a DJL ``GradientCollector``. ``strain`` is a [3,3] float64 matrix that
    is zero for the undeformed system; it is symmetrized and applied to coordinates and cell as
    ``x' = x + x @ sym(strain)``, so that dE/dstrain is the virial (eV), as in the UMA export.
    """

    __constants__ = ["precision"]

    def __init__(self, energy_model, precision="mixed"):
        super().__init__()
        self.energy_model = energy_model
        self.precision = precision
        self.register_buffer("supported", torch.tensor(
            SUPPORTED_ATOMIC_NUMBERS, dtype=torch.int32))

    def forward(self, numbers: Tensor, coord: Tensor, charge: Tensor, mol_idx: Tensor,
                cell: Tensor, pbc: Tensor, nbmat: Tensor, shifts: Tensor,
                nbmat_lr: Tensor, shifts_lr: Tensor, nbmat_coulomb: Tensor,
                shifts_coulomb: Tensor, nbmat_dftd3: Tensor, shifts_dftd3: Tensor,
                strain: Tensor) -> Tensor:
        assert coord.dtype == torch.float64, "Only float64 coordinates are qualified"
        assert cell.dtype == torch.float64, "Only float64 cells are qualified"
        assert strain.dtype == torch.float64, "Only float64 strains are qualified"
        assert strain.dim() == 2 and strain.size(0) == 3 and strain.size(1) == 3, "Strain must be 3x3"
        assert bool(torch.isfinite(coord).all()), "Coordinates must be finite"
        assert bool(torch.isfinite(cell).all()), "Cell must be finite"
        assert bool(torch.isfinite(strain).all()), "Strain must be finite"
        assert charge.numel() == 1 and bool((charge == 0).all()), "Only neutral systems are qualified"
        assert pbc.numel() == 3, "Expected three PBC flags"
        assert bool(pbc.all()) or not bool(pbc.any()), "Partial periodicity is unsupported"
        assert bool((numbers[:-1].unsqueeze(1) == self.supported.unsqueeze(0)).any(1).all()), "Unsupported element"
        symmetric_strain = 0.5 * (strain + strain.transpose(0, 1))
        strained_coord = coord + torch.matmul(coord, symmetric_strain)
        strained_cell = cell + torch.matmul(cell, symmetric_strain)
        model_data: Dict[str, Tensor] = {
            "numbers": numbers, "coord": strained_coord, "charge": charge, "mol_idx": mol_idx,
            "cell": strained_cell, "pbc": pbc, "nbmat": nbmat, "shifts": shifts,
            "nbmat_lr": nbmat_lr, "shifts_lr": shifts_lr,
            "nbmat_coulomb": nbmat_coulomb, "shifts_coulomb": shifts_coulomb,
            "nbmat_dftd3": nbmat_dftd3, "shifts_dftd3": shifts_dftd3,
        }
        if self.precision == "mixed":
            model_data["coord"] = strained_coord.to(dtype=torch.float32)
            model_data["cell"] = strained_cell.to(dtype=torch.float32)
        energy = self.energy_model(model_data).sum()
        assert energy.dtype == torch.float64, "AIMNet2 energy must be returned as float64"
        return energy


def zero_strain():
    return torch.zeros(3, 3, dtype=torch.float64)


def forward_arguments(data, coord=None, strain=None):
    """Positional argument list for the exported module from a ``graph_input`` dictionary."""
    arguments = [data[key] for key in INPUT_ORDER]
    if coord is not None:
        arguments[INPUT_ORDER.index("coord")] = coord
    arguments.append(zero_strain() if strain is None else strain)
    return arguments


def energy_only(artifact, data, coord=None, strain=None):
    """Energy (eV) without autograd."""
    with torch.no_grad():
        return artifact(*forward_arguments(data, coord, strain))


def energy_forces_virial(artifact, data):
    """What an FFX caller does: one forward and one backward pass.

    Returns (energy, forces [N,3] = -dE/dcoord for the real atoms, virial [3,3] = dE/dstrain)."""
    coord = data["coord"].detach().clone().requires_grad_(True)
    strain = zero_strain().requires_grad_(True)
    energy = artifact(*forward_arguments(data, coord, strain))
    grad_coord, grad_strain = torch.autograd.grad([energy], [coord, strain])
    assert grad_coord.dtype == torch.float64 and grad_strain.dtype == torch.float64
    return energy.detach(), -grad_coord.detach()[:-1], grad_strain.detach()


def manifest(output, model_path, calculator, model_name, precision="mixed", include_artifact_hash=True):
    metadata = dict(calculator.metadata or {})
    full_double = precision == "f64"
    model_precision = "float64 throughout model geometry, network, electrostatics, and D3" if full_double else (
        "native float32 geometry/network and native float64 energy operations"
    )
    coordinate_policy = (
        "float64 [N+1,3] in angstrom; retained through AIMNet2 geometry/network"
        if full_double else
        "float64 [N+1,3] in angstrom; cast to native float32 before AIMNet2 geometry/network"
    )
    cell_policy = (
        "float64 [3,3] row-vector lattice in angstrom; retained through AIMNet2 geometry/network; identity for isolated inputs"
        if full_double else
        "float64 [3,3] row-vector lattice in angstrom; cast to native float32 before AIMNet2 geometry/network; identity for isolated inputs"
    )
    force_policy = (
        "caller takes the float64 negative gradient -dE/dcoord through the fully promoted float64 AIMNet2 calculation; the first N rows (real atoms) are the forces, the last (dummy) row is ignored"
        if full_double else
        "caller takes the float64 negative gradient -dE/dcoord through the native float32 cast and geometry/network; the first N rows (real atoms) are the forces, the last (dummy) row is ignored"
    )
    return {
        "interface_version": 1,
        "export_dtype": "float64",
        "precision_profile": precision,
        "artifact": output.name,
        "artifact_sha256": sha256_file(output) if include_artifact_hash else None,
        "model_identifier": model_name,
        "resolved_registry_name": try_resolve_registry_model_name(model_name),
        "checkpoint_filename": model_path.name,
        "checkpoint_sha256": sha256_file(model_path),
        "ensemble_member_zero_based": ENSEMBLE_MEMBER,
        "precision": model_precision,
        "validation_tolerances": {
            "native_energy_absolute_ev": precision_tolerances(precision)[0],
            "native_force_component_absolute_ev_per_angstrom": precision_tolerances(precision)[1],
            "finite_difference_force_absolute_ev_per_angstrom": 1.0e-5 if full_double else 0.005,
        },
        "precision_policy": {
            "ffx_interface": "float64 coordinates/cell/strain and energy; forces and virial by caller autograd",
            "geometry_and_network": "float64; all floating parameters, buffers, and model inputs are promoted"
            if full_double else
            "native float32; float64 coordinates and cell are cast at the AIMNet2 boundary",
            "energy": "float64 calculation and accumulation throughout the model and external terms"
            if full_double else
            "preserve native float64 energy terms and accumulation",
            "forces": "caller differentiates the full float64 energy calculation (float64 gradient)"
            if full_double else
            "caller differentiates energy through the native float32 cast (float64 gradient without claiming float64 network differentiation)",
        },
        "package_versions": {
            "python": sys.version.split()[0],
            "aimnet": importlib.metadata.version("aimnet"),
            "numpy": np.__version__,
            "torch": torch.__version__,
        },
        "supported_atomic_numbers": list(SUPPORTED_ATOMIC_NUMBERS),
        "cutoffs_angstrom": {
            "short_range": SHORT_CUTOFF,
            "long_range_coulomb": LONG_CUTOFF,
            "dftd3": LONG_CUTOFF,
            "dftd3_smoothing": [12.0, LONG_CUTOFF],
        },
        "units": {"coordinates": "angstrom", "cell": "angstrom", "charge": "elementary charge",
                  "energy": "eV", "forces": "eV/angstrom"},
        "input_contract": {
            "one_system_per_evaluation": True,
            "atomic_numbers": "int32 [N+1]; actual atomic numbers Z; final dummy entry is 0",
            "coordinates": f"{coordinate_policy}; final dummy row is zero",
            "charge": "float32 [1], total system charge in elementary charge; only neutral systems qualified",
            "cell": cell_policy,
            "pbc": "bool [3]; only all-false isolated or all-true fully periodic P1 accepted",
            "neighbor_indices": "int32 [N+1,M] directed center rows; valid targets 0..N-1; sentinel N",
            "image_shifts": "int32 [N+1,M,3]; displacement is coord[j] + shift @ cell - coord[i]",
            "neighbor_padding": "sentinel N; dummy center row contains only sentinel N; shift padding is zero",
            "dynamic_sizes": "N and each neighbor width M are dynamic; arrays are independently padded by graph",
            "graphs": {
                "nbmat/shifts": f"AIMNet2 short-range cutoff {SHORT_CUTOFF} angstrom",
                "nbmat_lr/shifts_lr": f"long-range periodic DSF cutoff {LONG_CUTOFF} angstrom; nonperiodic rows may use the same finite range",
                "nbmat_coulomb/shifts_coulomb": "all directed non-self pairs with zero image shifts; preserves untruncated isolated Coulomb",
                "nbmat_dftd3/shifts_dftd3": f"DFT-D3 cutoff {LONG_CUTOFF} angstrom with nonzero periodic self-images retained",
            },
            "forward_arguments": list(FORWARD_ARGUMENTS),
            "forward_signature": "forward(" + ", ".join(FORWARD_ARGUMENTS) + ") -> energy; positional tensors, no dict",
            "strain": "float64 [3,3]; zero for the undeformed system; symmetrized and applied as x' = x + x @ sym(strain) "
                      "to coordinates and cell; set requires_grad to obtain the virial",
            "output": "float64 scalar total energy in eV; no derivatives are computed inside the graph",
            "forces": force_policy,
            "virial": "dE/dstrain (eV, 3x3 symmetric), same convention as the UMA export; taken by the caller",
        },
        "model_metadata": metadata,
        "external_physics": {
            "isolated_coulomb": "untruncated simple Coulomb; embedded short range is not subtracted",
            "periodic_coulomb": "automatic DSF fallback, alpha 0.2 per angstrom, cutoff 15 angstrom",
            "dispersion": "DFT-D3 BJ; differentiable pure-tensor implementation from aimnet.modules.lr.DFTD3",
            "custom_native_ops": "none in exported inference graph",
        },
        "verification_tolerances": {
            "energy_absolute_ev": ENERGY_TOLERANCE_EV,
            "force_component_absolute_ev_per_angstrom": FORCE_TOLERANCE_EV_PER_ANGSTROM,
            "float32_periodic_rounding": "Native per-atom wrapping versus original XYZ float32 coordinates gives ~5.1e-5 eV/angstrom; identical wrapped coordinates reduce this to ~4.5e-6",
        },
    }


def validate_embedded_metadata(expected, reloaded):
    if "artifact_sha256" in expected or "artifact_sha256" in reloaded:
        raise RuntimeError("The embedded metadata must not contain a self-referential artifact hash")
    required = {
        "interface_version", "precision_profile", "model_identifier", "checkpoint_sha256", "package_versions",
        "supported_atomic_numbers", "cutoffs_angstrom", "units", "input_contract",
        "precision_policy",
        "external_physics",
    }
    missing = required - reloaded.keys()
    if missing:
        raise RuntimeError(f"Embedded metadata is missing required provenance: {sorted(missing)}")
    if reloaded != expected:
        raise RuntimeError("Embedded TorchScript provenance changed during save/reload")


def build_systems(roy_xyz):
    records, cell_parameters = references.xyz_records(roy_xyz)
    indices = references.first_molecule_indices(records)
    isolated = references.calculator_input(records, indices)
    periodic = references.calculator_input(records)
    cell = cell_geometry(cell_parameters)
    return {
        "water": (references.WATER, np.eye(3), [False, False, False]),
        "roy_isolated": (isolated, np.eye(3), [False, False, False]),
        "roy_p1": (periodic, cell, [True, True, True]),
    }


def verify_against_native(artifact, calculator, systems, reference_path=None, precision="mixed"):
    cases = {}
    energy_tolerance, force_tolerance = precision_tolerances(precision)
    if reference_path is not None:
        reference = json.loads(reference_path.read_text(encoding="utf-8"))
        cases = {case["name"]: case for case in reference["cases"]}
        missing_cases = set(systems) - cases.keys()
        if missing_cases:
            raise ValueError(f"Reference manifest is missing cases: {sorted(missing_cases)}")
    for name, (geometry, cell, pbc) in systems.items():
        numbers = geometry["numbers"]
        coordinates = np.asarray(geometry["coord"], dtype=np.float64)
        model_input, graphs = graph_input(numbers, coordinates, geometry["charge"], cell, pbc)
        native_geometry = dict(geometry)
        if any(pbc):
            native_geometry["cell"] = cell.tolist()
            native_geometry["pbc"] = list(pbc)
        calculator.set_lrcoulomb_method("dsf" if any(pbc) else "simple")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            native_prepared = calculator.prepare_input(native_geometry)
            native_result = calculator(native_geometry, forces=True)
        verify_graph_parity(native_prepared, graphs, len(numbers), all(pbc), coordinates, cell)

        energy, forces, virial = energy_forces_virial(artifact, model_input)
        native_energy = float(native_result["energy"].detach().cpu().sum())
        native_forces = native_result["forces"].detach().cpu().numpy()[:len(numbers)]
        exported_forces = forces.detach().cpu().numpy()
        energy_error = abs(float(energy.detach().cpu()) - native_energy)
        force_error = float(np.max(np.abs(exported_forces - native_forces)))
        if energy_error > energy_tolerance or force_error > force_tolerance:
            raise AssertionError(
                f"{name} export mismatch: |dE|={energy_error:.3g} eV, "
                f"max |dF|={force_error:.3g} eV/angstrom"
            )
        if name in cases:
            stored = cases[name]
            reference_energy_error = abs(float(energy.detach().cpu()) - stored["energy_ev"])
            reference_force_error = float(
                np.max(np.abs(exported_forces - np.asarray(stored["forces_ev_per_angstrom"])))
            )
            # The stored reference was generated by a different torch build (float32 reductions
            # differ across releases/runtimes), so its total energy error grows with system size.
            # Use the per-atom tolerance that the FFX Java tests use; the same-environment native
            # comparison above keeps the tight absolute tolerance.
            reference_energy_tolerance = max(energy_tolerance,
                                             REFERENCE_ENERGY_TOLERANCE_PER_ATOM_EV * len(numbers))
            if (reference_energy_error > reference_energy_tolerance
                    or reference_force_error > force_tolerance):
                raise AssertionError(
                    f"{name} export/reference mismatch: |dE|={reference_energy_error:.3g} eV, "
                    f"max |dF|={reference_force_error:.3g} eV/angstrom"
                )
        print(
            f"{name}: {len(numbers)} atoms, E={float(energy.detach()):.12f} eV, "
            f"|dE(native)|={energy_error:.3g} eV, max|dF(native)|={force_error:.3g} eV/angstrom"
        )


def verify_finite_differences(artifact, systems, precision="mixed"):
    report = {}
    if precision == "f64":
        step = 1.0e-4
        tolerance = 1.0e-5
        reason = "full float64 evaluation with central-difference truncation"
    else:
        step = 0.002
        tolerance = 0.005
        reason = "float32 atomic-energy rounding and central-difference truncation"
    for name, (geometry, cell, pbc) in systems.items():
        data, _ = graph_input(geometry["numbers"], geometry["coord"], geometry["charge"], cell, pbc)
        _, forces, _ = energy_forces_virial(artifact, data)
        maximum_error = 0.0
        for atom, axis in ((0, 2), (1, 1)):
            energies = []
            for sign in (1, -1):
                perturbed = {key: value.clone() for key, value in data.items()}
                perturbed["coord"][atom, axis] += sign * step
                energies.append(float(energy_only(artifact, perturbed)))
            numerical_force = -(energies[0] - energies[1]) / (2 * step)
            error = abs(float(forces[atom, axis].detach()) - numerical_force)
            maximum_error = max(maximum_error, error)
            if not math.isfinite(error) or error > tolerance:
                raise AssertionError(f"{name} force finite difference failed for atom {atom}, axis {axis}: {error}")
        report[name] = {"maximum_force_error_ev_per_angstrom": maximum_error}
    return {"step_angstrom": step, "absolute_tolerance_ev_per_angstrom": tolerance,
            "reason": reason,
            "samples_zero_based": [[0, 2], [1, 1]], "systems": report}


def verify_virial(artifact, systems, precision="mixed"):
    """Check dE/dstrain by central differences, and for isolated systems against sym(sum r_i (x) dE/dr_i)."""
    if precision == "f64":
        step, tolerance = 1.0e-5, 1.0e-5
    else:
        step, tolerance = 1.0e-3, VIRIAL_MIXED_TOLERANCE_EV
    report = {}
    for name, (geometry, cell, pbc) in systems.items():
        data, _ = graph_input(geometry["numbers"], geometry["coord"], geometry["charge"], cell, pbc)
        _, forces, virial = energy_forces_virial(artifact, data)
        if not bool(torch.isfinite(virial).all()) or tuple(virial.shape) != (3, 3):
            raise AssertionError(f"{name} virial is not a finite 3x3 tensor")
        maximum_error = 0.0
        for row, column in ((0, 0), (1, 2), (2, 1), (2, 2)):
            energies = []
            for sign in (1, -1):
                strain = zero_strain()
                strain[row, column] = sign * step
                energies.append(float(energy_only(artifact, data, strain=strain)))
            numerical = (energies[0] - energies[1]) / (2 * step)
            error = abs(float(virial[row, column]) - numerical)
            maximum_error = max(maximum_error, error)
            if not math.isfinite(error) or error > tolerance:
                raise AssertionError(f"{name} virial finite difference failed at ({row},{column}): "
                                     f"{error:.3g} eV (analytic {float(virial[row, column]):.9g}, numerical {numerical:.9g})")
        entry = {"maximum_fd_error_ev": maximum_error}
        if not all(pbc):
            coordinates = data["coord"][:-1].numpy()
            expected = coordinates.T @ (-forces.numpy())
            expected = 0.5 * (expected + expected.T)
            identity_error = float(np.max(np.abs(virial.numpy() - expected)))
            entry["isolated_identity_error_ev"] = identity_error
            if identity_error > tolerance:
                raise AssertionError(f"{name} isolated virial identity failed: {identity_error:.3g} eV")
        report[name] = entry
        print(f"{name}: virial FD max error {maximum_error:.3g} eV; |virial|max {float(virial.abs().max()):.6g} eV")
    return {"step": step, "absolute_tolerance_ev": tolerance, "components_zero_based": [[0, 0], [1, 2], [2, 1], [2, 2]],
            "systems": report}


def export(roy_xyz: Path, reference_path: Path | None, output: Path, threads: int,
           model_name: str, precision: str = "mixed", write_manifest: bool = False,
           overwrite: bool = False):
    if precision not in PRECISIONS:
        raise ValueError(f"Unknown precision profile: {precision}")
    model_path = Path(get_model_path(model_name))
    if not model_path.is_file():
        raise FileNotFoundError(f"Resolved checkpoint must already be installed locally: {model_path}")
    checkpoint_hash = sha256_file(model_path)
    if checkpoint_hash != CHECKPOINT_SHA256[model_name]:
        raise ValueError(f"Resolved {model_name} checkpoint differs from its pinned model")
    check_destination(model_path, output, overwrite)
    if reference_path is not None:
        reference_metadata = json.loads(reference_path.read_text(encoding="utf-8"))["provenance"]
        if reference_metadata["checkpoint_sha256"] != checkpoint_hash:
            raise ValueError(
                f"Numeric references were generated with a different checkpoint than {model_name}"
            )
    torch.set_num_threads(threads)
    calculator = AIMNet2Calculator(model_name, device="cpu", ensemble_member=ENSEMBLE_MEMBER)
    configure_calculator_precision(calculator, precision)
    systems = build_systems(roy_xyz)

    system, cell, pbc = systems["roy_p1"]
    sample, sample_graph = graph_input(system["numbers"], system["coord"], system["charge"], cell, pbc)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        native_prepared = calculator.prepare_input(
            {**system, "cell": cell.tolist(), "pbc": list(pbc)}
        )
    verify_graph_parity(
        native_prepared,
        sample_graph,
        len(system["numbers"]),
        True,
        np.asarray(system["coord"], dtype=np.float64),
        cell,
    )

    energy_module = PortableEnergy(calculator).eval()
    with warnings.catch_warnings(record=True) as trace_warnings:
        warnings.simplefilter("always")
        with patch.object(nbops, "mask_i_", functional_atom_mask):
            traced_energy = trace(energy_module, (sample,), strict=False, check_trace=False)
    rewritten_devices = normalize_traced_device_constants(traced_energy)
    audit_portable_graph(traced_energy)
    force_module = script(EnergyWithStrain(traced_energy, precision).eval())
    audit_portable_graph(force_module)
    if precision == "f64":
        audit_full_f64_graph(force_module)

    if not output.parent.is_dir():
        raise FileNotFoundError(f"Output directory does not exist: {output.parent}")
    embedded_metadata = manifest(
        output, model_path, calculator, model_name, precision, include_artifact_hash=False
    )
    # The artifact hash belongs in the sidecar only; embedding it would be self-referential.
    embedded_metadata.pop("artifact_sha256")
    save(force_module, str(output), _extra_files={"metadata.json": json.dumps(embedded_metadata)})
    extra_files = {"metadata.json": ""}
    reloaded = load(str(output), map_location="cpu", _extra_files=extra_files).eval()
    audit_portable_graph(reloaded)
    if precision == "f64":
        audit_full_f64_graph(reloaded)
    validate_embedded_metadata(embedded_metadata, json.loads(extra_files["metadata.json"]))
    selected_references = reference_path if precision == "mixed" else None
    verify_against_native(reloaded, calculator, systems, selected_references, precision)
    finite_differences = verify_finite_differences(reloaded, systems, precision)
    virial_checks = verify_virial(reloaded, systems, precision)

    # A small deterministic displacement exercises dynamic coordinates on the reloaded graph.
    displaced = dict(system)
    displaced["coord"] = [list(row) for row in system["coord"]]
    displaced["coord"][0] = [displaced["coord"][0][0] + 0.013,
                               displaced["coord"][0][1] - 0.009,
                               displaced["coord"][0][2] + 0.005]
    displaced_cell = cell
    moved_input, _ = graph_input(
        displaced["numbers"], displaced["coord"], displaced["charge"], displaced_cell, pbc
    )
    native_moved = dict(displaced)
    if any(pbc):
        native_moved["cell"] = cell.tolist()
        native_moved["pbc"] = list(pbc)
    calculator.set_lrcoulomb_method("dsf" if any(pbc) else "simple")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        reference_moved = calculator(native_moved, forces=True)
    moved_energy, moved_forces, _ = energy_forces_virial(reloaded, moved_input)
    moved_energy_error = abs(float(moved_energy.detach()) - float(reference_moved["energy"].detach().cpu().sum()))
    moved_force_error = float(
        np.max(
            np.abs(
                moved_forces.detach().cpu().numpy()
                - reference_moved["forces"].detach().cpu().numpy()[:len(displaced["numbers"])]
            )
        )
    )
    energy_tolerance, force_tolerance = precision_tolerances(precision)
    if moved_energy_error > energy_tolerance or moved_force_error > force_tolerance:
        raise AssertionError(
            f"Displaced P1 export mismatch: |dE|={moved_energy_error:.3g} eV, "
            f"max |dF|={moved_force_error:.3g} eV/angstrom"
        )

    print(f"Normalized {rewritten_devices} traced device placement(s) to follow input coordinates.")
    print(f"Saved TorchScript artifact with embedded provenance: {output}")
    if write_manifest:
        artifact_manifest = manifest(output, model_path, calculator, model_name, precision)
        artifact_manifest["coordinate_finite_differences"] = finite_differences
        artifact_manifest["virial_checks"] = virial_checks
        artifact_manifest["trace_warnings"] = [str(item.message) for item in trace_warnings]
        artifact_manifest["displaced_p1_validation"] = {
            "coordinate_delta_angstrom": [0.013, -0.009, 0.005],
            "energy_error_ev": moved_energy_error,
            "maximum_force_error_ev_per_angstrom": moved_force_error,
        }
        manifest_path = output.with_suffix(".manifest.json")
        manifest_path.write_text(
            json.dumps(artifact_manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        print(f"Saved external validation manifest: {manifest_path}")
        print(f"Artifact SHA-256: {artifact_manifest['artifact_sha256']}")
    else:
        print("External manifest not generated; use --manifest to write validation details and artifact hash.")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=MODEL_NAMES, default="aimnet2-2025",
                        help="AIMNet2 registry model to export (default: aimnet2-2025)")
    parser.add_argument("--precision", choices=PRECISIONS, default="mixed",
                        help="precision profile: mixed (default) or full float64")
    parser.add_argument("--roy-xyz", type=Path, default=references.DEFAULT_ROY_XYZ)
    parser.add_argument("--references", type=Path,
                        help="Optional native-reference JSON; its checkpoint must match --model")
    parser.add_argument("--output", type=Path,
                        help="TorchScript output path (default: model-named file in current directory)")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--manifest", action="store_true",
                        help="write an external validation manifest and artifact SHA-256 sidecar")
    parser.add_argument("--force", action="store_true",
                        help="approve overwriting an existing TorchScript artifact and manifest")
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be positive")
    if not args.roy_xyz.is_file():
        parser.error(f"ROY XYZ input does not exist: {args.roy_xyz}")
    reference_path = args.references
    if reference_path is None and args.model == "aimnet2-2025":
        reference_path = references.DEFAULT_OUTPUT
    if reference_path is not None and not reference_path.is_file():
        parser.error(f"Reference manifest does not exist: {reference_path}")
    output = args.output or default_output_path(args.model, args.precision)
    if not output.parent.is_dir():
        parser.error(f"Output directory does not exist: {output.parent}")
    manifest_path = output.with_suffix(".manifest.json")
    if output.exists() and not args.force:
        parser.error(f"Refusing to overwrite {output}; pass --force to approve.")
    if args.manifest and manifest_path.exists() and not args.force:
        parser.error(f"Refusing to overwrite {manifest_path}; pass --force to approve.")
    export(args.roy_xyz, reference_path, output, args.threads, args.model, args.precision,
           args.manifest, args.force)


if __name__ == "__main__":
    main()