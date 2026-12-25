#!/usr/bin/env python3
"""Export energy-only MACE potentials (mixed or float64 profile) for FFX.

The exported TorchScript module has a float64-only interface and computes only the total energy;
the caller (FFX, via DJL's gradient collector) differentiates it with respect to the positions
(forces) and a strain (virial). See README-MACE.md for the contract.

Importing this module does not parse arguments, load weights, or write artifacts.
Only load trusted checkpoints: MACE .model files contain Python pickle objects. Known checkpoints
are pinned by SHA-256 (CHECKPOINT_SHA256); others require --allow-unpinned.
"""

import argparse
import copy
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import tempfile
from pathlib import Path
from typing import Dict, Optional

import e3nn
import numpy as np
import torch
from e3nn.util.jit import script as e3nn_script
from torch import Tensor, nn


# Both profiles have a float64 FFX interface; "mixed" runs the network and geometry in float32.
PROFILES = {"mixed": torch.float64, "f64": torch.float64}
PROFILE_SUFFIXES = {"mixed": "mixed", "f64": "f64"}
EXPORTER_VERSION = "3.0"
INTERFACE_VERSION = 1
# Positional tensor arguments of the exported ``forward``, in order. DJL's NDList path passes
# tensors positionally, so the order is part of the FFX contract.
FORWARD_ARGUMENTS = ("positions", "atomic_numbers", "edge_index", "shifts", "strain")
MAX_ATOMIC_NUMBER = 118
PACKAGES = ("torch", "mace-torch", "e3nn", "numpy", "ase")

CHECKPOINT_SHA256 = {
    "MACE-OFF23_large.model": "a29e397dbf3e7a24ac50a9b0dfc919bd5a62efa346f5895a6237b0950c1d76f4",
    "MACE-OFF23_medium.model": "4842c52ad210d6e1f84d6cf1ffa70fae25a7e0d755ed55cf223f43913f587db7",
    "MACE-OFF24_medium.model": "e5ccf5837f685899811a68754e7c994393bfd1a81720393b03c643b46c70bc69",
    "mace_agnesi_medium.model": "ab8baff639a8f295f3eccad3d3ccf574efb6fb63220bd52cd88664211569e521",
}

# Qualification budgets against the native float64 MACE calculator. Energies are extensive, so
# they are per atom; forces are per component (eV/Angstrom); virial finite differences in eV.
# Native-comparison floor when the native model keeps float32 buffers (observed: 6.7e-9 eV/atom, 2.5e-6 eV/A).
NATIVE_FLOAT32_BUFFER_ENERGY_PER_ATOM = 3e-8
NATIVE_FLOAT32_BUFFER_FORCE = 1e-5

QUALIFICATION = {
    "mixed": {"energy_per_atom": 3.0e-6, "force": 1.0e-4, "fd_step": 0.005, "fd_force": 0.003,
              "virial_step": 1.0e-3, "virial": 0.05},
    "f64": {"energy_per_atom": 2.0e-9, "force": 1.0e-9, "fd_step": 0.001, "fd_force": 1.0e-4,
            "virial_step": 1.0e-5, "virial": 1.0e-5},
}


def sha256sum(filename):
    digest = hashlib.sha256()
    with open(filename, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def package_versions():
    versions = {"python": platform.python_version()}
    versions.update({name: importlib.metadata.version(name) for name in PACKAGES})
    return versions


def infer_model_metadata(model_path):
    """Filename hints only; these do not establish accuracy or domain qualification."""
    lower = Path(model_path).name.lower()
    metadata = dict(
        model_version="unknown", chemistry_domain="atomic machine learning potential",
        supports_organic_molecules=None, supports_organic_crystals=None,
        supports_biomolecules=None, supports_inorganic_materials=None,
        supports_metals=None, supports_periodic_systems=True,
    )
    if "off23" in lower or "off24" in lower:
        off23 = "off23" in lower
        metadata.update(
            model_version="OFF23" if off23 else "OFF24",
            chemistry_domain=("organic molecules, molecular crystals, biomolecules, "
                              + ("intermolecular interactions" if off23 else "condensed phase systems")),
            supports_organic_molecules=True, supports_organic_crystals=True,
            supports_biomolecules=True, supports_inorganic_materials=False, supports_metals=False,
        )
    elif any(name in lower for name in ("agnesi", "mace_mp", "medium-0b")):
        metadata.update(
            model_version="MACE-MP",
            chemistry_domain="inorganic materials, crystalline solids, surfaces, materials chemistry",
            supports_organic_molecules=False, supports_organic_crystals=False,
            supports_biomolecules=False, supports_inorganic_materials=True, supports_metals=True,
        )
    return metadata


class MixedPrecisionScaleShiftMACE(nn.Module):
    """Float32 features, original f64 references/scale/shift and f64 graph energy reduction.

    Forces taken by the caller are derivatives through the float32 network, returned as float64
    (not float64 network differentiation).
    """

    def __init__(self, model, reference_energies: Tensor, network_reference_energies: Tensor):
        super().__init__()
        self.model = model
        self.register_buffer("reference_energies", reference_energies.detach().clone().double())
        self.register_buffer(
            "network_reference_energies", network_reference_energies.detach().clone().double()
        )

    def forward(
        self, data: Dict[str, Tensor], training: bool = False, compute_force: bool = True,
    ) -> Dict[str, Optional[Tensor]]:
        network_data = torch.jit.annotate(Dict[str, Tensor], {})
        for key, value in data.items():
            if value.is_floating_point():
                network_data[key] = value.to(dtype=torch.float32)
            else:
                network_data[key] = value
        outputs = self.model(network_data, training, compute_force)
        node_energy_optional = outputs["node_energy"]
        energy_optional = outputs["energy"]
        forces_optional = outputs["forces"]
        assert node_energy_optional is not None
        assert energy_optional is not None
        node_attrs = data["node_attrs"].to(dtype=torch.float64)
        rounded_reference = torch.matmul(node_attrs, self.network_reference_energies)
        original_reference = torch.matmul(node_attrs, self.reference_energies)
        corrected_node_energy = node_energy_optional - rounded_reference + original_reference
        batch = data["batch"]
        energy = torch.zeros_like(energy_optional, dtype=torch.float64)
        energy.index_add_(0, batch, corrected_node_energy)
        interaction_energy = torch.zeros_like(energy_optional, dtype=torch.float64)
        interaction_energy.index_add_(0, batch, node_energy_optional - rounded_reference)
        corrected_forces: Optional[Tensor] = None
        if forces_optional is not None:
            corrected_forces = forces_optional.to(dtype=torch.float64)
        outputs["energy"] = energy
        outputs["node_energy"] = corrected_node_energy
        outputs["interaction_energy"] = interaction_energy
        outputs["forces"] = corrected_forces
        return outputs


class EnergyWithStrain(nn.Module):
    """Energy-only float64 FFX interface for one system per evaluation.

    ``forward(positions, atomic_numbers, edge_index, shifts, strain)`` returns the total energy
    (eV, float64 scalar). No derivative is taken inside the graph: the caller differentiates with
    respect to ``positions`` (forces = -dE/dpositions) and ``strain`` (virial = dE/dstrain).

    * ``positions`` [N,3] float64 Angstrom; ``atomic_numbers`` [N] int64 (mapped to the model's
      species inside the graph); ``edge_index`` [2,E] int64, sender i -> receiver j;
      ``shifts`` [E,3] float64 Cartesian image shifts, ``r_j - r_i + shifts`` is the edge vector.
    * ``strain`` is a [3,3] float64 matrix, zero for the undeformed system; it is symmetrized and
      applied as ``x' = x + x @ sym(strain)`` to the positions and the shifts (the cell is not an
      input, since MACE does not use it for the energy).
    """

    def __init__(self, model, atomic_numbers):
        super().__init__()
        self.model = model
        table = torch.full((MAX_ATOMIC_NUMBER + 1,), -1, dtype=torch.int64)
        for index, number in enumerate(atomic_numbers):
            table[number] = index
        self.register_buffer("z_to_index", table)
        self.num_elements = len(atomic_numbers)

    def forward(self, positions: Tensor, atomic_numbers: Tensor, edge_index: Tensor,
                shifts: Tensor, strain: Tensor) -> Tensor:
        assert positions.dtype == torch.float64, "Only float64 positions are qualified"
        assert shifts.dtype == torch.float64, "Only float64 shifts are qualified"
        assert strain.dtype == torch.float64, "Only float64 strains are qualified"
        assert atomic_numbers.dtype == torch.int64, "atomic_numbers must be int64"
        assert edge_index.dtype == torch.int64, "edge_index must be int64"
        assert positions.dim() == 2 and positions.size(1) == 3, "positions must be [N,3]"
        assert atomic_numbers.dim() == 1 and atomic_numbers.size(0) == positions.size(0), "atomic_numbers must be [N]"
        assert edge_index.dim() == 2 and edge_index.size(0) == 2, "edge_index must be [2,E]"
        assert shifts.dim() == 2 and shifts.size(1) == 3 and shifts.size(0) == edge_index.size(1), "shifts must be [E,3]"
        assert strain.dim() == 2 and strain.size(0) == 3 and strain.size(1) == 3, "strain must be 3x3"
        assert bool(torch.isfinite(positions).all()), "Positions must be finite"
        assert bool(torch.isfinite(shifts).all()), "Shifts must be finite"
        assert bool(torch.isfinite(strain).all()), "Strain must be finite"
        assert bool(((atomic_numbers >= 0) & (atomic_numbers < self.z_to_index.size(0))).all()), "Invalid atomic number"
        index = self.z_to_index[atomic_numbers]
        assert bool((index >= 0).all()), "Unsupported element"
        node_attrs = torch.nn.functional.one_hot(index, self.num_elements).to(dtype=torch.float64)
        symmetric_strain = 0.5 * (strain + strain.transpose(0, 1))
        atom_count = positions.size(0)
        data: Dict[str, Tensor] = {
            "positions": positions + torch.matmul(positions, symmetric_strain),
            "node_attrs": node_attrs,
            "edge_index": edge_index,
            "shifts": shifts + torch.matmul(shifts, symmetric_strain),
            "cell": torch.zeros((3, 3), dtype=torch.float64, device=positions.device),
            "batch": torch.zeros(atom_count, dtype=torch.int64, device=positions.device),
            "ptr": torch.tensor([0, atom_count], dtype=torch.int64, device=positions.device),
        }
        energy = self.model(data, False, False)["energy"]
        assert energy is not None
        return energy.sum()


class UnsupportedArchitectureError(TypeError):
    """Raised when a checkpoint architecture is outside the qualified export scope."""


def prepare_model(model, precision):
    """Prepare a freshly loaded model; never rewrite the source checkpoint."""
    if precision not in PROFILES:
        raise ValueError(f"Unknown precision profile: {precision}")
    if precision != "mixed":
        return model.to(dtype=PROFILES[precision]).eval()
    if type(model).__name__ != "ScaleShiftMACE":
        raise UnsupportedArchitectureError(
            "Mixed export supports ScaleShiftMACE checkpoints only; "
            f"found {type(model).__name__}.")
    if hasattr(model, "joint_embedding") or hasattr(model, "embedding_readout"):
        raise UnsupportedArchitectureError("Mixed export does not support MACE embedding readouts.")
    if len(getattr(model, "heads", ["Default"])) != 1:
        raise ValueError("Mixed export requires exactly one model head.")
    if any(type(readout).__name__ not in ("LinearReadoutBlock", "NonLinearReadoutBlock")
           for readout in model.readouts):
        raise UnsupportedArchitectureError("Mixed export supports only qualified scalar MACE readouts.")
    references = model.atomic_energies_fn.atomic_energies.detach().clone()
    if references.ndim == 2 and references.shape[1] == 1:
        references = references.squeeze(-1)
    elif references.ndim != 1:
        raise ValueError("Mixed export requires a single-head atomic-energy table; "
                         f"found {tuple(references.shape)}.")
    # Keep the checkpoint's own scale and shift (float64 for the qualified checkpoints): model.float()
    # would round them to float32, a systematic relative error of ~6e-8 on the interaction energy.
    original_scale_shift = copy.deepcopy(model.scale_shift)
    model = model.float()
    rounded_references = model.atomic_energies_fn.atomic_energies.detach().clone()
    model.scale_shift = original_scale_shift.double()
    return MixedPrecisionScaleShiftMACE(model.eval(), references, rounded_references).eval()


def tensor_dtypes(model):
    return {"parameters": {name: str(value.dtype) for name, value in model.named_parameters()},
            "buffers": {name: str(value.dtype) for name, value in model.named_buffers()}}


def build_metadata(model, input_model, output_model, precision):
    numbers = [int(z) for z in model.atomic_numbers.tolist()]
    metadata = infer_model_metadata(input_model)
    metadata.update(
        model_family="MACE", model_name=Path(input_model).name, source_model=Path(input_model).name,
        source_model_sha256=sha256sum(input_model), output_model=Path(output_model).name,
        atomic_numbers=numbers, num_supported_elements=len(numbers), max_atomic_number=max(numbers),
        energy_units="eV", gradient_units="eV/Angstrom",
        export_dtype="float64", precision_profile=precision,
        interface_version=INTERFACE_VERSION, package_versions=package_versions(),
    )
    if precision == "mixed":
        metadata.update(
            precision_policy="float32_network_float64_energy_and_api", network_dtype="float32",
            atomic_reference_dtype="float64", scale_shift_dtype="float64", input_dtype="float64",
            energy_dtype="float64", force_dtype="float64",
        )
    network_dtype = "float32" if precision == "mixed" else "float64"
    metadata.update(
        metadata_schema_version=2,
        checkpoint_basename=Path(input_model).name,
        architecture=type(model).__name__,
        selected_head=(getattr(model, "heads", ["Default"])[0]
                       if len(getattr(model, "heads", ["Default"])) == 1 else None),
        cutoff_angstrom=float(model.r_max),
        domain_metadata_basis="filename-inferred hints; not measured crystal accuracy",
        precision={
            "profile": precision, "source_dtypes": tensor_dtypes(model),
            "network_dtype": network_dtype, "geometry_dtype": network_dtype,
            "input_dtype": "float64", "energy_dtype": "float64",
            "force_dtype": "float64", "graph_energy_reduction_dtype": "float64",
            "atomic_reference_policy": ("original checkpoint values promoted to float64"
                                        if precision == "mixed" else "converted to float64"),
            "scale_shift_policy": ("original checkpoint scale/shift kept at their checkpoint precision"
                                   if precision == "mixed" else "converted to float64"),
            "force_backward": ("caller autograd through the float32 network/geometry and float64 "
                               "scale_shift; gradient returned as float64; not float64 network "
                               "differentiation" if precision == "mixed"
                               else "caller autograd at float64"),
        },
        input_contract={
            "forward_arguments": list(FORWARD_ARGUMENTS),
            "forward_signature": "forward(" + ", ".join(FORWARD_ARGUMENTS) + ") -> energy; "
                                 "positional tensors, no dict",
            "floating_dtype": "float64",
            "positions": "[N,3] float64, Cartesian Angstrom",
            "atomic_numbers": "[N] int64 atomic numbers Z; mapped to the model species inside the graph",
            "edge_index": "[2,E] int64, directed sender i -> receiver j; no cross-system edges",
            "shifts": "[E,3] float64, Cartesian image shift in Angstrom; edge vector r_j - r_i + shifts",
            "strain": "float64 [3,3]; zero for the undeformed system; symmetrized and applied as "
                      "x' = x + x @ sym(strain) to positions and shifts; set requires_grad to obtain the virial",
            "one_system_per_evaluation": True,
            "output": "float64 scalar total energy in eV; no derivatives are computed inside the graph",
            "forces": "caller takes -dE/dpositions (eV/Angstrom)",
            "virial": "dE/dstrain (eV, 3x3 symmetric), taken by the caller",
        },
        reproduction={
            "exporter_version": EXPORTER_VERSION, "exporter_sha256": sha256sum(__file__),
            "options": {"precision": precision, "input_model": Path(input_model).name,
                        "output_model": Path(output_model).name},
            "backend": "e3nn.util.jit.script / TorchScript", "export_device": "cpu",
            "torch_default_dtype": str(torch.get_default_dtype()),
            "torch_threads": torch.get_num_threads(),
            "deterministic_algorithms": torch.are_deterministic_algorithms_enabled(),
            "portability_note": "CPU export/audit is not CUDA execution qualification",
        },
    )
    return metadata


def audit_graph(module):
    """Reject Python/custom ops and device-pinned numerical data recursively."""
    operators = torch.jit.export_opnames(module)
    unsupported = [op for op in operators if not op.startswith(("aten::", "prim::"))]
    if unsupported:
        raise ValueError(f"Non-portable operators in saved model: {unsupported}")
    fixed_devices = []
    shape_only_allocations = []

    def shape_only(value, visited):
        if value in visited:
            return True
        visited.add(value)
        for use in value.uses():
            kind = use.user.kind()
            if kind == "aten::size":
                continue
            if kind not in ("aten::expand", "prim::ListConstruct", "aten::broadcast_tensors",
                            "aten::__getitem__", "prim::ListUnpack"):
                return False
            if not all(shape_only(output, visited) for output in use.user.outputs()):
                return False
        return True

    def visit(block):
        for node in block.nodes():
            if node.kind() == "prim::PythonOp":
                raise ValueError("PythonOp cannot be deployed without Python")
            if node.kind() == "prim::Constant" and "value" in node.attributeNames():
                for value in node.outputs():
                    if str(value.type()) == "Device":
                        # A device comparison (e.g. native safe_double's MPS
                        # branch) is not a fixed-placement tensor allocation.
                        for use in value.uses():
                            if use.user.kind() in ("aten::eq", "aten::ne"):
                                continue
                            # e3nn uses CPU scalar placeholders exclusively to
                            # calculate broadcast shapes, never numerical data.
                            if use.user.kind() == "aten::empty" and all(
                                    shape_only(output, set()) for output in use.user.outputs()):
                                shape_only_allocations.append(str(node))
                            else:
                                fixed_devices.append(str(node))
            for child in node.blocks():
                visit(child)

    for submodule in module.modules():
        for name in submodule._c._method_names():
            graph = submodule._c._get_method(name).graph.copy()
            torch._C._jit_pass_inline(graph)
            visit(graph)
    if fixed_devices:
        raise ValueError(f"Fixed device placement in model: {fixed_devices}")
    return {"check": "standard_ops_and_no_device_pinned_numerical_data",
            "operator_count": len(operators), "shape_only_cpu_placeholders": len(shape_only_allocations)}


# ----------------------------------------------------------------------------------------------
# Caller-side helpers: what FFX does (one forward pass, one backward pass).
# ----------------------------------------------------------------------------------------------

def zero_strain():
    return torch.zeros(3, 3, dtype=torch.float64)


def forward_arguments(graph, positions=None, strain=None):
    """Positional argument list for the exported module from a ``system_graph`` dictionary."""
    return [graph["positions"] if positions is None else positions, graph["atomic_numbers"],
            graph["edge_index"], graph["shifts"], zero_strain() if strain is None else strain]


def energy_only(module, graph, positions=None, strain=None):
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


def native_calculator(checkpoint):
    from mace.calculators import MACECalculator
    return MACECalculator(model_paths=str(checkpoint), device="cpu", default_dtype="float64",
                          compute_stress=False)


def system_graph(calculator, atoms):
    """Positional inputs built with the native MACE/ASE neighbor list."""
    batch = calculator._atoms_to_batch(atoms)
    return {"positions": batch["positions"].to(torch.float64),
            "atomic_numbers": torch.tensor(atoms.get_atomic_numbers(), dtype=torch.int64),
            "edge_index": batch["edge_index"].to(torch.int64),
            "shifts": batch["shifts"].to(torch.float64)}


def native_evaluation(calculator, atoms):
    system = atoms.copy()
    system.calc = calculator
    return float(system.get_potential_energy()), np.asarray(system.get_forces())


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


def qualify(module, calculator, profile, systems):
    """Check the reloaded artifact against the native float64 calculator on real systems.

    Energies per atom, forces per component, force and virial finite differences, and for isolated
    systems the identity virial = sym(sum r_i (x) dE/dr_i). Returns a report.
    """
    budget = dict(QUALIFICATION[profile])
    # Some checkpoints (MACE-MP agnesi distance transform) keep float32 buffers that the native
    # calculator never casts, so the native reference itself carries float32 rounding there. The
    # export casts them to float64 and is the more accurate side; widen only the native comparison.
    float32_buffers = sorted(name for name, buffer in calculator.models[0].named_buffers()
                             if buffer.dtype == torch.float32)
    if float32_buffers:
        budget["energy_per_atom"] = max(budget["energy_per_atom"], NATIVE_FLOAT32_BUFFER_ENERGY_PER_ATOM)
        budget["force"] = max(budget["force"], NATIVE_FLOAT32_BUFFER_FORCE)
    report = {"tested_device": "cpu", "reference": "native MACECalculator float64",
              "native_float32_buffers": float32_buffers, "tolerances": budget, "systems": {}}
    for label, atoms in systems.items():
        graph = system_graph(calculator, atoms)
        count = len(atoms)
        native_energy, native_forces = native_evaluation(calculator, atoms)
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
        entry = {"atoms": count, "energy": energy, "energy_error_ev": energy_error,
                 "max_force_error_ev_per_angstrom": force_error,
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
        print(f"{label}: {count} atoms, E={energy:.9f} eV, |dE(native)|={energy_error:.3g} eV, "
              f"max|dF(native)|={force_error:.3g} eV/A, virial FD {virial_report['maximum_fd_error_ev']:.3g} eV")
    return report


def default_qualification_xyz():
    environment = os.environ.get("FFX_ACETAMIDE_P1_XYZ")
    if environment:
        return Path(environment)
    return Path(__file__).resolve().parent.parent / "examples/acetamide.P1.xyz"


def load_artifact(path):
    extra_files = {"metadata.json": ""}
    module = torch.jit.load(str(path), map_location="cpu", _extra_files=extra_files).eval()
    return module, json.loads(extra_files["metadata.json"])


def check_destination(input_model, output_model, overwrite=False):
    if Path(input_model).resolve() == Path(output_model).resolve():
        raise ValueError("Output must not replace the source checkpoint.")
    if Path(output_model).exists() and not overwrite:
        raise FileExistsError(f"Refusing to overwrite {output_model}; use --force to approve replacement.")


def validate_export_paths(input_model, output_model):
    if not input_model.is_file():
        raise FileNotFoundError(f"Checkpoint does not exist or is not a file: {input_model}")
    if not output_model.parent.is_dir():
        raise FileNotFoundError(f"Output directory does not exist: {output_model.parent}")


def check_pinned_checkpoint(input_model, allow_unpinned=False):
    """Verify a known checkpoint against its pinned SHA-256; unknown checkpoints need explicit approval."""
    name = Path(input_model).name
    digest = sha256sum(input_model)
    pinned = CHECKPOINT_SHA256.get(name)
    if pinned is None:
        if not allow_unpinned:
            raise ValueError(f"Checkpoint {name} is not pinned in CHECKPOINT_SHA256 (SHA-256 {digest}); "
                             "pass --allow-unpinned to export an unpinned checkpoint.")
    elif pinned != digest:
        raise ValueError(f"Checkpoint {name} differs from its pinned SHA-256 {pinned} (found {digest}).")
    return digest


def export_model(input_model, output_model=None, precision="mixed", overwrite=False, manifest=False,
                 qualification_xyz=None, skip_qualification=False, allow_unpinned=False):
    """Load, prepare, script, save, reload and qualify a single precision profile."""
    if precision not in PROFILES:
        raise ValueError(f"Unknown precision profile: {precision}")
    input_model = Path(input_model)
    output_model = Path(output_model or default_output_path(input_model, precision))
    validate_export_paths(input_model, output_model)
    check_destination(input_model, output_model, overwrite)
    manifest_path = Path(str(output_model) + ".manifest.json")
    if manifest:
        check_destination(input_model, manifest_path, overwrite)
    check_pinned_checkpoint(input_model, allow_unpinned)
    qualification_xyz = Path(qualification_xyz or default_qualification_xyz())
    if not skip_qualification and not qualification_xyz.is_file():
        raise FileNotFoundError(f"Qualification geometry does not exist: {qualification_xyz} "
                                "(set --qualification-xyz or --skip-qualification)")
    model = torch.load(str(input_model), map_location="cpu", weights_only=False)
    metadata = build_metadata(model, input_model, output_model, precision)
    eager = prepare_model(model, precision)
    metadata["precision"]["prepared_dtypes"] = tensor_dtypes(eager)
    energy_module = EnergyWithStrain(eager, metadata["atomic_numbers"]).eval()
    compiled = e3nn_script(energy_module)
    audit = audit_graph(compiled)
    # Validate in the destination filesystem, then publish without an overwrite race. Failed
    # exports never leave a partial requested artifact behind.
    with tempfile.TemporaryDirectory(prefix=".mace-export-", dir=output_model.parent) as directory:
        staged = Path(directory) / output_model.name
        compiled.save(str(staged), _extra_files={"metadata.json": json.dumps(metadata, indent=2)})
        reloaded, embedded = load_artifact(staged)
        if embedded != metadata:
            raise ValueError("Embedded metadata changed during serialization.")
        report = {"graph_audit": audit, "torch_version": torch.__version__}
        if not skip_qualification:
            calculator = native_calculator(input_model)
            systems = {"isolated": read_ffx_xyz(qualification_xyz, atom_limit=9),
                       "periodic": read_ffx_xyz(qualification_xyz)}
            report["qualification"] = qualify(reloaded, calculator, precision, systems)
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


def default_output_path(input_model, precision):
    if precision not in PROFILE_SUFFIXES:
        raise ValueError(f"Unknown precision profile: {precision}")
    name = Path(input_model).stem
    if name == "mace_agnesi_medium":
        name = "MACE-MP_medium"
    return Path(f"{name}_{PROFILE_SUFFIXES[precision]}.pt")


def resolve_precision(precision=None, default="mixed"):
    if precision is not None and precision not in PROFILES:
        raise ValueError(f"Unknown precision: {precision}")
    if default not in PROFILES:
        raise ValueError(f"Unknown default precision: {default}")
    return precision or default


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_model", help="Trusted MACE checkpoint (*.model)")
    parser.add_argument("output_model", nargs="?", help="Output (default: <checkpoint>_<profile>.pt in cwd)")
    parser.add_argument("--precision", choices=tuple(PROFILES), default="mixed",
                        help="mixed (float32 network, default) or f64; the FFX interface is float64 for both")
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
        precision = args.precision
        _, path, metadata = export_model(
            args.input_model, args.output_model, precision, overwrite=args.force, manifest=args.manifest,
            qualification_xyz=args.qualification_xyz, skip_qualification=args.skip_qualification,
            allow_unpinned=args.allow_unpinned
        )
    except (FileNotFoundError, FileExistsError, ValueError, UnsupportedArchitectureError) as error:
        parser.error(str(error))
    print(f"Exported {path} ({precision}); SHA-256 {sha256sum(path)}")


if __name__ == "__main__":
    main()
