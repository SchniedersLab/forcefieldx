#!/usr/bin/env python3
"""Generate an independent FAIR-Chem energy reference for the ROY Y.P1 crystal.

Usage (uma-djl environment): python validate_uma_roy.py --checkpoint uma-s-1p2p1 --task-name omc \
    --output uma_roy_reference.properties
Requires FAIR-Chem, torch, ASE, and NumPy. Predictions are evaluated with the
unmodified FAIR-Chem CPU float64 calculator, with the charge and spin baked into the exports. Coordinates and cell parameters are in angstrom and degrees.
"""

import argparse
import importlib.metadata
import platform
from pathlib import Path

import numpy as np
import torch
from ase import Atoms
from ase.geometry import cellpar_to_cell
from fairchem.core import pretrained_mlip
from fairchem.core.calculate.ase_calculator import FAIRChemCalculator
from fairchem.core.units.mlip_unit import InferenceSettings

import validate_uma_periodic as periodic


RESOURCE_DIRECTORY = Path(__file__).resolve().parent
ROY_XYZ = RESOURCE_DIRECTORY / "Y.P1.xyz"
ENERGY_TOLERANCE_KCAL_PER_MOL = 0.001
EV_TO_KCAL_PER_MOL = 23.06054783061903


def read_roy_xyz(path):
    """Read Tinker XYZ atom records and the embedded periodic cell."""
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        raise ValueError(f"Incomplete Tinker XYZ fixture: {path}")
    try:
        atom_count = int(lines[0].split()[0])
        cell_parameters = np.asarray([float(value) for value in lines[1].split()])
    except (IndexError, ValueError) as error:
        raise ValueError(f"Invalid Tinker XYZ header in {path}") from error
    if atom_count != 108 or len(cell_parameters) != 6:
        raise ValueError(
            f"Expected 108 ROY atoms and six cell parameters in {path}; "
            f"found {atom_count} atoms and {len(cell_parameters)} cell values"
        )
    if not np.isfinite(cell_parameters).all() or np.any(cell_parameters[:3] <= 0.0):
        raise ValueError(f"Invalid periodic cell parameters in {path}")
    if len(lines) < atom_count + 2:
        raise ValueError(f"Missing atom records in {path}")

    symbols = []
    positions = []
    for atom_index, line in enumerate(lines[2:atom_count + 2], start=1):
        fields = line.split()
        if len(fields) < 5 or int(fields[0]) != atom_index:
            raise ValueError(f"Invalid atom record {atom_index} in {path}")
        symbols.append(fields[1])
        positions.append([float(value) for value in fields[2:5]])
    positions = np.asarray(positions, dtype=np.float64)
    if not np.isfinite(positions).all():
        raise ValueError(f"Non-finite atom coordinates in {path}")

    atoms = Atoms(
        symbols=symbols,
        positions=positions,
        cell=cellpar_to_cell(cell_parameters),
        pbc=True,
    )
    return atoms


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", required=True, help="FAIR-Chem model or checkpoint path")
    parser.add_argument("--task-name", choices=tuple(periodic.TASK_SPIN), default="omc")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cutoff", type=float, default=periodic.FAIRCHEM_CUTOFF)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    if args.cutoff != periodic.FAIRCHEM_CUTOFF:
        parser.error(f"FAIR-Chem's ASE calculator uses a fixed {periodic.FAIRCHEM_CUTOFF:g} A cutoff")
    charge = periodic.FIXED_CHARGE
    spin = periodic.TASK_SPIN[args.task_name]

    torch.manual_seed(args.seed)
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    inference_settings = InferenceSettings(
        tf32=False, activation_checkpointing=False, merge_mole=False, compile=False,
        external_graph_gen=False, use_quaternion_wigner=True, torch_num_threads=1,
        base_precision_dtype=torch.float64)
    predictor = pretrained_mlip.get_predict_unit(
        args.checkpoint, device="cpu", inference_settings=inference_settings, seed=args.seed)
    if args.task_name not in predictor.dataset_to_tasks:
        parser.error(f"Task {args.task_name!r} is unavailable in checkpoint {args.checkpoint!r}; "
                     f"available tasks: {sorted(predictor.dataset_to_tasks)}")
    calculator = FAIRChemCalculator(predictor, task_name=args.task_name)
    atoms = read_roy_xyz(ROY_XYZ)
    energy, _, _, _ = periodic.evaluate_uma(calculator, atoms, args.cutoff, "ROY Y.P1", charge, spin)
    edges = periodic.ase_edges(atoms, args.cutoff)
    checkpoint_path = Path(pretrained_mlip.resolve_checkpoint(args.checkpoint).path)
    properties = {
        "model.family": "UMA",
        "model.architecture": "eSCNMDMoeBackbone",
        "model.checkpoint.sha256": periodic.sha256_file(checkpoint_path),
        "model.cutoff_angstrom": format(args.cutoff, ".17g"),
        "model.atomic_numbers": ",".join(map(str, periodic.MODEL_ATOMIC_NUMBERS)),
        "model.interface_version": str(periodic.INTERFACE_VERSION),
        "model.task": args.task_name,
        "model.fixed_charge": str(charge),
        "model.fixed_spin": str(spin),
        "roy.xyz.sha256": periodic.sha256_file(ROY_XYZ),
        "roy.atom_count": str(len(atoms)),
        "roy.species": ",".join(map(str, atoms.numbers)),
        "roy.pbc": "true,true,true",
        "roy.cutoff": format(args.cutoff, ".17g"),
        "roy.cell": periodic.flattened(atoms.cell.array),
        "roy.coordinates": periodic.flattened(atoms.positions),
        "roy.edge_count": str(len(edges)),
        "roy.edges": ";".join(",".join(map(str, edge)) for edge in edges),
        "roy.energy.ev": format(energy, ".17g"),
        "roy.energy.kcal_per_mol": format(energy * EV_TO_KCAL_PER_MOL, ".17g"),
        "roy.energy.tolerance.kcal_per_mol": format(ENERGY_TOLERANCE_KCAL_PER_MOL, ".17g"),
        "reference.implementation": "FAIRChemCalculator",
        "reference.checkpoint": args.checkpoint,
        "reference.task_name": args.task_name,
        "reference.charge": str(charge),
        "reference.spin": str(spin),
        "reference.energy_convention": "FAIR-Chem denormalized output with element references restored",
        "reference.precision": "float64",
        "reference.device": "cpu",
        "reference.use_quaternion_wigner": "true",
        "reference.seed": str(args.seed),
        "reference.python.version": platform.python_version(),
        "reference.torch.version": torch.__version__,
        "reference.fairchem_core.version": importlib.metadata.version("fairchem-core"),
        "reference.ase.version": importlib.metadata.version("ase"),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    lines = ["# Generated by validate_uma_roy.py using unmodified FAIR-Chem; no FFX evaluation."]
    lines.extend(f"{key}={properties[key]}" for key in sorted(properties))
    args.output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"FAIR-Chem ROY Y.P1 ({args.task_name}, charge {charge}, spin {spin}) energy: "
          f"{energy:.12f} eV = {energy * EV_TO_KCAL_PER_MOL:.8f} kcal/mol")
    print(f"ROY Y.P1 edges validated against ASE: {len(edges)}")
    print(f"Wrote independent reference: {args.output}")


if __name__ == "__main__":
    main()
