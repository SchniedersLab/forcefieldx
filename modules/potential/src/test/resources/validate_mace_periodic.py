#!/usr/bin/env python3
"""Generate complete ASE periodic edges and a native float64 MACE periodic-water reference.

Usage: python validate_mace_periodic.py --checkpoint MACE-OFF23_medium.model \
           --model MACE-OFF23_medium_mixed.pt --output periodic.properties
The reference energies and forces come from the original MACE checkpoint evaluated in float64 by the
native MACECalculator; the exported TorchScript (interface version 1) is read only for its embedded
metadata, which must name the same checkpoint. No model download is performed. Only load trusted
models. Cells and coordinates are in angstrom.
"""

import argparse
import hashlib
import importlib.metadata
import itertools
import json
import platform
import zipfile
from pathlib import Path

import numpy as np
import torch
from ase import Atoms
from ase.geometry import cellpar_to_cell
from ase.neighborlist import neighbor_list
from mace.calculators import MACECalculator


RESOURCE_DIRECTORY = Path(__file__).resolve().parent


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def model_reference_properties(path, checkpoint):
    """Return semantic provenance of an interface-version-1 export and its source checkpoint."""
    with zipfile.ZipFile(path) as archive:
        metadata_paths = [name for name in archive.namelist()
                          if name.endswith("extra/metadata.json")]
        if len(metadata_paths) != 1:
            raise ValueError(
                f"Expected one embedded metadata.json in {path}, found {metadata_paths}"
            )
        metadata = json.loads(archive.read(metadata_paths[0]))
    required = {
        "model_family": metadata.get("model_family"),
        "architecture": metadata.get("architecture"),
        "checkpoint_basename": metadata.get("checkpoint_basename"),
        "source_model_sha256": metadata.get("source_model_sha256"),
        "cutoff_angstrom": metadata.get("cutoff_angstrom"),
        "atomic_numbers": metadata.get("atomic_numbers"),
        "interface_version": metadata.get("interface_version"),
    }
    missing = [key for key, value in required.items() if value is None]
    if missing:
        raise ValueError(f"MACE export metadata is missing required fields {missing}: {path}")
    if int(required["interface_version"]) != 1:
        raise ValueError(f"Expected MACE interface version 1, found {required['interface_version']}: {path}")
    checkpoint_sha256 = sha256_file(checkpoint)
    if checkpoint_sha256 != required["source_model_sha256"]:
        raise ValueError(f"{path.name} was not exported from {checkpoint.name}")
    return {
        "model.torchscript.filename": path.name,
        "model.family": str(required["model_family"]),
        "model.architecture": str(required["architecture"]),
        "model.checkpoint.basename": str(required["checkpoint_basename"]),
        "model.checkpoint.sha256": checkpoint_sha256,
        "model.interface_version": str(required["interface_version"]),
        "model.cutoff_angstrom": format(float(required["cutoff_angstrom"]), ".17g"),
        "model.atomic_numbers": ",".join(map(str, required["atomic_numbers"])),
    }


def native_calculator(checkpoint):
    """The original MACE model in float64, the reference for every exported profile."""
    return MACECalculator(model_paths=str(checkpoint), device="cpu", default_dtype="float64",
                          compute_stress=False)


def read_tinker_xyz(path):
    """Read Tinker XYZ coordinates and, when present, its embedded cell."""
    lines = path.read_text(encoding="utf-8").splitlines()
    count = int(lines[0].split()[0])
    if count <= 0 or len(lines) < count + 1:
        raise ValueError(f"Invalid XYZ atom count in {path}")
    first = lines[1].split()
    try:
        cell = [float(value) for value in first] if len(first) == 6 else None
    except ValueError:
        cell = None
    has_cell = cell is not None
    start = 2 if has_cell else 1
    if len(lines) < start + count:
        raise ValueError(f"Missing XYZ atom records in {path}")
    symbols, positions = [], []
    for index, line in enumerate(lines[start:start + count], 1):
        fields = line.split()
        if len(fields) < 6 or int(fields[0]) != index:
            raise ValueError(f"Invalid XYZ atom record {index} in {path}")
        symbols.append(fields[1])
        positions.append([float(value) for value in fields[2:5]])
    if not np.isfinite(positions).all():
        raise ValueError(f"Non-finite coordinates in {path}")
    atoms = Atoms(symbols, positions=positions)
    if has_cell:
        cell = np.asarray(cell)
        if (not np.isfinite(cell).all() or np.any(cell[:3] <= 0)
                or np.any(cell[3:] <= 0) or np.any(cell[3:] >= 180)):
            raise ValueError(f"Invalid cell in {path}")
        atoms.set_cell(cellpar_to_cell(cell))
        atoms.set_pbc(True)
    return atoms


def read_cell_parameters(path):
    """Read the conventional FFX cell settings from a property file."""
    keys = ("a-axis", "b-axis", "c-axis", "alpha", "beta", "gamma")
    values = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.replace("=", " ", 1).split()
        if len(fields) >= 2 and fields[0].lower() in keys:
            values[fields[0].lower()] = float(fields[1])
    if any(key not in values for key in keys):
        raise ValueError(f"Missing cell parameters in {path}")
    return [values[key] for key in keys]


def flattened(values):
    """Use round-trip precision and Java-properties-compatible comma lists."""
    return ",".join(format(float(value), ".17g") for value in np.asarray(values).ravel())


def exhaustive_edges(atoms, cutoff):
    """Independently enumerate every image within reciprocal-cell-derived bounds."""
    cell = np.asarray(atoms.cell)
    inverse = np.linalg.inv(cell)
    bounds = cutoff * np.linalg.norm(inverse, axis=0)
    edges = []
    for i, position_i in enumerate(atoms.positions):
        for j, position_j in enumerate(atoms.positions):
            delta = position_j - position_i
            fractional = delta @ inverse
            ranges = [
                range(int(np.floor(-value - bound)) - 1,
                      int(np.ceil(-value + bound)) + 2)
                for value, bound in zip(fractional, bounds)
            ]
            for shift in itertools.product(*ranges):
                if i == j and shift == (0, 0, 0):
                    continue
                displacement = delta + np.asarray(shift) @ cell
                if float(displacement @ displacement) < cutoff * cutoff:
                    edges.append((i, j, *shift))
    return sorted(edges)


def ase_edges(atoms, cutoff):
    """Return directed (i,j,Sx,Sy,Sz), with r_j-r_i+S@cell strictly inside cutoff."""
    source, target, shifts = neighbor_list("ijS", atoms, cutoff, self_interaction=False)
    edges = []
    for i, j, shift in zip(source, target, shifts):
        displacement = atoms.positions[j] - atoms.positions[i] + shift @ atoms.cell.array
        if float(displacement @ displacement) < cutoff * cutoff:
            edges.append((int(i), int(j), *(int(value) for value in shift)))
    edges.sort()
    if len(edges) != len(set(edges)):
        raise AssertionError("ASE returned duplicate edges")
    if edges != exhaustive_edges(atoms, cutoff):
        raise AssertionError("ASE edges differ from independent image enumeration")
    edge_set = set(edges)
    if any((j, i, -sx, -sy, -sz) not in edge_set for i, j, sx, sy, sz in edges):
        raise AssertionError("Missing reverse directed edge")
    return edges


def reference_cases(cutoff):
    triclinic = np.array([[4.0, 0.0, 0.0], [1.2, 4.3, 0.0], [-0.7, 0.8, 4.6]])
    positions = np.array([[0.2, 0.4, 0.6], [2.4, 1.3, 2.0], [1.1, 3.2, 3.8]])
    wraps = np.array([[2, -1, 1], [-2, 2, 0], [1, 0, -2]])
    water = read_tinker_xyz(RESOURCE_DIRECTORY / "mace_periodic_water.xyz")
    water.set_cell(cellpar_to_cell(read_cell_parameters(
        RESOURCE_DIRECTORY / "mace_periodic_water.properties")))
    water.set_pbc(True)
    cases = {
        "cubic_large": (Atoms("OH2", positions=[[1, 1, 1], [1.8, 1.6, 1],
                                                [0.2, 1.6, 1]], cell=[20, 20, 20], pbc=True), 5.0),
        "single_atom": (Atoms("H", positions=[[0, 0, 0]], cell=[4, 4, 4], pbc=True), 5.0),
        "two_atom_small": (Atoms("OH", positions=[[0.2, 0.3, 0.4], [2.1, 1.7, 2.4]],
                                 cell=[4, 4, 4], pbc=True), 5.0),
        "triclinic": (Atoms("OH2", positions=positions, cell=triclinic, pbc=True), 5.0),
        "unwrapped": (Atoms("OH2", positions=positions + wraps @ triclinic,
                            cell=triclinic, pbc=True), 5.0),
        "cutoff_boundary": (Atoms("H4", positions=[[0, 0, 0], [4.999999, 0, 0],
                                                    [0, 5, 0], [0, 0, 5.000001]],
                                  cell=[20, 20, 20], pbc=True), 5.0),
        "empty": (Atoms("H", positions=[[0.3, 0.2, 0.1]], cell=[20, 20, 20], pbc=True), 5.0),
        "water": (water, cutoff),
    }
    return cases, wraps


def water_reference(calculator, atoms):
    """Native float64 energy and forces; there is no cold/warm distinction for an eager model."""
    atoms.calc = calculator
    energy = float(atoms.get_potential_energy())
    forces = np.asarray(atoms.get_forces()).copy()
    if not np.isfinite(energy) or forces.shape != (3, 3) or not np.isfinite(forces).all():
        raise ValueError("Native MACE returned invalid periodic water energy or forces")
    return {
        "water.cold.energy.ev": format(energy, ".17g"),
        "water.cold.forces.ev_per_angstrom": flattened(forces),
        "water.energy.ev": format(energy, ".17g"),
        "water.forces.ev_per_angstrom": flattened(forces),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True, help="Original MACE .model file")
    parser.add_argument("--model", type=Path, required=True, help="Exported TorchScript artifact")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.resolve() in {args.model.resolve(), args.checkpoint.resolve()}:
        parser.error("output must not overwrite a model")
    torch.manual_seed(0)
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    torch.set_default_dtype(torch.float64)
    calculator = native_calculator(args.checkpoint)
    cutoff = float(calculator.models[0].r_max)
    atomic_numbers = [int(value) for value in calculator.models[0].atomic_numbers.tolist()]
    cases, wraps = reference_cases(cutoff)
    properties = {
        **model_reference_properties(args.model, args.checkpoint),
        "model.cutoff": format(cutoff, ".17g"),
        "case.names": ",".join(cases),
        "coordinates.units": "angstrom",
        "arrays.layout": "row-major",
        "edges.layout": "i,j,Sx,Sy,Sz;lexicographic",
        "edges.displacement": "r_j-r_i+S@cell",
        "edges.cutoff_rule": "distance < cutoff",
        "precision": "float64",
        "device": "cpu",
        "torch.num_threads": "1",
        "torch.seed": "0",
        "torch.deterministic_algorithms": "true",
        "reference.implementation": "native MACECalculator float64 on the original checkpoint",
        "python.version": platform.python_version(),
    }
    all_edges = {}
    for name, (atoms, case_cutoff) in cases.items():
        edges = ase_edges(atoms, case_cutoff)
        all_edges[name] = edges
        properties.update({
            f"{name}.cell": flattened(atoms.cell.array),
            f"{name}.coordinates": flattened(atoms.positions),
            f"{name}.species": ",".join(map(str, atoms.numbers)),
            f"{name}.pbc": "true,true,true",
            f"{name}.cutoff": format(case_cutoff, ".17g"),
            f"{name}.edges": ";".join(",".join(map(str, edge)) for edge in edges),
            f"{name}.edge_count": str(len(edges)),
        })
    expected_single = sorted((0, 0, *shift) for shift in
                             [(1, 0, 0), (-1, 0, 0), (0, 1, 0),
                              (0, -1, 0), (0, 0, 1), (0, 0, -1)])
    if all_edges["single_atom"] != expected_single or all_edges["empty"]:
        raise AssertionError("Incorrect single-atom or empty graph")
    if all_edges["cutoff_boundary"] != [(0, 1, 0, 0, 0), (1, 0, 0, 0, 0)]:
        raise AssertionError("Strict cutoff boundary check failed")
    transformed = sorted(
        (i, j, *(np.asarray([sx, sy, sz]) + wraps[i] - wraps[j]))
        for i, j, sx, sy, sz in all_edges["triclinic"]
    )
    if all_edges["unwrapped"] != transformed:
        raise AssertionError("Independent atom unwrapping changed image connectivity")
    properties["unwrapped.lattice_offsets"] = ",".join(map(str, wraps.ravel()))
    properties.update(water_reference(calculator, cases["water"][0]))
    for package in ("torch", "mace-torch", "ase", "numpy", "e3nn"):
        properties[f"version.{package}"] = importlib.metadata.version(package)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        "# Generated by validate_mace_periodic.py; no Java/DJL evaluation.\n"
        + "\n".join(f"{key}={value}" for key, value in properties.items()) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote {args.output}")
    print(f"Checkpoint SHA-256: {properties['model.checkpoint.sha256']}")
    for name, edges in all_edges.items():
        print(f"{name}: {len(edges)} directed edges (ASE/exhaustive match)")
    for key in ("water.cold.energy.ev", "water.cold.forces.ev_per_angstrom",
                "water.energy.ev", "water.forces.ev_per_angstrom"):
        print(f"{key}={properties[key]}")


if __name__ == "__main__":
    main()