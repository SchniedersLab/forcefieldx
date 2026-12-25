#!/usr/bin/env python3
"""Generate ASE edge fixtures and an independent CPU float64 FAIR-Chem reference.

Usage (uma-djl environment): python validate_uma_periodic.py --checkpoint uma-s-1p2p1 \
    --task-name omc --output uma_periodic_reference.properties [--verify-virial]
Requires FAIR-Chem, torch, ASE, and NumPy. The reference comes from the unmodified FAIR-Chem
calculator in float64 with the charge and spin baked into the exported artifacts; the Java tests
compare the FFX TorchScript exports (mixed and f64 profiles) against it. Cells and coordinates
are in angstrom.
"""

import argparse
import hashlib
import importlib.metadata
import itertools
import platform
from pathlib import Path

import numpy as np
import torch
from ase import Atoms
from ase.build import molecule
from ase.geometry import cellpar_to_cell
from ase.neighborlist import neighbor_list
from fairchem.core import pretrained_mlip
from fairchem.core.calculate.ase_calculator import FAIRChemCalculator
from fairchem.core.units.mlip_unit import InferenceSettings


# Charge and spin multiplicity baked into the exported artifacts (see uma_convert.py): omc is
# trained with spin 0, omol uses the neutral singlet (spin multiplicity 1).
TASK_SPIN = {"omol": 1, "omat": 0, "oc20": 0, "odac": 0, "omc": 0}
FIXED_CHARGE = 0
MODEL_ATOMIC_NUMBERS = list(range(1, 100))
INTERFACE_VERSION = 1
FAIRCHEM_CUTOFF = 6.0
RESOURCE_DIRECTORY = Path(__file__).resolve().parent


def flattened(values):
    """Use round-trip precision and Java-properties-compatible comma lists."""
    return ",".join(format(float(value), ".17g") for value in np.asarray(values).ravel())


def read_tinker_xyz(filename):
    """Read the atom symbols and Cartesian coordinates from a Tinker XYZ file."""
    path = RESOURCE_DIRECTORY / filename
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        raise ValueError(f"Empty Tinker XYZ fixture: {path}")
    header = lines[0].split()
    try:
        atom_count = int(header[0])
    except (IndexError, ValueError) as error:
        raise ValueError(f"Invalid Tinker XYZ header in {path}") from error
    if len(lines) < atom_count + 1:
        raise ValueError(f"Missing atom records in Tinker XYZ fixture: {path}")

    symbols = []
    positions = []
    for atom_index, line in enumerate(lines[1:atom_count + 1], start=1):
        fields = line.split()
        if len(fields) < 6 or int(fields[0]) != atom_index:
            raise ValueError(f"Invalid atom record {atom_index} in {path}")
        symbols.append(fields[1])
        positions.append([float(value) for value in fields[2:5]])
    if symbols != ["O", "H", "H"]:
        raise ValueError(f"Expected O-H-H atom order in water fixture: {path}")
    return Atoms(symbols, positions=positions)


def read_cell_parameters(filename):
    """Read FFX unit-cell parameters, ignoring unrelated force-field properties."""
    path = RESOURCE_DIRECTORY / filename
    values = {}
    keys = ("a-axis", "b-axis", "c-axis", "alpha", "beta", "gamma")
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.replace("=", " ", 1).split(maxsplit=1)
        if len(fields) == 2 and fields[0].lower() in keys:
            values[fields[0].lower()] = float(fields[1])
    if any(key not in values for key in keys):
        raise ValueError(f"Missing cell parameters in {path}; expected {keys}")
    return [values[key] for key in keys]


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


def atoms_edges(atoms, cutoff):
    """Return ASE's directed graph for either periodic or isolated structures."""
    if np.asarray(atoms.pbc).all():
        return ase_edges(atoms, cutoff)

    source, target, shifts = neighbor_list(
        "ijS", atoms, cutoff, self_interaction=False
    )
    edges = []
    for i, j, shift in zip(source, target, shifts):
        displacement = atoms.positions[j] - atoms.positions[i] + shift @ atoms.cell.array
        if float(displacement @ displacement) < cutoff * cutoff:
            edges.append((int(i), int(j), *(int(value) for value in shift)))
    return sorted(edges)


def reference_cases(cutoff):
    triclinic = np.array([[4.0, 0.0, 0.0], [1.2, 4.3, 0.0], [-0.7, 0.8, 4.6]])
    positions = np.array([[0.2, 0.4, 0.6], [2.4, 1.3, 2.0], [1.1, 3.2, 3.8]])
    wraps = np.array([[2, -1, 1], [-2, 2, 0], [1, 0, -2]])
    water = read_tinker_xyz("isolated-water-periodic.xyz")
    cell_parameters = read_cell_parameters("isolated-water-periodic.properties")
    water.set_cell(cellpar_to_cell(cell_parameters))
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


def check_calculator_edges(calculator, atoms, cutoff, name):
    """Ensure FAIR-Chem's ASE graph is identical to the independent fixture graph.

    FAIR-Chem builds this reference graph with pymatgen; without pymatgen (the uma-djl export
    environment omits it) the check is skipped, and the graph is covered by the exporter's
    own ASE-graph qualification.
    """
    try:
        import pymatgen.core  # noqa: F401
    except ImportError:
        return
    expected = atoms_edges(atoms, cutoff)
    data = calculator.a2g(atoms)
    edge_index = data.edge_index.detach().cpu().numpy()
    cell_offsets = data.cell_offsets.detach().cpu().numpy()
    # Pymatgen may wrap periodic input positions into the cell. Convert its
    # offsets back to the original coordinate representation before comparing.
    wraps = np.zeros((len(atoms), 3), dtype=int)
    periodic_axes = np.asarray(atoms.pbc, dtype=bool)
    if periodic_axes.any():
        fractional = atoms.positions @ np.linalg.inv(atoms.cell.array)
        wraps[:, periodic_axes] = np.floor(fractional[:, periodic_axes]).astype(int)
    actual = sorted(
        (
            int(source),
            int(target),
            *(
                int(value)
                for value in np.rint(offset - wraps[target] + wraps[source])
            ),
        )
        for target, source, offset in zip(
            edge_index[0], edge_index[1], cell_offsets
        )
    )
    if actual != expected:
        missing = sorted(set(expected) - set(actual))[:5]
        extra = sorted(set(actual) - set(expected))[:5]
        raise AssertionError(
            f"FAIR-Chem graph differs from ASE reference for {name}: "
            f"{len(actual)} versus {len(expected)} edges; "
            f"first missing={missing}, first extra={extra}"
        )


def evaluate_uma(calculator, atoms, cutoff, name, charge=0, spin=0):
    """Evaluate with the unmodified FAIR-Chem ASE calculator."""
    if cutoff != FAIRCHEM_CUTOFF:
        raise ValueError(
            f"FAIR-Chem's ASE calculator uses a fixed {FAIRCHEM_CUTOFF:g} A "
            f"radius graph; requested cutoff was {cutoff:g} A."
        )
    atoms.info["charge"] = charge
    atoms.info["spin"] = spin
    check_calculator_edges(calculator, atoms, cutoff, name)
    atoms.calc = calculator

    energy = float(atoms.get_potential_energy())
    forces = np.asarray(atoms.get_forces(), dtype=np.float64).copy()
    stress = np.asarray(atoms.get_stress(voigt=False), dtype=np.float64).reshape(3, 3)
    volume = float(atoms.get_volume())
    if not np.isfinite(volume) or volume <= 0.0:
        raise ValueError(f"Invalid cell volume for {name}: {volume}")
    virial = stress * volume

    if (
        not np.isfinite(energy)
        or forces.shape != (len(atoms), 3)
        or not np.isfinite(forces).all()
        or not np.isfinite(stress).all()
        or not np.isfinite(virial).all()
    ):
        raise ValueError("FAIR-Chem returned invalid energy, forces, or stress")

    return energy, forces, stress, virial


def energy_under_strain(calculator, atoms, strain):
    """Evaluate a copied structure after the same symmetric strain convention as FFX."""
    strained = atoms.copy()
    deformation = np.eye(3) + strain
    strained.set_cell(atoms.cell.array @ deformation, scale_atoms=False)
    strained.positions = atoms.positions @ deformation
    strained.calc = calculator
    return float(strained.get_potential_energy())


def verify_virial_finite_difference(calculator, atoms, virial, name, step=1.0e-4):
    """Check virial sign and components against central finite differences."""
    finite_difference = np.zeros((3, 3), dtype=np.float64)
    for row in range(3):
        for column in range(3):
            strain = np.zeros((3, 3), dtype=np.float64)
            strain[row, column] = step if row == column else 0.5 * step
            if row != column:
                strain[column, row] = 0.5 * step
            plus = energy_under_strain(calculator, atoms, strain)
            minus = energy_under_strain(calculator, atoms, -strain)
            finite_difference[row, column] = (plus - minus) / (2.0 * step)

    if not np.allclose(finite_difference, virial, rtol=2.0e-3, atol=2.0e-4):
        maximum_error = float(np.max(np.abs(finite_difference - virial)))
        raise AssertionError(
            f"FAIR-Chem virial finite-difference check failed for {name}; "
            f"maximum component error is {maximum_error:.6g} eV"
        )
    return finite_difference


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as model_file:
        for chunk in iter(lambda: model_file.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", required=True,
                        help="FAIR-Chem registered model name or local checkpoint path")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cutoff", type=float, default=6.0)
    parser.add_argument("--task-name", choices=tuple(TASK_SPIN), default="omc",
                        help="FAIR-Chem task (default: omc)")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--verify-virial", action="store_true",
                        help="Check the ASE stress-to-virial conversion by central finite differences")
    args = parser.parse_args()
    charge = FIXED_CHARGE
    spin = TASK_SPIN[args.task_name]
    if args.cutoff != FAIRCHEM_CUTOFF:
        parser.error(f"FAIR-Chem's ASE calculator uses a fixed {FAIRCHEM_CUTOFF:g} A cutoff")

    torch.manual_seed(args.seed)
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    cutoff = args.cutoff
    cases, wraps = reference_cases(cutoff)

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
    checkpoint_path = Path(pretrained_mlip.resolve_checkpoint(args.checkpoint).path)

    properties = {
        # Identity of the export these references qualify (checked against artifact metadata).
        "model.family": "UMA",
        "model.architecture": "eSCNMDMoeBackbone",
        "model.checkpoint.sha256": sha256_file(checkpoint_path),
        "model.cutoff_angstrom": format(cutoff, ".17g"),
        "model.atomic_numbers": ",".join(map(str, MODEL_ATOMIC_NUMBERS)),
        "model.interface_version": str(INTERFACE_VERSION),
        "model.task": args.task_name,
        "model.fixed_charge": str(charge),
        "model.fixed_spin": str(spin),
        "reference.implementation": "FAIRChemCalculator",
        "reference.checkpoint": args.checkpoint,
        "reference.task_name": args.task_name,
        "reference.charge": str(charge),
        "reference.spin": str(spin),
        "reference.energy_convention": "FAIR-Chem denormalized output with element references restored",
        "reference.precision": "float64",
        "reference.device": "cpu",
        "reference.use_quaternion_wigner": "true",
        "case.names": ",".join(cases),
        "coordinates.units": "angstrom",
        "arrays.layout": "row-major",
        "edges.layout": "i,j,Sx,Sy,Sz;lexicographic",
        "edges.displacement": "r_j-r_i+S@cell",
        "edges.cutoff_rule": "distance < cutoff",
        "torch.num_threads": "1",
        "torch.seed": str(args.seed),
        "torch.deterministic_algorithms": "true",
        "python.version": platform.python_version(),
        "virial.convention": "ASE stress multiplied by cell volume; strain derivative",
    }

    all_edges = {}
    for name, (atoms, case_cutoff) in cases.items():
        edges = ase_edges(atoms, case_cutoff)
        all_edges[name] = edges
        properties.update({
            f"{name}.species": ",".join(map(str, atoms.numbers)),
            f"{name}.pbc": "true,true,true",
            f"{name}.cutoff": format(case_cutoff, ".17g"),
            f"{name}.edges": ";".join(",".join(map(str, edge)) for edge in edges),
            f"{name}.edge_count": str(len(edges)),
        })
        if name != "water":
            properties[f"{name}.cell"] = flattened(atoms.cell.array)
            properties[f"{name}.coordinates"] = flattened(atoms.positions)

    expected_single = sorted((0, 0, *shift) for shift in
                             [(1, 0, 0), (-1, 0, 0), (0, 1, 0),
                              (0, -1, 0), (0, 0, 1), (0, 0, -1)])
    if all_edges["single_atom"] != expected_single or all_edges["empty"]:
        raise AssertionError("Incorrect single-atom or empty graph")
    if all_edges["cutoff_boundary"] != [(0, 1, 0, 0, 0), (1, 0, 0, 0, 0)]:
        raise AssertionError("Strict cutoff boundary check failed")
    transformed = sorted(
        (i, j, *(np.asarray([sx, sy, sz]) + wraps[i] - wraps[j]))
        for i, j, sx, sy, sz in all_edges["triclinic"])
    if all_edges["unwrapped"] != transformed:
        raise AssertionError("Independent atom unwrapping changed image connectivity")
    properties["unwrapped.lattice_offsets"] = ",".join(map(str, wraps.ravel()))

    water_atoms = cases["water"][0]
    p_energy, p_forces, p_stress, p_virial = evaluate_uma(
        calculator, water_atoms, cutoff, "water", charge, spin)
    if args.verify_virial:
        verify_virial_finite_difference(calculator, water_atoms, p_virial, "periodic water")
    properties.update({
        "water.energy.ev": format(p_energy, ".17g"),
        "water.forces.ev_per_angstrom": flattened(p_forces),
        "water.stress.ev_per_angstrom3": flattened(p_stress),
        "water.virial.ev": flattened(p_virial),
    })

    iso_water = read_tinker_xyz("isolated-water.xyz")
    box_size = 50.0
    max_span = float(np.max(iso_water.positions.max(axis=0) - iso_water.positions.min(axis=0)))
    if max_span + 20.0 > box_size:
        box_size = max_span + 50.0
    iso_water.set_cell(np.diag([box_size, box_size, box_size]))
    iso_water.set_pbc(False)
    iso_energy, iso_forces, iso_stress, iso_virial = evaluate_uma(
        calculator, iso_water, cutoff, "isolated water", charge, spin)
    if args.verify_virial:
        verify_virial_finite_difference(calculator, iso_water, iso_virial, "isolated water")
    properties.update({
        "isolated_water.species": ",".join(map(str, iso_water.numbers)),
        "isolated_water.pbc": "false,false,false",
        "isolated_water.energy.ev": format(iso_energy, ".17g"),
        "isolated_water.forces.ev_per_angstrom": flattened(iso_forces),
        "isolated_water.stress.ev_per_angstrom3": flattened(iso_stress),
        "isolated_water.virial.ev": flattened(iso_virial),
    })

    for package in ("fairchem-core", "torch", "ase", "numpy"):
        try:
            properties[f"version.{package}"] = importlib.metadata.version(package)
        except Exception:
            pass

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        "# Generated by validate_uma_periodic.py with FAIR-Chem; no Java/DJL evaluation.\n"
        "# Reference predictions use reference.checkpoint in native float64.\n"
        + "\n".join(f"{key}={value}" for key, value in properties.items()) + "\n",
        encoding="utf-8")
    print(f"Wrote {args.output}")
    print(f"FAIR-Chem checkpoint SHA-256: {properties['model.checkpoint.sha256']}")
    print(f"Task {args.task_name}: charge {charge}, spin {spin}")
    print(f"Periodic Water Energy (eV): {p_energy:.17g}")
    print(f"Isolated Water Energy (eV): {iso_energy:.17g}")


if __name__ == "__main__":
    main()
