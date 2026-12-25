#!/usr/bin/env python3
"""Generate independent native-calculator AIMNet2 energy/force references."""

import argparse
import hashlib
import importlib.metadata
import json
import math
import platform
import sys
import warnings
from datetime import datetime, timezone
from pathlib import Path

import torch
from aimnet.calculators import AIMNet2Calculator
from aimnet.calculators.model_registry import (
    get_model_path,
    get_registry_model_family,
    try_resolve_registry_model_name,
)


MODEL_NAME = "aimnet2-2025"
ENSEMBLE_MEMBER = 0
CHECKPOINT_SHA256 = "043ed5418a104e31f79462f8e5ebeca64a2d24422174f5d29f894d32271981b5"
ELEMENTS = {"H": 1, "C": 6, "N": 7, "O": 8, "S": 16}
PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_ROY_XYZ = PROJECT_ROOT / "modules/potential/src/test/resources/Y.P1.xyz"
DEFAULT_OUTPUT = PROJECT_ROOT / "modules/potential/src/test/resources/aimnet2-reference.json"
WATER = {
    "coord": [[0.000, 0.000, 0.119], [0.000, 0.763, -0.477], [0.000, -0.763, -0.477]],
    "numbers": [8, 1, 1],
    "charge": 0.0,
}


def sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def canonical_hash(value) -> str:
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sha256_bytes(encoded.encode("utf-8"))


def package_version(name: str):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def xyz_records(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 3:
        raise ValueError(f"XYZ file is incomplete: {path}")
    atom_count = int(lines[0].split()[0])
    cell_parameters = [float(value) for value in lines[1].split()[:6]]
    if len(cell_parameters) != 6:
        raise ValueError(f"Expected six unit-cell parameters in {path}")

    records = []
    for line in lines[2:2 + atom_count]:
        fields = line.split()
        if len(fields) < 6:
            raise ValueError(f"Invalid XYZ atom record: {line}")
        atom_index = int(fields[0])
        if atom_index != len(records) + 1:
            raise ValueError("ROY XYZ atom indices must be consecutive and in file order")
        if fields[1] not in ELEMENTS:
            raise ValueError(f"Unsupported element in ROY XYZ fixture: {fields[1]}")
        records.append(
            {
                "index": atom_index,
                "symbol": fields[1],
                "coord": [float(value) for value in fields[2:5]],
                "neighbors": [int(value) for value in fields[6:]],
            }
        )
    if len(records) != atom_count:
        raise ValueError(f"Expected {atom_count} atom records in {path}, found {len(records)}")
    return records, cell_parameters


def first_molecule_indices(records):
    adjacency = [[] for _ in records]
    for record in records:
        atom_index = record["index"] - 1
        for neighbor in record["neighbors"]:
            if neighbor < 1 or neighbor > len(records):
                raise ValueError(f"Invalid bond index {neighbor} on atom {record['index']}")
            adjacency[atom_index].append(neighbor - 1)
            adjacency[neighbor - 1].append(atom_index)

    visited = {0}
    pending = [0]
    while pending:
        atom_index = pending.pop()
        for neighbor in adjacency[atom_index]:
            if neighbor not in visited:
                visited.add(neighbor)
                pending.append(neighbor)
    indices = sorted(visited)
    if len(indices) != 27:
        raise ValueError(f"Expected one 27-atom ROY molecule, found {len(indices)} atoms")
    return indices


def row_cell(cell_parameters):
    a, b, c, alpha, beta, gamma = cell_parameters
    alpha, beta, gamma = (math.radians(value) for value in (alpha, beta, gamma))
    sin_gamma = math.sin(gamma)
    if abs(sin_gamma) < 1.0e-12:
        raise ValueError("Invalid unit cell: gamma angle has zero sine")
    c_x = c * math.cos(beta)
    c_y = c * (math.cos(alpha) - math.cos(beta) * math.cos(gamma)) / sin_gamma
    c_z_squared = c * c - c_x * c_x - c_y * c_y
    if min(a, b, c, c_z_squared) <= 0.0:
        raise ValueError("Invalid or non-positive unit-cell dimensions")
    return [
        [a, 0.0, 0.0],
        [b * math.cos(gamma), b * sin_gamma, 0.0],
        [c_x, c_y, math.sqrt(c_z_squared)],
    ]


def calculator_input(records, indices=None):
    selected = records if indices is None else [records[index] for index in indices]
    return {
        "coord": [record["coord"] for record in selected],
        "numbers": [ELEMENTS[record["symbol"]] for record in selected],
        "charge": 0.0,
    }


def evaluate(calculator, data):
    calculator.set_lrcoulomb_method("simple")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = calculator(data, forces=True)
    energy = float(result["energy"].detach().cpu().reshape(-1)[0])
    forces = result["forces"].detach().cpu().reshape(-1, 3).tolist()
    return energy, forces, [str(item.message) for item in caught]


def make_case(calculator, name, data, fixture, boundary_conditions):
    energy, forces, call_warnings = evaluate(calculator, data)
    return {
        "name": name,
        "boundary_conditions": boundary_conditions,
        "charge_e": float(data["charge"]),
        "atom_count": len(data["numbers"]),
        "atomic_numbers": data["numbers"],
        "coordinates_angstrom": data["coord"],
        "cell_angstrom_row_vectors": data.get("cell"),
        "pbc": data.get("pbc", [False, False, False]),
        "geometry_sha256": canonical_hash(data),
        "fixture": fixture,
        "energy_ev": energy,
        "forces_ev_per_angstrom": forces,
        "calculator_warnings": call_warnings,
        "native_graphs": native_graph_fingerprints(calculator, data),
    }


def native_graph_fingerprints(calculator, data):
    """Record native-search edges in the original input frame, never export packing."""
    import numpy as np

    calculator.set_lrcoulomb_method("simple")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prepared = calculator.prepare_input(data)
    count = len(data["numbers"])
    wrapped = prepared["coord"].detach().cpu().numpy()[:count]
    original = np.asarray(data["coord"], dtype=np.float64)
    cell = np.asarray(data.get("cell", np.eye(3)), dtype=np.float64)
    translations = np.zeros((count, 3), dtype=np.int64)
    if any(data.get("pbc", [])):
        translations = np.rint((wrapped - original) @ np.linalg.inv(cell)).astype(np.int64)
        if not np.allclose(wrapped, original + translations @ cell, atol=2e-5, rtol=0):
            raise ValueError("Native coordinate wrapping did not preserve whole-cell translations")
    graphs = {}
    for suffix in ("", "_lr", "_dftd3", "_coulomb"):
        matrix = prepared[f"nbmat{suffix}"].detach().cpu().numpy()
        raw_shifts = prepared.get(f"shifts{suffix}")
        shifts = None if raw_shifts is None else raw_shifts.detach().cpu().numpy()
        edges = []
        for center in range(count):
            for slot, neighbor in enumerate(matrix[center]):
                neighbor = int(neighbor)
                if neighbor >= count:
                    continue
                image = np.zeros(3, dtype=np.int64) if shifts is None else shifts[center, slot].astype(np.int64)
                image = image + translations[neighbor] - translations[center]
                edges.append((center, neighbor, *(int(value) for value in image)))
        edges.sort()
        if len(set(edges)) != len(edges):
            raise ValueError("Native neighbor search returned duplicate directed image edges")
        serialized = "".join(",".join(str(value) for value in edge) + "\n" for edge in edges)
        graphs["nbmat" + suffix] = {
            "edge_count": len(edges),
            "sha256": sha256_bytes(serialized.encode("ascii")),
            "encoding": "numeric-lexicographic sorted center,neighbor,sx,sy,sz ASCII rows with LF; original coordinate frame",
        }
    return graphs


def long_range_settings(calculator):
    metadata = dict(calculator.metadata or {})
    coulomb = calculator.external_coulomb
    dispersion = calculator.external_dftd3
    return {
        "short_range_model": {
            "cutoff_angstrom": float(calculator.cutoff),
            "coulomb_mode": metadata.get("coulomb_mode"),
            "coulomb_sr_rc_angstrom": metadata.get("coulomb_sr_rc"),
            "coulomb_sr_envelope": metadata.get("coulomb_sr_envelope"),
        },
        "isolated_coulomb": {
            "module": type(coulomb).__name__ if coulomb is not None else None,
            "method": getattr(coulomb, "method", None),
            "cutoff_angstrom": None,
            "cutoff_semantics": "untruncated",
            "subtract_embedded_short_range": getattr(coulomb, "subtract_sr", None),
            "envelope": getattr(coulomb, "envelope", None),
        },
        "periodic_coulomb": {
            "module": type(coulomb).__name__ if coulomb is not None else None,
            "method": "dsf (automatic fallback when PBC is supplied with simple mode)",
            "cutoff_angstrom": float(getattr(coulomb, "dsf_rc", 15.0)),
            "dsf_alpha_per_angstrom": float(getattr(coulomb, "dsf_alpha", 0.2)),
            "subtract_embedded_short_range": getattr(coulomb, "subtract_sr", None),
            "envelope": getattr(coulomb, "envelope", None),
        },
        "dispersion": {
            "module": type(dispersion).__name__ if dispersion is not None else None,
            "method": "DFT-D3",
            "parameters": metadata.get("d3_params"),
            "smoothing_on_angstrom": getattr(dispersion, "smoothing_on", None),
            "smoothing_off_angstrom": getattr(dispersion, "smoothing_off", None),
        },
    }


def generate(roy_xyz: Path, output: Path, threads: int):
    if not roy_xyz.is_file():
        raise FileNotFoundError(f"ROY P1 fixture not found: {roy_xyz}")

    model_path = Path(get_model_path(MODEL_NAME))
    if not model_path.is_file():
        raise FileNotFoundError(f"Resolved AIMNet2 checkpoint not found locally: {model_path}")
    if sha256_file(model_path) != CHECKPOINT_SHA256:
        raise ValueError("Resolved checkpoint differs from the pinned AIMNet2-2025 member 0")

    torch.set_num_threads(threads)
    calculator = AIMNet2Calculator(MODEL_NAME, device="cpu", ensemble_member=ENSEMBLE_MEMBER)
    metadata = dict(calculator.metadata or {})
    supported_species = set(metadata.get("implemented_species", []))

    records, cell_parameters = xyz_records(roy_xyz)
    molecule_indices = first_molecule_indices(records)
    isolated_roy = calculator_input(records, molecule_indices)
    periodic_roy = calculator_input(records)
    periodic_roy["cell"] = row_cell(cell_parameters)
    periodic_roy["pbc"] = [True, True, True]

    for case_name, data in (("water", WATER), ("roy_isolated", isolated_roy), ("roy_p1", periodic_roy)):
        unsupported = sorted(set(data["numbers"]) - supported_species)
        if unsupported:
            raise ValueError(f"{case_name} contains unsupported atomic numbers: {unsupported}")
        if data["charge"] != 0.0:
            raise ValueError(f"Expected a neutral reference system for {case_name}")

    raw_xyz_hash = sha256_file(roy_xyz)
    isolated_fixture = {
        "file": roy_xyz.name,
        "sha256": raw_xyz_hash,
        "selected_atom_indices_1based": [index + 1 for index in molecule_indices],
        "selection": "connected component containing atom 1, preserved in XYZ file order",
    }
    periodic_fixture = {
        "file": roy_xyz.name,
        "sha256": raw_xyz_hash,
        "selection": "entire P1 cell in XYZ file order",
        "cell_parameters_angstrom_degrees": cell_parameters,
    }
    water_fixture = {
        "source": "water_aimnet2.py geometry",
        "sha256": canonical_hash(WATER),
    }

    cases = [
        make_case(calculator, "water", WATER, water_fixture, "isolated"),
        make_case(calculator, "roy_isolated", isolated_roy, isolated_fixture, "isolated"),
        make_case(
            calculator,
            "roy_p1",
            periodic_roy,
            periodic_fixture,
            "fully periodic P1 (3D)",
        ),
    ]
    for original, name, fixture, boundary in (
            (isolated_roy, "roy_isolated_displaced", isolated_fixture, "isolated"),
            (periodic_roy, "roy_p1_displaced", periodic_fixture, "fully periodic P1 (3D)")):
        displaced = {**original, "coord": [list(row) for row in original["coord"]]}
        displaced["coord"][0] = [value + delta for value, delta in
                                 zip(displaced["coord"][0], [0.013, -0.009, 0.005])]
        cases.append(make_case(calculator, name, displaced, fixture, boundary))
    small_cell = {**WATER, "cell": [[4.1, 0.0, 0.0], [0.9, 4.2, 0.0], [0.6, 0.7, 4.3]],
                  "pbc": [True, True, True]}
    cases.append(make_case(calculator, "water_small_triclinic", small_cell,
                           water_fixture, "fully periodic P1 (3D), nonorthogonal multiple-image cell"))
    if not any("Switching to DSF Coulomb" in warning for warning in cases[-1]["calculator_warnings"]):
        raise RuntimeError("Expected the native calculator to report its automatic PBC-to-DSF fallback")

    artifact_sha256 = sha256_file(model_path)
    reference = {
        "format_version": 1,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "reference_source": "AIMNet2Calculator native neighbor search; no FFX graph or exported model used",
        "provenance": {
            "calculator": "aimnet.calculators.AIMNet2Calculator",
            "model_identifier": MODEL_NAME,
            "resolved_registry_name": try_resolve_registry_model_name(MODEL_NAME),
            "resolved_model_family": get_registry_model_family(MODEL_NAME),
            "checkpoint_filename": model_path.name,
            "checkpoint_sha256": artifact_sha256,
            "ensemble_member_zero_based": ENSEMBLE_MEMBER,
            "model_metadata": metadata,
            "supported_atomic_numbers": sorted(supported_species),
            "precision": {
                "coordinates_and_energy_tensors": "torch.float32",
                "atomic_numbers": "torch.int32",
                "device": "cpu",
                "torch_threads": threads,
            },
            "packages": {
                name: package_version(name)
                for name in ("aimnet", "torch", "nvalchemi-toolkit-ops", "warp-lang")
            },
            "python": sys.version.split()[0],
            "platform": platform.platform(),
        },
        "units": {"coordinates": "angstrom", "energy": "eV", "forces": "eV/angstrom", "charge": "elementary charge"},
        "long_range_settings": long_range_settings(calculator),
        "cases": cases,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(reference, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote independent AIMNet2 references to {output}")
    for case in cases:
        print(f"{case['name']}: {case['atom_count']} atoms, {case['energy_ev']:.12f} eV")
    print(f"Checkpoint SHA-256: {artifact_sha256}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--roy-xyz", type=Path, default=DEFAULT_ROY_XYZ)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    generate(args.roy_xyz, args.output, args.threads)


if __name__ == "__main__":
    main()