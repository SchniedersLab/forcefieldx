#!/usr/bin/env python3
"""Generate a native-model Python/ASE reference for the periodic ROY crystal.

Usage: python validate_mace_roy.py --native-model MACE-OFF23_large.model \
    --torchscript-model MACE-OFF23_large_f64.pt  (or a mixed export) --output mace_roy_reference.properties
Python predictions use the original MACE model; the exported TorchScript is used
only to record the artifact tested by FFX. Only load trusted models.
"""

import argparse
import hashlib
import importlib.metadata
import platform
from pathlib import Path

import numpy as np
import torch
from mace.calculators import MACECalculator

import validate_mace_periodic as periodic


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-model", type=Path, required=True)
    parser.add_argument("--torchscript-model", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    xyz = periodic.RESOURCE_DIRECTORY / "Y.P1.mace.xyz"
    config = periodic.RESOURCE_DIRECTORY / "Y.P1.mace.properties"
    inputs = (xyz, config, args.native_model, args.torchscript_model)
    if any(not path.is_file() for path in inputs):
        parser.error("Both model files and the ROY XYZ/property fixtures must exist")
    if args.native_model.resolve() == args.torchscript_model.resolve():
        parser.error("Native MACE and TorchScript models must be separate files")
    if args.output.resolve() in {path.resolve() for path in inputs}:
        parser.error("Output cannot overwrite an input model or fixture")
    settings = {}
    for line in config.read_text(encoding="utf-8").splitlines():
        fields = line.replace("=", " ", 1).split()
        if len(fields) >= 2 and not fields[0].startswith("#"):
            settings[fields[0].lower()] = fields[1]
    if (settings.get("maceterm", "").lower() != "true"
            or float(settings.get("mace-cutoff", "nan")) != 5.0
            or settings.get("torchscript") != args.torchscript_model.name):
        parser.error("ROY property file must select this TorchScript model and a 5 A cutoff")

    torch.manual_seed(0)
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    torch.set_default_dtype(torch.float64)
    calculator = MACECalculator(model_paths=str(args.native_model), device="cpu",
                                default_dtype="float64", compute_stress=False)
    if len(calculator.models) != 1:
        raise ValueError("ROY reference requires exactly one native MACE model")
    model = calculator.models[0]
    if not isinstance(model, torch.nn.Module) or isinstance(model, torch.jit.ScriptModule):
        raise TypeError("The reference input must load as a native, non-TorchScript MACE module")
    if next(model.parameters()).dtype != torch.float64:
        raise TypeError("Native MACE model must be loaded in float64")
    cutoff = float(model.r_max)
    if cutoff != 5.0:
        raise ValueError(f"ROY FFX fixture requires a 5 A cutoff, model has {cutoff}")
    export_provenance = periodic.model_reference_properties(args.torchscript_model, args.native_model)
    if float(export_provenance["model.cutoff_angstrom"]) != cutoff:
        raise ValueError("Native and TorchScript MACE cutoffs must agree")
    atoms = periodic.read_tinker_xyz(xyz)
    if len(atoms) != 108 or not atoms.pbc.all():
        raise ValueError("ROY must have 108 atoms and a periodic cell")
    if not set(atoms.numbers).issubset(set(model.atomic_numbers.tolist())):
        raise ValueError("ROY contains species unsupported by the model")
    edges = periodic.ase_edges(atoms, cutoff)
    atoms.calc = calculator
    energy = float(atoms.get_potential_energy())
    if not np.isfinite(energy):
        raise ValueError("MACE returned a non-finite energy")
    conversion = 627.5094738898777 / 27.211386245988
    reported = -2952114.7700137566
    properties = {
        **export_provenance,
        "reference.native.filename": args.native_model.name,
        "reference.native.sha256": sha256(args.native_model),
        "model.cutoff": format(cutoff, ".17g"),
        "roy.xyz.sha256": sha256(xyz),
        "roy.properties.sha256": sha256(config),
        "roy.atom_count": str(len(atoms)),
        "roy.edge_count": str(len(edges)),
        "roy.edges": ";".join(",".join(map(str, edge)) for edge in edges),
        "roy.energy.ev": format(energy, ".17g"),
        "roy.energy.kcal_per_mol": format(energy * conversion, ".17g"),
        "roy.energy.tolerance.kcal_per_mol": "0.001",
        "comparison.reported_ffx_energy.kcal_per_mol": format(reported, ".17g"),
        "comparison.reference_minus_reported_ffx.kcal_per_mol": format(
            energy * conversion - reported, ".17g"),
        "reference.implementation": "Native Python MACECalculator with ASE graph; model provenance recorded above",
        "reference.model.class": f"{type(model).__module__}.{type(model).__qualname__}",
        "reference.precision": "float64",
        "reference.device": "cpu",
        "reference.torch_num_threads": "1",
        "reference.python.version": platform.python_version(),
    }
    for package in ("torch", "mace-torch", "ase", "numpy", "e3nn"):
        properties[f"version.{package}"] = importlib.metadata.version(package)
    args.output.write_text(
        "# Native Python MACE/ASE reference; archive digest is historical provenance only.\n"
        + "\n".join(f"{key}={value}" for key, value in properties.items()) + "\n",
        encoding="utf-8",
    )
    print(f"Native MACE ROY energy: {energy:.12f} eV, {energy * conversion:.12f} kcal/mol")
    print(f"Difference from reported FFX: {energy * conversion - reported:.9g} kcal/mol")
    print(f"Edges: {len(edges)}; wrote {args.output}")


if __name__ == "__main__":
    main()