"""Qualification of the energy-only UMA export (mixed and f64 profiles, float64 interface).

Run in the ``uma-djl`` environment (torch 2.7.1):
    python -m unittest uma_test_convert.py -v
Tests that need the FAIR-Chem checkpoints skip when they are not in the FAIR-Chem cache.
"""

import contextlib
import importlib.util
import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import torch
from ase import Atoms
from torch import nn


WORKSPACE = Path(__file__).resolve().parent
XYZ_PATH = Path(
    os.environ.get(
        "FFX_ACETAMIDE_P1_XYZ",
        WORKSPACE.parent / "examples/acetamide.P1.xyz",
    )
)
EXPORT_SCRIPT = WORKSPACE / "uma_convert.py"
MODEL_NAME = os.environ.get("UMA_MODEL_NAME", "uma-s-1p2p1")
TASK_NAME = os.environ.get("UMA_TASK_NAME", "omc")


def load_exporter(path=EXPORT_SCRIPT):
    specification = importlib.util.spec_from_file_location("ffx_uma_export", path)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


exporter = load_exporter()


class ProbeNetwork(nn.Module):
    """Stand-in for the traced UMA network: E_raw = sum|x|^2 + sum|offsets @ cell|^2 + 0.5 * #edges.

    Also checks the dtype it receives, and exposes the edge count it was given.
    """

    def __init__(self, expected_dtype: torch.dtype):
        super().__init__()
        self.expected_dtype = expected_dtype

    def forward(self, pos, atomic_numbers, cell, edge_index, cell_offsets):
        if pos.dtype != self.expected_dtype or cell.dtype != self.expected_dtype:
            raise ValueError("network received an unexpected dtype")
        shifts = torch.matmul(cell_offsets, cell)
        raw = pos.square().sum() + shifts.square().sum() + 0.5 * edge_index.size(1)
        return raw.to(torch.float64).reshape(1)


REFERENCES = torch.arange(100, dtype=torch.float64) * 0.25  # index = Z, as FAIR-Chem
RMSD = torch.tensor(1.5, dtype=torch.float64)
MEAN = torch.tensor(0.125, dtype=torch.float64)


def probe_module(network_float32=False, references=True):
    network = ProbeNetwork(torch.float32 if network_float32 else torch.float64)
    wrapper = exporter.EnergyWithStrain(
        network, network_float32, RMSD, MEAN, REFERENCES if references else None,
        cutoff=6.0, max_atomic_number=99).eval()
    return torch.jit.script(wrapper)


def probe_graph():
    return {"positions": torch.tensor([[0.5, -0.75, 1.25], [0.25, 0.4, -0.3]], dtype=torch.float64),
            "atomic_numbers": torch.tensor([8, 1], dtype=torch.int64),
            "cell": torch.tensor([[10.0, 0.0, 0.0], [1.0, 9.0, 0.0], [0.5, 0.25, 8.0]], dtype=torch.float64),
            "edge_index": torch.tensor([[1, 0], [0, 1]], dtype=torch.int64),
            "cell_offsets": torch.tensor([[1.0, 0.0, 0.0], [-1.0, 0.0, 1.0]], dtype=torch.float64)}


class EnergyWithStrainProbeTest(unittest.TestCase):
    """The positional energy-only wrapper, without a checkpoint."""

    def expected_energy(self, graph, positions=None, cell=None):
        positions = graph["positions"] if positions is None else positions
        cell = graph["cell"] if cell is None else cell
        shifts = graph["cell_offsets"] @ cell
        raw = positions.square().sum() + shifts.square().sum() + 0.5 * graph["edge_index"].size(1)
        return (raw * RMSD + MEAN) + REFERENCES[graph["atomic_numbers"]].sum()

    def test_scalar_energy_with_float64_denormalization_and_element_references(self):
        graph = probe_graph()
        for float32 in (False, True):
            module = probe_module(network_float32=float32)
            energy = exporter.energy_only(module, graph)
            self.assertEqual((), tuple(energy.shape))
            self.assertEqual(torch.float64, energy.dtype)
            # Positions and cell are rounded to float32 before the network in the mixed case.
            expected = self.expected_energy(graph)
            torch.testing.assert_close(energy, expected, rtol=1e-6 if float32 else 1e-14,
                                       atol=1e-5 if float32 else 1e-12)
        without = exporter.energy_only(probe_module(references=False), graph)
        torch.testing.assert_close(
            without, self.expected_energy(graph) - REFERENCES[graph["atomic_numbers"]].sum(),
            rtol=1e-14, atol=1e-12)
        self.assertEqual(("positions", "atomic_numbers", "cell", "edge_index", "cell_offsets", "strain"),
                         exporter.FORWARD_ARGUMENTS)

    def test_strain_gradient_is_the_virial_and_acts_on_positions_and_cell(self):
        graph = probe_graph()
        module = probe_module()
        _, forces, virial = exporter.energy_forces_virial(module, graph)
        torch.testing.assert_close(forces, -2.0 * 1.5 * graph["positions"], rtol=1e-14, atol=1e-14)
        strain = torch.tensor([[0.01, 0.002, 0.0], [0.002, -0.02, 0.003], [0.0, 0.003, 0.005]],
                              dtype=torch.float64)
        symmetric = 0.5 * (strain + strain.T)
        deformed_positions = graph["positions"] + graph["positions"] @ symmetric
        deformed_cell = graph["cell"] + graph["cell"] @ symmetric
        torch.testing.assert_close(
            exporter.energy_only(module, graph, strain=strain),
            self.expected_energy(graph, deformed_positions, deformed_cell), rtol=1e-12, atol=1e-12)
        # The analytic virial matches central differences of the strained energy.
        step = 1e-6
        for row, column in ((0, 0), (1, 2), (2, 2)):
            values = []
            for sign in (1, -1):
                delta = exporter.zero_strain()
                delta[row, column] = sign * step
                values.append(float(exporter.energy_only(module, graph, strain=delta)))
            self.assertAlmostEqual((values[0] - values[1]) / (2 * step), float(virial[row, column]), delta=1e-6)

    def test_zero_cell_means_non_periodic_with_a_fixed_box(self):
        graph = probe_graph()
        graph["cell_offsets"] = torch.zeros((2, 3), dtype=torch.float64)
        graph["cell"] = torch.zeros((3, 3), dtype=torch.float64)
        module = probe_module()
        energy = exporter.energy_only(module, graph)
        expected = self.expected_energy(graph, cell=torch.eye(3, dtype=torch.float64) * exporter.ISOLATED_BOX)
        torch.testing.assert_close(energy, expected, rtol=1e-14, atol=1e-12)

    def test_empty_edge_list_gets_one_fake_edge_beyond_the_cutoff(self):
        graph = probe_graph()
        graph["edge_index"] = torch.zeros((2, 0), dtype=torch.int64)
        graph["cell_offsets"] = torch.zeros((0, 3), dtype=torch.float64)
        graph["cell"] = torch.zeros((3, 3), dtype=torch.float64)
        energy = float(exporter.energy_only(probe_module(), graph))
        # One edge of length cutoff + 1 along the first box vector (the box is 50 Angstrom).
        shift = (6.0 + 1.0) ** 2
        raw = float(graph["positions"].square().sum()) + shift + 0.5
        expected = raw * 1.5 + 0.125 + float(REFERENCES[graph["atomic_numbers"]].sum())
        self.assertAlmostEqual(expected, energy, places=9)

    def test_unsupported_elements_and_bad_inputs_are_rejected(self):
        module = probe_module()
        for bad_number in (0, 100, -3):
            graph = probe_graph()
            graph["atomic_numbers"] = torch.tensor([8, bad_number], dtype=torch.int64)
            with self.assertRaisesRegex(Exception, "Unsupported element"):
                exporter.energy_only(module, graph)
        graph = probe_graph()
        graph["positions"] = graph["positions"].float()
        with self.assertRaisesRegex(Exception, "float64"):
            exporter.energy_only(module, graph)
        graph = probe_graph()
        graph["edge_index"] = torch.tensor([[1, 5], [0, 1]], dtype=torch.int64)
        with self.assertRaisesRegex(Exception, "outside the system"):
            exporter.energy_only(module, graph)
        graph = probe_graph()
        graph["cell_offsets"] = graph["cell_offsets"][:1]
        with self.assertRaisesRegex(Exception, "cell_offsets"):
            exporter.energy_only(module, graph)


class ProfileSelectionTest(unittest.TestCase):
    def test_import_has_no_cli_or_loading_side_effects(self):
        with patch("argparse.ArgumentParser.parse_args", side_effect=AssertionError("CLI on import")), \
                patch("torch.load", side_effect=AssertionError("Checkpoint load on import")), \
                patch("torch.jit.load", side_effect=AssertionError("Model load on import")):
            load_exporter()

    def test_precision_profiles_tasks_spin_and_naming(self):
        self.assertEqual("mixed", exporter.resolve_precision())
        self.assertEqual("f64", exporter.resolve_precision("f64"))
        for removed in ("f32", "mixed_f64", "float32"):
            with self.assertRaisesRegex(ValueError, "Unknown precision"):
                exporter.resolve_precision(removed)
        self.assertEqual(torch.float32, exporter.PROFILES["mixed"])
        self.assertEqual(torch.float64, exporter.PROFILES["f64"])
        self.assertEqual("omc", exporter.default_task("uma-s-1p2p1", None))
        self.assertEqual("omol", exporter.default_task("uma-s-1p2p1-ft-d4rev", None))
        self.assertEqual("omat", exporter.default_task("uma-s-1p2p1", "omat"))
        with self.assertRaisesRegex(ValueError, "--task"):
            exporter.default_task("uma-m-1p1", None)
        # omc is trained with spin 0; only omol uses the neutral singlet, spin multiplicity 1.
        self.assertEqual(0, exporter.fixed_spin("omc"))
        self.assertEqual(1, exporter.fixed_spin("omol"))
        self.assertEqual(0, exporter.FIXED_CHARGE)
        self.assertEqual(Path("UMA-S-OMC-1p2p1_mixed.pt"),
                         exporter.default_output_path("uma-s-1p2p1", "omc", "mixed"))
        self.assertEqual(Path("UMA-S-OMOL-1p2p1-ft-d4rev_f64.pt"),
                         exporter.default_output_path("uma-s-1p2p1-ft-d4rev", "omol", "f64"))
        with self.assertRaisesRegex(ValueError, "Unknown precision"):
            exporter.default_output_path("uma-s-1p2p1", "omc", "f32")

    def test_checkpoints_are_pinned(self):
        with tempfile.TemporaryDirectory(dir=WORKSPACE) as directory:
            unknown = Path(directory) / "unknown.pt"
            unknown.write_bytes(b"not a model")
            with self.assertRaisesRegex(ValueError, "not pinned"):
                exporter.check_pinned_checkpoint("uma-x", unknown)
            self.assertEqual(exporter.sha256sum(unknown),
                             exporter.check_pinned_checkpoint("uma-x", unknown, allow_unpinned=True))
            with self.assertRaisesRegex(ValueError, "differs from its pinned"):
                exporter.check_pinned_checkpoint("uma-s-1p2p1", unknown)
        for name in ("uma-s-1p2p1", "uma-s-1p2p1-ft-d4rev"):
            self.assertEqual(64, len(exporter.CHECKPOINT_SHA256[name]))

    def test_existing_output_is_refused_before_anything_is_loaded(self):
        with tempfile.TemporaryDirectory(dir=WORKSPACE) as directory:
            output = Path(directory) / "output.pt"
            output.write_bytes(b"keep")
            with patch.object(exporter, "resolve_checkpoint_file", side_effect=AssertionError("loaded")):
                with self.assertRaises(FileExistsError):
                    exporter.export_model("uma-s-1p2p1", output)
            self.assertEqual(b"keep", output.read_bytes())
            with self.assertRaises(FileNotFoundError):
                exporter.export_model("uma-s-1p2p1", Path(directory) / "missing" / "model.pt")

    def test_cli_profiles_and_removed_options(self):
        for options, profile in (([], "mixed"), (["--precision", "f64"], "f64")):
            with patch.object(exporter, "export_model", return_value=(None, Path("result.pt"), {})) as export, \
                    patch.object(exporter, "sha256sum", return_value="hash"), \
                    contextlib.redirect_stdout(io.StringIO()):
                exporter.main(["uma-s-1p2p1", "result.pt", *options])
            export.assert_called_once_with(
                "uma-s-1p2p1", "result.pt", profile, task_name=None, overwrite=False, manifest=False,
                qualification_xyz=None, skip_qualification=False, allow_unpinned=False)
        for option in (("--dtype", "float32"), ("--precision", "f32"), ("--device", "mps")):
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                exporter.main(["uma-s-1p2p1", *option])

    def test_cli_expected_errors_are_actionable(self):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit):
            exporter.main(["uma-s-1p2p1", str(WORKSPACE / "missing" / "model.pt")])
        self.assertIn("Output directory does not exist", stderr.getvalue())
        self.assertNotIn("Traceback", stderr.getvalue())


def available(model_name):
    try:
        return Path(exporter.resolve_checkpoint_file(model_name).path).is_file()
    except Exception:
        return False


class EnergyOnlyUMAExportTest(unittest.TestCase):
    """Real-checkpoint exports. Each export already qualifies itself against the native float64
    calculator; these tests add the contract, metadata and edge-case checks."""

    @classmethod
    def setUpClass(cls):
        if not available(MODEL_NAME):
            raise unittest.SkipTest(f"UMA checkpoint not available: {MODEL_NAME}")
        if not XYZ_PATH.is_file():
            raise unittest.SkipTest(f"FFX acetamide P1 fixture not available: {XYZ_PATH}")
        cls.checkpoint_hash = exporter.sha256sum(exporter.resolve_checkpoint_file(MODEL_NAME).path)
        cls.temporary_directory = tempfile.TemporaryDirectory(prefix="uma-profiles-", dir=WORKSPACE)
        cls.addClassCleanup(cls.temporary_directory.cleanup)
        cls.exports = {}
        for profile in exporter.PROFILES:
            path = Path(cls.temporary_directory.name) / (
                f"UMA-test_{exporter.PROFILE_SUFFIXES[profile]}.pt")
            with contextlib.redirect_stdout(io.StringIO()):
                _, _, metadata = exporter.export_model(
                    MODEL_NAME, path, profile, task_name=TASK_NAME, manifest=profile == "mixed",
                    qualification_xyz=XYZ_PATH)
            module, embedded = exporter.load_artifact(path)
            assert metadata == embedded
            cls.exports[profile] = (module, metadata, path)
        cls.calculator = exporter.native_calculator(MODEL_NAME, TASK_NAME)

    def test_metadata_contract(self):
        for profile, (module, metadata, path) in self.exports.items():
            with self.subTest(profile=profile):
                self.assertEqual(exporter.INTERFACE_VERSION, metadata["interface_version"])
                self.assertEqual(profile, metadata["precision_profile"])
                self.assertEqual("float64", metadata["export_dtype"])
                self.assertEqual("float32" if profile == "mixed" else "float64", metadata["network_dtype"])
                self.assertEqual(list(exporter.FORWARD_ARGUMENTS),
                                 metadata["input_contract"]["forward_arguments"])
                self.assertEqual(self.checkpoint_hash, metadata["source_model_sha256"])
                self.assertEqual(TASK_NAME, metadata["task_name"])
                self.assertEqual("fixed_at_export", metadata["task_selection_mode"])
                self.assertEqual(0, metadata["fixed_charge"])
                self.assertEqual(exporter.fixed_spin(TASK_NAME), metadata["fixed_spin"])
                self.assertEqual(6.0, metadata["cutoff_angstrom"])
                self.assertEqual(300, metadata["max_neighbors"])
                self.assertEqual(list(range(1, 100)), metadata["atomic_numbers"])
                self.assertEqual(torch.__version__, metadata["package_versions"]["torch"])
                for package in ("python", "fairchem-core", "e3nn", "numpy", "ase"):
                    self.assertIn(package, metadata["package_versions"])
                # Reproducible bytes: no timestamp or absolute paths in the embedded metadata.
                self.assertNotIn("export_timestamp_utc", metadata)
                self.assertNotIn("artifact_sha256", metadata)
                self.assertNotIn("/", json.dumps(metadata["reproduction"]["options"]))
                sidecar = Path(str(path) + ".manifest.json")
                self.assertEqual(profile == "mixed", sidecar.exists())
                if sidecar.exists():
                    report = json.loads(sidecar.read_text())
                    self.assertEqual(exporter.sha256sum(path), report["artifact_sha256"])
                    self.assertEqual(metadata, report["metadata"])
                    self.assertIn("export_timestamp_utc", report)
                    self.assertEqual({"isolated", "periodic"},
                                     set(report["validation"]["qualification"]["systems"]))

    def test_mixed_network_is_float32_with_float64_energy_path(self):
        module, _, _ = self.exports["mixed"]
        state = module.state_dict()
        references = [name for name in state if name.endswith(("normalizer_rmsd", "normalizer_mean",
                                                               "element_references"))]
        self.assertEqual(3, len(references))
        for name, tensor in state.items():
            if tensor.is_floating_point():
                expected = torch.float64 if name in references else torch.float32
                self.assertEqual(expected, tensor.dtype, name)
        for name in references:
            self.assertEqual(torch.float64, state[name].dtype)
        reference = self.exports["f64"][0].state_dict()
        for name in references:  # identical float64 postprocessing constants in both profiles
            torch.testing.assert_close(state[name], reference[name], rtol=0.0, atol=0.0)

    def test_two_atoms_without_edges_match_native(self):
        # No edges within the cutoff: FAIR-Chem's own fake-edge handling must be reproduced.
        atoms = Atoms("HH", positions=[[0.0, 0.0, 0.0], [50.0, 0.0, 0.0]])
        system = atoms.copy()
        system.info["charge"] = exporter.FIXED_CHARGE
        system.info["spin"] = exporter.fixed_spin(TASK_NAME)
        native_energy, native_forces = exporter.native_evaluation(self.calculator, system)
        for profile, (module, _, _) in self.exports.items():
            with self.subTest(profile=profile):
                graph = exporter.system_graph(atoms, 6.0)
                self.assertEqual(0, graph["edge_index"].shape[1])
                energy, forces, virial = exporter.energy_forces_virial(module, graph)
                budget = exporter.QUALIFICATION[profile]
                # The fake-edge path of the float32 network is a little noisier than periodic systems.
                energy_tolerance = 5e-6 if profile == "mixed" else budget["energy_per_atom"] * 2
                self.assertAlmostEqual(native_energy, float(energy), delta=energy_tolerance)
                np.testing.assert_allclose(forces.numpy(), native_forces, rtol=0.0, atol=budget["force"])
                np.testing.assert_allclose(virial.numpy(), np.zeros((3, 3)), rtol=0.0, atol=1e-9)

    def test_translation_and_non_periodic_cell_conventions(self):
        atoms = exporter.read_ffx_xyz(XYZ_PATH, atom_limit=9)
        module = self.exports["f64"][0]
        graph = exporter.system_graph(atoms, 6.0)
        baseline = float(exporter.energy_only(module, graph))
        shifted = dict(graph)
        shifted["positions"] = graph["positions"] + torch.tensor([3.0, -7.5, 11.0], dtype=torch.float64)
        self.assertAlmostEqual(baseline, float(exporter.energy_only(module, shifted)), delta=1e-9)
        # An explicit cell with zero offsets must give the same energy as the zero-cell convention.
        boxed = dict(graph)
        boxed["cell"] = torch.eye(3, dtype=torch.float64) * 40.0
        self.assertAlmostEqual(baseline, float(exporter.energy_only(module, boxed)), delta=1e-9)

    def test_mixed_and_f64_agree_per_atom(self):
        for label, atoms in (("isolated", exporter.read_ffx_xyz(XYZ_PATH, 9)),
                             ("periodic", exporter.read_ffx_xyz(XYZ_PATH))):
            graph = exporter.system_graph(atoms, 6.0)
            mixed = float(exporter.energy_only(self.exports["mixed"][0], graph))
            f64 = float(exporter.energy_only(self.exports["f64"][0], graph))
            self.assertLessEqual(abs(mixed - f64),
                                 exporter.QUALIFICATION["mixed"]["energy_per_atom"] * len(atoms), label)

    def test_default_naming_and_safe_rerun(self):
        original_directory = Path.cwd()
        try:
            with tempfile.TemporaryDirectory(dir=WORKSPACE) as directory:
                os.chdir(directory)
                with contextlib.redirect_stdout(io.StringIO()):
                    exporter.main([MODEL_NAME, "--task", TASK_NAME, "--skip-qualification"])
                output = exporter.default_output_path(MODEL_NAME, TASK_NAME, "mixed")
                self.assertTrue(output.is_file())
                _, metadata = exporter.load_artifact(output)
                self.assertEqual("mixed", metadata["precision_profile"])
                self.assertFalse(Path(str(output) + ".manifest.json").exists())
                digest = exporter.sha256sum(output)
                with self.assertRaises(FileExistsError):
                    exporter.export_model(MODEL_NAME, task_name=TASK_NAME, skip_qualification=True)
                self.assertEqual(digest, exporter.sha256sum(output))
        finally:
            os.chdir(original_directory)


if __name__ == "__main__":
    unittest.main()
