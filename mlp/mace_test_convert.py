"""Qualification of the energy-only MACE export (mixed and f64 profiles, float64 interface)."""

import contextlib
import importlib.util
import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from typing import Dict, Optional
from unittest.mock import patch

import numpy as np
import torch
from ase import Atoms
from torch import Tensor


WORKSPACE = Path(__file__).resolve().parent
MODEL_PATH = Path(os.environ.get("MACE_MODEL_PATH", WORKSPACE / "MACE-OFF23_medium.model"))
XYZ_PATH = Path(
    os.environ.get(
        "FFX_ACETAMIDE_P1_XYZ",
        WORKSPACE.parent / "examples/acetamide.P1.xyz",
    )
)
EXPORT_SCRIPT = WORKSPACE / "mace_convert.py"


def load_exporter(path=EXPORT_SCRIPT):
    specification = importlib.util.spec_from_file_location("ffx_mace_export", path)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


exporter = load_exporter()


class PinnedDeviceModule(torch.nn.Module):
    def forward(self, coordinates: torch.Tensor, flag: bool = True):
        if flag:
            return coordinates.to(device="cpu")
        return coordinates


class ProbeMACE(torch.nn.Module):
    """Stand-in for a MACE model: E = sum(|positions|^2) + sum(|shifts|^2) + element weights."""

    def forward(self, data: Dict[str, Tensor], training: bool = False,
                compute_force: bool = True) -> Dict[str, Optional[Tensor]]:
        weights = torch.arange(data["node_attrs"].size(1), dtype=data["node_attrs"].dtype)
        energy = (data["positions"].square().sum() + data["shifts"].square().sum()
                  + (data["node_attrs"] * weights).sum()).reshape(1)
        return {"energy": energy, "forces": None}


def probe_graph():
    return {"positions": torch.tensor([[0.5, -0.75, 1.25], [0.25, 0.4, -0.3]], dtype=torch.float64),
            "atomic_numbers": torch.tensor([8, 1], dtype=torch.int64),
            "edge_index": torch.tensor([[0, 1], [1, 0]], dtype=torch.int64),
            "shifts": torch.tensor([[1.0, 0.0, 0.5], [-1.0, 0.0, -0.5]], dtype=torch.float64)}


class EnergyWithStrainProbeTest(unittest.TestCase):
    """The positional energy-only wrapper, without a checkpoint."""

    def setUp(self):
        self.module = torch.jit.script(exporter.EnergyWithStrain(ProbeMACE(), [1, 6, 7, 8]).eval())

    def test_returns_only_the_scalar_energy_with_species_mapped_in_the_graph(self):
        graph = probe_graph()
        energy = exporter.energy_only(self.module, graph)
        self.assertEqual((), tuple(energy.shape))
        self.assertEqual(torch.float64, energy.dtype)
        # Species indices follow the model's atomic-number order: O is index 3, H is index 0.
        expected = graph["positions"].square().sum() + graph["shifts"].square().sum() + 3.0
        torch.testing.assert_close(energy, expected, rtol=1e-14, atol=1e-14)
        self.assertEqual(("positions", "atomic_numbers", "edge_index", "shifts", "strain"),
                         exporter.FORWARD_ARGUMENTS)

    def test_strain_gradient_is_the_virial_and_acts_on_positions_and_shifts(self):
        graph = probe_graph()
        _, forces, virial = exporter.energy_forces_virial(self.module, graph)
        torch.testing.assert_close(forces, -2.0 * graph["positions"], rtol=1e-14, atol=1e-14)
        positions, shifts = graph["positions"], graph["shifts"]
        expected = 2.0 * (positions.T @ positions + shifts.T @ shifts)
        torch.testing.assert_close(virial, 0.5 * (expected + expected.T), rtol=1e-12, atol=1e-12)
        strain = torch.tensor([[0.01, 0.002, 0.0], [0.002, -0.02, 0.003], [0.0, 0.003, 0.005]],
                              dtype=torch.float64)
        deformed = (positions + positions @ strain).square().sum() \
            + (shifts + shifts @ strain).square().sum() + 3.0
        torch.testing.assert_close(exporter.energy_only(self.module, graph, strain=strain), deformed,
                                   rtol=1e-12, atol=1e-12)

    def test_unsupported_elements_and_bad_inputs_are_rejected(self):
        graph = probe_graph()
        graph["atomic_numbers"] = torch.tensor([8, 26], dtype=torch.int64)  # Fe is not in the table
        with self.assertRaisesRegex(Exception, "Unsupported element"):
            exporter.energy_only(self.module, graph)
        graph = probe_graph()
        graph["positions"] = graph["positions"].float()
        with self.assertRaisesRegex(Exception, "float64 positions"):
            exporter.energy_only(self.module, graph)


class ProfileSelectionTest(unittest.TestCase):
    def test_graph_audit_rejects_fixed_device_in_nested_block(self):
        with self.assertRaisesRegex(ValueError, "Fixed device placement"):
            exporter.audit_graph(torch.jit.script(PinnedDeviceModule()))

    def test_import_has_no_cli_or_loading_side_effects(self):
        with patch("argparse.ArgumentParser.parse_args", side_effect=AssertionError("CLI on import")), \
                patch("torch.load", side_effect=AssertionError("Checkpoint load on import")):
            load_exporter()

    def test_filename_hints_use_checkpoint_basename_only(self):
        nested_hint = exporter.infer_model_metadata("/tmp/OFF23/MACE-MP/checkpoint.model")
        self.assertEqual("unknown", nested_hint["model_version"])
        checkpoint_hint = exporter.infer_model_metadata("/tmp/unrelated/MACE-OFF23_medium.model")
        self.assertEqual("OFF23", checkpoint_hint["model_version"])

    def test_precision_profiles_and_removed_aliases(self):
        self.assertEqual("mixed", exporter.resolve_precision())
        self.assertEqual("f64", exporter.resolve_precision("f64"))
        self.assertEqual("mixed", exporter.resolve_precision("mixed"))
        for removed in ("f32", "mixed_f64"):
            with self.assertRaisesRegex(ValueError, "Unknown precision"):
                exporter.resolve_precision(removed)
        self.assertEqual(Path("MACE-OFF23_medium_mixed.pt"),
                         exporter.default_output_path("MACE-OFF23_medium.model", "mixed"))
        self.assertEqual(Path("MACE-MP_medium_f64.pt"),
                         exporter.default_output_path("mace_agnesi_medium.model", "f64"))
        self.assertTrue(all(dtype == torch.float64 for dtype in exporter.PROFILES.values()))

    def test_checkpoints_are_pinned(self):
        with tempfile.TemporaryDirectory(dir=WORKSPACE) as directory:
            unknown = Path(directory) / "unknown.model"
            unknown.write_bytes(b"not a model")
            with self.assertRaisesRegex(ValueError, "not pinned"):
                exporter.check_pinned_checkpoint(unknown)
            self.assertEqual(exporter.sha256sum(unknown),
                             exporter.check_pinned_checkpoint(unknown, allow_unpinned=True))
            tampered = Path(directory) / "MACE-OFF23_medium.model"
            tampered.write_bytes(b"tampered")
            with self.assertRaisesRegex(ValueError, "differs from its pinned"):
                exporter.check_pinned_checkpoint(tampered, allow_unpinned=True)
        for name in ("MACE-OFF23_medium.model", "MACE-OFF23_large.model", "MACE-OFF24_medium.model",
                     "mace_agnesi_medium.model"):
            self.assertEqual(64, len(exporter.CHECKPOINT_SHA256[name]))

    def test_safe_output_preflight(self):
        with tempfile.TemporaryDirectory(dir=WORKSPACE) as directory:
            source = Path(directory) / "source.model"
            output = Path(directory) / "output.pt"
            source.write_bytes(b"not a model")
            output.write_bytes(b"keep")
            with self.assertRaises(FileExistsError):
                exporter.export_model(source, output)
            with self.assertRaisesRegex(ValueError, "source checkpoint"):
                exporter.export_model(source, source, overwrite=True)
            self.assertEqual(b"keep", output.read_bytes())

    def test_unsupported_architecture(self):
        with self.assertRaisesRegex(TypeError, "ScaleShiftMACE"):
            exporter.prepare_model(torch.nn.Linear(2, 1), "mixed")

    def test_cli_profiles_and_removed_options(self):
        for options, profile in (([], "mixed"), (["--precision", "f64"], "f64"),
                                 (["--precision", "mixed"], "mixed")):
            with patch.object(exporter, "export_model", return_value=(None, Path("result.pt"), {})) as export, \
                    patch.object(exporter, "sha256sum", return_value="hash"), \
                    contextlib.redirect_stdout(io.StringIO()):
                exporter.main(["source.model", "result.pt", *options])
            export.assert_called_once_with("source.model", "result.pt", profile, overwrite=False,
                                           manifest=False, qualification_xyz=None,
                                           skip_qualification=False, allow_unpinned=False)
        for option in (("--dtype", "float32"), ("--precision", "mixed"), ("--precision", "f32")):
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                exporter.main(["source.model", *option])

    def test_cli_expected_errors_are_actionable(self):
        with tempfile.TemporaryDirectory(dir=WORKSPACE) as directory:
            directory = Path(directory)
            missing_checkpoint = directory / "missing.model"
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit):
                exporter.main([str(missing_checkpoint)])
            self.assertIn("Checkpoint does not exist or is not a file", stderr.getvalue())
            self.assertNotIn("Traceback", stderr.getvalue())

            checkpoint = directory / "checkpoint.model"
            checkpoint.write_bytes(b"not a model")
            missing_output = directory / "missing" / "model.pt"
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit):
                exporter.main([str(checkpoint), str(missing_output)])
            self.assertIn("Output directory does not exist", stderr.getvalue())
            self.assertNotIn("Traceback", stderr.getvalue())

            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit):
                exporter.main([str(checkpoint), str(directory / "model.pt")])
            self.assertIn("not pinned", stderr.getvalue())
            self.assertNotIn("Traceback", stderr.getvalue())

            stderr = io.StringIO()
            unsupported_model = torch.nn.Linear(2, 1)
            unsupported_model.atomic_numbers = torch.tensor([1])
            unsupported_model.r_max = 5.0
            unsupported_model.heads = ["Default"]
            with patch.object(exporter.torch, "load", return_value=unsupported_model), \
                    contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit):
                exporter.main([str(checkpoint), str(directory / "model.pt"), "--precision", "mixed",
                               "--allow-unpinned", "--skip-qualification"])
            self.assertIn("Mixed export supports ScaleShiftMACE checkpoints only", stderr.getvalue())
            self.assertNotIn("Traceback", stderr.getvalue())


class EnergyOnlyMACEExportTest(unittest.TestCase):
    """Real-checkpoint exports (OFF23 medium). Each export already qualifies itself against the
    native float64 calculator; these tests add the contract, metadata and edge-case checks."""

    @classmethod
    def setUpClass(cls):
        if not MODEL_PATH.is_file():
            raise unittest.SkipTest(f"MACE checkpoint not available: {MODEL_PATH}")
        if not XYZ_PATH.is_file():
            raise unittest.SkipTest(f"FFX acetamide P1 fixture not available: {XYZ_PATH}")
        cls.checkpoint_hash = exporter.sha256sum(MODEL_PATH)
        cls.temporary_directory = tempfile.TemporaryDirectory(prefix="mace-profiles-", dir=WORKSPACE)
        cls.addClassCleanup(cls.temporary_directory.cleanup)
        cls.exports = {}
        for profile in exporter.PROFILES:
            path = Path(cls.temporary_directory.name) / (
                f"MACE-OFF23_medium_{exporter.PROFILE_SUFFIXES[profile]}.pt")
            with contextlib.redirect_stdout(io.StringIO()):
                _, _, metadata = exporter.export_model(
                    MODEL_PATH, path, profile, manifest=profile == "mixed", qualification_xyz=XYZ_PATH)
            module, embedded = exporter.load_artifact(path)
            assert metadata == embedded
            cls.exports[profile] = (module, metadata, path)
        cls.calculator = exporter.native_calculator(MODEL_PATH)

    @classmethod
    def tearDownClass(cls):
        if hasattr(cls, "checkpoint_hash"):
            assert cls.checkpoint_hash == exporter.sha256sum(MODEL_PATH), "Source checkpoint was changed"

    def test_metadata_contract(self):
        for profile, (module, metadata, path) in self.exports.items():
            with self.subTest(profile=profile):
                self.assertEqual(exporter.INTERFACE_VERSION, metadata["interface_version"])
                self.assertEqual(profile, metadata["precision_profile"])
                self.assertEqual("float64", metadata["export_dtype"])
                self.assertEqual(list(exporter.FORWARD_ARGUMENTS),
                                 metadata["input_contract"]["forward_arguments"])
                self.assertEqual(self.checkpoint_hash, metadata["source_model_sha256"])
                self.assertEqual(5.0, metadata["cutoff_angstrom"])
                self.assertEqual([1, 6, 7, 8, 9, 15, 16, 17, 35, 53], metadata["atomic_numbers"])
                self.assertEqual(torch.__version__, metadata["package_versions"]["torch"])
                for package in ("python", "mace-torch", "e3nn", "numpy", "ase"):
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

    def test_mixed_keeps_original_references_and_scale_shift(self):
        source = torch.load(str(MODEL_PATH), map_location="cpu", weights_only=False)
        original_references = source.atomic_energies_fn.atomic_energies.detach().clone()
        original_scale = source.scale_shift.scale.detach().clone()
        original_shift = source.scale_shift.shift.detach().clone()
        prepared = exporter.prepare_model(source, "mixed")
        torch.testing.assert_close(prepared.reference_energies.flatten(),
                                   original_references.flatten().double(), atol=0.0, rtol=0.0)
        # Not rounded through float32: identical to the checkpoint values.
        self.assertEqual(torch.float64, prepared.model.scale_shift.scale.dtype)
        torch.testing.assert_close(prepared.model.scale_shift.scale, original_scale.double(),
                                   atol=0.0, rtol=0.0)
        torch.testing.assert_close(prepared.model.scale_shift.shift, original_shift.double(),
                                   atol=0.0, rtol=0.0)
        for attribute in ("joint_embedding", "embedding_readout"):
            candidate = torch.load(str(MODEL_PATH), map_location="cpu", weights_only=False)
            setattr(candidate, attribute, torch.nn.Identity())
            with self.assertRaisesRegex(TypeError, "embedding"):
                exporter.prepare_model(candidate, "mixed")
        candidate = torch.load(str(MODEL_PATH), map_location="cpu", weights_only=False)
        candidate.heads = ["head1", "head2"]
        with self.assertRaisesRegex(ValueError, "one model head"):
            exporter.prepare_model(candidate, "mixed")
        candidate.heads = ["Default"]
        candidate.readouts = torch.nn.ModuleList([torch.nn.Identity()])
        with self.assertRaisesRegex(TypeError, "scalar MACE readouts"):
            exporter.prepare_model(candidate, "mixed")

    def test_autograd_forces_match_the_original_in_graph_forces(self):
        # The pre-energy-only export computed forces in the model; the caller's autograd must agree.
        atoms = exporter.read_ffx_xyz(XYZ_PATH, atom_limit=9)
        for profile, (module, _, _) in self.exports.items():
            with self.subTest(profile=profile):
                graph = exporter.system_graph(self.calculator, atoms)
                energy, forces, _ = exporter.energy_forces_virial(module, graph)
                eager = exporter.prepare_model(
                    torch.load(str(MODEL_PATH), map_location="cpu", weights_only=False), profile)
                batch = self.calculator._atoms_to_batch(atoms)
                data = {key: batch[key].to(torch.float64) if batch[key].is_floating_point() else batch[key]
                        for key in ("positions", "node_attrs", "edge_index", "shifts", "unit_shifts",
                                    "cell", "batch", "ptr")}
                expected = eager(data, False, True)
                self.assertAlmostEqual(float(expected["energy"][0]), float(energy),
                                       delta=1e-8 if profile == "mixed" else 1e-11)
                torch.testing.assert_close(forces, expected["forces"], rtol=0.0,
                                           atol=1e-6 if profile == "mixed" else 1e-12)

    def test_isolated_empty_edges(self):
        # Two widely separated atoms exercise an empty graph without relying on
        # architecture support for a single-atom squeeze edge case.
        atoms = Atoms("HH", positions=[[0., 0., 0.], [50., 0., 0.]])
        for profile, (module, _, _) in self.exports.items():
            with self.subTest(profile=profile):
                graph = exporter.system_graph(self.calculator, atoms)
                self.assertEqual(0, graph["edge_index"].shape[1])
                energy, forces, virial = exporter.energy_forces_virial(module, graph)
                self.assertTrue(np.isfinite(float(energy)))
                np.testing.assert_allclose(forces.numpy(), np.zeros((2, 3)), rtol=0.0, atol=1e-12)
                np.testing.assert_allclose(virial.numpy(), np.zeros((3, 3)), rtol=0.0, atol=1e-12)
                self.assertAlmostEqual(float(energy), float(exporter.energy_only(module, graph)), delta=1e-9)

    def test_mixed_and_f64_agree_per_atom(self):
        for label, atoms in (("isolated", exporter.read_ffx_xyz(XYZ_PATH, 9)),
                             ("periodic", exporter.read_ffx_xyz(XYZ_PATH))):
            graph = exporter.system_graph(self.calculator, atoms)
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
                    exporter.main([str(MODEL_PATH), "--qualification-xyz", str(XYZ_PATH)])
                output = Path(f"{MODEL_PATH.stem}_mixed.pt")
                self.assertTrue(output.is_file())
                _, metadata = exporter.load_artifact(output)
                self.assertEqual("mixed", metadata["precision_profile"])
                self.assertFalse(Path(str(output) + ".manifest.json").exists())
                digest = exporter.sha256sum(output)
                with self.assertRaises(FileExistsError):
                    exporter.export_model(MODEL_PATH, skip_qualification=True)
                self.assertEqual(digest, exporter.sha256sum(output))
        finally:
            os.chdir(original_directory)


if __name__ == "__main__":
    unittest.main()
