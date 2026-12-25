"""Focused tests for AIMNet2 TorchScript device normalization."""

import importlib.util
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from typing import Dict

import torch
from torch import Tensor, nn


WORKSPACE = Path(__file__).resolve().parent
sys.path.insert(0, str(WORKSPACE))
SPEC = importlib.util.spec_from_file_location("convert_aimnet2", WORKSPACE / "aimnet2_convert.py")
convert_aimnet2 = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(convert_aimnet2)


class NestedDeviceProbe(nn.Module):
    def forward(self, data: Dict[str, Tensor]) -> Tensor:
        coordinates = data["coord"]
        if bool(data["selector"].any()):
            return torch.full_like(
                coordinates, 0.25, dtype=torch.float64, device=torch.device("cpu")
            )
        return torch.full_like(
            coordinates, 0.75, dtype=torch.float64, device=torch.device("cpu")
        )


class MissingCoordinateProbe(nn.Module):
    def forward(self, data: Dict[str, Tensor]) -> Tensor:
        return data["coordinates"].to(device=torch.device("cpu"), dtype=torch.float64)


class NativeFloat32Probe(nn.Module):
    def forward(self, data: Dict[str, Tensor]) -> Tensor:
        assert data["coord"].dtype == torch.float32
        assert data["cell"].dtype == torch.float32
        return data["coord"][:-1].to(dtype=torch.float64).square().sum()


class Float64Probe(nn.Module):
    def forward(self, data: Dict[str, Tensor]) -> Tensor:
        assert data["coord"].dtype == torch.float64
        assert data["cell"].dtype == torch.float64
        return data["coord"][:-1].square().sum()


class Float32CastProbe(nn.Module):
    def forward(self, data: Dict[str, Tensor]) -> Tensor:
        return data["coord"].float().double().square().sum()


def probe_arguments(coordinates, strain=None):
    """Positional arguments for EnergyWithStrain; neighbor tensors are unused by the probes."""
    empty = torch.zeros(1, 1, dtype=torch.int32)
    empty_shifts = torch.zeros(1, 1, 3, dtype=torch.int32)
    values = {
        "numbers": torch.tensor([1, 1, 0], dtype=torch.int32),
        "coord": coordinates,
        "charge": torch.tensor([0.0], dtype=torch.float32),
        "mol_idx": torch.zeros(3, dtype=torch.int64),
        "cell": torch.eye(3, dtype=torch.float64),
        "pbc": torch.tensor([False, False, False]),
    }
    for suffix in ("", "_lr", "_coulomb", "_dftd3"):
        values["nbmat" + suffix] = empty
        values["shifts" + suffix] = empty_shifts
    arguments = [values[key] for key in convert_aimnet2.INPUT_ORDER]
    arguments.append(convert_aimnet2.zero_strain() if strain is None else strain)
    return arguments


def forces_and_virial(model, coordinates):
    coord = coordinates.clone().requires_grad_(True)
    strain = convert_aimnet2.zero_strain().requires_grad_(True)
    energy = model(*probe_arguments(coord, strain))
    grad_coord, grad_strain = torch.autograd.grad([energy], [coord, strain])
    return energy.detach(), -grad_coord[:-1], grad_strain


class DeviceNormalizationTest(unittest.TestCase):
    def test_nested_device_constants_and_dtype(self):
        model = convert_aimnet2.script(NestedDeviceProbe())
        graph = model.graph
        nested_device_uses = [
            input_value
            for top_level in graph.nodes()
            for block in top_level.blocks()
            for nested_node in convert_aimnet2._graph_nodes(block)
            for input_value in nested_node.inputs()
            if input_value.node().kind() == "prim::Constant"
            and input_value.type().kind() == "DeviceObjType"
        ]
        self.assertGreater(len(nested_device_uses), 0)
        with self.assertRaisesRegex(RuntimeError, "fixed device constants"):
            convert_aimnet2.audit_portable_graph(model)

        replacements = convert_aimnet2.normalize_traced_device_constants(model)
        self.assertGreater(replacements, 0)
        convert_aimnet2.audit_portable_graph(model)

        coordinates = torch.tensor([[1.0, -2.0, 3.5]], dtype=torch.float32)
        for selected, expected_value in ((True, 0.25), (False, 0.75)):
            output = model(
                {
                    "coord": coordinates,
                    "selector": torch.tensor([selected], dtype=torch.bool),
                }
            )
            self.assertEqual(torch.float64, output.dtype)
            self.assertEqual(coordinates.device, output.device)
            torch.testing.assert_close(
                output,
                torch.full_like(coordinates, expected_value, dtype=torch.float64),
                rtol=0.0,
                atol=0.0,
            )

    def test_requires_coordinate_tensor_in_input_dictionary(self):
        model = convert_aimnet2.script(MissingCoordinateProbe())
        with self.assertRaisesRegex(RuntimeError, r'data\["coord"\]'):
            convert_aimnet2.normalize_traced_device_constants(model)

    def test_float64_interface_preserves_native_float32_boundary_and_gradient(self):
        model = convert_aimnet2.script(
            convert_aimnet2.EnergyWithStrain(NativeFloat32Probe())
        )
        coordinates = torch.tensor(
            [[0.1234567890123, -0.75, 1.25], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], dtype=torch.float64
        )
        energy, forces, _ = forces_and_virial(model, coordinates)

        rounded_coordinates = coordinates.to(dtype=torch.float32).to(dtype=torch.float64)
        expected_energy = rounded_coordinates[:-1].square().sum()
        expected_forces = -2.0 * rounded_coordinates[:-1]
        self.assertEqual(torch.float64, energy.dtype)
        self.assertEqual(torch.float64, forces.dtype)
        torch.testing.assert_close(energy, expected_energy, rtol=0.0, atol=0.0)
        torch.testing.assert_close(forces, expected_forces, rtol=0.0, atol=0.0)

    def test_float64_profile_retains_double_geometry_and_gradient(self):
        model = convert_aimnet2.script(
            convert_aimnet2.EnergyWithStrain(Float64Probe(), "f64")
        )
        coordinates = torch.tensor(
            [[0.1234567890123, -0.75, 1.25], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], dtype=torch.float64
        )
        energy, forces, _ = forces_and_virial(model, coordinates)
        self.assertEqual(torch.float64, energy.dtype)
        self.assertEqual(torch.float64, forces.dtype)
        torch.testing.assert_close(energy, coordinates[0].square().sum(), rtol=0.0, atol=0.0)
        torch.testing.assert_close(forces, -2.0 * coordinates[:-1], rtol=0.0, atol=0.0)

    def test_export_is_energy_only_and_strain_gradient_is_the_virial(self):
        model = convert_aimnet2.script(
            convert_aimnet2.EnergyWithStrain(Float64Probe(), "f64")
        )
        coordinates = torch.tensor(
            [[0.5, -0.75, 1.25], [0.25, 0.4, -0.3], [0.0, 0.0, 0.0]], dtype=torch.float64
        )
        # The module returns only the scalar energy and takes the strain as its last argument.
        energy = model(*probe_arguments(coordinates))
        self.assertEqual((), tuple(energy.shape))
        self.assertEqual(convert_aimnet2.FORWARD_ARGUMENTS[-1], "strain")
        # E = sum |x (1+eps)|^2  =>  dE/dstrain = sym(2 x^T x) for the real atoms.
        _, _, virial = forces_and_virial(model, coordinates)
        real = coordinates[:-1]
        expected = 2.0 * real.T @ real
        torch.testing.assert_close(virial, 0.5 * (expected + expected.T), rtol=1e-12, atol=1e-12)
        # A deformed evaluation equals the energy of explicitly deformed coordinates.
        strain = torch.tensor([[0.01, 0.002, 0.0], [0.002, -0.02, 0.003], [0.0, 0.003, 0.005]],
                              dtype=torch.float64)
        deformed = coordinates + coordinates @ strain
        torch.testing.assert_close(model(*probe_arguments(coordinates, strain)),
                                   deformed[:-1].square().sum(), rtol=1e-12, atol=1e-12)

    def test_f64_calculator_promotion_preserves_nonfloating_dtypes(self):
        module = nn.Linear(1, 1)
        module._required_keys_dtype = [torch.float32, torch.int64, torch.float32]
        module._optional_keys_dtype = [torch.float32, torch.int32, torch.bool]
        module.register_buffer("float_buffer", torch.ones(1, dtype=torch.float32))
        calculator = SimpleNamespace(
            model=module,
            keys_in={"coord": torch.float32, "numbers": torch.int64},
            keys_in_optional={"cell": torch.float32, "pbc": torch.bool},
            external_coulomb=nn.Linear(1, 1),
            external_dftd3=nn.Linear(1, 1),
        )
        convert_aimnet2.configure_calculator_precision(calculator, "f64")
        self.assertEqual([torch.float64, torch.int64, torch.float64],
                         calculator.model._required_keys_dtype)
        self.assertEqual([torch.float64, torch.int32, torch.bool],
                         calculator.model._optional_keys_dtype)
        self.assertEqual(torch.float64, calculator.keys_in["coord"])
        self.assertEqual(torch.int64, calculator.keys_in["numbers"])
        self.assertEqual(torch.float64, calculator.keys_in_optional["cell"])
        self.assertEqual(torch.bool, calculator.keys_in_optional["pbc"])
        self.assertTrue(all(parameter.dtype == torch.float64
                            for parameter in calculator.model.parameters()))
        self.assertTrue(all(parameter.dtype == torch.float64
                            for parameter in calculator.external_coulomb.parameters()))

    def test_full_f64_graph_audit_rejects_float32_cast(self):
        model = convert_aimnet2.script(
            convert_aimnet2.EnergyWithStrain(Float32CastProbe(), "f64")
        )
        with self.assertRaisesRegex(RuntimeError, "float32 casts"):
            convert_aimnet2.audit_full_f64_graph(model)

    def test_profile_names_and_tolerances(self):
        output_dir = Path("exports")
        self.assertEqual(output_dir / "AIMNet2-2025_mixed.pt",
                         convert_aimnet2.default_output_path("aimnet2-2025", "mixed", output_dir))
        self.assertEqual(output_dir / "AIMNet2_f64.pt",
                         convert_aimnet2.default_output_path("aimnet2", "f64", output_dir))
        self.assertEqual((1.0e-4, 1.0e-4), convert_aimnet2.precision_tolerances("mixed"))
        self.assertEqual((3.0e-5, 1.0e-5), convert_aimnet2.precision_tolerances("f64"))


if __name__ == "__main__":
    unittest.main()