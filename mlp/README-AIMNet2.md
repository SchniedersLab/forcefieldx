# AIMNet2 TorchScript exports for Force Field X

`aimnet2_convert.py` exports the `aimnet2` and `aimnet2-2025` registry models as TorchScript files
that FFX loads through the Deep Java Library (DJL). The exported `.pt` files are large and ignored
by git (`/mlp/*.pt`); create them locally. The model weights are license-restricted and are not
included. See [README.md](README.md) for how FFX uses the models.

Exported models support neutral systems only, either isolated or fully periodic P1 cells. Each is
exported in two precision profiles. FFX always passes float64 data:

- `mixed` (default): the AIMNet2 network runs in float32 and its electrostatics and energy
  operations stay in float64.
- `f64`: everything runs in float64. Use it as a numerical reference or for tight minimization; it
  does not make the float32-trained model more accurate, and it runs more slowly.

## 1. Create the Conda environment

FFX loads libtorch 2.7.1, so the export must use PyTorch 2.7.1. The tested environment has Python
3.12, `torch` 2.7.1, `aimnet` 0.2.6, `nvalchemi-toolkit-ops` 0.6.0, `warp-lang` 1.20.1 and NumPy
2.5.5.

```bash
conda create -n aimnet2-djl python=3.12
conda activate aimnet2-djl
python -m pip install torch==2.7.1
python -m pip install aimnet==0.2.6 nvalchemi-toolkit-ops==0.6.0 warp-lang==1.20.1
python -c "import torch; print(torch.__version__)"      # must still print 2.7.1
```

The model weights are found through the AIMNet2 registry cache (`~/.cache/aimnet`).

## 2. Export

From this directory (`mlp/`) with the environment active:

```bash
python aimnet2_convert.py                                  # aimnet2-2025, mixed (default)
python aimnet2_convert.py --model aimnet2 --precision f64
```

Or export both models in both precisions (four files) with one command:

```bash
./aimnet2_convert_all.sh          # OVERWRITE=1 replaces existing files
```

The output names are `AIMNet2-2025_mixed.pt`, `AIMNet2-2025_f64.pt`, `AIMNet2_mixed.pt` and
`AIMNet2_f64.pt`, written to the current directory unless `--output PATH` is given. An existing
file is never replaced without `--force`. Each export is compared with the native AIMNet2
calculator (energies, forces and finite differences) before it is written. The `aimnet2-2025`
check uses the reference file `modules/potential/src/test/resources/aimnet2-reference.json`
(`--references PATH` selects another one whose checkpoint hash matches). `--manifest` writes an
optional sidecar report.

The exported graph takes the coordinates, cell, neighbor lists and a zero `strain` matrix and
returns only the energy (interface version 1). FFX computes the forces and the virial with its own
autograd pass.

## 3. Use in FFX

```properties
aimnet2term true
aimnet2-torchscript mlp/AIMNet2-2025_mixed.pt
mlp-interactions asu
```

Select the device with `-Daimnet2.device=cpu` or `-Daimnet2.device=cuda:0`. CUDA has not been
qualified for newly exported artifacts yet; run the checks in [README.md](README.md) on the target
Linux/NVIDIA machine.

## Tests

```bash
python -m unittest aimnet2_test_convert.py -v
```

These test the exporter's graph handling, precision profiles and output naming. The Java side is
tested with `./mvnw -o -pl modules/potential -DskipTests=false -Dtest='AIMNet2*Test' test`; a
specific artifact can be selected with `-Daimnet2.torchscript=/path/to/AIMNet2-2025_f64.pt`.
