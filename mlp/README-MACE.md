# MACE TorchScript exports for Force Field X

`mace_convert.py` exports a MACE checkpoint (`.model`) as a TorchScript file that FFX loads through
the Deep Java Library (DJL). The exported `.pt` files and the `.model` checkpoints are large and
ignored by git (`/mlp/*.pt`, `/mlp/*.model`). The checkpoint licenses also apply to exported files.
See [README.md](README.md) for how FFX uses the models.

| Checkpoint | Cutoff | Elements |
| --- | --- | --- |
| `MACE-OFF23_medium.model`, `MACE-OFF23_large.model` | 5.0 Å | H C N O F P S Cl Br I |
| `MACE-OFF24_medium.model` | 6.0 Å | H C N O F P S Cl Br I |
| `mace_agnesi_medium.model` (MACE-MP) | 6.0 Å | 89 elements |

Each is exported in two precision profiles. FFX always passes float64 data; `mixed` runs the
network in float32, `f64` runs it in float64.

## 1. Create the Conda environment

FFX loads libtorch 2.7.1, so the export must use PyTorch 2.7.1.

```bash
conda create -n mace-djl python=3.11
conda activate mace-djl
python -m pip install torch==2.7.1 mace-torch==0.3.17 e3nn==0.4.4 numpy==2.4.6 ase==3.29.0
```

## 2. Get the checkpoints

Download the `.model` files following the
[MACE foundation-model guidance](https://mace-docs.readthedocs.io/en/latest/guide/foundation_models.html)
and place them in this directory (`mlp/`). Use trusted checkpoints only: `.model` files are Python
pickles. Only the four checkpoints above are accepted (SHA-256 verified); `--allow-unpinned`
accepts another trusted checkpoint.

## 3. Export

From this directory (`mlp/`) with the environment active:

```bash
python mace_convert.py MACE-OFF23_medium.model --precision mixed
python mace_convert.py MACE-OFF24_medium.model --precision f64
```

Or export all four checkpoints in both precisions (eight files) with one command:

```bash
./mace_convert_all.sh             # OVERWRITE=1 replaces existing files; CHECKPOINT_DIR=... finds the .model files elsewhere
```

The output names are `MACE-OFF23_medium_mixed.pt`, `MACE-OFF23_medium_f64.pt` and so on
(`mace_agnesi_medium` becomes `MACE-MP_medium`), written to the current directory unless a second
argument gives a path. An existing file is never replaced without `--force`. Each export is checked
against the native MACE calculator on acetamide (`examples/acetamide.P1.xyz`) before it is written;
`--skip-qualification` disables the check. Only single-head `ScaleShiftMACE` checkpoints are
supported (not MACE-POLAR).

## 4. Use in FFX

```properties
maceterm true
mlp-interactions all
MLP_DEVICE cuda:0
mace-torchscript mlp/MACE-OFF23_medium_mixed.pt
```

The cutoff and supported elements come from the file. `mlp-interactions asu` selects the isolated-ASU
mode, and `MLP_DEVICE cpu` (the default) runs on the CPU. These versions describe the tested CPU environment;
CUDA has not been qualified yet. FFX logs a warning if the file's recorded torch version differs
from the libtorch it loaded.

## Tests

```bash
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -m unittest mace_test_convert.py -v
```

These cover the exporter's wrapper and options, and (when `MACE-OFF23_medium.model` is in this
directory, or `MACE_MODEL_PATH` points to it) real exports compared with the native calculator. The
Java side is tested with
`./mvnw -o -pl modules/potential -DskipTests=false -Dtest='MACE*Test,MLPHybridIntegrationTest,ForceFieldEnergyMLPTest' test`.
