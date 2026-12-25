# UMA TorchScript exports for Force Field X

`uma_convert.py` exports a FAIR-Chem UMA checkpoint as a TorchScript file that FFX loads through
the Deep Java Library (DJL). The exported `.pt` files are large and ignored by git (`/mlp/*.pt`);
create them locally. The checkpoint licenses also apply to the exported files. See
[README.md](README.md) for how FFX uses the models.

| Checkpoint | Task baked in | Charge / spin multiplicity | Cutoff |
| --- | --- | --- | --- |
| `uma-s-1p2p1` | `omc` (molecular crystals) | 0 / 0 | 6.0 Å |
| `uma-s-1p2p1-ft-d4rev` | `omol` (molecules, fine-tuned, D4-revised) | 0 / 1 | 6.0 Å |

Each is exported in two precision profiles. FFX always passes float64 data; `mixed` runs the
network in float32 (about 1.2 GB), `f64` runs it in float64 (about 2.3 GB).

## 1. Create the Conda environment

FFX loads libtorch 2.7.1, so the export must use PyTorch 2.7.1. No FAIR-Chem release pins that
version, so `fairchem-core` is installed without dependency resolution; pip conflict warnings are
expected. Do not upgrade packages afterwards.

```bash
conda create -n uma-djl python=3.11
conda activate uma-djl
python -m pip install torch==2.7.1 numpy==2.4.6 ase==3.29.0 e3nn
python -m pip install --no-deps fairchem-core==2.26.0
python -m pip install hydra-core omegaconf huggingface_hub    # and any other missing fairchem imports
```

The checkpoints are downloaded on first use into `~/.cache/fairchem`; the UMA repository on
Hugging Face is gated, so you may need to accept its license and log in (`huggingface-cli login`).

## 2. Export

From this directory (`mlp/`) with the environment active:

```bash
python uma_convert.py uma-s-1p2p1 --task omc --precision mixed
python uma_convert.py uma-s-1p2p1-ft-d4rev --task omol --precision f64
```

Or export both checkpoints in both precisions (four files) with one command:

```bash
./uma_convert_all.sh              # OVERWRITE=1 ./uma_convert_all.sh replaces existing files
```

The output names are `UMA-S-OMC-1p2p1_mixed.pt`, `UMA-S-OMC-1p2p1_f64.pt`,
`UMA-S-OMOL-1p2p1-ft-d4rev_mixed.pt` and `UMA-S-OMOL-1p2p1-ft-d4rev_f64.pt`. An existing file is
never replaced without `--force`. Each export is checked against the native FAIR-Chem calculator
on acetamide (`examples/acetamide.P1.xyz`) before it is written; `--skip-qualification` disables
the check. Only the two checkpoints above are accepted (SHA-256 verified); `--allow-unpinned`
accepts another trusted checkpoint.

The task, charge and spin are fixed when the model is traced, so each file serves one task and
neutral systems only. Choose the file, not a run-time option, to choose the task.

## 3. Use in FFX

```properties
umaterm true
mlp-interactions all
MLP_DEVICE cuda:0
uma-torchscript mlp/UMA-S-OMC-1p2p1_mixed.pt
```

The cutoff and supported elements come from the file. These versions describe the tested CPU
environment; CUDA has not been qualified yet. FFX logs a warning if the file's recorded torch
version differs from the libtorch it loaded.

## Tests

```bash
VECLIB_MAXIMUM_THREADS=1 python -m unittest uma_test_convert.py -v
```

These cover the exporter's wrapper and options, and (when the checkpoints are cached) real exports
compared with the native calculator. The Java side is tested with
`./mvnw -o -pl modules/potential -DskipTests=false -Dtest='ffx.potential.mlp.UMA*Test' test`.
