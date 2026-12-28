# Machine-learning potentials

Force Field X supports UMA, MACE, and AIMNet2 TorchScript models. Licensed model artifacts are
not distributed with the source tree; install the required artifact locally and configure its
model-specific `*-torchscript` property or the shared `torchscript` property.

Enable one model at a time in the structure's properties, for example:

```properties
aimnet2term true
aimnet2-torchscript /path/to/AIMNet2-2025_mixed.pt
mlp-interactions asu
```

## Where models are found

An absolute path, or a relative path that exists in the working directory, is used as given. Any other
relative path (usually just a file name) and the default model of each potential are looked for in:

1. the `mlp` directory of the FFX build that is running;
2. the directory given by the `FFX_TORCHSCRIPT_DIR` environment variable, if it is set.

Several builds can therefore share one set of models:

```bash
export FFX_TORCHSCRIPT_DIR=/path/to/models
ffxc Energy structure.xyz -Dumaterm=true -Dtorchscript=UMA-S-OMOL-1p2p1-ft-d4rev_f64.pt
```

The `MLP Force` block in the log shows the full path of the model in use. For Parallel Java jobs on
more than one node, set the variable in a file that is read by non-interactive shells (e.g.
`~/.bashrc`), because processes on other nodes are started with `ssh`.

Two UMA models can be combined, one for a crystal and one for its molecules; see
[README-UMA.md](README-UMA.md).

## Interaction modes

Set `mlp-interactions` to `all` or `asu`:

- `all` evaluates the full supplied system with the MLP. This is the default for aperiodic and P1
  systems.
- `asu` evaluates the entire supplied asymmetric unit as one isolated cluster with the MLP, while
  the classical force field supplies the periodic remainder. This is the default for periodic
  non-P1 crystals. It includes interactions between molecules in a multi-molecule asymmetric unit.

The hybrid energy and Cartesian gradient follow the same replacement:

```text
periodic classical - isolated-ASU classical + isolated-ASU MLP
```

For AMOEBA, the classical remainder includes the difference between separately converged periodic
and isolated-ASU polarization energies. Fixed-charge force fields use the same periodic-minus-
isolated classical subtraction. The isolated-ASU MLP graph has no periodic image edges; the
classical force field retains the parent crystal's periodic interactions.

The modes are case-insensitive. `asu` does not infer a smaller asymmetric unit from a P1-expanded
simulation cell. Alchemical lambda terms are not supported with `asu` mode. Existing shared
coordinates and atom-selection behavior are independent of this setting. Periodic `all` mode
retains the MLP models' P1 restriction. Each model also validates its supported elements, charge,
precision, and device; AIMNet2 currently requires neutral systems.

AIMNet2 has a fixed float64 FFX tensor interface for both `mixed` and `f64` TorchScript exports:
FFX passes float64 coordinates and cell values and receives float64 energy and gradients. The
`mixed` wrapper casts coordinates and cell to float32 at the native AIMNet2 boundary, retaining its
float32 geometry/network calculations and native float64 electrostatics and energy operations.
The `f64` export performs its floating-point evaluation in float64. Gradients are differentiated
through the selected computation; float64 outputs do not increase the trained model's predictive
accuracy. AIMNet2 dtype settings, when present, must be `float64`, and embedded `export_dtype`
metadata is checked independently of those settings.

## AIMNet2 CPU and CUDA selection

AIMNet2 defaults to CPU and accepts either `cuda:N` or `gpu:N` as an explicit CUDA device selector;
both are normalized to DJL's `gpu` device convention. MPS remains unsupported. CUDA routing and the
previous AIMNet2 artifact were manually exercised on NVIDIA hardware; the new `_mixed` artifact
still requires CUDA qualification. An explicit CUDA request does not fall back to CPU.

To compare backends, evaluate the same artifact and geometry with `Energy` (add `-g` to print the
gradient) and select the device with `-Dmlp.device=cpu`, `-Dmlp.device=cuda:0` (`gpu:0` is an alias)
or the `MLP_DEVICE` property. Enable the model with `aimnet2term true` in the structure's properties
(or `-Daimnet2term=true`) and choose the `mlp-interactions` mode. The `test.Gradient` command
compares the analytical gradient with finite differences. For example:

```bash
ffxc Energy -g structure.xyz -Daimnet2term=true -Dmlp.device=cpu
ffxc Energy -g structure.xyz -Daimnet2term=true -Dmlp.device=cuda:0
ffxc test.Gradient structure.xyz -Daimnet2term=true -Dmlp.device=cuda:0
ffxc Minimize -e 0.1 structure-copy.xyz -Daimnet2term=true -Dmlp.device=cuda:0
```

Run these commands from a fresh Linux build using JDK 25 and the actual local TorchScript artifact;
do not reuse macOS `target` outputs or native caches. CUDA requires a CUDA-enabled DJL/libtorch
runtime compatible with the installed NVIDIA driver—a CUDA toolkit alone is insufficient. Use a
copy of an input for minimization. `Energy` evaluates energies and gradients, while `Minimize`
performs optimization. Preserve any model-loading or execution error as evidence of the
requested backend's failure rather than retrying on CPU.

`-Dmlp.device=cuda` (no index) spreads the processes of a Parallel Java job over the GPUs of each
node: a process uses its index among the job's processes on that node, modulo the number of visible
CUDA devices. An explicit index such as `cuda:1` is used by every process. For example, on a node
with four GPUs and 128 cores:

```bash
ffxc Scheduler -p 32 > scheduler.log &
ffxc -Dpj.nn=4 -Dpj.nt=32 ForEachFile --regex '.*\.P1\.xyz' --csv lattice.csv \
  MinimizeCrystals -e 0.05 -c -Dumaterm=true -Dmlp.device=cuda > lattice.log
```

The `MLP Force` block in the log names the device and rank of each process. The results of all
processes are written to `lattice.csv` when the last structure is done. Until then, each process keeps
its results in `lattice.<rank>.partial.csv`; these files remain if the job is stopped early.

FFX turns off the TorchScript graph optimizer, because it compiles kernels during the first few
evaluations and did not make later ones faster (0.62 s per UMA energy and gradient for 108 atoms on an
NVIDIA RTX PRO 5000, with or without its fuser). Use `-Dmlp.graph.optimizer=true` to turn it on.

In `mlp-interactions all` mode on a P1 or aperiodic system the model replaces the classical energy;
in `asu` mode `Energy` combines the MLP with the classical force field as described above.

The removed `ANITERM` setting is rejected with a migration message; use `AIMNET2TERM` and select
the desired interaction mode explicitly when migrating old inputs.