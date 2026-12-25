
Force Field X MLP inference uses local TorchScript artifacts and does not require the Python
runtime used to export them. Model artifacts are distributed separately where licensing requires
it.

For example, after installing an AIMNet2 artifact at a local path:

```bash
ffxc Energy -g examples/water-dimer.xyz -Daimnet2term=true \
  -Daimnet2.torchscript=/path/to/AIMNet2-2025_mixed.pt
```

For hybrid force-field/MLP energies, enable `aimnet2term` in the structure's properties and choose
`mlp-interactions all` or `mlp-interactions asu`. Periodic non-P1 inputs default to `asu`; see the
MLP interaction-mode documentation for its classical-remainder behavior and restrictions.

