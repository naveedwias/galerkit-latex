# Cross channel with a square obstacle and two switched inlets

Geometry and data of the hand sketch `tnse_example.pdf` (DAEDALUS RTG 2433), written out:

| file | content |
|---|---|
| `cross_channel_setup.tex` / `.pdf` | domain, TikZ diagram (to scale), boundary conditions, time factors g1, g2, boundary numbering, open choices (viscosity, initial value, arm length) |

ParMooN example: `include/Examples/TNSE_2D/TNSE_cross_channel.h` (Example_TimeNSE2D 39), input file
`data/input_files/tnse2d_adaptive_spg_cross_channel.dat`, mesh `data/mesh/cross_channel/`.

Mesh, boundary description (.PRM) and the boundary data as Python functions:
ParMooN-2026 `scripts/make_cross_channel_mesh.py` (same numbering of the boundary components).

```bash
python3 ../ParMooN-2026/scripts/make_cross_channel_mesh.py --out data/mesh/cross_channel --plot cross_channel.png
pdflatex cross_channel_setup.tex
```

## Run and figures

`runs/std/`: the run of `tnse2d_adaptive_spg` with the repository input file (cross_channel_ramp 0.25,
T = 2; 765 accepted steps, 22 min on one core): step table, `run.log` summary, `ti.dat`, `meta.txt`
(provenance), and the vtk files of the figures (solutions at t = 0.25, 0.5, 1, 1.5, 2 and the meshes
nearest to these times). `scripts/cross_channel_figures.py` draws `fig/` from it (`make figures`).

`runs/long/`: the same with the time scales stretched (cross_channel_ramp 1, switch on [10, 13],
T = 20, output every 0.5, trab2_dt_max 0.05; 1608 accepted steps, 35 min): table, `run.log`
summary, `ti.dat`, `meta.txt`, `outlet_fluxes.txt` (fluxes through both outlets from all 41
solution files, cached by the script) and the vtk files of the snapshots t = 5, 10, 11.5, 13, 20.
Figures in `fig/long/`, including `cc_mirror.pdf` (state after the switch against the mirror image
of the state before it, outlet fluxes over t).
