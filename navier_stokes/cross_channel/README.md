# Cross channel with a square obstacle and two switched inlets

Geometry and data of the hand sketch `tnse_example.pdf` (DAEDALUS RTG 2433), written out:

| file | content |
|---|---|
| `cross_channel_setup.tex` / `.pdf` | domain, TikZ diagram (to scale), boundary conditions, time factors g1, g2, boundary numbering, open choices (viscosity, initial value, arm length) |

ParMooN example: `include/Examples/TNSE_2D/TNSE_cross_channel.h` (Example_TimeNSE2D 39), input file
`data/input_files/tnse2d_adaptive_spg_cross_channel.dat`, mesh `data/mesh/cross_channel/`.

Mesh, boundary description (.PRM) and the boundary data as Python functions:
ParMooN-2026 `scripts/navier_stokes/time_dependent/make_cross_channel_mesh.py` (same numbering of the boundary components).

```bash
python3 ../ParMooN-2026/scripts/navier_stokes/time_dependent/make_cross_channel_mesh.py --out data/mesh/cross_channel --plot cross_channel.png
pdflatex cross_channel_setup.tex
```

## Run and figures

Workflow: the runs are made with ParMooN-2026 (`scripts/navier_stokes/time_dependent/condor/cross_channel.sub`, 4 jobs: std,
long, a8, a8_long; submit from the build folder). `scripts/navier_stokes/time_dependent/condor/collect_cross_channel.sh` there
copies into `runs/<name>/` what the figures need (and computes `outlet_fluxes.txt` from all
solution files with `scripts/cross_channel_figures.py --fluxes_only`); then `make figures` here.
Running scripts live in ParMooN, plotting scripts here.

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

`runs/a8/`: as `runs/long` on the mesh with arms of length 8 (ParMooN
`data/mesh/cross_channel_a8`, 4424 initial cells), T = 30; 2032 accepted steps, 87 min. Snapshots
t = 5, 10, 11.5, 13, 20, 30; figures in `fig/a8/` (flow and mesh zoomed to [-4, 4]^2;
`cc_flow_full.png` shows the whole domain at t = 10 and 30). Results: no backflow at either outlet
at any output time (min u.n >= 0.156 for t >= 1 away from the wall corners); the mirror check is closer than for
a = 3 but not exact (c_D(30) = 0.042 vs 0.075, c_L(30) = -1.018 vs -0.989), consistent with the
state at t = 10 not yet being steady (c_D still rises by about 0.02 per unit time on [8.5, 10]).

Note on `outlet_fluxes.txt`: the fluxes use the trapezoidal rule on the vertex values only. On a
uniform outlet with n edges the rule gives (1 - 1/n^2) times the flux of a parabolic profile; with
5 edges of length 0.4 at the unrefined outlets of `a8` this is 0.96, which accounts for the
outflow/inflow ratio 0.954..0.988. The ratio is therefore not a mass-conservation measure.

`runs/a8_long/` (when collected): as `a8` with the switch on [25, 28] and T = 50, so that the state
before the switch is steady and the mirror check is meaningful; figures in `fig/a8_long/`
(snapshots t = 10, 25, 26.5, 28, 35, 50).

`min u.n` in `outlet_fluxes.txt` is taken over the outlet vertices without the two wall corners
(where u = 0); for `a8` it is at least 0.156 for t >= 1 (no backflow), for `long` -0.311.
