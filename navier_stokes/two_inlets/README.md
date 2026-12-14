# Channel with two inlets and an obstacle (ParMooN Example_TimeNSE2D 38)

Report on the two-inlet example of the adaptive SUPG/PSPG/grad-div program `tnse2d_adaptive_spg`,
copied from ParMooN-2026 (branch `claude/kind-babbage-cp1hqc`, `documentation/two_inlets/`) together
with the plotting scripts and the run data, so that figures and LaTeX can be updated together here.

| file / folder | content |
|---|---|
| `two_inlets_report.tex` / `.pdf` | problem setting, setup diagram (TikZ), discretization, results, effectivity, discussion |
| `fig/` | figures of the report (PDF) and `numbers.tex` (all numbers quoted in the text, as `\n...` macros) |
| `flow_standard.png`, `inletB_from_start_flow*.png` | flow pictures (speed with mesh, vorticity) |
| `notes.md` | the same material as running notes (ParMooN `documentation/TWO_INLETS_EXAMPLE.md`); its figures `coarsening_rule.png`, `remesh_limit.png`, `inletB_from_start_qoi.png` are not regenerated |
| `scripts/` | `two_inlets_report_figures.py` (fig/*.pdf except meshes, `numbers.tex`), `two_inlets_mesh_figures.py` (meshes), `two_inlets_flow_figures.py` (flow pictures), `make_two_inlets_mesh.py` (initial mesh) |
| `input/` | input file and initial mesh as in ParMooN-2026 |
| `runs/` | the four runs of the report (below) |

Runs (`runs/<name>/`: `tnse2d_adaptive_spg_two_inlets_table.txt`, one line per time step; `ti.dat`,
the input file used; `run.log`, only the two summary lines the scripts read; `vtk/`, only the
solution and mesh files used by the figures):

| name | run |
|---|---|
| `std` | standard run, input file of the repository, T = 14 |
| `old` | old coarsening rule (`adaptive_coarsening_parent_factor: 0`, `adaptive_tol2: 1.25e-3`) |
| `lim` | remesh at most every 5 steps (`adaptive_remesh_min_steps: 5`, `adaptive_remesh_force_factor: 2.0`) |
| `bstart` | inlet B open from the start (`two_inlets_switch_start: 0`, `_end: 1`), T = 20 |

The `ti.dat` files contain the absolute mesh paths of the machine they ran on.

## Update

```bash
make figures   # fig/*.pdf, fig/numbers.tex, flow pictures
make pdf       # pdflatex twice
```

Needs python3 with numpy and matplotlib, and pdflatex. New runs: replace the folders in `runs/` (the
scripts read the table, `run.log` and the vtk files named in the Makefile) and run `make`.

When a script changes in ParMooN-2026, copy it here again (or the other way round); the copies are
not linked.
