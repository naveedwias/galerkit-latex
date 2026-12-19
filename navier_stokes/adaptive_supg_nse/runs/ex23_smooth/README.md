# Example 23 (smooth solution): runs so far

ParMooN example 23 (`tnse_aaj_smooth`, `include/Examples/TNSE_2D/TNSE_AAJ_smooth.h`): the
steady solution (35)-(36) of [AAJ27, Section 4.1] with the factors 1 + sin(pi t)/2 (velocity)
and 1 + cos(pi t)/2 (pressure), Omega = (0,1)^2, homogeneous Dirichlet data, f from the exact
solution. Base input: ParMooN `data/input_files/tnse2d_adaptive_spg_ex1.dat`.
All runs below: P2/P1, nu = 1e-2 (reynolds_number 100), uniform meshes (TwoTriangles refined
L times, h = 2^-L), dt = 1e-3, short time intervals. They are diagnostics of the first step,
not the study of the paper; that study is `scripts/navier_stokes/time_dependent/condor/aaj_smooth.sub`
in ParMooN (48 jobs, T = 2, all pairs, nu = 1e-2, 1e-3, 1e-4).

| Folder | What | Files |
| --- | --- | --- |
| `first_step/` | run store of the first-step comparison (Remark "The first step" of the combined manuscript): L = 4, 5, 6, t <= 0.006, first step semidiscrete (trapezoidal) or backward Euler | `tnse_aaj_smooth_runs.jsonl` (input and table of every run) |
| `first_step_levels/` | the same comparison by hand, also with the consistent projection as initial value; L = 4, 5, 6 | per run: `in.dat`, `log.txt`, `*.out`, `*_table.txt` |
| `first_step_level5/` | initial value (L2 / consistent projection) x first step (trapezoidal / backward Euler), L = 5 | as above |
| `uniform_short/` | L = 5 up to t = 0.01, and `r4/`, `r6/` (L = 4, 6) up to t = 0.003; L2 projection, default first step (trapezoidal) | as above |

Pressure error at t = 0.006 (from `first_step_levels/`):

| L (h) | L2 projection + trapezoidal start | L2 projection + backward Euler start | consistent projection + trapezoidal |
| --- | --- | --- | --- |
| 4 (1/16) | 0.510 | 7.16e-2 | 6.27e-2 |
| 5 (1/32) | 1.434 | 1.68e-2 | 1.39e-2 |
| 6 (1/64) | 1.351 | 3.40e-3 | 3.18e-3 |

With a consistent start (backward Euler first step or consistent projection) the effectivity
index at t = 0.006 is 19.7-19.9 on all three meshes. With the trapezoidal start from the
L2 projection the pressure error stays of order one and the effectivity values (2.8-17) are
not meaningful; this is why `uniform_short/` should not be used for effectivities.

Figures and tables of the full study (after `collect_paper.sh smooth` in ParMooN, which calls it):
`navier_stokes/adaptive_supg_nse/scripts/smooth_paper_figures.py` (convergence against DoFs for all
pairs and viscosities, effectivity over time, parts of eta and of the error, LaTeX tables, first-step
table). It also reads `first_step/` here: `--root` pointing to this folder gives the first-step table.

Copied from the session export (`_export/export/scratch/{ex23_check, p_diag, p_diag2,
jsonl_up/ex23_pressure}`), which is not in any repository.
