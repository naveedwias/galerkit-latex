# Adaptive SUPG/PSPG/grad-div method for the time-dependent Navier–Stokes equations (draft)

Copied from ParMooN-2026 (branch `claude/kind-babbage-cp1hqc`, folder `paper/nse/`), together with
the plotting script and the run data it reads, so that figures and LaTeX can be updated together here.

| file / folder | content |
|---|---|
| `adaptive_supg_nse_full.tex` / `.pdf` | **current version**: Sections 2–6 with Examples 1–3 (Example 3 = two-inlet channel, from `../two_inlets/`); Sections 2–4 as assumptions, lemmas, theorems with full proofs; referee corrections resolved (no `\corr` markup) |
| `adaptive_supg_nse_combined.tex` / `.pdf` | backup: combined draft with the numerical results of Section 5 and the referee corrections (`\corr`, cyan) |
| `adaptive_supg_nse_corrected_v6.tex` / `.pdf` | draft v6 |
| `section2.tex`, `section3.tex` | section sources of the combined version (not `\input` by the main file) |
| `figures/` | Figures 1–11 (`\graphicspath{{figures/}}`); Example 3: `ex3_*.pdf`, `ex3_flow_standard.png`, `ex3_numbers.tex` (numbers as macros, generated in `../two_inlets`) |
| `scripts/layer_switch_paper_figures.py` | draws Figures 1–11 from the run stores (kept only here) |
| `runs/` | merged run stores `*_runs.jsonl` of the layer-switch examples 36/37 (Example 1, `tnse_layer_switch_x0y0`; Example 2, `tnse_layer_switch_x1y0`) and the mesh files of the four element pairs |

## Update

```bash
make figures   # Figures 1-5, 8, 8b, 9, 10, 10b, 11 from runs/ into figures/
make pdf       # pdflatex twice, full and combined (backup) versions
make full      # adaptive_supg_nse_full.tex only
make ex3-figures   # rebuild Example 3 figures/numbers in ../two_inlets, copy to figures/ex3_*
make fig FIG="fig2 fig10b"   # selected figures (manuscript numbering)
```

Needs python3 with numpy and matplotlib, and pdflatex.

Not reproducible from `runs/` (the PNG files in `figures/` are kept as they are):

- Figure 6b (`fig6b_meshes_viscosities.png`): its mesh files (`pairs_nu1e-2/..._files/pairs_full_pair-*/vtk/`) are not here.
- Figures 6a, 7a, 7b (`fig6_meshes_pairs.png`, `fig7a_maps_pairs.png`, `fig7b_scatter_pairs.png`): the
  P1/P1 mesh at t = 1 is missing (only t = 0.503); drawn from `runs/`, the P1/P1 column would show
  t = 0.503. Running `make fig FIG="fig6 fig7a fig7b"` would replace the paper's versions, so these are
  not part of `make figures`.

To redo them, rerun the pair studies with ParMooN (`ParMooN-2026/scripts/navier_stokes/time_dependent/condor/ls_pairs.sub`,
merged with `collect_layer_switch.sh`) and copy `pairs_nu1e-2/`, `pairs_nu1e-3/` with their
`*_files/*/vtk/*mesh_t*.vtk` into `runs/`.

Regenerating from `runs/` reproduces Figures 1–5, 8 and 8b pixel for pixel, except
for legend wording in Figures 9, 10b and 11 (the script was edited after those PNG files were made).

Split between the repositories: the running side (ParMooN program, example code, input files, mesh
generator, run and Condor scripts) is in ParMooN-2026; the plotting scripts are only here.
`ParMooN-2026/scripts/navier_stokes/time_dependent/condor/collect_layer_switch.sh` (part `figures`) calls the script here, found via
`GALERKIT_DIR` (default `../galerkit-latex`).
