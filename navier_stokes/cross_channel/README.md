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
