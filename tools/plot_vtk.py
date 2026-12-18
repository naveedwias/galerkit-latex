#!/usr/bin/env python3
"""Plot 2D fields from legacy ASCII VTK files (ParMooN output), one figure per file or all together.

Reads DATASET UNSTRUCTURED_GRID with triangles (VTK type 5) and quadrilaterals (type 9, split into two
triangles), POINT_DATA and CELL_DATA with SCALARS (any number of components) and VECTORS. Only numpy and
matplotlib are needed. 3D files and binary/XML (.vtu) files are not supported.

Field specifications (--fields):
  p            a scalar array
  u            a vector array: its magnitude
  u:0, u:1     one component of a vector (or multi-component scalar) array
  vort(u)      vorticity d(u_y)/dx - d(u_x)/dy of a point vector field (piecewise constant per triangle)
  div(u)       divergence of a point vector field (piecewise constant per triangle)
  mesh         the mesh only (colored by nothing)
Several fields: comma separated, e.g. --fields "|u|,p,vort(u)". Default: every scalar array in the first file.

Modes:
  --mode together  (default) one figure: one row per file, one column per field (--transpose swaps them)
  --mode separate  one image per file and field: OUTDIR/<file stem>_<field>.<fmt>
Color ranges: per panel by default (vort/div: symmetric, clipped at the --clip percentile); --shared uses one range per field over all files (needed to compare
time steps); --vmin/--vmax fix it.

Examples:
  python3 plot_vtk.py --list run/vtk/tnse_two_inlets48.vtk
  python3 plot_vtk.py -f "|u|,vort(u)" --mesh --shared -o flow.png run/vtk/tnse_two_inlets{16,48}.vtk
  python3 plot_vtk.py -f p --mode separate -o figs/ --format pdf "run/vtk/*.vtk"
  python3 plot_vtk.py -f mesh -o meshes.pdf run/vtk/*_mesh_t*.vtk
  python3 plot_vtk.py -f "|u|" --quiver u --xlim 0 2 -o zoom.png run/vtk/tnse_two_inlets48.vtk
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri


CLIP = 98.0

# ----------------------------------------------------------------------------------------------- reading
class VtkData:
    def __init__(self, path):
        self.path = path
        self.title = ''
        self.points = None          # (n, 3)
        self.tris = None            # (m, 3) triangles after splitting quads
        self.tri_cell = None        # (m,) original cell of each triangle
        self.n_cells = 0
        self.point_data = {}        # name -> (n,) or (n, k)
        self.cell_data = {}         # name -> (n_cells,) or (n_cells, k)
        self._read()

    def _read(self):
        with open(self.path, 'rb') as fh:
            raw = fh.read()
        head = raw.split(b'\n', 4)
        if len(head) < 4 or not head[0].startswith(b'# vtk'):
            sys.exit(f'{self.path}: not a legacy VTK file')
        self.title = head[1].decode(errors='replace').strip()
        if head[2].strip().upper() != b'ASCII':
            sys.exit(f'{self.path}: only ASCII VTK files are supported')
        tok = head[4].split() if len(head) > 4 else []
        if head[3].split()[-1].upper() != b'UNSTRUCTURED_GRID':
            sys.exit(f'{self.path}: only DATASET UNSTRUCTURED_GRID is supported')
        i, n = 0, len(tok)
        cells = ctypes = None
        section = None
        while i < n:
            key = tok[i].upper()
            if key == b'POINTS':
                npts = int(tok[i + 1])
                self.points = np.array(tok[i + 3:i + 3 + 3 * npts], dtype=float).reshape(npts, 3)
                i += 3 + 3 * npts
            elif key == b'CELLS':
                nc, size = int(tok[i + 1]), int(tok[i + 2])
                cells = np.array(tok[i + 3:i + 3 + size], dtype=np.int64)
                self.n_cells = nc
                i += 3 + size
            elif key == b'CELL_TYPES':
                nc = int(tok[i + 1])
                ctypes = np.array(tok[i + 2:i + 2 + nc], dtype=int)
                i += 2 + nc
            elif key in (b'POINT_DATA', b'CELL_DATA'):
                section = self.point_data if key == b'POINT_DATA' else self.cell_data
                i += 2
            elif key == b'SCALARS':
                name = tok[i + 1].decode()
                ncomp = 1
                j = i + 3
                if j < n and re.fullmatch(rb'\d+', tok[j]):
                    ncomp = int(tok[j]); j += 1
                if j < n and tok[j].upper() == b'LOOKUP_TABLE':
                    j += 2
                m = self._count(section) * ncomp
                a = np.array(tok[j:j + m], dtype=float)
                section[name] = a.reshape(-1, ncomp) if ncomp > 1 else a
                i = j + m
            elif key in (b'VECTORS', b'NORMALS'):
                name = tok[i + 1].decode()
                m = self._count(section) * 3
                section[name] = np.array(tok[i + 3:i + 3 + m], dtype=float).reshape(-1, 3)
                i += 3 + m
            elif key == b'FIELD':
                narr = int(tok[i + 2]); i += 3
                for _ in range(narr):
                    name, ncomp, ntup = tok[i].decode(), int(tok[i + 1]), int(tok[i + 2])
                    a = np.array(tok[i + 4:i + 4 + ncomp * ntup], dtype=float)
                    section[name] = a.reshape(ntup, ncomp) if ncomp > 1 else a
                    i += 4 + ncomp * ntup
            else:
                i += 1
        if self.points is None or cells is None:
            sys.exit(f'{self.path}: no POINTS or CELLS section')
        if np.ptp(self.points[:, 2]) > 1e-12 * max(1.0, np.abs(self.points).max()):
            sys.exit(f'{self.path}: 3D data (z not constant) are not supported')
        self._triangulate(cells, ctypes)

    def _count(self, section):
        return len(self.points) if section is self.point_data else self.n_cells

    def _triangulate(self, cells, ctypes):
        tris, owner = [], []
        pos = 0
        for c in range(self.n_cells):
            k = cells[pos]
            v = cells[pos + 1:pos + 1 + k]
            pos += 1 + k
            t = ctypes[c] if ctypes is not None else {3: 5, 4: 9}.get(k, 0)
            if t == 5:
                tris.append(v); owner.append(c)
            elif t in (8, 9):          # pixel (8) has a different vertex order than quad (9)
                q = v if t == 9 else v[[0, 1, 3, 2]]
                tris += [q[[0, 1, 2]], q[[0, 2, 3]]]; owner += [c, c]
            elif t == 22:              # quadratic triangle: use the corner vertices
                tris.append(v[:3]); owner.append(c)
        if not tris:
            sys.exit(f'{self.path}: no triangle or quadrilateral cells')
        self.tris = np.array(tris)
        self.tri_cell = np.array(owner)

    def arrays(self):
        out = [(k, 'point', v) for k, v in self.point_data.items()]
        out += [(k, 'cell', v) for k, v in self.cell_data.items()]
        return out


# ------------------------------------------------------------------------------------------------ fields
def _grad(d, f):
    """gradient of the P1 interpolant of point values f, per triangle"""
    P, T = d.points, d.tris
    x, y, g = P[T, 0], P[T, 1], f[T]
    det = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
    fx = ((g[:, 1] - g[:, 0]) * (y[:, 2] - y[:, 0]) - (g[:, 2] - g[:, 0]) * (y[:, 1] - y[:, 0])) / det
    fy = ((x[:, 1] - x[:, 0]) * (g[:, 2] - g[:, 0]) - (x[:, 2] - x[:, 0]) * (g[:, 1] - g[:, 0])) / det
    return fx, fy


def robust_abs(d, where, v, pct):
    """pct-percentile of |v| weighted by area (triangle values) so that the many small cells of a locally
    refined mesh do not dominate; point values are weighted equally"""
    a = np.abs(v)
    if where != 'tri':
        return np.percentile(a, pct)
    P, T = d.points, d.tris
    w = 0.5 * np.abs((P[T[:, 1], 0] - P[T[:, 0], 0]) * (P[T[:, 2], 1] - P[T[:, 0], 1])
                     - (P[T[:, 2], 0] - P[T[:, 0], 0]) * (P[T[:, 1], 1] - P[T[:, 0], 1]))
    i = np.argsort(a)
    c = np.cumsum(w[i])
    return a[i][min(np.searchsorted(c, pct / 100 * c[-1]), len(a) - 1)]


def _lookup(d, name):
    if name in d.point_data:
        return 'point', d.point_data[name]
    if name in d.cell_data:
        return 'cell', d.cell_data[name]
    have = ', '.join(k for k, _, _ in d.arrays())
    sys.exit(f'{d.path}: no array "{name}" (available: {have})')


def evaluate(d, spec):
    """returns (where, values) with where in {'point', 'tri', 'none'}"""
    if spec == 'mesh':
        return 'none', None
    m = re.fullmatch(r'(vort|div)\((.+)\)', spec)
    if m:
        where, v = _lookup(d, m.group(2))
        if where != 'point' or v.ndim != 2:
            sys.exit(f'{spec}: needs a vector array given at the points')
        ux, uy = _grad(d, v[:, 0]), _grad(d, v[:, 1])
        return 'tri', (uy[0] - ux[1]) if m.group(1) == 'vort' else (ux[0] + uy[1])
    m = re.fullmatch(r'(.+):(\d+)', spec)
    if m and m.group(1) in {**d.point_data, **d.cell_data}:
        where, v = _lookup(d, m.group(1))
        v = v[:, int(m.group(2))]
    else:
        where, v = _lookup(d, spec)
        if v.ndim == 2:
            v = np.linalg.norm(v, axis=1)
    if where == 'cell':
        return 'tri', v[d.tri_cell]
    return 'point', v


# ---------------------------------------------------------------------------------------------- plotting
def natural_key(s):
    parts = re.split(r'(\d+(?:\.\d+)?)', s)
    return [(1, float(t), '') if i % 2 else (0, 0.0, t) for i, t in enumerate(parts)]


def safe(s):
    return re.sub(r'[^A-Za-z0-9._-]+', '_', s).strip('_') or 'field'


def draw(ax, fig, d, spec, args, vlim, label, cax=None, title=None):
    tr = mtri.Triangulation(d.points[:, 0], d.points[:, 1], d.tris)
    where, v = evaluate(d, spec)
    m = None
    cmap = args.cmap or ('RdBu_r' if spec.startswith(('vort', 'div')) else 'viridis')
    lo, hi = vlim if vlim else (None, None)
    if where == 'point':
        if args.levels:
            m = ax.tricontourf(tr, v, levels=np.linspace(lo if lo is not None else v.min(),
                                                         hi if hi is not None else v.max(), args.levels),
                               cmap=cmap, extend='both')
        else:
            m = ax.tripcolor(tr, v, shading='gouraud', cmap=cmap, vmin=lo, vmax=hi)
    elif where == 'tri':
        m = ax.tripcolor(tr, facecolors=v, cmap=cmap, vmin=lo, vmax=hi)
    if args.contours and where == 'point':
        ax.tricontour(tr, v, levels=args.contours, colors='k', linewidths=0.4)
    if args.mesh or where == 'none':
        ax.triplot(tr, color='k' if where == 'none' else 'w', lw=0.25 if where == 'none' else 0.15,
                   alpha=1.0 if where == 'none' else 0.5)
    if args.quiver:
        _, u = _lookup(d, args.quiver)
        P = d.points
        inside = np.ones(len(P), bool)
        if args.xlim:
            inside &= (P[:, 0] >= args.xlim[0]) & (P[:, 0] <= args.xlim[1])
        if args.ylim:
            inside &= (P[:, 1] >= args.ylim[0]) & (P[:, 1] <= args.ylim[1])
        sel = np.flatnonzero(inside)
        if len(sel) > args.quiver_n:
            sel = np.random.default_rng(0).choice(sel, args.quiver_n, replace=False)
        ax.quiver(P[sel, 0], P[sel, 1], u[sel, 0], u[sel, 1], color='k', width=0.0015, alpha=0.7)
    if m is not None and not args.no_colorbar:
        ext = 'neither'
        if where != 'none' and lo is not None and hi is not None:
            ext = {(0, 0): 'neither', (1, 0): 'min', (0, 1): 'max', (1, 1): 'both'}[(int(v.min() < lo), int(v.max() > hi))]
        if cax is not None:
            fig.colorbar(m, cax=cax, extend=ext)
        else:
            fig.colorbar(m, ax=ax, fraction=0.025, pad=0.01, extend=ext)
    if not args.no_title:
        what = 'mesh' if where == 'none' else spec
        ax.set_title(title if title is not None else f'{label}: {what} ({d.n_cells} cells)', loc='left', fontsize=9)
    ax.set_aspect('equal')
    if args.xlim:
        ax.set_xlim(*args.xlim)
    if args.ylim:
        ax.set_ylim(*args.ylim)
    if args.no_axes:
        ax.set_axis_off()
    else:
        ax.tick_params(labelsize=7)


def panel_size(d, args):
    P = d.points
    w = (args.xlim[1] - args.xlim[0]) if args.xlim else np.ptp(P[:, 0])
    h = (args.ylim[1] - args.ylim[0]) if args.ylim else np.ptp(P[:, 1])
    W = args.width
    return W, max(1.2, min(2.5 * W, W * h / max(w, 1e-300))) + 0.35


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('files', nargs='+', help='VTK files or quoted glob patterns')
    ap.add_argument('-f', '--fields', help='comma separated field specifications (see above)')
    ap.add_argument('-o', '--out', default='vtk_plot.png',
                    help='together: output file; separate: output directory (default vtk_plot.png / .)')
    ap.add_argument('--mode', choices=['together', 'separate'], default='together')
    ap.add_argument('--format', default='png', help='image format in separate mode (png, pdf, ...)')
    ap.add_argument('--labels', help='comma separated panel labels, one per file (default: file names)')
    ap.add_argument('--transpose', action='store_true', help='together: one column per file')
    ap.add_argument('--shared', action='store_true', help='one color range per field over all files')
    ap.add_argument('--vmin', type=float)
    ap.add_argument('--vmax', type=float)
    ap.add_argument('--cmap')
    ap.add_argument('--clip', type=float, default=98.0,
                    help='vort/div: symmetric color range at this area-weighted percentile of |value| (default 98)')
    ap.add_argument('--mesh', action='store_true', help='draw the mesh over the field')
    ap.add_argument('--levels', type=int, help='filled contours with this many levels instead of smooth shading')
    ap.add_argument('--contours', type=int, help='add this many black contour lines')
    ap.add_argument('--quiver', metavar='VEC', help='arrows of the point vector array VEC')
    ap.add_argument('--quiver-n', type=int, default=600, help='at most this many arrows (default 600)')
    ap.add_argument('--xlim', type=float, nargs=2)
    ap.add_argument('--ylim', type=float, nargs=2)
    ap.add_argument('--width', type=float, default=5.0, help='panel width in inches (default 5)')
    ap.add_argument('--dpi', type=int, default=150)
    ap.add_argument('--no-colorbar', action='store_true')
    ap.add_argument('--no-title', action='store_true')
    ap.add_argument('--no-axes', action='store_true')
    ap.add_argument('--list', action='store_true', help='print the arrays of each file and exit')
    args = ap.parse_args()
    global CLIP
    CLIP = args.clip

    files = []
    for p in args.files:
        g = glob.glob(p)
        files += sorted(g, key=natural_key) if g else [p]
    for p in files:
        if not os.path.isfile(p):
            sys.exit(f'no such file: {p}')
    data = [VtkData(p) for p in files]

    if args.list:
        for d in data:
            print(f'{d.path}: {len(d.points)} points, {d.n_cells} cells  [{d.title}]')
            for k, where, v in d.arrays():
                comp = v.shape[1] if v.ndim == 2 else 1
                print(f'   {where:5s}  {k:20s} {comp} comp.  range [{v.min():.4g}, {v.max():.4g}]')
        return

    if args.fields:
        fields = [s.strip() for s in re.split(r',(?![^(]*\))', args.fields) if s.strip()]
    else:
        fields = [k for k, _, v in data[0].arrays() if v.ndim == 1] or ['mesh']
    labels = args.labels.split(',') if args.labels else [os.path.splitext(os.path.basename(p))[0] for p in files]
    if len(labels) != len(files):
        sys.exit(f'{len(labels)} labels for {len(files)} files')

    # color ranges
    lims = {}
    for f in fields:
        if f == 'mesh':
            continue
        if args.shared or args.vmin is not None or args.vmax is not None:
            ev = [evaluate(d, f) for d in data] if args.shared else []
            vals = [v for _, v in ev]
            lo = args.vmin if args.vmin is not None else (min(v.min() for v in vals) if vals else None)
            hi = args.vmax if args.vmax is not None else (max(v.max() for v in vals) if vals else None)
            if f.startswith(('vort', 'div')) and args.vmin is None and args.vmax is None and vals:
                hi = max(robust_abs(d, w, v, CLIP) for d, (w, v) in zip(data, ev)); lo = -hi
            lims[f] = (lo, hi)
    lim = lambda f, d: lims.get(f) or (_sym(d, f) if f.startswith(('vort', 'div')) else None)

    if args.mode == 'separate':
        os.makedirs(args.out, exist_ok=True)
        for d, lab in zip(data, labels):
            for f in fields:
                w, h = panel_size(d, args)
                fig, ax = plt.subplots(figsize=(w + 0.8, h))
                draw(ax, fig, d, f, args, lim(f, d), lab)
                fig.tight_layout()
                out = os.path.join(args.out, f'{safe(lab)}_{safe(f)}.{args.format}')
                fig.savefig(out, dpi=args.dpi)
                plt.close(fig)
                print(out)
        return

    nr, nc = len(data), len(fields)
    if args.transpose:
        nr, nc = nc, nr
    w, h = panel_size(data[0], args)
    fig, axs = plt.subplots(nr, nc, figsize=((w + 0.8) * nc, h * nr), squeeze=False)
    for i, (d, lab) in enumerate(zip(data, labels)):
        for j, f in enumerate(fields):
            ax = axs[j, i] if args.transpose else axs[i, j]
            draw(ax, fig, d, f, args, lim(f, d), lab)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fig.savefig(args.out, dpi=args.dpi)
    print(args.out)


def _sym(d, f):
    a = robust_abs(d, *evaluate(d, f), CLIP)   # robust: wall and corner peaks dominate the max
    return (-a, a)


if __name__ == '__main__':
    main()
