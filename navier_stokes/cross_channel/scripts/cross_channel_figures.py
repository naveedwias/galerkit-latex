#!/usr/bin/env python3
"""Figures of the cross-channel example (ParMooN Example_TimeNSE2D 39, tnse2d_adaptive_spg).

python3 cross_channel_figures.py RUNDIR OUTDIR [--times 0.25 0.5 ...] [--ramp 0.25]
        [--switch 0.5 1.5]

RUNDIR holds tnse2d_adaptive_spg_cross_channel_table.txt (one line per accepted step) and
vtk/ (solutions tnse_cross_channel<k>.vtk at t = k * 0.05, meshes tnse_cross_channel_mesh_t<t>.vtk).
Writes to OUTDIR:
  cc_qoi.pdf     drag and lift coefficients, number of cells, time step, estimator over t
  cc_flow.png    speed |u| and vorticity at the given times (one column per time)
  cc_mesh.pdf    adaptive meshes at the given times (black edges on white)
  cc_numbers.txt ranges of c_D, c_L per phase, step counts, cells
"""
import argparse
import glob
import os
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.collections import PolyCollection

plt.rcParams.update({'font.size': 8, 'savefig.bbox': 'tight'})
TABLE = 'tnse2d_adaptive_spg_cross_channel_table.txt'
OUT_DT = 0.05          # adaptive_output_time of the input file


def read_table(rundir):
    f = os.path.join(rundir, TABLE)
    head = open(f).readline().split()[1:]
    data = np.atleast_2d(np.loadtxt(f))
    return {h: data[:, k] for k, h in enumerate(head)}


def read_vtk(f):
    L = open(f).read().split('\n')
    i = next(k for k, l in enumerate(L) if l.startswith('POINTS'))
    n = int(L[i].split()[1])
    P = np.array(' '.join(L[i + 1:i + 1 + n]).split(), float).reshape(n, 3)[:, :2]
    j = next(k for k, l in enumerate(L) if l.startswith('CELLS'))
    m = int(L[j].split()[1])
    C = [[int(v) for v in L[j + 1 + k].split()[1:]] for k in range(m)]
    d = {}
    for k, l in enumerate(L):
        s = l.split()
        if len(s) >= 2 and s[0] == 'SCALARS':
            cnt = m if any(L[q].startswith('CELL_DATA') for q in range(j, k)) else n
            d[s[1]] = np.array(' '.join(L[k + 2:k + 2 + cnt]).split(), float)
    return P, C, d


def vorticity(P, C, u1, u2):
    """piecewise constant vorticity of the P1 interpolant on each triangle"""
    C = np.asarray(C)
    x, y = P[C, 0], P[C, 1]
    a, b = u1[C], u2[C]
    det = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
    a_y = ((x[:, 1] - x[:, 0]) * (a[:, 2] - a[:, 0]) - (x[:, 2] - x[:, 0]) * (a[:, 1] - a[:, 0])) / det
    b_x = ((b[:, 1] - b[:, 0]) * (y[:, 2] - y[:, 0]) - (b[:, 2] - b[:, 0]) * (y[:, 1] - y[:, 0])) / det
    return b_x - a_y


def nearest_mesh(rundir, t):
    files = glob.glob(os.path.join(rundir, 'vtk', '*_mesh_t*.vtk'))
    times = np.array([float(re.search(r'_mesh_t([\d.]+)\.vtk', f).group(1)) for f in files])
    k = int(np.argmin(np.abs(times - t)))
    return files[k], times[k]


def shade(ax, ramp, sw):
    if ramp > 0:
        ax.axvspan(0, ramp, color='0.93', lw=0)
    ax.axvspan(sw[0], sw[1], color='0.85', lw=0)


def fig_qoi(T, out, ramp, sw):
    t = T['time']
    fig, ax = plt.subplots(5, 1, figsize=(6.5, 8.2), sharex=True)
    for a, key, lab in ((ax[0], 'drag', r'$c_D$'), (ax[1], 'lift', r'$c_L$')):
        shade(a, ramp, sw)
        a.plot(t, T[key], 'k', lw=1)
        a.set_ylabel(lab)
        a.grid(alpha=0.3)
    for a in ax[:2]:
        a.axhline(0, color='0.5', lw=0.6)
    shade(ax[2], ramp, sw); ax[2].plot(t, T['cells'], 'k', lw=1); ax[2].set_ylabel('cells')
    shade(ax[3], ramp, sw); ax[3].semilogy(t, T['dt'], 'k', lw=0.6); ax[3].set_ylabel(r'$\Delta t$')
    shade(ax[4], ramp, sw); ax[4].plot(t, T['eta'], 'k', lw=1); ax[4].set_ylabel(r'$\eta$')
    for a in ax[2:]:
        a.grid(alpha=0.3)
    ax[4].set_xlabel('t')
    ax[0].set_title('cross channel: light grey = start-up ramp of inlet 1, grey = switch inlet 1 -> inlet 2',
                    fontsize=8, loc='left')
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_flow(rundir, times, out):
    n = len(times)
    fig, ax = plt.subplots(2, n, figsize=(2.6 * n, 5.6), squeeze=False)
    for c, t in enumerate(times):
        f = os.path.join(rundir, 'vtk', f'tnse_cross_channel{int(round(t / OUT_DT))}.vtk')
        P, C, d = read_vtk(f)
        tr = mtri.Triangulation(P[:, 0], P[:, 1], C)
        speed = np.hypot(d['u0'], d['u1'])
        m0 = ax[0, c].tripcolor(tr, speed, shading='gouraud', cmap='viridis', vmin=0, vmax=1.6)
        ax[0, c].set_title(f't = {t:g}: speed |u|', fontsize=8)
        w = vorticity(P, C, d['u0'], d['u1'])
        m1 = ax[1, c].tripcolor(tr, facecolors=w, cmap='RdBu_r', vmin=-10, vmax=10)
        ax[1, c].set_title(f't = {t:g}: vorticity', fontsize=8)
        for a in ax[:, c]:
            a.fill([-0.25, -0.25, 0.25, 0.25], [-0.25, 0.25, 0.25, -0.25], color='0.4')
            a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
            for s in a.spines.values():
                s.set_visible(False)
    fig.colorbar(m0, ax=ax[0, :].tolist(), fraction=0.015, pad=0.01)
    fig.colorbar(m1, ax=ax[1, :].tolist(), fraction=0.015, pad=0.01)
    fig.savefig(out, dpi=130)
    plt.close(fig)


def fig_mesh(rundir, times, out):
    n = len(times)
    fig, ax = plt.subplots(1, n, figsize=(2.3 * n, 2.5), squeeze=False)
    for c, t in enumerate(times):
        f, tf = nearest_mesh(rundir, t)
        P, C, d = read_vtk(f)
        lev = d.get('level', np.zeros(len(C)))
        ax[0, c].add_collection(PolyCollection([P[q] for q in C], facecolors='white',
                                               edgecolors='black', linewidths=0.08))
        ax[0, c].set_xlim(-3.05, 3.05); ax[0, c].set_ylim(-3.05, 3.05)
        ax[0, c].set_aspect('equal'); ax[0, c].set_xticks([]); ax[0, c].set_yticks([])
        ax[0, c].set_title(f't = {tf:.2f}: {len(C)} cells, levels {int(lev.min())}-{int(lev.max())}',
                           fontsize=7)
    fig.savefig(out)
    plt.close(fig)


def numbers(T, rundir, out, ramp, sw):
    t = T['time']
    lines = []
    for name, (a, b) in (('ramp', (0, ramp)), ('inlet 1', (ramp, sw[0])),
                         ('switch', sw), ('inlet 2', (sw[1], t[-1] + 1e-12))):
        m = (t >= a) & (t <= b)
        if m.any():
            lines.append(f'{name:8s} t in [{a:g}, {b:g}]: c_D {T["drag"][m].min():.4f} .. {T["drag"][m].max():.4f}, '
                         f'c_L {T["lift"][m].min():.4f} .. {T["lift"][m].max():.4f}, '
                         f'cells {int(T["cells"][m].min())} .. {int(T["cells"][m].max())}')
    lines.append(f'at T = {t[-1]:g}: c_D {T["drag"][-1]:.4f}, c_L {T["lift"][-1]:.4f}, cells {int(T["cells"][-1])}')
    lines.append(f'accepted steps {len(t)}, dt {T["dt"].min():.2e} .. {T["dt"].max():.2e}')
    log = os.path.join(rundir, 'run.log')
    if os.path.exists(log):
        lines += [l.strip() for l in open(log) if 'accepted and' in l or 'entire ParMooN program' in l]
    open(out, 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rundir')
    ap.add_argument('outdir')
    ap.add_argument('--times', type=float, nargs='+', default=[0.5, 1.0, 1.5, 2.0])
    ap.add_argument('--ramp', type=float, default=0.25)
    ap.add_argument('--switch', type=float, nargs=2, default=[0.5, 1.5])
    o = ap.parse_args()
    os.makedirs(o.outdir, exist_ok=True)
    T = read_table(o.rundir)
    fig_qoi(T, os.path.join(o.outdir, 'cc_qoi.pdf'), o.ramp, o.switch)
    fig_flow(o.rundir, o.times, os.path.join(o.outdir, 'cc_flow.png'))
    fig_mesh(o.rundir, o.times, os.path.join(o.outdir, 'cc_mesh.pdf'))
    numbers(T, o.rundir, os.path.join(o.outdir, 'cc_numbers.txt'), o.ramp, o.switch)


if __name__ == '__main__':
    main()
