"""Speed |u| with the mesh, and vorticity, from ParMooN vtk files of the two-inlet example (P1 vertex data).

python3 two_inlets_flow_figures.py OUT.png file1.vtk "label 1" [file2.vtk "label 2" ...]
One pair of rows (speed, vorticity) per file."""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri


def read(f):
    L = open(f).read().split('\n')
    i = 0
    P = C = None
    d = {}
    while i < len(L):
        s = L[i].split()
        if s and s[0] == 'POINTS':
            n = int(s[1])
            P = np.array([[float(v) for v in L[i+1+k].split()[:2]] for k in range(n)])
            i += n
        elif s and s[0] == 'CELLS':
            n = int(s[1])
            C = np.array([[int(v) for v in L[i+1+k].split()[1:4]] for k in range(n)])
            i += n
        elif s and s[0] == 'SCALARS':
            n = len(P)
            d[s[1]] = np.array([float(v) for v in L[i+2:i+2+n]])
            i += 1 + n
        i += 1
    return P, C, d


def vorticity(P, C, u1, u2):
    """piecewise constant vorticity of the P1 interpolant on each triangle"""
    x, y = P[C, 0], P[C, 1]
    a, b = u1[C], u2[C]
    det = (x[:, 1]-x[:, 0])*(y[:, 2]-y[:, 0]) - (x[:, 2]-x[:, 0])*(y[:, 1]-y[:, 0])
    def grad(f):
        fx = ((f[:, 1]-f[:, 0])*(y[:, 2]-y[:, 0]) - (f[:, 2]-f[:, 0])*(y[:, 1]-y[:, 0]))/det
        fy = ((x[:, 1]-x[:, 0])*(f[:, 2]-f[:, 0]) - (x[:, 2]-x[:, 0])*(f[:, 1]-f[:, 0]))/det
        return fx, fy
    _, a_y = grad(a)
    b_x, _ = grad(b)
    return b_x - a_y


args = sys.argv[1:]
xmax = None
if args[0] == '--xmax':
    xmax = float(args[1]); args = args[2:]
out, files, labels = args[0], args[1::2], args[2::2]
fig, ax = plt.subplots(2*len(files), 1, figsize=(11, 2.3*2*len(files)), squeeze=False)
for k, (f, lab) in enumerate(zip(files, labels)):
    P, C, d = read(f)
    tr = mtri.Triangulation(P[:, 0], P[:, 1], C)
    a = ax[2*k, 0]
    m = a.tripcolor(tr, d['|u|'], shading='gouraud', cmap='viridis', vmin=0, vmax=1.8)
    a.triplot(tr, color='w', lw=0.12, alpha=0.45)
    a.set_title(f'{lab}: speed |u| and mesh ({len(C)} cells)', loc='left', fontsize=9)
    fig.colorbar(m, ax=a, fraction=0.02, pad=0.01)
    a = ax[2*k+1, 0]
    w = vorticity(P, C, d['u0'], d['u1'])
    m = a.tripcolor(tr, facecolors=w, cmap='RdBu_r', vmin=-15, vmax=15)
    a.set_title(f'{lab}: vorticity', loc='left', fontsize=9)
    fig.colorbar(m, ax=a, fraction=0.02, pad=0.01)
for a in ax[:, 0]:
    a.set_aspect('equal')
    if xmax:
        a.set_xlim(0, xmax)
fig.tight_layout()
fig.savefig(out, dpi=110)
