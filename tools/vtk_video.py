#!/usr/bin/env python3
"""Make a video (mp4) or animated GIF from a sequence of 2D legacy VTK files (ParMooN output).

One frame per file, files in natural order (t4.001 before t11.003). Each frame shows one or more fields
(stacked, or side by side with --cols); the mesh may change from frame to frame (adaptive runs).
Uses the reader and the field specifications of plot_vtk.py (same folder): p, |u|, u (magnitude), u:0,
vort(u), div(u), mesh. The color range of each field is fixed over all frames (first pass over the files)
unless --vmin/--vmax are given, so that colors mean the same in every frame (vort/div: symmetric, at the\n--clip area-weighted percentile of |value|, default 98).

Time stamp: --time-scale S [--time-offset T0] labels frame k with T0 + S * (last number in the file name),
e.g. tnse_two_inlets48.vtk with output every 0.25 time units: --time-scale 0.25 gives t = 12.
--time-regex 'RE' takes the number from the first group of RE instead.

Output: .mp4/.mov/.mkv need ffmpeg (in PATH, or `pip install imageio-ffmpeg`); .gif needs only Pillow.

Examples:
  python3 vtk_video.py -f "|u|" --mesh --time-scale 0.25 -o speed.mp4 "run/vtk/tnse_two_inlets[0-9]*.vtk"
  python3 vtk_video.py -f "|u|,vort(u)" --fps 8 --time-scale 0.25 -o flow.mp4 "run/vtk/tnse_two_inlets[0-9]*.vtk"
  python3 vtk_video.py -f mesh --time-regex 'mesh_t([0-9.]+)\\.vtk' -o meshes.gif "run/vtk/*_mesh_t*.vtk"
  python3 vtk_video.py -f "vort(u)" --xlim 0 2 --every 2 --frames-dir frames/ -o zoom.mp4 "run/vtk/*[0-9].vtk"
"""
import argparse
import glob
import os
import re
import shutil
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.cm
import matplotlib.colors
from matplotlib import animation

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_vtk as pv  # noqa: E402


def frame_time(path, args):
    if args.time_regex:
        m = re.search(args.time_regex, os.path.basename(path))
        if not m:
            sys.exit(f'--time-regex does not match {path}')
        x = float(m.group(1))
    elif args.time_scale is not None:
        nums = re.findall(r'\d+(?:\.\d+)?', os.path.splitext(os.path.basename(path))[0])
        if not nums:
            sys.exit(f'no number in the file name {path}')
        x = float(nums[-1])
    else:
        return None
    return args.time_offset + (args.time_scale if args.time_scale is not None else 1.0) * x


def pick_writer(out, fps, args):
    ext = os.path.splitext(out)[1].lower()
    if ext == '.gif':
        return animation.PillowWriter(fps=fps)
    exe = shutil.which('ffmpeg')
    if exe is None:
        try:
            import imageio_ffmpeg
            exe = imageio_ffmpeg.get_ffmpeg_exe()
        except ImportError:
            sys.exit('ffmpeg not found: install it (or pip install imageio-ffmpeg), or write a .gif')
    matplotlib.rcParams['animation.ffmpeg_path'] = exe
    return animation.FFMpegWriter(fps=fps, codec='h264', bitrate=args.bitrate,
                                  extra_args=['-pix_fmt', 'yuv420p', '-crf', str(args.crf)])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('files', nargs='+', help='VTK files or quoted glob patterns')
    ap.add_argument('-f', '--fields', default='|u|', help='comma separated fields (default |u|), see plot_vtk.py')
    ap.add_argument('-o', '--out', default='vtk_video.mp4', help='output .mp4/.mov/.mkv or .gif')
    ap.add_argument('--fps', type=float, default=10)
    ap.add_argument('--every', type=int, default=1, help='use every n-th file')
    ap.add_argument('--cols', action='store_true', help='fields side by side instead of stacked')
    ap.add_argument('--title', default='', help='text before the time stamp in the frame title')
    ap.add_argument('--time-scale', type=float, help='t = offset + scale * (last number in the file name)')
    ap.add_argument('--time-offset', type=float, default=0.0)
    ap.add_argument('--time-regex', help='take the number from group 1 of this regex on the file name')
    ap.add_argument('--time-format', default='{:.3f}')
    ap.add_argument('--vmin', type=float, help='fixes the lower color limit of all fields')
    ap.add_argument('--vmax', type=float, help='fixes the upper color limit of all fields')
    ap.add_argument('--clip', type=float, default=98.0, help='vort/div: color range at this percentile of |value|')
    ap.add_argument('--cmap')
    ap.add_argument('--mesh', action='store_true', help='draw the mesh over the field')
    ap.add_argument('--levels', type=int)
    ap.add_argument('--contours', type=int)
    ap.add_argument('--quiver', metavar='VEC')
    ap.add_argument('--quiver-n', type=int, default=600)
    ap.add_argument('--xlim', type=float, nargs=2)
    ap.add_argument('--ylim', type=float, nargs=2)
    ap.add_argument('--width', type=float, default=8.0, help='panel width in inches (default 8)')
    ap.add_argument('--dpi', type=int, default=120)
    ap.add_argument('--crf', type=int, default=20, help='mp4 quality, lower is better (default 20)')
    ap.add_argument('--bitrate', type=int, default=-1)
    ap.add_argument('--no-axes', action='store_true')
    ap.add_argument('--frames-dir', help='also save every frame as PNG in this directory')
    args = ap.parse_args()
    # options draw() expects
    args.no_colorbar = True        # colorbars are drawn once below (fixed ranges)
    args.no_title = False
    pv.CLIP = args.clip

    files = []
    for p in args.files:
        g = glob.glob(p)
        files += sorted(g, key=pv.natural_key) if g else [p]
    files = files[::args.every]
    for p in files:
        if not os.path.isfile(p):
            sys.exit(f'no such file: {p}')
    if not files:
        sys.exit('no files')
    fields = [s.strip() for s in re.split(r',(?![^(]*\))', args.fields) if s.strip()]
    print(f'{len(files)} frames, fields {fields}')

    # pass 1: color range of each field over all frames
    lims = {}
    need = [f for f in fields if f != 'mesh']
    if need and (args.vmin is None or args.vmax is None):
        lo = {f: np.inf for f in need}
        hi = {f: -np.inf for f in need}
        for k, p in enumerate(files):
            d = pv.VtkData(p)
            for f in need:
                where, v = pv.evaluate(d, f)
                if f.startswith(('vort', 'div')):
                    a = pv.robust_abs(d, where, v, args.clip)
                    lo[f], hi[f] = min(lo[f], -a), max(hi[f], a)
                else:
                    lo[f], hi[f] = min(lo[f], v.min()), max(hi[f], v.max())
            print(f'\rrange pass {k + 1}/{len(files)}', end='', flush=True)
        print()
        for f in need:
            lims[f] = (args.vmin if args.vmin is not None else lo[f], args.vmax if args.vmax is not None else hi[f])
    else:
        lims = {f: (args.vmin, args.vmax) for f in need}
    for f in need:
        print(f'  {f}: color range [{lims[f][0]:.4g}, {lims[f][1]:.4g}]')

    # fixed layout: one axes and one colorbar axes per field
    d0 = pv.VtkData(files[0])
    w, h = pv.panel_size(d0, args)
    n = len(fields)
    nr, nc = (1, n) if args.cols else (n, 1)
    W, H = (w + 1.0) * nc, (h + 0.15) * nr
    W = 2 * round(W * args.dpi / 2) / args.dpi          # even pixel sizes for h264
    H = 2 * round(H * args.dpi / 2) / args.dpi
    fig, axs = plt.subplots(nr, nc, figsize=(W, H), squeeze=False)
    fig.subplots_adjust(left=0.05 / nc, right=1 - 0.09 / nc, top=0.93 if nr == 1 else 0.96, bottom=0.07 / nr,
                        wspace=0.25, hspace=0.3)
    axes = list(axs.ravel())
    for f, ax in zip(fields, axes):
        if f == 'mesh':
            continue
        lo, hi = lims[f]
        cmap = args.cmap or ('RdBu_r' if f.startswith(('vort', 'div')) else 'viridis')
        sm = matplotlib.cm.ScalarMappable(norm=matplotlib.colors.Normalize(lo, hi), cmap=cmap)
        cax = ax.inset_axes([1.02, 0.0, 0.025, 1.0])      # follows the axes box after the equal aspect
        fig.colorbar(sm, cax=cax, extend='both' if f.startswith(('vort', 'div')) else 'neither')

    writer = pick_writer(args.out, args.fps, args)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    if args.frames_dir:
        os.makedirs(args.frames_dir, exist_ok=True)
    with writer.saving(fig, args.out, dpi=args.dpi):
        for k, p in enumerate(files):
            d = d0 if k == 0 else pv.VtkData(p)
            t = frame_time(p, args)
            stamp = (f't = {args.time_format.format(t)}' if t is not None
                     else os.path.splitext(os.path.basename(p))[0])
            for f, ax in zip(fields, axes):
                for c in list(ax.collections) + list(ax.lines):
                    c.remove()
                lab = f'{args.title + ", " if args.title else ""}{stamp}'
                draw_title = f'{lab}: {"mesh" if f == "mesh" else f} ({d.n_cells} cells)'
                pv.draw(ax, fig, d, f, args, lims.get(f), lab, title=draw_title)
            writer.grab_frame()
            if args.frames_dir:
                fig.savefig(os.path.join(args.frames_dir, f'frame_{k:05d}.png'), dpi=args.dpi)
            print(f'\rframe {k + 1}/{len(files)}', end='', flush=True)
    print(f'\n{args.out}')


if __name__ == '__main__':
    main()
