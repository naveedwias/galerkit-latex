#!/usr/bin/env python3
"""Figures and tables of the smooth example (ParMooN example 23, tnse_aaj_smooth; Section
"Smooth solution without layers" of the manuscript) from the Condor runs of ParMooN
scripts/navier_stokes/time_dependent/condor/smooth.dag (aaj_smooth.sub, smooth_first_step.sub).

Run from the build folder of smooth.dag after the jobs have finished:

  python3 ../galerkit-latex/navier_stokes/adaptive_supg_nse/scripts/smooth_paper_figures.py \\
      [--root .] [--out smooth_figures] [--window T0 T1]

Input (relative to --root; for every nu, pair and level the first place that exists is used):
  smooth_nu<nu>/<pair>/tnse_aaj_smooth_runs.jsonl      (collect_paper.sh smooth), run smooth_refinement_n_initial_steps-<L>
  condor_runs/smooth/nu<nu>_<pair>_L<L>/tnse_aaj_smooth_runs.jsonl   (the job folders themselves)
  first_step/tnse_aaj_smooth_runs.jsonl, or condor_runs/checks/smooth_L<L>_<start>/ (first step)
with nu in 1e-2, 1e-3, 1e-4, pair in P2P1, P3P2, P2P2, P1P1, P3P3, L = 3..6 (h = 2^-L). Missing runs
are left out (a message says which); a figure without any data is skipped.

Measures (per run, from the table of every time step; error = SPG-norm error of the manuscript):
  time-integrated   q_ti = (sum_n dt_n q_n^2)^(1/2) for q = error, eta, the parts of eta and of
                    the error, L2(u), L2(p) over [T0, T1] (default the whole interval);
                    eff_ti = eta_ti / error_ti (eq. (effti) of the manuscript)
  maximum over t    max_n q_n
  orders            with respect to h between consecutive levels (h halves)

Output in --out (PNG 200 dpi and PDF):
  smooth_convergence      rows: error_ti, eta_ti, eff_ti against the DoFs; columns: nu; four pairs
  smooth_effectivity_t    effectivity index over t on the finest available level, per nu, four pairs
  smooth_eta_parts        parts of eta_ti (res, div, F, delta, mu) against the DoFs, P2/P1, per nu
  smooth_error_parts      parts of error_ti (grad, div, supg) against the DoFs, P2/P1, per nu
  smooth_spg_t<t>, smooth_eff_t<t>, smooth_eta_t<t>   at the fixed times --times (default 1 and 2;
                          t = 1.5 is written 1p5): SPG error, effectivity index, eta against the
                          DoFs, one panel per pair, one line per nu (as AAJ27, Figs. 1-4)
  smooth_eta_parts_t<t>   contributions to eta at t against the DoFs, rows nu, columns pairs
  smooth_tables.tex       one LaTeX table per nu: h, DoFs, error_ti, eta_ti (with orders), eff_ti,
                          max_t L2(u), max_t L2(p) for every pair (booktabs)
  smooth_tables.txt       the same numbers as plain text
  smooth_first_step.tex/.txt   L2(p) and eff at the last time (t = 0.006), first step
                          semidiscrete (trapezoidal) against backward Euler, h = 1/16, 1/32, 1/64
"""
import argparse
import io
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

# palette of layer_switch_paper_figures.py (validated: 4 categorical slots, light surface);
# every pair has its own marker as well, so identity is never colour alone
SER = ['#2a78d6', '#eb6834', '#1baf7a', '#6250d6', '#e87ba4']
INK, INK2, MUTED, GRID, SURF = '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#ffffff'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK2, 'xtick.color': MUTED,
                     'ytick.color': MUTED, 'axes.titlecolor': INK, 'figure.facecolor': SURF,
                     'axes.facecolor': SURF, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
                     'legend.frameon': False, 'legend.fontsize': 8, 'lines.linewidth': 1.6,
                     'lines.markersize': 5})
PREFIX = 'tnse_aaj_smooth'
NUS = ['1e-2', '1e-3', '1e-4']
PAIRS = [('P2P1', r'$P_2/P_1$'), ('P3P2', r'$P_3/P_2$'), ('P2P2', r'$P_2/P_2$'), ('P1P1', r'$P_1/P_1$'),
         ('P3P3', r'$P_3/P_3$')]
MARK = ['o', 's', '^', 'D', 'v']
LEVELS = [3, 4, 5, 6]
ETA_PARTS = [('eta_res', r'$\eta_{\mathrm{res}}$'), ('eta_div', r'$\eta_{\mathrm{div}}$'), ('eta_F', r'$\eta_F$'),
             ('eta_delta', r'$\eta_\delta$'), ('eta_mu', r'$\eta_\mu$')]
ERR_PARTS = [('err_grad', r'$\nu^{1/2}\|\nabla \mathbf{E}\|$'), ('err_div', r'grad-div part'),
             ('err_supg', r'SUPG/PSPG part')]


def nu_tex(nu):
    m, e = nu.split('e')
    return rf'$\nu=10^{{{int(e)}}}$' if m == '1' else rf'$\nu={m}\cdot10^{{{int(e)}}}$'


# ----------------------------------------------------------------------------- data
def read_store(path):
    out = {}
    if os.path.exists(path):
        for line in open(path):
            if line.strip():
                r = json.loads(line)
                out[r['run']] = r
    return out


def parse_table(text):
    lines = text.splitlines()
    head = next(ln for ln in lines if ln.startswith('#')).lstrip('#').split()
    data = np.loadtxt(io.StringIO('\n'.join(ln for ln in lines if ln.strip() and not ln.startswith('#'))), ndmin=2)
    return {k: data[:, i] for i, k in enumerate(head) if i < data.shape[1]}


def find_run(root, nu, pair, level):
    key = f'smooth_refinement_n_initial_steps-{level}'
    for p in (os.path.join(root, f'smooth_nu{nu}', pair, f'{PREFIX}_runs.jsonl'),
              os.path.join(root, 'condor_runs', 'smooth', f'nu{nu}_{pair}_L{level}', f'{PREFIX}_runs.jsonl')):
        r = read_store(p).get(key)
        if r is not None and not r.get('failed') and r.get('table'):
            return parse_table(r['table'])
    return None


def find_first_step(root, level, start):
    key = f'pressure_refinement_n_initial_steps-{level}_trab2_first_step-{start}'
    for p in (os.path.join(root, 'first_step', f'{PREFIX}_runs.jsonl'),
              os.path.join(root, 'condor_runs', 'checks', f'smooth_L{level}_{start}', f'{PREFIX}_runs.jsonl')):
        r = read_store(p).get(key)
        if r is not None and not r.get('failed') and r.get('table'):
            return parse_table(r['table'])
    return None


def measures(tab, window):
    t, dt = tab['time'], tab['dt']
    sel = np.ones_like(t, dtype=bool) if window is None else (t > window[0] - 1e-12) & (t <= window[1] + 1e-12)
    if not sel.any():
        return None
    ti = lambda k: float(np.sqrt(np.sum(dt[sel] * tab[k][sel] ** 2))) if k in tab else np.nan  # noqa: E731
    m = {'dofs': float(np.mean(tab['dofs'][sel])), 'T': float(t[sel][-1]), 'steps': int(sel.sum())}
    for k in ['error', 'eta', 'L2(u)', 'L2(p)'] + [k for k, _ in ETA_PARTS + ERR_PARTS]:
        m[k + '_ti'] = ti(k)
        m[k + '_max'] = float(np.max(tab[k][sel])) if k in tab else np.nan
    m['eff_ti'] = m['eta_ti'] / m['error_ti'] if m['error_ti'] > 0 else np.nan
    return m


def collect(root, window):
    res, missing = {}, []
    for nu in NUS:
        for pair, _ in PAIRS:
            for L in LEVELS:
                tab = find_run(root, nu, pair, L)
                if tab is None:
                    missing.append(f'nu{nu}_{pair}_L{L}')
                    continue
                m = measures(tab, window)
                if m is not None:
                    res[nu, pair, L] = (m, tab)
    if missing:
        more = f' ... ({len(missing) - 8} more)' if len(missing) > 8 else ''
        print(f'missing runs ({len(missing)} of {len(NUS) * len(PAIRS) * len(LEVELS)}): '
              + ' '.join(missing[:8]) + more)
    return res


def order(prev, cur):
    return np.log2(prev / cur) if prev and cur and prev > 0 and cur > 0 else np.nan


# ----------------------------------------------------------------------------- figures
def save(fig, out, name):
    for ax in fig.axes:          # minor-tick labels of a log axis spanning about one decade collide
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_minor_formatter(NullFormatter())
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(out, f'{name}.{ext}'), dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'wrote {out}/{name}.png/.pdf')


def guide(ax, x, y, k, label):
    """dotted reference line DoFs^(-k/2) (h^k) through the first point"""
    x = np.array([x[0], x[-1]])
    ax.loglog(x, y * (x / x[0]) ** (-k / 2), ':', color=MUTED, lw=1)
    ax.annotate(label, (x[-1], y * (x[-1] / x[0]) ** (-k / 2)), fontsize=7, color=MUTED,
                xytext=(3, 0), textcoords='offset points', va='center')


def fig_convergence(res, out, wtext):
    nus = [nu for nu in NUS if any(k[0] == nu for k in res)]
    if not nus:
        print('smooth_convergence: no runs, skipped')
        return
    rows = [('error_ti', 'SPG error' + wtext), ('eta_ti', r'$\eta$' + wtext), ('eff_ti', r'$\mathrm{eff}_{ti}$')]
    fig, axs = plt.subplots(3, len(nus), figsize=(2.6 * len(nus) + 0.6, 7.2), sharex=True, sharey='row', squeeze=False)
    for j, nu in enumerate(nus):
        for i, (q, lab) in enumerate(rows):
            ax = axs[i, j]
            for c, (pair, plab) in enumerate(PAIRS):
                pts = sorted((m['dofs'], m[q]) for (n, p, L), (m, _) in res.items() if n == nu and p == pair)
                if not pts:
                    continue
                x, y = map(np.array, zip(*pts))
                (ax.semilogx if q == 'eff_ti' else ax.loglog)(x, y, marker=MARK[c], color=SER[c], label=plab,
                                                              markeredgecolor=SURF, markeredgewidth=0.8)
                if q == 'error_ti' and pair in ('P1P1', 'P2P1') and len(x) > 1:
                    guide(ax, x, y[0] * 0.5, 1 if pair == 'P1P1' else 2, r'$h$' if pair == 'P1P1' else r'$h^2$')
            if i == 0:
                ax.set_title(nu_tex(nu))
            if j == 0:
                ax.set_ylabel(lab)
            if i == 2:
                ax.set_xlabel('DoFs')
                ax.set_ylim(0, ax.get_ylim()[1] * 1.15)   # eff_ti should be constant in h: show it against 0
    axs[0, 0].legend(loc='lower left')
    save(fig, out, 'smooth_convergence')


def fig_effectivity_time(res, out):
    nus = [nu for nu in NUS if any(k[0] == nu for k in res)]
    if not nus:
        print('smooth_effectivity_t: no runs, skipped')
        return
    fig, axs = plt.subplots(1, len(nus), figsize=(2.6 * len(nus) + 0.6, 2.8), sharey=True, squeeze=False)
    for j, nu in enumerate(nus):
        ax = axs[0, j]
        for c, (pair, plab) in enumerate(PAIRS):
            Ls = [L for (n, p, L) in res if n == nu and p == pair]
            if not Ls:
                continue
            L = max(Ls)
            tab = res[nu, pair, L][1]
            ax.plot(tab['time'], tab['eta'] / tab['error'], color=SER[c], label=f'{plab}, $h=1/{2**L}$')
        ax.set_title(nu_tex(nu))
        ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
        ax.set_xlabel('$t$')
        if j == 0:
            ax.set_ylabel('effectivity index')
        ax.legend(loc='best', fontsize=7)
    save(fig, out, 'smooth_effectivity_t')


def fig_parts(res, out, parts, total, name, ylab, pair='P2P1'):
    nus = [nu for nu in NUS if any(k[0] == nu and k[1] == pair for k in res)]
    if not nus:
        print(f'{name}: no {pair} runs, skipped')
        return
    fig, axs = plt.subplots(1, len(nus), figsize=(2.6 * len(nus) + 0.6, 2.9), sharey=True, squeeze=False)
    for j, nu in enumerate(nus):
        ax = axs[0, j]
        rows = [res[n, p, L][0] for (n, p, L) in sorted(res) if n == nu and p == pair]
        x = np.array([m['dofs'] for m in rows])
        ax.loglog(x, [m[total + '_ti'] for m in rows], color=INK, lw=2, label=total.replace('error', 'SPG error')
                  .replace('eta', r'$\eta$'))
        for c, (k, lab) in enumerate(parts):
            y = np.array([m[k + '_ti'] for m in rows])
            if np.all(np.isnan(y)) or np.all(y <= 0):
                continue
            ax.loglog(x, y, marker='osD^v'[c], color=SER[c], label=lab, markeredgecolor=SURF, markeredgewidth=0.8)
        ax.set_title(nu_tex(nu) + f', {dict(PAIRS)[pair]}')
        ax.set_xlabel('DoFs')
        if j == 0:
            ax.set_ylabel(ylab)
    axs[0, -1].legend(loc='center left', bbox_to_anchor=(1.0, 0.5))
    save(fig, out, name)


# ----------------------------------------------------------------------------- fixed time
VCOL = ['#9cc2ef', '#2a78d6', '#123d6e']    # nu = 1e-2, 1e-3, 1e-4: one hue, light -> dark
VMARK = ['o', 's', 'D']


def at_time(tab, t):
    """row of the table at the time closest to t (None if t is outside the run)"""
    tt = tab['time']
    if t < tt[0] - 1e-9 or t > tt[-1] + 1e-9:
        return None
    i = int(np.argmin(np.abs(tt - t)))
    return {k: float(v[i]) for k, v in tab.items()}


def series_at(res, nu, pair, t, q):
    pts = []
    for (n, p, L), (_, tab) in sorted(res.items()):
        if n == nu and p == pair:
            r = at_time(tab, t)
            if r is not None and q(r) is not None:
                pts.append((r['dofs'], q(r)))
    return [np.array(v) for v in zip(*pts)] if pts else (None, None)


def fig_fixed_time(res, out, t):
    """AAJ27-style figures at the time t: SPG error, effectivity index, eta against the DoFs,
    one panel per pair, one line per nu; parts of eta per pair and nu"""
    tag = f'{t:g}'.replace('.', 'p')
    quantities = [('spg', 'SPG error', lambda r: r['error'], True),
                  ('eff', 'effectivity index', lambda r: r['eta'] / r['error'] if r['error'] > 0 else None, False),
                  ('eta', r'$\eta$', lambda r: r['eta'], True)]
    pairs = [(p, lab) for p, lab in PAIRS if any(k[1] == p for k in res)]
    if not pairs:
        print(f'fixed time {t:g}: no runs, skipped')
        return
    for name, ylab, q, logy in quantities:
        fig, axs = plt.subplots(1, len(pairs), figsize=(2.3 * len(pairs) + 0.9, 2.8), sharey=True, squeeze=False)
        drawn = False
        for j, (pair, plab) in enumerate(pairs):
            ax = axs[0, j]
            for c, nu in enumerate(NUS):
                x, y = series_at(res, nu, pair, t, q)
                if x is None:
                    continue
                drawn = True
                (ax.loglog if logy else ax.semilogx)(x, y, marker=VMARK[c], color=VCOL[c], label=nu_tex(nu),
                                                     markeredgecolor=SURF, markeredgewidth=0.8)
                if name == 'spg' and c == 0 and len(x) > 1:
                    k = {'P1P1': 1, 'P2P1': 2, 'P2P2': 2, 'P3P2': 3, 'P3P3': 3}[pair]
                    guide(ax, x, y[0] * 0.5, k, {1: '$h$', 2: '$h^2$', 3: '$h^3$'}[k])
            ax.set_title(plab)
            ax.set_xlabel('DoFs')
            if not logy:
                ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
        if not drawn:
            plt.close(fig)
            print(f'smooth_{name}_t{tag}: no run reaches t = {t:g}, skipped')
            continue
        axs[0, 0].set_ylabel(f'{ylab}, $t={t:g}$')
        axs[0, -1].legend(loc='center left', bbox_to_anchor=(1.0, 0.5))
        save(fig, out, f'smooth_{name}_t{tag}')
    # contributions of the estimator: rows nu, columns pairs
    nus = [nu for nu in NUS if any(k[0] == nu for k in res)]
    fig, axs = plt.subplots(len(nus), len(pairs), figsize=(2.3 * len(pairs) + 1.2, 2.3 * len(nus) + 0.4),
                            sharex=True, sharey=True, squeeze=False)
    drawn = False
    for i, nu in enumerate(nus):
        for j, (pair, plab) in enumerate(pairs):
            ax = axs[i, j]
            x, y = series_at(res, nu, pair, t, lambda r: r['eta'])
            if x is None:
                ax.set_visible(False)
                continue
            drawn = True
            ax.loglog(x, y, color=INK, lw=2, label=r'$\eta$')
            for c, (k, lab) in enumerate(ETA_PARTS):
                xk, yk = series_at(res, nu, pair, t, lambda r, k=k: r.get(k))
                if xk is not None and np.all(yk > 0):
                    ax.loglog(xk, yk, marker='osD^v'[c], color=SER[c], label=lab,
                              markeredgecolor=SURF, markeredgewidth=0.8)
            if i == 0:
                ax.set_title(plab)
            if j == 0:
                ax.set_ylabel(nu_tex(nu))
            if i == len(nus) - 1:
                ax.set_xlabel('DoFs')
    if drawn:
        h, lab = next(a for a in axs.flat if a.get_visible()).get_legend_handles_labels()
        fig.legend(h, lab, loc='center left', bbox_to_anchor=(1.0, 0.5))
        fig.suptitle(rf'contributions to $\eta$ at $t={t:g}$', color=INK)
        save(fig, out, f'smooth_eta_parts_t{tag}')
    else:
        plt.close(fig)


# ----------------------------------------------------------------------------- tables
def fmt(x, f='{:.2e}'):
    return '--' if x is None or not np.isfinite(x) else f.format(x)


def tex_num(x):
    if x is None or not np.isfinite(x):
        return '--'
    m, e = f'{x:.2e}'.split('e')
    return f'${m}\\cdot10^{{{int(e)}}}$' if int(e) != 0 else f'${m}$'


def tables(res, out, wtext):
    tex, txt = [], []
    for nu in NUS:
        rows = [(pair, plab, L, res[nu, pair, L][0]) for pair, plab in PAIRS for L in LEVELS if (nu, pair, L) in res]
        if not rows:
            continue
        txt.append(f'nu = {nu}' + wtext)
        txt.append('pair  h  DoFs  error_ti  order  eta_ti  order  eff_ti  max_t L2(u)  max_t L2(p)')
        tex += [r'\begin{table}[t]', r'\centering\small',
                rf'\caption{{Smooth solution, {nu_tex(nu)}: time-integrated SPG error and estimator{wtext}, '
                r'orders with respect to $h$, effectivity index \eqref{eq:effti}, and maxima over time of the '
                r'$L^2$ errors.}}',
                rf'\label{{tab:ex0_nu{nu}}}',
                r'\begin{tabular}{llrlrlrrll}', r'\toprule',
                r'pair & $h$ & DoFs & error & ord. & $\eta$ & ord. & $\mathrm{eff}_{ti}$ & '
                r'$\max_t\|\mathbf{E}\|_{L^2}$ & $\max_t\|E_p\|_{L^2}$ \\', r'\midrule']
        prev_pair = None
        for pair, plab, L, m in rows:
            prev = res.get((nu, pair, L - 1), (None,))[0]
            oe = order(prev['error_ti'], m['error_ti']) if prev else np.nan
            oh = order(prev['eta_ti'], m['eta_ti']) if prev else np.nan
            txt.append(f"{pair}  1/{2**L}  {m['dofs']:.0f}  {fmt(m['error_ti'])}  {fmt(oe, '{:.2f}')}  "
                       f"{fmt(m['eta_ti'])}  {fmt(oh, '{:.2f}')}  {fmt(m['eff_ti'], '{:.2f}')}  "
                       f"{fmt(m['L2(u)_max'])}  {fmt(m['L2(p)_max'])}")
            if prev_pair is not None and pair != prev_pair:
                tex.append(r'\addlinespace')
            tex.append(f"{plab if pair != prev_pair else ''} & $1/{2**L}$ & {m['dofs']:.0f} & {tex_num(m['error_ti'])} & "
                       f"{fmt(oe, '{:.2f}')} & {tex_num(m['eta_ti'])} & {fmt(oh, '{:.2f}')} & "
                       f"{fmt(m['eff_ti'], '{:.2f}')} & {tex_num(m['L2(u)_max'])} & {tex_num(m['L2(p)_max'])} \\\\")
            prev_pair = pair
        tex += [r'\bottomrule', r'\end{tabular}', r'\end{table}', '']
        txt.append('')
    if not txt:
        print('smooth_tables: no runs, skipped')
        return
    open(os.path.join(out, 'smooth_tables.tex'), 'w').write('\n'.join(tex))
    open(os.path.join(out, 'smooth_tables.txt'), 'w').write('\n'.join(txt))
    print(f'wrote {out}/smooth_tables.tex/.txt')
    print('\n'.join(txt))


def first_step(root, out):
    starts = [('semidiscrete', 'trapezoidal'), ('backward_euler', 'backward Euler')]
    rows = []
    for L in (4, 5, 6):
        r = [L]
        for s, _ in starts:
            tab = find_first_step(root, L, s)
            r += [(tab['time'][-1], tab['L2(p)'][-1], tab['eta'][-1] / tab['error'][-1]) if tab is not None else None]
        if any(r[1:]):
            rows.append(r)
    if not rows:
        print('smooth_first_step: no runs, skipped')
        return
    t_end = next(x[0] for r in rows for x in r[1:] if x)
    txt = [f'first step, P2/P1, nu = 1e-2, dt = 1e-3, at t = {t_end:g}',
           'h  L2(p) trapezoidal  eff trapezoidal  L2(p) backward Euler  eff backward Euler']
    tex = [r'\begin{table}[t]', r'\centering\small',
           rf'\caption{{Smooth solution, $P_2/P_1$, $\nu=10^{{-2}}$, $\Delta t=10^{{-3}}$: pressure error and '
           rf'effectivity index at $t={t_end:g}$ for the trapezoidal and the backward Euler first step.}}',
           r'\label{tab:ex0_first_step}', r'\begin{tabular}{lllll}', r'\toprule',
           r' & \multicolumn{2}{c}{trapezoidal first step} & \multicolumn{2}{c}{backward Euler first step} \\',
           r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}',
           r'$h$ & $\|E_p\|_{L^2}$ & eff & $\|E_p\|_{L^2}$ & eff \\', r'\midrule']
    for L, a, b in rows:
        cells = [(tex_num(x[1]), fmt(x[2], '{:.2f}')) if x else ('--', '--') for x in (a, b)]
        cellt = [(fmt(x[1]), fmt(x[2], '{:.2f}')) if x else ('--', '--') for x in (a, b)]
        txt.append(f'1/{2**L}  ' + '  '.join(f'{p}  {e}' for p, e in cellt))
        tex.append(f'$1/{2**L}$ & ' + ' & '.join(f'{p} & {e}' for p, e in cells) + r' \\')
    tex += [r'\bottomrule', r'\end{tabular}', r'\end{table}', '']
    open(os.path.join(out, 'smooth_first_step.tex'), 'w').write('\n'.join(tex))
    open(os.path.join(out, 'smooth_first_step.txt'), 'w').write('\n'.join(txt) + '\n')
    print(f'wrote {out}/smooth_first_step.tex/.txt')
    print('\n'.join(txt))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default='.')
    ap.add_argument('--out', default='smooth_figures')
    ap.add_argument('--window', nargs=2, type=float, metavar=('T0', 'T1'), default=None,
                    help='time interval of the time-integrated measures (default: all time steps)')
    ap.add_argument('--times', nargs='+', type=float, default=[1.0, 2.0],
                    help='fixed times of the AAJ27-style figures against the DoFs (default 1 2)')
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    wtext = '' if args.window is None else f' on $[{args.window[0]:g},{args.window[1]:g}]$'
    res = collect(args.root, args.window)
    fig_convergence(res, args.out, wtext)
    fig_effectivity_time(res, args.out)
    fig_parts(res, args.out, ETA_PARTS, 'eta', 'smooth_eta_parts', r'parts of $\eta$' + wtext)
    fig_parts(res, args.out, ERR_PARTS, 'error', 'smooth_error_parts', 'parts of the SPG error' + wtext)
    for t in args.times:
        fig_fixed_time(res, args.out, t)
    tables(res, args.out, wtext)
    first_step(args.root, args.out)


if __name__ == '__main__':
    main()
