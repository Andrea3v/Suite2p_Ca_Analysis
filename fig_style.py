"""Figure standard for the notebook's pooled panels: the matplotlib twin of fig_style.R.

Keep the constants and the palette identical in the two files; the standard itself is
described at the top of fig_style.R. In short: superplots (each session's cells as a
half-violin, the session median as the large marker; x = fetus ordered by age, apex left /
base right), hue = area and lightness = age, Arial 7/6 pt, 0.5 pt axes, every panel
PANEL_W_MM x PANEL_H_MM, files at 1:1 size (SVG with editable text, PDF, PNG) in
<pooled folder>/figures, and no cell excluded by value.

Usage:  import fig_style as fs; fs.init(main_folder, pooled_folder)
        fig, axes = fs.new_figure(n); fs.superplot(axes[0], cells, ...); fs.save(fig, 'name')
"""
import re
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, to_rgb

FONT = 'Arial'
TITLE_PT, TICK_PT, ANNOT_PT = 7, 6, 6     # axis titles, tick labels, annotation above a panel
LINE_PT, TICK_LEN_PT = 0.5, 2
PANEL_W_MM, PANEL_H_MM = 45, 32           # plotting area of every panel
HALF_W, MED_DX = 0.42, 0.13               # half-violin width, median offset (fetus spacing = 1)
MED_PT, MED_EDGE_PT = 4.5, 0.4            # session median marker diameter and outline
VIOLIN_LIGHTEN, VIOLIN_LINE_PT = 0.55, 0.25
PAIR_LINE_PT, PAIR_LINE_COL = 0.4, '#8C8C8C'
CELL_PT, FIT_LINE_PT = 1.5, 0.75
ANNOT_COL = '#404040'
AREAS = ('apex', 'base')
AREA_MARKER = {'apex': 'o', 'base': 's'}
# a square of the same area as the circle, as R's shape 22 next to shape 21
AREA_MARKER_AREA = {'apex': 1.0, 'base': np.pi / 4}
# matplotlib Oranges / Blues sampled at 45-95 % (the light ends are too pale on white)
AGE_RAMP = {
    'apex': ['#fd9a4e', '#fc8937', '#f67723', '#ee6511', '#e25508', '#d34601', '#b93d02', '#a13403', '#8e2d04'],
    'base': ['#7fb9da', '#66abd4', '#529dcc', '#3e8ec4', '#2e7ebc', '#1e6db2', '#125da6', '#084d96', '#083c7d'],
}
AGE_CMAP = {loc: LinearSegmentedColormap.from_list(f'age_{loc}', c, N=256) for loc, c in AGE_RAMP.items()}
MARGIN_MM = dict(left=15, right=3, bottom=10, top=9)   # around each panel in a saved file
MM = 1 / 25.4

RC = {
    'font.family': FONT, 'font.size': TITLE_PT, 'svg.fonttype': 'none', 'pdf.fonttype': 42,
    'axes.linewidth': LINE_PT, 'axes.labelsize': TITLE_PT, 'axes.titlesize': TITLE_PT,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.labelpad': 2,
    'xtick.labelsize': TICK_PT, 'ytick.labelsize': TICK_PT,
    'xtick.major.width': LINE_PT, 'ytick.major.width': LINE_PT,
    'xtick.major.size': TICK_LEN_PT, 'ytick.major.size': TICK_LEN_PT,
    'xtick.minor.size': 0, 'ytick.minor.size': 0,
    'xtick.direction': 'out', 'ytick.direction': 'out', 'xtick.major.pad': 2, 'ytick.major.pad': 2,
    'figure.facecolor': 'white', 'savefig.facecolor': 'white',
}

S = {}   # session layout, set by init()


def init(main_folder, pooled_folder):
    """Sessions (folders with an analysis run) -> fetus positions, colours, age scale, out_dir."""
    months = ['jan', 'feb', 'mar', 'apr', 'may', 'jun', 'jul', 'aug', 'sep', 'oct', 'nov', 'dec']
    rows = []
    for p in sorted(Path(main_folder).iterdir()):
        s = p.name
        if not (p.is_dir() and re.match(r'^[wW][0-9.]+_(apex|base)_', s)):
            continue
        if not any(q.is_dir() and q.name.endswith('_Suite2p_Analysis') for q in p.iterdir()):
            continue
        tok = re.search(r'[a-z]+[0-9]+_[0-9]{4}$', s.lower()).group(0)
        age = float(re.match(r'^[wW]([0-9]+(\.[0-9]+)?)', s).group(1))
        date = (int(tok[-4:]) * 10000 + (months.index(re.match('[a-z]+', tok).group(0)[:3]) + 1) * 100
                + int(re.search(r'([0-9]+)_', tok).group(1)))
        rows.append(dict(session=s, location=re.search(r'_(apex|base)_', s).group(1), age_num=age,
                         fetus=f'w{age:g}_{tok}', date=date))
    ses = pd.DataFrame(rows)
    fet = (ses[['fetus', 'age_num', 'date']].drop_duplicates()
           .sort_values(['age_num', 'date']).reset_index(drop=True))
    fet['x'] = np.arange(1, len(fet) + 1)
    fet['label'] = fet['age_num'].map(lambda a: f'{a:.1f}')
    S['age_range'] = (float(ses['age_num'].min()), float(ses['age_num'].max()))
    ses = ses.merge(fet[['fetus', 'x']], on='fetus')
    ses['side'] = np.where(ses['location'] == 'apex', -1, 1)
    ses['colour'] = [age_color(l, a) for l, a in zip(ses['location'], ses['age_num'])]
    S.update(sessions=ses.set_index('session'), fetuses=fet,
             out_dir=Path(pooled_folder) / 'figures')
    S['out_dir'].mkdir(parents=True, exist_ok=True)
    return ses


def age_color(loc, week):
    """RGB of an area at an age (weeks); grey if either is unknown."""
    if loc not in AGE_CMAP or week is None or pd.isna(week) or 'age_range' not in S:
        return (0.6, 0.6, 0.6)
    lo, hi = S['age_range']
    f = 0.5 if hi == lo else float(np.clip((week - lo) / (hi - lo), 0, 1))
    return tuple(AGE_CMAP[loc](f)[:3])


def lighten(c, f):
    c = np.asarray(to_rgb(c))
    return tuple(c + (1 - c) * f)


def new_figure(n=1, ncol=None, panel_mm=(PANEL_W_MM, PANEL_H_MM), margin_mm=None):
    """Figure with n panels of exactly panel_mm, laid out in rows of ncol, each panel with
    the same margins around it (so every saved panel has the same axes geometry)."""
    m = dict(MARGIN_MM, **(margin_mm or {}))
    ncol = ncol or n
    nrow = int(np.ceil(n / ncol))
    cw, ch = m['left'] + panel_mm[0] + m['right'], m['top'] + panel_mm[1] + m['bottom']
    with mpl.rc_context(RC):
        fig = plt.figure(figsize=(ncol * cw * MM, nrow * ch * MM))
        axes = []
        for i in range(n):
            r, c = divmod(i, ncol)
            axes.append(fig.add_axes([(c * cw + m['left']) / (ncol * cw),
                                      1 - (r * ch + m['top'] + panel_mm[1]) / (nrow * ch),
                                      panel_mm[0] / (ncol * cw), panel_mm[1] / (nrow * ch)]))
    return fig, axes


def style_axes(ax):
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    for sp in ('bottom', 'left'):
        ax.spines[sp].set_linewidth(LINE_PT)
        ax.spines[sp].set_color('black')
    ax.tick_params(which='major', width=LINE_PT, length=TICK_LEN_PT, labelsize=TICK_PT, pad=2,
                   direction='out', colors='black')
    ax.tick_params(which='minor', length=0)
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_fontfamily(FONT)
    ax.xaxis.label.set_fontsize(TITLE_PT)
    ax.yaxis.label.set_fontsize(TITLE_PT)
    ax.set_facecolor('white')


def annotate(ax, text, y=1.04):
    """Stats text above the panel (R: the plot subtitle)."""
    if text:
        ax.text(0, y, text, transform=ax.transAxes, ha='left', va='bottom', fontsize=ANNOT_PT,
                color=ANNOT_COL, fontfamily=FONT, linespacing=1.15)


def _bw_nrd0(v):
    """R's bw.nrd0."""
    hi = np.std(v, ddof=1)
    lo = min(hi, np.subtract(*np.percentile(v, [75, 25])) / 1.34)
    if not lo > 0:
        lo = hi or abs(v[0]) or 1.0
    return 0.9 * lo * len(v) ** -0.2


def _half_violin(v):
    """(y grid, width 0..1) of a Gaussian KDE cut at the data range, as R's density(from, to)."""
    grid = np.linspace(v.min(), v.max(), 128)
    bw = _bw_nrd0(v)
    dens = np.exp(-0.5 * ((grid[:, None] - v[None, :]) / bw) ** 2).sum(axis=1)
    return grid, dens / dens.max()


def scatter_median(ax, x, y, loc, color, size_pt=MED_PT, zorder=4):
    ax.scatter(x, y, s=size_pt ** 2 * AREA_MARKER_AREA[loc], marker=AREA_MARKER[loc], facecolor=color,
               edgecolor='black', linewidths=MED_EDGE_PT, zorder=zorder, clip_on=False)


def superplot(ax, cells=None, sessions=None, ylabel='', label='', log_y=False, percent=False,
              zero_line=False):
    """cells: DataFrame (session, value), one row per cell, or None for a session-level metric;
    sessions: (session, value) -- the session medians of `cells` if None."""
    ses = S['sessions']
    if cells is not None:
        cells = cells[np.isfinite(cells['value']) & cells['session'].isin(ses.index)]
        if log_y:
            cells = cells[cells['value'] > 0]
        if sessions is None:
            sessions = cells.groupby('session', as_index=False)['value'].median()
    sessions = sessions[np.isfinite(sessions['value'])].join(ses, on='session', how='inner')
    sessions['xm'] = sessions['x'] + sessions['side'] * MED_DX
    if zero_line:
        ax.axhline(0, color='#B3B3B3', lw=0.4, ls=(0, (2, 2)), zorder=1)
    if cells is not None:
        for s, g in cells.groupby('session'):
            v = g['value'].to_numpy(float)
            v = np.log10(v) if log_y else v
            if len(v) < 3 or np.ptp(v) == 0:
                continue
            y, w = _half_violin(v)
            y = 10 ** y if log_y else y
            si = ses.loc[s]
            xs = np.r_[si['x'], si['x'] + si['side'] * w * HALF_W, si['x']]
            ys = np.r_[y[0], y, y[-1]]
            ax.fill(xs, ys, facecolor=lighten(si['colour'], VIOLIN_LIGHTEN), edgecolor=si['colour'],
                    lw=VIOLIN_LINE_PT, zorder=2)
    for _, g in sessions.groupby('fetus'):
        if len(g) == 2:
            g = g.sort_values('xm')
            ax.plot(g['xm'], g['value'], color=PAIR_LINE_COL, lw=PAIR_LINE_PT, zorder=3)
    for r in sessions.itertuples():
        scatter_median(ax, r.xm, r.value, r.location, r.colour)
    fet = S['fetuses']
    ax.set_xticks(fet['x'], fet['label'])
    ax.set_xlim(0.5, fet['x'].max() + 0.5)
    if log_y:
        set_log(ax, 'y')
    elif percent:
        ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0, decimals=0))
    ax.set_xlabel('Age (weeks)', fontfamily=FONT)
    ax.set_ylabel(ylabel, fontfamily=FONT)
    style_axes(ax)
    annotate(ax, label)
    return sessions


def set_log(ax, which='y'):
    """Log axis with plain-number ticks at 1-3-10 (only 1-10 over more than 2.5 decades)."""
    (ax.set_yscale if which == 'y' else ax.set_xscale)('log')
    axis = ax.yaxis if which == 'y' else ax.xaxis
    lo, hi = ax.get_ylim() if which == 'y' else ax.get_xlim()
    axis.set_major_locator(mpl.ticker.LogLocator(subs=(1, 3) if np.log10(hi / lo) <= 2.5 else (1,)))
    axis.set_major_formatter(mpl.ticker.FormatStrFormatter('%g'))
    axis.set_minor_locator(mpl.ticker.NullLocator())


def p_text(p):
    if p is None or pd.isna(p):
        return 'p = NA'
    return 'p < 0.001' if p < 0.001 else f'p = {p:.3f}'


def save(fig, name, formats=('svg', 'pdf', 'png'), out_dir=None):
    """Writes <name>.<fmt> at the figure's exact size (no tight bbox: the axes geometry is fixed)."""
    out_dir = Path(out_dir or S['out_dir'])
    with mpl.rc_context(RC):
        for fmt in formats:
            fig.savefig(out_dir / f'{name}.{fmt}', format=fmt, dpi=300)
    w, h = fig.get_size_inches() / MM
    print(f'Saved -> {out_dir / name}.{{{",".join(formats)}}} ({w:.0f} x {h:.0f} mm)')
