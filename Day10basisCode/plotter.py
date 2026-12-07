"""
femplot -- matplotlib replacements for the MATLAB plotting in processor.f90.

The Fortran code (processor.f90) writes, for every plot call, a MATLAB data
file holding the arrays X, IX and a result vector, plus a MATLAB script that
plots them. This module reads the *data* files directly and reproduces the
plots with matplotlib, so MATLAB is not needed.

    Fortran routine      data file                         python function
    ----------------     -------------------------------   ----------------
    plotmatlabdef        <name>_plotdeformed_data####.m     plot_deformed
    plotmatlabeval       <name>_plotelements_data_####.m    plot_elements
    plotmatlabevec       <name>_plotvector_data####.m       plot_vector
    plotmatlabeig        <name>_ploteig_data_####.m         plot_eigenmode
    plotmatlabscalar     <name>_plotscalar_data####.m       plot_scalar

Command line (data file or MATLAB script file both accepted):

    python femplot.py example1_plotdeformed_data0001.m
    python femplot.py example1_plot*_data*.m --save      # write PNGs, no window
    python femplot.py ex_ploteig_0001.m --saveanim       # eigenmode -> GIF
    python femplot.py test2c_plotdeformed_0001.m --scale 50

From Python:

    import femplot as fp
    d = fp.read_data('example1_plotdeformed_data0001.m')
    fp.plot_deformed(d['X'], d['IXQ'], d['IXL'], d['D'], title='Deformed')
    fp.show()

The data files hold the topology split by element type:
IXQ = 4-node quads (PLANE42 / PLANE42RECT / PLANE55 / Stokes), one row per element,
IXL = 2-node trusses (LINK1), one row per element. Mixed LINK1 + PLANE42 models are
supported. Old files with a single IX matrix are still read: rows whose 3rd/4th node
are 0 are trusses, otherwise quads. Node numbers are 1-based.

Element results come as plotvalQ / plotvalL (one value per quad / per link, in the
same order as IXQ / IXL).
"""

# This file was generated based on the FEM Code of Casper Schousboe Andreasen, 2026
# with help from Claude.
# Version 0.9 (modified: mixed LINK1 + PLANE42 support)
# Please report bugs or suggestions to csan@dtu.dk

__version__ = '0.9'

import argparse
import glob
import os
import re
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import Normalize
from matplotlib.tri import Triangulation

__all__ = ['read_data', 'read_script_params', 'plot_deformed',
           'plot_elements', 'plot_vector', 'plot_eigenmode', 'plot_scalar',
           'plot_file', 'show']

# --------------------------------------------------------------------------
# Reading the Fortran/MATLAB output
# --------------------------------------------------------------------------

_BLOCK = re.compile(r'(\w+)\s*=\s*\[(.*?)\];', re.S)


def read_data(path):
    """Read a MATLAB data file written by processor.f90.

    Returns a dict of numpy arrays, e.g. {'X': (nn,2), 'IXQ': (nq,4), 'IXL': (nl,2),
    'D': (neqn,)}. IXQ/IXL are int arrays (1-based). Column vectors (D, T,
    plotvalQ, plotvalL) are returned 1-D. Old single-matrix files (IX, plotval)
    are converted to the IXQ/IXL (plotvalQ/plotvalL) form.
    """
    with open(path) as f:
        text = f.read()
    out = {}
    for name, body in _BLOCK.findall(text):
        rows = [r.split() for r in body.strip().splitlines() if r.strip()]
        arr = np.array(rows, dtype=float) if rows else np.zeros((0,))
        if arr.ndim == 2 and arr.shape[1] == 1:
            arr = arr[:, 0]
        if name == 'IXQ':
            arr = arr.reshape(-1, 4).astype(int)
        elif name == 'IXL':
            arr = arr.reshape(-1, 2).astype(int)
        elif name == 'IX':
            arr = np.atleast_2d(arr).astype(int)
        out[name] = arr
    return _split_old_format(out)


def _split_old_format(d):
    """Convert old single-type files (IX, plotval) to IXQ/IXL (plotvalQ/plotvalL)."""
    if 'IX' in d and 'IXQ' not in d:
        IX = d.pop('IX')
        if IX.shape[1] < 3 or np.all(IX[:, 2:] == 0):
            d['IXL'] = IX[:, :2]
            d['IXQ'] = np.zeros((0, 4), dtype=int)
            if 'plotval' in d:
                d['plotvalL'] = d.pop('plotval')
                d['plotvalQ'] = np.zeros(0)
        else:
            d['IXQ'] = IX[:, :4]
            d['IXL'] = np.zeros((0, 2), dtype=int)
            if 'plotval' in d:
                d['plotvalQ'] = d.pop('plotval')
                d['plotvalL'] = np.zeros(0)
    d.setdefault('IXQ', np.zeros((0, 4), dtype=int))
    d.setdefault('IXL', np.zeros((0, 2), dtype=int))
    return d


def read_script_params(path):
    """Pull title and scalar parameters (freq, timeint, timetot, scale_vec)
    out of a generated MATLAB script. Missing values are simply absent."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path) as f:
        text = f.read()
    m = re.search(r"'Name'\s*,\s*'([^']*)'", text) or \
        re.search(r"title\(\s*'([^']*)'", text)
    if m:
        out['title'] = m.group(1).strip()
    for key in ('freq', 'timeint', 'timetot', 'scale_vec'):
        m = re.search(r'\b%s\s*=\s*([-+0-9.eEdD]+)\s*;' % key, text)
        if m:
            out[key] = float(m.group(1).replace('d', 'e').replace('D', 'e'))
    return out


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

def _nodal_disp(X, D):
    """Split a global dof vector into nodal (ux, uy). Works for 2 dof/node
    (structural) and 3 dof/node (Stokes: u, v, p)."""
    ndof = D.size // X.shape[0]
    if ndof < 2 or ndof * X.shape[0] != D.size:
        raise ValueError('D has %d entries, not a multiple (>=2) of %d nodes'
                         % (D.size, X.shape[0]))
    return np.column_stack((D[0::ndof], D[1::ndof]))


def _xy(X, IX):
    """Element node coordinates, shape (nel, nnode, 2). IX is 1-based."""
    return X[:, :2][IX - 1]


def _edges(X, IXQ, IXL):
    """All element outlines as line segments: closed polylines for quads,
    one segment per bar for links."""
    segs = [np.vstack((p, p[:1])) for p in _xy(X, IXQ)]
    segs += list(_xy(X, IXL))
    return segs


def _draw_mesh(ax, X, IXQ, IXL, facecolor=(1, 1, 0), color='b', linecolor=None,
               **kw):
    """Draw the mesh: yellow patches for quads, blue lines for trusses
    (same defaults as the MATLAB scripts). Returns (quad_coll, link_coll);
    an entry is None if there are no elements of that type."""
    qc = lc = None
    if len(IXQ):
        qc = PolyCollection(_xy(X, IXQ), facecolors=facecolor, edgecolors='k',
                            linewidths=0.5, **kw)
        ax.add_collection(qc)
    if len(IXL):
        lc = LineCollection(_xy(X, IXL), colors=linecolor or color,
                            linewidths=1.5, **kw)
        ax.add_collection(lc)
    return qc, lc


def _finish(ax, title=None):
    ax.set_aspect('equal')
    ax.autoscale_view()
    ax.set_axis_off()
    if title:
        ax.set_title(title)


def _new_fig(title):
    fig = plt.figure(facecolor='w')
    if title:
        try:
            fig.canvas.manager.set_window_title(title)
        except AttributeError:  # non-interactive backends
            pass
    return fig


# --------------------------------------------------------------------------
# Plot functions (one per Fortran routine)
# --------------------------------------------------------------------------

def plot_deformed(X, IXQ, IXL, D, title='', scale=1.0):
    """Undeformed (top) and deformed (bottom) structure.  [plotmatlabdef]

    scale -- displacement magnification (1 = true scale, as in MATLAB).
    """
    Xd = X[:, :2] + scale * _nodal_disp(X, D)
    fig = _new_fig(title)
    ax1 = fig.add_subplot(2, 1, 1)
    ax2 = fig.add_subplot(2, 1, 2, sharex=ax1, sharey=ax1)
    _draw_mesh(ax1, X, IXQ, IXL)
    _draw_mesh(ax2, Xd, IXQ, IXL)
    _finish(ax1, 'Undeformed')
    _finish(ax2, 'Deformed' if scale == 1 else 'Deformed (x%g)' % scale)
    # common limits so the two panels are directly comparable
    allxy = np.vstack((X[:, :2], Xd))
    pad = 0.05 * np.ptp(allxy, axis=0).max()
    ax1.set_xlim(allxy[:, 0].min() - pad, allxy[:, 0].max() + pad)
    ax1.set_ylim(allxy[:, 1].min() - pad, allxy[:, 1].max() + pad)
    return fig


def plot_elements(X, IXQ, IXL, plotvalQ, plotvalL, title='', cmap='jet'):
    """Constant value per element, coloured with a colorbar (one common
    colour scale for quads and links).  [plotmatlabeval]"""
    plotvalQ = np.asarray(plotvalQ, dtype=float).ravel()
    plotvalL = np.asarray(plotvalL, dtype=float).ravel()
    allv = np.concatenate((plotvalQ, plotvalL))
    vmin, vmax = allv.min(), allv.max()
    if vmin == vmax:  # constant field: avoid a degenerate colour range
        vmin, vmax = vmin - 0.5, vmax + 0.5
    fig = _new_fig(title)
    ax = fig.add_subplot(1, 1, 1)
    if len(IXQ):
        qc = PolyCollection(_xy(X, IXQ), cmap=cmap, edgecolors='k', linewidths=0.5)
        qc.set_array(plotvalQ)
        qc.set_clim(vmin, vmax)
        ax.add_collection(qc)
    if len(IXL):
        lc = LineCollection(_xy(X, IXL), cmap=cmap, linewidths=2)
        lc.set_array(plotvalL)
        lc.set_clim(vmin, vmax)
        ax.add_collection(lc)
    sm = plt.cm.ScalarMappable(norm=Normalize(vmin, vmax), cmap=cmap)
    fig.colorbar(sm, ax=ax)
    _finish(ax, title)
    return fig


def plot_vector(X, IXQ, IXL, vect, title='', scale_vec=1.0, head_scale=0.5):
    """Principal-stress crosses at element centres (quad elements only; links
    are drawn as grey lines).  [plotmatlabevec]

    vect -- (nq,3): sigma_1, sigma_2, angle [rad], one row per quad element.
    Blue = tension, red = compression. Arrow length is |sigma|/scal with
    scal chosen so the largest arrow is clmax/sqrt(10) * scale_vec, where
    clmax is the largest element extent (same as the MATLAB script).
    The direction follows the MATLAB convention: (cos(-angle), sin(-angle)).
    head_scale -- arrowhead size relative to matplotlib's default (1 = default).
    """
    if len(IXQ) == 0:
        raise ValueError('no plane elements: cannot do vector plot of truss structure')
    vect = np.atleast_2d(vect)
    xy = _xy(X, IXQ)                               # (nq,4,2)
    ext = xy.max(axis=1) - xy.min(axis=1)          # element extent in x,y
    clmax = ext.max()
    scal = np.abs(vect[:, :2]).max() * np.sqrt(10) / clmax / scale_vec
    xc = xy.mean(axis=1)

    fig = _new_fig(title)
    ax = fig.add_subplot(1, 1, 1)
    _draw_mesh(ax, X, IXQ, IXL, facecolor='w', linecolor='0.6')
    th = -vect[:, 2]
    dirs = (np.column_stack((np.cos(th), np.sin(th))),
            np.column_stack((np.cos(th + np.pi / 2), np.sin(th + np.pi / 2))))
    for k in range(2):
        L = np.abs(vect[:, k]) / scal
        col = np.where(vect[:, k] < 0, 'r', 'b')
        for sgn in (1, -1):
            u = sgn * L * dirs[k][:, 0]
            v = sgn * L * dirs[k][:, 1]
            ax.quiver(xc[:, 0], xc[:, 1], u, v, color=col,
                      angles='xy', scale_units='xy', scale=1, width=0.003,
                      headwidth=3 * head_scale, headlength=5 * head_scale,
                      headaxislength=4.5 * head_scale)
    _finish(ax, title)
    return fig


def plot_eigenmode(X, IXQ, IXL, D, freq, timetot, timeint, title='', save=None,
                   animate=True):
    """Animated eigenmode: X + sin(freq*t)*D for t in 0:timeint:timetot.
    [plotmatlabeig]

    Returns (fig, anim). Keep a reference to anim or it stops animating.
    save    -- optional filename (.gif or .mp4) to write the animation to.
    animate -- False: no animation, draw the mode shape at peak amplitude
               (sin = 1) over the undeformed mesh in grey; anim is None.
    """
    U = _nodal_disp(X, D)
    times = np.arange(0.0, timetot + 0.5 * timeint, timeint)
    # fixed window: geometry +/- 1.05 * max displacement (as in MATLAB)
    dmax = np.abs(U).max(axis=0) * 1.05
    lo = X[:, :2].min(axis=0) - dmax
    hi = X[:, :2].max(axis=0) + dmax

    fig = _new_fig(title)
    ax = fig.add_subplot(1, 1, 1)
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_aspect('equal')
    ax.set_axis_off()
    ax.set_title(title)

    if not animate:
        _draw_mesh(ax, X[:, :2] + U, IXQ, IXL)
        # undeformed reference mesh on top, grey dashed
        ax.add_collection(LineCollection(
            _edges(X, IXQ, IXL), colors='0.4', linewidths=0.8,
            linestyles='--', zorder=3))
        return fig, None

    qc, lc = _draw_mesh(ax, X, IXQ, IXL)

    def update(i):
        xyn = X[:, :2] + np.sin(freq * times[i]) * U
        artists = []
        if qc is not None:
            qc.set_verts(xyn[IXQ - 1])
            artists.append(qc)
        if lc is not None:
            lc.set_segments(xyn[IXL - 1])
            artists.append(lc)
        return tuple(artists)

    anim = FuncAnimation(fig, update, frames=len(times), interval=10,
                         blit=False, repeat=True)
    if save:
        anim.save(save, fps=30)
    return fig, anim


def plot_scalar(X, IXQ, IXL, T, title='', cmap='parula', shading='gouraud'):
    """Nodal scalar field (e.g. temperature, pressure), interpolated over
    each element.  [plotmatlabscalar]

    Quads are split into two triangles for matplotlib's tripcolor;
    shading='gouraud' mimics MATLAB patch() with per-vertex colours.
    Links are coloured by the mean of their two nodal values.
    """
    T = np.asarray(T, dtype=float).ravel()
    if cmap == 'parula':  # MATLAB default; closest matplotlib built-in
        cmap = 'viridis'
    fig = _new_fig(title)
    ax = fig.add_subplot(1, 1, 1)
    vmin, vmax = T.min(), T.max()
    if vmin == vmax:
        vmin, vmax = vmin - 0.5, vmax + 0.5
    if len(IXQ):
        nodes = IXQ - 1
        tris = np.vstack((nodes[:, [0, 1, 2]], nodes[:, [0, 2, 3]]))
        tri = Triangulation(X[:, 0], X[:, 1], tris)
        ax.tripcolor(tri, T, cmap=cmap, shading=shading, vmin=vmin, vmax=vmax)
        ax.add_collection(PolyCollection(_xy(X, IXQ), facecolors='none',
                                         edgecolors='k', linewidths=0.5))
    if len(IXL):
        coll = LineCollection(_xy(X, IXL), cmap=cmap, linewidths=2)
        coll.set_array(T[IXL - 1].mean(axis=1))
        coll.set_clim(vmin, vmax)
        ax.add_collection(coll)
    sm = plt.cm.ScalarMappable(norm=Normalize(vmin, vmax), cmap=cmap)
    fig.colorbar(sm, ax=ax)
    _finish(ax, title)
    return fig


def show():
    plt.show()


# --------------------------------------------------------------------------
# File dispatch / command line
# --------------------------------------------------------------------------

_NAME = re.compile(r'^(?P<base>.*)_plot(?P<kind>deformed|elements|vector|eig|scalar)'
                   r'_(?:data_?)?(?P<num>\d{4})\.m$')


def _companions(path):
    """Given either the data file or the script file, return
    (kind, data_path, script_path)."""
    d, f = os.path.split(path)
    m = _NAME.match(f)
    if not m:
        raise ValueError('not a processor.f90 plot file: %s' % path)
    base, kind, num = m.group('base', 'kind', 'num')
    script = os.path.join(d, '%s_plot%s_%s.m' % (base, kind, num))
    data = glob.glob(os.path.join(d, '%s_plot%s_data*%s.m' % (base, kind, num)))
    if not data:
        raise FileNotFoundError('no data file found for %s' % path)
    return kind, data[0], script


def plot_file(path, scale=1.0, save=None, save_anim=None):
    """Plot one processor.f90 output (data or script file). Returns the
    figure (and keeps eigenmode animations alive on the figure).

    save      -- PNG filename. For eigenmodes this is the static peak mode shape.
    save_anim -- eigenmodes only: GIF/MP4 filename for the animation.
    """
    kind, data_path, script_path = _companions(path)
    d = read_data(data_path)
    p = read_script_params(script_path)
    title = p.get('title', '')
    X, IXQ, IXL = d['X'], d['IXQ'], d['IXL']
    bad = [k for k, v in d.items() if not np.all(np.isfinite(v))]
    if bad:
        raise ValueError('%s: non-finite values (NaN/Inf) in %s'
                         % (os.path.basename(data_path), ', '.join(bad)))
    if kind == 'deformed':
        fig = plot_deformed(X, IXQ, IXL, d['D'], title, scale=scale)
    elif kind == 'elements':
        fig = plot_elements(X, IXQ, IXL, d.get('plotvalQ', np.zeros(0)),
                            d.get('plotvalL', np.zeros(0)), title)
    elif kind == 'vector':
        fig = plot_vector(X, IXQ, IXL, d['vect'], title,
                          scale_vec=p.get('scale_vec', 1.0))
    elif kind == 'scalar':
        fig = plot_scalar(X, IXQ, IXL, d['T'], title)
    elif kind == 'eig':
        args = (X, IXQ, IXL, d['D'], p['freq'], p['timetot'], p['timeint'], title)
        if save_anim:
            fig, anim = plot_eigenmode(*args, save=save_anim)
            print('wrote', save_anim)
            if save:
                plt.close(fig)
        if save or not save_anim:
            # interactive: animate; saving a PNG: static peak mode shape
            fig, anim = plot_eigenmode(*args, animate=not save)
        fig._femplot_anim = anim
    if save:
        fig.savefig(save, dpi=150, bbox_inches='tight')
        print('wrote', save)
    return fig


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('files', nargs='+',
                    help='*_plot*_data*.m or *_plot*_####.m files from processor.f90')
    ap.add_argument('--scale', type=float, default=1.0,
                    help='displacement magnification for deformed plots')
    ap.add_argument('--save', action='store_true',
                    help='save a PNG next to each input instead of opening '
                         'windows (eigenmodes: peak mode shape)')
    ap.add_argument('--saveanim', action='store_true',
                    help='save eigenmode animations as GIF next to each input '
                         'instead of opening windows; other plot types are '
                         'skipped unless --save is also given')
    a = ap.parse_args(argv)
    batch = a.save or a.saveanim

    # a data file and its script refer to the same plot: plot it once
    seen, todo = set(), []
    for f in a.files:
        try:
            key = _companions(f)[1]
        except (ValueError, FileNotFoundError) as err:
            print('skipped:', err, file=sys.stderr)
            continue
        if key not in seen:
            seen.add(key)
            todo.append(f)

    for f in todo:
        kind, data_path, _ = _companions(f)
        if batch and not a.save and kind != 'eig':
            continue
        stem = re.sub(r'_data_?', '_', os.path.splitext(data_path)[0])
        out = stem + '.png' if a.save else None
        anim_out = stem + '.gif' if a.saveanim and kind == 'eig' else None
        try:
            plot_file(f, scale=a.scale, save=out, save_anim=anim_out)
        except (ValueError, KeyError, FileNotFoundError) as err:
            print('skipped:', err, file=sys.stderr)
        if batch:
            plt.close('all')
    if not batch:
        show()


if __name__ == '__main__':
    sys.exit(main())