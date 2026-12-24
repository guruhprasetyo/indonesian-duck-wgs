"""Python port of the TreeMix plot_tree() used by the pipeline (r/treemix_plot_functions.R), so the
graph can be drawn on a matplotlib axis with coloured population labels.
Coordinates follow the R code: y from tip counts, x from cumulative drift, migration vertices placed
along their branch by the edge fraction; branch length = length * weight (as in the R helper).
"""
import gzip
import numpy as np


def _read(path):
    with gzip.open(path, 'rt') as h:
        return [l.split() for l in h if l.strip()]


def _i(x):
    return -1 if x in ('NA', 'nan') else int(x)


def _fl(x):
    return 0.0 if x in ('NA', 'nan') else float(x)


def load(stem):
    V = {}
    for f in _read(f'{stem}.vertices.gz'):
        V[int(f[0])] = dict(id=int(f[0]), name=f[1], root=f[2] == 'ROOT', mig=f[3] == 'MIG', tip=f[4] == 'TIP',
                            parent=_i(f[5]), c1=_i(f[6]), n1=_fl(f[7]), c2=_i(f[8]), n2=_fl(f[9]),
                            x=None, y=None, ymin=None, ymax=None)
    E = [dict(a=int(f[0]), b=int(f[1]), len=float(f[2]) * float(f[3]), w=float(f[3]), mig=f[4] == 'MIG',
              frac=float(f[5]) if f[5] not in ('nan', 'NaN', '-nan') else 0.0) for f in _read(f'{stem}.edges.gz')]
    se_rows = _read(f'{stem}.covse.gz')
    try:
        vals = np.array([[float(x) for x in r[1:]] for r in se_rows[1:]])
        mse = float(vals.mean())
    except ValueError:
        mse = 0.0
    _set_y(V); _set_x(V, E); _set_mig(V, E)
    return V, E, mse


def _f(v):
    return v['n1'] / (v['n1'] + v['n2']) if (v['n1'] + v['n2']) else 0.5


def _set_y(V):
    r = next(v for v in V.values() if v['root'])
    y = _f(r); r.update(y=1 - y, ymin=0, ymax=1)
    a, b = V[r['c1']], V[r['c2']]
    a.update(ymin=1 - y, ymax=1, y=1 - _f(a) * y)
    b.update(ymin=0, ymax=1 - y, y=(1 - y) - _f(b) * (1 - y))

    def setv(v):
        if v['y'] is not None:
            return
        p = V[v['parent']]
        if p['y'] is None:
            setv(p)
        f = _f(v)
        if p['c1'] == v['id']:
            v.update(ymin=p['y'], ymax=p['ymax'], y=p['ymax'] - f * (p['ymax'] - p['y']))
            if v['tip']:
                v['y'] = (p['y'] + p['ymax']) / 2
        else:
            v.update(ymin=p['ymin'], ymax=p['y'], y=p['y'] - f * (p['y'] - p['ymin']))
            if v['tip']:
                v['y'] = (p['ymin'] + p['y']) / 2
    for v in list(V.values()):
        setv(v)


def _edge_len(E, a, b):
    return [e['len'] for e in E if e['a'] == a and e['b'] == b]


def _dist_to_nmig(V, E, n1, n2):
    d = _edge_len(E, n1, n2)[0]
    while V[n2]['mig']:
        nxt = next(e for e in E if e['a'] == n2 and not e['mig'])
        d += nxt['len']; n2 = nxt['b']
    return d


def _child_len(V, E, parent, child, second_first):
    L = _edge_len(E, parent, child)
    if L:
        return max(L[0], 0)
    out = [e for e in E if e['a'] == parent]
    c = out[1]['b'] if second_first else out[0]['b']
    if not V[c]['mig']:
        c = out[0]['b'] if second_first else out[1]['b']
    return max(_dist_to_nmig(V, E, parent, c), 0)


def _set_x(V, E):
    r = next(v for v in V.values() if v['root'])
    r['x'] = 0
    V[r['c1']]['x'] = _child_len(V, E, r['id'], r['c1'], False)
    V[r['c2']]['x'] = _child_len(V, E, r['id'], r['c2'], True)

    def setv(v):
        if v['x'] is not None:
            return
        p = V[v['parent']]
        if p['x'] is None:
            setv(p)
        v['x'] = p['x'] + _child_len(V, E, p['id'], v['id'], True)
    for v in list(V.values()):
        setv(v)


def _set_mig(V, E):
    for v in V.values():
        if v['mig']:
            p, c = V[v['parent']], V[v['c1']]
            mf = next((e['frac'] for e in E if e['a'] == v['id']), 0.0)
            v['y'] = p['y'] + (c['y'] - p['y']) * mf
            v['x'] = p['x'] + (c['x'] - p['x']) * mf


def draw(ax, stem, name=lambda s: s, color=lambda s: '#111', bold=lambda s: False, fontsize=6.5, lw=1.2,
         cmap='YlOrRd'):
    import matplotlib
    V, E, mse = load(stem)
    cmapf = matplotlib.colormaps[cmap]
    migw = [e['w'] for e in E if e['mig']]
    wmax = 0.5 if not migw or max(migw) <= 0.5 else 1.0
    for e in E:
        a, b = V[e['a']], V[e['b']]
        if e['mig']:
            ax.annotate('', xy=(b['x'], b['y']), xytext=(a['x'], a['y']),
                        arrowprops=dict(arrowstyle='-|>', color=cmapf(0.25 + 0.75 * min(e['w'] / wmax, 1)),
                                        lw=lw + 0.4, mutation_scale=8, shrinkA=0, shrinkB=0), zorder=3)
        else:
            ax.plot([a['x'], b['x']], [a['y'], b['y']], color='#222', lw=lw, solid_capstyle='round', zorder=2)
    xmax = max(v['x'] for v in V.values())
    for v in V.values():
        if v['tip']:
            ax.text(v['x'] + 0.01 * xmax, v['y'], name(v['name']), color=color(v['name']), fontsize=fontsize,
                    va='center', ha='left', fontweight='bold' if bold(v['name']) else 'normal', zorder=5,
                    bbox=dict(boxstyle='round,pad=0.12', fc='white', ec='none', alpha=0.9))
    ax.set_ylim(-0.04, 1.04); ax.set_xlim(0, xmax * 1.28)
    ax.set_yticks([])
    for sp in ('top', 'right', 'left'):
        ax.spines[sp].set_visible(False)
    ax.set_xlabel('Drift parameter')
    if mse > 0:   # 10 s.e. scale bar
        x0 = xmax * 1.25 - 10 * mse
        ax.plot([x0, x0 + 10 * mse], [0.0, 0.0], color='k', lw=0.8)
        ax.text(x0, 0.025, '10 s.e.', fontsize=fontsize - 1, va='bottom')
    return wmax, [e['w'] for e in E if e['mig']]
