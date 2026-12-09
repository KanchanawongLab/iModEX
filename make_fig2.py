# Authors: LI HANGFENG, WANG WEI
"""Regenerate manuscript Fig. 2 from the forward models in this package.

Conditions (identical for all methods):
  scalar pupil (propagation-kernel index 1.52, NA 1.33, 640/670 nm), 21 x 21
  pixels of 71.11 nm, emitter at x = y = 0, excitation phase origin 0,
  N_ph = 1000 detected signal photons per molecule and a background of B photons
  per pixel, both summed over all channel images (B/n_channels per raw image),
  photon number normalized at every position, N and B estimated jointly
  (nuisance parameters), central differences h = 0.1 nm.  At B = 0 the
  regular zero-background limit is used (Fisher matrix averaged over the eight
  points +/-0.02 nm around the position), as in engine.Engine.crlb.

  4Pi        : 4 detection phases (0, pi, pi/2, 3pi/2)
  iModEx     : 12 channels, engine.Engine (scalar model)
  ROSE-3D    : 9 channels (x, y and z excitation modulation, 3 phases each)

Panel (a): xy = mean of sigma_x and sigma_y, B = 50.
Panel (b): 3D astigmatism is not computed by this package. The curves are the
  values of the original Fig. 2(b), read from the original vector artwork and
  stored in figure2/fig2b_astigmatism_original.csv; they are plotted unchanged.
Panels (c,d): sigma_4Pi / sigma, averaged over z = -300...300 nm.

Run:  python make_fig2.py      -> fig2.eps, fig2.png, fig2_data.csv, fig2_ratios.csv
"""
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from engine import Engine, Settings, ZERO_B_EPS
from scalar_source import SourcePSF

N = 1000.
B_MAIN = 50.
Z = np.arange(-300., 300.1, 10.)
BACKGROUNDS = np.array([0., .5, 1., 2., 3., 5., 7.5, 10., 15., 20., 30., 40., 50., 60., 70., 80., 90., 100.])
ASTIG_CSV = ROOT / 'figure2' / 'fig2b_astigmatism_original.csv'
COL = dict(blue='#4870B8', teal='#40B0B0', magenta='#B04898')


def make_models():
    src = SourcePSF(phase_origin=0.)
    eng = Engine(Settings(model='scalar', x=0., y=0., photons=N, background=B_MAIN))
    return {
        '4Pi': lambda t: src.signal('4Pi', t, N=N),
        'iModEx': lambda t: eng.signal(t, N),
        'ROSE-3D': lambda t: src.signal('ROSE-3D', t, N=N),
    }


def _rows(f, t, B, h=.1):
    S = f(t)
    nc = S.shape[0]
    mu = S + B / nc
    D = [(f(t + np.eye(3)[j] * h) - f(t - np.eye(3)[j] * h)) / (2 * h) for j in range(3)]
    D += [S / N, np.ones_like(S) / nc]
    D = np.array(D).reshape(5, -1)
    return D / np.sqrt(np.maximum(mu.ravel(), 1e-12))[None, :]


def crlb(f, xyz, B):
    t = np.asarray(xyz, float)
    if B > 0:
        return Engine._invert(_rows(f, t, B))
    corners = np.array([[a, b, c] for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)], float) * ZERO_B_EPS
    A = np.concatenate([_rows(f, t + o, 0.) for o in corners], axis=1) / np.sqrt(len(corners))
    return Engine._invert(A)


def compute():
    models = make_models()
    curves = {m: np.array([crlb(f, [0., 0., z], B_MAIN) for z in Z]) for m, f in models.items()}
    ratio = {}
    for m in ('iModEx', 'ROSE-3D'):
        rxy, rz = [], []
        for B in BACKGROUNDS:
            ref = np.array([crlb(models['4Pi'], [0., 0., z], B) for z in Z])
            val = np.array([crlb(models[m], [0., 0., z], B) for z in Z])
            xy = lambda a: (a[:, 0] + a[:, 1]) / 2
            rxy.append(np.mean(xy(ref) / xy(val)))
            rz.append(np.mean(ref[:, 2] / val[:, 2]))
        ratio[m] = (np.array(rxy), np.array(rz))
    return curves, ratio


def save_tables(curves, ratio, out):
    head = ['z_nm']
    cols = [Z]
    for m, v in curves.items():
        for j, a in enumerate('xyz'):
            head.append(f'{m}_sigma_{a}_nm')
            cols.append(v[:, j])
    np.savetxt(out / 'fig2_data.csv', np.column_stack(cols), delimiter=',', header=','.join(head), comments='', fmt='%.5f')
    np.savetxt(out / 'fig2_ratios.csv', np.column_stack([BACKGROUNDS, ratio['iModEx'][0], ratio['iModEx'][1], ratio['ROSE-3D'][0], ratio['ROSE-3D'][1]]),
               delimiter=',', header='background,iModEx_xy,iModEx_z,ROSE3D_xy,ROSE3D_z', comments='', fmt='%.5f')


def plot(curves, ratio, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
                         'font.size': 9, 'axes.linewidth': .8, 'ps.fonttype': 42, 'pdf.fonttype': 42,
                         'xtick.direction': 'out', 'ytick.direction': 'out', 'xtick.major.size': 3, 'ytick.major.size': 3})
    fig, ax = plt.subplots(2, 2, figsize=(6.2, 4.9))
    xy = lambda v: (v[:, 0] + v[:, 1]) / 2
    sty = {'4Pi': COL['blue'], 'iModEx': COL['magenta'], 'ROSE-3D': COL['teal']}
    a = ax[0, 0]
    for m, c in sty.items():
        a.plot(Z, xy(curves[m]), '-', color=c, lw=1.4)
        a.plot(Z, curves[m][:, 2], ':', color=c, lw=1.6)
    ymax_a = float(np.ceil(max(max(xy(curves[m]).max(), curves[m][:, 2].max()) for m in sty) / 2) * 2)
    a.set(xlim=(-300, 300), ylim=(1, ymax_a), xticks=[-300, 0, 300], xlabel='Position (nm)', ylabel='Precision (nm)')
    h = [Line2D([], [], color=c, ls='-', lw=1.4) for c in sty.values()] + [Line2D([], [], color=c, ls=':', lw=1.6) for c in sty.values()]
    a.legend(h, [f'{m}' for m in sty] * 2, ncol=3, loc='lower center', bbox_to_anchor=(.5, 1.0), frameon=False,
             fontsize=8, handlelength=1.4, columnspacing=.9, handletextpad=.4, title='XY (solid)   Z (dotted)', title_fontsize=8)
    b = ax[0, 1]
    za, ax_, ay_, az_ = np.loadtxt(ASTIG_CSV, delimiter=',', skiprows=1, unpack=True)
    b.plot(za, ax_, '-', color=COL['blue'], lw=1.4, label='X')
    b.plot(za, ay_, '-', color=COL['teal'], lw=1.4, label='Y')
    b.plot(za, az_, ':', color=COL['magenta'], lw=1.6, label='Z')
    b.set(xlim=(-300, 300), ylim=(0, 30), yticks=[0, 15, 30], xticks=[-300, 0, 300], xlabel='Position (nm)', ylabel='Precision (nm)')
    b.legend(ncol=3, loc='lower center', bbox_to_anchor=(.5, 1.0), frameon=False, fontsize=8, handlelength=1.4,
             columnspacing=.9, title='3D Astigmatism', title_fontsize=8)
    c = ax[1, 0]
    c.plot(BACKGROUNDS, ratio['iModEx'][0], '-', color=COL['magenta'], lw=1.4, label='iModEx XY')
    c.plot(BACKGROUNDS, ratio['ROSE-3D'][0], '-', color=COL['teal'], lw=1.4, label='ROSE-3D XY')
    c.set(xlim=(0, 100), ylim=(1.5, 2.5), yticks=[1.5, 2, 2.5], xticks=[0, 50, 100], xlabel='Background', ylabel='Precision Ratio')
    c.legend(frameon=False, fontsize=8, loc='upper right')
    d = ax[1, 1]
    d.plot(BACKGROUNDS, ratio['iModEx'][1], ':', color=COL['magenta'], lw=1.6, label='iModEx Z')
    d.plot(BACKGROUNDS, ratio['ROSE-3D'][1], ':', color=COL['teal'], lw=1.6, label='ROSE-3D Z')
    d.set(xlim=(0, 100), ylim=(.5, 1.5), yticks=[.5, 1, 1.5], xticks=[0, 50, 100], xlabel='Background', ylabel='Precision Ratio')
    d.legend(frameon=False, fontsize=8, loc='upper right')
    for k, a_ in zip('abcd', ax.ravel()):
        a_.text(-.2, 1.06, f'({k})', transform=a_.transAxes, fontsize=10, fontweight='bold', va='bottom')
        for s in ('top', 'right'):
            a_.spines[s].set_visible(True)
    fig.tight_layout(h_pad=1.6, w_pad=2.0)
    fig.savefig(out / 'fig2.eps')
    fig.savefig(out / 'fig2.png', dpi=200)
    plt.close(fig)


def main(out=None):
    out = Path(out) if out else ROOT / "figure2"
    out.mkdir(exist_ok=True)
    curves, ratio = compute()
    save_tables(curves, ratio, out)
    plot(curves, ratio, out)
    xy = lambda v: (v[:, 0] + v[:, 1]) / 2
    for m, v in curves.items():
        print(f'{m:12s} B=50: xy {xy(v).min():.2f}-{xy(v).max():.2f} (mean {xy(v).mean():.2f}), z {v[:, 2].min():.2f}-{v[:, 2].max():.2f} (mean {v[:, 2].mean():.2f}) nm')
    for m in ratio:
        print(m, 'ratio xy', np.round(ratio[m][0], 3), 'z', np.round(ratio[m][1], 3))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
