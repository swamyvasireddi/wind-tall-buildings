#!/usr/bin/env python3
"""
04_validate_caarc.py [case_0deg] [case_90deg]
   defaults: cases/B50_0 (falls back to cases/test_B50_0 if not run yet) and cases/B50_90 (if it has results)

CAARC validation: mean Cp at the 20 perimeter taps at z = 2/3 H = 121.92 m of B50 (CAARC standard tall
building) for wind directions 0 deg (normal to the 45.72 m face) and 90 deg, compared with
  research/caarc_cp_2_3H.csv  (digitised by the research team, research/02_digitise_caarc_cp.py):
     - Melbourne (1980) inter-laboratory envelope (cp_melbourne_low / cp_melbourne_high),
     - HIT and CQU wind-tunnel tests of Zhu et al. (2025), Applied Sciences 15(2):811, Fig. 3,
   all referenced to the mean dynamic pressure at roof height q_H (same as the CFD).

Outputs
  dashboard/img/cfd_B50_validation.png   (one panel per available direction)
  data/cfd_B50_0.json / data/cfd_B50_90.json -> "validation" block (merged; other keys untouched)
"""
import csv
import importlib.util
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import geom  # noqa: E402

spec = importlib.util.spec_from_file_location('post', os.path.join(HERE, '03_post.py'))
post = importlib.util.module_from_spec(spec)
spec.loader.exec_module(post)
plt = post.plt

REF = os.path.join(geom.ROOT, 'research', 'caarc_cp_2_3H.csv')
B, D = 45.72, 30.48


def read_ref():
    rows = []
    src = []
    with open(REF) as f:
        lines = f.readlines()
    src = [l[1:].strip() for l in lines if l.startswith('#')]
    for r in csv.DictReader(l for l in lines if not l.startswith('#')):
        def g(k):
            return float(r[k]) if r.get(k, '').strip() else np.nan
        rows.append(dict(dir=int(float(r['direction_deg'])), tap=int(r['tap']), x=g('x_m'), y=g('y_m'),
                         face=r['face'], lo=g('cp_melbourne_low'), hi=g('cp_melbourne_high'),
                         hit=g('cp_HIT'), cqu=g('cp_CQU')))
    return rows, src


def tap_normal(x, y):
    if abs(abs(x) - D/2) < 1e-3:
        return np.array([np.sign(x), 0.0, 0.0])
    return np.array([0.0, np.sign(y), 0.0])


def cfd_taps(case, taps):
    info = json.load(open(os.path.join(case, 'case_info.json')))
    H, U_H, th = info['H'], info['U_H'], float(info['direction_deg'])
    qH = 0.5*U_H**2
    pp = os.path.join(case, 'postProcessing')
    pr = post.all_rows(os.path.join(pp, 'probes'), 'p')
    a0 = info['avg_start'] if pr[-1, 0] >= info['avg_start'] + 50 else pr[-1, 0] - max(5, 0.2*pr[-1, 0])
    iH = int(np.argmin(np.abs(np.array(info['probe_z']) - H)))
    p_ref = float(pr[pr[:, 0] >= a0, 1 + iH].mean())
    sd = post.latest_dir(os.path.join(pp, 'surfaces'))
    pts, polys, cd, _ = post.read_vtk(os.path.join(sd, 'building.vtk'))
    pf = 'pMean' if 'pMean' in cd else 'p'
    C, S = post.face_geom(pts, polys)
    Af = np.linalg.norm(S, axis=1)
    N = -S/np.maximum(Af[:, None], 1e-12)              # outward from the building
    R = geom.rot(th)                                     # CFD -> building axes
    Cb = C.copy(); Cb[:, :2] = C[:, :2] @ R.T
    Nb = N.copy(); Nb[:, :2] = N[:, :2] @ R.T
    cp = (cd[pf] - p_ref)/qH
    zc = 2.0/3.0*H
    out = []
    for t in taps:
        n = tap_normal(t['x'], t['y'])
        sel = (Nb @ n > 0.9) & (np.abs(Cb[:, 2] - zc) < 3*info['surface_cell'])
        d = np.linalg.norm(Cb[sel] - np.array([t['x'], t['y'], zc]), axis=1)
        j = np.argsort(d)[:6]
        w = 1/np.maximum(d[j], 0.05)**2
        out.append(float(np.sum(cp[sel][j]*w)/np.sum(w)))
    # continuous perimeter profile for the plot (tap-index coordinate)
    return np.array(out), info, pf


def main():
    args = sys.argv[1:]
    c0 = args[0] if len(args) > 0 else 'B50_0'
    c90 = args[1] if len(args) > 1 else 'B50_90'

    def resolve(c, fallback=None):
        p = c if os.path.isdir(c) else os.path.join(HERE, 'cases', c)
        if os.path.isdir(os.path.join(p, 'postProcessing', 'surfaces')):
            return p
        if fallback:
            return resolve(fallback)
        return None
    cases = {0: resolve(c0, 'test_B50_0'), 90: resolve(c90)}
    cases = {k: v for k, v in cases.items() if v}
    rows, src = read_ref()
    fig, axs = plt.subplots(len(cases), 1, figsize=(12, 4.6*len(cases)), dpi=125, squeeze=False)
    for ax, (dirn, case) in zip(axs[:, 0], cases.items()):
        taps = [r for r in rows if r['dir'] == dirn]
        taps.sort(key=lambda r: r['tap'])
        cfd, info, pf = cfd_taps(case, taps)
        k = np.array([t['tap'] for t in taps])
        lo, hi = np.array([t['lo'] for t in taps]), np.array([t['hi'] for t in taps])
        hit, cqu = np.array([t['hit'] for t in taps]), np.array([t['cqu'] for t in taps])
        exp_mean = np.nanmean(np.vstack([hit, cqu, 0.5*(lo + hi)]), 0)
        inside = np.sum((cfd >= lo - 0.03) & (cfd <= hi + 0.03))
        stats = dict(n_taps=int(len(k)),
                     taps_within_Melbourne_band=int(inside),
                     mean_abs_diff_vs_HIT=float(np.nanmean(np.abs(cfd - hit))),
                     mean_abs_diff_vs_CQU=float(np.nanmean(np.abs(cfd - cqu))),
                     mean_abs_diff_vs_band_mid=float(np.nanmean(np.abs(cfd - 0.5*(lo + hi)))),
                     rmse_vs_exp_mean=float(np.sqrt(np.nanmean((cfd - exp_mean)**2))))
        # shading of faces
        for i0, i1, lab in ((1, 5, 'x = -15.24 face'), (6, 10, 'y = +22.86 face'), (11, 15, 'x = +15.24 face'),
                            (16, 20, 'y = -22.86 face')):
            ax.axvspan(i0 - 0.5, i1 + 0.5, color='#f2f2f2' if i0 in (1, 11) else 'white', zorder=0)
            ax.text((i0 + i1)/2, 1.08, lab, ha='center', fontsize=8.5, color='#555')
        ax.fill_between(k, lo, hi, step=None, color='#bdbdbd', alpha=0.6, lw=0,
                        label='Melbourne (1980) inter-laboratory range')
        ax.plot(k, hit, 's', mfc='white', mec='#555', ms=6, label='HIT wind tunnel (Zhu et al. 2025)')
        ax.plot(k, cqu, '^', mfc='white', mec='#d95f02', ms=6, label='CQU wind tunnel (Zhu et al. 2025)')
        ax.plot(k, cfd, '-o', color='#1f4e9c', lw=2, ms=4.5,
                label=f'CFD steady RANS k-ω SST ({os.path.basename(case)}, {info.get("iters")} it. planned)')
        for b_ in (5.5, 10.5, 15.5):
            ax.axvline(b_, color='#999', lw=0.6)
        ax.axhline(0, color='#999', lw=0.6)
        ax.set_xlim(0.5, 20.5); ax.set_ylim(min(-1.5, float(np.nanmin(cfd)) - 0.15), 1.2)
        ax.set_xticks(range(1, 21))
        ax.set_xlabel('tap number at z = 2/3 H (research/caarc_cp_2_3H.csv)')
        ax.set_ylabel('mean $C_p$ (ref. $q_H$)')
        ax.set_title(f'CAARC building, wind {dirn}° — mean $C_p$ at z = 2/3 H: {inside}/{len(k)} taps inside the '
                     f'Melbourne range, mean |ΔCp| vs HIT {stats["mean_abs_diff_vs_HIT"]:.2f}', fontsize=10.5)
        ax.legend(loc='lower center', fontsize=8, frameon=False, ncol=2)
        val = {'quantity': 'mean Cp at the 20 perimeter taps at z = 2/3 H = 121.92 m',
               'direction_deg': dirn, 'case': os.path.basename(case), 'cp_field': pf,
               'p_ref': 'probe (-3H, 0, H)', 'reference_pressure': 'q_H = 0.5 rho U_H^2 (inlet log law)',
               'taps': k.tolist(), 'cfd_cp': np.round(cfd, 4).tolist(),
               'exp_melbourne_low': lo.tolist(), 'exp_melbourne_high': hi.tolist(),
               'exp_HIT': hit.tolist(), 'exp_CQU': cqu.tolist(), 'metrics': stats,
               'reference_file': 'research/caarc_cp_2_3H.csv', 'reference_sources': src[:3],
               'sources': ['Melbourne W.H. (1980) Comparison of measurements on the CAARC standard tall building '
                           'model in simulated model wind flows. JWEIA 6:73-88',
                           'Zhu Y. et al. (2025) Applied Sciences 15(2):811, doi:10.3390/app15020811, Fig. 3'],
               'image': 'dashboard/img/cfd_B50_validation.png', 'script': 'cfd/04_validate_caarc.py'}
        out_json = os.path.join(geom.ROOT, 'data', f'cfd_B50_{dirn}.json')
        d = json.load(open(out_json)) if os.path.exists(out_json) else {}
        d['validation'] = val
        with open(out_json, 'w') as f:
            json.dump(d, f, indent=1)
        print(f'B50 {dirn}: ' + json.dumps({kk: round(v, 3) for kk, v in stats.items()}))
    fig.tight_layout()
    fig.savefig(os.path.join(geom.ROOT, 'dashboard', 'img', 'cfd_B50_validation.png'), dpi=125)
    plt.close(fig)


if __name__ == '__main__':
    main()
