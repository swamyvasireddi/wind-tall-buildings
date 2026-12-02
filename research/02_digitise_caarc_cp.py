"""Digitise CAARC mean Cp at 2/3 H from Zhu et al. (2025), Applied Sciences 15(2):811,
doi:10.3390/app15020811 (CC BY 4.0), Fig. 3:
  (a) beta = 0 deg (wind normal to the 45.72 m wide face), (b) beta = 90 deg.
The grey band in that figure is the range of Melbourne (1980) multi-tunnel CAARC data;
blue squares = HIT tunnel, red triangles = CQU tunnel (both 1:300, power-law alpha ~0.22).
Tap layout (their Fig. 2): 5 taps per face at 0.1, 0.3, 0.5, 0.7, 0.9 of the face width;
taps 1-5 windward wide face (0 deg), 6-10 side face, 11-15 leeward wide face, 16-20 other side face.

Output: research/caarc_cp_2_3H.csv in PROJECT axes (building centred at 0,0; wind at 0 deg blows to +x;
x-faces are 30.48 m deep, y-faces 45.72 m wide; theta = 90 deg wind blows to +y, so the windward face
is y = -22.86 = taps 16-20).
Digitising uncertainty about +/-0.03 in Cp (pixel resolution ~0.004, plus marker size).

Usage (WSL): python3 research/02_digitise_caarc_cp.py
"""
import os, numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
IMG = os.path.join(HERE, 'src_figs', 'zhu2025_applsci_fig3_caarc_cp.png')
OUT = os.path.join(HERE, 'caarc_cp_2_3H.csv')

im = np.asarray(Image.open(IMG).convert('RGB')).astype(int)
H, W, _ = im.shape
R, G, B = im[..., 0], im[..., 1], im[..., 2]
dark = (R < 60) & (G < 60) & (B < 60)


def frame(x0, x1):
    cols = np.where(dark[:, x0:x1].sum(0) > 0.45 * H)[0] + x0
    rows = np.where(dark[:, x0:x1].sum(1) > 0.6 * (x1 - x0))[0]
    return cols.min(), cols.max(), rows.min(), rows.max()


def clusters(p, gap=3):
    p = np.sort(np.asarray(p))
    if len(p) == 0:
        return []
    return np.split(p, np.where(np.diff(p) > gap)[0] + 1)


def tap_xy(tap):
    """Tap coordinates in project axes (m)."""
    s = [0.1, 0.3, 0.5, 0.7, 0.9][(tap - 1) % 5]
    D, Bw = 30.48, 45.72
    if tap <= 5:   return -D / 2, -Bw / 2 + s * Bw, 'windward(0deg) x=-15.24'
    if tap <= 10:  return -D / 2 + s * D, Bw / 2, 'side y=+22.86'
    if tap <= 15:  return D / 2, Bw / 2 - s * Bw, 'leeward(0deg) x=+15.24'
    return D / 2 - s * D, -Bw / 2, 'side y=-22.86 (windward at 90deg)'


rows_out = []
for panel, (x0, x1) in {0: (0, W // 2), 90: (W // 2, W)}.items():
    L, Rr, T, Bm = frame(x0, x1)
    yv = lambda py: 1.2 - (py - T) / (Bm - T) * 2.2        # axis: top 1.2, bottom -1.0
    for tap in range(1, 21):
        px = int(round(L + tap / 20 * (Rr - L))) - (4 if tap == 20 else 0)
        gray_runs, blue, red = [], [], []
        for dx in range(-3, 4):
            col = im[T + 3:Bm - 3, px + dx]
            r, g, b = col[:, 0], col[:, 1], col[:, 2]
            gray = (abs(r - g) < 12) & (abs(g - b) < 12) & (r > 110) & (r < 200)
            gray_runs += [c for c in clusters(np.where(gray)[0], 2) if len(c) > 4]
            blue += list(np.where((b > 150) & (r < 90) & (g < 90))[0])
            red += list(np.where((r > 180) & (g < 80) & (b < 80))[0])
        cb, cr = clusters(blue), clusters(red)
        hb = np.median(max(cb, key=len)) if cb else None
        # red: cluster closest to blue (avoid legend triangles)
        rb = np.median(min(cr, key=lambda c: abs(np.median(c) - hb))) if (cr and hb is not None) else None
        ref = hb if hb is not None else rb
        lo = hi = None
        if gray_runs and ref is not None:
            def dist(c):
                return 0 if c.min() - 8 <= ref <= c.max() + 8 else min(abs(c.min() - ref), abs(c.max() - ref))
            near = [c for c in gray_runs if dist(c) < 60]
            if near:
                lo = yv(max(c.max() for c in near) + T + 3)
                hi = yv(min(c.min() for c in near) + T + 3)
        f = lambda v, off=T + 3: None if v is None else round(yv(v + off), 2)
        x, y, face = tap_xy(tap)
        rows_out.append((panel, tap, round(x, 3), round(y, 3), face,
                         None if lo is None else round(lo, 2), None if hi is None else round(hi, 2),
                         f(hb), f(rb)))

# Manual visual corrections where the automatic reader is fooled (legend symbols overlap taps 5-6 in
# panel b; the steep 5->6 line segment passes through the tap-6 column in panel a; band clipped at axis).
OVERRIDE = {  # (dir, tap): (melb_low, melb_high, HIT, CQU, note)
    (0, 6):   (-0.85, -0.50, -0.80, -0.80, 'markers read visually'),
    (90, 5):  (-0.66, -0.42, -0.44, -0.50, 'legend overlaps; read visually'),
    (90, 6):  (-0.50, -0.27, -0.34, -0.36, 'legend overlaps; read visually'),
    (90, 20): (0.45, 0.62, None, None, 'band at plot edge; read visually'),
}
final = []
for r in rows_out:
    key = (r[0], r[1]); note = ''
    r = list(r)
    if key in OVERRIDE:
        lo, hi, hb, rb, note = OVERRIDE[key]
        r[5], r[6] = lo, hi
        if hb is not None: r[7] = hb
        if rb is not None: r[8] = rb
    if r[5] is not None and r[5] <= -0.97:
        r[5] = -1.0; note = (note + '; ' if note else '') + 'band lower edge clipped by plot axis (<= -1.0)'
    final.append(r + [note])
rows_out = final

with open(OUT, 'w') as fh:
    fh.write('# CAARC mean Cp at z = 2/3 H = 121.92 m (full scale), digitised by research/02_digitise_caarc_cp.py\n')
    fh.write('# Source: Zhu Y. et al. (2025) Comparison of aerodynamic effects on the CAARC tall building model tested in two wind '
             'tunnel laboratories, Applied Sciences 15(2):811, doi:10.3390/app15020811, Fig. 3 (CC BY 4.0).\n')
    fh.write('# melb_low/melb_high = envelope of Melbourne (1980) CAARC inter-laboratory data (grey band); HIT/CQU = 2025 tests '
             '(1:300, alpha~0.22, Cp referenced to dynamic pressure at roof height H).\n')
    fh.write('# Axes = project building axes (DESIGN_BASIS s.3): wind 0 deg -> +x hits 45.72 m face at x=-15.24; '
             '90 deg -> +y hits 30.48 m face at y=-22.86. Digitising uncertainty ~ +/-0.03. Empty = not resolvable.\n')
    fh.write('direction_deg,tap,x_m,y_m,face,cp_melbourne_low,cp_melbourne_high,cp_HIT,cp_CQU,note\n')
    for r in rows_out:
        fh.write(','.join('' if v is None else str(v) for v in r) + '\n')
print(open(OUT).read())
