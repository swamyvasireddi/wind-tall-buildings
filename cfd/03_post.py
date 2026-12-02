#!/usr/bin/env python3
"""
03_post.py <case_dir_or_name> [--tag BID_dir]

Post-processes a finished (or partially finished) steady RANS case made by 02_make_case.py:
  data/cfd_<BID>_<dir>.json          contract schema (DESIGN_BASIS sec. 6) + extra diagnostics
  dashboard/data/cp_<BID>_<dir>.js   window.CP_<BID>_<dir> = {x,y,z,i,j,k,cp}  (building axes, ~4-8k tris,
                                     cp given per vertex)
  dashboard/img/cfd_<BID>_<dir>_cp3d.png     facade Cp, 3-D views (building axes)
  dashboard/img/cfd_<BID>_<dir>_hslice.png   |U| at z = 2/3 H with streamlines (wind frame)
  dashboard/img/cfd_<BID>_<dir>_vslice.png   |U| on the vertical centre plane (wind frame)

Conventions
  * kinematic pressure (rho = 1); q(z) = 0.5 U(z)^2 of the inlet log law; q_H = 0.5 U_H^2.
  * Cp = (p - p_ref)/q_H, p_ref = time-averaged static pressure probed at (-3H, 0, H).
  * Forces/moments averaged over the fieldAverage window (iterations >= avg_start; last 20 % if the run is short).
  * Building axes: F_bld = R(+dir) F_cfd (the building was rotated by -dir in the CFD case).
  * Cfx, Cfy = F/(q_H A_ref);  Cmz = Mz/(q_H A_ref b_ref);  CMx_base, CMy_base = M/(q_H A_ref H)
    A_ref = frontal area normal to the wind (sum over tiers), b_ref = A_ref/H. Moments about (0,0,0).
  * Sectional (20 equal height bands): Cfx_z = fx/(q(z) b(z)), Cmz_z = mz/(q(z) b(z)^2), per unit height,
    b(z) = projected width of the tier(s) in the band normal to the wind.
"""
import argparse
import json
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import geom  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import tri as mtri  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402

NUM = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.edgecolor': '#444',
                     'axes.labelcolor': '#222', 'xtick.color': '#333', 'ytick.color': '#333',
                     'figure.facecolor': 'white', 'savefig.facecolor': 'white'})


# ----------------------------------------------------------------------------- readers
def read_table(fn):
    rows = []
    with open(fn) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            v = NUM.findall(line.replace('N/A', 'nan'))
            if 'N/A' in line:
                continue
            rows.append([float(x) for x in v])
    n = min(len(r) for r in rows) if rows else 0
    return np.array([r[:n] for r in rows if len(r) >= n])


def latest_dir(d):
    ts = [t for t in os.listdir(d) if re.fullmatch(r'[0-9.eE+-]+', t)]
    return os.path.join(d, sorted(ts, key=float)[-1]) if ts else None


def all_rows(d, fname):
    """Concatenate restarts (postProcessing/<fo>/<t0>/<file>) keeping the newest value per time."""
    out = None
    for t in sorted([t for t in os.listdir(d)], key=float):
        fn = os.path.join(d, t, fname)
        if os.path.exists(fn):
            a = read_table(fn)
            out = a if out is None else np.vstack([out[out[:, 0] < a[0, 0]], a])
    return out


def read_vtk(fn):
    """Legacy ASCII POLYDATA from the OpenFOAM vtk surface writer -> points, polys, celldata, pointdata."""
    with open(fn) as f:
        tok = f.read().split()
    i = 0
    pts, polys, cdata, pdata = None, [], {}, {}
    cur = None
    while i < len(tok):
        t = tok[i]
        if t == 'POINTS':
            n = int(tok[i + 1]); i += 3
            pts = np.array(tok[i:i + 3*n], float).reshape(n, 3); i += 3*n
        elif t == 'POLYGONS':
            n, m = int(tok[i + 1]), int(tok[i + 2]); i += 3
            arr = np.array(tok[i:i + m], int); i += m
            k = 0
            for _ in range(n):
                c = arr[k]; polys.append(arr[k + 1:k + 1 + c]); k += c + 1
        elif t == 'CELL_DATA':
            cur = cdata; i += 2
        elif t == 'POINT_DATA':
            cur = pdata; i += 2
        elif t == 'FIELD':
            nf = int(tok[i + 2]); i += 3
            for _ in range(nf):
                name, nc, nt = tok[i], int(tok[i + 1]), int(tok[i + 2]); i += 4
                cur[name] = np.array(tok[i:i + nc*nt], float).reshape(nt, nc).squeeze(); i += nc*nt
        else:
            i += 1
    return pts, polys, cdata, pdata


def face_geom(pts, polys):
    C = np.zeros((len(polys), 3)); S = np.zeros((len(polys), 3))
    for n, p in enumerate(polys):
        P = pts[p]
        c0 = P.mean(0)
        s = np.zeros(3); cs = np.zeros(3); at = 0.0
        for k in range(len(P)):
            a, b = P[k], P[(k + 1) % len(P)]
            sk = 0.5*np.cross(a - c0, b - c0)
            ak = np.linalg.norm(sk)
            s += sk; cs += ak*(a + b + c0)/3; at += ak
        C[n] = cs/at if at > 0 else c0
        S[n] = s
    return C, S


def mesh_cells(case):
    fn = os.path.join(case, 'log.checkMesh')
    if os.path.exists(fn):
        m = re.search(r'^\s*cells:\s+(\d+)', open(fn).read(), re.M)
        if m:
            return int(m.group(1))
    return None


# ----------------------------------------------------------------------------- facade resampling
def facade_mesh(b, target_tris=6000):
    """Structured facade triangulation in building axes (walls as grids, horizontal faces subdivided).
    Vertices are not shared between panels (each panel carries its own outward normal)."""
    tiers = sorted(b['tiers'], key=lambda t: t['z0'])
    area = 0.0
    for t in tiers:
        P = np.asarray(geom.ccw(t['polygon']))
        per = np.sum(np.linalg.norm(np.roll(P, -1, 0) - P, axis=1))
        area += per*(t['z1'] - t['z0'])
    area += tiers[0]['area_m2']
    L = math.sqrt(2*area/target_tris)
    X, T, N = [], [], []

    def add_vertex(p, n):
        X.append(p); N.append(n); return len(X) - 1
    for t in tiers:
        P = geom.ccw(t['polygon'])
        za, zb = t['z0'], t['z1']
        nv = max(1, int(round((zb - za)/L)))
        for k in range(len(P)):
            a, c = np.array(P[k]), np.array(P[(k + 1) % len(P)])
            el = np.linalg.norm(c - a)
            if el < 1e-6:
                continue
            nrm = np.array([(c - a)[1], -(c - a)[0], 0.0])/el
            nu = max(1, int(round(el/L)))
            ids = np.zeros((nu + 1, nv + 1), int)
            for i in range(nu + 1):
                xy = a + (c - a)*i/nu
                for j in range(nv + 1):
                    ids[i, j] = add_vertex([xy[0], xy[1], za + (zb - za)*j/nv], nrm)
            for i in range(nu):
                for j in range(nv):
                    T.append([ids[i, j], ids[i + 1, j], ids[i + 1, j + 1]])
                    T.append([ids[i, j], ids[i + 1, j + 1], ids[i, j + 1]])
    # horizontal (upward) faces: from the watertight solid, subdivided
    V, F = geom.building_solid(b, z_bottom=0.0)
    a, c, d = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    n = np.cross(c - a, d - a)
    up = n[:, 2] > 0.99*np.linalg.norm(n, axis=1)
    for tri in F[up]:
        stack = [V[tri]]
        while stack:
            Tq = stack.pop()
            e = max(np.linalg.norm(Tq[0] - Tq[1]), np.linalg.norm(Tq[1] - Tq[2]), np.linalg.norm(Tq[2] - Tq[0]))
            if e > 1.6*L:
                m01, m12, m20 = (Tq[0] + Tq[1])/2, (Tq[1] + Tq[2])/2, (Tq[2] + Tq[0])/2
                stack += [np.array([Tq[0], m01, m20]), np.array([m01, Tq[1], m12]),
                          np.array([m20, m12, Tq[2]]), np.array([m01, m12, m20])]
            else:
                T.append([add_vertex(list(p), [0, 0, 1.0]) for p in Tq])
    return np.array(X, float), np.array(T, int), np.array(N, float)


def interp_cp(Xq, Nq, C, Nf, cp, k=6):
    from scipy.spatial import cKDTree
    out = np.empty(len(Xq))
    groups = {}
    key = np.round(Nq, 2)
    for i, kk in enumerate(map(tuple, key)):
        groups.setdefault(kk, []).append(i)
    for kk, idx in groups.items():
        n = np.array(kk)
        sel = Nf @ n > 0.8
        if sel.sum() < k:
            sel = np.ones(len(Nf), bool)
        tree = cKDTree(C[sel])
        d, j = tree.query(Xq[idx], k=k)
        w = 1.0/np.maximum(d, 1e-3)**2
        out[idx] = np.sum(w*cp[sel][j], 1)/np.sum(w, 1)
    return out


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('--tag', default=None, help='output tag BID_dir (default from case_info)')
    ap.add_argument('--no-images', action='store_true')
    a = ap.parse_args()
    case = a.case if os.path.isdir(a.case) else os.path.join(HERE, 'cases', a.case)
    info = json.load(open(os.path.join(case, 'case_info.json')))
    bid, th = info['building'], float(info['direction_deg'])
    tag = a.tag or f'{bid}_{int(th)}'
    b = geom.load_buildings()[bid]
    H, U_H, A, bref = info['H'], info['U_H'], info['A_ref'], info['b_ref']
    qH = 0.5*U_H**2
    R = geom.rot(th)                     # CFD -> building axes
    pp = os.path.join(case, 'postProcessing')

    # ---------------- forces
    Fr = all_rows(os.path.join(pp, 'forces'), 'forces.dat')
    it = Fr[:, 0]
    n_it = int(it[-1])
    a0 = info['avg_start'] if it[-1] > info['avg_start'] + 50 else it[-1] - max(5, 0.2*it[-1])
    w = it >= a0
    F = Fr[:, 1:4] + Fr[:, 4:7]
    M = Fr[:, 7:10] + Fr[:, 10:13]

    def to_bld(v):
        v = np.atleast_2d(v).copy()
        v[:, :2] = v[:, :2] @ R.T
        return v
    Fm_c, Mm_c = F[w].mean(0), M[w].mean(0)
    Fm, Mm = to_bld(Fm_c)[0], to_bld(Mm_c)[0]
    hist_b = to_bld(F)
    coef = dict(Cfx=Fm[0]/(qH*A), Cfy=Fm[1]/(qH*A), Cmz=Mm[2]/(qH*A*bref),
                CMx_base=Mm[0]/(qH*A*H), CMy_base=Mm[1]/(qH*A*H))
    wind = dict(CD=Fm_c[0]/(qH*A), CL=Fm_c[1]/(qH*A), CM_along_base=-Mm_c[0]/(qH*A*H),
                CM_across_base=Mm_c[1]/(qH*A*H))
    cfx_hist = hist_b[:, 0]/(qH*A)
    conv = dict(window_iters=[int(a0), n_it], Cfx_std_in_window=float(np.std(cfx_hist[w])),
                Cfy_std_in_window=float(np.std(hist_b[w, 1]/(qH*A))),
                Cfx_last100_minus_window=float(cfx_hist[-100:].mean() - cfx_hist[w].mean()))
    res = all_rows(os.path.join(pp, 'residuals'), 'residuals.dat')
    if res is not None and len(res):
        conv['final_residuals'] = dict(zip(['p', 'Ux', 'Uy', 'Uz', 'k', 'omega'], res[-1, 1:].tolist()))

    # ---------------- sectional bins
    Bn = all_rows(os.path.join(pp, 'forces'), 'forces_bins.dat')
    with open(os.path.join(pp, 'forces', sorted(os.listdir(os.path.join(pp, 'forces')), key=float)[0],
                           'forces_bins.dat')) as f:
        hdr = f.read(4000)
    z_start = float(NUM.findall(re.search(r'# start\s*:\s*(\S+)', hdr).group(1))[0])
    dz = float(re.search(r'# delta\s*:\s*(\S+)', hdr).group(1))
    nb = int(re.search(r'# bins\s*:\s*(\d+)', hdr).group(1))
    wb = Bn[:, 0] >= a0
    x = Bn[wb, 1:].reshape(-1, nb, 4, 3).mean(0)          # per bin: Fp Fv Mp Mv
    Fb = to_bld(x[:, 0] + x[:, 1]); Mb = to_bld(x[:, 2] + x[:, 3])
    zc = z_start + (np.arange(nb) + 0.5)*dz
    bz = np.array([geom.frontal_width_band(b, th, z_start + i*dz, z_start + (i + 1)*dz) for i in range(nb)])
    qz = np.array([0.5*(info['kr']*math.log(max(z, info['z0'])/info['z0'])*info['V_ref'])**2 for z in zc])
    Cfx_z = Fb[:, 0]/dz/(qz*bz); Cfy_z = Fb[:, 1]/dz/(qz*bz); Cmz_z = Mb[:, 2]/dz/(qz*bz**2)
    Fw = x[:, 0] + x[:, 1]
    CD_z = Fw[:, 0]/dz/(qz*bz); CL_z = Fw[:, 1]/dz/(qz*bz)

    # ---------------- probes: reference pressure and incident profile
    pr = all_rows(os.path.join(pp, 'probes'), 'p')
    pu = all_rows(os.path.join(pp, 'probes'), 'U')
    wp = pr[:, 0] >= a0
    iH = int(np.argmin(np.abs(np.array(info['probe_z']) - H)))
    p_ref = float(pr[wp, 1 + iH].mean())
    Uprobe = pu[pu[:, 0] >= a0, 1:].reshape(-1, len(info['probe_z']), 3).mean(0)
    incident = dict(x_m=info['probe_x'], z_m=info['probe_z'], Ux=Uprobe[:, 0].tolist(),
                    U_inlet_log=[info['kr']*math.log(z/info['z0'])*info['V_ref'] for z in info['probe_z']])

    # ---------------- surface Cp
    sd = latest_dir(os.path.join(pp, 'surfaces'))
    pts, polys, cd, _ = read_vtk(os.path.join(sd, 'building.vtk'))
    pfield = 'pMean' if 'pMean' in cd else 'p'
    C, S = face_geom(pts, polys)
    Af = np.linalg.norm(S, axis=1)
    Nf = -S/np.maximum(Af[:, None], 1e-12)            # OpenFOAM patch normals point into the building
    cp = (cd[pfield] - p_ref)/qH
    keep = C[:, 2] > 0.05                              # drop anything at/below ground
    C, S, Af, Nf, cp = C[keep], S[keep], Af[keep], Nf[keep], cp[keep]
    # integrated pressure force check (wind frame), p_ref irrelevant for horizontal forces
    Fp_int = np.sum((cd[pfield][keep])[:, None]*S, 0)
    wwd = Nf[:, 0] < -0.7; lwd = Nf[:, 0] > 0.7
    side = (np.abs(Nf[:, 1]) > 0.7)
    cpstats = dict(min=float(cp.min()), max=float(cp.max()),
                   mean_windward=float(np.sum(cp[wwd]*Af[wwd])/np.sum(Af[wwd])) if wwd.any() else None,
                   mean_leeward=float(np.sum(cp[lwd]*Af[lwd])/np.sum(Af[lwd])) if lwd.any() else None,
                   mean_side=float(np.sum(cp[side]*Af[side])/np.sum(Af[side])) if side.any() else None,
                   mean_roof=float(np.sum(cp[Nf[:, 2] > 0.7]*Af[Nf[:, 2] > 0.7])/np.sum(Af[Nf[:, 2] > 0.7])),
                   field=pfield, p_ref='probe (-3H, 0, H)',
                   facet_definition='windward/leeward/side: outward normal within 45 deg of -wind/+wind/'
                                    'across-wind')
    Cb = C.copy(); Cb[:, :2] = C[:, :2] @ R.T
    Nb = Nf.copy(); Nb[:, :2] = Nf[:, :2] @ R.T

    # ---------------- facade mesh for the dashboard
    Xq, Tq, Nq = facade_mesh(b, 6000)
    cpq = interp_cp(Xq, Nq, Cb, Nb, cp)
    var = f'CP_{tag}'
    js = {'x': np.round(Xq[:, 0], 2).tolist(), 'y': np.round(Xq[:, 1], 2).tolist(),
          'z': np.round(Xq[:, 2], 2).tolist(), 'i': Tq[:, 0].tolist(), 'j': Tq[:, 1].tolist(),
          'k': Tq[:, 2].tolist(), 'cp': np.round(cpq, 3).tolist(),
          'meta': {'building': bid, 'direction_deg': th, 'axes': 'building', 'cp_location': 'vertex',
                   'reference': 'Cp = (p - p_ref)/(0.5 U_H^2), mean (RANS)', 'U_H': round(U_H, 3),
                   'source': 'cfd/03_post.py', 'n_tri': int(len(Tq))}}
    os.makedirs(os.path.join(geom.ROOT, 'dashboard', 'data'), exist_ok=True)
    with open(os.path.join(geom.ROOT, 'dashboard', 'data', f'cp_{tag}.js'), 'w') as f:
        f.write(f'// generated by cfd/03_post.py from case {os.path.basename(case)}\n')
        f.write(f'window.{var} = ' + json.dumps(js, separators=(',', ':')) + ';\n')

    # ---------------- JSON
    out_fn = os.path.join(geom.ROOT, 'data', f'cfd_{tag}.json')
    old = {}
    if os.path.exists(out_fn):
        try:
            old = json.load(open(out_fn))
        except Exception:
            old = {}
    nc = mesh_cells(case)
    status = 'final' if n_it >= info['iters'] else f'partial ({n_it} of {info["iters"]} iterations)'
    res_json = {
        'building': bid, 'direction_deg': th, 'terrain': info['terrain'],
        'U_H': U_H, 'Re_H': info['Re_H'],
        'Cfx': coef['Cfx'], 'Cfy': coef['Cfy'], 'Cmz': coef['Cmz'],
        'CMx_base': coef['CMx_base'], 'CMy_base': coef['CMy_base'],
        'levels_z': zc.tolist(), 'Cfx_z': Cfx_z.tolist(), 'Cfy_z': Cfy_z.tolist(), 'Cmz_z': Cmz_z.tolist(),
        'Cp_stats': cpstats,
        'validation': old.get('validation', {}),
        'mesh_cells': nc,
        'notes': (f'Steady RANS k-omega SST (OpenFOAM 12), full scale, terrain {info["terrain"]} '
                  f'(z0 = {info["z0"]} m), V_ref = {info["V_ref"]} m/s -> U_H = {U_H:.2f} m/s. '
                  'Mean loads only. Axes: building axes (x = along-wind at 0 deg). '
                  'Cfx,Cfy = F/(q_H A_ref); Cmz = Mz/(q_H A_ref b_ref); CMx_base,CMy_base = M/(q_H A_ref H), '
                  'moments about the base centre (0,0,0). Sectional: per unit height, normalised by q(z) b(z) '
                  '(Cmz_z by q(z) b(z)^2), b(z) = projected width normal to the wind. Status: ' + status),
        # ---- extras
        'status': status, 'iterations': n_it,
        'reference': dict(q_H_kinematic=qH, A_ref_m2=A, b_ref_m=bref, H_m=H, rho_for_dimensional=info['rho_A1'],
                          nu=info['nu'], ustar=info['ustar'], z0=info['z0']),
        'wind_axes': wind, 'CD_z': CD_z.tolist(), 'CL_z': CL_z.tolist(), 'b_z': bz.tolist(),
        'band_dz_m': dz, 'convergence': conv,
        'force_check': dict(Fx_cfd_forces_FO=float(Fm_c[0]), Fx_cfd_surface_pressure=float(Fp_int[0])),
        'incident_profile': incident, 'p_ref_kinematic': p_ref,
        'mesh': dict(cells=nc, base_cell_m=info['base_cell'], surface_cell_m=info['surface_cell'],
                     blockage=info['blockage'], domain=info['domain']),
        'case': os.path.basename(case),
    }
    with open(out_fn, 'w') as f:
        json.dump(res_json, f, indent=1)
    print(f'{tag}: Cfx={coef["Cfx"]:.3f} Cfy={coef["Cfy"]:.3f} Cmz={coef["Cmz"]:.4f} '
          f'CMy={coef["CMy_base"]:.3f} CMx={coef["CMx_base"]:.3f} cells={nc} it={n_it} '
          f'Cp[{cpstats["min"]:.2f},{cpstats["max"]:.2f}] wwd={cpstats["mean_windward"]} '
          f'lwd={cpstats["mean_leeward"]}')
    if a.no_images:
        return

    # ---------------- images
    img = os.path.join(geom.ROOT, 'dashboard', 'img')
    os.makedirs(img, exist_ok=True)
    cmap = plt.get_cmap('RdBu_r')
    vmin, vmax = -1.2, 1.0
    norm = matplotlib.colors.TwoSlopeNorm(vmin=vmin, vcenter=0.0, vmax=vmax)
    cface_c = interp_cp(Xq[Tq].mean(1), Nq[Tq[:, 0]], Cb, Nb, cp)
    wall = np.where(np.abs(Nq[Tq[:, 0], 2]) < 1e-9)[0]          # wall triangles come in quad pairs
    if len(wall) % 2 == 0 and len(wall):
        pr_ = wall.reshape(-1, 2)
        cface_c[pr_[:, 0]] = cface_c[pr_[:, 1]] = 0.5*(cface_c[pr_[:, 0]] + cface_c[pr_[:, 1]])
    fig = plt.figure(figsize=(12, 8.8), dpi=125)
    span = max(np.ptp(Xq[:, 0]), np.ptp(Xq[:, 1]))
    wdir = np.array([math.cos(math.radians(th)), math.sin(math.radians(th))])
    for n_ax, (title, az) in enumerate((('Windward side', th + 180 + 35), ('Leeward side', th + 35))):
        ax = fig.add_axes([0.02 + 0.49*n_ax, 0.12, 0.47, 0.80], projection='3d')
        cface = cface_c
        fc = cmap(norm(cface))
        pc = Poly3DCollection(Xq[Tq], facecolors=fc, edgecolors=fc, linewidths=0.3)
        ax.add_collection3d(pc)
        ax.set_xlim(-span*0.6, span*0.6); ax.set_ylim(-span*0.6, span*0.6); ax.set_zlim(0, H)
        try:
            ax.set_box_aspect((1, 1, H/(1.2*span)))
        except Exception:
            pass
        ax.view_init(elev=18, azim=az)
        ax.set_axis_off()
        ax.dist = 10.5
        ax.set_title(f'{title} (view azimuth {az % 360:.0f}°, wind towards {th:.0f}°)', fontsize=10, color='#222')
    cax = fig.add_axes([0.3, 0.07, 0.4, 0.025])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal',
                      extend='both')
    cb.set_label('mean pressure coefficient $C_p$ (ref. $q_H$)')
    fig.suptitle(f'{bid}  {b["name"]}  |  wind {int(th)}°  |  steady RANS k-ω SST, terrain {info["terrain"]}',
                 fontsize=12, y=0.96)
    fig.savefig(os.path.join(img, f'cfd_{tag}_cp3d.png'), dpi=125)
    plt.close(fig)

    # outline of the rotated plan at a height (CFD frame)
    def outline(z):
        t = geom.tier_at(b, z)
        P = np.asarray(geom.ccw(t['polygon'])) @ geom.rot(-th).T
        return np.vstack([P, P[:1]])

    def slice_plot(fn, plane, xlim, ylim, xlabel, ylabel, title, out, figsize):
        pts_s, polys_s, _, pd = read_vtk(fn)
        Uf = pd['UMean'] if 'UMean' in pd else pd['U']
        if plane == 'h':
            X, Y, Ua, Ub = pts_s[:, 0], pts_s[:, 1], Uf[:, 0], Uf[:, 1]
        else:
            X, Y, Ua, Ub = pts_s[:, 0], pts_s[:, 2], Uf[:, 0], Uf[:, 2]
        from scipy.interpolate import griddata
        from matplotlib.path import Path
        m = (X > xlim[0] - 0.1*np.ptp(xlim)) & (X < xlim[1] + 0.1*np.ptp(xlim)) &             (Y > ylim[0] - 0.1*np.ptp(ylim)) & (Y < ylim[1] + 0.1*np.ptp(ylim))
        Uc = Uf[:, 1] if plane == 'v' else Uf[:, 2]
        gx = np.linspace(xlim[0], xlim[1], 480); gy = np.linspace(ylim[0], ylim[1], 320)
        GX, GY = np.meshgrid(gx, gy)
        P2 = np.c_[X[m], Y[m]]
        ia = griddata(P2, Ua[m], (GX, GY), method='linear')
        ib = griddata(P2, Ub[m], (GX, GY), method='linear')
        ic = griddata(P2, Uc[m], (GX, GY), method='linear')
        solid = np.zeros(GX.shape, bool)
        if plane == 'h':
            solid = Path(outline(info['z_slice'])).contains_points(np.c_[GX.ravel(), GY.ravel()]).reshape(GX.shape)
        else:
            for t in b['tiers']:
                Pt = np.asarray(geom.ccw(t['polygon'])) @ geom.rot(-th).T
                xs = [p0[0] + (0 - p0[1])*(p1[0] - p0[0])/(p1[1] - p0[1])
                      for p0, p1 in zip(Pt, np.roll(Pt, -1, 0)) if p0[1]*p1[1] <= 0 and p0[1] != p1[1]]
                if len(xs) >= 2:
                    solid |= (GX >= min(xs)) & (GX <= max(xs)) & (GY >= t['z0']) & (GY <= t['z1'])
        ia[solid] = np.nan; ib[solid] = np.nan; ic[solid] = np.nan
        mag = np.sqrt(ia**2 + ib**2 + ic**2)
        fig, ax = plt.subplots(figsize=figsize, dpi=125)
        lv = np.linspace(0, 1.5, 31)
        cs = ax.contourf(GX, GY, np.ma.masked_invalid(mag/U_H), levels=lv, cmap='viridis', extend='max')
        ax.streamplot(gx, gy, np.ma.masked_invalid(ia), np.ma.masked_invalid(ib), density=(2.2, 1.6),
                      color='white', linewidth=0.6, arrowsize=0.7)
        if plane == 'h':
            o = outline(info['z_slice'])
            ax.fill(o[:, 0], o[:, 1], color='#d9d9d9', ec='#222', lw=1, zorder=5)
        else:
            # silhouette of the building in the centre plane y = 0
            for t in b['tiers']:
                P = np.asarray(geom.ccw(t['polygon'])) @ geom.rot(-th).T
                xs = []
                for k in range(len(P)):
                    p0, p1 = P[k], P[(k + 1) % len(P)]
                    if (p0[1] - 0)*(p1[1] - 0) <= 0 and p0[1] != p1[1]:
                        xs.append(p0[0] + (0 - p0[1])*(p1[0] - p0[0])/(p1[1] - p0[1]))
                if len(xs) >= 2:
                    ax.add_patch(plt.Rectangle((min(xs), t['z0']), max(xs) - min(xs), t['z1'] - t['z0'],
                                               fc='#d9d9d9', ec='#222', lw=0.8, zorder=5))
        ax.set_xlim(xlim); ax.set_ylim(ylim); ax.set_aspect('equal')
        ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=11)
        cb = fig.colorbar(cs, ax=ax, shrink=0.85, pad=0.02)
        cb.set_label('$|U|/U_H$')
        cb.set_ticks([0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5])
        fig.tight_layout()
        fig.savefig(out, dpi=125)
        plt.close(fig)

    wpl = info['plan_size_w']
    slice_plot(os.path.join(sd, 'zSlice.vtk'), 'h', (-3*wpl, 9*wpl), (-3.2*wpl, 3.2*wpl),
               'x (m), wind →', 'y (m)',
               f'{bid}, wind {int(th)}°: mean velocity at z = 2/3 H = {info["z_slice"]:.0f} m (wind frame)',
               os.path.join(img, f'cfd_{tag}_hslice.png'), (12, 6.0))
    slice_plot(os.path.join(sd, 'ySlice.vtk'), 'v', (-1.2*H, 3.5*H), (0, 1.6*H), 'x (m), wind →', 'z (m)',
               f'{bid}, wind {int(th)}°: mean velocity on the vertical centre plane y = 0',
               os.path.join(img, f'cfd_{tag}_vslice.png'), (12, 4.6))
    print('images written')


if __name__ == '__main__':
    main()
