#!/usr/bin/env python3
"""
fem/01_models.py - OpenSeesPy 3D stick models of B50, B100, BK (fixed base) and calibration of the
section stiffness (EIx, EIy, GJ with a prescribed height taper) to target_fixed_base.

Calibration: the x-, y- and torsional stiffness scale factors are updated by s <- s (f_target/f)^2
(exact for the uncoupled RC stick; a few fixed-point iterations are needed for BK because the steel
spire is not scaled) until every error is < 0.05 %.

Output: data/fem_model_<BID>.json (node heights, masses, calibrated section properties, calibration table).
"""
import json, os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import femlib as L

blds, sites = L.load_buildings()


def targets(b):
    t = b['target_fixed_base']
    if 'f1x_Hz' in t:
        return dict(x=t['f1x_Hz'], y=t['f1y_Hz'], t=t['ft_Hz'])
    # BK: T1 = 11.3 s assigned to x (0 deg wind nose-on to wing A, along the wing-A axis), T2 = 10.2 s to y
    return dict(x=1/t['T1_s'], y=1/t['T2_s'], t=1/t['Tt_s'])


summary = {}
for bid in L.BIDS:
    b = blds[bid]
    d0 = L.base_definition(b)
    tg = targets(b)
    s = dict(x=1.0, y=1.0, t=1.0)
    hist = []
    for it in range(30):
        d = L.apply_scale(d0, s['x'], s['y'], s['t'])
        ops = L.build_ops(d)
        modes = L.run_modal(ops, d, nmodes=20)
        fm = L.fundamental(modes)
        f = {k: fm[k]['f'] for k in 'xyt'}
        err = {k: f[k]/tg[k] - 1 for k in 'xyt'}
        hist.append(dict(it=it, f=f, err=err))
        if max(abs(v) for v in err.values()) < 5e-4:
            break
        for k in 'xyt':
            s[k] *= (tg[k]/f[k])**2
    # mode-shape exponent fit phi ~ (z/H)^beta (x mode, occupied part)
    zz = d['z']; H = b['height_m']
    phx = fm['x']['ux']/fm['x']['ux'][np.argmin(abs(zz - L.Z_OCC[bid]))]
    sel = (zz > 0.1*H) & (zz <= L.Z_OCC[bid] + 1e-6)
    beta = float(np.polyfit(np.log(zz[sel]/L.Z_OCC[bid]), np.log(np.abs(phx[sel])), 1)[0])
    cal = dict(target_Hz=tg, model_Hz=f, error_pct={k: 100*err[k] for k in 'xyt'},
               iterations=len(hist), scale=s, mode_shape_exponent_x=beta,
               total_mass_t=float(d['m'].sum()/1000), n_nodes=int(len(zz)),
               EIx_base_Nm2=float(d['EIx'][0]), EIy_base_Nm2=float(d['EIy'][0]), GJ_base_Nm2=float(d['GJ'][0]),
               EIx_top_Nm2=float(d['EIx'][-1]), taper=d0['taper'],
               higher_modes=[dict(f=md['f'], type=md['type'], mfrac=md['mfrac']) for md in modes[:12]])
    out = dict(building=bid, z_nodes=d['z'].tolist(), mass_kg_z=d['m'].tolist(), I_kgm2_z=d['Iz'].tolist(),
               EA=d['EA'].tolist(), EIx=d['EIx'].tolist(), EIy=d['EIy'].tolist(), GJ=d['GJ'].tolist(),
               scal=d['scal'].astype(int).tolist(), calibration=cal,
               notes=['element e spans node e -> e+1; node 0 is the base (z=0)',
                      'EIx = bending stiffness for x-sway, EIy for y-sway (N m2); GJ torsion (N m2/rad)',
                      'masses lumped at nodes; rotational inertia about z = m * polar radius of gyration of the plan'])
    with open(os.path.join(L.DATA, f'fem_model_{bid}.json'), 'w') as fo:
        json.dump(out, fo, indent=1)
    summary[bid] = cal
    print(f"{bid}: nodes {len(zz)}  mass {cal['total_mass_t']:.0f} t  iterations {len(hist)}")
    for k in 'xyt':
        print(f"   {k}: target {tg[k]:.4f} Hz  model {f[k]:.4f} Hz  err {100*err[k]:+.3f} %  scale {s[k]:.3f}")
    print('   first modes:', ', '.join(f"{md['f']:.3f}{md['type']}" for md in modes[:8]), f' beta_x={beta:.2f}')
