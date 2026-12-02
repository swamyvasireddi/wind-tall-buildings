#!/usr/bin/env python3
"""
fem/02_ssi.py - soil-structure interaction (SSI) for the three towers and ground states G1/G2/G3.

1. Soil profile (data/buildings.json sites): Gmax = rho Vs^2 for the site water table (G1). For other
   water tables Gmax ~ (sigma'v)^n  (n = 0.5 soils, 0.25 weak/weathered rock; Hardin & Drnevich 1972,
   Seed & Idriss 1970 for sands; reduced exponent for cemented/rock layers). G3 adds 1.5 m standing
   water (no change of sigma'v vs G2) and softens the top 5 m (G x 0.6).
   Wind-level strain compatibility G/Gmax = 0.6 (soil), 0.8 (weathered rock)
   (Vucetic & Dobry 1991 curves at gamma ~ 1e-4..1e-3 under cyclic wind loading; Poulos 2016 practice).
2. Raft impedance: Gazetas (1991) static stiffness of an arbitrarily shaped foundation on a half-space
   with the embedment factors (trench + sidewall contact) as tabulated in NIST GCR 12-917-21 (2012);
   half-space G from the travel-time averaged effective profile velocity over zp = sqrt(A/4) (sway,
   vertical, torsion) or (3I/4)^(1/4) (rocking) below the raft (NIST GCR 12-917-21; Stewart et al. 2003).
3. Pile group: single-pile axial stiffness Randolph & Wroth (1978); fixed-head lateral stiffness
   Randolph (1981); group stiffness n^(1-e) K1 (Fleming et al. 1992 / Randolph 1994), e_v = 0.5,
   e_h = 0.4; group rocking/torsion from rigid-cap kinematics.
4. Piled raft: Randolph (1994) / Clancy & Randolph (1993) raft-pile interaction (alpha_rp = 0.8), written as a
   symmetric flexibility matrix so that it stays valid when the raft is stiffer than the pile group (see combine()).
5. Dashpots (documentation only, not used in the response): Wolf (1994) cone-model high-frequency
   dashpots C = rho V A (V = Vs for sway/torsion, Vp-limited Vla for vertical/rocking).
6. OpenSees modal analysis with the base node on zeroLength springs; raft mass lumped at the base.
   Also static flexibility matrices (unit-load method) for the response engine.

Outputs: data/fem_<BID>.json (DESIGN_BASIS schema) and data/fem_<BID>_flex.npz.
"""
import json, os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import femlib as L

GW = 9.81       # kN/m3 unit weight of water
E_PILE = 30.0e9
ALPHA_RP = 0.8
E_V, E_H = 0.5, 0.4
GG0 = {'soil': 0.6, 'rock': 0.8}

blds, sites = L.load_buildings()


def is_rock(name):
    return any(w in name for w in ('basalt', 'calcarenite', 'sandstone', 'siltstone', 'conglomerate', 'rock'))


def soil_profile(site, state):
    """Return function G(z) [Pa], nu(z), rho(z) for ground state 'G1'|'G2'|'G3' on a 0.25 m grid to 200 m."""
    lay = site['layers']
    zg = np.arange(0.125, 200.0, 0.25)
    gam = np.zeros_like(zg); Vs = np.zeros_like(zg); nu = np.zeros_like(zg); rock = np.zeros_like(zg, bool)
    for l in lay:
        s = (zg >= l['top']) & (zg < l['bot'])
        gam[s] = l['gamma']; Vs[s] = l['Vs']; nu[s] = l['nu']; rock[s] = is_rock(l['soil'])
    sv = np.cumsum(gam*0.25) - gam*0.125                    # total vertical stress kPa (no surcharge)

    def eff(wt):
        u = GW*np.clip(zg - wt, 0, None)
        return sv - u
    s1 = eff(site['water_table_normal_m'])
    st = s1 if state == 'G1' else eff(0.0)                  # G2, G3: WT at surface (standing water: no change of sigma')
    n = np.where(rock, 0.25, 0.5)
    Gmax = gam*1000/9.81*Vs**2*(st/s1)**n
    G = Gmax*np.where(rock, GG0['rock'], GG0['soil'])
    if state == 'G3':
        G = np.where(zg < 5.0, 0.6*G, G)
    return dict(z=zg, G=G, Gmax=Gmax, nu=nu, rho=gam*1000/9.81, Vs_eff=np.sqrt(G/(gam*1000/9.81)), sig_eff=st)


def avg(prof, key, z0, z1):
    s = (prof['z'] >= z0) & (prof['z'] < z1)
    return float(prof[key][s].mean())


def G_travel_time(prof, z0, zp):
    """NIST GCR 12-917-21 (2012) / Stewart et al. (2003) effective profile velocity: travel-time averaged
    Vs over depth zp below the foundation base -> G = rho Vs_avg^2 (strain-compatible, state-adjusted)."""
    s = (prof['z'] >= z0) & (prof['z'] < z0 + zp)
    vs = prof['Vs_eff'][s]
    Vavg = zp/np.sum(0.25/vs)
    return float(prof['rho'][s].mean()*Vavg**2)


def foundation_geometry(b):
    f = b['foundation']
    if 'raft_LxBxt_m' in f:
        Lr, Br, t = f['raft_LxBxt_m']
        if b['id'] == 'B50':
            Lx, Ly = Br, Lr          # 55 m raft side parallel to the 45.72 m building face (y)
        else:
            Lx, Ly = Lr, Br
        poly = [[-Lx/2, -Ly/2], [Lx/2, -Ly/2], [Lx/2, Ly/2], [-Lx/2, Ly/2]]
        n = f['piles']['n']
        if b['id'] == 'B50':
            nx, ny = 8, 12
        else:
            nx = ny = int(round(math.sqrt(n)))
        xs = (np.arange(nx) + 0.5)*Lx/nx - Lx/2
        ys = (np.arange(ny) + 0.5)*Ly/ny - Ly/2
        X, Y = np.meshgrid(xs, ys)
        piles = np.c_[X.ravel(), Y.ravel()]
    else:
        t = f['raft_thickness_m']
        P0 = np.asarray(b['tiers'][0]['polygon'])
        sc = math.sqrt(f['raft_area_m2']/L.poly_props(P0)['A'])
        poly = (P0*sc).tolist()
        n = f['piles']['n']
        from matplotlib.path import Path
        pth = Path(np.asarray(poly))
        best = None
        for s in np.arange(4.0, 8.0, 0.01):
            g = np.arange(-80, 80 + 1e-9, s)
            X, Y = np.meshgrid(g, g)
            pts = np.c_[X.ravel(), Y.ravel()]
            ins = pts[pth.contains_points(pts, radius=-1.0)]
            if best is None or abs(len(ins) - n) < abs(len(best) - n):
                best = ins
            if len(ins) == n:
                break
        piles = best
    pp = L.poly_props(poly)
    P = np.asarray(poly)
    return dict(poly=poly, t=t, D=f['raft_depth_m'], A=pp['A'], Ixx=pp['Ixx'], Iyy=pp['Iyy'], J=pp['J'],
                Lx=float(np.ptp(P[:, 0])), Ly=float(np.ptp(P[:, 1])),
                perim=float(np.sum(np.hypot(*(np.roll(P, -1, 0) - P).T))),
                piles=piles, d=f['piles']['d_m'], Lp=f['piles']['L_m'])


def gazetas_raft(fg, prof):
    """Embedded-raft static stiffnesses in building axes: kx, ky, kz, krx (about x), kry (about y), kt."""
    D = fg['D']
    xlong = fg['Lx'] >= fg['Ly']
    Lh, Bh = max(fg['Lx'], fg['Ly'])/2, min(fg['Lx'], fg['Ly'])/2   # half-dimensions of circumscribed rectangle
    chi = fg['A']/(4*Lh**2)
    BL = Bh/Lh
    # inertias about the long (I_L: about axis parallel to long side) and short axes
    I_aboutX = fg['Ixx']; I_aboutY = fg['Iyy']
    I_about_long = I_aboutX if xlong else I_aboutY
    I_about_short = I_aboutY if xlong else I_aboutX
    BAe = math.sqrt(fg['A']/4); BIe = (0.75*max(fg['Ixx'], fg['Iyy']))**0.25
    Gh = G_travel_time(prof, D, BAe); Gr = G_travel_time(prof, D, BIe)
    nu = avg(prof, 'nu', D, D + BIe)
    Gs = avg(prof, 'G', 0.0, D)                               # sidewall soil
    rw = Gs/Gh; rwr = Gs/Gr
    Kz = 2*Gr*Lh/(1 - nu)*(0.73 + 1.54*chi**0.75)
    K_short = 2*Gh*Lh/(2 - nu)*(2 + 2.5*chi**0.85)             # translation parallel to the short side
    K_long = K_short - 0.2*Gh*Lh/(0.75 - nu)*(1 - BL)          # translation parallel to the long side
    Kr_long = Gr/(1 - nu)*I_about_long**0.75*(1/BL)**0.25*(2.4 + 0.5*BL)   # rocking about the long axis
    Kr_short = 3*Gr/(1 - nu)*I_about_short**0.75*(1/BL)**0.15              # rocking about the short axis
    Kt = Gh*fg['J']**0.75*(4 + 11*(1 - BL)**10)
    # embedment (full sidewall contact dw = D); sidewall terms scaled by G_side/G_base
    dw = D; Aw = fg['perim']*dw; zw = dw/2
    ez = (1 + D/(21*Bh)*(1 + 1.3*BL))*(1 + 0.2*rwr*(Aw/(4*Bh*Lh))**(2/3))
    e_short = (1 + 0.15*math.sqrt(D/Bh))*(1 + 0.52*rw*(zw*Aw/(Bh*Lh**2))**0.4)
    e_long = (1 + 0.15*math.sqrt(D/Lh))*(1 + 0.52*rw*(zw*Aw/(Lh*Bh**2))**0.4)
    er_long = 1 + rwr*1.26*(dw/Bh)*(1 + (dw/Bh)*(dw/D)**-0.2*BL**0.5)
    er_short = 1 + rwr*0.92*(dw/Lh)**0.6*(1.5 + (dw/Lh)**1.9*(dw/D)**-0.6)
    et = 1 + rw*1.4*(1 + BL)*(dw/Bh)**0.9
    K = dict(kz=Kz*ez, kt=Kt*et)
    if xlong:
        K.update(kx=K_long*e_long, ky=K_short*e_short, krx=Kr_long*er_long, kry=Kr_short*er_short)
    else:
        K.update(ky=K_long*e_long, kx=K_short*e_short, kry=Kr_long*er_long, krx=Kr_short*er_short)
    rho = avg(prof, 'rho', D, D + 2*Bh); Vs = math.sqrt(Gh/rho)
    Vla = min(3.4/(math.pi*(1 - nu)), 2.0)*Vs
    C = dict(cx=rho*Vs*fg['A'], cy=rho*Vs*fg['A'], cz=rho*Vla*fg['A'], crx=rho*Vla*fg['Ixx'],
             cry=rho*Vla*fg['Iyy'], ct=rho*Vs*fg['J'])
    return K, C, dict(G_sway_MPa=Gh/1e6, G_rock_MPa=Gr/1e6, G_side_MPa=Gs/1e6, nu=nu, zp_sway_m=BAe, zp_rock_m=BIe)


def pile_single(fg, prof):
    D = fg['D']; Lp = fg['Lp']; r0 = fg['d']/2
    zt = D + Lp
    GL = avg(prof, 'G', zt - 1.0, zt); Gm = avg(prof, 'G', D, zt); Gb = avg(prof, 'G', zt, zt + 4*fg['d'])
    nu = avg(prof, 'nu', D, zt)
    rho_ = Gm/GL; xi = GL/Gb; eta = 1.0; lam = E_PILE/GL
    rm = (0.25 + xi*(2.5*rho_*(1 - nu) - 0.25))*Lp
    zeta = math.log(rm/r0)
    muL = math.sqrt(2/(zeta*lam))*Lp/r0
    tt = math.tanh(muL)/muL
    num = 4*eta/((1 - nu)*xi) + 2*math.pi*rho_/zeta*tt*Lp/r0
    den = 1 + 1/(math.pi*lam)*4*eta/((1 - nu)*xi)*tt*Lp/r0
    Kv = GL*r0*num/den
    # lateral, fixed head (Randolph 1981)
    Gc = Gm
    for _ in range(5):
        lc = 2*r0*(E_PILE/Gc)**(2/7)
        Gc = avg(prof, 'G', D, D + max(lc, 1.0))
    Gq = avg(prof, 'G', D, D + lc/4 + 0.5); Gh_ = avg(prof, 'G', D, D + lc/2 + 0.5)
    rc = min(1.0, Gq/Gh_ if Gh_ > 0 else 1.0)
    Gs = Gc*(1 + 0.75*nu)
    coef = (E_PILE/Gc)**(1/7)/(rc*Gs)/(lc/2)*(0.27 - 0.3**2/(0.8*math.sqrt(rc)))
    Kh = 1/coef
    return dict(Kv=Kv, Kh=Kh, lc=lc, GL_MPa=GL/1e6, Gc_MPa=Gc/1e6)


def combine(Kp, Kr):
    """Piled raft from the symmetric 2x2 flexibility matrix [[1/Kp, c],[c, 1/Kr]], c = a/max(Kp,Kr), equal
    displacement of raft and pile heads (rigid cap). For Kr <= Kp this is exactly Randolph (1994):
    K = (Kp + Kr(1-2a))/(1 - a^2 Kr/Kp), X = Kr(1-a)/(Kp + Kr(1-2a)); for Kr > Kp (raft stiffer than the
    group, where the closed form loses positive-definiteness) the cross-flexibility is referred to Kr."""
    a = ALPHA_RP
    f11, f22, c = 1/Kp, 1/Kr, a/max(Kp, Kr)
    det = f11*f22 - c**2
    K = (f11 + f22 - 2*c)/det
    X = (f11 - c)/(f11 + f22 - 2*c)          # raft share of the load
    return K, X


def ssi_springs(b, state):
    site = sites[b['site']]
    prof = soil_profile(site, state)
    fg = foundation_geometry(b)
    Kr, C, gr = gazetas_raft(fg, prof)
    p1 = pile_single(fg, prof)
    n = len(fg['piles'])
    Kgv = n**(1 - E_V)*p1['Kv']; Kgh = n**(1 - E_H)*p1['Kh']
    x, y = fg['piles'][:, 0], fg['piles'][:, 1]
    Kp = dict(kz=Kgv, kx=Kgh, ky=Kgh, krx=Kgv/n*(y**2).sum(), kry=Kgv/n*(x**2).sum(),
              kt=Kgh/n*(x**2 + y**2).sum())
    K = {}; X = {}
    for k in Kp:
        K[k], X[k] = combine(Kp[k], Kr[k])
    wt = site['water_table_normal_m'] if state == 'G1' else 0.0
    hw = 1.5 if state == 'G3' else 0.0
    head = max(0.0, fg['D'] - wt) + hw                          # uplift head on raft underside (m)
    return dict(K=K, K_raft=Kr, K_piles=Kp, raft_share=X, C=C, raft_soil=gr, pile=p1, n_piles=n,
                water_table_m=wt, standing_water_m=hw, uplift_head_m=head, fg=fg, prof=prof)


def gen_mass(defn, md, typ, bm):
    m, Iz = defn['m'], defn['Iz']
    gm = (m*(md['ux']**2 + md['uy']**2 + md['uz']**2)).sum() + (Iz*md['rz']**2).sum()
    gm += bm[0]*(md['ux'][0]**2 + md['uy'][0]**2) + bm[1]*md['rxb']**2 + bm[2]*md['ryb']**2 + bm[3]*md['rz'][0]**2
    return gm


def main():
    shifts = {}
    for bid in L.BIDS:
        b = blds[bid]
        mj = json.load(open(os.path.join(L.DATA, f'fem_model_{bid}.json')))
        defn = dict(z=np.array(mj['z_nodes']), m=np.array(mj['mass_kg_z']), Iz=np.array(mj['I_kgm2_z']),
                    EA=np.array(mj['EA']), EIx=np.array(mj['EIx']), EIy=np.array(mj['EIy']), GJ=np.array(mj['GJ']))
        z = defn['z']; iocc = int(np.argmin(abs(z - L.Z_OCC[bid])))
        out = dict(building=bid, z_nodes=z.tolist(), z_occ=float(z[iocc]), i_occ=iocc,
                   mass_kg_z=defn['m'].tolist(), I_kgm2_z=defn['Iz'].tolist(), calibration=mj['calibration'],
                   ground={}, units=dict(springs='N/m, N m/rad', dashpots='N s/m, N m s/rad', M_gen='kg (x,y; phi=1 at z_occ) or kg m2 (t)'))
        flex = dict(z=z)
        states = ['FB'] + L.GROUNDS
        for st in states:
            if st == 'FB':
                ops = L.build_ops(defn); bm = (0, 0, 0, 0); S = None
            else:
                S = ssi_springs(b, st)
                fg = S['fg']
                mr = L.RHO_CONC*fg['A']*fg['t']
                bm = (mr, mr*(fg['Ly']**2 + fg['t']**2)/12, mr*(fg['Lx']**2 + fg['t']**2)/12, mr*fg['J']/fg['A'])
                ops = L.build_ops(defn, springs=S['K'], base_mass=bm)
            lam = ops.eigen(20)
            modes = []
            for k, l in enumerate(lam):
                md = dict(f=math.sqrt(l)/(2*math.pi))
                for nm, dof in (('ux', 1), ('uy', 2), ('uz', 3), ('rz', 6)):
                    md[nm] = np.array([ops.nodeEigenvector(i + 1, k + 1, dof) for i in range(len(z))])
                md['rxb'] = ops.nodeEigenvector(1, k + 1, 4); md['ryb'] = ops.nodeEigenvector(1, k + 1, 5)
                m, Iz = defn['m'], defn['Iz']
                en = [(m*md['ux']**2).sum(), (m*md['uy']**2).sum(), (Iz*md['rz']**2).sum(), (m*md['uz']**2).sum()]
                md['type'] = 'xytz'[int(np.argmax(en))]
                tot = sum(en)
                md['mfrac'] = dict(x=(m*md['ux']).sum()**2/tot/m.sum(), y=(m*md['uy']).sum()**2/tot/m.sum(),
                                   t=(Iz*md['rz']).sum()**2/tot/Iz.sum())
                modes.append(md)
            fm = L.fundamental(modes)
            mlist = []
            for typ in 'xyt':
                md = fm[typ]
                key = {'x': 'ux', 'y': 'uy', 't': 'rz'}[typ]
                sc = md[key][iocc]
                for nm in ('ux', 'uy', 'uz', 'rz'):
                    md[nm] = md[nm]/sc
                md['rxb'] /= sc; md['ryb'] /= sc
                M = gen_mass(defn, md, typ, bm)
                mlist.append(dict(type=typ, f=md['f'], phi_z=[round(float(v), 6) for v in md[key]], M_gen=float(M),
                                  base_rot_per_unit=float(md['ryb'] if typ == 'x' else (md['rxb'] if typ == 'y' else 0.0)),
                                  base_disp_per_unit=float(md[key][0]), eff_mass_frac=md['mfrac'][typ]))
            gd = dict(freqs_Hz=[round(m_['f'], 5) for m_ in modes[:12]],
                      mode_types=[m_['type'] for m_ in modes[:12]], modes=mlist)
            if S is not None:
                gd['springs'] = {k: float(v) for k, v in S['K'].items()}
                gd['springs_raft_only'] = {k: float(v) for k, v in S['K_raft'].items()}
                gd['springs_pile_group'] = {k: float(v) for k, v in S['K_piles'].items()}
                gd['raft_load_share'] = {k: float(v) for k, v in S['raft_share'].items()}
                gd['dashpots_doc'] = {k: float(v) for k, v in S['C'].items()}
                gd['soil'] = S['raft_soil']; gd['single_pile'] = S['pile']
                gd['foundation'] = dict(water_table_m=S['water_table_m'], standing_water_m=S['standing_water_m'],
                                        uplift_head_m=S['uplift_head_m'], raft_mass_kg=bm[0], raft_area_m2=S['fg']['A'],
                                        raft_Ixx_m4=S['fg']['Ixx'], raft_Iyy_m4=S['fg']['Iyy'],
                                        raft_Lx_m=S['fg']['Lx'], raft_Ly_m=S['fg']['Ly'], raft_t_m=S['fg']['t'],
                                        raft_depth_m=S['fg']['D'], n_piles=S['n_piles'],
                                        pile_xy=np.round(S['fg']['piles'], 3).tolist(), raft_polygon=S['fg']['poly'])
                pr = S['prof']; sel = pr['z'] < 60
                gd['profile'] = dict(z=pr['z'][sel][::8].round(2).tolist(), G_MPa=(pr['G'][sel][::8]/1e6).round(2).tolist(),
                                     Gmax_MPa=(pr['Gmax'][sel][::8]/1e6).round(2).tolist(), sig_eff_kPa=pr['sig_eff'][sel][::8].round(1).tolist())
            if st == 'FB':
                out['fixed_base'] = gd
            else:
                out['ground'][st] = gd
            for dof, nm in ((1, 'x'), (2, 'y'), (6, 't')):
                flex[f'F{nm}_{st}'] = L.flexibility(ops, defn, dof)
            print(f"{bid} {st}: fx={fm['x']['f']:.4f} fy={fm['y']['f']:.4f} ft={fm['t']['f']:.4f} Hz", end='')
            if S is not None:
                print('  K(GN/m, GNm/rad): ' + ' '.join(f"{k}={v/1e9:.3g}" for k, v in S['K'].items()), end='')
            print()
        fb = out['fixed_base']['modes']
        shifts[bid] = {st: {m_['type']: 100*(m_['f']/fb[i]['f'] - 1) for i, m_ in enumerate(out['ground'][st]['modes'])}
                       for st in L.GROUNDS}
        out['ssi_freq_shift_pct'] = shifts[bid]
        with open(os.path.join(L.DATA, f'fem_{bid}.json'), 'w') as fo:
            json.dump(out, fo, indent=1)
        np.savez_compressed(os.path.join(L.DATA, f'fem_{bid}_flex.npz'), **flex)
    print(json.dumps(shifts, indent=1))


if __name__ == '__main__':
    main()
