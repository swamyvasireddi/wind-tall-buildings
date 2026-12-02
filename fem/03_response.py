#!/usr/bin/env python3
"""
fem/03_response.py - frequency-domain wind-response engine -> data/response_grid.json,
dashboard/data/response_grid.js (window.RESPONSE) and dashboard/data/fem_modes.js (window.FEM).

Grid: building x air (A1-A6) x ground (G1-G3) x terrain (T0,T2,T3,T4) x direction (2 per building) x V_ref 10..70.
Re-runnable: picks up data/cfd_<BID>_<dir>.json and data/cfd_unsteady_<BID>.json whenever they exist
(otherwise clearly-labelled literature coefficients, meta.aero_source = "literature").

Method summary (equations and references in fem/README.md):
 * Wind: EN 1991-1-4 log law Vm = kr ln(z/z0) V_ref, Iu = 1/ln(z/z0), sigma_u = kr V_ref, z clipped to
   [zmin, 1000 m]; integral scale L(z) = 300 (z/200)^(0.67+0.05 ln z0) (EN 1991-1-4 B.1);
   von Karman spectrum; Davenport vertical coherence exp(-Cz f dz/Vm), Cz = 10; lateral (width) admittance
   J(eta) = 2/eta^2 (eta - 1 + e^-eta), eta = Cy f b / Vm, Cy = 16 (Vickery 1970).
 * Along-wind (drag) loads: quasi-steady, p' = 2 pbar u'/Vm. Background by quasi-static covariance through the
   OpenSees flexibility matrix (all modes), resonant by the fundamental modes (x, y) with modal CQC cross-term,
   along-wind aerodynamic damping rho Cd b Vm phi^2/(4 pi f M).
 * Across-wind (wake) loads: sectional rms lift CL' with a Gaussian band spectrum centred on the local shedding
   frequency fs(z) = St Vm(z)/b(z), bandwidth B = 0.1 + 2 Iu (Vickery & Clark 1972; Holmes 2015 s.5.5),
   spanwise correlation exp(-dz/(lambda b)), lambda = 2.5 (rect./square), 1.5 for the Y-plan (setbacks + 3 wings
   disorganise shedding: Irwin, Kilpatrick & Frisque 2008; Irwin 2009).
 * Torsion: AIJ-type two-component model (buffeting + shedding peak) with sectional rms torque coefficient
   CT' (normalised by q b d per unit height); see README for the assumptions.
 * Peaks: mean + sqrt((gB sB)^2 + (gR sR)^2); gB = 3.5, gR Davenport (T = 600 s).
 * Comfort: combined SRSS corner acceleration at the top occupied floor vs NBCC/ISO-10137-style limits.
 * Foundation: raft edge pressure (all load to raft) and pile axial load (all load to piles, rigid cap) - the two
   conservative bounds; buoyancy from the ground-state water table; rocking rotation M/K_rock.
"""
import json, os, sys, math, datetime, glob
import numpy as np
from scipy.special import erf
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import femlib as L
from common.air import moist_air_density, kinematic_viscosity

G_ACC = 9.81
AIR = [('A1', 'Standard air', 15, 60, 1013.25, 0.0), ('A2', 'Hot and humid', 40, 80, 1005, 0.0),
       ('A3', 'Cold and dry', -10, 30, 1025, 0.0), ('A4', 'Monsoon rain storm', 27, 100, 1000, 50.0),
       ('A5', 'Tropical cyclone core', 28, 95, 960, 0.0), ('A6', 'Hot desert (shamal)', 45, 15, 1000, 0.0)]
TERRAIN = [('T0', 0.003, 1.0), ('T2', 0.05, 2.0), ('T3', 0.3, 5.0), ('T4', 1.0, 10.0)]
VREF = np.arange(10, 71, 2).astype(float)
Z_GRAD = 1000.0
CZ, CY = 10.0, 16.0
GB = 3.5
T_AVG = 600.0
def _comfort():
    """Comfort limits: research/criteria.json (dashboard_default + ISO 10137 1-yr curves), with fall-back values."""
    c = dict(perception_mg=5.0, residential_mg=15.0, hotel_mg=20.0, office_mg=25.0, warn_factor=0.8)
    iso = None
    try:
        cj = json.load(open(os.path.join(L.ROOT, 'research', 'criteria.json')))
        dd = cj.get('dashboard_default', {})
        for k in ('residential_mg', 'hotel_mg', 'office_mg', 'warn_factor'):
            if k in dd: c[k] = float(dd[k])
        iso = cj.get('ISO10137_2007')
    except Exception as ex:
        print('WARNING: research/criteria.json not read', ex)
    c['occupancy'] = {'B50': 'office', 'B100': 'hotel', 'BK': 'residential'}
    c['return_period_yr'] = 10
    c['rule'] = ('per building: limit = <occupancy>_mg (B50 office, B100 mixed-use/hotel, BK residential top floors); '
                 'ok a_comb < warn_factor x limit, warn up to the limit, fail above')
    c['source'] = ('NBCC 2015 Commentary I practice values 15/20/25 milli-g (10-yr; Isyumov 1995; Denoon & Strobel 2012), '
                   'from research/criteria.json. Strictly applicable to 1-10-yr winds (about 0.75-0.85 x the 50-yr V_ref).')
    if iso:
        c['iso10137_1yr'] = {k: iso[k] for k in ('freqs_Hz', 'residential_mg', 'office_mg', 'hotel_mg') if k in iso}
    return c


COMFORT = _comfort()

# ----------------------------------------------------------------- literature aerodynamic defaults
# Cd: mean sectional drag (wind axes) normalised by q(z) b(z), b = projected width normal to the wind.
# St on b; CL' sectional rms lift (3D, turbulent boundary layer); CT' sectional rms torque on q b d.
# CL' chosen so that the implied rms base-moment coefficient C_ML' = sigma_M/(q_H b H^2) is ~0.12 for the square and
# CAARC-0 sections in T3 (literature 0.10-0.13: Kareem 1982; Lin et al. 2005; TPU database) - see fem/_diag_aero.py.
LIT = {
    ('B50', 0): dict(Cd=1.4, St=0.10, CL=0.34, CT=0.06, lam=2.5, src='CAARC, wind on wide face (D/B = 0.67): Cd ~1.3-1.5, '
                     'St ~0.10, CL\' ~0.34 (Melbourne 1980; Obasaju 1992; Holmes 2015)'),
    ('B50', 90): dict(Cd=1.1, St=0.10, CL=0.30, CT=0.05, lam=2.5, src='CAARC, wind on narrow face (D/B = 1.5): Cd ~1.0-1.2, '
                      'St ~0.10 (reattachment), CL\' ~0.3 (ESDU 71016; Holmes 2015)'),
    ('B100', 0): dict(Cd=1.35, St=0.12, CL=0.38, CT=0.07, lam=2.5, src='square prism in turbulent BL: Cd ~1.3-1.4, St ~0.12, '
                      'CL\' ~0.38 (Vickery 1966; Tamura/TPU aerodynamic database; Holmes 2015)'),
    ('B100', 45): dict(Cd=1.0, St=0.13, CL=0.27, CT=0.04, lam=2.5, src='square at 45 deg, on projected diagonal width: '
                       'Cd ~1.0, CL\' ~0.27, weaker shedding (Tamura & Miyagi 1999; TPU database)'),
    ('BK', 0): dict(Cd=1.0, St=0.14, CL=0.25, CT=0.04, lam=1.5, src='Y/tri-lobed plan with rounded tips and spiral '
                    'setbacks: reduced, de-correlated shedding (Irwin, Kilpatrick & Frisque 2008; Irwin 2009) - assumed'),
    ('BK', 60): dict(Cd=1.1, St=0.14, CL=0.22, CT=0.04, lam=1.5, src='as BK 0 deg, wind into a notch - assumed'),
}
CL_2D_TO_3D = 0.4     # 2D URANS rms lift (smooth flow, infinite span) -> 3D sectional value in a turbulent BL (Vickery 1966)


def load_aero(bid, theta):
    a = dict(LIT[(bid, theta)])
    a['source'] = 'literature'
    a['Cfx_z'] = a['Cfy_z'] = a['Cmz_z'] = a['levels_z'] = None
    fn = os.path.join(L.DATA, f'cfd_{bid}_{theta}.json')
    if os.path.exists(fn):
        try:
            c = json.load(open(fn))
            if c.get('levels_z') and c.get('Cfx_z'):
                a.update(levels_z=c['levels_z'], Cfx_z=c['Cfx_z'], Cfy_z=c.get('Cfy_z'), Cmz_z=c.get('Cmz_z'))
                a['source'] = 'cfd'
                a['src'] = f"CFD {os.path.basename(fn)} ({c.get('notes', '')})"[:300]
        except Exception as ex:
            print('WARNING: could not read', fn, ex)
    fu = os.path.join(L.DATA, f'cfd_unsteady_{bid}.json')
    if os.path.exists(fu):
        try:
            u = json.load(open(fu))
            # per-direction values only (directions{"<deg>": {...}}); legacy flat {St, CL_rms} only if no directions{}
            dd = u.get('directions')
            if isinstance(dd, dict):
                d = dd.get(str(theta)) or dd.get(str(float(theta))) or {}
            else:
                d = {'St': u.get('St'), 'CL_rms': u.get('CL_rms')}
            St = d.get('St'); CL = d.get('CL_rms')
            per = d.get('periods_analysed', 99)
            is2d = '2-d' in str(u.get('method', '')).lower() or '2d' in str(u.get('method', '')).lower()
            msgs = []
            # plausibility gates: a converged shedding analysis (>= 10 periods) with a physically meaningful St and CL'
            if St is not None and 0.06 <= float(St) <= 0.25 and per >= 10:
                a['St'] = float(St); msgs.append(f'St {float(St):.3f} from CFD')
            elif St is not None:
                msgs.append(f'CFD St {float(St):.3g} rejected (outside 0.06-0.25 or < 10 shedding periods: {per:.1f})')
            if CL is not None and 0.05 <= float(CL) <= 2.5 and per >= 10:
                fac = CL_2D_TO_3D if is2d else 1.0
                a['CL'] = float(CL)*fac; msgs.append(f"CL' {float(CL):.3f} x {fac} from CFD")
            elif CL is not None:
                msgs.append(f'CFD CL_rms {float(CL):.3g} rejected (outside 0.05-2.5 or < 10 shedding periods)')
            if msgs:
                a['unsteady_status'] = '; '.join(msgs) + ' - literature values kept where rejected'
        except Exception as ex:
            print('WARNING: could not read', fu, ex)
    return a


def peak_factor(f, T=T_AVG):
    x = np.sqrt(2*np.log(np.maximum(f*T, 1.5)))
    return x + 0.5772/x


def cqc(f1, f2, z1, z2):
    r = f2/f1
    return 8*np.sqrt(z1*z2)*(z1 + r*z2)*r**1.5/((1 - r**2)**2 + 4*z1*z2*r*(1 + r**2) + 4*(z1**2 + z2**2)*r**2)


class Building:
    def __init__(self, bid):
        self.bid = bid
        blds, _ = L.load_buildings()
        self.b = b = blds[bid]
        self.fem = fem = json.load(open(os.path.join(L.DATA, f'fem_{bid}.json')))
        self.flex = np.load(os.path.join(L.DATA, f'fem_{bid}_flex.npz'))
        z = np.array(fem['z_nodes']); self.zall = z
        self.z = z[1:]; n = self.n = len(self.z)
        self.m = np.array(fem['mass_kg_z'])[1:]; self.Iz = np.array(fem['I_kgm2_z'])[1:]
        self.iocc = fem['i_occ'] - 1; self.zocc = fem['z_occ']
        dz = np.zeros(n)
        zz = z
        for i in range(1, len(zz)):
            lo = (zz[i] - zz[i - 1])/2
            hi = (zz[i + 1] - zz[i])/2 if i + 1 < len(zz) else 0.0
            dz[i - 1] = lo + hi
        self.dz = dz
        self.zeta = b['damping_ratio']
        self.rc = L.corner_radius(b, self.zocc - 0.1)
        self.occ = self.z <= self.zocc + 1e-6
        f = fem['ground']['G1']['foundation']
        self.W = (self.m.sum() + f['raft_mass_kg'])*G_ACC/1e3          # kN
        self.dirs = b['cfd_directions_deg']

    def geom(self, theta):
        bw = np.zeros(self.n); dd = np.zeros(self.n)
        for i, zi in enumerate(self.z):
            t = L.tier_at(self.b, zi - 1e-3)
            bw[i], dd[i] = L.projected_width(t['polygon'], theta)
        return bw, dd

    def modes(self, g):
        G = self.fem['ground'][g]
        out = {}
        for md in G['modes']:
            out[md['type']] = dict(f=md['f'], phi=np.array(md['phi_z'])[1:], M=md['M_gen'])
        return out


def wind(z, z0, zmin, V):
    kr = 0.19*(z0/0.05)**0.07
    ze = np.clip(z, zmin, Z_GRAD)
    lnz = np.log(ze/z0)
    Vm = kr*lnz*V
    Iu = 1/lnz
    Lu = 300*(np.maximum(ze, zmin)/200)**(0.67 + 0.05*np.log(z0))
    return Vm, Iu, Lu, kr*V


def vk(f, Lu, Vm):
    """one-sided von Karman spectrum / sigma_u^2  (per Hz); f (...,nf), Lu, Vm (n,1)."""
    nL = f*Lu/Vm
    return 4*Lu/Vm/(1 + 70.8*nL**2)**(5/6)


def gauss_band(f, fs, Bw):
    s = np.exp(-((1 - f/fs)/Bw)**2)/(np.sqrt(np.pi)*Bw*fs)
    return s/(0.5*(1 + erf(1/Bw)))


def width_adm(f, b, Vm):
    eta = np.maximum(CY*f*b/Vm, 1e-9)
    return np.where(eta < 1e-4, 1.0, 2/eta**2*(eta - 1 + np.exp(-eta)))


FGRID = np.logspace(np.log10(0.001), np.log10(5.0), 360)
WF = np.gradient(FGRID)     # trapezoid-like weights on the log grid


def spectra_unit(B, aero, bw, dd, z0, zmin, V, fevals, use_adm=True):
    """rho = 1 load statistics for one (direction, terrain, V_ref):
    mean drag/lift/torque loads (N), background covariances C_D, C_L, C_T (n x n), and cross-spectral matrices
    S_D, S_L, S_T evaluated at the requested frequencies fevals (list) -> arrays (nfe, n, n)."""
    z, dzt = B.z, B.dz
    Vm, Iu, Lu, su = wind(z, z0, zmin, V)
    q = 0.5*Vm**2
    Cd, CLm, Cm = aero['Cd_z'], aero['CLmean_z'], aero['Cm_z']
    PD = q*bw*Cd*dzt; PL = q*bw*CLm*dzt; PT = q*bw**2*Cm*dzt
    A = 2*PD/Vm
    absdz = np.abs(z[:, None] - z[None, :])
    Vbar = 0.5*(Vm[:, None] + Vm[None, :])
    bbar = 0.5*(bw[:, None] + bw[None, :])
    rhoL = np.exp(-absdz/(aero['lam']*bbar))
    rhoT = np.exp(-absdz/(2.0*bbar))
    sL = q*bw*aero['CL']*dzt
    sT = q*bw*dd*aero['CT']*dzt
    Bw = 0.1 + 2*Iu
    fs = aero['St']*Vm/bw

    def drag_a(f):
        f = np.atleast_1d(f)[None, :]
        Su = su**2*vk(f, Lu[:, None], Vm[:, None])
        J = width_adm(f, bw[:, None], Vm[:, None]) if use_adm else 1.0
        return A[:, None]*np.sqrt(Su*J)                     # (n, nf)

    def lift_s(f):
        f = np.atleast_1d(f)[None, :]
        return np.sqrt(gauss_band(f, fs[:, None], Bw[:, None]))

    def tors_s(f):
        f = np.atleast_1d(f)[None, :]
        return np.sqrt(0.5*gauss_band(f, fs[:, None], 1.5*Bw[:, None]) + 0.5*vk(f, Lu[:, None], Vm[:, None]))

    # background covariances
    aD = drag_a(FGRID)
    coh = np.exp(-CZ*FGRID[None, None, :]*absdz[:, :, None]/Vbar[:, :, None])
    CD = np.einsum('if,kf,ikf,f->ik', aD, aD, coh, WF, optimize=True)
    ls = lift_s(FGRID)
    CL = np.outer(sL, sL)*rhoL*np.einsum('if,kf,f->ik', ls, ls, WF, optimize=True)
    ts = tors_s(FGRID)
    CT = np.outer(sT, sT)*rhoT*np.einsum('if,kf,f->ik', ts, ts, WF, optimize=True)
    fe = np.asarray(fevals)
    aDe = drag_a(fe)
    cohe = np.exp(-CZ*fe[:, None, None]*absdz[None]/Vbar[None])
    SD = aDe.T[:, :, None]*aDe.T[:, None, :]*cohe
    lse = lift_s(fe)
    SL = np.outer(sL, sL)[None]*rhoL[None]*(lse.T[:, :, None]*lse.T[:, None, :])
    tse = tors_s(fe)
    ST = np.outer(sT, sT)[None]*rhoT[None]*(tse.T[:, :, None]*tse.T[:, None, :])
    return dict(Vm=Vm, Iu=Iu, PD=PD, PL=PL, PT=PT, CD=CD, CL=CL, CT=CT, SD=SD, SL=SL, ST=ST, q=q)


def aero_profile(B, aero, theta, bw):
    z = B.z
    th = math.radians(theta)
    if aero['source'] == 'cfd':
        lz = np.asarray(aero['levels_z'], float)
        cfx = np.interp(z, lz, aero['Cfx_z'])
        cfy = np.interp(z, lz, aero['Cfy_z']) if aero.get('Cfy_z') else 0*z
        cmz = np.interp(z, lz, aero['Cmz_z']) if aero.get('Cmz_z') else 0*z
        Cd = cfx*math.cos(th) + cfy*math.sin(th)
        CLm = -cfx*math.sin(th) + cfy*math.cos(th)
        Cm = cmz
    else:
        Cd = np.full_like(z, aero['Cd']); CLm = 0*z; Cm = 0*z
    aero['Cd_z'], aero['CLmean_z'], aero['Cm_z'] = Cd, CLm, Cm
    return aero


def run_building(bid, rhos, grounds=L.GROUNDS, terrains=TERRAIN, Vs=VREF, zeta=None, aero_damping=True,
                 use_adm=True, verbose=True):
    """Returns dict key -> array (nA, nG, nT, nD, nV) and the aero metadata."""
    B = Building(bid)
    zeta_s = B.zeta if zeta is None else zeta
    nA, nG, nT, nD, nV = len(rhos), len(grounds), len(terrains), len(B.dirs), len(Vs)
    rhos = np.asarray(rhos, float)
    R = {}

    def put(key, ia, ig, it, idr, iv, val):
        if key not in R:
            R[key] = np.full((nA, nG, nT, nD, nV), np.nan)
        R[key][ia, ig, it, idr, iv] = val
    modes = {g: B.modes(g) for g in grounds}
    flex = {g: (B.flex[f'Fx_{g}'], B.flex[f'Fy_{g}']) for g in grounds}
    gfound = {g: B.fem['ground'][g] for g in grounds}
    aeros = []
    iocc = B.iocc
    zocc_sel = B.occ
    for idr, theta in enumerate(B.dirs):
        th = math.radians(theta)
        bw, dd = B.geom(theta)
        aero = aero_profile(B, load_aero(bid, theta), theta, bw)
        aeros.append(dict(direction=theta, source=aero['source'], St=aero['St'], CL_rms=aero['CL'], CT_rms=aero['CT'],
                          Cd_mean=float(np.average(aero['Cd_z'], weights=bw*B.dz)), ref=aero['src'],
                          unsteady=aero.get('unsteady_status', "no CFD unsteady data for this direction - literature St, CL'")))
        cD = np.array([math.cos(th), math.sin(th)])      # drag direction cosines on (x, y)
        cL = np.array([-math.sin(th), math.cos(th)])     # lift direction cosines
        e_al, e_ac = cD, cL
        ibref = int(np.argmin(abs(B.z - (B.zocc - 0.1))))
        bref = bw[ibref]
        for it, (tid, z0, zmin) in enumerate(terrains):
            for iv, V in enumerate(Vs):
                fe = []
                for g in grounds:
                    fe += [modes[g]['x']['f'], modes[g]['y']['f'], modes[g]['t']['f']]
                S = spectra_unit(B, aero, bw, dd, z0, zmin, V, fe, use_adm)
                Vm, Iu = S['Vm'], S['Iu']
                VH = Vm[iocc]
                for ig, g in enumerate(grounds):
                    md = modes[g]; Fx, Fy = flex[g]
                    fx, fy, ft = md['x']['f'], md['y']['f'], md['t']['f']
                    ph = {'x': md['x']['phi'], 'y': md['y']['phi']}
                    Mg = {'x': md['x']['M'], 'y': md['y']['M']}
                    fk = {'x': fx, 'y': fy}
                    k3 = 3*ig
                    SDk = {'x': S['SD'][k3], 'y': S['SD'][k3 + 1]}
                    SLk = {'x': S['SL'][k3], 'y': S['SL'][k3 + 1]}
                    STt = S['ST'][k3 + 2]
                    # modal generalized-force spectra (rho = 1)
                    sDD = {k: ph[k] @ SDk[k] @ ph[k] for k in 'xy'}
                    sLL = {k: ph[k] @ SLk[k] @ ph[k] for k in 'xy'}
                    sDxy = ph['x'] @ SDk['x'] @ ph['y']; sLxy = ph['x'] @ SLk['x'] @ ph['y']
                    # aerodynamic damping (rho = 1)
                    za1 = {k: (np.abs(aero['Cd_z'])*bw*Vm*B.dz*ph[k]**2).sum()/(4*math.pi*fk[k]*Mg[k]) for k in 'xy'}
                    ci = {'x': 0, 'y': 1}
                    # background influence vectors
                    infl = {}
                    for nm, e in (('al', e_al), ('ac', e_ac), ('X', np.array([1.0, 0.0])), ('Y', np.array([0.0, 1.0]))):
                        aDv = e[0]*cD[0]*Fx[iocc] + e[1]*cD[1]*Fy[iocc]
                        aLv = e[0]*cL[0]*Fx[iocc] + e[1]*cL[1]*Fy[iocc]
                        infl[nm] = (aDv, aLv)
                    # storey drift operators (occupied storeys between superstructure nodes)
                    nocc = int(zocc_sel.sum())
                    Dop = np.zeros((nocc - 1, B.n))
                    for s_ in range(nocc - 1):
                        Dop[s_, s_ + 1] = 1/(B.z[s_ + 1] - B.z[s_]); Dop[s_, s_] = -Dop[s_, s_ + 1]
                    DFx, DFy = Dop @ Fx, Dop @ Fy
                    Dph = {k: Dop @ ph[k] for k in 'xy'}
                    PD, PL, PT = S['PD'], S['PL'], S['PT']
                    zarr = B.z
                    for ia, rho in enumerate(rhos):
                        zt = {k: zeta_s + (rho*cD[ci[k]]**2*za1[k] if aero_damping else 0.0) for k in 'xy'}
                        Kk = {k: Mg[k]*(2*math.pi*fk[k])**2 for k in 'xy'}
                        sQ = {k: rho**2*(cD[ci[k]]**2*sDD[k] + cL[ci[k]]**2*sLL[k]) for k in 'xy'}
                        sQxy = rho**2*(cD[0]*cD[1]*sDxy + cL[0]*cL[1]*sLxy)
                        sq = {k: math.sqrt(math.pi*fk[k]*sQ[k]/(4*zt[k]*Kk[k]**2)) for k in 'xy'}
                        rF = sQxy/math.sqrt(max(sQ['x']*sQ['y'], 1e-30))
                        rxy = rF*cqc(fx, fy, zt['x'], zt['y'])
                        gR = {k: peak_factor(fk[k]) for k in 'xy'}

                        def res_var(e, psi):
                            """resonant variance (already multiplied by gR^2) of r = sum_k e_k psi_k q_k"""
                            vx = (e[0]*psi['x']*sq['x']*gR['x'])**2
                            vy = (e[1]*psi['y']*sq['y']*gR['y'])**2
                            cxy = 2*e[0]*e[1]*psi['x']*psi['y']*sq['x']*sq['y']*gR['x']*gR['y']*rxy
                            return vx + vy + cxy

                        def back(aDv, aLv):
                            mean = rho*(aDv @ PD + aLv @ PL)
                            var = rho**2*(aDv @ S['CD'] @ aDv + aLv @ S['CL'] @ aLv)
                            return mean, var

                        def lin(e, vecx, vecy):
                            # background influence for a linear functional given per-direction influence vectors
                            aDv = e[0]*cD[0]*vecx + e[1]*cD[1]*vecy
                            aLv = e[0]*cL[0]*vecx + e[1]*cL[1]*vecy
                            return back(aDv, aLv)

                        out = {}
                        # top displacement (along / across)
                        for nm, e in (('al', e_al), ('ac', e_ac)):
                            mu, vB = back(*infl[nm])
                            vR = res_var(e, {'x': ph['x'][iocc], 'y': ph['y'][iocc]})
                            out['u_' + nm] = (mu, math.sqrt(GB**2*vB + vR))
                            aR = res_var(e, {k: (2*math.pi*fk[k])**2*ph[k][iocc] for k in 'xy'})
                            out['a_' + nm] = math.sqrt(aR)
                            gdom = gR['x'] if abs(e[0]) >= abs(e[1]) else gR['y']
                            out['diag_' + nm] = (math.sqrt(vB), math.sqrt(vR)/gdom, math.sqrt(aR)/gdom, gdom)
                        # base shear and moment in wind axes and building axes
                        ones = np.ones(B.n)
                        for nm, e in (('al', e_al), ('ac', e_ac), ('X', np.array([1.0, 0])), ('Y', np.array([0, 1.0]))):
                            muV, vBV = lin(e, ones, ones)
                            vRV = res_var(e, {k: (2*math.pi*fk[k])**2*(B.m*ph[k]).sum() for k in 'xy'})
                            muM, vBM = lin(e, zarr, zarr)
                            vRM = res_var(e, {k: (2*math.pi*fk[k])**2*(B.m*ph[k]*zarr).sum() for k in 'xy'})
                            out['V_' + nm] = (muV, math.sqrt(GB**2*vBV + vRV))
                            out['M_' + nm] = (muM, math.sqrt(GB**2*vBM + vRM))
                        # inter-storey drift, along and across, per storey
                        dpk = []
                        for nm, e in (('al', e_al), ('ac', e_ac)):
                            aD = e[0]*cD[0]*DFx + e[1]*cD[1]*DFy
                            aL = e[0]*cL[0]*DFx + e[1]*cL[1]*DFy
                            mu = rho*(aD @ PD + aL @ PL)
                            vB = rho**2*(np.einsum('si,ik,sk->s', aD, S['CD'], aD) + np.einsum('si,ik,sk->s', aL, S['CL'], aL))
                            vR = res_var(e, Dph)
                            dpk.append(np.abs(mu) + np.sqrt(GB**2*vB + vR))
                        drift = float(np.max(np.sqrt(dpk[0]**2 + dpk[1]**2)))
                        # torsion
                        mt = md['t']; pht = mt['phi']; Kt = mt['M']*(2*math.pi*ft)**2
                        sQt = rho**2*(pht @ STt @ pht)
                        sqt = math.sqrt(math.pi*ft*sQt/(4*zeta_s*Kt**2))
                        gRt = peak_factor(ft)
                        Tmean = rho*PT.sum()
                        sTB = rho*math.sqrt(ones @ S['CT'] @ ones)
                        sTR = (2*math.pi*ft)**2*(B.Iz*pht).sum()*sqt
                        Tpk = abs(Tmean) + math.sqrt((GB*sTB)**2 + (gRt*sTR)**2)
                        a_t = (2*math.pi*ft)**2*pht[iocc]*sqt*gRt*B.rc
                        # outputs
                        mg = 1000/G_ACC
                        u_mean, u_fl = out['u_al']; v_mean, v_fl = out['u_ac']
                        a_al, a_ac = out['a_al']*mg, out['a_ac']*mg
                        a_t_mg = a_t*mg
                        a_comb = math.sqrt(a_al**2 + a_ac**2 + a_t_mg**2)
                        pk = lambda t_: abs(t_[0]) + t_[1]
                        Vx, Vy = pk(out['V_X']), pk(out['V_Y'])
                        My = pk(out['M_X'])          # moment about building y from x-forces
                        Mx = pk(out['M_Y'])          # moment about building x from y-forces
                        vals = dict(rho=rho, q_H=0.5*rho*VH**2, V_H=VH, Iu_H=Iu[iocc],
                                    Fx_mean=abs(out['V_al'][0])/1e3, Fx_peak=pk(out['V_al'])/1e3, Fy_peak=pk(out['V_ac'])/1e3,
                                    Mx_peak=Mx/1e6, My_peak=My/1e6, M_along_peak=pk(out['M_al'])/1e6,
                                    M_across_peak=pk(out['M_ac'])/1e6, M_along_mean=abs(out['M_al'][0])/1e6, T_peak=Tpk/1e6,
                                    u_top_mean=abs(u_mean), u_top_peak=abs(u_mean) + u_fl, v_top_peak=abs(v_mean) + v_fl,
                                    drift_max=drift, a_along_peak=a_al, a_across_peak=a_ac, a_tors_peak=a_t_mg,
                                    a_comb_peak=a_comb, f1x=fx, f1y=fy, ft=ft,
                                    zeta_x=zt['x'], zeta_y=zt['y'],
                                    u_al_sigB=out['diag_al'][0], u_al_sigR=out['diag_al'][1],
                                    a_al_rms=out['diag_al'][2], gR_al=out['diag_al'][3])
                        # vortex shedding: across-wind mode = the mode most aligned with the lift direction
                        fac = fx if abs(cL[0]) > abs(cL[1]) + 1e-9 else (fy if abs(cL[1]) > abs(cL[0]) + 1e-9 else min(fx, fy))
                        Vcr = fac*bref/aero['St']
                        vals['Vcr_top'] = Vcr
                        lock = abs(VH/Vcr - 1) <= 0.15
                        # foundation
                        fd = gfound[g]['foundation']; spr = gfound[g]['springs']
                        U = 9.81*fd['uplift_head_m']*fd['raft_area_m2']            # kN
                        Nk = B.W - U
                        D = fd['raft_depth_m']
                        Mx_r = Mx + Vy*D; My_r = My + Vx*D                            # N m at raft underside
                        P = np.asarray(fd['raft_polygon'])
                        Sx = fd['raft_Ixx_m4']/np.max(np.abs(P[:, 1])); Sy = fd['raft_Iyy_m4']/np.max(np.abs(P[:, 0]))
                        dq = math.hypot(Mx_r/Sx, My_r/Sy)/1e3                         # kPa
                        A_r = fd['raft_area_m2']
                        vals['raft_qmax'] = Nk/A_r + dq; vals['raft_qmin'] = Nk/A_r - dq
                        pxy = np.asarray(fd['pile_xy'])
                        dN = np.max(np.hypot(Mx_r*pxy[:, 1]/(pxy[:, 1]**2).sum(), My_r*pxy[:, 0]/(pxy[:, 0]**2).sum()))/1e3
                        npl = len(pxy)
                        vals['pile_Nmax'] = Nk/npl + dN; vals['pile_Nmin'] = Nk/npl - dN
                        vals['rock_rot'] = 1e3*math.hypot(Mx_r/spr['krx'], My_r/spr['kry'])
                        vals['buoyancy_kN'] = U
                        # checks
                        H = B.zocc
                        u_vec = math.hypot(vals['u_top_peak'], vals['v_top_peak'])
                        rd = max(u_vec/(H/500), drift/(1/400))
                        c_drift = 0 if rd < 0.8 else (1 if rd <= 1.0 else 2)
                        lim = COMFORT[COMFORT['occupancy'][bid] + '_mg']
                        c_comf = 0 if a_comb < COMFORT['warn_factor']*lim else (1 if a_comb <= lim else 2)
                        c_up = 2 if vals['pile_Nmin'] < 0 else (1 if vals['raft_qmin'] < 0 else 0)
                        vals.update(lockin=int(lock), chk_drift=c_drift, chk_comfort=c_comf, chk_uplift=c_up)
                        for k, v in vals.items():
                            put(k, ia, ig, it, idr, iv, v)
            if verbose:
                print(f'  {bid} dir {theta} terrain {tid} done', flush=True)
    return R, aeros, B


def air_table():
    rows = []
    cond = os.path.join(L.DATA, 'conditions.json')
    cj = {}
    if os.path.exists(cond):
        try:
            cj = {a['id']: a for a in json.load(open(cond)).get('air', [])}
        except Exception:
            cj = {}
    for aid, lab, T, RH, p, rain in AIR:
        rho = moist_air_density(T, RH, p)
        f_rain = 1.0
        if rain > 0:
            LWC = 7.2e-5*rain**0.88
            f_rain = 1 + LWC/rho
        rows.append(dict(id=aid, label=lab, T_C=T, RH=RH, p_hPa=p, rho_air=rho, rain_factor=f_rain,
                         rho=rho*f_rain, nu=kinematic_viscosity(T, RH, p),
                         conditions_json_rho=cj.get(aid, {}).get('rho')))
    return rows


def sig4(a):
    a = np.asarray(a, float).ravel()
    out = []
    for v in a:
        if not np.isfinite(v):
            out.append(None)
        elif v == 0:
            out.append(0)
        else:
            out.append(float(f'{v:.4g}'))
    return out


KEYS = ["rho", "q_H", "V_H", "Iu_H", "Fx_mean", "Fx_peak", "Mx_peak", "My_peak", "T_peak",
        "u_top_mean", "u_top_peak", "v_top_peak", "drift_max",
        "a_along_peak", "a_across_peak", "a_comb_peak", "f1x", "f1y", "ft", "Vcr_top",
        "raft_qmax", "raft_qmin", "pile_Nmax", "pile_Nmin", "rock_rot",
        "Fy_peak", "M_along_mean", "M_along_peak", "M_across_peak", "a_tors_peak", "zeta_x", "zeta_y", "buoyancy_kN"]
UNITS = dict(rho='kg/m3', q_H='Pa', V_H='m/s', Iu_H='-', Fx_mean='kN', Fx_peak='kN', Fy_peak='kN', Mx_peak='MNm',
             My_peak='MNm', M_along_mean='MNm', M_along_peak='MNm', M_across_peak='MNm', T_peak='MNm', u_top_mean='m',
             u_top_peak='m', v_top_peak='m', drift_max='-', a_along_peak='milli-g', a_across_peak='milli-g',
             a_tors_peak='milli-g', a_comb_peak='milli-g', f1x='Hz', f1y='Hz', ft='Hz', Vcr_top='m/s', raft_qmax='kPa',
             raft_qmin='kPa', pile_Nmax='kN', pile_Nmin='kN', rock_rot='mrad', zeta_x='-', zeta_y='-', buoyancy_kN='kN')


def main():
    air = air_table()
    rhos = [a['rho'] for a in air]
    resp = dict(axes=dict(building=L.BIDS, air=[a['id'] for a in air], ground=L.GROUNDS,
                          terrain=[t[0] for t in TERRAIN], direction={}, V=[int(v) for v in VREF]),
                keys=KEYS, data={}, bool={}, checks={}, meta={})
    aero_src = {}; aero_detail = {}; zocc = {}
    for bid in L.BIDS:
        print('building', bid, flush=True)
        R, aeros, B = run_building(bid, rhos)
        resp['axes']['direction'][bid] = B.dirs
        resp['data'][bid] = {k: sig4(R[k]) for k in KEYS}
        resp['bool'][bid] = {'lockin': [int(v) for v in R['lockin'].ravel()]}
        resp['checks'][bid] = {c: [int(v) for v in R['chk_' + c].ravel()] for c in ('drift', 'comfort', 'uplift')}
        srcs = {a['source'] for a in aeros}
        aero_src[bid] = srcs.pop() if len(srcs) == 1 else 'mixed'
        aero_detail[bid] = aeros; zocc[bid] = B.zocc
        if bid == 'B50':      # damping variant 2 % (CAARC spec 1 %, dashboard offers 2 %)
            R2, _, _ = run_building(bid, rhos, zeta=0.02, verbose=False)
            resp['data']['B50@z2'] = {k: sig4(R2[k]) for k in KEYS}
            resp['bool']['B50@z2'] = {'lockin': [int(v) for v in R2['lockin'].ravel()]}
            resp['checks']['B50@z2'] = {c: [int(v) for v in R2['chk_' + c].ravel()] for c in ('drift', 'comfort', 'uplift')}
    resp['meta'] = dict(
        units=UNITS, aero_source=aero_src, aero_detail=aero_detail, top_occupied_z={b: L.Z_OCC[b] for b in L.BIDS},
        response_node_z=zocc,
        comfort_limits=COMFORT, damping_variants={'B50': {'@z2': 0.02}},
        damping={bid: L.load_buildings()[0][bid]['damping_ratio'] for bid in L.BIDS},
        air=air, terrain=[dict(id=t[0], z0=t[1], zmin=t[2]) for t in TERRAIN],
        generated=datetime.datetime.now().isoformat(timespec='seconds') + ' fem/03_response.py',
        index='idx = ((((a*nG + g)*nT + t)*nD + d)*nV + v), V fastest',
        conventions=[
            'Fx_mean/Fx_peak = along-wind base shear, Fy_peak = across-wind base shear (wind axes), kN',
            'Mx_peak/My_peak = peak base overturning moments about the BUILDING x / y axes (MNm); M_along/M_across in wind axes',
            'u_top_* = along-wind, v_top_peak = across-wind displacement at the top occupied floor (m), including SSI rocking/sway',
            'a_* = peak resonant accelerations at the top occupied floor (milli-g); a_tors_peak = torsional component at the '
            'plan corner; a_comb_peak = SRSS(along, across, torsion corner)',
            'drift_max = max peak inter-storey drift ratio (SRSS along/across) over occupied storeys',
            'raft_q* assume the whole net load on the raft; pile_N* assume the whole net load on the piles (rigid cap) - '
            'conservative bounds of the piled raft; net load = W - buoyancy (water table of the ground state; G3 +1.5 m flood)',
            'rock_rot = base rocking rotation (mrad) from the peak raft-level moments and the SSI rocking springs',
            'lockin: V_H within +-15 % of Vcr_top = f_across * b_top / St (across-wind aeroelastic effects are NOT modelled)',
            'checks: drift ok < 0.8 x limit, warn 0.8-1.0, fail > limit (H/500 at top, 1/400 inter-storey); comfort see '
            'comfort_limits.rule; uplift: fail if pile_Nmin < 0 (tension), warn if raft_qmin < 0 (raft edge lift-off)'],
        notes=['Frequency-domain modal method; quasi-steady along-wind buffeting, empirical across-wind and torsional '
               'spectra. See fem/README.md.',
               'aero_source "literature": sectional coefficients are literature values (meta.aero_detail) until CFD files '
               'data/cfd_<BID>_<dir>.json / cfd_unsteady_<BID>.json exist; re-run fem/03_response.py to pick them up.',
               'Log-law wind profile to 1000 m (documented simplification of DESIGN_BASIS).',
               'Structural damping only (+ along-wind aerodynamic damping); SSI radiation damping neglected (negligible at a0 < 0.1).'])
    js = json.dumps(resp, separators=(',', ':'))
    with open(os.path.join(L.DATA, 'response_grid.json'), 'w') as f:
        f.write(js)
    with open(os.path.join(L.DASHDATA, 'response_grid.js'), 'w') as f:
        f.write('// AUTO-GENERATED by fem/03_response.py - do not edit\nwindow.RESPONSE = ' + js + ';\n')
    print('response_grid.json size %.2f MB' % (len(js)/1e6))
    # FEM modes for the dashboard
    fm = {}
    for bid in L.BIDS:
        fem = json.load(open(os.path.join(L.DATA, f'fem_{bid}.json')))
        ent = dict(z_nodes=[round(v, 3) for v in fem['z_nodes']], z_occ=fem['z_occ'], ground={})
        for g in ['fixed_base'] + L.GROUNDS:
            G = fem['fixed_base'] if g == 'fixed_base' else fem['ground'][g]
            ent['ground']['FB' if g == 'fixed_base' else g] = dict(
                freqs_Hz=G['freqs_Hz'], mode_types=G['mode_types'],
                modes=[dict(type=m['type'], f=round(m['f'], 5), M_gen=float(f"{m['M_gen']:.4g}"),
                            phi_z=[round(v, 4) for v in m['phi_z']]) for m in G['modes']])
        ent['calibration'] = {k: fem['calibration'][k] for k in ('target_Hz', 'model_Hz', 'error_pct')}
        ent['ssi_freq_shift_pct'] = fem['ssi_freq_shift_pct']
        fm[bid] = ent
    with open(os.path.join(L.DASHDATA, 'fem_modes.js'), 'w') as f:
        f.write('// AUTO-GENERATED by fem/03_response.py\nwindow.FEM = ' + json.dumps(fm, separators=(',', ':')) + ';\n')


if __name__ == '__main__':
    main()
