"""
fem/femlib.py - shared helpers for the structural / geotechnical / dynamics work package.

Stick models of the three towers in OpenSeesPy (ndm=3, ndf=6), plan-geometry helpers and
modal / flexibility utilities. Used by 01_models.py, 02_ssi.py, 03_response.py, 04_verify.py.

Units: N, m, kg, s.  Axes: building axes of DESIGN_BASIS (x = along-wind at 0 deg, z up).
"""
import json, os, math
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, 'data')
IMG = os.path.join(ROOT, 'dashboard', 'img')
DASHDATA = os.path.join(ROOT, 'dashboard', 'data')
BIDS = ['B50', 'B100', 'BK']
GROUNDS = ['G1', 'G2', 'G3']
GRAV = 9.81

E_CONC, NU_CONC = 34.0e9, 0.2          # cracked/uncracked mean secant modulus of high-strength RC (idealised)
G_CONC = E_CONC/(2*(1 + NU_CONC))
E_STEEL, G_STEEL, RHO_STEEL = 200.0e9, 77.0e9, 7850.0
RHO_CONC = 2500.0

# top occupied floor (acceleration / drift reference). BK: 585.4 m (research/facts.json); the response is evaluated
# at the nearest node (585.0 m, top of the RC tower). Z_SPIRE = start of the steel pinnacle/spire in the BK model.
Z_OCC = {'B50': 182.88, 'B100': 400.0, 'BK': 585.4}
Z_SPIRE = 585.0


def load_buildings():
    with open(os.path.join(DATA, 'buildings.json')) as f:
        d = json.load(f)
    return {b['id']: b for b in d['buildings']}, d['sites']


# ------------------------------------------------------------------ plan geometry
def poly_props(poly):
    """Area, centroid and second moments about the ORIGIN (Ixx = int y^2 dA, Iyy = int x^2 dA)."""
    P = np.asarray(poly, float)
    x, y = P[:, 0], P[:, 1]
    x1, y1 = np.roll(x, -1), np.roll(y, -1)
    cr = x*y1 - x1*y
    A = 0.5*cr.sum()
    s = 1.0 if A > 0 else -1.0
    A = abs(A)
    cx = s*((x + x1)*cr).sum()/(6*A)
    cy = s*((y + y1)*cr).sum()/(6*A)
    Ixx = s*((y**2 + y*y1 + y1**2)*cr).sum()/12.0
    Iyy = s*((x**2 + x*x1 + x1**2)*cr).sum()/12.0
    return dict(A=A, cx=cx, cy=cy, Ixx=Ixx, Iyy=Iyy, J=Ixx + Iyy)


def projected_width(poly, theta_deg):
    """Width of the plan projected on the direction perpendicular to a wind blowing towards
    (cos t, sin t), and the along-wind depth."""
    P = np.asarray(poly, float)
    t = math.radians(theta_deg)
    e_al = np.array([math.cos(t), math.sin(t)])
    e_ac = np.array([-math.sin(t), math.cos(t)])
    pa, pc = P @ e_al, P @ e_ac
    return pc.max() - pc.min(), pa.max() - pa.min()


def tier_at(b, z):
    for t in b['tiers']:
        if t['z0'] - 1e-9 <= z <= t['z1'] + 1e-9:
            return t
    return b['tiers'][-1]


def corner_radius(b, z):
    P = np.asarray(tier_at(b, z)['polygon'], float)
    return float(np.max(np.hypot(P[:, 0], P[:, 1])))


# ------------------------------------------------------------------ stick model definition
def node_levels(b):
    """Node heights (z=0 base node first). B50/B100: one node per floor. BK: per 2 floors (~7.5 m) up
    to 585 m, ~10 m in the spire; tier boundaries are always nodes."""
    if b['id'] in ('B50', 'B100'):
        n = b['floors']
        return np.linspace(0.0, b['height_m'], n + 1)
    z = [0.0]
    for t in b['tiers']:
        dz = t['z1'] - t['z0']
        h = 7.5 if t['z1'] <= Z_SPIRE + 1e-6 else 10.0
        n = max(1, int(math.ceil(dz/h - 1e-9)))
        z += list(t['z0'] + dz*np.arange(1, n + 1)/n)
    return np.array(z)


def base_definition(b):
    """Masses and *uncalibrated* section properties of each element (element e spans node e -> e+1).
    Returns dict with z, m (kg, per node; node 0 = base, zero here), Iz (kg m2), and per-element
    EIx (bending for x-sway, = E*int x^2 dA), EIy (y-sway), GJ, EA, scal (True if the element is
    subject to calibration scaling, False for the BK steel spire)."""
    z = node_levels(b)
    N = len(z)
    m = np.zeros(N); Imz = np.zeros(N)
    ne = N - 1
    EIx = np.zeros(ne); EIy = np.zeros(ne); GJ = np.zeros(ne); EA = np.zeros(ne)
    scal = np.ones(ne, bool)
    H = b['height_m']
    if b['id'] in ('B50', 'B100'):
        P = poly_props(b['tiers'][0]['polygon'])
        mfl = b['bulk_density_kgm3']*P['A']*b['storey_m']
        m[1:] = mfl
        Imz[1:] = mfl*P['J']/P['A']                       # m (a^2+b^2)/12 for a rectangle
        for e in range(ne):
            xi = 0.5*(z[e] + z[e + 1])/H
            taper = 1.0 - 0.6*xi                            # stiffness at the top ~40 % of the base (wall/column downsizing)
            # 'structural' second moments: a fraction of the gross plan inertia; calibrated below
            EIx[e] = E_CONC*0.05*P['Iyy']*taper
            EIy[e] = E_CONC*0.05*P['Ixx']*taper
            GJ[e] = G_CONC*0.01*P['J']*taper
            EA[e] = E_CONC*0.06*P['A']*taper
        return dict(z=z, m=m, Iz=Imz, EIx=EIx, EIy=EIy, GJ=GJ, EA=EA, scal=scal, taper='1-0.6 z/H')
    # ---- BK
    occ = Z_SPIRE
    spire = [t for t in b['tiers'] if t['z0'] >= occ - 1e-6]
    AdZ = sum(t['area_m2']*(t['z1'] - t['z0']) for t in spire)
    for e in range(ne):
        za, zb = z[e], z[e + 1]
        zc = 0.5*(za + zb)
        t = tier_at(b, zc)
        P = poly_props(t['polygon'])
        dz = zb - za
        if zb <= occ + 1e-6:
            # buttressed core: floor mass (mass_per_floor_area) x floors in segment
            me = b['mass_per_floor_area_t_m2']*1000.0*P['A']*dz/b['storey_m']
            rg2 = P['J']/P['A']
            taper = 1.0 - 0.5*zc/occ                            # wall thickness reduction with height
            EIx[e] = E_CONC*0.10*P['Iyy']*taper
            EIy[e] = E_CONC*0.10*P['Ixx']*taper
            GJ[e] = G_CONC*0.02*P['J']*taper
            EA[e] = E_CONC*0.15*P['A']*taper
        else:
            # steel pinnacle / spire: share of spire_mass_t proportional to tier area x length
            me = b['spire_mass_t']*1000.0*P['A']*dz/AdZ
            mpl = me/dz
            R = max(np.hypot(*np.asarray(t['polygon']).T))
            r = 0.9*R
            As = 0.7*mpl/RHO_STEEL                              # 70 % of spire mass is primary steel (assumed)
            Is = As*r**2/2.0                                    # thin circular tube equivalent
            EIx[e] = EIy[e] = E_STEEL*Is
            GJ[e] = G_STEEL*2*Is
            EA[e] = E_STEEL*As
            rg2 = r**2
            scal[e] = False
        # lump element mass to its upper node (floor masses sit on the floor at the top of the segment)
        m[e + 1] += me
        Imz[e + 1] += me*rg2
    return dict(z=z, m=m, Iz=Imz, EIx=EIx, EIy=EIy, GJ=GJ, EA=EA, scal=scal,
                taper='0.10 E Ipoly (1-0.5 z/585) RC; steel tube spire')


def apply_scale(defn, sx, sy, st):
    d = dict(defn)
    s = defn['scal']
    d['EIx'] = np.where(s, defn['EIx']*sx, defn['EIx'])
    d['EIy'] = np.where(s, defn['EIy']*sy, defn['EIy'])
    d['GJ'] = np.where(s, defn['GJ']*st, defn['GJ'])
    return d


# ------------------------------------------------------------------ OpenSees model
def build_ops(defn, springs=None, base_mass=None):
    """Create the OpenSees model. springs=None -> fixed base. springs = dict kx,ky,kz,krx,kry,kt (N/m, N m/rad)
    -> base node 0 on zeroLength springs to a fixed node. base_mass = (m, Irx, Iry, Irz) raft mass."""
    import openseespy.opensees as ops
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    z = defn['z']; N = len(z)
    for i in range(N):
        ops.node(i + 1, 0.0, 0.0, float(z[i]))
    tiny = 1.0e-6
    for i in range(1, N):
        mi = float(defn['m'][i])
        ops.mass(i + 1, mi, mi, mi, tiny*mi, tiny*mi, float(defn['Iz'][i]))
    if springs is None:
        ops.fix(1, 1, 1, 1, 1, 1, 1)
    else:
        ops.node(100000, 0.0, 0.0, 0.0)
        ops.fix(100000, 1, 1, 1, 1, 1, 1)
        keys = ['kx', 'ky', 'kz', 'krx', 'kry', 'kt']
        for j, k in enumerate(keys):
            ops.uniaxialMaterial('Elastic', 900 + j, float(springs[k]))
        ops.element('zeroLength', 900000, 100000, 1, '-mat', *[900 + j for j in range(6)], '-dir', 1, 2, 3, 4, 5, 6)
        bm = base_mass or (0.0, 0.0, 0.0, 0.0)
        ops.mass(1, bm[0], bm[0], bm[0], bm[1], bm[2], bm[3])
    # vertical elements: local x = global Z; vecxz = global X -> local z = global X, local y = -global Y
    # => Iz (about local z = global X) controls Y-sway, Iy (about local y) controls X-sway
    ops.geomTransf('Linear', 1, 1.0, 0.0, 0.0)
    for e in range(N - 1):
        EA, EIx, EIy, GJ = (float(defn[k][e]) for k in ('EA', 'EIx', 'EIy', 'GJ'))
        E = 1.0
        ops.element('elasticBeamColumn', e + 1, e + 1, e + 2, EA, E, 1.0, GJ, EIx, EIy, 1)
    return ops


def run_modal(ops, defn, nmodes=18, base_included=False):
    """Eigen analysis; returns list of dict(f, ux[N], uy[N], rz[N], type, mfrac{x,y,t})."""
    lam = ops.eigen(nmodes)
    z = defn['z']; N = len(z)
    m = defn['m']; Iz = defn['Iz']
    out = []
    for k, l in enumerate(lam):
        f = math.sqrt(max(l, 0.0))/(2*math.pi)
        ux = np.array([ops.nodeEigenvector(i + 1, k + 1, 1) for i in range(N)])
        uy = np.array([ops.nodeEigenvector(i + 1, k + 1, 2) for i in range(N)])
        rz = np.array([ops.nodeEigenvector(i + 1, k + 1, 6) for i in range(N)])
        uz = np.array([ops.nodeEigenvector(i + 1, k + 1, 3) for i in range(N)])
        gm = (m*(ux**2 + uy**2 + uz**2)).sum() + (Iz*rz**2).sum()
        Mx = (m*ux).sum()**2/gm/m.sum()
        My = (m*uy).sum()**2/gm/m.sum()
        Mt = (Iz*rz).sum()**2/gm/Iz.sum()
        Mz = (m*uz).sum()**2/gm/m.sum()
        ex, ey, et, ez = (m*ux**2).sum(), (m*uy**2).sum(), (Iz*rz**2).sum(), (m*uz**2).sum()
        typ = ['x', 'y', 't', 'z'][int(np.argmax([ex, ey, et, ez]))]
        out.append(dict(f=f, ux=ux, uy=uy, rz=rz, uz=uz, type=typ, mfrac=dict(x=Mx, y=My, t=Mt, z=Mz)))
    return out


def fundamental(modes):
    """First x-, y- and torsion-dominated modes with significant effective mass (> 20 %)."""
    res = {}
    for k in ('x', 'y', 't'):
        for md in modes:
            if md['type'] == k and md['mfrac'][k] > 0.2:
                res[k] = md
                break
    return res


def flexibility(ops, defn, dof):
    """Static lateral flexibility of the superstructure nodes (1..N-1) for loads in dof (1=x, 2=y, 6=rz).
    Returns F (n x n): displacement at node i due to a unit load at node j (node 0 = base excluded),
    and the base-node response row."""
    z = defn['z']; N = len(z)
    F = np.zeros((N - 1, N - 1))
    ops.wipeAnalysis()
    ts = 70 + dof
    ops.timeSeries('Constant', ts)
    ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-12, 10); ops.algorithm('Linear'); ops.integrator('LoadControl', 1.0)
    ops.analysis('Static')
    for j in range(1, N):
        ops.pattern('Plain', 500 + j, ts)
        load = [0.0]*6; load[dof - 1] = 1.0
        ops.load(j + 1, *load)
        ops.analyze(1)
        F[:, j - 1] = [ops.nodeDisp(i + 1, dof) for i in range(1, N)]
        ops.remove('loadPattern', 500 + j)
        ops.reset()
    ops.wipeAnalysis()
    return F
