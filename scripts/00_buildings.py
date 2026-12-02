#!/usr/bin/env python3
"""
Generates data/buildings.json - the single source of truth for building geometry,
mass, target dynamics and foundations, used by the CFD, FEM and dashboard teams.

Axes: building centred at (0,0), ground z = 0, +x = direction the wind blows TO at 0 deg.
Plans are lists of tiers {z0, z1, polygon [[x,y],...] counter-clockwise}.
"""
import json, os, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def rect(D, B):            # D along x (along-wind at 0 deg), B along y (across-wind)
    return [[-D/2, -B/2], [D/2, -B/2], [D/2, B/2], [-D/2, B/2]]

def y_plan(LA, LB, LC, w=30.0, Rc=18.0, nose=6):
    """Idealised Burj Khalifa 'Y' (tri-lobed) plan: hexagonal hub (circumradius Rc) + three wings
    of width w; wing tips are rounded (semicircle, `nose` segments). Wing A points to -x
    (nose-on to a 0-deg wind), B and C at +/-120 deg from A. L* = wing length from centre to tip."""
    pts = []
    for L, ang in ((LA, 180.0), (LB, 300.0), (LC, 60.0)):
        a = np.radians(ang); u = np.array([np.cos(a), np.sin(a)]); n = np.array([-u[1], u[0]])
        r = w/2
        # right side of wing (from hub to tip), rounded tip, left side back to hub
        base = u*np.sqrt(Rc**2 - r**2)*0.98
        pts.append(base - n*r)
        tipc = u*(L - r)
        for k in range(nose + 1):
            t = -np.pi/2 + np.pi*k/nose
            pts.append(tipc + r*(np.cos(t)*u + np.sin(t)*n))
        pts.append(base + n*r)
        # hub vertex between this wing and the next (concave notch)
        an = np.radians(ang + 60.0)
        pts.append(np.array([np.cos(an), np.sin(an)])*Rc*0.95)
    P = np.array(pts)
    # ensure CCW
    area = 0.5*np.sum(P[:, 0]*np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1)*P[:, 1])
    if area < 0: P = P[::-1]
    return [[round(float(x), 3), round(float(y), 3)] for x, y in P]

def poly_area(p):
    P = np.array(p); return float(abs(0.5*np.sum(P[:, 0]*np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1)*P[:, 1])))

def hexagon(R):
    return [[round(R*np.cos(np.radians(a)), 3), round(R*np.sin(np.radians(a)), 3)] for a in range(0, 360, 60)]

B = []
# ---------------------------------------------------------------- 50-storey: CAARC standard tall building
H50 = 182.88
B.append(dict(
    id='B50', name='50-storey office tower (CAARC standard tall building)',
    height_m=H50, floors=50, storey_m=H50/50,
    plan_note='CAARC benchmark 45.72 m (B, across-wind at 0 deg) x 30.48 m (D, along-wind at 0 deg) x 182.88 m; '
              '0 deg = wind normal to the 45.72 m face (the wide face)',
    tiers=[dict(z0=0.0, z1=H50, polygon=rect(30.48, 45.72))],
    cfd_directions_deg=[0, 90],
    structure='RC core + perimeter frame (idealised)',
    bulk_density_kgm3=160.0,
    target_fixed_base=dict(f1x_Hz=0.20, f1y_Hz=0.20, ft_Hz=0.40, source='CAARC aeroelastic specification (f = 0.2 Hz both axes); torsion assumed'),
    damping_ratio=0.01, damping_note='CAARC spec 1 %; dashboard also offers 2 %',
    site='S1',
    foundation=dict(type='piled raft', raft_LxBxt_m=[55.0, 40.0, 3.0], raft_depth_m=6.0,
                    piles=dict(n=96, d_m=1.0, L_m=30.0)),
))
# ---------------------------------------------------------------- 100-storey: generic square supertall
H100 = 400.0
B.append(dict(
    id='B100', name='100-storey supertall (generic square tower)',
    height_m=H100, floors=100, storey_m=4.0,
    plan_note='50 m x 50 m square, sharp corners, aspect ratio 8',
    tiers=[dict(z0=0.0, z1=H100, polygon=rect(50.0, 50.0))],
    cfd_directions_deg=[0, 45],
    structure='RC core + outrigger/belt trusses + mega-columns (idealised)',
    bulk_density_kgm3=200.0,
    target_fixed_base=dict(f1x_Hz=0.12, f1y_Hz=0.12, ft_Hz=0.30, source='empirical f1 ~ 46/H (H in m) for tall buildings; torsion ~2.5 f1'),
    damping_ratio=0.015,
    site='S1',
    foundation=dict(type='piled raft', raft_LxBxt_m=[70.0, 70.0, 4.5], raft_depth_m=10.0,
                    piles=dict(n=196, d_m=1.5, L_m=50.0)),
))
# ---------------------------------------------------------------- Burj Khalifa (idealised)
# 27 spiralling setbacks in reality; idealised here as tiers where one wing at a time steps back,
# cycling A -> B -> C, above a 585 m top of the habitable tower a tapering hexagonal pinnacle/spire.
tiers = []
L = {'A': 60.0, 'B': 60.0, 'C': 60.0}
z = 0.0; order = ['A', 'B', 'C']; k = 0
edges = [0, 140, 200, 255, 305, 350, 392, 430, 465, 497, 527, 556, 585]
for i in range(len(edges) - 1):
    if i > 0:
        L[order[k % 3]] -= 3.4; k += 1
    tiers.append(dict(z0=float(edges[i]), z1=float(edges[i+1]), polygon=y_plan(L['A'], L['B'], L['C'])))
# hub-only tiers (top of tower / pinnacle) and steel spire
for z0, z1, R in [(585, 640, 16.0), (640, 700, 11.0), (700, 760, 7.0), (760, 800, 4.0), (800, 828, 2.0)]:
    tiers.append(dict(z0=float(z0), z1=float(z1), polygon=hexagon(R)))
B.append(dict(
    id='BK', name='Burj Khalifa (idealised geometry)',
    height_m=828.0, floors=163, storey_m=3.6,
    plan_note='Idealised tri-lobed Y plan: hexagonal hub + 3 wings 30 m wide, tips rounded; wing lengths '
              '60 m at base stepping back 3.4 m one wing at a time (spiral setbacks) to 585 m; tapering '
              'hexagonal pinnacle/spire to 828 m. 0 deg = wind nose-on to wing A; 60 deg = wind into a notch.',
    tiers=tiers,
    cfd_directions_deg=[0, 60],
    structure='Buttressed core: hexagonal RC core + RC wing corridor walls + perimeter columns; outrigger walls at mechanical floors; steel spire above ~585 m',
    mass_per_floor_area_t_m2=1.1, spire_mass_t=4000.0,
    target_fixed_base=dict(T1_s=11.3, T2_s=10.2, Tt_s=4.3, source='values reported in published structural design papers (to be verified by research team)'),
    damping_ratio=0.015,
    site='S2',
    foundation=dict(type='piled raft', raft_thickness_m=3.7, raft_area_m2=7000.0, raft_depth_m=10.0,
                    piles=dict(n=194, d_m=1.5, L_m=47.45),
                    note='3.7 m raft (base ~10 m below ground) on 194 bored piles 1.5 m dia x 47.45 m '
                         '(Poulos 2009 / SOM; popular sources quote 192 piles, 43 m) - see research/issues.md'),
))
for b in B:
    for t in b['tiers']: t['area_m2'] = round(poly_area(t['polygon']), 1)

SITES = {
    'S1': dict(name='Generic Indian metro site (coastal alluvium over weathered rock)',
               layers=[dict(top=0, bot=15, soil='medium-dense silty sand', Vs=230, gamma=19.0, nu=0.30),
                       dict(top=15, bot=40, soil='dense sand / stiff clay', Vs=400, gamma=20.0, nu=0.30),
                       dict(top=40, bot=200, soil='weathered basalt', Vs=900, gamma=22.0, nu=0.25)],
               water_table_normal_m=8.0),
    'S2': dict(name='Dubai (calcareous sand over weak calcarenite / sandstone / siltstone)',
               layers=[dict(top=0, bot=3.7, soil='medium-dense silty calcareous sand', Vs=200, gamma=18.5, nu=0.30),
                       dict(top=3.7, bot=10, soil='very weak to weak calcarenite', Vs=500, gamma=20.0, nu=0.28),
                       dict(top=10, bot=16, soil='weak (soft) calcisiltite / cemented sand layer', Vs=350, gamma=19.5, nu=0.30),
                       dict(top=16, bot=50, soil='weak sandstone / calcarenite', Vs=600, gamma=20.5, nu=0.28),
                       dict(top=50, bot=200, soil='weak siltstone / conglomeritic calcisiltite', Vs=750, gamma=21.5, nu=0.27)],
               water_table_normal_m=2.5,
               note='layering after Poulos (2009) Burj Khalifa foundation papers; Vs values are assumed '
                    '(not published) - see research/issues.md'),
}
os.makedirs(f'{ROOT}/data', exist_ok=True)
json.dump(dict(buildings=B, sites=SITES), open(f'{ROOT}/data/buildings.json', 'w'), indent=1)
for b in B:
    print(b['id'], b['height_m'], 'm', len(b['tiers']), 'tiers, base area', b['tiers'][0]['area_m2'], 'm2')

# quick plan figure
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(13, 4.5))
for a, b in zip(ax, B):
    for t in b['tiers'][::max(1, len(b['tiers'])//6)] + [b['tiers'][-1]]:
        P = np.array(t['polygon'] + [t['polygon'][0]]); a.plot(P[:, 0], P[:, 1], lw=1, label=f"{t['z0']:.0f}-{t['z1']:.0f} m")
    a.annotate('', xy=(-40, -55), xytext=(-70, -55), arrowprops=dict(arrowstyle='->', lw=2))
    a.text(-70, -50, 'wind 0 deg', fontsize=8)
    a.set_aspect('equal'); a.set_title(b['name'], fontsize=9); a.legend(fontsize=6); a.grid(alpha=0.3)
    a.set_xlim(-75, 75); a.set_ylim(-75, 75)
fig.tight_layout(); os.makedirs(f'{ROOT}/figures', exist_ok=True); fig.savefig(f'{ROOT}/figures/plans.png', dpi=130)
