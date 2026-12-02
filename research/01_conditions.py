"""Wind-climate / weather / ground / terrain conditions for the dashboard and the response grid.

Writes
  data/conditions.json                 (contract: DESIGN_BASIS s.6)
  dashboard/data/conditions.js         (window.CONDITIONS = {...})
  research/criteria.json               (comfort criteria, also embedded in conditions.json)

Every number below is either computed here (air density via common/air.py = CIPM-2007, EN 1991-1-4
profile relations, IS 875-3 conversions) or copied from a cited source; see research/facts.md and
docs/references.md (reference numbers in square brackets).
Run (WSL):  python3 /mnt/d/wind_tall_buildings/research/01_conditions.py
"""
import json, math, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from common.air import moist_air_density, kinematic_viscosity, dynamic_viscosity, saturation_vapour_pressure  # noqa: E402

RHO_W = 997.0      # kg/m3 water
G = 9.81

# --------------------------------------------------------------------------------------------
# 1. Air / weather conditions (DESIGN_BASIS s.4)
# --------------------------------------------------------------------------------------------
AIR = [
    dict(id='A1', label='Standard air', T_C=15.0, RH=60.0, p_hPa=1013.25, rain_mmh=0.0,
         effect='Reference case. Sea-level standard atmosphere with typical humidity; rho is within 0.4 % of the '
                'ISA dry value 1.225 kg/m3 used by most codes (EN 1991-1-4 recommends 1.25 kg/m3, a deliberately '
                'rounded-up value).'),
    dict(id='A2', label='Hot and humid (coastal summer)', T_C=40.0, RH=80.0, p_hPa=1005.0, rain_mmh=0.0,
         effect='Hot air is less dense, and water vapour (M = 18 g/mol) is lighter than dry air (29 g/mol), so humid '
                'air is LIGHTER, not heavier. Together they cut rho by about 10 %, so the same wind speed pushes about '
                '10 % less. Note: 40 C with 80 % RH is a dew point near 36 C, at the edge of the highest ever recorded; '
                'treat it as an upper-bound illustration.'),
    dict(id='A3', label='Cold and dry (winter)', T_C=-10.0, RH=30.0, p_hPa=1025.0, rain_mmh=0.0,
         effect='Cold, dense air: rho about 11 % above standard, so wind loads at the same speed are about 11 % '
                'higher. This is why winter storms in cold climates load structures slightly more than summer '
                'storms of the same speed.'),
    dict(id='A4', label='Monsoon rain storm', T_C=27.0, RH=100.0, p_hPa=1000.0, rain_mmh=50.0,
         effect='Saturated warm air is about 6 % lighter than standard. Heavy rain (50 mm/h) adds only about 2 g of '
                'water per m3 of air (about 0.2 % extra momentum), which is negligible for structural loads. Rain '
                'matters for serviceability: wind-driven rain on the facade, water ingress at joints, and wet '
                'surfaces. The rain also saturates the ground (see G2/G3).'),
    dict(id='A5', label='Tropical cyclone core', T_C=28.0, RH=95.0, p_hPa=960.0, rain_mmh=0.0,
         effect='The low central pressure (here 960 hPa) and warm, moist air make rho about 10 % lower than standard. '
                'Cyclones are dangerous because the speed is far higher (Category 4: 10-min mean about 55-65 m/s at '
                'sea), and load goes as V squared. Going from 35 to 60 m/s multiplies q by about 2.9, which outweighs '
                'the 10 % density loss many times over. (Heavy rain usually accompanies the core; it is not added '
                'here.)'),
    dict(id='A6', label='Hot desert (shamal)', T_C=45.0, RH=15.0, p_hPa=1000.0, rain_mmh=0.0,
         effect='The hottest case: rho about 11 % below standard. Shamal winds in the Gulf are strong but rarely '
                'extreme; sand and dust abrade the facade but do not change the loads.'),
]

A1_RHO = moist_air_density(15.0, 60.0, 1013.25)


def lwc_design_basis(R):
    """Rain liquid water content (kg/m3) per DESIGN_BASIS: 7.2e-5 R^0.88 (R mm/h)."""
    return 7.2e-5 * R ** 0.88 if R > 0 else 0.0


def lwc_marshall_palmer(R):
    """Independent check: integrate Marshall & Palmer (1948) N(D)=N0 exp(-L D), N0=8000 m^-3 mm^-1,
    L=4.1 R^-0.21 mm^-1 -> LWC = rho_w * pi * N0 / L^4."""
    if R <= 0:
        return 0.0
    N0 = 8000.0 * 1e3          # m^-4
    L = 4.1 * R ** -0.21 * 1e3  # m^-1
    return RHO_W * math.pi * N0 / L ** 4


def dew_point(T_C, RH):
    """Dew point from the CIPM saturation formula (bisection)."""
    e = RH / 100 * saturation_vapour_pressure(T_C + 273.15)
    lo, hi = -60.0, T_C
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if saturation_vapour_pressure(mid + 273.15) > e:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


air_out = []
for a in AIR:
    rho = moist_air_density(a['T_C'], a['RH'], a['p_hPa'])
    nu = kinematic_viscosity(a['T_C'], a['RH'], a['p_hPa'])
    lwc = lwc_design_basis(a['rain_mmh'])
    rho_eff = rho + lwc                         # = rho * (1 + LWC/rho)
    o = dict(id=a['id'], label=a['label'], T_C=a['T_C'], RH=a['RH'], p_hPa=a['p_hPa'],
             rho=round(rho, 5), nu=float(f'{nu:.4e}'), mu=float(f'{dynamic_viscosity(a["T_C"]):.4e}'),
             rain_mmh=a['rain_mmh'],
             rain_LWC_kgm3=float(f'{lwc:.3e}'),
             rain_LWC_check_MarshallPalmer_kgm3=float(f'{lwc_marshall_palmer(a["rain_mmh"]):.3e}'),
             rain_factor=round(1 + lwc / rho, 5),
             rho_eff=round(rho_eff, 5),
             q_ratio_vs_A1=round(rho_eff / A1_RHO, 4),
             q_pct_vs_A1=round((rho_eff / A1_RHO - 1) * 100, 2),
             nu_ratio_vs_A1=round(nu / kinematic_viscosity(15, 60, 1013.25), 3),
             dew_point_C=round(dew_point(a['T_C'], a['RH']), 1),
             effect=a['effect'],
             notes=('rho = CIPM-2007 moist-air density (common/air.py, Picard et al. 2008 [28]); nu = Sutherland mu / rho. '
                    'rho excludes rain; rho_eff = rho + LWC (rain momentum factor 1 + LWC/rho, DESIGN_BASIS s.4).'))
    air_out.append(o)

# q = 1/2 rho V^2 comparison table at a few speeds (relative to A1 at the same speed)
SPEEDS = [20, 30, 40, 50, 60]
q_table = dict(
    description='Dynamic pressure q = 0.5 rho_eff V^2 (Pa) for each air condition at the same speed; '
                'ratio to A1 is independent of V.',
    speeds_ms=SPEEDS,
    rows=[dict(id=o['id'], label=o['label'], rho_eff=o['rho_eff'], ratio_vs_A1=o['q_ratio_vs_A1'],
               q_Pa=[round(0.5 * o['rho_eff'] * V * V, 1) for V in SPEEDS]) for o in air_out],
)

# Reynolds number illustration (viscosity effect)
re_ill = []
for bid, B in [('B50', 45.72), ('B100', 50.0), ('BK (wing width)', 30.0)]:
    re_ill.append(dict(building=bid, width_m=B, V_ms=40,
                       Re_by_air={o['id']: float(f'{40 * B / o["nu"]:.3e}') for o in air_out}))

# --------------------------------------------------------------------------------------------
# 2. Terrain (EN 1991-1-4 Table 4.1 and Expr. 4.4/4.5) [1]
# --------------------------------------------------------------------------------------------
TERR = [
    ('T0', 'Sea / flooded open plain (EN cat. 0)', 0.003, 1.0,
     'Sea or coastal area exposed to the open sea; also used here for an upwind fetch over flood water.'),
    ('T2', 'Open country (EN cat. II)', 0.05, 2.0,
     'Low vegetation such as grass, with isolated obstacles at least 20 obstacle heights apart. This is the '
     'reference terrain for V_ref.'),
    ('T3', 'Suburban (EN cat. III)', 0.3, 5.0,
     'Regular cover of vegetation or buildings, or isolated obstacles at most 20 obstacle heights apart '
     '(villages, suburbs, permanent forest).'),
    ('T4', 'City centre (EN cat. IV)', 1.0, 10.0,
     'At least 15 % of the surface covered with buildings averaging over 15 m tall.'),
]
HEIGHTS = {'z10': 10.0, 'B50_H': 182.88, 'B100_H': 400.0, 'BK_585': 585.0, 'BK_H': 828.0}
terr_out = []
for tid, lab, z0, zmin, desc in TERR:
    kr = 0.19 * (z0 / 0.05) ** 0.07
    prof = {}
    for k, z in HEIGHTS.items():
        zz = max(z, zmin)
        prof[k] = dict(Vm_over_Vref=round(kr * math.log(zz / z0), 3), Iu=round(1 / math.log(zz / z0), 3))
    terr_out.append(dict(id=tid, label=lab, z0=z0, zmin=zmin, kr=round(kr, 4), description=desc,
                         profile=prof,
                         notes='EN 1991-1-4 log law, kI = c0 = 1. EN limits it to z <= 200 m; this project '
                               'extends it to 1000 m (DESIGN_BASIS s.4).'))
# useful cross-check: Irwin & Baker (2005) [14] say standard boundary-layer models give V600/V10 ~ 1.8 in open
# terrain, while MM5 mesoscale modelling for the UAE gave 1.6-1.7.
kr2 = 0.19
ratio_600_10_T2 = math.log(600 / 0.05) / math.log(10 / 0.05)

# --------------------------------------------------------------------------------------------
# 3. Ground states (SSI)
# --------------------------------------------------------------------------------------------
def sigma_v_eff(z, wt, gamma, gamma_w=9.81, surface_water=0.0):
    """Vertical effective stress (kPa) at depth z for a uniform unit weight gamma.
    Standing water above the surface adds the same total and pore pressure, so sigma'v is unchanged."""
    if z <= wt:
        return gamma * z
    return gamma * wt + (gamma - gamma_w) * (z - wt)


sites = json.load(open(os.path.join(ROOT, 'data', 'buildings.json')))['sites']
ssi_ex = []
for sid in ('S1', 'S2'):
    s = sites[sid]
    wt = s['water_table_normal_m']
    gam = s['layers'][0]['gamma']
    for z in (5.0, 10.0, 20.0):
        s1 = sigma_v_eff(z, wt, gam)
        s2 = sigma_v_eff(z, 0.0, gam)
        ssi_ex.append(dict(site=sid, depth_m=z, gamma_kNm3=gam, wt_G1_m=wt,
                           sigma_v_eff_G1_kPa=round(s1, 1), sigma_v_eff_G2_kPa=round(s2, 1),
                           Gmax_ratio_G2_over_G1=round(math.sqrt(s2 / s1), 3)))

ground_out = [
    dict(id='G1', label='Normal ground', water_table='as in site definition (S1: 8.0 m, S2: 2.5 m below ground)',
         water_table_depth_m=None, standing_water_m=0.0, top_soil_G_factor=1.0, buoyancy=False,
         effect='Design-basis ground. The soil above the water table carries its full weight as effective stress, '
                'so it has its normal stiffness.'),
    dict(id='G2', label='Saturated (after heavy rain)', water_table='at ground surface',
         water_table_depth_m=0.0, standing_water_m=0.0, top_soil_G_factor=1.0, buoyancy=True,
         effect='Raising the water table to the surface raises pore pressure and lowers vertical effective stress '
                "sigma'v. Small-strain stiffness Gmax goes as (sigma'v)^0.5, so the foundation springs soften "
                '(Gmax about 15-30 % lower in the top 20 m at site S1, and 5-20 % lower at the Dubai site S2, where the water '
                'table is already shallow). The raft is also buoyed up by the water pressure on its base. Effect on '
                'the tower: slightly lower frequencies, more rocking, and less margin against pile uplift.'),
    dict(id='G3', label='Flooded', water_table='at surface + 1.5 m standing water',
         water_table_depth_m=0.0, standing_water_m=1.5, top_soil_G_factor=0.6, top_soil_softened_depth_m=5.0,
         buoyancy=True, upwind_terrain_option='T0',
         effect='As G2, plus 1.5 m of standing water. Standing water adds equal total and pore pressure, so '
                "sigma'v in the soil does not drop further. The project assumes the top 5 m softens (G x 0.6) from "
                'loosening and possible scour or piping. Buoyancy on the raft increases by about 15 kPa. A flooded '
                'plain upwind is aerodynamically smooth (z0 about 0.003 m, like the sea), so near-ground winds are '
                'faster for the same gradient wind. Choose terrain T0 to see this.'),
]

# --------------------------------------------------------------------------------------------
# 4. Wind context (design wind speeds converted to V_ref = 10-min mean, 10 m, open terrain)
# --------------------------------------------------------------------------------------------
GUST_3S_TO_10MIN = 1.43   # Durst (1960) curve as given in ASCE 7 commentary: V3s/V3600 ~ 1.52, V600/V3600 ~ 1.06
HOURLY_TO_10MIN = 1.06
# IS 875-3:2015 cl. 6.4 own hourly-mean factor, category 2 (z0 = 0.02 m) at 10 m:
k2_hourly_cat2_10m = 0.1423 * math.log(10 / 0.02) * 0.02 ** 0.0706
# EN 1991-1-4 probability factor (Expr. 4.2, K = 0.2, n = 0.5) for serviceability return periods
def cprob(T_years):
    p = 1 - math.exp(-1 / T_years)       # annual exceedance probability for return period T
    return math.sqrt((1 - 0.2 * math.log(-math.log(1 - p))) / (1 - 0.2 * math.log(-math.log(0.98))))


C1, C10 = cprob(1.0), cprob(10.0)
# Sea (T0) 10 m mean -> open-terrain-equivalent V_ref using the same EN profile family
SEA_TO_OPEN = 0.19 * (0.003 / 0.05) ** 0.07 * math.log(10 / 0.003)


def ctx(id_, label, V_ref, basis, conversion, sources, note, **kw):
    d = dict(id=id_, label=label, V_ref=round(V_ref, 1), basis=basis, conversion=conversion,
             V_ref_10yr=round(V_ref * C10, 1), V_ref_1yr=round(V_ref * C1, 1),
             note=note, sources=sources)
    d.update(kw)
    return d


wind_context = [
    ctx('DXB', 'Dubai (Burj site), 50-yr', 23.5 * HOURLY_TO_10MIN,
        '50-yr mean-hourly 23.5 m/s, standard open terrain, 10 m (RWDI climate study for Burj Dubai); '
        '50-yr 3-s gust 37.7 m/s', f'10-min = 1.06 x hourly (Durst); gust check 37.7/{GUST_3S_TO_10MIN} = '
        f'{37.7 / GUST_3S_TO_10MIN:.1f} m/s', [14], 'Shamal and thunderstorm climate; non-cyclonic.',
        original=dict(V_hourly=23.5, V_3s=37.7, return_period_yr=50)),
    ctx('BOM', 'Mumbai, IS 875 Vb = 44', 44 / GUST_3S_TO_10MIN,
        'IS 875-3:2015 Annex A: Vb = 44 m/s (3-s gust, 10 m, terrain cat. 2, 50-yr)',
        f'Vb / {GUST_3S_TO_10MIN} (Durst 3-s to 10-min); IS 875 cl. 6.4 hourly factor k2,i = '
        f'{k2_hourly_cat2_10m:.3f} gives {44 * k2_hourly_cat2_10m * HOURLY_TO_10MIN:.1f} m/s',
        [2], 'West coast; cyclones are rarer than on the east coast.', original=dict(Vb_3s=44, return_period_yr=50)),
    ctx('HYD', 'Hyderabad, IS 875 Vb = 44', 44 / GUST_3S_TO_10MIN,
        'IS 875-3:2015 Annex A: Vb = 44 m/s', f'Vb / {GUST_3S_TO_10MIN}', [2],
        'Inland, non-cyclonic; the same Vb as Mumbai.', original=dict(Vb_3s=44, return_period_yr=50)),
    ctx('MAA', 'Chennai / Visakhapatnam, IS 875 Vb = 50', 50 / GUST_3S_TO_10MIN,
        'IS 875-3:2015 Annex A: Vb = 50 m/s (Chennai, Vishakapatnam)', f'Vb / {GUST_3S_TO_10MIN}', [2],
        'East-coast cyclone belt. Within 60 km of the coast, k4 = 1.15 (industrial) or 1.30 (post-cyclone '
        'importance) also applies.', original=dict(Vb_3s=50, return_period_yr=50)),
    ctx('MAA_k4', 'Chennai/Vizag with k4 = 1.15', 50 * 1.15 / GUST_3S_TO_10MIN,
        'IS 875-3:2015 cl. 6.3.4: Vb x k4, with k4 = 1.15', f'1.15 Vb / {GUST_3S_TO_10MIN}', [2],
        'Cyclone importance factor (k4 = 1.00 for ordinary buildings; shown for context).',
        original=dict(Vb_3s=50, k4=1.15)),
    ctx('CAT4', 'Severe tropical cyclone (SSHWS Cat. 4)', 60.0 / SEA_TO_OPEN,
        'Saffir-Simpson Cat. 4: 1-min sustained 58-70 m/s (113-136 kt) at 10 m over water',
        f'10-min at sea ~ 1-min / 1.05 to 1.11 (WMO, Harper et al. 2010) = 52-66 m/s, mid 60 m/s; '
        f'open-terrain-equivalent V_ref = 60 / {SEA_TO_OPEN:.3f} (EN profile, T0 to T2)', [29, 30],
        'With terrain T0 selected, use V_ref ~ 47 m/s (= 60 m/s 10-min at 10 m over the sea). With T2, slide to '
        '60 m/s for a Cat. 4 crossing open land with no decay (upper bound). IMD "extremely severe cyclonic storm" '
        '= 90-119 kt 3-min mean.',
        V_10min_at_sea=60.0, V_ref_open_equiv=round(60.0 / SEA_TO_OPEN, 1)),
]
for w in wind_context:   # dashboard uses "V_ref" for markers
    w['V_ref_note'] = '10-min mean at 10 m, open terrain (z0 = 0.05 m), 50-yr unless stated'

conversions = dict(
    gust_3s_to_10min_open_terrain=GUST_3S_TO_10MIN,
    gust_3s_to_10min_range='1.40-1.52. Durst (ASCE 7 commentary) gives about 1.43. EN 1991-1-4 qp/qm at 10 m in '
                           'cat. II gives sqrt(1 + 7 Iv) = 1.53. WMO TC tables (Harper et al. 2010) give 1.52 '
                           'off-land, 1.38 off-sea and 1.23 at sea; 1.66 in-land in tropical-cyclone gusts.',
    hourly_to_10min=HOURLY_TO_10MIN,
    IS875_k2i_hourly_cat2_10m=round(k2_hourly_cat2_10m, 4),
    IS875_note='IS 875-3:2015 Vb = 3-s gust at 10 m, terrain cat. 2 (z0 = 0.02 m), 50-yr. EN 1991-1-4 vb = 10-min '
               'mean at 10 m, cat. II (z0 = 0.05 m), 50-yr (annual p = 0.02). ASCE 7-22 V = 3-s gust at 10 m, '
               'exposure C, MRI 300-3000 yr by risk category.',
    cprob_1yr=round(C1, 4), cprob_10yr=round(C10, 4),
    cprob_note='EN 1991-1-4 Expr. (4.2) with K = 0.2, n = 0.5; T-year speed = cprob x 50-yr speed '
               '(annual exceedance p = 1 - exp(-1/T)).',
    sea_10m_to_open_Vref=round(SEA_TO_OPEN, 4),
    EN_V600_over_V10_T2=round(ratio_600_10_T2, 3),
    EN_V600_over_V10_note='The EN log law in T2 gives V600/V10 = ln(600/0.05)/ln(10/0.05) = 1.77. This matches the '
                          'about 1.8 "standard boundary layer" value quoted by Irwin & Baker (2005) for Dubai; '
                          'MM5 mesoscale modelling gave 1.6-1.7, so the project profile is slightly conservative '
                          'at the Burj top.',
)

# --------------------------------------------------------------------------------------------
# 5. Comfort criteria (peak acceleration at the top occupied floor)
# --------------------------------------------------------------------------------------------
def iso_res_mg(f):
    """ISO 10137 'residences' curve approximated as sqrt(2) x ISO 6897 curve 1 r.m.s. limit:
    a_rms = exp(-3.65 - 0.41 ln f) m/s2 (ISO 6897:1984). VTT (2016) [33] notes the ISO 6897 suggested
    peak curve is 'practically identical' to ISO 10137 residences. Approximation; confidence medium."""
    return math.sqrt(2) * math.exp(-3.65 - 0.41 * math.log(f)) / G * 1000


FREQS = [0.06, 0.08, 0.1, 0.12, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 1.0]
criteria = dict(
    units='milli-g peak (1 milli-g = 0.00981 m/s2)',
    ISO10137_2007=dict(
        return_period_yr=1, basis='peak acceleration, frequency-dependent, 0.06-5 Hz (Annex D)',
        residential_mg=[round(iso_res_mg(f), 1) for f in FREQS],
        office_mg=[round(1.5 * iso_res_mg(f), 1) for f in FREQS],
        hotel_mg=[round(1.25 * iso_res_mg(f), 1) for f in FREQS],
        freqs_Hz=FREQS,
        note=('Offices = 1.5 x residences (ISO 10137 Annex D, verified). The residences curve here is sqrt(2) x '
              'ISO 6897 curve 1 [a_rms = exp(-3.65 - 0.41 ln f)], which VTT (2016) reports as practically identical; '
              'the exact Fig. D.1 values were not accessible (paywalled). ISO 10137 gives no hotel curve; '
              'hotel = midpoint, a project assumption.'),
        confidence='medium',
        at_project_freqs={f'{f} Hz': dict(residential=round(iso_res_mg(f), 1), office=round(1.5 * iso_res_mg(f), 1))
                          for f in (0.0885, 0.12, 0.2)}),
    NBCC_2015_commentary=dict(
        return_period_yr=10, residential_mg=[10, 15], hotel_mg=[15, 20], office_mg=[20, 30],
        note='NBCC structural commentary: 10-30 milli-g (1-3 % g) peak at 10-yr, lower end for residential, upper '
             'end for office; frequency-independent. Common practice adopts 15 (residential), 20 (hotel) and 25 '
             '(office) milli-g (Isyumov 1995; Denoon & Strobel 2012). Hotel = practice value, not code.',
        confidence='high (range); medium (hotel)'),
    China_JGJ3_HK_2004=dict(return_period_yr=10, residential_mg=round(0.15 / G * 1000, 1),
                            office_mg=round(0.25 / G * 1000, 1),
                            note='JGJ 3-2010 / Hong Kong CoP: 0.15 m/s2 residential, 0.25 m/s2 office (Denoon & Strobel '
                                 '2012).', confidence='high'),
    AIJ_GEH_2004=dict(return_period_yr=1, curves=['H-10', 'H-30', 'H-50', 'H-70', 'H-90'],
                      note='Probabilistic perception curves: H-90 means 90 % of people perceive the motion. The '
                           'ISO 10137 residences curve is close to H-90 (VTT 2016). The owner picks the acceptable '
                           'perception level.', confidence='high (definition)'),
    ISO6897_1984=dict(return_period_yr=5, basis='r.m.s. over the worst 10 min, 0.063-1 Hz',
                      curve1_rms='a_rms = exp(-3.65 - 0.41 ln f) m/s2 (general-purpose buildings)',
                      confidence='medium (formula as commonly reproduced; standard not accessed)'),
    Burj_design_context=dict(note='RWDI aeroelastic tests predicted about 12 milli-g peak (residential levels, 1.5 % '
                                  'damping) for return periods of 1-10 yr, within ISO guidance without auxiliary '
                                  'damping. The first force-balance estimate (2003) was 37 milli-g for 5-yr '
                                  '(Irwin & Baker 2005).',
                             confidence='high'),
    dashboard_default=dict(check_return_period_yr=10, residential_mg=15, hotel_mg=20, office_mg=25,
                           warn_factor=0.8,
                           note='Simple frequency-independent check at the 10-yr wind for the comfort traffic '
                                'light; the ISO 10137 1-yr curve is shown for reference.'),
)

# --------------------------------------------------------------------------------------------
out = dict(
    generated_by='research/01_conditions.py',
    air=air_out, ground=ground_out, terrain=terr_out,
    q_comparison=q_table,
    reynolds_illustration=dict(
        description='Re = V B / nu at V = 40 m/s. Re is 10^7 to 10^8 in every condition, so changing the air '
                    'changes Re by at most +/-20 %. Sharp-edged towers separate at the corners at any Re in this '
                    'range, so their force coefficients barely change. Rounded or curved shapes (BK wing tips) can '
                    'be Re-sensitive; RWDI ran 1:50 high-Re tests for the Burj and found the 1:500 results already '
                    'asymptotic (Irwin & Baker 2005).',
        cases=re_ill),
    ssi_effective_stress_examples=dict(
        description="sigma'v and Gmax ~ sqrt(sigma'v) for G1 vs G2 (uniform unit weight of the top layer; "
                    "illustrative)", rows=ssi_ex),
    wind_context=wind_context,
    wind_conversions=conversions,
    criteria=criteria,
    sources='See docs/references.md; facts in research/facts.json',
)

with open(os.path.join(ROOT, 'data', 'conditions.json'), 'w') as fh:
    json.dump(out, fh, indent=1)
with open(os.path.join(ROOT, 'dashboard', 'data', 'conditions.js'), 'w') as fh:
    fh.write('// generated by research/01_conditions.py -- do not edit by hand\n')
    fh.write('window.CONDITIONS = ' + json.dumps(out, separators=(',', ':')) + ';\n')
with open(os.path.join(ROOT, 'research', 'criteria.json'), 'w') as fh:
    json.dump(criteria, fh, indent=1)

# console summary
print(f'{"id":4s} {"rho":>8s} {"rho_eff":>8s} {"q/qA1":>7s} {"nu":>10s} {"Td":>6s}')
for o in air_out:
    print(f'{o["id"]:4s} {o["rho"]:8.4f} {o["rho_eff"]:8.4f} {o["q_ratio_vs_A1"]:7.4f} {o["nu"]:10.3e} {o["dew_point_C"]:6.1f}')
print('LWC(50 mm/h): basis', lwc_design_basis(50), ' MP check', lwc_marshall_palmer(50))
for w in wind_context:
    print(f'{w["id"]:7s} V_ref={w["V_ref"]:5.1f}  10yr={w["V_ref_10yr"]:5.1f}  1yr={w["V_ref_1yr"]:5.1f}  {w["label"]}')
print('cprob 1yr, 10yr =', round(C1, 4), round(C10, 4), ' k2i =', round(k2_hourly_cat2_10m, 4),
      ' sea->open', round(SEA_TO_OPEN, 4))
print('ISO res/office mg @0.0885,0.12,0.2 Hz:', [(round(iso_res_mg(f), 1), round(1.5 * iso_res_mg(f), 1)) for f in (0.0885, 0.12, 0.2)])
for r in ssi_ex:
    print(r)
