# FEM, SSI and wind-response package (`fem/`)

Structural, geotechnical and structural-dynamics work package of the *Wind effects on tall buildings* project.
The contract is `DESIGN_BASIS.md`. Every number on the dashboard that comes from this package traces to the scripts below.

| Script | Purpose | Outputs |
|---|---|---|
| `femlib.py` | shared geometry, stick-model and OpenSees helpers | - |
| `01_models.py` | OpenSeesPy 3D stick models; stiffness calibration to `target_fixed_base` | `data/fem_model_<BID>.json` |
| `02_ssi.py` | soil profile per ground state, piled-raft springs, SSI modal analysis, flexibility matrices | `data/fem_<BID>.json`, `data/fem_<BID>_flex.npz` |
| `03_response.py` | frequency-domain wind-response grid (13 392 cases + B50 2 % damping variant) | `data/response_grid.json`, `dashboard/data/response_grid.js`, `dashboard/data/fem_modes.js` |
| `04_verify.py` | verification (a)-(c) and the dashboard figures | `data/fem_verification.json`, `dashboard/img/fem_*.png`, `dashboard/img/fem_manifest.js` |
| `run.sh`, `run_all.sh` | WSL runners (single-threaded BLAS) | - |

Run everything with `wsl -d Ubuntu-22.04 -- bash /mnt/d/wind_tall_buildings/fem/run_all.sh`.
When new CFD files appear (`data/cfd_<BID>_<dir>.json`, `data/cfd_unsteady_<BID>.json`), re-run from step 3:
`run_all.sh 3`, which takes about 4 minutes. Files named `_*.py` are diagnostics: `_diag_aero.py` gives the implied aerodynamic coefficients, and `_tables.py` gives the tables below.

---------------------------------------------------------------------------------------------------------------

## 1. Stick models (`01_models.py`)

- **Model**: OpenSeesPy 3.7.1, `ndm=3, ndf=6`.
  - Vertical `elasticBeamColumn` elements (Euler-Bernoulli) between floor nodes, with a base node at z = 0.
  - Geometric transformation: `Linear`, with vecxz = global X. So `Iy` → x-sway and `Iz` → y-sway.
- **Nodes**:
  - B50: one per floor (50 + base).
  - B100: one per floor (100 + base).
  - BK: one per ~2 floors (≈ 7.5 m) to 585 m, then ≈ 10 m in the pinnacle/spire, with tier boundaries always on nodes. That gives 107 + base.
- **Mass** (lumped):
  - B50/B100: bulk density × plan area × storey height per floor. Totals: 40 776 t and 200 000 t.
  - BK: `mass_per_floor_area` (1.1 t/m²) × tier area × floors in the segment, up to 585 m. Above that, `spire_mass_t` (4 000 t) is distributed in proportion to tier area × length. Total 766 900 t.
  - The mass moment of inertia about z per node = m × polar radius of gyration of the tier polygon.
  - Rotary inertia about x/y is negligible (1e-6 m).
- **Stiffness and taper**:
  - B50/B100: EI(z) = s · E · 0.05 · I_plan · (1 − 0.6 z/H), where I_plan is the gross plan second moment. GJ and EA follow the same taper. The stiffness at the top is 40 % of the base, representing wall and column downsizing.
  - BK (buttressed core): EI(z) = s · E · 0.10 · I_poly(z) · (1 − 0.5 z/585). I_poly is the tier polygon inertia, so the spiral wing setbacks reduce the stiffness automatically.
  - BK steel pinnacle/spire (≥ 585 m): equivalent thin circular steel tube, radius 0.9 × hexagon circumradius. Steel area = 70 % of the local spire mass / 7850. E = 200 GPa. **Not calibrated.**
- **Calibration**: the scale factors s_x, s_y, s_t are updated by s ← s (f_target/f)². For BK, T1 = 11.3 s is assigned to x (along wing A) and T2 = 10.2 s to y. This assignment is an assumption.

### Calibration (fixed base)

| Building | nodes | mass (t) | mode | target (Hz) | model (Hz) | error (%) | f2/f1 (sway) | mode-shape exponent β |
|---|---|---|---|---|---|---|---|---|
| B50 | 51 | 40 776 | x / y / t | 0.200 / 0.200 / 0.400 | 0.2000 / 0.2000 / 0.4000 | < 0.001 | 5.75 | 1.82 |
| B100 | 101 | 200 000 | x / y / t | 0.120 / 0.120 / 0.300 | 0.1200 / 0.1200 / 0.3000 | < 0.001 | 5.75 | 1.82 |
| BK | 108 | 766 900 | x / y / t | 0.0885 / 0.0980 / 0.2326 | 0.0885 / 0.0980 / 0.2326 | ≤ 0.009 | 5.12 | 1.84 |

β is the exponent of a fit φ ≈ (z/H)^β. These flexural sticks give β ≈ 1.8 and f2/f1 ≈ 5.1–5.8.
Real core-frame towers are closer to β ≈ 1–1.5 and f2/f1 ≈ 3–4 because of shear (frame) flexibility.
This is a known limitation of an Euler-Bernoulli stick. The fundamental modes, which drive the wind response, are exact by calibration.

## 2. Soil-structure interaction (`02_ssi.py`)

### 2.1 Soil profile per ground state

- **Small-strain modulus at the site water table (G1)**: Gmax = ρ Vs², with Vs from `buildings.json`.
- **Other water tables**: Gmax(σ'v) = Gmax,G1 · (σ'v / σ'v,G1)^n.
  - n = 0.5 for soils (Hardin & Drnevich 1972; Seed & Idriss 1970).
  - n = 0.25 for weathered or weak rock (basalt, calcarenite, siltstone), because cemented materials are less stress-sensitive. This exponent is an assumption.
- **G2**: water table at the surface.
- **G3**: G2 plus 1.5 m of standing water, which leaves σ'v unchanged (it raises total stress and pore pressure equally). The top 5 m is softened by G × 0.6.
- **Wind-level strain compatibility**: G/Gmax = 0.6 (soil) and 0.8 (rock), for cyclic shear strain γ ≈ 1e-4 to 1e-3 on the Vucetic & Dobry (1991) curves. This follows common tall-building practice (Poulos 2016).

### 2.2 Raft impedance

- **Formulas**: Gazetas (1991) static stiffness of an arbitrarily shaped foundation, using Ab, the circumscribed 2L × 2B rectangle, χ = Ab/4L², Ibx, Iby and Jt.
  - The full-contact embedment factors are taken from NIST GCR 12-917-21 (2012), Table 2-2a.
  - Sidewall terms are scaled by G_side/G_base.
- **Half-space G**: from the travel-time averaged effective profile velocity below the raft (NIST GCR 12-917-21; Stewart et al. 2003).
  - Depth zp = √(A/4) for sway, vertical and torsion.
  - Depth zp = (3I/4)^¼ for rocking.
  - An arithmetic average over-weights the deep rock and was rejected.
- **Raft geometry**:
  - B50 raft: 40 m (x) × 55 m (y), with the long side parallel to the 45.72 m face (assumption), and 96 piles on an 8 × 12 grid.
  - B100: 70 × 70 m, 196 piles on a 14 × 14 grid.
  - BK: the base Y-polygon scaled to 7 000 m², with 193 piles on a regular grid inside it (target 194; 1.5 m × 47.45 m, raft base at 10 m).

### 2.3 Pile group and piled raft

- **Single pile**:
  - Axial: Randolph & Wroth (1978) closed form, with Ep = 30 GPa and G at the toe, along the shaft and below the toe.
  - Lateral, fixed head: Randolph (1981), with the critical length lc = 2 r0 (Ep/Gc)^(2/7).
- **Group**: K_group = n^(1−e) K_single, with e = 0.5 axial and 0.4 lateral (Fleming et al. 1992; Randolph 1994). Group rocking and torsion come from rigid-cap kinematics: (K_v/n) Σx² and (K_h/n) Σr².
- **Piled raft**: Randolph (1994) / Clancy & Randolph (1993), with α_rp = 0.8.
  - It is written as the symmetric flexibility matrix [[1/Kp, c],[c, 1/Kr]] with c = α/max(Kp, Kr) and equal displacements.
  - For Kr ≤ Kp this is *identical* to K = (Kp + Kr(1−2α))/(1 − α²Kr/Kp).
  - For Kr > Kp, the closed form stops being positive-definite and returned negative raft shares, so the generalisation keeps it physical. This situation occurs here because the large embedded rafts are stiffer than the pile groups.
- **Dashpots**: Wolf (1994) cone-model high-frequency dashpots, C = ρ V A, ρ Vla I, etc.
  - They are stored for documentation only (`dashpots_doc`). At wind frequencies the dimensionless frequency a0 = ωB/Vs < 0.1, so radiation damping is negligible and it is **not** used in the response.

### 2.4 Springs and SSI modal results

The springs are frequency-independent zeroLength springs at the base node. The raft mass and rotary inertia are lumped at the base node.

| Building | state | WT (m) | G sway / rock / side (MPa) | kx | ky | kz (GN/m) | krx | kry | kt (GN·m/rad) | raft share (vert / rock) | f1x (Hz) | f1y (Hz) | ft (Hz) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B50 | fixed | – | – | – | – | – | – | – | – | – | 0.2000 | 0.2000 | 0.4000 |
| B50 | G1 | 8.0 | 116 / 120 / 61 | 18.8 | 18.5 | 22.9 | 14 500 | 8 180 | 18 800 | 0.46 / 0.91 | 0.1916 (−4.2 %) | 0.1950 (−2.5 %) | 0.3995 (−0.1 %) |
| B50 | G2 | 0.0 | 92 / 95 / 43 | 14.6 | 14.3 | 20.3 | 11 200 | 6 370 | 14 300 | 0.34 / 0.90 | 0.1894 (−5.3 %) | 0.1937 (−3.2 %) | 0.3993 (−0.2 %) |
| B50 | G3 | 0.0 + 1.5 | 92 / 95 / 29 | 14.1 | 13.7 | 20.2 | 10 500 | 6 010 | 13 000 | 0.32 / 0.89 | 0.1888 (−5.6 %) | 0.1932 (−3.4 %) | 0.3992 (−0.2 %) |
| B100 | fixed | – | – | – | – | – | – | – | – | – | 0.1200 | 0.1200 | 0.3000 |
| B100 | G1 | 8.0 | 190 / 190 / 61 | 44.6 | 44.6 | 103.8 | 51 400 | 55 800 | 89 400 | 0.13 / 0.71 | 0.1140 (−5.0 %) | 0.1135 (−5.4 %) | 0.2996 (−0.1 %) |
| B100 | G2 | 0.0 | 161 / 161 / 43 | 37.3 | 37.3 | 100.7 | 44 400 | 47 100 | 72 900 | 0.10 / 0.58 | 0.1130 (−5.9 %) | 0.1126 (−6.2 %) | 0.2995 (−0.2 %) |
| B100 | G3 | 0.0 + 1.5 | 161 / 161 / 34 | 36.7 | 36.7 | 100.7 | 44 100 | 46 000 | 70 100 | 0.10 / 0.55 | 0.1128 (−6.0 %) | 0.1125 (−6.2 %) | 0.2995 (−0.2 %) |
| BK | fixed | – | – | – | – | – | – | – | – | – | 0.0885 | 0.0980 | 0.2326 |
| BK | G1 | 2.5 | 469 / 502 / 272 | 136.3 | 134.9 | 153.9 | 342 000 | 299 000 | 530 000 | 0.81 / 0.93 | 0.0850 (−4.0 %) | 0.0939 (−4.2 %) | 0.2323 (−0.1 %) |
| BK | G2 | 0.0 | 452 / 485 / 246 | 130.7 | 129.4 | 148.4 | 326 000 | 287 000 | 504 000 | 0.80 / 0.93 | 0.0849 (−4.1 %) | 0.0937 (−4.4 %) | 0.2323 (−0.1 %) |
| BK | G3 | 0.0 + 1.5 | 452 / 485 / 223 | 129.6 | 128.2 | 147.9 | 320 000 | 284 000 | 493 000 | 0.80 / 0.93 | 0.0848 (−4.2 %) | 0.0936 (−4.5 %) | 0.2323 (−0.1 %) |

Single piles (G1): B50 Kv = 2.1 GN/m, Kh = 0.58 GN/m; B100 Kv = 7.2, Kh = 1.37 GN/m; BK Kv = 6.5, Kh = 1.9 GN/m (194-pile target, 1.5 m × 47.45 m, raft base 10 m; S2 5-layer profile with assumed Vs, see research/issues.md).

**Findings**:
- SSI lowers the sway frequencies by 2.5–6 %. Torsion is almost unaffected (< 0.2 %).
- Saturation (G1 → G2) adds a further 0.2–1.1 %. It matters most for B50 and B100 on the alluvial site S1 (water table 8 m). It is tiny for BK on S2 (water table already at 2.5 m; calcarenite rock).
- Flooding (G2 → G3) changes the springs by < 0.3 % because the softened top 5 m lies mostly above the raft base. The important effect of flooding is **buoyancy** on the raft (§3.6).

Mode shapes are normalised to 1 at the top occupied floor. They include the base sway/rocking contribution. The generalised mass M_gen = φᵀMφ includes the raft.

## 3. Wind-response engine (`03_response.py`)

### 3.1 Grid
- **Axes**: building × air (A1–A6) × ground (G1–G3) × terrain (T0, T2, T3, T4) × direction (B50 0/90, B100 0/45, BK 0/60) × V_ref = 10, 12, …, 70 m/s. That is 4 464 cases per building.
- **Damping variant**: `B50@z2` repeats B50 with 2 % damping.
- **Layout**: see `dashboard/DATA_FORMAT.md`, which this output matches.
  - Flat index: idx = ((((a·nG + g)·nT + t)·nD + d)·nV + v), with V fastest.
  - Values are rounded to 4 significant figures.
  - The file is about 4.3 MB.

### 3.2 Wind and air
- **Mean wind**: EN 1991-1-4 log law, Vm(z) = kr ln(z/z0) V_ref, with kr = 0.19 (z0/0.05)^0.07 and z clipped to [zmin, 1000 m]. The log law to 1000 m is a simplification documented in DESIGN_BASIS.
- **Turbulence**:
  - Iu = 1/ln(z/z0), σu = kr V_ref.
  - Length scale L(z) = 300 (z/200)^(0.67 + 0.05 ln z0) (EN 1991-1-4 B.1).
  - von Kármán spectrum: f Su/σu² = 4n/(1 + 70.8n²)^(5/6), with n = fL/Vm.
- **Air density**: from `common/air.py` (CIPM-2007): A1 1.221, A2 1.094, A3 1.358, A4 1.148, A5 1.095, A6 1.089 kg/m³.
  - A4 adds the rain factor 1 + LWC/ρ, with LWC = 7.2e-5 R^0.88 for R = 50 mm/h. The factor is 1.0020, which is negligible.
  - Density enters linearly in the mean loads, and quadratically in the fluctuating spectra divided by the total damping. Through the along-wind aerodynamic damping, it also enters non-linearly in the resonant response.

### 3.3 Aerodynamic input (`meta.aero_source`, `meta.aero_detail`)
- **CFD**: if `data/cfd_<BID>_<dir>.json` exists, the sectional Cfx_z, Cfy_z and Cmz_z (in building axes, normalised by q(z)b(z) and q(z)b(z)²) are interpolated to the nodes.
  - Drag = Cfx cosθ + Cfy sinθ.
  - The mean lift and mean torque are taken from the CFD.
- **Unsteady CFD**: if `cfd_unsteady_<BID>.json` exists, its St is used. Its CL_rms is used too, multiplied by 0.4 when the method is 2D. This factor converts smooth-flow, infinite-span 2D rms lift to the 3D sectional value in a turbulent boundary layer (Vickery 1966).
- **Otherwise, literature values** (sectional, on the projected width b):

| case | Cd | St | CL' | CT' | λ (lift correlation, × b) | basis |
|---|---|---|---|---|---|---|
| B50 0° (D/B 0.67) | 1.4 | 0.10 | 0.34 | 0.06 | 2.5 | Melbourne 1980; Obasaju 1992; Holmes 2015 |
| B50 90° (D/B 1.5) | 1.1 | 0.10 | 0.30 | 0.05 | 2.5 | ESDU 71016; Holmes 2015 |
| B100 0° | 1.35 | 0.12 | 0.38 | 0.07 | 2.5 | Vickery 1966; TPU aerodynamic database |
| B100 45° | 1.0 | 0.13 | 0.27 | 0.04 | 2.5 | Tamura & Miyagi 1999; TPU database |
| BK 0° / 60° | 1.0 / 1.1 | 0.14 | 0.25 / 0.22 | 0.04 | 1.5 | Irwin, Kilpatrick & Frisque 2008; Irwin 2009 (assumed) |

- **CL' choice**: chosen so that the implied rms across-wind base-moment coefficient C_ML' = σ_M/(q_H b H²) ≈ 0.12 for the square and CAARC-0° cases in T3. The literature range is 0.10–0.13 (Kareem 1982; Lin et al. 2005; TPU). Implied values from `_diag_aero.py`:
  - C_MD' (background) 0.09–0.14.
  - C_T' = σ_T/(q_H b² H) 0.021–0.038.
  - Peak of f S_ML/(q_H b H²)² 0.008–0.03.
- **BK (Y-plan)**: lower CL', shorter correlation (λ = 1.5) and a local shedding frequency that varies along the height. The tapering, setback plan was chosen to "confuse the wind", so the vortex shedding is incoherent along the height (Irwin et al. 2008).

### 3.4 Load model and response
- **Along-wind (quasi-steady)**: p'(z) = 2 p̄(z) u'/Vm.
  - Cross-spectrum S_pp(z1, z2, f) = A1 A2 √(Su1 Su2 J1 J2) exp(−Cz f |Δz| / V̄).
  - Cz = 10 (Davenport).
  - J = 2/η² (η − 1 + e^−η) is the lateral (width) admittance, with η = Cy f b/Vm and Cy = 16 (Vickery 1970).
- **Across-wind (wake)**:
  - σ_L(z) = q b CL' dz.
  - Band spectrum: f S/σ² = (f/fs)/(√π B) exp{−[(1 − f/fs)/B]²}, with fs(z) = St Vm(z)/b(z) and B = 0.1 + 2Iu (Vickery & Clark 1972; Holmes 2015 §11).
  - Spanwise correlation exp(−|Δz|/(λ b̄)).
- **Torsion**: a two-component model of the AIJ-RLB (2004) type, built from a buffeting part (von Kármán) and a shedding peak (band spectrum with bandwidth 1.5B), mixed 50/50.
  - σ_T(z) = q b d CT' dz.
  - Correlation exp(−|Δz|/2b̄).
  - The AIJ closed-form torsional spectrum was not available to us in verified form. This simplified model is therefore labelled "AIJ-type", and its parameters are literature-informed assumptions.
- **Background (quasi-static)**: σ_B² = aᵀ C a, where C = ∫ S_pp df is integrated over 360 log-spaced frequencies from 0.001 to 5 Hz, and a = influence vector.
  - The influence vectors are: z for base moment, 1 for base shear, and a row of the OpenSees **flexibility matrix** (with SSI) for displacement and storey drift.
  - All modes are therefore included quasi-statically.
- **Resonant**: modes 1x and 1y (with SSI):
  - σ_q² = π f S_Q(f)/(4 ζ K²), with S_Q = φᵀ S_pp(f) φ, K = M_gen (2πf)², and projections cos θ / sin θ of drag and lift onto x and y.
  - The x–y cross-term uses CQC (Der Kiureghian 1981) × force correlation. This matters for B100 at 45°, where fx ≈ fy.
  - Resonant quantities: base moment ω² Σ m φ z, shear ω² Σ m φ, acceleration ω² φ.
- **Damping**:
  - Structural damping from `buildings.json` (1 %, 1.5 %, 1.5 %).
  - Plus along-wind aerodynamic damping ζ_a = ρ Σ Cd b Vm φ² dz / (4π f M_gen), projected by cos²θ.
  - Across-wind aerodynamic damping, which can be negative near lock-in, is **not** modelled.
- **Peaks**: r_peak = |r̄| + √((g_B σ_B)² + (g_R σ_R)²), with g_B = 3.5 and g_R = √(2 ln νT) + 0.5772/√(2 ln νT) (Davenport 1964), ν = f, T = 600 s.
- **Torsion outputs**: base torque peak, and the corner acceleration a_t = r_corner · ω_t² φ_t σ_qt g_R at the top occupied floor.

### 3.5 Outputs and checks
- **Top occupied floor**: B50 182.88 m, B100 400 m, BK 585.4 m (research/facts.json). u, v, a and drift are evaluated there; for BK this is evaluated at the nearest node, 585.0 m.
- **a_comb**: SRSS of the along-wind, across-wind and torsional-corner peaks, in milli-g.
- **Comfort** (from `research/criteria.json`, 10-yr NBCC practice): residential 15, hotel 20, office 25 milli-g.
  - Occupancy: B50 office, B100 mixed-use/hotel, BK residential top floors.
  - ok < 0.8 × limit, warn up to the limit, fail above.
  - The ISO 10137 1-yr curves are copied into `meta.comfort_limits.iso10137_1yr` for reference.
  - Strictly, the check applies only to 1–10-yr winds, about 0.75–0.85 × the 50-yr V_ref.
- **Drift**: r = max(peak top displacement vector / (H/500), max inter-storey drift / (1/400)). ok r < 0.8, warn 0.8–1, fail > 1.
  - Drift includes rigid-body rocking.
  - The storey drift is the peak SRSS of along and across over the occupied storeys. For BK, nodes are 2 floors apart, so drift is averaged over 2 floors.
- **Force conventions**:
  - `Fx_*`: along-wind base shear, in wind axes. `Fy_peak`: across-wind base shear.
  - `Mx_peak` / `My_peak`: moments about the **building** x / y axes. `M_along_*` / `M_across_peak` are in wind axes.

### 3.6 Foundation
- **Net vertical load**: N = W − U.
  - W = superstructure + raft weight.
  - U = γw · h · A_raft, where h = max(0, raft depth − WT) + flood depth. For B50, U = 0 at G1 and 6 m head at G2. For BK, 4.5 m head at G1.
- **Moment at raft level**: M_raft = M_base + V_base · D.
- **Raft edge pressure**: q = N/A ± √((Mx/Sx)² + (My/Sy)²), assuming *all* the load goes to the raft.
- **Pile axial loads**: N_i = N/n ± √((Mx yᵢ/Σy²)² + (My xᵢ/Σx²)²), max over the piles, assuming *all* the load goes to the piles on a rigid cap.
  - The two are deliberate conservative bounds. The elastic raft/pile shares from §2.3 are given in `fem_<BID>.json` (`raft_load_share`).
- **Rocking**: rotation = √((Mx/krx)² + (My/kry)²), in mrad.
- **Uplift check**: fail if pile N_min < 0 (pile tension); warn if q_min < 0 (raft edge lift-off).

## 4. Verification (`04_verify.py`, `data/fem_verification.json`)

| check | case | result |
|---|---|---|
| (a) modal | uniform cantilever, 50 elements | bending modes 1–3: −0.018 / −0.064 / −0.105 %; torsion modes 1–2: −0.004 / −0.037 % (lumped-mass discretisation only) |
| (b) EN 1991-1-4 | B50 0°, V_ref 30, T3, A1, G1, cf = moment-equivalent CFD Cfx(z) | EN cs·cd = 1.004 (B² 0.51, R² 0.71, kp 3.19); M_EN = 2 105 MNm vs spectral 2 075 MNm, **ratio 0.986**; mean 964 vs 964 MNm. Curve over V_ref in `fem_verify_en.png` |
| (c) time domain | B50 G1 OpenSees model, 0°, V_ref 30, T3; 6 × 600 s multi-point turbulence (Shinozuka–Deodatis, von Kármán + Davenport coherence + width admittance); Newmark avg. acceleration, 1 % Rayleigh damping | TD / FD: mean 1.00, σ 1.00 (0.114 m), peak 0.94 (0.615 ± 0.066 vs 0.657 m), σ_acc 0.98, peak acc 1.02 |

Notes:
- `modalDamping` in OpenSees 3.7 with a Linear algorithm drifted in the transient analysis, so Rayleigh damping is used (1 % at f1x and f2x).
- In (c) the frequency-domain peak is ~6 % conservative. This is consistent with the separate g_B = 3.5 / Davenport g_R peak factors against the mean of six 10-min maxima, whose sample scatter is ±0.066 m.

## 5. Sample results

A1, G1, T3, direction 0°. Peaks; a in milli-g at the top occupied floor. The 0° along-wind loads of B50 use the CFD mean coefficients; everything else uses literature values.

| | V_ref | V_H (m/s) | u_top mean / peak (m) | v_top peak (m) | a_along / a_across / a_tors / a_comb | M_along (MNm) | M_across (MNm) | lock-in |
|---|---|---|---|---|---|---|---|---|
| B50 | 30 | 41.4 | 0.28 / 0.61 | 0.20 | 36 / 6 / 22 / **43** | 2 075 | 698 | no (Vcr 89) |
| B50 | 50 | 69.1 | 0.76 / 1.95 | 4.34 | 146 / 659 / 73 / **679** | 6 523 | 14 130 | no |
| B100 | 30 | 46.5 | 0.48 / 0.98 | 2.86 | 19 / 147 / 14 / **149** | 12 350 | 33 520 | **yes** (Vcr 47) |
| B100 | 50 | 77.5 | 1.33 / 3.08 | 4.14 | 76 / 208 / 106 / **246** | 38 430 | 48 670 | no |
| BK | 30 | 49.0 | 0.72 / 1.33 | 1.73 | 12 / 60 / 9 / **62** | 46 450 | 71 780 | no (60°: yes) |
| BK | 50 | 81.6 | 2.00 / 4.12 | 4.96 | 49 / 174 / 37 / **184** | 143 000 | 206 200 | no |

**Main findings:**
- **Across-wind response governs** B100 and BK at V_ref ≥ 25 m/s, and B50 at 90° (wind on the narrow face).
- **Comfort**: with the prescribed low frequencies and 1–1.5 % damping, the occupancy limits are exceeded from V_ref = 20 m/s (B100, hotel 20 milli-g), 24 m/s (BK, residential 15) and 26 m/s (B50, office 25) in T3, A1, G1, 0°. Auxiliary damping or aerodynamic shaping would be needed.
- **Drift**: H/500 is reached at V_ref = 24 (B50), 28 (B100) and 30 (BK) m/s in the same case.
- **Air density**: cold A3 versus hot desert A6 changes the peak base moment by +23 % (e.g. B50 2 296 vs 1 861 MNm), i.e. about ±11 % around standard air.
- **Ground state**: G1 → G3 changes the response by only 1–4 %. Its main effect is the buoyancy on the raft at V_ref 30: B50 q_min falls from 102 to 27 kPa and BK from 158 to 115 kPa. B100 already has raft lift-off and pile tension in G1 at V_ref 30 (across-wind lock-in).

## 6. Limitations

1. **Euler-Bernoulli stick**:
   - The modes are flexural (β ≈ 1.8, f2/f1 ≈ 5–6). There is no shear-frame flexibility, no P-Δ and no coupling of mass eccentricity.
   - The BK Y-plan centroid offset, a few metres, is ignored, so the lateral and torsional modes are uncoupled.
2. **Fundamental modes only in the resonant response**: higher modes enter only quasi-statically. This under-estimates the accelerations of the very slender BK spire, which is not reported.
3. **Across-wind and torsion use empirical spectra**:
   - There is no aeroelastic (motion-induced) term, so lock-in is only *flagged*.
   - Responses near V_H ≈ Vcr and above V_ref ≈ 40–45 m/s should be read as indicative.
4. **CFD input**:
   - Mean coefficients come from steady RANS when available, which carries the usual uncertainty. At the time of writing, `cfd_B50_0.json` was based on 50 iterations.
   - The literature coefficients are representative, not building-specific.
   - CFD unsteady St and CL' are accepted only per direction, with at least 10 shedding periods, 0.06 ≤ St ≤ 0.25 and 0.05 ≤ CL' ≤ 2.5, so unconverged 2D URANS values are rejected. The reason is recorded in `meta.aero_detail[].unsteady`.
5. **SSI**: frequency-independent static springs. The piled-raft interaction (α_rp = 0.8) and the group-efficiency exponents are standard approximations.
   - Static settlement moduli are higher than the strain-reduced values used here.
   - Radiation and hysteretic soil damping are neglected, which is conservative.
6. **Foundation checks**: these are bounding hand-method checks, not a piled-raft FE analysis. There is no live load and no basement mass.
7. **Wind profile**: the log law to 1000 m has no Ekman turn and no non-synoptic (thunderstorm) profile. The EN length scale is extrapolated above 200 m.
8. **Comfort**: evaluated at whatever V_ref the user selects. The limits are meaningful only for 1–10-yr return winds.

## 7. References

- AIJ (2004) *Recommendations for Loads on Buildings* (AIJ-RLB 2004), Architectural Institute of Japan, Ch. 6 and Appendix A6.
- CEN (2005) EN 1991-1-4: *Eurocode 1, Actions on structures - Wind actions*, incl. Annex B and Annex F.
- Clancy P., Randolph M.F. (1993) An approximate analysis procedure for piled raft foundations. *IJNAMG* 17, 849–869.
- Davenport A.G. (1964) Note on the distribution of the largest value of a random function. *Proc. ICE* 28, 187–196.
- Davenport A.G. (1967) Gust loading factors. *J. Struct. Div. ASCE* 93, 11–34.
- Der Kiureghian A. (1981) A response spectrum method for random vibration analysis of MDF systems. *EESD* 9, 419–435.
- ESDU 71016 (1978) *Fluctuating loads and dynamic response of bodies and structures in wind*.
- Fleming W.G.K., Weltman A.J., Randolph M.F., Elson W.K. (1992) *Piling Engineering*, 2nd ed., Blackie.
- Gazetas G. (1991) Formulas and charts for impedances of surface and embedded foundations. *J. Geotech. Eng.* 117(9), 1363–1381.
- Hardin B.O., Drnevich V.P. (1972) Shear modulus and damping in soils. *J. SMFD ASCE* 98(7).
- Holmes J.D. (2015) *Wind Loading of Structures*, 3rd ed., CRC Press.
- Irwin P., Kilpatrick J., Frisque A. (2008) Friend and foe: wind at height. *CTBUH 8th World Congress*, Dubai.
- Irwin P.A. (2009) Wind engineering challenges of the new generation of super-tall buildings. *JWEIA* 97, 328–334.
- ISO 10137:2007 *Bases for design of structures - Serviceability of buildings and walkways against vibrations*, Annex D.
- Kareem A. (1982) Across-wind response of buildings. *J. Struct. Div. ASCE* 108, 869–887.
- Liang S., Liu S., Li Q.S., Zhang L., Gu M. (2002) Mathematical model of across-wind dynamic loads on rectangular tall buildings. *JWEIA* 90, 1757–1770.
- Lin N., Letchford C., Tamura Y., Liang B., Nakamura O. (2005) Characteristics of wind forces acting on tall buildings. *JWEIA* 93, 217–242.
- Melbourne W.H. (1980) Comparison of measurements on the CAARC standard tall building model in simulated model wind flows. *JWEIA* 6, 73–88.
- NBCC (2015) *User's Guide - NBC 2015 Structural Commentaries (Part 4)*, Commentary I.
- NIST GCR 12-917-21 (2012) *Soil-Structure Interaction for Building Structures*, NEHRP Consultants JV.
- Obasaju E.D. (1992) Measurement of forces and base overturning moments on the CAARC tall building model in a simulated atmospheric boundary layer. *JWEIA* 40, 103–126.
- OpenSees / OpenSeesPy 3.7.1: McKenna F. et al., https://github.com/OpenSees/OpenSees ; Zhu M. et al. (2018) OpenSeesPy, *SoftwareX* 7, 6–11.
- Poulos H.G. (2016) Tall building foundations: design methods and applications. *Innovative Infrastructure Solutions* 1:10.
- Poulos H.G., Davids A.J. (2005) Foundation design for the Emirates twin towers, Dubai. *Can. Geotech. J.* 42, 716–730.
- Randolph M.F., Wroth C.P. (1978) Analysis of deformation of vertically loaded piles. *J. Geotech. Eng. Div. ASCE* 104(12).
- Randolph M.F. (1981) The response of flexible piles to lateral loading. *Géotechnique* 31(2), 247–259.
- Randolph M.F. (1994) Design methods for pile groups and piled rafts. *Proc. 13th ICSMFE*, New Delhi, 5, 61–82.
- Seed H.B., Idriss I.M. (1970) Soil moduli and damping factors for dynamic response analyses. Report EERC 70-10.
- Shinozuka M., Deodatis G. (1991) Simulation of stochastic processes by spectral representation. *Appl. Mech. Rev.* 44(4), 191–204.
- Stewart J.P., Kim S., Bielak J., Dobry R., Power M.S. (2003) Revisions to soil-structure interaction procedures in NEHRP design provisions. *Earthquake Spectra* 19(3), 677–696.
- Tamura Y., Miyagi T. (1999) The effect of turbulence on aerodynamic forces on a square cylinder with various corner shapes. *JWEIA* 83, 135–145.
- TPU Aerodynamic Database (Tokyo Polytechnic University), http://wind.arch.t-kougei.ac.jp/system/eng/contents/code/tpu
- Vickery B.J. (1966) Fluctuating lift and drag on a long cylinder of square cross-section in a smooth and in a turbulent stream. *JFM* 25, 481–494.
- Vickery B.J. (1970) On the reliability of gust loading factors. *Proc. Tech. Meeting Wind Loads on Buildings and Structures*, NBS Building Science Series 30.
- Vickery B.J., Clark A.W. (1972) Lift or across-wind response of tapered stacks. *J. Struct. Div. ASCE* 98, 1–20.
- Vucetic M., Dobry R. (1991) Effect of soil plasticity on cyclic response. *J. Geotech. Eng.* 117(1), 89–107.
- Wolf J.P. (1994) *Foundation Vibration Analysis Using Simple Physical Models*, Prentice Hall.
