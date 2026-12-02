# CFD: wind loads on B50 (CAARC), B100 and BK (idealised Burj Khalifa)

Owner: CFD engineer. Folders written: `cfd/`, `data/cfd_*`, `dashboard/data/cp_*`, `dashboard/img/cfd_*`.
All runs are under `/mnt/d/wind_tall_buildings/cfd` (WSL), OpenFOAM 12, 8 MPI ranks.

## 1. Scripts

| Script | Purpose |
|---|---|
| `geom.py` | Shared geometry: building loading, rotations, projected widths, **exact watertight tier-stack solid** (union of tier prisms: walls + step faces "lower polygon minus upper polygon", T-junctions removed, ear-clipping with hole bridging). |
| `01_stl.py` | Writes `geometry/<BID>_bld.stl` (building axes) and `geometry/<BID>_<dir>.stl` (CFD frame) and `geometry/geometry_summary.json` (rotation record + watertight check: 0 non-manifold edges, volumes match Σ area·height). |
| `02_make_case.py <BID> <dir> [--iters --avg --np --name]` | Generates a complete case in `cases/<BID>_<dir>/` (blockMesh, surfaceFeatures, snappyHexMesh, BCs, numerics, function objects, `Allrun`, `case_info.json`). |
| `03_post.py <case>` | `data/cfd_<BID>_<dir>.json`, `dashboard/data/cp_<BID>_<dir>.js`, `dashboard/img/cfd_<BID>_<dir>_{cp3d,hslice,vslice}.png`. |
| `04_validate_caarc.py` | CAARC Cp at 2/3 H, 0° and 90°, against `research/caarc_cp_2_3H.csv` → `dashboard/img/cfd_B50_validation.png` + `validation` block in `data/cfd_B50_0.json` / `cfd_B50_90.json`. |
| `05_urans2d.py make|post` | 2-D URANS (St, CL′, CD) for each plan section at 2/3 H → `data/cfd_unsteady_<BID>.json`. |
| `run_queue.sh` | Production queue (6 steady RANS cases, mesh + solve + post, sequential, 8 ranks). |
| `run_2d.sh` | The six 2-D URANS cases + post. |
| `run_py.sh` | Helper: run a python script of this folder inside WSL with the OpenFOAM environment. |

## 2. Conventions

* Wind always blows towards **+x** in the CFD case; the building is rotated by **−θ** (θ = wind direction,
  DESIGN_BASIS §3). Results are transformed back: `p_bld = R(+θ) p_cfd`, `F_bld = R(+θ) F_cfd`.
* All coefficients use the kinematic pressure of the incompressible solver (ρ = 1) and the **mean dynamic
  pressure at roof height** `q_H = ½ U_H²` of the inlet log law (same reference as the wind-tunnel data).
* `Cfx, Cfy = F/(q_H A_ref)`; `Cmz = Mz/(q_H A_ref b_ref)`; `CMx_base, CMy_base = M/(q_H A_ref H)`;
  moments about the base centre (0,0,0). `A_ref` = frontal area normal to the wind (Σ tiers),
  `b_ref = A_ref/H`. Wind-axis coefficients (CD, CL) are also stored (`wind_axes`).
* Sectional (20 equal height bands of H/20, from the `forces` function object `binData`):
  `Cfx_z = f_x/(q(z) b(z))`, `Cmz_z = m_z/(q(z) b(z)²)` per unit height, `q(z)` from the inlet profile,
  `b(z)` = projected width of the tier(s) in the band normal to the wind.
* `Cp = (p − p_ref)/q_H`, `p_ref` = time-averaged static pressure at (−3H, 0, H) (probe).
  Mean values come from the `fieldAverage` window (`pMean`, last 40 % of the iterations).

## 3. Steady RANS set-up (`02_make_case.py`)

| Item | Setting |
|---|---|
| Solver | `foamRun -solver incompressibleFluid`, steady SIMPLEC (`consistent yes`), k-ω SST |
| Scale / Re | full scale; ν = 1.466e-5 m²/s (air A1, `common/air.py`); Re_H = U_H b_ref/ν ≈ 0.9–2.7·10⁸ |
| Approach flow | EN 1991-1-4 terrain T3, z0 = 0.3 m, kr = 0.19(z0/0.05)^0.07 = 0.2154, V_ref = 30 m/s → u* = κ kr V_ref = 2.65 m/s; U_H = kr ln(H/z0) V_ref = 41.4 (B50), 46.5 (B100), 51.2 m/s (BK) |
| Inlet | `atmBoundaryLayerInletVelocity`, `atmBoundaryLayerInletK` (Richards & Hoxey 1993: k = u*²/√Cμ); ω = u*/(√Cμ κ (z+z0)) imposed with `fixedProfile` (OpenFOAM 12 has no `atmBoundaryLayerInletOmega`) |
| Ground | `noSlip`, `nutkAtmRoughWallFunction` (z0 = 0.3 m), `kqRWallFunction`, `omegaWallFunction` |
| Building | `noSlip`, `nutkWallFunction`, `kqRWallFunction`, `omegaWallFunction` (smooth, sharp edges) |
| Top | fixed U, k, ω = inlet profile values at the top (drives the shear layer, Blocken et al. 2007) |
| Sides / outlet | `symmetry` / p = 0, `inletOutlet` |
| Domain | COST 732: 5H upstream, 15H downstream, 5H each side, 6H high for **all** buildings (blockage 0.14–0.28 %, so no reduction was needed for BK) |
| Mesh | blockMesh base cell H/4 (z graded: H/8 at ground → 3/4H at top), snappyHexMesh: ground layer (lvl 1, z < 0.35H), box2 (lvl 2), box3 (lvl 3), wake box (lvl Ls−2), distance shells 1.2w / 0.45w / 0.12w (Ls−2 / Ls−1 / Ls), surface + feature edges lvl Ls; no prism layers (wall functions). Surface cell: B50 1.43 m (Ls 5), B100 1.56 m (Ls 6), BK 3.23 m (Ls 6) |
| Schemes | `linearUpwindV` (U), `limitedLinear 1` (k, ω), `cellLimited` gradients, limited-corrected 0.5 |
| Relaxation | p 0.5, U 0.6, k/ω 0.5, 1 non-orthogonal corrector |
| Function objects | `forces` (+ 20 z-bins), `forceCoeffs`, `residuals`, `probes` (upstream profile + p_ref), `fieldAverage` (U, p), `wallShearStress`, `yPlus`, `surfaces` (building patch with p/pMean/wallShearStress, cut planes z = 2/3H and y = 0; ASCII VTK) |
| Iterations | production 2500, averaging window 1500–2500 (`run_queue.sh`, `ITERS`/`AVG` env vars) |

## 4. Short test (B50, 0°, `cases/test_B50_0`)

TEST_RESULTS

## 5. Production queue

QUEUE_SECTION

## 6. 2-D URANS (Strouhal number and fluctuating lift)

URANS_SECTION

## 7. CAARC validation

VALIDATION_SECTION

## 8. Limitations

* Steady RANS gives **mean** loads only. Peak and fluctuating responses are handled by the spectral method
  (wind-response team) using St and CL′ from section 6. Steady RANS k-ω SST is known to mis-predict the
  separated side-face suction and the wake of sharp-edged towers (typical error of the side-face Cp
  0.1–0.3; windward face usually within the wind-tunnel scatter). Standard k-ω SST also over-produces k at
  the stagnation region.
* The Richards–Hoxey inflow gives Iu ≈ 1.5κ/ln(z/z0) ≈ 9–10 % at roof height, lower than the EN 1991-1-4
  value 1/ln(z/z0) (≈ 16 % at 183 m); horizontal homogeneity is checked with the upstream probes
  (`incident_profile` in the JSON).
* The log law is used up to the domain top (6H = 5 km for BK): documented simplification
  (DESIGN_BASIS §4).
* Idealised Burj Khalifa geometry (17 prismatic tiers incl. 5 hexagonal spire tiers); the 3.2 m surface
  cells resolve wings (30 m) and the lower spire, but the top spire tiers (< 4 m across) only coarsely.
  Wind-tunnel studies of the real tower report strongly height-dependent shedding; the idealised model
  cannot reproduce the façade details.
* Full-scale Reynolds number with wall functions: sharp-edged bodies are Re-independent; the rounded wing
  tips of BK are not, so BK results carry more uncertainty.
* 2-D URANS: no spanwise decorrelation and smooth inflow → CL′ is too high for a 3-D tower (calibration in
  section 6). St is reasonably predicted.

## 9. References

* COST Action 732 (2007) Best practice guideline for the CFD simulation of flows in the urban environment.
* Tominaga Y. et al. (2008) AIJ guidelines for practical applications of CFD to pedestrian wind environment
  around buildings. JWEIA 96:1749–1761.
* Richards P.J., Hoxey R.P. (1993) Appropriate boundary conditions for computational wind engineering
  models using the k-ε turbulence model. JWEIA 46–47:145–153.
* Blocken B., Stathopoulos T., Carmeliet J. (2007) CFD simulation of the atmospheric boundary layer: wall
  function problems. Atmos. Environ. 41:238–252.
* Menter F.R. (1994) Two-equation eddy-viscosity turbulence models for engineering applications. AIAA J.
  32:1598–1605.
* Melbourne W.H. (1980) Comparison of measurements on the CAARC standard tall building model in
  simulated model wind flows. JWEIA 6:73–88.
* Obasaju E.D. (1992) Measurement of forces and base overturning moments on the CAARC tall building model
  in a simulated atmospheric boundary layer. JWEIA 40:103–126.
* Zhu Y. et al. (2025) Comparison of aerodynamic effects on the CAARC tall building model tested in two
  wind tunnel laboratories. Applied Sciences 15(2):811, doi:10.3390/app15020811 (Fig. 3 digitised by
  the research team: `research/caarc_cp_2_3H.csv`).
* Meng F.-Q. et al. (2018) Sensitivity analysis of wind pressure coefficients on CAARC standard tall
  buildings in CFD simulations. J. Building Eng. 16:146–158.
* Vickery B.J. (1966) Fluctuating lift and drag on a long cylinder of square cross-section in a smooth
  and in a turbulent stream. JFM 25:481–494.
* Lee B.E. (1975) The effect of turbulence on the surface pressure field of a square prism. JFM 69:263–282.
* Okajima A. (1982) Strouhal numbers of rectangular cylinders. JFM 123:379–398.
* Norberg C. (1993) Flow around rectangular cylinders: pressure forces and wake frequencies. JWEIA
  49:187–196.
* Knisely C.W. (1990) Strouhal numbers of rectangular cylinders at incidence: a review and new data.
  J. Fluids Struct. 4:371–393.
* Irwin P., Baker W., Korista S. et al. (2006) Wind engineering of the Burj Dubai tower. Structures Congress.
* EN 1991-1-4:2005 Eurocode 1, Actions on structures – Wind actions.
* OpenFOAM-12 tutorials used as templates: `incompressibleFluid/turbineSiting` (ABL BCs),
  `windAroundBuildings` and `motorBike` (snappyHexMesh, function objects), `fluid/aerofoilNACA0012`
  (extrudeMesh). No external repository code was copied; `cfd/external/` is unused.
