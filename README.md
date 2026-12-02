# Wind Effects on Tall Buildings

Interactive dashboard showing how wind, weather, ground and terrain conditions affect three towers:

| Building | Height | Model |
|---|---|---|
| 50-storey office tower | 183 m | CAARC standard tall building (45.7 × 30.5 m) |
| 100-storey supertall | 400 m | 50 × 50 m square plan |
| Burj Khalifa (idealised) | 828 m | Y-plan with spiral setbacks and spire |

**Live dashboard:** open `dashboard/index.html`, or the GitHub Pages link of this repository.

## What you can change
- **Wind speed** 10–70 m/s (10-minute mean at 10 m, EN 1991-1-4)
- **Weather / air:** standard, hot-humid, cold, monsoon (moist air + rain), cyclone, desert. Air density from the CIPM-2007 moist-air equation
- **Ground:** normal, saturated (high water table), flooded (buoyancy + soil softening) via soil–structure interaction
- **Terrain:** sea, open, suburban, city
- **Wind direction** and **structural damping**

## Methods (all open-source software)
- **CFD:** OpenFOAM 12, steady RANS k-ω SST on ~0.7–0.8 M-cell snappyHexMesh grids (8 MPI ranks), plus 2-D URANS for vortex shedding. The 50-storey case is validated against published CAARC wind-tunnel pressures.
- **FEM:** OpenSeesPy stick models calibrated to target frequencies, soil–structure interaction with Gazetas raft and pile-group springs.
- **Wind response:** frequency-domain spectral method: along-wind (background + resonant, Davenport peak factor), across-wind (St, CL′ spectra), torsion; comfort checks (ISO 10137), drift H/500, raft pressure and pile uplift.
- **Dashboard:** plain HTML/CSS/JS with plotly.js, works offline from the file system.

## Main CFD result (drag coefficient)
| Building | 0° | 2nd direction |
|---|---|---|
| 50-storey | 1.16 | 1.05 (90°) |
| 100-storey | 1.20 | ≈1.0 resultant (45°) |
| Burj Khalifa | 0.50 | ≈0.56 resultant (60°) |

The Y-plan with stepped wings reduces drag by about 60% compared with the square tower.

## Repository layout
`DESIGN_BASIS.md` (project basis and conventions) · `scripts/` building definitions · `common/` air properties · `cfd/` OpenFOAM case generation and post-processing (raw cases not included, regenerate with `02_make_case.py`) · `fem/` structural and SSI models · `research/` conditions and criteria · `data/` results · `dashboard/` the web app · `docs/references.md` sources.

## Limitations
Educational / research study, not a design document. The Burj Khalifa geometry, mass and soil profile are idealised from published data. RANS gives mean loads; fluctuating and across-wind loads use literature spectra.
