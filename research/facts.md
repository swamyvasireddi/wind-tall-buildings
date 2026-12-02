# Verified facts (research team)

Machine-readable version: `research/facts.json`. Reference numbers [n] point to `docs/references.md`.

**Confidence levels:**
- **H** (high): read in a primary or authoritative source.
- **M** (medium): taken from secondary sources, or digitised.
- **L** (low): not verified.

## Burj Khalifa (BK)
| Item | Value | Conf. | Ref |
|---|---|---|---|
| Height (architectural) | 828 m | H | [19] |
| Floors | 163 above ground (154 usable + 9 maintenance) | H | [19, 40] |
| Highest occupied floor | 585.4 m (the fact sheet's "535 m" is a typo: its own 1,918 ft = 585 m) | H | [19] |
| Structural system | Buttressed core: hexagonal RC hub plus 3 wings with corridor walls and perimeter columns; 5 outrigger sets at mechanical floors; braced steel spire | H | [13, 15, 16] |
| Periods (fixed-base design model) | T1 = 11.3 s (lateral), T2 = 10.2 s (perpendicular lateral), **torsion = mode 5**, 4.3 s | H | [15, 16] |
| Damping used for wind | **1.5 %** in the fundamental modes; lower values checked for higher (spire) modes | H | [14] |
| Design wind (RWDI) | 50-yr 3-s gust 37.7 m/s; 50-yr mean-hourly 23.5 m/s (10 m, open terrain); 50-yr mean at 600 m = 41.7 m/s (standard boundary layer, retained); MM5 V600/V10 = 1.6-1.7 vs about 1.8 standard | H | [14] |
| Wind tunnel | 1:500 HFFB, aeroelastic and pressure models (1142 taps); 1:50 high-Re top section in the NRC 9 m x 9 m tunnel (55 m/s): 1:500 already asymptotic | H | [14] |
| Accelerations | First estimate 37 milli-g (5-yr, 2003); force balance about 19; aeroelastic **about 12 milli-g**; no TMD needed for the residential floors | H | [14] |
| Critical directions | 6 directions: "nose" (into a wing, less across-wind excitation) and "tail" (between wings) | H | [14] |
| Setbacks | Spiral, clockwise, wing A first; 26 or 27 (sources differ) | M | [14, 40] |
| Concrete | Walls C80 (E = 43.8 GPa) to C60 above about L127; raft C50 SCC; piles C60 SCC | H | [15, 16, 18] |
| Raft | 3.7 m thick; founded at -7.55 m DMD, which is about 10 m below ground | H | [16, 18] |
| Piles | 1.5 m dia.; **194** (SOM paper) or 192 (popular sources); length 47.45 m (Poulos) or "about 43 m" (SOM); capacity 3000 t, test pile > 6000 t | M | [15, 16, 40] |
| Groundwater | About 0.0 m DMD, about **2.5 m below ground**; aggressive (Cl about 4.5 %, SO4 about 0.6 %) | H | [15, 16] |
| Geology | See below | H | [16] |
| Vs profile | Measured (cross-hole and down-hole) but not published in the sources accessed | L | [16] |
| Wing and plan dimensions | No authoritative numeric source found; the buildings.json Y-plan is an idealisation | L | - |

Geology profile (Poulos Table 9, levels in m DMD):

| Top level | Layer | Eu (MPa) |
|---|---|---|
| +2.5 | Silty sand | - |
| -1.2 | Calcarenite | 500 |
| -7.3 | Sand/silt with sandstone bands | 50 |
| -13.5 | Calcareous sandstone | 250 / 140 |
| -24 | Gypsiferous sandstone | 140 |
| -28.5 | Calcisiltite | 310 / 405 |
| -68.5 | Conglomerate | 560 |
| -91 | Claystone/siltstone with gypsum | 405 |

UCS is mostly 1-2.5 MPa.

## CAARC (B50)
| Item | Value | Conf. | Ref |
|---|---|---|---|
| Size | 30.48 x 45.72 x 182.88 m (100 x 150 x 600 ft); usual model 1:300 | H | [20, 24] |
| 0 deg | Wind normal to the **45.72 m wide face** (agrees with buildings.json) | H | [24] |
| Bulk density / damping | 160 kg/m3 / 1 % | H | [23, 25] |
| f1 | 0.2 Hz both sway axes (standard CAARC aeroelastic value; primary text paywalled) | M | [20, 23] |
| Mean Cp at 2/3 H | `research/caarc_cp_2_3H.csv`: the Melbourne (1980) multi-tunnel envelope plus the 2025 HIT and CQU tests, at 0 and 90 deg, in project axes | M (digitised, +/-0.03) | [24] |
| Obasaju (1992) | Base forces and moments (not Cp); ABL with z0 = 0.23 m full scale, Iu(H) = 12.8 % | H | [21] |

Typical Cp at 2/3 H, 0 deg (Melbourne envelope):
- Windward face: centre 0.79-0.86, edges about 0.5.
- Side faces: -0.39 to -0.91 (HIT about -0.7 to -0.8).
- Leeward face: -0.34 to -0.67 (HIT about -0.5).

The 2025 tests used alpha of about 0.22 and Cp referenced to q at roof height. CFD results must use the same reference pressure.

## Generic supertall (B100)
- **Frequency.** EN 1991-1-4 Annex F (F.2) gives n1 = 46/h for multi-storey buildings over 50 m [1]; the scatter is about +/-50 %. That gives 0.115 Hz for B100, which supports the 0.12 Hz assumption. The same formula gives 0.25 Hz for CAARC and 0.056 Hz for BK, so it is not valid for BK.
- **Damping.** EN 1991-1-4 Table F.2 gives a log decrement of 0.10 for RC buildings (zeta = 1.6 %), 0.08 for mixed structures (1.3 %) and 0.05 for steel (0.8 %) [1]. Japanese full-scale data show first-mode damping falling with building height and depending on amplitude and frequency [35, 36].
- **Recommendation.** 1.5 % is consistent with RWDI's Burj assumption and the EN RC value. Use 1.0 % as the serviceability (comfort) sensitivity case.

## Wind context (V_ref = 10-min mean, 10 m, open terrain, 50-yr)

| Site | Code value | V_ref (m/s) | 10-yr | 1-yr |
|---|---|---|---|---|
| Dubai (Burj) | mean-hourly 23.5 x 1.06 [14] | 24.9 | 22.6 | 18.7 |
| Mumbai, Hyderabad | IS 875 Vb 44 (3-s) / 1.43 [2] | 30.8 | 27.9 | 23.1 |
| Chennai, Visakhapatnam | Vb 50 / 1.43 | 35.0 | 31.7 | 26.2 |
| Same, k4 = 1.15 | 57.5 / 1.43 | 40.2 | 36.4 | 30.1 |
| SSHWS Cat. 4 | 1-min 58-70 m/s gives 10-min at sea of about 60 m/s [29, 30] | **47.4** open-terrain equivalent (60 m/s over sea, T0) | 42.9 | 35.5 |

Notes on the conversions:
- **3-s gust to 10-min mean:** 1.43 (Durst, ASCE 7 commentary). The range across sources is 1.40-1.53: EN sqrt(1 + 7 Iv) gives 1.53, and WMO TC tables give 1.52 off-land and 1.38 off-sea.
- **IS 875 check:** IS 875 cl. 6.4 gives hourly = 0.671 Vb (cat. 2, z0 = 0.02 m), so 10-min = 0.711 Vb, close to 1/1.43 = 0.70.
- **Return periods:** the 1-yr and 10-yr speeds use the EN cprob factors (K = 0.2, n = 0.5): 0.750 and 0.906.

## Comfort criteria (`research/criteria.json`)
- **NBCC (10-yr):** 10-30 milli-g; practice values are 15 residential, 20 hotel and 25 office [8, 32].
- **JGJ 3 / Hong Kong (10-yr):** 15.3 milli-g residential, 25.5 milli-g office [32].
- **ISO 10137 (1-yr, peak, frequency-dependent):** offices = 1.5 x residences; the residences curve is close to AIJ H-90 [33]. Approximate values from sqrt(2) x ISO 6897 curve 1 (M):

  | Frequency | Residential (milli-g) | Office (milli-g) |
  |---|---|---|
  | 0.0885 Hz (BK) | 10.1 | 15.2 |
  | 0.12 Hz (B100) | 8.9 | 13.4 |
  | 0.2 Hz (B50) | 7.2 | 10.9 |

## Air conditions (computed by `research/01_conditions.py`)
| ID | rho (kg/m3) | q / q_A1 | nu (m2/s) |
|---|---|---|---|
| A1 standard | 1.2208 | 1.000 | 1.47e-5 |
| A2 hot-humid | 1.0935 | 0.896 | 1.74e-5 |
| A3 cold-dry | 1.3575 | 1.112 | 1.23e-5 |
| A4 monsoon (+ rain LWC 2.25 g/m3) | 1.1454 (eff. 1.1477) | 0.940 | 1.61e-5 |
| A5 cyclone core | 1.0952 | 0.897 | 1.69e-5 |
| A6 shamal | 1.0892 | 0.892 | 1.77e-5 |

The rain LWC formula 7.2e-5 R^0.88 was checked against an analytic Marshall-Palmer integration (8.9e-5 R^0.84), which gives 2.37 g/m3 at 50 mm/h (+5 %).
