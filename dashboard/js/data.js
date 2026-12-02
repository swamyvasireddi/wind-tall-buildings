/* =====================================================================
   Data access layer for the wind-on-tall-buildings dashboard.
   - Reads window.RESPONSE (dashboard/data/response_grid.js) in the compact
     DESIGN_BASIS §6 format documented in dashboard/DATA_FORMAT.md.
   - If it is missing/invalid, builds a MOCK grid with the SAME layout from
     simple textbook formulas (EN 1991-1-4 Annex B style) so the page is
     testable. Mock values are clearly labelled and must not be quoted.
   ===================================================================== */
(function () {
  'use strict';

  /* ---------- reference definitions (DESIGN_BASIS §4) ---------- */
  const AIR_DEF = [
    { id: 'A1', label: 'Standard air', short: 'Standard', T_C: 15, RH: 60, p_hPa: 1013.25, rain_mmh: 0, icon: 'std' },
    { id: 'A2', label: 'Hot & humid (coastal summer)', short: 'Hot-humid', T_C: 40, RH: 80, p_hPa: 1005, rain_mmh: 0, icon: 'humid' },
    { id: 'A3', label: 'Cold & dry (winter)', short: 'Cold', T_C: -10, RH: 30, p_hPa: 1025, rain_mmh: 0, icon: 'cold' },
    { id: 'A4', label: 'Monsoon rain storm', short: 'Monsoon', T_C: 27, RH: 100, p_hPa: 1000, rain_mmh: 50, icon: 'rain' },
    { id: 'A5', label: 'Tropical cyclone core', short: 'Cyclone', T_C: 28, RH: 95, p_hPa: 960, rain_mmh: 0, icon: 'cyclone' },
    { id: 'A6', label: 'Hot desert (shamal)', short: 'Desert', T_C: 45, RH: 15, p_hPa: 1000, rain_mmh: 0, icon: 'desert' }
  ];
  const GROUND_DEF = [
    { id: 'G1', label: 'Normal', note: 'Water table as in site definition' },
    { id: 'G2', label: 'Saturated', note: 'Water table at ground surface (after heavy rain)' },
    { id: 'G3', label: 'Flooded', note: 'Water table at surface + 1.5 m standing water; buoyancy; top 5 m soil G x 0.6' }
  ];
  const TERRAIN_DEF = [
    { id: 'T0', label: 'Sea / flooded plain', z0: 0.003, zmin: 1 },
    { id: 'T2', label: 'Open country', z0: 0.05, zmin: 2 },
    { id: 'T3', label: 'Suburban', z0: 0.3, zmin: 5 },
    { id: 'T4', label: 'City centre', z0: 1.0, zmin: 10 }
  ];
  const Z_GRAD = 1000; // log law capped at gradient height (documented simplification)

  /* ---------- CIPM-2007 moist air density (port of common/air.py) ---------- */
  function psv(T) { return Math.exp(1.2378847e-5 * T * T - 1.9121316e-2 * T + 33.93711047 - 6.3431645e3 / T); }
  function rhoMoist(T_C, RH, p_hPa) {
    const T = T_C + 273.15, p = p_hPa * 100, t = T_C;
    const f = 1.00062 + 3.14e-8 * p + 5.6e-7 * t * t;
    const xv = RH / 100 * f * psv(T) / p;
    const Ma = 28.96546e-3, Mv = 18.01528e-3, R = 8.314472;
    const Z = 1 - p / T * (1.58123e-6 - 2.9331e-8 * t + 1.1043e-10 * t * t + (5.707e-6 - 2.051e-8 * t) * xv + (1.9898e-4 - 2.376e-6 * t) * xv * xv)
      + (p / T) * (p / T) * (1.83e-11 - 0.765e-8 * xv * xv);
    return p * Ma / (Z * R * T) * (1 - xv * (1 - Mv / Ma));
  }

  /* ---------- wind profile (EN 1991-1-4) ---------- */
  function terrainById(id) {
    const C = window.CONDITIONS;
    const fromC = C && Array.isArray(C.terrain) ? C.terrain.find(t => t.id === id) : null;
    const base = TERRAIN_DEF.find(t => t.id === id) || TERRAIN_DEF[1];
    return Object.assign({}, base, fromC && isFinite(fromC.z0) ? { z0: +fromC.z0, zmin: +(fromC.zmin || base.zmin) } : {});
  }
  function kr(z0) { return 0.19 * Math.pow(z0 / 0.05, 0.07); }
  function Vm(z, Vref, ter) {
    const zz = Math.min(Math.max(z, ter.zmin), Z_GRAD);
    return kr(ter.z0) * Math.log(zz / ter.z0) * Vref;
  }
  function Iu(z, ter) { const zz = Math.min(Math.max(z, ter.zmin), Z_GRAD); return 1 / Math.log(zz / ter.z0); }

  function airList() {
    const C = window.CONDITIONS;
    return AIR_DEF.map(a => {
      const c = C && Array.isArray(C.air) ? C.air.find(x => x.id === a.id) : null;
      const o = Object.assign({}, a, c || {});
      o.T_C = +o.T_C; o.RH = +(o.RH != null ? o.RH : a.RH); o.p_hPa = +o.p_hPa;
      if (!isFinite(o.rho)) o.rho = rhoMoist(o.T_C, o.RH, o.p_hPa);
      o.rho_source = c && isFinite(c.rho) ? 'conditions.js' : 'CIPM-2007 (computed in browser)';
      o.icon = a.icon; o.short = a.short;
      return o;
    });
  }
  function rainLWC(R) { return R > 0 ? 7.2e-5 * Math.pow(R, 0.88) : 0; }

  /* ---------- geometry helpers ---------- */
  function polyArea(P) { let s = 0; for (let i = 0; i < P.length; i++) { const a = P[i], b = P[(i + 1) % P.length]; s += a[0] * b[1] - b[0] * a[1]; } return Math.abs(s) / 2; }
  function projWidth(P, thetaDeg) { // width perpendicular to wind
    const t = thetaDeg * Math.PI / 180, nx = -Math.sin(t), ny = Math.cos(t);
    let lo = 1e9, hi = -1e9; P.forEach(p => { const s = p[0] * nx + p[1] * ny; lo = Math.min(lo, s); hi = Math.max(hi, s); });
    return hi - lo;
  }
  function tierAt(b, z) { return b.tiers.find(t => z >= t.z0 && z <= t.z1) || b.tiers[b.tiers.length - 1]; }
  function buildingMass(b) {
    if (b._mass) return b._mass;
    let M = 0;
    if (b.bulk_density_kgm3) b.tiers.forEach(t => { M += b.bulk_density_kgm3 * polyArea(t.polygon) * (t.z1 - t.z0); });
    else {
      const mpfa = (b.mass_per_floor_area_t_m2 || 1.2) * 1000, st = b.storey_m || 4;
      b.tiers.forEach(t => { if (t.z0 < 585 || b.tiers.length < 3) M += mpfa * polyArea(t.polygon) * (t.z1 - t.z0) / st; });
      M += (b.spire_mass_t || 0) * 1000;
    }
    b._mass = M; return M;
  }

  /* ---------- index formula (agreed with structural engineer) ---------- */
  // idx = ((((a*nG + g)*nT + t)*nD + d)*nV + v)   (V fastest)
  function makeIndexer(R, bid) {
    const ax = R.axes, nG = ax.ground.length, nT = ax.terrain.length, nV = ax.V.length;
    const nD = (ax.direction[String(bid).split("@")[0]] || [0, 0]).length;
    return (a, g, t, d, v) => ((((a * nG + g) * nT + t) * nD + d) * nV + v);
  }

  /* ---------- MOCK grid generator (same layout as real file) ---------- */
  function buildMock() {
    const BL = (window.BUILDINGS && window.BUILDINGS.buildings) || [];
    const air = airList();
    const axes = {
      building: BL.map(b => b.id), air: AIR_DEF.map(a => a.id), ground: ['G1', 'G2', 'G3'], terrain: ['T0', 'T2', 'T3', 'T4'],
      direction: {}, V: []
    };
    for (let v = 10; v <= 70; v += 2) axes.V.push(v);
    BL.forEach(b => { axes.direction[b.id] = (b.cfd_directions_deg || [0, 90]).slice(0, 2); });
    const keys = ['rho', 'q_H', 'V_H', 'Iu_H', 'Fx_mean', 'Fx_peak', 'Mx_peak', 'My_peak', 'T_peak', 'u_top_mean', 'u_top_peak', 'v_top_peak',
      'drift_max', 'a_along_peak', 'a_across_peak', 'a_comb_peak', 'f1x', 'f1y', 'ft', 'Vcr_top', 'raft_qmax', 'raft_qmin', 'pile_Nmax', 'pile_Nmin', 'rock_rot'];
    const R = { axes, keys, data: {}, bool: {}, checks: {}, meta: { mock: true, units: {}, aero_source: {}, top_occupied_z: {}, comfort_limits: { perception_mg: 5, residential_mg: 15, office_mg: 25 }, generated: 'MOCK (in-browser)', notes: ['MOCK data generated in the browser from simplified formulas, for layout testing only.'] } };
    const SSI = [0.97, 0.95, 0.92];          // mock SSI frequency ratios (G1..G3)
    const gw = 9.81, gam_w = 9.81;
    BL.forEach(b => {
      const bid = b.id, H = b.height_m, M = buildingMass(b), dirs = axes.direction[bid];
      const zOcc = bid === 'BK' ? 585 : H; R.meta.top_occupied_z[bid] = zOcc;
      R.meta.aero_source[bid] = 'mock';
      const tf = b.target_fixed_base || {};
      const f0x = tf.f1x_Hz || (tf.T1_s ? 1 / tf.T1_s : 46 / H), f0y = tf.f1y_Hz || (tf.T2_s ? 1 / tf.T2_s : f0x), f0t = tf.ft_Hz || (tf.Tt_s ? 1 / tf.Tt_s : 2.5 * f0x);
      const zeta = b.damping_ratio || 0.015, beta = 1.5;
      const Mg = M / (2 * beta + 1);
      const Cd = bid === 'BK' ? 1.0 : 1.3, CLr = bid === 'BK' ? 0.06 : 0.15, St = bid === 'BK' ? 0.15 : 0.11;
      const ns = 60, dz = H / ns;
      const fnd = b.foundation || {}; const sA = Math.sqrt(fnd.raft_area_m2 || 3600); const raft = fnd.raft_LxBxt_m || [sA, sA, fnd.raft_thickness_m || 4]; const Ar = raft[0] * raft[1];
      const Zr = raft[1] * raft[0] * raft[0] / 6, nP = (fnd.piles && fnd.piles.n) || 100;
      const site = (window.BUILDINGS.sites || {})[b.site] || {}; const wtN = site.water_table_normal_m != null ? site.water_table_normal_m : 5;
      const D = fnd.raft_depth_m || 6;
      const data = {}; keys.forEach(k => data[k] = []); const lock = [], chD = [], chC = [], chU = [];
      const ix = makeIndexer(R, bid);
      axes.air.forEach((aid, a) => {
        const A = air[a]; const rho = A.rho + rainLWC(A.rain_mmh || 0);
        axes.ground.forEach((gid, g) => {
          const fx = f0x * SSI[g], fy = f0y * SSI[g], ft = f0t * (SSI[g] + 0.02);
          const Kx = Mg * Math.pow(2 * Math.PI * fx, 2), Ky = Mg * Math.pow(2 * Math.PI * fy, 2);
          const head = g === 0 ? Math.max(0, D - wtN) : D + (g === 2 ? 1.5 : 0);
          const U = gam_w * head * Ar; const Wn = M * gw / 1000 - U; // kN
          const Gs = (site.layers && site.layers[0] ? site.layers[0].gamma * 100 * Math.pow(site.layers[0].Vs, 2) / 9.81 / 1000 : 1e5) * [1, 0.85, 0.7][g]; // kPa
          const Kr = 8 * Gs * Math.pow(Math.sqrt(Ar / Math.PI), 3) / (3 * 0.7); // kNm/rad
          axes.terrain.forEach((tid, t) => {
            const ter = terrainById(tid); const IuH = Iu(H, ter);
            const alpha = 0.67 + 0.05 * Math.log(ter.z0), L = 300 * Math.pow(Math.max(H, 200) / 200, alpha);
            dirs.forEach((dd, d) => {
              // integrals per unit Vref^2
              let F1 = 0, M1 = 0, G1 = 0;
              const bTop = projWidth(tierAt(b, 0.67 * H).polygon, dd);
              for (let s = 0; s < ns; s++) {
                const z = (s + 0.5) * dz, bz = projWidth(tierAt(b, z).polygon, dd), vm = Vm(z, 1, ter);
                const q = 0.5 * vm * vm; F1 += q * bz * dz; M1 += q * bz * z * dz; G1 += q * bz * dz * Math.pow(z / H, beta);
              }
              const bW = projWidth(b.tiers[0].polygon, dd);
              axes.V.forEach((V, v) => {
                const VH = Vm(H, V, ter), qH = 0.5 * rho * VH * VH;
                const Fm = rho * Cd * F1 * V * V, Mm = rho * Cd * M1 * V * V, Fg = rho * Cd * G1 * V * V;
                const um = Fg / Kx;
                const B2 = 1 / (1 + 0.9 * Math.pow((bW + H) / L, 0.63));
                const fL = fx * L / VH, SL = 6.8 * fL / Math.pow(1 + 10.2 * fL, 5 / 3);
                const eh = 4.6 * H / L * fL, eb = 4.6 * bW / L * fL;
                const Rf = e => 1 / e - 1 / (2 * e * e) * (1 - Math.exp(-2 * e));
                const R2 = Math.PI * Math.PI / (2 * 2 * Math.PI * zeta) * SL * Rf(eh) * Rf(eb);
                const nu = Math.max(0.08, fx * Math.sqrt(R2 / (B2 + R2))), kp = Math.max(3, Math.sqrt(2 * Math.log(nu * 600)) + 0.6 / Math.sqrt(2 * Math.log(nu * 600)));
                const Gf = 1 + 2 * kp * IuH * Math.sqrt(B2 + R2);
                const upk = um * Gf;
                const phiOcc = Math.pow(zOcc / H, beta);
                const aAl = kp * Math.pow(2 * Math.PI * fx, 2) * um * 2 * IuH * Math.sqrt(R2) * phiOcc;
                // across-wind (Vickery-type band spectrum)
                const fs = St * VH / bTop, r = fy / fs, Bw = 0.3;
                const Sn = r / (Math.sqrt(Math.PI) * Bw) * Math.exp(-Math.pow((1 - r) / Bw, 2));
                const Fy = qH * bTop * H * CLr * 0.45;
                const vRes = Fy / Ky * Math.sqrt(Math.PI / (4 * zeta) * Sn), vBg = Fy / Ky * 0.5;
                const vpk = kp * Math.sqrt(vRes * vRes + vBg * vBg);
                const aAc = kp * Math.pow(2 * Math.PI * fy, 2) * vRes * phiOcc;
                const toMg = 1000 / 9.81;
                const Mal = Mm * Gf / 1e6, Mac = Ky * vpk * H * 0.75 / 1e6; // MNm
                const th = dd * Math.PI / 180, c = Math.abs(Math.cos(th)), sn = Math.abs(Math.sin(th));
                const My = Mal * c + Mac * sn, Mx = Mac * c + Mal * sn;
                const Mres = Math.max(Mx, My) * 1000; // kNm
                const qmean = Wn / Ar, dq = Mres / Zr;
                const Npm = 0.7 * Wn / nP, sx2 = nP * raft[0] * raft[0] / 12 * 0.8;
                const dN = Mres * (raft[0] / 2 * 0.9) / sx2;
                const Vcr = fy * bTop / St;
                const drift = 1.3 * Math.max(upk, vpk) / H;
                const ac = Math.sqrt(aAl * aAl + aAc * aAc) * toMg;
                const I = ix(a, g, t, d, v);
                const put = (k, x) => { data[k][I] = +x.toPrecision(5); };
                put('rho', rho); put('q_H', qH); put('V_H', VH); put('Iu_H', IuH);
                put('Fx_mean', Fm / 1000); put('Fx_peak', Fm * Gf / 1000); put('Mx_peak', Mx); put('My_peak', My);
                put('T_peak', 0.08 * qH * bTop * bTop * H * kp * 0.3 / 1e6);
                put('u_top_mean', um); put('u_top_peak', upk); put('v_top_peak', vpk); put('drift_max', drift);
                put('a_along_peak', aAl * toMg); put('a_across_peak', aAc * toMg); put('a_comb_peak', ac);
                put('f1x', fx); put('f1y', fy); put('ft', ft); put('Vcr_top', Vcr);
                put('raft_qmax', qmean + dq); put('raft_qmin', qmean - dq); put('pile_Nmax', Npm + dN); put('pile_Nmin', Npm - dN);
                put('rock_rot', Mres / Kr * 1000);
                lock[I] = (VH > 0.85 * Vcr && VH < 1.25 * Vcr) ? 1 : 0;
                chD[I] = drift > 1 / 500 ? 2 : drift > 0.8 / 500 ? 1 : 0;
                chC[I] = ac > 25 ? 2 : ac > 15 ? 1 : 0;
                chU[I] = (Npm - dN) < 0 ? 2 : (qmean - dq) < 0 ? 1 : 0;
              });
            });
          });
        });
      });
      R.data[bid] = data; R.bool[bid] = { lockin: lock }; R.checks[bid] = { drift: chD, comfort: chC, uplift: chU };
    });
    R.meta.units = UNITS;
    return R;
  }

  const UNITS = {
    rho: 'kg/m³', q_H: 'Pa', V_H: 'm/s', Iu_H: '–', Fx_mean: 'kN', Fx_peak: 'kN', Mx_peak: 'MNm', My_peak: 'MNm', T_peak: 'MNm',
    u_top_mean: 'm', u_top_peak: 'm', v_top_peak: 'm', drift_max: '–', a_along_peak: 'milli-g', a_across_peak: 'milli-g', a_comb_peak: 'milli-g',
    f1x: 'Hz', f1y: 'Hz', ft: 'Hz', Vcr_top: 'm/s', raft_qmax: 'kPa', raft_qmin: 'kPa', pile_Nmax: 'kN', pile_Nmin: 'kN', rock_rot: 'mrad'
  };

  /* ---------- validation of a real RESPONSE object ---------- */
  function validate(R) {
    try {
      if (!R || !R.axes || !R.data) return 'missing axes/data';
      const ax = R.axes;
      for (const k of ['air', 'ground', 'terrain', 'V']) if (!Array.isArray(ax[k]) || !ax[k].length) return 'axes.' + k + ' missing';
      if (!ax.direction) return 'axes.direction missing';
      const bids = Object.keys(R.data); if (!bids.length) return 'no buildings in data';
      for (const bid of bids) {
        const n = ax.air.length * ax.ground.length * ax.terrain.length * (ax.direction[bid.split("@")[0]] || []).length * ax.V.length;
        for (const k of Object.keys(R.data[bid])) {
          const arr = R.data[bid][k];
          if (!arr || arr.length !== n) return `data.${bid}.${k} length ${arr && arr.length} != ${n}`;
        }
      }
      return null;
    } catch (e) { return String(e); }
  }

  /* ---------- public API ---------- */
  const DL = {
    AIR_DEF, GROUND_DEF, TERRAIN_DEF, UNITS, Z_GRAD,
    mock: false, problem: null, R: null,
    rhoMoist, Vm, Iu, kr, terrainById, airList, rainLWC, projWidth, polyArea, tierAt, buildingMass,
    init() {
      const err = window.RESPONSE ? validate(window.RESPONSE) : 'window.RESPONSE not defined (dashboard/data/response_grid.js not found)';
      if (!err) { this.R = window.RESPONSE; this.mock = false; }
      else { this.problem = err; this.R = buildMock(); this.mock = true; if (window.RESPONSE) console.warn('RESPONSE invalid:', err); }
      this.R.meta = this.R.meta || {};
      return this;
    },
    hasBuilding(bid) { return !!(this.R.data && this.R.data[bid]); },
    _i(axis, val, bid) {
      const ax = this.R.axes;
      if (axis === 'direction') {
        const ds = (ax.direction && ax.direction[String(bid).split("@")[0]]) || [];
        const k = ds.indexOf(+val); return k >= 0 ? k : Math.min(Math.max(0, +val | 0), ds.length - 1);
      }
      const arr = ax[axis]; if (typeof val === 'number') return val;
      const k = arr.indexOf(val); return k;
    },
    /** get(building, air, ground, terrain, dir, V, key) -> value linearly interpolated in V.
        dir = direction in degrees (one of axes.direction[bid]); air/ground/terrain = ids ('A1','G1','T2') or indices. */
    get(bid, air, ground, terrain, dir, V, key) {
      const R = this.R, ax = R.axes;
      const a = this._i('air', air), g = this._i('ground', ground), t = this._i('terrain', terrain), d = this._i('direction', dir, bid);
      if (a < 0 || g < 0 || t < 0 || d < 0) return null;
      const ix = makeIndexer(R, bid), Vs = ax.V, nV = Vs.length;
      let v0 = 0; while (v0 < nV - 2 && V > Vs[v0 + 1]) v0++;
      const w = nV > 1 ? Math.min(1, Math.max(0, (V - Vs[v0]) / (Vs[v0 + 1] - Vs[v0]))) : 0;
      const vN = w < 0.5 ? v0 : Math.min(v0 + 1, nV - 1);
      const D = R.data[bid] && R.data[bid][key];
      if (D) {
        const y0 = D[ix(a, g, t, d, v0)], y1 = nV > 1 ? D[ix(a, g, t, d, v0 + 1)] : y0;
        if (y0 == null || y1 == null || !isFinite(y0) || !isFinite(y1)) return null;
        return y0 + w * (y1 - y0);
      }
      const B = R.bool && R.bool[bid] && R.bool[bid][key];
      if (B) return !!B[ix(a, g, t, d, vN)];
      const C = R.checks && R.checks[bid] && R.checks[bid][key];
      if (C) { const c = C[ix(a, g, t, d, vN)]; return typeof c === 'string' ? c : ['ok', 'warn', 'fail'][c] || null; }
      return null;
    },
    /** series over the V axis (raw grid points, no interpolation). */
    series(bid, air, ground, terrain, dir, key) {
      const out = []; this.R.axes.V.forEach(V => out.push(this.get(bid, air, ground, terrain, dir, V, key))); return out;
    },
    unit(key) { return (this.R.meta && this.R.meta.units && this.R.meta.units[key]) || UNITS[key] || ''; },
    topOcc(b) { const t = this.R.meta && this.R.meta.top_occupied_z; return (t && t[b.id]) || (b.id === 'BK' ? 585 : b.height_m); },
    comfortLimits() {
      const c = (this.R.meta && this.R.meta.comfort_limits) || {};
      const num = (...ks) => { for (const k of ks) if (isFinite(c[k])) return +c[k]; return null; };
      return {
        perception: num('perception_mg', 'perception') ?? 5,
        residential: num('residential_mg', 'residential', 'res_mg') ?? 15,
        office: num('office_mg', 'office', 'off_mg') ?? 25,
        source: c.source || (this.mock ? 'indicative NBCC-type 10-yr guidance (mock)' : (c.note || 'meta.comfort_limits'))
      };
    },
    /* FEM mode shapes, read defensively */
    modes(b, gid) {
      const F = window.FEM && window.FEM[b.id];
      let gnode = null, z = null;
      if (F) {
        gnode = (F.ground && F.ground[gid]) || F[gid] || null;
        z = (gnode && gnode.z_nodes) || F.z_nodes || null;
      }
      const H = b.height_m;
      if (gnode && Array.isArray(gnode.modes) && z) {
        const pick = ty => gnode.modes.find(m => m.type === ty && Array.isArray(m.phi_z) && m.phi_z.length === z.length);
        const mx = pick('x'), my = pick('y');
        if (mx || my) {
          const norm = m => { if (!m) return null; const top = m.phi_z[m.phi_z.length - 1] || Math.max(...m.phi_z.map(Math.abs)) || 1; return m.phi_z.map(p => p / top); };
          return { z, x: norm(mx) || z.map(zz => Math.pow(zz / H, 1.5)), y: norm(my) || norm(mx) || z.map(zz => Math.pow(zz / H, 1.5)), source: 'FEM (fem_modes.js)', fx: mx && mx.f, fy: my && my.f };
        }
      }
      const zz = []; for (let i = 0; i <= 40; i++) zz.push(H * i / 40);
      return { z: zz, x: zz.map(q => Math.pow(q / H, 1.5)), y: zz.map(q => Math.pow(q / H, 1.5)), source: 'assumed φ=(z/H)^1.5 (FEM modes not loaded)' };
    }
  };
  window.DL = DL;
})();
