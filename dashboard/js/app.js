/* Wind Effects on Tall Buildings — dashboard UI */
(function () {
  'use strict';
  const $ = id => document.getElementById(id);
  const DL = window.DL.init();
  const BLD = ((window.BUILDINGS && window.BUILDINGS.buildings) || []).filter(b => DL.hasBuilding(b.id) || DL.mock);
  if (!window.Plotly) { document.body.insertAdjacentHTML('afterbegin', '<p style="padding:20px;color:#c62828">plotly.min.js not found in dashboard/lib/.</p>'); }

  const S = { bid: BLD[0] ? BLD[0].id : 'B50', air: 'A1', ground: 'G1', terrain: 'T3', dir: 0, V: 30, damp: '', tab: 'disp', playing: true };
  const B = () => BLD.find(b => b.id === S.bid);
  const key = () => S.bid + S.damp;
  const g = (k, over) => { const o = Object.assign({}, S, over || {}); return DL.get(o.bid + o.damp, o.air, o.ground, o.terrain, o.dir, o.V, k); };
  const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
  const AIR = DL.airList();

  /* ---------------- formatting ---------------- */
  function fmt(x, sig = 3) {
    if (x == null || !isFinite(x)) return '–';
    const a = Math.abs(x); if (a === 0) return '0';
    if (a >= 1000) return Math.round(x).toLocaleString('en-US');
    const d = Math.max(0, sig - 1 - Math.floor(Math.log10(a)));
    return x.toFixed(Math.min(d, 4));
  }
  function force(kN) { if (kN == null) return ['–', '']; return Math.abs(kN) >= 1e4 ? [fmt(kN / 1000), 'MN'] : [fmt(kN), 'kN']; }
  function moment(MNm) { if (MNm == null) return ['–', '']; return Math.abs(MNm) >= 1e4 ? [fmt(MNm / 1000), 'GNm'] : [fmt(MNm), 'MNm']; }
  const STATUS_TXT = { ok: 'OK', warn: 'Watch', fail: 'Exceeds', na: 'n/a' };

  /* ---------------- icons ---------------- */
  const ICON = {
    std: '<circle cx="12" cy="12" r="4"/><path d="M12 2v3M12 19v3M2 12h3M19 12h3M4.9 4.9l2.1 2.1M17 17l2.1 2.1M4.9 19.1 7 17M17 7l2.1-2.1"/>',
    humid: '<path d="M12 3s-6 7-6 11a6 6 0 0 0 12 0c0-4-6-11-6-11z"/><path d="M9 14.5a3 3 0 0 0 3 3"/>',
    cold: '<path d="M12 2v20M3.3 7l17.4 10M3.3 17 20.7 7"/><path d="m9 4 3 2 3-2M9 20l3-2 3 2"/>',
    rain: '<path d="M7 14a4.5 4.5 0 1 1 1.2-8.8A5.5 5.5 0 0 1 18.5 8 3 3 0 0 1 18 14z"/><path d="M8 17l-1 3M12 17l-1 3M16 17l-1 3"/>',
    cyclone: '<path d="M20 7.5C17 4 9 3.5 6.5 8.5S9 17 12.5 15.5 15 10 12 9.5 8.5 11 9.5 13"/><path d="M4 16.5C7 20 15 20.5 17.5 15.5"/>',
    desert: '<circle cx="16" cy="7" r="3"/><path d="M2 19c3-3 6-3 9 0s6 3 11-1"/><path d="M2 15c2.5-2 5-2 7.5 0"/>'
  };

  /* ---------------- building selector ---------------- */
  function silhouette(b) {
    const H = b.height_m; let wmax = 0;
    const tiers = b.tiers.map(t => { let lo = 1e9, hi = -1e9; t.polygon.forEach(p => { lo = Math.min(lo, p[1]); hi = Math.max(hi, p[1]); }); wmax = Math.max(wmax, hi - lo); return { z0: t.z0, z1: t.z1, lo, hi }; });
    const sc = 44 / H, cx = 15;
    const rects = tiers.map(t => { const w = Math.max(1.6, (t.hi - t.lo) * sc * 1.0); return `<rect class="sil" x="${(cx - w / 2).toFixed(2)}" y="${(45 - t.z1 * sc).toFixed(2)}" width="${w.toFixed(2)}" height="${((t.z1 - t.z0) * sc + 0.3).toFixed(2)}"/>`; }).join('');
    return `<svg viewBox="0 0 30 46" aria-hidden="true">${rects}<rect x="2" y="45" width="26" height="1" fill="currentColor" opacity=".35"/></svg>`;
  }
  function initBuildings() {
    $('bsel').innerHTML = BLD.map(b => `<button class="bcard" data-b="${b.id}" title="${b.name}">${silhouette(b)}<div><b>${b.id === 'BK' ? 'Burj Khalifa' : b.id === 'B50' ? '50-storey' : '100-storey'}</b><span>${fmt(b.height_m)} m · ${b.floors} floors</span><span>${b.id === 'B50' ? 'CAARC tower' : b.id === 'B100' ? 'Square supertall' : 'Idealised Y-plan'}</span></div></button>`).join('');
    $('bsel').onclick = e => { const btn = e.target.closest('.bcard'); if (!btn) return; S.bid = btn.dataset.b; S.dir = B().cfd_directions_deg[0]; S.damp = ''; buildControls(); update(true); };
  }

  /* ---------------- controls ---------------- */
  function seg(el, items, cur, onPick) {
    el.innerHTML = items.map(it => `<button data-v="${it.v}" class="${String(it.v) === String(cur) ? 'on' : ''}" ${it.dis ? 'disabled' : ''} title="${it.title || ''}">${it.html}</button>`).join('');
    el.onclick = e => { const b = e.target.closest('button'); if (!b || b.disabled) return; onPick(b.dataset.v); };
  }
  function buildControls() {
    const b = B();
    // air
    $('airSel').innerHTML = AIR.map(a => `<button class="airbtn ${a.id === S.air ? 'on' : ''}" data-v="${a.id}" title="${a.label}: ${a.T_C} °C, ${a.RH} % RH, ${a.p_hPa} hPa"><svg viewBox="0 0 24 24">${ICON[a.icon]}</svg>${a.short}<small>${a.id} · ${fmt(a.rho, 4)}</small></button>`).join('');
    $('airSel').onclick = e => { const x = e.target.closest('.airbtn'); if (!x) return; S.air = x.dataset.v; buildControls(); update(); };
    const A = AIR.find(a => a.id === S.air);
    $('airInfo').innerHTML = `<b>${A.label}</b>: ${A.T_C} °C, ${A.RH} % RH, ${A.p_hPa} hPa → ρ = ${fmt(A.rho, 4)} kg/m³ (${fmt((A.rho / AIR[0].rho - 1) * 100, 2)} % vs A1)${A.rain_mmh ? `; rain ${A.rain_mmh} mm/h adds LWC = ${fmt(DL.rainLWC(A.rain_mmh) * 1000, 2)} g/m³` : ''}.`;
    // ground
    seg($('groundSel'), DL.GROUND_DEF.map(x => ({ v: x.id, html: `${x.label}<small>${x.id}</small>`, title: x.note })), S.ground, v => { S.ground = v; if (v === 'G3' && $('floodT0').checked) S.terrain = 'T0'; buildControls(); update(); });
    $('floodWrap').hidden = S.ground !== 'G3';
    $('floodT0').onchange = e => { if (e.target.checked) S.terrain = 'T0'; buildControls(); update(); };
    $('groundInfo').textContent = DL.GROUND_DEF.find(x => x.id === S.ground).note + '.';
    // terrain
    seg($('terrainSel'), DL.TERRAIN_DEF.map(t => ({ v: t.id, html: `${t.id}<small>${t.label.split(' ')[0].replace('/', '')}</small>`, title: `${t.label}: z0 = ${t.z0} m` })), S.terrain, v => { S.terrain = v; buildControls(); update(); });
    const T = DL.terrainById(S.terrain);
    $('terrainInfo').textContent = `${T.label}: z0 = ${T.z0} m, zmin = ${T.zmin} m, kr = ${fmt(DL.kr(T.z0), 3)}.`;
    // direction
    seg($('dirSel'), b.cfd_directions_deg.map(d => ({ v: d, html: `${d}°` })), S.dir, v => { S.dir = +v; buildControls(); update(true); });
    const notes = { B50: { 0: 'Wind normal to the wide (45.7 m) face.', 90: 'Wind normal to the narrow (30.5 m) face.' }, B100: { 0: 'Wind normal to a face.', 45: 'Wind on the diagonal (corner-on).' }, BK: { 0: 'Wind nose-on to wing A.', 60: 'Wind into a notch between wings.' } };
    $('dirInfo').textContent = (notes[b.id] && notes[b.id][S.dir]) || '';
    // damping
    const variants = (DL.R.meta && DL.R.meta.damping_variants && DL.R.meta.damping_variants[b.id]) || {};
    const items = [{ v: '', html: `${fmt(b.damping_ratio * 100, 2)} %<small>analysis</small>` }].concat(Object.keys(variants).filter(k => DL.R.data[b.id + k]).map(k => ({ v: k, html: `${fmt(variants[k] * 100, 2)} %<small>variant</small>` })));
    seg($('dampSel'), items, S.damp, v => { S.damp = v; buildControls(); update(); });
    $('dampInfo').textContent = items.length > 1 ? 'Alternative damping dataset provided by the analysis.' : `ζ = ${fmt(b.damping_ratio * 100, 2)} % of critical (buildings.json). ${b.damping_note || ''}`;
  }

  /* wind-speed slider & context markers */
  const BFT = [[0.5, 0, 'Calm'], [1.6, 1, 'Light air'], [3.4, 2, 'Light breeze'], [5.5, 3, 'Gentle breeze'], [8, 4, 'Moderate breeze'], [10.8, 5, 'Fresh breeze'], [13.9, 6, 'Strong breeze'], [17.2, 7, 'Near gale'], [20.8, 8, 'Gale'], [24.5, 9, 'Strong gale'], [28.5, 10, 'Storm'], [32.7, 11, 'Violent storm'], [1e9, 12, 'Hurricane force']];
  function windContext() {
    const C = window.CONDITIONS && window.CONDITIONS.wind_context; if (!C) return [];
    const arr = Array.isArray(C) ? C : Object.keys(C).map(k => Object.assign({ label: k }, typeof C[k] === 'object' ? C[k] : { V_ref: C[k] }));
    return arr.map(c => ({ label: c.label || c.name || c.id || '', V: +(c.V_ref ?? c.V_ref_ms ?? c.Vb ?? c.Vb_ms ?? c.V ?? c.value), note: c.note || c.source || c.notes || '' }))
      .filter(c => isFinite(c.V) && c.V >= 10 && c.V <= 70);
  }
  function initSlider() {
    const sl = $('vSlider');
    let raf = 0;
    sl.oninput = () => { S.V = +sl.value; cancelAnimationFrame(raf); raf = requestAnimationFrame(() => update()); };
    const ctx = windContext();
    $('vMarks').innerHTML = ctx.map(c => `<span class="mk" style="left:${((c.V - 10) / 60 * 100).toFixed(2)}%" data-tip="${c.label}: V_ref = ${fmt(c.V)} m/s${c.note ? ' — ' + c.note : ''}"></span>`).join('');
    $('ctxNote').innerHTML = ctx.length ? 'Markers: design-wind contexts — ' + ctx.slice(0, 8).map(c => `<a href="#" data-v="${c.V}">${c.label} (${fmt(c.V)})</a>`).join(', ') : 'Design-wind context markers appear when <code>conditions.js</code> provides <code>wind_context</code>.';
    $('ctxNote').onclick = e => { const a = e.target.closest('a[data-v]'); if (!a) return; e.preventDefault(); S.V = Math.round(+a.dataset.v); sl.value = S.V; update(); };
  }
  function windLabels() {
    const V = S.V, gust = V * (1 + 2.3 / Math.log(10 / 0.05)), v1 = V * 1.11;
    $('vVal').textContent = V;
    $('vGust').textContent = `${fmt(gust)} m/s`;
    $('vKmh').textContent = `${fmt(V * 3.6)} km/h`;
    const bf = BFT.find(x => V < x[0]); $('vBft').textContent = `${bf[1]} · ${bf[2]}`;
    const ss = v1 < 33 ? '—' : v1 < 43 ? 'Cat 1' : v1 < 50 ? 'Cat 2' : v1 < 58 ? 'Cat 3' : v1 < 70 ? 'Cat 4' : 'Cat 5';
    $('vSS').textContent = ss === '—' ? 'below Cat 1' : ss + ' (1-min ≈ ' + fmt(v1) + ')';
  }

  /* ---------------- scenario line & banner ---------------- */
  function scenarioLine() {
    const b = B(), A = AIR.find(a => a.id === S.air), G = DL.GROUND_DEF.find(x => x.id === S.ground), T = DL.terrainById(S.terrain);
    $('scenario').innerHTML = `<span class="badge ${DL.mock ? 'mock' : 'real'}">${DL.mock ? 'MOCK DATA' : 'ANALYSIS DATA'}</span>
      <span><b>${b.name}</b></span><span class="sep">|</span><span>V<sub>ref</sub> <b>${S.V} m/s</b></span><span class="sep">|</span>
      <span>${A.id} <b>${A.short}</b></span><span class="sep">|</span><span>${G.id} <b>${G.label}</b></span><span class="sep">|</span>
      <span>${T.id} <b>${T.label}</b></span><span class="sep">|</span><span>θ <b>${S.dir}°</b></span>`;
  }
  function banner() {
    if (!DL.mock) { $('banner').hidden = true; return; }
    $('banner').hidden = false; $('mockAssume').hidden = false;
    $('banner').innerHTML = `<span class="badge mock">MOCK</span><div><b>Analysis data not yet generated.</b> <code>dashboard/data/response_grid.js</code> ${window.RESPONSE ? 'is present but could not be read (' + DL.problem + ')' : 'was not found'}. The dashboard is running on a <b>mock dataset</b> computed in the browser from simplified formulas so that the layout can be reviewed. Mock numbers must not be quoted.</div>`;
  }

  /* ---------------- KPI tiles ---------------- */
  function kpis() {
    const b = B(), H = b.height_m;
    const rho = g('rho'), qH = g('q_H'), VH = g('V_H'), Iu = g('Iu_H');
    const um = g('u_top_mean'), up = g('u_top_peak'), vp = g('v_top_peak'), dr = g('drift_max');
    const aal = g('a_along_peak'), aac = g('a_across_peak'), ac = g('a_comb_peak');
    const Fx = g('Fx_peak'), Fxm = g('Fx_mean'), Mx = g('Mx_peak'), My = g('My_peak'), Tq = g('T_peak');
    const f1x = g('f1x'), f1y = g('f1y'), ft = g('ft'), Vcr = g('Vcr_top'), lock = g('lockin');
    const qmin = g('raft_qmin'), qmax = g('raft_qmax'), Nmin = g('pile_Nmin'), Nmax = g('pile_Nmax'), rot = g('rock_rot');
    const chk = k => g(k) || null;
    const CL = DL.comfortLimits(), zOcc = DL.topOcc(b);
    const dmax = Math.max(up || 0, vp || 0);
    const tf = b.target_fixed_base || {}; const f0 = tf.f1x_Hz || (tf.T1_s ? 1 / tf.T1_s : null);
    const comfortTxt = ac == null ? '' : ac <= CL.perception ? 'below perception' : ac <= CL.residential ? 'residential OK' : ac <= CL.office ? 'office OK only' : 'above office limit';
    const vortexSt = lock ? 'fail' : (VH && Vcr && VH > 0.7 * Vcr ? 'warn' : 'ok');
    const M = Math.max(Mx || 0, My || 0);
    const M0 = Math.max(g('Mx_peak', { air: 'A1' }) || 0, g('My_peak', { air: 'A1' }) || 0), Mw = M;
    const tiles = [
      { h: 'Air density · pressure at top', v: fmt(rho, 4), u: 'kg/m³', s: `q<sub>H</sub> = ${fmt(qH / 1000)} kPa (mean, at H = ${fmt(H)} m)`, tip: 'Moist-air density ρ (CIPM-2007) and mean dynamic pressure q_H = ½ρV_H² at the building top.' },
      { h: 'Mean wind at top', v: fmt(VH), u: 'm/s', s: `${fmt(VH * 3.6)} km/h · I<sub>u</sub> = ${fmt(Iu * 100, 2)} %`, tip: '10-minute mean wind speed V_H at roof height for the selected terrain, and turbulence intensity Iu = σu/V at H.' },
      { h: 'Peak top displacement', v: fmt(dmax), u: 'm', s: `H/${dmax ? fmt(H / dmax, 3) : '–'} · along ${fmt(up)} (mean ${fmt(um)}) · across ${fmt(vp)}`, st: chk('drift'), stt: `drift ${dr ? '1/' + fmt(1 / dr, 3) : '–'} (limit 1/500)`, tip: 'Peak lateral displacement at the top: along-wind (mean + peak fluctuating) and across-wind. Status from the inter-storey drift check against H/500.' },
      { h: 'Peak acceleration', v: fmt(ac), u: 'milli-g', s: `along ${fmt(aal)} · across ${fmt(aac)} · at z = ${fmt(zOcc)} m`, st: chk('comfort'), stt: comfortTxt, tip: `Combined peak horizontal acceleration at the top occupied floor (z = ${fmt(zOcc)} m). Comfort bands: perception ≈ ${CL.perception}, residential ${CL.residential}, office ${CL.office} milli-g (${CL.source}).` },
      { h: 'Base shear', v: force(Fx)[0], u: force(Fx)[1], s: `mean ${force(Fxm).join(' ')} · peak/mean ${Fxm ? fmt(Fx / Fxm, 3) : '–'}`, tip: 'Peak base shear in building x direction (kN/MN), with the mean value. The ratio is the effective gust factor.' },
      { h: 'Overturning moment', v: moment(M)[0], u: moment(M)[1], s: `M<sub>x</sub> ${moment(Mx).join(' ')} · M<sub>y</sub> ${moment(My).join(' ')} · torque ${moment(Tq).join(' ')}`, tip: 'Peak base overturning moments about the building x and y axes, and the peak base torque.' },
      { h: 'First-mode frequency (SSI)', v: fmt(f1x, 3), u: 'Hz', s: `T<sub>1</sub> = ${f1x ? fmt(1 / f1x, 3) : '–'} s · f<sub>1y</sub> ${fmt(f1y, 3)} · f<sub>t</sub> ${fmt(ft, 3)} Hz${f0 ? ` · fixed base ${fmt(f0, 3)}` : ''}`, tip: 'First sway frequency in x including soil–structure interaction for the chosen ground condition; also y-sway and torsion. Softer ground lowers the frequency.' },
      { h: 'Vortex shedding', v: fmt(Vcr), u: 'm/s', s: `V<sub>cr</sub> = f·B/St vs V<sub>H</sub> = ${fmt(VH)} m/s (${VH && Vcr ? fmt(VH / Vcr * 100, 2) : '–'} %)`, st: vortexSt, stt: lock ? 'LOCK-IN risk' : vortexSt === 'warn' ? 'approaching Vcr' : 'clear of Vcr', tip: 'Critical speed at which vortex-shedding frequency matches the across-wind natural frequency, Vcr = f·B/St. Lock-in = mean wind at top near Vcr (large across-wind oscillations).' },
      { h: 'Weather effect on load', v: (Mw != null && M0 ? (Mw >= M0 ? '+' : '') + fmt((Mw / M0 - 1) * 100, 2) : '–'), u: '% vs A1', s: `base moment, same V<sub>ref</sub> · ρ ${fmt(rho, 4)} vs ${fmt(g('rho', { air: 'A1' }), 4)} kg/m³ (standard air)`, tip: 'Change of the peak base overturning moment caused only by the air condition (density, rain), compared with standard air A1 at the same wind speed, ground, terrain and direction.' },
      { h: 'Foundation', v: fmt(qmin), u: 'kPa min', s: `raft q<sub>max</sub> ${fmt(qmax)} kPa · piles ${force(Nmin).join(' ')} … ${force(Nmax).join(' ')} · rocking ${fmt(rot)} mrad`, st: chk('uplift'), stt: (Nmin != null && Nmin < 0) ? 'pile tension' : (qmin != null && qmin < 0) ? 'raft lift-off' : 'compression', tip: 'Raft edge soil pressure (min/max, with buoyancy), pile axial load range and rocking rotation. Negative = lift-off / tension (uplift).' }
    ];
    $('kpis').innerHTML = tiles.map(t => `<div class="kpi ${t.st || ''} ${DL.mock ? 'is-mock' : ''}">
      <div class="h"><span>${t.h}</span><span class="tip" data-tip="${t.tip.replace(/"/g, '&quot;')}">i</span></div>
      <div class="v">${t.v}<small>${t.u}</small></div>
      <div class="s">${t.s}</div>
      ${t.st ? `<div class="s" style="margin-top:6px"><span class="pill ${t.st}">${STATUS_TXT[t.st] || t.st}</span> ${t.stt || ''}</div>` : ''}
    </div>`).join('');
  }

  /* ---------------- plotly helpers ---------------- */
  const CFG = { displaylogo: false, responsive: true, modeBarButtonsToRemove: ['lasso2d', 'select2d', 'autoScale2d', 'toggleSpikelines', 'hoverCompareCartesian', 'hoverClosestCartesian'] };
  function baseLayout(extra) {
    const tx = css('--text'), tx2 = css('--text-2'), ln = css('--line');
    const ax = { gridcolor: ln, zerolinecolor: css('--line-2'), linecolor: css('--line-2'), tickfont: { size: 11, color: tx2 }, title: { font: { size: 12, color: tx2 } }, automargin: true };
    return Object.assign({
      paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)', font: { family: css('--font'), size: 12, color: tx },
      margin: { l: 56, r: 16, t: 30, b: 44 }, showlegend: true, legend: { orientation: 'h', y: 1.12, x: 0, font: { size: 11, color: tx2 } },
      hoverlabel: { font: { family: css('--font'), size: 12 } }, xaxis: Object.assign({}, ax), yaxis: Object.assign({}, ax)
    }, extra || {});
  }
  function axis(extra) { const L = baseLayout(); return Object.assign({}, L.xaxis, extra); }
  const C = () => ({ s1: css('--accent'), s2: css('--s2'), s3: css('--s3'), grey: css('--text-3'), line: css('--line-2'), ok: css('--ok'), warn: css('--warn'), fail: css('--fail'), text: css('--text'), text2: css('--text-2') });
  function tag(id) { const el = $(id); if (!el) return; el.textContent = DL.mock ? 'MOCK' : ''; el.className = 'tag' + (DL.mock ? ' mock' : ''); }

  /* ---------------- 3D building ---------------- */
  const meshCache = {};
  function buildingMesh(b) {
    if (meshCache[b.id]) return meshCache[b.id];
    const X = [], Y = [], Z = [], I = [], J = [], K = []; const H = b.height_m, dzT = H / 50;
    b.tiers.forEach(t => {
      const P = t.polygon, n = P.length, nz = Math.max(1, Math.ceil((t.z1 - t.z0) / dzT));
      const base = X.length;
      for (let l = 0; l <= nz; l++) { const z = t.z0 + (t.z1 - t.z0) * l / nz; P.forEach(p => { X.push(p[0]); Y.push(p[1]); Z.push(z); }); }
      for (let l = 0; l < nz; l++) for (let k = 0; k < n; k++) {
        const a = base + l * n + k, bb = base + l * n + (k + 1) % n, c = a + n, d = bb + n;
        I.push(a, bb); J.push(bb, d); K.push(c, c);
      }
      // top cap: fan from centroid
      let cx = 0, cy = 0; P.forEach(p => { cx += p[0]; cy += p[1]; }); cx /= n; cy /= n;
      const ci = X.length; X.push(cx); Y.push(cy); Z.push(t.z1);
      const top = base + nz * n; for (let k = 0; k < n; k++) { I.push(ci); J.push(top + k); K.push(top + (k + 1) % n); }
    });
    return (meshCache[b.id] = { x: X, y: Y, z: Z, i: I, j: J, k: K });
  }
  function chart3d(keepCam) {
    const b = B(), H = b.height_m, T = DL.terrainById(S.terrain), col = C();
    const rho = g('rho') || AIR[0].rho, qH = g('q_H');
    const cp = window['CP_' + b.id + '_' + S.dir];
    let mesh, inten, cs, title, cmid;
    if (cp && Array.isArray(cp.x) && Array.isArray(cp.cp) && qH != null) {
      mesh = cp; inten = cp.cp.map(c => c * qH / 1000); title = 'p = Cp·q<sub>H</sub> (kPa)'; cmid = 0;
      cs = [[0, '#1f5fbf'], [0.5, '#e9ecef'], [1, '#c0392b']];
      $('cap3d').innerHTML = `Facade mean pressure from CFD: Cp (${cp.source || 'cp_' + b.id + '_' + S.dir + '.js'}) × q<sub>H</sub> at current wind. Red = pressure, blue = suction. Arrows: approaching mean wind profile V<sub>m</sub>(z).`;
    } else {
      mesh = buildingMesh(b); inten = mesh.z.map(z => 0.5 * rho * Math.pow(DL.Vm(z, S.V, T), 2) / 1000); title = 'q(z) (kPa)';
      cs = [[0, '#dce9f9'], [0.5, '#6ea3e6'], [1, '#0b3c8c']];
      $('cap3d').innerHTML = `Coloured by height-varying mean dynamic pressure q(z) = ½ρV<sub>m</sub>(z)² — facade Cp from CFD not loaded yet (<code>data/cp_${b.id}_${S.dir}.js</code>). Arrows: approaching mean wind profile V<sub>m</sub>(z).`;
    }
    const th = S.dir * Math.PI / 180, ux = Math.cos(th), uy = Math.sin(th);
    let ext = 0; b.tiers[0].polygon.forEach(p => { ext = Math.max(ext, Math.hypot(p[0], p[1])); });
    const dist = ext + 0.55 * H, Lmax = 0.38 * H, Vtop = DL.Vm(H * 1.05, S.V, T);
    const lx = [], ly = [], lz = [], cx = [], cy = [], cz = [], cu = [], cv = [], cw = [], px = [], py = [], pz = [], txt = [];
    for (let i = 0; i <= 10; i++) {
      const z = Math.max(T.zmin, H * 1.05 * i / 10), v = DL.Vm(z, S.V, T), L = Lmax * v / Vtop;
      const x0 = -dist * ux, y0 = -dist * uy, x1 = x0 + L * ux, y1 = y0 + L * uy;
      px.push(x1); py.push(y1); pz.push(z);
      if (i === 0) continue;
      lx.push(x0, x1, null); ly.push(y0, y1, null); lz.push(z, z, null);
      cx.push(x1); cy.push(y1); cz.push(z); cu.push(v * ux); cv.push(v * uy); cw.push(0); txt.push(`z = ${fmt(z)} m<br>Vm = ${fmt(v)} m/s`);
    }
    const traces = [
      { type: 'mesh3d', x: mesh.x, y: mesh.y, z: mesh.z, i: mesh.i, j: mesh.j, k: mesh.k, intensity: inten, colorscale: cs, cmid, flatshading: true, name: 'facade',
        lighting: { ambient: 0.75, diffuse: 0.5, specular: 0.05, roughness: 0.9 }, lightposition: { x: -2e3, y: -1e3, z: 3e3 },
        colorbar: { title: { text: title, side: 'right', font: { size: 11, color: col.text2 } }, thickness: 12, len: 0.6, tickfont: { size: 10, color: col.text2 }, x: 1.0 },
        hovertemplate: 'z = %{z:.0f} m<br>%{intensity:.2f} kPa<extra></extra>' },
      { type: 'scatter3d', mode: 'lines', x: lx, y: ly, z: lz, line: { color: col.s2, width: 4 }, hoverinfo: 'skip', name: 'wind' },
      { type: 'scatter3d', mode: 'lines', x: px, y: py, z: pz, line: { color: col.s2, width: 2, dash: 'dot' }, hoverinfo: 'skip', name: 'profile' },
      { type: 'cone', x: cx, y: cy, z: cz, u: cu, v: cv, w: cw, sizemode: 'absolute', sizeref: H * 0.05 / Math.max(1, Vtop) * 1.0, anchor: 'tip', showscale: false,
        colorscale: [[0, col.s2], [1, col.s2]], text: txt, hovertemplate: '%{text}<extra>wind</extra>', name: 'Vm' }
    ];
    const allx = mesh.x.concat(lx.filter(v => v != null)), ally = mesh.y.concat(ly.filter(v => v != null));
    const span = a => Math.max(...a) - Math.min(...a), sz = H * 1.06, kz = 1.25;
    const scene = { aspectmode: 'manual', aspectratio: { x: kz * span(allx) / sz, y: kz * Math.max(span(ally), 0.25 * sz) / sz, z: kz }, xaxis: { title: 'x (m)', color: col.text2, gridcolor: css('--line'), showbackground: false, zeroline: false },
      yaxis: { title: 'y (m)', color: col.text2, gridcolor: css('--line'), showbackground: false, zeroline: false },
      zaxis: { title: 'z (m)', color: col.text2, gridcolor: css('--line'), showbackground: false } };
    const el = $('ch3d');
    if (keepCam && el._fullLayout && el._fullLayout.scene) scene.camera = el._fullLayout.scene._scene.getCamera();
    else scene.camera = { eye: { x: 1.25, y: -1.6, z: 0.55 }, center: { x: 0, y: 0, z: -0.08 } };
    Plotly.react(el, traces, baseLayout({ scene, showlegend: false, margin: { l: 0, r: 0, t: 0, b: 0 }, uirevision: keepCam ? 'keep' : S.bid + S.dir }), CFG);
    tag('tag3d');
  }

  /* ---------------- sway animation ---------------- */
  let swayT0 = performance.now(), swayTimer = 0, swayCtx = null;
  function chartSway() {
    const b = B(), H = b.height_m, col = C();
    const md = DL.modes(b, S.ground);
    const um = g('u_top_mean') || 0, up = g('u_top_peak') || 0, vp = g('v_top_peak') || 0, fx = g('f1x') || 0.1, fy = g('f1y') || fx;
    const ampU = Math.max(0, up - um);
    const R = Math.max(up, vp, 1e-3) * 1.15;
    swayCtx = { z: md.z, px: md.x, py: md.y, um, ampU, vp, fx, fy };
    const env = (phi, a) => phi.map(p => p * a);
    const traces = [
      { x: md.z.map(() => 0), y: md.z, mode: 'lines', line: { color: col.line, width: 1, dash: 'dot' }, name: 'undeformed', hoverinfo: 'skip' },
      { x: env(md.x, up).concat([null]).concat(env(md.x, um - ampU)), y: md.z.concat([null]).concat(md.z), mode: 'lines', line: { color: col.s1, width: 1, dash: 'dash' }, opacity: 0.45, name: 'along-wind envelope', hoverinfo: 'skip' },
      { x: env(md.y, vp).concat([null]).concat(env(md.y, -vp)), y: md.z.concat([null]).concat(md.z), mode: 'lines', line: { color: col.s2, width: 1, dash: 'dash' }, opacity: 0.45, name: 'across-wind envelope', hoverinfo: 'skip' },
      { x: env(md.x, um), y: md.z, mode: 'lines', line: { color: col.s1, width: 3 }, name: 'along-wind u(z,t)', hovertemplate: 'z %{y:.0f} m<br>u %{x:.3f} m<extra></extra>' },
      { x: env(md.y, 0), y: md.z, mode: 'lines', line: { color: col.s2, width: 3 }, name: 'across-wind v(z,t)', hovertemplate: 'z %{y:.0f} m<br>v %{x:.3f} m<extra></extra>' },
      { x: [um], y: [H], mode: 'markers', marker: { size: 9, color: col.s1, line: { color: css('--surface'), width: 2 } }, showlegend: false, hoverinfo: 'skip' },
      { x: [0], y: [H], mode: 'markers', marker: { size: 9, color: col.s2, line: { color: css('--surface'), width: 2 } }, showlegend: false, hoverinfo: 'skip' }
    ];
    const L = baseLayout({ xaxis: axis({ title: { text: 'Lateral displacement (m)' }, range: [-R, R], zeroline: true }), yaxis: axis({ title: { text: 'Height z (m)' }, range: [0, H * 1.04] }),
      legend: { orientation: 'h', y: -0.16, x: 0, font: { size: 11, color: col.text2 } }, margin: { l: 56, r: 12, t: 26, b: 80 },
      annotations: [{ xref: 'paper', yref: 'paper', x: 0, y: 1.06, xanchor: 'left', showarrow: false, font: { size: 11, color: col.text2 }, text: `f<sub>1x</sub> ${fmt(fx, 3)} Hz · f<sub>1y</sub> ${fmt(fy, 3)} Hz · ${md.source}${DL.mock ? ' · MOCK' : ''}` }] });
    Plotly.react($('chSway'), traces, L, CFG);
    startSway();
  }
  function swayStep() {
    if (!swayCtx || document.hidden) return;
    const t = (performance.now() - swayT0) / 1000 * 4, c = swayCtx;
    const s1 = 0.8 * Math.sin(2 * Math.PI * c.fx * t) + 0.2 * Math.sin(2 * Math.PI * c.fx * 1.09 * t + 1.3);
    const s2 = 0.8 * Math.sin(2 * Math.PI * c.fy * t + 0.7) + 0.2 * Math.sin(2 * Math.PI * c.fy * 0.93 * t + 2.1);
    const ut = c.um + c.ampU * s1, vt = c.vp * s2;
    Plotly.restyle('chSway', { x: [c.px.map(p => p * ut), c.py.map(p => p * vt), [ut], [vt]] }, [3, 4, 5, 6]);
  }
  function startSway() { clearInterval(swayTimer); if (S.playing) swayTimer = setInterval(swayStep, 50); }

  /* ---------------- wind profile ---------------- */
  function chartProfile() {
    const b = B(), H = b.height_m, col = C(), zTop = Math.max(H * 1.15, 250);
    const zs = []; for (let i = 0; i <= 120; i++) zs.push(Math.max(1, zTop * i / 120));
    const tr = [];
    DL.TERRAIN_DEF.forEach(t0 => {
      const T = DL.terrainById(t0.id), on = t0.id === S.terrain;
      tr.push({ x: zs.map(z => DL.Vm(z, S.V, T)), y: zs, mode: 'lines', name: on ? `V<sub>m</sub> ${T.id}` : T.id, showlegend: on, line: { color: on ? col.s1 : col.line, width: on ? 2.5 : 1 }, hovertemplate: `${T.id}: %{x:.1f} m/s at %{y:.0f} m<extra></extra>`, xaxis: 'x', yaxis: 'y' });
      tr.push({ x: zs.map(z => DL.Iu(z, T) * 100), y: zs, mode: 'lines', name: on ? `I<sub>u</sub> ${T.id}` : T.id, showlegend: on, line: { color: on ? col.s2 : col.line, width: on ? 2.5 : 1 }, hovertemplate: `${T.id}: Iu %{x:.1f} % at %{y:.0f} m<extra></extra>`, xaxis: 'x2', yaxis: 'y' });
    });
    const L = baseLayout({
      grid: { rows: 1, columns: 2, pattern: 'independent' },
      xaxis: axis({ domain: [0, 0.6], title: { text: 'Mean wind speed V<sub>m</sub> (m/s)' }, rangemode: 'tozero' }),
      xaxis2: axis({ domain: [0.68, 1], title: { text: 'Turbulence intensity I<sub>u</sub> (%)' }, rangemode: 'tozero', anchor: 'y' }),
      yaxis: axis({ title: { text: 'Height z (m)' }, range: [0, zTop] }),
      shapes: [{ type: 'line', xref: 'paper', x0: 0, x1: 1, y0: H, y1: H, line: { color: col.text2, width: 1, dash: 'dash' } }],
      annotations: [{ xref: 'paper', x: 0.01, y: H, yanchor: 'bottom', xanchor: 'left', showarrow: false, text: `H = ${fmt(H)} m · V<sub>H</sub> = ${fmt(DL.Vm(H, S.V, DL.terrainById(S.terrain)))} m/s`, font: { size: 11, color: col.text2 } }],
      legend: { orientation: 'h', y: 1.14, x: 0, font: { size: 11, color: col.text2 } }
    });
    Plotly.react($('chProfile'), tr, L, CFG);
    $('tagProf').textContent = 'EN 1991-1-4'; $('tagProf').className = 'tag';
  }

  /* ---------------- response vs V ---------------- */
  function vline(V, col, label) { return { shape: { type: 'line', x0: V, x1: V, yref: 'paper', y0: 0, y1: 1, line: { color: col, width: 1.5 } }, ann: { x: V, yref: 'paper', y: 0.98, yanchor: 'top', xanchor: 'left', showarrow: false, bgcolor: css('--surface'), text: label, font: { size: 11, color: col } } }; }
  function chartResp() {
    const b = B(), H = b.height_m, col = C(), Vs = DL.R.axes.V, o = [S.bid + S.damp, S.air, S.ground, S.terrain, S.dir];
    const ser = k => DL.series(...o, k);
    const line = (k, name, color, dash, w) => ({ x: Vs, y: ser(k), name, mode: 'lines', line: { color, width: w || 2, dash: dash || 'solid' }, hovertemplate: `${name}: %{y:.3g} ${DL.unit(k)} at V<sub>ref</sub> %{x} m/s<extra></extra>` });
    let tr = [], yt = '', shapes = [], anns = [], cap = '';
    if (S.tab === 'disp') {
      tr = [line('u_top_peak', 'along-wind peak', col.s1), line('u_top_mean', 'along-wind mean', col.s1, 'dot', 1.5), line('v_top_peak', 'across-wind peak', col.s2)];
      yt = 'Top displacement (m)';
      shapes.push({ type: 'line', xref: 'paper', x0: 0, x1: 1, y0: H / 500, y1: H / 500, line: { color: col.fail, width: 1, dash: 'dash' } });
      anns.push({ xref: 'paper', x: 0.01, y: H / 500, yanchor: 'bottom', xanchor: 'left', showarrow: false, text: `H/500 = ${fmt(H / 500)} m (global drift index)`, font: { size: 10.5, color: col.fail } });
      cap = 'Peak and mean top displacement in building axes. The dashed line H/500 is shown for orientation; the drift check uses inter-storey drift.';
    } else if (S.tab === 'acc') {
      const CL = DL.comfortLimits();
      tr = [line('a_comb_peak', 'combined', col.text, 'solid', 2.5), line('a_along_peak', 'along-wind', col.s1), line('a_across_peak', 'across-wind', col.s2)];
      yt = 'Peak acceleration (milli-g)';
      const top = Math.max(CL.office * 1.6, ...ser('a_comb_peak').filter(isFinite));
      [[0, CL.residential, col.ok, 'residential ≤ ' + CL.residential], [CL.residential, CL.office, col.warn, 'office ≤ ' + CL.office], [CL.office, top * 1.05, col.fail, 'above office limit']].forEach(([y0, y1, c, t]) => {
        shapes.push({ type: 'rect', xref: 'paper', x0: 0, x1: 1, y0, y1, fillcolor: c, opacity: 0.08, line: { width: 0 }, layer: 'below' });
        anns.push({ xref: 'paper', x: 0.99, xanchor: 'right', y: y0, yanchor: 'bottom', showarrow: false, text: t, font: { size: 10.5, color: c } });
      });
      cap = `At the top occupied floor (z = ${fmt(DL.topOcc(b))} m). Bands are indicative comfort limits (${CL.source}); the governing criterion depends on frequency and return period.`;
    } else {
      tr = [line('My_peak', 'M<sub>y</sub> peak', col.s1), line('Mx_peak', 'M<sub>x</sub> peak', col.s2), line('T_peak', 'torque peak', col.s3)];
      yt = 'Base moment (MNm)'; cap = 'Peak base overturning moments about building axes and peak base torque.';
    }
    // vortex shedding marker: V_ref at which V_H = Vcr
    const VH = g('V_H'), Vcr = g('Vcr_top');
    if (VH && Vcr && S.tab !== 'mom') {
      const Vx = Vcr / (VH / S.V);
      if (Vx > Vs[0] && Vx < Vs[Vs.length - 1]) { shapes.push({ type: 'line', x0: Vx, x1: Vx, yref: 'paper', y0: 0, y1: 1, line: { color: col.warn, width: 1, dash: 'dot' } }); anns.push({ x: Vx, yref: 'paper', y: 0.02, xanchor: 'left', showarrow: false, text: ' V<sub>H</sub> = V<sub>cr</sub>', font: { size: 10.5, color: col.warn } }); }
    }
    const m = vline(S.V, col.s1, `V<sub>ref</sub> = ${S.V} m/s`); shapes.push(m.shape); anns.push(m.ann);
    const L = baseLayout({ xaxis: axis({ title: { text: 'Reference wind speed V<sub>ref</sub> (m/s)' }, range: [Vs[0], Vs[Vs.length - 1]] }), yaxis: axis({ title: { text: yt }, rangemode: 'tozero' }), shapes, annotations: anns, hovermode: 'x unified', margin: { l: 56, r: 16, t: 40, b: 44 } });
    Plotly.react($('chResp'), tr, L, CFG);
    $('capResp').textContent = cap + (DL.mock ? ' MOCK data.' : '');
  }

  /* ---------------- air-condition comparison ---------------- */
  function bars(el, cats, vals, title, unit, sel, refIdx, digits) {
    const col = C();
    const colors = cats.map(c => c === sel ? col.s1 : css('--line-2'));
    const ref = vals[refIdx];
    const text = vals.map((v, i) => v == null ? '' : (i === refIdx ? fmt(v, digits) : `${fmt(v, digits)}<br>${v >= ref ? '+' : ''}${fmt((v / ref - 1) * 100, 2)} %`));
    const mx = Math.max(...vals.filter(isFinite));
    Plotly.react(el, [{ type: 'bar', x: cats, y: vals, marker: { color: colors, line: { width: 0 } }, text, textposition: 'outside', cliponaxis: false, textfont: { size: 10.5, color: col.text2 }, hovertemplate: `%{x}: %{y:.4g} ${unit}<extra></extra>` }],
      baseLayout({ showlegend: false, title: { text: title, font: { size: 12.5, color: col.text }, x: 0, xanchor: 'left', y: 0.98 }, bargap: 0.35, margin: { l: 50, r: 8, t: 34, b: 34 }, yaxis: axis({ range: [0, mx * 1.28], title: { text: unit } }), xaxis: axis({ type: 'category' }) }), CFG);
  }
  function chartAir() {
    const ids = DL.R.axes.air, cats = ids.map(id => { const a = AIR.find(x => x.id === id); return a ? `${id} ${a.short}` : id; });
    const sel = cats[ids.indexOf(S.air)];
    const val = k => ids.map(a => g(k, { air: a }));
    const M = ids.map(a => Math.max(g('Mx_peak', { air: a }) || 0, g('My_peak', { air: a }) || 0));
    bars($('chAirRho'), cats, val('rho'), 'Air density ρ', 'kg/m³', sel, 0, 4);
    bars($('chAirM'), cats, M, 'Peak base overturning moment', 'MNm', sel, 0, 3);
    bars($('chAirA'), cats, val('a_comb_peak'), 'Peak acceleration (top occupied)', 'milli-g', sel, 0, 3);
    const rr = val('rho'), lo = Math.min(...rr), hi = Math.max(...rr);
    $('capAir').innerHTML = `Same V<sub>ref</sub> = ${S.V} m/s, ground ${S.ground}, terrain ${S.terrain}, θ = ${S.dir}°. Air density ranges ${fmt(lo, 4)}–${fmt(hi, 4)} kg/m³ (${fmt((hi / lo - 1) * 100, 2)} % spread), so mean and peak wind loads at equal speed scale by about the same proportion. Percentages relative to A1 standard air.${DL.mock ? ' MOCK data.' : ''}`;
    tag('tagAir');
  }

  /* ---------------- ground comparison ---------------- */
  function chartGround() {
    const col = C(), ids = DL.R.axes.ground, cats = ids.map(id => `${id} ${(DL.GROUND_DEF.find(x => x.id === id) || {}).label || ''}`);
    const v = (k, gg) => g(k, { ground: gg });
    const op = ids.map(gg => gg === S.ground ? 1 : 0.55);
    const L = (title, unit, extra) => baseLayout(Object.assign({ title: { text: title, font: { size: 12.5, color: col.text }, x: 0, xanchor: 'left', y: 0.98 }, margin: { l: 52, r: 8, t: 34, b: 34 }, legend: { orientation: 'h', y: -0.18, x: 0, font: { size: 11, color: col.text2 } }, yaxis: axis({ title: { text: unit } }), xaxis: axis({ type: 'category' }), bargap: 0.3, bargroupgap: 0.08 }, extra || {}));
    const fx = ids.map(gg => v('f1x', gg)), fy = ids.map(gg => v('f1y', gg)), ft = ids.map(gg => v('ft', gg));
    const fmax = Math.max(...fx, ...fy);
    Plotly.react($('chGF'), [
      { type: 'bar', name: 'f<sub>1x</sub>', x: cats, y: fx, marker: { color: col.s1, opacity: op }, text: fx.map(x => fmt(x, 3)), textposition: 'outside', textfont: { size: 10, color: col.text2 }, cliponaxis: false, hovertemplate: 'f1x %{y:.4f} Hz<extra></extra>' },
      { type: 'bar', name: 'f<sub>1y</sub>', x: cats, y: fy, marker: { color: col.s2, opacity: op }, text: fy.map(x => fmt(x, 3)), textposition: 'outside', textfont: { size: 10, color: col.text2 }, cliponaxis: false, hovertemplate: 'f1y %{y:.4f} Hz<extra></extra>' }
    ], L('First sway frequencies (with SSI)', 'Hz', { yaxis: axis({ title: { text: 'Hz' }, range: [0, fmax * 1.25] }) }), CFG);
    const rng = (kmin, kmax, name, unit, color) => {
      const lo = ids.map(gg => v(kmin, gg)), hi = ids.map(gg => v(kmax, gg));
      return { type: 'bar', name, x: cats, base: lo, y: hi.map((h, i) => h - lo[i]), marker: { color: ids.map((gg, i) => lo[i] < 0 ? col.fail : color), opacity: op },
        customdata: lo.map((l, i) => [l, hi[i]]), hovertemplate: `min %{customdata[0]:.4g} … max %{customdata[1]:.4g} ${unit}<extra></extra>`, width: 0.45 };
    };
    const zl = { shapes: [{ type: 'line', xref: 'paper', x0: 0, x1: 1, y0: 0, y1: 0, line: { color: col.text2, width: 1 } }], showlegend: false };
    Plotly.react($('chGQ'), [rng('raft_qmin', 'raft_qmax', 'raft', 'kPa', col.s1)], L('Raft edge soil pressure (min … max)', 'kPa', zl), CFG);
    Plotly.react($('chGN'), [rng('pile_Nmin', 'pile_Nmax', 'pile', 'kN', col.s3)], L('Pile axial load (min … max)', 'kN', zl), CFG);
    tag('tagGround');
  }

  /* ---------------- gallery ---------------- */
  function gallery() {
    const b = B();
    let list = [].concat(window.IMG_CFD || [], window.IMG_FEM || []).map(x => typeof x === 'string' ? { file: x } : x);
    const manifest = list.length > 0;
    if (!manifest) {
      const ds = b.cfd_directions_deg;
      ds.forEach(d => {
        list.push({ file: `cfd_${b.id}_${d}_U.png`, caption: `CFD: velocity magnitude, horizontal section — ${b.id}, θ = ${d}°` });
        list.push({ file: `cfd_${b.id}_${d}_cp.png`, caption: `CFD: facade pressure coefficient Cp — ${b.id}, θ = ${d}°` });
        list.push({ file: `cfd_${b.id}_${d}_streamlines.png`, caption: `CFD: streamlines — ${b.id}, θ = ${d}°` });
      });
      if (b.id === 'B50') list.push({ file: 'cfd_caarc_validation.png', caption: 'CFD validation: CAARC Cp at 2/3 H vs wind-tunnel data' });
      list.push({ file: `cfd_${b.id}_mesh.png`, caption: `CFD mesh — ${b.id}` });
      list.push({ file: `fem_${b.id}_modes.png`, caption: `FEM: mode shapes — ${b.id}` });
      list.push({ file: `fem_${b.id}_ssi.png`, caption: `FEM: effect of ground condition on frequencies — ${b.id}` });
    } else list = list.filter(x => !x.building || x.building === b.id || x.building === 'all');
    let shown = 0, pending = list.length;
    const done = () => { pending--; if (pending <= 0) { $('galEmpty').hidden = shown > 0; $('galCount').textContent = shown ? `${shown} figure${shown > 1 ? 's' : ''}` : ''; } };
    $('gallery').innerHTML = '';
    $('galEmpty').hidden = true; $('galCount').textContent = '';
    if (!list.length) { $('galEmpty').hidden = false; return; }
    list.forEach(it => {
      const f = document.createElement('figure'); f.hidden = true;
      const img = new Image(); img.alt = it.caption || it.file; img.loading = 'lazy';
      img.onload = () => { f.hidden = false; shown++; done(); };
      img.onerror = () => { f.remove(); done(); };
      img.onclick = () => { const lb = document.createElement('div'); lb.className = 'lightbox'; lb.innerHTML = `<img src="${img.src}" alt="">`; lb.onclick = () => lb.remove(); document.body.appendChild(lb); };
      img.src = 'img/' + it.file;
      const cap = document.createElement('figcaption'); cap.textContent = it.caption || it.file;
      f.append(img, cap); $('gallery').appendChild(f);
    });
  }

  /* ---------------- footer ---------------- */
  function footer() {
    const m = DL.R.meta || {}, have = n => window[n] ? 'loaded' : 'not found';
    const cpN = BLD.reduce((s, b) => s + b.cfd_directions_deg.filter(d => window['CP_' + b.id + '_' + d]).length, 0);
    $('foot').innerHTML = `Data: response grid — ${DL.mock ? '<b>MOCK</b> (response_grid.js ' + (window.RESPONSE ? 'invalid' : 'not found') + ')' : 'response_grid.js' + (m.generated ? ', generated ' + m.generated : '')}
      · FEM modes — ${have('FEM')} · conditions — ${have('CONDITIONS')} · facade Cp meshes — ${cpN} of 6 · geometry — data/buildings.json.
      ${m.aero_source && m.aero_source[S.bid] ? ' · aerodynamic source for ' + S.bid + ': ' + m.aero_source[S.bid] : ''}
      ${Array.isArray(m.notes) && !DL.mock ? '<br>' + m.notes.map(n => String(n).replace(/</g, '&lt;')).join(' · ') : ''}`;
  }

  /* ---------------- tooltips ---------------- */
  function initTips() {
    const box = $('tipbox');
    document.addEventListener('mouseover', e => {
      const t = e.target.closest('[data-tip]'); if (!t) { box.hidden = true; return; }
      box.textContent = t.dataset.tip; box.hidden = false;
      const r = t.getBoundingClientRect(), w = Math.min(300, window.innerWidth - 16);
      box.style.left = Math.max(8, Math.min(r.left - 10, window.innerWidth - w - 8)) + 'px';
      const below = r.bottom + 8 + box.offsetHeight < window.innerHeight;
      box.style.top = (below ? r.bottom + 8 : r.top - box.offsetHeight - 8) + 'px';
    });
  }

  /* ---------------- update ---------------- */
  function update(full) {
    document.querySelectorAll('.bcard').forEach(x => x.classList.toggle('on', x.dataset.b === S.bid));
    windLabels(); scenarioLine(); kpis();
    chart3d(!full); chartSway(); chartProfile(); chartResp(); chartAir(); chartGround(); footer();
    if (full) gallery();
  }

  /* ---------------- init ---------------- */
  initBuildings(); S.dir = B().cfd_directions_deg[0]; buildControls(); initSlider(); banner(); initTips();
  $('respTabs').onclick = e => { const b = e.target.closest('button'); if (!b) return; S.tab = b.dataset.k; [...$('respTabs').children].forEach(x => x.classList.toggle('on', x === b)); chartResp(); };
  $('playBtn').onclick = () => { S.playing = !S.playing; $('playBtn').textContent = S.playing ? '❚❚ Pause' : '▶ Play'; startSway(); };
  $('themeBtn').onclick = () => {
    const cur = document.documentElement.getAttribute('data-theme') || (matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light');
    const nx = cur === 'dark' ? 'light' : 'dark'; document.documentElement.setAttribute('data-theme', nx);
    try { localStorage.setItem('wtb-theme', nx); } catch (e) { }
    update(false); chart3d(true);
  };
  const p = new URLSearchParams(location.search);
  if (p.get('b') && BLD.find(b => b.id === p.get('b'))) { S.bid = p.get('b'); S.dir = B().cfd_directions_deg[0]; buildControls(); }
  if (p.get('V')) { S.V = +p.get('V'); $('vSlider').value = S.V; }
  if (p.get('theme')) document.documentElement.setAttribute('data-theme', p.get('theme'));
  update(true);
})();
