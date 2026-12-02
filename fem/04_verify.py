#!/usr/bin/env python3
"""
fem/04_verify.py - verification of the FEM / response chain and the dashboard figures.

(a) OpenSees modal analysis of a uniform cantilever stick vs the analytical Euler-Bernoulli and
    St-Venant torsion solutions.
(b) Along-wind base moment of B50 (V_ref = 30 m/s, T3, A1, G1, 0 deg) vs EN 1991-1-4 (cs cd method,
    Annex B procedure 1, distributed peak velocity pressure) - plus the curve over V_ref.
(c) Time-domain check: multi-point along-wind turbulence (von Karman + Davenport coherence + width
    admittance, spectral representation, Shinozuka & Deodatis 1991) on the B50 G1 OpenSees model,
    Newmark transient with 1 % Rayleigh damping (f1x, f2x), vs the frequency-domain engine (same damping, no aero damping).
Figures -> dashboard/img/fem_*.png, manifest dashboard/img/fem_manifest.js, numbers -> data/fem_verification.json.
"""
import json, os, sys, math, importlib.util, time
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.signal import welch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import femlib as L

spec = importlib.util.spec_from_file_location('resp', os.path.join(os.path.dirname(os.path.abspath(__file__)), '03_response.py'))
RS = importlib.util.module_from_spec(spec); spec.loader.exec_module(RS)

C1, C2, C3, C4 = '#257de0', '#f47230', '#00b894', '#f2a600'
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
                     'grid.color': GRID, 'grid.linewidth': 0.8, 'axes.titleweight': 'bold', 'axes.titlesize': 11,
                     'legend.frameon': False, 'lines.linewidth': 2, 'savefig.dpi': 130, 'figure.dpi': 130})
VER = {}
IMGS = []


def save(fig, name, caption, bld='all'):
    fig.savefig(os.path.join(L.IMG, name), bbox_inches='tight', facecolor='white')
    plt.close(fig)
    IMGS.append(dict(file=name, caption=caption, building=bld))


# ======================================================================== (a) cantilever
def verify_cantilever():
    Lb, n, mbar, EI, GJ, r2 = 100.0, 50, 1.0e4, 1.0e12, 2.0e11, 25.0
    z = np.linspace(0, Lb, n + 1)
    m = np.full(n + 1, mbar*Lb/n); m[0] = 0; m[-1] /= 2
    d = dict(z=z, m=m, Iz=m*r2, EA=np.full(n, 1e15), EIx=np.full(n, EI), EIy=np.full(n, EI), GJ=np.full(n, GJ),
             scal=np.ones(n, bool))
    ops = L.build_ops(d)
    modes = L.run_modal(ops, d, nmodes=12)
    fx = [md['f'] for md in modes if md['type'] == 'x'][:3]
    ft = [md['f'] for md in modes if md['type'] == 't'][:2]
    bl = np.array([1.875104, 4.694091, 7.854757])
    fa = bl**2/(2*np.pi*Lb**2)*np.sqrt(EI/mbar)
    fta = np.array([(2*k - 1)/(4*Lb)*np.sqrt(GJ/(mbar*r2)) for k in (1, 2)])
    err_b = 100*(np.array(fx)/fa - 1); err_t = 100*(np.array(ft)/fta - 1)
    VER['a_cantilever'] = dict(L=Lb, n_el=n, f_bending_opensees=fx, f_bending_exact=fa.tolist(), err_bending_pct=err_b.tolist(),
                               f_torsion_opensees=ft, f_torsion_exact=fta.tolist(), err_torsion_pct=err_t.tolist())
    # mode shapes
    xi = z/Lb
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw=dict(width_ratios=[1.2, 1]))
    cols = [C1, C2, C3]
    k = 0
    for md in modes:
        if md['type'] != 'x' or k >= 3:
            continue
        b = bl[k]
        s = (np.cosh(b) + np.cos(b))/(np.sinh(b) + np.sin(b))
        ph = np.cosh(b*xi) - np.cos(b*xi) - s*(np.sinh(b*xi) - np.sin(b*xi))
        ph /= ph[-1]
        ax[0].plot(ph, z, color=cols[k], lw=2, label=f'exact mode {k + 1}')
        ax[0].plot(md['ux']/md['ux'][-1], z, 'o', ms=4, mfc='white', mec=cols[k], label=f'OpenSees mode {k + 1}')
        k += 1
    ax[0].set_xlabel('normalised mode shape'); ax[0].set_ylabel('height (m)')
    ax[0].set_title('(a) Uniform cantilever: bending mode shapes')
    ax[0].legend(fontsize=8, ncol=2, loc='upper left')
    lab = ['bend 1', 'bend 2', 'bend 3', 'tors 1', 'tors 2']
    errs = list(err_b) + list(err_t)
    ax[1].bar(lab, errs, color=[C1]*3 + [C2]*2, width=0.55)
    for i, e in enumerate(errs):
        ax[1].text(i, e + (0.02 if e >= 0 else -0.02), f'{e:+.2f} %', ha='center', va='bottom' if e >= 0 else 'top', fontsize=8, color=INK)
    ax[1].axhline(0, color=INK2, lw=0.8)
    ax[1].set_ylabel('frequency error vs exact (%)')
    ax[1].set_title('OpenSees (50 lumped-mass elements) vs analytical')
    save(fig, 'fem_verify_cantilever.png', 'Verification (a): OpenSees stick model of a uniform cantilever vs exact '
         'Euler-Bernoulli bending and St-Venant torsion frequencies (lumped-mass discretisation error only).')
    print('(a) bending err %', np.round(err_b, 3), ' torsion err %', np.round(err_t, 3))


# ======================================================================== (b) EN 1991-1-4
def en_moment(V, rho, B, fx, phi, Cd, b, h, z0, zmin):
    kr = 0.19*(z0/0.05)**0.07
    zs = 0.6*h
    vm = lambda z: kr*np.log(np.maximum(z, zmin)/z0)*V
    Iv = lambda z: 1/np.log(np.maximum(z, zmin)/z0)
    Lz = 300*(max(zs, zmin)/200)**(0.67 + 0.05*np.log(z0))
    me = (B.m/B.dz*phi**2).sum()/(phi**2).sum()                 # equivalent mass per unit length (EN F.4)
    ds = 2*np.pi*B.zeta
    da = Cd*rho*b*vm(zs)/(2*fx*me)
    dl = ds + da
    B2 = 1/(1 + 0.9*((b + h)/Lz)**0.63)
    fL = fx*Lz/vm(zs)
    SL = 6.8*fL/(1 + 10.2*fL)**(5/3)
    eh = 4.6*h/Lz*fL; eb = 4.6*b/Lz*fL
    Rf = lambda e: 1/e - (1 - np.exp(-2*e))/(2*e**2)
    R2 = np.pi**2/(2*dl)*SL*Rf(eh)*Rf(eb)
    nu = max(fx*np.sqrt(R2/(B2 + R2)), 0.08)
    kp = max(np.sqrt(2*np.log(nu*600)) + 0.6/np.sqrt(2*np.log(nu*600)), 3.0)
    cscd = (1 + 2*kp*Iv(zs)*np.sqrt(B2 + R2))/(1 + 7*Iv(zs))
    zz = np.linspace(0, h, 2001)
    qp = (1 + 7*Iv(zz))*0.5*rho*vm(zz)**2
    Mq = np.trapz(Cd*qp*b*zz, zz)
    Mmean = np.trapz(Cd*0.5*rho*vm(zz)**2*b*zz, zz)
    return dict(cscd=cscd, cs=(1 + 7*Iv(zs)*np.sqrt(B2))/(1 + 7*Iv(zs)), B2=B2, R2=R2, kp=kp, delta=dl, delta_a=da,
                M_peak_MNm=cscd*Mq/1e6, M_mean_MNm=Mmean/1e6, me=me)


def verify_en():
    R = json.load(open(os.path.join(L.DATA, 'response_grid.json')))
    ax_ = R['axes']; nG, nT, nD, nV = 3, 4, 2, len(ax_['V'])
    D = R['data']['B50']
    air = RS.air_table(); rho = air[0]['rho']
    B = RS.Building('B50')
    md = B.modes('G1')['x']
    bw, dd = B.geom(0)
    aero = RS.aero_profile(B, RS.load_aero('B50', 0), 0, bw)
    Vm_, _, _, _ = RS.wind(B.z, 0.3, 5.0, 30.0)
    w_ = Vm_**2*B.z*B.dz
    Cd = float((aero['Cd_z']*w_).sum()/w_.sum())      # moment-equivalent force coefficient (= Cd for literature)
    Vs = np.array(ax_['V'], float)
    en = [en_moment(V, rho, B, md['f'], md['phi'], Cd, 45.72, 182.88, 0.3, 5.0) for V in Vs]
    idx = lambda v: ((((0*nG + 0)*nT + 2)*nD + 0)*nV + v)
    fd_pk = np.array([D['My_peak'][idx(i)] for i in range(nV)])
    fd_mn = np.array([D['M_along_mean'][idx(i)] for i in range(nV)])
    i30 = ax_['V'].index(30)
    e30 = en[i30]
    ratio = fd_pk[i30]/e30['M_peak_MNm']
    VER['b_en1991'] = dict(case='B50 0 deg, V_ref 30, T3, A1 (rho %.4f), G1, cf %.3f (%s)' % (rho, Cd, aero['source']), EN=e30,
                           spectral_M_peak_MNm=float(fd_pk[i30]), spectral_M_mean_MNm=float(fd_mn[i30]),
                           ratio_spectral_over_EN=float(ratio),
                           curve=dict(V=Vs.tolist(), EN=[e['M_peak_MNm'] for e in en], spectral=fd_pk.tolist()))
    print('(b) EN cscd=%.3f M_EN=%.0f MNm  spectral %.0f MNm  ratio %.3f  (mean %.0f vs %.0f)' % (
        e30['cscd'], e30['M_peak_MNm'], fd_pk[i30], ratio, e30['M_mean_MNm'], fd_mn[i30]))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    sel = Vs <= 50
    ax[0].plot(Vs[sel], fd_pk[sel], color=C1, label='spectral engine: peak')
    ax[0].plot(Vs[sel], [e['M_peak_MNm'] for e, s in zip(en, sel) if s], color=C2, ls='--', label='EN 1991-1-4 cs·cd: peak')
    ax[0].plot(Vs[sel], fd_mn[sel], color=C3, label='mean (both methods)')
    ax[0].plot([30], [fd_pk[i30]], 'o', color=C1, ms=8, mec='white')
    ax[0].annotate(f'V_ref 30 m/s: ratio {ratio:.2f}', (30, fd_pk[i30]), xytext=(12, 700 + fd_pk[i30]*0.0),
                   fontsize=9, color=INK, arrowprops=dict(arrowstyle='-', color=INK2))
    ax[0].set_xlabel('V_ref (m/s)'); ax[0].set_ylabel('along-wind base moment (MNm)')
    ax[0].set_title('(b) B50 along-wind base moment, T3, A1, G1')
    ax[0].legend(fontsize=8, loc='upper left')
    labs = ['B²', 'R²', 'cs·cd', 'kp/3.5']
    ax[1].bar(labs, [e30['B2'], e30['R2'], e30['cscd'], e30['kp']/3.5], color=C2, width=0.5)
    for i, v in enumerate([e30['B2'], e30['R2'], e30['cscd'], e30['kp']/3.5]):
        ax[1].text(i, v + 0.02, f'{v:.3f}', ha='center', fontsize=8, color=INK)
    ax[1].set_title('EN 1991-1-4 Annex B factors at V_ref = 30 m/s')
    save(fig, 'fem_verify_en.png', 'Verification (b): B50 along-wind peak base moment from the spectral engine vs the '
         'EN 1991-1-4 structural-factor (cs·cd) method.', 'B50')


# ======================================================================== (c) time domain
def verify_time_domain(nreal=6, V=30.0, dt=0.1, T=600.0):
    import openseespy.opensees as ops
    bid = 'B50'
    B = RS.Building(bid)
    fem = B.fem; G = fem['ground']['G1']
    air = RS.air_table(); rho = air[0]['rho']
    tid, z0, zmin = RS.TERRAIN[2]
    bw, dd = B.geom(0)
    aero = RS.aero_profile(B, RS.load_aero(bid, 0), 0, bw)
    Cd = aero['Cd_z']
    # frequency-domain reference (same damping, no aerodynamic damping)
    res, _, _ = RS.run_building(bid, [rho], grounds=['G1'], terrains=[RS.TERRAIN[2]], Vs=[V], zeta=0.01,
                                aero_damping=False, verbose=False)
    g = lambda k: float(res[k][0, 0, 0, 0, 0])
    fd = dict(mean=g('u_top_mean'), sigB=g('u_al_sigB'), sigR=g('u_al_sigR'), peak=g('u_top_peak'),
              a_rms=g('a_al_rms'), a_peak=g('a_along_peak')/1000*9.81, gR=g('gR_al'))
    fd['sig'] = math.hypot(fd['sigB'], fd['sigR'])
    # model
    md = json.load(open(os.path.join(L.DATA, f'fem_model_{bid}.json')))
    defn = dict(z=np.array(md['z_nodes']), m=np.array(md['mass_kg_z']), Iz=np.array(md['I_kgm2_z']), EA=np.array(md['EA']),
                EIx=np.array(md['EIx']), EIy=np.array(md['EIy']), GJ=np.array(md['GJ']))
    fdn = G['foundation']; mr = fdn['raft_mass_kg']
    bm = (mr, mr*(fdn['raft_Ly_m']**2 + fdn['raft_t_m']**2)/12, mr*(fdn['raft_Lx_m']**2 + fdn['raft_t_m']**2)/12,
          mr*(fdn['raft_Lx_m']**2 + fdn['raft_Ly_m']**2)/12)
    # turbulence field (rho-scaled loads)
    z = B.z; n = B.n
    Vm, Iu, Lu, su = RS.wind(z, z0, zmin, V)
    PD = 0.5*rho*Vm**2*bw*Cd*B.dz
    A = 2*PD/Vm
    Nt = int(round(T/dt)); df = 1/T
    fk = np.arange(1, Nt//2)*df
    Su = su**2*RS.vk(fk[None, :], Lu[:, None], Vm[:, None])*RS.width_adm(fk[None, :], bw[:, None], Vm[:, None])
    absdz = np.abs(z[:, None] - z[None, :]); Vbar = 0.5*(Vm[:, None] + Vm[None, :])
    Hc = np.zeros((len(fk), n, n))
    for k, f in enumerate(fk):
        S = np.sqrt(np.outer(Su[:, k], Su[:, k]))*np.exp(-RS.CZ*f*absdz/Vbar)
        Hc[k] = np.linalg.cholesky(S + 1e-12*np.eye(n)*S.max())
    f2x = sorted([f for f, t in zip(G['freqs_Hz'], G['mode_types']) if t == 'x'])[1]
    rng = np.random.default_rng(20261202)
    itop = fem['i_occ'] + 1                                   # OpenSees node tag of the top occupied floor
    out = []
    t0 = time.time()
    for r in range(nreal):
        ph = rng.uniform(0, 2*np.pi, (len(fk), n))
        Bk = np.einsum('kim,km->ki', Hc, np.exp(1j*ph))*np.sqrt(2*df)      # (nf, n)
        spec_ = np.zeros((Nt, n), complex)
        spec_[1:Nt//2] = Bk
        u = np.real(np.fft.ifft(spec_, axis=0))*Nt                         # (Nt, n) periodic, period T
        F = PD[None, :] + A[None, :]*u
        F2 = np.vstack([F, F])                                             # 2 periods: first discarded
        ops_ = L.build_ops(defn, springs=G['springs'], base_mass=bm)
        lam = ops.eigen(12)
        # Rayleigh damping, 1 % at f1x and at the 2nd sway mode (OpenSees modalDamping + Linear algorithm drifted)
        w1 = 2*math.pi*G['modes'][0]['f']; w2 = 2*math.pi*f2x
        ops.rayleigh(0.01*2*w1*w2/(w1 + w2), 0.0, 0.0, 0.01*2/(w1 + w2))
        for i in range(n):
            ops.timeSeries('Path', 1000 + i, '-dt', dt, '-values', *F2[:, i].tolist())
            ops.pattern('Plain', 1000 + i, 1000 + i)
            ops.load(i + 2, 1.0, 0, 0, 0, 0, 0)
        ops.constraints('Transformation'); ops.numberer('RCM'); ops.system('BandGeneral')
        ops.test('NormDispIncr', 1e-10, 10); ops.algorithm('Linear'); ops.integrator('Newmark', 0.5, 0.25)
        ops.analysis('Transient')
        ux = np.zeros(2*Nt); ax_ = np.zeros(2*Nt)
        for s in range(2*Nt):
            ops.analyze(1, dt)
            ux[s] = ops.nodeDisp(itop, 1); ax_[s] = ops.nodeAccel(itop, 1)
        ux = ux[Nt:]; ax_ = ax_[Nt:]
        out.append(dict(mean=ux.mean(), std=ux.std(), max=ux.max(), a_rms=ax_.std(), a_max=np.abs(ax_).max(), ux=ux))
        print(f'   realisation {r + 1}/{nreal}: mean {ux.mean():.3f} std {ux.std():.4f} max {ux.max():.3f} a_rms {ax_.std()*1000/9.81:.2f} mg '
              f'({time.time() - t0:.0f} s)', flush=True)
    td = {k: float(np.mean([o[k] for o in out])) for k in ('mean', 'std', 'max', 'a_rms', 'a_max')}
    td['max_sd'] = float(np.std([o['max'] for o in out]))
    cmp_ = dict(mean=td['mean']/fd['mean'] - 1, sigma=td['std']/fd['sig'] - 1, peak=td['max']/fd['peak'] - 1,
                a_rms=td['a_rms']/fd['a_rms'] - 1, a_peak=td['a_max']/fd['a_peak'] - 1)
    VER['c_time_domain'] = dict(case=f'B50 G1 SSI model, 0 deg, V_ref {V}, T3, A1, zeta 1 % (no aero damping), '
                                     f'{nreal} x {T:.0f} s, dt {dt} s, Newmark avg. accel.',
                                frequency_domain=fd, time_domain=td, rel_diff=cmp_)
    print('(c) FD', {k: round(v, 4) for k, v in fd.items()})
    print('    TD', {k: round(v, 4) for k, v in td.items()})
    print('    rel diff', {k: round(100*v, 1) for k, v in cmp_.items()})
    # figure
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.4), gridspec_kw=dict(width_ratios=[1.4, 1]))
    tt = np.arange(Nt)*dt
    ax[0].plot(tt, out[0]['ux'], color=C1, lw=1.0, label='OpenSees time history (realisation 1)')
    ax[0].axhline(fd['mean'], color=C3, ls='-', lw=1.5, label=f"frequency domain mean {fd['mean']:.3f} m")
    ax[0].axhline(fd['peak'], color=C2, ls='--', lw=1.5, label=f"frequency domain peak {fd['peak']:.3f} m")
    ax[0].axhline(td['max'], color=INK2, ls=':', lw=1.5, label=f"time domain mean of {nreal} maxima {td['max']:.3f} m")
    ax[0].set_xlabel('time (s)'); ax[0].set_ylabel('along-wind top displacement (m)')
    ax[0].set_title(f'(c) B50 time-domain check, V_ref {V:.0f} m/s, T3, G1')
    ax[0].legend(fontsize=8, loc='lower right', ncol=2)
    ax[0].set_ylim(min(0, out[0]['ux'].min()) - 0.05, fd['peak']*1.35)
    labs = ['mean', 'σ (rms)', 'peak', 'σ accel.', 'peak accel.']
    tdv = [td['mean'], td['std'], td['max'], td['a_rms'], td['a_max']]
    fdv = [fd['mean'], fd['sig'], fd['peak'], fd['a_rms'], fd['a_peak']]
    ratio = [a/b for a, b in zip(tdv, fdv)]
    ax[1].bar(labs, ratio, color=C1, width=0.5)
    ax[1].axhline(1.0, color=INK2, lw=1)
    for i, v in enumerate(ratio):
        ax[1].text(i, v + 0.02, f'{v:.2f}', ha='center', fontsize=9, color=INK)
    ax[1].set_ylim(0, 1.35); ax[1].set_ylabel('time domain / frequency domain')
    ax[1].set_title('Ratio of statistics (1.0 = agreement)')
    save(fig, 'fem_verify_timedomain.png', 'Verification (c): synthetic multi-point turbulence on the OpenSees B50 model '
         '(Newmark transient) vs the frequency-domain engine.', 'B50')


# ======================================================================== figures from FEM / response data
def fig_modes():
    for bid in L.BIDS:
        fem = json.load(open(os.path.join(L.DATA, f'fem_{bid}.json')))
        z = np.array(fem['z_nodes'])
        fig, ax = plt.subplots(1, 3, figsize=(11, 5.2), sharey=True)
        for j, typ in enumerate('xyt'):
            for st, col, ls in (('FB', INK2, ':'), ('G1', C1, '-'), ('G3', C2, '--')):
                G = fem['fixed_base'] if st == 'FB' else fem['ground'][st]
                m = [mm for mm in G['modes'] if mm['type'] == typ][0]
                lab = {'FB': 'fixed base', 'G1': 'G1 normal', 'G3': 'G3 flooded'}[st]
                ax[j].plot(m['phi_z'], z, color=col, ls=ls, label=f"{lab}: {m['f']:.4f} Hz")
            ax[j].axhline(fem['z_occ'], color=GRID, lw=1)
            ax[j].set_title({'x': 'Mode 1x (sway x)', 'y': 'Mode 1y (sway y)', 't': 'Mode 1t (torsion)'}[typ])
            ax[j].set_xlabel('mode shape (1 at top occupied floor)')
            ax[j].legend(fontsize=8, loc='upper left')
        ax[0].set_ylabel('height (m)')
        fig.suptitle(f'{bid}: fundamental modes, fixed base vs soil-structure interaction', fontweight='bold', color=INK)
        save(fig, f'fem_{bid}_modes.png', f'{bid}: OpenSees stick-model fundamental mode shapes and frequencies, fixed base '
             f'and with SSI springs (G1 normal, G3 flooded).', bid)


def fig_ssi():
    shifts = {}
    for bid in L.BIDS:
        fem = json.load(open(os.path.join(L.DATA, f'fem_{bid}.json')))
        shifts[bid] = fem['ssi_freq_shift_pct']
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw=dict(width_ratios=[1, 1.2]))
        for st, col, ls in (('G1', C1, '-'), ('G2', C3, '-.'), ('G3', C2, '--')):
            p = fem['ground'][st]['profile']
            ax[0].plot(p['G_MPa'], p['z'], color=col, ls=ls, label=f'{st} G (wind strain)')
        p = fem['ground']['G1']['profile']
        ax[0].plot(p['Gmax_MPa'], p['z'], color=INK2, ls=':', lw=1.5, label='G1 Gmax = ρVs²')
        fd = fem['ground']['G1']['foundation']
        ax[0].axhline(fd['raft_depth_m'], color=INK2, lw=0.8)
        ax[0].text(ax[0].get_xlim()[1]*0.98, fd['raft_depth_m'], ' raft base', va='bottom', ha='right', fontsize=8, color=INK2)
        tip = fd['raft_depth_m'] + json.load(open(os.path.join(L.DATA, 'buildings.json')))['buildings'][L.BIDS.index(bid)]['foundation']['piles']['L_m']
        ax[0].axhline(tip, color=INK2, lw=0.8)
        ax[0].text(ax[0].get_xlim()[1]*0.98, tip, ' pile toe', va='bottom', ha='right', fontsize=8, color=INK2)
        ax[0].invert_yaxis(); ax[0].set_xlabel('shear modulus (MPa)'); ax[0].set_ylabel('depth (m)')
        ax[0].set_title('Soil shear modulus profile'); ax[0].legend(fontsize=8, loc='lower left')
        xs = np.arange(3); w = 0.25
        for k, (st, col) in enumerate((('G1', C1), ('G2', C3), ('G3', C2))):
            vals = [shifts[bid][st][t] for t in 'xyt']
            ax[1].bar(xs + (k - 1)*w, vals, w*0.92, color=col, label=st)
        ax[1].set_xticks(xs); ax[1].set_xticklabels(['f1x', 'f1y', 'ft'])
        ax[1].set_ylabel('frequency change vs fixed base (%)'); ax[1].axhline(0, color=INK2, lw=0.8)
        ax[1].set_title('SSI frequency shift'); ax[1].legend(fontsize=8, loc='lower right')
        fig.suptitle(f'{bid}: soil-structure interaction (piled raft)', fontweight='bold', color=INK)
        save(fig, f'fem_{bid}_ssi.png', f'{bid}: effective-stress-dependent shear modulus for G1/G2/G3 and the resulting '
             f'change of the fundamental frequencies.', bid)
    fig, ax = plt.subplots(figsize=(11, 4.4))
    xs = np.arange(len(L.BIDS)); w = 0.25
    for k, (st, col) in enumerate((('G1', C1), ('G2', C3), ('G3', C2))):
        v = [shifts[b][st]['x'] for b in L.BIDS]
        ax.bar(xs + (k - 1)*w, v, w*0.92, color=col, label={'G1': 'G1 normal', 'G2': 'G2 saturated', 'G3': 'G3 flooded'}[st])
        for x, vv in zip(xs + (k - 1)*w, v):
            ax.text(x, vv - 0.1, f'{vv:.1f}', ha='center', va='top', fontsize=8, color=INK)
    ax.set_xticks(xs); ax.set_xticklabels(['B50 (site S1)', 'B100 (site S1)', 'BK (site S2)'])
    ax.set_ylabel('change of f1x vs fixed base (%)'); ax.axhline(0, color=INK2, lw=0.8)
    ax.set_title('First sway frequency shift due to soil-structure interaction')
    ax.legend(fontsize=9, loc='lower left')
    save(fig, 'fem_ssi_shift.png', 'SSI shift of the first sway frequency for all buildings and ground states.')


def fig_response():
    R = json.load(open(os.path.join(L.DATA, 'response_grid.json')))
    ax_ = R['axes']; nG, nT, nV = 3, 4, len(ax_['V'])
    Vs = np.array(ax_['V'])
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    for bid, col in zip(L.BIDS, (C1, C2, C3)):
        nD = len(ax_['direction'][bid]); D = R['data'][bid]
        ii = [((((0*nG + 0)*nT + 2)*nD + 0)*nV + v) for v in range(nV)]
        a = np.array([D['a_comb_peak'][i] for i in ii]); u = np.array([D['u_top_peak'][i] for i in ii])
        H = R['meta']['top_occupied_z'][bid]
        ax[0].plot(Vs, a, color=col, label=bid); ax[1].plot(Vs, u/(H/500), color=col, label=bid)
    cl = R['meta']['comfort_limits']
    for v, lab in ((cl['residential_mg'], 'residential 15'), (cl['hotel_mg'], 'hotel 20'), (cl['office_mg'], 'office 25 milli-g (10-yr)')):
        ax[0].axhline(v, color=INK2, ls='--', lw=1); ax[0].text(10.5, v, lab, va='bottom', fontsize=8, color=INK2)
    ax[0].set_yscale('log'); ax[0].set_xlabel('V_ref (m/s)'); ax[0].set_ylabel('peak combined acceleration (milli-g)')
    ax[0].set_title('Top occupied floor acceleration (T3, A1, G1, 0°)'); ax[0].legend(fontsize=9, loc='lower right')
    ax[1].axhline(1.0, color=INK2, ls='--', lw=1); ax[1].text(10.5, 1.0, 'H/500', va='bottom', fontsize=8, color=INK2)
    ax[1].set_yscale('log'); ax[1].set_xlabel('V_ref (m/s)'); ax[1].set_ylabel('along-wind peak top displacement / (H/500)')
    ax[1].set_title('Top displacement vs drift limit (T3, A1, G1, 0°)'); ax[1].legend(fontsize=9, loc='lower right')
    save(fig, 'fem_response_curves.png', 'Spectral response vs reference wind speed for the three towers (aero source: '
         + ', '.join(f'{b} {s}' for b, s in R['meta']['aero_source'].items()) + ').')


if __name__ == '__main__':
    os.makedirs(L.IMG, exist_ok=True)
    verify_cantilever()
    verify_en()
    fig_modes(); fig_ssi(); fig_response()
    verify_time_domain(nreal=int(os.environ.get('NREAL', 6)))
    with open(os.path.join(L.DATA, 'fem_verification.json'), 'w') as f:
        json.dump(VER, f, indent=1, default=float)
    with open(os.path.join(L.IMG, 'fem_manifest.js'), 'w') as f:
        f.write('// AUTO-GENERATED by fem/04_verify.py\nwindow.IMG_FEM = ' + json.dumps(IMGS, indent=1) + ';\n')
    print('figures:', [i['file'] for i in IMGS])
