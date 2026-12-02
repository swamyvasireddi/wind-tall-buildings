import json
R = json.load(open('/mnt/d/wind_tall_buildings/data/response_grid.json'))
ax = R['axes']; nA, nG, nT, nV = len(ax['air']), len(ax['ground']), len(ax['terrain']), len(ax['V'])
print('aero_source', R['meta']['aero_source'])
for bid in list(R['data']):
    base = bid.split('@')[0]
    nD = len(ax['direction'][base])
    nulls = sum(v is None for k in R['keys'] for v in R['data'][bid][k])
    L = len(R['data'][bid]['rho'])
    print(bid, 'len', L, 'expected', nA*nG*nT*nD*nV, 'nulls', nulls)
    for g in [0, 2]:
        for d in range(nD):
            for V in (30, 50):
                a, t, v = 0, 2, ax['V'].index(V)
                i = ((((a*nG + g)*nT + t)*nD + d)*nV + v)
                D = R['data'][bid]
                print(f"  G{g+1} dir {ax['direction'][base][d]:>2} V{V}: VH={D['V_H'][i]} u_top={D['u_top_mean'][i]}/{D['u_top_peak'][i]} m v_top={D['v_top_peak'][i]} "
                      f"a_al={D['a_along_peak'][i]} a_ac={D['a_across_peak'][i]} a_t={D['a_tors_peak'][i]} a_comb={D['a_comb_peak'][i]} mg  "
                      f"Mx={D['Mx_peak'][i]} My={D['My_peak'][i]} MNm Fx={D['Fx_peak'][i]} kN drift={D['drift_max'][i]} lock={R['bool'][bid]['lockin'][i]} "
                      f"q={D['raft_qmax'][i]}/{D['raft_qmin'][i]} N={D['pile_Nmax'][i]}/{D['pile_Nmin'][i]} rot={D['rock_rot'][i]} "
                      f"chk d/c/u={R['checks'][bid]['drift'][i]}{R['checks'][bid]['comfort'][i]}{R['checks'][bid]['uplift'][i]} f={D['f1x'][i]},{D['f1y'][i]}")
