import json, numpy as np
R = json.load(open('/mnt/d/wind_tall_buildings/data/response_grid.json'))
ax = R['axes']; nG, nT, nV = 3, 4, len(ax['V']); V = np.array(ax['V'])
lim = R['meta']['comfort_limits']
for b in ['B50', 'B100', 'BK']:
    nD = 2; D = R['data'][b]
    ix = lambda a, g, t, d, v: ((((a*nG + g)*nT + t)*nD + d)*nV + v)
    ac = np.array([D['a_comb_peak'][ix(0, 0, 2, 0, v)] for v in range(nV)])
    ut = np.array([D['u_top_peak'][ix(0, 0, 2, 0, v)] for v in range(nV)])
    H = R['meta']['top_occupied_z'][b]
    L = lim[lim['occupancy'][b] + '_mg']
    v30 = list(V).index(30)
    print(b, 'limit', L, 'a_comb>limit from V', V[np.argmax(ac > L)], ' H/500 reached at V', V[np.argmax(ut > H/500)],
          ' qmin G1/G3 @30:', D['raft_qmin'][ix(0, 0, 2, 0, v30)], D['raft_qmin'][ix(0, 2, 2, 0, v30)],
          ' My A3/A6:', D['My_peak'][ix(2, 0, 2, 0, v30)], D['My_peak'][ix(5, 0, 2, 0, v30)],
          ' uplift G1/G3:', R['checks'][b]['uplift'][ix(0, 0, 2, 0, v30)], R['checks'][b]['uplift'][ix(0, 2, 2, 0, v30)])
print(json.dumps({k: v for k, v in lim.items() if k != 'iso10137_1yr'}))
print([ (a['direction'], a['unsteady']) for b in R['meta']['aero_detail'] for a in R['meta']['aero_detail'][b]])
