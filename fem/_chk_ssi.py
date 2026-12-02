import json
for b in ['B50','B100','BK']:
    d=json.load(open(f'../data/fem_{b}.json'))
    for G in ['G1','G3']:
        g=d['ground'][G]
        print(b,G, {k:round(v,1) for k,v in g['soil'].items()}, 'pile Kv %.3g Kh %.3g'%(g['single_pile']['Kv'],g['single_pile']['Kh']))
        for k in ['kx','kz','krx','kry','kt']:
            print('  ',k,'raft %.3g pile %.3g comb %.3g share %.2f'%(g['springs_raft_only'][k],g['springs_pile_group'][k],g['springs'][k],g['raft_load_share'][k]))
    print(' shifts', {G:{k:round(v,2) for k,v in s.items()} for G,s in d['ssi_freq_shift_pct'].items()})
