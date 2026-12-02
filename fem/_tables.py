import json
D = '/mnt/d/wind_tall_buildings/data/'
print('| Building | nodes | mass (t) | mode | target (Hz) | model (Hz) | error (%) | f2/f1 | phi exponent |')
print('|---|---|---|---|---|---|---|---|---|')
for b in ['B50', 'B100', 'BK']:
    c = json.load(open(D + f'fem_model_{b}.json'))['calibration']
    hm = c['higher_modes']
    f2 = [m['f'] for m in hm if m['type'] == 'x'][1] / c['model_Hz']['x']
    for k in 'xyt':
        print(f"| {b} | {c['n_nodes']} | {c['total_mass_t']:.0f} | {k} | {c['target_Hz'][k]:.4f} | {c['model_Hz'][k]:.4f} | {c['error_pct'][k]:+.3f} | {f2:.2f} | {c['mode_shape_exponent_x']:.2f} |")
print()
print('| Building | state | WT (m) | G_sway / G_rock / G_side (MPa) | kx | ky | kz (GN/m) | krx | kry | kt (GN m/rad) | raft share kz / kr | f1x | f1y | ft (Hz) |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for b in ['B50', 'B100', 'BK']:
    F = json.load(open(D + f'fem_{b}.json'))
    fb = F['fixed_base']['modes']
    print(f"| {b} | fixed | - | - | - | - | - | - | - | - | - | {fb[0]['f']:.4f} | {fb[1]['f']:.4f} | {fb[2]['f']:.4f} |")
    for g in ['G1', 'G2', 'G3']:
        G = F['ground'][g]; s = G['springs']; so = G['soil']; fd = G['foundation']; m = G['modes']
        print(f"| {b} | {g} | {fd['water_table_m']:.1f}{' +1.5 flood' if fd['standing_water_m'] else ''} | {so['G_sway_MPa']:.0f} / {so['G_rock_MPa']:.0f} / {so['G_side_MPa']:.0f} | "
              f"{s['kx']/1e9:.1f} | {s['ky']/1e9:.1f} | {s['kz']/1e9:.1f} | {s['krx']/1e9:.3g} | {s['kry']/1e9:.3g} | {s['kt']/1e9:.3g} | "
              f"{G['raft_load_share']['kz']:.2f} / {G['raft_load_share']['kry']:.2f} | {m[0]['f']:.4f} ({F['ssi_freq_shift_pct'][g]['x']:+.1f}%) | "
              f"{m[1]['f']:.4f} ({F['ssi_freq_shift_pct'][g]['y']:+.1f}%) | {m[2]['f']:.4f} ({F['ssi_freq_shift_pct'][g]['t']:+.1f}%) |")
    G = F['ground']['G1']
    print(f"  {b} single pile G1: Kv {G['single_pile']['Kv']/1e9:.2f} GN/m Kh {G['single_pile']['Kh']/1e9:.3f} GN/m, n={G['foundation']['n_piles']}, "
          f"raft A={G['foundation']['raft_area_m2']:.0f}, dashpots(G1) " + ', '.join(f"{k}={v:.3g}" for k, v in G['dashpots_doc'].items()))
