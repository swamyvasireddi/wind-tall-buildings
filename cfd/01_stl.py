#!/usr/bin/env python3
"""
01_stl.py - watertight STL of each building for every CFD direction.

Reads data/buildings.json (do not edit) and writes
  cfd/geometry/<BID>_bld.stl            building axes (theta = 0, no rotation)
  cfd/geometry/<BID>_<dir>.stl          CFD frame: building rotated by -dir so the wind blows to +x
  cfd/geometry/geometry_summary.json    rotation record + watertightness check per file

The solid is the exact union of the stacked tier prisms: vertical walls of each tier plus horizontal
step faces (lower polygon minus upper polygon, T-junctions removed), with the base extended
Z_BELOW m below ground so that the building cuts the ground plane cleanly in snappyHexMesh.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geom  # noqa: E402

Z_BELOW = -2.0
OUT = os.path.join(geom.ROOT, 'cfd', 'geometry')


def main():
    os.makedirs(OUT, exist_ok=True)
    B = geom.load_buildings()
    summary = {'convention': 'p_cfd = R(-theta) p_bld; F_bld = R(+theta) F_cfd; wind towards +x in CFD',
               'z_bottom_m': Z_BELOW, 'files': {}}
    for bid, b in B.items():
        vol_exact = sum(t['area_m2']*(t['z1'] - t['z0']) for t in b['tiers'])
        vol_exact += b['tiers'][0]['area_m2']*(-Z_BELOW)
        for theta in [None] + list(b['cfd_directions_deg']):
            th = 0.0 if theta is None else float(theta)
            V, F = geom.building_solid(b, z_bottom=Z_BELOW, theta_deg=th)
            chk = geom.check_watertight(V, F)
            name = f'{bid}_bld' if theta is None else f'{bid}_{int(th)}'
            path = os.path.join(OUT, name + '.stl')
            geom.write_stl(path, V, F, name='building')
            chk.update({'theta_deg': th, 'rotation_applied_deg': -th, 'volume_expected_m3': round(vol_exact, 1),
                        'bbox_min': V.min(0).round(3).tolist(), 'bbox_max': V.max(0).round(3).tolist()})
            summary['files'][name + '.stl'] = chk
            ok = chk['non_manifold_edges'] == 0 and chk['inconsistent_edges'] == 0 and chk['volume_m3'] > 0
            print(f'{name:10s} tris={chk["n_tri"]:5d} watertight={ok} vol={chk["volume_m3"]:.0f} '
                  f'(expected {vol_exact:.0f})')
            if not ok:
                raise SystemExit(f'{name}: STL not watertight: {chk}')
    with open(os.path.join(OUT, 'geometry_summary.json'), 'w') as f:
        json.dump(summary, f, indent=1)


if __name__ == '__main__':
    main()
