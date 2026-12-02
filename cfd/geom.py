"""
Shared geometry helpers for the CFD workflow (wind_tall_buildings/cfd).

* load_buildings()          -> dict id -> building record from data/buildings.json
* building_solid(b)         -> (V, F) watertight triangulated solid made of the stacked tier prisms
                               (exact union: step faces = lower polygon minus upper polygon)
* rot(theta_deg)            -> 2x2 rotation matrix (anticlockwise)
* projected_width(poly, theta) -> width of a plan polygon normal to a wind blowing towards
                               direction theta (building axes, anticlockwise from +x)

Convention (DESIGN_BASIS sec. 3): wind direction theta rotates the wind anticlockwise in building
axes. In the CFD case the wind always blows towards +x, so the building is rotated by -theta:
    p_cfd = R(-theta) p_bld ,   p_bld = R(+theta) p_cfd ,   F_bld = R(+theta) F_cfd.
"""
import json
import math
import os

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))


def load_buildings():
    with open(os.path.join(ROOT, 'data', 'buildings.json')) as f:
        d = json.load(f)
    return {b['id']: b for b in d['buildings']}


def rot(theta_deg):
    t = math.radians(theta_deg)
    return np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])


def projected_width(poly, theta_deg):
    """Width of polygon normal to wind blowing towards theta (building axes)."""
    P = np.asarray(poly, float)
    t = math.radians(theta_deg)
    n = np.array([-math.sin(t), math.cos(t)])     # across-wind unit vector
    s = P @ n
    return float(s.max() - s.min())


def tier_at(b, z):
    for t in b['tiers']:
        if t['z0'] <= z <= t['z1']:
            return t
    return None


def frontal_width_band(b, theta_deg, za, zb):
    """Mean projected width over a height band [za, zb] (area-weighted over tiers)."""
    A = 0.0
    for t in b['tiers']:
        lo, hi = max(za, t['z0']), min(zb, t['z1'])
        if hi > lo:
            A += projected_width(t['polygon'], theta_deg)*(hi - lo)
    return A/(zb - za)


def frontal_area(b, theta_deg):
    return sum(projected_width(t['polygon'], theta_deg)*(t['z1'] - t['z0']) for t in b['tiers'])


# --------------------------------------------------------------------------- 2-D polygon tools
EPS = 1e-6


def signed_area(P):
    P = np.asarray(P, float)
    x, y = P[:, 0], P[:, 1]
    return 0.5*float(np.sum(x*np.roll(y, -1) - np.roll(x, -1)*y))


def ccw(P):
    P = [tuple(map(float, p)) for p in P]
    return P if signed_area(P) > 0 else P[::-1]


def _on_segment(p, a, b, tol=1e-6):
    """True if p lies strictly inside segment a-b."""
    ax, ay = a; bx, by = b; px, py = p
    dx, dy = bx - ax, by - ay
    L2 = dx*dx + dy*dy
    if L2 < tol*tol:
        return False
    t = ((px - ax)*dx + (py - ay)*dy)/L2
    if t <= tol or t >= 1 - tol:
        return False
    cx, cy = ax + t*dx, ay + t*dy
    return (px - cx)**2 + (py - cy)**2 < (2e-2)**2


def split_edges(P, pts):
    """Insert every point of pts lying in the interior of an edge of closed polygon P."""
    out = []
    n = len(P)
    for i in range(n):
        a, b = P[i], P[(i + 1) % n]
        out.append(a)
        ins = [p for p in pts if _on_segment(p, a, b)]
        ins.sort(key=lambda p: (p[0] - a[0])**2 + (p[1] - a[1])**2)
        for p in ins:
            if p != out[-1]:
                out.append(p)
    return out


def point_in_poly(p, P):
    x, y = p
    inside = False
    n = len(P)
    for i in range(n):
        x1, y1 = P[i]; x2, y2 = P[(i + 1) % n]
        if (y1 > y) != (y2 > y):
            xi = x1 + (y - y1)*(x2 - x1)/(y2 - y1)
            if xi > x:
                inside = not inside
    return inside


def _key(p):
    return (round(p[0], 6), round(p[1], 6))


def region_difference(A, B):
    """Loops bounding A - B for B inside A (touching allowed). A, B lists of (x,y) CCW or None.
    Returns list of loops (CCW outer / CW holes) built from the split edges."""
    if not A:
        return []
    if not B:
        return [list(A)]
    directed = {}
    n = len(A)
    for i in range(n):
        directed[(_key(A[i]), _key(A[(i + 1) % n]))] = 1
    m = len(B)
    for i in range(m):
        e = (_key(B[(i + 1) % m]), _key(B[i]))           # reversed B edge
        rev = (e[1], e[0])
        if rev in directed:                                # shared boundary -> cancels
            del directed[rev]
        else:
            directed[e] = 1
    out_edges = {}
    for (u, v) in directed:
        out_edges.setdefault(u, []).append(v)
    loops = []
    used = set()
    for (u0, v0) in list(directed):
        if (u0, v0) in used:
            continue
        loop = [u0]
        u, v = u0, v0
        used.add((u, v))
        while v != u0:
            loop.append(v)
            cands = [w for w in out_edges[v] if (v, w) not in used]
            if not cands:
                raise RuntimeError('open loop in region_difference')
            if len(cands) > 1:                             # pinch vertex: take sharpest left turn
                din = math.atan2(v[1] - u[1], v[0] - u[0])
                def turn(w):
                    a = math.atan2(w[1] - v[1], w[0] - v[0]) - din
                    return (a + math.pi) % (2*math.pi)
                cands.sort(key=turn, reverse=True)
            w = cands[0]
            used.add((v, w))
            u, v = v, w
        if abs(signed_area(loop)) > 1e-6:
            loops.append(loop)
    return loops


def _cross(o, a, b):
    return (a[0] - o[0])*(b[1] - o[1]) - (a[1] - o[1])*(b[0] - o[0])


def _pt_in_tri(p, a, b, c):
    d1, d2, d3 = _cross(a, b, p), _cross(b, c, p), _cross(c, a, p)
    return d1 > EPS and d2 > EPS and d3 > EPS


def _seg_intersect(p1, p2, p3, p4):
    """Proper intersection (interiors) of segments p1p2 and p3p4."""
    d1, d2 = _cross(p3, p4, p1), _cross(p3, p4, p2)
    d3, d4 = _cross(p1, p2, p3), _cross(p1, p2, p4)
    return ((d1 > EPS and d2 < -EPS) or (d1 < -EPS and d2 > EPS)) and \
           ((d3 > EPS and d4 < -EPS) or (d3 < -EPS and d4 > EPS))


def bridge_holes(outer, holes):
    """Merge CW holes into CCW outer polygon with zero-width bridges (Eberly)."""
    poly = list(outer)
    holes = sorted(holes, key=lambda h: -max(p[0] for p in h))
    for h in holes:
        hi = max(range(len(h)), key=lambda i: h[i][0])
        hp = h[hi]
        allsegs = [(poly[i], poly[(i + 1) % len(poly)]) for i in range(len(poly))]
        for hh in holes:
            allsegs += [(hh[i], hh[(i + 1) % len(hh)]) for i in range(len(hh))]
        best = None
        for j, op in enumerate(poly):
            d = (op[0] - hp[0])**2 + (op[1] - hp[1])**2
            if best is not None and d >= best[0]:
                continue
            if any(_seg_intersect(hp, op, s0, s1) for s0, s1 in allsegs):
                continue
            best = (d, j)
        j = best[1]
        hr = h[hi:] + h[:hi]
        poly = poly[:j + 1] + hr + [hr[0], poly[j]] + poly[j + 1:]
    return poly


def ear_clip(P):
    """Ear clipping of a simple CCW polygon (collinear vertices and bridge duplicates allowed).
    Returns triangles as index triples into P."""
    idx = list(range(len(P)))
    tris = []
    guard = 0
    while len(idx) > 3 and guard < 100000:
        guard += 1
        n = len(idx)
        clipped = False
        for k in range(n):
            i0, i1, i2 = idx[(k - 1) % n], idx[k], idx[(k + 1) % n]
            a, b, c = P[i0], P[i1], P[i2]
            if _cross(a, b, c) <= EPS:
                continue
            ok = True
            for j in idx:
                if j in (i0, i1, i2):
                    continue
                q = P[j]
                if q == a or q == b or q == c:
                    continue
                if _pt_in_tri(q, a, b, c):
                    ok = False
                    break
            if ok:
                tris.append((i0, i1, i2))
                del idx[k]
                clipped = True
                break
        if not clipped:
            # only degenerate (collinear) vertices left
            break
    if len(idx) == 3 and _cross(P[idx[0]], P[idx[1]], P[idx[2]]) > EPS:
        tris.append(tuple(idx))
    return tris


def triangulate_loops(loops):
    """Triangulate a set of loops (outer CCW + holes CW). Returns list of 2D triangles (pts)."""
    outers = [l for l in loops if signed_area(l) > 0]
    holes = [l for l in loops if signed_area(l) < 0]
    tri2d = []
    for o in outers:
        hs = [h for h in holes if point_in_poly(h[0], o)]
        P = bridge_holes(o, hs) if hs else o
        for (i, j, k) in ear_clip(P):
            tri2d.append((P[i], P[j], P[k]))
    return tri2d


# --------------------------------------------------------------------------- 3-D solid
def building_solid(b, z_bottom=None, theta_deg=0.0):
    """Watertight triangulated solid of the tier stack, rotated by -theta (CFD frame).
    z_bottom: extend the base below ground (avoids coincident faces with the ground)."""
    tiers = sorted(b['tiers'], key=lambda t: t['z0'])
    polys = [ccw(t['polygon']) for t in tiers]
    zl = [tiers[0]['z0'] if z_bottom is None else z_bottom] + [t['z1'] for t in tiers]
    # levels: level k sits between tier k-1 (below) and tier k (above)
    nlev = len(tiers) + 1
    lev_pts = []
    for k in range(nlev):
        A = polys[k - 1] if k >= 1 else []
        B = polys[k] if k < len(polys) else []
        lev_pts.append(list(A) + list(B))
    for k in range(len(polys) - 1):                       # nesting check
        for p in polys[k + 1]:
            if not (point_in_poly(p, polys[k]) or any(_on_segment(p, polys[k][i], polys[k][(i + 1) % len(polys[k])])
                                                    or p == polys[k][i] for i in range(len(polys[k])))):
                raise ValueError(f'{b["id"]}: tier {k+1} not nested in tier {k}')
    verts = {}
    V = []
    F = []

    def vid(x, y, z):
        key = (round(x, 6), round(y, 6), round(z, 6))
        if key not in verts:
            verts[key] = len(V)
            V.append(key)
        return verts[key]

    # horizontal faces
    for k in range(nlev):
        z = zl[k]
        pts = [tuple(p) for p in lev_pts[k]]
        A = split_edges(polys[k - 1], pts) if k >= 1 else []
        B = split_edges(polys[k], pts) if k < len(polys) else []
        A = [_key(p) for p in A]; B = [_key(p) for p in B]
        up = region_difference(A, B)                     # faces with normal +z (top of lower tier)
        # faces with normal -z: only the base (tiers are nested, upper inside lower - checked above)
        down = [list(B)] if (B and not A) else []
        for tri in triangulate_loops(up):
            F.append([vid(p[0], p[1], z) for p in tri])
        for tri in triangulate_loops(down):
            F.append([vid(p[0], p[1], z) for p in tri][::-1])
    # walls
    for k, P in enumerate(polys):
        za, zb = zl[k], zl[k + 1]
        bot = split_edges(P, [tuple(p) for p in lev_pts[k]])
        top = split_edges(P, [tuple(p) for p in lev_pts[k + 1]])
        n = len(P)
        for i in range(n):
            a, c = P[i], P[(i + 1) % n]
            L = math.hypot(c[0] - a[0], c[1] - a[1])

            def chain(S):
                # points of split polygon S lying on edge a-c (inclusive), ordered by t
                ch = []
                for p in S:
                    if p == a or p == c or _on_segment(p, a, c):
                        t = ((p[0] - a[0])*(c[0] - a[0]) + (p[1] - a[1])*(c[1] - a[1]))/L**2
                        ch.append((t, _key(p)))
                ch = sorted(set(ch))
                return [q for _, q in ch]
            cb, ct = chain(bot), chain(top)
            # strip triangulation between bottom chain (z=za) and top chain (z=zb)
            ib, it = 0, 0
            while ib < len(cb) - 1 or it < len(ct) - 1:
                tb = ((cb[ib + 1][0] - a[0])*(c[0] - a[0]) + (cb[ib + 1][1] - a[1])*(c[1] - a[1]))/L**2 \
                    if ib < len(cb) - 1 else 9
                tt = ((ct[it + 1][0] - a[0])*(c[0] - a[0]) + (ct[it + 1][1] - a[1])*(c[1] - a[1]))/L**2 \
                    if it < len(ct) - 1 else 9
                if tb <= tt:
                    F.append([vid(*cb[ib], za), vid(*cb[ib + 1], za), vid(*ct[it], zb)])
                    ib += 1
                else:
                    F.append([vid(*cb[ib], za), vid(*ct[it + 1], zb), vid(*ct[it], zb)])
                    it += 1
    V = np.array(V, float)
    F = np.array(F, int)
    if theta_deg:
        R = rot(-theta_deg)
        V[:, :2] = V[:, :2] @ R.T
    return V, F


def check_watertight(V, F):
    from collections import Counter
    und = Counter()
    dire = Counter()
    for f in F:
        for i in range(3):
            a, b = int(f[i]), int(f[(i + 1) % 3])
            und[(min(a, b), max(a, b))] += 1
            dire[(a, b)] += 1
    bad_und = sum(1 for v in und.values() if v != 2)
    bad_dir = sum(1 for v in dire.values() if v != 1)
    # signed volume
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    vol = float(np.sum(np.einsum('ij,ij->i', a, np.cross(b, c)))/6.0)
    tri_area = 0.5*np.linalg.norm(np.cross(b - a, c - a), axis=1)
    return {'non_manifold_edges': bad_und, 'inconsistent_edges': bad_dir, 'volume_m3': vol,
            'min_tri_area': float(tri_area.min()), 'n_tri': int(len(F))}


def write_stl(path, V, F, name='building'):
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    n = np.cross(b - a, c - a)
    n /= np.maximum(np.linalg.norm(n, axis=1)[:, None], 1e-30)
    with open(path, 'w') as f:
        f.write(f'solid {name}\n')
        for k in range(len(F)):
            f.write(f'  facet normal {n[k,0]:.6e} {n[k,1]:.6e} {n[k,2]:.6e}\n    outer loop\n')
            for p in (a[k], b[k], c[k]):
                f.write(f'      vertex {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n')
            f.write('    endloop\n  endfacet\n')
        f.write(f'endsolid {name}\n')
