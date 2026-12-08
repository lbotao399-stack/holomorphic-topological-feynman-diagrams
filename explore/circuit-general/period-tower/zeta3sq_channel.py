"""Task 3: the zeta(3)^2 channel of K33+e.
(a) On the complete K33+e tables (q=3,4,5): zeta(3)^2 coefficient versus the star conditions
    sum_{e at v} alpha_e = q at a cubic vertex v (relation S: star -> triangle).
    v = 5 (the K33 vertex off the extra edge 01): S gives K5;   v in {2,3,4}: S gives K5-e + parallel pair.
    Both targets lie in Q+Q z3+Q z5 (three-constant theorem; prism duality), so z3^2 must vanish.
(b) The forest-finite-jets bare kernel (H=2, n=5, q=7, core K33+e): regenerate its scalar core numerator
    at one source point and test which star condition every core monomial satisfies.
usage: python3 zeta3sq_channel.py"""
import json
import os
import sys
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CG = os.path.abspath(os.path.join(HERE, '..'))
E = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 5), (3, 5), (4, 5)]


def star_vertices(edges, alpha, q, cubic):
    return [v for v in cubic if sum(a for e, a in zip(edges, alpha) if v in e) == q]


def part_a():
    out = {}
    for q in (3, 4, 5):
        d = json.load(open(os.path.join(CG, 'fiveloop', 'tables', 'K33+e_q%d.json' % q)))
        stats = {'orbits': 0, 'z3sq_nonzero': 0, 'star5': 0, 'star5_z3sq_nonzero': 0,
                 'star234': 0, 'star234_z3sq_nonzero': 0, 'no_star_z3sq_nonzero': 0, 'no_star': 0}
        for a, v in d['values']:
            stats['orbits'] += 1
            z = F(v.get('z3*z3', 0)) != 0
            stats['z3sq_nonzero'] += z
            s = star_vertices(E, a, q, (2, 3, 4, 5))
            if 5 in s:
                stats['star5'] += 1
                stats['star5_z3sq_nonzero'] += z
            if any(x in s for x in (2, 3, 4)):
                stats['star234'] += 1
                stats['star234_z3sq_nonzero'] += z
            if not s:
                stats['no_star'] += 1
                stats['no_star_z3sq_nonzero'] += z
        out[q] = stats
        print('q=%d' % q, stats, flush=True)
    return out


def part_b():
    sys.path.insert(0, os.path.join(CG, 'forest-finite-jets'))
    import source_family as sf
    t = time.time()
    values, rec = sf.exact_scalar_numerator(sf.sources_at(3, 1))
    core = [tuple(e) for e in rec['scalar_edges']]
    print('scalar core edges', core, 'monomials', len(values), '%.1fs' % (time.time() - t), flush=True)
    verts = sorted({x for e in core for x in e})
    deg = {v: sum(1 for e in core if v in e) for v in verts}
    cubic = [v for v in verts if deg[v] == 3]
    # identify the cubic vertex not adjacent to both degree-4 vertices' extra edge
    four = [v for v in verts if deg[v] == 4]
    off = [v for v in cubic if not any(set(e) == {v, w} for e in core for w in four)]
    q = 7
    cnt = {}
    for powers in values:
        alpha = [p + 1 for p in powers] if min(powers) >= 0 and sum(powers) == q * 5 - len(core) else list(powers)
        s = star_vertices(core, alpha, q, cubic)
        key = tuple(sorted(s))
        cnt[key] = cnt.get(key, 0) + 1
    print('degree-4 vertices', four, 'cubic', cubic, 'K33 vertex off the extra edge', off)
    print('star-vertex pattern of core monomials (alpha sum at vertex = q):', cnt)
    return {'core': core, 'monomials': len(values), 'cubic': cubic, 'off_vertex': off,
            'patterns': {str(k): v for k, v in cnt.items()}, 'example': [list(k) for k in list(values)[:3]]}


if __name__ == '__main__':
    a = part_a()
    b = part_b()
    json.dump({'tables': a, 'forest_finite_jets': b}, open(os.path.join(HERE, 'zeta3sq_channel.json'), 'w'),
              indent=1)
