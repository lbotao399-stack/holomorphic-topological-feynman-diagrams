"""Independent first-current rank check using incidence, five chords and resultants.

Run without options for all 22 graphs. --available skips unfinished tensors.
Optional --compare PATH checks the producer's period_rank.json after solving.
No solver, scalar table, Groebner basis or producer rank routine is imported.
"""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import sympy as sp

BASE = Path(__file__).resolve().parents[2] / 'explore/circuit-general'
STAR = BASE / 'bulk3-star'
CENSUS = json.loads((BASE / 'fiveloop/enum_d3.json').read_text())['bulk3']
GRAPHS = (78, 83, 85, 94, 99, 104, 110, 114, 119, 125, 128, 132, 137,
          145, 147, 153, 218, 242, 243, 317, 318, 319)
FRAME = ((1, 2, 3), (1, 3, 2), (2, 1, 3))
X = x, y, z = sp.symbols("x y z")


def check(condition, why):
    if not condition:
        raise ArithmeticError(str(why))


def terminal(original, route):
    # Suppress all sourced vertices, then perform unsourced stars.
    edges = [tuple(e) for e in original['edges']]
    sourced = set(original['S0'])
    check(sourced == {8, 9, 10, 11} and len(edges) == 16, 'source support')
    check(len(set(route)) == len(route) and not set(route) & sourced, 'star list')
    check(all(not (set(e) & set(route) and set(e) & sourced) and
              len(set(e) & set(route)) <= 1 for e in edges), 'star touches marked chain or star')
    for v in list(sorted(sourced)) + route:
        nb = [a+b-v for a, b in edges if v in (a, b)]
        check(len(nb) == len(set(nb)) == (2 if v in sourced else 3), 'valence')
        edges = [e for e in edges if v not in e] + list(combinations(nb, 2))
    edges = {frozenset(e) for e in edges}
    deg = sorted(sum(u in e for e in edges) for u in set().union(*edges))
    # For either wheel the simple rim has four or five vertices, all of degree two.
    return {(3, 3, 3, 3, 4): 'W4', (3, 3, 3, 3, 3, 5): 'W5',
            (3, 3, 4, 4, 4): 'dual prism', (4,)*5: 'K5'}[tuple(deg)]


def primitive(poly):
    p = sp.Poly(poly, *X, domain=sp.QQ)
    prim = p.clear_denoms(convert=True)[1].primitive()[1]
    return prim.as_expr() * sp.sign(prim.LC())


def span(forms, k):
    mons = [x**a*y**b*z**(k-a-b) for a in range(k, -1, -1) for b in range(k-a, -1, -1)]
    rows = []
    for f in forms:
        p = sp.Poly(f, *X)
        if not p.is_zero:
            check(p.is_homogeneous and p.total_degree() == k, 'minor degree')
            rows.append([p.coeff_monomial(m) for m in mons])
    check(rows, 'all minors vanish identically')
    reduced, pivots = sp.Matrix(rows).rref()
    return [primitive(f) for f in reduced[:len(pivots), :]*sp.Matrix(mons)]


def roots(f, t, diagnostics):
    p = sp.Poly(f, t, domain=sp.QQ).clear_denoms(convert=True)[1].primitive()[1]
    check(not p.is_zero, 'unexpected zero eliminant')
    if p.degree() == 0:
        return []
    if p.eval(0) == 0:
        residual = sp.exquo(p.as_expr(), t**min(a for (a,) in p.monoms()), t)
        return [0] + roots(residual, t, diagnostics)
    # Both the leading coefficient and every evaluation must stay nonzero.
    for q in sp.primerange(2, 102):
        if p.LC() % q and all(p.eval(j) % q for j in range(q)):
            diagnostics.append([p.degree(), int(q)])
            return []
    return sorted(p.ground_roots())


def points(forms, diagnostics):
    """After removing common curves, return every remaining rational point."""
    if any(not f.free_symbols for f in forms):
        return set()
    affine = [f.subs(x, 1) for f in forms]
    # Eliminate y. A single nonzero resultant suffices to restrict z.
    # Taking gcd with the other resultants usually removes spurious roots.
    eliminant = sp.gcd_list([f for f in affine if not f.has(y)])
    if eliminant == 0:
        first = affine[0]
        eliminant = sp.gcd_list([sp.resultant(first, f, y) for f in affine[1:]])
        if eliminant == 0:
            # Each distinct y-factor of first forbids at most len(affine)-2
            # parameters in this pencil, since no factor divides all forms.
            for t in range(1+sp.degree(first, y)*len(affine)):
                g = sum(f*t**j for j, f in enumerate(affine[1:]))
                eliminant = sp.resultant(first, g, y)
                if eliminant != 0:
                    break
    candidates = set()
    for c in roots(eliminant, z, diagnostics):
        g = sp.gcd_list([f.subs(z, c) for f in affine])
        candidates.update((1, b, c) for b in roots(g, y, diagnostics))
    g = sp.gcd_list([f.subs({x: 0, y: 1}) for f in forms])
    candidates.update((0, 1, c) for c in roots(g, z, diagnostics))
    candidates.add((0, 0, 1))
    result = set()
    for pt in candidates:
        if all(f.subs(dict(zip(X, pt))) == 0 for f in forms):
            scale = lcm(*(int(sp.denom(t)) for t in pt))
            result.add(tuple(int(t*scale) for t in pt))
    return result


def classification(matrix, bare_rank):
    # The bare direction contributes one rank everywhere if it is nonzero.
    loci, tests, spaces = {}, [], {}
    for k in range(matrix.cols, 0, -1):
        forms = span((matrix.extract(a, b).det(method='domain-ge')
                      for a in combinations(range(matrix.rows), k)
                      for b in combinations(range(matrix.cols), k)), k)
        threshold = k + bare_rank
        spaces[threshold] = forms
        common = primitive(sp.gcd_list(forms))
        curves = [primitive(f) for f, _ in sp.factor_list(common)[1]]
        residual = [sp.exquo(f, common, *X, domain=sp.QQ) for f in forms]
        pts = points(residual, tests)
        pts = [p for p in pts if common.subs(dict(zip(X, p))) != 0]
        if not curves and not pts:
            break
        loci[threshold] = dict(curves=sorted(map(str, curves)), points=sorted(pts))
    if bare_rank:
        spaces[1] = [sp.Integer(1)]
    return loci, tests, spaces


def curves_of_maximal_minors(forms, slices):
    tests = []
    for f, _ in sp.factor_list(sp.gcd_list(forms))[1]:
        f = primitive(f)
        if sp.total_degree(f) == 1:
            # Any two independent columns on the line span its full vector
            # plane. Therefore the jointly available first rows are these.
            basis = sp.Matrix([[f.coeff(t) for t in X]]).nullspace()
            stack = sp.Matrix.vstack(*(sum((a*m for a, m in zip(v, slices)),
                                          sp.zeros(*slices[0].shape)) for v in basis))
            tests.append(dict(line=str(f), combined_rank=stack.rank()))
        elif sp.total_degree(f) == 2:
            det = sp.hessian(f, X).det()
            check(det != 0, 'degenerate conic')
            tests.append(dict(conic_hessian=str(det)))
    return tests


def check_claims(i, loci, curves):
    """Compare the derived rational sets against the review's stated loci."""
    conic = (844181044882929603*x*x + 1094042894183184810*x*y - 229573171013940825*x*z
             + 60549265175141100*y*y + 887100832070401160*y*z)

    def locus(f=None, *pts):
        return dict(curves=[] if f is None else [str(f)], points=list(pts))

    expected = {
        110: {4: locus(2*x+y+z), 3: locus(None, (0, 1, -1))},
        125: {4: locus(2*x+y+z, (1, 0, 0)), 3: locus(None, (1, 0, 0))},
        128: {3: locus(None, (0, 1, -1), (27869530, -18594617, 18594617))},
        137: {4: locus(y+z, (1, -1, -1))},
        218: {3: locus(conic)},
        242: {3: locus(None, (1, -1, 0))},
        243: {3: locus(x+y+2*z, (0, 0, 1)), 2: locus(None, (1, -1, 0), (1, 1, -1))},
    }
    check(loci == expected.get(i, {}), ('unexpected rank locus', i, loci))
    if i in (110, 125, 137, 243):
        check(curves[0]['combined_rank'] == (2 if i == 243 else 4), ('mixed line rank', i))
    if i == 218:
        check(int(curves[0]['conic_hessian']) == -1780648964292855671120776437201131708573095969312308600,
              'conic determinant')


def field_rank(rows, p):
    pivots = {}
    for row in rows:
        r = list(row)
        for j in range(len(r)):
            if r[j] % p:
                if j not in pivots:
                    scale = pow(r[j], -1, p)
                    pivots[j] = [v*scale % p for v in r]
                    break
                r = [(a-r[j]*b) % p for a, b in zip(r, pivots[j])]
    return len(pivots)


def compare(cert, digest, data, bare, chords, spaces):
    d = bare.cols
    check(cert['input_sha256'] == digest and cert['weights'] == [0, 3, 5, 7][:d], 'input')
    witness = (data[0]+2*data[1]+3*data[2])[cert['edges'], :]
    check(witness.det() == sp.Rational(cert['determinant']) != 0, 'basis determinant')
    if 'prime' in cert:
        p = cert['prime']
        check(sp.isprime(p) and cert['full_rank_points'] == 1+p+p*p, 'projective size')
        def mod(t):
            return int(t.p)*pow(int(t.q), -1, p) % p
        raw = [[list(map(mod, r)) for r in m.tolist()] for m in data]
        const = [list(map(mod, bare))] if any(bare) else []
        for pt in [(1, a, b) for a in range(p) for b in range(p)] + [
                (0, 1, a) for a in range(p)] + [(0, 0, 1)]:
            rows = [[sum(v*m[e][j] for v, m in zip(pt, raw)) for j in range(d)]
                    for e in chords]
            check(field_rank(rows+const, p) == d, ('prime test', p, pt))
        return
    for record in cert['rank_loci']:
        k = record['rank_below']
        # Undo the bare quotient. All three linear multiples of its row
        # occur by incidence, so the original k-minors have exactly this span.
        basis = spaces[k]
        if any(bare):
            basis = span((v*f for v in X for f in basis), k)
        check(record['dimension'] == len(basis), ('minor dimension', k))
        if 'forms' in record:
            check(span([sp.sympify(f) for f in record['forms']], k) == basis,
                  ('different minor equations', k))
        else:
            check(record['all_degree_k_monomials'] and len(basis) == (k+2)*(k+1)//2,
                  'incomplete system')


def verify(i, graph, digest, cert):
    row = CENSUS[i]
    check(graph['index'] == i and graph['original'] == row, 'census')
    core = terminal(row, graph['star_order'])
    names = ['1', 'z3', 'z5'] + (['z7'] if core == 'W5' else [])
    def coeffs(entry):
        check(set(entry) <= set(names), 'period outside upper bound')
        return [sp.Rational(entry.get(k, 0)) for k in names]
    tensor = graph['first_current_coefficients']
    check(len(tensor) == 16 and all(len(r) == 3 for r in tensor), 'shape')
    bare = sp.Matrix([coeffs(graph['bare_coefficient'])])
    data = [sp.Matrix([coeffs(r[a]) for r in tensor]) for a in range(3)]
    incidence = sp.zeros(12, 16)
    for e, (u, v) in enumerate(row['edges']):
        incidence[u, e], incidence[v, e] = 1, -1
    for j, m in enumerate(data):
        target = sp.zeros(12, len(names))
        target[8+j, :], target[11, :] = bare, -bare
        check(incidence*m == target, ('conservation', i, j))
    tree = set(incidence.rref()[1])
    chords = sorted(set(range(16))-tree)
    check(len(chords) == 5, ('cycle rank', i))
    quotient = sp.Matrix.hstack(*bare.nullspace())
    reduced = sum((t*m[chords, :]*quotient for t, m in zip(X, data)),
                  sp.zeros(5, quotient.cols))
    for pt in FRAME:
        check(sum((v*m for v, m in zip(pt, data)), sp.zeros(16, len(names))).rank()
              == len(names), ('frame rank', i, pt))
    loci, tests, spaces = classification(reduced, int(any(bare)))
    curves = curves_of_maximal_minors(spaces[len(names)], data)
    check_claims(i, loci, curves)
    if cert is not None:
        compare(cert, digest, data, bare, chords, spaces)
    return dict(index=i, core=core, channels=len(names), rank_below=loci,
                maximal_curves=curves,
                root_free_degree_prime=tests)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('indices', nargs='*', type=int)
    parser.add_argument('--available', action='store_true')
    parser.add_argument('--compare', type=Path)
    args = parser.parse_args()
    check(sp.Matrix(FRAME).det() == -6, 'singular common frame')
    cert = {}
    if args.compare:
        report = json.loads(args.compare.read_text())
        check(report['frame_columns'] == list(map(list, FRAME)), 'different source frame')
        cert = {g['index']: g for g in report['graphs']}
    results, skipped = [], []
    for i in args.indices or GRAPHS:
        check(i in GRAPHS, 'outside the 22 star records')
        payload = (STAR/f'graph_{i:03d}.json').read_bytes()
        graph = json.loads(payload)
        if args.available and 'first_current_coefficients' not in graph:
            skipped.append(i)
            continue
        results.append(verify(i, graph, sha256(payload).hexdigest(), cert[i] if args.compare else None))
    check(results, 'no tensors checked')
    print(json.dumps(dict(verified=len(results), compared=bool(args.compare), skipped=skipped,
                          graphs=results), indent=2))


if __name__ == '__main__':
    main()
