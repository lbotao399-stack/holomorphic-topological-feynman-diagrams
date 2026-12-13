"""Independent position, cut, dimension and marked-edge checks on half-integral K4."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import gc
import json
import sys

from period import period

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'circuit-general/cores'))
import halfq
import odd_three_point

EDGES = ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
PERM = [tuple(EDGES.index(tuple(sorted((p[i],p[j])))) for i,j in EDGES)
        for p in permutations(range(4))]
STABILIZER = [p for p in PERM if p[0] == 0]
TREES = [subset for subset in combinations(range(6), 3)
         if len({x for j in subset for x in EDGES[j]}) == 4]
COTREES = [tuple(j for j in range(6) if j not in t) for t in TREES]


def require(ok, label):
    if not ok:
        raise ArithmeticError(str(label))


def powers(m):
    """One representative per orbit. The removed half-edge is 01."""
    q = Q(2*m+1, 2)
    for t in product(range(1, m+1), repeat=5):
        removed = 6*m+3-2*sum(t)
        if not 0 < removed < 2*m+1:
            continue
        a = (Q(removed,2),) + t
        if any(tuple(a[j] for j in p) < a for p in STABILIZER):
            continue
        if any(sum(a[j] for j,edge in enumerate(EDGES) if v in edge) >= 2*q for v in range(4)):
            continue
        yield a


def independent(a, q, momentum):
    """The older routines order the final three edges as 12,23,13."""
    spoke, rim = a[:3], (a[3], a[5], a[4])
    if not momentum:
        return odd_three_point.tetrahedron(spoke, rim, q)
    channels = halfq.wheel_value(spoke, rim, q)
    labels = [(('sqrtpi', k),) for k in (2,6)]
    require(set(channels) <= set(labels), 'unexpected cut channels')
    return tuple(channels.get(k, Q(0)) for k in labels)


def symmetries(a, q, expected):
    for perm in PERM:
        b = tuple(a[j] for j in perm)
        require(period(b, q) == expected, ('permutation', a, perm))


def marked(a, q, expected):
    sums = [[0, 0] for _ in range(7)]
    for cotree in COTREES:
        b = tuple(x+int(j in cotree) for j,x in enumerate(a))
        values = period(b, q+1)
        for k,v in enumerate(values):
            sums[6][k] += v
            for j in cotree:
                sums[j][k] += v
    require(tuple(sums[6]) == expected, ('dimension', a))
    for j,x in enumerate(a):
        require(all(q*sums[j][k] == x*expected[k] for k in (0,1)), ('marked', j, a))


def pi_squared():
    # Machin's identity and the signed remainder of the alternating series.
    def atan(inverse):
        partial = sum(Q((-1)**k, (2*k+1)*inverse**(2*k+1)) for k in range(44))
        return partial, partial + Q(1, 89*inverse**89)
    lo, hi = atan(5)
    lower, upper = atan(239)
    return (16*lo-4*upper)**2, (16*hi-4*lower)**2


def run():
    require(len(COTREES) == 16 and len(STABILIZER) == 4, 'graph')
    result = []
    limits = pi_squared()
    for m in range(2, 13):
        q = Q(2*m+1, 2)
        cases = list(powers(m))
        dig = sha256()
        comparisons = [0,0]
        for i,a in enumerate(cases):
            answer = period(a, q)
            require(all(type(c) is Q for c in answer), 'Fraction output')
            require(all(answer[0]+answer[1]*x > 0 for x in limits), ('positivity', q, a))
            dig.update((','.join(map(str, (*a, *answer)))+'\n').encode())
            if m < 12:
                marked(a, q, answer)
            # Exhaust the low levels. At larger levels choose twelve evenly spaced controls.
            if m <= 6 or i in {j*(len(cases)-1)//11 for j in range(12)}:
                symmetries(a, q, answer)
                # Rotate the exceptional index through every edge label.
                p = next(p for p in PERM if p[i%6] == 0)
                b = tuple(a[j] for j in p)
                require(answer == independent(b, q, False), ('triangle', b))
                comparisons[0] += 1
                if m <= 3:
                    require(answer == independent(b, q, True), ('cut', b))
                    comparisons[1] += 1
        row = dict(q=str(q), orbits=len(cases), positive=len(cases),
                   position_controls=comparisons[0], momentum_controls=comparisons[1],
                   relabelings=24*comparisons[0], dimension_checks=(m<12)*len(cases),
                   marked_checks=6*(m<12)*len(cases), sha256=dig.hexdigest())
        result.append(row)
        print(q, row['orbits'], row['position_controls'], flush=True)
        gc.collect()
    return result


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    receipt = HERE / 'period_checks.json'
    rows = run()
    if args.write:
        receipt.write_text(json.dumps(rows, indent=2, sort_keys=True)+'\n')
    else:
        require(rows == json.loads(receipt.read_text()), 'receipt')
