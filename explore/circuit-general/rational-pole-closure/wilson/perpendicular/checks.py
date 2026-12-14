"""Cross-check all chambers through total endpoint order five and dense words."""
from itertools import permutations
from pathlib import Path
from json import loads, dumps
from collections import Counter
from moments import (Q, add, chamber, vec, fac, half, prod, scale, signed_binom,
                     probability, identical, overlap, response)


def words(n, total):
    if not n:
        if total == 0:
            yield ()
        return
    for j in range(total+1):
        for w in words(n-1,total-j):
            yield (j,)+w


def bare():
    table = ((-Q(5,576),Q(23,96),-Q(7,64)),
             (Q(19,1152),-Q(7,48),0),
             (-Q(1,72),-Q(5,48),Q(7,32)),
             (-Q(1,36),Q(7,24),0),
             (-Q(3,64),Q(11,32),Q(7,64)),
             (Q(3,64),-Q(3,16),-Q(7,32)))
    old = Path(__file__).resolve().parents[4] / 'line-defects/4d-cs-crossing/fourth/exchanges.json'
    data = loads(old.read_text())['perpendicular']
    out = {tuple(int(x)-1 for x in row): vals
           for rows, vals in zip(data.values(),table) for row in rows}
    assert len(out) == 24
    return out


def one_line(m,order):
    """Integrate marginal polynomial densities, independent of gamma mixture."""
    f = {0:Q(1)}
    for label in order:
        j = m[label]-1
        poly = Counter()
        norm = Q(fac(2*j+1),2*4**j*fac(j)**2)
        for k,v in f.items():
            for i,c in enumerate(signed_binom(j)):
                h = k+2*i+1
                poly[h] += norm*v*c/h
                poly[0] -= norm*v*c*(-1)**h/h
        f = poly
    return sum(f.values())


def enclosures():
    # Width < 10^-20. Machin pi and zeta(3) by alternating Euler differences.
    def atan(q):
        p = sum(Q((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(20))
        return p,p+Q(1,41*q**41)
    a,b = atan(5)
    c,d = atan(239)
    pi2 = ((16*a-4*d)**2,(16*b-4*c)**2)
    zeta = Q(4,3)*sum(Q(1,2**(n+1))*sum(
        Q(v,(k+1)**3) for k,v in enumerate(signed_binom(n)))
                       for n in range(85))
    # The nth forward alternating difference integrates (1-t)^n
    # against log(t)^2 / 2 and is in [0,1].
    return pi2,(zeta,zeta+Q(4,3*2**85))


def check_positive(p,enclosure):
    # Multiply through by pi^2 before bounding, to avoid interval division.
    (l,r),(z,w) = enclosure
    a,b,c = p
    assert a*(l if a>0 else r)+b+c*(z if c>0 else w) > 0


def receipt():
    counts = Counter()
    tables = {}
    bounds, reference = enclosures(), bare()
    for n in range(1,5):
        left = tuple(range(n))
        orders = tuple(permutations(left))
        for degree in range(6):
            for j in words(n,degree):
                m = tuple(1+x for x in j)
                rows = []
                for right in orders:
                    p = probability(m,left,right)
                    check_positive(p,bounds)
                    rows.append(p)
                    if n == 4 and degree == 0:
                        assert p == reference[right]
                        counts['bare table'] += 1
                    assert p == probability(m,left[::-1],right)
                    assert p == probability(m,left,right[::-1])
                    assert p == probability(m,right,left)
                    assert p == probability(tuple(m[i] for i in right),left,
                                            tuple(right.index(i) for i in left))
                    assert not ((n<4 and p[2]) or (n<3 and p[1]))
                    counts[f'{n} labelled chambers with jets'] += 1
                    # Split the same derivative count on both lines by label.
                    a = tuple(x//2 for x in j)
                    b = tuple(x-y for x,y in zip(j,a))
                    signed = chamber(a,b,left,right)
                    assert signed == scale((-1)**sum(a)*prod(fac(x) for x in j),p)
                    if degree < 5:
                        for A in (True,False):
                            lifted = [tuple(v+(i==k) for k,v in enumerate(a if A else b))
                                      for i in left]
                            diff = add(*(chamber(w,b,left,right) if A
                                         else chamber(a,w,left,right) for w in lifted))
                            assert diff == scale((-1 if A else 1)*sum(m),signed)
                            counts['line derivative identities'] += 1
                    if n > 1:
                        # Sum every location on both lines of an added independent edge.
                        if right[-1] == n-1:
                            lhs = add(*(probability(m,left[:i]+(n-1,)+left[i:-1],
                                      right[:k]+(n-1,)+right[k:-1])
                                      for i in left for k in left))
                            assert lhs == probability(m[:-1],left[:-1],right[:-1])
                            counts['two-line insertion sums'] += 1
                assert add(*rows) == vec(one_line(m,left))
                counts['independent one-line polynomial integrals'] += 1
    for j in ((0,1,0,0),(1,1,1,1),(1,3,2,0),(2,4,1,3)):
        left = tuple(range(4))
        m = tuple(x+1 for x in j)
        vals = {}
        for right in permutations(left):
            p = probability(m,left,right)
            check_positive(p,bounds)
            vals[''.join(str(x+1) for x in right)] = list(map(str,p))
            assert p == probability(tuple(m[i] for i in right),left,
                                    tuple(right.index(i) for i in left))
        assert add(*(tuple(map(Q,v)) for v in vals.values())) == vec(one_line(m,left))
        tables[''.join(map(str,j))] = vals

    # Marginal sum of the three angles at the mixed stage, before products.
    for total in range(6):
        for j in words(4,total):
            a,b,c,d = (v+1 for v in j)
            assert add(*(identical(a,b,c,i) for i in range(3))) == vec(
                half*response(a,b,c))
            for pair, r in [((0,1),response(a,b,c)),((0,2),response(a,c,b)),
                            ((1,2),response(b,c,a))]:
                vals = [overlap(a,b,c,d,pair,i) for i in range(3)]
                assert add(*vals) == vec(half*r)
                for v in vals:
                    check_positive(v,bounds)
                counts['overlap angle sums'] += 1

    return {'checks':dict(counts),'basis':['1','1/pi^2','zeta(3)/pi^2'],
            'normalized_probabilities_by_total_jets_and_second_order':tables}


if __name__ == '__main__':
    print(dumps(receipt(),indent=2))
