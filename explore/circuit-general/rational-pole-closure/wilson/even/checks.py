"""Certified exact controls on the four-exchange even Taylor algorithm."""
from collections import Counter
from itertools import permutations,product
from math import comb
from flint import fmpq,fmpq_mat
from pathlib import Path
import json
import sys
from even import probability,add,scale,Q,ZERO,correlate,PP,words
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cubic'))
import cubic


def coeff3(m,left,right,r):
    h = cubic.probability(m,left,right)
    t = cubic.Poly([0]+[x for i in range(r)
                         for x in (cubic.Q(comb(2*i,i),4**i),0)])
    phi = cubic.Poly([0]+[x for i in range(r)
                           for x in (cubic.Q(comb(2*i,i),4**i*(2*i+1)),0)])
    out = [Q(0)]*4
    for (i,j,l),v in h.to_dict().items():
        y = Q(str(v*(t**int(i)*phi**int(j))[2*r]))
        if y:
            assert l in (0,2)
            out[int(l==0)] += y
    return tuple(out)


def inserted(w):
    return [w[:i]+(3,)+w[i:] for i in range(4)]


def run():
    counts = Counter()
    values = {}
    o = 0,1,2,3
    for r,m in product((1,2,3),((1,1,1,1),(1,2,1,1))):
        for w in permutations(range(3)):
            L = 0,1,2
            a = add(*(probability(m,left,right,r)
                      for left in inserted(L) for right in inserted(w)))
            assert a==coeff3(m[:3],L,w,r)
            counts['independent cubic deletions'] += 1
    for r,m in [(r,m) for r in range(1,4) for m in ((1,1,1,1),(1,2,1,1))]+[
                (1,(2,3,1,2)),(4,(1,1,1,1))]:
        checks = {}
        vals = []
        for w in permutations(o):
            a = probability(m,o,w,r)
            assert a==probability(m,o[::-1],w,r)==probability(m,o,w[::-1],r)
            assert a==probability(tuple(m[i] for i in w),o,tuple(w.index(i) for i in o),r)
            counts['reversal and relabelling'] += 1
            if r<=2:
                b = add(*(scale(Q(m[i],sum(m)),
                        probability(tuple(v+(i==j) for j,v in enumerate(m)),o,w,r))
                          for i in range(4)))
                assert a==b
                counts['whole-line derivatives'] += 1
            checks[''.join(str(x+1) for x in w)] = list(map(str,a))
            vals.append(a)
        assert add(*vals)==ZERO
        if r<=2:
            values[str((r,m))] = checks
        # Both pairs coincide. The original angular integral is (2 asin(c)/pi)^2.
        q = Q(2*4**r,r*r*comb(2*r,r))
        assert scale(4,correlate(m,o,o,r))==(0,q,0,0)
        counts['two independent pairings'] += 1
    # Check each crossed-pair simplex aggregation separately under axis exchange.
    for m in ((1,1,1,1),(2,3,1,2)):
        u = (0,2,1,3)
        for k in words(4,8):
            a = PP(m,k,o,u)
            if a!=ZERO:
                assert a==PP(m,k,u,o)==PP(m,k,o[::-1],u)
                counts['individual crossed pair integrals'] += 1
    witness = ('1234','1243','1324','1342')
    table = values[str((1,(1,1,1,1)))]
    det = fmpq_mat([list(map(fmpq,table[w])) for w in witness]).det()
    assert det==fmpq(91,442368)
    return dict(checks=dict(counts),degree_two_orders=witness,determinant=str(det),basis=['1','1/pi^2','zeta(3)/pi^2','log(2)/pi^2'],
                normalized_coefficients_by_half_degree_shapes_and_order=values)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
