"""Free symbols in the stationary resolution. All arithmetic is exact."""
from itertools import combinations, combinations_with_replacement, product
from math import comb
from collections import Counter
import json
from fractions import Fraction

axes = range(11)
states = range(32)
# Real split Clifford basis after complexification, metric diagonal +^5 -^5 +.
sign = [1]*5+[-1]*5+[1]


def cliff(i, s):
    if i == 10:
        return s, (-1)**s.bit_count()
    bit = 1 << (i % 5)
    a = (-1)**((bit-1) & s).bit_count()
    return s ^ bit, a * (sign[i] if bit & s else 1)


def rank(columns):
    piv = {}
    for col in columns:
        row = {i: Fraction(a) for i, a in col.items() if a}
        while row:
            j = min(row)
            v = row[j]
            if j not in piv:
                piv[j] = {i: a/v for i, a in row.items()}
                break
            for i, b in piv[j].items():
                a = row.get(i, 0) - v*b
                if a:
                    row[i] = a
                else:
                    row.pop(i, None)
    return len(piv)


def compose_zero(left, right):
    for col in right.values():
        z = Counter()
        for i, a in col.items():
            for j, b in left[i].items():
                z[j] += a*b
        assert not any(z.values())


def metric(p):
    labels = list(combinations_with_replacement(axes, 2))
    norm = sum(s*x*x for s,x in zip(sign,p))
    gauge = {k: {(i,j): p[i]*(j == k)+p[j]*(i == k) for i,j in labels}
             for k in axes}
    equation = {}
    for a,b in labels:
        def h(i,j):
            return int((min(i,j),max(i,j)) == (a,b))
        trace = sum(sign[i]*h(i,i) for i in axes)
        u = [sum(sign[i]*p[i]*h(i,j) for i in axes) for j in axes]
        val = sum(sign[i]*p[i]*u[i] for i in axes)
        equation[a,b] = {(i,j): norm*h(i,j)+p[i]*p[j]*trace-p[i]*u[j]-p[j]*u[i]
                         - (i == j)*sign[i]*(norm*trace-val) for i,j in labels}
    compose_zero(equation, gauge)
    return [rank(x.values()) for x in (equation,gauge)]


def forms(p):
    def wedge(k):
        table = {}
        for w in combinations(axes,k):
            table[w] = {tuple(sorted(w+(i,))): p[i]*(-1)**sum(j < i for j in w)
                        for i in axes if i not in w and p[i]}
        return table
    chain = [wedge(k) for k in range(4)]
    eq = {}
    for w, col in chain[-1].items():
        values = Counter()
        for v,a in col.items():
            for j,i in enumerate(v):
                values[v[:j]+v[j+1:]] += a*(-1)**j*sign[i]*p[i]
        eq[w] = values
    chain[-1] = eq
    for a,b in zip(chain,chain[1:]):
        compose_zero(b,a)
    return [rank(x.values()) for x in reversed(chain)]


def spin(p):
    # Upper Clifford labels with a lower covector p. Distinct indices
    # implement the antisymmetric three-index product.
    eq = {}
    gauge = {s:{(i,s):a for i,a in enumerate(p) if a} for s in states}
    for j,s in product(axes,states):
        v = Counter()
        for k,a in enumerate(p):
            if not a or k == j:
                continue
            for i in axes:
                if i in (k,j):
                    continue
                t,w = cliff(j,s)
                t,b = cliff(k,t)
                t,c = cliff(i,t)
                v[i,t] += a*w*b*c
        eq[j,s] = v
    compose_zero(eq, gauge)
    return [rank(x.values()) for x in (eq,gauge)]


def orders():
    # Independent prolongations of the equations at polynomial degree r.
    # Last column for forms also follows by rank of the exterior map.
    def m(j):
        return comb(j+10,10) if j >= 0 else 0
    result = []
    for r in range(9):
        h = 66*m(r) - 11*m(r-1)
        psi = 352*m(r) - 32*m(r-1)
        form = 165*m(r) - 55*m(r-1) + 11*m(r-2) - m(r-3)
        # Hook-length formula for the (r+1,1,1,1,1,1,1,1) tensor
        # obtained by dualizing the three-form before symmetric differentiation.
        assert form == comb(r+11, r+8)*comb(r+7, 7)
        result.append([r,h,psi,form])
    return result


def main():
    for i,j,s in product(axes,axes,states):
        a,b = cliff(i,s)
        u,v = cliff(j,a)
        c,d = cliff(j,s)
        w,z = cliff(i,c)
        assert u == w and b*v+d*z == 2*(i == j)*sign[i]
    result = []
    for p in [[0]*10+[1], [1,1,0,0,0,1,0,0,0,0,-2]]:
        h, psi, f = metric(p), spin(p), forms(p)
        assert h == [55,11] and psi == [320,32] and f == [120,45,10,1]
        result.append(dict(momentum=p,metric=h,gravitino=psi,form=f))
    print(json.dumps(dict(symbols=result, prolongations=orders()), indent=2))


if __name__ == '__main__':
    main()
