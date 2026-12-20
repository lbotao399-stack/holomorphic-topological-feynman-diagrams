"""Exact five-orbit K5 table at the first convergent half-integral pole."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod
import sympy as S

from boundary import K5, minimum_margin, upper_terms
from halfq import gamma
from odd_three_point import _position_integral, _with_measure

q = F(5,2)
AUTOS = tuple(tuple(K5.index(tuple(sorted((v[i],v[j])))) for i,j in K5)
              for v in permutations(range(5)))


def orbit(a):
    return min(tuple(a[i] for i in p) for p in AUTOS)


def coefficients(a):
    return {e: q-x for e,x in zip(K5,a)}


def deficits(beta):
    return {i: 2*q-sum(x for e,x in beta.items() if i in e) for i in range(5)}


def ratio(before, after):
    return (prod(gamma(t)[0] for t in before) / prod(gamma(t)[0] for t in after),
            sum(gamma(t)[1] for t in before)-sum(gamma(t)[1] for t in after))


def lookup(beta, i, j):
    return beta[tuple(sorted((i,j)))]


def check_polynomial_density():
    u,v = S.symbols("u v", positive=True)
    P = 1+u+v
    t = 1/(u*v*P)
    d = (u*u-v*v+1)/2
    Z = (1/(2*v),1/(2*u),1/P)
    W = (1/(v*P),1/(u*P),1/P)
    az,bz = (Z[0]+t-Z[1])/2, (Z[0]+u*u*t-Z[2])/2
    aw,bw = (W[0]+t-W[1])/2, (W[0]+u*u*t-W[2])/2
    dot = (u*u*az*aw-d*(az*bw+bz*aw)+bz*bw)/(u*u-d*d)
    assert S.factor((t*(Z[0]+W[0])-2*dot)/(u*v)) == (u+v+3)/(u*u*v*v*P**3)


def check_first_four(a):
    check_polynomial_density()
    original = [coefficients(v) for v in a]

    # Row 1: inversion about vertex 3. Omit the negative propagator
    # from the gamma product and integrate its exact squared-distance numerator.
    beta = original[0]
    d = deficits(beta)
    assert [d[i] for i in range(5)]==[-1,1,1,2,2]
    stw = tuple(lookup(beta,0,t) for t in (1,2,4))
    sty = tuple(d[t] for t in (1,2,4))
    dr = tuple(beta[e] for e in combinations((1,2,4),2))
    fac, rat_pi_power = ratio(beta.values(),stw+sty+dr)
    assert (fac,rat_pi_power)==(F(1,2),4)
    assert dr == (F(3,2),F(1,2),F(1,2))
    fac *= prod(gamma(t)[0] for t in dr)
    z0 = _with_measure(-2,-2,-2,q)
    z1 = _with_measure(-2,-2,-3,q)
    p = tuple(fac*(x+2*y) for x,y in zip(z0,z1))

    # Row 2: inversion about vertex 2; old infinity becomes bivalent.
    beta = original[1]
    d = deficits(beta)
    assert [d[i] for i in range(5)]==[0,0,1,2,2]
    assert minimum_margin(K5,a[1],q)>0
    bubble_beta = (d[3],d[4])
    assert bubble_beta==(2,2)
    bubbles = (gamma(q-2),gamma(q-2),gamma(4-q),gamma(2),gamma(2),gamma(2*q-4))
    bubble_factor = prod(x[0] for x in bubbles[:3])/prod(x[0] for x in bubbles[3:])
    bubble_p = sum(x[1] for x in bubbles[:3])-sum(x[1] for x in bubbles[3:])
    beta_prime = {e:x for e,x in beta.items() if 2 not in e}
    beta_prime[(3,4)] += sum(bubble_beta)-q
    fac, rat_pi_power = ratio(beta.values(),beta_prime.values())
    assert (fac*bubble_factor,rat_pi_power+bubble_p)==(F(1,8),8)
    tr=(1,3,4)
    st=(tuple(lookup(beta_prime,0,t) for t in tr),)
    dr=tuple(beta_prime[e] for e in combinations(tr,2))
    r2=tuple(fac*bubble_factor*x for x in _position_integral(st,dr,q))

    # Rows 3 and 4: positive missing-edge form, two independent stars.
    rows = []
    for beta in original[2:4]:
        d = deficits(beta)
        u = next(i for i in d if d[i]==2)
        w = next(i for i in d if not d[i])
        tr = tuple(sorted(set(range(5))-{u,w}))
        st = tuple(tuple(x) for x in ((d[t] for t in tr),(lookup(beta,w,t) for t in tr)))
        dr = tuple(beta[e] for e in combinations(tr,2))
        fac, rat_pi_power = ratio(beta.values(),st[0]+st[1]+dr)
        assert (fac,rat_pi_power)==(F(1,2),4)
        rows.append(tuple(fac*x for x in _position_integral(st,dr,q)))
    return [p,r2,*rows]


def main():
    table=Counter()
    for edges in combinations(range(10),5):
        a=tuple(1+(i in edges) for i in range(10))
        if minimum_margin(K5,a,q)>0:
            table[orbit(a)]+=1
    reps=sorted(table)
    assert [table[a] for a in reps]==[30,60,60,60,12]
    rhs=Counter(orbit(a) for _,a in upper_terms(K5,(0,1,1,1,1,1,1,1,1,1),0))
    weights = [rhs[a] for a in reps]
    assert weights == [9,18,18,24,6]
    rows = check_first_four(reps)
    target=(F(0),F(4,3))
    rows.append(tuple((t-sum(weights[i]*row[j] for i,row in enumerate(rows)))/weights[4]
                      for j,t in enumerate(target)))
    expected=((F(-5,3),F(7,36)),(F(-1,6),F(1,24)),(F(1),F(-1,12)),
              (F(2,3),F(-1,18)),(F(-8,3),F(5,18)))
    assert tuple(rows)==expected
    assert all(a+F(49,5)*b>0 and a+10*b>0 for a,b in rows)
    det=rows[1][0]*rows[2][1]-rows[1][1]*rows[2][0]
    assert det==F(-1,36)
    for a,row in zip(reps,rows):
        print(" ".join(map(str,a)),table[a], rhs[a],*[str(x) for x in row])
    print("all convergent labelings:",sum(table.values()),"exact channel determinant:",str(det))


if __name__=="__main__":
    main()
