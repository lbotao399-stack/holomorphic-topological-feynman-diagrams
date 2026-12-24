"""Exact K5 cotree and inversion closure at q=7/2."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from functools import lru_cache
from math import lcm, prod

import sympy as S
from sympy.polys.matrices import DomainMatrix
from sympy.polys.fields import field

from boundary import K5, nullity, contract, parallel_reduce
from k5_complete import AUTOS, ratio, lookup
from halfq import gamma
from odd_three_point import _position_integral, _unit_star, _with_measure

FIRST = tuple(tuple(map(int, w)) for w in
              ("1111122222", "1112121222", "1112122221", "1112221212", "1122212211"))
FIRST_ROWS = ((F(-5,3),F(7,36)), (F(-1,6),F(1,24)), (F(1),F(-1,12)),
              (F(2,3),F(-1,18)), (F(-8,3),F(5,18)))
COTREES = tuple(tuple(j for j in range(10) if j not in tree)
                for tree in combinations(range(10),4)
                if nullity(K5[i] for i in tree)==0)
q=F(7,2)


def rules(edges):
    tests=[]
    for m in range(1,(1<<len(edges))-1):
        ix=tuple(i for i in range(len(edges)) if m >> i & 1)
        h=nullity(edges[i] for i in ix)
        if h:
            tests.append((ix,h))
    return tests


def conv(a,p,tests):
    return all(sum(a[i] for i in ix)>p*h for ix,h in tests)


@lru_cache(maxsize=None)
def orbit(a):
    return min(tuple(a[i] for i in p) for p in AUTOS)


def lower_boundary(a):
    edges,powers=contract(K5,(0,)+a,0)
    assert conv(powers,F(5,2),rules(edges))
    reduced,fac,pairs=parallel_reduce(edges,powers,F(5,2))
    assert len(pairs)==3
    t=(2,3,4)
    st=(tuple(F(5,2)-reduced[(0,i)] for i in t),)
    dr=tuple(F(5,2)-reduced[e] for e in combinations(t,2))
    return tuple(x*fac/F(5,2) for x in _position_integral(st,dr,F(5,2)))


K,u,v=field("u,v",S.QQ)
perimeter=1+u+v
d=(u*u-v*v+1)/2
side=(v,u,K.one)


def convert(w):
    return sum((K(c)*u**a*v**b*perimeter**t for (a,b,t),c in w.items()),K.zero)


def gamma_prod(power):
    g=tuple(gamma(x) for x in power)
    return prod(x[0] for x in g),sum(x[1] for x in g)


@lru_cache(maxsize=None)
def stars(beta):
    value=convert(_unit_star(beta,q))
    moments=[]
    for i,x in enumerate(beta):
        if x>1:
            shifted = beta[:i]+(x-1,)+beta[i+1:]
            moments.append(K(x-1)*convert(_unit_star(shifted,q)))
        elif x==1:
            a,b=[beta[k] for k in range(3) if k!=i]
            rational,power=gamma_prod((q-a,q-b,a+b-q))
            div,div_power=gamma(2*q-a-b)
            assert power-div_power==3 and a+b>q
            moments.append(K(rational/div)*side[i]**int(-2*(a+b-q)))
        else:
            raise ArithmeticError("distance moment would use nonpositive powers")
    assert moments
    return value,moments


def moment_density(zz,ww):
    tz,Z=stars(zz); tw,W=stars(ww)
    az,bz=(Z[0]+tz-Z[1])/2,(Z[0]+u*u*tz-Z[2])/2
    aw,bw=(W[0]+tw-W[1])/2,(W[0]+u*u*tw-W[2])/2
    dot=(u*u*az*aw-d*(az*bw+bz*aw)+bz*bw)/(u*u-d*d)
    return Z[0]*tw+tz*W[0]-2*dot



def monomials(value):
    num,den=value.numer,value.denom
    powers=[]
    for factor in (u,v,perimeter):
        power=0
        while True:
            rem,rest=den.div(factor.numer)
            if rest:
                break
            den=rem
            power+=1
        powers.append(power)
    if set(den) != {(0,0)}:
        raise ArithmeticError(f"non-Laurent denominator: {den}")
    g=F(str(den[(0,0)]))
    return [(i-powers[0],j-powers[1],-powers[2], F(str(c))/g)
            for (i,j),c in num.items()]


def direct(a):
    beta=dict(zip(K5,(q-x for x in a)))
    deficits={i:2*q-sum(x for e,x in beta.items() if i in e) for i in range(5)}
    found=[]
    for center in range(5):
        dv={i:d for i,d in deficits.items() if i!=center}
        zero=[i for i,d in dv.items() if d==0]
        neg=[i for i,d in dv.items() if d<0]
        if len(zero)==1 and not neg and max(dv.values())<q:
            found.append(("zero",center,zero[0]))
        if len(neg)==1 and not zero and dv[neg[0]]==-1 and max(dv.values())<q:
            w=neg[0]
            stw=tuple(lookup(beta,i,w) for i in dv if i!=w)
            sty=tuple(dv[i] for i in dv if i!=w)
            if min(stw)>1 and sum(stw)>q+1 and sum(sty)>q+1:
                found.append(("num",center,w))
    if not found:
        return None
    kind,center,w=min(found)
    tr=tuple(sorted(set(range(5))-{center,w}))
    sz=tuple(deficits[i] for i in tr)
    sw=tuple(lookup(beta,i,w) for i in tr)
    dr=tuple(beta[e] for e in combinations(tr,2))
    fac,pi_power=ratio(beta.values(),sz+sw+dr)
    assert pi_power==4
    if kind=="zero":
        return (kind,center,w),tuple(fac*x for x in _position_integral((sz,sw),dr,q))
    direct_factor,direct_pi_power=gamma_prod(dr)
    assert direct_pi_power==3
    result=[F(0),F(0)]
    for a0,b0,c0,coef in monomials(moment_density(sz,sw)):
        row=_with_measure(a0-int(2*dr[1]),b0-int(2*dr[2]),c0,q)
        for j,x in enumerate(row):
            result[j] += coef*direct_factor*fac*x
    return (kind,center,w),tuple(result)


def main(export=False, equations=False):
    tests=rules(K5)
    reps=Counter(orbit(a) for a in product((1,2,3),repeat=10) if sum(a)==21)
    reps={a:k for a,k in reps.items() if conv(a,q,tests)}
    ordered=sorted(reps)
    where={x:i for i,x in enumerate(ordered)}
    assert (len(reps),sum(reps.values()))==(72,6150)

    def step(a,mark=None):
        v=[0]*len(ordered)
        for C in COTREES:
            if mark is not None and mark not in C:
                continue
            b=orbit(tuple(x+(i in C) for i,x in enumerate(a)))
            v[where[b]]+=1
        return v

    M=[]
    tags=[]
    for a, row in zip(FIRST,FIRST_ROWS):
        for m in (None,*range(10)):
            factor=F(1) if m is None else F(2*a[m],5)
            M.append(step(a,m)+[factor*x for x in row])
            tags.append(("shift" if m is None else "marked", "".join(map(str,a)), m))
    rank=lambda m: DomainMatrix.from_Matrix(S.Matrix([r[:len(ordered)] for r in m])).rank()
    assert rank(M)==24
    edges=contract(K5,(0,)+(1,)*9,0)[0]
    lower_tests=rules(edges)
    bases=0
    for a in product((1,2),repeat=9):
        if sum(a)!=15 or not conv(a,F(5,2),lower_tests):
            continue
        M.append(step((0,)+a,0)+list(lower_boundary(a)))
        tags.append(("contract", "0"+"".join(map(str,a)), 0))
        bases+=1
    assert bases==51 and rank(M)==27
    coverage=Counter()
    for a in ordered:
        item=direct(a)
        if item is None:
            continue
        context,row=item
        coverage[context[0]]+=1
        v=[0]*len(ordered)
        v[where[a]]=1
        M.append(v+list(row))
        tags.append((context[0], "".join(map(str,a)), f"{context[1]},{context[2]}"))
    assert coverage=={'zero':37,'num':17}
    integral_rows=[]
    for row in M:
        scale=lcm(*(F(t).denominator for t in row))
        integral_rows.append([x*scale for x in row])
    rr, common, pivots=DomainMatrix.from_Matrix(S.Matrix(integral_rows)).rref_den(method="FF")
    assert pivots==tuple(range(72)),pivots
    reduced=rr.to_Matrix()
    output=[tuple(F(reduced[i,j])/F(str(common)) for j in (72,73)) for i in range(72)]
    alternate, alt_den, alt_pivots=DomainMatrix.from_Matrix(S.Matrix(integral_rows[::-1])).rref_den(method="FF")
    alt=alternate.to_Matrix()
    assert alt_pivots==pivots and all(F(alt[i,j])/F(str(alt_den))==output[i][j-72]
                                    for i in range(72) for j in (72,73))
    assert all(sum(F(row[i])*output[i][j] for i in range(72))==row[72+j]
               for j in range(2) for row in M)
    def atan_bound(x):
        partial=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(10))
        return partial, partial+x**21/21
    al,ah=atan_bound(F(1,5)); bl,bh=atan_bound(F(1,239))
    low,high=(16*al-4*bh)**2,(16*ah-4*bl)**2
    assert F(98695,10000)<low<high<F(98697,10000)
    assert all(a+low*b>0 and a+high*b>0 for a,b in output)
    if equations:
        print("rule\tinput\tmark_or_center_and_partner\tlhs_orbit_times_multiplicity\trhs_pi5\trhs_pi7")
        for (name,a,mark),row in zip(tags,M):
            sparse=",".join("".join(map(str,ordered[i]))+":"+str(x) for i,x in enumerate(row[:72]) if x)
            print(name,a,"-" if mark is None else mark,sparse,*map(str,row[72:]),sep="\t")
    elif export:
        print("lex_edge_indices\tlabelings\tpi5\tpi7")
        for a,row in zip(ordered,output):
            print("".join(map(str,a)),reps[a],*map(str,row),sep="\t")
    else:
        print("shift rank 24; 51 contracted bases raise rank to 27")
        print("direct rows: 37 independent stars, 17 quadratic numerators")
        print("full rank",len(pivots),"equations",len(M),"orbits",len(ordered),
              "convergent labels",sum(reps.values()))
        print("all coefficient equations exact in both row orders; all 72 positivity checks certified")
    return ordered,output


if __name__=="__main__":
    import sys
    main("--tsv" in sys.argv,"--equations" in sys.argv)
