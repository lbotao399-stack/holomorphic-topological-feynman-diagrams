"""Complete the third positive K5 half-integral pole using exact rows."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import lcm
from functools import lru_cache
from contextlib import redirect_stdout
from io import StringIO

import sympy as S
from sympy.polys.matrices import DomainMatrix

import k5_q7 as previous
from boundary import K5, contract, parallel_reduce
from odd_three_point import _position_integral

q=F(9,2)


@lru_cache(maxsize=None)
def lower_boundary(a):
    edges,powers=contract(K5,(0,)+a,0)
    reduced,fac,pairs=parallel_reduce(edges,powers,q-1)
    assert len(pairs)==3
    st=(tuple(q-1-reduced[(0,t)] for t in (2,3,4)),)
    dr=tuple(q-1-reduced[e] for e in ((2,3),(2,4),(3,4)))
    return tuple(x*fac/(q-1) for x in _position_integral(st,dr,q-1))


def choose_orbits():
    tests=previous.rules(K5)
    seen=set()
    reps={}
    for a in product(range(1,5),repeat=10):
        if sum(a)!=27 or a in seen:
            continue
        orbit={tuple(a[i] for i in p) for p in previous.AUTOS}
        seen.update(orbit)
        rep=min(orbit)
        if previous.conv(rep,q,tests):
            reps[rep]=len(orbit)
    assert (len(reps),sum(reps.values()))==(649,66930)
    return reps


def main(export=False,eq_export=False,return_rows=False):
    previous.q=F(7,2)
    previous.stars.cache_clear()
    with redirect_stdout(StringIO()):
        old,lower=previous.main()
    reps=choose_orbits()
    labels=sorted(reps)
    inverse={a:i for i,a in enumerate(labels)}
    columns=len(labels)
    previous.q=q
    previous.stars.cache_clear()

    def step(a,mark=None):
        row=Counter()
        for C in previous.COTREES:
            if mark is not None and mark not in C:
                continue
            b=previous.orbit(tuple(x+(i in C) for i,x in enumerate(a)))
            row[inverse[b]]+=1
        return row

    equations=[]
    for a,row in zip(old,lower):
        for m in (None,*range(10)):
            factor=F(1) if m is None else a[m]/(q-1)
            equations.append(("shift" if m is None else "marked",a,m,step(a,m),
                              tuple(factor*x for x in row)))
    edges=contract(K5,(0,)+(1,)*9,0)[0]
    lower_tests=previous.rules(edges)
    for a in product((1,2,3),repeat=9):
        if sum(a)!=21 or not previous.conv(a,q-1,lower_tests):
            continue
        equations.append(("contract",(0,)+a,0,step((0,)+a,0),lower_boundary(a)))
    assert len(equations)==1532

    coverage=Counter()
    known={}
    for j,a in enumerate(labels):
        item=previous.direct(a)
        if item is None:
            continue
        context,row=item
        coverage[context[0]]+=1
        known[j]=row
        equations.append((context[0],a,f"{context[1]},{context[2]}",{j:1},row))
    assert coverage=={'zero':286,'num':157}

    missing=sorted(set(range(columns))-set(known))
    R=[]
    for _,_,_,lhs,rhs in equations:
        row=[lhs.get(i,0) for i in missing]
        target=[x-sum(c*known[i][j] for i,c in lhs.items() if i in known)
                for j,x in enumerate(rhs)]
        aug=row+target
        multiple=lcm(*(F(x).denominator for x in aug))
        R.append([int(x*multiple) for x in aug])
    reduced,n,piv=DomainMatrix.from_Matrix(S.Matrix(R)).to_sparse().rref_den(method="FF")
    assert piv==tuple(range(len(missing)))
    mat=reduced.to_Matrix()
    output=dict(known)
    for k,i in enumerate(missing):
        output[i]=tuple(F(mat[k,j])/F(str(n)) for j in (len(missing),len(missing)+1))
    assert all(sum(c*output[i][j] for i,c in lhs.items())==rhs[j]
               for _,_,_,lhs,rhs in equations for j in range(2))

    def atan_bound(x):
        partial=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(16))
        return partial,partial+x**33/33
    al,ah=atan_bound(F(1,5)); bl,bh=atan_bound(F(1,239))
    low,high=(16*al-4*bh)**2,(16*ah-4*bl)**2
    assert all(a+low*b>0 and a+high*b>0 for a,b in output.values())

    if return_rows:
        return labels,[output[i] for i in range(len(labels))],reps

    if eq_export:
        print("rule\tinput\tmark_or_center_and_partner\tlhs_orbit_times_multiplicity\trhs_pi5\trhs_pi7")
        for name,a,mark,lhs,rhs in equations:
            sparse=",".join("".join(map(str,labels[i]))+":"+str(x) for i,x in sorted(lhs.items()))
            print(name,"".join(map(str,a)),"-" if mark is None else mark,sparse,*map(str,rhs),sep="\t")
    elif export:
        print("lex_edge_indices\tlabelings\tpi5\tpi7")
        for i,a in enumerate(labels):
            print("".join(map(str,a)),reps[a],*map(str,output[i]),sep="\t")
    else:
        print("649 convergent orbits, 66930 labels")
        print("792 shift/marked and 740 contracted equations")
        print("443 direct evaluations (286 independent stars, 157 quadratic numerators)")
        print("remaining exact rank",len(piv),"full rank",len(piv)+len(known))
        print("all",len(equations),"rational equations replay exactly; all 649 positivity checks certified")


if __name__=="__main__":
    import sys
    main("--tsv" in sys.argv,"--equations" in sys.argv)
