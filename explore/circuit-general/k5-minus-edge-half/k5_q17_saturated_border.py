
"""q17 saturation-border certificates; no residual giant elimination."""
from collections import Counter
from fractions import Fraction as F
import k5_q7 as base
from k5_q15_geometry import orbit,converges,direct_kind

HIGH={base.K5.index(e) for e in ((0,3),(0,4),(1,2),(1,4),(2,3))}


def comps(k,s):
    if k==1:
        if s>0:yield (s,)
        return
    for a in range(1,s-k+2):
        for b in comps(k-1,s-a):yield(a,*b)


def sat_labels(m):
    out=set()
    for lo in comps(5,m+3):
        A=iter(lo)
        a=tuple(m if i in HIGH else next(A) for i in range(10))
        assert converges(a,2*m+1)
        out.add(orbit(a))
    return sorted(out)


def lex(a):
    assert max(a)<10
    return "".join(map(str,a))


def main():
    m=8;n=17
    S=sat_labels(m);L=set(sat_labels(m-1))
    assert len(S)==26 and len(L)==16
    all_sources=set()
    print("q17_target\tq15_source\tmark_zero_based\tmarked_idx\trhs_factor\tnonsat_orbits\tother_direct_orbits")
    for a in S:
        low=[i for i,x in enumerate(a) if x<m]
        e=max(low,key=lambda j:a[j])
        assert a[e]>=2
        b=tuple(x-(x==m or j==e) for j,x in enumerate(a))
        assert converges(b,n-2)
        canon=orbit(b)
        assert canon in L
        chosen=next(p for p in base.AUTOS if tuple(b[i] for i in p)==canon)
        mark=chosen.index(e)
        cnt=Counter()
        for C in base.COTREES:
            if mark not in C:continue
            c=tuple(x+(i in C) for i,x in enumerate(canon))
            assert converges(c,n)
            cnt[orbit(c)]+=1
        assert sum(cnt.values())==75 and cnt[a]==1
        assert all(x.count(m)!=5 for x in cnt if x!=a)
        direct=sum(bool(direct_kind(x,n)) for x in cnt if x!=a)
        all_sources.add(canon)
        print(lex(a),lex(canon),mark,canon[mark],F(2*canon[mark],n-2),len(cnt)-1,direct,sep="\t")
    print("q17 unit saturated-column border rank",len(S),"distinct q15 saturated sources",len(all_sources))


if __name__=="__main__":
    main()
