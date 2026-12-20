#!/usr/bin/env python3
"""Replay the sufficient interval screen and two zero-propagator controls."""
from verify_moments import *
from itertools import permutations
@lru_cache(None)
def screen(E,aa,q):
    b=[q-x for x in aa]
    if min(b)<0 or max(b)>=q:return False
    cleared=tuple(e for e,b0 in zip(E,b) if b0)
    if len({x for e in cleared for x in e})!=len({x for e in E for x in e}):return False
    items=tuple(a for a,b0 in zip(aa,b) if b0)
    return valid(rows(cleared),items,q)
def candidates(a,q,delta):
    d0,d1=delta
    if sum(a[i] for i in (0,1,4,5))!=2*q-d0 or sum(a[i] for i in (0,2,6,7))!=2*q-d1:return
    if not valid(R,a,q):return
    b=[q-i for i in a]
    w=[b[1]+b[2],b[4]+b[6],b[5]+b[7]]
    h=2*q+d0+d1-b[0]-w[2]
    eff={}
    for (i,j,*nu),ratio in pol(q,d0,d1):
        ra=(b[0],b[1],b[4],b[2],b[6],q-h)
        ra=tuple(q-x+k for x,k in zip(ra,(*nu,-sum(nu))))
        hp=h-d0-d1+i+j
        rb=(a[3],a[8],a[9],q-hp,q-(w[0]-hp+i),q-(w[1]-hp+j))
        eff[ra,rb]=eff.get((ra,rb),0)+ratio
    eff={k:v for k,v in eff.items() if v}
    if any(not screen(A,ra,q) or not screen(B,rb,q) for ra,rb in eff):return
    return eff



perms=[]
for r0 in permutations((3,4,5)):
    d={0:0,1:1,2:2,3:r0[0],4:r0[1],5:r0[2]}
    perms.append([G.index(tuple(sorted((d[i],d[j])))) for i,j in G])

def simple(a,q):
    b=tuple(q-x for x in a)
    d0,d1=(2*q-sum(a[i] for i in ids) for ids in ((0,1,4,5),(0,2,6,7)))
    if min(d0,d1)<0 or not valid(R,a,q):
        return None
    return sum(b[i]<d0 or b[j]<d1 for i,j in zip((1,4,5),(2,6,7)))<=1

@lru_cache(None)
def jz(E,aa,q):
    b=tuple(q-x for x in aa)
    if all(b):
        return F(gamma(q),prod(gamma(x) for x in b))*tetrahedron(E,aa,q)
    g=[(u,v,a) for (u,v),a,b0 in zip(E,aa,b) if b0]
    pref=F(gamma(q),prod(gamma(x) for x in b if x))
    while len({v for u,v,a in g}|{u for u,v,a in g})>2:
        deg=Counter(i for u,v,a in g for i in (u,v))
        v=next(v for v,k in deg.items() if k==2)
        (u,x,a),(w,y,b0)=[row for row in g if v in row[:2]]
        A0=u+x-v
        B0=w+y-v
        assert A0!=B0
        g=[row for row in g if v not in row[:2]]+[(A0,B0,a+b0)]
        pref*=F(gamma(a)*gamma(b0),gamma(a+b0))
    return pref*F(prod(gamma(q-a) for _,_,a in g),gamma(q))


if __name__ == "__main__":
    for q,expected in ((3,(48,48)),(4,(814,814)),(5,(7222,7222)),(6,(42280,42100))):
        total=covered=0
        for a in powers(10,5*q,q-1):
            ok=simple(a,q)
            if ok is not None:
                total+=1
                covered+=ok
        assert (total,covered)==expected
        print("q, nonnegative, certified by arm criterion:",q,total,covered,flush=True)

    zz=s.Symbol("z3")
    for q,a,de,nn,nzero,expected in (
     (4,(1,1,3,1,2,2,2,2,3,3),(2,0),36,6,37*zz**2/525-493*zz/3150+F(29383,302400)),
     (4,(1,1,3,1,2,3,2,1,3,3),(1,1),60,18,3*zz**2/70-29*zz/420+F(1861,40320)),
    ):
        assert simple(a,q)
        ff=candidates(a,q,de)
        assert len(ff)==nn
        assert sum(max(u)==q or max(w)==q for u,w in ff)==nzero
        v=F(prod(gamma(q-i) for i in a),gamma(q))*sum(c*jz(A,u,q)*jz(B,w,q) for (u,w),c in ff.items())
        assert s.expand(v-expected)==0
        print("q, deficits, terms, zero-edge terms, value:",q,de,nn,nzero,s.expand(v),flush=True)

    a=(1,5,1,1,1,3,5,3,5,5)
    assert simple(a,6) is False
    assert all(not candidates(tuple(a[i] for i in pp),6,(2,2)) for pp in perms)
    print("explicit q=6 outside even the augmented screen:",a)
