
"""Fast exact K5 orbits, convergence, and direct-context census at a half pole."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
import k5_q7 as base

E=base.K5
POS={e:i for i,e in enumerate(E)}
INC=tuple(tuple(i for i,e in enumerate(E) if v in e) for v in range(5))
NEI=tuple(tuple(i for i in range(5) if i!=v) for v in range(5))
EDGE_AT=tuple(tuple(POS[tuple(sorted((v,j)))] for j in NEI[v]) for v in range(5))
TAIL={p:tuple(POS[tuple(sorted((i,j)))] for i,j in combinations(p,2))
      for p in permutations(range(5),4)}
TIES={}
for m in range(8):
    lab=[0]
    for i in range(3):lab.append(lab[-1]+int(not (m&(1<<i))))
    TIES[m]=tuple(x for x in permutations(range(4)) if all(lab[x[i]]==lab[i] for i in range(4)))
TRI=tuple(tuple(POS[e] for e in combinations(v,2)) for v in combinations(range(5),3))
K4=tuple(tuple(POS[e] for e in combinations(v,2)) for v in combinations(range(5),4))


@lru_cache(maxsize=200000)
def orbit(a):
    # Lex first four entries are a sorted star around the chosen leading vertex.
    stars=tuple(tuple(sorted((a[i],j) for i,j in zip(EDGE_AT[v],NEI[v]))) for v in range(5))
    P=tuple(tuple(w for w,j in z) for z in stars)
    pref=min(P)
    mask=sum(1<<i for i in range(3) if pref[i]==pref[i+1])
    Tail=()
    for v in range(5):
        if P[v]!=pref:continue
        z=tuple(j for w,j in stars[v])
        for perm in TIES[mask]:
            t=tuple(a[k] for k in TAIL[tuple(z[i] for i in perm)])
            if not Tail or t<Tail:Tail=t
    return pref+Tail


def converges(a,n):
    return (sum(a)*2==6*n and min(a)>=1 and 2*max(a)<n
            and all(sum(a[i] for i in X)>n//2 for X in TRI)
            and all(sum(a[i] for i in X)>3*n//2 for X in K4))


def direct_kind(a,n):
    d=tuple(sum(a[k] for k in inc)-n for inc in INC)
    found=[]
    for c in range(5):
        low=[i for i in range(5) if i!=c and d[i]<=0]
        if len(low)!=1:continue
        w=low[0]
        tr=tuple(i for i in range(5) if i not in (c,w))
        zz=tuple(d[i] for i in tr)
        if 2*max(zz)>=n:continue
        if d[w]==0:found.append(("zero",c,w))
        if d[w]==-1:
            ww=tuple(n-2*a[POS[tuple(sorted((w,i)))]] for i in tr)
            if min(ww)>2 and sum(ww)>n+2 and 2*sum(zz)>n+2:found.append(("num",c,w))
    return min(found) if found else None


def enumeration(n):
    MASK=1023
    BIT=tuple(1<<(9-i) for i in range(10))
    ACTION=[]
    for perm in base.AUTOS:
        images=[0]*1024
        for m in range(1,1024):
            b=m&-m
            j=10-b.bit_length()
            images[m]=images[m^b]|BIT[perm[j]]
        ACTION.append(images)
    cap=n//2
    total=3*n
    def rec(mask,r,w,grp,parts):
        if r==cap:
            if w!=r*mask.bit_count():return
            pp=parts+(mask,)
            a=tuple(next(j for j,m in enumerate(pp,1) if m&b) for b in BIT)
            if converges(a,n):
                yield orbit(a),120//len(grp)
            return
        use=mask
        while True:
            left=(mask^use).bit_count()
            nxt=w-r*use.bit_count()
            if (r+1)*left<=nxt<=cap*left:
                quot=[]
                for g in grp:
                    b=ACTION[g][use]
                    if b>use:break
                    if b==use:quot.append(g)
                else:
                    yield from rec(mask^use,r+1,nxt,tuple(quot),parts+(use,))
            if not use:break
            use=(use-1)&mask
    return dict(rec(MASK,1,total,tuple(range(120)),()))


def main():
    import random
    rng=random.Random(1517)
    for n in (11,13,15):
        q=F(n,2)
        tests=base.rules(E)
        for t in range(2000):
            a=tuple(rng.randrange(1,n//2+1) for _ in range(9))
            a+=(3*n-sum(a),)
            if not 1<=a[-1]<=n//2:continue
            assert orbit(a)==base.orbit(a)
            assert converges(a,n)==base.conv(a,q,tests)
        reps=enumeration(n)
        d=Counter(direct_kind(a,n)[0] for a in reps if direct_kind(a,n))
        print("pole",q,"orbits",len(reps),"labels",sum(reps.values()),"direct",dict(d),flush=True)


if __name__=="__main__":
    main()
