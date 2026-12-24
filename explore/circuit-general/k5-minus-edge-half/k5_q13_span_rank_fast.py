"""Orderly K5 integer-index enumeration by color-set stabilizers."""
from fractions import Fraction as F
import k5_q7 as base

MASK = 1023
BIT = tuple(1 << (9-i) for i in range(10))
RULES=base.rules(base.K5)
# Stable enough to precompute all actions on edge subsets for S5.
ACTION=[]
for perm in base.AUTOS:
    images=[0]*1024
    for m in range(1,1024):
        bit = m & -m
        j=10-bit.bit_length()
        images[m]=images[m^bit]|BIT[perm[j]]
    ACTION.append(images)


def representatives(q):
    q=F(q)
    cap=(q.numerator-1)//q.denominator
    total=int(6*q)

    def rec(mask,r,w,grp,parts):
        if r==cap:
            if w!=r*mask.bit_count():
                return
            all_parts=parts+(mask,)
            alpha=tuple(next(j for j,m in enumerate(all_parts,1) if m&bit) for bit in BIT)
            if base.conv(alpha,q,RULES):
                yield base.orbit(alpha),120//len(grp)
            return
        use=mask
        while True:
            left=(mask^use).bit_count()
            nxt=w-r*use.bit_count()
            if (r+1)*left <= nxt <= cap*left:
                stabilizer=[]
                for g in grp:
                    m=ACTION[g][use]
                    if m>use:
                        break
                    if m==use:
                        stabilizer.append(g)
                else:
                    yield from rec(mask^use,r+1,nxt,tuple(stabilizer),parts+(use,))
            if not use:
                break
            use=(use-1)&mask

    yield from rec(MASK,1,total,tuple(range(120)),())



def direct_context(a,q,kmax):
    ek=dict(zip(base.K5,a))
    ds=tuple(sum(x for e,x in ek.items() if i in e)-2*q for i in range(5))
    for c in range(5):
        ns=[i for i,d in enumerate(ds) if i!=c and d<=0]
        if len(ns)!=1:continue
        w=ns[0]; k=int(-ds[w])
        tri=tuple(i for i in range(5) if i not in (c,w))
        sz=tuple(ds[i] for i in tri)
        if max(sz)>=q or k>kmax:continue
        if k==0:return True
        sw=tuple(q-ek[tuple(sorted((i,w)))] for i in tri)
        if min(sw)>k and sum(sw)>q+k and sum(sz)>q+k:return True
    return False

def rank_shift(q,up,low,kmax=1):
    from collections import Counter
    from functools import lru_cache
    cv=sorted(a for a in up if not direct_context(a,q,kmax))
    locate={x:i for i,x in enumerate(cv)}
    @lru_cache(maxsize=65536)
    def ix(a):
        a=base.orbit(a)
        assert a in up
        return locate.get(a,-1)
    polys=[]
    for a in low:
        cot=tuple((C,ix(tuple(x+(i in C) for i,x in enumerate(a)))) for C in base.COTREES)
        for m in (None,*range(10)):
            cnt=Counter(j for C,j in cot if j>=0 and (m is None or m in C))
            if cnt:polys.append(cnt)
    print("unknown",len(cv),"equations",len(polys),flush=True)
    polys.sort(key=lambda z:(len(z),sorted(z.items())))
    select=[];others=[];p2={}
    for i,row in enumerate(polys):
        x=sum(1<<j for j,c in row.items() if c%2)
        while x:
            j=(x&-x).bit_length()-1
            if j in p2:x^=p2[j]
            else:
                p2[j]=x;select.append(i)
                break
        else:others.append(i)
    print("sparse ordering",len(select),"preselected GF(2) rows",flush=True)
    p=1009; piv={};chosen=[]
    assert all(p%d for d in range(2,32))
    for i in (*select,*others):
        row=dict(polys[i])
        while row:
            j=min(row)
            a=row.pop(j)
            if j not in piv:
                f=pow(a,-1,p)
                piv[j]={k:b*f%p for k,b in row.items()}
                chosen.append(i)
                break
            for k,b in piv[j].items():
                x=(row.get(k,0)-a*b)%p
                if x:row[k]=x
                else:row.pop(k,None)
        if len(piv)==len(cv):break
    import hashlib
    digest=hashlib.sha256(','.join(map(str,chosen)).encode()).hexdigest()
    print('pivot-row-index-sha256',digest,flush=True)
    assert digest=='4a26d53530262b675c28067b6e4a3935f6e14ffa625a614670e5c43ce48a7b97'
    import sys
    if '--witness' in sys.argv:
        for i in chosen: print(i)
    return len(piv),len(cv)

if __name__=="__main__":
    up=dict(representatives(F(13,2)))
    low=dict(representatives(F(11,2)))
    for k in (1,):
        rank=rank_shift(F(13,2),up,low,k)
        print("max numerator",k,"rank data",rank,flush=True)
        assert rank==(8081,8081)
