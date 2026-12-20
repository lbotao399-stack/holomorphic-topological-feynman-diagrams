#!/usr/bin/env python3
"""Exact q=4 negative-deficit scalar-period reductions."""
from collections import Counter
from functools import lru_cache
from itertools import permutations
from verify_weighted import G, R, stars, powers, valid, rows, gamma, F, prod

U=(1,4,5)
V=(2,6,7)
G_PERMS=[]
for sw in (False,True):
    for r in permutations((3,4,5)):
        relabel=[1,0,2,*r] if sw else [0,1,2,*r]
        G_PERMS.append(tuple(G.index(tuple(sorted((relabel[i],relabel[j])))) for i,j in G))


@lru_cache(None)
def canon(a):
    return min(tuple(a[i] for i in p) for p in G_PERMS)


@lru_cache(None)
def rowtest(E,a,q):
    return valid(rows(E),a,q)


def supported(a,q):
    a0,a1=(sum(a[i] for i in ids) for ids in ((0,1,4,5),(0,2,6,7)))
    return max(a0,a1)<=2*q or min(sum(a[i] for i in row) for row in stars)<=q


def ibp(a,q,v):
    """Return original J columns and deleted-edge J columns, with signs."""
    b=tuple(q-x for x in a)
    X,Y=(U,V) if v==0 else (V,U)
    raw=Counter({b:2*q-2*b[0]-sum(b[i] for i in X)})
    for i,j in zip(X,Y):
        for k,c in ((0,-b[i]),(j,b[i])):
            w=list(b)
            w[i]+=1
            w[k]-=1
            raw[tuple(w)]+=c
    full=Counter()
    deletion=Counter()
    for bb,c in raw.items():
        if not c:continue
        if min(bb)<0 or max(bb)>=q:return None
        aa=tuple(q-x for x in bb)
        if 0 in bb:
            k=bb.index(0)
            E=G[:k]+G[k+1:]
            cc=aa[:k]+aa[k+1:]
            if not rowtest(E,cc,q):return None
            deletion[k,cc]+=c
        else:
            if not valid(R,aa,q):return None
            full[canon(aa)]+=c
    return {aa:c for aa,c in full.items() if c},dict(deletion)


def normalize_q4_leaf(k,a,q):
    E=G[:k]+G[k+1:]
    c=F(gamma(q),prod(gamma(q-x) for x in a))
    if k==0:
        u=(0,1,2)
        v=(3,4,5)
        R0=min(tuple(a[E.index(tuple(sorted((i,j))))] for i in A for j in B)
               for S,T in [(u,v),(v,u)]
               for A in permutations(S) for B in permutations(T))
        return "K33",R0,c
    cross=G[k]
    w=next(v for v in cross if v in (3,4,5))
    rest={e:a0 for e,a0 in zip(E,a) if w not in e}
    arms=[(sum(e)-w,a0) for e,a0 in zip(E,a) if w in e]
    (x,p),(y,t)=arms
    assert len(arms)==2 and x!=y and tuple(sorted((x,y))) not in rest
    rest[tuple(sorted((x,y)))]=p+t
    c*=F(gamma(p)*gamma(t),gamma(p+t))
    assert rowtest(tuple(rest),tuple(rest.values()),q)
    deg=Counter(i for e in rest for i in e)
    assert sorted(deg.values())==[3,3,3,3,4]
    hub=next(v for v in deg if deg[v]==4)
    def get(i,j):
        return rest[tuple(sorted((i,j)))]
    rim=min(tuple(get(hub,x) for x in z)+tuple(get(i,j) for i,j in zip(z,z[1:]+z[:1]))
            for z in permutations(tuple(x for x in deg if x!=hub))
            if all(tuple(sorted((i,j))) in rest for i,j in zip(z,z[1:]+z[:1])))
    return "W4",rim,c


def solve(q):
    good={canon(a) for a in powers(10,5*q,q-1) if valid(R,a,q)}
    target_space={a for a in good if not supported(a,q)}
    piv={}
    relations={}
    for a in sorted(good):
        for v in (1,0):  # enumerate the two endpoint derivatives
            t=ibp(a,q,v)
            if t is None:continue
            relations[a,v]=t
            row={x:F(c) for x,c in t[0].items() if x in target_space}
            co=Counter({(a,v):F(1)})
            while row:
                k=min(row)
                d=row[k]
                if k not in piv:
                    piv[k]=({x:c/d for x,c in row.items()},{e:c/d for e,c in co.items() if c})
                    break
                rr,rrco=piv[k]
                for x,c in rr.items():
                    w=row.get(x,0)-d*c
                    if w:row[x]=w
                    else:row.pop(x,None)
                for e,c in rrco.items():co[e]-=d*c
    found={}
    for v in sorted(piv,reverse=True):
        row,co=piv[v];co=Counter(co)
        for k,d in list(row.items()):
            if v==k or k not in piv:continue
            rr,rrco=piv[k]
            for x,c in rr.items():
                w=row.get(x,0)-d*c
                if w:row[x]=w
                else:row.pop(x,None)
            for e,c in rrco.items():co[e]-=d*c
        co={e:c for e,c in co.items() if c}
        piv[v]=(row,co)
        if len(row)>1:continue
        leaves=Counter()
        for source,r in co.items():
            f,dl=relations[source]
            for a,c in f.items():leaves["G",a]+=r*c*F(gamma(q),prod(gamma(q-x) for x in a))
            for (k,a),c in dl.items():
                style,p,normal=normalize_q4_leaf(k,a,q)
                leaves[style,p]+=r*c*normal
        tn=leaves.pop(("G",v))
        assert tn==F(gamma(q),prod(gamma(q-x) for x in v))
        assert all(supported(a,q) for (style,a),c in leaves.items() if style=="G" and c)
        found[v]=(co,{p:-c/tn for p,c in leaves.items() if c})
    return len(good),len(good-target_space),len(relations),len(piv),found


if __name__=="__main__":
    expected=[
     (3,1,1,3,2,2,3,3,1,1),
     (3,1,1,3,2,3,3,2,1,1),
     (3,1,2,2,1,3,2,3,2,1),
     (3,1,2,2,2,2,1,3,2,2),
     (3,1,2,2,2,3,1,3,2,1),
    ]
    n,s,nr,r,found=solve(4)
    assert (n,s,r)==(429,227,140) and sorted(found)==expected
    print("orbits, initially supported, admissible position relations, restricted exact rank, new orbits:",
           n,s,nr,r,len(found))
    for a,(co,leaves) in sorted(found.items()):
        print(a,"IBP steps",len(co),"leaves",dict(Counter(style for style,_ in leaves)))
    t=(3,1,2,2,2,2,1,3,2,2)
    co,leaves=found[t]
    assert len(co)==9
    print("shortest explicit equation for",t)
    for (style,a),c in sorted(leaves.items()):print(c,style,a)
