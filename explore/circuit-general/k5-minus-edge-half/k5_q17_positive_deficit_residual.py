#!/usr/bin/env python3
"""Regenerate the exact q17 residual using only direct analytic seeds; no peel."""
from collections import Counter
from itertools import permutations
from math import gcd
from k5_q15_geometry import enumeration,orbit,POS,INC
from k5_q17_matching_probe import residual_rows
n=17
def original_rows(dom,where,fix):
    choices=[]
    for v,j in permutations(range(5),2):
        d=POS[tuple(sorted((v,j)))]
        ops=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))])
                  for k in range(5) if k not in (v,j))
        choices.append((d,ops))
    for i,a in enumerate(dom):
        ds=tuple(sum(a[e] for e in group)-n for group in INC)
        if min(ds)<0 or sum(d==0 for d in ds)>1:continue
        cache={}
        def shifted(r,t):
            k=(r,t)
            if k not in cache:
                b=list(a);b[r]-=1;b[t]+=1
                cache[k]=where.get(orbit(tuple(b)))
            return cache[k]
        for d,ops in choices:
            if a[d]>=n//2 or any(a[r]<=1 or a[t]>=n//2 for r,t in ops):
                continue
            row=Counter()
            if i not in fix:
                row[i]=-3*n+4*a[d]+2*sum(a[r] for r,t in ops)
            for r,t in ops:
                for z,mul in ((d,-1),(t,1)):
                    k=shifted(r,z)
                    if k is None:break
                    if k not in fix:row[k]+=mul*(n-2*a[z]-2)
                else:continue
                break
            else:
                row={j:c for j,c in row.items() if c}
                if row:
                    o=tuple(sorted(row.items()))
                    g=gcd(*row.values())
                    if o[0][1]<0:g=-g
                    yield tuple((j,c//g) for j,c in o)




from hashlib import sha256
n=17
D=sorted(enumeration(n));where={a:i for i,a in enumerate(D)}
def deficits(a):return tuple(sum(a[e] for e in group)-n for group in INC)
ds=[deficits(a) for a in D]
active=bytearray(min(x)>0 for x in ds)
fix={i for i,b in enumerate(active) if not b}
cap=Counter((min(x),sum(z==0 for z in x)) for x in ds)
print("allowed rows sources",sum(min(x)>=0 and sum(z==0 for z in x)<=1 for x in ds),"direct",len(fix),flush=True)
rows=sorted(set(original_rows(D,where,fix)))
left,ix,R=residual_rows(rows,active)
lab=sha256()
for j,i in enumerate(left):
    a=D[i]
    lab.update(f"{j}\t{''.join(map(str,a))}\t{int(a.count(8)==5)}\n".encode())
hh=sha256()
for j,r in enumerate(R):hh.update((str(j)+"\t"+",".join(f"{i}:{c}" for i,c in r)+"\n").encode())
assert lab.hexdigest()=="ad8e612136a4cb47e6badbe1f12679b1ed047b5bc7234f4d576fd49d1c43d7e7"
assert hh.hexdigest()=="a229c05524f29048a696f8ab1f4648e75a3cd7d7048b8da2e5e4a969c11a74f7"
print("EXACT OLD SHA",lab.hexdigest(),hh.hexdigest(),flush=True)
print("positive sorted deficit partitions",Counter(tuple(sorted(ds[i])) for i in left),flush=True)
