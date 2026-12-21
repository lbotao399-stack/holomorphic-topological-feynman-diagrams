"""Independent rational replay: Gaussian elimination and shifted-power Bernstein."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json
import sys

bounds={k:tuple(map(F,v)) for k,v in json.loads(Path(sys.argv[1]).read_text()).items()}
keys=tuple(sorted(bounds))
def plus(*rows):
    return tuple(sum(xs) for xs in zip(*rows,strict=True))
def times(v,s):
    return tuple(s*q for q in v)
def basis(k):
    return tuple(F(key==k) for key in keys)
def enclose(v):
    pairs=[sorted((w*l,w*u)) for w,(l,u) in zip(v,(bounds[k] for k in keys),strict=True)]
    return tuple(map(sum,zip(*pairs,strict=True)))

def interpolate(jets,samples):
    n=len(jets)+len(samples)
    left=[[F(i==j) for j in range(n)] for i in range(len(jets))]
    right=list(jets)
    for x,q in samples:
        left.append([x**j for j in range(n)])
        right.append(q)
    for i in range(n):
        p=next(j for j in range(i,n) if left[j][i])
        left[i],left[p]=left[p],left[i]
        right[i],right[p]=right[p],right[i]
        d=1/left[i][i]
        left[i]=[d*x for x in left[i]]
        right[i]=times(right[i],d)
        for j in range(n):
            if i!=j and (d:=left[j][i]):
                left[j]=list(plus(left[j],times(left[i],-d)))
                right[j]=plus(right[j],times(right[i],-d))
    return right

a=[basis(f'A{k}') for k in range(8)]
s=[plus(basis(f'B{k}'),times(a[k],-F(k*(k-1),12))) for k in range(7)]
samples=lambda k,n:[(F(1,r),basis(f'C{r}_{k}')) for r in range(1,n+1)]
c={k:interpolate([a[k],s[k]],samples(k,6-k)) for k in range(2,7)}
c[7]=[a[7]]
# Second Taylor coefficient at fixed raw source 1000; only k=1 carries T1.
choose=lambda n,k:comb(n,k) if 0<=k<=n else 0
from itertools import combinations
H2=plus(*(times(basis(f'N{k}'),-sum((-1)**(k-5)*__import__('math').prod(u) for u in combinations(range(1,k+1),k-5))/F(factorial(k))) for k in (5,6,7)))
def secondmoment_terms(k):
    return (F(1),1000*k+F(choose(k,2),6),
            1000**2*choose(k,2)+F(1000*(k-2)*choose(k,2),6)+F(choose(k,4),12))
V=plus(H2,*[times(q,-secondmoment_terms(k)[2-j]) for k,coeffs in c.items() for j,q in enumerate(coeffs[:3])],
       times(a[1],-secondmoment_terms(1)[2]),times(s[1],-secondmoment_terms(1)[1]))
T0=basis('T0'); T1=plus(V,times(T0,-1))
c[1]=interpolate([a[1],s[1],T1],samples(1,4))
c[0]=interpolate([a[0],s[0],T0],samples(0,4)+[(F(1,5),plus(basis('J'),times(T1,-F(4824,15625))))])
assert tuple(round(q) for q in enclose(T1)) == (-1829051145,1829051148)

def weights(n,i,l,u):
    return [sum(F(comb(p,j)*comb(i,j),comb(n,j))*l**(p-j)*(u-l)**j for j in range(min(i,p)+1)) for p in range(n+1)]
def family_box(T,H,d):
    n=7-d
    ws=[weights(n,i,*H) for i in range(n+1)]
    out=[]
    for it in range(8):
        t=weights(7,it,*T)
        rows=[times(plus(*(times(q,t[j]) for j,q in enumerate(c[k]))),F(factorial(k),factorial(k-d))) for k in range(d,8)]
        out.extend(enclose(plus(*(times(q,w) for q,w in zip(rows,row,strict=True)))) for row in ws)
    return (min(x[0] for x in out),max(x[1] for x in out))

absu=lambda x:max(map(abs,x))
r=13739766
T=(F(0),F(1,r))
coef=[ [enclose(plus(*(times(q,weights(7,it,*T)[j]) for j,q in enumerate(c[k])))) for it in range(8)] for k in range(8) ]
assert max(u for l,u in coef[7])+sum(max(map(absu,coef[k]))*F(6)**(k-7) for k in range(7))<0
t=T[1]; heat={2:t/6,4:t**2/12,6:5*t**3/72+t**5/126}
cells=[]
def test(l,u,s,d,depth=4):
    l,u=F(l),F(u)
    M={i:family_box(T,(l,u),i) for i in {d,*(j+d for j in heat),*(heat if d else ())}}
    e=sum(m*u**j*absu(M[j+d])/factorial(j) for j,m in heat.items())
    if d:e+=sum(j*m*u**(j-1)*absu(M[j])/factorial(j) for j,m in heat.items())
    margin=min(s*q for q in M[d])-e
    if margin>0:
        cells.append((l,u,s,d,margin))
        return
    assert depth,(l,u,s,d,margin)
    mid=(l+u)/2
    test(l,mid,s,d,depth-1);test(mid,u,s,d,depth-1)
for l,u,s,d in [(0,'0.002',-1,0),('0.002','0.006',1,1),('0.006','3.5',1,0),('3.5','4.1',-1,1),('4.1',6,-1,0)]:test(l,u,s,d)
assert len(cells)==7 and min(q[-1] for q in cells)>F('4.50e-13')
print(f'PASS r >= {r}; {len(cells)} sign cells; minimum exact margin > 4.50e-13')
