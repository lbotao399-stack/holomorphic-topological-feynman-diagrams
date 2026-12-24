
from itertools import product,combinations
from collections import Counter,defaultdict
from hashlib import sha256
from k5_q15_geometry import orbit,converges,INC,POS
E=tuple(combinations(range(5),2))
def d(a,n):return tuple(sum(a[i] for i in S)-n for S in INC)
def rel(a,n,v,j):
    f=POS[tuple(sorted((v,j)))]
    K=tuple((POS[tuple(sorted((v,k)))],POS[tuple(sorted((j,k)))]) for k in range(5) if k not in (v,j))
    D=-3*n+4*a[f]+2*sum(a[r] for r,t in K);assert D%2
    R=Counter()
    for r,t in K:
        for w,sgn in ((f,-1),(t,1)):
            b=list(a);b[r]-=1;b[w]+=1;b=tuple(b)
            if not converges(b,n):return None
            R[orbit(b)]+=sgn*(n-2*a[w]-2)
    return D,tuple(sorted((b,c) for b,c in R.items() if c))

from fractions import Fraction as F
def cuts():
 L=[]
 for mask in range(1,(1<<10)-1):
  A=[i for i in range(10) if mask>>i&1];uf=list(range(5));rk=0
  def grab(k):
   while uf[k]!=k:k=uf[k]
   return k
  for i in A:
   v,j=E[i];v,j=grab(v),grab(j)
   if v!=j:rk+=1;uf[v]=j
  L.append((A,len(A)-rk))
 assert len(L)==1022
 return L
P=cuts()
def full(a,n,v,j):
 f=POS[tuple(sorted((v,j)))]
 R=rel(a,n,v,j)
 assert R is not None
 U=Counter(dict(R[1]));U[a]+=R[0]
 V=[a]
 for k in range(5):
  if k in (v,j):continue
  r=POS[tuple(sorted((v,k)))];t=POS[tuple(sorted((j,k)))]
  for u in (f,t):
   y=list(a);y[r]-=1;y[u]+=1;V.append(tuple(y))
 assert len(V)==7
 margin=min(2*sum(y[i] for i in S)-n*h for y in V for S,h in P)
 assert margin>0
 return U,margin
def witness(target,rows):
 n=19;target=tuple(map(int,target));q=Counter();ms=[]
 for c,label,v,j in rows:
  a=tuple(map(int,label));u,m=full(a,n,v,j);ms.append(m)
  for b,z in u.items():q[b]+=c*z
 assert {b:z for b,z in q.items() if z and min(d(b,n))>=3}=={target:1}
 rhs=tuple(("".join(map(str,a)),-z) for a,z in sorted(q.items()) if z and a!=target)
 print("EXACT SINGLETON MOD MIN<=2",target,"coefficients",rows,"RHS",rhs,"cut margins",ms)

D19={tuple(map(int,"1289889282")):(F(4286294737,9592728924979200),-F(1726856703,38280596832649216)),tuple(map(int,"1289899281")):(-F(8949931,120916751155200),F(184041,18691697672192))}
D19[tuple(map(int,"1289989272"))]=(F(4286294737,8393637809356800),-F(1726856703,33495522228568064))
D19[tuple(map(int,"2288828829"))]=(-F(1300068741941,5180073619488768000),F(304219773,11962686510202880))
known=set(D19);pool=set(known)
for a in list(known):
 for i,x in enumerate(E):
  for j,y in enumerate(E):
   if i==j or not set(x)&set(y):continue
   b=list(a);b[i]-=1;b[j]+=1;b=tuple(b)
   if converges(b,19):pool.add(orbit(b))
cand=[]
for a in sorted(pool):
 for v in range(5):
  for j in range(5):
   if v==j or rel(a,19,v,j) is None:continue
   U,m=full(a,19,v,j)
   R={b:c for b,c in U.items() if c and min(d(b,19))>0}
   Z=set(R)-known
   if len(Z)!=1 or not set(R)&known:continue
   y=min(Z);coef=R[y]
   recipe=tuple((b,-F(c,coef)) for b,c in sorted(U.items()) if c and b!=y)
   cand.append((len(recipe),y,a,v,j,coef,recipe))
print("NUMERIC ONE-ROW",len(cand),"unique",len({w[1] for w in cand}))
for w in sorted(cand)[:15]:print(w)
from k5_nonpositive_deficit_examples import calculate
from functools import lru_cache
@lru_cache(None)
def coeff(a):
    if a in D19:return D19[a]
    ds=d(a,19)
    assert min(ds)<=0
    k,_,c,w=min((-ds[w],-sum(ds[i]>0 for i in range(5) if i not in(c,w)),c,w)
                  for c in range(5) for w in range(5) if c!=w and ds[w]<=0)
    Y=calculate(a,c,w,k,19)
    print("DIRECT MAP","".join(map(str,a)),ds,c,w,k,Y,flush=True)
    return Y
out={};manifest=[]
for cnt,y,a,v,j,coef,tr in sorted(cand):
    m="".join(map(str,y))
    assert len(tr)==cnt and all(b in D19 or min(d(b,19))<=0 for b,c in tr)
    co=tuple(sum((w*coeff(b)[i] for b,w in tr),F(0)) for i in (0,1))
    if y in out:assert out[y]==co
    else:out[y]=co
    print("Q19 EXACT NUMERIC",m,"source","".join(map(str,a)),v,j,"rhs",co,flush=True)
    for b,c in tr:
      manifest.append(f"{m}\t{''.join(map(str,a))}\t{v}\t{j}\t{''.join(map(str,b))}\t{c}\n")
z=''.join(manifest)
print("DIRECT RECIPE SHA",sha256(z.encode()).hexdigest(),flush=True)
print("DIRECT RECIPE BEGIN\n"+z+"DIRECT RECIPE END",flush=True)

expected={
 tuple(map(int,"2279828829")):(-F(10274756209,40289461484912640),F(17320069481,669910444571361280)),
 tuple(map(int,"2288828739")):(-F(14148896087,61667543089152000),F(4449662063,191402984163246080))
}
assert out==expected
assert sha256(z.encode()).hexdigest()=="d024c438163f0e94eeb51b7bb9fd47417894a9b6e878ec3e3bed32d408158a3d"
