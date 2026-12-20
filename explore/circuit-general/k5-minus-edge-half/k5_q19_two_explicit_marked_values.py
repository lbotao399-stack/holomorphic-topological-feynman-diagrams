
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

from k5_q7 import COTREES
from k5_nonpositive_deficit_examples import calculate
from functools import lru_cache
D19={
tuple(map(int,"1289889282")):(F(4286294737,9592728924979200),-F(1726856703,38280596832649216)),
tuple(map(int,"1289899281")):(-F(8949931,120916751155200),F(184041,18691697672192)),
tuple(map(int,"1289989272")):(F(4286294737,8393637809356800),-F(1726856703,33495522228568064)),
tuple(map(int,"2288828829")):(-F(1300068741941,5180073619488768000),F(304219773,11962686510202880)),
tuple(map(int,"2279828829")):(-F(10274756209,40289461484912640),F(17320069481,669910444571361280)),
tuple(map(int,"2288828739")):(-F(14148896087,61667543089152000),F(4449662063,191402984163246080))}
cases=(
 ("2288837739","1188727728",((2,-2),(4,1))),
 ("2279837829","1178727828",((0,1),(7,-1),(8,-1))),
)
@lru_cache(None)
def margin(a,n):
 m=min(2*sum(a[i] for i in S)-n*h for S,h in P)
 assert m>0 and converges(a,n)
 return m
@lru_cache(None)
def coeff(a,n):
 if n==19 and a in D19:return D19[a]
 ds=d(a,n);assert min(ds)<=0
 k,_,c,w=min((-ds[w],-sum(ds[i]>0 for i in range(5) if i not in(c,w)),c,w)
              for c in range(5) for w in range(5) if c!=w and ds[w]<=0)
 CB=calculate(a,c,w,k,n)
 return CB
manifest=[];out={}
import sys
select=sys.argv[-1] if sys.argv[-1] in {t for t,a,z in cases} else None
for tg,src,tags in cases:
 if select and tg!=select:continue
 t=tuple(map(int,tg));a=tuple(map(int,src));R=Counter();marg=margin(a,17);assert d(a,17).count(0)==2
 for C in COTREES:
    b=tuple(x+(i in C) for i,x in enumerate(a));marg=min(marg,margin(b,19))
    k=sum(q for j,q in tags if j in C)
    if k:R[orbit(b)]+=k
 assert {b:c for b,c in R.items() if c and b not in D19 and min(d(b,19))>0}=={t:1}
 lower=sum(F(2*a[j]*q,17) for j,q in tags);assert lower==-F(18,17)
 known=sorted(("".join(map(str,b)),z) for b,z in R.items() if z and b in D19)
 print("MARKED EXACT INPUTS",tg,src,tags,"upper known seeds",known,"other terms",sum(c!=0 and b!=t for b,c in R.items()),"all-cuts margin",marg,flush=True)
 B=coeff(a,17);ans=[lower*c for c in B]
 manifest.append(f"{tg}\t17\t{src}\t{lower}\n")
 for j,(b,c) in enumerate(sorted(R.items())):
    if b==t or not c:continue
    C=coeff(b,19)
    for i,v in enumerate(C):ans[i]-=c*v
    manifest.append(f"{tg}\t19\t{''.join(map(str,b))}\t{-c}\n")
 out[tg]=tuple(ans)
 print("MARKED EXACT VALUE",tg,"lower",B,"value",tuple(ans),flush=True)
z=''.join(manifest);print("MARKED MANIFEST SHA",sha256(z.encode()).hexdigest(),flush=True)
print("MARKED MANIFEST BEGIN\n"+z+"MARKED MANIFEST END",flush=True)

expected={
 "2288837739":(-F(1583513921711,863345603248128000),F(14450391857,77757462316318720)),
 "2279837829":(-F(14148896087,53959100203008000),F(635666009,23925373020405760))}
assert out=={a:q for a,q in expected.items() if select is None or a==select}
if select:
 pin={"2288837739":"bdf7c7bdc37ca5cdc5831fbaa7b868d47838664c05a34c0299948e13bbb01dc7",
      "2279837829":"91cec574b0cbbc2f4c1d6c5d40788150d0601a4f760bd3230d6d5929485e23d2"}
 assert sha256(z.encode()).hexdigest()==pin[select]
assert expected["2279837829"]==tuple(F(8,7)*v for v in D19[tuple(map(int,"2288828739"))])
