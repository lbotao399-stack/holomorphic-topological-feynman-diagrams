from itertools import product
from collections import Counter,defaultdict
from fractions import Fraction as F
EDGES=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(5,4),(4,0),(5,0))
def stack(sign, root):
 out=[]
 for (a,b),s in zip(EDGES,sign):
  r=[0]*6
  r[a]=1;r[b]=-s
  out.append(r if root else r[:5])
 return out
def rank(rows):
 out={}
 for row in rows:
  q=list(map(F,row))
  for k,r in sorted(out.items()):
   x=q[k]
   if x:q=[a-x*b for a,b in zip(q,r)]
  for i,a in enumerate(q):
   if a:
    out[i]=[x/a for x in q];break
 return len(out)
MT=[[i for i in range(9) if m>>i&1] for m in range(512)]
def realm(M):
 P=[rank([M[j] for j in row]) for row in MT]
 C=[m for m in range(1,512) if P[m]<len(MT[m]) and all(P[m^(1<<j)]==len(MT[m])-1 for j in MT[m])]
 return P,C
ordinary,oc=realm(stack([1]*9,False))
cnt=Counter(); samples=defaultdict(set)
for a,b,c,d in product([1,-1],repeat=4):
 s=[1,1,1,a,b,c,1,1,d]
 rr,cr=realm(stack(s,False))
 aug=stack(s,True)
 for m in range(1,512):
  es=MT[m]
  if len(es)!=ordinary[m]+rr[m]-1 or rr[m]!=rank([aug[j] for j in es]):continue
  block=1<<es[0]
  while 1:
   nxt=block
   for q in oc+cr:
    if q&m==q and q&block:nxt|=q
   if nxt==block:break
   block=nxt
  if block==m:
   tag='outer single' if len(es)==1 and min(es)>=6 else 'old proper' if m<63 else 'full old' if m==63 else 'outer triangle'
   cnt[tag,tuple(es),ordinary[m],rr[m]]+=1
   samples[tag].add(tuple(es))
for tag in samples:
 print(tag,'masks',len(samples[tag]),'rows',sum(v for k,v in cnt.items() if k[0]==tag),'counts',dict(Counter(len(e) for e in samples[tag])))
assert samples['outer triangle']=={(6,7,8)}
assert samples['outer single']=={(6,),(7,),(8,)}
assert samples['full old']=={tuple(range(6))}
for key,num in cnt.items():
 print(key,num)

assert len(cnt)==21
