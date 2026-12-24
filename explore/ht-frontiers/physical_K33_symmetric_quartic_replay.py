import time
import argparse
from fractions import Fraction as F
from itertools import permutations
from htk.graph import Graph
from odd_three_point import integrate
from htk.topological_polynomial import BulkPolynomial,rational
graph=Graph(6,[(i,j) for i in range(3) for j in range(3,6)])
parser=argparse.ArgumentParser()
parser.add_argument("--fixture", choices=("1", "2"), default="1")
args=parser.parse_args()
last=-1 if args.fixture=="1" else 0
expected_scale=F(1) if args.fixture=="1" else F(2,5)
t0=time.monotonic()
b=BulkPolynomial(graph, [[-1],[0],[1],[-2],[last]],H=1,T=1, method="pfaffian")
print("density",len(b.numerator),b.power,"t",time.monotonic()-t0,flush=True)
P=sum((c[0]**4 for c in b.current_numerators),b.context.constant(0))*b.numerator
q=b.power+4
while P:
 Q,R=divmod(P,b.U)
 if R:break
 P=Q;q-=1
print("marked",len(P),q,"t",time.monotonic()-t0,flush=True)
rows=list(permutations(range(3)))
acts=list(set(tuple(3*a[i]+c[j] if not d else 3*a[j]+c[i] for i in range(3) for j in range(3)) for a in rows for c in rows for d in (0,1)))
P={tuple(map(int,k)):rational(v) for k,v in P.to_dict().items()}
orbs={}
while P:
 k,v=P.popitem()
 O={tuple(k[i] for i in a) for a in acts}
 z=v+sum(P.pop(u,0) for u in O)
 if z:orbs[min(O)]=z
print("orbits",len(orbs),"t",time.monotonic()-t0,flush=True)
ans=[F(0),F(0)]
for i,(k,v) in enumerate(sorted(orbs.items())):
 a=tuple(x+1 for x in k)
 w=integrate("K33",a,q)
 for j in (0,1):ans[j]+=v*w[j]
 if (i+1)%1000==0: print("done",i+1,"t",time.monotonic()-t0,flush=True)
print("ANSWER",ans,"t",time.monotonic()-t0)

assert ans==[expected_scale*F(-348389542,945945),expected_scale*F(43030957,1153152)]
