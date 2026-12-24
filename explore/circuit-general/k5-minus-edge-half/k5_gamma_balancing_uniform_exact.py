import sys
from pathlib import Path
core_directory = Path(__file__).resolve().parent.parent / "cores"
if core_directory.is_dir():
    sys.path.insert(0, str(core_directory))
from fractions import Fraction as F
from itertools import combinations
from k5_q7 import orbit, gamma_prod, convert
from k5_complete import ratio
from odd_three_point import _position_integral, _unit_star
from k5_q15_geometry import converges, INC
from hashlib import sha256

E=tuple(combinations(range(5),2))
def data(m,p,balanced):
 n=2*m+1;q=F(n,2);b=q-2
 a=(2,2,m-1,m-1,m-1,p,m+1-p,m-p,p+1,m)
 if balanced:a=a[:2]+(m,m-2)+a[4:]
 beta=tuple(q-v for v in a)
 assert all(0<v<q for v in beta)
 X=(F(1,2) if balanced else F(3,2),b,q-1)
 Z=(m-1 if balanced else m-2,1,2)
 Y=(q-p,F(3,2),q-1)
 direct=(p+F(1,2),0,0)
 assert all(all(0<v<q for v in T) and sum(T)>q for T in (X,Z,Y))
 assert converges(a,n)
 g,pi=ratio(beta+(q-1,2,q-1),X+Z+Y+(direct[0],b,1,1));assert pi==4
 return a,(X,Z,Y),direct,q,g

def evaluate(m,p,bal):
 a,S,T,q,g=data(m,p,bal)
 vals=_position_integral(S,T,q)
 return ''.join(map(str,orbit(a))),tuple(g*v for v in vals)

L=[]
for m in range(3,10):
 n=2*m+1
 for p in range(1,m//2+1):
  A,a=evaluate(m,p,False);B,b=evaluate(m,p,True)
  assert tuple(x*F(m-1,m-2) for x in a)==b
  print(n,p,A,a,B,b,flush=True)
  for w,v in sorted(((A,a),(B,b))):L.append(f"{n}\t{p}\t{w}\t{v[0]}\t{v[1]}\n")
print("BODY SHA",sha256(''.join(L).encode()).hexdigest())
