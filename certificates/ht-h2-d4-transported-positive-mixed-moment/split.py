from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from math import factorial
from functools import lru_cache
B=Path('rows.tsv').read_bytes()
assert sha256(B).hexdigest()=='9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
@lru_cache(None)
def triples(p):
 f=factorial
 return [(a+b,a+c,b+c,f(p)//(f(a)*f(b)*f(c))) for a in range(p+1) for b in range(p-a+1) for c in (p-a-b,)]
@lru_cache(None)
def beta(i,j,obs):
 f=factorial
 b=F(f(i)*f(j),f(i+j+1))
 return b*F(j-i,i+j+2) if obs else b
@lru_cache(None)
def row(a,b,c,d,e,f,p,q):
 return sum(g*h*beta(a+x,d+X,True)*beta(b+y,e+Y,False)*beta(c+z,f+Z,True)
  for x,y,z,g in triples(p) for X,Y,Z,h in triples(q))
L=B.decode().splitlines()
assert L[0].split()==['i','j','k','l','m','n','p','q','r','s','c']
from collections import defaultdict
tot=defaultdict(F)
for l in L[1:]:
 *I,p,q,k,l,c=map(int,l.split())
 tot[k,l]+=c*row(*I,p,q)
assert len(tot)==24 and tot[4,0]==F(55624021,419545526400)
for (k,l),m in sorted(tot.items()): print('moment',k,l,m,flush=True)
