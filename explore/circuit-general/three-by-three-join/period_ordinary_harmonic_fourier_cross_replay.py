#!/usr/bin/env python3
"""Compare harmonic reduction against ordinary Fourier coordinates."""
from collections import Counter
import period_external_hoffman_rank_replay as Q
from period_ordinary_simple_pole_Fourier import master
from period_ordinary_harmonic_reducer import ph,reduce
Q.FILES.update({'mzv14.prc.bz2':'20ccb929dd9f93953153f9da8af8a0c490d1877bc6ce641e6ba2a55393c1b6fd'})
T=Q.load()

def word_difference(n,p,q,mix):
 Q0=Counter(master(n,p,q,mix))
 for (mixed,k,d,l),c in reduce(n,p,q,mix).items():
  if mixed:
   for w,v in master(k,0,0,True).items():Q0[w]-=c*v
  else:
   for (a,b),e in ph(d,l).items():
    for w,v in master(k,a,b,False).items():Q0[w]-=c*e*v
 return {k:v for k,v in Q0.items() if v}
count=0; nonzero=0
for w in range(3,15):
 for n in range(1,(w-1)//2+1):
  d=w-1-2*n
  for p in range(d+1):
   for mix in (False,True):
    P=word_difference(n,p,d-p,mix)
    count+=1
    if P:
     nonzero+=1
     V=Q.coords(Q.linear(*[(v,Q.z(*k)) for k,v in P.items()]),T)
     assert not V,(w,n,p,d-p,mix,V)
 print('Validated up to weight',w,count,nonzero,flush=True)
print('All rational harmonic reductions agree with independently generated ordinary Fourier coordinates.')
