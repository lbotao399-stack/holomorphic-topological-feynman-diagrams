import sympy as S
import hashlib
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sys
@lru_cache(None)
def ipow(j):
 if j==1:return (),F(1)
 if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)
 a,b=ipow(j-1);r=j-1
 return ((F(1,2*r),r,-r),*((F(2*j-3,2*j-2)*x,i,m) for x,i,m in a)),F(2*j-3,2*j-2)*b
@lru_cache(None)
def ch(k,l,A,B):
 T=A+B+A*B;BB=1+B;CC=1+A
 al=F(3,2)+k;be=1/al
 for h in range(1,6-k):be*=h/(al+h)
 M,N=k+1,l+1
 a=b=F()
 for h in range(7-N):
  z0=2*be*comb(6-N,h)*(-1)**h
  for j in range(N+h+1):
   u,v=ipow(7-M-j);c=z0*comb(N+h,j)*(-1)**(N+h-j);q=k+l+h
   for x,i,m in u:a+=c*x*T**(q+i)*BB**(l-k+5+m)*CC**(5+m)
   if v:b+=c*v*T**q*BB**(l-k+5)*CC**5
 return a,b

e=S.symbols('e',positive=True);i=S.I
a=101*i/100;T=-9999*i*e/10000;b=(T-a)/(1+a);y0=-T/(a-T)
data=Path(sys.argv[1]).read_bytes()
digest=hashlib.sha256(data).hexdigest()
full=digest=='9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
assert full or digest=='dac7b099d726798ff9c7ef2d8dab72af7766b6bb8768deb06c574ba3eb55128b'
rows={tuple(v[:-1]):v[-1] for v in [list(map(int,l.split())) for l in data.decode('ascii').splitlines()[1:]]}
assert len(rows)==(15842 if full else 48)
assert min(I+K+P+Q for I,J,K,L,M,N,P,Q,r,s in rows)==6
group={}
for (I,J,K,L,M,N,P,Q,r,s),c in rows.items():
 if I or K+P+Q!=6:continue
 h=S.cancel(c*(b*y0)**J*a**L*(b*(1-y0))**M*(b*y0)**P*(-a**2/(1+a))**Q,extension=i)
 group[r,s]=group.get((r,s),0)+h
assert set(group)=={(4,0),(4,1),(4,2)}
ans=[0,0]
for (r,s),h in group.items():
 for j,v in enumerate(ch(r,s,a,b)):ans[j]+=h*v

K=(-S.Rational(254213050181413038077919129936559239051099702104407718036260883362616097,243995328700373442960674330678693359375000000000000000000000000000000000000)
   +i*S.Rational(2725658529167381681760632419979043433687343341167519108432540508525221,2439953287003734429606743306786933593750000000000000000000000000000000000))
assert S.cancel(ans[0] - e**11*K*(e+10000*i/9999),extension=i)==0
assert S.cancel(ans[1],extension=i)==0
assert S.re(K)<0
print('PASS symbolic: nonzero source z^6 for every epsilon>0 on w=i/100; Euler-master coefficient exactly zero')
