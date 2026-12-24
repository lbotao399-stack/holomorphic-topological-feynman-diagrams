from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

J=json.loads(Path('paired_affine_inputs.json').read_text())
raw=Path('paired_first_three.log').read_text()+Path('paired_first_six.log').read_text()
rows=sorted(l.split() for l in raw.splitlines() if l.startswith('final '))
assert len(J['polys'])==8 and len(J['variables'])==36
assert [int(a[1]) for a in rows]==list(range(1,6))
zlo,zhi=F('3.63151'),F('3.86287')
dmax=F(1,1600)
bounds=[]
for a,l in enumerate(rows,1):
 t=F(1,a)
 h=(F(19),F(12),F(9),F(73,10),F(33,5))[a-1]
 upper=(F(15),F(15),F(15),F('12.64')+4*(zhi-zlo),F('12.51')+4*(zhi-zlo))[a-1]
 assert zhi+upper/a+dmax<h
 m=[F(1),t/6,t*t/12,5*t**3/72+t**5/126]
 def r(d):return sum(comb(d,2*i)*h**(d-2*i)*4**(2*i)*m[i] for i in range(d//2+1))
 def c(k):
  D={}
  for i,p in enumerate(J['polys'][k]):
   for v,x in p.items():D[v]=D.get(v,0)+F(x)*t**i
  lo=hi=F(0)
  for v,x in D.items():
   vv=[x*F(e) for e in J['variables'][v]]
   lo+=min(vv);hi+=max(vv)
  return max(abs(lo),abs(hi))+sum(t**i for i in range(8-k))/10**9
 M=F(39,10)**7/a*sum(k*c(k)*r(k-1) for k in range(1,8))
 mu=F(l[5])
 assert mu>0 and M>0
 bounds.append(mu/M)
 print(a,-(-M.numerator//M.denominator),int(10**9*mu/M),flush=True)
gamma=F(373563,10**9)
assert min(bounds)>gamma
K=F(320,3)
def rho(s):return (s-2*K-F(300,s))/(s+K)
s=94100
ds=[F('3.39794'),F('3.22794'),F('3.12794'),F('2.99794'),F('2.91794')]
assert max(2*b*D/(1-F(2*b,s))**2 for b,D in enumerate(ds,2)) < F('35.025')
assert rho(s)>F('.9966') and F('.9966')*gamma*s>F('35.025')
for s,b,lim,loss,dx,dt_limit in [(1060,7,F('0.03089'),F(23,4),F(9,8000),F(33,25)),(1250,8,F('0.02709'),F(5),F(19,20000),F(13,10))]:
 assert F(7,6)/(s-16)<dx
 assert F(1,4)-F(29,s)-K*dx>0
 assert (F(7,6)+(2*b+K)*dx)/(1-F(2*b,s))<dt_limit
 assert rho(s)*(lim-loss*dx)>2*b*dt_limit/s
print('PASS exact paired cutoff guards at 94100, 1060 and 1250')
