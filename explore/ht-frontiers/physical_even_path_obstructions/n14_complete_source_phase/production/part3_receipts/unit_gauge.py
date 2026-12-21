from fractions import Fraction as F
from math import comb
from pathlib import Path
import json, sys
C=[tuple(map(F,row)) for row in json.loads(Path(sys.argv[1]).read_text())['coefficients']]
def interval(x,r):return tuple(sorted(z*r for z in x))
def add(T):
 return tuple(sum(v[k] for v in T) for k in (0,1))
def sign(T):return int(T[0]>0)-int(T[1]<0)
m=[F(1)]+[F(0)]*7
for _ in range(6):m=[sum(F(comb(j,k))*m[k]/(j-k+1) for k in range(j+1)) for j in range(8)]
m=[v/3**k for k,v in enumerate(m)]
assert m[:3]==[F(1),F(1),F(19,18)]
def a(w,y):
 return add([interval(c,sum(F(comb(j,k))*m[k]*y**k*w**(j-k) for k in range(j+1))) for j,c in enumerate(C)])
print('boundary at unit gauge', [float(v) for v in a(F(0),F(1))])
left,right=F(0),F(12)
assert sign(a(left,F(1)))==1 and sign(a(right,F(1)))==-1
l,h=left,right
for _ in range(18):
 mid=(l+h)/2
 if sign(a(mid,F(1)))==1:l=mid
 else:h=mid
lower=l
l,h=lower,right
for _ in range(18):
 mid=(l+h)/2
 if sign(a(mid,F(1)))==-1:h=mid
 else:l=mid
upper=h
assert sign(a(lower,F(1)))==1 and sign(a(upper,F(1)))==-1
print('positive unit-gauge root witness raw xi',str(3*lower),str(3*upper),float(3*lower),float(3*upper))
