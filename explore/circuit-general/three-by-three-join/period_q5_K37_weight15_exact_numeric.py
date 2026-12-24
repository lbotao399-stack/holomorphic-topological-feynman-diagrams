import mpmath as m
from functools import lru_cache
m.mp.dps=47
@lru_cache(None)
def z(*ix):
 if len(ix)==1:return m.zeta(ix[0])
 N=25000
 A=[m.mpf(1)]*(N+1)
 for p in ix[::-1]:
  B=[m.mpf(0)]*(N+1)
  for j in range(1,N+1):B[j]=B[j-1]+A[j-1]/j**p
  A=B
 return A[N]
from fractions import Fraction as F
def val(rows):
 s=m.mpf(0)
 for c,a in rows:
  c=F(c)
  t=m.mpf(c.numerator)/c.denominator
  for d in a:t*=z(*d) if isinstance(d,tuple) else z(d)
  s+=t
 return s
from fractions import Fraction
import re
E={(b'z2^6', b'z3'): Fraction(-46463104, 1576575), (b'z2^5', b'z5'): Fraction(92140288, 444675), (b'z2^4', b'z7'): Fraction(-1203376, 28875), (b'z2^3', b'z3^3'): Fraction(-384, 77), (b'z2^3', b'z9'): Fraction(-1032376, 525), (b'z2^2', b'z3^2', b'z5'): Fraction(368, 11), (b'z2^2', b'z3', b'z5z3'): Fraction(256, 11), (b'z11', b'z2^2'): Fraction(264082, 33), (b'z2^2', b'z5z3z3'): Fraction(-640, 11), (b'z2', b'z3^2', b'z7'): Fraction(4160, 11), (b'z2', b'z3', b'z5^2'): Fraction(1280, 11), (b'z2', b'z3', b'z7z3'): Fraction(960, 11), (b'z2', b'z5', b'z5z3'): Fraction(-1680, 11), (b'z13', b'z2'): Fraction(9534731, 330), (b'z2', b'z7z3z3'): Fraction(-320, 11), (b'z2', b'z5z5z3'): Fraction(448, 11), (b'z3^5',): Fraction(32, 33), (b'z3^2', b'z9'): Fraction(-67750, 99), (b'z3', b'z5', b'z7'): Fraction(11840, 33), (b'z3', b'z9z3'): Fraction(-4640, 99), (b'z3', b'z6z4z1z1'): Fraction(-160, 11), (b'z5^3',): Fraction(-68167, 105), (b'z5', b'z7z3'): Fraction(8, 1155), (b'z5z3', b'z7'): Fraction(1622, 5), (b'z15',): Fraction(-58924193549, 950400), (b'z9z3z3',): Fraction(1832, 99), (b'z7z3z5',): Fraction(3571, 165), (b'z6z4z3z1z1',): Fraction(-160, 11)}
total=m.mpf(0)
for mon,c in E.items():
 t=m.mpf(c.numerator)/c.denominator
 for f in mon:
  s,_,h=f.decode().partition('^')
  ns=tuple(map(int,re.findall(r'z(\d+)',s)))
  t*=z(*ns)**int(h or 1)
 total+=t
print('Exact arithmetic evaluation, direct descending sums:',total)
