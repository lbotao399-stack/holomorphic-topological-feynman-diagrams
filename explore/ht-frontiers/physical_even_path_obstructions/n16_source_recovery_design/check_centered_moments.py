from fractions import Fraction as F
from math import comb
for m in (2,3,4,8,16,31):
 u=[F(1)]+[F(0)]*6
 for _ in range(m):
  u=[sum(comb(k,j)*u[j]*F(1,k-j+1) for j in range(k+1)) for k in range(7)]
 a=[sum(comb(k,j)*(-1)**(k-j)*F(2,m)**j*u[j] for j in range(k+1)) for k in range(7)]
 assert a[1]==a[3]==a[5]==0
 assert a[2]==F(1,3*m)
 assert a[4]==F(1,3*m**2)-F(2,15*m**3)
 assert a[6]==F(5,9*m**3)-F(2,3*m**4)+F(16,63*m**5)
print("PASS: independent exact centered-moment regression")