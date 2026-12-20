import itertools as it, random
from fractions import Fraction as F
import mpmath as m
rng=random.Random(413)
ix=range(3)
for trial in range(24):
 a=[F(1), F(rng.randrange(1,20),23),F(rng.randrange(1,30),31)]
 V,S,T=[F(rng.randrange(1,30),37) for _ in ix]
 C=[[V*a[i]*a[j]+(i==j)*(0,S,T)[i] for j in ix] for i in ix]
 def real(i,j,k,l): return C[i][j]*C[k][l]+C[i][k]*C[j][l]+C[i][l]*C[j][k]
 def cx(i,j,k,l): return 4*(C[i][k]*C[j][l]+C[i][l]*C[j][k])
 for j in ix:
  for k,l in it.combinations_with_replacement(ix,2):
   exact=sum(s*t*real(0,j,y,z)*cx(by,bz,k,l) for s,y,by in [(1,1,0),(-1,0,1)] for t,z,bz in [(1,2,0),(-1,0,2)])
   W=12*a[j]*((k==1)*(l==2)+(k==2)*(l==1))-4*(j==1)*((k==2)*a[l]+(l==2)*a[k])-4*(j==2)*((k==1)*a[l]+(l==1)*a[k])
   assert exact==V**2*S*T*W
print('432 exact rational Gaussian Wick checks passed')
m.mp.dps=30
phi=m.asin(1/m.sqrt(3))
M=(9*m.pi-36*phi+4*m.sqrt(2))/(15*m.pi)
I=m.quad(lambda u:m.quad(lambda v:4*(1-2*u*u)*(1-2*v*v)/(1+u*u+v*v)**m.mpf('3.5'),[0,1/m.sqrt(2)]),[0,1/m.sqrt(2)])
assert abs(I-2*m.pi*M/3)<m.mpf('1e-27')
print('equal-cut scalar integral:',m.nstr(I,28))
print('equal-cut / side-first contact ratio:',m.nstr(I/(2*m.pi/5),28))
