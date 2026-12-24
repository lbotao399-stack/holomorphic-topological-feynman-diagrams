from check import *
from itertools import product
ivs=[(a,b) for a in range(-5,6) for b in range(a,6)]
for a,b in product(ivs,repeat=2):
 z=[x*y for x in a for y in b];assert extreme(a,b)==(min(z),max(z))
for j in (0,1,2,3,10,30,46,91,114):
 b=modes_bern(j);d=len(b)-1
 for target in (D,DR):
  if d>target:continue
  old=[iv(sum(b[k]*F(C[d][k]*C[target-d][i-k],C[target][i]) for k in range(max(0,i-target+d),min(d,i)+1))) for i in range(target+1)]
  assert elevate(b,target)==old
print('PASS interval endpoint and integer Bernstein elevation equivalence')
J=47;U=F(1,16);a=F(64**2,4);r=a*U*F(J+6,J+5)**2/F((J+1)*(J+3))
t=F(48,5)*31000000*(J+5)**2*U**(J-1)*a**J/(f(J)*f(J+2)*(1-r))
assert r<F(1,32) and F(654,10**27)<t<F(655,10**27)
print('PASS local tail bound')
