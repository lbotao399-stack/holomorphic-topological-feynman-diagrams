from fractions import Fraction as F
from math import comb
for e,M in [(F(1,20),12),(F(1,8),23),(F(1,4),46)]:
 r=e*F(M+27,M+2); assert r<1
 B=(1+e)**26*comb(M+26,25)*e**(M+1)/(1-r)
 assert B<1 and 2*B/(1-B)<F(1,10**6)
a=b=13; A=F(-1,13); B=F(1,11); M=23; eta=F(1,11)
mu=[F(1)]
for j in range(M): mu.append(mu[-1]*F(31+2*j,52+2*j))
S=sum((-A)**i*(-B)**j*comb(a+i-1,i)*comb(b+j-1,j)*mu[i+j]
      for i in range(M+1) for j in range(M+1-i))
E=comb(M+26,25)*eta**(M+1)/(1-eta*F(M+27,M+2))
assert F(927717773848,10**12)<S-E<S+E<F(927717773865,10**12)
