#!/usr/bin/env python3
"""Exact new opposite p0 degree-11 envelope."""
from fractions import Fraction as F
J=30
h=sum(F(2,(2*i+1)*3**(2*i+1)) for i in range(J+1))+F(2,(2*J+3)*3**(2*J+3))/F(8,9)
vals=list(map(F,"0 128/4455 -3856/31185 60608/155925 -229088/467775 55168/121275 -8572496/21223125 538532144/1719073125 -83168548/468838125 -2642779432/132368630625 505173334406/1456054936875 -1752681721174/2271445701525".split()))
r=F(1,8);rad=2;N=len(vals)-1
M=198*31*(56*h-F(3115,108))
pre=sum(c*r**(k+rad+1)/F(32*(k+rad+1)) for k,c in enumerate(vals))
tail=M/32*r**(rad+1)*(3*r)**(N+1)/(N+rad+2)/(1-3*r)
L=F((pre-tail)*10**20).__floor__()
U=F((pre+tail)*10**20).__floor__()+1
assert L<0<U and tail<F(31,10**7)
print(L,U,'over 10^20; exact prefix',pre)

