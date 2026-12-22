from fractions import Fraction as F
from math import factorial
from hashlib import sha256
from pathlib import Path
import json,sys
b=Path(sys.argv[1]).read_bytes()
assert sha256(b).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
u=json.loads(b)
assert len(u)==4
UN_j=[sum(F(abs(n),d) for idx,n,d in j) for j in u]
assert UN_j==[28848,20092,13456,2688]
UN=sum(UN_j)
M,N,SS=120,105,10**164
beta=F(721,1000)
qmax=(1+F(25,26))*F(29,79)
assert qmax==F(1479,2054)<beta and (1-beta)**3>F(1,49)
for R in (F(18),F(12)):
 assert F(11,4)**R<10**8
 # Two Wallis moments: mu[m+ix+n] <= mu[m], mu[m]^2 <= 1/(m+1).
 # The resulting coefficient (2m+1)*mu[m]*mu[m+ix+n] is below 2.
 # A_m=(2m+1)mu_m^2 decreases; A_6=13*(231/1024)^2<2/3.
 assert M+1>=6 and 13*F(231,1024)**2<F(2,3)
 tilt=F(2,3)*beta**(M+1)/(1-beta)
 W=sum(v*R**j for j,v in enumerate(UN_j))
 et=10**8*R**N/factorial(N)
 Err=W*F(11,4)**R*tilt/R+16*UN*(R+1)**4*7*et+32*UN*R**(N+5)*(M+1)*(N+1)*(N+5)**2/SS
 assert 50*Err<F(1)
 print('phase',R,'exact error budget 50Err<1 passed; exact strict upper numerator', (50*Err*10**6).numerator//(50*Err*10**6).denominator+1, 'over 1000000',flush=True)
