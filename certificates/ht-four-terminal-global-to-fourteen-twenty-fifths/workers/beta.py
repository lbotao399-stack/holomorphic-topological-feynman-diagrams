from fractions import Fraction as F
from math import factorial
from hashlib import sha256
from pathlib import Path
import json,sys
b=Path(sys.argv[1]).read_bytes()
assert sha256(b).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
u=json.loads(b)
assert len(u)==4
UN=sum(F(abs(n),d) for j in u for idx,n,d in j)
M,N,SS=120,105,10**164
beta=F(141,200)
qmax=(1+F(25,26))*F(14,39)
assert qmax==F(119,169)<beta and (1-beta)**3>F(1,49)
for R in (F(18),F(12)):
 assert F(11,4)**R<10**8
 # Two Wallis moments: mu[m+ix+n] <= mu[m], mu[m]^2 <= 1/(m+1).
 # The resulting coefficient (2m+1)*mu[m]*mu[m+ix+n] is below 2.
 tilt=2*beta**(M+1)/(1-beta)
 et=10**8*R**N/factorial(N)
 Err=UN*R**2*10**8*tilt+16*UN*(R+1)**4*7*et+32*UN*R**(N+5)*(M+1)*(N+1)*(N+5)**2/SS
 assert 50*Err<F(1)
 print('phase',R,'exact error budget 50Err<1 passed; exact strict upper numerator', (50*Err*10**6).numerator//(50*Err*10**6).denominator+1, 'over 1000000',flush=True)
