from math import comb,factorial
from fractions import Fraction
from collections import defaultdict
for n in range(3,13):
 p=n-2; w=2*p+1; C=comb(2*n-2,n-1)
 assert sum(Fraction(comb(n,k),factorial(k-1)*factorial(n-k-1)) for k in range(1,n))==Fraction(C,factorial(p))
 T={(p-j,p+1+j):Fraction(C,factorial(p-j)) for j in range(p+1)}
 for k in range(w):
  A=defaultdict(int)
  for (a,b),c in T.items():
   if a:A[a-1,b]+=c*a
   if b==2:A[a+1,0]-=c
   elif b>2:A[a,b-1]-=c
  T={k:v for k,v in A.items() if v}
 assert T=={(0,0):(-1)**p*C*comb(2*p,p)}
 print(n,w,T[(0,0)])
