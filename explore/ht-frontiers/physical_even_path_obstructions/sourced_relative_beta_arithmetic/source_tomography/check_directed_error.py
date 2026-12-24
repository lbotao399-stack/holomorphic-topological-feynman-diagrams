from fractions import Fraction as F
from math import prod,factorial
d=7;n=d+1;base=n*4**d
def certify(intnodes):
 N=intnodes[-1]; x=[F(a,N) for a in intnodes]
 c=[n/prod(u-v for k,v in enumerate(x) if k!=j) for j,u in enumerate(x)]
 w=[sum(c[j:]) for j in range(1,n+1)]
 for k in range(n):
  assert (sum(w[j]*(x[j+1]**(k+1)-x[j]**(k+1)) for j in range(n))/(k+1)) == int(k==d)
 total=sum(map(abs,w))
 assert total>base and all((-1)**(n-1-j)*v>0 for j,v in enumerate(w))
 return total
coarse=certify([0,381,1464,3087,5000,6913,8536,9619,10000])
fine=certify([0,38060,146447,308658,500000,691342,853553,961940,1000000])
equal=certify(list(range(9)))
assert coarse<131073 and coarse<base*(1+F(1,10**6))
assert fine<base*(1+F(3,10**11))
assert equal==F(2**7*8**8,factorial(7)) and equal/coarse>F(13,4)
print('Lobatto floor:',base)
print('rational denominator 10000 amplification:',float(coarse))
print('rational denominator 10^6 amplification:',float(fine))
print('equal slab amplification:',float(equal))
