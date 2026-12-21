from fractions import Fraction as F
from math import factorial
assert sum(F(1,factorial(j)) for j in range(9))+F(10,9*factorial(9)) < F(87,32)
assert F(87,32)**48<10**21
tau=F(1,200); R=F(9,8)
H=0
while tau/R**H>=F(2,3*10**42):H+=1
K=0
while tau*tau/R**K>F(1,10**32):K+=1
assert (H,K)==(780,536)
kept=sum(i+j<K for i in range(H) for j in range(H))
assert kept==143916 and H**2-kept==464484
assert 3*(3*H-2)==7014
for k,v in [(805,8804352),(2*10**43,60903552)]:
 D=(32*k-1).bit_length()
 assert (3*D+3)*360**2+3*928**2==v
S=384000**2
assert 864*S==127401984000000
assert S*60903552==8980594163712000000
assert F(435,10**6)+F(64,10**6)+F(42,10**7)+2*F(1,10**5)<F(524,10**6)
