from fractions import Fraction as Q
from math import factorial
pi_lo,pi_hi=Q('3.141592653589793'),Q('3.141592653589794')
assert Q('1.773')**2>pi_hi and 2*Q('.708')**2>1 and Q('1.415')**2>2
assert 128*Q('1.773')*pi_hi/4*Q('.708')*Q('.425')<54
assert 128*Q('1.773')*pi_hi/4*Q('.708')*Q('1.219')<154
assert Q(16)/(3*pi_lo)<Q('1.7')
assert sum(Q(1,2**j*factorial(j)) for j in range(4))>1/Q('.61')
assert sum(Q(1,factorial(j)) for j in range(7))>1/Q('.368')
assert sum(Q(7,10)**j/factorial(j) for j in range(5))>2
c,t,M,g=map(Q,['1.7','1.415','.61','.368'])
for j,cap in [(9,'.049075'),(10,'.012651'),(11,'.003272'),(12,'.000848')]:
 n=2**j;l=Q('.7')*j
 xy=54*(Q('4.5')+6*c*t*l)/n**2
 yu=154*(17*M+6*c*t*(Q('1.5')+g))/n**2
 xu=154*(17*M/n**2+48*((Q('.5')+g)*l+l*l/2)/n**3)
 assert xy+yu+xu<Q(cap)
 print(n,xy+yu+xu,'<',cap)
