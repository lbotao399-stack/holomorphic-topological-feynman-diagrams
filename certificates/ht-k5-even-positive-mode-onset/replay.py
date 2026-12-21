from fractions import Fraction as F
from math import factorial
J=470
alpha,beta=2-F(2,J),1-F(8,J)
def mom(a,t):
 return F(factorial(a))/alpha**(a+1)*F(factorial(t+3),6)/beta**(t+4)
p=[(F(29,2),0,4),(F(2,J)+F(1,6),0,5),(F(1,3),2,2),(F(1,3),1,3)]
err=F(8,15)*sum(c*(2*mom(a+1,t)+mom(a,t+1)) for c,a,t in p)
assert err<F(37836)
assert F(6,35)>F(37836,J*J)
print(float(err),'positive at every j>=470')
