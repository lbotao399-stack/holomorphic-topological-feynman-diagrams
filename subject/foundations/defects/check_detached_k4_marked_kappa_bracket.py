from math import factorial,comb
from fractions import Fraction as Q
# Independent central binomial moments of B and the two semicircle variables.
def b(i,j): return Q(factorial(i)*factorial(j),factorial(i+j+1))
def c(i): return Q(comb(2*i,i),4**i*(i+1))
s=Q()
for n in range(5):
    e=sum(comb(n,i)*c(i)*c(n-i)*b(i,n-i) for i in range(n+1))
    ez=sum(comb(n,i)*(c(i+1)*c(n-i)*b(i+2,n-i)+c(i)*c(n-i+1)*b(i,n-i+2)) for i in range(n+1))
    s+=e+ez/2
assert s==Q(172199,107520)
lo=Q(25,8)/5*s
hi=5-27*Q(25,8)/80
assert lo==1+Q(835,860160) and hi==4-Q(7,128)
assert 1-hi/4==Q(7,512)
assert (lo-1)/7776>Q(1,10**9) and (1-hi/4)/7776>Q(1,10**9)
print("Exact truncated moments, κ bracket, and signed finite-width margins verified.")
