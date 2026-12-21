from fractions import Fraction as F
# Beta(1/2,n-1/2)/pi, obtained from n=1 by the adjacent recurrence.
b=F(1)
vals={}
for n in range(1,5):
 vals[n]=b
 b*=(F(n)-F(1,2))/n
assert vals[3]==F(3,8) and vals[4]==F(5,16)
# digamma(4)-digamma(7/2) = 2 log(2) plus this rational.
q=sum(F(1,k) for k in range(1,4))-sum(F(2,k) for k in (1,3,5))
assert q==-F(37,30)
assert F(3,2)*vals[3]==F(9,16)
print("PASS: Beta moments, log mean constant and differentiated remainder factor")
