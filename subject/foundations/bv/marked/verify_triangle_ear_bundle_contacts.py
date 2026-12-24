import sympy as s
from math import comb
def ear(a,p,q):
    M=a+p+q
    z=0
    for i in range(p+1):
        for k in range(q+1):
            if (i+k)%2==0:continue
            j=(i+k+1)//2
            d=M-i-k
            if d%2:continue
            nu=s.Rational(p+q+3,2)-j
            l=s.Rational(p-i+k+1,2)
            r=s.Rational(q+i-k+1,2)
            c=(-1)**k*comb(p,i)*comb(q,k)*s.factorial2(2*j-1)*s.Rational(1,2)**j
            c*=s.gamma(nu)*s.gamma(l)*s.gamma(r)/s.gamma(l+r)
            z+=c*s.Rational(2,(d+1)*(d+3))
    z*=s.pi**s.Rational(3,2)/(s.gamma(s.Rational(p+3,2))*s.gamma(s.Rational(q+3,2)))
    return s.simplify(-z/(2*s.pi))

# Validate the independent Gaussian cancellation of every auxiliary coefficient
# when both unmarked ear counts are odd.
checked=0
for p in range(1,12,2):
 for q in range(1,12,2):
  for j in range(1,(p+q+1)//2+1):
   terms=0
   for a in range(p+1):
    b=2*j-1-a
    if 0<=b<=q:
     terms+=(-1)**b*comb(p,a)*comb(q,b)*s.gamma(s.Rational(p-a+b+1,2))*s.gamma(s.Rational(q+a-b+1,2))
   assert s.simplify(terms)==0
   checked+=1
print("odd-odd exact auxiliary coefficient cancellations:",checked)
assert ear(1,2,0)==-s.Rational(4,45)
print("asymmetric three-ear test in natural edge order:",ear(1,2,0))
vals=[(a,p,q,ear(a,p,q)) for a,p,q in [(0,1,0),(0,2,1),(0,3,0),(1,1,1),(1,2,0),(0,3,2),(1,3,1),(1,4,0),(0,4,3),(3,3,1),(1,6,0)]]
for item in vals:print(item)
assert all(v.is_Rational for a,p,q,v in vals)
