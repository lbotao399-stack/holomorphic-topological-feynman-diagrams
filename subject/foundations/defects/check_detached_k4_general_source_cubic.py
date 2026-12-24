import sympy as s
from itertools import combinations,product
A,B,q,t=s.symbols("A B q t")
mu=(A+B)/2
f=lambda Q: s.integrate(Q*(A-t*Q)*(B-t*Q), (t,0,1))
assert s.simplify((f(mu+q)+f(mu-q))/2-mu*A*B+2*mu**3/3)==0
L=s.symbols("l:4")
P=lambda i,j: -(L[j]-L[i])*(L[i]**2+4*L[i]*L[j]+L[j]**2)/12
assert s.simplify((mu*A*B-2*mu**3/3).subs({A:-L[0],B:L[1]})-P(0,1))==0
src=dict(zip(L,[-1,1,0,0]))
for a,b,c in product((1,-1),repeat=3):
    p=-a*b*P(0,1)+a*c*P(0,2)-b*c*P(0,3)+a*P(1,2)+b*P(1,3)+c*P(2,3)
    assert p.subs(src) == -(a*b+s.Rational(1,4)*(c*(a-b)-a-b))/3
# Generic endpoint swap sends Q to A+B-Q, with lambda sum zero.
p,q=s.symbols("p q")
Q=L[1]+p*L[2]+q*L[3]
assert s.factor(Q+Q.subs({p:1-p,q:1-q},simultaneous=True)-(-L[0]+L[1])).subs(L[3],-sum(L[:3]))==0
print("Exact a elimination, centered-moment cancellation, and all eight source specializations verified.")
