import sympy as s
from fractions import Fraction as Q
from math import factorial,comb,isqrt,prod
E0=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(5,4),(4,0),(5,0)]
chi=(-1,-1,1,-1,-1,1,1,1,1)
for i in range(5):
 assert prod(z for z,e in zip(chi,E0) if i in e)==(-1)**(1+sum(a==i for a,b in E0))
r=s.symbols('r',positive=True)
assert s.simplify(s.diff((1-s.log(1+1/r))/r,r)-(s.log(1+1/r)-r/(r+1))/r**2)==0
assert sum(Q(7,10)**j/factorial(j) for j in range(5))>2
q=20;E,n,h=9,5,4
def cs(x):
 y=isqrt(x)
 return y+int(y*y!=x)
B=3+8*n*(E-1);H=8*E*h*comb(E,h)
base=2**E*factorial(E)*2**h*comb(E-1,h)*factorial(h)*H**h*3**n*(8*cs(E*n))*(2*cs(E))**n
def term(d):
 m=h-d
 return comb(E-1,d)*comb(E-1,m)*2**d*(2*cs(n*E))**m*cs(2*m)**m*(2*cs(B))**(d-1)*(2*cs(B)+2*B)*q**(E-1-d)
assert (B,H)==(323,36288) and base*max(map(term,range(1,h+1)))<10**59
assert Q(72*(q-1),q)>68
assert Q(40,10**9)==Q(4,10**8)
print("Physical parity, exact tent optimum derivative, column bound and finite root margin verified.")
