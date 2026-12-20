import sympy as s
from sympy.polys.matrices import DomainMatrix
x,h,k=s.symbols('x h k')
g=[k-b-c+(h+b*c)*x-k*h*x*x for b,c in [(2,3),(1,3),(1,2)]]
f=s.prod(g); S=h*x*x-1
cols=[]
for i in range(6):
 U=x**i; cols.append((s.diff(U,x)*f-U*s.diff(f,x)/2)*S**2)
for i in range(2):
 V=x**i; cols.append(f*((s.diff(V,x)*f+V*s.diff(f,x)/2)*S-V*f*s.diff(S,x)))
cols +=[f*S*S*x**i for i in range(5)]+[f*S*x**i for i in range(2)]
T=s.Matrix(15,15,lambda i,j:0)
for j,v in enumerate(cols):
 q=s.Poly(v,x);T[:,j]=s.Matrix([q.nth(i) for i in range(15)])
Th=DomainMatrix.from_Matrix(T.subs(h,16)).convert_to(s.QQ.poly_ring(k))
Ti,dd=Th.inv_den(method='rref')
D=s.factor(Th.domain.to_sympy(dd));print(D,flush=True)
assert (Th*Ti).to_Matrix()==Th.domain.to_sympy(dd)*s.eye(15)
print('numerator degree',max(s.degree(a,k) for a in Ti.to_Matrix()),flush=True)

