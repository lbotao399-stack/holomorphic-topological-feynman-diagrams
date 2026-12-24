import sympy as S
from math import comb
k=S.symbols('k'); rows=[]
for i in range(1,6):
 x=S.Rational(i,5)
 J=lambda j:sum((-1)**b*comb(2,b)*k**b*x**(5+2*j+2*b)/S.Rational(5+2*j+2*b,2) for b in range(3))
 C=x**3-2*k*x**5+S.Rational(11,7)*k*k*x**7-S.Rational(4,9)*k**3*x**9
 rows.append([S.Rational(1),C,J(0),-J(1),J(2)/2])
M=S.Matrix(rows)
d=S.cancel(-M.det()); print("deg",S.degree(d,k),d.subs(k,0),d.subs(k,1))
def bern(p,n):
 f=S.Poly(p,k)
 return [sum(f.nth(j)*S.Rational(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
bs=bern(d,9)
assert all(b>0 for b in bs)

bounds=[S.Rational(9,4),214,3072,10214,17001]
lows=[S.Rational(17,10),119,1583,3707,4904]
for j in range(5):
 coef=[bern(S.cancel(M.minor_submatrix(i,j).det()),9) for i in range(5)]
 assert all(all(a*S.sign(c[0])>0 for a in c) for c in coef)
 rr=[sum(abs(c[i]) for c in coef)/bs[i] for i in range(10)]
 assert lows[j]<min(rr)<=max(rr)<bounds[j]
print("PASS uniform exact two-sided scaled inverse row norms for all h/c")
