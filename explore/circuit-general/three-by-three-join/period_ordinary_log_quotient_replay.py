from sympy import Matrix, Poly, Rational, binomial, expand, symbols
x,y=symbols("X Y")
def at(p,a,b):return p.xreplace({x:a,y:b})
def L(p):return expand((2*y-x)*p-y*at(p,-y,x-y)-(y-x)*at(p,y-x,-x))
def col(p,d):return [Poly(p,x,y).coeff_monomial(x**i*y**(d-i)) for i in range(d+1)]
def invs(d):
 if d<0:return []
 return [x**(2*j)*(y-x/2)**(d-2*j) for j in range(d//2+1)]
def harmon(k):return sum(binomial(k,2*j)*(-Rational(3,4))**j*x**(2*j)*(y-x/2)**(k-2*j) for j in range(k//2+1))
I2=x*x-x*y+y*y
for d in range(13):
 v=[L(p) for p in invs(d-1)]
 cols=[col(p,d) for p in v]
 rank=Matrix(cols).rank() if cols else 0
 q=d//2+1-rank
 assert q==d//2+1-(d+1)//3
 ks=([0]+list(range(4,d+1,6))) if d%2==0 else list(range(1,d+1,6))
 basis=[col(I2**((d-k)//2)*harmon(k),d) for k in ks]
 assert len(ks)==q and Matrix(cols+basis).rank()==d//2+1
 print(d,rank,q,ks)
