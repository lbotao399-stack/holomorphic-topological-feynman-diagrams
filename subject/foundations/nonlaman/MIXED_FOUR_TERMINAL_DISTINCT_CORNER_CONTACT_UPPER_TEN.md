# Contact-saturated corner upper bound ten

For the distinct-pin double-scaled cut, there is a global compact-distribution annihilator of derivative order 12 in the Laplace variable and polynomial coefficient degrees at most 10. Its Fourier/Laplace transformed scalar differential order is ten. This improves the established interval to [7,10] over C(q); rational x and q statements are distinguished below. No conclusion about the fixed finite-source pinned case follows.

## Exact construction and finite global certificate

Use λ for the density coordinate, x for its Laplace dual, and q=x²/16. In the code the symbol named x denotes λ, not its Laplace dual. Write P=Σ_{j=1}^{12}Σ_{k=0}^{10} c_{jk} λ^k ∂_λ^j, with j+k odd. On positive smooth slabs, μ′ belongs to the two-dimensional local rational ODE of the [order-seven to twelve note](MIXED_FOUR_TERMINAL_DISTINCT_CORNER_ORDER_SEVEN_TWELVE.md). Reduce each ∂_λ^j μ to the two standard coordinates (μ′,μ″) using that connection, clear the common rational denominators, and impose coefficient identities. This is an exact finite rational polynomial kernel, not sampling. Its dimension is eight. Odd parity and the evenness of μ prove the corresponding local cancellation also on negative slabs.

Thus for every member of the local kernel Pμ, as a distribution, is supported at the five points 0,±1,±3/2. There are no actual support points at ±3: those concern continued analytic density. Because μ=E_λ(E_λ−2)f with integrable compact f, distribution order is at most 2 for μ and at most 14 for Pμ. A distribution of order ≤14 supported on these five points is a sum of derivatives of delta of order ≤14 at those points. Hermite interpolation independently assigns all these 75 jets with polynomials of degree <75, so vanishing against the first 75 monomials proves Pμ=0. Below we test the stronger set of all odd moments through degree 149; even moments vanish identically by parity.

The transformed monomial λ^k∂_λ^j acts as ∂_x^k(-x)^j. For Y(x)=Σ b_n m_{2n}x^(2n)/(16^n m_0) with b_n as in the transfer note, its coefficient at x^(2l+1) is the product of b_n m_{2n}/(16^n m_0), (−1)^j, and rising factorial (2l+2)_k, with n=(2l+1−j+k)/2 and negative n omitted. Each m_n is an exact rational row against the initial vector (m_0,m_1,m_2). Requiring all three row components to vanish is sufficient, without any assumption of linear independence of the actual elliptic moments. These homogeneous point-contact constraints leave a one-dimensional subspace. A nonzero rational basis element is computed below; it has maximal polynomial coefficient degree precisely ten.

Under Fourier/Laplace the order is ten: terms with k=10 have distinct leading powers x^j and cannot cancel identically. The transformed operator is odd under x→−x. Its action on F(x²/16) can be divided by x and written as a rational differential operator in q of the same order: ∂_x^k contributes top coefficient (x/8)^k∂_q^k, and every lower coefficient of the total operator after division by x is even rational in x by parity. Its top coefficient does not vanish identically, so this proves the q-order upper as well. The lower seven from the earlier note applies to rational coefficients, not arbitrary algebraic coefficients.

## Exact runnable certificate

```python
from sympy import *
from sympy.polys.matrices import DomainMatrix
x=symbols('x');K=QQ.frac_field(x);X=K.gens[0]
p0=3*(2*X**3+5*X**2+24*X-72);p1=12*X*(2*X**3-3*X**2-9*X+12);p2=4*X**2*(X-3)*(X-1)*(2*X-3)
rows=[(K.one,K.zero)]
for j in range(1,12):
 a,b=rows[-1]
 rows.append((a.diff(X)-b*p0/p2,b.diff(X)+a-b*p1/p2))
def box(d,N,e):
 ds=[K.to_sympy(v) for i in range(N) for v in rows[i]]
 den=lcm([fraction(s)[1] for s in ds]); print('box',d,N,e,flush=True)
 U=[tuple(Poly((K.from_sympy(den)*v).as_expr(),x,domain=QQ) for v in r) for r in rows[:N]]
 cols=[(j,k) for j in range(1,N+1) for k in range(d+1) if (j+k)%2==e]
 coef={}
 for i,(j,k) in enumerate(cols):
  for g in range(2):
   for (mon,),c in U[j-1][g].terms():
    coef.setdefault((g,mon+k),{})[i]=QQ.from_sympy(c)
 M=DomainMatrix({i:v for i,v in enumerate(coef.values())},(len(coef),len(cols)),QQ)
 B=M.nullspace().to_Matrix(); print('NULL',B.rows,flush=True)
 def rows0(n):
  W=[Matrix([[1,0,0]]),Matrix([[0,1,0]]),Matrix([[0,0,1]])]
  for i in range(n-2):W.append(((36*i+90)*W[i]-(36*i+126)*W[i+1]+(11*i+Rational(103,2))*W[i+2])/(i+6))
  return W
 M0=rows0(2*(5*(N+3)+N+3))
 R=[S.One]
 for n in range(len(M0)//2-1): R.append(R[-1]*(n+2)*(n+Rational(5,2))/((n+1)*(n+Rational(3,2))*(n+Rational(5,4))*(n+Rational(7,4)))/16)
 G=[]
 for l in range(5*(N+3)):
  vec=[]
  for j,k in cols:
   n=(2*l+e-j+k)//2
   vec.append(M0[2*n]*R[n]*(-1)**j*rf(2*l+e+1,k) if n>=0 else zeros(1,3))
  G.extend(Matrix.vstack(*vec).T.tolist())
 H=Matrix(G)*B.T
 E=DomainMatrix.from_Matrix(H).convert_to(QQ).nullspace().to_Matrix()
 print('GLOBAL',E.rows,flush=True)
 if E.rows:
  sol=(E*B)[0,:]
  pol=[Poly(sum(v*x**k for v,(l,k) in zip(sol,cols) if l==j),x,domain=QQ) for j in range(1,N+1)]
  DD=lcm([t.clear_denoms()[0] for t in pol]); pol=[Poly(t.as_expr()*DD,x,domain=ZZ) for t in pol]
  common=igcd(*[int(c) for t in pol for c in t.all_coeffs()]); pol=[t.exquo_ground(common) for t in pol]
  if pol[-1].LC()<0:pol=[-t for t in pol]
  import hashlib
  print('degrees',[t.degree() for t in pol]);print('sha',hashlib.sha256(repr([[int(t.nth(k)) for k in range(d+1)] for t in pol]).encode()).hexdigest())
  print('contact rank',DomainMatrix.from_Matrix(H).convert_to(QQ).rank())

box(10,12,1)

```

Cold replay: local nullity 8, contact rank 7, global nullity 1; polynomial row degrees [6,7,8,9,10,9,10,9,10,9,10,9]; normalized coefficient SHA-256 cbea23ac76e8d1aa714ab774021cabbce8fe60c4c383326e911b715dc54cbcd4.
