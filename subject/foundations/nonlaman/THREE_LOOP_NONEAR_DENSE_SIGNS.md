# Six dense non-ear three-loop terminal orbits have sign-definite integrated quartics

The following six additional non-ear strata of bare pure \((H,T)=(2,0)\) have a rigorously nonzero integrated leading coefficient using a **single** transverse source, even though none has an original degree-two internal vertex. This is not merely generic angular nonvanishing. No weighted moment or special-constant evaluation is asserted. Canonical graph masks, terminal representatives and the scalar angular signs are based on edges in canonical increasing lexicographic order with direction from smaller to larger vertex, and on fibre groups in increasing internal vertex order.

| Graph mask | fixed terminals | only sourced vertex | sign of \([\lambda^4]\mathcal A/[\bar z,\nu]^4\) |
|---:|---|---:|---:|
| 1751 | 4,5 | 1 | + |
| 1781 | 4,5 | 1 | − |
| 1788 | 1,5 | 3 | − |
| 1788 | 3,5 | 1 | + |
| 1916 | 4,5 | 1 | + |
| 5941 | 4,5 | 0 | − |

Here the source at the stated vertex is \(\lambda\nu\), and \(z\cdot\nu=0\) with \([\bar z,\nu]\ne0\). The terminal with smaller index is placed at \(z\) and the other at the origin. The leading source degree is four. This leaves only the mask 2012/pair25 among the 15 without an explicitly certified integrated nonzero coefficient in this research path.

## Positive-width proof

At positive inverse widths, set \(p=L^{-1}s\) for the harmonic voltage with boundary 1,0, and \(q=L^{-1}e_{v_0}\) for the source response at the chosen vertex \(v_0\); these extend by boundary \(1,0\) and \(0,0\), respectively. The mean angular positions at the quartic are represented by the planar coordinates \((p_i,q_i)\), with overall factor \([\bar z,\nu]^4\). We may apply the affine change
\[
(p_i,q_i)\longmapsto (p_i-p_{v_0}q_i/q_{v_0},\,q_i/q_{v_0}).
\]
It preserves the two old boundary points, sends \(v_0\) to \((0,1)\) and has positive determinant since \(q_{v_0}= (L^{-1})_{v_0v_0}>0\). For the square angular scalar matrix with 8 rows and 4 vertex coordinate pairs, a plane linear transformation \(M\) multiplies its scalar by \((\det M)^{8-4}\): pulling all rows back gives one determinant per edge while pulling back the top fibre gives one per vertex. Hence the change above preserves the sign. The other three vertex positions are now ordinary harmonic coordinates for the Dirichlet triangle with fixed vertices \((1,0),(0,0),(0,1)\). The two coordinate vectors are Cramer columns of its three-by-three grounded Laplacian; its determinant is strictly positive.

Let \((a,b),(c,d),(e,f)\) be these three coordinates in increasing vertex-index order. Direct factorization of the original eight-row angular determinant gives these expressions (each row keeps its time/fibre sign, which is positive for passing all 8 time forms first in this convention):
- 1751/45: \(-b(c+d-1)(af-a-be+e)(ad-af-bc+be+cf-de)\).
- 1781/45: \(-b(c+d-1)(af-a-be+e)(cf-c-de+e)\).
- 1788/15: \(+b(c+d-1)(af-a-be+e)(cf-de+d-f)\).
- 1788/35: \(-b(c+d-1)(af-be+b-f)(cf-c-de+e)\).
- 1916/45: \(+b(cf-c-de+e)(acf+ad-af-bce+be-de)\).
- 5941/45: \(+a(cf-de+d-f)(adf-ad-bcf+bc-be+de)\).

After substituting the harmonic Cramer coordinates, each displayed irreducible factor has a single strict sign: multiply by the appropriate positive power of the grounded determinant, expand as a polynomial in the original 8 positive widths, and all nonzero integer coefficients of that numerator have the same sign. In the order of factors just displayed (without the front sign), these numerator signs are:
- 1751 \((+,-,+,+)\);
- 1781 \((+,-,+,-)\);
- 1788/15 \((+,-,+,+)\);
- 1788/35 \((+,-,-,-)\);
- 1916 \((+,-,-)\);
- 5941 \((+,-,+)\).

The standalone exact SymPy script below derives the factors from an independent construction of the grounded incidence matrix, substitutes the Cramer coordinates and certifies the per-factor coefficient signs over the integers. The all-width sign then follows symbolically, not from numerical sampling. The universal degree-four compact formula has strictly positive Schwinger weight at all interior widths, so the corresponding integral has the definite sign and is nonzero. This proof uses neither a conjectural sign of an arbitrary Laman graph nor a general claim that a product of signed integrals is sign-definite.

## Replay

The script gives raw factors and their signs and number of nonzero numerator coefficients. The factors may be printed in a different order than the displayed formulas; the sign product including the constant prefactor is the same. It preserves the exact canonical ordered oriented edge list for each graph. For the factor-sign proof no floating or modular arithmetic is needed.

```python

import sympy as s
G=[
('1751',[[0,1],[0,2],[0,3],[0,5],[1,3],[1,4],[2,3],[2,4]],4,5,1), 
('1781',[[0,1],[0,3],[0,5],[1,2],[1,3],[1,4],[2,3],[2,4]],4,5,1),
('1788a',[[0,3],[0,4],[0,5],[1,2],[1,3],[1,4],[2,3],[2,4]],1,5,3),
('1788b',[[0,3],[0,4],[0,5],[1,2],[1,3],[1,4],[2,3],[2,4]],3,5,1),
('1916',[[0,3],[0,4],[0,5],[1,2],[1,3],[1,5],[2,3],[2,4]],4,5,1),
('5941',[[0,1],[0,3],[0,5],[1,2],[1,5],[2,3],[2,4],[3,4]],4,5,0),
]
for name,E,x,y,v0 in G:
 I=[i for i in range(6)if i not in (x,y)];J=[i for i in I if i!=v0]
 a,b,c,d,e,f=s.symbols('a b c d e f')
 X={x:(1,0),y:(0,0),v0:(0,1),**dict(zip(J,[(a,b),(c,d),(e,f)]))}
 rows=[]
 for i,j in E:
  p,q=[a-b for a,b in zip(X[i],X[j])]
  h=[int(k==i)-int(k==j) for k in I]
  rows.append([q*v for v in h]+[-p*v for v in h])
 M=s.Matrix(rows)

 fac=s.factor_list(M.det(method='domain-ge'));print(name,'raw',fac,flush=True)
 W=s.symbols('w0:8',positive=True)
 L=s.zeros(3);CX=s.zeros(3,1);CY=s.zeros(3,1)
 for k,(i,j) in enumerate(E):
  for a0,b0 in [(i,j),(j,i)]:
   if a0 in J:
    p=J.index(a0);L[p,p]+=W[k]
    if b0 in J:L[p,J.index(b0)]-=W[k]
    elif b0==x:CX[p]+=W[k]
    elif b0==v0:CY[p]+=W[k]
 DD=s.expand(L.det());AD=L.adjugate();PX=AD*CX;PY=AD*CY
 vals=list(sum(([PX[i],PY[i]] for i in range(3)),[]))
 for expr,power in fac[1]:
  pol=s.Poly(expr,a,b,c,d,e,f);nn=0;r=pol.total_degree()
  for ex,coef in pol.terms():nn+=coef*DD**(r-sum(ex))*s.prod(v**n for v,n in zip(vals,ex))
  num=s.Poly(nn,*W)
  cc=num.coeffs()
  ss=1 if cc[0]>0 else -1
  assert all((1 if v>0 else -1)==ss for v in cc)
  print('signed numerator',r,power,ss,len(cc),flush=True)


```
