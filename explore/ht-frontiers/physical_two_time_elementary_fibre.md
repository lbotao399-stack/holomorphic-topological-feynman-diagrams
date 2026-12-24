# Exact elementary elimination of two independent physical Schwinger times

Scope: fixed positive exterior Schwinger times, two free chart times x,y, H=T=1 and even n. The result integrates the actual signed chart coefficient in these two variables for any finite original-current polynomial. It is not a closure for the residual Schwinger integrations.

Use chord matrix C and write M=M0+x vvᵀ+y wwᵀ, with M0 positive definite and v,w independent, neither involving the fixed chart edge. Then U=det M=a+bx+cy+dxy, with a,b,c,d>0. Indeed, rank-two determinant lemma gives b=a vᵀM0⁻¹v, c=a wᵀM0⁻¹w, d=a[(vᵀM0⁻¹v)(wᵀM0⁻¹w)−(vᵀM0⁻¹w)^2]; hence bc−ad=a²(vᵀM0⁻¹w)^2≥0. These conditions hold for any two internal S times in the first growth graph, since the whole crossing set T spans the cycle column space and independent S columns form the chord basis.

Each physical Wick covariance C_eᵀM⁻¹C_f has a multiaffine numerator over U: entries of adj(M) are multiaffine by the determinant rank-one lemma on minors. Every oriented fixed-source current has one as well. Choose any particular fixed flow j_* with the source divergence, write j=j_*−CᵀM⁻¹ C diag(t)j_* by stationarity, and clear U. The numerator seemingly has square terms from x times adj(M)v or y times adj(M)w, but adj(M)v is independent of x and adj(M)w independent of y, by rank-one inverse update and det update for each variable with the other fixed. No squared terms remain. For any original-current polynomial mark of total degree ≤m, the full physical exterior sum therefore has a polynomial numerator with separate x,y degree ≤ n+n/2+m over U^ν, where ν=3/2+3n/2+m. Terms of lower degree are put over this common denominator by adding powers of multiaffine U.

For each numerator monomial x^i y^j, i,j≤ν−3/2, independent absolute convergence follows from U≥κ(1+x)(1+y) with κ=min(a,b,c,d)>0. Integrate y first by the exact Beta identity:
∫₀∞ y^j/U^ν dy = B(j+1,ν−j−1)(a+bx)^(j+1−ν)(c+dx)^(-j−1).
Both Beta arguments are positive. Then put x=a u/[b(1−u)] to obtain the second factor
(a/b)^(i+1) a^(j+1−ν)c^(-j−1) B(i+1,ν−i−1)
× ₂F₁(j+1,i+1;ν;1−ad/(bc)).
The hypergeometric argument lies in [0,1). The expression is elementary over the fixed exterior coefficient field with real square roots and arctangent: put r=√(a+bx), so x=(r²−a)/b and c+dx=(d r²+bc−ad)/b. The first exponent is a half-integer and the second an integer; the one-variable integrand becomes a rational function of r, with possible finite poles only at r=0 and the purely imaginary roots of its remaining positive quadratic. The resulting rational function is even in r because the Jacobian supplies the compensating odd power. Its partial fractions therefore have only even powers at zero and even numerators over powers of the positive quadratic; primitives need no variable logarithms. Each pole is off the integration path r∈[√a,∞), and all primitive endpoint cancellations can be taken using the original absolute-convergence proof. If bc=ad this is simply a power integral. This is a general pair-fibre reduction including the signed numerator, not necessarily a gain in rationality of the remaining exterior integrations.

**Exact signed mixed-time fixture.** K4−e with directed edge order (01,02,12,13,23), chart b=23, reduced λ=(1,2,3), times (x,3,y,7,1). The signed physical exterior numerator before universal Pf factor is −6U² and U=xy+8x+11y+24 (common power U^(-9/2)). Including (-1/2), the physical normalized signed integrand is 3 U^(-5/2). Integrating y gives 2(8x+24)^(-3/2)/(x+11). Substituting r=√(8x+24) yields 4∫_(√24)^∞ [r²(r²+64)]^(-1)dr. The exact answer is
(1/16)(1/√24−(1/8) arctan(8/√24))>0.
It is a fixed-exterior mixed-time benchmark, not a full graph period. The numerator is reproduced by this short symbolic cycle replay.

```python
import sympy as S
from itertools import combinations
from htk.graph import Graph
x,y=S.symbols('x y',positive=True)
E=[(0,1),(0,2),(1,2),(1,3),(2,3)];g=Graph(4,E);B=S.Matrix(g.incidence());C=S.Matrix(g.cycle_matrix());t=[x,3,y,7,1]
M=C*S.diag(*t)*C.T; U=S.expand(M.det());K=C.T*M.adjugate()*C
W=S.diag(*[1/S.sympify(i) for i in t])*B;Y=(W*(B.T*W).inv()*S.Matrix([1,2,3])).applyfunc(lambda u:S.cancel(u*U))
N=0
for I in combinations(range(4),2):
 J=[i for i in range(4) if i not in I]
 N+=(-1)**sum(i>j for i in I for j in J)*C[:,I].det()*C[:,J].det()*K[I[0],I[1]]*Y[J[0]]*Y[J[1]]
print('U',U,'N',S.factor(N),'Y',Y)

```

The symbolic fixture was independently checked with the signed cycle expansion and differentiation of the final elementary primitive. Run the example with `PYTHONPATH=code` from the repository checkout.
