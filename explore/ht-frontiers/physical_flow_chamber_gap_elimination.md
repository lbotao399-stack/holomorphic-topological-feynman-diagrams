# Exact gap elimination in complete current chambers; all two-loop fibres elementary

Use the full flow-current coarea decomposition in [the complete flow coarea chart](physical_complete_flow_chamber_coarea.md). No extra assumptions on fixed exterior Schwinger times are introduced; instead work at fixed generic conserved currents and a fixed compatible total voltage ordering. The remaining current integration is not performed here. All formulas apply to the signed physical density with the chart and wedge convention of that decomposition.

**Signed coarea form.** Choose independent gap coordinates z_1,...,z_n after eliminating one gap in the b-interval (their sum is |y_b|). The precision is affine, M=B0+Σ z_i A_i. Here the A_i for unbounded gaps are sums of positive rank-one C_eC_eᵀ/|y_e| over edges spanning the gap, and for constrained simplex coordinates are differences of two such matrices. At fixed current, the Gaussian top row restricts to the columns A_i X. The holomorphic rows factor via −M dx by differentiated stationarity, giving the exact coarea coefficient, apart from the fixed exterior sign and universal factor,
(det M)^(-1/2) E det[A_1 X,...,A_n X],   X∼N(0,M⁻¹).
This is the signed version of the portable positive Jacobian U/∏_{e≠b}|y_e|, not a claim each chamber is positive.

**General exact finite-gap reduction.** For each fixed y and compatible order, suppose k chart-interior gaps sum to β=|y_b| and m=n+1−k are unrestricted. Truncate each unrestricted gap to [ε,L] and each simplex gap below by ε, with β−kε>0. All graph times are then bounded below on this compact region and M positive definite uniformly. Fubini with the unnormalized real Gaussian is therefore legitimate. The determinant polynomial P(X)=det[A_i X] is independent of the gap scalars, so the truncated gap integrals act only on exp(−XᵀM X/2). Each unrestricted gap contributes
2[e^(−ε Q/2)−e^(−LQ/2)]/Q, Q=Xᵀ A_i X, with its continuous value L−ε at Q=0.
For the simplex use its k full positive cut matrices G_j before eliminating any gap, put q_j=XᵀG_j X, and multiply e^(−ε Σq_j/2) by
(−2)^(k−1) Σ_{j=1}^k exp(−(β−kε) q_j/2)/∏_{i≠j}(q_j−q_i).
This is the ordinary divided difference of an exponential, times the displayed factor, obtained by induction or integrating a convolution of scalar exponentials. Apparent poles when q_i=q_j cancel jointly and are evaluated by the usual repeated-node derivative limit. Thus the exact truncated coarea gaps can all be removed in favor of an oriented Gaussian integral plus explicit factors. Limits ε→0, L→∞ recover the original signed fibre for almost every fixed current when full signed integration is absolutely convergent; no extra exchange of these limits with the new Gaussian expression is assumed. This is a uniform domain reduction, not itself an elementary closed form.

**Elementary rank criterion.** In any even n, Wick yields a polynomial numerator divided by det(M)^((n+1)/2). If some independent gap coefficient A has rank≤2 then det(M) is at most quadratic in that gap. Its individual primitive is elementary over the other fixed scalars: polynomial times a half-integer power of a quadratic has a rational conic substitution (linear or constant factor is easier). For a free positive gap, A rank is the dimension of the span of the cycle columns crossing the associated cut, at most (# cut edges−1) since the cut's signed weighted sum of columns with coefficients ±1 is zero from cycle incidence. In particular a free singleton gap at a trivalent extreme vertex has rank≤2. A constrained gap can also meet the criterion when the difference of its cut matrix and the eliminated gap's cut matrix has rank≤2 (sufficient if their individual ranks sum to at most two). Evaluate endpoint limits jointly if the primitive introduces apparent poles.

**All two-loop fibres.** Here n=2 and M=B0+rA+sD. The Gaussian expectation det(A X,D X) is a linear functional of adj(M)/det M. Adjugate is linear on 2×2 matrices, and its terms adj(A),adj(D) contribute zero: for positive-definite Y, expectation det(Y X,D X) with covariance Y⁻¹ vanishes by symmetric Gaussian integration by parts; multiplying by det Y gives the polynomial identity for arbitrary Y including singular A. The second term follows by exchanging columns. Thus the coarea density is κ(B0,A,D)/det(M)^(3/2), with κ independent of r,s. The allowed domain types are k=1 (two orthant variables), k=2 (one simplex interval and one orthant variable), and k=3 (bounded triangular simplex). In the first two types integrate an unrestricted variable r first: for det(M)=a r²+b(s)r+c(s), with a≥0 and convergent open fibre,
∫₀∞ dr/(a r²+b r+c)^(3/2) = 2/[√c(b+2√(ac))].
This follows from differentiating (2ar+b)/√(ar²+br+c); linear or square cases use continuity/direct primitives. The s primitive is rational over √c(s), a single quadratic conic. In the bounded simplex type use the same antiderivative at the two affine endpoints in r. Each endpoint then separately has just a quadratic radical in s, so its primitive is again elementary; apparent coincident losses are evaluated by common limits of their sum. Cases a=0 use the direct linear primitive, or the constant case. Thus every two-loop chamber's complete voltage fibre is elementary for almost every current where its conditional signed density is absolutely integrable. This does not fix the subsequent current-polytope integration.

**Actual six-loop generic chamber example.** For S=(01,12,23,56,67,47), T=(04,15,35,06,26,17,34) and the earlier fixed source λ=(2,2,1,1001/1000,−1001/1000,−2,−2,−1), all chart times 1 give exact descending order 0,1,2,3,4,7,6,5. The chart edge 34 spans just one gap. Both end vertices 0,5 are trivalent and their singleton cuts supply unrestricted rank-two gap matrices. Thus there are two elementary single-gap elimination choices in this genuine generic strictly primitive six-loop chamber, not just on the cut current. This does not show their sequential pair integration is elementary or evaluate the complete graph. Short exact test:

```python

from fractions import Fraction as F
from htk.graph import Graph
from htk.linalg import inverse,matmul,transpose
S=[(0,1),(1,2),(2,3),(5,6),(6,7),(4,7)]
T=[(0,4),(1,5),(3,5),(0,6),(2,6),(1,7),(3,4)]
E=S+T;g=Graph(8,E);B=g.incidence();C=g.cycle_matrix()
lam=[[F(v)] for v in (2,2,1,F(1001,1000),F(-1001,1000),-2,-2)]
vol=[p[0] for p in matmul(inverse(matmul(transpose(B),B)),lam)]+[F(0)]
order=sorted(range(8),key=lambda i:vol[i],reverse=True)
assert order==[0,1,2,3,4,7,6,5]
assert abs(order.index(3)-order.index(4))==1
assert all(sum(v in e for e in E)==3 for v in (order[0],order[-1]))
def rank(A):
    A=[[F(x) for x in a] for a in A];k=0
    for j in range(len(A[0])):
        p=next((i for i in range(k,len(A)) if A[i][j]),None)
        if p is None:continue
        A[k],A[p]=A[p],A[k]
        for i in range(k+1,len(A)):
            q=A[i][j]/A[k][j]
            A[i]=[x-q*y for x,y in zip(A[i],A[k])]
        k+=1
    return k
for v in (0,5):
    I=[i for i,e in enumerate(E) if v in e]
    assert rank([[c[i] for i in I] for c in C])==2
print('order',order,'potentials',vol,'end gap ranks',2,2)

```

Independent exact replay reproduced the voltage ordering and both rank-two choices in the six-loop fixture.
