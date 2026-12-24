# Complete period transfer rescued by holomorphic Wick contraction and max charts

This is an exact finite tree-state transfer of complete physical chart periods, for strict primitive H=T=1 under the proper-edge rank bound (and more generally whenever that bound holds). It is not a low-complexity algorithm uniform in loop number or a new closed high-loop evaluation. It repairs the absolute-Fubini failure of the uncontracted affine-null construction by contracting the holomorphic current factors first and changing chart domain.

**Tree expansion of deterministic current.** For each positive time vector, let B_inc be grounded incidence and A=diag(t_e^(-1/2)) B_inc. The grounded resistance Laplacian is AᵀA. Cauchy–Binet gives det(AᵀA)=Σ_T det(A_T)^2 over spanning trees. Differentiate with respect to the unrestricted matrix entry A_(e,j), then evaluate at this incidence matrix:
det(AᵀA) (A(AᵀA)^(-1))_(e,j)
=Σ_{T containing e} det(A_T)^2 (A_T^(-T))_(e,j).
Non-tree minors contribute zero after differentiation because their squared determinant has zero derivative at zero. Multiply by t_e^(-1/2) and contract with the reduced source. The left gives electrical current y_e; on a tree the right gives its conserved deterministic tree flow y_e^T. After multiplying numerator and denominator by ∏ t_e, this proves
y_e=Σ_T (w_T/U) y_e^T,   w_T=∏_{e not in T}t_e.
The ratios are nonnegative, sum to one, and each individual tree flow is bounded by the total positive source.

For a physical exterior partition I,J with top I and hol J, expand the hol factors and a single original-current mark monomial as p separate tree averages (p=n+mark degree); linearity handles a finite sum. For each selected ordered p-tuple of trees put r_e=# selected trees omitting e. Its physical denominator is U^(-3/2-p) times normalized top Wick moments. Introduce q=3+2p independent *real* cycle-coordinate Gaussian replicas X^(a) with J_e^(a)=C_eᵀ X^(a). Unnormalized integrals with factor (2π)^(-nq/2) give U^(-q/2), with polynomial ∏_{e∈I}J_e^(1) providing the top Wick pairing. The remaining coefficient is just the fixed exterior shuffle/minors and tree currents. Every Schwinger variable now occurs, per edge, only as t_e^(r_e) exp(−t_e Q_e/2), Q_e=Σ_a(J_e^(a))².

**Why separate edge time integration is allowed on a max chart.** First partition the *summed physical projective form* by its maximal edge b (ties have measure zero), set that maximal edge to t_b=1, and integrate all other t_e on [0,1]. The physical form descends projectively (radial hol contraction is stationarity; radial averaged top contraction is symmetric Gaussian IBP), but *individual expanded tree terms need not be projectively basic*. Thus one must do this atlas partition before applying absolute estimates termwise. On a max chart, integrate absolute Gaussian factors first. Hölder and C_eᵀ M⁻¹ C_e≤1/t_e bound the absolute top product by a constant times ∏_{e∈I}t_e^(-1/2). Keep each spanning-tree ratio w_T/U≤1, bound the signed tree-current coefficients by their absolute values, and use the ordinary sector proof:
at a sorted small prefix P, U is bounded below by the greedy spanning-tree cotree monomial with exponent h(P); I is a forest (indeed a tree after contracting b) and |I∩P|≤rank(P). The exponent slack is |P|−3h(P)/2−|I∩P|/2≥rank(P)−|P|/2>0. Hence every tuple is absolutely integrable on its max chart before Gaussian cancellation, and true Fubini allows the explicit edge factors
F_r(Q)=∫₀¹ t^r e^(−tQ/2)dt=(2/Q)^(r+1) γ(r+1,Q/2),
with continuous value 1/(r+1) at Q=0. Chart b contributes its original exp(−Q_b/2). Sum over finitely many max charts, physical exterior partitions and finite tree tuples to obtain an exact whole-graph flow transfer. A forest connectivity frontier can track each tree state on a bounded-width graph but q and the number of tree copies grow with n/mark degree, so no fixed-state or practical asymptotic runtime claim is made.

**Nonzero two-loop benchmark and failed unbounded analogue.** Take the two parallel two-edge paths plus direct b (K4−e); label edges (0,1,2,3,b), paths grouped and oriented u→v. Choose top I=(0,2), hol J=(1,3), and both hol tree choices T=(1,3,b). Their tree currents are the midpoint sources p,q. In the path cycle basis, K_(02)=−1/U, shuffle sign −, both cycle minors +, universal factor −1/2. The contracted tuple density is therefore −pq t_0² t_2²/(2U^(9/2)). Over an unbounded b chart it is integrable after Gaussian Wick contraction and equals −πpq/63 by uniform split Beta and final Dirichlet integrals. The corresponding q_replica=7 uncontracted Gaussian integral after unbounded time integration is *not* absolutely convergent: each path shares one seven-dimensional replicated flow r_i, and its two edge powers give a factor proportional to ||r_i||^(-8). The top product contains only one component of each r_i. For r_1→0 along a cone with |r_1 component|≥c||r_1|| and r_2 in a fixed open bounded box of nonzero top component, the chart exponential stays bounded below and the absolute radial exponent is 6+1−8=−1. Thus replacing γ by the full Gamma without max-chart restriction is not justified even here.

On the b-maximal cube t_e∈[0,1], the exact same tuple is safely absolutely Fubini-integrable. Its magnitude after removing −pq/2 is
C=∫₀²∫₀² h(s)h(t)/(s t+s+t)^(9/2) ds dt,
where h(s)=s³/3 on [0,1], h(s)=[1−(s−1)³]/3 on [1,2], obtained by grouping each path sum and integrating the squared first-edge time over its constrained split. Direct exact integration by affine substitution in t, followed at each endpoint t=a by z=√(s+a(s+1)), gives
C=−1616 atan(√5)/315−2152√5/2025−304/945+8 atan(√2)/63+148√2/189+292√3/315+808π/945+788 atan(2√2)/315.
The defining positive integral proves C>0 (the approximate 0.00079237609177521 is only illustrative). Functions under the endpoint substitutions are rational with poles at z=0 and z²+1=0, so the exact replay is ordinary rational partial fraction integration. This is a nonzero single max-chart tuple, not a claim that the bounded chart alone equals the complete graph period.

```python

import sympy as S
t,q,z=S.symbols('t q z',positive=True)
h=[t**3/3,(2-3*t+3*t**2-t**3)/3]
N=S.Rational(9,2)
def primitive(h,a):
    # endpoint t=a, return as polynomial in Q=sqrt(q+a(q+1)) times rational in q
    R=0
    for (m,),c in S.Poly(h,t).terms():
        for k in range(m+1):
            R+=c*S.binomial(m,k)*(-q)**(m-k)/(q+1)**(m+1)*z**(2*(k+1-N))/(k+1-N)
    return R
total=0
for j in range(2):
 for i in range(2):
  for a,sg in [(i,-1),(i+1,1)]:
   V=(z*z-a)/(a+1)
   R=S.cancel((primitive(h[i],a)*h[j].subs(t,q)).subs(q,V)*2*z/(a+1))
   V0=S.sqrt(j+a*(j+1));V1=S.sqrt(j+1+a*(j+2))
   Q=S.integrate(S.apart(R,z),z)
   total+=sg*(Q.subs(z,V1)-(S.limit(Q,z,V0,dir='+') if not V0 else Q.subs(z,V0)))
print('core',S.simplify(total),'decimal',S.N(total,14))

```

Independent symbolic replay verified the bounded-chart exact primitive. The unrestricted termwise precontraction order is not used.
