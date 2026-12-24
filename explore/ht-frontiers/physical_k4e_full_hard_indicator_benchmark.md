# Complete signed K4−e validation of the local hard-indicator time transfer

This independently exercises the exact local delta/flow time kernel of [the fixed-width hard-kernel representation](physical_full_max_chart_fixed_width_delta_transfer.md) by elimination in a complete low-loop graph. The answer agrees with the known two-loop parallel-path period; this is a validation of the new transfer, not a claim of a new period or a strict six-loop evaluation.

Use terminals u,v with v grounded, two u→midpoint_i→v paths and direct b:u→v. Edge order is by paths then b. Midpoint sources are p,q and u source L. In b-max chart t_b=1 and the four path edges obey 0<t<1. Divergence fixes second-edge physical current y_i+p_i if first edge current is y_i, and y_b+y_1+y_2=L. The local chart delta gives y_b=φ_u. For each midpoint φ_i the hard kernels therefore impose
g_i=(φ_u−φ_i)/y_i ∈(0,1),  h_i=φ_i/(y_i+p_i)∈(0,1),
and contribute factors 1/|y_i(y_i+p_i)|. Generic zero-current loci have zero chart measure at any nonzero source on this biconnected graph; the delta formulation covers the exceptional source directly. At fixed φ_u, the determinant of (y_i,φ_i)↦(g_i,h_i) is −(g_i+h_i)/[y_i(y_i+p_i)]. Its absolute inverse cancels both hard denominators, leaving 1/T_i with T_i=g_i+h_i. Explicitly y_i=(φ_u−p_i h_i)/T_i. The terminal source delta now uniquely solves φ_u, giving Jacobian 1/(1+1/T_1+1/T_2). Altogether the local deterministic-current elimination gives 1/U with U=T_1 T_2+T_1+T_2, and the true b-max cube in g_i,h_i, not an unrestricted chart.

Top flow divergence puts the same J_i along both edges of path i and J_b=−(J_1+J_2). The two Grassmann rows in the path basis give the exterior stacked determinant −pq J_1J_2: grouping the rows by paths swaps one pair, and each local 2×2 block determinant is J_i times the fixed midpoint current difference p_i. With pinned (-1/2) this is +pq J_1J_2/2. The top real Gaussian integral then gives
(2π)^(-1)∫ J_1J_2 exp[−(T_1J_1²+T_2J_2²+(J_1+J_2)²)/2]dJ = −U^(-3/2).
Multiplication by U^(-1) yields the actual b-max signed value −pq C0/2, where
C0=∫₀²∫₀² h(s)h(t)(s t+s+t)^(-5/2)ds dt and h(T)=T for 0≤T≤1, 2−T for 1≤T≤2.
Using affine substitution in t followed by sqrt at each rational endpoint gives the exact constant
C0=−64 atan(√5)/3−16√5/3−16/3+8 atan(√2)/3+16√2/3+16√3/3+32π/9+28 atan(2√2)/3.
Positivity follows directly from the displayed integral (decimal 0.18869769706807 only for sense of scale). The elementary replay works by rational partial fractions in the square-root variable, with endpoint cancellations via limits.

**Completion over all max charts.** After physical local/Gaussian contraction the signed form is projectively basic, so it may be compared in the direct b chart also for the four complementary regions where a path edge is maximal. In the complete direct chart the contracted scalar core is U^(-5/2) on all positive g_i,h_i, exactly the same formula above without the cube cap. This is a statement after contraction, not an interchange of an unrestricted hard kernel with signed raw Gaussian integration. Grouping each path by T_i gives factor T_1T_2; with z_i=1/T_i the integrated scalar is
∫_{(0,∞)^2} (z_1 z_2)^(-1/2)(1+z_1+z_2)^(-5/2) dz_1 dz_2
=π Γ(3/2)/Γ(5/2)=2π/3.
The sets where one of the four path edges exceeds the other four are permuted by the split and path symmetries of this already contracted scalar density. Thus each path-max scalar chart gives (2π/3−C0)/4. More directly, if g_1 is maximal, write h_1=g_1 r_1, g_2=g_1 r_2, h_2=g_1 r_3, s=1/g_1, all r_i,s∈[0,1]; the chart core becomes [(1+r_1)(r_2+r_3)+s(1+r_1+r_2+r_3)]^(-5/2) ds dr, with Jacobian g_1³ and U scaling cancelling exactly as expected. All five physical max chart contributions therefore sum to −π p q/3, including +2π for p=1,q=−6. This validates the normalization, signed odd grouping and local hard restrictions in a complete low-loop benchmark. It is not a complexity estimate or a new function-class statement.

Exact replay for C0 (SymPy exact rational integration, about one second):

```python

import sympy as S
t,q,z=S.symbols('t q z',positive=True)
h=[t,2-t]
N=S.Rational(5,2)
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

Independent exact replay reproduced the trigonometric endpoint expression; this is a normalization check against the known complete value.
