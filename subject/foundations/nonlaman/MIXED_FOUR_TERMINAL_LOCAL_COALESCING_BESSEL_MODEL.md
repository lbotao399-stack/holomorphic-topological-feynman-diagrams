# Local coalescing thimble tests: finite coupled pair and shifted infinity Bessel model

Scope: exact scaled limit models. No assertion of open full h-order, or identification with a complete finite-displacement amplitude. Base pins 0<a<b<c_pin, active source beta. The local source c below is not the largest pin.

## Shifted infinity and interacting nearest nodes

At h=-s^-2, kappa=epsilon/(2s)+u, x=s(epsilon+sqrt(s) z), epsilon=±1, the reciprocal g_bc tends to epsilon z²/2+2u-b-c_pin. The three nodes share the leading exponential but their finite u offsets (pair sums)/2 are distinct. For epsilon=+ and u between the first two offsets, the corresponding nearest imaginary and real branch pairs are joined by perpendicular diameters, the third pair lying farther along the real direction. The two diameters intersect once away from branch loci and their double-cover lifts intersect twice with equal oriented sign (deck reverses each cycle direction, preserving the sign of local crossing). Thus the neighboring vanishing cycles intersect with absolute value 2. Their transvections are not commuting; relative-bouquet thimble coordinates do not require commuting. The shifted cluster is a genuine sextic local genus-two model, not three disjoint curve blocks.

Set v=4 epsilon u, R_i=2 epsilon(d_j+d_k), xi=z², eta=xi+v, P=product(eta-R_i), and normalize Ytilde²=P. The two elliptic quotients are the constant Ytilde²=P(eta) and the moving W²=(eta-v)P(eta), W=z Ytilde, from the involutions (z,Ytilde)→(-z,Ytilde) and (z,Ytilde)→(-z,-Ytilde). The marked infinity pair is in the moving quotient. For c=beta epsilon/4 the remaining exponential is e^(cv).

The finite product cover y²=P(eta), v=eta-w², W=w y, has deck (y,w)→(-y,-w) and exactly pulls back
e^(cv) d eta ∧ d v / W = -2 e^(c eta) d eta/y ∧ e^(-c w²) d w.
For the normalized original form d u ∧ d z/Ytilde, multiply the left by -1/(8 epsilon), since du=dv/(4 epsilon), dz/Ytilde=d xi/(2W) at fixed v, and d xi=d eta-dv. If not normalizing Ytilde, add the nonzero factor (epsilon/2)^(-3/2) from the original quadratic limits. On product rapid/oval and Gaussian cycles, Fubini gives -2 times the elliptic period times sqrt(pi/c), with orientation, square-root branch, and nonzero covering multiplicity specified by the chosen cycle.

The invariant product contribution has rank three: the affine elliptic exp(c eta) twist has Euler characteristic -1 and irregularity two (pole order of eta), so H¹ rank3. It is entirely odd under y→-y because the invariant A¹_eta exp(c eta) twist has zero H¹. The exp(-c w²) Gaussian has H¹ rank1 and is odd. The tensor H² is consequently invariant rank3. Independently, the nonconstant rank-three elliptic system (including its puncture dimension) has three finite rank-one nodes in v, hence three middle rapid dimensions by the relative-bouquet comparison. The constant elliptic twist contributes zero. Restrict the rank statement to the invariant product/intersection contribution; it is not a claim about additional exceptional classes on resolving the three finite quotient fixed points.

## Exact local-source order and pinned Bessel formula

For three real ordered R_i let f(c)=2 integral_{R1}^{R2} exp(c eta) d eta/sqrt(P(eta)) with positive real square root. It is positive for c real. Its exact annihilator is c P(D_c)+P'(D_c)/2, by the exact derivative d(exp(c eta)y) and vanishing endpoint terms. It has minimum order exactly three over C(c): clear denominators of any relation L=sum b_j(c)D_c^j of order n. Fourier–Laplace injectivity for the compactly supported density converts L into sum b_j(-D_eta) eta^j in that order. For m=max deg b_j, the highest eta derivative coefficient is (-1)^m sum [c^m]b_j(c) eta^j ≠0 of degree ≤n. On the interior it annihilates the analytic inverse-square-root density. The latter continues with a nonremovable square-root singularity at every R_i, including R3 outside support. All three must be zeros of the leading coefficient, so n≥3. A Gaussian c^-1/2 gauge has rational log derivative and leaves order unchanged.

At pins 1,2,3 and epsilon=+, R_i=6,8,10. Center f=e^(8c)U; P_center(x)=x³−4x and equation c U'''+(3/2)U''−4 c U'−2 U=0. It is the symmetric square of y''+(1/(2c)) y'−y=0, with y=c^(1/4)I_{±1/4}(c). The oval moments after x=-2 t are U(0)=B(1/4,1/2)/sqrt(2), U'(0)=-sqrt(2)B(3/4,1/2). Analyticity removes the c^1/2-leading cross product; matching the two analytic basis moments gives
U(c)=pi^(3/2)/sqrt(2) · c^(1/2) [ I_{-1/4}(c)^2 − I_{1/4}(c)^2 ].
The Gaussian cancels c^(1/2). For separate AP pins (mu-d,mu,mu+d) with terminal still 0, shift by center 4 mu and replace U(c) by d^(-1/2)U(dc), with the same Gaussian/Bessel cancellation. This is an invariant local cluster property, not trivial common scaling around the fixed terminal.

For general centered cubic x³+p x+q, the operator is cD³+(3/2)D²+p cD+(p/2+q c). It satisfies the scalar symmetric-square coefficient identity exactly when q=0 (AP); normalized coefficients would force second-order p_2=1/(2c), q_2=p/4, giving the last normalized coefficient p/(2c), which differs by q otherwise. This is not a claim excluding every possible differential-module transformation.

## True finite discriminant-pair collision and the lost rapid boundary

At h=b²+s², kappa=(b+c_pin)/2+s u, x=1/b+s v, the expansions are
g_bc=s²[A v²−2 b u v+C]+O(s³), g_ab=s b(a−c_pin)v+O(s²), and g_ac=(b−a)(b−c_pin)/b+O(s),
with A=−b²(b+c_pin)/2, C=(b−c_pin)/(2b²). Thus the finite pair is a true triple x-cluster with scaled elliptic curve equivalent over C to T²=z(z²−2Uz+1). Its two vanishing cycles have intersection of modulus 2: for large U let r_+∼2U, r_-=1/r_+, set z=r_+ t, T=r_+^(3/2)Y. Legendre lambda=r_-/r_+ winds twice around 0 giving a unipotent monodromy, while r_+^(3/2) changes sign. Hence loop trace −2, and the two Picard–Lefschetz transvections have trace 2−intersection². For contrast, an omitted fixed-node crossing kappa=a with D_bc has g_bc(1/a)=(a−b)(a−c_pin)/a≠0 and disjoint vanishing arcs.

At the finite pair exp(beta kappa)=exp(beta kappa_0)exp(beta s u) tends to a constant on bounded u, with rapid boundary escaping to the matching region. The scaled local elliptic H¹ has no global horizontal invariant (two intersecting vanishing cycles), two unipotent rank-one finite nodes, and ordinary middle H¹ zero on affine u: Euler gives 2 before deleting the two invariant residue dimensions. Thus a superficial inner dx/Y~s^-1/2 and d kappa=sdu does NOT certify a fractional finite-h mode. There is no two-dimensional compact middle sector for this finite scaled core, and rapid paths must be matched out. This is consistent with the pinned nilpotent monodromy at finite h=b²; unlike the shifted infinity cluster, its exponential does not retain a genuine scaled Gaussian rapid end.

## Replays

```python

import sympy as S
a,b,c,e,s,u,z,v,x,h,k,w,eta=S.symbols('a b c e s u z v x h k w eta')
g=lambda p,q:k-p-q+(h+p*q)*x-k*h*x*x
# s=t² notation at infinity makes the quadratic zoom polynomial.
t=S.symbols('t')
j=S.expand(g(b,c).subs({h:-t**(-4),k:e/(2*t*t)+u,x:t*t*(e+t*z)},simultaneous=True))
for sign in [1,-1]:
 q=S.expand(j.subs(e,sign))
 assert q.coeff(t,0)==sign*z*z/2+2*u-b-c
 assert all(q.coeff(t,i)==0 for i in range(-4,0))
# True finite collision with the discriminant pair meeting at h=b².
sub={h:b*b+s*s,k:(b+c)/2+s*u,x:1/b+s*v}
q=S.expand(g(b,c).subs(sub,simultaneous=True))
assert S.cancel(q.coeff(s,0))==0 and S.cancel(q.coeff(s,1))==0
assert S.cancel(q.coeff(s,2)-(-b*b*(b+c)*v*v/2-2*b*u*v+(b-c)/(2*b*b)))==0
q=S.expand(g(a,b).subs(sub,simultaneous=True))
assert S.cancel(q.coeff(s,0))==0 and S.cancel(q.coeff(s,1)-b*(a-c)*v)==0
q=S.expand(g(a,c).subs(sub,simultaneous=True))
assert S.cancel(q.coeff(s,0)-(b-a)*(b-c)/b)==0
# At an omitted fixed-node/discriminant crossing, the two x pinches are disjoint.
assert S.cancel(g(b,c).subs({k:a,x:1/a},simultaneous=True)-(a-b)*(a-c)/a)==0
# Shifted infinity quotient product cover.
P=lambda eta:(eta-2*(a+b))*(eta-2*(a+c))*(eta-2*(b+c))
r=S.symbols('r')
assert S.expand(((eta-v)*P(eta)).subs(v,eta-w*w)-w*w*P(eta))==0
assert S.diff(eta-w*w,w)==-2*w
print('Shifted infinity, true finite cluster, disjoint crossing, product cover: exact PASS')

```

```python

import mpmath as m
m.mp.dps=60
for c in [m.mpf(1)/4, m.mpf(1),m.mpf(3)]:
 # x=-2 sin(theta)^2, clipping both endpoint square roots analytically:
 integ=2*m.quad(lambda th:m.exp(-2*c*m.sin(th)**2)/m.sqrt(1+m.sin(th)**2),[0,m.pi/2])*m.sqrt(2)
 rhs=m.pi**m.mpf('1.5')/m.sqrt(2)*m.sqrt(c)*(m.besseli(-m.mpf(1)/4,c)**2-m.besseli(m.mpf(1)/4,c)**2)
 print(c,m.nstr(integ,26),m.nstr(rhs,26),m.nstr(integ-rhs,8))
 assert abs(integ-rhs)<m.mpf('1e-53')

```

Quadrature values at c=1/4,1,3 to 26 digits: 2.9963701425383723802771319, 1.8640831330823676805030431, 1.0365634669749636932931668. Maximum discrepancy <2×10^-59 in this numerical cross-check; the identities above do not rely on it.


The embedded exact symbolic and high-precision numerical checks were reproduced in a cold replay.
