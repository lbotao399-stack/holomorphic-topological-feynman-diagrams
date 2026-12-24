# Physical source in the shifted positive-action infinity cluster

Use the pinned four-terminal mixed graph, d=(a,b,c_pin)=(1,2,3), one positive active normalized z-arm source beta, and h=-R², R→+∞, s=1/R. All phases specified below are relative to the previously published divided-cut and h-loop conventions. We identify three actual branches with three loaded weighted exponential elliptic periods at leading order. This is an asymptotic equality, not an equality of the full finite-h graph with a local elliptic product, and not an open full h-order claim.

## Physical source in the reciprocal and product charts

Write P,Q,S for barycentrics, M their first moment, B their second, L=h−M², L0=h−B, kappa=M L0/L. Let Delta_i=∏_{j≠i}(d_i−d_j), Delta=∏_{i<j}(d_j−d_i)>0. Then
P_i=g_i^old(M)/(M Delta_i),
g_i^old=(kappa−d_j−d_k)M²+(h+d_jd_k)M−kappa h,
and dM∧dB=Delta dP∧dQ=−(L/M)dM∧d kappa. Also ∏Delta_i=−Delta² and L0=kappa L/M. If Y_old²=∏g_i^old, choose the fixed sheet root phase with phase²=−1 in W²=P Q S L0 L. On that sheet W=phase sqrt(kappa) L Y_old/(Delta M²). Change to x=1/M, Y=x³Y_old, g_i=x²g_i^old. The exact exponential branch of G=(exp(beta kappa)−1)/(beta kappa) gives the C 2-form
[
C_e = kappa^{1/2} e^{beta kappa} g_1g_2, d x∧d kappa /
      (phase, Delta_1 Delta_2, beta,Y)
]
with the branch choices just stated. From the actual differentiated relative form P Q/(2L) eta with source G+2 kappa G', its exponential ratio on the same chart is
(K'_e/C_e=(2 beta−1/kappa)/(2kappa (hx²−1))).

At the shifted cluster kappa=epsilon/(2s)+u, x=s(epsilon+sqrt(s) z), g_i=(epsilon/2)(eta−R_i)+O(sqrt(s)) with v=4epsilon u, eta=z²+v, R_i=2epsilon(d_j+d_k). The Kprime/C ratio tends to −beta epsilon s. Normalize Ytilde²=prod(eta−R_i), W=zYtilde, P_3(eta)=prod(eta−R_i), Q_2(eta)=(eta−R_1)(eta−R_2), and c=beta epsilon/4. Then d x∧d kappa contributes s^(3/2) d z∧d u, d z∧d u/Ytilde=d eta∧d v/(8epsilon W), and choosing correlated sqrt branches multiplies sqrt(epsilon/2) from kappa with sqrt(epsilon/2) from g_1g_2/Y to epsilon/2. Equivalently after the product map y²=P_3(eta), v=eta−w², W=w y, d eta∧d v/W=−2d eta∧dw/y, the leading C form is
[
-rac{s e^{beta epsilon/(2s)}}{8,phase,Delta_1 Delta_2,beta}
e^{c eta} Q_2(eta)rac{d eta}{y}∧e^{-c w²}dw.
]
The possible common branch sign has already been included in the sheet phase. This shows why the holomorphic elliptic oval is not literally the physical numerator: the required weight is Q_2. For epsilon=+ and the pinned labels, R_1=10,R_2=8,R_3=6; Q_2=(eta−10)(eta−8).

## Matching actual saddles, not an unspecified contour lift

Pin the named published contours in MIXED_FOUR_TERMINAL_INFINITY_DOUBLE_ACTION_STOKES.md (commit 29f045ede25d517f32477e661211d3e88014c9ea) and MIXED_FOUR_TERMINAL_INFINITY_TRIPLE_ACTION_STOKES.md (commit 073afe557b690e56bd95e0188cd4ec179a0e9cb5), in subject/foundations/nonlaman/. The exact h4 circle used in the latter is in MIXED_FOUR_TERMINAL_H4_NEW_ACTION_ORDER_SEVEN.md at d7673721b73349636fa1e0412b02416666322e47.

In the established negative-v saddle, V=(a+b)theta+(a+c_pin)(1−theta), varepsilon=h−a², M=a+varepsilon/v_old and
kappa=(a v_old+varepsilon)(v_old−V)/((v_old−a)²+R²).
Put v_old=−R+sqrt(R)t (a fixed O(1) recentering is harmless). Then uniformly on bounded t,theta:
x=s(1−sqrt(s)t+O(s)),
kappa=R/2+V/2−t²/4+O(sqrt(s)),
z→−t, eta→2V, w²=eta−4u→t².
The Gaussian on the actual diameter is therefore exp(−beta t²/4). The published contour gap and domination justify this local change and suppress the non-saddle portions; replacing beta=1 by fixed beta>0 rescales the same phase gaps and Gaussian moments. On the h4 contour the additional endpoint scale is r=tau/R and its published domination is also unchanged for fixed beta>0.

1. Old once-counterclockwise infinity loop from the direct a=1 lowest cut: V=4−theta, hence eta∈[6,8]. Published W=sqrt(theta/(1−theta)), T=(1+theta)/2. Exactly Q_2/sqrt(P_3)=2W sqrt(T) at eta=8−2theta, so the absolute weighted period on [6,8] is 4 times the published angular mean integral. The C phase is −i: on the established upper flattened v segment the saddle has P_root<v_old<V, sqrt(v_old−P_root)>0 and Q>0, while arg(v_old−V)=+pi gives (v_old−V)^(3/2) phase −i. The same phase follows from the exact exterior formula in MIXED_FOUR_TERMINAL_CONJUGATE_INFINITY_MONODROMY.md at 29c41ea1d5a2cc67edb6ce1651f00caf7fca93df and the positive old branch normalization.
2. Physical h9 defect: relabel the saddle a=3, V=5−theta, eta∈[8,10]. At eta=10−2theta, |Q_2|/sqrt(|P_3|)=W/sqrt(T), W=sqrt(theta(1−theta)), T=1−theta/2. The absolute weighted period is twice its angular mean integral. The actual diameter is right to left with positive lifted roots, so the leading C phase is −1.
3. Physical h4 defect: use the original a=1 chart y=v_old−3, r=(1−theta)/y=tau/R. At y≈−R, theta→1+tau and V→3−tau; eta∈(−∞,6], w→±t. At eta=6−2tau, |Q_2|/sqrt(|P_3|)=2 tau^−1/2 sqrt((1+tau)(1+tau/2)). In the exact C density from the h4 circle, −varepsilon∼R², y²∼R², r^−1/2=R^1/2 tau^−1/2, sqrt(B)∼R sqrt(1+tau/2), Q_den^−5/2∼(2R²)^−5/2, G_e∼2 exp(beta kappa)/(beta R), dy≈sqrt(R)dt and dr=R^−1 d tau. Multiplying the published c_*=1/sqrt2 gives the leading pre-Gaussian positive constant 1/(4 beta) times R^-1. The real positive Gaussian integral is 2 sqrt(pi/beta); on the actual left-to-right diameter the phase is +1. Using |d eta|=2 d tau again yields the same normalization in terms of the weighted eta interval.

Precisely, define I_J(c)=∫_J exp(c eta)|Q_2(eta)|/sqrt(|P_3(eta)|) d eta for the three respective real segments above. Let p_J be the stated phase −i,−1,+1. Then
C_J(-R²) ~ p_J sqrt(pi)/(8 beta^(3/2)) I_J(beta/4) R^-1 exp(beta R/2).
This common constant follows either by the explicit chart product (-Delta_1 Delta_2=2 and real Gaussian 2 sqrt(pi/beta), using a single interval), or from the original saddle normalizations as checked for all three above. No uncertain closed-oval factor is needed. Since the leading jump combination comes from (4/3)h² ∂_h² C, while 4h∂_h C and -(2/3)h Kprime are each down by one R power, the true divided cut has
rho_J(-R²) ~ p_J sqrt(pi beta)/96 I_J(beta/4) R exp(beta R/2).
Every I_J(beta/4)>0 for beta>0. This proof identifies the actual source and phase with the established physical contours and does not identify subleading transport data with this leading local model.

## Three independent source functions and exact weighted local operator

Consider the fixed elliptic three weights on disjoint real intervals. Any constant relation among the three I_J(c) on Re c>0 is impossible: fix c0>0, analytically continue to c=c0+i t and apply Fourier injectivity to the finite signed measure with density e^(c0 eta) times the piecewise weighted elliptic densities. Their supports are disjoint and positive in their interiors. Thus the leading physical coefficient functions sample all three local rapid source directions. This is a varying-source statement, not a claim that three scalar leading values at fixed beta themselves span three asymptotic powers.

Write eta=8+x and remove the common e^(8c). The unweighted period on a chosen interval satisfies c U'''+(3/2)U''−4cU'−2U=0, and the weighted moment, up to fixed phase/sign, is W=U''−2U'. Algebraic elimination gives
c W'''+(7/2)W''+(2−4c)W'−6W=0.
The 3×3 rational cyclic determinant of the row (0,−2,1) is −8/c². For the old compact [6,8] period minimal order is exactly three, either by inverse cyclic gauge or Fourier-leading coefficient degree: Q_2 changes the local density exponent from −1/2 to +1/2 at its two zeros but leaves a branch point at each of the three R_i. Multiplying by e^(8c) and the physical source power beta^(−3/2) (C) or beta^(1/2) (rho) preserves order since their log derivatives are rational in c. In the original fixed pin notation c=beta/4. This source order is not an alternative computation of the full displacement h order.

## Replays

```python

import sympy as s
c=s.symbols('c');Q=s.Rational
G=s.Matrix([[0,1,0],[0,0,1],[2/c,4,-Q(3,2)/c]])
t=s.Matrix([[0,-2,1]])
rs=[t]
for i in range(3):rs.append((rs[-1].diff(c)+rs[-1]*G).applyfunc(s.factor))
V=s.Matrix.vstack(*rs[:3])
print("cyclic determinant",s.factor(V.det()))
p=(rs[3]*V.inv()).applyfunc(s.factor)
print("W''' =",p,list(p))
# denominator and exact identity
expected=s.Matrix([[s.Rational(6,1)/c, 4-2/c, -s.Rational(7,2)/c]])
assert (p-expected).applyfunc(s.factor)==s.zeros(1,3)

```

```python

import mpmath as m
m.mp.dps=60
c=m.mpf(1)/4
sq=m.sqrt
A0=m.quad(lambda th:4*sq(2)*m.sin(th)**2*sq(1+m.sin(th)**2)*m.exp(c*(8-2*m.sin(th)**2)),[0,m.pi/2])
A9=m.quad(lambda th:4*(m.sin(th)*m.cos(th))**2/sq(1-m.sin(th)**2/2)*m.exp(c*(10-2*m.sin(th)**2)),[0,m.pi/2])
A4=8*m.exp(6*c)*m.quad(lambda x:m.exp(-2*c*x*x)*sq((1+x*x)*(1+x*x/2)),[0,1,m.inf])
for i,z in enumerate([A0,A9,A4]):
 a=sq(m.pi)/8*z
 print(i,m.nstr(z,24),m.nstr(a,24),m.nstr(a/12,24))

```

At beta=1, absolute C coefficients (in old,h9,h4 order) are 6.58211742410131931190133, 1.92164423469044424765763, 17.1706330829556609063524; the absolute rho coefficients are these divided by 12. Numerical values are a comparison, not the proof of the exact contour matching.

## Finite true coalescing-pair core: an exact source obstruction

At h=b²+s², kappa=kappa0+s u, x=1/b+s v, kappa0=(b+c_pin)/2, write q=A v²−2b u v+C with A=−b²(b+c_pin)/2, C=(b−c_pin)/(2b²). In the finite cluster g_bc=s²q+…, g_ab=s const·v+…, and g_ac has nonzero constant. Let Y_loc²=v q (absorb the nonzero constants in the sheet phase). At h=4 with b=2, this is the D_bc cluster and the actual numerator g1g2 includes g_bc and the nonvanishing g_ac. Since dx∧d kappa=s² dv∧du, its leading C_e coefficient is s^(5/2) times a nonzero scalar times q dv∧du/Y_loc. However it is exact:
[
rac{q}{Y_{loc}}dv∧du
=rac{1}{3b},d!left(rac{q²}{vY_{loc}},dvight),
]
because ∂_u q=−2b v and ∂_u log Y_loc=(∂_u q)/(2q). This precludes interpreting the naive fractional density scaling as a nonzero closed core period. The leading Kprime ratio contributes an additional v-denominator and scalar power of s, which does not affect exactness in u.

The same leading check applies to other pin labels. The two source factors can be one of q and a nonvanishing factor, v and a nonvanishing factor, or q and v; each yields (q^gamma) with half-integer (gamma), times a function of v and dv∧du. More strongly, to any specified finite formal order, the expansion of the actual C_e or Kprime form on this fixed scaled core is a sum of terms
(a(v),u^j q^{k+1/2} dv∧du),
with j a nonnegative integer, k integral, and algebraic a(v) rational apart from a fixed half-power. The reasons are exact polynomial expansions of the g_i; the only leading u-dependent branch pole is q, leading g_ab is proportional to v, g_ac starts nonzero, (hx²−1) starts proportional to s v, and sqrt(kappa), reciprocal kappa, and exp(beta kappa0+beta s u) expand with polynomial coefficients in u. Rational h derivatives of the actual source at fixed barycentrics preserve this class at each fixed order: M is constant and the induced derivative of kappa has denominators only L or M (L leading in v in this core), while additional branch denominator terms change k by integers. After replacing u=(A v²+C−q)/(2b v), primitive integration in u is algebraic because all powers of q remain half-integral and never equal −1. The primitive lives in the same local meromorphic double-cover field. Hence every formal coefficient is exact when paired with a closed core cycle avoiding poles. This does **not** justify termwise use on the outward rapid/matching tails: the Taylor expansion is not uniform on u of order 1/s, and the primitive there can supply boundary contributions. It explains the absence of a nonzero compact core period, not the absence of the published physical h4 logarithmic defect.

Leading exact identity replay with the differential relation encoded on the double cover:
```python
import sympy as s
b,v,u,A,C=s.symbols("b v u A C")
q=A*v*v-2*b*u*v+C
# d_u(q^2/(v Y_loc))=(d_u(q^2)-q^2*Y'_loc/Y_loc)/(v Y_loc)
co=s.cancel((s.diff(q*q,u)-q*q*s.diff(q,u)/(2*q))/v)
assert s.cancel(co+3*b*q)==0
```


The embedded exact symbolic and high-precision numerical checks were reproduced in a cold replay.
