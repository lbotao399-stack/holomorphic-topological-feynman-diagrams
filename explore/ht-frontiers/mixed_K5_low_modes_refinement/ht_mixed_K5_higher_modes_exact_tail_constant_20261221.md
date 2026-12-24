# Exact leading constant of the full positive physical higher-mode tail

Canonical fixed real K5 2244343341, ordinary xy/xu and half yu, exact
phase-paired positive variable modes. Write R_K for the TRUE physical
sum over all spectral indices k>=K, on the complete real site domain.
The same signs, paired phase, and normalization as the preceding
global bound are used at every K. This result is not a finite-K
error estimate or a new upper/lower endpoint of P+Q.

Result: K^5 R_K converges to the exact compact integral
 (7/10) sqrt(pi) ∫_0^1 ∫_0^1
 (1−q²)(1+6q²+q⁴)(1−t)^3 sqrt(t(1−q²(1−t))) dq dt.
The rational/interval replay certifies
 [0.165429018852783561,0.165429027154304664]
for this limiting coefficient, not for a finite K tail.

## Scaling with exact physical pair factors and domination

Let W_d=(2/pi)(P0P3)^d P5 be the site density per hyperbolic area,
d_x=d_y=9/8, d_u=5/4. The established phase-paired physical remainder is
128sqrt(pi) times ∫ W_x W_y W_u z_xy Fn_x Fn_y · n^K
  ∫_0^1 w^(2K) sqrt((1−w²)(1−m w²))/(1−n w²) dw
over x,y,u, with m=z_yu², n=z_xy z_xu z_yu. Here
K_xy·4/pi=z_xy, not an extra constant in the limit.
At coincident finite sites z_xy Fn_x Fn_y→1, directly by the exact
formula for the positive Busemann ratios.

For each x choose a measurable orthonormal frame (e.g. the
upper-half-plane coordinate frame). Hyperbolic polar exponential is
global. Write y=exp_x(Y/K), u=exp_x(U/K), w=exp(−a/K),
P=|Y|, Q=|U|, S_K=K h_yu, L_K=P+Q+S_K.
Then n^K=e^(−L_K) exactly, w^(2K)=e^(−2a), and
the angular ratio becomes exactly
 sqrt((1−e^(−2a/K))(1−e^(−2(a+S_K)/K)))
 / [1−e^(−(2a+L_K)/K)].
As K grows, the normal-coordinate distance gives S_K→S=|Y−U|;
therefore the ratio tends to sqrt(a(a+S))/(a+L/2), L=P+Q+S.
The null point a=L=0 can be ignored. Area Jacobians
dA_y=K^(−2) [sinh(P/K)/(P/K)] dY and analogously for u,
and dw=−K^(−1)e^(−a/K) da, give the full K^(-5) power.

For every K≥2 the exact angular ratio is in [0,1] by the
square identity and m≥n²; n^K≤exp(−P−Q), and each normalized
area Jacobian after K^-2 is ≤exp(P/K) or exp(Q/K).
Together with W_y,W_u uniformly bounded on the entire hyperbolic
plane, z_xy Fn_x Fn_y≤1 and W_x integrable, this dominates
the rescaled integrand by C W_x(x) exp(−(P+Q)/2−2a).
This controls separately: the ideal radial tail of the root x,
rescaled vectors Y,U outside a bounded radial set, and the angular
w layer after the a change (a near 0 and a→∞ both integrable).
No limit involving a cutoff parameter K-dependent outside those
dominated variables is exchanged. Dominated convergence yields
128sqrt(pi) · (∫ W_x W_y W_u dA_x) · C_E, where
 C_E=∫_(R²×R²) exp(−P−Q−S)
      ∫_0^∞ exp(−2a) sqrt(a(a+S))/(a+(P+Q+S)/2) da dY dU.

## Independent elementary physical collision-density audit

Using the exact signed Fermi Poisson formulas,
 (P0P3)^(7/2)P5³ = (c²/4)^(7/2) [c/(2(cosh s−v))]^3.
Then including (2/pi)^3 and dA_H=c^(-2)ds dtheta gives
 ∫W_xW_yW_u = [1/(128pi³)]∫ c^8/(cosh s−v)^3 ds dtheta.
Change to signed psi with sinh s=c tan psi and rationalize
 (cosh s−v)^(-3)=(cosh s+v)^3/(c^6 sec^6 psi).
Reflection theta→−theta cancels the odd v terms. The remaining
integral is
 [1/(128pi³)] ∫ c³ {cos^4 psi·(1+3v²)
                            + c² cos² psi sin² psi} dtheta dpsi.
Elementary exact integrals give
 [1/(128pi²)] [(3/8)(4/3+3·4/15)+(1/8)(16/15)]
 = 7/(960pi²).
This derivation is independent of the ideal-star gamma formula
or archive scalings. It agrees with the star at exponents
(p,q,r)=(7/2,7/2,3). In particular there is one 128sqrt(pi)
prefactor, and no additional factor π/4, angular phase or
normalization of the actual site measures in the limit.

## Euclidean reduction and exact positive coefficient evaluation

Put Z=U−Y and s=|Z|. For fixed Z the planar area
{|Y|+|Y+Z|≤u} (u≥s) is the ellipse area
 π u sqrt(u²−s²)/4. Differentiate this area and use the
radial measure 2πs ds for Z. If R=u+s, ρ=s/R∈[0,1/2],
and a=Rb/2, the resulting exact factors are
 C_E = (π²/4) ∫_0^(1/2) [ρ(2(1−ρ)²−ρ²)/sqrt(1−2ρ)] dρ
         ∫_0^∞ ∫_0^∞ R^4 e^{−(1+b)R}
             sqrt(b(b+2ρ))/(1+b) dR db.
Integrate R to 24/(1+b)^5. Substitute b=t/(1−t) and
q=sqrt(1−2ρ). This gives C_E=(3π²/4) times the displayed
compact integral. Combining with 128sqrt(pi)·7/(960pi²)
gives the final prefactor (7/10)sqrt(pi).

For rational replay expand sqrt(1−z)=1−Σ_(n>=1) ω_n z^n,
ω_n>0, Σω_n=1, z=q²(1−t). Then the compact integral is
 A_0 B_0 −Σ_(n>=1) ω_n A_n B_n,
 A_n=1/(2n+1)+5/(2n+3)−5/(2n+5)−1/(2n+7)>0,
 B_n=B(3/2,n+4)>0.
These are the exact nonnegative monomial integrals of the
separated compact factors. Since A_n and B_n both decrease,
the omitted subtraction after N has size no more than
 (1−Σ_(n=1)^N ω_n) A_(N+1) B_(N+1).
There is no numerical recognition, no extrapolation in K,
and no unknown π convention. The stdlib runner uses exact
fractions, positive recurrence, and separately directed pi
and its square root, with integer root floors/ceilings:
    python3 ht_mixed_K5_higher_modes_exact_tail_constant_20261221.py 128
SHA 912b532848f8667515d17c6edb1eb893383b97672561f3b2e575ad6b7deae45a.
EXIT0 reproduces the interval above. The explicit global finite
tail ceiling remains the separate earlier result; do not insert
this leading coefficient alone into a finite-K replacement.
