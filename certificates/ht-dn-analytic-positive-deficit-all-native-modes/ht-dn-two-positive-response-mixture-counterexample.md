# An explicit non-unimodal positive mixture of two native Gaussian pin responses

This is a counterexample for freely chosen positive weights on the original physical responses, not for mixtures constrained to a specific Poisson generating-family weight relation. It uses exactly two finite nonzero native modes, 1 and J=10^52. It neither contradicts nor weakens any of the established individual-mode peak theorems.

## Definition and actual Gaussian scalar pin

Use the original scalar pin law
  f_T(t)=(2/pi) sqrt(t)/(1+t)^2, t>0,
  A(p)=E[1-exp(-p T)],   G(p)=p A'(p)=E[p T exp(-p T)].
These are the physical scalar deficit and its log-coordinate derivative, not an auxiliary pin approximation. For each mode j with positive native density rho_j and true deficit delta_j, define its normalized physical response and derivative by
  H_j(p)=1+delta_j^(-1) int_0^1 A(pX) rho_j(X)dX,
  G_j(p)=delta_j^(-1) int_0^1 G(pX) rho_j(X)dX.
Thus p H'_j=G_j; this differentiation follows from the scalar Laplace formula and the bounded integrand on compact positive p intervals. Set
  H(p)=H_J(p)+H_1(p)/J,   Xi(p)=[G_J(p)+G_1(p)/J]/H(p).
This is exactly p H'(p)/H(p), the elasticity of the two positive responses. It is not the fixed-weight arithmetic average of their elasticities. Relative to unnormalized physical responses delta_j+int A rho_j the positive weights are 1/delta_J and 1/(J delta_1).

## Asymptotic counterexample mechanism, without conservative constants

This argument already produces a counterexample for all sufficiently separated finite pairs of modes 1 and J, independently of the explicit large integer below. The exact positive Laplace representation shows, with a constant independent of j and X,
  rho_j(X)=O(j^(-3/2)(1+jX)e^(-jX)), 0<X<1.
Indeed C_j=O(j^-3), 0<kappa<=X, each of a0,a1,a2 is O(1+jX), and the three zero-tilt Gamma values of L_m(0) are O(j^((m-1)/2)), m=2,3,4; each decreases with tilt. Multiply by (1-X)^(j+2)<=e^-jX. The exact constants used for the separate finite certificate are given later, but no constant there is required in this argument.

The exact value at the left endpoint follows from the positive coefficient representation at X=0:
  rho_j(0)=C_j[(1/2)(5/2)_j/j!+j+1] ~ [4/(5 sqrt(pi))] j^-3/2.
The left scaling theorem gives rho_j(z/j)/rho_j(0)->e^-z(1+2z) for each z>=0. Meanwhile the active beta density on q in [0,1/2] can be symmetrized as
  f_A(q)+f_A(1-q) = C0 sqrt(q(1-q))[(1-q)^2+q^2],
  C0=128/(5 pi).
In the active mass set q=z/j; the scaled integrand divided by its common j^-3/2 factor tends to C0 sqrt(z)e^-4z and is bounded by the same integrable function. Thus c_A,j ~ [8/(5 sqrt(pi))]j^-3/2. The global density envelope shows c_M,j=O(j^-5/2). Consequently delta_j~[8/(5 sqrt(pi))]j^-3/2 and rho_j(0)/delta_j->1/2.

For any sequence p_j>=0 with p_j/j->a in [0,infty), dominated convergence in the density envelope now gives the exact scaled limit
  j G_j(p_j) -> (1/2) int_0^infty e^-z(1+2z)G(az) dz.
In fact after X=z/j the integration is over 0<=z<=j, and the positive integrand is bounded by a constant times (1+z)e^-z since G is bounded. Also H_j(p)=1+O(1/j) uniformly in p. The limiting value is zero at a=0. At a=1 it is exactly 5/32: conditional on the scalar pin T, the z integral equals
  T/(1+T)^2 + 4T/(1+T)^3.
Under the original beta-prime law T/(1+T) has Beta(3/2,1/2) law. Its moments give E[T/(1+T)^2]=1/8 and E[T/(1+T)^3]=3/64, yielding (1/2)(1/8+4*3/64)=5/32.

For the actual positive-response mixture H=H_J+H_1/J and its elasticity Xi as defined above, the exact three limiting tests therefore are
  J Xi(1) -> G_1(1)>0,
  J Xi(sqrt(J)) -> 0,
  J Xi(J) -> 5/32>0.
At the middle and last point G_1 tends to zero by dominated scalar endpoint convergence. At each point the common mixture denominator tends to one by the uniform normalization and bounded H_1. The two endpoint limits in p are zero for every fixed J. Thus for any fixed constant 0<c<min(G_1(1),5/32), the level c/J has at least four distinct crossings for all sufficiently large J. This already disproves a universal positive-response-mixture peak theorem without a finite scan or the conservative constants that follow.

## Uniform high-mode bounds with exact constants

For every j>=64 the active mass c_A,j has the bounds
  (1/30) j^(-3/2) <= c_A,j <= 2 j^(-3/2).
Indeed its symmetric Beta(3/2,7/2) density on q in [0,1/2] satisfies
  (8/3) sqrt(q) < f_A(q)+f_A(1-q) < 9 sqrt(q).
To see this use the normalization C0=128/(5pi), 8<C0<9, and the exact symmetric factor sqrt(q(1-q))*[(1-q)^2+q^2] relative to C0. For the lower bound integrate (1-2q)^(2j) on 0<=q<=1/(8j), where the Bernoulli inequality gives at least 1/2. This gives a bound 8/[9*8^(3/2)] j^(-3/2) > (1/30)j^(-3/2). For the upper bound extend the exponential majorant exp(-4jq) to infinity, giving 9 Gamma(3/2)/(8 j^(3/2))<2 j^(-3/2).

The exact previously proved native ratio bound is
  c_M,j/c_A,j <= (13/16)[(pi/2)sqrt(m)+(8/3)m]/[1-(5/2)m],
  m=3/(8j+10).
For j>=64, m<1/100, so this ratio is strictly below 1/2. Hence the true deficit satisfies
  (1/60) j^(-3/2) <= delta_j=c_A,j-c_M,j <= 2 j^(-3/2).

Use the exact positive Laplace representation from the individual-mode theorem with kappa=X/(2-X), N=2j+3 and C_j=(48/5)(2j)!/(2j+3)!:
  g_j(X)=C_j(1+kappa)^2(a0 L_4+a1 L_3+a2 L_2),
  a0=(1-kappa)(1-kappa^2)(2N kappa+1),
  a1=(1-kappa)[2+(2N+1)kappa+4N kappa^2],
  a2=2N kappa^2,
  rho_j(X)=(1-X)^(j+2)g_j(X).
The zero-tilt Laplace integral has exact value
  L_m(0)=2^(m-2) Gamma(m/2) Gamma(j+(m+1)/2)/
            [sqrt(pi) Gamma(j+1) Gamma(m)].
Gamma Jensen gives L_4(0)<=2j^(3/2), L_3(0)<=j, L_2(0)<=2sqrt(j); positive Laplace tilt only decreases these integrals. For example the Gamma ratio in L_4 is at most (j+1)sqrt(j+2), by applying Jensen to its half-step after factoring out j+1. For j>=64, C_j<=6/(5j^3), (1+kappa)^2<=4, and kappa<=X gives
  a0<=1+5jX,   a1<=2+13jX,   a2<=5jX.
Consequently the full density satisfies the uniform upper bound
  rho_j(X) <= 160 j^(-3/2)(1+jX) exp(-jX),  0<X<1.
Indeed dropping powers j^(-1/2),j^(-1) from the m=3,2 terms leaves (24/5)[4+33jX] j^(-3/2) as an upper bound for g_j, and (1-X)^(j+2)<=exp(-jX).

There is also a useful strict lower bound on 1/j<=X<=2/j:
  rho_j(X) >= j^(-3/2)/1458.
Here kappa<=2/j, a0>=1/2, and C_j>= j^(-3)/3 because each of the three denominator offsets is at most 3j. Gamma Jensen also gives L_4(0)>=j^(3/2)/3: Gamma(j+1)/Gamma(j+1/2)<=sqrt(j+1/2), hence Gamma(j+5/2)/Gamma(j+1)>j^(3/2). The zero-tilt expectation E_(4,0)[u]<=3 sqrt(j) is the same explicit Gamma moment bound as in the native fence proof. Jensen applied to exp(-kappa u) yields L_4(kappa)>=exp(-6/sqrt(j)) L_4(0)>L_4(0)/3. Keeping just the a0 term gives g_j>=j^(-3/2)/54. Finally
  (1-X)^(j+2)>=(1-2/j)^(j+2)>=exp(-3)>1/27
for j>=64, by log(1-x)>=-x/(1-x). This proves the claimed lower bound.

## Three strict level tests at explicit finite p

The scalar inequality
  G(p) <= (2/sqrt(pi)) sqrt(p) < 2 sqrt(p)
follows immediately by replacing t^(3/2)/(1+t)^2 by t^(-1/2) in its defining integral. Also int_0^infty G(p) dp=E[1/T]=1; the last identity is the elementary Beta integral for beta-prime(3/2,1/2). On T in [1,2] the scalar pin probability is >1/18: the density is >1/18 there from sqrt(T)>=1, (1+T)^2<=9 and 2/pi>1/2. Finally 0<=A<=1, so H_J+H_1/J is between 1 and 2 for J>=19203: the high response is at most 1+19200/J by the uniform density and deficit estimates, and H_1<=c_A,1/delta_1=(3/10)/(13/100)<3.

First, at p=1 use X in [1/4,1/2]. The exact mode-one density is
  rho_1(X)=(1-X)^3(26+53X-39X^2)/50,
so on this interval rho_1>1/16. On T in [1,2], XT is in [1/4,1], so G(X)>1/216 from G(X)>=Pr(1<=T<=2)*(1/4)*exp(-1) and e<3. Since delta_1<1, integrating gives G_1(1)>1/13824, hence
  J Xi(1)>1/27648.

Second, at p=J, use X in [1/J,2/J]. On T in [1,2], J X T lies in [1,4], so G(JX)>1/1458 by e^(-4)>1/81. The density lower bound divided by delta_J gives rho_J/delta_J>=1/2916 there. Hence
  J G_J(J)>1/(2916*1458)>1/5000000,
  J Xi(J)>1/10000000.

Third, at p=sqrt(J), the global high density and deficit bounds imply
  J G_J(p) <= 9600 int_0^infty (1+z)e^(-z) G(pz/J) dz
             <= 48000 sqrt(p/J).
The last constant uses int_0^infty (1+z)e^(-z)sqrt(z) dz=(5/2)Gamma(3/2)<5/2. For the low mode, rho_1<2 and delta_1>1/10 give G_1(p)<=20/p by the scalar integral of G. The mixture denominator is at least 1, so for J=10^52,
  J Xi(sqrt(J)) <= 48000 J^(-1/4)+20 J^(-1/2)
                 =48000*10^(-13)+20*10^(-26) < 10^(-8).

## Consequence and TP3 obstruction

Both endpoint limits of Xi are zero: G(pX) tends to zero as p tends to either zero or infinity for every X>0, its integrable bound is uniform, and the denominator is bounded below. The positive level q=10^(-8)/J is therefore below the mixture at 1 and J, and above it at sqrt(J) and at both endpoints. By continuity there are at least four distinct level crossings and at least two local maxima. The response is real analytic for p>0 (local Laplace differentiation is dominated, since each factor (pXT)^r exp(-pXT) is bounded in T); thus the maxima can be taken strict, but no ordinary/nondegenerate maximum assertion is needed.

For clarity about the convolution mechanism, in y=-log X the normalized physical responses have H_j=K*(1+F_j/delta_j) and G_j=K*(m_j/delta_j), where m_j(y)=X rho_j(X), F_j its cumulative integral, and K is the actual scalar kernel in log p. By linearity the two mixed numerator/denominator are convolutions of their respective positive sums, with the weights above. If the input level difference at this q had at most the usual negative-positive-negative switch pattern (or were everywhere nonpositive), the established confluent TP3 criterion would forbid the four distinct output crossings. Its two tails are negative because the mixed deficit is positive and each m_j tends to zero. Hence the usual two-switch input property genuinely fails for this freely weighted pair. No assertion follows for a Poisson-linked mixture or for a different physical definition of observable.
