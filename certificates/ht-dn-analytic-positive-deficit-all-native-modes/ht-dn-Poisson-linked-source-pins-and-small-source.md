# Repo-pinned linked shape ratio and its small-positive-parameter peak theorem

The even-Poisson-linked shape response has a single ordinary smoothed elasticity peak for every sufficiently small positive native parameter b. Together with the separate large-b theorem this covers both ends of the positive parameter line, not the intermediate finite interval. Here b is a native shape/radial integration variable, **not** the external signed source a. At each fixed b we vary w, with p=wb. Neither theorem is a statement about the full signed carrier-integrated DN amplitude.

## Immutable original normalization and function pins

The following paths are under the read-only repository lbotao399-stack/holomorphic-topological-feynman-diagrams. Unless otherwise specified the commit pin is 662553f74ffdd35eb470470094e954ed41d1918e. Set prefix
  explore/ht-frontiers/mixed_two_odd_boundary/gaussian_radius_covariance/

- `MIXED_EAR_DN_GAUSSIAN_J_ACTUAL_POSITIVITY_MANIFEST.md`, blob e921b09a76220166038df3294be3297c303d130d, section 2: exact shape/carrier identity at w=1,
  B=sum_n gamma_(2n)[Delta_n+int delta_1(bX)dmu_n],
  C=(1/2)sum_n gamma_(2n)[Delta_n+int delta_3(bX)dmu_n],
  gamma_k=exp(-2b)(2b)^k/k!.
  Delta_n is the actual active-minus-mixed bare deficit and dmu_n=rho_n(X)dX. delta_1 is the physical BetaPrime(3/2,1/2) pin; delta_3 is its distinct BetaPrime(3/2,3/2) companion.
- `MIXED_EAR_DN_GAUSSIAN_J_POSITIVE_COMPACT_LOWER_REPLAY.js`, blob 62304a7c31d039853875d2d03e9f5703c3052965: function `cov(j)` lines 50–54; exact `mass[n]` and deficit `co[n]` lines 85–95; `weight(n,l,h)` lines 96–102 integrates the corresponding Poisson gamma through finite incomplete-Gamma sums and a factor 1/2 (native b measure vs twice-b). Lines 189–195 use that exact `weight(2*n,a,b)` and accumulate the original first and third pin responses with the distinct factor 1/2 for C. The replay is read as provenance, not rerun here.
- `MIXED_EAR_DN_GAUSSIAN_J_SMALL_B_AND_SHAPE_DERIVATIVE.md`, blob 3fe6df1ba5bb36eb0719c36961a2a9f1bd63257f, first section explicitly gives the mixed pin as delta(wbX), with the same positive folded cosh weights and actual BetaPrime(3/2,1/2). Thus the b-linked shape away from equality is B_w(b)=sum_j gamma_(2j)(b) R_j(p), p=wb, R_j(p)=delta_j+int A(pX)rho_j(X)dX. Its fixed-b log derivative w partial_w B_w/B_w is exactly the positive linked response elasticity, with no separate gamma derivative. This is the quantity considered here and in the large-b note.
- `MIXED_EAR_DN_GAUSSIAN_BOUNDED_OBSERVATION_DERIVATIVE_REDUCTION.md`, blob 28ec185e3093b22fce22f6af9cff5bd5dff1b613, lines 5–13 defines the full normalized physical response and its derivative. It is the scope distinction described below.

Removing the common exp(-2b) multiplies both numerator and denominator by the same positive factor. Put lambda=2b and u_j=lambda^(2j)/(2j)!; the resulting numerator/denominator are integrals over the actual scalar pin A and G=pA', with the positive density rho_lambda=sum u_j rho_j and deficit Delta_lambda=sum u_j delta_j. No individual-mode normalization is inserted into the Poisson weights. Including j=0 is essential: delta_0=0, rho_0 is nonzero, and at lambda=0 all higher weights vanish, so Delta_0=0. For every lambda>0, delta_1>0 and u_1>0 make Delta_lambda strictly positive (the other terms are nonnegative). Hence the small-positive theorem is not a theorem about the zero-parameter response at p=0.

## Small positive lambda: full native log-curvature survives analytic perturbation

For the zero mode the exact native moment/rational residue gives
  rho_0(X)=(1-X)^2 (12/5)(1+X).
One can also recover this directly from N_0(n)=n+5/2 in the exact Catalan numerator. Factor the linked density as
  rho_lambda(X)=(1-X)^2 h_lambda(X),   
  h_lambda(X)=g_0(X)+sum_(j>=1) u_j (1-X)^j g_j(X),
  g_0(X)=(12/5)(1+X).
The exact native Laplace envelope gives sup_[0,1] g_j<=C uniformly in j: for j>=64 it follows directly from g_j<=160 j^(-3/2)(1+jX), and the finitely many remaining polynomials have finite supremum. Every degree-(j+1) Bernstein coefficient of g_j is strictly positive by the native Catalan proof. For complex X put tau=|X|+|1-X|. Taking absolute values in its positive Bernstein representation gives
  |g_j(X)| <= tau^(j+1) g_j(|X|/tau) <= C tau^(j+1).
On the fixed disk |X-1/2|<=1 we have tau<=3 and |1-X|<=3/2. Consequently the native perturbation is bounded there by
  3 C sum_(j>=1) ((9/2)lambda^2)^j/(2j)! = O(lambda^2).
The factorial majorant also justifies termwise analyticity. Cauchy on a smaller fixed neighborhood of the entire segment [0,1] shows h_lambda=g_0+O(lambda^2) uniformly with its first two ordinary X derivatives. Since g_0 has no zero in the larger disk (its only zero is at X=-1), h_lambda stays zero-free on the smaller neighborhood for sufficiently small lambda, and both derivatives of its logarithm converge uniformly to those of log g_0. The positive real branch on the segment is the native one.

For u=log X the exact curvature of m(X)=X rho_lambda(X) is
  d_u^2 log m(X) = X[-2/(1-X)^2 + (log h_lambda)'(X)
                                   + X (log h_lambda)''(X)].
At lambda=0 the bracket is -2/(1-X)^2+1/(1+X)^2 <= -1 everywhere 0<X<1. The uniform C² control just established makes its perturbation O(lambda^2) uniformly in X, including near both endpoints. Thus the full bracket remains strictly negative on the entire interval for every sufficiently small positive lambda. This is exact analytic stability, not a finite sample test.

Write y=-log X, m(y)=X rho_lambda(X), and F(y)=int_0^y m(s)ds. For y>0, m>0, m behaves as a positive constant times y² near zero (the j=0 term dominates the right edge) and as a positive constant times e^-y near infinity. With Delta_lambda>0, the ratio Q=m/(Delta_lambda+F) has log-slope test Q'=Q(h-Q), h=(log m)'. The integrating-factor derivative of h-Q is strictly negative everywhere, starts positive near y=0, and ends negative since h tends to -1. Thus Q has one peak and every positive submaximal level has the two-switch property. By the established actual Gaussian confluent TP3 kernel, the full mixed shape elasticity then has one ordinary maximum and strictly signed slopes. Here lambda>0 is needed for the small-p endpoint condition, while rho_0 alone is not a positive-deficit mode.

## What the theorem does not extend to, and the all-parameter gap

The original physical DN amplitude at fixed signed a is not B_w(b). Its exact normalized form in the pinned derivative reduction is
  Acal(w)=int_0^infty w^(-1) exp[-(w-1)^2 b/w] B_w(b) U_w(b/w) db,
  U_w(v)=int_0^infty exp[-(w-1)^2 L](K_D D_s-K_P P_s) dL,
  K_D=v^4/(v+L)^5, K_P=v^4/(v+L)^4.
Thus there is an independently varying signed internal Gaussian/primitive expression U, additional w,b,L damping and prefactors, and the moving v=b/w. Fixed-b shape elasticity multiplies a potentially signed U, and differentiating the full integral also contributes the exact separate derivative of U and damping. It is not the ratio of two translates convolved against one fixed nonnegative native input profile. At equality, the pinned full-radius covariance note (blob 999bb4f37cb2b0be2ce39f8a05cd1ab453265e8d) further has an independent C response and a signed residual R=B[(S_--G_+)-(D/2-dot D)]+C(P-D). Its C companion is not controlled by a theorem about the B elasticity. An actual obstruction to exporting global positive-response log elasticity to the signed full observable is the independently certified downward crossing at fixed signed external a=-1, with Acal(.94)>0 and Acal(.988)<0. For that result see `certificates/ht-dn-minus-one-unique-root/README.md` at immutable commit f1a3ca804cde86d77552247529ce8108953d56d3, blob b4890e6fe445b8bbe96f83b88344eb26ec78bb17. This does not disprove a different meaningful carrier-root statement; it specifically prevents treating the full signed amplitude as the same positive pin-response ratio.

At intermediate lambda the positive Poisson weights and all individual-mode results do not settle the needed linked two-switch property. Precisely, if pi_j(y)=u_j m_j(y)/sum_i u_i m_i(y) at y>0, then the log curvature of the mixed input equals the pi-weighted individual curvatures PLUS the variance of the individual log slopes. The latter is nonnegative and is not bounded by individual peak topology. The small-lambda perturbation controls it through the globally strict zero-mode curvature; the large-lambda theorem controls the **physical ratio derivative** by its limiting linked profile and endpoint estimates instead. Global native log concavity cannot be the universal interpolation criterion: the large-lambda scaled native profile is proportional to exp(-z)(1+2z), whose log-coordinate radial curvature is positive for 0<z<(sqrt(2)-1)/2. A proof for intermediate lambda would therefore need a genuine common regional cutoff with a controlled slope-variance term, or an alternate exact two-switch argument that preserves the Poisson linkage. No such all-parameter bound is asserted here, and no freely weighted mixture counterexample is applied to this subfamily.
