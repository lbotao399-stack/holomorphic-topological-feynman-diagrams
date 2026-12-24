# Uniform left moving transition for the positive Poisson-linked native density

**Result.** There exist constants c,C>0 such that for all sufficiently
large λ and 0<X≤1/2,
 (1−X)^2 D_X² log(Xρ)
   ≤ −c λ X + C[1+λ X²+X√λ]
where D_X=X∂_X. In particular, as X→0 and λX→∞, the linked native
logarithmic curvature is strictly negative, uniformly in the
moving transition. This does not assign a numerical threshold.

## Uniform positive per-mode comparison

Use the exact native Laplace formula
  g_j=C_j(1+κ)^2 Σ_(r=0)^2 a_r L_(4−r,j)(κ),
  κ=X/(2−X), N_j=2j+3,
  L_m,j=∫_0^∞ s^(m−1)e^(−κs) K_j(s)ds / Γ(m),
with a_r as in the right-overlap proof. In this region 0<κ≤1/3.
The normalized Gaussian mixture kernel is
 K_j(s)/K_j(0)=E exp(−s²/(4A)), A~Gamma(j+1/2,1).
For j≥1, 1−K_j(s)/K_j(0)≤s²/[4(j−1/2)], hence K_j(s)/K_j(0)
is at least 3/4 on 0≤s≤sqrt(j+1)/2. For j=0, the same uniform
lower bound can be replaced by a common smaller positive constant:
the exact Fourier inverse of 1/(1+t²) gives K_0(s)/K_0(0)=e^-s.

Put R_j=min(sqrt(j+1),1/κ). Integrating only to R_j/2 bounds L_m,j
below by c_m K_j(0) R_j^m. For the upper bound cap K_j at K_j(0),
yielding K_j(0)κ^-m, or discard e^(−κs) and integrate the
Gaussian mixture exactly, yielding constant times E[A^(m/2)]
≤C_m(j+1)^(m/2), for m=2,3,4. Therefore
  L_m,j/K_j(0) ≍ R_j^m
uniformly for all j and κ in this region. The same formula at
κ=1, or the earlier explicit ratio bound, shows g_j(1) ≍ C_j N_j K_j(0).
Thus, writing A_j(X)=g_j(X)/g_j(1),
  A_j(X) ≍ Σ_(r=0)^2 (a_r/N_j) R_j^(4−r).
All inequalities use positive weights and fixed constants, independent
of the moving κ or of j.

Each a_r/N_j is of form α(κ)+β(κ)/N_j with α,β≥0 (κ>0 and κ≤1/3).
So changing j to k introduces a ratio bounded by max(1,N_k/N_j)
in this part. Also R_j/R_k≤max(1,sqrt((j+1)/(k+1))).
Consequently, for all j,k and 0<X≤1/2,
  A_j(X)/A_k(X)
  ≤ C max(1,(k+1)/(j+1)) max(1,((j+1)/(k+1))²).
The reciprocal estimate follows by swapping j,k. In particular the
tilt is bounded both ways by absolute constants on any fixed interval
of j/k bounded away from zero and infinity. This uniform comparison,
not convergence of A_j(X) itself, suffices below.

## Bessel posterior concentration with the moving tilt

Set t=λ√(1-X), comparable to λ for X≤1/2. The exact native posterior
weights of j are the Bessel law proportional to
 w_j(t)=(t²/4)^j/[j!(j+2)!]
tilted by A_j(X). The right overlap proof obtains the Bessel
mean t/2+O(1), variance t/4+O(1), and partition function
Z(t) ≍ e^t t^-5/2. The same partition formula yields both tails
j≤t/4 and j≥t exponentially small by fixed negative/positive
mgf tilts; multiplication by fixed polynomials in t and j is
absorbed by slightly retuning the tilt. In particular
E_w[(j−t/2)^2]=O(t).

Fix k=floor(t/2). On t/4≤j≤t the ratio A_j/A_k is bounded above
and below by absolute constants, and this event has probability
approaching 1. Its expectation gives a uniform strictly positive
lower bound for the tilted normalization. Off that event, the
displayed polynomial ratio bound and exponential tails control
the tilted probability and its first two centered moments.
Therefore, in the actual posterior,
 E[j]≥c0 t and Var(j)≤E[(j−t/2)^2]≤C0 t,
uniformly in 0<X≤1/2 for large enough t. We need no sharper
asymptotic for either cumulant in the moving left window.

## Curvature and slope error are uniform through κ→0

In v=log κ, D_v log L_m=−κE_m[s], and
 D_v² log L_m=−κE_m[s]+κ²Var_m(s).
The density for this expectation is the Gamma(m,κ) density
tilted by the positive decreasing K_j(s). Monotone likelihood
comparison (or covariance with an increasing test) bounds its
first and second s moments by m/κ and m(m+1)/κ² respectively.
Thus the displayed slope and curvature are uniformly bounded
in absolute value. Each a_r has the factors (1−κ) and/or
(1−κ²) when present, with bounded logarithmic derivatives through
order two for κ≤1/3, and a positive-coefficient polynomial of
degree ≤2 (whose v-slope and v-curvature are its bounded degree
mean and variance). The outside factor (1+κ)^2 is similarly
bounded. For their positive sum the log-curvature is component
mean plus slope variance, uniformly bounded since the slopes
are uniformly bounded. The coordinate change D_X log κ=1+κ
has two bounded derivatives on X≤1/2. Consequently
 |D_X log g_j| + |D_X² log g_j| ≤ C_1
uniformly in j and this entire moving interval.

For m_j=X(1−X)^(j+2)g_j put u=1−X. Its weighted slope is
 u D_X log m_j = −jX+ε_j, |ε_j|≤C_2,
and weighted curvature is ≤−jX+C_3. Mixture curvature is
posterior mean of the latter plus variance of the former. Hence
 u² D_X² log m ≤ −X E[j]+C_3
      + X² Var(j)+2X sqrt(Var(j)Var(ε_j))+Var(ε_j)
   ≤ −c λX + C[1+λX²+X√λ].
As X→0 and λX→∞, the three error ratios to λX tend to zero.
Equivalently choose a sufficiently small fixed δ>0 so Cδ<c/4,
then λ large so C/√λ<c/4, and λX≥M sufficiently large so C/M<c/4.
This explicitly overlaps the compact interior on δ≤X≤1/2 and
the bounded left scaling z=λX/2 for λX≤M.

## Consequence and limitations

Combine this moving left estimate with (i) bounded left z
derivative convergence, which gives negative curvature wherever
the native slope can increase, (ii) fixed compact interior
eventual negative curvature, and (iii) the uniform right-half
overlap with its compact Bessel edge. The same arguments give V>0
near X=0 and V(1)<0 exactly by the j0 endpoint contribution.
Therefore the native activating-branch condition itself holds
for all sufficiently large λ (non-effective). The separate
confluent TP3 proof then yields a physical single maximum there,
without using a physical p sweep. This overlaps the already known
non-effective eventual physical theorem, but now via an all-X
native condition. Unknown numerical constants in the asymptotic
transfer still leave a finite unquantified source corridor above
the verified compact range; no numerical λ threshold or all-source
theorem and no result about the full signed carrier follows.
No finite run or publication.
