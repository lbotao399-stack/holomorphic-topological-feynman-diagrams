# Eventual native activating-branch curvature for linked DN sources

**Theorem (qualitative threshold).** For every sufficiently large
fixed λ>0, the positive even-Poisson linked native density satisfies
the strict activating-branch condition across the entire support.
By the actual confluent TP3 transfer, its physical fixed-source
logarithmic elasticity has exactly one nondegenerate global maximum
over p>0. This is not an effective numerical threshold, an all-λ
theorem, or a claim about the complete signed DN Gaussian carrier.

Write
  ρλ(X)=Σ_(j≥0) λ^(2j)/(2j)! (1−X)^(j+2) g_j(X), 0≤X≤1,
  m=X ρλ, q=ρλ/(1−X)^2, B=(1−X)q,
  V=(1−3X)q+X(1−X)q', C=V'B−VB', and D_X=X∂_X.
Every q is positive on [0,1]; the positive j=0 contribution
ensures both strict endpoints. Native positive Bernstein derivative
envelopes and the factorial coefficients justify these definitions
and differentiations on the closed interval. In y=−log X,
  (d/dy)log m=−V/B,  (d²/dy²)log m=X C/B² .
Thus it suffices to show D_X²log m<0 wherever V≤0, rather than
global log-concavity. The exact V endpoints are q(0)>0 and −2q(1)<0.
Δλ≥13λ²/200>0 from mode 1. Overall positive source normalizations
neither enter these logarithmic derivatives nor change signs.

## I. Bounded left variable: sign-conditioned compact convergence

Set L=λ/2 and z=LX. Normalize the linked density by the total
active weight as in LINKED-LEFT-SCALING.md, obtaining rλ(z).
For each fixed complex z disk the proof there gives
 rλ(z) → r(z)=(1/2)e^(−z)(1+2z).
The normalization is independent of z; m differs from z rλ(z)
by a positive λ-dependent constant. For precision about derivatives:
prove normal convergence on a larger disk, then use Cauchy on
smaller disks for uniform convergence of the first and second
ordinary z derivatives. The limiting r is positive on each fixed
real compact [0,R]; hence the ratios rλ'/rλ and rλ''/rλ converge
uniformly on that compact. For z>0, D_X=D_z=z∂_z and
 Sλ:=D_X log m =1+z rλ'/rλ,
 Tλ:=D_X² log m = z rλ'/rλ+
                 z²[rλ''/rλ−(rλ'/rλ)^2].
Both formulas extend continuously to z=0, where their respective
values are 1,0. The limits are
 S(z)=1+z(1−2z)/(1+2z),
 T(z)=z(1−4z−4z²)/(1+2z)^2.
On 0≤z≤1, S(z)≥2/3 (use (1−2z)/(1+2z)≥−1/3 and z≤1).
Thus for λ large Sλ>0 there; this is V>0, so the curvature
condition is not needed there. For 1≤z≤R with fixed R≥1,
T(z)≤−7/9: write T=−z+2z/(1+2z)^2 and use z≥1,
since z/(1+2z)^2 is decreasing for z≥1. Uniform convergence
makes Tλ strictly negative on this overlap. This is a
sign-conditioned proof covering all bounded z, including z=0
by the extended slope, without inferring a spurious strict
negative curvature at X=0 itself.

## II. Moving left into the interior: explicit overlap scales

From the uniform positive Laplace representation and Bessel
posterior comparison in LEFT-MOVING.md, there are constants
c,C>0 and a finite λ base threshold such that for 0<X≤1/2,
 (1−X)^2 D_X² log m ≤ −cλX + C[1+λX²+X√λ].
That proof uses the comparison
 L_m,j/K_j(0) ≍ min(√(j+1),κ^-1)^m, κ=X/(2−X)≤1/3,
then a polynomial comparability bound on g_j(X)/g_j(1) between
different modal j. On typical j windows the linked tilt is
bounded both ways; Bessel exponential tails absorb the
polynomial ratios. Consequently E[j]≥c₀λ and Var(j)≤C₀λ.
The uniform mode log-derivative bounds come from the decreasing
positive K_j tilt of a Gamma(m,κ) law, with κ E[s]≤m and
κ² E[s²]≤m(m+1). Adding the slope variance, rather than
discarding it, gives the displayed inequality.

For a precise overlap choose
 δ=min(1/4,c/(8C)), M=max(2,8C/c).
If λ≥(8C/c)² and X≤δ and λX≥M, the three error terms divided
by λX are respectively ≤c/8,c/8,c/8. Thus the inequality is
strictly negative with margin at least 5cλX/8 in weighted
curvature. Cover its small-λX side by Section I with R=M/2,
a fixed compact z disk chosen only after choosing M.
On δ≤X≤1/2 use the compact interior theorem in
REGIONAL-BRIDGES.md: the mode ratio g_j(X)/g_j(1)
converges in C² to (2-X)/X³, the even Poisson tilt with
t=λ√(1-X) has E[j]∼t/2 and Var(j)∼t/4, and hence
 (1−X)^2 D_X² log m =−t X(2−X)/4+o(t)
uniformly on this fixed compact. It is strictly negative
there for sufficiently large λ. The left and right proofs now
have common closed boundary X=1/2.

## III. Right half: uniform moving estimate and bounded right variable

For 1/2≤X<1 put u=1−X, t=λ√u. RIGHT-MOVING.md proves
 g_j(X)/g_j(1)=(2−X)/X³+O_C²(1/(j+1))
uniformly *through the endpoint* X=1. The explicit kernel
estimate used there is
 |∂_κ^ℓ[L_m/K_j(0)−κ^-m]|
 ≤ Γ(m+ℓ+2) κ^(−m−ℓ−2)/(4(j−1/2)Γ(m)),
for j≥1, ℓ≤2, κ∈[1/3,1]. It follows from the positive
Gamma mixture bound 0≤1−K_j(s)/K_j(0)≤s²/[4(j−1/2)].
The Bessel posterior, now tilted by 1+O(1/j), gives
E[j]=t/2+O(1), Var(j)=t/4+O(1), uniformly, using the
positive integral for Z(t) and bounded moments of r=t(1−s).
Keeping the covariance error yields a universal C_R and
base t_R with
 u² D_X² log m ≤ −t X(2−X)/4 + C_R(1+u√t), t≥t_R.
Since X(2−X)≥3/4 and u≤1/2, choose
 T≥max(t_R,1,(16 C_R)^2,32 C_R).
For t≥T each error is ≤t/32, while the leading negative
magnitude is ≥3t/16; thus strict negative margin is at least t/8.

For t≤T put w=t²=λ²(1-X)≤T² and write
 ρ=(1-X)^2 Fλ(w),  Fλ(w)=Σ w^j g_j(1−w/λ²)/(2j)! .
The normally convergent series in REGIONAL-BRIDGES.md yields
Fλ→F∞=(48/5)Σ w^j/[4^j j!(j+2)!] uniformly on every fixed
complex w disk; by a larger disk and Cauchy this includes
uniform C² convergence on [0,T²]. The positive F∞ limit
bounds all logarithmic derivatives uniformly. Its logarithmic
curvature in ordinary w is nonpositive: with normalized weights
W_j, the decreasing ratio R_j=(j+1)W_(j+1)/W_j=w/[4(j+3)]
implies Var(j)−E[j]=Cov(j,R_j)≤0 and
w²∂_w²log F∞=Var(j)−E[j]. This extends through w=0 by continuity.
Exactly
 u² D_X² log m
  =−2X+w²[X²∂_w²log Fλ−X λ^-2∂_w log Fλ].
Uniform convergence on [0,T²] and X→1 uniformly there give
strict negative curvature for all sufficiently large λ, with
margin at least one after increasing the threshold. This
overlaps the moving region at t=T, without any implicit
limit interchange through diverging w.

## Proof hierarchy and what makes the threshold non-effective

1. Exact positive native Catalan/Laplace formulas and their
   closed endpoint expansions provide the common exact density.
2. Complex compact limits, then Cauchy differentiation, handle
   bounded left z and bounded right w; real weighted posterior
   moment bounds handle their two moving transitions. Compact
   interior asymptotics fill the remaining interval.
3. The proved sign gate C<0 wherever V≤0 gives one activating
   branch and a two-switch native ratio via the integrating
   factor (NATIVE-CRITERION.md). The actual fixed-source pin
   convolution and strict confluent TP3 then transfer those level
   conditions to exactly one simple maximum (TP3-TRANSFER.md).
4. Each overlap inequality above is explicit *in its proof
   constants*, but those constants have not been quantified
   end to end. In particular one needs a certified numerical
   c,C and λ base threshold from the tilted Bessel comparison,
   a quantitative finite-j saddle/Cauchy error on the resulting
   fixed [δ,1/2], and quantitative C² convergence on the chosen
   compact z≤M/2 (with larger complex disk) and w≤T². The right
   moving C_R can in principle be bounded by the displayed
   Gamma integrals and elementary Bessel moments; without fixed
   numerical values no finite λ threshold or overlap with λ=14
   has been shown. The checked compact part and the qualitative
   eventual part may leave a finite source gap.
No finite execution or public write was used in this synthesis.
