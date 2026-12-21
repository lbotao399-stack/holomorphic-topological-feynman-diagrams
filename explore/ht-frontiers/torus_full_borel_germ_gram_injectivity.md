# Complete ordinary Borel-germ injectivity in the fixed-source SPD family

Fix the source labels a=(1,1), b_source=(0,1), d=(1,−1), the exact graph normalization and the short variable u=ρ². Let B_Q denote the complete ordinary Borel germ of the formal expansion of D_Q/u at u=0. Then **Q ↦ B_Q is injective on SPD Grams**. No two distinct shapes, including the special convergent rays after any positive rescaling, have the same complete germ. This does not contradict actual and specified median within a single shape having identical formal coefficients but different physical flat corrections; nor does it imply general reconstruction, arbitrary directional summability, or uniqueness of a nonperturbative completion. No claim about finitely many perturbative coefficients in the generic family is made.

Write Q=[[A,C],[C,B]], Δ=sqrt(det Q), M_a=q(a), and M_b=B.

## Unequal source norms: three positive threshold weights recover Q directly

Here the first positive Borel obstruction T=π/Δ and all T_n=nT are genuine. Let P_n be the coefficient multiplying (1−v/T_n)^−1 in their local germs on either lateral sheet. Their intrinsic signed weights are
`
R_n=T_n P_n = 2π Re U (r^n−s^n),   r=e^(−M_b T),  s=e^(−M_a T),
Re U=1/(8A)>0.
`
The logarithm terms, including changes of previous continuation sheets, cannot modify these simple pole weights. They are determined by the complete germ, through unique continuation from zero above the real axis. Then
`r+s=R_2/R_1,quad rs=(r+s)^2−R_3/R_1.`
The ordered r,s are recovered as the two distinct roots in (0,1), assigned by the sign of R_1. Thus B=−log(r)/T and M_a=−log(s)/T; A=π(r−s)/(4R_1); C=(M_a−A−B)/2. This covers every unequal-norm shape independently of potential off-axis geometric ties.

## Equal norms and at least one singularity

Here C=−A/2 and M_a=M_b=B. In an oriented orthonormal frame choose L(a−b_source)=(sqrt A,0) and Lb_source=(−sqrt A/2,y), y=sqrt(B−A/4)>0. Then α=(sqrt A/2)+iy, β=−sqrt A/2+iy. The exact geometry constants simplify to
`W=αβ conj(α−β)/(α−β)=−B,quad U=1/(8A)−i/(16Δ).`
Indeed d'_x=1/sqrt A, d'_y=−1/(2y) follows from d'·La=0 and d'·Lb_source=−1. The reciprocal complex coordinates are k_1/sqrt A+i(k_2+k_1/2)/y. Consequently the two source lattice images in the Borel variable are conjugate:
`
Λ_a={(π/Δ)(r_0 n−m)−iπ n/B : m,n∈Z}, r_0=A/(2B),
Λ_b=conj Λ_a.
`
They are identical iff 2r_0∈Z, by comparing n=1 rows; these are exactly the three exceptional values A/B∈{1,2,3}. Otherwise there are uncanceled singularities. At any genuine point V the nonzero simple-pole coefficient P_V and logarithmic coefficient function L_V satisfy
`
L'_V/L_V=−B,quad
e^(BV) V P_V/π = [I_b(V)−I_a(V)](U−conj U) = ±i/(8Δ).
`
These follow by specialization of the exact complex collision rule: conjugate memberships have the opposite difference, so the log and pole are both genuine when either difference is nonzero. It follows that B and Δ are determined by the germ. Now Δ²=A(B−A/4), leaving only the potential ambiguity A↔4B−A. This replaces r_0 by 2−r_0 and swaps Λ_a,Λ_b. The imaginary part of U is unchanged. Thus any surviving nonzero signed pole weight is reversed, not preserved, ruling out the alternative Gram. When A=2B there is no surviving singularity and the separate entire case below applies. In particular the equal-norm nonentire case cannot imitate any unequal-norm germ, which always has a positive threshold ladder (their equal-norm positive-axis poles cancel).

## Entire exceptional cases: an explicit two-coefficient interpolation invariant

Normalize B=1. The three cases A/B=1,2,3 are respectively 60° hexagonal, square and 120° hexagonal. Write the exact convergent model of D/u as C_0+C_1 u+C_2 u²+… . The angularly averaged kernels already proved for these shapes have common u=0 integrand
`g_0=m² s/(J³ J_- J_+),quad s=|w|², J=s+m², J_±=s+(m±1)².`
For N unit axes evenly spaced up to sign (N=2 square, N=3 hexagonal), divide their shifted products by J². The coefficient of u in their inverse product is −2N/J+2N s/J². The angularly averaged u² coefficient is
`
(2N²+N)/J²−4N(N+1)s/J³+(2N²+3N)s²/J⁴.
`
This follows from sums of squared projections N s/2, fourth-power angular means 3N s²/8 and the squared total. The square numerator normalized by its u=0 value is 1+u/J, whereas a hexagonal numerator with ν=1,3 is (1+u/J)³−ν u s(1+u/J)/J². Multiplying gives the coefficients of g_0 in u and u²:
`
u: −3/J+(6−A)s/J²;
u²: 6/J²+γ s/J³+η s²/J⁴, 
(γ,η)=(-25,21),(-20,14),(-15,9) for A=1,2,3.
`
The omitted-origin term in D/u is −Δu/[4(1+u)^3], so it contributes −Δ/4 and +3Δ/4 to C_1 and C_2. Integrate the radial formulas with angular measure π ds. Each circle-link radial integral is a positive-mass rational partial fraction after canceling s at m=1. The replay below uses only rational arithmetic, log interval evaluation by the atanh series at |z|≤1/3, and a Machin π interval. It yields
`
C_1<0,quad
C_2/C_1² ∈ (2.55851,2.55852), (2.33839,2.33840), (2.23716,2.23717)
`
for A/B=1,2,3 respectively. These are strict disjoint rational enclosures, not numerical fits. The finite circle cutoff is m≤20; for m≥2, J_-≥J/4 and J_+≥J, so g_0≤4m²s/J^5. The two angular multipliers in absolute value are at most 8/J and 52/J². Radial integration thus bounds omitted sums before π by 8/(25·20^5) and 1/20^7 respectively (using m^-6 and m^-8 tails). The sqrt(3)/2 center is enclosed in a rational square-root bracket.

For a general scale Q↦κQ the original dimensionless lattice formula gives D_{κQ}(ρ)=κ^−1 D_Q(sqrtκ ρ); hence the C_j of D/u scale as κ^j. So the disjoint ratio identifies which normalized ray it is, and then nonzero C_1 fixes its scale. Entire and nonentire Borel germs cannot coincide by unique analytic continuation. This completes injectivity, without positing any actual equality to the reconstructed sums.


## Exact bounded replay

Run [`torus_borel_germ_exceptional_ray_replay.py`](torus_borel_germ_exceptional_ray_replay.py) with Python. A cold replay recovered all three strict rational intervals. Injectivity for this parametrized family is not equality to a prescribed Borel sum, and does not identify a nonperturbative completion without the fixed physical model.
