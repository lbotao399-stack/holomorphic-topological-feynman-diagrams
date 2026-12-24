# A positive full-partner ideal escape asymptotic in the actual E−A comparison

Use actual physical normalized E=1344344331 minus A=2244343341,
with no analytic base. Fix any finite nonnegative mode weighting
with coefficient one at mode zero (in particular the N=32 weighted
prefix). Let y escape radially at distance r from the hyperbolic
origin, in a fixed cap of half-width at most π/8 about A0. Integrate
the entire y cap angle and ALL physical x,u points in H², with no
companion compact cutoff. Let D_E(r),D_A(r) be these contributions
per dr in J/4 units. Then as λ=e^(-r)→0,

 D_E(r)−D_A(r) = C λ + o(λ),
 C = 16π^(3/2) ∫ W_x^E(x)W_u^E(u) P0(x) sqrt(P0(u))
                           z_xu dA_x dA_u  >0,

where W is the actual site weight, including 2/π.
The integral defining C is finite. This determines the sign
of the sufficiently far radial escape for this sector with
both other sites fully integrated. It does not locate a
numerical onset radius or imply a sign after adding other
ideal escapes or the compact region. The Abel regular
convention reverses its sign and divides by 120.

## Global partner domination, including moving ideal positions

For actual y direction θ in the cap let a_θ denote its own
radial endpoint on the ideal circle, and P_a its Poisson
factor. The Busemann Lipschitz identity gives
 z_iy≤P_a(i)/P_a(y)=2λP_a(i).
It also gives for each pair z_xu≤P_a(u)/P_a(x) and
z_xu≤P3(x)/P3(u). Any product of positive powers of these
last bounds with exponent sum at most one bounds z_xu,
since z_xu≤1. Using this radial endpoint, rather than
attempting a uniform comparison of P_a and P0 globally,
is essential.

For E, use the full xy ordinary damping and the yu half
damping, and bound z_xu by the product of the two displayed
Poisson ratios with exponents 1/4 and 1/4. The partner
factor after extracting λ^(3/2) is then bounded by a
constant times the product of the two site weights
 P0(x) P3(x)^(5/4) P5(x) P_a(x)^(3/4),
 P0(u)^(1/2) P3(u)^(7/4) P5(u) P_a(u)^(3/4).
These bounds have an integrable MAJORANT independent of
a_θ in the fixed cap. Indeed for points with polar angle
within π/4 of A0 take P_a≤1/R, R=sech r_i. The other
nonlocal fixed Poisson factors are O(R) on that sector.
The same local-cap estimate as earlier gives angular
mass O(R^{S−2p0}) after the radial factor dR/R² is included
as O(R^{S−2p0−1})dR, where S includes the exponent of
P_a and p0 includes it in the worst local peak. In these
two rows the margins S−2p0 are 1/2 and 3/2. Away from
that A0 sector, a_θ is separated from the observation
direction by ≥π/8, so P_a≤C R. The analogous worst
A3 margins in the x,u rows are 3/2 and 1/2, and the A5
and exterior sectors are integrable as well. On bounded
radii there is no singularity. This supplies actual
pointwise majorants independent of θ, not only uniform
integral estimates.

For A one cannot use exactly the same full exponents (a
borderline partner could result). Instead drop one quarter
of xy attenuation, keeping z_xy^(3/4), and keep the yu
half. Use the FULL z_xu transfer with exponents 1/2 and
1/2 on the two Poisson ratios. The partner rows become
 P0(x)^(3/2) P3(x) P5(x) P_a(x)^(1/4),
 P0(u)^(1/2) P3(u)^(3/2) P5(u) P_a(u).
Their worst A0 margins are now 1/4 and 1, and away from
A0 the A3 margins are 7/4 and 1. Thus the same explicit
majorant argument works; the extracted exterior λ
power is now 5/4. The fixed finite angular prefix kernel
is bounded by Σ b_k/(2k+1); this does not affect either
domination. In particular these estimates allow x or u
to escape with y, including their actual near-coincidences.

## Compute the strict E coefficient and bound A below its order

Use θ=λ ξ for the whole expanding cap and y area
sinh(r) dθ dr. The bound for the local y anchor denominator
is comparable to λ²(1+ξ²) on the entire cap, while the
nonlocal anchors remain separated. Since the E y row is
(2,1/2,1) in (A0,A3,A5), its exact y weight satisfies
 λ^(1/2) W_y^E → (4√2/π)(4+ξ²)^(-2),
and λ sinh r→1/2. The scaled factor is dominated by a
constant times (1+ξ²)^(-2), even on the full scaled cap.
For fixed x,u and ξ, z_xy/λ→2P0(x), z_yu/λ→2P0(u),
n→0, m=z_yu²→0. Thus only mode zero contributes to the
leading angular factor, J_0(0)=π/4. All these limits can
be integrated over x,u,ξ by the preceding product
majorants. Since ∫_R(4+ξ²)^(-2)dξ=π/16, combining y
measure, the xy/yu factors and external 128√π gives
exactly the displayed 16π^(3/2). The remaining
partner integral is absolutely convergent by the E
majorant at a=A0 and strictly positive on nonempty
compact open sets.

For A the actual y row at A0 is (3/2,1,1), so its
angle-integrated weight in this cap is O(λ^(1/2)):
after θ=λξ the angular majorant is (1+ξ²)^(-3/2).
Combined with the weakened but integrable partner
estimate λ^(5/4), this gives D_A=O(λ^(7/4)).
The positive E coefficient hence cannot be canceled
inside this full-partner radial escape. Integrating
r from H to infinity also gives C exp(−H)+o(exp(−H))
for this one signed physical sector, if desired.
