# Fixed real 3243333342: exact leading all-ordinary positive spectral tail

Let R_K denote modes k≥K of the physical J/4 for this actual q=5/2
neighbor, using normalized transverse S³ measure. Its limit is

    lim K^4 R_K = 3 π^(5/2)/224.

For the original Schwinger scalar I=(π^(3/2)/3)J the analogous limit
is π^4/56. This is an asymptotic, not a finite cutoff error constant.

## Actual shape normalization

Use Euclidean anchors ∞,0,e and the unit S⁵ stereographic map of
conformal factor λ(X)=2/(1+|X|²). The position powers of all completed
vertices sum to 10 in doubled notation. Replacing the Euclidean
chord factors by sphere chords gives λ^5 at each vertex, canceled by
the Jacobian at all moving sites. The anchored factors are λ(0)^5=2^5,
λ(e)^5=1 and lim |T|^10 λ(T)^5=2^5 at infinity. The two √2 fixed
chords and the fixed length-2 chord each have doubled power 2;
their product contributes 2^(-4). This gives net factor 2^6.

For a moving site planar projection p put R=sqrt(1-|p|²),
P_a=R/[2(1-e_a·p)] for each ideal point. S⁵ measure splits as
R² dp dΩ₃=R⁵ dA_H² dΩ₃. Each moving-to-anchor squared chord is R/P_a.
Each moving pair squared chord is 2R_i R_j(cosh h_ij−ω_i·ω_j).
For the three ordinary edges the reciprocal moving factors are thus
z_ij K_zij/(R_i R_j), where z_ij=e^(-h_ij). The site rows, in anchor
order (A0,A3,A5), are
  x=(3/2,1/2,1), y=(1,1,1), u=(1/2,3/2,1).
Let w_i denote the product of the three Poisson factors at these
powers, with no extra site constants. Each row sums to 3; its
R^(-3) together with R^(-2) from pair incidences precisely cancels R⁵.
The S³ volumes contribute (2π²)^3, and the definition of J divides
by π^(15/2). Thus the physical J/4 shape prefactor is 128/π^(3/2).
By the already verified angular elimination, its mode k integrand
is exactly w_x w_y w_u exp[-(k+1)(h_xy+h_xu+h_yu)]/(k+1).

## Positive collision limit

For j=k+1, denote the shape integral without 1/j or external
prefactor by H_j. Fix the root x at p and put
y=Exp_p(Y/j), u=Exp_p(U/j) for tangent vectors in R². Then
j h_xy=|Y|, j h_xu=|U| and j h_yu→|Y−U|.
The two Jacobians are j^-4 sinhc(|Y|/j)sinhc(|U|/j).
Each ideal log-Poisson factor is 1-Lipschitz, so the quotient of w_y
or w_u between two points at distance h is ≤exp(3h). Relative to the
root product the combined weight and Jacobian are therefore bounded
by exp(4(|Y|+|U|)/j). With the two root edges this gives the integrable
majorant exp[-(|Y|+|U|)/2] times the root product for all j≥8.
Dominated convergence applies on the full root and both tangent
coordinates, without an ideal boundary truncation. Thus
 j^4 H_j → [∫ w_x(p)w_y(p)w_u(p)dA(p)] · L,
 L=∫ exp[-(|Y|+|U|+|Y-U|)]dY dU.

The root product is P0³P3³P5³. The same ideal-star identity already
used for the physical star gives the root integral
  sqrt(π) 2^-7 Γ(4) Γ(3/2)^3 / Γ(3)^3 = 3π²/4096.
It is finite and strictly positive. For L, let f(Y)=exp(-|Y|).
Then L=(f*f*f)(0), with Fourier convention
hat f(k)=∫e^(-ik·Y)f(Y)dY=2π(1+|k|²)^(-3/2).
The transform follows by differentiating the J0 Laplace transform
in the radial variable. Fourier inversion and the elementary
radial beta integral give L=4π²/7. Therefore
 (128/π^(3/2)) j^4 H_j → 3π^(5/2)/56.
Since each mode equals (128/π^(3/2)) H_j/j,
sum_{j≥K+1} j^-5 ~ (1/4)K^-4 proves the claimed exact limit.
Each mode and the limit coefficient are positive.
