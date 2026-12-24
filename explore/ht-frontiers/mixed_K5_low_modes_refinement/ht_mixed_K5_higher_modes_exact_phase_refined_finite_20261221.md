# Exact phase recentering gives a finite K5 higher-mode tail

Canonical fixed real positive paired modes 2244343341 only. Let C_*
be the exact leading coefficient of K⁵R_K, where R_K is the physical
sum of modes k ≥ K. In this note the independent finite bound is

    R_K ≤ C_* / (K − 15/4)^5       for every integer K ≥ 4.

No limiting asymptotic is used as a finite replacement.

Use normal coordinates rooted at u, the half-edge endpoint, and put
A=|X|, B=|Y|, D_K=K h_xy, L_K=A+B+D_K, D=|X−Y| and L=A+B+D.
Hyperbolic polar metric dominance gives D_K ≥ D, and the triangle
inequality gives L_K ≥ 2B. With w=exp(−a/K) and S(z)=sinh(z)/z,
the identity 1−exp(−2z)=2z exp(−z)S(z) gives the exact angular ratio

    exp[(L_K−B)/(2K)] · sqrt[a(a+B)]/(a+L_K/2)
    · sqrt[S(a/K) S((a+B)/K)] / S((a+L_K/2)/K).

The last quotient lies in (0,1] by monotonicity of S and L_K/2 ≥ B.
The exact exponents from n^K w^(2K), the w Jacobian, and the distance
parts of z_xy Fn_x Fn_y are respectively −L_K−2a, −a/K and
−(D_K+A+B/2)/K. With the angular exponent above, their sum is exactly
−(1+1/(2K))(2a+L_K). Thus no termwise signed phase is replaced.

Merge the remaining Poisson factors into the original retained
densities before comparing at u. The two roles have exponents
(3/2,1/2,1) and (3/2,1,1), with the corresponding u divisions.
The density ratios cost exp[(3A+(7/2)B)/K] by 1-Lipschitz
log-Poisson functions, and the normal-coordinate area Jacobians
cost at most exp[(A+B)/K] after K^(-4). Because |A−B|≤D_K,

    4A+(9/2)B = (17/4)(A+B)+(B−A)/4 ≤ (17/4)L_K.

Use L_K ≥ L and discard the angular sinhc quotient only by its
true directional upper one. After enlarging the a exponent to
match the spatial exponent, the normalized integral is at most
the same collision-density factor times

    ∫ exp[−λ(2a+L)] sqrt[a(a+B)]/(a+L/2) da dX dY,
    λ=1−15/(4K)>0.

Five-dimensional positive homogeneity gives exactly λ^(-5) times
the previously proved Euclidean leading channel. The physical
collision-density factor and 128sqrt(π) normalization are unchanged.

Using C_* ≤ 0.165429027154304664 already gives
R10 < .000017346490757736 and R12 < .000004328545360616.
This independent comparison remains valid, though the even-reflection
bound is sharper. Any fixed-period recomposition keeps all k0–3
components, exact masks, and the complete existing lower endpoint.
