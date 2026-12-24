# Contracted parallel spoke split reduces the wheel to five shape variables

Work with the same physical H2 wheel and specified source. After fusing the angular auxiliaries with opposite bare incidences, keep middle bare rate r on (2,3), and exact Gaussian numerator as in the prior six-shape note. All prefactors and phases are unchanged. This reduction does not evaluate the whole integral.

## Use raw adjugates, not normalized covariances

Let T=det S_0, where S_0 deletes (2,3), and U=T v^T S_0^{-1}v for v the incidence (2,3). Instead of dividing adjugates by T before forming normalized covariance numerators, build the Wick numerator from adj(S_0+r vv^T) itself (top pairs carry the same extra 1/2). The result is a polynomial sum A_m r^m, with A_m=T^7 w_m in the notation of the six-shape proof. The same middle-incidence argument gives m<=6. Combining the determinant and beta integral now gives each term as

    A_m B(m+5/2,7-m) T^(m−7) U^(−m−5/2).

In particular the potentially difficult power of the deletion polynomial T is an **integer reciprocal**. This algebraic restatement has no assumptions on signs of individual A_m.

## Fusion after contraction and exact one-variable semicircle rule

The two short spokes (0,2) and (0,3) become parallel upon contraction of (2,3). Set their rates to a=sx and b=s(1−x), with s>0 and 0<x<1. Their combined chart measure is s^2 sqrt(x(1−x)) ds dx: each short rate has weight 3/2, and the Jacobian is s. The contraction polynomial U depends only on s, not on x. The deletion polynomial is multiaffine in a,b; write

    T=T_00 + a T_10 + b T_01 + ab T_11,

with coefficients polynomials in the other retained rates. In the interior with all other rates positive, T_11>0 by a spanning tree containing both spokes (e.g. all four spokes). Also T>0 at both x endpoints, because the deleted graph remains connected after removing either one spoke. Thus T(x) is quadratic concave with two real distinct roots rho_-<0<1<rho_+, and

    T(x)=s² T_11 (x−rho_-)(rho_+−x).

Each A_m becomes a polynomial in x at fixed other shape rates. Therefore divide and perform exact rational partial fractions of A_m(x)/T(x)^(7−m). Only its polynomial part and poles at rho_±, of order at most seven, occur. Apply

    integral_0^1 x^n sqrt(x(1−x)) dx = B(n+3/2,3/2),
    F(z)=integral_0^1 sqrt(x(1−x))/(z−x) dx
        = pi [z−1/2−sqrt(z(z−1))],

where the square root is the branch asymptotic to z−1/2 at infinity and is negative on the real negative axis. The formula follows from x=(1+cos theta)/2 and the elementary sine-weighted Cauchy transform. The pole integrals against (x−z)^(-j) are -F^(j−1)(z)/(j−1)!; this sign is independent of j because converting the pole and differentiating supply a combined factor −1. All higher moments are rational multiples of pi, and F derivatives at these exterior roots are algebraic expressions times pi. Hence the fully integrated split gives a five-dimensional **algebraic** period with explicit radicals U^(1/2), rho_±, and their endpoint radicals sqrt(rho_±(rho_±−1)). No residual one-dimensional master or arctangent occurs. Angles need not be sampled or fitted.

All split integrations at fixed positive other shapes are ordinary finite integrals because T is positive on [0,1]. For outer shapes the result is interpreted as the combined finite sum, not as independently absolutely convergent terms. The previous grouped post-Wick absolute bound justifies combining and applying Fubini to the physical density. There is no claim of a globally unsigned density or rational/odd-zeta period classification. The mechanism extends when a rank-one elimination leaves a half-integer weight pair parallel in the contracted graph, the deletion determinant along their split has exterior simple roots, and the deletion determinant power after Beta is an integer.

## Complete split and middle-rate spot replay

At other retained rates all 1 and combined spokes s=2, the exact polynomials are U=24 and T(x)=13+32x−32x²=21−8(2x−1)^2. The first semicircle master integral of 1/T is pi(21−sqrt(273))/672. The full Wick numerator is independently reconstructed by 15 rational split evaluations (each adjugate polynomial degree <=2 in the split and seven covariance factors give degree <=14), plus a held-out rational split check. Integrate even powers of y=2x−1 with the identity y²=(21−T)/8 and rational beta moments for nonnegative powers of T. Derivatives in the constant 21 of the Cauchy master give every negative power through 7. This yields the **entire** integrated split and middle-rate scalar, with positive common factor (4/25)*45^(5/2)*s²*pi*24^(−5/2) removed:

    -38279/8587837440 + (3053305263031/13454342569548840960) sqrt(273) < 0.

The strict rational upper bound follows from sqrt(273)<17. Replay: ht-contact-H2-wheel-five-shape-spoke-split-replay-2026-12-21.py. This corroborates a specific five-dimensional shape and does not settle the global sign.
