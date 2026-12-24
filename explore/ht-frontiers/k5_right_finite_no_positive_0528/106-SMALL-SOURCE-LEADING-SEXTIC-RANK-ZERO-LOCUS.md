# Exact classification of the leading small-source sextic rank-zero locus

Generalize the geometric sextic small-source rank result from the single right template. Let tip radii r(1±j), j=|relative leg split|∈[0,1), u=sin²(gamma)∈(0,1), q=j². Write x=(1−q)u and s=1+2u+q(3−2u). The strict intrinsic apex domain at the level of the Euclidean small-source template is
    x_min=(1+2j−3j²)/4 < x < 1−j²,
equivalently u>(1+3j)/(4(1+j)). Indeed compare the template opposite side squared 4[u+(1−u)q] with longest apex-tip leg squared (1+j)². Fixed strict inequality ensures the same unique intrinsic apex at sufficiently small positive physical radius. This classification makes no assertion about changing apex labels at its boundary where two template side lengths tie.

The rescaled leading determinant of the three normalized profile modes (r²B,r²A,r⁴C) with the radial column multiplied by r, as in the sextic inverse note, is exactly
    −42875(1−q)² R(x,q)/(96228 s^4),
where
    R = 4373588 x⁴ + (11621228q−5873124)x³
        + (13399941q²−4309222q+4777785)x²
        + (7846836q³+2367846q²+2922488q−1583714)x
        +1765587q⁴+1669797q³−265695q²−717861q+71052.
The independent Laurent angular constant-term expansion retaining the full relative-split polynomial gives this exact determinant via the previously established highest-z mode method. Normalizing the three modes by their leading r powers does not assume full finite-r rank at their leading zeros.

## Complete sign and zero classification of this leading determinant

There is a unique critical positive relative split j_c in (.38757,.38758), the root of R(x_min(j),j²)=0. For every 0≤j<j_c there is exactly one simple zero of R in the strict apex interval. Its u coordinate is a real-analytic curve on the open split range and extends through j=0 in q coordinates (the zero remains a simple root). Below that opening the leading determinant is positive, above it negative. At j=0 its u is in (.48635,.48637), a genuine equal-leg template with a unique apex and opening slightly below the right template. For j≥j_c there are NO zeros in the strict apex interval, and leading determinant is negative there. At j=j_c the crossing hits the excluded apex-tie boundary. As j→1 the explicit (1−q)² factor collapses the leading determinant on the coincident-tip boundary (R(x,1) tends 2522880 since x→0; s→4); no uniform condition inferred.

Proof. Put y=x−x_min≥0. The exact R_xx coefficients in powers of y are
    52483056,
    −48(187442 j²−1093397 j+187442),
    4026075 j⁴−4498608 j³+28682074 j²−4498608 j+4026075.
The last is bounded below by 4026075−4498608²/(4·24183466), using j³≤j²; the linear coefficient is ≥−8997216. Completing the square in y leaves a strictly positive lower bound, hence R is strictly convex in x. R(x=1−j²,j²)>0 on 0≤j≤1 by exact positive numerator coefficients under j=t/(1+t), t≥0 (endpoint direct). Under the same substitution the lower-boundary value numerator has coefficients with exactly one sign change, four negative low coefficients followed by five positive high coefficients. It starts negative and ends positive, so Descartes gives its unique root, bracketed by exact rational comparisons. For j<j_c strict convexity together with negative lower and positive upper boundary gives exactly one crossing, with positive slope there. For j≥j_c, R_x at the lower boundary is strictly positive: its polynomial numerator after j=(.1+t)/(1+t) has all positive coefficients and j_c>.1. Convexity then gives positivity throughout the interior. These facts prove the classification without a sampled sign map.

Consequences and scope: Away from this curve the previously justified small-r normalized profile expansion yields local unknown-gain shape rank for every sufficiently small r>0 at that fixed strict template, not uniform as one approaches the curve. Conversely choose j<j_c and two strict openings on either side. For sufficiently small r>0 the ACTUAL rescaled Jacobian determinant of the specified fixed three normalized cap observations (or equivalent five-level affine-normalized directions) has opposite signs at the two templates, hence vanishes at some intermediate opening by continuity. This is a genuine finite-r obstruction for those particular finite measurement charts, not a proof that the continuum signed curve loses rank, exact shape nonidentifiability, uniqueness of finite-r zeros, or failure of higher-order reconstruction. No global stability conclusion.

Standalone exact rational Laurent and symbolic sign checker, Python 3 + SymPy, author EXIT0:
See [`check_K5_small_source_sextic_rank_zero_locus.py`](check_K5_small_source_sextic_rank_zero_locus.py).

Run the linked Python 3 + SymPy checker. Cold replay certified both the strict domain classification and the leading determinant signs. Exact finite-radius chart singularity is an intermediate-value consequence for that chosen readout; the remaining continuum data need not lose rank at those shapes.
