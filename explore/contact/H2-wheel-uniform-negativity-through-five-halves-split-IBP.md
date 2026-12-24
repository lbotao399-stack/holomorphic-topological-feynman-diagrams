# Uniform negativity through common fused b=5/2 by exact split integration by parts

For the fixed physical matched wheel source/channel S_+⊗A_−, keep split-spoke total 2 and short rim pinned to 1. Let p=q=b be the common fused rate and let the outer rates t,c be arbitrary positive. The previously certified negative region 0<b≤9/4 extends to
    **all 0<b≤5/2 and all t,c>0.**
This is a sign of the fully middle- and split-integrated density in the stated three-parameter region. It is not a sign of the full graph integral.

## A zero-integral correction fixes the six obstructing coefficient rows

Set u=y², with y=2x−1, and P=T(y)T(−y)>0. After the exact middle Beta integral and even split averaging, write the sign-relevant scalar as the integral of
    weight(u) J(u)/(U^6 P(u)^7),   weight(u)=u^(−1/2)(1−u)^(1/2),
up to a fixed positive constant. Here J is the previous cleared exact symbolic numerator after multiplying by a single positive integer to get a sparse integer polynomial. The contracted tree U does not depend on u.

For every polynomial S in the rates, independent of u, the exact total-derivative identity is
    2 d/du [u^(1/2)(1−u)^(3/2) S/P^6]
       = weight(u) ℒ(S)/P^7,
    ℒ(S)=S[(1−4u)P−12u(1−u)P_u].
Both boundary values of the differentiated function vanish; P is continuous and strictly positive on the closed split interval for every positive rate shape in this slice. Thus adding any multiple of ℒ(S) to J leaves the integral unchanged. This identity is used on the compact split, not on a projective rate boundary.

In the b interval [9/4,5/2], the original J has exactly six offending coefficient rows when using degree-13 Bernstein in u, ordinary powers in t,c and Bernstein in b: u-Bernstein indices 11,12,13 at pure outer powers t^19 or c^19. Choose
    S=(4b−9)(t^17+c^17),
    J_corrected=J+10^22 ℒ(S).
The integer 10^22 is with respect to the positive, exactly computed clearing multiplier used for J in the replay; it is not a new physical normalization. The replay computes all affected rows exactly, including their interactions with neighboring mixed t,c powers and with varying b, and confirms every coefficient after mixed conversion is nonpositive. One way to verify the choice is that the complete set of coefficient inequalities admits the exact interval
    325574155326590317120963623046875/55834574848
      <= alpha <=
    42920468443227744514672924650769140625/406458525024256.
Alpha=10^22 lies inside. No fitting or numerical integration enters these inequalities. The original unaffected rows were already nonpositive; the t^0c^0 row for each u-Bernstein index remains strictly negative throughout the closed b interval, so the corrected polynomial is strictly negative for all positive outer rates and all u∈[0,1]. The integral of the corrected numerator equals that of the original. Combining with the previous all-outer negative range through 9/4 proves the displayed extension.

Consequently the largest initial all-outer negativity interval has endpoint between 5/2 and the exact extreme-asymmetry boundary threshold b_infty∈(22461/8192,89845/32768). Neither endpoint is claimed to be the exact true global threshold. This proof demonstrates why a raw pointwise sign obstruction in some split coefficients is not an obstruction to negativity of the split-integrated kernel.

Exact replay: ht-contact-H2-wheel-uniform-negativity-through-five-halves-split-ibp-replay-2026-12-21.py.

The exact integer clearing multiplier reported by the asserted replay is 4084080. Thus in an unscaled rational numerator convention the same correction coefficient is 10^22/4084080.