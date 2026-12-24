# Conjugate infinity loops do not supply a new tame physical germ

For beta=1 on a single z arm and d=(1,2,3), let Delta be the divided lowest-cut jump germ continued directly to h=-R^2, R large. Let gamma be the large counterclockwise h loop, with the same lifted U contour as the [established growing branch proof](MIXED_FOUR_TERMINAL_ALL_POSITIVE_SOURCE_IRREGULAR_BRANCH.md), and let S_top be the divided top-support/full-simplex jump continued to the same h. Then the exact identity is
`gamma Delta + gamma^{-1} Delta = 2 S_top`.
The upper and lower loops are actual continuations of the physical jump, and S_top is proportional to the known physical infinity-log monodromy germ. This identity rules out one natural construction of a new Euler root for the lower-order test. It does not rule out additional monodromy branches elsewhere.

## Proof including the returning arcs

Use the prior onset coordinates: a=1, b=2, c=3, epsilon=h-a^2, T=theta/(b-a)+(1-theta)/(c-a), V=(a+b)theta+(a+c)(1-theta), and P=1-epsilon U T, Z=1-U V, D'=1-2aU-epsilon U^2. The deformed conjugate physical U paths go from 0 along the negative ray, around the P-root with conjugate detours, then around conjugate radius-r0 arcs to the positive terminal interval. After shrinking the tiny detours, their contributions on the negative radial part after the P-root cancel exactly: the two square roots of P have opposite signs there, while D' and Z have the same positive lifts. In doing this apply the argument to C and the already differentiated K density Kprime; both have an integrable square-root zero at P, not the poles of unnecessary h-differentiated intermediates.

To check the exterior pieces, put v=1/U, A=1/r0>max theta V. If Q=(v-a)^2-h and kap=(av+epsilon)(v-V)/Q, the exact exterior differential factors, apart from common theta weight and coefficients, are
C: -epsilon sqrt(v-epsilon T) (v-V)^(3/2) Q^(-5/2) G(kap) dv,
Kprime: -(1/2) sqrt(v-epsilon T) (v-V)^(-1/2) Q^(-3/2) [G(kap)+2kap G'(kap)] dv.
All powers of v cancel, so v=0 is not an extra singularity. Within |v|≤A the only branch point is v=V: the two Q roots are a±iR and the other printed root is epsilon T at large negative v. Thus both exterior contours, each from -A to V via one arc and the interval from +A to V, can be deformed to the real segment from -A to V on their respective sheets. At v=-A their differential lifts have opposite signs by the radial sign check. They therefore cancel exactly; the integrable branch endpoint at V allows the shrinking terminal caps. Uniformity in theta follows because T,V have compact positive ranges and all other roots stay strictly exterior.

The sum consequently contains only twice the inner segment U=0 to the negative P-root. On it put s=epsilon T U in [0,1]. The barycentric variables are
`P_a=1-s, P_b=s theta/[T(b-a)], P_c=s(1-theta)/[T(c-a)]`.
These parametrize the entire simplex, with the usual boundary measure factors. Along this segment L0=epsilon Z and L=epsilon D' are both negative. Their phases in C (L0^(3/2)/L^(5/2)) and Kprime (L0^(-1/2) L^(-3/2)) match the joint continuation from large positive h: C has a minus sign, Kprime a plus sign. Thus the segment is exactly the top-support full-simplex C and Kprime continued to negative h. The identity for Delta follows by applying the jump combination 1+4hD+4h^2D^2/3 to C and subtracting 2h Kprime/3. Both branch identities hold analytically near the final h value, so differentiation is legitimate.

## Monodromy consequence and scope

Since S_top has convergent Laurent expansion at this infinity and is gamma-invariant, (gamma^2+1)(Delta-S_top)=0. The span of Delta-S_top and gamma(Delta-S_top) has dimension two, witnessed by tame fractional decay versus the established positive exponential growth. Its two monodromy eigenvalues are ±i. This does not produce a new tame solution independent of the physical log germ, and does not improve the currently certified physical order lower bound six. The restriction to the large infinity loop is essential; no statement about monodromy at the other thresholds follows.

Numerical sign/normalization cross-check, not needed for the identity: the first two coefficients in 1/R^2 of the inner sum are 3.281442522893535 and -10.959345675867016; the separately computed full-simplex values are 1.6407212614467492 and -5.4796728379334585. Replay:

[Independent two-coefficient normalization replay](mixed_conjugate_infinity_replay.py).
