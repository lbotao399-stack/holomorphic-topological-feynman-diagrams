# The degree-five component of the seventh residual vanishes

Use the common solution through six in the [two lower equations](lower.md). On the [regular transverse-rank-three frame](puncture.md), first project away the closed generators of degrees seven and nine. Then the coefficient of the [closed degree-five generator](cube.md) in the order-seven obstruction is zero. The proof includes both terms in the coefficient before the degree-three transgression, and requires no solution at order seven.

## Exactness of the lower input

By [the coupled lower equations](lower.md#both-terms-of-the-degree-five-coefficient), at $T=9$ one needs scalar degree $15$, principal weight $45$, and $h=6$. Here $h=T+12-d$ for a scalar of ordinary degree $d$. The allowed exterior counts are $1,5,9,13$. The first is empty and the second and fourth have zero leading cohomology by [the lower ranks](lower.md#finite-ranks). At count $n=9$ the [translation quotient](pairs.md#weight-bounds-and-filtrations) gives
$$
 M=\frac{2T-5+h+n}{4}=7,\qquad
 -7\le L\le 8,\qquad 2p\le39\quad(p>1).
$$
Here $L$ is the signed form count and $p$ the pole. The bound on $2p$ increases to at most $40$ in the adjacent spaces. Counts below $-4$ have empty middle space.

At each $L$ use the leading dimensions of the incoming image and the image of the outgoing transpose. The former is read in increasing $L$, the latter in decreasing $L$. At the same $L$ their leading vectors pair to zero by composition, so we may use [different intervals](seventh-stream.md#the-ranks-on-overlapping-intervals) for the two bounds. Every interval includes all poles. The [rank calculation](seventh-nine.log) at prime $251$ uses $[-8,0]$, the transferred incoming calculation on $[0,8]$ and a separate calculation on $[5,8]$. The first two leave a deficit only at $5,6$. There the last interval replaces outgoing lower bounds $125800,18650$ by $125801,18652$:
$$
 \begin{aligned}
 291829-166028-125801&=0,\\
 41170-22518-18652&=0 .
 \end{aligned}
$$
Over all signed counts the [combined ranks](seventh-coefficients.log) give
$$
 4818836-3331352-1487484=0 .
$$
These are characteristic-zero equalities by the integral minor bounds in the [scalar calculation](ranks.md#rank-computation-and-checks) and the vanishing composition. Thus the first differential has zero cohomology also at count nine.

Remove the lowest nonzero count of a closed scalar by subtracting the whole $D_0^\sigma$ differential of its leading primitive. The other terms have exterior increment at least five. The finite count range proves exactness for the substituted differential.

## Returning to the physical coefficient

In the notation of [the two lower equations](lower.md), take $A=D_0^\sigma H$ and $B'=B-D_1^\sigma H$. The preceding calculation gives $B'=D_0^\sigma G$. The two identities from the square of the deformed differential give
$$
 \begin{aligned}
 D_1^\sigma B+D_2^\sigma A
 &=D_1^\sigma D_0^\sigma G+
      \big((D_1^\sigma)^2+D_2^\sigma D_0^\sigma\big)H\\
 &=-D_0^\sigma\big(D_1^\sigma G+D_2^\sigma H\big).
 \end{aligned}
$$
Thus the fifth and sixth inputs give a boundary together. The formula uses a primitive in the regular frame and leaves the global lower interactions unchanged. The [scalar bound](bianchi.md) therefore applies after the two higher generators have been projected out without any additional hypothesis on the degree-five coefficient.

Run bash [seventh-nine.sh](seventh-nine.sh) and compare standard output with [seventh-nine.log](seventh-nine.log). Run the [coefficient check](seventh-coefficients.py) after [the eleven-letter test](seventh-eleven.md). The latter test belongs to degree seven and is independent of the vanishing proved here.
