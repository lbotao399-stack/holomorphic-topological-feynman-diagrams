# Four form counts suffice at fourth order

Use the flat scalar-free [fourth-order equation](../README.md). On the ordinary polynomial jets at unit coupling, $X$ is the odd divergence-free vector ghost and $F$ is the even closed two-form. The vector $D$ satisfies $\iota_D\nu=F\wedge F/2$ in the chosen volume $\nu$. With $w$ the number of two-form letters, the differential is
$$
 Q=d_0+d_2,\qquad
 d_0X=-X\cdot\partial X,\quad d_0F=-\mathcal L_XF,\quad
 d_2 X=D,\quad d_2 F=0 .
$$
Here $d_2$ replaces one vector letter by two forms, including all Taylor derivatives. The subscript denotes the change of $w$. The total degree $d=h+w$ counts the $h$ vector letters as well. For localizations include denominators in $w$ and add support and Čech degrees to $h$. A Taylor letter $X_j,F_j$ of order $j$ has principal weight $2j-2,2j-1$ respectively. Throughout, principal weight is 25. Only odd $w$ occur.

**For a closed polynomial of degree seventeen, exactness is equivalent to solving just the following equations.** Write $R_w$ for its part with $w$ forms and $C_w$ for the unknown part of a degree-sixteen primitive.
$$
 \begin{aligned}
 d_0 C_1&=R_1,\\
 d_0 C_3&=R_3-d_2 C_1,\\
 d_0 C_5&=R_5-d_2 C_3,\\
 d_0 C_7&=R_7-d_2 C_5 .
 \end{aligned}
$$
The solutions must be simultaneous. One may use the absolute complex throughout or the complex relative to $\mathfrak{sl}_5$ throughout. For the relative fourth-order residual the [curvature transgression argument](../README.md#relative-and-absolute-obstructions) also permits testing in the absolute complex. Use the [five-translation comparison](../STRONG.md) for passage to integrated symbols.

In particular no independent condition at nine or more forms remains on the correction to
$$
 \mathcal O'_2(I)J-\{J,B\}+\frac{g}{2048\cdot24^3\pi^{10}}\{K,K\}.
$$
Here $I$ is the tree action, $J$ the curvature vertex, $K$ the second-order correction, $B$ the calibrated third primitive and $g$ the cubic coupling, set to one in the calculation. The [order formula](../README.md#orders-and-the-remaining-group) restores the powers of $g$ without negative powers. The [subsequent wall construction](../../../quantization/fourth.md) solves all four equations for this residual.

## Why the tail has no obstruction

Write $f=F(0)$. For $d_0$ the absolute and relative polynomial cohomologies vanish in the following ranges.
$$
 \begin{array}{c|c}
 w& h\\ \hline
 1,3,5,7,9 & h\le8\\
 \text{positive odd }w\ge11 & h\le7
 \end{array}
$$

1. The [rank-four moving frame](RANK4.md) removes the open where the skew form $f$ has rank four. The residual vertical coefficient has scaling weight $-10$, whereas the cochain needs $25+5w>0$.
2. On $f\ne0$ take support on rank two. The [support shift and incidence bounds](GLOBAL.md) leave only the transversal surface at $h\le8$. At $h=8$ a scalar density survives the first test. The [invertible normal derivative](RANK2.md) alone gives infinitely many independent classes with the required weight at $w=9$. They have poles of order at least three in the indicated one-parameter degeneration.
3. For any extending class the [collision, resonance and companion calculations](CHART.md) force the scalar symbol to vanish modulo planar total derivatives. The [same estimates for smaller counts](LOWER.md) and the [descent argument](GLOBAL.md#the-invertible-part-and-descent-from-the-full-chart) give the stated rank-two range. At $w=1$ the area Euler derivative has principal weight 30, which excludes the possible constant.
4. At $f=0$ support begins at $h=15$ by the [translation calculation](origin.md). This proves absolute polynomial vanishing. The first nonzero relative degree at each fixed count would inject into the absolute group by the [linear-field filtration](GLOBAL.md#relation-to-ordinary-relative-cochains). In particular the fixed-count relative edge is injective through $h=12$ for odd $1\le w\le9$ since the first possible incoming source has degree at most $h-4$.

For the combined equation, filter by the lower bound on form count. At fixed polynomial degree the filtration is finite. After subtracting $Q(C_1+C_3+C_5+C_7)$ the remaining closed cochain starts at $w\ge9$. Its lowest component is $d_0$-closed at $h=17-w\le8$. The table gives a $d_0$ primitive at the same $w$. Subtract its $Q$-image and repeat. At $h=0$ the vanishing means that the component itself is zero. Conversely the first four components of any primitive give the four equations. This proves the criterion.

In addition, any polynomial class starting at seven forms is zero if it has a primitive on $f\ne0$ starting at three forms. The proof and the distinction between polynomial and Laurent counts are in the [origin calculation](origin.md#returning-a-primitive-to-the-origin).

## Replay

Run `bash replay.sh` here with Python 3 and SymPy. The [normal residue](rank2.log), [companion and collisions](chart.log) and [translations](origin.log) test independent parts of the calculation. The absolute chart and global calculations are by the AI reviewers `tensor_transfer` and `bulk_four` with a separate check of the origin bound by `m5_sign_audit`.
