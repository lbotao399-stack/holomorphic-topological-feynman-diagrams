# A first nonzero ordered corner kernel

Use [B03 §0](B03.md) and [the mixed heat formula](../../foundations/boundary/BOUNDARY.md). All wall sources are projected at $\kappa=0$, all fixed differentials vanish, and there are no derivative insertions. Each $\eta$ is a sign of a propagator image. The corresponding full-line terms have edge differences $x-\sigma y$, $\sigma=\pm1$. All kernels below are ordered, before any graph symmetry factors or contraction with interaction tensors.

## One common root

In $D=T\ge3$ with any number of coordinate walls, fix just one vertex in every direction. Its heights may be arbitrary. Each connected positive-loop unary kernel vanishes, separately on every positive-time fibre of every full-line image.

Indeed for $P_s(x)=s^{-1/2}e^{-x^2/s}(dx-x\,ds/s)$ use $dy$ on the left and measure $dy/\sqrt\pi$. For consecutive edges with times $s,t$,

$$
\begin{aligned}
\langle y\rangle &=\frac{\sigma t x+s\tau z}{s+t},\\
[dy]\big((dx-\sigma\,dy-(x-\sigma y)ds/s)
\wedge(dy-\tau\,dz-(y-\tau z)dt/t)\big)
&=-dx+\sigma\tau\,dz+(x-\sigma y)ds/s+\sigma(y-\tau z)dt/t,\\
\int_{\mathbb R_y} P_s(x-\sigma y)\wedge P_t(y-\tau z)
&=-P_{s+t}(x-\sigma\tau z).
\end{aligned}
$$

A free leaf gives $1$ or $-\sigma$ according to orientation. Reversing an edge changes its form by $-\sigma$. Thus a free vertex of degree one or two removes one time in **all** directions at once. A doubled path returning to the same neighbour gives the same formula with $z=x$.

Write $n$ for the loop number, $N$ for the number of edges and $v_*$ for the root. Only $N=Dn+1$, $|V|=(D-1)n+2$ contributes. Before and after one removal, with $j=0,1$ the number of removals and degrees taken in the remaining graph,

$$
\sum_{\substack{v\ne v_*\\\mathrm{vertices}}}(3-\deg v)
=3(|V|-1-j)-2(N-j)+\deg v_*
=(D-3)n+1-j+\deg v_*>0 .
$$

The graph stays connected and has more than one vertex at both steps. A degree-two vertex consisting only of a self-loop cannot occur. After two removals the $(N-1)$-form factors through $N-2$ times. It is zero, even off the corner, for every cutoff.

For X4 in [the controls](b03_controls.log), $n=2$, $D=3$ and all heights vanish. Each of the five rooted theta graphs has at least three free bivalent vertices on paths. Suppress three, leaving at most four times. Each individual factor is horizontal at zero height. A horizontal four-form on that cone vanishes. This proves the stronger pair test $\Theta_0^{\rm img}\wedge\Theta_1=0$.

## Minimum number of wall constraints

Take the quarter-space $x^0,u\ge0$ with full tangential direction $x^1$. Put the root at the corner. In addition, vertices $v\in W$ are fixed at zero in $k_v=1$ or $2$ wall coordinates. For this count only, let $K$ count these additional fixed coordinates with multiplicity.

$$
K=\sum_{\substack{v\in W\\\mathrm{vertices}}}k_v,\qquad
N=3n+1+K,\qquad |V|=2n+2+K .
$$

Every directional degree is even by reflection of the full Gaussian. The unrestricted direction has degree $n$, so $n$ and $K$ must both be even. At zero heights a single common removal suffices by horizontality. For the remaining vertices free in all directions,

$$
\sum_{\substack{v\notin W\cup\{v_*\}\\\mathrm{vertices}}}(3-\deg v)
=1+\deg v_*+\sum_{\substack{v\in W\\\mathrm{vertices}}}(k_v+\deg v-3).
$$

For $K\le2$ this is positive, except possibly with two singly constrained leaves and a root leaf. Removing these three leaves leaves $3n$ edges and $n$ loops, with no fixed coordinate. The all-positive image has cycle rank $n$ in each direction on this subset. Hence $3n\le3n-1$ would be required by (MA). For admissible graphs the first possible nonzero case is therefore $n=2$, $K=4$.

## A graph attaining both bounds

Use the following oriented edges in increasing order $0,\ldots,10$.

$$
(0,5),(5,1),(5,7),(6,8),(8,7),(6,9),(9,7),(1,6),(2,8),(3,9),(4,5).
$$

Vertex $0$ is the root. Vertices $1,2,3,4$ are integrated on $u=0$. The free coordinate counts are $9,9,5$, hence the residual degrees are $2,2,6$. The all-positive incidence has minimum rank on every subset and full column rank on this graph. [corner.py](corner.py) checks (MA) on all $2^{11}-2$ proper nonempty edge subsets.

A fixed zero at the start of an edge requires $\eta=-1$ in its wall direction. At the end it requires $\eta=+1$. For a free vertex the weight must satisfy $\chi_v=-1$. This leaves just four sign strings in direction $0$ and two in direction $2$. In order $0,\ldots,10$, the integrated signs are

| $\eta^0$ | $\eta^2=$ `-+-+-+-----` | $\eta^2=$ `-+--+-+----` |
|---|---:|---:|
| `-++++--++++` | $0$ | $+1$ |
| `-++--++++++` | $0$ | $-1$ |
| `---++++-+++` | $0$ | $0$ |
| `--------+++` | $0$ | $0$ |

Reflecting the free coordinate at $v$ changes the sign of the integrated coefficient by $(-1)^{1+\mathrm{out}(v)}$. The paired image weight gives the same factor. In direction $0$, setting the nine spanning-tree signs to $+$ leaves $\sigma_4,\sigma_6$ and multiplicity $2^9/2^9=1$. In direction $2$, six edges have a fixed endpoint. Their signs can be flipped individually. The free subgraph is connected with a single cycle. Fix its four tree signs, leaving $\sigma_4$ and multiplicity $2^{6+4}/2^5=32$. The edge-to-direction shuffle is

$$
(-1)^{\binom{11}{2}\binom32+2(9+5)+2\cdot5}=-1 .
$$

## Tangential wedge

Use the five remaining times after the common series and leaf integrations in directions $0,1$,

$$
a=t_0,\quad b=t_1+t_7,\quad c=t_2,\quad d=t_3+t_4,\quad e=t_5+t_6.
$$

Work on the positive section $a=1$. Keeping $a$ in the homogeneous coefficients makes the degree explicit. The ordinary determinant and the determinants for a single negative chord $4$ or $6$ are

$$
\begin{aligned}
U&=(b+c)(d+e)+de,\\
U_4&=(4a+b+c+d)(b+c+e)-(b-c)^2
=U+4a(b+c+e)+4bc,\\
U_6&=U+4a(b+c+d)+4bc .
\end{aligned}
$$

Indeed, for chord currents $j_4,j_6$, the squared currents on $a,b,c,d,e$ are the squares of

$$
\big((1-\sigma_4)j_4+(1-\sigma_6)j_6,\ j_4+j_6,\
\sigma_4 j_4+\sigma_6 j_6,\ j_4,\ j_6\big).
$$

The cycle matrix $M$ is the Gram matrix of these two columns with weights $a,b,c,d,e$. In the chord order $4,6$, both orientations use the same tree minor. The off-diagonal Pfaffian entry of $-\tfrac12 dM\,M^{-1}\wedge dM$ is

$$
-\frac{M_{22}\,dM_{11}\wedge dM_{12}
-M_{12}\,dM_{11}\wedge dM_{22}
+M_{11}\,dM_{12}\wedge dM_{22}}{2\det M}.
$$

Wedging first the signed and then the ordinary factor gives the following coefficients of $db\,dc\,dd\,de$, before $\eta$ weights and the shuffle,

$$
\begin{array}{c|cccc}
(\sigma_4,\sigma_6)&(+,+)&(-,+)&(+,-)&(-,-)\\\hline
&0&-2a(b+c+e)/(UU_4)^{3/2}&2a(b+c+d)/(UU_6)^{3/2}&0 .
\end{array}
$$

For equal signs both factors use only the three variables $b+c,d,e$ if both signs are positive. If both are negative, they use the four variables $a,b+c,d,e$ before taking the homogeneous section. In either case the wedge vanishes.

## Normal integration

Write $u_5,\ldots,u_9$ for the five integrated normal coordinates. Hold the preceding five times fixed. The remaining time order is $t_1,t_3,t_5,t_8,t_9,t_{10}$. The Jacobian to the original time order, after $b,c,d,e$, is $+1$. In the image with sign $\sigma_4$ the normal exponent is

$$
\begin{aligned}
\Phi={}&-\frac{u_5^2}{a}-\frac{u_5^2}{t_1}
-\frac{(u_5-u_7)^2}{c}
-\frac{(u_6-u_8)^2}{t_3}-\frac{(u_8-\sigma_4u_7)^2}{t_4}\\
&-\frac{(u_6-u_9)^2}{t_5}-\frac{(u_9-u_7)^2}{t_6}
-\frac{u_6^2}{t_7}-\frac{u_8^2}{t_8}
-\frac{u_9^2}{t_9}-\frac{u_5^2}{t_{10}} .
\end{aligned}
$$

Rows $0,2$ use $du_5,du_7$. Rows $1,7$ then use $dt_1,du_6$. The two pairs $3,4$ and $5,6$ give the two differences below. With $du_5,\ldots,du_9$ to the left, the normal coefficient is

$$
\frac{e^\Phi}{\pi^{5/2}\sqrt{\prod_{i=0}^{10}t_i}}
\frac{u_5^2u_8u_9}{t_1 t_8t_9t_{10}}
\left(\frac{u_6-u_8}{t_3}-\frac{u_8-\sigma_4u_7}{t_4}\right)
\left(\frac{u_6-u_9}{t_5}-\frac{u_9-u_7}{t_6}\right).
$$

Integrate $t_8,t_9,t_{10}$ first. For a nonzero real coordinate $x$,

$$
\int_0^\infty x s^{-3/2}e^{-x^2/s}\,ds=\sqrt\pi\,\operatorname{sgn}(x).
$$

For the $u_8$ pair take $x=u_8$, $y=u_6$, $z=\sigma_4 u_7$, $s=t_3$, $t=t_4$. For the $u_9$ pair take $x=u_9$, $y=u_6$, $z=u_7$, $s=t_5$, $t=t_6$. In both cases

$$
\begin{aligned}
&\int_{\mathbb R}\operatorname{sgn}(x)
\left(\frac{y-x}{s}-\frac{x-z}{t}\right)e^{-(y-x)^2/s-(x-z)^2/t}\,dx\\
&\qquad=\frac12\int_{\mathbb R}\operatorname{sgn}(x)
\,\partial_x e^{-(y-x)^2/s-(x-z)^2/t}\,dx
=-e^{-y^2/s-z^2/t}.
\end{aligned}
$$

The two negatives cancel. Both normal images give the same integral. Before any interchange, replacing the integrand of the last identity by its absolute value gives $e^{-(y-z)^2/(s+t)}\le1$. The absolute leaf-time integrals are each $\sqrt\pi$. The two split measures have finite mass $\pi$ each. The remaining Gaussian in $u_5,u_6,u_7$ is integrable for $0<t_1<b$ with the $t_1$ integral given below. Thus Fubini applies at fixed $a,b,c,d,e$. The outer integral of the original signed Gaussian moments is absolutely convergent by (MA) and the [dyadic estimate](../../verification/v12/heat.md).

For a split of total length $s$, substitute $r/(s-r)$ as the integration variable. The first identity is for $|x|>0$ and also follows by differentiating the second there. Here $\operatorname{erfc}$ is the complementary error function.

$$
\begin{aligned}
\int_0^s\frac{|x|}{r}e^{-x^2/r-y^2/(s-r)}
\frac{dr}{\sqrt{r(s-r)}}&=\sqrt{\frac{\pi}{s}}e^{-(|x|+|y|)^2/s},\\
\int_0^s e^{-x^2/r-y^2/(s-r)}\frac{dr}{\sqrt{r(s-r)}}
&=\pi\,\operatorname{erfc}\left(\frac{|x|+|y|}{\sqrt s}\right).
\end{aligned}
$$

Apply the first to $b$ and the second to $d,e$. For one normal image, the result after the six time integrations is

$$
\frac{\pi^{3/2}}{\sqrt{abc}}
\int_{\mathbb R^3}
e^{-u_5^2/a-(u_5-u_7)^2/c-(|u_5|+|u_6|)^2/b}
\operatorname{erfc}\left(\frac{|u_6|+|u_7|}{\sqrt d}\right)
\operatorname{erfc}\left(\frac{|u_6|+|u_7|}{\sqrt e}\right)
\,du_5\,du_6\,du_7 .
$$

Denote this integrated coefficient of $\Theta_2$ by $\int\Theta_2^{+}$, before its image multiplicity. It is positive and symmetric in $d,e$. Exchanging $d,e$ in the term with $U_6$ gives, on $a=1$,

$$
\mathcal K^{\rm mix}=
64(1+\eta^2_4)(\eta^0_4-\eta^0_6)
\int_{\mathbb R_{>0}^4}
\frac{b+c+e}{(UU_4)^{3/2}}\left(\int\Theta_2^{+}\right)\,db\,dc\,dd\,de .
$$

This proves the sign table. For the positive row, restrict $b,c,d,e$ to $[1,2]$ and each of $u_5,u_6,u_7$ to $[0,1/4]$. Then $U\le20$, $U_4\le60$, the exponential exceeds $5/8$, and each complementary error function exceeds $1-1/\sqrt\pi$. Therefore

$$
\mathcal K^{\rm mix}>
\frac{15\pi^{3/2}(1-1/\sqrt\pi)^2}{4\cdot1200^{3/2}}>0 .
$$

The positive row at equal times has

$$
[dt_1\cdots dt_{10}]\Omega^{\rm mix}\big|_{t_i=1}
=\frac{64}{\sqrt{44}\sqrt{16}}
\left(\frac{64005}{419237632\sqrt{159}}+
\frac{269}{1760000\sqrt{175}}\right).
$$

Pointwise positivity is unnecessary and fails away from equal times. The two allowed ordered contributions cancel if their interaction tensors and multiplicities give equal weights. In free abelian Chern–Simons theory take eleven dual pairs, one per edge, with commuting wall parities $-\eta$ and $\eta$ on the starting and ending letters. Their graded insertions have total degree $22-23=-1$ before the heat insertion. Replacing the reduced real time slot by the closed slot multiplies this coefficient by $2^{-10}$. See the [independent check](../../verification/v12corner/). It does not establish a net anomaly of any specified interacting theory.

Run `python3 -B corner.py` from this directory and compare with [corner.log](corner.log). The script tests the contraction, mixed admission, all sign orbits, horizontal coefficients and the normal determinant. The integration argument above determines the signs.
