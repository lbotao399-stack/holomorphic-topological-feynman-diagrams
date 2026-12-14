# Ten integrations on the triangle-free core with a three-edge cut

On core 49 the [twelve signed placements](adjacent7test.md) and
their two scalar sums admit **four-dimensional formulas**. This
uses the three-edge cut, giving a different chart from the
[seven integrations](adjacent7.md). In particular the functional
rank on that earlier chart is not used as a rank assertion for
these new formulas.

## Two double stars

The following table uses the [census edge order](../census/receipt_10.json)
starting at zero. In each block both trivalent centers meet all
three terminals.

| Block | Terminals | Centers | First star edges | Second star edges |
|---|---|---|---|---|
| Left | 7, 8, 9 | 0, 1 | 0, 1, 2 | 3, 4, 5 |
| Right | 4, 3, 2 | 5, 6 | 12, 9, 6 | 13, 10, 7 |

Call the three joining lengths $x_1,x_2,x_3$ on edges 14, 11, 8
in that order. For a triple $q$ put $D(q)=\sum_{i<j}q_iq_j$.
Use the [two-star coordinates](nine5.md#core-0-two-stars) on
each block. The terminal conductances in order of opposite
terminals are $a=(1,a_2,a_3)$ and $b/r=(1,b_2,b_3)/r$ with
all parameters positive. The first entry of $a$ fixes the
projective scale, with unit absolute radial factor.

On a block with normalized data $q=a$ or $b$, split the conductances
as $t=(z,v,w)$ and $q-t$ with $0<t_i<q_i$. Put
$$
      \Delta=D(t),\qquad \Delta'=D(q-t),\qquad F_q=\Delta\Delta'.
$$
The six normalized lengths are $t/\Delta,(q-t)/\Delta'$.
Denote them by $T_a,T_b$ and take the actual lengths as
$T_a,rT_b$ respectively. Write
$$
   h_i=\frac{a_i}{D(a)}+r\frac{b_i}{D(b)} .
$$
The full cotree polynomial $U$ and the absolute chart Jacobian $J$
are
$$
 U=\frac{D(a)D(b)\,r^2}{F_a F_b}\,D(x+h),
       \qquad J=\frac{r^5}{(F_a F_b)^3}.
 \tag{1}
$$

Indeed the block determinants are $D(a)/F_a$ and $r^2 D(b)/F_b$
by the two-star calculation. Complete their integral cycle bases
by two through currents on the three joining edges, with the third
current minus the sum of the first two. This gives a full lattice
basis because every integral through current extends by integral
paths in the two connected blocks. After minimization in both
block cycle spaces the three joining lengths acquire shifts $h_i$,
the sums of the corresponding equivalent star arms. Taking a
Schur complement gives (1), as in the
[incident determinant proof](tripod.md#determinant-degree-and-convergence).
For the Jacobian the right split conductances are scaled by $1/r$.
The map $(r,b_2,b_3,z,v,w)\mapsto(1,b_2,b_3,z,v,w)/r$
has absolute determinant $r^{-7}$. The two inverse star maps
then give $r^{12}/F_b^3$, proving the formula.

## Separate integrations and degree bounds

Apply (1) to the [sharp polynomial numerator](poles.md), including
the [ordered positions](fold.md). Omitting factors constant in
the ten integrations gives
$$
 \frac{(F_a F_b)^{9/2}\,r^{-10}}{D(x+h)^{15/2}}\,
              P(T_a,rT_b,x).
 \tag{2}
$$
Expand $r^{-10}P$ in $r^m x^\ell$ on this chart. The support obeys
$$
 m\ge0,\qquad 0\le\ell_i\le6,\qquad m+|\ell|\le10 .
 \tag{3}
$$
The individual bounds on the three original lengths follow by the
one-variable estimate for the sharp pole rule. A negative lowest
power in $r$ would give divergence at zero on an open set of
positive $x$ and block data. At simultaneous infinity of $r,x$
the determinant factor in (2) has degree $-15$. With four variables,
a highest degree at least 11 gives divergence on an open cone.
The arguments use nonvanishing of the corresponding leading
polynomial there. Thus any forbidden coefficient vanishes
identically. The resulting list has
$\binom{14}4-3\binom74=896$ entries.

For each entry integrate its coefficient in the two split boxes
independently with measures $F_q^{9/2}\,d^3t$. This is exactly
[the case without an exterior root](nine5.md#the-15-inner-roots)
on each block. It uses at most three successive meromorphic
differentials per block. To justify separation, absolute convergence
of (2) implies the same for each coefficient by interpolation at a
finite unisolvent set of positive $r,x$ as in the
[fixed-response argument](seven5.md#the-first-exterior-integral).
Write such a coefficient as a finite sum of products of functions
of the two splits, taking linearly independent families on both
sides by ordinary matrix factorization. Evaluating at a full-rank
list of points on either side proves absolute convergence for
every factor on the other side, since such lists can be chosen
from the full-measure sets of Fubini. Thus no separate divergent
polynomial summands are required.

The last four integrations for each entry are
$$
 \int_0^\infty r^m\,dr
      \int_{x_i>0}\frac{x^\ell\,d^3x}{D(x+h)^{15/2}} .
$$
The inner integral uses the [259-point formula](poles.md#the-shortened-rule).
It converges by the same incident estimates. At $r\ge1$ scaling
$x$ by $r$ bounds the inner integral by a constant times
$r^{|\ell|-12}$, since $h_i/r$ are bounded below by positive
constants and the moments at those lower bounds converge.
At zero the same bound by fixed positive shifts applies without
scaling. This proves convergence by (3).

The four terminal functions of the incident rule now have the
form
$$
       \frac1{\sqrt{D(h)}},\qquad
       \arctan\frac{h_i}{\sqrt{D(h)}}\quad(1\le i\le3)
$$
with rational multipliers in $r$. The radical is a single
quadratic root. Rationalize by a line through the point over
$r=0$ on its conic, or use the linear root directly in the
square case. Partial fractions and integration by parts as in the
[conic rule](four_lengths.md#definite-evaluation-without-endpoint-regulators)
give at most two logarithmic integrations with algebraic letters.
Use common cutoffs, integrating elementary principal parts before
taking the combined endpoint limits. The remaining four variables
are $a_2,a_3,b_2,b_3$.

## A ten-dimensional control

Take $a=b=(1,1,1)$. In a normalized block set
$$
 P_{\lambda,\mu}
  =-\frac{\partial_z\partial_v
      \big[z(1-v)\Delta^\lambda(\Delta')^\mu\big]}
          {(\Delta\Delta')^{9/2}} .
$$
Use $(\lambda,\mu)=(1/2,3/2)$ on the left and $(1/2,1/2)$ on
the right. Interpreted as functions of the six lengths these
are homogeneous polynomials of degrees 14 and 16. Indeed
$1/\Delta$ is the sum of pair products of the first three
lengths and $z/\Delta$ is one of those lengths. The same
identities hold for every coordinate on either star. In expanding
the derivatives each logarithmic derivative of $\Delta$ gives
a sum of two lengths, and a second derivative divided by
$\Delta$ gives a quadratic polynomial. The remaining factors
$z$ or $1-v$ are absorbed by one reciprocal determinant on the
respective star. This gives degree $2(9-\lambda-\mu)$.

Take their product on actual lengths for $P$ in (2), hence an
extra $r^{16}$ on the right. In either split cube the integral
is $\mathrm B(1+\lambda,1+\mu)$ by evaluating the mixed primitive
on the four edges, only $z=1,v=0$ contributing. Absolute
convergence follows locally as follows. The two determinants
cannot vanish simultaneously on the closed cube. Near a
nonzero point where $\Delta$ vanishes, two variables vanish and
$\Delta$ is comparable to their sum, with worst power $-3/2$.
At the origin split by the largest variable $s$, calling the
other two $x,y$. Then $\Delta\ge s(x+y)$ and its first derivatives
are at most $2s$. The second-derivative terms are bounded by
a constant times
$s^2(s(x+y))^{-3/2}+(s(x+y))^{-1/2}$, which is integrable.
The same argument at the other corner handles $\Delta'$.

The two beta values are $\pi/16,\pi/8$. Scale the joining
lengths by $(1+r)/3$. The relative scale gives
$\mathrm B(7,5)=1/2310$. The unit three-length integral is
$$
 \int_{\xi_i>1}D(\xi)^{-15/2}\,d^3\xi
 =\frac1{13}\int_0^{1/\sqrt3}\frac{u^{12}\,du}{1+u^2}
 =\frac{\pi}{78}-\frac{254512}{3648645\sqrt3}.
$$
For instance integrate $\xi_3$ first and set
$t^2=\xi_1\xi_2+\xi_1+\xi_2$. Integrating $\xi_1$ from one
to $(t^2-1)/2$ gives
$4t^{-13}(\pi/2-3\arctan(1/t))/13$.
Use $u=1/t$ and integrate by parts. Including
$(D(a)D(b))^{-15/2}$ and the scale factor $3^{12}$ the full
integral is
$$
    \boxed{\displaystyle
    \frac{\pi^2}{7983360}
    \left(\frac{\pi}{78}-\frac{254512}{3648645\sqrt3}\right)} .
$$

The [replay](block49.py) checks the two stars and scale factors,
compares (1) with all 1,728 cotrees at 40 interpolation settings
of the three joining lengths and relative scale, and checks the
unit integral by the original incident moment table. At fixed
normalized data the determinant is multiaffine in the three
joining lengths and has degree at most four in $r$, since any
tree uses at least two of the right star edges to reach their
two centers. See the [receipt](block49.json).

~~~sh
python3 -B block49.py | cmp - block49.json
~~~
