# All nine marks strictly inside an octahedron with one exterior vertex

Take the three disks obtained by placing an octahedral disk in one
of the three faces made by a single interior vertex. The
[marked densities](marked_four.md) change sign for each allowed
mark. The complete integrals are **strictly positive separately**
for every such mark, both for the unit insertion and for $S_2$,
the sum of the nine squared normalized areas. The following strict
intervals include the sign, normalization and all eleven integrations.
The units are $10^{-12}$.

| Disk and mark | Lower, unit | Upper, unit | Lower, $S_2$ | Upper, $S_2$ |
|---|---:|---:|---:|---:|
| $(9,3),(48,6),(51,5)$ | 1896963 | 8381314 | 201231 | 4427054 |
| $(9,4),(9,5),(48,4),(48,5),(51,4),(51,6)$ | 3576910 | 23795972 | 376225 | 12569155 |

The [program](inside_three.py) computes two polynomial densities
on the inside disk, performs the other three integrations by a beta
average and uses upper and lower inequalities on the remaining eight
logarithmic coordinates. The [receipt](inside_three.json) lists the
relabellings, tests of the original determinant and the numbers of
terms entering each bound.

## The inside disk

Use disk 9. Denote the three original corners by $0,1,2$, the
first interior vertex by $W=6$ and the last three by $3,4,5$.
Ground the inner network on $0,1,W$ and order its nine conductances
as
$$
                 03,\ 04,\ 13,\ 15,\ 34,\ 35,\ 45,\ 46,\ 56 .
$$
Let $M$ be the inner grounded matrix, $U=\det M$, $D$ the
principal minor deleting the marked vertex $j$, and $\sigma=D/U$.
At unit value on $W$ and zero on $0,1$, denote the harmonic value
at $j$ by $p$. Use
$$
 Y=Up,\qquad G=U(g_0+g_1),
$$
where $g_i$ is the effective conductance from $W$ to corner $i$
after eliminating $3,4,5$. Thus $Y$ is an entry of the harmonic
extension multiplied by $U$ and $G$ is obtained from the boundary
current at $W$. All four polynomials $U,D,Y,G$ have square-free
monomials of coefficient one, checked by expansion.

Use $P,Q$ for the following signed homogeneous polynomials. In
the [two marked determinants](marked_blocks.md#the-marked-determinant)
at size three take the target $e_j$ and form $F_0,F_1$. Wedge
each with the six inner force rows, in vertex order with two
coordinates per vertex, and divide by the radial volume form.
The force entry on edge $e$ in a coordinate is the interior
incidence column $c_e$ times the difference of that harmonic
coordinate along $e$, using matching orientations. Use corner
values $(0,0),(1,0),(0,1)$ at $0,1,W$. Multiply the resulting
scalars by $U^3$ to give $P,Q$ respectively. In particular in
the first two slots, selecting $e,f$ in that order, use the
incidence minor with the mark deleted and its cofactor sign,
times
$$
     (c_e^t M^{-1}e_j)(c_f^t M^{-1}e_j),\qquad
                         -c_e^t M^{-1}c_f
$$
respectively. The six force rows become six position rows by an
additional $U^{-2}$. Consequently the two shape densities
including positions are $P/U^5,Q/U^5$ against inner radial volume.

For completeness $P,Q$ have degrees six and seven, respectively.
The only possible denominator before removing the section is a
power of $U$. As in [the four-vertex argument](marked_four.md#a-polynomial-for-each-mark)
the independent diagonal coefficient is one and the inner graph
is connected, giving irreducibility. At its generic zero use the
Schur complement decomposition of $M^{-1}$ into a regular matrix
and a rank-one polar term proportional to $vv^t/U$. Each polar
force row or unpaired slot uses a component of $dM\,v$. A polar
paired slot uses two. Alternation allows at most three, proving
the pole bound. The radial vector annihilates each force row and
the unpaired rows after deletion of the mark. Its contraction
with the paired form vanishes by symmetry. Thus the apparent
section factor cancels by changing section. The degrees follow
from $3\cdot3-1$ minus the number of inverse entries in the
displayed slot factors. The polynomials have integer coefficients
by primitivity.

The script fixes the last length to one and uses all integer
points $1+k_i$ on the other eight with $k_i\ge0,\sum k_i\le7$.
The 6435 values determine both polynomials by multivariate Newton
interpolation, homogenized on restoring the last length. In each
case $P$ has ten negative terms and $Q$ has 204 positive terms.
Reflection interchanges 4 and 5 with simultaneous interchange of
corners 0 and 1.

## A single beta average

Eliminate the inner network and write the three effective
conductances from $W$ towards $0,1,2$ as $Lx,Ly,Lz$ with
$x+y+z=1$. Thus $Lx>g_0,Ly>g_1,Lz>0$. The barycentric
coordinates of $W$ are $x,y,z$. Use the inner last edge to fix
scale. Against inner radial volume and $dx\,dy\,d\log L$, the
signed density before area insertion is
$$
 \frac{p z^3}{4\pi^2\sqrt L\, U^{11/2}}
 \left(\frac{4P}{(\sigma+p^2/L)^2}
            +\frac{2Q}{\sigma+p^2/L}\right).                    \tag{1}
$$
Indeed in the [scale decomposition](marked_blocks.md#separating-all-scales)
the outer target is $p$, its metric is $L$, and the three inner
positions each contribute a factor $z$ by affine extension to
the face $01W$. In the frame with positions held fixed the
two blocks are independent. The outer column $d\log L$ thus
only contributes its single entry $p$, leaving the two inner
determinants above. Equivalently, in (1) of that calculation
all cross pairings vanish, the full determinant is $LU$ and
the inverse quadratic length is $\sigma+p^2/L$. To fix the
constant orientation sign, $L^3 dx\,dy\,d\log L$ is the
absolute volume of the original three outer lengths at fixed
inner lengths. The direct four-vertex numerator at all ones
is positive for each mark and agrees with (1) divided by $L^3$,
including the common determinant and $\pi$ factors. The replay
also compares four other integer samples per mark.

Set
$$
 m=\frac{g_0+g_1}{L},\quad r=\frac{g_0}{g_0+g_1},\quad
 \gamma=\frac{p^2}{\sigma(g_0+g_1)}=\frac{Y^2}{GD}.
$$
At $0<m<1$ the allowed triangle can be written as
$$
  (x,y,z)=m(r,1-r,0)+(1-m)(X_1,X_2,X_3).
$$
The integral of $z^3$ on it is $(1-m)^5/20$. Under this
weight the $X_i$ have Dirichlet parameters $1,1,4$.
Write $V(m)$ for the mean insertion. For the bare period
it is one. If $S$ is the sum of squared areas within the
normalized octahedral disk, the insertion $S_2$ gives
$$
 V(m)=m^2(r^2+(1-r)^2)+m(1-m)/3+(1-m)^2(2+10S)/21 .
$$
Integrating (1) over all three exterior variables now gives
$$
 \frac{\mathrm B(1/2,6)}{40\pi^2}
 \frac{1}{U^5 D^2\sqrt G}\,
 \mathbb E_m\left[
  V(m)\frac{Y}{1+\gamma m}
       \left(QD+\frac{2PU}{1+\gamma m}\right)
 \right],                                                      \tag{2}
$$
where $m$ has beta parameters $1/2,6$ and the beta factor is
$512/693$. All remaining integrals are projective in the nine
inner lengths.

Since $1/7\le S\le1$, the quadratic for $S_2$ gives
$$
  \frac8{49}\le V(m)\le \frac47-\frac{17}{21}m+\frac{26}{21}m^2,
                  \qquad \mathbb E_m V(m)\le\frac{103}{195}.
$$
For the lower endpoint use $r^2+(1-r)^2\ge1/2$, leaving
nonnegative coefficients of $m,m^2$. For the upper mean use
$\mathbb E m=1/13,\mathbb E m^2=1/65$.


## Estimates in eight logarithms

Split $Y(QD+2PU)$ as $A-B$ by taking positive and negative
coefficients separately, so $A,B$ are nonnegative. Let $C=YQD$.
Since $P<0$, the part inside the expectation in (2), without
$V$, lies between
$$
                    \frac{A}{1+\gamma m}-B
             \quad\text{and}\quad C .                          \tag{3}
$$
This avoids a separate large negative estimate on all of $2YPU$.
In estimating positive contributions from $A$, first use the lower
bound on the insertion. The remaining beta average is at least
$(1+\gamma/13)^{-1}$ by convexity. On $B,C$ use the upper
bound for the mean insertion.

Use the [product estimate](elementary_four.md#a-product-of-two-tree-polynomials)
with three polynomials $U,D,G$ of powers $5,2,1/2$. The
Hölder step combines the prefixes of all three. All numerator
powers with one added for logarithmic measure sum to
$12+9=21=5\cdot3+2\cdot2+4/2$. This gives upper bounds on
$B,C$ including absolute convergence. It suffices also for the
separate signed terms in (2), since $-2YPU=C-A+B\le C+B$.
The checked laws have mass sum $15/2$, within the same integer
bounds as in that proof.

Use the Gaussian bound there on each monomial of $A$. For the
extra factor $(1+\gamma/13)^{-1}$, Jensen in the logarithm
permits division of the bound by $1+\mathbb E\gamma/13$ under
the same Gaussian law. Here is an explicit upper estimate of
that mean. Let $b$ be the Gaussian mean in the eight free
logarithms, with covariance $LL^t$. Write $Z(X)$ for evaluation
of a polynomial on the exponentials of $X$, with the last
variable fixed to one. Put
$$
 d=\tfrac12\nabla\log(GD)(b), \qquad
 Y(X)=\sum_c e^{c^tX} .
$$
Convexity gives
$(GD)(X)\ge(GD)(b)\exp(2d^t(X-b))$. The triangle inequality
for the square-integrable random variables
$\exp(c^tX-d^t(X-b))$ gives
$$
 \mathbb E\gamma\ \le\
 \frac{\left(\sum_c\exp(c^t b+\|L^t(c-d)\|^2)\right)^2}
 {(GD)(b)} .
$$
The script evaluates the gradient from positive sums with Arb,
using exactly the dyadic parameters in the Gaussian test.
No derivative estimates from the numerical optimization enter.

The three bounds in (3) in units $10^{-12}$, already including
the common beta factor and the two powers of $\pi$ in (2), are

| Mark | Lower on $A/(1+\gamma/13)$ | Upper on $B$ | Upper on $C$ |
|---|---:|---:|---:|
| 3 | 2194207 | 297244 | 8381314 |
| 4 or 5 | 4146209 | 569299 | 23795972 |

For $S_2$ multiply the first column of bounds by $8/49$ and
each of the other two by $103/195$. Rounding each product
outward before taking differences gives the stated intervals.
For example the first lower endpoint is
$\lfloor 8\cdot2194207/49\rfloor-\lceil103\cdot297244/195\rceil=201231$.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B inside_three.py | cmp - inside_three.json
~~~
