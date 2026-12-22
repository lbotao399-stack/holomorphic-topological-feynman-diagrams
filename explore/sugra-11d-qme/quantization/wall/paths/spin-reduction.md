# Reduction of the marked wall insertion

Let $P$ be a transport-closed polynomial of total degree twenty in the positive vector jets and the jets of two free currents $D,C_4$. These are represented in formal skew matrices by the prescribed two-form and the polarized vector trace on four exterior first derivatives of the odd gauge field. The count of derivatives is $40+h$ in vector degree $h$. Use the [two-spinor differential and contact](spin-contact.md).

Suppose every monomial of $P$ contains $C_4$, and let $Z$ be a formal two-spinor cochain of total degree twenty for which
$$
                  d_S Z+\beta P=0\pmod{f\ge7},\qquad f=m-l .       \tag{1}
$$
It suffices to impose (1) through five vectors. Then
$$
                          [\pi_9 T(P,Z)]=0                        \tag{2}
$$
in the formal skew complex through five vectors, modulo cochains with more vectors. This assertion concerns the formal Clifford lift in (1). It is important to deal with any obstruction to that lift separately.

## The pure terms

At vector degree $h$, with $s$ two-forms and $r$ four-forms,
$$
                             h+2s+4r=20 .
$$
The case $h=0$ is zero by [volume-preserving Darboux coordinates and the strip count](cartan.md#no-vector-arguments). The case $h=2,r=1,s=7$ can be removed by a transport boundary by the [closed four-form calculation](marked-scaling.md). Change the pair together by $(dP',\beta P')$ with $P'$ its primitive, choosing the sign to subtract the term. This changes the projected contact by a boundary by [the formal identity](spin-contact.md). Thus $s+r\le7$ on the remaining monomials.

The tree insertions in $P$ retain at least one whole cyclic degree-four factor. The loop with internal skew matrices differentiates two gauge slots and contracts them around a string of adjoint skew actions and scalar transports. It increases the trace count by at most one. In double index notation each commutator acts on one of the two index lines, and the skew propagator identifies the two lines in either order. Cutting a single cycle twice leaves two segments, which can give at most two cycles. Cutting two cycles once each joins them. Empty segments that yield an index dimension do not count as traces. Thus $\pi_9T(P,0)=0$ on these remaining monomials.

For the spinor bracket source complete every $D$ to the metric current of the skew and spinor fields. Write $Z_D$ for the part quadratic in the spinors so obtained in $P$. The metric identity $d_g D_{\rm full}=0$ uses only cyclicity of the cubic metric tensor, and the completed current transforms by transport. Consequently
$$
                      d_S Z_D+\beta_D P=0
$$
where $\beta_D$ acts on the two-form factors. All terms of $Z_D$ retain a four-form trace, so $\pi_9 T(0,Z_D)=0$. Put $Z'=Z-Z_D$. Its only source is $-\beta_4 P$, with the spinor bracket substituted into $C_4$.

This source has no derivatives on the spinors. Indeed the variation of the fourth trace under a variation $\delta A$ is
$$
           4\partial\,\operatorname{tr}\big(\delta A(\partial A)^3\big).
$$
Move all outer derivatives onto the coefficient before setting $\delta A$ equal to the spinor bracket. This gives the three-letter path with two exterior Clifford ends, and closed currents with their derivatives as spectators. The three-letter path has covariant exterior rank three on the spatial indices. This calculation does not require testing an Euler derivative on unconstrained values of a closed four-form.

## The two filtrations

Use the [formal coefficient modules](clifford.md) and $L=2a+m+l$, with $a$ counting closed traces. Both $f\ge7$ and $L<13$ define subcomplexes. For $L$ the only issue is a positive gauge derivative acting on the differentiated spinor. A term lowering $l$ by $k\ge1$ can add two Clifford ends, keep their number, or contract two ends. It creates an additional cycle only in the last case and then creates at most one. Hence the change in $L$ is at most $1-k$. Transpose respects both filtrations since it can only lower the differential order. Thus the two projections can also be used on skew-adjoint operators.

Work first in the quotient by $L<13$. We claim
$$
               H^{21}\big((f\ge7)/(f\ge7,\ L<13),d_S\big)=0        \tag{3}
$$
at this derivative weight, also through five vectors. Consider the associated graded in spinor order $l$ and take the gauge differential first. In the associated graded it is just the gauge differential on the skew arguments. The spectator spinor momentum has type $\operatorname{Sym}^l E$ for the five first-jet directions $E$. There is no more translation quotient, since the first spinor momentum has already been eliminated.

A free path has its two ends alternated in the Clifford exterior power. The [open cobar calculation](README.md#the-open-paths) therefore retains only odd lengths, with exterior jet words of lengths one, three and five. The sign on reversal is $(-1)^k$ for length $k$ before the exterior projection on ends. All three resulting path variables are odd, and permutation of paths in the exterior ends has even sign. Denote their numbers by $x,b,c$. There can be at most $5,10,1$ respectively. As before a closed trace retains only the jets of $D$ and $C_4$, with counts $s,r$. For total degree $t$ the necessary conditions are
$$
 \begin{aligned}
 t&=2+h+x+3b+5c+2s+4r, & m&=x+b+c,\\
 a&=s+r, & m-l&\ \text{odd}.
 \end{aligned}
$$
At the point use the closed four-form representation of every vector. The required spatial rectangle has width $8+h$ and height five. Before adding the $s+r+h+\mathbf 1_{l>0}$ horizontal derivative strips the width is bounded by
$$
                   \mathbf 1_{x>0}+b+c+s+r+h .
$$
Indeed the singletons together form one exterior column. With fewer than five horizontal strips the initial width must already reach $8+h$.

At $t=21$, $L\ge13$ and $m-l\ge7$ this leaves just
$$
               (h,m,l,x,b,c,s,r)=(2,7,0,5,2,0,3,0).
$$
The [enumeration](spin-count.py) uses just these inequalities. The vector action in the associated graded on this term is the point action on
$$
       \Lambda^5 E\otimes\Lambda^2(\Lambda^3 E)
$$
and three copies of the closed two-form. The point cohomology in degree two is zero by [combined scaling](marked-scaling.md). The first-jet path and current representatives intertwine this action. Taking the vector differential after the gauge calculation therefore proves (3), with the outgoing vector test at degree three still present. All filtrations in this argument are finite at fixed derivative weight.

By (3) the error $d_S Z'+\beta_4 P$ in (1) can be removed in the quotient by $L<13$ by subtracting a cochain in $f\ge7$. Indeed the error is $d_S$-closed, as follows from the zero-order identities and the completed two-form calculation. Such a subtraction gives zero contact. We now use the equation with just the $L$ truncation, including the original $\beta_4 P$ on its right.

## Removing the spinor derivatives

In this quotient the subcomplex represented by the closed currents and the fully exterior three- and five-letter paths at $l=0$, with no singletons, computes the cohomology of $d_S$. Its differential is just vector transport. The paths are represented by exterior products of first derivatives of the skew gauge field with their endpoints in the Clifford exterior product. They have zero positive gauge differential, and transport on these first jets at a point uses only the Jacobian. At order zero on the spinor the undifferentiated gauge actions cancel by covariance.

To prove the comparison filter by $l$ and take gauge cohomology before vector cohomology. In the gauge calculation the order-preserving part gives the above exterior words and cycles. The part lowering $l$ by one acts on the symbol by a first-jet Clifford multiplication and a momentum derivative. Filter this first differential in turn by $m+l$ so the part preserving it acts first. That part is exterior multiplication by a new single-letter path and differentiation in the corresponding spinor momentum, namely
$$
                     x_i\,\frac{\partial}{\partial\zeta_i}
$$
in coordinates on the symbol algebra, up to a common nonzero scalar from the spin representation. Here $x_i$ is the first-jet singleton and the derivative pairs the same spatial direction of $\zeta$. Indeed this is the component of Clifford multiplication with both new ends free. Every contraction decreases $m+l$. The leading differential preserves $L$ and $m-l$ modulo two. The reverse replacement of a singleton by a momentum anticommutes with this operator to the sum of momentum and singleton degrees. Division by this sum in positive degree contracts those terms, preserving $L$ and the transpose condition.

All survivors have $l=x=0$. Each has an actual gauge cocycle representative of the indicated type, so the remaining gauge differentials vanish. The inclusion commutes with vector transport. Filtering by vector count then gives the total comparison. Equivalently the quotient by this subcomplex is acyclic, also modulo cochains with more than five vectors. This last formulation applies to the inhomogeneous equation, since $\beta_4 P$ is in the subcomplex. By subtracting a $d_S$-boundary, $Z'$ can therefore be taken in the indicated representatives modulo $L<13$. By (1) of the [contact calculation](spin-contact.md) and the trace bound this changes (2) only by a boundary.

## The four possibilities

At $t=20$, $L\ge13$, $l=x=0$ the [same count](spin-count.log) gives

| $h$ | $b$ | $c$ | $s$ | $r$ |
|---:|---:|---:|---:|---:|
| 1 | 0 | 1 | 6 | 0 |
| 1 | 1 | 0 | 5 | 1 |
| 1 | 1 | 0 | 7 | 0 |
| 3 | 1 | 0 | 6 | 0 |

The second row retains a degree-four cycle. The first and last rows have six two-forms and one path, so are killed by the [single additional matrix test](spin-contact.md#projection-to-nine-degree-two-factors). In the third row the source could only come from $h=2,s=7,r=1$ in $P$. That term has already been removed. Hence the remaining coefficient is closed under vector transport with one exterior triple and seven copies of $D$ at a point. Its degree-one group vanishes by [the point assertion](marked-scaling.md). A final boundary removes that coefficient. This proves (2).
