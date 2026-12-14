# A prism reduction at six loops

The sixth rank power on core **59** of
[the undeformed paired detector](periods.md#1-combined-answer) has a
face with six monomials. Its complete contribution, including
the four position and fourteen projective length integrations,
is $-I$ where
$$
 I=\frac{3723302687189220221}{36785255928220800000000}
             -\frac{39603745171}{3861725868000000}\pi^2 .
$$
The [exact computation](prism.py) gives
$$
  868849394155757223480717560<10^{40}I
               <868849394155757223480717561.
$$
The same six monomials in the single graph and word producing
them contribute $-188 I,-9 I,-I$ at the three respective rank
powers. The sixth-power assertion combines **all** words.
This concerns one numerator face. Deduct these terms when using
the table with the complete initialized formula.

## The initial face and two stars

Maximize the sum of the ordinary exponents at indices
$0,1,6,7,12,14$. The [minimum cost expansion](stars.md#1-exponents-and-signs)
with weight minus one at the six indices and zero elsewhere
gives degree at most 27 on fourteen of the fifteen words with
nonzero sixth weight. On graph 3691, word $0312$, degree 28
is reached. Summing the 32 tied partitions and dividing by the
initial determinant factors gives the following part of the
position polynomial, before the [color weights](smaller.jsonl)
$(-188,-9,-1)$,
$$
 \frac{T_0^6 T_1^4 T_6^4 T_7^6 T_{12}^4 T_{14}^4}{28800}
                       (T_3+T_5+T_{10})^2 .
$$
The fifteen links of a planar dual, in the original order, are
$$
 02,01,12,34,13,14,46,26,24,25,35,23,56,45,03 .
$$
Their 1,488 spanning trees are the original cotrees one for one.

Write $a_i$ for the ordinary powers incremented by one,
$q=15/2$ and $D=15$. For each monomial
[remove the two stars](stars.md#3-elimination-of-a-triangle-and-the-value-of-i_4)
at 0 and 6. Both sums of incident powers are 17. In general a
power $m$ of the three-term quadratic in that rule gives splits
$(j,k,l)$ with entries between zero and $m$, sum $2m$ and
multiplicity $m!/((m-j)!(m-k)!(m-l)!)$. Here use two splits
$(j,k,l),(p,r,h)$ at $m=2$. Denote the remaining link powers
by $b$. In the following order they are
$$
\begin{array}{c|ccccccccc}
e&12&13&23&24&25&45&14&34&35\\ \hline
b_e&7/2+j&3/2+k&7/2+l&7/2+p&7/2+r&3/2+h&a_5&a_3&a_{10}.
\end{array}
$$
In addition to the two multiplicities keep
$\prod_e(b_e-1)^{-1}$ on the first six links, the beta factors
from merging with powers one.

## Change which vertex is at infinity

For powers $b$ on a network write $F(b)$ for the integral
of its tree determinant to power $-q$ times the conductances
to powers $b$ with projective logarithmic measure. In
[Gaussian position variables](../cartan/riesz_mesh.md#proof-of-the-two-bounds)
pin 2 at zero and 1 at a unit vector. The multiplier outside
the position integral is $\prod_e\Gamma(b_e)/\Gamma(q)$.
Invert all three free points by $x\mapsto x/|x|^2$.
The absolute volume factor is $|x|^{-2D}$ at each free point.
A squared distance between inverted points becomes the original
squared distance divided by the two squared norms. This applies
also when one endpoint is the fixed unit vector.
Thus the origin is now labelled 0 and the new graph has all
links away from 2 unchanged, with
$$
 c_{ij}=b_{ij}\quad(2\notin\{i,j\}),\qquad
 c_{0i}=D-\sum_{j}b_{ij},\qquad i=1,3,4,5 .
$$
The value assigned to the fixed unit length enforces
$\sum c_e=\sum b_e=4q$ and leaves the position integral unchanged.
Consequently
$$
 F(b)=\frac{\prod_e\Gamma(b_e)}{\prod_e\Gamma(c_e)}F(c).
$$
All the $c_e$ are strictly between zero and $q$, checked on
every split. This inversion changes the available stars.

## The dual prism

The six triangular faces on vertices $0,1,3,4,5$ missing link 15
are
$$
 A=130,\quad B=140,\quad E=540,\quad L=530,\quad M=534,\quad C=134.
$$
Put one vertex in each face, connecting two when they share a link.
The resulting dual graph is a triangular prism. The complement of
each tree of one graph is a tree of the other, also checked on all
$\binom94$ subsets. Invert the conductances. The logarithmic
Jacobian has magnitude one and the determinant acquires the inverse
product of all links. Thus the prism has powers $q-c_e$ and the
integral remains $F(c)$, without any gamma multiplier.

The star at $C$ on links corresponding to $13,14,34$ has sum
$D+m$ with
$$
             m=q-c_{13}-c_{14}-c_{34}\in\{0,1,2,3,4\}.
$$
Remove this star with a **fresh** split $(j,k,l)$ of $m$.
The new link $AB$ merges with the old one, giving
$\mathrm B(q-c_{01},c_{34}+j)$ in addition to the split multiplicity.
The resulting wheel in rim order $A,B,E,L$ has powers
$$
 \begin{aligned}
 \beta&=(q-c_{01}+c_{34}+j,\ q-c_{04},\ q-c_{05},\ q-c_{03}),\\
 \gamma&=(c_{14}+k,\ c_{13}+l,\ q-c_{45},\ q-c_{35})
 \end{aligned}
$$
on the rim and the four spokes to $M$, respectively. The powers
on the rim are positive half-integers and at most $11/2$.
The [receipt](prism.json) has respectively $54,216,360,240,90$
terms at the five values of $m$, or 960 in all and 492
distinct pairs $(\beta,\gamma)$.

## Last angular and radial integrations

Apply the [mixed radial sums](mixed_wheel.md#radial-sums-with-two-pole-lattices)
with no diagonal. Use $D_i=13/2-\beta_i$. The factor outside
the series on this last network is
$$
                \prod_i\Gamma(\gamma_i)\prod_i D_i! .
$$
Indeed the four angular denominators $\Gamma(\beta_i)$ cancel
the four rim gamma factors in the position formula. The
ratio of gamma products from inversion contains six half-integer
arguments above and two below, contributing $\pi^2$.
The spoke product contributes one more $\pi$, exactly cancelling
the detector factor $\pi^{-3}$. All beta factors above are rational.

Every doubled radial cut margin is at least four. The angular
bound $O(s^{6-2\sum D_i})$ for $s=n+13/2$ is summable since
$\sum D_i\ge4$. All positive changes of variables above may first
be made for extended nonnegative integrals, and this last check
then proves finiteness. The largest gap of opposite rescaled radial
nodes is six. The computed rational functions are even after
inserting the degree multiplicity and have degree at most $-2$.
All poles are at half-integers or integers in $[-6,6]$ with
orders at most three. Keep the finite initial corrections on the
two lattices, cancel the odd-order tails in opposite pairs, and
use $\pi^2/6$ and $\pi^2/2$ for the remaining double-pole sums.
This gives the stated rational combination, with the sign checked
by the alternating arctangent bounds of [leading.py](leading.py).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B prism.py | cmp - prism.json
~~~

[Independent chamber check](../../../../notes/reviews/2026-12-14-prism-wheel.md)
