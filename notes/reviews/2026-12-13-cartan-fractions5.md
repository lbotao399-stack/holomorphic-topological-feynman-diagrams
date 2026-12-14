# Five-loop marking fractions and the singular corner

This is a check of the [five-loop integration](../../explore/five-d-cs-costello/order-six/cartan/fractions5.md)
on the [triangle output](../../explore/five-d-cs-costello/order-six/cartan/star.md).
It includes an independent formula for all moments on a rectangle
with one corner on the singular ellipse.

## Signed forms and the quotient graphs

Suppressing the three two-valent marks on each of the 62 graphs
gives four simple cubic cores on eight vertices with multiplicities
$8,13,19,22$. The marks always lie on distinct core edges.
The [replay](2026-12-13-cartan-fractions5.py) checks this by vertex
individualization and neighbor refinement. It finds 149 marked and
389 unmarked inner triangles. Of the latter, 143, 202 and 44 meet
zero, one and two marked edges, respectively. Of the 156 terms from
the triangle through the root, 44 have the singular corner.

For each quotient use the original 15 edges and the two canonical
source currents. At fractions $1/2,1/3,1/5$ and ordered totals
$T_i=30i(i+3)$ for $1\le i\le12$, the replay checks every harmonic
current against a fresh spanning tree solution modulo $1000000007$.
Then evaluate the five signed Pfaffian minors times the two current
blocks with the [direct exterior-product routine](2026-12-13-cartan-star.py).
Denote these scalar coefficients in positive radial orientation
by $L_j$, omitting the common square root of the metric determinant.
For each of the 62 records the comparison to the polynomial in the
implementation gives
$$
 T_{12}\det(G)^2\left(\prod_{i\text{ marked}}T_i\right)L_j
  =\operatorname{sgn}(\mathrm{order})\,\mathrm{products}_j.
$$
Here $G$ is the cycle metric and the sign permutes the original
segments into one initial segment per core edge followed by the
three second segments in mark order. The product of totals is the
absolute splitting Jacobian. The factor $T_{12}$ changes the
radial coefficient to the chart holding this last total fixed.

## Independent averaging of the winning flag

For fixed cone variables put $a_i=T_i x_i$, $c=\min_i a_i$ and
write $l$ for its minimizing index. For each affected flag $i$ let
$r_i$ have density $b_i r_i^{b_i-1}$ on the unit interval,
where $b_i$ is one more than the exponent of that fraction.
Other flags have $r_i=1$. To integrate ordinary monomials divide
all expectations by the product of the $b_i$. In this paragraph
$S$ ranges over subsets of the affected flags and
$b(S)=\sum_{j\in S}b_j$.

The contribution of a particular affected flag $i$ to the expected
square root of $\min_j a_jr_j$ follows by conditioning on the
value $t=a_i r_i$. The other affected flags exceed it with
probability $\prod_{j\ne i}(1-(t/a_j)^{b_j})$, taking only
affected indices. Integration from zero to $c$ gives
$$
 \sqrt c\sum_{S\ni i}
 \frac{2b_i(-1)^{|S|-1}}{1+2b(S)}
  \prod_{j\in S}(c/a_j)^{b_j}.
$$
An unaffected flag contributes only if it is $l$, in which case
its contribution is $\sqrt c\prod_j(1-(c/a_j)^{b_j})$.
This formula uses the identity of the minimizing flag directly.
The replay checks agreement with the differentiated minimum
formula for 4,221 coefficient occurrences, grouping the identical
terms with and without $l$ when $l$ is affected.

For positive $A,B$ let $I_{m,n,p}$ be the integral on
$s>A,t>B$ of $s^{-2m}t^{-2n}(1+s^2+t^2)^{-p}$. On sector $l$
one obtains these quadrants by putting
$x_j=x_l s^2,x_k=x_l t^2$ for the other two flags. The Jacobian
is $4x_l^2st$. The remaining exponential integral in $x_l$ has
power one, so $p=2$. Using either order to remove the two inverse
powers gives identical formal coefficients in 196 tests at
$A=3/5,B=5/7$. A further check for $p>2$ uses the divergence of
$(s,t)s^{-2m}t^{-2n}(1+s^2+t^2)^{1-p}$. It gives
$$
 (2p-2)I_{m,n,p}=(2p+2m+2n-4)I_{m,n,p-1}
 - A^{1-2m}\int_B^\infty\frac{t^{-2n}\,dt}{(1+A^2+t^2)^{p-1}}
 - B^{1-2n}\int_A^\infty\frac{s^{-2m}\,ds}{(1+B^2+s^2)^{p-1}} .
$$
The circular boundary contributes $\pi/2$ at $m=n=0,p=2$.
The replay also tests the actual marked and unmarked operators in
477 cases, including reversal of each affected fraction.

## A sphere calculation for a singular corner

For $a=3/5$, $b=4/5$ take the rectangle $[0,a]\times[0,b]$ and
$R=1-x^2-y^2$. Write $I_{mn},J_{mn}$ for the integrals of
$x^m y^n$ times $1/\sqrt R,\sqrt R$ respectively. The first
measure is surface area on the positive part of the unit sphere
since the third coordinate is $\sqrt R$. The two caps cut off by
$x>a$ and $y>b$ are disjoint because $a^2+b^2=1$. Consequently,
putting
$$
 C_n=\int_0^{\pi/2}\cos^n\theta\,d\theta,\qquad
 T_{mn}(h)=\int_h^1 x^m(1-x^2)^{n/2}\,dx ,
$$
one has
$$
 I_{mn}=C_n(T_{mn}(0)-T_{mn}(a))-C_mT_{nm}(b),\qquad
 J_{mn}=I_{mn}-I_{m+2,n}-I_{m,n+2}.
$$
This gives $I_{00}=\pi(a+b-1)/2=\pi/5$. The boundary primitive
gives the same answer since its two nonzero edge contributions
sum to $7\pi/10-2\arctan(1/3)-2\arctan(1/2)=\pi/5$.

The replay integrates the cap polynomials by parts with the two
angles $\pi$ and $\arcsin(3/5)$ kept formal. For example
$$
 (m+n+1)T_{mn}(h)=h^{m-1}(1-h^2)^{1+n/2}
                  +(m-1)T_{m-2,n}(h)
$$
for $m\ge1$, omitting the last term for $m=1$. All 45 moments
through degree eight agree exactly with the boundary recursions
for both weights. In the unit square the actual quadratic is
$1-9x^2/25-16y^2/25$ and the inverse-square-root moments acquire
the factor $a^{-m-1}b^{-n-1}$.

For general terminal pairs a fixed routing has energy affine in
the two fractions. Its cycle voltage is affine too, and the metric
is constant. Minimization subtracts the squared voltage in the
inverse metric. Thus the negative Hessian is twice the Gram matrix
of the two voltage derivatives in that metric. Each derivative is
a nonzero length times the corresponding cycle column up to sign.
The replay verifies column independence for every such pair and
checks the resulting quadratic on a nine-point grid per term.
At a zero corner the positive resistance on either incident
open edge and concavity give an integrable singularity.

## Replay

From the repository root use the output of the triangle calculation.

~~~sh
python3 -B explore/five-d-cs-costello/order-six/cartan/star.py --rows /tmp/star.jsonl >/dev/null
python3 -B notes/reviews/2026-12-13-cartan-fractions5.py /tmp/star.jsonl | cmp - notes/reviews/2026-12-13-cartan-fractions5.json
~~~

The [receipt](2026-12-13-cartan-fractions5.json) uses
$\,\mathrm{angle}=\arcsin(3/5)$. In addition to the formal
identities, the replay tests the implemented elementary functions
against the independent formulas by interval overlap with at least
240 bits of relative accuracy. These are consistency checks on the
implementation. They do not evaluate the outer core integrals.

As a separate rank test the replay uses only the entry floors in
[the integration receipt](../../explore/five-d-cs-costello/order-six/cartan/fractions5.json).
For a tested minor of order $d$, multiply every entry by $10^{35}$.
Each now lies between its recorded floor and the next integer.
The determinant is affine in each entry separately, so the $2^{d^2}$
corners bound its full range. The triples under 'determinants' give
$d$ and the two bounding integers for $10^{35d}$ times the determinant.
All four intervals exclude zero, certifying lower ranks $2,3,2,3$
from the entry bounds alone.
