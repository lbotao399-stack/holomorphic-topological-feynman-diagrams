# Twelve integrations using a direct edge between two terminals

On cores **50, 56, 59**, all eight [six-loop sums](fold.md)
have **two-dimensional formulas**. These cores have an edge
joining two of the three exterior terminals. Removing it and
two pendant lengths leaves a six-edge network. An exact division
of the domain makes one ratio integration in that network
independent of a ratio integration at the original triangle.

## The graph and the three lengths

Use original vertex numbers. Delete the triangle in the table
and the three edges from it to the exterior terminals, as in
the [triangle rule](six_lengths.md). In the displayed order
of exterior terminals the direct edge of length $w$ joins the
first two. Removing it leaves two pendant edges of lengths $p,q$,
from these terminals to the first two vertices in the next
column. Removing those gives the indicated six-edge network.

| Core | Triangle | Exterior terminals | Six-edge terminals | Six-edge network |
|---:|---|---|---|---|
| 50 | $2,5,6$ | $3,4,9$ | $8,7,9$ | two stars centred at $0,1$ |
| 56 | $0,7,8$ | $1,9,3$ | $6,2,3$ | core 3 in order $(6,3,2,4,5)$ |
| 59 | $0,7,8$ | $1,9,3$ | $6,2,3$ | core 3 in order $(6,2,3,4,5)$ |

The last two lists are the images of vertices $(0,3,7,5,2)$ in
[the shared-conductance network](nine5.md#core-3-one-shared-conductance).
The first three entries of each list give the images of its three
terminals. They need not be in the order of the fourth column.

Use equivalent star arms $(A,B,1)$ in the order of the six-edge
terminals. The last arm is fixed by homogeneity, with radial
factor one. Let $U_2$ be the six-edge cycle determinant, and
write $a=A+p,\ b=B+q,\ S=a+b+w$. The pendants add to the
corresponding arms. Adding the direct edge then gives the
exterior response arms
$$
           (xL,yL,L)=\left(\frac{aw}S,\frac{bw}S,1+\frac{ab}S\right).
$$
This is the same triangle exchange as in the
[parallel network](parallel.md#scale-at-fixed-terminal-response).
Put
$$
          D=xy+x+y,\qquad Q=DL-x-y .
$$
Then
$$
 a=Q/y,\qquad b=Q/x,\qquad w=LQ/(L-1),\qquad
 S=\frac{Q^2}{xy(L-1)} .
$$
The absolute Jacobian of $p,q,w$ with respect to $x,y,L$ is
$LQ^3/(x^2 y^2 (L-1)^2)$. These are positive bijective coordinates
on the domain
$$
           x,y>0,\qquad
           L>\frac{x+y+\max(xy,Ay,Bx)}{D}.
 \tag{1}
$$

The nine-edge exterior cycle determinant is $U_2 S$. Indeed
the pendants add no cycle. In the extra cycle formed with
the direct edge, the minimum energy of the unit through current
is $S$. This gives the last pivot after the two network cycles.
Let the six lengths at the original triangle be $L$ times a
six-tuple $Z$. The full determinant becomes
$$
                   U=U_2 S\,L^3 M(Z;x,y,1)
$$
where $M$ is the normalized triangle determinant at the indicated
star arms. Equivalently form a tetrahedron by adding the three
arms to the outgoing lengths in $Z$ and joining their ends.
The power three is its cycle number. This follows by minimizing
over exterior cycles as in the [response proof](fiber.md#the-second-star).
The six length differentials contribute $L^6$.

## The scale integral

Use the [sharp numerator](poles.md) $P$ over $U^{15/2}$, including
the ordered positions. We suppress the measure in the six-edge
network and the variables $Z$. With $x,y,L$ included the density
has coefficient
$$
 \frac{P(LZ,a-A,b-B,w,\ldots)}{U_2^{15/2} M^{15/2}}\,
       (xy)^{11/2}\frac{L^{-31/2}(L-1)^{11/2}}{Q^{12}} .
 \tag{2}
$$
Count degree $i$ in the triangle lengths and, after expanding
the two pendant differences, total degree $d$ in $a,b,w$ with
degree $j$ in $w$. One has
$$
       i+d\le20,\qquad 0\le j\le\min(6,d).
$$
Indeed simultaneous scaling to infinity of the nine original
lengths in question has determinant degree four, by the above
pivots with the six-edge data fixed. On an open cone of positive
ratios the leading determinant is positive. A numerator of
highest degree at least 21 would give a divergent radial
integral on an open cone by the nine-variable measure and the
denominator degree 30. The individual bound follows by scaling
$w$ alone. Expanding the differences can only lower the total
degree. There are 1,211 triples in these bounds.

Write $r=\sqrt{(L-1)/L}$. Besides factors independent of $r$,
the scale differential for each triple is
$$
 \boxed{\displaystyle
 2r^{12-2j}(1-r^2)^{20-i-d}
       \big[xy+(x+y)r^2\big]^{d-12}\,dr.}
 \tag{3}
$$
Indeed $Q=[xy+(x+y)r^2]/(1-r^2)$ and $w=Q/r^2$.
The upper endpoint is one, and if $m=\max(xy,Ay,Bx)$
the lower endpoint is
$$
                    r_0=\sqrt{\frac{m-xy}{x+y+m}}.
$$
These are even rational differentials regular on the closed
interval. Each integral is algebraic plus algebraic multiples
of arctangents with algebraic arguments, by ordinary partial
fractions at the single conjugate pair of poles. In particular
the scale integral only sees the larger of the two pendant
bounds.

## Two separate ratio integrations

Use all three open sectors of (1). Their shared boundaries have
measure zero.

| Largest term | Fixed ratios | Triangle ratio range | Network ratio range | Factor in $dx\,dy$ |
|---|---|---|---|---|
| $xy$ | $A,y$ | $A<x<\infty$ | $0<B<y$ | $1$ |
| $Ay$ | $A,k=y/x$ | $0<x<A$ | $0<B<Ak$ | $x$ |
| $Bx$ | $B,k=x/y$ | $0<y<B$ | $0<A<Bk$ | $y$ |

Here the last column gives the factor relative to the two chosen
shape coordinates. For example $dx\,dy=x\,dx\,dk$ in the
second sector. In that sector $r_0^2=k(A-x)/(1+k+Ak)$.
In the first sector $r_0=0$. In each sector the limits in
the two middle integration columns are independent, and
**the scale integral does not depend on the integrated network
ratio**.

The polynomial factors after (3) separate into a finite sum of
products in the two columns. Use the following operations on
each side.

* For the six-edge network take the three split integrations
  and then the ratio in the table. The terminal conductances
  in order of opposite terminals are $(A,B,1)/E$ with
  $E=AB+A+B$. Include the Jacobian $E^{-3}$ from arms to
  conductances, and the tree factor $(1/E)^{-15/2}$ in $U_2^{-15/2}$.
  Use [conjugate-pole transport](conjugate.md#two-star-transport)
  on core 50 and [shared-conductance transport](ten5.md#exterior-integrals-depend-on-the-star-by-conic-transport)
  with no marked root on cores 56 and 59. Both give at most
  three successive meromorphic differentials in any one moving
  terminal ratio. Integrating that ratio gives at most four.
* For the original triangle use the [six-length integration](six_lengths.md)
  and the [residue cancellation](periods.md#which-logarithms-survive).
  The resulting words after the common $\pi$ have length at most
  two on rational curves. With $x,y$ varying as in the table,
  their letters and endpoints are algebraic in a single parameter.
  Apply the [moving-letter rule](triangle5.md#last-two-integrations-and-endpoint-constants)
  to get at most two successive meromorphic differentials in
  that parameter. The scale arctangents add at most one by
  interleaving, and the final ratio integration adds one more.

These are products of two independent answers with at most four
successive differentials each. Initial values are those of the
respective transport rules. The dimensions removed are six at
the first triangle, three on the six-edge network, one scale
and two ratios.

For convergence, one may first separate the original numerator
into monomials. To see this, fix an original network length as
temporary scale. Dilate the other positive lengths independently
by factors in $[1,2]$. The determinant changes by bounded factors
by its positive polynomial expansion, so each dilated numerator
is absolutely integrable over the original denominator by change
of variables. Interpolation in the dilation parameters at a
finite grid gives every monomial, with the power of the omitted
length fixed by homogeneity. One can now return to unit terminal
arm. At fixed positive responses the integrals over $Z$ and the
three network splits exist separately almost everywhere by
positivity and Fubini. The pendant expansions are finite sums.
If separate terms need regularization at an outer ratio endpoint,
first truncate both ratio intervals in the table independently
on compact subintervals. Integrate there by the two rules, then
use the [common endpoint prescription](ninth.md#paths-convergence-and-checks)
for one ratio at a time after restoring the coefficients.
Fractional powers and logarithms suffice on the finite covers.
The combined limits exist almost everywhere by the original
absolute convergence. No independence of the resulting numbers
is asserted.

## Three positive twelve-variable tests

Use the first sector with $A=y=1$, hence $x>1$, $0<B<1$ and
$E=1+2B$. The following scalar controls specify the factors in
the new coordinates. They test the combined integrations without
assigning a value to any physical sum.

In (2) take the scale multiplier $L^{14}Q^{12}/(L-1)^6$,
which gives the $(i,d,j)=(8,12,6)$ moment in (3) and hence
the factor 2. Take the additional multiplier $x^{-6}$, leaving
$x^{-1/2}$ from $(xy)^{11/2}$. For the normalized triangle
density take the [mixed derivative control](fiber.md#an-eight-variable-scalar-control)
with exterior determinant one and response $(x,1,1)$. Thus
the six-variable integral is
$$
 \frac{4\pi}3\left[
   \sqrt2\,\operatorname{artanh}\frac1{\sqrt{2(x+1)}}
                            -\frac1{\sqrt{x+1}}\right].
$$
With the factor $x^{-1/2}$ the integral on $x>1$ equals
$8\pi J/3$, where
$$
 J=1-\frac{\pi}{4}+\arctan(1/\sqrt2)-\frac{\sqrt2}{2}\log 3 .
$$
Indeed put $x=u^2$, write $f(u)$ for the bracket and
$t=u/\sqrt{1+u^2}$. A primitive of $f$ is
$u f+t-\arctan t$, with $u f$ vanishing at infinity by the
series at zero of the inverse hyperbolic tangent.

For the network, keep the Jacobian and tree factors $E^{9/2}$
outside the three split variables. On 50 use the positive
[parallel test](conjugate.md#two-positive-controls) with
$(H,G,K)=(1,1,B)/E$, whose three integrals give
$\pi/(2\sqrt B)$. Include $E^{-5}$. For 56 and 59 use
the [shared-conductance test](ten5.md#positive-ten-dimensional-control)
in the corresponding network, giving $\pi C^2\sqrt{D/u}/8$
in its conductance notation. Include $E^{-3}$ on these two.
Here $(D,C,u)=(B,1,1)/E$ on 56 and $(1,B,1)/E$ on 59.
Consequently the three remaining densities in $B$, with $\pi$
taken out, are
$$
       \frac{1}{2\sqrt{BE}},\qquad
       \frac18\sqrt{\frac B E},\qquad
       \frac{B^2}{8\sqrt E} .
$$
Putting $R=\operatorname{arsinh}\sqrt2/\sqrt2$, the three full
twelve-variable answers in core order $50,56,59$ are
$$
 \boxed{\displaystyle
       \frac{16\pi^2}{3}J
       \left(R,\frac{\sqrt3-R}{16},\frac{\sqrt3}{40}-\frac1{60}\right).}
$$

The [replay](direct.py) verifies the graph identifications and
the scale substitution, enumerates 1,599, 1,463 and 1,488
spanning trees respectively, and checks the determinant
factorization at all 64 multilinear triangle nodes on nine
settings per core. It recovers each response by grounding,
tests the inverse and differentiates the four final scalar
primitives. See the [receipt](direct.json).

~~~sh
python3 -B direct.py | cmp - direct.json
~~~
