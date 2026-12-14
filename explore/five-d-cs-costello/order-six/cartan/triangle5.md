# Six length integrations with one marked square root

On the two triangular five-loop cores, **all 87 terms** of the
[marked calculation](fold.md#five-loops-with-a-distinguished-square-root)
admit five-dimensional formulas. Use its isomorphisms, including
the special choice on core zero, and keep its normalization. Here
are the six integrated edges, in order and indexed from zero.

| Core | Edges | Exterior root | Outgoing root | Opposite root | Scalar sums |
|---:|---|---:|---:|---:|---:|
| 0 | 6, 7, 8, 9, 10, 11 | 14 | 5 | 10 | 2 |
| 3 | 4, 3, 5, 11, 1, 9 | 54 | 4 | 0 | 3 |

The two other five-loop cores keep their
[adjacent-vertex reduction](adjacent5.md)
with five scalar sums in dimension six on those two cores.
Ranks refer only to the stage before any length integration.
These formulas leave the integrated coefficients open.

Use the [triangle notation](six_lengths.md) with three lengths
$x_1,x_2,x_3$ at the apex, the opposite side $x$ and the two
outgoing lengths $y,z$. Write
$$
 A=A_0+y,\quad B=B_0+z,\quad h=A+B,\quad k=B+C,\quad
 D=AB+Ch,\quad Q=x+h .
$$
Here $A_0,B_0,C$ are the equivalent star resistances outside the
triangle. The [network check](fold.json) uses $B$ including the
sixth edge. Removing its length gives $B_0>0$ by the connectivity
test there. Fix the section outside all six lengths. The only
factor additional to the polynomial calculation with denominator
$U^{15/2}$ is $\pi\sqrt{T_d}$, where $U$ is the full cycle
determinant and $d$ the distinguished edge. A root on an exterior
edge stays constant throughout. The [six-length rule](six_lengths.md)
applies to those 68 terms without change.

## Nine outgoing roots

Here $T_d=z=B-B_0$. In the six-length rule carry out all steps
in $x_1,x_2,x_3,x,A$ unchanged. Multiply the final differential
in $B$ by $\sqrt{B-B_0}$ **before** any integration in $B$.
For the [exceptional fraction](six_lengths.md#the-exceptional-simple-fraction)
keep $s(B)J(B)\sqrt{(B-B_0)/B}$ and integrate it directly
using (4) there. The initial value of $J$ at a regular point
has weight at most two. Its derivative is a sum of algebraic
functions times one logarithm each. With $h_0=A_0+B$ and
$D_0=A_0 k+BC$, use
$$
 f_1(A_0,B)=\log(A_0+\sqrt{h_0(A_0+C)})-\tfrac12\log D_0 .
$$
This part requires only the roots of $B-B_0,B,h_0$.
The other part of (4) requires only the roots of $B-B_0,B,k$.
The answer uses at most three successive meromorphic differentials.

The [local cancellation](periods.md#which-logarithms-survive) removes
the term $1/\sqrt{Dh}$ in the algebraic rule, as the extra root
is independent of $x$. The remaining terms use at most two affine
roots per term in $B$, by [the algebraic rule](six_lengths.md#integrating-the-algebraic-terms)
and the boundary formulas there. Thus including $\sqrt{B-B_0}$
each field requires at most three affine roots, up to rational
factors, with at most four branch values including infinity.
In a degree $m\le8$ cover by square roots all the nontrivial
ramification indices are two, giving genus $1+m(s-4)/4$ for
$s$ branch values. Thus genus one suffices.

## Ten opposite roots

Here $T_d=x$. Apply the [three incident integrations](poles.md)
unchanged. Suppress the common factor $\pi$ and the residual
determinant power, both independent of $x,A,B$. By
[the opposite-side calculation](genus.md#rational-reduction-on-the-opposite-side)
the resulting integrand in $x$ is
$$
 \frac{R_0}{\sqrt D}+
     \sqrt{\frac{x}{Q}}\sum_{i=1}^3 R_i\alpha_i.
$$
The rational functions and the angles are exactly those in that
calculation. The square root changes their integration rule.
Use a common coordinate $r=\sqrt{x/Q}$, running from 0 to 1,
and take constant terms of primitives in $r$ and $1-r$.
For divergent pieces these operations always refer to the sum
at common cutoffs.

### Rational part

Integrate $R_0$ in $x$ by ordinary partial fractions with shifts
$0,h,D/C,D/(A+C),D/k$. Substitute $x=h r^2/(1-r^2)$ in each
primitive before taking endpoint constants, even for negative
powers. The result is rational plus rational multiples of logs
of rational functions of $A$ and $B$, all divided by $\sqrt D$.
For fixed $B$ the possible finite poles and log divisors in $A$
are
$$
                 0,\quad -B,\quad -C,\quad -BC/k,\quad B .
$$
Indeed these cover all factors of the shifts, their differences
and the coefficients, by [the pole calculation](six_lengths.md#where-the-poles-can-occur).
Use $u=\sqrt D$ for the $A$ integral. The squared locations become
$BC,-B^2,-C^2,0,B(B+2C)$ respectively. The lower endpoint is
$\sqrt{D_0}$. Split at $A=B$ if interior. Every pole and endpoint
therefore lies in the field generated over the complex constants
and $B$ by
$$
                    \sqrt B,\qquad \sqrt{B+2C},\qquad \sqrt{D_0}.
$$
Partial fractions give at most two logarithmic integrations before
the last integration in $B$.

### Angle part

The new rational multiplier of $R_i$ is
$2h r^2/(1-r^2)^2$. Use
$$
 \alpha_1=\arctan(Ar/\sqrt D),\qquad
 \alpha_2=\arctan(Br/\sqrt D),\qquad
 \alpha_3=\pi/2-\alpha_1-\alpha_2 .
$$
The denominators of $R_i$ use just $Q$ and the corresponding
one of $Ax,Bx,Cx+D$. Since
$(1-r^2)(Cx+D)=D-ABr^2$, the rational multipliers have poles
only at
$$
                  0,\quad \pm1,\quad\pm\sqrt{D/(AB)}
$$
apart from infinity. For each angle use its two logarithms with
constant term zero at $r=0$, with poles
$\pm\mathrm i\sqrt D/M$ for $M=A$ or $B$. In any one summand use
just one value of $M$. All nonzero finite squared poles are among
$1,D/(AB),-D/M^2$. Differences within this list introduce in $A$
only $0,-B,-C,-BC/k$ as zeros or poles. In particular the two
angle arguments are never compared to each other.

Apply the [two-letter rule](five_lengths.md#exact-inner-integration)
in $r$. At a rational pole at 1 also subtract the logarithm's
Taylor polynomial through one less than the pole order before
integration by parts. Integrate the omitted powers explicitly and
take their constants. For a simple pole at 1 with logarithm
$\ell_b(r)=\log(1-r/b)$, the integral with numerator
$\ell_b(r)-\ell_b(1)$ equals $-J_{0,1-b}$ by reversing $r$.
Use the same positive-interval branches as in that rule.

All moving letters are now rational in the coordinate
$$
 t=\sqrt D+\sqrt{kA},\qquad
 \sqrt D=(t+BC/t)/2,\qquad
 \sqrt{kA}=(t-BC/t)/2 .
$$
Use $dA=2\sqrt{D}\sqrt{kA}\,dt/(kt)$. The differentiated
two-letter formula uses poles, zeros and pairwise differences of
the indicated letters. Their only possible finite $t$ singularities
are zero and the preimages of the four $A$ values just found.
For each value $a$ take
$$
              \pm\sqrt{ka+BC}\ \pm\sqrt{ka}.
$$
As the squared first radicals are $BC,-B^2,-C^2,0$, all these
letters and the lower endpoint $\sqrt{D_0}+\sqrt{kA_0}$ are in
the field generated by
$$
                    \sqrt B,\qquad \sqrt k,\qquad \sqrt{D_0}.
$$
The upper endpoint is infinity. This proves the field assertion
without a common extension for the rational and angle parts.
Each field has at most four branch values, so genus one suffices
for either part.

### Last two integrations and endpoint constants

For clarity, a word on an interval is obtained by integrating
$ds/(s-p)$ times a shorter word from the lower endpoint to the
current argument, starting with the constant one. Send the $A$
integration interval in each of the preceding coordinates to
$0<s<1$ by a fractional linear change over its stated field.
For example use $s=1-t_{\rm low}/t$ on the unbounded interval.
On a split rational interval one may base the words at an interior
point in the same field. Continue logarithms along the interval.
With $B$ fixed, differentiate the two-letter values in the new
coordinate as in [the moving-letter rule](five_lengths.md#the-outer-integration-as-curve-values).
They become initial values plus words of length at most two.
A rational multiplier integrates against such words using partial
fractions and integration by parts for every higher pole and
polynomial. This adds at most one letter. Initial values use
the original two-letter formula at the chosen base point.

For variation of $B$ the resulting words again differentiate
to shorter words times meromorphic differentials of the same
field. Indeed a moving kernel has variation
$$
           \partial_B\frac1{s-p}=-\partial_s\frac{p'}{s-p}.
$$
Integrate inside the ordered region. The two faces at adjacent
variables coinciding combine with coefficient
$(p'-q')/((s-p)(s-q))$ up to orientation. For identically equal
letters the coefficient vanishes. Otherwise simple fractions
give shorter words. Endpoints give the value of the rational
factor times the shorter word. This argument includes any product
with initial logarithms and two-letter values by the product rule.
The last $B$ integration therefore requires at most four letters
counting the initial values.

Split at collisions of nonidentical letters, and at poles or
zeros of the individual factors. At a singular endpoint apply
the [local subtraction prescription](adjacent.md#the-alphabet-and-the-genus-bound).
For a word in the fixed interval coordinate the expansion has only
nonnegative powers times polynomials in logs. The variation formula
extends to its constant term by using fixed truncated endpoints.
A letter equal to a fixed endpoint throughout has derivative zero,
and the other boundary multipliers there are regular. For rational
prefactors use the full Laurent expansion and retain all constant
terms, expressing cutoffs back in the common physical variable at
each stage. In particular at $A=B$ use physical $A$ and at the two
$x$ endpoints use the common $r$. At a branch value use the square
root of the local parameter if necessary. Absolute integrability
before the six integrations follows from the marked contraction,
so the singular terms cancel in the combined answer.

## Two definite controls

Take the residual determinant equal to one. In the normalization
above the full determinant is
$$
 U=Q(x_1x_2+x_2x_3+x_3x_1)+x_1(kx+D)
       +x_2((A+C)x+D)+x_3 hx+xD .
$$
Set $H=A_0+C$ and $E=A_0 B_0+C(A_0+B_0)$. On the positive
six-dimensional orthant integrate
$$
 x x_2 z\ \partial_{x_1}\partial_{x_3}\partial_y\partial_z U^{-7/2}
$$
against ordinary measure with one extra square root. The exact
integrals are
$$
  \begin{array}{c|cc}
   \text{extra factor} &\sqrt{x}&\sqrt z\\ \hline
   \text{integral} &8/(45H^2 E^{3/2})&\pi^2/(40H^2 E^{3/2}).
  \end{array}
$$
Indeed this is the cycle determinant for the triangle and the
three external arms connected to a common vertex. Seven real
Gaussian copies represent $U^{-7/2}$. Each derivative inserts a
negative sum of squares, so the integrand is nonnegative. Integrate
$x_1,x_3,y$ at their zero boundaries, leaving $-\partial_z$ on
$(xD+x_2(Hx+D))^{-7/2}$ with $D=E+Hz$.
The $x_2$ integral including its numerator gives
$4(xD)^{-3/2}/(15(Hx+D)^2)$. With an extra $x^a z^b$ use the
$x$ moment $\mathrm B(1/2+a,3/2-a)$ after rescaling $Hx/D$.
The remaining derivative contributes $3-a$ and the $z$ moment
is $\mathrm B(2+b,2-a-b)$. Substitution gives the table.

The [replay](triangle5.py) checks the edge assignments, rational
identities and the two values in both orders of $x,x_2$ integration.
For $(A_0,B_0,C)=(2,3,5)$ it expands the common numerator over
$U^{15/2}$ into 1,332 monomials and checks the incident degrees.
These controls test the root-weighted integration class only.
See the [receipt](triangle5.json).

~~~sh
python3 -B triangle5.py | cmp - triangle5.json
~~~
