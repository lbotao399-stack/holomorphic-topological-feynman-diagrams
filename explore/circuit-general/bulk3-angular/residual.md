# Finite hyperlogarithmic reductions on the other bulk3 graphs

The [Wagner calculation](star-triangle/README.md) and [top-residue argument](star-triangle/weight-eight.md) sharpen all three bounds below to **eight**, uniformly in the length of the current word.

For the 127 bare and 139 first-current gaps outside the
[three angular routes](README.md), every fixed word of the original
currents has a finite reduction to alternating Euler sums. These are
nested sums with strictly decreasing positive integer indices, positive
integer powers in their denominators and optional signs $(-1)^n$ in
each summation index. Weight is the sum of the powers. Use the
convergent sums together with rational constants. Products reduce by
partitioning the index orders. The following are upper bounds, without
any claim of minimality or independence.

| Original core | Bare gaps | First-current gaps | Bound on weight |
|---|---:|---:|---:|
| V8_2 | 23 | 32 | 9 |
| V8_3 | 17 | 17 | 9 |
| V8_4 | 87 | 90 | 10 |

This result supplies the weaker alphabet for the graphs left over in
the route search. It gives no additional expanded values. The proof
uses the same sources, signs and series integrals as the
[angular calculation](README.md), stopping before any star moves.
It is valid on all original graphs in these three families, even the
ones already covered by the stronger angular result.

## Reduction to an absolutely convergent cut

After the series integrations, the graph has 12 edges, eight vertices
and five loops. All terms individually satisfy the strict power
inequalities of the [tree calculation](README.md) with level $q=16+r$,
or after collection with $q=8+r$, for word length $r$. Fix one edge
to one. Write $U=x U_1+U_0$ in a different edge with power $a$. Then
$$
 \int_0^\infty\frac{x^{a-1}\,dx}{(xU_1+U_0)^q}
 =\frac{(a-1)!(q-a-1)!}{(q-1)!}\,U_1^{-a} U_0^{a-q}.
$$
The remaining 11 edges are the four-loop graph cut at $x$. By deletion
and contraction $U_1$ is its tree-complement polynomial and $U_0$ its
two-forest polynomial separating the endpoints at squared momentum
one. The Schwinger powers sum to $5q-a$ on the cut, hence its scale
degree in dimension $2q$ is $(5q-a)-4q=q-a>0$. Every proper edge
subset of the cut has the same cycle rank as in the original.
All ultraviolet inequalities therefore remain strict. The projective
integral itself is absolutely convergent by positivity and the exact
beta integration, including at faces involving the second polynomial.
Thus no cut with an unresolved subdivergence is used.

[Panzer, Theorem 1.2, Figure 3 and Section 4](https://arxiv.org/pdf/1305.2161)
gives linear reducibility on the four-loop propagators and the alphabet
$\{0,-1,1\}$ as an upper bound on the exceptional five-loop vacuum
graphs. The [graph checks](residual.json) verify all three skeletons are
simple trivalent three-vertex-connected graphs on eight vertices. There
are no two-valent sites, parallel pairs or separating two-vertex
subgraphs. The cube is planar and the two nonplanar graphs are
distinguished by the presence of a triangle. We use the **polynomial
reduction** of Section 4 and the limiting alphabet there. The
epsilon-expansion statement alone for indices near one in dimension
four would not suffice. In our convergent rational integral all poles
are on coordinate faces or on $U_1 U_0=0$. Changing their integer
orders and the polynomial numerator does not add any divisor.
The rational partial fractions, higher-pole primitive and regularized
endpoint procedure in [Panzer, Chapter 3, Section 3.6](https://people.maths.ox.ac.uk/panzer/paper/phd.pdf)
therefore apply at the indicated level. Each of the ten remaining
integrations increases the weight by at most one. A simple-pole
primitive appends one letter. Higher poles and polynomial factors are
integrated by parts lowering the existing word length upon
differentiation. Tangential endpoint evaluation preserves the total
weight bound, counting both words and constants. This proves the
weight-ten statement.

## Three resistances in one step

Take any trivalent vertex with arms $x,y,z$ of powers $a,b,c$. Hold
the other nine resistances positive. The [symbolic test](residual.py)
checks for each of the 24 possible choices that
$$
 U=A\big((x+u)(y+v)+(y+v)(z+w)+(z+w)(x+u)\big).
$$
Indeed, write $U=A(xy+yz+zx)+Bx+Cy+Dz+E$. The test forms
$Au=(C+D-B)/2$, $Av=(B+D-C)/2$, $Aw=(B+C-D)/2$, verifies the identity
after multiplication by $A$ coefficient by coefficient, and checks
that $A,Au,Av,Aw$ are nonempty sums of monomials with coefficient one.
In particular all four quantities are strictly positive.

Set $s=1/(x+u)$, $t=1/(y+v)$, $h=1/(z+w)$. The three-arm integral,
including its whole denominator, becomes
$$
 \frac{1}{A^q}\int_0^{1/u}\int_0^{1/v}\int_0^{1/w}
 \frac{s^{q-a-1}(1-us)^{a-1}\ t^{q-b-1}(1-vt)^{b-1}\
 h^{q-c-1}(1-wh)^{c-1}}{(s+t+h)^q}\,dh\,dt\,ds .
$$
All numerator exponents are nonnegative. The complement of the
three arms has cycle rank three, giving $a+b+c<2q$. This is precisely
the strict radial inequality at the corner $s=t=h=0$, even before
using the three binomial factors.

Expand the numerator. Integrate one variable at a time by writing
its powers as powers of the sum minus the remaining variables and the
constant endpoint shifts. With the sum denoted by $L$, the primitives
are
$$
 \int L^j\,dL=
 \begin{cases}
 L^{j+1}/(j+1)&j\ne-1,\\
 \log L&j=-1,
 \end{cases}
 \qquad
 \int L^j\log L\,dL=
 L^{j+1}\left(\frac{\log L}{j+1}-\frac1{(j+1)^2}\right)
 \quad(j\ge0).
$$
Each logarithm appears first with exponent zero and subsequently
only with polynomial multipliers, so the last formula never requires
a negative exponent. The final lower endpoint is taken after gathering
the terms, using the strict radial inequality above. This gives
rational functions and single logarithms of sums of nonempty subsets
of $1/u,1/v,1/w$. In particular the three integrations together cost
at most **one** in weight.

## Linear orders starting with these three arms

Use the [skeleton slots](../fiveloop/skel5.json), starting at zero.
In both rows the final index is the fixed projective scale.

| Graph | Order |
|---|---|
| V8_2 | 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 |
| V8_3 | 0, 1, 2, 3, 5, 6, 9, 8, 4, 7, 10, 11 |

The [replay](residual.py) starts with the full tree polynomial and
performs [Definition 3.6.12 and Proposition 3.6.15](https://people.maths.ox.ac.uk/panzer/paper/phd.pdf)
in these orders. Monomials are implicit by Remark 3.6.13. At every step
it checks degree at most one in the next variable, factors the constant
and leading terms and the resultants of compatible pairs, and links
the factors arising together on each mutually compatible triple,
including zero and infinity. The proof uses a single ordered reduction
per graph. No intersection over different orders is required.

For each nonzero root $-p_0/p_1$ in the current variable the replay
also takes the leading coefficient of each of $p_0,p_1$ in the nested
limits of the remaining variables to zero, in integration order, fixing
the final one to one. The ratio with its minus sign is always $1$ or
$-1$. [The receipt](residual.json) records the multiplicities and the
valuation vectors for the positive leading signs. For the endpoint
procedure in equation (3.6.6) one can give the rays successively small
distinct generic phases. The original integral is invariant under
such small rotations since the tree monomials have positive real
parts uniformly bounded below by a positive multiple of their
absolute values and the strict face estimates still hold. In a nested
limit two positive letters with identical valuation vectors approach
from the same side, since their leading phases are identical and
can be kept off the integration ray. Letters of different orders are
separated by scale. This avoids pinching at a positive limiting letter.
Taking real parts retains the alternating alphabet, with even powers
of $\pi$ represented by powers of $6\zeta(2)$.

The three-arm formula computes exactly the same partial integral
as the first three ordered integrations. Its logarithm arguments are
ratios of the three arm numerators, their pair sums, $A$ and $E$,
since $uv+vw+wu=E/A$. These are among the third-step factors, up
to monomials and constants. The remaining eight integrations therefore
give weight at most $1+8=9$. For the Wagner graph only the separate
three-arm formula and the weight-ten bound are claimed here.

Run from this directory with NetworkX and python-flint.

~~~sh
python -B residual.py | cmp - residual.json
~~~
