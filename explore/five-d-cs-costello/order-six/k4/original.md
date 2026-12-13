# Signed resistance charts for the twelve six-loop tetrahedral graphs

The [original graph order](../census/graphs_10.json) and the
[positive cycle orientation](../../../../code/htk/CONVENTIONS.md)
are retained. All 19 resistances, the six Gaussian directions, both
holomorphic components and the four external sources enter the
[replay](original.py). The overall sign converting the ordered cycle
and chart calculation below to the original geometry is **positive on
each of the twelve graphs**.

## Coordinates

Number the terminal tetrahedron vertices in the order $(3,4,5,6)$ on
graphs 3 through 10 and $(2,5,6,7)$ on graphs 55 through 58. Use the
six edge resistances $T_0,\ldots,T_5$ in local slot order
$01,02,03,12,13,23$, fixing $T_5=1$. Direct each edge from its lower
slot to its higher slot, with $03$ reversed in the first family and
$12$ reversed in the second family.

An arm layer $(a,b,c,d)$ on an edge $a\to d$ of resistance $R$ has
two leads $a\to b,c\to d$ and two parallel paths from $b$ to $c$.
Its parameters $x,s,u$ satisfy $x,s>0$, $x+s<1$, $0<u<1$. The leads
have resistances $R(1-x-s),Rs$. The first and second paths have
resistances $xR/u$ and $xR/(1-u)$ respectively. Except at the
innermost layer the first path is direct and the second is the next
layer. The triples are ordered from outside to inside, with all triples
on the first arm before those on the second.

| Graphs | Terminal direction in original labels | Layers in order |
|---|---|---|
| 3–10 | $6\to3$ | $(6,2,7,3),(2,8,1,7),(8,0,9,1)$ |
| 55–58 | $2\to7$ | $(2,8,1,7),(8,0,9,1)$ |
| 55–58 | $6\to5$ | $(6,3,4,5)$ |

Use tail fractions $m,n,r,t$ at the original vertices $10,11,12,13$.
On any remaining chain of resistance $L$, insert its tails between
one and zero in chain order. Its segment resistances are $L$ times
successive differences, which must be positive. This rule includes
the two innermost parallel paths. It gives a triangle for two tails
on a single path and a square for tails on distinct paths. The original
edge directions apply when evaluating currents even on reversed leads.

Write $\xi$ for the ordered coordinates $T_0$ through $T_4$, then the
three triples, then the four tails. Let $\tau$ be the column of the
nineteen original ordered resistances. The absolute projective Jacobian is
$$
 \left|\det[\tau,\partial_\xi\tau]\right|
 =
 \prod_{\text{layers}} R^2\frac{xR}{u^2(1-u)^2}
 \prod_{\text{chains}} L^{\#\text{ tails}}.
$$
Indeed the radial column differentiates an overall scale, which has
unit absolute Jacobian on the tetrahedron with $T_5=1$. Splitting
$R$ into three series portions gives $R^2$. Replacing $B=xR$ and $u$
by $B/u,B/(1-u)$ gives $B/(u^2(1-u)^2)$. Each subdivision contributes
one factor of $L$. All substitutions recover their parameters by
series addition and parallel conductance ratios. Thus the Jacobian
never vanishes and the sign is constant on the connected chart.

## Cycle orientation and the two original time facets

Let $C$ be a fundamental integer cycle matrix with the positive
incidence orientation, $M=C\operatorname{diag}(\tau)C^{\mathsf T}$,
$U=\det M$. Use the incoming first-path currents $Z_1,Z_2,Z_3$ of
the layers, followed by the incoming tetrahedron chord currents
$I_0,I_1,I_2$ in local directions $12,13,23$, including the stated
reversal. For a subdivided path these are measured on its first segment.
Take the six columns of $C$ at these slots with signs for edge direction.
Their determinant is denoted $\sigma$. The check gives $|\sigma|=1$,
so the six currents give integral coordinates on homogeneous circuit
variations. The basis change has sign $\sigma$ and the triangular
subtractions $dZ_j-u_j\,dY_j$ have determinant one, where $Y_j$ is
the total current entering that layer.

For each holomorphic index, write the variation of all original currents
as $C^{\mathsf T}d\ell$ at fixed external sources. Differentiating the
cycle voltage equations gives $\psi=-M\,d\ell$, where
$\psi=C\operatorname{diag}(y)d\tau$ for that current component $y$.
In the two successive blocks of six forms the two factors
$\det(-M)$ cancel the density factor $U^{-2}$. In the new integral
basis the two full holomorphic blocks contribute $\sigma^2$ and
the Pfaffian contributes $\sigma$. In particular, with the six
differentials in the order $dZ_1,dZ_2,dZ_3,dI_0,dI_1,dI_2$ for
the first component followed by all six for the second component, the
conversion sign is
$$
 \sigma\,\operatorname{sgn}\det[\tau,\partial_\xi\tau].
$$
The following two rows come respectively from the positive cycle
minors and exact differentiation of the full resistance substitution.

| Graph | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 55 | 56 | 57 | 58 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $\sigma$ | − | − | + | − | + | + | − | + | + | − | − | + |
| Chart sign | − | − | + | − | + | + | − | + | + | − | − | + |

The replay also computes the signed density directly in the original
orientation. Fix the time differential of edge $e$ to zero, with
$e=18$ and independently $e=0$. The twelve holomorphic one-forms
in the other eighteen variables make a matrix of rank at most twelve.
If it has rank twelve, choose the first twelve pivot columns $A$, with
remaining columns $B$ in original order. Writing $p$ for the permutation
to this partition, restrict the metric two-forms to the six free slots
by $d\tau_A=-A^{-1}B\,d\tau_B$. Denote the coefficient of the six
free differentials in the resulting
$\operatorname{Pf}(-dM\,M^{-1}dM/2)$ by $f$. The original density in
the positive chart measure is $c/\sqrt U$, with
$$
 c=\left|\det[\tau,\partial_\xi\tau]\right|
   \frac{(-1)^e\operatorname{sgn}(p)\det A}{\tau_e U^2}\,f.
$$
If the rank is smaller, the wedge vanishes. Completing the square in
each parallel split gives a further check,
$$
 U=U_{K_4}(T)\prod_{\text{layers}}\frac{xR}{u(1-u)}.
$$

For the first tuple in the code's EXAMPLES the values are
$U=2112880/27$ on graphs 3–10 and $U=1056440/3$ on graphs 55–58.
The exact numerators include
$$
 c_3=-\frac{162660499591}{277769482900906106880},\qquad
 c_4=\frac{15396392413}{39681354700129443840},\qquad
 c_5=-\frac{215605735}{80164352929554432},\qquad
 c_6=-\frac{120125}{1840508102974464},\qquad
 c_{55}=\frac{120125}{1840508102974464}.
$$
Both controls lie inside the common chart for the two innermost split
shapes. Changing $(1,3)$ to $(2,2)$ gives the ratio $-(1-u)/u$ there
by the [two tail differentials](../bubbles/README.md).

## Wick sign, colour and determining divisor

The [six-loop sign calculation](../ladders/README.md#integration-and-physical-signs)
gives heat sign $(-1)^{3\binom{19}2}=-1$, Wick exponent
$\binom{14}2+\binom{13}2+5\cdot13=234$, and the common factor
$-(8\pi^{5/2})^{-6}=(\epsilon\pi\nu)^3/\pi^3$. The geometry above
already includes the $-1/2$ in each Gaussian pairing. For an assignment
$\eta$ of the [determining inputs](../quadratic/README.md#physical-scope)
to slots $10,11,12,13$, multiply the graph kernel with $\pi^3$ removed
by the alternating assignment weight, including the reciprocal
automorphism order. For each consecutive pair $i,j$ in a cyclic trace word the test is
$\eta(j)=\eta(i)+1$ modulo four. The replay checks this rule using ordinary products
of all four defining matrix units on each of 288 assignments and each
archived trace. It keeps all formal powers of the colour rank.

The [signed graph orbits](../../../../notes/reviews/2026-12-13-six-loop-orbits.md)
give 40 requests before the parallel exchange. The [exchange list](../bubbles/reduction.json)
maps graphs 7–10 to 3–6 and graphs 56–58 to 55, with no exchange
between these twelve and any outside graph. The resulting numbers of
geometric integrals on $3,4,5,6,55$ are $10,5,5,2,2$ respectively.
The function reduced_weights returns the 24 graph and permutation keys
with all their rational rank coefficients. Both versions precede
division by the common determining divisor 64.

Run from this directory with NumPy, SymPy, python-flint and NetworkX.

~~~sh
python -B original.py
~~~

The output gives both exact tuples for every graph. The checks include
24 projective Jacobians, 48 signed time facets and 16 split-pair
comparisons. These controls fix conventions and check normalizations.
The scalar integration is a separate step.
