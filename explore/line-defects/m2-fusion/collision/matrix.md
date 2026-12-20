# Opposite pole choices and the Chern–Simons matrix model

Take $m$ clusters of size $j$, with $\epsilon_2=j\epsilon_1$,
$\epsilon_1\ne0$, colour dimension $K\ge2$, and no singletons.
Let $F$ denote the **polynomial** spin image of
[the restriction of $mj$ defining lines](fusion.md). Its
colour at each of the $m$ sites is $\operatorname{Sym}^j\mathbb C^K$.
Let $G$ denote the polynomial wave functions of
[Hu–Li–Ye–Zhou (HLYZ), (6.1)–(6.5)](https://arxiv.org/abs/2409.12486v1)
for $m$ particles, $K$ colours and level $j$. Use dual colour
spaces for contraction. The centre positions are $u_i$.
Write $R=\mathbb C[u_1,\ldots,u_m]^{S_m}$ and
$\Delta=\prod_{i>h}(u_i-u_h)$, over unordered site pairs
oriented by their labels.

The two polynomial spaces are perfectly paired over $R$ by
$$
 (f,g)\longmapsto \frac{\langle f,g\rangle}{\Delta^j},
       \qquad f\in F,\quad g\in G .                                \tag{1}
$$
The numerator is ordinary sitewise dual contraction, extended
over polynomials. The two spaces pick opposite exponents in
the *same* inverse-square equation. The measure for formal
adjunction of their current operators contains one more
Vandermonde from passage to unordered coordinates.

For context, the current-algebra duality is already present in
[Dumanski–Feigin–Finkelberg, Theorems 4.4–4.5 and Remark 1.1](https://arxiv.org/abs/2003.12930v3).
The character inversion is related to
[Etingof–Gorsky–Losev (EGL), Theorem 4.17](https://arxiv.org/abs/1304.3412v3).
Here we calculate the pair factors and the transpose of the
full line action using the Wilson-line normalization.

## Local lattices

By HLYZ, Proposition 4.2, Corollary 5.5 and (6.3), $G$ is
spanned by products of $j$ determinants. Each determinant
uses $m$ one-particle polynomial wave functions linear in
colour. It is alternating under simultaneous exchange of
positions and spin slots. Their product has character
$\operatorname{sgn}^j$. At distinct centres ordinary polynomial
interpolation gives all spin values.

Consider the divisor on which just two positions coincide,
and put $r=u_i-u_h$. On channel $(2j-l,l)$ the complete local
lattice of $G$ is
$$
                r^{j-l}\,\mathbb C[[r^2]]
$$
times the colour space and completed spectator and mean
coefficients. To see this, write the two-site colour variables
as $y_i,y_h$. A determinant restricted to the two rows has
an alternating colour part with even relative coefficients
and a symmetric colour part divisible by $r$ with even
quotient. This follows by expanding the two rows and
interchanging them. At least $s$ alternating colour factors
force the output to have second row at least $s$. Indeed
each alternating bilinear form is a minor of the two colour
vectors. A product of $s$ such factors is in the $s$th power
of the minor ideal. In bidegree $(j,j)$ the highest vectors are
$$
 (y_i^1 y_h^2-y_i^2 y_h^1)^l(y_i^1 y_h^1)^{j-l}.
$$
At a generic proportional pair the displayed expression
vanishes exactly to order $l$. The ideal is invariant and
the decomposition is multiplicity-free, proving the bound.
Thus at least $j-l$ factors of $r$ occur on channel $l$.
The exchange law fixes the parity.

For equality take $l$ determinants with the two constant
colour functions $y^1,y^2$, and the others with $y^1,u y^1$.
This gives the indicated highest vector times $r^{j-l}$
up to an overall sign. At a generic double point the two-site
construction is independent of spectators. One can prescribe
polynomial functions of the position to any fixed Taylor
order at that double point while isolating the other
centres, by the Chinese remainder theorem. More intrinsically,
over the completed ring of the unordered centres the monic
polynomial with those roots factors into a quadratic and
pairwise coprime linear factors for the spectators. Interpolate
in those factors, using the constant and linear remainders on
the quadratic. This realizes the two-row determinant calculation
with arbitrary spectator colours, over the completed base.
A faithfully flat labelling of the distinct spectators suffices.

By [the pair calculation](pairs.md) the corresponding $F$
lattice is $r^l\mathbb C[[r^2]]$. Thus the two powers add to
$j$ in every channel. Different channels are orthogonal for
dual contraction. This proves regularity of (1), including
permutation invariance, and perfection in codimension one.
The position gauge in [the double-pole equation](fusion.md)
divides $F$ by $\Delta^j$ up to sign. The HLYZ gauge multiplies
$G$ by $\Delta$. Hence the two exponents are $l-j$ and
$j-l+1$, exactly the two indicial roots.

## Higher collisions

Both spaces are finite locally free over $R$. For $G$ this
is HLYZ Lemma 3.6 and Proposition 4.2. For $F$, use EGL
Proposition 3.9 for $X_{m,j}(mj)$ and restore the free
mean coordinate. The first $m$ power sums of the original
positions restrict to $j$ times those of the centres. These
generate $R$ and give a finite map since each component is
finite over $R$. The Cohen–Macaulay property gives freeness
over this homogeneous parameter ring. Taking simultaneous
invariants with spin is a direct summand by averaging.
Both ranks are $\binom{K+j-1}{j}^m$, also evident on disjoint
centres. The determinant of (1) is a unit away from the
discriminant and at its generic divisor by the local calculation.
A nonunit determinant of a map of equal-rank vector bundles
would have a zero of codimension one. This proves perfection
at all collisions.

## Formal transpose of the line modes

Define the common differential expression in the gauge of
[(4)](fusion.md) by
$$
 L=\sum_{\substack{i\\\mathrm{centres}}}\partial_{u_i}^2
    -2\sum_{\substack{i<h\\\mathrm{centre\ pairs}}}
                  \frac{\Omega_{ih}+j}{(u_i-u_h)^2}.
$$
Here $\Omega_{ih}$ is the sum of the cross-site colour swaps,
not a single swap of the symmetric powers. In the polynomial
frames, (4) and HLYZ (6.4) give
$$
 \frac{t_{2,0}^{F}}{\epsilon_1}=\Delta^j L\Delta^{-j},\qquad
 \frac{t_{2,0}^{G}}{\epsilon_1}=\Delta^{-1}L\Delta .
$$
In HLYZ the corresponding parameter values are $1,j$. Restoring
$\epsilon_1$ amounts to multiplying $T_{k,l}$ by $\epsilon_1^k$
and $t_{k,l}$ by $\epsilon_1^{k-1}$, by (A0)–(A4).

Use the volume form in elementary symmetric coordinates on
the base. Its pullback to ordered points is the Vandermonde
times the coordinate volume up to a constant sign. With (1)
the scalar density for taking the transpose is therefore
$\Delta^{1-j}$. In a basis and its dual, $L$ is formally
symmetric under transposing both spin slots. Consequently
$$
 \Delta^{j-1}\big(\Delta^{-j}L\Delta^j\big)\Delta^{1-j}
        =\Delta^{-1}L\Delta .
$$
Thus $t_{2,0}^{F}$ has formal transpose $t_{2,0}^{G}$. The
multiplication operators $T_{0,l}(X)$ transpose the input
matrix to $X^{\mathsf t}$ in dual bases. Each commutator
introduces one minus sign on transposition, so (A2) gives
for all modes
$$
 (T_{k,l}^{F}(X))^{\mathsf t}
      =(-1)^k T_{k,l}^{G}(X^{\mathsf t}),\qquad
 (t_{k,l}^{F})^{\mathsf t}=(-1)^k t_{k,l}^{G}.
$$
Here the exterior transpose on a differential operator is
formal integration by parts. The input transpose is the
associative anti-involution, with no extra minus sign.
These are identities on the regular cover, hence identities
of rational differential operators. The pairing on states
extends over the discriminant. There is no assertion that
a derivative may be moved pointwise through (1).

In fact with the *same* colour convention the two polynomial
modules have no nonzero linear intertwiner for $m>1$.
Any such map is $R$-linear since the scalar multiplication
modes generate $R$. Over the ordered distinct-centre field,
independent evaluations of the current algebra give the full
endomorphism algebra of the spin tensor, so the map is scalar.
In the $L$ gauges, comparing the first derivatives after
commuting with $L$ forces this scalar to be constant. In
the polynomial frames the map from $F$ to $G$ would therefore
be constant times $\Delta^{-j-1}$. Its exchange sign differs
from the required $\operatorname{sgn}^j$. The inverse direction
has the same discrepancy.

The [individual-slot calculation](assignment.md) gives the
same transpose directly from matrix covariance before summing
any of the Dunkl momenta.

## Character and the specialization at coinciding centres

Write $q$ for polynomial degree and $a$ for colour fugacities.
With $H_{(j^m)}$ the transformed Hall–Littlewood polynomial
in HLYZ Theorem 4.3, the two characters, in the same polynomial
colour convention, are
$$
 \operatorname{ch}G=\frac{H_{(j^m)}(a;q)}
 {\prod_{i=1}^{m}(1-q^i)},\qquad
 \boxed{\displaystyle
 \operatorname{ch}F=\frac{q^{j\binom m2}H_{(j^m)}(a;q^{-1})}
 {\prod_{i=1}^{m}(1-q^i)}} .
$$
Indeed (1) pairs degrees adding to $j\binom m2$ on the
quotient by the positive-degree symmetric coordinates. The
remaining polynomial generators of degrees $1,\ldots,m$
restore the common denominator. The polynomial spin labels
on the two sides match because the second input in the pairing
already uses dual colours. No transpose of partitions is needed
for this inversion. For the **exterior** cluster space,
transpose the Schur labels of the numerator of $F$ before
specializing to $K$ variables. This follows directly from the
sign twist in Schur–Weyl duality.

For comparison with EGL Remark 4.18 take parameter $1/j$,
$N=mj$ and the two labels $(mj)$ and $(j^m)$. Their lowest
Cherednik scaling degrees are $(mj-1)(1-m)/2$ and $(m^2-1)/2$,
using the content sums. The numerator reversal degree after
subtracting them from $m(m+1)/2-1$ is exactly $j\binom m2$.

The [direct pairing](triple_pairing.py) takes orbit sums of
polynomial spin tensors on the first side and products of
determinants of complementary degree on the second. It
extracts the coefficient of $\prod_{i=1}^m u_i^{j(i-1)}$
in the contraction. That coefficient is one in $\Delta^j$.
At $m=3,j=2,K=3$ the [rational ranks](triple_pairing.log)
by degree on the first side are
$$
              28,\ 35,\ 62,\ 47,\ 35,\ 8,\ 1,
 \qquad 28+35+62+47+35+8+1=216=6^3 .
$$
