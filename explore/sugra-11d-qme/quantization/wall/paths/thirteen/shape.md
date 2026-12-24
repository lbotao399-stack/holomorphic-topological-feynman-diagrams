# Exterior powers in the marked rectangular calculation

Use the [translated open paths](../higher/translation.md#removing-one-column).
Take the [unmarked rectangular algebra](../eleven-scalar/#the-complex-at-fixed-cost)
$\operatorname{Hom}(H,E)$ on $W=E\oplus H$, with five spatial and three
traceless colour directions. The symmetric algebra of $\Lambda^2 W$
has a summand with paired lengths $a$ for each partition into four
nonincreasing parts. Denote its eight-row partition by $\lambda$.
A mark of length $k$ and endpoint charge $c$ has type $t=k-c$ and
cost $t-1$. At fixed cost, the differential preserves each type.
For the spatial weight $w$ set $N=w_1$ and
$\tau=(N-w_5,\ldots,N-w_1)$. Tensor by $S_\tau E$ and take
determinant $N$. With endpoint excess $\ell$ the unmarked symmetric
degree and the omission degree are
$$
 \sum_{\text{paired rows }i} a_i
      =5N-|\tau|-\ell-\sum_{\text{marks}}t,\qquad
 m=Q+15-2\ell-\sum_{\text{marks}}(t-1).
$$
These follow by substituting the length and charge sums into
[(1) of the scalar calculation](../eleven-scalar/#the-complex-at-fixed-cost).

## The mark modules

Let $M_t$ be the rectangular representation carried by one mark.
The parity of this factor is $t+1$ modulo two. For even $t=2,4,6$
there are exact sequences
$$
\begin{aligned}
0&\longrightarrow M_t^0\longrightarrow M_t
                           \longrightarrow\Lambda^t E\longrightarrow0,\\
0&\longrightarrow\Lambda^{t+2}E\longrightarrow\Lambda^{t+2}W
                           \longrightarrow M_t^0\longrightarrow0 .
\end{aligned}                                                      \tag{1}
$$
For odd $t=3,5$ use
$$
\begin{aligned}
0&\longrightarrow\Lambda^t E\longrightarrow M_t
                           \longrightarrow M_t^0\longrightarrow0,\\
0&\longrightarrow M_t^0\longrightarrow\Lambda^{t+1}W
                           \longrightarrow\Lambda^{t-2}E\longrightarrow0 .
\end{aligned}                                                      \tag{2}
$$
Here the spatial factors have zero rectangular action. All sequences
use the diagonal $\mathrm{SL}_2$ on $H$, with its trace pairing and
volume. Oversized exterior powers are zero.

For even $t$, the odd-odd, mixed traceless and even-even ends have
colours $\Lambda^3H,\Lambda^2H,H$, in increasing word lengths
$t-1,t,t+1$. This is the [type-two calculation](../twelve/creation.md#the-extra-cost-one-factor)
with the spatial exterior degrees increased by $t-2$.
For odd $t$ the colours in the quotient by the mixed scalar are
$\Lambda^2H,H,\mathbf 1$. The mixed scalar is invariant under the
rectangular action because $H$ has no invariant linear form. In the
[replacement matrices](../eleven-scalar/#the-complex-at-fixed-cost)
the middle replacement sends $(2,2)$ to $-2(1,2)$ at even word
length. At odd length the last replacement sends $(1,2)$ to
$2(0,1)$. Thus the first map to the traceless part and the second
to the scalar are both nonzero whenever the spatial factors exist.
On colour these are respectively the alternating product and the
trace pairing, each unique up to scale. As each step exterior
multiplies the spatial word, successive rescalings identify the
quotient with the last three columns of $\Lambda^{t+1}W$.
The missing column is $\Lambda^{t-2}E\otimes\Lambda^3H$. This proves
(2), including the case of a missing final spatial factor.

## The support test

Filter by the number of mixed scalar factors using the first sequence
in (1) or (2). For each remaining factor use the second sequence as
a two-term resolution. Take the exterior powers for even $t$, the
symmetric powers for odd $t$, with the signs from the resolution
degrees as well. Exactness follows by taking tensor powers and the
signed permutation projections in characteristic zero. The resulting
tests use ordinary rectangular cohomology in degree $m+z$.
For one factor the entries and increments of $z$ are
$$
\begin{array}{c|ccc}
 & \text{mixed scalar} & \text{spatial resolution term}
                 &\text{full exterior power}\\\hline
t\ \text{even}&\Lambda^tE,\ 0&\Lambda^{t+2}E,\ +1&\Lambda^{t+2}W,\ 0\\
t\ \text{odd}&\Lambda^tE,\ 0&\Lambda^{t-2}E,\ -1&\Lambda^{t+1}W,\ 0
\end{array}
$$
The middle column uses the opposite permutation parity. For example
two type-three factors in this column give $\Lambda^2 E$ at $m-2$.

Decompose the spatial product, including $S_\tau E$, and call its
weight $\sigma$. For a [Kostant shuffle](../eleven-scalar/#the-rectangular-cohomology)
$I$ of length $m+z$, use positions starting at zero. The eight-row
weight $F$ on the full factors, including $S_\lambda W$, must satisfy
$$
       F_{I_i}=N-3-\sigma_{4-i}+I_i-i .
$$
The other three entries are bounded by monotonicity and the total
degree of the tensor product. Require a colour invariant for the
complementary three entries with the Kostant shifts. If the full
factors added to $S_\lambda W$ have exterior degrees $d_j$, repeated
vertical Pieri requires $F\ge\lambda$ componentwise and
$$
   \sum_{i\in A}(F_i-\lambda_i)
         \le\sum_{\text{full factors }j}\min\{|A|,d_j\}
          \qquad(A\subset\{0,\ldots,7\}).
$$
It suffices to test the largest differences at each cardinality.
The [enumeration](shape.py) may retain this bound alone for large
products. On the spatial product and for small full products it
uses the actual permutation characters. For a weight $\nu$ in
the next factor, add $\nu$ to the current partition shifted by
$-i$ in row $i$, alternately sort, discard ties, and restore $i$.
This is Weyl alternation. The exterior and symmetric power weights
are obtained by multiplying the factors $1+x$ and $(1-x)^{-1}$
for each basis monomial $x$, keeping the required degree.

Every surviving cohomology class needs a term of this list.
One can also stop before resolving some of the marks. In that case,
after the other resolutions, take the actual rectangular differential
on the remaining marks. A test on their fully resolved list restricts
the possible earlier terms when restoring the intermediate weights
by the corresponding tensor products.

## Comparing the creation map

For $h$ type-two marks the natural map
$$
           \Lambda^h(\Lambda^4W)\longrightarrow\Lambda^h M_2
$$
first projects onto $\Lambda^h M_2^0$ and then includes it.
Allow any auxiliary rectangular module on both sides. To prove
injectivity on degree $m$ it suffices that all the support tests
for the target at $m-1$ vanish. Indeed the kernel of the first map
has a resolution with terms
$$
       \operatorname{Sym}^j(\Lambda^4 E)
          \otimes\Lambda^{h-j}(\Lambda^4 W),\qquad 1\le j\le h,
$$
in resolution degrees $1-j$. The tests for degree $m$ of this
kernel are precisely at $m-1+j$. For the second map take the
quotient filtered by at least one $\Lambda^2 E$ and use its degree
$m-1$ tests. These two vanishings give the desired injection by
the long exact sequences. This criterion also applies in the
presence of type-three marks with their actual symmetric power.
