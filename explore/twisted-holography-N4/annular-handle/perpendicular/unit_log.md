# The full finite-order image of determinant-one affine tags

Use the ordered determinant of the [affine insertion](unit_period.md)
with arbitrary finite auxiliary size. Vary the tag itself. All logarithms
below are in the relative minimum derivative row in
[Wick coordinates](ghost_period.md). The classes can equally be compared
in absolute cohomology, by the independence theorem there. We keep the
prescribed frozen coupling throughout.

At color $i$ write $a_i$ for the three diagonal scalar variables, $x_i,y_i$
for the two odd variables and $M_{ij}=(x_i-x_j)(y_i-y_j)$. On a nonempty
set $S$ of colors write $M_S$ for the product along any spanning tree.
All choices agree since the two bases of differences differ by an
integral matrix of determinant $\pm1$ on each of the odd species.
Write $Z_N$ for the integrated determinant in Wick coordinates for $N$
colors. For a tag with scalar determinant one it is one at order zero.

**Theorem.** Fix any positive integer $R$. The exact set of possible
logarithms through order $R$, simultaneously for all $N$, is
$$
 \log Z_N =
 \sum_{r=1}^{\min(R,N-1)}\hbar^r
      \sum_{|S|=r+1} M_S P_r((a_i)_{i\in S})
                  \pmod{\hbar^{R+1}},                         \tag{1}
$$
with **arbitrary independent symmetric polynomials** $P_r$ on $r+1$
triples. One affine tag realizes the entire prescription, with complex
coefficients and finite size depending on the prescription. At fixed
$N$ take $R=N-1$ for the complete image, with $Z_1=1$. Exponentiating
(1) uses the ordinary product on this row. Every such exponential is
a polynomial at fixed $N$ by the forest rule.

## Why these are the only terms

Multiply the tag on the left by its inverse at zero, preserving the
ordered determinant, to write it as $I+L$ with $L$ linear homogeneous.
First use $I+tL$ for a scalar parameter $t$. In the ordinary polynomial
ring on matrix entries,
$$
       \log\det(I+tL)=\sum_{j\ge1}
          \frac{(-1)^{j-1}}j\,t^j\operatorname{Tr}(L^j).
$$
Take the trace over both sets of indices. The
[trace product theorem](../../../../notes/reviews/2026-12-13-ghost-period.md)
allows the Wick evaluation term by term. The result has polynomial
coefficients in $t$ at each $\hbar$ order, since the determinant is
finite and its Wick value at order zero is identically one.

A surviving pairing in one trace makes a single closed walk. At order
$r$ each edge contributes one $M_{ij}$ and is traversed twice, all
other steps are diagonal, and cycles and repeats among the paired
edges vanish. Thus the trace visits exactly $r+1$ colors and uses only
their scalar variables. Its sum at that order has the stated form,
initially with possible scalar denominators. Set $N=r+1$. The coefficient
of $\prod_{i=1}^r x_i y_i$ is precisely that scalar coefficient, using
a star at $r+1$. It is a polynomial by the minimum-row theorem. This
also proves that the formula is universal in $N$ and is finite in $t$.
Now set $t=1$. Even at fixed $N>r$ the polynomial $P_r$ is unique.
The same odd coefficient gives the sum over the $N-r$ possible last
colors. Setting all their scalar triples equal gives $N-r$ times the
polynomial with a free last argument.

## Acquiring a prescribed leading term

Write $A,B,C$ for the three scalar matrices. Start with any polynomial
$g$ in one variable, and the following ordered expression for $r\ge1$.
$$
             T_r=g(A)\big([A,B]g(A)\big)^r C^r .             \tag{2}
$$
For every constant $u$ the determinant $\det(I+uT_r)$ is realized
by a determinant-one affine tag via the
[unit upper triangular construction](unit_period.md#what-can-already-be-prescribed-with-affine-matrices).
The same applies after any linear substitution or polynomial shear
used below. In every case (2) vanishes on commuting inputs, and the
substitutions preserve the zero matrix at the origin.

In the Wick evaluation with $A$ diagonal every commutator must pair
with a $C$. A matched pair gives $2\hbar M_{ij}$, since the eigenvalue
difference cancels the Wick denominator. The $r$ commutators in one
copy form a directed path with distinct vertices, which the $C$'s
must retrace. The $g$ factors mark every vertex once. Moreover
$\operatorname{Tr}(T_r^k)$ requires exactly $rk$ pairs. Expanding the
logarithm in $u$ and using the same polynomial argument as above,
the first possible positive order is $r$, with coefficient
$$
    u\,2^r(r+1)!\sum_{|S|=r+1}M_S
                      \prod_{i\in S}g(a_i^{1}).              \tag{3}
$$
Here $a_i^{1}$ denotes the first entry of the triple.

### Substitutions on words

For every scalar trace word the substitution $C\mapsto C+p(A)$
acts on its Wick value by the same substitution on diagonal triples.
In fact $p(A)$ is diagonal in the chosen evaluation, leaving the
off-diagonal covariance unchanged. This remains true for any linear
combination of words. Also an invertible linear change of the three
matrices by a matrix $D$ acts on diagonal triples by $D$ and multiplies
each order-$j$ coefficient by $(\det D)^j$. To see the latter rule,
apply the [adjacent-swap recursion](../../../../notes/reviews/2026-12-13-ghost-period.md#a-recursion-without-denominators)
in each trace. Each commutator correction is alternating trilinear in
the two exchanged scalar slots and one distinguished remaining scalar
slot. Thus it acquires one determinant, and the smaller traces give
the remaining factors by induction. The starting symmetrized traces
evaluate directly on the diagonal. Ghost commutations use only their
graded signs.

Consequently every shear
$$
              z\longmapsto z+v\,\ell(z)^d,\qquad
              \ell(v)=0,\qquad d\ge2,                        \tag{4}
$$
with a vector $v$ and a linear form $\ell$ acts by pure substitution
on the scalar polynomial. Indeed this is a conjugate of the first
substitution and the two linear determinants cancel. This establishes
the rule on noncommuting input words, before the affine realization.
In particular the absence of orders below $r$ is preserved. At order
$r$ the obtainable polynomials form a linear space using the free
factor $u$ and direct sums of the tags, which add logarithms.

### Matching finite Taylor polynomials

Take any polynomial $f$ on the three scalar coordinates with nonzero
linear part $\alpha$. Begin with $f(0)+\alpha(z)$, available by a
linear change in (3). Given agreement with $f$ through degree $d-1$,
precompose the current polynomial with (4). The change at degree
$d$ is exactly $\alpha(v)\ell^d$. Every $\ell$ nonproportional to
$\alpha$ admits arbitrary values of $\alpha(v)$ with $\ell(v)=0$.
These powers span the degree-$d$ space. Indeed a functional killing
them would vanish as a polynomial in the three coefficients of
$\ell$ on a dense open set, hence identically, so it kills all the
monomials. Finitely many such shears therefore achieve agreement
through degree $d$ without changing the lower degrees.

Continue through degree $(r+1)\deg f$. The resulting product on $r+1$
labels agrees with $\prod_i f(a_i)$ through that total degree. Extract
its homogeneous pieces in that range by evaluating at distinct
nonzero uniform dilations of all scalar triples and inverting the
Vandermonde matrix through the actual polynomial degree. The known
determinant factors of dilations are absorbed into $u$. This removes
every higher term exactly. If $\alpha=0$, use $f+t z_1$ and interpolate
at $t=0$ from $r+2$ distinct nonzero values. Thus the leading space
contains every product of $r+1$ copies of one polynomial.
Polarization yields every symmetric polynomial on $r+1$ labels,
since the symmetrizations of products of monomials span that space.

Finally proceed in increasing order $r$ through $R$. Prescribe the
difference from the current logarithm at each order by the construction
above, taking a direct sum. Necessity ensures that the difference has
the required polynomial form. Lower orders are unchanged and this
finite induction proves (1). It does not require one finite tag to
achieve arbitrary prescriptions of unbounded order.

## All powers of the path generator

For $\operatorname{Tr}(T_r^k)$ there is a weighted formula at its
sole order $m=rk$. Draw the circular word $(+^r-^r)^k$ starting at
the first plus. Take all noncrossing perfect matchings of opposite
signs. Traverse the word on a rooted tree, going to a new child on
the first encounter of each match and back to its parent on the
second. At each run of pluses, mark the vertices just before the
run and after each of its $r$ steps. Denote the number of marks at
vertex $v$ by $d_v$. For a fixed set $S$ of $m+1$ colors, the
coefficient on $\hbar^m M_S$ is
$$
       2^m\sum_{\text{matchings}}\;
           \sum_{\sigma:\,\mathrm{vertices}\,\simeq\,S}
                        \prod_v g(a_{\sigma(v)}^{1})^{d_v}.   \tag{5}
$$
Indeed the two traversals of every paired edge in a tree separate
its inside walk from its outside walk. The matching is therefore
noncrossing. Conversely any displayed matching and bijective labeling
gives precisely such a paired walk. The signs record the two distinct
letters, and either orientation of a matched pair gives the same
positive factor. Each vertex receives a mark since every edge
occurs as a plus. Formula (5) also holds after (4), with scalar
arguments transformed accordingly.

For constant $g=1$ the number of matchings is
$\binom{(r+1)k}{k}/(rk+1)$. In detail the initial $r$ pluses close
in reverse order against minuses. At depth $j$, counted from one,
the closing step must descend from $j$ to $j-1$, since the intervening
subword is balanced. Its position in a period is therefore fixed.
The $r+1$ remaining intervals have lengths divisible by $2r$ and
are cyclic shifts of repetitions of the same word. Conversely any
weak composition of $k-1$ into these $r+1$ interval sizes in periods
uniquely places the closing steps. The generating series $H$ counting
matchings by periods consequently satisfies $H=1+tH^{r+1}$. Lagrange
inversion gives the displayed count. At this specialization (5) is
$2^{rk}(rk+1)!\binom{(r+1)k}{k}/(rk+1)$. Multiply by
$(-1)^{k-1}u^k/k$ for the contribution to the logarithm.

## Exact signed checks

The [program](unit_log.py) tests the full noncommuting matrices
$$
      B'=B+C^2,\qquad A'=A+(B')^2,\qquad C'=C+(A')^2
$$
in (2), using $g(z)=2+z$. For $1\le rk\le4$ it tests **every**
order $1\le m\le4$ on $m+1$ labels. The scalar diagonal entries
at zero-based label $i$ are $2+i(i+1),1-2i,i^2-3$. Independently
of the noncrossing enumeration, on each labeled spanning tree
orient every edge and set $C_{ij}=B_{ji}=t$ in that orientation,
all other off-diagonal entries zero. Antisymmetrize over orientations.
Every surviving edge must be used, and a closed walk on a tree
uses each equally often in both directions. Thus the coefficient
of $t^{2m}$ uses each exactly twice and gives the full signed
pairing after multiplication by the covariance factors.
The traces are even of degree at most $k(4+18r)\le88$. The checks
use integer matrices, exact interpolation in $t^2$, and all 145
trees on these label sets. The [record](unit_log.json) includes
the signed results and the matching counts through $rk=10$.

~~~sh
python3 -B unit_log.py | cmp - unit_log.json
~~~
