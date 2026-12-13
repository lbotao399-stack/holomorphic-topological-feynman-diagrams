# Higher Wilson powers and their exact spectra

This is an independent check of the [two-power crossing](../../explore/line-defects/4d-cs-crossing/powers/README.md).
It gives the eigenvalues and their multiplicities, including the
exceptional ranks. Use the degree and sign pairs $(m,\varepsilon)$,
$(n,\delta)$, the exchange sums $S_r$, the angular variable $u$
and the shift $d$ of that calculation. The [matrix test](2026-12-13-crossing-powers.py)
uses occupation numbers and records [exact counts](2026-12-13-crossing-powers.json).

## Two-input checks

For symmetric powers use homogeneous monomials with occupations
$k_1,\ldots,k_N$ summing to $m$. The operator for $E_{ij}$ moves
one unit from $j$ to $i$ with coefficient $k_j$. In an exterior
power occupancies are zero or one. An allowed off-diagonal move
has sign $(-1)^{\sum_{\min(i,j)<s<\max(i,j)}k_s}$, and a diagonal
unit acts by its occupancy.

The [ordered integral](../../explore/line-defects/4d-cs-crossing/quantum-line/README.md)
pairs six words in the three insertions $c,d',e$ with
$\operatorname{Tr}([[a,c],d'][b,e])$. Here $d'$ denotes the
middle Lie algebra argument. Use ordinary matrix units and
perform the entire $e$ contraction first. By cyclicity, it
replaces that slot in each ordered word by $[[[a,c],d'],b]$.
The other two insertions are the trace duals of $c,d'$. Scalar
subtractions are killed by the brackets. Sum the represented
words first with weight one and then with weight two for $d'$
in the middle and minus one otherwise. The two results in the
occupation bases are
$$
 [N^2+6m^2+6\varepsilon(m-1)N]\rho([a,b]),\qquad
 2N^2\rho([a,b]).
$$
The checks run over all pairs $a,b$ of matrix units, for ranks
2 through 4 and both powers through degree 4 whenever defined,
giving 991,626 matrix entries. The corresponding integral weights
are $1/72$ and $1/(48\pi^2)$. Dividing their sum by the tree
factor two gives the claimed second derivative coefficient.

For the higher Ward argument, equivariance alone need not remove
two separate matrix insertions. The cyclic identity supplies exactly
the additional condition. Each scalar entry of the difference of
the bilinear maps for two positive degree splits vanishes on
$([a,c],a)$. Its trace-dual linear map commutes with its argument.
Polarizing with a regular diagonal matrix gives the off-diagonal
coefficients as the ratios of the diagonal differences. Their
equality follows by adding differences, or by reversal in rank two.
The remaining diagonal term on each matrix unit commutes with
every off-diagonal unit by polarization, so is traceless scalar
and hence zero. The difference is therefore a multiple of the
trace pairing. As a second check, in rank $N\ge m+2$ one can
distinguish the three untraced contributions on a transition from
label $w$ to $u$ with $m-1$ other distinct labels. Against a
diagonal $a$, the commutator, same-slot anticommutator and
different-slot terms give $a_w-a_u$, $a_w+a_u$ and the sum of the
other occupied entries. These can be varied independently for
$m>1$ using one unused label. In the alternating middle split
the latter two terms are forbidden. The cyclic identity kills
the remaining trace multiples by additivity and reversal.
Thus the recursion uses a single scalar on every nontrivial power.
A determinant power has zero Lie algebra action.

## Signs and the degree filtration

Write $v=u/\hbar$ and $X=S_1$. A difference of two solutions
starting with $v^{-p}Z$ for even $p$ gives $2Z=0$ by the first
return equation. For odd $p$, the reversed second argument gives
$$
 (-v-N)^{-p}=-v^{-p}+pN v^{-p-1}
       +\text{terms of degree at most }-p-2.
$$
Subtracting the first equation at degree $-p-1$ therefore yields
$pNZ$ **plus** the difference of ordinary and reversed products.
On joint invariants the latter is
$-\sum_{i,j}[L_{ij},[L_{ji},Z]]$ with $L_{ij}$ acting on the
first power. The central subtraction in the exchange drops out.
On a fixed matching $g$ the first commutator is $D_{ij}g$ where
$D_{ij}$ is the sum over occupied first positions minus the sum
over their partners. The contracted commutator with $D_{ji}$
sums to zero. In $\sum D_{ij}D_{ji}g$ the diagonal and internal
transposition terms give $2rN+r(r-1)(\varepsilon+\delta)$ times
the matching after summing. The $r^2$ choices across the two
occupied sets each reduce the number of exchanges by one.
The ratio of matching counts at $r$ and $r-1$ is
$(m-r+1)(n-r+1)/r$. This gives the lower term
$2r(m-r+1)(n-r+1)S_{r-1}$ with positive sign. Opposite characters
require only $r=1$, since interchanging two matched pairs kills
the sum at $r\ge2$. Thus the possible zero at $p=3,N=4,r=2$
for two exterior squares cannot be removed by fixed-rank division.
Laurent-polynomial dependence at each order supplies the missing
identity by specialization from large integer ranks.

In the full product, transposition in the second block reverses
the row order. Within a row the second-block letters occupy
different columns, so the column order stays fixed. Reversing
both sets of labels in the second word reverses the remaining
order and negates all individual shifts. The two reversals have
the scalar sign $\varepsilon^{m(m-1)/2}\delta^{n(n-1)/2}$
on the powers, which occurs twice. In the contraction
$\sum_{k,l} F_{a l,k d'}G_{k c,b l}$ on signed external inputs,
preservation of the first power by $G$ restricts $k$ and preservation
of the second by $F$ restricts $l$. These two facts suffice for
the reversed product. Transposition by itself need not preserve
both powers.

An independent multiplication rule, valid through $r=\min(m,n)$
for equal signs and through $r=1$ for opposite signs, is
$$
 XS_r=(r+1)S_{r+1}
  +r[\varepsilon(m-r)+\delta(n-r)]S_r
  +r(m-r+1)(n-r+1)S_{r-1}.
$$
A disjoint exchange can be removed from the resulting matching in
$r+1$ ways. A single overlap leaves one internal transposition
on the block of the free position, contributing its character.
A double overlap is the same count as in the double commutator.
The next matching sum beyond the stated range is zero.

The replay builds $X$ from the two occupation actions, computes
every $S_r$ by this multiplication rule, and evaluates the adjoint
Casimir from the first action alone. It checks both returns after
clearing denominators at $2mn+1$ different integer arguments
$2v$, sufficient for the polynomial degrees. Across 23 pairs this
gives 6,644,158 entries, including determinant lines and both
exterior squares in rank four.

## Spectrum at equal signs

The scalar common to every eigenvalue is the product of the
defining scalar factors in the [formula](../../explore/line-defects/4d-cs-crossing/powers/README.md).
The following eigenvalues are of the rational matrix remaining
after removal of that product. For any variable $y$ put
$(y)_r=\prod_{j=0}^{r-1}(y+j)$, including $(y)_0=1$. At equal
signs set
$$
 y=\varepsilon(v-d)=\varepsilon v-\frac{m+n-2}{2}.
$$
For each integer $0\le q\le\min(m,n)$ use the dimension function
$D(j)=\binom{N+j-1}{j}$ for the symmetric case and
$D(j)=\binom Nj$ for the exterior case, with $D(-1)=0$.
The eigenvalue and multiplicity are
$$
 \boxed{\frac{(y-1)_q(y+n)_{m-q}}{(y)_m}},\qquad
 \boxed{D(q)D(m+n-q)-D(q-1)D(m+n-q+1)} .
$$
The exterior case retains exactly $m+n-q\le N$. The symmetric
case retains every $q$ for $N\ge2$.

To prove the formulas start with distinct tensor labels, partitioned
by the set $A$ of $m$ labels in the first block. For exterior
powers multiply the ordered two-wedge basis vector by the sign
of the list consisting of $A$ followed by its complement, each
in increasing order. A swap between blocks then contributes minus
one. Consequently on functions of $m$-subsets the operator
$\varepsilon^r S_r$ sums over all subsets obtained by replacing
$r$ elements, with multiplicity $r!$ for their bijections.

For each $r$ let $U_r$ be the span of the indicators $1_{T\subset A}$
with $|T|=r$. The spaces increase, since summing over one-element
extensions of $T$ gives $(m-r)1_{T\subset A}$. These indicators
are linearly independent at $r\le\min(m,n)$. Indeed, subtract
the putative relation on two sets differing by a swap of $i,j$.
The resulting coefficients on $(r-1)$-sets in the remaining
$m+n-2$ labels are differences between the two coefficients with
$i$ or $j$ adjoined. By induction all differences vanish, and a
constant coefficient must be zero. This also shows the last
space is the full function space by counting dimensions.

The single exchange has the exact action
$$
 \varepsilon X 1_{T\subset A}
 =[(m-r)(n-r)-r]1_{T\subset A}
   +(m-r+1)\sum_{j\in T}1_{T\setminus\{j\}\subset A}.
$$
The diagonal values are distinct. To read an eigenvalue on the
$q$-th level, take disjoint pairs of labels $(a_j,b_j)$ for
$1\le j\le q$ and multiply their indicator differences
$1_{a_j\in A}-1_{b_j\in A}$. The product vanishes unless each
pair is separated. Summing over replacements still vanishes at
a nonseparated pair by swapping its two labels. On a separated
set choose $j$ pairs to flip and $r-j$ replacements among unpaired
labels. The resulting eigenvalue of $\varepsilon^r S_r$ is
$$
 r!\sum_{j=0}^r(-1)^j\binom qj
    \binom{m-q}{r-j}\binom{n-q}{r-j}.
$$
For $r=1$ it is $(m-q)(n-q)-q$. The multiplication rule makes
every $S_r$ a polynomial in $X$, so this gives the value on the
entire level.

Divide by $(y)_r$, sum in $r$ and put $k=r-j$. The inner sum
is
$$
 \sum_{j=0}^q(-1)^j\binom qj\frac{(k+1)_j}{(y+k)_j}
  =\frac{(y-1)_q}{(y+k)_q}.
$$
This follows by expanding $(1-t)^q$ against the beta density
of parameters $k+1,y-1$ for $y>1$, then by rational identity.
The full answer is therefore
$$
 \frac{(y-1)_q}{(y)_q}
 \sum_{k\ge0}\frac{k!\binom{m-q}{k}\binom{n-q}{k}}{(y+q)_k}
 =\frac{(y-1)_q}{(y)_q}\frac{(y+n)_{m-q}}{(y+q)_{m-q}} .
$$
The last equality is the same finite identity, polynomially
continued in the first beta parameter to $-(n-q)$ with total
parameter $y+q$. The replay tests all 366 eigenvalues through
$m,n\le9$ by exact rational arithmetic.

For repeated tensor labels fix their multiset. Relabeling distinct
positions with equal values identifies the basis vectors in each
orbit of those permutations, with the permutation sign in the
exterior convention above. The exterior orbit vanishes precisely
if a label repeats within a block. Indeed such a repetition gives
a transposition fixing the subset with negative sign. Otherwise
one obtains one nonzero signed basis vector per orbit. This
relabelling commutes with every exchange sum. Over characteristic
zero one can take the quotient separately on each invariant
eigenspace, since $X$ is symmetric on the distinct-label space
and has distinct diagonal values on the successive levels.
The independent indicator basis of $U_q$ is permuted in exactly
the same way as $q$-subsets, again with the sign in the exterior
case. Its orbit count over all multisets is therefore the number
of pairs of allowed words of lengths $q,m+n-q$, namely
$D(q)D(m+n-q)$. Subtraction gives the multiplicity above.

## Spectrum at opposite signs

Here $X^2=mnI+[\varepsilon(m-1)+\delta(n-1)]X$. For the two
possible values $\lambda=\varepsilon m,-\varepsilon n$ of $X$
the rational crossing has eigenvalues $1+\lambda/(v-d)$.
Writing $D$ for the dimension of the product of the two powers,
their multiplicities in that order are
$$
 \frac{Dn(N+\varepsilon m)}{N(m+n)},\qquad
 \frac{Dm(N-\varepsilon n)}{N(m+n)} .
$$
Indeed the trace of $X$ is $Dmn/N$, by summing the two diagonal
occupation actions. The replay checks the predicted multiplicities
for both sign regimes by traces of consecutive powers of $X$.
For an exterior degree $N$ paired with a degree $n$ of either
sign, the only remaining rational eigenvalue is
$(v+(N+n)/2)/(v+(N-n)/2)$. Multiplying the defining scalar
identity over the other $n$ shifts gives its reciprocal, so
the full crossing is the identity.

~~~sh
python -B notes/reviews/2026-12-13-crossing-powers.py | cmp - notes/reviews/2026-12-13-crossing-powers.json
~~~
