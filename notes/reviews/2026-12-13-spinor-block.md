# Zero-momentum physical complex by irreducible blocks

I checked the [zero-momentum computation](../../explore/sugra-11d-qme/curvature-coupling/linear/zero.md)
using a decomposition of the open gauge term and tensor types for
the images. The five-form coefficients are those of
[Michishita, (3.21)](https://arxiv.org/pdf/1606.08171#page=8)
multiplied by $144$ after removing their common scalar. The
two-vacuum bilinears with fewer than five legs vanish. Keep
the same Clifford convention and the same reduction of the
Lorentz pairs as in the computation.

## The two rectangular maps

The one- and two-generator words on the vacuum span precisely
exterior degrees zero, one and two. Indeed the real leg gives the
vacuum, and the unbarred letters give every basis one- and two-vector.
Consequently the spinor ghost map has rank $1+5+10=16$. The
independent inputs have exterior degrees five, four and three.

For the gravitino map denote the ten barred and unbarred directions
by $\bar i,i$ and the real direction by $t$. The metric image is
the space of symmetric tensors with the barred-barred block deleted.
The six independent linear functionals on the spinor obtained from
one generator supply arbitrary values in the five unbarred and one
real rows before symmetrization. Their antisymmetric contraction
into the Lorentz action on the vacuum uses only the entries with
one barred index, already determined by those metric rows.

The extra three-form coordinates are precisely the triples with
two or three unbarred indices. They are freely supplied by testing
exterior degree three of the spinor against two creation operators
and choosing the remaining covector index. No spinor used for the
metric is needed. A two-generator word with two barred legs or
with a barred and a real leg kills the vacuum. A mixed word with
one unbarred and one barred leg gives a scalar multiple of the
vacuum, proportional to the index pairing. With one unbarred leg,
one real and one barred, the remaining contributions thus use
only the real-real and unbarred-barred metric rows. With two
barred legs and one unbarred they use the real-barred rows.
This accounts for the whole image. The independent counts are
$$
 (66-15)+\binom53+\binom52(5+1)=51+70=121.
$$

## A factorization of the symmetric open block

Write $u_{\mu,S}$ for the coordinate on the dual vector-spinor
in direction $\mu$ and exterior basis word $S$. Use $0$ for the
empty word, $i$ for a singleton and $ij$ for the signed exterior
pair in the written order. On two arguments $u,v$ form the
five-by-five matrices $U=(u_{i,j})$ and $V=(v_{i,j})$.
Write $x=\operatorname{tr}U/5$, $y=\operatorname{tr}V/5$,
and $U_0=U-xI$, $V_0=V-yI$. Define the five linear functionals
$$
 l_i(u)=3\sum_{j\ne i}u_{j,ij}+12u_{\bar i,0}-6u_{t,i}.
$$
With the integer normalization in the [open term](../../explore/sugra-11d-qme/curvature-coupling/linear/zero.md)
the bilinear form divided by $768$ is exactly
$$
 \sum_i\big[u_{i,0} l_i(v)+v_{i,0} l_i(u)\big]
 -9\operatorname{tr}(U_0 V_0)
 +5(x-u_{t,0})(y-v_{t,0}).
$$
To verify the identity build the five creation matrices as tensor
products of the two-state raising matrix, with the parity matrix on
all lower-numbered factors. Twice their transposes are annihilations.
The five annihilations anticommute, so in the first term of the
formula for the matrix one can sum over ordered initial pairs,
using the sorted complement with multiplier $3!$. In the two
middle terms use single initial labels with multiplier $4!$.
The last term only requires the sorted word with multiplier $5!$.
The [integer replay](2026-12-13-spinor-block.py) uses those four
expressions directly and compares all $352^2=123904$ entries
with the factored form, including the 116 nonzero entries.

The $u_{\bar i,0}$ coefficients certify independence of the five
$l_i$ from each other and from the other displayed coordinates.
The traceless trace pairing has rank 24. Hence the total is
$2\cdot5+24+1=35$. In particular the real-direction scalar must
be combined with the matrix trace before counting.

## Cohomology

The first two maps and their duals together with this symmetric
term have rank $2(16+121)+35=309$. Their images compose to zero.
For instance all spinor slots entering the last factorization
have exterior degree at most two, whereas the metric and three-form
variations use degrees at least three. The Lorentz shift has image
in degrees zero and one of the supersymmetry ghost.

Subtract the input and output types of these maps with multiplicity,
using the independent coordinates above. In the symmetric block
use the five unbarred vacuum slots, five barred vacuum slots and
the whole matrix type. This counts the representation of each
$l_i$ using the corresponding barred vacuum slot. The real and
matrix trace lines have identical weights. The replay evaluates
this subtraction separately from all matrix ranks and compares it
with the exterior powers of the six nonholomorphic directions
on each twisted field. The result is $1386-2\cdot309=768$ with
all 480 nonempty labels matching. This confirms the algebraic
reduction alone. Intertwining the linear symbols and then the
nonlinear brackets requires additional work.

~~~sh
python -B 2026-12-13-spinor-block.py | cmp - 2026-12-13-spinor-block.json
~~~

[Receipt](2026-12-13-spinor-block.json)
