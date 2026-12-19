# The rank-three differential and the free nine-field term

Use the [nine-dimensional equation](README.md) with
$\mathfrak{sl}_3$ colours. The invariant integrated Chevalley–Eilenberg
groups at the momentum multidegrees indicated by subscripts are
$$
 \boxed{
 H^7_{(2,2,2,2)}=0,\qquad
 H^9_{(3,3,3,3)}=\mathbb C,\qquad
 H^{10}_{(3,3,3,3)}=0 .}
$$
Here invariance includes $SL_4$. These equalities hold both with
all ghost jets and with only positive jets. The generator at arity
nine is odd under $X\mapsto-X^{\mathsf T}$. This proves existence
at order three and reduces the freedom entering order four to one
scalar modulo classical boundaries.

## Dimensions and differential ranks

First use only positive jets. Let $k$ count determinant factors in
the momentum polynomial, $n$ the arity, and $\delta_{\rm CE}$ the
classical differential. The two rank columns are outgoing ranks
on the positive and negative eigenspaces of negative transpose.

| $k$ | $n$ | Cochains | Rank $+$ | Rank $-$ | Cohomology |
|---:|---:|---:|---:|---:|---:|
| 2 | 5 | 1 | 0 | 1 | 0 |
| 2 | 6 | 1 | 0 | 0 | 0 |
| 2 | 7 | 3 | 3 | 0 | 0 |
| 2 | 8 | 4 | 0 | 0 | 1 |
| 3 | 5 | 1 | 0 | 1 | 0 |
| 3 | 6 | 6 | 3 | 2 | 0 |
| 3 | 7 | 37 | 23 | 9 | 0 |
| 3 | 8 | 102 | 31 | 39 | 0 |
| 3 | 9 | 131 | 19 | 41 | 1 |
| 3 | 10 | 84 | 15 | 9 | 0 |
| 3 | 11 | 35 | 11 | 0 | 0 |
| 3 | 12 | 11 | 0 | 0 | 0 |

For the [dimension calculation](dimensions.py), take the trace of
the alternating projector one permutation type at a time. A cycle
of length $j$ has colour and momentum factors
$$
 \left(\sum_{\substack{1\le i,h\le3\\\mathrm{matrix\ units}}}
          (x_i/x_h)^j-1\right),
 \qquad
 \left(\prod_{i=1}^4(1-z_i^j)^{-1}-1\right)
$$
at diagonal colour and coordinate variables $x,z$. The first
subtraction removes the scalar matrix and the second removes the
constant jet. Multiply by $\prod_{i=1}^4(1-z_i)$ for balancing,
by positive Koszul exactness. For a partition with $m_j$ cycles
of size $j$, multiply the cycle factors with those multiplicities
and weight by the permutation sign divided by $\prod_j j^{m_j}m_j!$.
Sum over partitions of $n$. Extract the constant colour character
and $\det^k$ in the four coordinates. Explicitly for either list
of variables $u$ multiply by $\prod_{i<h}(1-u_i/u_h)$ before taking
the coefficient of the required common powers, by the Weyl formula.
The code expands these two finite alternants by permutations.
For positive jets $n>4k$ is impossible. At $n\le4$ momentum
conservation leaves fewer than four independent covectors, so all
determinants vanish. At these weights the positive quotient injects
into the ordinary momentum quotient by the
[degree bound](README.md#positive-derivatives).

For the ranks, a digit in a trace word indicates the derivative
indices to consume. Write it in binary, with bit $j$ starting
at zero for determinant $j+1$. The four occurrences of a bit
contract in word order against the four-index volume. A vertical
bar separates traces. Thus `6` differentiates the same ghost in
the second and third determinants. A word gives an actual
invariant density before polarization. The cochain alternates
the labelled inputs without a factorial. On waves, each bit
supplies one determinant of its four momenta.

In the differential split a digit into two nonempty disjoint bit
sets in all orders, preserving the trace and using the sign
$(-1)^{i+1}$ at position $i$ counting from zero across all
traces. This follows by differentiating $\delta_{\rm CE}c=-c^2$.
Empty sets cancel by the simultaneous adjoint action.
[The word routine](words.py) also checks the square directly
before imposing the momentum and trace identifications.

For each sign use the identity plus or minus negative transpose
on all arguments. A trace reverses, with one minus sign per argument
and the antisymmetry sign for reversing the positions in that
trace. The [integer evaluator](wedge.cpp) uses off-diagonal matrix
units and diagonals $3E_{ii}-\mathbf1$. At each trace it enumerates
all assignments with successive column and row indices equal,
including the closing pair. Each diagonal assignment uses the
corresponding entry, and the permutation of the full list supplies
its sign. The momenta are integers with zero sum. The
[replay](certify.py) gives nonzero minors modulo 1009, hence lower
bounds over characteristic zero. The two images have opposite
eigenvalues, so these bounds add. For example in degree ten,
$$
 (19+41)+(15+9)=84 .
$$
Every adjacent sum exhausts the indicated cochain dimension except
at the two nonzero cohomology entries. Each of the rank bounds at
these two entries is already sharp by exhaustion in its other
adjacent degree. Thus no spanning assumption on the sampled
words or evaluation points is necessary.

## The surviving direction

Take the following signed sum and subtract its negative-transpose
transform.

| Coefficient | Trace word |
|---:|---|
| $-1$ | `16\|13\|52\|442` |
| $-1$ | `11\|46\|23\|254` |
| $2$ | `36\|11\|64\|421` |
| $1$ | `64\|22\|11615` |

The differential evaluated on the 84 integer tests used for its
negative image is exactly zero **over the integers**. On the same
tests the rank-41 minor has residue 800, so these evaluations are
injective on the whole negative image by the proven upper bound.
This proves closedness. Appending the nine-field expression to
the arity-nine negative boundaries increases the rank from 39 to
40, with minor residues 244 and 223. This proves non-exactness.
The word therefore spans the one-dimensional freedom. It does
not specify a particular inhomogeneous solution.

## Allowing undifferentiated ghosts

Filter by at least $m$ positive letters, including in the four
total-momentum Koszul resolution. On the associated graded, the
undifferentiated slots are constant, since differentiating one
increases $m$. Positive Koszul homology at exterior degree $i>0$
requires $i+m\le4$ and internal degree $i+m$. The internal degree
here is $4k\ge8$. Consequently the associated graded of the
integration quotient consists of the positive quotients tensored
with the exterior algebra of the undifferentiated ghost. This
uses a finite filtration in each degree.

The part of the classical differential preserving $m$ is the
constant Lie algebra differential with coefficients in the positive
quotient. Its cohomology is that of $\mathfrak{sl}_3$ with scalar
coefficients tensored with the invariant positive quotient, by
complete reducibility and the Casimir contraction on nonsinglets.
The next differential on this row is precisely the positive one.
For example one represents a row element by an invariant positive
density times a closed constant cochain. The constant action then
vanishes and the remaining differential acts on the positive
letters. Changing that density by a divergence changes the product
by a term of higher positive count modulo divergences.

At $k=2$ positive cohomology is concentrated at $m=8$.
At $k=3$ it is concentrated at $m=9$. Thus no further differential
can act. The constant factor begins with the scalars in degree zero
and has zero degree-one cohomology, since $\mathfrak{sl}_3$ is
perfect. This gives the three claimed groups. In particular the
displayed nine-field word survives even allowing undifferentiated
ghosts in a putative primitive.

For a check, omit the constant-jet subtraction from the momentum
character to count all cochains. Successive subtraction of the
incoming rank and the proved cohomology dimension gives the outgoing
rank, starting in arity five with zero incoming rank.

| $k$ | Arity | Cochains | Incoming | Outgoing |
|---:|---:|---:|---:|---:|
| 2 | 7 | 14 | 1 | 13 |
| 2 | 8 | 46 | 13 | 32 |
| 3 | 9 | 1,296 | 321 | 974 |
| 3 | 10 | 3,161 | 974 | 2,187 |

In particular the full $B^7$ at momentum degree eight has dimension
one, although its positive-jet counterpart is zero.

## Reproduction

From this directory with Python 3.11 or newer and a C++17 compiler
supporting 128-bit integer accumulation,

```sh
tmp=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -ftrapv wedge.cpp -o "$tmp/wedge"
python3 -B certify.py "$tmp/wedge" | diff - certify.log
```

[Results](certify.log). The modular paths reduce determinants
before multiplying at most three, with magnitude at most $1008^3$.
The exact path checks the determinant bound 512 and the 64-bit
output range after accumulation. All samples and words are
generated from fixed integer seeds.
