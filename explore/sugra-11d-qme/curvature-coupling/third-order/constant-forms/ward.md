# A seven-input curvature primitive with constant two-form symmetry

Let $J$ be the [unit curvature cocycle](../../README.md#closing-the-vertex-under-the-cubic-differential)
and $g$ the source cubic coupling. The [second-order existence result](../../second-order/README.md)
gives a primitive in the potential complex. Here we construct one on
**strict field strengths**. Each monomial has at least two derivatives
on each divergence-free vector $X$ and at least one derivative on each
closed two-form $F$. We give every coefficient in [ward.json](ward.json).
In this space of seven-input invariant symbols the primitive is unique
modulo total derivatives.

An application concerns the [third-order comparison](../README.md).
The representative obtained here makes $\{J,K\}$ a closed ten-input
field-strength cochain killed by all constant two-form insertions.
It follows by the [constant insertion theorem](README.md) that, for
this choice, equality of the full symbols of the graph and the
calibrated curvature contribution at **one and three two-forms**
suffices for equality at every count on the strict locus. The construction
does not assert that those lower symbols agree.

## 1. Equations on the seven-input symbol

On the strict locus the differential is
$$
 Q_g X=-X\cdot\partial X+g(F\wedge F)^\sharp/2,\qquad
 Q_g F=-\mathcal L_X F .
$$
Here the superscript $\sharp$ identifies four-forms with vectors by
contraction into the source volume. Use the canonical sign $\sigma$
of the [one-potential calculation](../README.md#signs-and-dependence-on-the-second-order-primitive).
The primitive and the sign used in our table are related by
$$
 K=-\sigma\sum_{w=1,3,5,7}g^{(w-1)/2}P_w,\qquad
 Q_g K=-\{J,J\}/2.
$$
Each $P_w$ is a fully polarized integrated symbol, alternating on
$7-w$ vector waves and symmetric on $w$ two-form waves. A form wave
with momentum $p$ has polarization $p\wedge\alpha$. The determinant
exponent is $(3+w)/2$. The associated number of holomorphic derivatives
on vectors and **potentials** together is $(29+w)/2$.
Principal weight, counting a vector derivative of order $j$ by $2j-2$
and a form derivative of order $j$ by $2j-1$, is fifteen.

For $P_1$, integrate by parts off the potential, leaving its
six-vector current $P$. Dependence only on the field strength makes
this current divergence-free. Impose
$$
 dP=j\circ j
$$
with exactly the [current, composition and differential](../README.md#the-term-that-enters-the-pairing)
of the one-potential calculation. This enforces the primitive equation
at one form with the sign displayed above. Since all six vector jets
have order at least two even after the integration by parts, $dP$ is
a relative current. Indeed a constant vector acts by the total
translation and a linear divergence-free vector by the infinitesimal
special linear transformation. Its target dimension is 358. We use
the same 390 separating tests as the [certified current calculation](../README.md#exact-construction-of-the-six-current).

Next require infinitesimal invariance under every constant two-form $f$.
For $m=8-w$ take $m$ vector and $7-m$ form waves. Label the vectors
from zero and write the following equality at unit coupling,
$$
 \sum_{i=0}^{m-1}(-1)^i
 P_w(X_{\widehat i};\,p_i\wedge\iota_{u_i} f,F)
 =
 \sum_{j=m}^{6}
 P_{w-2}((f\wedge F_j)^\sharp,X;\,F_{\widehat j}).
 \tag{1}
$$
Here $u_i$ is the polarization of $X_i$. Each replacement retains
its momentum. Inserted vectors on the right are transverse, since
$F_j$ already contains $p_j$. The right side for $w=1$ is zero.
Equation (1) is exactly $\iota_f Q_g K=0$ after removing the common
coefficient at each power of $g$. The vector variation contributes
with positive sign from the two possible placements of $f$ in
$gF\wedge F/2$. The form variation contributes with negative sign
from $-\mathcal L_{X_i}f$. Moving the selected odd vector past the
other odd vectors to its prescribed position in the list has sign
$(-1)^{m-1-i}=(-1)^i$. There are no divided-power multiplicities on
the polarized equations. The scalar $g$ on the right restores the
same coupling power as the left.

Both sides have at least two derivatives per vector and one per form
apart from the fixed $f$. In particular changing a differentiated
form to $p_i\wedge\iota_{u_i} f$ contributes an extra derivative
on the vector. Changing a twice-differentiated vector to
$(f\wedge F_j)^\sharp$ differentiates the remaining form twice.

## 2. Why these equations imply the full primitive equation

Consider the integrated strict residual $Q_gK+\{J,J\}/2$. It is closed
by the square-zero identity and Jacobi. Its one-form part is zero by
the current calculation. Its first summand has zero constant two-form
insertions by (1).

For the second summand, the two Euler derivatives used in the bracket
can be taken at independent momenta of all the remaining slots,
eliminating the momentum of the varied slot. The initial $J$ vertices
are invariant under exact one-form shifts [also off the vector
constraint](../../second-order/README.md#3-from-the-bracket-to-a-local-primitive).
Each remaining potential has at least **two** powers of its own
momentum. Indeed, for the four-vector vertex both the volume
determinant and the determinant of the pairings vanish when the
potential momentum is zero. The four vector momenta then sum to
zero, giving a row dependence in both determinants. For the other
vertices the two volume determinants involving the common four
momenta each vanish if any one of the five momenta is zero. This
argument works also for a remaining vector at these vertices.
Polynomial exact-shift invariance in each remaining potential slot
therefore expresses its dependence through at least one derivative
of $F$: use exactness of the one-momentum exterior Koszul complex
in each homogeneous degree, with one power used to form $F$.
Independence of the slot momenta permits doing this in every slot.

The strict bracket thus has the required form dependence and
horizontality. The density corrections do not alter this conclusion.
They belong to the ideal of the density fluctuation, divergence and
their jets. The potential and scalar derivatives of these corrections
vanish on restriction, and the vector derivative there is a gradient
paired with a divergence-free current. This is the same argument as
in the [strict bracket construction](../../second-order/README.md#3-from-the-bracket-to-a-local-primitive).
Both $J$ and the constructed $K$ have scalar-free strict representatives.

The residual has eight inputs. The [balanced eight-input test](../../../../../notes/reviews/2026-12-13-constant-forms.md)
now forces every sector to vanish. At three forms it uses the full
simultaneous six-position rank with the additional momenta already
balanced. At five and seven forms the four- and two-position ranks
apply. This proves the primitive equation without assuming any
uncomputed higher component of $\{J,J\}$ vanishes separately.
The [density homotopy](../../density.md#the-kernel-of-restriction)
then gives an all-arity potential lift.

The same Euler-derivative argument shows that $\{J,K\}$ is represented
on strict field strengths with constant insertion zero. The explicit
$K$ is already built from differentiated two-forms. Jacobi using the
primitive equation gives closure. Hence the ten-input restriction
theorem applies to the physical comparison. The [value on the measured
cycle](../README.md#both-cycles) remains $3\,483\,648$ by the proved
independence of the primitive.

## 3. Sizes of the spaces

Count integrated symbols modulo the five momentum conservation
relations. Use the truncated vector module $X_{\ge2}$ from the
[momentum vanishing lemma](../uniqueness/README.md#a-momentum-vanishing-lemma).
For the form module keep only $F_{\ge1}$. Its quotient in the full
module is finite length, so the same exact sequence as for truncated
vectors gives one unit of Koszul vanishing per slot. With seven slots
all five momentum components are regular. Furthermore removing each
truncation is injective on the final quotient: the other six slots
give vanishing in exterior degree four even after tensoring with
the finite-length quotient. The free-potential embedding for forms
and transverse detection are therefore valid also with these bounds.

The [character calculation](dimensions.py) uses the
[translation-row character method](../uniqueness/README.md#how-to-verify-the-character-table).
For exterior degree $s$ of the five translations and $b=0,1$
distinguished constant forms, use seven positive jet costs summing
to $5+2s+b$. Each translation contributes principal weight $-2$ and
the constant form contributes $-1$, so the resulting weight before
restoring the translation volume is five. Multiply the seven-jet
character by $\Lambda^s V^*$ and, for $b=1$, by $\Lambda^2V$ in
the reversed index convention. The Weyl coefficient on the scalar
weight $(1+w)/2$, with $w=7-x+b$ and $x$ the number of vector waves,
is exact at fourteenth roots. Indeed after Weyl multiplication and
centering, the negative exponent is bounded by
$4+x+\mathbf1_{s>0}+(1+w)/2<14$. The five exponents sum to zero.
Filter by roots and take the alternating sum with sign $(-1)^{5-s}$.
The [receipt](dimensions.json) includes each of the six dimensions
before this sum.

| Vector slots | Unknowns | First equation tests | First equation rank |
|---:|---:|---:|---:|
| 6 | 67 | 390 | 67 |
| 4 | 585 | 660 | 585 |
| 2 | 497 | 540 | 497 |
| 0 | 31 | 60 | 31 |

Here the six-vector row solves the current equation, the others solve
(1) with the preceding row fixed. These ranks give uniqueness with the
stated derivative bounds.

| Vector slots in (1) | Separating tests | Output dimension | Evaluation rank |
|---:|---:|---:|---:|
| 7 | 96 | 80 | 80 |
| 5 | 3060 | 2949 | 2949 |
| 3 | 7296 | 6940 | 6940 |
| 1 | 1920 | 1798 | 1798 |

## 4. Reconstructing the symbols and the proof

The [orbit generator](symbols.cpp) constructs the unknowns and independent
witness columns for the output spaces. Each column uses one pairing with
each vector, and determinants of five covectors. Each momentum occurs
at least twice. A two-form wave is represented by the pair $(p_i,\alpha_i)$,
a constant two-form by two additional covectors. Place each such pair in
a determinant, or place its two members separately and antisymmetrize
the two placements. The latter operation specifies which occurrence of
a repeated momentum belongs to the pair. Alternate the vectors and
symmetrize the ordinary two-form waves by summing over permutations.
The constant two-form is fixed. The output witnesses have their own
columns. No spanning assumption on the trial generator is used.

For reproducibility the generator uses a fixed Mersenne Twister stream
with seed 6365 for columns, 71203 for waves. In the [receipt](ward.json)
the zero-based lists under `basis` select the columns of the unknowns by
their serial numbers. Pair them in that order with the numerators and
common denominator for the same vector count. All input and output
evaluation ranks are recorded modulo 11. Each modular full-rank test
lifts because the columns and waves are integral and satisfy the
transversality and conservation constraints over the integers.

The [integer evaluation](ward.cpp) regenerates the selected columns
and evaluates the two sides at those very same output tests. The
[solver](ward.py) chooses an invertible square via row reduction
modulo 1229, solves over the rationals, then checks every row by
integer matrix multiplication. Thus the equations hold on the full
invariant spaces. The large tables are regenerated in a stream.
Their hashes include the trailing space before each Ward-row newline.

~~~sh
python3 -B dimensions.py | cmp - dimensions.json
g++ -std=c++17 -O3 -march=native symbols.cpp -o /tmp/constant-symbols
g++ -std=c++17 -O3 -march=native -ftrapv ward.cpp -o /tmp/constant-ward
python3 -B ward.py /tmp/constant-symbols /tmp/constant-ward | cmp - ward.json
~~~
