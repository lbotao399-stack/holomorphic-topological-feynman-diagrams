# Weight ten and the second curvature primitive

I checked the [weight-ten argument](../../explore/sugra-11d-qme/curvature-coupling/weight-ten/README.md) in the continuous, invariant, polynomial jet theory. The absolute field-strength cohomology vanishes in every ordinary degree at principal weight ten. In particular the order-two primitive at the prescribed weights is unique modulo a tree boundary. My checks below use relative planar chains, a cyclic character sum on the full Laurent row, and a separate Python computation of the new horizontal matrices.

## Punctured charts

The [frame check at weight five](2026-12-13-curvature-square.md#frame-transport-and-absolute-planar-chains) used the principal weight only after taking the planar cohomology. The bounded filtrations still apply. For a planar Hamiltonian of degree $d$ the field has order $d-1$, so in the moving frame its dilation exponent is $5(d-2)/2$. The Euler contraction on the decomposable orbit leaves precisely the chains of total $\sum(d-2)=4$.

I took the linear Hamiltonian algebra $\mathfrak{sl}_2$ first. Filtering by the number of other letters gives linear Lie algebra cohomology tensored with invariant chains, with the relative bracket boundary on the next page. The use of invariants follows from complete reducibility and the vanishing of linear Lie algebra cohomology with a nontrivial irreducible finite-dimensional coefficient. Every space here is finite since at most two degree-one letters occur. Relative chains omit the degree-two Hamiltonians.

Write the binary monomial $p^{d-i}q^i$ as $(d,i)$. The raising operator $p\partial_q$ sends it to $i(d,i-1)$. The Poisson bracket with $(e,j)$ is $(dj-ei)(d+e-2,i+j-1)$, dropping constants and linear fields in the relative boundary. On weight zero the raising operator is onto weight two. Its kernel comprises exactly the invariants. Thus the rank of the matrix stacking the raising operator above the relative boundary, less the weight-two dimension, gives the rank of the boundary on invariants. The latter is a complex since the bracket obeys Jacobi and we are on invariants. The calculation gave

| Exterior degree | Weight zero | Weight two | Invariants | Boundary rank |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 0 | 0 |
| 2 | 8 | 8 | 0 | 0 |
| 3 | 25 | 23 | 2 | 0 |
| 4 | 39 | 35 | 4 | 2 |
| 5 | 34 | 32 | 2 | 2 |
| 6 | 14 | 14 | 0 | 0 |
| 7 | 1 | 1 | 0 | 0 |

The two adjacent ranks exhaust every invariant space. This proves punctured acyclicity independently of the absolute planar enumeration.

## Origin and polynomial Koszul homology

Pair each all-negative Laurent monomial of degree $-10-c$ in the constant two-form $f$ with degree $c$ polynomials by residue. Pair $n$ translations with $5-n$ by exterior multiplication. For the differential $\delta$ replacing a translation by the corresponding component of $*(f\wedge f)/2$, the two actions are adjoints up to the exterior-degree sign. Indeed one can apply the exterior derivation to a product of six translation factors, identically zero. Polynomial multiplication transposes directly under the residue pairing.

Here are checks on the polynomial homology used in this step.

* Three Pfaffians suffice for a regular sequence, by the coprime leading monomials $15\cdot24,13\cdot25,12\cdot34$ in the [cone argument](../../explore/sugra-11d-qme/curvature-coupling/even-weights/cone.md#eliminate-translations). Taking these first excludes homology above two translations.
* In translation degree one the Pfaffian resolution gives the generators $Z_i=f_{ij}X_0^j$. Alternating $f$ with $Z$ contracts the odd translation into $f\wedge f/2$ up to sign, so gives precisely the ordinary pair boundaries. The relation obtained by contracting the Pfaffian vector with $Z$ follows by one more exterior multiplication by $f$. Each Pfaffian annihilates homology by the homotopy of adjoining its translation. Thus over the decomposable ring $R$ the degree-$c$ quotient starts from the shape $(c-1,c-1)$ with one free mark. For $c\ge2$ its unwanted summand $(c-1,c-1,1)$ is hit by the three-index alternation, as seen already in $f_{12}^{c-2}(f_{12}Z_3+f_{23}Z_1+f_{31}Z_2)$ with the marks still free. The vertical-strip rule excludes the two-row shape from this image. This leaves $(c,c-1)$ for $c\ge1$.
* In translation degree two the cycle $\kappa=f_{ij}X_0^i X_0^j/2$ generates a free copy of $R$ since boundaries vanish at every simple form and $\kappa$ has all entries of $f$ as coefficients. The dimensions of the two-row shapes $(a,a)$ and $(a+1,a)$ are respectively
  $$
   \frac{(a+1)(a+2)^2(a+3)^2(a+4)}{144},\qquad
   \frac{(a+1)(a+2)(a+3)^2(a+4)(a+5)}{72}.
  $$
  Summing in the grading where translations cost two and $f$ costs one gives
  $$
   \frac{(1+t^5)(1+3t+t^2)-5t^3(1+t)}{(1-t)^7}
   =\frac{(1-t^2)^5}{(1-t)^{10}} .
  $$
  The Euler series therefore leaves no other degree-two classes.

Consequently the Laurent groups on $n=3,4,5$ have dual shapes $(c-1,c-1),(c,c-1),(c,c)$ respectively, omitting shapes with negative parts. In each, the differential preserving the translation number uses only the positive-jet brackets and brackets with one constant form. Transport of the constant form differentiates a coefficient but adds a translation, hence is absent at this step. In particular, the mark in the middle module is unaffected by multiplication by $f$.

## Ambient and reduced character counts

For $n=0,\ldots,5$ and $0\le c\le2n$ I used all partitions of $2n-c$ into parts $t-1$. Here $t=2j$ denotes a closed two-form of order $j$ and $t=2j-1$ a divergence-free vector of order $j$. The degree is $q=n+m-10-c$ for $m$ parts. With $V$ denoting one lower index, use exterior vector powers and symmetric form powers of
$$
 \operatorname{Sym}^j V\otimes V^\vee-\operatorname{Sym}^{j-1}V,\qquad
 \operatorname{Sym}^{j+1} V\otimes V-\operatorname{Sym}^{j+2} V
$$
respectively. Before Koszul homology the coefficient is
$\Lambda^n V^\vee\otimes\operatorname{Sym}^c(\Lambda^2V^\vee)$.
Afterward I evaluated the dual shapes by the two-row Jacobi–Trudi determinant.

I reused [cyclic character arithmetic](2026-12-13-origin-support.py) in the ring of integer polynomials modulo $z^{11}-1$. Evaluate at the five distinct eleventh roots whose product is one, running over all unordered choices. Multiply by the Weyl factor $\prod_{i\ne j}(1-z_i/z_j)$, sum, then divide the value at a primitive root by $11^4$. The unordered choices account for the Weyl group and coincidences have zero factor. To check exactness of the grid, let $x$ count positive vector letters and $h$ be the total index sum of the ambient character divided by five. After removing the determinant power and multiplying by the Weyl factor, each exponent is at least
$$
 -c-\mathbf 1_{n>0}-x-h-4 >-11
$$
on all 253 profiles. The reduced coefficients are subquotients of the ambient coefficients up to a determinant twist, so the same bound applies after centering. Exponents surviving the finite average agree modulo eleven. Their sum is zero, so each is a multiple of eleven and the lower bound forces all to vanish. This proves exact constant-term extraction.

The ambient row has 150 nonzero profiles of total dimension 2,532. The reduced row has 105 of total dimension $6+120+1,448=1,574$. At each fixed jet profile subtracting reduced dimensions and successively subtracting the previously required rank gives nonnegative ranks terminating at zero, with sum 479. This is a dimension consistency check on the Koszul calculation. The polynomial homology argument establishes the actual reduction.

## Horizontal witnesses

For the 30 new profiles I constructed fresh paired tests and invariant contractions. Each test form is the exterior derivative of a monomial one-form. Each vector is a monomial with a possible second term cancelling its divergence. Taylor evaluation restores derivative factorials. Lower slots are assigned to volume determinants, to matching vector indices, and to two symmetric lists. The lists are contracted against the skew coefficient $C$ dual to $f$, summing all bijections, with one extra marked element chosen in the first list for $n=4$. Symmetry of that list kills both the four-index and marked three-index relations. At $C=e_1\wedge e_2$ and mark $e_1$ the nonzero contractions give $(-1)^u l!u!$ for $l$ ones and $u$ twos in the first list. The derivative for a constant-form bracket is the signed sum over deleting one pair. The script checks independent pivots on each profile before testing a single differential entry.

With vectors put first and positions numbered from zero, inserting the vector commutator at the front gives sign $(-1)^{i+j}$, inserting the Lie derivative of a form by vector $i$ gives $(-1)^{i+1}$, and the wedge of two forms gives the positive volume dual. These follow by moving the two chosen arguments through the preceding odd letters in the field-strength differential. A separate recursive sum alternates all assignments of vector tests and symmetrizes the forms. Greedy choices only select witnesses. Signs, Taylor products and contractions use unbounded integers, and only elimination uses the prime $1,000,033$.

For $q=-8,\ldots,0$ the full incoming ranks are
$$
\begin{aligned}
 n=3 &: (0,1,1,0,0,1,0,0,0),\\
 n=4 &: (0,1,5,7,8,15,14,7,3).
\end{aligned}
$$
The reduced-rank bounds over the finite field exhaust the characteristic-zero dimensions with their neighbors. A useful extra check is to keep only the differential at fixed $b=c-1$. For $n=3$ it already suffices. For $n=4$ the only loss is one rank at target $q=-3$. The residual dimensions occur once each at $(q,b)=(-4,2),(-3,1)$. Their existence also follows from the fixed-$b$ Euler characteristics, so the constant-form term really is needed. The $n=5$ profile list matches the [previously verified row](2026-12-13-origin-support.md) exactly. Its rank sum is 724. With the linear-field cohomology restored all three rows remain acyclic, and the two nonzero Čech rows with the punctured result give the claimed absolute vanishing.

## Consequence for the primitive

The [translation resolution](../../explore/sugra-11d-qme/curvature-coupling/even-weights/volume.md#passage-between-integrated-and-absolute-cochains) contributes absolute potential bidegrees $(7,15)$ and $(12,5)$, ordered by ordinary degree and principal weight. The second reduces to the field-strength groups $(12,5)$ and $(10,10)$ by the central scalar. Both vanish. In the first, the transport Koszul calculation on a marked potential leaves five translations, an undifferentiated mark and $2-w-s$ more vectors, where $w$ is odd potential count including $s$ scalar slots. This forces $w=1$. On a line annihilated by the remaining momentum the required pole order is three, but the mark supplies at most one. Thus both summands vanish. Restoring the prescribed factors $g^{(w-1)/2}$ uses nonnegative powers and commutes with the differential. This proves uniqueness modulo boundaries in that grading and independence of the next obstruction class. It does not determine the dimension of its degree-ten target.

## Replay

From the repository root, with Python 3.10 or later,

~~~sh
python -B notes/reviews/2026-12-13-weight-ten.py | cmp - notes/reviews/2026-12-13-weight-ten.json
~~~

[Python check](2026-12-13-weight-ten.py) · [Receipt](2026-12-13-weight-ten.json)

The planar columns are exterior degree, weight-zero and weight-two dimensions, invariant dimension and boundary rank. The incoming tables contain nonzero degrees with dimension, fixed-coefficient incoming rank and full incoming rank.
