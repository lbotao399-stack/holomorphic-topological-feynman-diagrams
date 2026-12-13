# Two incoming maps at principal weight fifteen

I checked the [integer contraction](../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/penultimate.cpp),
[minor construction](../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/penultimate.py)
and [upper maps](../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/top.md).
The two incoming ranks exhaust the kernels. These are statements on
the translation rows after their positive-jet differential. They do
not determine every class of principal weight fifteen.

| Translation count | Row degree | Selected source dimension | Full middle dimension | Incoming rank | Outgoing rank | Full incoming minor modulo 104729 |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 773 | 219 | 198 | 21 | 2519 |
| 5 | 9 | 1297 | 240 | 220 | 20 | 103694 |

The two full determinants are the [producer's values](../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/penultimate.json).
My [independent program](2026-12-13-penultimate.py) checks all
input identities and the six dimensions below, and compares
34 matrix entries with the compiled evaluator. The
[receipt](2026-12-13-penultimate.json) stores the exact integer
values before modular reduction. I did not repeat the two full
determinants.

## Cochain types and weight multiplicities

Use the [three translation rows](../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/README.md#the-three-translation-rows-on-laurent-coefficients).
At translation counts four and five, the maximal numbers of
positive jets are $12-b$ and $15-b$ respectively. Here $b$ is
the nonnegative coefficient index. At the penultimate degree
the required counts are $11+b$ and $14+b$. Thus $b=0$ and
one slot costs two while the others each cost one.
The only possibility is one quadratic vector jet $Y=X_2$ and
the remaining first form jets $F_1$. In the incoming space I
use the part with $b=0$ and two quadratic vectors.

Let $V$ denote the representation on a lower index. The closed
form jets and divergence-free vector jets have respective characters
$$
 F=V\otimes\Lambda^2V-\Lambda^3V,\qquad
 Y=V^\vee\otimes\operatorname{Sym}^2 V-V .
$$
The alternation and trace maps onto the subtracted summands are
surjective. The dimensions are $50-10=40$ and $75-5=70$.
For $t=0,1,2$ count the determinant multiplicity of exponent
$e+t$ in
$$
 \Lambda^{2-t}Y\otimes \operatorname{Sym}^{m+2t}F\otimes W,
$$
at $(e,m,W)=(5,8,V^\vee)$ and $(7,11,\mathbf1)$. The vector
slots anticommute, whereas the form slots commute. The exponent
comes from counting lower minus upper indices and dividing by
five. The additional $V^\vee$ accounts for the single free mark.

The calculation works in the integral weight lattice. For a
weight $\lambda$ of total degree $3j$, let $H(\lambda)$ be
its multiplicity in $\operatorname{Sym}^j F$. Logarithmically
differentiate the product of the forty geometric series to get
$$
 j H(\lambda)=\sum_{\mu}m_F(\mu)
     \sum_{i=1}^j H(\lambda-i\mu),
$$
with $H(0)=1$ and negative coordinate entries excluded. Here
$m_F(\mu)$ counts the copies of the weight $\mu$ in $F$.
Sort weights to reuse permutation-equivalent entries. For the
exterior square use $(Y(x)^2-Y(x^2))/2$ on torus characters.
For the resulting full character $P$ apply the alternating
Vandermonde numerator with $\rho=(0,1,2,3,4)$. The answer is
$$
 \sum_{\sigma\in S_5}\operatorname{sgn}(\sigma)
 [x^{(e+t)\mathbf1+\rho-\sigma\rho}]P(x).
$$
Indeed the ordered monomial on the determinant chamber of the
alternating numerator can arise only from the determinant
representation of the requested exponent. This gives
$(773,219,21)$ and $(1297,240,20)$ without interpolation or
evaluation on finite tori.

## Differential and admissible evaluations

The first jet is written $F_j=\partial_j F(0)$, and the
quadratic vector as $Y^i_{jk}=\partial_j\partial_k X^i(0)$.
At the bottom coefficient index, multiplication by the
constant-form letter kills the coefficient in the dual module.
There is no positive-jet split of weight one. The only surviving
change on the displayed profiles is therefore
$$
 A^i_{jk}= \bigl(*(F_j\wedge F_k)\bigr)^i
$$
in place of one $Y$. Differentiating the two equal form factors
twice gives two mixed terms cancelling the quadratic factor
$1/2$. This also holds when $j=k$. The graded product rule
on two odd vector slots sends the trial contraction $J(Y,Y)$
to $J(A,Y)-J(Y,A)$, up to one common choice of row orientation.
Applying the next map yields $J(A,A)-J(A,A)=0$ identically.
No factorial from the repeated even form arguments is needed.

The independent check reconstructs the entire skew tensor of
every jet, coalescing duplicate entries. It checks the cyclic
sum of $F_{j,ab}$ on all ordered triples, the symmetry in $j,k$
and both zero traces $\sum_iY^i_{ik}$ and $\sum_i A^i_{ik}$.
The bracket is formed using every ordered pair of form indices
and dividing by four. This agrees with summing only increasing
pairs in the integer evaluator. Five tests in the second file use
closed forms with three distinct indices, including column 219.
Every contraction word has exactly five entries at each
alternating volume, two upper-lower index pairings, and one
remaining mark precisely in the first space.

For the sample contractions I reorder the form triples to use
fixed labels and the fullest volumes first. Their permutation
is corrected separately within each volume. Both orders of
every skew index pair are summed, including those on the same
volume. The evaluator instead uses a factor two for such a pair.
The two contributions agree because reversing the indices of a
skew tensor and reversing those same positions in an alternating
volume give two signs. The masks in the evaluator are restored
correctly because the first label of each triple is distinct from
both other labels, and coincident skew labels are restored just
once. The inversion count uses only previously inserted larger
indices after excluding equality.

The modular arithmetic is safe. Each bracket entry has absolute
value at most $12^2\cdot13^2=24336$. Form recursion multiplies
a reduced residue by at most 13 before adding at most 24 terms
and doubling at most once. A placement pairs at most 125 bracket
entries with two vector entries of coefficient one. Its absolute
value is at most $250\cdot24336\cdot104728$, and the difference
of two placements still fits a signed 64-bit integer. Modular
elimination exchanges rows with the determinant sign, divides
only by nonzero pivots, and retains the product of the original
pivot values. A nonzero minor gives the characteristic-zero
lower bound since every test and column was defined integrally.
Together with the outgoing ranks this forces the asserted equality.

## Replay

The two independently evaluated submatrices have determinants
$81608$ and $16891$ modulo $104729$, on the same row and column
indices $(0,197,85,88,65)$ and $(0,219,97)$ respectively.
Run from this directory with Python and a C++17 compiler.

~~~sh
g++ -std=c++17 -O3 -ftrapv ../../explore/sugra-11d-qme/curvature-coupling/third-order/uniqueness/penultimate.cpp -o /tmp/check-penultimate
python3 -B 2026-12-13-penultimate.py /tmp/check-penultimate | cmp - 2026-12-13-penultimate.json
~~~
