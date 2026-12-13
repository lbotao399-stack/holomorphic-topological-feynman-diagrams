# Odd potential weights cannot cancel the eleven-dimensional detector

**Theorem.** Add to the one-loop action any even, translation-invariant, $SL_5$-invariant, full-wedge holomorphic local tree cocycle of **odd** potential weight. Here the action is completed in field arity and the cubic coupling $g$, with polynomial jets at each fixed arity and coupling power. The change in the two-loop obstruction pairs to zero with the [three-plus-six cycle](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle). This holds also in the presence of even-weight one-loop terms. In particular the value
$$
 -\frac{63g}{256\pi^{10}}
$$
survives this enlargement of the [source-weight counterterms](../../collaboration/current_complex/README.md#finite-one-loop-counterterms-on-the-divergence-free-detector).

No relation between determinant character, field degree, number of derivatives and power of $g$ is imposed beyond those following from invariance, parity and closure. The result includes mixed brackets of different local couplings. The previously computed [curvature vertex](../rigidity/README.md) is one special case. The [even-weight argument](../even-weights/README.md) treats the complementary case. The [independent ranks](../../../../notes/reviews/2026-12-13-odd-current.md) use a different field, bracket evaluation and dimension calculation.

## Which pair could contribute

Use the [density coordinates](../density.md). Potential weight $w$ counts $\gamma$ and $\beta'$. Ordinary degree before integrating the full wedge assigns $1,1,2,0$ to $X,\gamma,\beta',\nu$, respectively. For a coefficient with $5k$ more lower than upper holomorphic indices before contraction, the character in the current convention is $\det^{-k}$. Derivatives supply lower indices. Decomposition by $k$ is available for invariant tensors because the central fifth roots act trivially. The change back to $\mu,\beta$ preserves these three gradings.

A single one-loop sewing with one odd-weight insertion has even external weight by the [edge count](../README.md#the-eight-input-self-bracket-and-the-two-loop-detector). A local BV bracket consumes one unit of potential weight and two units of ordinary degree, and adds the character exponents. Thus a mixed bracket with an even-weight term also misses the target. The detector uses nine vectors and one potential with 23 derivatives. Its weight, degree and exponent are $1,10,3$. Two odd terms can hit it only if
$$
 w_1=w_2=1,\qquad D_1+D_2=12,\qquad k_1+k_2=3,
$$
where $D_i$ are their ordinary degrees. Even parity forces both $D_i$ odd.

Write $Q_0$ for the tree differential at $g=0$. It preserves $w,k$ and raises degree by one. The cubic part raises $w$ by two. Consequently each weight-one term at each coupling power is separately $Q_0$-closed at each $D,k$. Changing one by a $Q_0$-boundary makes its bracket with any other such term a $Q_0$-boundary by the derivation identity. This pairs to zero on the cycle. Equivalently the primitive can be varied by the full tree differential, since all higher-weight corrections still miss this bracket. This argument concerns the cohomological pairing. Individual representative values on arbitrary waves can change.

## Small degrees and the strict complex

The [kernel homotopy](../density.md#the-kernel-of-restriction) applies at $w=1$ already for $Q_0$. It suffices to work with divergence-free vectors and $\nu=0$. Moving all derivatives off the sole potential gives the unique expression modulo total derivatives
$$
 \gamma_a J^a(X)+\beta' K(X)
$$
with $D-1$ vectors in the current and $D-2$ in the scalar. The differential is triangular, with the current mapping to the scalar by minus divergence. The diagonal parts are the current and scalar differentials of the [origin-stabilizer calculation](../../collaboration/current_complex/README.md#order-g-obstruction-in-the-current-complex). Thus vanishing of current cohomology in degree $D-1$ and scalar cohomology in degree $D-2$ suffices. First remove the current by its primitive, then remove the remaining closed scalar.

For $D\le5$ the derivative count $5k+D-2$ must be nonnegative. In degree one the undifferentiated potential alone has no invariant coefficient. At $D=3,5$ the $D-1$ vector momenta and the test covector can fill a determinant only at $D=5$. There just one determinant is possible since each needs the single test covector. More intrinsically one can rescale the missing coordinate directions in a generic frame, as in the [frame bound](../rigidity/README.md#reduction-to-at-most-five-fields). This leaves $k=0$ or $(D,k)=(5,1)$.

For $k=0$ filter the diagonal complexes by the number of undifferentiated vector letters. The transported differential kills constant letters, and on positive Taylor orders involves no constant letter. In the $j$-constant summand the origin stabilizer acts only on the other letters and the output. The linear $\mathfrak{sl}_5$ in that stabilizer acts trivially on its cohomology by the Cartan insertion formula. The remaining $\Lambda^j\mathbb C^5$ has no invariants at $1\le j\le4$. With no constants, vector Taylor orders minus one have sum $5k-1=-1$ for a current and $5k=0$ for a scalar. Thus only the scalar with all jets linear could survive. In degree $D-2=1,3$ this gives zero or the Cartan three-class of $\mathfrak{sl}_5$, respectively. This last possibility needs the extra closure argument below.

In fact, for all degree-five terms use **full** closure. The degree decomposition splits for the entire tree differential, and so does the decomposition by $k-(w-1)/2$, since cubic fusion adds one to $k$. The [interacting rigidity theorem](../rigidity/README.md) kills the entire sector with $D=5$ and $k-(w-1)/2=0$ over power series. Specifically, on the zero-momentum scalar and two-vector two-potential fixture the cubic image of the Cartan term cannot be a linear shift. The remaining scalar terms are exact shifts. This is why closure only through a prescribed low power of $g$ would be insufficient. The only possible pairing now has
$$
 (D_1,k_1)=(5,1),\qquad (D_2,k_2)=(7,2)
$$
up to interchange.

## Vanishing in degree seven and character $\det^{-2}$

Apply the same constant-letter argument at $D=7$. Five undifferentiated vectors leave at most one vector jet and a test covector. After removing the determinant of the five spectators, the remaining weight is $\det^{-3}$. There are too few independent momenta even for one determinant. Six undifferentiated vectors vanish by antisymmetry.

With no constant letters the origin stabilizer is the semidirect product of $\mathfrak{sl}_5$ with the ideal of vector fields vanishing through first order. This ideal acts trivially on the output fiber. The cohomology splits into the exterior cohomology of $\mathfrak{sl}_5$ tensored with invariant cohomology of the ideal by the [relative argument](../../collaboration/current_complex/README.md#order-g-obstruction-in-the-current-complex). A positive exterior factor costs at least three arguments. With fewer than five arguments there is no relative invariant cochain since one of the two determinants needs five separate momenta. Thus in current degree six and scalar degree five only the relative problem remains.

For a vector jet of Taylor order $m\ge2$ its Euler degree is $m-1$. The current has total Euler degree nine and the scalar ten. The [character calculation](../../collaboration/current_complex/relative_dimensions.py) gives the dimensions below. The coefficients count the indicated determinant character in exterior powers of divergence-free jets, including one test covector for the current. The root grid of order 32 suffices since each shifted Laurent exponent has absolute value at most $10+7+4-2=19$. The product of finite moduli exceeds the dimension bound before taking invariants.

| Number of vector arguments | 0 to 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|
| Current | 0 | 24 | 164 | 358 |
| Scalar | 0 | 7 | 74 | 280 |

Each row in the next table certifies a lower bound on a differential rank. The last two entries are residues of actual square minors of the indicated size. The [receipt](ranks.json) specifies their row and column indices, starting at zero.

| Map | Candidate columns | Size | Modulo 251 | Modulo 1009 |
|---|---:|---:|---:|---:|
| Scalar 5 to 6 | 7 | 7 | 238 | 252 |
| Current 5 to 6 | 24 | 24 | 58 | 100 |
| Current 6 to 7 | 368 | 140 | 209 | 241 |

The current ranks add to $24+140=164$. Since the differential squares to zero, this forces equality and vanishing of the cohomology at six arguments. The scalar map is injective. This proves the required degree-seven vanishing and hence the theorem.

## Construction of the minors

In [orbits.py](orbits.py), a column uses a determinant of five momenta, another determinant of five momenta or of four and the test covector, and one pairing $p_{f(i)}(u_i)$ for each vector, with $f(i)\ne i$. Here $u_i$ is a transverse vector and $p_i$ its covector momentum. Retain at least two occurrences of each momentum, and alternate the arguments. To reduce repetition, fix the two ordered determinant sets up to simultaneous permutation and discard stabilizers giving negative total sign. No spanning assertion for this list is needed.

Evaluate a homogeneous symbol of momentum degree $m_i$ in slot $i$ on the transverse polynomial vector field
$$
 u_i\,(p_i\cdot z)^{m_i}/m_i!.
$$
Its $m_i$-th derivative at zero is exactly $u_i p_i^{\otimes m_i}$. For the pair $i<j$, insert the following momentum and polarization in the first slot and leave all other arguments in order,
$$
 p_i+t p_j,\qquad t p_j(u_i) u_j-p_i(u_j) u_i.
$$
The bracket contribution is $(-1)^{i+j}$ times the coefficient of $t^{m_j}$, retaining terms of merged momentum degree $m_i+m_j-1$ and the specified orders in the other slots. Indeed the two product derivatives give the factorial denominators $m_i!(m_j-1)!$ and $(m_i-1)!m_j!$. The [evaluator](bracket.cpp) interpolates at the integers from zero through $m_i+m_j$ and sums all pairs. Jet orders are sorted for the tests, while all alternating assignments enter the columns. The smallest tested prime exceeds every interpolation degree. For each finite-field wave the first momentum coordinate is nonzero. Lift the momenta and all but the first polarization coordinate integrally and solve the transverse equation for the first. Every denominator is then a unit at that prime, so the minors give lower bounds over the rationals.

Run in this directory with NumPy, python-flint and a C++17 compiler.

~~~sh
g++ -O3 -std=c++17 -Wall -Wextra bracket.cpp -o /tmp/positive-jets
python -B orbits.py /tmp/positive-jets | cmp - ranks.json
~~~
