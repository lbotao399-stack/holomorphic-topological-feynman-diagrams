# Complete one-flavour brane cohomology

9 December 2026. Exact tree-level relative-complex calculation.

For arbitrary flavour number the [negative auxiliary cohomology](negative-rows/README.md) now has a complete rectangular ideal formula. The [finite-flavour character](negative-rows/murthy.md) identifies the adjoint partial sum in the positive locally finite grading. See the [second proof of splitting](../../../../notes/reviews/2026-12-13-negative-rows.md) and [independent contour calculation](../../../../notes/reviews/2026-12-13-murthy.md).

## Result

For one auxiliary flavour, the relative Budzik–Gaiotto complex has a nonzero
kernel of Berezin integration at **$2N+4$ letters and ghost number $-3$**,
for every nonnegative integer physical rank $N$. The complete rectangular
summand, including its differential and its relative relations, is computed
below. The [full-module theorem](all_partitions.md) also computes every
nonrectangular and unequal-partition summand, proves that no auxiliary
kernel occurs below this letter number, and gives the precise physical
clean-range corollary. The calculation below is the separate explicit
rectangular proof and supplies global representatives.

The [general rectangle theorem](rectangles.md) extends the calculation to
every width and height. The proof below develops its first, width-two case.
The general formula also supplies the higher negative-ghost classes found
independently in the original one-matrix meson calculation.

More generally, let $q\ge1$ count external dyad coordinates. In the summand
with highest weights $(2,\ldots,2)$ on both sets of $q$ coordinates,

\[
H^g=\begin{cases}
\mathbb Q,&g=0,\ q\le N,\\
\mathbb Q,&g=-3,\ q\ge N+2,\\
0,&\text{otherwise}.
\end{cases}
\]

In particular the whole summand is acyclic at $q=N+1$. Every negative-ghost
class displayed here has zero Berezin image because it contains auxiliary
antifields. At the first value $q=N+2$, the corresponding multilinear
representation is the product of the two Specht modules of partition

\[
\lambda=(\underbrace{2,\ldots,2}_{N+2\text{ rows}}).
\]

Its dimension is

\[
\left(\frac{(2N+4)!}{(N+2)!(N+3)!}\right)^2.
\]

These are dimensions of the explicitly constructed rectangular kernel.
The separate [full-module theorem](all_partitions.md) proves that at this
first letter number they exhaust the multilinear auxiliary kernel. Symmetrizing the simultaneous
letter labels leaves one class in the one-matrix sector. Its letter degree is
$2N+4$, giving level $4N+8$ when the letter is one holomorphic scalar.

| Physical rank | Letters | Multilinear kernel subspace | One-matrix multiplicity |
|---:|---:|---:|---:|
| 0 | 4 | 4 | 1 |
| 1 | 6 | 25 | 1 |
| 2 | 8 | 196 | 1 |
| 3 | 10 | 1,764 | 1 |
| 4 | 12 | 17,424 | 1 |
| 5 | 14 | 184,041 | 1 |

The earlier calculation established finite-rank examples and formulated the
general onset conjecture. This result supplies an explicit cycle and a proof
of non-exactness in an infinite family. It neither changes the already
credited stable surjectivity theorem nor supplies a punctured-bulk quantum
supercharge normalization.

## 1. The original meson differential after polarization

The original generators and their signs are those of
[`bg_complex_k.py`](../../../../code/holography/bg_complex_k.py), at $k=1$.
Polarize a matrix letter as a dyad $v_i\bar v_i$. Define the original
endpoint contractions

\[
X_{ij}=\bar v_i v_j,\quad
\beta_i=\bar v_i\psi,\quad \alpha_j=\bar\psi v_j,\quad
b_i=\bar v_i u,\quad c_j=\bar u v_j,\quad m=\bar\psi\psi.
\]

Here $X,b,c,m$ commute; $\beta,\alpha$ anticommute. The exterior order is all
$\beta$'s followed by all $\alpha$'s. The letters themselves are even. The
auxiliary antifields are $u,\bar u$, so each $b$ or $c$ has ghost number
$-1$. A word $i_1\cdots i_s$ maps as follows, with all internal factors
$X_{i_1i_2}\cdots X_{i_{s-1}i_s}$ retained:

\[
\begin{array}{c|c}
\text{original generator}&\text{endpoints}\\\hline
\operatorname{Tr}(i_1\cdots i_s)&X_{i_si_1}\\
M_{i_1\cdots i_s}&\alpha_{i_1}\beta_{i_s}\\
P_{i_1\cdots i_s}&\alpha_{i_1}b_{i_s}\\
MM_{i_1\cdots i_s}&c_{i_1}\beta_{i_s}\\
R_{i_1\cdots i_s}&c_{i_1}b_{i_s}.
\end{array}
\]

The empty $M$ is $m$. The empty $P,MM,R$ are removed by the relative
construction. Joining endpoints in the original Batalin–Vilkovisky
contractions gives the exact operators

\[
\begin{aligned}
\Delta={}&\sum_{i,j}X_{ij}
 (\partial_{\alpha_j}\partial_{b_i}
  +\partial_{\beta_i}\partial_{c_j})\\
&+\partial_m\sum_i
 (\beta_i\partial_{b_i}-\alpha_i\partial_{c_i}),\\
R={}&\sum_i(b_i\partial_{\beta_i}+c_i\partial_{\alpha_i}).
\end{aligned}
\]

All exterior derivatives are left derivatives. The minus sign in the second
$m$-derivative follows from $\partial_\psi(\bar\psi\psi)=-\bar\psi$.
The two relative weights are

\[
\deg_m+\deg_\alpha-\deg_b
=\deg_m+\deg_\beta-\deg_c=N.
\]

The contractions above are formal coordinates of the universal meson
complex. They obey no rank-$N$ matrix relations at the chain level.
The physical rank enters through this charge condition and the final
Berezin map. In particular, the matrix entries and $m$ are algebraically
independent even variables before taking cohomology.

The relative chain space is the weight-$N$ space modulo the image under
$R$ of the weight-$N+1$ space. The identities
$\Delta^2=R^2=0$ and $\Delta R+R\Delta=0$ hold on equal-weight spaces.
The latter identity before imposing the equal weights is their difference
times $\partial_m$.

This polarization loses no multilinear information. Each product of traces
and mesons is a union of directed cycles and directed paths. Its image is
the monomial of the corresponding $X$-edges and endpoints. Conversely that
monomial uniquely recovers the cycles and paths, with the endpoint exterior
sign. Rank-one matrices span the space of matrix inputs. This is a
coefficient-level rewriting of the original complex, not a new differential.

## 2. A complete finite summand without enumerating all words

Consider the $\det^2\otimes\det^2$ semi-invariants for independent changes
of the $q$ row and $q$ column coordinates. On the dense open set
$\det X\ne0$, their restriction at $X=1$ determines them. The remaining
diagonal general linear group pairs the two vectors $(b,\beta)$ with the two
covectors $(c,\alpha)$. Its four contractions are

\[
u=\sum_i\beta_i\alpha_i,\qquad
v=\sum_i b_i\alpha_i,\qquad
w=\sum_i\beta_i c_i,\qquad
z=\sum_i b_i c_i.
\]

The contractions $u,z$ are even and $v,w$ are odd. At exterior rank $q$,

\[
u^{q+1}=vu^q=wu^q=0,\qquad
vwu^{q-1}=-\frac{zu^q}{q}.
\]

Their invariant polynomials exhaust the restriction: in each exterior
degree, the usual vector/covector contraction pairs every index; alternating
the $\beta$ and $\alpha$ indices supplies precisely these four pairings and the
displayed exterior relations. Equivalently, decompose
$\Lambda^a\otimes\operatorname{Sym}^b$ into its two hook representations
and use the matrix Cauchy decomposition. Only hooks fitting in the width-two
rectangle can contribute.

For clarity, polynomial extension across $\det X=0$ is checked explicitly.
Away from that divisor write the same contractions with $X^{-1}$ between
the endpoints and multiply by $(\det X)^2$. At a generic smooth point of
the divisor, row and column operations give $X=\operatorname{diag}(t,1,\ldots,1)$.
Each contraction splits into its terms in the last $q-1$ directions and
its first-direction term divided by $t$. There is only one exterior
$\beta_1$ and one exterior $\alpha_1$. Thus the allowable polynomials, at every
fixed endpoint degree, are exactly

\[
\begin{array}{c|l}
g&\text{restriction of a basis before the relative quotient}\\\hline
0&u^r,\quad 0\le r\le q\\
-1&vu^{r-1},\ wu^{r-1},\quad1\le r\le q\\
-2&zu^{r-1}+(r-1)vwu^{r-2},\quad1\le r\le q,\\
&zu^{r-1},\quad2\le r\le q+1\\
-3&zvu^{r-2},\ zwu^{r-2},\quad2\le r\le q+1\\
-4&z^2u^{r-2}+(r-2)zvwu^{r-3},\quad2\le r\le q+1.
\end{array}
\]

A term with coefficient zero and a negative exponent is omitted. For example,
the ghost-$-4$ combination cancels the potential third-order pole. At lower
ghost numbers the next pole cannot also cancel, so no further polynomial
semi-invariants occur. Because the only denominator is a power of the
irreducible determinant, regularity at its generic divisor proves polynomial
extension everywhere. This also proves that restriction at $X=1$ has not
silently enlarged the chain space.

Attach to every monomial $z^b u^a v^\epsilon w^\eta$ the power
$m^{N-a+b}$. Remove it when that power is negative. The entire displayed
summand then has at most $1+8q$ basis vectors, before the relative quotient.

## 3. The differential and the relative quotient

Write $\Delta=\Delta_0+\partial_m\Delta_1$ on the invariant restrictions.
Direct differentiation of the original endpoint variables gives

\[
\begin{array}{c|c|c}
\text{input}&\Delta_0&\Delta_1\\\hline
u^a z^b&ab(v-w)u^{a-1}z^{b-1}&b(w-v)u^az^{b-1}\\
vu^az^b&(q-a+b)u^az^b+abvwu^{a-1}z^{b-1}
 &u^{a+1}z^b-bvwu^az^{b-1}\\
wu^az^b&(q-a+b)u^az^b+abvwu^{a-1}z^{b-1}
 &u^{a+1}z^b-bvwu^az^{b-1}\\
vwu^az^b&(q-a+b)(w-v)u^az^b&(w-v)u^{a+1}z^b.
\end{array}
\]

The relative operation obeys

\[
Ru=v-w,\quad Rv=Rw=z,\quad Rz=Rm=0.
\]

Consequently it identifies $v$ with $w$, removes every first
ghost-$-2$ combination in the preceding table, and removes the entire
ghost-$-4$ space. The quotient has the following explicit bases:

\[
\begin{array}{c|c|c}
g&\text{representative}&\text{index range}\\\hline
0&m^{N-a}u^a&0\le a\le\min(q,N)\\
-1&m^{N-a}vu^a&0\le a\le\min(q-1,N)\\
-2&m^{N-a+1}zu^a&1\le a\le\min(q,N+1)\\
-3&m^{N-a+1}zvu^a&0\le a\le\min(q-1,N+1).
\end{array}
\]

The map from ghost number $-2$ to $-1$ is zero. The other two maps are

\[
\begin{aligned}
\Delta(m^{N-a}vu^a)
={}&(q-a)m^{N-a}u^a
+(N-a)m^{N-a-1}u^{a+1},\\
\Delta(m^{N-a+1}zvu^a)
={}&(q-a)m^{N-a+1}zu^a\\
&+\frac{(N-a+1)(a+2)}{a+1}m^{N-a}zu^{a+1}.
\end{aligned}
\]

The absent basis vector with $a=0$ on the second target is zero. Every term
beyond the displayed range has zero coefficient or is absent by the exterior
relation. These formulas are the complete differential, with no omitted
intermediate ghost degrees.

The first matrix has diagonal entries $q-a>0$ and full column rank. It has
one-dimensional cokernel exactly when $N\ge q$. For $q\le N+1$, the
second matrix is square with nonzero shifted diagonal entries
$(N-a+1)(a+2)/(a+1)$. For $q\ge N+2$, it has $N+2$ columns and $N+1$
rows; those same entries for $0\le a\le N$ give a nonzero maximal minor.
It therefore has a one-dimensional kernel. This proves every cohomology group
stated at the start.

## 4. An explicit nonzero cycle at the first rank threshold

At $q=N+2$, the following restriction is a relative cycle:

\[
\sum_{a=0}^{N+1}(-1)^a(a+1)m^{N-a+1}zvu^a.
\]

Its original differential is not discarded. Before quotienting, the exact
identity is

\[
\Delta\!\left(\sum_{a=0}^{N+1}(-1)^a(a+1)m^{N-a+1}zvu^a\right)
=(N+3)R\!\left(\sum_{a=0}^{N+1}(-1)^a m^{N-a+1}vu^a\right).
\]

For a larger rectangle height $q\ge N+2$, replace the coefficient
$(-1)^a(a+1)$ by

\[
(-1)^a(a+1)\frac{\binom{N+1}{a}}{\binom{q-1}{a}}.
\]

The coefficient of the first quotient basis vector is one. The entire
ghost-$-4$ quotient is zero, so this cycle is non-exact. This is a
cochain-level proof, not an inference from an index.

Its polynomial extension uses only the original endpoints. Insert $X^{-1}$
in the four contractions and multiply by $(\det X)^2$. Each
$(\det X)^2zvu^a$, $0\le a\le q-1$, is polynomial: $\det(X)u^{a+1}$
is the complementary-minor exterior polynomial, and differentiating it by
$\sum_i b_i\partial_{\beta_i}$, then multiplying by
$b^{\mathsf T}\operatorname{adj}(X)c/(a+1)$, gives this extension. The
primitive on the right is polynomial by the same minor identity. The equality
on the invertible chart is therefore an equality of global polynomials.

Every term has three antifields. Setting them to zero before Berezin
integration kills the cycle term by term. Thus its image is exactly zero,
while its relative cohomology class is nonzero.

## 5. Independent exact checks and scope

[`native_check.py`](native_check.py) compares the polarized differential and
relative action to the original meson code, retaining every word and endpoint
sign. It also tests omission of both $m$-derivative terms, reversal of the
second one, and reversal of the right relative term.

[`polarized.py`](polarized.py) separately constructs the original monomials
at fixed row and column weights. It solves the full general-linear raising
equations by rational elimination, without the four-invariant basis or its
dimension formula, then computes the relative cohomology. In particular the
rank-one, six-letter control retains all 7,150 original weight monomials and
reproduces the nonzero ghost-$-3$ class in the $(2,2,2)$ summand.

[`invariant.py`](invariant.py) implements the four-invariant complex.
[`verify.py`](verify.py) checks its complete matrices against the independently
enumerated original monomials, verifies the cycle and the nonzero minors,
and records deterministic rational certificates.

| Independent calculation | Exact result |
|---|---:|
| Original word differential versus polarized differential | 11,399 identities |
| Original relative operation versus polarized operation | 12,395 identities |
| Highest-weight complexes enumerated in the original variables | 11 |
| Complete rectangular complexes, widths 1–5, heights 1–16, ranks 0–12 | 1,040 |
| Explicit nonzero relative cycles and omitted-term negative controls | 1,040 |
| Explicit primitives before the relative quotient | 129 |
| Expanded rank-two, height-four cycle | 24,120 monomials |
| Expanded primitive for that cycle | 6,480 monomials |
| Coefficients in its original Ward identity | 12,384 |

[`full_cycle.py`](full_cycle.py) constructs the global polynomials from
complementary minors. It checks the original differential before the relative
quotient at ranks zero, one and two, and also checks the width-three,
height-three cycle in ghost number $-5$. No inverse matrix or localized
variable remains in those polynomial checks.

[`one_matrix_checks.py`](one_matrix_checks.py) separately invokes the unchanged
original C++ meson engine, over both primes $2147483647$ and $2147483629$.
The two runs give identical chain ranks in each of the following sectors:

| Physical rank | Letters | Nonzero cohomology dimensions over each finite field |
|---:|---:|---|
| 0 | 9 | $H^{-5}:1,\ H^{-3}:21$ |
| 1 | 12 | $H^{-5}:1,\ H^{-3}:40,\ H^0:1$ |
| 2 | 15 | $H^{-5}:1,\ H^{-3}:66,\ H^0:8$ |
| 0 | 16 | $H^{-7}:1,\ H^{-5}:75,\ H^{-3}:215$ |

The constructed rational rectangle gives a lower bound of one in the first
negative degree in each row; the independent finite-field calculation gives
the upper bound of one. Thus that dimension is exactly one over $\mathbb Q$.
Agreement of two primes alone is not a proof of the other rational
dimensions. The later [full-module theorem](all_partitions.md) independently
proves all of them by exact partition counts; its checker reproduces every
entry of both original finite-field tables.

Replay from the repository root, with `python-flint==0.9.0` and `g++`:

~~~sh
python3 explore/twisted-holography-N4/finiteN_k2/determinant-sector/native_check.py
python3 explore/twisted-holography-N4/finiteN_k2/determinant-sector/verify.py
python3 explore/twisted-holography-N4/finiteN_k2/determinant-sector/full_cycle.py
python3 explore/twisted-holography-N4/finiteN_k2/determinant-sector/one_matrix_checks.py
python3 explore/twisted-holography-N4/finiteN_k2/determinant-sector/all_partitions_check.py
~~~

The one-matrix command compiles the original engine in a temporary directory.
The JSON receipts record exact coefficients, deterministic hashes and the
original native source hash.

The physical gauge differential on the arbitrary letter algebra and the full
punctured-bulk observable differential have not been equated here. The
one-matrix sector uses a single even letter with zero classical differential,
exactly as in the earlier one-matrix tests. The full-module proof gives the
one-flavour physical comparison only in its explicitly bounded clean range.
Higher auxiliary flavours, mixed physical cohomology beyond that range,
the quantum brane differential and the normalized $6/N^2$ bulk comparison
remain open.

### Source conventions

The relative complex and Berezin map are those of Budzik–Gaiotto,
*Geometric Quantization of the Giant Graviton Master Moduli Space*,
[arXiv:2611.18539](https://arxiv.org/abs/2611.18539), section 4.5.
The preceding finite computations and the original onset conjecture are
recorded in [stable-proof](../stable-proof/REPORT.md). The stable lift in
[stable-lift](../stable-lift/README.md) is an independent surjectivity result.
