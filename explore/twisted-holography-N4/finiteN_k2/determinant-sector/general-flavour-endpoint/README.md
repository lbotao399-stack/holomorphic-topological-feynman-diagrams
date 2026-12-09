# Original arbitrary-flavour endpoint complex: exact engine and width injection

9 December 2026. This directory reconstructs the original polarized
operators at arbitrary auxiliary flavour number and supplies fresh exact
controls. The general endpoint character and the full comparison with the
determinantal resolution are not assumed in these calculations.

Established here:

- the original arbitrary-flavour operators, including the complete
  even-character conditions and odd-relative quotient;
- an actual external Lie-superalgebra action on the relative endpoint
  cohomology, with its essential minus sign;
- an injective restriction on endpoint cohomology whenever the right
  external partition has width at most the auxiliary flavour number;
- nineteen complete finite relative-complex calculations and native
  comparisons with the original meson engine;
- a [complete nonlinear map](../../near-rank-comparison/README.md) with
  every polynomial coefficient archived;
- the [full reconstructed comparison](recovered_comparison.md), including
  the actual endpoint multiplicities, width isomorphism, linear maps,
  nonlinear polynomial comparison, and exact first finite-flavour kernel.

The uniform proof is summarized in Section 7 and written separately in
full. Finite checks are not used to infer its arbitrary-rank conclusions.

## 1. Every original variable and charge

Use the original physical rank \(N\ge0\), auxiliary flavour number
\(k\ge1\), and external dimension \(q\ge1\). External indices \(i,j\)
range from one to \(q\), and auxiliary indices \(a,b,c,d\) from one to
\(k\). The original even variables are

\[
X_{ij},\qquad b_{ia},\qquad c_{dj},\qquad m_{ad},
\]

and the original odd variables are

\[
\beta_{id},\qquad\alpha_{aj}.
\]

The variables \(b,c\) have ghost degree \(-1\); all the other listed
variables have ghost degree zero. Exterior products are ordered with all
\(\beta\) before all \(\alpha\). Every odd derivative is a left derivative.
For a monomial, its ghost degree is consequently minus its total
\(b,c\)-degree.

The two original even infinitesimal actions are

\[
\begin{aligned}
E^{\mathrm{left}}_{ab}
 &=\sum_j\alpha_{aj}\partial_{\alpha_{bj}}
   +\sum_d m_{ad}\partial_{m_{bd}}
   -\sum_i b_{ib}\partial_{b_{ia}},\\
E^{\mathrm{right}}_{cd}
 &=\sum_i\beta_{ic}\partial_{\beta_{id}}
   +\sum_a m_{ac}\partial_{m_{ad}}
   -\sum_j c_{dj}\partial_{c_{cj}}.
\end{aligned}
\]

The character conditions are exactly

\[
E^{\mathrm{left}}_{ab}f=N\delta_{ab}f,
\qquad
E^{\mathrm{right}}_{cd}f=N\delta_{cd}f.
\]

The original odd relations are the images of

\[
R_{da}=\sum_i b_{ia}\partial_{\beta_{id}}
      +\sum_j c_{dj}\partial_{\alpha_{aj}}.
\]

Their source spaces have the character shifted by one in the indicated
left and right diagonal weights. The verifier explicitly enumerates those
source weights; it does not substitute the target character as the
relation source.

At matrix degree zero, let \(L\) be the number of left endpoints. The
two character equations force the same number of right endpoints. If
\(g\) is the ghost degree, the total empty-meson degree is exactly

\[
\deg_m=kN-L-g.
\]

The enumerator retains every nonnegative value allowed by these equations.
It imposes every off-diagonal even equation as well as the diagonal
weights. No empty-meson cutoff is introduced.

## 2. Original differential and the dual of the relative quotient

The original differential splits by matrix degree as

\[
\begin{aligned}
\Delta_1
 &=\sum_{a,d}\partial_{m_{ad}}
  \left(\sum_i\beta_{id}\partial_{b_{ia}}
       -\sum_j\alpha_{aj}\partial_{c_{dj}}\right),\\
\Delta_0
 &=\sum_{i,j}X_{ij}\sum_a
  \left(\partial_{\alpha_{aj}}\partial_{b_{ia}}
       +\partial_{\beta_{ia}}\partial_{c_{aj}}\right),\\
\Delta&=\Delta_1+\Delta_0.
\end{aligned}
\]

Give an even monomial squared norm equal to the product of its exponent
factorials, give an ordered odd monomial squared norm one, and make
distinct monomials orthogonal. In each fixed external weight this is a
finite-dimensional positive pairing. The dual of the original quotient
by the images of \(R_{da}\) is precisely the joint kernel of the actual
adjoints

\[
R_{da}^\dagger
=\sum_i\beta_{id}\partial_{b_{ia}}
+\sum_j\alpha_{aj}\partial_{c_{dj}}.
\]

The adjoint endpoint differential is

\[
\Delta_1^\dagger
=\sum_{a,d}m_{ad}
  \left(\sum_i b_{ia}\partial_{\beta_{id}}
       -\sum_j c_{dj}\partial_{\alpha_{aj}}\right).
\]

Direct differentiation gives, as identities before imposing any quotient,

\[
\begin{aligned}
\{\Delta_1,R_{da}^\dagger\}&=0,\\
\{\Delta_1^\dagger,R_{da}^\dagger\}
 &=-\sum_bm_{bd}E^{\mathrm{left}}_{ab}
   +\sum_cm_{ac}E^{\mathrm{right}}_{dc}.
\end{aligned}
\]

The second expression vanishes on the original character space:
\(-Nm_{ad}+Nm_{ad}=0\). Both \(\Delta_1\) and
\(\Delta_1^\dagger\) therefore preserve the actual joint kernel of
\(R^\dagger\), with the even-character conditions still imposed.
They remain mutual adjoints on that space. Each endpoint cohomology class
has a unique representative in the joint kernel of
\(\Delta_1\) and \(\Delta_1^\dagger\), by finite-dimensional positive
linear algebra. The calculation solves this joint kernel directly.

The full dual differential is the original adjoint

\[
\Delta^\dagger=\Delta_1^\dagger
+\sum_{i,j,a}(b_{ia}\alpha_{aj}+\beta_{ia}c_{aj})\partial_{X_{ij}}.
\]

Computing its ranks on the exact dual relative space gives the dimensions
of the original quotient cohomology. Dualization does not change these
finite-dimensional dimensions.

## 3. The actual external superalgebra and its two different signs

The external row action on the endpoints is
\(\sum_a b_{\ell a}\partial_{b_{ia}}
+\sum_d\beta_{\ell d}\partial_{\beta_{id}}\).
The external column action is
\(\sum_d c_{dm}\partial_{c_{dj}}
+\sum_a\alpha_{am}\partial_{\alpha_{aj}}\).

Consider the original odd multiplication operators

\[
O_{ij}=\sum_a(b_{ia}\alpha_{aj}+\beta_{ia}c_{aj})
\]

and the signed contraction operators

\[
C_{ij}=\sum_a
(\partial_{\alpha_{aj}}\partial_{b_{ia}}
-\partial_{\beta_{ia}}\partial_{c_{aj}}).
\]

Their anticommutator is exactly

\[
\begin{aligned}
\{C_{ij},O_{\ell m}\}
={}&\delta_{jm}
  \left(\sum_a b_{\ell a}\partial_{b_{ia}}
       +\sum_d\beta_{\ell d}\partial_{\beta_{id}}\right)\\
 &-\delta_{i\ell}
  \left(\sum_d c_{dm}\partial_{c_{dj}}
       +\sum_a\alpha_{am}\partial_{\alpha_{aj}}\right).
\end{aligned}
\]

The two scalar contributions \(k\delta_{i\ell}\delta_{jm}\) cancel.
The like odd anticommutators vanish. Together with the displayed even
actions, these are the matrix relations for
\(\mathfrak{gl}(q|q)\), with the column action carrying the indicated
minus sign.

Both odd operators supercommute with \(R^\dagger\) and with
\(\Delta_1^\dagger\), and commute with both auxiliary even actions.
They therefore act on the original relative endpoint cohomology. These
are explicit chain operators, so the action is stronger information than
a formal character identity.

Their action on cohomology must not be confused with an action on chosen
harmonic representatives. In fact,

\[
\{\Delta_1,O_{ij}\}
=2\sum_{a,d}\beta_{id}\alpha_{aj}\partial_{m_{ad}},
\]

which is generally nonzero. Thus \(O_{ij}\) need not carry a joint
harmonic representative to a joint harmonic representative.

The physical contraction in \(\Delta_0\) instead has a **plus** sign:

\[
\sum_a
(\partial_{\alpha_{aj}}\partial_{b_{ia}}
+\partial_{\beta_{ia}}\partial_{c_{aj}})
=O_{ij}^\dagger.
\]

Replacing that plus sign by the symmetry minus sign changes the original
differential. Replacing the symmetry minus sign by the physical plus sign
breaks the displayed superalgebra. The verifier checks both identities
and includes explicit negative controls for this wrong-sign substitution.

## 4. A proved width injection

Fix a right external partition \(\mu\), with first part
\(\mu_1\le k\). In its Schur decomposition the right endpoint module is
the simple covariant tensor module

\[
S_\mu(\mathbb C^{k|k}),
\]

whose even coordinates are the original \(c\) and whose odd coordinates
are the original \(\alpha\). Its component of \(c\)-degree zero is
\(S_{\mu'}(\mathbb C^k)\), where the prime transposes a partition. It is
nonzero precisely under the width condition. The required simplicity and
Schur decomposition are the covariant-tensor facts recalled in
[Cheng–Kwon–Lam, Section 2.3](https://arxiv.org/html/0801.0914v2).

The common kernel of all right odd lowering operators

\[
\sum_j\alpha_{aj}\partial_{c_{dj}}
\]

has no vector of strictly positive \(c\)-degree. To prove this, suppose
such a nonzero vector has degree \(t>0\). The submodule it generates can
be ordered using lower odd operators, even operators, and upper odd
operators. Lower odd operators kill the generating vector, even operators
preserve \(c\)-degree, and upper odd operators increase it. This gives a
nonzero submodule contained in degrees at least \(t\). Simplicity forces
that submodule to be the entire module, contradicting its nonzero
degree-zero component.

Now take an actual relative vector, annihilated by all
\(R_{da}^\dagger\), and suppose its restriction at \(c=0\) is zero.
Its least nonzero \(c\)-degree is positive. In one lower \(c\)-degree
the relative equation contains only the right lowering operator applied
to that least component: the left term
\(\sum_i\beta_{id}\partial_{b_{ia}}\) preserves \(c\)-degree.
Every coefficient in the remaining variables must therefore belong to
the forbidden common kernel just described. This contradiction proves
that restriction at \(c=0\) is injective on the full relative cochain
space in this external type.

Restriction also intertwines \(\Delta_1^\dagger\) with the one-sided
adjoint obtained by keeping only its \(b\partial_\beta\) term. For a
relative vector, the equation \(R^\dagger f=0\) gives

\[
\Delta_1 f
=2\sum_{a,d,i}\partial_{m_{ad}}\beta_{id}\partial_{b_{ia}}f.
\]

Hence restriction sends a full joint harmonic vector to a one-sided
joint harmonic vector. It is injective there, and consequently induces
an injection on endpoint cohomology in every right external type with
\(\mu_1\le k\). Dually, inclusion of the original one-sided complex
into the full quotient is surjective on these endpoint cohomology spaces.

This argument proves injection. The separate
[actual induced-Koszul calculation](recovered_comparison.md#3-the-actual-casimir-block-of-the-induced-term)
evaluates the full relative multiplicities and the one-sided multiplicities.
Their equality turns this proved injection into an isomorphism; the
argument establishing that equality is part of the recovered proof.

## 5. The precise one-sided Kostant input

In the original one-sided complex, set \(c=0\), retain both even
character equations, and do not impose an odd-relative quotient on that
one-sided space. After extracting the right determinant character
\(\det^N\), the \(m,\beta\) coefficient module is exactly

\[
S_{(N^k)}(\mathbb C^{k|q}).
\]

This follows from the super Schur decomposition of the polynomial
algebra on \(m\) (even) and \(\beta\) (odd), whose common right
auxiliary factor has dimension \(k\). The determinant character selects
the rectangle with \(k\) rows of length \(N\).

The actual one-sided adjoint

\[
\sum_{i,a} b_{ia}\sum_d m_{ad}\partial_{\beta_{id}}
\]

is the odd-nilradical cochain differential for this simple covariant
module: the commuting original \(b\) variables are its cochain
variables. The original \(\alpha\) variables remain exterior spectators,
and the other determinant character is selected afterwards. Therefore
[Cheng–Kwon–Lam, Corollary 5.1](https://arxiv.org/html/0801.0914v2)
applies to this **one-sided** cohomology.

The full complex has the additional joint conditions
\(R^\dagger f=0\) and both endpoint families. It is a relative
cohomology problem for \(\mathfrak{gl}(k|k)\), rather than the
one-sided nilradical complex to which that corollary applies. Applying the
corollary directly to the full relative complex would leave an unproved
comparison step. The [recovered proof](recovered_comparison.md) instead
identifies the full relative multiplicity with Hom from the actual induced
Koszul term of Cheng–Kwon–Lam, evaluates its original Casimir block using
the split Kac flag in Theorem 5.1, and then proves the comparison of the
actual one-sided inclusion.

## 6. Fresh exact controls

The default verification command is read-only:

```sh
python verify.py
```

It reconstructs all results over \(\mathbb Q\), recomputes source hashes,
and compares the result with `checks.json`. `python verify.py --write`
regenerates the evidence after an intentional implementation change.

The native comparisons use the unchanged original
`code/holography/bg_complex_k.py`:

| Check | Exact number |
|---|---:|
| Original differential columns | 909 |
| Original odd-relation source columns | 5,535 |
| Original off-diagonal even-action columns | 4,612 |
| Signed external odd anticommutators | 6,815 |
| Raw monomials in nineteen complete finite complexes | 18,778 |

There are thirteen native parameter cases, fourteen complete endpoint
complexes, and five complete full-differential complexes. Every original
weight-space monomial is retained in each finite complex; every relative
highest-weight kernel and differential rank is computed by exact rational
elimination. The coefficient engine also checks both original relative
descent identities and all commutation identities required for the
external superalgebra.

Selected full-differential results are:

| \((q,k,N)\) | Left and right external types | Complete cohomology multiplicities |
|---|---|---|
| \((2,1,0)\) | \((2,2),(2,2)\) | One in ghost degree \(-3\) |
| \((2,2,0)\) | \((2,2),(2,2)\) | Zero |
| \((2,2,1)\) | \((2,1),(2,1)\) | Zero |
| \((2,2,1)\) | \((2),(2)\) | One in ghost degree zero |
| \((3,2,1)\) | \((1,1,1),(2,1)\) | Zero |

The first two rows retain the original rank-zero theory and demonstrate
an actual change between one and two auxiliary flavours. The unequal
external types in the last row are computed directly.

The independent [nonlinear calculation](../../near-rank-comparison/README.md)
constructs a complete 25,920-term preimage and verifies the coefficient
\(-36\), including the nonzero quadratic map that a linear-strand check
alone would miss.

## 7. The recovered full comparison and its exact scope

The [complete proof](recovered_comparison.md) supplies the further steps
that the preceding injection and finite checks alone cannot supply.
It first proves the original endpoint Laplacian identity

\[
\{\Delta_1,\Delta_1^\dagger\}
=\bigl(\kappa(\lambda)+\kappa(\mu)+2N|\lambda|\bigr)\,1,
\qquad
\kappa(\lambda)=\sum_i\lambda_i(\lambda_i+1-2i).
\]

Every relative highest vector in all fourteen endpoint test complexes
passes this exact identity, including Laplacian scalars \(0,2,4,6\).
The uniform proof derives it from the original oscillator operators.

The actual induced-Koszul Hom calculation then gives every non-vacuum
endpoint pair, once each:

\[
\begin{aligned}
\lambda&=(s+\alpha_1,\ldots,s+\alpha_s,s^N,\beta),\\
\mu&=(s+\beta'_1,\ldots,s+\beta'_s,s^N,\alpha'),\\
L&=s(N+s)+|\alpha|+|\beta|,\\
\deg_m&=N(k-s),\qquad
g=-s^2-|\alpha|-|\beta|.
\end{aligned}
\]

Here \(1\le s\le\min(k,q-N)\), the partition \(\alpha\) has at most
\(s\) rows, \(\beta\) has at most \(s\) columns, and both displayed
external partitions have at most \(q\) rows. This statement includes
\(N=0\). The additional vacuum has \(L=0\), empty degree \(Nk\), and
ghost degree zero. The code's endpoint formula remains only a comparison
target for its independent finite calculations; the theorem is proved by
the actual Hom calculation and its exact shuffle, rather than by these
examples.

The full positive-rank auxiliary complex, after polynomial elimination of
its constant contractible pairs, is isomorphic to the first \(k\)
strands of the minimal Lascoux resolution of
\(\mathbb Q[X]/I_{(N+1)\times1}\). The comparison preserves all nonlinear
connecting maps up to an invertible polynomial change of free basis.
The zero-rank case is the separately proved Koszul subcomplex consisting
of partitions with at most \(k\) diagonal boxes.

For every \(N\ge0\), the first original Berezin kernel is exactly

\[
L=(k+1)(N+k+1),\qquad
g=1-(k+1)^2,\qquad
\lambda=\mu=((k+1)^{N+k+1}).
\]

It occurs when \(q\ge N+k+1\). Every negative group below that letter
degree vanishes. If \(q\le N+k\), the full auxiliary comparison is an
isomorphism in every degree. If \(q=N+k+1\), its entire negative
cohomology is

\[
H^{1-(k+1)^2}=(\det X)^{k+1}\mathbb Q[X],
\]

with all other negative ghost degrees zero. The proof also constructs
the original inter-flavour chain map and establishes its nonvanishing on
every endpoint summand that is already present.

The original physical differential is handled by the finite letter
filtration below this onset. At physical rank two and three auxiliary
flavours the bound is \(24\) letters. The level-36 primary's complete
charge sector has maximum letter number \(18<24\), so the theorem
establishes existence of a lift there. A complete expanded three-flavour
level-36 representative has not been computed in this directory.
Later negative groups at unrestricted external dimension, their survival
under the physical differential, quantum corrections, and the normalized
punctured-bulk comparison remain separate calculations.
