# A complete nonlinear map in the original two-flavour relative complex

9 December 2026. Exact rational reconstruction at physical rank \(N=1\),
auxiliary flavour number \(k=2\), and external dimension \(q=3\).

The original relative complex has a nonzero quadratic differential between
its first and second endpoint strands. Computed in its exact dual, the
coefficient of the adjoint map in the independently reconstructed
normalizations below is exactly

\[
\boxed{-36}.
\]

This is an explicit calculation in the original complex. It establishes
this nonlinear map and its full chain preimage. The general comparison
with every retained strand of the determinantal resolution is
[proved separately](../determinant-sector/general-flavour-endpoint/recovered_comparison.md).
This finite calculation is an independent control of that theorem.

Every displayed chain identity below is in the dual of the original
quotient, with the actual adjoint differential. The coefficient \(-36\)
refers to that normalization. The physical forward differential descends
to the quotient but does not preserve the chosen dual-kernel
representatives, so the same unqualified polynomial identity is not
asserted for the forward operator.

## 1. Original operators and exact relative representatives

The even variables \(X_{ij},b_{ia},c_{dj},m_{ad}\), the odd variables
\(\beta_{id},\alpha_{aj}\), and all relative equations are those in
[the original arbitrary-flavour engine](../determinant-sector/general-flavour-endpoint/README.md).
Indices \(i,j\) run from one to three and \(a,d\) run from one to two.
The code uses indices starting at zero. The two original differential
pieces are

\[
\begin{aligned}
\Delta_1
 &=\sum_{a,d}\partial_{m_{ad}}
   \left(\sum_i\beta_{id}\partial_{b_{ia}}
        -\sum_j\alpha_{aj}\partial_{c_{dj}}\right),\\
\Delta_0
 &=\sum_{i,j}X_{ij}\sum_a
   \left(\partial_{\alpha_{aj}}\partial_{b_{ia}}
        +\partial_{\beta_{ia}}\partial_{c_{aj}}\right).
\end{aligned}
\]

Use the positive polynomial pairing for which an even monomial has the
product of its exponent factorials as squared norm and an ordered exterior
monomial has squared norm one. Their adjoints are

\[
\begin{aligned}
\Delta_1^\dagger
 &=\sum_{a,d}m_{ad}
   \left(\sum_i b_{ia}\partial_{\beta_{id}}
        -\sum_j c_{dj}\partial_{\alpha_{aj}}\right),\\
\Delta_0^\dagger
 &=\sum_{i,j,a}
   (b_{ia}\alpha_{aj}+\beta_{ia}c_{aj})\partial_{X_{ij}}.
\end{aligned}
\]

The dual of the original odd-relative quotient is the joint kernel of

\[
\sum_i\beta_{id}\partial_{b_{ia}}
+\sum_j\alpha_{aj}\partial_{c_{dj}}
\qquad(1\le a,d\le2).
\]

Both original even determinant-character conditions remain imposed.
The verifier enumerates every monomial in the indicated weight and ghost
degree, solves these original equations together with the external
highest-weight equations over \(\mathbb Q\), and then imposes
\(\Delta_1=\Delta_1^\dagger=0\).

| Endpoint type on each side | Ghost degree | Empty-meson degree | Complete raw weight space | Relative highest space | Harmonic space | Expanded terms | Squared norm |
|---|---:|---:|---:|---:|---:|---:|---:|
| \((2,1,1)\) | \(-3\) | 1 | 1,352 | 1 | 1 | 1,240 | 576 |
| \((2,2,2)\) | \(-4\) | 0 | 1,047 | 1 | 1 | 858 | 1,152 |

The two normalized vectors are stored as `first_strand_highest` and
`second_strand_highest` in the coefficient archive. The normalization is
fixed by exact reduced-row elimination with the deterministic monomial
order in `original.py`; it is not fitted to the answer \(-36\).

## 2. Every term of the quadratic source

Starting with `first_strand_highest`, apply the original external row and
column lowering operators to obtain its nine translates. Each translate
has 1,240 terms and squared norm 576. Pair translate \((i,j)\) with the
\((i,j)\)-cofactor of the original \(3\)-by-\(3\) matrix \(X\), including
the sign \((-1)^{i+j}\), and sum all nine products. The resulting
`cofactor_source` is an external highest-weight vector of type
\((2,2,2)\) on each side:

\[
\begin{aligned}
\#\mathrm{terms}(\texttt{cofactor\_source})&=22320,\\
\langle\texttt{cofactor\_source},\texttt{cofactor\_source}\rangle&=10368,\\
\Delta_1\texttt{cofactor\_source}
 &=\Delta_1^\dagger\texttt{cofactor\_source}=0.
\end{aligned}
\]

The calculation next defines the actual polynomial `first_image` by
applying \(\Delta_0^\dagger\) to this complete source and computes

\[
\texttt{original\_primitive}
 =\frac12\Delta_1\texttt{first\_image}.
\]

Direct evaluation gives

\[
\begin{aligned}
\Delta_1^\dagger\texttt{original\_primitive}
 &=\texttt{first\_image},\\
\Delta_1\texttt{original\_primitive}&=0,\\
-\Delta_0^\dagger\texttt{original\_primitive}
 &=-36\,\texttt{second\_strand\_highest}.
\end{aligned}
\]

The factor \(1/2\) is verified by the exact identity
\(\Delta_1^\dagger\Delta_1\texttt{first\_image}
=2\,\texttt{first\_image}\), rather than by an assumed homotopy formula.

## 3. The complete original chain identity

Combining the two equations gives the full chain identity

\[
\boxed{
(\Delta_1^\dagger+\Delta_0^\dagger)
(\texttt{cofactor\_source}-\texttt{original\_primitive})
=-36\,\texttt{second\_strand\_highest}.
}
\]

Every polynomial in this identity obeys the original relative equations.
The complete preimage has 25,920 terms. No additional uncomputed
correction remains.

| Archived polynomial | Ghost degree | Matrix degree | Empty-meson degree | Expanded terms | Squared norm |
|---|---:|---:|---:|---:|---:|
| `cofactor_source` | \(-3\) | 2 | 1 | 22,320 | 10,368 |
| `first_image` | \(-4\) | 1 | 1 | 22,392 | 136,080 |
| `original_primitive` | \(-3\) | 1 | 0 | 3,600 | 68,040 |
| `second_image` | \(-4\) | 0 | 0 | 858 | 1,492,992 |
| `complete_chain_preimage` | \(-3\) | 1 and 2 | 0 and 1 | 25,920 | 78,408 |

The target norm independently satisfies

\[
1492992=36^2\cdot1152.
\]

Thus the complete quadratic map is nonzero. Endpoint multiplicities or a
character identity alone would not determine this coefficient. The
calculation also checks that the original full adjoint kills the target.

## 4. Reproduction and complete coefficient archive

From this directory run:

```sh
python verify.py
```

The default command reconstructs both exact joint kernels and every
polynomial, verifies all equations, and compares the certificate and
compressed archive byte for byte. It does not rewrite stored evidence.
`python verify.py --write` regenerates the certificate after an intentional
implementation change.

Files:

- `verify.py`: complete calculation and replay.
- `checks.json`: degrees, exact norms, term counts, and source/archive hashes.
- `original-polynomials.json.gz`: every exact rational coefficient of both
  harmonic vectors, all nine translates, and all five full-chain polynomials.
- `verify.log`: fresh generation transcript.
- `replay.log`: separate read-only replay transcript.

Each archive term is `[even_exponents, odd_mask, exact_coefficient]`.
The even order is all \(X\), then all \(b\), then all \(c\), then all \(m\),
in the row-major order specified in `original.py`. The exterior order is
all \(\beta\), then all \(\alpha\), also row-major. No coefficient is
omitted from the compressed archive.

## 5. Scope of the recovered result

This calculation recovers a complete, nonzero nonlinear differential of
the original relative complex and a complete chain preimage. The uniform
endpoint character and finite-flavour comparison are established in the
separate proof linked above. This certificate does not provide an expanded
level-36 lift at three auxiliary flavours; that remains a separate
computation.
