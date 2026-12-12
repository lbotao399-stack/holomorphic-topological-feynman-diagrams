# Independent review of the eight-dimensional all-order sign

This internal AI review concerns
[`all-orders-sign/PROOF.md`](../../explore/taxonomy/8d-order-three/all-orders-sign/PROOF.md)
and its exact replay. It was performed separately from their implementation
on 8 December 2026. It gives no external peer-review credit.

## Algebraic sign and normalization

The old native scalar convention is
\(I_\Gamma=(-1)^{n(n+1)/2}K_\Gamma\). The new proof identifies the
ordinary heat integral with the original \(K_\Gamma\) density before
converting this scalar convention. Its sign argument includes both parts
that must be retained at even holomorphic dimension.

First, in the ordinary marked four-form, the complementary-minor
calculation gives the exponent

\[
3\binom{E}{2}+4j,
\qquad E=4n+1.
\]

This is even for every nonnegative order. The four copies of the cycle
matrix have determinant \(U^4\), and the cotree-coordinate permutation
is even. Thus the unsigned ambient exterior calculation is
\(\mathcal E_j=U^4\det J^{(\widehat j)}\).

Second, every native edge derivative is odd, whereas each non-heat
bosonic propagator is a three-form. Moving these form factors before
the derivatives gives

\[
(-1)^{\binom E2-j}=(-1)^j.
\]

This restores the actual projective heat-face sign. Omitting it would
give inconsistent marked densities; the replay's negative controls reject
that omission. These signs are separate from the native component and
color Koszul signs, which remain in the original order.

The Gaussian scalar count also checks algebraically. There are
\(3n+1\) integrated vertices, \(4n+1\) edges and \(4n\) contracted
numerators. With the original heat integral \(A_0\) and ordered measure
constant \(c_\Omega=16\), the multiplier is

\[
A_0\left(\frac{A_0^4}{16\pi^4}\right)^n.
\]

The classical cubic has its separate slot factor \(1/2\). Every
positive-order degree-two or degree-three vertex has six slot assignments,
cancelling the interaction's factor \(1/6\). Fixing the established
positive one-loop convention then gives

\[
\epsilon_n=(-1)^{n(n-1)/2},
\qquad
\kappa_\Gamma=\frac{(-1)^{n(n-1)/2}}
 {|\operatorname{Aut}(\Gamma,r)|}.
\]

The normalized heat multiplier is one constant times a geometric power,
so its product is independent of the split of the total order. The
sequence \(\epsilon_n\) by itself is not claimed to have that property.
This distinction is handled correctly in the proof. The low-order fitted
systems are comparisons rather than assumptions of the derivation.

## Analytic dependency

The cited source was opened and checked directly:
[Wang, arXiv:2401.08113v4, Theorem 7 and the composition definition before
equation (4.8)](https://arxiv.org/pdf/2401.08113v4).
The theorem has the edge-shuffle factor \((-1)^{(d+1)\sigma}\), which
at \(d=4\) is \((-1)^\sigma\). The composition definition contains
the factor involving the inner edge count minus one. For the present
rooted inner graph that number is \(4b\), so this additional factor
is even. The new proof records the compensating shuffle of odd component
edge derivatives.

The application to normalized supercharges still uses the existing
analytic theorem and face-factorization argument. The new direct result
is the all-order sign and normalization identification. The finite
replay does not independently calculate every scalar period or the full
quadratic identity at every order. The [drv] qualification on that
analytic extension must therefore remain.

## Independent executable replay

The default command was executed independently:

```sh
python3 explore/taxonomy/8d-order-three/all-orders-sign/verify.py
```

It passed:

| Order | Rooted classes | Original marked identities | Physical parity marks |
|---:|---:|---:|---:|
| 1 | 1 | 5 | 30 |
| 2 | 3 | 27 | 243 |
| 3 | 12 | 156 | 1,872 |
| 4 | 63 | 1,071 | 16,065 |
| Total | 79 | 1,259 | 18,210 |

All 1,259 marked examples are nonzero. They retain original grounded
currents and an independently chosen spanning tree. The five one-loop
marks also agree with literal exterior expansion. The native scalar
density agrees on all seventy-nine graphs. The incorrectly unsigned
heat-face formula fails on 590 nonzero odd marks.

The separate native component checks cover 7,362 interleaved graded edge
products and all sixty-two nonzero monomials of length at most three in
the declared six-letter classical algebra. Fifty-five have a nonzero
classical image. The original order-two and order-three fitted data agree
with the new formula.

The first default replay passed every mathematical assertion but exposed
a tuple-versus-list mismatch in the final JSON certificate comparison.
The implementation was corrected to compare JSON-normalized structures.
The mathematical certificate was unchanged. A second independent default
execution then completed with `certificate replay: equal`.

## Credit and remaining scope

The unresolved \(\mathbb C^{4|1}\) sign at orders four and higher was
explicitly listed in B4. Its algebraic resolution, with a direct
order-four original-form test on all sixty-three rooted classes, supports
a conservative partial increment of \(1/16\):

\[
5.875+\frac1{16}=5.9375.
\]

This does not restore full B4 credit. The earlier audit's remaining
higher-dimensional operator and anomaly evidence limitations are
preserved. No new score is assigned for repeating low-order controls,
enumeration alone, or the external analytic theorem. Combined with the
separately reviewed imported calculations and all-angle exchanges, the
supported total is

\[
88+\frac3{16}+\frac1{16}+\frac1{16}
=\frac{1413}{16}=88.3125.
\]
