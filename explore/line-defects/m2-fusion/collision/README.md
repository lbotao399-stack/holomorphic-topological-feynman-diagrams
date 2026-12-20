# Coincident M2 lines

At $\epsilon_2=\sigma j\epsilon_1$ with $j\ge2$, $\sigma=\pm1$
and $\epsilon_1=\hbar/(4\pi^2)\ne0$, $j$ defining sites on a
common transverse position admit a polynomial quotient. Its
colour is the symmetric or exterior power of the defining
colour and its coordinate commutator is $\sigma\epsilon_1$.
The double pole measured by the [Wilson calculation](../kernels.md)
fixes the inverse-square interaction. Its two local solutions
lead to different global state spaces.

* [Polynomial extension and all jets](fusion.md). On ordered
  separated centres the quotient matches the iterated
  [GRZ](https://arxiv.org/abs/2309.16929v3) coproduct.
* [Pair channels](pairs.md) and [global polynomial states](global.md).
  With $j$ or more spare sites, pair tests can miss a necessary
  identification between different choices of marked cluster.
* [Invariant subspaces](layers.md). For $m$ nonzero clusters and
  $n$ singletons the full mode representation has one chain
  of length $1+\lfloor n/j\rfloor$.
* [Determinant branch](determinant.md). At $\sigma=-1$, $j=K$
  the physical currents ignore the determinant centres. The
  remaining kernel is simple. [Degree series](count.md)
  give the first excitation at each equal colour occupation
  and the full distribution of determinant multiplicities.
* [Chern–Simons matrix model](matrix.md). For symmetric clusters
  without singletons the two opposite pole choices are perfectly
  paired over symmetric positions. [Individual momenta](assignment.md)
  give a second derivation of the differential transpose.

These are algebraic statements for the chosen extension across
the original diagonals. The graph calculations compare the low
transverse modes directly. The full mode statements use the
[formal line algebra](../rigidity.md) with its specified hypotheses.
No assertion about analytic convergence of coincident Wilson
integrals or a bound-state inner product is needed.

## Exact checks

Use Python 3.10 or later in this directory.

```bash
set -eo pipefail
for t in spin dunkl triple_pairing determinant count
do
  python3 -B "$t.py" | cmp - "$t.log"
done
```

| Calculation | Replay |
|---|---|
| 74 signed image dimensions, including failure of pair-only tests | [spin](spin.log) |
| 930 signed restrictions of the two meromorphic operators | [Dunkl](dunkl.log) |
| Four special-fibre pairings of ranks 36, 16, 27, 216 | [pairing](triple_pairing.log) |
| 80 current determinants, 30 repeated restrictions, 120 mode identities | [determinant](determinant.log) |
| Weight series by integer elimination and composite ranks by enumeration | [counts](count.log) |

Independent AI checks supplied the first four scripts, including
the determinant-branch tests and the three-centre pairing.
All five scripts were replayed after integration.
