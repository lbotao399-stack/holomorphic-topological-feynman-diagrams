# Independent original-current and orientation review

The complete holomorphic atlas and its compact convergence proof pass this
review. The separate finite replay covers every chart in 20 graph atlases:
244 charts, 3,824 original current entries and 1,396 original omitted-edge
density cofactors. It detects 80 nonzero odd-dimensional failures of the
earlier two-dimensional sign. Every chart inverse and every normalized
tree-weight exponent are also checked. These are finite exact controls;
the dimension-independent argument is given below.

Run the read-only replay from the repository root:

```sh
python explore/circuit-general/holomorphic-cube-api/independent.py
```

The exact original values and input hashes are in
[`independent.json`](independent.json). The comparison target uses the
grounded Kirchhoff equations and all density cofactors, independently of
the atlas's positive tree-current formula. Edge directions and edge orders
are changed before each complete atlas is constructed.

## Coverage and the closed boundary

The inequality for each chosen tree edge says that its resistance is no
larger than every cotree resistance whose fundamental cycle contains it.
This is the minimum-spanning-tree cycle criterion. Together with the cotree
order, it places each positive point with distinct resistances in exactly
one chart interior. Ties lie on the integration boundaries. Thus the atlas
contains the entire positive projective domain with multiplicity one away
from measure-zero boundaries.

Every normalized tree weight is a monomial in the cube coordinates. The
chosen minimum tree has minimal product of tree resistances: applying the
same greedy criterion to their logarithms preserves the ordering. Its
cotree product is consequently maximal. Each normalized weight is at most
one everywhere on the open cube. A negative exponent would make that
monomial diverge when its corresponding coordinate tends to zero with all
others fixed, contradicting this bound. Every exponent is therefore
nonnegative. A different tree omits a chosen tree edge, so its monomial
contains the positive power of that edge's own cube coordinate. Only the
chosen tree contributes the constant one.

It follows that the normalized denominator is at least one on every
closed cube. All original currents, their derivatives and every finite
product of original currents are continuous rational expressions there.
The determinant bound uses row multilinearity and remains convergent even
at a singular midpoint matrix. Finitely many complete cubes and uniform
refinement give interval widths tending to zero. This proves termination
for every positive rational requested width when no explicit resource
limit is imposed.

## Odd-dimensional orientation

Use the repository's fundamental cycle matrix, resistance matrix and
Kirchhoff polynomial. Differentiating the original cycle voltage equation
and the fixed-source divergence equation gives, in each holomorphic
direction,

\[
\mathrm d y_{\mathrm{cotree}}
=-\bigl(C_{\mathrm{tree}}tC_{\mathrm{tree}}^{\mathsf T}\bigr)^{-1}
 C_{\mathrm{tree}}\operatorname{diag}(y)\,\mathrm d t.
\]

Here the exterior differential varies the original resistances and keeps
every source fixed. The inverse determinant contributes one Kirchhoff
denominator per holomorphic direction, and the negative inverse contributes
the sign `(-1)^(H n)`. Changing the fundamental cycle basis to the original
positive cycle basis contributes `sigma_tree^H`. Reordering the cotrees
contributes the cotree permutation sign to power `H`. Transposing the
component-first and edge-first orders contributes
`(-1)^(binom(H,2) binom(n,2))`. Finally the original projective monomial map
has orientation `det[1,time exponents]`. Their product is precisely the
implemented sign. No determinant is divided out when it vanishes.

This validates the pure holomorphic portion of the original bulk evaluator
domain. The one-real-direction wrapper has its separate homogeneity,
Fourier-phase and unbounded-tail proof. Finite transcendental expressions,
defect calculations and practical run-time bounds have separate scopes.
