# Inversion of seven Cartan pairs

Consider a multilinear expression in fourteen labelled Cartan arguments on seven orthogonal axes. Its values are allowed to be polynomial symbols modulo total momentum. Suppose that it is invariant under all permutations and independent sign changes of the axes, and vanishes when any of the axes is absent. Thus only assignments using each axis exactly twice can be nonzero. They give a function $f$ on the perfect matchings of fourteen positions. In this convention the gauge momenta stay in their original labelled slots throughout. Only the colour arguments change.

Fix one pair of positions and put the same axis there. Group the remaining six axes into three pairs. In each such pair use the orthogonal axes $(e_i+e_j)/\sqrt2,(e_i-e_j)/\sqrt2$ on the two corresponding pairs of positions. Suppose the evaluation, **averaged over assignments of the six rotated axes**, vanishes for every initial matching and every distinguished pair. Then $f=0$.

Indeed on four positions $a,b,c,d$ the rotation of $(ab)(cd)$ gives
$$
 \tfrac12\big((ab)(cd)-(ac)(bd)-(ad)(bc)\big)
$$
after dropping assignments with a missing axis. The factor $1/2$ comes from the two equal terms for each surviving pairing. Interchange of the rotated axes does not affect the answer. The average over assignments therefore weights equally the fifteen pairings of the six position pairs. Sum also over the seven choices of the distinguished pair and discard the nonzero common scalar. The resulting operator on functions on matchings sums these $105$ choices, each with the product of three signed replacements in parentheses.

This operator commutes with the permutation of the fourteen labels. Fix a reference matching. Its stabilizer permutes its seven edges and interchanges their ends. The orbits of the stabilizer on all matchings are indexed by partitions of seven. Superimpose a matching on the reference one and record the half-lengths of the alternating cycles, counting a common edge as a two-cycle. Equal half-lengths give isomorphic unions with both matchings marked, proving the orbit description.

It suffices to invert the operator on the fifteen functions constant on those orbits. In fact, if a kernel element were nonzero at some matching, permute this matching to the reference and average over its stabilizer. This leaves a kernel vector with the same nonzero value there. The [integer calculation](radial.py) takes one representative of each orbit and computes the signed multiplicity of each output orbit. Every row sums to $-105$. The [matrix](radial.log) has determinant
$$
 \boxed{-2^{37}3^{18}5^6 7^5 19=-265678402705778987237376000000}.
$$
It follows that every unrotated matching is detected. Averaging with only one fixed pair would lose information.

Run ./replay.sh from this directory.
