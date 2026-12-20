# Independent positive-deficit q=7/2 scalar K5 check without contracted boundaries

This is a smaller exact replay of the positive-deficit portion of the already-published q7 scalar table, using the new nonpositive-deficit direct theorem. There are 13 unknown positive orbits, four in the first deficit pocket \((1,1,1,1,3)\) and nine in \((1,1,1,2,2)\). Discarding zero projected rows, the 55 ordinary and marked q5-to-q7 cotree shifts provide 44 rows on those 13 unknowns. Their integer coefficient matrix has rank 13.

The accompanying program chooses a deterministic square submatrix: first prefer the next row with the smallest number of new nonpositive coefficients, then fewer total nonzero orbit coefficients, then the original row order, adding it only when independent. The resulting determinant is exactly \(414720\). It uses only these three q5 source labels:
- 1122212211: ordinary + mark 0;
- 1112122221: marks 2,4,9,3,5,0;
- 1112221212: marks 2,3,0,4,9.

Edge marks are zero-based in lexicographic edge order. Indexed cotree multiplicities are kept after canonicalization. Their RHS factors are 1 for the ordinary shift and \(2\alpha_e/5\) for a mark. No q7 contracted-boundary identity, same-pole position row, or old solved q7 value is used in the computation.

Exactly 46 required q7 nonpositive-deficit orbits are calculated via conformal terminal inversion and polynomial tensor expansion: 32 zero-coupling charts, 12 quadratic-numerator charts, and two quartic-numerator charts. These choices minimize the numerator degree for each input. The resulting exact 13 pairs use the repository \((\pi^5,\pi^7)\) normalization and match the previously archived table, which is used only as an independent output target. The first orbit 1133223231 evaluates to \(\pi^5/72-\pi^7/960\), and the near-uniform 2222222223 to \(-37\pi^5/720+\pi^7/192\). The result corroborates the old q7 table via a shorter identity basis and newly independent direct arithmetic; it is not a newly discovered period value.
