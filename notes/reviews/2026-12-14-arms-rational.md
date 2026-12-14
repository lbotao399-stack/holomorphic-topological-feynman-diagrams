# Independent check of the two active graphs

Run `python3 -B 2026-12-14-arms-rational.py` and compare the adjacent JSON.
Joining endpoints outside each of the 8,008 six-sets and testing separation
of the four sources recovers precisely the 101 cases in `arms_rational.json`.
Invert the first nonsingular pair of columns of the two bare rows to
parametrize their common annihilator. For 22 supplied rational witnesses,
the six evaluated rows have rank below three on both graphs.

For each other case, flatten the six restricted matrices on each graph
and take the first three rows after exact row reduction. Evaluating at
a ternary functional and taking the determinant gives one cubic per graph.
Use the quotient routine of `2026-12-14-four-direct.py` modulo the supplied
prime. In all 79 cases degrees four and five have dimension nine,
multiplication by the second coordinate is invertible, and the first
coordinate divided by the second has irreducible degree-nine characteristic
polynomial.

These dimensions lift because the product relation between the cubics
gives a lower bound of nine in both degrees, while the modular ranks
give the opposite bound. Invertibility lifts, and surjectivity persists
in higher degrees by multiplication by all linear forms. The same product
relation gives the lower bound nine thereafter. Thus the intersection
lies in this affine chart and its algebra is a degree-nine field by
irreducibility modulo the prime. In particular there is no rational point.
Combining with the 62 sets having at least three active graphs as in
`arms.md` gives 141 rational successes.
