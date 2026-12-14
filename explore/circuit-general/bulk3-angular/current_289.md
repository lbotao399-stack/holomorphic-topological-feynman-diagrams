# The 48 first currents of graph 289

Use the [original orientation and source convention](README.md#current-and-orientation-conventions).
The [complete tensor](current_289.json) has 18 positive, 24 negative
and 6 zero entries. Slots are ordered by edge and then source.
The [conservation and symmetry equations](direct.py) for the eight
automorphisms have rank 47 on 325 rows. Their last free entry is the
flow $7\to11$ for injection at 10 and withdrawal at 11. Its integral is
$$
 \frac{20832105493636814471}{5490976978206720000000}
 +\frac{1454401710379}{145118822400000}\zeta(3)
 -\frac{3933780599963}{282457663488000}\zeta(5)
 -\frac{648331}{467026560}\zeta(7).
$$
Together with the [bare value](more_bare.json) this determines
every entry over the rationals. The two resulting coefficient vectors
are independent in the formal channel space.

## Moving the insertion past the stars

The [calculation](current_289.py) begins with the signed bare numerator
of 673,745 monomials. Suppress the four bivalent vertices and put
$$
 p=\frac{t_{11}}{t_{11}+t_{14}},\qquad
 q=\frac{t_{13}}{t_{13}+t_{15}},
$$
using the original edge resistances. These are the first shares on
$5,10,7$ and $6,11,7$. Solving the two bivalent equations loads
$(5,6,7)$ by $(1-p,q-1,p-q)$. Elimination at 0 and 4, including
the parallel merge between 1 and 2, preserves all three potentials
and the resistance of the reduced edge $6\to7$.

Write $T_j$ for the current on this edge with injection at $j$
and withdrawal at 6 on the resulting network. In the given direction
the reduced flow equals $(1-p)T_5+(p-q)T_7$. The original flow from 7
to 11 is the second share $q$ minus this reduced flow. Thus the mark is
$$
 -T_5+p(T_5-T_7)+q(1+T_7).
$$
In the weighted spanning tree formula, remove edge $67$ if present.
The constant term counts trees with 5 on the side of 7, the $p$
term those with 5 on the side of 6, and the $q$ term trees missing
this edge. These partition the 224 cotree monomials into 80, 30 and
114 respectively. All three polynomials have coefficient one.

For each original numerator monomial with exponents $a_i$, ordinary
simplex integration of the four shares gives the bare coefficient
times the product over chains of
$$
 \frac{\prod_{i\ \mathrm{in\ chain}} a_i!}
      {\left(\sum_{i\ \mathrm{in\ chain}}(a_i+1)-1\right)!}.
$$
The two additional integrals have multipliers
$(a_{11}+1)/(a_{11}+a_{14}+2)$ and
$(a_{13}+1)/(a_{13}+a_{15}+2)$. This follows by increasing just
the corresponding first exponent in the beta integral. All three
tables therefore use the same level-eight star transformation. Only
at its output do we multiply by the three tree polynomials and add,
raising the level to nine. The unweighted table reproduces the
archived dual numerator digest before multiplication.

## Checks and replay

After planar duality to $V7\_2$ the 1,407,143 monomials give
242,521 groups and 26,054 plane rows. The
[independent calculation](../../../notes/reviews/2026-12-13-current289.md)
checks the transfer by cofactors, the scalar reduction and the full
tensor. Real Euler integration cancels all seven polar orders and
the finite $\zeta(3)^2$ coefficient. The marginal share density for
this insertion has rank 17. The [four-share calculation](../../../notes/reviews/2026-12-13-current-squares.md)
proves rank 46 before taking that marginal for both 289 and 334.

From this directory run

~~~sh
archive=$(mktemp -d)
python3 -B current_289.py --export "$archive" | cmp - current_289.json
python3 -B ../../../notes/reviews/2026-12-13-current289.py "$archive" | cmp - ../../../notes/reviews/2026-12-13-current289.json
~~~

With the same export directory, pass `--resume shares` after the
three star tables have been saved or `--resume weights` after the
grouped integral has been saved.
