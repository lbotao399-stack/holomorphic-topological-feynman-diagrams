# Two star obstructions from the unsuppressed Kirchhoff equations

The [radial substitution](../../explore/circuit-general/bulk3-angular/wagner/obstruction.md)
checks out. At fixed triangle fractions $u,v,w$, the three powers
on the right of (1) sum to $2q-r$. Thus including the measure and
removing the common linear radial factor from the denominator gives
$\rho^{q-r-1}$. The left has two more radial powers for each unit of
$r$, and the remaining angular multiplier is $(uvw)^r$. Inverting
the radius about $C/(Auvw)$ cancels this multiplier and supplies
$(C/A)^r$. Convergence at infinity requires $r<q$. This locates
the exterior denominator even after all perimeter powers are removed.

## Independent computation

The [driver](2026-12-13-obstruction.py) and
[integer evaluator](2026-12-13-obstruction.cpp) retain all twelve
vertices and sixteen resistances. Ground vertex 11, use the three
unit inputs at 8, 9, 10 and solve the grounded Laplace equations
with conductances $1/t_e$. Denote the matrix by $L$ and currents by
$Y$. For a fundamental cycle matrix $C_0$ obtained from a spanning
tree, put
$$
 U=\det L\prod_e t_e,\qquad
 M_{(i,j),e}=Y_{ei}(C_0)_{je}\quad(e\ne0).
$$
The level-eight numerator from the original projective volume
formula is $U^5\det M/t_0$, up to one constant orientation sign per
graph. Every division used for these evaluations is checked modulo
$1000000009$.

Integrate the four positions by the three-node interval rule,
checking the six moments of degrees zero through five. On three
segments use fractions $((1-u)(1-v),(1-u)v,u)$ and include
$1-u$ in the measure. The linear-minor chain degree bound of four
makes the rule exact. At every star interpolate the two degree-24
polynomials at $5,6,\ldots,29$ by inversion of the power matrix.
For the exterior test also compute the collapsed cycle determinant
using one cycle column per chain. At each supplied root the constant
arm term agrees with the reported nonzero value and the mixed
difference in arms one and two vanishes. Increasing just the
selected exterior coordinate by one gives nonzero mixed difference,
checking the simple rational root criterion.

All 800 witnesses at the specified degrees agree, up to a common
sign on each of the 63 graphs. The signs are positive on 40 and
negative on 23. In the first test the nonzero term of degree $d$
forces order at least $19+n-d$, where $n$ counts arm subdivisions.
In the second the degree $h$ forces order at least $h+n-5$ after
reflection. Different positive classes have different homogeneous
degrees in the triangle, so they cannot cancel as polynomials.

| Lower bound | Perimeter | Exterior |
|---:|---:|---:|
| 3 | 6 | 6 |
| 4 | 292 | 292 |
| 5 | 32 | 32 |
| 6 | 68 | 70 |
| 7 | 2 | 0 |

The [receipt](2026-12-13-obstruction.json) records the digest of
the signed coefficients and $800\cdot25\cdot81=1620000$ grounded
evaluations. The conclusion concerns these two transfers at fixed
triangle level eight. A modular zero is never used to infer an upper
bound on a pole order.

~~~sh
python3 -B 2026-12-13-obstruction.py | cmp - 2026-12-13-obstruction.json
~~~
