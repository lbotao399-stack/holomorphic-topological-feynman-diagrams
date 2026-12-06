# The 29 five-loop polynomial twistor graphs

The rooted five-loop twistor census labels 29 non-series-parallel graphs B. Each admits an elimination by series moves, parallel merges and source-free star–triangle moves at the support in the census. At the historical integer sources the [density certificate for graph 55](../fiveloop/source_rank/README.md) vanishes identically. The remaining 28 bare integrals are nonzero. Each `current_NNN.json` contains the positive first-current moment in all three holomorphic directions on each of the 16 original oriented edges. Each `bare_NNN.json` comes from a separate bare quadrature. [Original graph order](../fiveloop/enum_d3.json)

| Original index | Bare kernel |
|---:|---:|
| 59 | $663377749/33861058560$ |
| 70 | $26570358356777/25395793920000$ |
| 198 | $10388282172533/457124290560000$ |
| 241 | $7197649/6531840000$ |

## Degree of the current Jacobian

In a series move split the total resistance by its two resistance fractions. In a parallel move split the total conductance by its two conductance fractions. A source-free star has a positive invertible change to the three triangle resistances. The recorded eliminations give fifteen independent fractions on the unit cube. Conservation and the voltage equations reconstruct the original currents. Their components on the five original chords, in chord order followed by holomorphic component order, give a map $y$ from this cube to fifteen current coordinates. The checker constructs its fifteen polynomials and tests that each has degree at most one in every fraction. The oriented kernel density on the cube is the determinant of the derivative of $y$, times the sign of the resistance chart and the original cycle convention. Each change of variables has nonvanishing Jacobian on the connected positive domain, so its sign is fixed there. [Current and orientation conventions](../../../code/htk/CONVENTIONS.md)

Fix a fraction $x$ and write $y=A+xB$, where $A,B$ depend on the other fractions. The derivative column in $x$ is $B$. A term of degree $k$ in $x$ in the determinant contains $B$ and $k$ other derivative columns of $B$. For every chart, all two-by-two minors of $B$, viewed as five chord rows and three component columns, vanish identically. At a nonzero pivot $B_{ij}$ this gives
$$
B_{k\ell}B_{ij}=B_{kj}B_{i\ell}.
$$
The direction of $B$ is therefore the tensor product of the direction of its pivot column and the direction of its pivot row. Divide the entries in each such vector by their common polynomial factor. If the resulting vector uses $s$ variables and its monomial coefficient vectors span dimension $r$, its projective direction has at most $\min(s,r-1)$ independent derivatives. The chain rule bounds the derivatives of the direction of $B$ by the sum of the two bounds. Any larger exterior product with $B$ vanishes on the pivot chart, hence identically as a polynomial. This gives the bound $b_j$ stored under `degrees` for coordinate $j$. Inserting one chord current increases each bound by at most one.

## Exact integration and reconstruction

For bare or first-current order $m=0,1$, use the shifted Gauss–Legendre rule of order $k_j=\max(2,\lfloor(b_j+m+2)/2\rfloor)$ in coordinate $j$. At each prime $p$, the code requires all roots to lie in the field and integrates the Lagrange basis for the weights. For every integer $\ell$ from zero through $2k_j-1$ it verifies
$$
\sum_{\substack{u\\\mathrm{quadrature\ nodes}}} w_u x_u^\ell=(\ell+1)^{-1}\pmod p .
$$
The tensor rule therefore integrates the complete density at this prime. The [C++ evaluator](cube.cpp) obtains each derivative as a difference of two grid values divided by their node separation, exactly for a multiaffine map.

The integer monomial coefficients imply the integrated denominator divides
$$
D=\prod_{j=1}^{15}\operatorname{lcm}(1,\ldots,b_j+m+1).
$$
For column $j$, bound the absolute value of each derivative component by the sum of the absolute coefficients of the monomials containing coordinate $j$. The Euclidean norm of these fifteen bounds bounds the norm of column $j$ throughout the unit cube. Multiplying their rounded-up norms bounds the determinant by Hadamard's inequality. For $m=1$, multiply by the largest coefficient absolute sum of any chord current. Multiplication by $D$ gives the integer bound $H$ stored under `integer_height_bound`. With $\varepsilon$ the chart orientation and $r_p$ the raw cubature residue, the integrated value $K$ satisfies
$$
DK\equiv\varepsilon D r_p\pmod p,\qquad |DK|\le H,\qquad \prod_p p>2H .
$$
These conditions uniquely determine the signed integer $DK$. Every prime, raw residue, degree, orientation and integer bound is in the corresponding record.

Tree conservation recovers all other first moments from the fifteen chord moments and the bare kernel. The audit checks all **1,344 original components**, all **1,008 vertex/component divergence equations**, the independently integrated bare value in each of the 28 first-current records and every signed reconstruction residue. An independent rational integration gives the same 63 first components for a box, a theta graph and a three-loop tetrahedron subdivision. Graph 59 gives the same bare value for two different vertex elimination orders. [Control values](controls.json)

From the repository root, with NetworkX, python-flint, NumPy, SymPy and a C++17 compiler, run

~~~sh
python3 explore/circuit-general/five-loop-twistor-polynomial/verify.py
python3 explore/circuit-general/five-loop-twistor-polynomial/controls.py
python3 explore/circuit-general/five-loop-twistor-polynomial/integrate.py 59
python3 explore/circuit-general/five-loop-twistor-polynomial/integrate.py 59 --moments
~~~

The last two commands recompute the finite-field cubatures. Supply any list of the 28 original nonzero B indices to replay those records.
