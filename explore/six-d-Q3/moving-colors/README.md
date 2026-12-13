# Fifth-order Ward identity with eight moving ghost waves [chk]

**Result.** At order five on $\mathbb C^{3\vert 2}$, the eight-parameter
matrix element below has a zero square for every value of the parameters.
All six loop splittings have nonzero coefficients. The six polynomial
columns have rational rank **five**, already on five tests with no constant
ghost. This fixes the unique relation among those six weighted columns.
The color tensors include explicit sets generating the full Lie algebras
$\mathfrak{su}(2)$, $\mathfrak{su}(3)$ and $\mathfrak{so}(5)$.

The earlier [constant-ghost calculation](../../physics/6d-nilpotency/matrix_cycle/order_five_su2/REPORT.md)
has two nonzero splittings. Here both factors can have positive loop order.
The restriction to commuting colors away from two ends is essential to
the direct calculation. The general-jet statement still uses the separate
[heat argument](../all-orders/REPORT.md). This test leaves the full
148-column rank question and ten-dimensional anomaly class open.

## The physical functional

Write $b(T)$ for pairing $b$ with the color $T$, and likewise for the
two other fields. All derivatives are ordinary holomorphic derivatives.
Take the ordered input

$$
b(T)\ b(H_1)\ \partial_1 b(H_2)\ \partial_2 b(H_3)\
\partial_3 g_1(H_4)\ \partial_1^2 g_2(H_5).
$$

Extract the ordered product of the eight odd parameters of ghost plane
waves at the origin. The colors are $H_6,\ldots,H_{12},T'$ in that order.
Their momenta, in the coordinate covectors $e_1,e_2,e_3$, are

$$
x_1e_1,\ x_2e_1,\ x_3e_1,\ y_1e_2,\ y_2e_2,\ y_3e_2,\ ze_3,\ te_3 .
$$

Require only $[H_i,H_j]=0$ among the twelve ordinary colors. With
$\operatorname{ad}_H Z=[H,Z]$, remove the common multiplier

$$
\frac{i^2}{(8\pi^3)^5}
\langle T,\operatorname{ad}_{H_1}\cdots\operatorname{ad}_{H_{12}}T'\rangle .
$$

This factorization is polynomial and holds also when the multiplier
vanishes. In the orthonormal cyclic basis of $\mathfrak{su}(2)$, take
$T=T'=T_1$ and every $H_i=T_3$. The color factor equals one.

For a compact numerical example, the coefficient with powers
$(1,2,5,1,2,3,5,1)$ has the following exact values in the conventions of
the [ordered operators](../../physics/6d-nilpotency/matrix_cycle/README.md).
The common denominator is $38714476953600000000$.

| Outer graph | Inner graph | Numerator |
|---|---|---:|
| G5.28 | $Q_0$ | −13763012256 |
| G4.10 | G1.1 | 66816827910 |
| G3.5 | G2.2 | −132062490000 |
| G2.2 | G3.5 | −3626156625 |
| G1.1 | G4.10 | 66365024200 |
| $Q_0$ | G5.28 | 16269806771 |
| Sum | | 0 |

## Complete color and component reduction

Each of the six original letters has to be consumed because all outputs
are ghosts. The two operators consume seven letters altogether. Hence
precisely one outer spoke consumes an inner output. Call this edge the
bridge. The combined color tree has fourteen external leaves. Every
branch off the path from $T$ to $T'$ containing two or more ordinary
leaves vanishes by commutativity. Thus every cubic vertex lies on the
path. In particular $T$ and $T'$ lie on opposite sides of the bridge.
Invariance of the metric moves the brackets along the path. Their order
is immaterial since the adjoint actions commute. The remaining sign is
therefore determined by the cyclic $\mathfrak{su}(2)$ test above.

A positive-order piece of the path has a spoke at either endpoint.
Adjacent spokes would make a triangle. At order $n$ there are $n+1$
spokes on $2n+1$ vertices, so they alternate. The exceptional leaf and
the bridge must be at opposite ends. At order zero the two output legs
are ordered and both choices are retained.

[signs.py](signs.py) checks **26,712** placements with one exceptional
leaf on each side of the bridge, across all 148 graph pairs. The surviving
44 placements are checked on every permutation of the five ordinary inputs
using the original left derivatives, including the classical operation.
All $44\cdot120=5280$ signs agree with the alternating input sign times
the corresponding base coefficient. The seven ordinary outputs are odd
and therefore alternating as well. The graph reversal sign $(-1)^n$ is
fixed in both orientations by the signed path period on the ordered
sources $e_1,e_2,\ldots,e_2,e_3$. The local reduction leaves only a
constant orientation sign, so this single nonzero calibration per
orientation suffices. [checks.py](checks.py) verifies the ten periods by
the original series-parallel evaluator.

Put $b$ equal to the inner loop order in the next two cases.
After summing orientations, colors, component signs and rooted weights,
each case carries $(-1)^b$ for the following path orders.

1. $T$ is the first inner spoke. The last inner source comes from the
   first outer spoke. The last outer source is the $T'$ wave.
2. $T'$ is the last inner source. The first inner source comes from the
   first outer spoke. The last outer spoke is $T$. This requires a positive
   outer order. The inner piece takes $b+1$ of the ordinary input columns
   and $b$ ordinary waves. The two subset choices carry their shuffle signs.

In both cases the alternating order lists the inner ordinary slots first,
then the outer ordinary slots. The factors for both cases, including
the zero rows, are in [axial.json](axial.json).

## Exact current integration

Use the [original path chart](../../physics/6d-nilpotency/matrix_cycle/path_integral.py).
In a local step let $A$ be the left source, $B$ the next source,
$L$ the incoming load and $L'$ the reduced load. For $0<u<v<1$ and
$0<w<1$ the new left source, current equation, next spoke and density are

$$
A'=uA+vB,\qquad
L=wL'+(1-u)A+(1-v)B,\qquad
(1-w)L',\qquad
(1-w)^2\det(A,B,L').
$$

The initial spoke is the initial load and the terminal load is the
last left source plus the right endpoint source. This gives the complete
substitution at the bridge in either case. In case 1 expand the inner
terminal load as the sum of its last left source and the initial outer load.
In case 2 compute the inner polynomial in the initial source and insert
it on the initial outer load.

[transfer.py](transfer.py) computes a suffix with incoming load power
$p$ by multihomogeneity. After specifying the powers of all remaining
waves there is only one possible monomial in $A$. Its exponent is

$$
p+(m,m,m)+\sum_{\text{remaining jets}}\text{jet exponent}
-\sum_{\text{remaining waves}}\text{wave exponent},
$$

where $m$ counts unintegrated local steps. A negative coordinate gives
zero. The terminal coefficient is the corresponding binomial coefficient.

To see the full recurrence, take $B$ along axis $j$ with required power
$h$. Each determinant term has sign $\epsilon_{ijk}$ and supplies
$A_i B_j L'_k$. From $L^p$ take exponents $r$ on $wL'$ and $s$ on
$(1-v)B_j$. The remaining factors come from $(1-u)A$. For the next jet
exponent $\ell$ the child load power is $r+\ell+e_k$. If the child's
left-source exponent is $q$, expand $(uA+vB)^q$ taking $d=h-1-s$
powers of $vB_j$. The scalar factor, besides the permutation and
determinant signs, is

$$
\binom p r\binom{p_j-r_j}s\binom{q_j}d
\frac{|r|!(2+|\ell|)!}{(3+|r|+|\ell|)!}
\int_{0<u<v<1} u^{|q|-d}v^d
 (1-u)^{|p-r|-s}(1-v)^s\,du\,dv .
$$

Multi-index binomials here multiply the coordinate binomials. The integral
is a finite binomial expansion using
$\int u^a v^b=1/((a+1)(a+b+2))$ on this triangle. The separate
[local checks](checks.log) compare 9,306 triangle moments against positive
barycentric factorial sums and 169 interval moments against binomial
integration. A zero-power external wave at a positive-loop source gives
zero by the [original zero-source identity](../../physics/6d-nilpotency/matrix_cycle/order_five_su2/REPORT.md).
The two classical placements retain their zero-power terms.

## Completeness and rank

The five density determinants and the five derivative powers give
coordinate degrees $(8,6,6)$. The two triples of wave powers must each
be distinct by alternation, so store them in increasing order.
At most one of the first seven powers can vanish because two such waves
have identical constant momentum and the color factor is symmetric.
[run.py](run.py) enumerates all **56** remaining exponent patterns.
For each row with powers $(a_1,a_2,a_3,b_1,b_2,b_3,c,6-c)$ multiply
its six coefficients by

$$
\det[x_i^{a_j}]_{i,j=1}^3
\det[y_i^{b_j}]_{i,j=1}^3 z^c t^{6-c}
$$

and sum. Every row sums to zero across the six splittings. The first five
columns on the five rows $(1,2,5,1,2,3,c,6-c)$, $1\le c\le5$, have
the nonzero rational determinant in the [full replay](run.log).
[evaluate.py](evaluate.py) checks it by a second rational matrix package
and evaluates both alternants by explicit permutations. At
$(x_1,x_2,x_3,y_1,y_2,y_3,t)=(1,2,3,2,-1,4,1)$ and $z=1,\ldots,5$
all **30** entries are nonzero and the rank remains five.
[Exact evaluations](evaluate.log)

Finally take the twelve colors to alternate between two commuting
generators $H,K$. Write $R_{ij}=E_{ij}-E_{ji}$ for the elementary
real rotations. The defining-matrix computations use $T'=T$.

| Algebra and metric | $H$ | $K$ | $T$ | Color multiplier |
|---|---|---|---|---:|
| $\mathfrak{su}(3)$, $-2\operatorname{tr}$ | $i\operatorname{diag}(1,2,-3)$ | $i\operatorname{diag}(2,3,-5)$ | $R_{12}+R_{13}+R_{23}$ | 18311561220 |
| $\mathfrak{so}(5)$, $-\operatorname{tr}/2$ | $R_{12}+2R_{34}$ | $2R_{12}+3R_{34}$ | $R_{13}+R_{15}+R_{35}$ | 5742033 |

The matrices generate dimensions eight and ten by iterated brackets.
Each of the 44 surviving placements is evaluated twice per algebra in
the defining matrices with two orderings of the twelve ordinary colors.

Run from this directory with the repository dependencies including
NumPy, SymPy, NetworkX and python-flint.

```sh
python run.py
python checks.py
python evaluate.py
```
