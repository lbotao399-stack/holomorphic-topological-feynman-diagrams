# A resistance derivative on a path through a source site

[First tensor on graph 116](current_116.json) ·
[Three radial integrals and the field check](radial_116.json) ·
[Calculation](radial_116.py)

The four bivalent sites $8,9,10,11$ of this graph lie on four
different chains. For **every ordered list** of at least two
nonzero balanced charges at those sites, the integrated products
on original edges realize all five formal coefficients
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$. This is over
characteristic zero and allows repeated labels. We need a
quadratic calculation at just three rational charge pairs.
There is no edge joining two source sites.

## Derivative of the chain resistance

Let $S=(a,b,c,-a-b-c)$, and let $T$ be a second charge.
Write $Y_e(S)$ for the oriented current on edge $e$,
$K[W]$ for signed integration of the product $W$, and $K=K[1]$.
Take the path $2\to9\to5$. The original edges 6 and 10 both
point towards site 9. Denote their resistances by $zR,(1-z)R$
respectively. We first require the net injections $S_9,T_9$
to vanish. At either charge the two oriented readings then
have opposite signs.

Write $U$ for the sum over spanning trees of the product of
resistances outside the tree. Let $H$ be the sum over spanning
two-forests of the analogous complement product times $S(F)T(F)$,
the product of total charges on either component. As in the
[single-edge derivative](z5_quadratic.md#resistance-derivative-at-the-original-graph),
$H/U$ is the polarized electrical energy. At fixed $z$,
$$
 \partial_R(H/U)=
 zY_6(S)Y_6(T)+(1-z)Y_{10}(S)Y_{10}(T)
 =Y_6(S)Y_6(T).
$$
The first equality also follows by differentiating the edge-energy
sum. The terms from differentiating the currents vanish since those
derivatives have zero divergence and the voltage drop is a gradient.

In a signed numerator monomial let $p_e-1$ be the original power
of the resistance on $e$. After the change of variables the radial
factor is $R^{\alpha-1}$ with $\alpha=p_6+p_{10}$, including the
Jacobian. Fix the projective scale on a different edge. For the
60,511 monomials of this graph $2\le\alpha\le6$.
Since $U$ is affine with strictly positive constant and linear
terms in $R$, and $H$ has degree at most one in $R$, the function
$R^{\alpha-1}H/U^9$ vanishes at both boundaries. Indeed a term
missing both segments isolates 9 and has zero charge factor.
Integration by parts gives
$$
 \int_0^\infty\frac{R^{\alpha-1}}{U^8}Y_6(S)Y_6(T)\,dR
 =
 \int_0^\infty\frac{R^{\alpha-2}}{9U^9}
 \big(8R\partial_R H-(\alpha-1)H\big)\,dR.                      \tag{1}
$$
To see the factor nine, replace $\partial_R H/U^9-H\partial_R U/U^{10}$
by $(8/9)\partial_R H/U^9+(1/9)\partial_R(H/U^9)$,
where $\partial_R$ in the first term acts on $H$ alone.

Here is a convergence criterion for (1) that works before cancellation.
Compress every chain $j$ to one edge with power parameter
$\alpha_j=\sum_{e\in j}p_e$. On each bridgeless nonempty proper
subset $A$ of these edges meeting the marked path, require
$$
             \sum_{j\in A}\alpha_j-8h(A)\ge2 ,
$$
where $h(A)$ is the cycle rank. Also require $\alpha\ge2$ on the
path itself and ordinary strict bare inequalities elsewhere.
Every forest complement contributes at least $h(A)$ powers on
the complete chains in the subset, because its retained edges
are acyclic. Lowering the marked power by one thus gives the
strict inequality at level nine. Bridges outside the cyclic
part add positive powers and no cycles, even when a bridge
carries this decrement. The additional derivative term with
$R\partial_R U/U$ is bounded by one times the same absolute
majorant. All simplex integrals at fixed chain totals have
positive parameters. This proves absolute convergence by the
[subset criterion](README.md). Here the minimum surplus is two
on 115 bridgeless proper subsets through the path.

## Three integrated coefficients

The [two-star calculation](z5_end.py) uses centres 0 and 4.
With incidence rank 33 all 15 free slots are integrated,
giving 1,840,445 scalar terms and 185,175 plane rows. The first tensor has 18 strictly positive entries and 30 strictly negative entries.

For (1), use $e_j$ for injection at $8+j$ with sink 11.
Evaluate $(S,T)=(e_0,e_0),(e_0,e_2),(e_2,e_2)$. The contributing
2,909 forests give 116 groups by the omitted segments on nonsingleton
chains. For each term write $k_j$ for the number of omitted edges
on chain $j$ and $k$ for this number on the marked path. Multiply
the bare compressed coefficient by
$$
 \frac{8k+1-\alpha}{9}\,S(F)T(F)
 \prod_j \frac{\prod_{e\in j\setminus F}p_e}{(\alpha_j)_{k_j}},
 \qquad (v)_h=\prod_{\ell=0}^{h-1}(v+\ell),
$$
with $F$ in the edge difference denoting the retained forest.
Increase each compressed parameter by $k_j$ and lower the marked
one by one. The decrement acts on the total length alone, after
the simplex integral. This gives 696,374 level-nine scalar terms
and 41,873 plane rows.

## From a zero injection to all charges

The [degree-ten calculation](one_square.md#detecting-an-entire-orbit)
places the first-rank defects at ten distinct projective points
$(a,b,c)=(x,1,y)$, where $x$ satisfies one irreducible equation
$f(x)=0$ and $y$ is a polynomial in $x$. The five labels for the linear pencil after bare elimination are
$0,1,3,7,11$. The degree patterns of the squarefree reductions
at $29,37,47$ are respectively $(1,1,2,3,3)$, $(1,9)$ and $(10)$.
This gives a transposition by cubing, double transitivity
and the full symmetric group as in the
[earlier proof](one_square.md#arithmetic-checks). Sturm remainders give
exactly four real exceptional points.
At each point the first rank including $K$ is exactly four.

Work over $\mathbb Q[x]/(f)$. The receipt gives labels $0,1,3$
whose first rows, along with $K$, have nonzero alternating
four-row minors. These form a vector $L$ annihilating all the
first rows. For $U_{ij}=K[Y_6(e_i)Y_6(e_j)]$ the known term of
the square after applying $L$ is
$$
     L\cdot (x^2U_{00}+2xyU_{02}+y^2U_{22}).
$$
The remaining terms are
$L\cdot (2xU_{01}+U_{11}+2yU_{12})$. All their coefficient
rows are rational by the [finite evaluation theorem](README.md).
In the power basis of the degree-ten field the elements
$L_j,xL_j,yL_j$ span seven dimensions over the rationals.
Adjoining the known term raises that dimension to eight.
Thus no choice of the three missing rational rows can cancel
it. Nonvanishing survives every embedding. This argument
leaves those three rows unevaluated.

The square therefore restores rank five at all defective
charges. The square on edge 10 and the mixed reading on 6
and 10 do as well since their difference from the appropriately
signed square on 6 is a combination of the first and bare
integrals by conservation at 9. Distinct defective directions
already have different four-dimensional first spans, since
otherwise the joining line would consist of defects by linearity.
At every unused position a cut around a nonzero injection
supplies one as a linear combination of the original currents.
This proves the assertion for ordered products.

## Replay

~~~sh
python3 -B z5_end.py 116 --archive "$archive/htf116" | cmp - current_116.json
for slot in scalar 00 02 22
do
    python3 -B radial_116.py "$archive/htfrad116" --worker "$slot"
done
python3 -B radial_116.py "$archive/htfrad116" | cmp - radial_116.json
~~~
