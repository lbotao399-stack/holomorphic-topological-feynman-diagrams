# Independent checks of the two five-length reductions

The [replay](2026-12-13-five-lengths.py) uses fundamental cycles from
a reverse edge tree. The [receipt](2026-12-13-five-lengths.json)
covers both the original six-loop cores and the four marked five-loop
cores in the [alternative formula](../../explore/five-d-cs-costello/order-six/cartan/fold.md).

## Triangle and branch checks

For each ordered triangle take two integral paths from the first and
second exterior terminals to the third. In the resistance inner
product subtract the cycle components by the Schur complement of
the reverse cycle metric. If the resulting path Gram matrix is $H$,
the three arms are $H_{11}-H_{12},H_{22}-H_{12},H_{12}$ before
adding the fixed outgoing length. The resulting controls agree
with the [triangle certificate](../../explore/five-d-cs-costello/order-six/cartan/five_lengths.json)
on all 84 large orders. The script checks the full cycle determinant
at every point of $\{3,7\}^5$ for these 84 and 18 smaller orders,
giving 3,264 exact determinants. The terminal separation and deletion
conditions hold for each exterior network.

In the notation of [the formula](../../explore/five-d-cs-costello/order-six/cartan/five_lengths.md)
the two moving radicals have distinct normalized quadratic
coefficients $C$ and $C+A_0B/(A_0+B)$. In particular equality
$B=C$ does not identify these branch points. The real nonzero
poles stay outside the inner segment because $w>v>g$. The two
imaginary pairs can coincide only at $(B-C)t^2=1$. Directly
differentiating the integrand of $J_{a,b}$ in $a$ and integrating
by parts gives $-l_b/(1-a)+(l_a-l_b)/(a-b)$ for $a\ne0$.
The derivative in $b$ is $-l_a/b-(l_a-l_b)/(a-b)$, or $-l_b/b$
at $a=0$. Thus no difference of two imaginary letters is needed
in these derivatives. Partial fractions at a collision may be taken
on the two open sides. Absolute integrability of the total derivative
kills every nonintegrable Laurent-logarithm term separately on each
side, so taking the constant terms gives the same definite integral.

The full permutation test on the eight vertices leaves precisely
edges 6, 7, 9 forced inside the five chosen edges of the triangle
on core zero. Each can be sent to edge 9. For that extra square
root the double cover in the variable $r$ gives discriminants
$u_*^2-g^2$. At the two imaginary pairs they are
$-g^2H$ and $-H(1+C^2t^2/(B+C))/t^2$ respectively. The four
positive coefficients of $t^2$ are ordered by
$$
 C^2/(B+C)<C<C+A_0B/(A_0+B)<B+C .
$$
There are eight distinct branch points, each with eight preimages
of index two in the composite cover of degree sixteen. The genus is
$1+(64-32)/2=17$. The two logarithmic quadratics for an angle both
have constant coefficient one. Factoring them starting at $r=0$
therefore introduces no endpoint logarithm.

## Adjacent vertices

For the [other rule](../../explore/five-d-cs-costello/order-six/cartan/adjacent.md)
take the determinant on the binary cube of the three tripod
lengths. The constant term gives $C$, the three mixed terms give
$A$ and the three linear terms give $D_i$. Half the sum of the
linear terms minus $D_i$ gives $B_i$. Recover each bilinear
polynomial at $(x,y)\in\{0,1\}^2$, checking also $(3,5)$.

This reproduces both coefficient tables for all six original
pairs. On the three smaller cores use edges $0,1,2$ followed
by $3,11$ or $7,10$ or $7,11$ respectively. Full permutations
show that every distinguished square root can be moved outside
these five lengths. All nine pairs have positive intercepts and
slopes at positive $y$. All 252 pairwise determinants of affine
pencils are nonzero polynomials. In each of the 27 cases
$A_0D_{j1}-A_1D_{j0}$ the replay tests the vanishing quadratic
discriminant and rational square coefficients at both ends.
This gives a square in $\mathbb Q[y]$ at the controls.

The general transport identity can also be read by moving from
$x$ to $(x+a)/(a-b)$. Along a fixed value of this ratio both
$x+a$ and $x+b$ scale by $a-b$, while $p^2=A_1(a-b)$.
Thus $h\,dx$ is independent of the moving parameter. Differentiation
then yields the lower-end contribution in the stated formula and
only two simple fractions, by $AC+B_i^2=D_jD_k$. The upper
integrand is bounded by a constant times $x^{-3/2}$ locally
uniformly in the remaining parameter. This argument applies on
each regular open piece.

A refinement holds for both families. Removing $x,y$ isolates
terminal one in the graph with the tripod removed. Hence the
coefficient of $xy$ vanishes in $A,B_2,B_3$ by their tree and
two-forest descriptions. For $i=2,3$, $p^2=A_0-A_1B_{i0}/B_{i1}$
is affine in $y$, since both slopes here are constant. The other
two radicals in a transport word also have affine square classes
by the resistance identity. Thus their common cover has at most
three finite branch points and possibly infinity, all of index
two. Its genus is at most one for those transports.

~~~sh
python3 -B notes/reviews/2026-12-13-five-lengths.py | cmp - notes/reviews/2026-12-13-five-lengths.json
~~~
