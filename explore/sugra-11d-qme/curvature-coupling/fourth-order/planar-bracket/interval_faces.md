# Ordered heat faces and signs

Use the [common form](interval_all.md#the-common-form) with $h$ folded cycles, $j=L-1$ decreasing-time gaps and the ordered exterior labels. For the two-flag line insertion below, time order refers to sites. The two flags of one site are at the same time.

## Absolute convergence on the chambers

Order the positive variables $\sqrt{t_e}$ and $\delta_i$ together. Set the largest to one and use the ratios of successive variables, smaller over larger. The closed cubes resolve all limits needed for Stokes. Faces at equality cancel between adjacent chambers by the original smooth integrand.

Choose a minimum spanning tree on the folded graph by taking short edges first, and use its fundamental cycles. Divide each row of $C\operatorname{diag}(\sqrt t)$ by the square root of the chord time in that row. Every tree entry is a signed product of ratios, since every edge of the tree path was available before the chord. The chord block is the identity. The [frame replay](interval_frame.log) checks the differentiated change of rows. Thus the row matrix and the inverse of its Gram matrix are smooth on the closed cube. For the holomorphic currents take any particular flow and subtract its orthogonal cycle correction with the time metric. Equivalently use the spanning-tree average of the tree flows. The tree weight is the product of the times outside the tree. Dividing all weights by the weight of the chosen tree gives monomials in the ratios with nonnegative exponents. Indeed at each prefix the chosen tree uses the maximum possible number of those edges. Its own ratio is one. Thus $y$ and its differential extend smoothly.

A fundamental cycle is simple. Its fixed time difference is zero or a signed sum of **consecutive positive gaps**, since the cycle passes the folded root at most once. Divide this entry of $\beta$ by the square root of the chord time as well. Each summand is a monomial in the ratios or the reciprocal of one. In the latter case the Gaussian extends by zero where the denominator vanishes. More explicitly, write $v$ for the rescaled right hand side. Its components have no internal cancellation. The rescaled Gram matrix has uniformly bounded eigenvalues above and away from zero. Each derivative of any reciprocal summand is polynomially bounded in $1+|v|$, since each inverse ratio in that summand is at most the summand. Consequently the Gaussian times any derivative factor tends to zero to every order at those faces. This argument uses the affine-fiber expression for $\rho$, so no inverse chord factors occur separately. All top integrals and all tangential face integrals are absolutely convergent. The same proof covers the charts with no cycles or no gaps.

## One small scale

Consider a proper nonempty set of variables shrinking together, with positive fixed ratios inside and outside. Write $\varepsilon$ for the small scale, so short times are $\varepsilon^2 t$ and short gaps are $\varepsilon\delta$. Glue consecutive line sites along the short gaps. A short path between distinct resulting sites forces exponential suppression. Indeed the sum of its prescribed time differences is bounded away from zero, whereas on the Gaussian affine plane the path sum has magnitude at most a constant times $\varepsilon|\xi|$. Equivalently the cycle of that path in the folded graph is a combination of short fundamental cycles.

Split the short graph into connected components, using the line identifications just made. Include each run of short gaps as a component even if there is no short edge incident to it. Ignore isolated vertices with no short variable. Each component touches at most one merged line site. Folding these sites together joins their components only at a point, so their cycle spaces add directly.

Use integral cycle rows first in these components, then lifts of quotient cycles. Such rows come from extending a short spanning forest to a spanning tree after folding. Divide the inner affine equations by $\varepsilon$. At zero the matrix of the real equations and the fixed differences become
$$
 \begin{pmatrix}
 C_{\rm in}\operatorname{diag}(\sqrt{t_{\rm in}})&0\\
 0&C_{\rm out}\operatorname{diag}(\sqrt{t_{\rm out}})
 \end{pmatrix},
 \qquad
 \binom{\beta_{\rm in}}{\beta_{\rm out}} .
$$
The real fiber form restricts to the ordered exterior product. For a component avoiding the line $\beta_{\rm in}=0$. The same splitting for the currents follows by dividing the inner voltage equations by $\varepsilon^2$ and leaving the other equations alone. At zero the outer currents solve Kirchhoff on the contracted graph. The inner currents then have the exterior momenta and the incident outer currents as inputs. These systems are nonsingular because their cycle Gram matrices are positive definite. Outer-current differentials in an inner row vanish in the wedge with the two complete outer current blocks. In detail one may take a tree flow fixed by the sources and use the currents on the chosen chords as coordinates. Every outer differential is a linear combination of those of the outer chords. This proves factorization for all coefficients, including the differentiated channels in the outer test.

Every inner component is separately horizontal under its own radial scaling. If there is more than one, the face retains a relative scale on which the whole form is horizontal, and its top integral is zero. With one component of cycle number $n$, the inner form has degree $3n$. Thus exactly $3n+1$ short variables are required, as the inner projective dimension is one less than the count. The same equality follows for the outer factor. Subdividing by the internal and external orderings tiles the two corresponding integration domains once.

If there are no short gaps and no contact with the line, $3n+1$ edges require $2n+2$ vertices, leaving four flags. If the component touches the line and contains $k$ gaps, it has $k+1$ line sites, $3n+1-k$ edges and $2n+1-k$ bulk vertices. Its number of free flags is
$$
 (k+1)+3(2n+1-k)-2(3n+1-k)=2.
$$
This includes $k=0$ at a single probe and the pure gap $n=0,k=1$ with no edge. Thus no special assumption about binary collisions has been made.

## Orientation

Use inner edges before outer edges, inner bulk sites before outer ones, and $n$ inner cycles before $m=h-n$ outer ones. The integral is independent of the auxiliary orders. Reordering edges changes $\chi$ and the time orientation together, reversing an edge changes $P$ and $\chi$ together, and interchanging bulk vertices changes $P$ and $\chi$ together. The sign under a cycle orientation change is compensated by $\chi$.

With the shrinking block first the outward face sign is $(-1)^n$. In fact if $d=3n+1$ variables shrink, insert the full radial vector and then the negative inner radial vector before the two lists of projective tangents. Moving the outer radial column after the $d$ inner columns gives $(-1)^{d+1}$. To separate the holomorphic factors, move the second inner block past the first outer one, giving $(-1)^{nm}$. Moving real rows across both holomorphic blocks gives even parity.

For an internal component $n$ is even since the real factor at zero differences is a Pfaffian. Place its root last among its vertices and replace that incidence column by the sum of all its vertex columns. These give the grounded inner incidence and the contracted outer column. Moving the inner completion columns past outer incidence has sign $+1$ since $n$ is even. The local flag permutation just replaces the inner bulk list by its four remaining flags in place, moving only whole edge pairs. Thus all extra signs are positive except for the weight change
$$
 \binom{n+m}2+(n+m)j+j-\binom m2-mj-j\equiv n/2\pmod2.
$$
The inner real factor includes $(4\pi)^{-n/2}$. At $n=0$ the tree uses the incidence sign as in the [bulk conventions](../../../../../code/htk/CONVENTIONS.md). This gives the [bulk curvature](triality.md#the-two-parameters-from-diagrams), with all four assignments governed by the ordinary alternating flags.

For a line component put $s=j-k$ and let $t$ sites precede the block, so $t$ outer gaps precede its gaps. The numbers of inner bulk sites, outer bulk sites and outer edges are
$$
 N_{\rm in}=2n+1-k,\qquad N_{\rm out}=2m+1-s,\qquad
 E_{\rm out}=3m+1-s .
$$
The remaining signs have exponents
$$
 \begin{array}{c|l}
 k(E_{\rm out}+t)&\text{move the inner gaps after the inner edges}\\
 nN_{\rm out}&\text{move the inner cycle completion past outer incidence}\\
 N_{\rm in}(s-t)&\text{move the inner trivalent flags next to their line block}.
 \end{array}
$$
In the second row the inner incidence is already grounded at the line. In the last row the inner permutation produces edge pairs followed by the two open flags in their chosen order. Their order is used at the collapsed site too. Reversing it twice changes nothing. Adding all signs gives
$$
 \begin{aligned}
 &\binom{n+m}2+(n+m)(k+s)+k+s
 +n+nm+k(E_{\rm out}+t)+nN_{\rm out}+N_{\rm in}(s-t)\\
 &\qquad\equiv
 \binom n2+nk+\binom m2+ms+t\pmod2.
 \end{aligned}
$$
The [sign replay](interval_check.log) also compares these exponents by direct permutations. This is (2) of the [common form](interval_all.md#the-common-form) for each factor, with additional sign $(-1)^t$.

For either collapse, marking the shrinking set and cutting its open flags is reversible by substitution. Fix the outer graph with a distinguished collapsed site and order the incident flags there. Inner graphs have these flags labelled. The outer stabilizer acts on their isomorphism classes by relabelling, and the two permutation signs for these labels cancel. The automorphisms over a fixed substitution have kernel the inner flag-preserving group and image the stabilizer of that inner class in the outer group. Orbit-stabilizer therefore gives the product of the symmetry divisors when summing all substitutions. There is no extra factorial. An edge with both ends collapsed to the same folded vertex kills the outer holomorphic factor, so including such substitutions does not change the result.
