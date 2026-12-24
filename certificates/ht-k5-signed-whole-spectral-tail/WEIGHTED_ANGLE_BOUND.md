# A weighted Haar angular bound on the original K5 mode-one support

Use the exact original reflected score A-E=cosh X cosh Y-cosh(3Y/2), where X=s_x-(s_y+s_z)/2, Y=s_y-s_z, and fixed true sides P=d(x,y), Q=d(x,z), D=d(y,z). Put u=(P+Q)/2. The phase, beta kernel, true shape, labelled original positive placement profiles W_x,W_y,W_z, and the old deleted support will not be changed.

## Uniform axial normal-direction bound

Boost axially to put s_x=0, so in the hyperboloid x=(cosh t,0,sinh t). The unit axial and transverse tangents are (0,1,0) and (sinh t,0,cosh t). Write the direction x to y as cos(theta) times the axial tangent plus sin(theta) times the transverse tangent. The true geodesic formula gives

    tanh(s_y-s_x)
      = tanh(P) sech(t) cos(theta) / [1+tanh(P)tanh(t)sin(theta)].

The denominator is positive. For b=tanh t and a=tanh(P) sin(theta), the inequality (1-b^2)/(1+ab)^2 <= 1/(1-a^2) follows from (a+b)^2>=0. Taking atanh therefore yields

    |s_y-s_x| <= asinh[sinh(P) |cos(theta)|].

The other root edge has the same expression with Q and theta+gamma, with gamma its fixed true signed normal angle in the chosen shape chart. The two signs of gamma give the same estimate. Hence

    |X| <= U(theta) =
      min{u, [asinh(sinh P |cos(theta)|) +
                  asinh(sinh Q |cos(theta+gamma)|)]/2}.

One may take a further minimum with any valid midpoint bound. Insert cosh U(theta) for the old coefficient cosh u in the original sharp cubic supplier. Calling the resulting nonnegative supremum over c=cosh(|Y|/2) in [1,cosh(D/2)] M(theta), this is an actual upper for A-E before placement integration.

## Actual weighted orientation estimate

Let p=integral(W_x^3) and q=integral(W_y^3)=integral(W_z^3) on the original hyperbolic area measure. At fixed shape, use normalized Haar orientation d(theta)/(2 pi) at every root. Hold the entire M(theta) in the root factor of Holder, rather than interpreting the full weighted placement distribution as uniform. The L3 norm of W_x(x) M(theta) is exactly p^(1/3) times the uniform angular L3 norm of M, since W_x(x) is independent of the root tangent direction. The other two L3 norms stay q^(1/3) by the original Haar placement theorem. Consequently the actual weighted upper is

    p^(1/3) q^(2/3) * [avg_theta M(theta)^3]^(1/3).

This uses the already proved improved mixed Haar constant without crediting it a second time. It applies equally after any old same-owner deletion depending only on the true side lengths.

## Closed estimates without angular cubature

If P,Q<=R and cosh u<=9/4, the maximum of the old and orientation-dependent cubic is at c=1. Thus M(theta)=cosh U(theta)-1 and M_old=cosh u-1. By the nonnegative cosh series, M(theta)/M_old <= [U(theta)/u]^2. Since asinh x<=x for x>=0 and sinh P/P is increasing,

    U(theta)/u <= (sinh R/R)
        [P |cos(theta)| + Q |cos(theta+gamma)|]/(P+Q).

Minkowski in L6 and avg(cos(theta)^6)=5/16 give the ratio of the new weighted placement upper to the old upper at most

    (sinh R/R)^2 (5/16)^(1/3).

It is strictly below 0.837 at R=4/5 and 0.738 at R=1/2 by the rational directed sinh proof. Both caps ensure cosh u<9/4. The apparently hard old pointwise sharp limit P=Q=p,D=0 also benefits: U(theta)=asinh(sinh p |cos theta|), and
    sqrt(1+sinh(p)^2 cos(theta)^2)-1 <= (cosh p-1)|cos theta|.
This follows from sqrt(1+z^2 c^2)+1 >= c[sqrt(1+z^2)+1] for c in [0,1]. The actual weighted angular ratio in this limiting case is at most (4/(3 pi))^(1/3)<0.752. The sharper local side-cap inequalities above concern actual nondegenerate owners, not just this limit.

## Exact eligible full cells of the old archive

For the original rational radial slab [j/20,(j+1)/20] and the old 18-by-18 angular grid, use precisely the old cell endpoint bounds Pu,Qu,Du and Pl,Ql,Dl. Keep a cell only if max(Pu,Qu)<=R and if the old exact deletion rule (5/2) max(Pu,Qu,Du)-2 min(Pl,Ql,Dl)<=2/3 did not already remove it. The archive's endpoint bounds ensure these are whole cells, with no partial intersections. For R<=4/5, r<=P+Q<=8/5, so only j=0,...,31 can matter. The verifier makes only an exact rational geometry classification; it does not evaluate any amplitude, envelope cell summands, or weighted masses.

There are 1432 eligible undeleted full cells for R=1/2 and 3642 for R=4/5. Their raw parameter volumes are respectively 179/810 and 607/1080; these are not weighted fractions. The small-cap set is a subset of the larger: if a future independently archived charge readback applies both factors, use 0.738 for the small set and 0.837 only for the disjoint difference, never sequentially credit both. The prior deleted cells remain at zero. No integrated charge improvement or full sign is asserted.
