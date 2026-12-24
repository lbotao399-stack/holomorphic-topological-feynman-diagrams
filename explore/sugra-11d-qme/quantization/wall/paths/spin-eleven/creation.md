# The scalar equation at cost one

In the [second-family calculation](second.md#spatial-and-colour-calculation) the remaining test has no vectors or currents and
$$
 m=1,\quad \ell=17,\quad j=0,\quad H=6,\quad
 I=(1,2,3,4,6),\quad\lambda=(9,9,8,8,8,8,8,8).
$$
The cost is zero and the trace column has degree two. There are four exterior cost-zero marks, each either a head-$Z$ singleton or a $K$ chain. Their coefficient is the fourth exterior power of the sum of these two spaces. In the middle position there are three singletons and one chain. The rectangular middle multiplicity is two and the outgoing rank is one.

Use the [cost-one creation calculation](../twelve/creation.md#the-extra-cost-one-factor), writing $E$ for the five spatial directions and $H_0$ for the three traceless ones. Let $N$ be the four-mark coefficient tensored with $\operatorname{Sym}^2 E$ for the trace column. Work on cochains of $\operatorname{Hom}(H_0,E)$ with the previous determinant and colour conditions. The trace column in $N$ is passive at fixed trace degree.

Project the cost-one equation onto four cost-zero marks and **one** ordinary cost-one mark without a $Z$ label. Joins on a singleton with a $Z$ label and lowerings on either kind of cost-zero mark cannot produce this extra ordinary mark while keeping four cost-zero marks. A $K$ substitution consumes a chain. On an ordinary unmarked variable it either changes the number of cost-zero marks or produces a mark with a $Z$ label. Joining a trace singleton to an ordinary path cancels in the two orientations. A symmetric lowering of its trace pairs the symmetric matrix with an alternating pair and is zero. Thus the indicated component on the unmarked variables is exactly the [extraction and wedge](../twelve/creation.md#the-component-of-the-differential), with the same nonzero coefficient, tensored by the identity on $N$.

Indeed at fixed cost the differential preserves the multiset of costs with last-label counts. The additional term creating a scalar from the lowering variables raises trace degree. First remove the cost-zero terms of trace degrees below two by the preceding ranks. In the indicated cost-one target the equations at trace degrees below two now have zero source. Their middle terms can likewise be removed by the cost-one ranks, lifting primitives of that cost. Terms at cost zero of trace degree above two cannot contribute to the projected component of trace degree two by the preceding cancellations. Hence on the associated rectangular cohomology this equation says that the indicated extraction vanishes.

Put $V=E\oplus H_0$. Before quotienting its output the extraction is
$$
     \operatorname{Sym}^{33}(\Lambda^2 V)
      \longrightarrow\operatorname{Sym}^{31}(\Lambda^2 V)\otimes\Lambda^4 V.
$$
It is nonzero on $S_\lambda V$. In skew coordinates $p_{ij}$, differentiate the highest vector $p_{12}\operatorname{Pf}(p)^8$ in the $3456$ component. At $p_{12}=p_{34}=p_{56}=p_{78}=1$ with the other independent entries zero,
$$
 \big(\partial_{34}\partial_{56}-\partial_{35}\partial_{46}
             +\partial_{36}\partial_{45}\big)
             \big[p_{12}\operatorname{Pf}(p)^8\big]
      =8^2+8+8=80 .
$$
Multiplicity one and complete reducibility give a split injection on that summand. It remains split after restricting to the rectangular algebra, tensoring with $N$ and taking cohomology. By vertical Pieri the only paired lengths on the right are $(9,8,7,7)$ and $(8,8,8,7)$.

For either target Schur module $P$ tensor the [two mark sequences](../twelve/creation.md#the-extra-cost-one-factor) by $P\otimes N$. The quotient by $\Lambda^4 E$ is injective on degree-six cohomology if that kernel has zero degree-six group. Inclusion of the traceless mark into the full one is injective there if the $\Lambda^2 E$ quotient has zero degree-five group. For $\Lambda^4 E$ the two spectators from multiplying by the trace strip have shapes $(3,1,1,1,0),(2,1,1,1,1)$. For $\Lambda^2 E$ they have shapes $(3,1,0,0,0),(2,1,1,0,0)$. The [end tests](moves.py) give the following [dimensions and outgoing ranks](second.log), in this order. Every nonempty position has the one-box injection.

| Paired lengths | Degree six dimensions | Degree six ranks | Degree five dimensions | Degree five ranks |
|---|---:|---:|---:|---:|
| $(9,8,7,7)$ | $0,0$ | $0,0$ | $0,1$ | $0,1$ |
| $(8,8,8,7)$ | $0,0$ | $0,0$ | $4,2$ | $4,2$ |

This proves injectivity into the actual cost-one cohomology and removes the last possible scalar class. The remaining middle positions were already exhausted by the rectangular ranks.
