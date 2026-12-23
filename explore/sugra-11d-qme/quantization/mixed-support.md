# Absolute support on the mixed rank-three orbit

Use the common-factor pencil $A=dz\wedge d(q+zy)$ of the [adjoint calculation](mixed-three.md). Work on the first-jet open of map rank at least four. Among integrable pencils the mixed rank-three locus is a single closed orbit there. Indeed a transverse quadratic of rank at most two gives map rank at most three, and a three-space pencil has map rank at most three. In the [rank-three frame](../curvature-coupling/fourth-order/pencils/RANK3.md) the mixed parameter $l$ is nonzero and can be set to one.

Take the absolute cochain complex with support at the constant form $f=0$ and at this orbit, with weight $5T$. Let $d$ be ordinary degree. There is an exact reduction to the following scalar cohomology groups, one for each subset of $5,7,9$. Write $h$ for the sum of the selected degrees. Use the [nonlinear differential](mixed-moment.md) on the exterior coordinates $c_{p,s}$ for $p\ge2,s\ge0$ and the commuting coordinates $h_{j,r}$ for $j\ge0,r\ge2$. Keep all negative Laurent powers of $a=h_{0,2}$, discarding regular powers of $a$. Other even coordinates have only nonnegative powers. In each summand the target monomials have
$$
 \boxed{\displaystyle
    \sum e=5T-d+9+h,\qquad \sum S=5T .}
$$
The two sums use signed multiplicities in the following table.
$$
 \begin{array}{c|cc}
 \text{coordinate}&e&S\\\hline
 c_{p,s}&2p+4s-7&p+4s-5\\
 h_{j,r}&4j+2r-4&4j+3r-4
 \end{array}
$$
For the obstruction degree $d=T+12$ these are $\sum e=4T-3+h$ and $\sum S=5T$. If $T$ is odd, the number of exterior factors is $1-h$ modulo four. Each test uses finite spaces. The only negative $e$ occurs for $c_{2,0},c_{3,0}$, each exterior. The only zero $e$ occurs for $a$, and its power is determined by $S$.

This statement concerns absolute supported cohomology on one orbit. It neither identifies the physical class with an arbitrary scalar class nor assumes any vanishing on lower map ranks.

## A moving frame for absolute cochains

Let $G=SL_5$ and $K=SO_3\times\mu_5$ with the finite group acting by the fifth roots of the weights $(1,-1,-2)$ on $(x,y,z)$. The stabilizer consists of $K$ and its four-dimensional unipotent radical, with infinitesimal generators
$$
 T_i=x^i\partial_y-z\partial_{x^i},\qquad C=z\partial_y .
$$
In particular $\dim\mathfrak k=3$ and the orbit dimension is $17$, where $\mathfrak k$ is the Lie algebra of $K$. The frame space $G/K$ is affine. Pull back to the product with $G/K$, complete at $g^{-1}F_1=A$, and include de Rham forms along the frame, with the old jet variables fixed.

Here are details of the supported comparison for this operation. The fiber of the locus of adapted frames over any pencil in the orbit is the affine four-space of the unipotent radical. For a module supported on the reduced orbit the extra formal normals to that fiber contract by the Euler field divided by total positive normal degree, and then polynomial de Rham forms on the fiber contract to constants. This can be verified after flat trivialization of adapted frames. For existence of formal coordinates one may lift affine fiber coordinates, split the conormal projection over the affine fiber, and pass to successive powers of the normal ideal. The associated graded is the symmetric algebra of the conormal bundle. Filtration by the ideal and passage to the union give the same comparison for modules killed locally by powers of the orbit ideal. The frame form degrees and the local Čech degrees are bounded.

For application to the cochain differential one first filters by the Laurent and translation count $b+j$ of [the first-jet calculation](../curvature-coupling/fourth-order/pencils/#the-filtration), then by the number of original linear-field ghosts on that preserving page. The linear ghost curvature strictly lowers $b+j$. The ordinary linear action and the ghost bracket increase the ghost count at fixed $b+j$. The remaining jet differential is linear over the first-jet ring. The preceding module comparison therefore applies to its supported cohomology. These filtrations are finite in each degree and weight, by the positive excess bound and bounded ghost and frame dimensions.

The absolute complex can be computed on $G$-invariants. The original absolute cohomology has trivial infinitesimal linear action by Cartan insertion. Rational representatives for derived sections on invariant opens are available by the [affine-bundle replacement](hessian-transgression.md#an-equivariant-model-on-the-open), taking a cone for the further support. For a restriction between two opens the product of both affine bundles over the smaller open gives the comparison by pullback. Since $G$ is connected reductive, these rational cochains have the same cohomology after invariants. For the completed frame calculation the same holds by the equivariant comparison just described. More explicitly, invariant representatives pull back from the rational model, using the product with the auxiliary affine bundle if needed. Injectivity after invariants follows from averaging over the compact real form. Averaging here acts on finite formal coefficients and is compatible with their inverse limits and the unions of finite pole orders. It commutes with finite-order differential operators intertwining the group action.

In moving coordinates all jets are transported by $g^{-1}$. Write $\epsilon$ for the Maurer–Cartan ghost of the frame and combine its action on the jets with the transported linear ghost, denoting the combined ghost by $\lambda$. In these variables the differential is the sum of the Maurer–Cartan differential on $\epsilon$ and the ordinary absolute jet differential with linear ghost $\lambda$. Indeed differentiation of $g^{-1}$ adds the infinitesimal linear action on every transported jet. The Maurer–Cartan equation then gives the same curvature equation for the sum of the two connection terms. Descent from $G$ to $G/K$ imposes the diagonal $K$ invariants and simultaneous horizontality in the two ghost copies. Taking left $G$ invariants removes the functions of $g$.

Write $B$ for the remaining absolute jet complex at the fixed representative, completed in the first jet there with support on the orbit normals and $f=0$. Thus the model so far is the $K$-basic part of $\Lambda\mathfrak g^*\otimes B$, with $\mathfrak g=\mathfrak{sl}_5$. In the next two sections we compute $B$ and account for the frame factor.

## The supported pairs at the fixed representative

Use $K$-equivariant linear splittings at $A$. In the first jet choose $17$ tangent coordinates $\xi$, the $22$ regular normals $n$ to the common-factor component, and one additional transverse coordinate $a$. For example one can use the formal chart
$$
 F_1=\exp(\xi)\bigl(A+a\,dz\wedge d(y^2)+n\bigr)
$$
with $\xi$ in a complement to the stabilizer in the linear fields. Its differential is invertible by the rank-three tangent calculation. The support ideal is $(f,n,a)$. Write $D$ for the absolute jet differential.

First split off the ordinary formal pairs $(\xi,D\xi)$ **before** any Laurent contractions. Put $g_0=\exp(\xi)$ and transport all jets by $g_0^{-1}$. In the connection convention for the linear ghost, replace it by
$$
 \widetilde\lambda
   =g_0^{-1}\lambda g_0+g_0^{-1}Dg_0 .
$$
The transported equations contain neither $\xi$ nor $D\xi$. Indeed on each tensor differentiating $g_0^{-1}$ adds precisely the indicated connection term, and
$$
 D\widetilde\lambda+\widetilde\lambda^2
     =g_0^{-1}(D\lambda+\lambda^2)g_0 .
$$
The transported first jet is $A+a\,dz\wedge d(y^2)+n$. The $17$ components of its differential along the old orbit tangent are identically zero. These equations determine the $17$ components of $\widetilde\lambda$ complementary to the stabilizer, since their coefficient matrix at the origin is the orbit tangent isomorphism. The equations are linear in these components with coefficients in $a,n$, so the inverse is a regular formal matrix. Conversely one recovers the old ghost by undoing the displayed connection change with any prescribed $\xi,D\xi$, and the tangent equations ensure that the differential of the reconstructed chart coordinate is that prescribed $D\xi$. This gives an actual tensor product with the formal de Rham complex in $\xi$. The support ideal in the new coordinates is $(\widetilde f,n,a)$ since $g_0^{-1}$ acts invertibly on the constant two-form and leaves the chart coordinates $n,a$ unchanged. Euler contraction in $\xi,D\xi$ therefore keeps every pole order in $a$ fixed. It acts on formal coefficients while leaving all Laurent variables alone.

Drop the tildes. The remaining changes of coordinates use actual $D$-images.

* Retain the four components of $f$ with a $dz$ factor, replacing the four $x,z$ translation ghosts by the differentials of these four components of $f$.
* Retain the six linear ghosts in the rotation and $T_i$ directions. Replace the six horizontal components of $f$ by the $D$-images of these six ghosts.
* Retain the $22$ quadratic-vector ghosts of the normal equations. Replace $n$ by their $D$-images.

The linear blocks are invertible. Translation transport uses the four independent components of the pencil. The map $f_{\rm hor}\mapsto(f_{\rm hor}\wedge A)^\sharp$ sends the $dx^i\wedge dy$ triple isomorphically to the rotations and the $dx^i\wedge dx^j$ triple isomorphically to the $T_i$, directly by contraction of the volume. The last block is the regular normal map. To verify the support, write $A'=A+a\,dz\wedge d(y^2)+n$ and first reduce modulo odd variables. The new six even coordinates are the chosen components of $(f\wedge A')^\sharp$ up to the connection sign. Together with the four retained coordinates they generate the ideal of $f$ by the invertible matrix just described. The $22$ other coordinates are the chosen components of
$$
 \left(\tfrac12 A'\wedge A'+ f\wedge F_2\right)^\sharp .
$$
The second term is in the already generated ideal of $f$. The first vanishes at $n=0$ for every $a$ and has invertible derivative in $n$ at the base point. Its chosen components generate the formal ideal of $n$. This argument retains the regular higher terms, including $f\wedge F_2$. Terms suppressed by the reduction modulo odd variables are nilpotent at each finite jet order. The old and new even support ideals consequently have the same radical, and formal inversion is possible, with the ordinary off-diagonal $f\wedge F_2$ block allowed. The corresponding supported modules use finite pole orders in the respective local cohomology coordinates.

Each supported pair has even coordinate $F$ and odd coordinate $\Theta$ with $D F=\Theta,D\Theta=0$ or $D\Theta=F,D F=0$. Its one-dimensional supported cohomology has representative $\Theta/F$ with the support shift one. For the first orientation this follows by differentiating $F^{-m}$, and for the second by multiplying by $F$. The product of all these top representatives gives a chain map from the complex obtained by setting the pairs to zero. Multiplication by either coordinate in a pair kills its top representative in the Laurent quotient, so the extension of a remaining coefficient does not matter. For the comparison filter by the total signed degree of supported pairs, giving $F,\Theta$ degree one each. Every element has finite pole order and this degree is bounded above by zero. On the preserving piece the pairs decouple, and every negative degree contracts. Raising the lowest degree successively is finite for each cochain. This proves the comparison without any infinite series of increasing pole orders.

The other jets now have linear differential given by the adjoint complex at $A$ with these pairs removed. Its homology consists precisely of the scalar coordinates of [the adjoint calculation](mixed-three.md). Restrict to the [nonlinear scalar lift](mixed-moment.md). This is a map of complexes by the combined field bracket and the common $dz$ factor of the odd forms. The lift sets the indicated eliminated pairs to zero. In particular it preserves the conditions on $f$ and the first jet, and the $22$ quadratic-vector ghosts can be chosen to have no rotational scalar component. The latter follows since every invariant closed linear two-form involves only $dz,dy,dq$ and their pairwise wedges vanish, so the linearized normal map has no scalar image. The restriction is an isomorphism on linear homology, including the $y$ translation and the central shear. Filter by the number of remaining jet coordinates, counting $a^{-m}$ with degree $-m$. The preserving operator is the linear adjoint differential. It leaves $a$ untouched, and the Laurent factor is a separate tensor factor there. This filtration is finite at fixed excess and $S$. Only finitely many negative-excess exterior letters remain and the sole zero-excess letter is $a$ of $S$ weight two. This proves the scalar comparison.

The relevant grading on the fixed frame is ordinary degree minus principal weight. Each of the four pairs with $D F=\Theta$ contributes two to this difference after support shift, since $D$ has degree one and weight zero. Each pair with $D\Theta=F$ contributes zero after support shift. The support in $a$ contributes one further unit. Thus $B$ has degree minus weight $9-\sum e$. All pair residues have $S$ weight zero and are invariant under the stabilizing reductive group since the paired coordinates transform identically. The scalar complex has trivial $SO_3$ action. The finite component acts by the weight system $(1,-1,-2)$ modulo five. Adding twice the $S$ weights gives $(5,5,0)$ with half-volume correction also divisible by five, so the finite component acts trivially at $S=5T$.

## The frame cohomology

For completeness we give the splitting argument, so the reduction does not require a degeneration assumption. Use the $\mathfrak k$ component of $\epsilon$ as connection, with a $K$-stable complement $\mathfrak m$ in $\mathfrak g$. In horizontal coordinates the $K$-basic complex is
$$
 \big(\Lambda\mathfrak m^*\otimes B\big)^K .
$$
Its differential has three pieces of frame degrees zero, one and two. They are $D$ on $B$, the horizontal Maurer–Cartan differential, and insertion on $B$ of the connection curvature $\Omega_K$, with the sign fixed by the horizontal splitting. This follows by replacing the $\mathfrak k$ components of $\lambda$ by their differences from the frame connection and differentiating. In particular the component of degree two is a curvature insertion. The connected $K$ action on $H(B)$ is trivial by insertion of the linear ghosts. The spectral sequence in frame degree therefore has second page $H(\mathfrak g,\mathfrak k)\otimes H(B)$ with the finite component invariants understood.

The relative scalar cohomology is exterior on degrees $5,7,9$. Indeed the degree-three generator of $\mathfrak{sl}_5$ restricts nontrivially to $\mathfrak{so}_3$ by the defining trace. On compact real forms the fibration $SO_3\to SU_5\to SU_5/SO_3$ thus has a basis of fiber cohomology given by restrictions of global classes. Leray–Hirsch and the ordinary exterior generators in degrees $3,5,7,9$ give the asserted quotient by the degree-three class. Invariant forms compute the homogeneous-space cohomology by averaging. The finite component and the extra diagonal scalings normalizing the three-dimensional rotations act trivially on this relative cohomology, since they are in the connected normalizer.

Here is a lift of every class in $H(B)^K$ to the total complex. Use a formal $\mathfrak k$ variable $x$ of degree two and an exterior generator $u$ of degree three. Let $p(x)=\operatorname{tr}(x^2)$ in the ambient matrix representation. In the $K$ invariants of the completed tensor product with $B$ take
$$
 D\ \pm\ \iota_x\ +\ p(x)\partial_u ,
$$
with the sign of the curvature insertion. The square vanishes on invariants by Cartan's identity and $[x,x]=0$. Filter by $2\deg_x+3\deg_u$. After $D$-cohomology one obtains $H(B)^K$ times the completed polynomial algebra in $p$ and the exterior algebra in $u$, since the rotational adjoint representation has just its quadratic invariant as generator. The degree-one step sends $u$ to $p$ and leaves only filtration zero. Thus each class lifts successively in the complete filtration. Equivalently at every positive stage the obstruction either is a $D$-boundary or is removed by the displayed two-generator differential at that stage.

Evaluate $x$ on $\Omega_K$ and $u$ on a horizontal invariant three-form whose differential is $\operatorname{tr}(\Omega_K^2)$. Such a form is the ordinary quadratic transgression between the flat full Maurer–Cartan connection $\epsilon$ and its $\mathfrak k$ component, both regarded as $\mathfrak g$-valued connections. Their difference is horizontal and the curvatures along the affine interpolation are horizontal. The Bianchi identity gives the required evaluation of the differential, including covariant constancy of $\Omega_K$. This is a chain map into the frame complex. The evaluation is finite since the frame dimension is finite. Its frame-degree-zero term represents the prescribed class of $B$. Multiplication by closed horizontal scalar representatives from $H(\mathfrak g,\mathfrak k)$ lifts the whole second page. This proves the splitting as graded vector spaces.

Finally the scaling $S=(2,3,1)$ fixes the pencil and differs from the principal scaling by a special-linear diagonal scaling. On invariant cohomology weight $5T$ therefore requires $S=5T$. A frame factor of degree $h$ contributes $h$ to degree minus weight and zero to $S$. This proves the two equations in the statement. For their exterior congruence use that $2S-e$ is one modulo four on each exterior coordinate and zero modulo four on each commuting coordinate.
