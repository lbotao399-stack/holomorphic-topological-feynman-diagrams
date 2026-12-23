# Loop bound on the regular scalar differential

Consider a [grounded contact](../../grounded-contact.md) at $2r$ loops in the strict theory. The distinguished vertex is the input of the operator. For each nonzero graph write $d$ for its valence at that vertex. After deleting the vertex the graph is connected and has
$$
                  g=2r+1-d
$$
loops. A tree variation has $r=0,d=1,g=0$. Take the remaining vertices from the classical interaction and the differentiated coefficients, with the [varied-vertex condition](../../../curvature-coupling/fourth-order/subdivision.md) on field strengths. Work at the regular three-square frame. Use the [radial levels](radial.md#the-supported-curvature) $m$ and the scalar exterior count $n$, before removing the two scalar translations.

**For a term of the transferred operator on the horizontal scalar coefficients,**
$$
           2(n'-n)-4(m'-m)\ \ge\
                 \sum_{\text{contacts }i} g_i .                 \tag{1}
$$
Here $n,m$ refer to the input, $n',m'$ to the output. A transferred term uses a succession of contacts, with the classical pair homotopy between consecutive contacts. The assertion on such terms presumes the operators preserve the horizontal comparison, as for the [linearization through the first four corrections](../../frame-insertion.md#one-choice-at-order-four). The underlying estimate on a single grounded graph needs no choice of a later solution.

In particular a term increasing scalar count by one cannot raise radial level. If the radial level is unchanged, **at most two loops in total can remain after the distinguished vertices have been deleted**. For a single graph this requires $2r-1\le d\le 2r+1$. This counts loops after deletion. The original graph can have any even loop order.

## Covectors at a grounded vertex

Use $X$ for the odd vector field and $F$ for the even closed two-form. In linear jet coordinates separate the direction $z$ from $x^1,x^2,x^3,y$, calling the latter four directions transverse in this calculation. Give the $X^z$ jets weight two and the transverse $X$ jets weight at least one. Give all jets of two-form components with both legs transverse weight at least two. For the components containing $dz$ use weight at least zero. The particular filtration used below has these lower bounds. Each derivative in an independent vector jet costs at most two. Each two-form jet derivative costs at most two if its two legs are transverse, and at most one on the subspace of closed forms divisible by $dz$. Later we verify these costs with the divergence and closure conditions imposed.

A graph with the distinguished vertex has $12r+1$ internal edges and $10r+1$ other vertices. Put $k$ for the number of distinguished vector flags, $b$ for the number of undifferentiated or differentiated external vector letters on the other vertices and $J$ for the sum of the correction orders there. An ordinary vertex at order $j$ has $2j+3$ flags. With $w$ potential flags it has determinant exponent $(2j-1+w)/2$ by [the strict weights](../../uniform.md). This includes the two classical cubics with $j=0$. For the invariant tensor contractions use only this many inverse volumes, with the other contractions by evaluation. Indeed pairs of a volume and an inverse volume reduce to alternating identity tensors.

Every internal edge uses one vector and one potential. Thus the other vertices have $12r+1-k+b$ vector flags and
$$
 \sum_{\text{other vertices}}w=18r+2+2J+k-b
$$
potential flags. On these vertices the number $f$ of external two-forms and the number $D$ of inverse volumes are
$$
          f=6r+1+2J+d-b,\qquad
          D=4r+\tfrac12+2J+\tfrac12(k-b).                       \tag{2}
$$
In particular the correction orders cancel in $f-D$. An external classical two-form has a positive derivative in a nonzero contact by subdivision at its bivalent vertex. The same holds on a varied higher vertex by the derivative condition. No derivative restriction is used at the distinguished vertex.

Let $\ell$ of the $f$ external two-forms have both legs transverse. Let $b_\perp$ of the ordinary external vectors be transverse. Of the $d-k$ potential flags at the distinguished vertex let $a$ yield a two-form component with both legs transverse. In this raw index count we expand each distinguished two-form as a momentum wedged with a potential. Consequently it offers only one nonmomentum slot, which cannot take $dz$ in the $a$ indicated flags. Every one of the $f-\ell$ remaining external two-forms supplies a $dz$. They can be absorbed by at most one slot per inverse volume, by external $X^z$ indices or by a distinguished potential slot. The currents in all derivative positions are covectors formed from the other external sources and give no further upper indices. Thus
$$
 f-\ell\le D+b-b_\perp+d-k-a,\qquad
       4r+1+k\le 3b+2\ell-2b_\perp-2a .                        \tag{3}
$$
This counts tensor indices before projecting any potential or vector coefficient onto the scalar fields. Wick signs and the heat integral do not affect it.

Let $w_{\rm change}$ denote the least change of the filtration weight on this term. Its coefficient supplies weight at least $2b-b_\perp+2\ell$. The distinguished derivatives cost at most $2k+(d-k)+a$. Combining with (3) gives
$$
 \begin{aligned}
    3w_{\rm change}
        &\ge 6b-3b_\perp+6\ell-3k-3d-3a\\
        &\ge 4g-2+(d-k)+b_\perp+2\ell+a .
 \end{aligned}                                                   \tag{4}
$$
The weight is integral. For $g=0,1$ we obtain $w_{\rm change}\ge0,1$ respectively, and for $g\ge2$ use $4g-2\ge 3g$. Hence each contact raises weight by at least $g$.

## A filtration preserved by the pair homotopy

We give the coordinate details because assigning the same weight to all transverse vector letters would not suffice for the transfer. Work first with the rotation connection projected out and the torus connection retained, as in [the horizontal calculation](frame.md#eliminating-pairs-with-rotation-curvature). Keep the sixteen formal orbit directions until the ordinary pairs are formed. Take the origin of the formal chart at $F=dz\wedge dq$ with $q=\sum_{i=1}^3(x^i)^2/2$, and use equivariant linear splittings for $SO_3$ and the torus. The $X$ letters are the transported ghost including the frame connection. For the action of a grounded operator commuting with the linear insertions the extra frame parameter is held fixed.

On the space of form jets take as independent tests the projection to purely transverse components and coordinates on its kernel. The kernel consists precisely of
$$
                dz\wedge dR(z,x,y)
$$
by closure and polynomial Poincaré contraction on the four transverse variables. Split $R$ modulo functions of $z$ into its value at $x=0$ and the terms containing $x$. Give the first coordinates weight zero, the latter deviations from $q$ weight one and the transverse components weight two. Equivalently the linear coordinate subspace of weight two consists of the span of the transverse-component functions. This prescription is compatible with the relations on a closed form. In a polarized distinguished derivative, a two-form direction divisible by $dz$ pairs trivially with every weight-two form coordinate and costs at most one. An arbitrary direction costs at most two. For formal use one can first take the raw symbol before eliminating dependent coordinates. Extend a linear function in the transverse-component span by the same transverse expression, and extend the other functions linearly. The contracted operator on constrained inputs is independent of these lifts by [grounding](../../grounded-contact.md). The constant tensor $dz\wedge dq$ has no purely transverse component.

For the odd coordinates take the weight-one tangent directions to be a linear right inverse to the variation of the terms of $R$ containing $x$. They may be chosen with $X^z=0$. In fact for a monomial $\phi$ of positive total $x$ degree $h$ take
$$
  X^{x^i}=\frac1h\partial_{x^i}\phi,\qquad
  X^y=-\int_0^y\sum_{i=1}^3\partial_{x^i} X^{x^i}(z,x,t)\,dt ,
       \qquad X^z=0 .
$$
This is divergence free and $Xq=\phi$. Its linear rotation and torus projections vanish. The sign of the linear differential can be absorbed into this right inverse. Give the coordinates dual to these directions weight one and the annihilator of these directions weight two. In particular every $X^z$ coordinate has weight two. This proves the vector bounds used above on the constrained jets.

Write $q_{\rm hor}$ for the classical rotation-horizontal differential. It preserves this filtration. Indeed a transverse component of $-\mathcal L_X F$ contains a transverse form component or a derivative of $X^z$. For every odd coordinate, two vector factors have weight at least two and a wedge of two forms requires a purely transverse component. Rotation projection has the same property. In particular the three entries of rotation curvature $\beta$ have weight at least two. The linear terms in the $dx^i\wedge dy$ constants map invertibly to these entries. Thus we can make $\beta$ independent supported coordinates of weight two.

Here are details of the remaining [regular pairs](radial.md#the-supported-curvature).

* The weight-one form deviations are even first members, with their actual $q_{\rm hor}$ images as weight-one odd mates. The right inverse above gives the full block, including the three supported $dz\wedge dx^i$ constants. There is no weight-zero term in the mates.
* On the complementary linear complex the odd and even coordinates have weight two, except for the scalar forms of weight zero. At the reference form the scalar forms have zero linear differential, since a vector variation of $dz\wedge dq$ has no pure $dz\wedge dy$ component at $x=0$ on this kernel. In detail, the $dy$ projection at $x=0$ vanishes also for the term $dX^z\wedge dq$. The [linear splitting](../../odd/rank-three.md#the-first-two-differentials) leaves the scalar vector coordinates, the torus connection and the independent rotation curvature. Every remaining pair can therefore be assigned weight two on both members. The normal equations are transverse components modulo the orbit directions, since all pure $dz\wedge dR$ first-jet changes are tangent to the common-factor family. This includes the twenty-two supported normal pairs and the three shear pairs. The scalar translation in $y$ and the other $D$ letters can be taken at $y=0$ on the linear lift, annihilating the chosen weight-one directions.
* Replace each mate by the horizontal differential of its first member. These are filtered substitutions with invertible linear blocks in the indicated weights, hence have filtered inverses by formal inversion in deviation degree. If matching the [rotation lift](rotation.md#horizontal-scalar-action-at-nonzero-curvature), the transverse form first members can be taken to vanish on that family. The corrections to transverse components involve $\beta$ or at least two exterior letters, and corrections to odd first members by their scalar restriction involve a scalar vector letter of weight two. Thus these choices preserve the filtration.

For clarity the ordinary and supported pairs admit a simultaneous splitting over the remaining scalar coordinates. If $a$ is a first member and $b=q_{\rm hor}a$, then $q_{\rm hor}b$ is the signed infinitesimal action of $\beta$ on $a$. All first members can be chosen torus-horizontal, so torus insertion on $b$ is torus action on $a$. The homotopy sending $b$ to $a$ and killing $a$ anticommutes with torus insertion. Its graded commutator with the pair differential is the pair count, since the curvature term contributes zero. It preserves the weight just constructed.

To split the scalar generators, start with a linear chain section of the quotient setting the pairs to zero, keeping $\beta$ fixed. Correct by increasing order of formal deviations. The first failure of the chain identity on generators is a cocycle for the linear differential on maps into the pair ideal, since the squares agree by rotation equivariance. Contract the defect by the pair homotopy divided by positive pair count and subtract the correction. This preserves the assigned weights as well as the torus insertion identities. Continue order by order, using the torus connection among the scalar generators until taking torus-basic cochains. This procedure uses only the undeformed derivation. It makes no assumption that a positive-loop operator descends through a pair ideal.

For ordinary pairs take constants and contract positive pair counts. For supported pairs take the product of simple odd-over-even residues and contract negative signed pair counts. Use the two contractions successively, so that cancellation between their two counts never enters a denominator. In the split coordinates these operations commute with the scalar action and the other pair differential in the graded sense. The curvature actions on the pairs have the same zero commutator with the homotopy as above. Both operations preserve the filtration and restrict to torus-basic cochains. The product of supported residues has weight zero because each pair has equal weights. Formal shifts by ordinary pair coordinates can be expanded in the ordinary pair completion, with finite Laurent powers at each order. At each such order shifts by the remaining supported pair coordinates terminate when the original poles are canceled. The projection and homotopies therefore apply to this completion. At the undeformed step it gives the same scalar comparison, by the two contractions and [the finite scalar weights](puncture.md#a-common-frame-for-the-triangle). Each grounded operator has finite differential order and thus acts continuously on these expansions.

## Transfer and radial levels

For an operator perturbation preserving the horizontal complex, insert the above contraction between successive positive-order terms. The usual iteration follows by resolving the pair part of each equation with the homotopy, carrying its change into the subsequent equations. Equivalently use the formal perturbation series with the pair inclusion at the start and projection at the end. At each perturbative order only finitely many such compositions occur. As each contact obeys (4) and each intermediate homotopy preserves weight, the total change is at least the sum of the $g_i$.

The surviving scalar form coefficients and their Laurent powers have weight zero, and each surviving vector letter has weight two. In the rotation residue $v_m$ the three curvature variables have total power $-3-2m$. Its filtration weight is $-6-4m$. This gives (1). The scalar congruence of [the radial calculation](radial.md#the-supported-curvature) implies $n'-n=1$ modulo four for a differential term, using the order-$j$ shifts $10j$ of principal weight and $2j+1$ of ordinary degree. Thus
$$
                   (n'-2m')-(n-2m)\ \ge\ 1 .
$$
The bound on the sum of the remaining loop numbers applies equally to the entire first increment of this last filtration. It does not assert nonzero contributions at every allowed valence.

## The first four perturbative orders

There is a second useful estimate for the short equations. Give **all** vector jets weight three and all form deviations from
$$
            dz\wedge d(q+H(z,y))+d(\beta\cdot x)\wedge dy
$$
weight two, leaving $H$ and the three constant transverse parameters unweighted. This time positivity of the external form derivatives matters. Every purely transverse external two-form jet in (3) has weight at least two, since the extra term in the family is constant. The coefficient has weight at least $3b+2\ell$. Each distinguished derivative costs at most three on vectors or two on forms. Hence (3) gives the bound
$$
                3b+2\ell-3k-2(d-k)\ \ge\ 2g-1 .
$$
The same coordinates and the splitting above are filtered also for these weights. Indeed the even first members vanish on the family with no vector coordinates. For odd first members their horizontal differential vanishes there because the full wedge-square vector is precisely the projected rotation. All other odd terms contain at least one vector. In the correction of the section the odd generators still have weight at least three by parity and the unweighted scalar generators impose no restriction. The even pair coordinates are unchanged. The homotopy can now lower weight by at most one. The common fixed weight of the supported residues cancels between input and output.

For a word with $j$ positive-order operators and $j-1$ homotopies this gives
$$
             3(n'-n)\ \ge\ 2\sum_{\text{contacts }i}g_i-2j+1 .
$$
For $j\le4$ the right hand side is at least $-7$, excluding a count change $-3$ by the congruence. Thus the first four perturbative orders raise scalar count by at least one even before taking the combined filtration. This includes the genuine grounded two-loop term on the first nonzero input. At arbitrary order the statement proved for all transferred words is (1).

Run `python3 -IB grounded-weight.py | cmp - grounded-weight.log` to check the flag identities, the weight arithmetic and the finite endpoint tests.
