# Normal poles and the first lengths on the tangent conic

In the remaining $s-d=-6$ calculation of [the tangent conic](one-tangent.md), stay on the original three cubic normal poles (3) of that note. Keep the six mixed coefficients $A,B,C,L,P,J$ regular. Then the projection through signed length $\sigma\le1$ has zero degree-fifteen cohomology at principal weight twenty. At any later leading length the profiles with at most two ordinary slots, including a positive vector counted as its corresponding slot, are also excluded.

## Length with the mixed coefficients fixed

As in [the mixed-cubic calculation](one-tangent.md#the-two-affine-mixed-cubic-calculations), take signed length **outside** the cubic coefficients. Retain the affine-line frame generator $U$ with length zero. Give the three fixed translation letters their original length and the three cubic support degrees length zero. Up to the reference simple poles this is the convention of [the rank-one calculation](one-image.md#the-quotient-of-the-complex).

On the preserving step take first the differential without the exterior coordinate of $U$. Indeed the frame action and its bracket with the other fields give the terms with this coordinate. A bracket between a translation and a positive field into $U$ increases length. Without this coordinate the preserving differential is the linear vector variation at the fixed cubic. The last translation pairs with the quadratic Laurent variables by multiplication by
$$
                       N\cdot r+2M\cdot t .
 \tag{1}
$$
Here $r$ is dual to the quadratic complement to the three gradients and $t$ is dual to the $zy$ coordinates. This is the same computation as [the overlap calculation](one-overlap.md#the-three-lengths). The complement in (1) of the tangent note remains a complement on the formal normal slice. The three derivatives of $Q_3$ used in the pairs have independent constant terms there. Thus (1) is regular even with the three cubic poles, since it is a nonzero polynomial in independent mixed and quadratic-dual parameters over the ground field. Translation projection leaves its exterior coordinate and the quotient by (1).

There are now two exterior degrees left, used by either two positive fields or one positive field with $U$. At fixed leading length let $q$ count the positive fields alone. It suffices to exclude $q=1,2$ for the differential omitting $U$. The weight equations after all four translations give total cost ten and $z$ weight ten. For $k$ potential slots of degrees $n_i=3+c_i\ge4$, counting a field of cost $c_i$ in place of one potential, the counts satisfy
$$
           b=10-2f-\sum_{i\ {\rm slots}} c_i,\qquad
           \sigma=4+k-f-b .
 \tag{2}
$$
Here $b,f$ are the exclusion of the simple poles from the quadratic and linear pole counts, respectively. The ordinary slots are symmetric at each degree and their vector replacements alternate. The differential preserves this profile.

## Duality in the three normal directions

Write $\mathcal R=\mathbb C[[a_0,b_0,c_0]]$ for the formal coefficient ring in the three normals (3) of the tangent calculation, and $\mathcal P$ for the all-negative Laurent module on them. The latter is the continuous dual of $\mathcal R$ under the residue pairing. Before torus invariants, at fixed (2) and the two total weights, the positive-field complex is
$$
               D^\bullet\otimes_{\mathcal R}\mathcal P
$$
for a finite free complex $D^\bullet$ over $\mathcal R$, in degrees $0,\ldots,k$. To check finiteness, the two mixed degrees are bounded by the $z$ weight after the fixed low duals and the finite slot list. The mixed quotient (1) is independent of the three normals. The pure-potential spaces and vector bundles before the linear variation are the [partial reduction](one-image.md#keeping-the-translations-and-the-shears) on the independent-derivative open. Their ranks are constant and the splittings exist formally. One can work first in the algebraic local ring by inverting the required block determinants at the centre, then complete. The graded splittings in $N,M$ are triangular in $z$ weight. All terms with the three new poles are obtained by tensoring with $\mathcal P$ since no normal derivative enters the preserving differential without $U$.

Taking the vector-space dual gives the finite free chain complex $D_\bullet^\vee$ with the transposed matrices, since $\mathcal P^*=\mathcal R$. In particular vanishing of its homology at degree $q$ excludes cohomology in the corresponding positive-field degree. We use the following elementary depth test.

* The top kernel is zero if the top cohomology of the original finite complex vanishes over the generic field.
* For $k=2$ suppose further that the top cohomology vanishes in fibres at height one and degree one vanishes generically. Then $D_1^\vee/\operatorname{im}D_2^\vee$ is torsion-free. Indeed the first map splits at height one by the fibre ranks. The quotient has projective dimension at most one, so its depth at primes of height at least two is positive. Its first homology submodule, generically zero, must vanish.
* For $k=3$ the same argument works successively. Suppose degree three of the fibre complex vanishes through height two, degree two through height one, and degree one generically. First eliminate the top two homologies. The quotient in degree one then has a free resolution of length at most two. It is locally free through height one by the indicated ranks. At height two the top map splits so the local projective dimension is at most one. At height at least three use the length-two resolution. Again the quotient is torsion-free, proving vanishing.

These tests may be made before completion. Vanishing on the algebraic local ring passes to the completion by flatness. For the height estimates use the transverse slice to the seven-dimensional orbit of the tangent conic. The map from the seven complementary frame parameters times the three normals to the cubic space is étale at the centre by the tangent calculation. Ranks in each $z$ weight and profile are independent of the transverse frame by change of $y$ variables and the triangular shear normalization. Thus the codimension tests are those on the space of essential ternary cubics near the orbit.

## Smooth fibres

At fixed smooth $Q_3$ use the [linear calculation](one-cubic.md#linear-calculation-at-the-weighted-form) over the six mixed variables. After splitting the nonexceptional columns the only positive fields have cost $3p-1$, $p\ge1$, $z$ weight $-1$ and act into the slots of degree $3p+2$. For each the six active tests have $z$ weights zero and one, with differential given by the mixed coordinates times the corresponding exterior letter. This is [the normal-column description](one-cubic.md#degrees-of-the-exceptional-complex). One can use it at the fixed weights by homogeneous elimination. The nonexceptional blocks split at $N=M=0$ and their remaining entries are triangular in $z$ weight. First-order independence puts the six linear coefficients in the indicated positions. Quadratic corrections at weight two and all higher multiples are absorbed by triangular row operations. Ordinary pairs preserve the number of slots, and the test spaces with zero differential are spectators.

With one slot there is no remaining coefficient of weight ten after a field is used. In fact the field quotient sets $N,M$ to zero, and its weight is $-1$. With two positive fields and no ordinary slot the same argument gives weight at most $-2$. With one positive field and one spectator the latter costs at most eight. Its $z$ weight is at most its cost plus two, so the total is at most nine. The low dual weights are nonpositive throughout.

Here are the remaining two-slot cases in which both slots are active. Write $x_i$ for the six mixed coordinates, of weights one and two, and write $u_i$ for the six active tests paired with them. For equal slots the relations on the one-vector quotient are
$$
                          x_i u_j+x_j u_i=0 .
$$
Thus all quadratic products of the mixed coordinates kill this quotient by interchanging the three labels. The surviving weights are at most $-1+1+2=2$. For distinct slots let $X_i,Y_i$ represent the two possible placements of the vector and the other active test, respectively. The incoming relations are $x_i X_j+x_j Y_i=0$. On $X_i+Y_i$ one obtains the same symmetric relations. On $X_i-Y_i$ one gets the Koszul relations, with outgoing map a nonzero common multiple of multiplication by $x_i$. Modulo (1) the extra syzygy is precisely the vector of coefficients of (1), killed in cohomology by all $x_i$. Indeed lift a syzygy to the polynomial ring and subtract a multiple of this relation, then apply exactness of the polynomial Koszul sequence. Its weight, including the exterior and active factors, is $-1$. This excludes all positive-field cohomology needed for $k\le2$ in a smooth fibre.

## The height-one test

For $k=2$ only the two-field quotient needs testing at height one. The singular-cubic hypersurface is irreducible by the incidence with a marked singular point. At its generic point take
$$
                  Q_3=uvw+u^3+v^3 .
$$
Indeed the nonsingular binary tangent cone gives $uvw+g(u,v)$ and a shift of $w$ removes both mixed terms of $g$. The two remaining coefficients are generically nonzero.

Set $R_*=x^2/2+Q_3$. In the horizontal Koszul calculation remove the regular entries $x,vw+3u^2,uw+3v^2$. The quotient is free over $\mathbb C[w]$ on $1,u,v,uv$ by reduction in $u,v$ (the monic leading terms $u^2,v^2$ are relatively prime). The annihilator of $uv$ is generated over $\mathbb C[w]$ by $uv-w^2/9$. Thus modulo Koszul relations the horizontal syzygies of the gradient are generated by
$$
     S=(uw-3v^2)\partial_u+(vw-3u^2)\partial_v+
                                      (18uv-2w^2)\partial_w .
$$
On the singular line $x=u=v=0$ the divergence of $w^jS$ is $-2(j+1)w^{j+1}$. Divergence of a Koszul relation vanishes there. Consequently every closed horizontal three-form killed by $d_hR_*\wedge$ is Koszul divisible. Descent in homogeneous degree as in [the cusp calculation](one-cusp.md#supported-slice-and-vector-fields) makes each such form a wedge boundary.

We also need the horizontal scalar quotient by $d_hR_*\wedge d_h\Omega^2$ in volume notation. Let $E$ be the weighted horizontal Euler field divided by six, with $ER_*=R_*$. If $R_* f$ is zero in this quotient for a homogeneous $f$, subtract an exact three-form from $f\iota_E\nu$ to get a form killed by $d_hR_*\wedge$, where $\nu$ is horizontal volume. Its divergence coefficient is $(\operatorname{div}E+\operatorname{wt}_E f)f$. For $f$ zero on the singular line, the syzygy calculation forces the remaining form to be Koszul divisible. Differentiating shows that $f$ itself is zero in the scalar quotient. A nonzero constant instead cannot be such a divergence by restriction to the line. This proves that all powers of $R_*$ survive. The radial Hamiltonian test of [the smooth calculation](one-cubic.md#linear-calculation-at-the-weighted-form) now leaves just $Y_p=R_*^p\partial_z$ at $N=M=0$, with no extra horizontal fields.

For the column $Y_1$ the first mixed variations are the nonzero multiples $7R_*N/13$ and $10R_*M/11$ at $z$ exponents zero and one. At these exponents the other Hamiltonians have no radial terms of the required potential degree five. Take
$$
               N=nw^2+n_1uw+n_2vw,\qquad
               M=mw+m_1u+m_2v .
$$
The four directions $uw,vw,u,v$ vanish on the singular line. By the preceding division they stay independent after multiplication by $R_*$. Indeed before multiplication the quadratic terms are independent modulo the three gradients and no field produces a linear term. This gives at least four independent entries in the $Y_1$ column after the nonexceptional blocks are removed.

Use the order-three symmetry $u\mapsto\omega u,\ v\mapsto\omega^{-1}v$ for a primitive cube root $\omega$, with equivariant splittings. The four mixed directions just used have nontrivial characters. The first two equations set $n_1,n_2$ to zero. The other two set $m_1,m_2$ to zero, since a possible quadratic correction in $n$ alone has trivial character. Thus the remaining entries of that column are weighted homogeneous polynomials in $n,m$ of weights at most five, with $\operatorname{wt}(n,m)=(1,2)$. This bound follows from the test weights $0,\ldots,4$ and the field weight $-1$.

These entries have no common zero away from the origin. For $nm\ne0$ the critical point $(u,v,w)=(0,0,-m/(2n))$ at $z=1$ is Morse. If $m=0,n\ne0$ take $(t,t,-3t)$ with $t=6n$. If $n=0,m\ne0$ use the same triple with $t^2=-m$. The three-variable Hessian determinants are respectively $-2nw^2$, $-1944n^3$ and $-18t^3$. The [finite Morse test](one-points.md#a-finite-morse-point) excludes a nonzero Hamiltonian, so the $Y_1$ column cannot vanish.

The resulting ideal contains a regular sequence of weights four and five. At $n=0$ some generator is a nonzero power of $m$ of weight at most four on that axis. Multiply by a power of $m$ to obtain a weight-four form nonvanishing there away from zero. Its projective roots lie on $n\ne0$. Multiply the generators by powers of $n$ to weight five and take a linear combination avoiding those finitely many roots. The quotient by this regular sequence has Hilbert series
$$
                  \frac{(1-t^4)(1-t^5)}{(1-t)(1-t^2)}
                  =1+t+2t^2+2t^3+2t^4+t^5+t^6 .
$$
Two distinct positive fields at total cost at most ten must include $Y_1$, since the next two already cost five and eight. In their two-slot quotient the $Y_1$ entries annihilate every coefficient. Its two field weights sum to $-2$, so mixed weight at least twelve is required, above the bound six. This proves the height-one test for $k=2$, and hence the exclusion at every leading length for $k\le2$.

## Three slots through length one

By (2) a profile of length at most one with $k\ge3$ has $k=3$ and costs $(1,1,1)$ or $(1,1,2)$. At smooth and generic nodal cubics there is no cost-one column left at $N=M=0$, and hence none after the homogeneous elimination in $N,M$. This excludes $q=2,3$ in those fibres. In the smooth fibre a single $Y_1$ would have two spectators of cost one each, insufficient for weight ten even at their largest $z$ exponents.

For the remaining degree-three test in codimension two it suffices that there be at most one cost-one field at $N=M=0$. The relevant singular cubics are the cusp and the transverse union of a conic and a line. Indeed with a rank-two tangent cone use $uvw+g(u,v)$ as above. Exactly one nonzero pure cube gives the transverse union. With neither pure cube the triangle has codimension three, by its two-dimensional stabilizer. The rank-one tangent cone gives the cusp or the [tangent conic](one-cusp.md), the latter also of codimension three.

At the cusp [formula (2)](one-cusp.md#supported-slice-and-vector-fields) gives just $Z_{0,2}$ of cost one. At the transverse union take $uvw+u^3$. In [the quadratic-field calculation](one-overlap.md#the-fourth-degree-test), the constant $y$ part multiplying $z^2$ is zero by gradient independence. The linear $y$ part multiplying $z$ with the radial coefficient is the infinitesimal stabilizer of the twisted cubic, of dimension one. Indeed a stabilizer preserves the line and conic, and the automorphisms of the smooth conic preserving the two intersection points have dimension one, with no infinitesimal scalar kernel for the twisted action. The purely quadratic divergence-free $y$ fields killing $Q_3$ give no further direction modulo the three gradient cross products. This holds at the triangle by [its linear calculation](triangle.md#slice-and-linear-homology) and hence also at $uvw+u^3$ by degeneration to the triangle and semicontinuity. The three cross products stay independent since the gradients are independent. Thus there are never two such cost-one fields through codimension two. This proves the final depth test for the stated range.

The [exact replay](one-depth.py) checks the node syzygy, Hessian samples, the Hilbert coefficients and the slot enumeration. Run `python3 -IB one-depth.py | cmp - one-depth.log` here.
