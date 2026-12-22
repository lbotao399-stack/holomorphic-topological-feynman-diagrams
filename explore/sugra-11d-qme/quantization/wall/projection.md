# The sixth bulk equation from a single wall

Assume the [two local equations](heat.md#solving-the-equations-in-the-order-detected-at-the-wall) through determinant order five, with the initial data of [the first two orders](initial.md). At determinant order six the bulk equation can be solved in all form counts. The argument needs no assertion that all sixth-order wall defects are removable. It uses the actual sixth-order wall defect as a cochain.

Write $R_h,H_h$ for the order-six bulk and wall defects with $h$ vector slots. The number of gauge slots of $H_h$ is $16-h$. Denote the tree operation on a bulk defect by $\Phi$, substitution of the initial wall source for the potential. Its lowest-vector term replaces each field strength $F$ by $tD$, with $t$ the leading wall coupling and $D=B(\partial A\wedge\partial A)/2$ for $B=\operatorname{Tr}_{\rm ad}/30$. Each gravitational substitution adds two vectors. In the wall consistency equation the other terms are $d_g H$ and the vector variation of $H$, up to the insertion signs of [the heat calculation](heat.md). Here $d_g A=A^2$. The vector variation raises $h$ by one. On $H_0$ it is simultaneous transport of the scalar gauge arguments by a divergence-free vector. We use only the vanishing of the resulting sum.

## The first bulk change

Use the standard $D_8$ root subsystem of $E_8$ in orthonormal Cartan coordinates. Let $e_i$, $1\le i\le8$, denote the coordinate axes in the Cartan, up to one common scalar, corresponding to rotations on eight mutually orthogonal two-planes. The eight directions
$$
 e_1+e_2,\ e_1-e_2,\ e_3+e_4,\ e_3-e_4,\
 e_5+e_6,\ e_5-e_6,\ e_7+e_8,\ e_7-e_8
$$
are Cartans in commuting copies of $\mathfrak{sl}_2$. The roots are orthogonal and no sum or difference is a root. The directions have a common nonzero square for $B$.

We use the following consequence of $d_gH_0=0$. Pick disjoint pairs of scalar gauge slots in the same Cartan direction of one such simple factor per pair. All other colours must commute with these factors and with one another. On these inputs each selected pair occurs through a closed current $D$.

Indeed the two-slot colour tensor on each factor, with the other slots fixed, is a multiple of the invariant metric. The scalar momentum symbol $P(p,q)$ is antisymmetric in the two momenta by oddness of the gauge field. Test $d_gH_0$ with a triple in this factor and choose its invariant three-tensor nonzero. Only the three internal brackets of this triple survive. In cyclic order their metric factors agree by invariance. The three signs are the same since each cyclic permutation is even. Thus, suppressing the other labels and imposing total translation,
$$
 P(p+q,r)+P(q+r,p)+P(r+p,q)=0 .
$$
Write $s=p+q+r$, which is fixed by the other momenta. Then $U(p)=P(p,s-p)$ obeys $U(p)+U(q)=U(p+q)$, so it is linear in $p$ and $U(s)=0$. This works successively in the independent relative momenta of all the pairs. Each relative momentum is therefore a potential polarization modulo its total pair momentum. The [simultaneous gradient comparison](current.md#integration-and-gradient-shifts) at weight 30 writes the symbol in the closed two-forms represented by $p\wedge q$. Conversely the test on the pairs is faithful on such symbols, since the relative momenta are free. The nonzero coefficients of the metric and of polarization are retained in lifting the symbol. The gauge equation here may be evaluated before restricting to positive jets. The terms with an undifferentiated letter cancel by constant gauge invariance.

Apply this test to eight pairs and average over the assignments of the eight directions to the pairs. The result is a symmetric polynomial in eight closed currents. Add a bulk vertex with eight field strengths and zero vectors to cancel precisely this average in $H_0$. The leading substitution is invertible on this symmetric part, including its scalar factor $t^8$. In the one-vector consistency equation the gauge boundary is zero on Cartan inputs. The transport term is zero on the averaged test since the corrected $H_0$ is zero there. What remains tests $R_1$ on all eight independent closed currents. The [current injection](current.md#independent-injectivity) gives $R_1=0$.

Henceforth use the corrected defects. The one-vector equation on **every** Cartan input now says that $H_0$ is invariant, as an integrated operation on scalar arguments, under arbitrary divergence-free vector fields. This statement does not require its vanishing on unsymmetrized root assignments.

## Six current pairs and four distinguished scalar arguments

Use two scalar slots of colour $e_1$ and two of colour $e_2$. Assign the six directions $e_3\pm e_4,e_5\pm e_6,e_7\pm e_8$ to six remaining pairs and average over all $6!$ bijections. The six simple factors commute with $e_1,e_2$. By the preceding triple test and polarization the result is an integrated expression in six copies of a single arbitrary closed two-form and four scalar functions, alternating in each of the two equal-colour pairs. The expression is invariant under simultaneous volume-preserving transport of all arguments. Indeed transport commutes with exterior differentiation and hence takes the pair tests to Lie derivatives of the currents. Faithfulness on the six currents also holds with the extra vector argument by [the same gradient comparison](current.md).

**This average vanishes.** Take the Euler derivative in one of the two $e_1$ scalar slots. Concretely integrate all derivatives off that slot. The coefficient is now a pointwise scalar differential operator of the other three scalar functions and the closed form. It is alternating in the two $e_2$ slots. It is natural under volume-preserving coordinate changes connected to the identity. To see this, use the first scalar as an arbitrary test function. Integrating the variation of this test function by parts gives the negative of transport on the coefficient, since the vector field has zero divergence. The resulting point identity is infinitesimal covariance. Linear determinant-one transformations and flows of formal higher jets give the finite identity, order by order.

On the dense open where the closed form has rank four, choose local coordinates $(y^1,y^2,y^3,y^4,z)$ with unit volume in that order and with
$$
 F_*=dy^1\wedge dy^2+dy^3\wedge dy^4 .
$$
For example the vector dual to $F\wedge F/2$ is nonzero and preserves both $F$ and the volume, by closedness and $\iota_D F=0$ for that vector $D$. Straighten it to $\partial_z$. The form descends to a symplectic four-space. Darboux coordinates on that space give the required volume as well. Equivalently this is the formal [rank-four frame](../../curvature-coupling/fourth-order/affine/RANK4.md).

At this constant background let the three scalar momenta be $(p_i,u_i)$ with horizontal covectors $p_i$ and vertical components $u_i$. The symbol has degree $30-2\cdot6=18$ in the scalar momenta. If a term has vertical degree $b$, the volume-preserving dilation $(y,z)\mapsto(sy,s^{-4}z)$ contributes
$$
 s^{12}\,s^{18-b}\,s^{-4b}=s^{30-5b}.
$$
The first factor uses homogeneity six in $F$. Thus $b=6$. The stabilizer includes horizontal symplectic transformations and $z\mapsto z+c(y)$ for any linear $c$. For $u_1\ne0$ use the latter to set $p_1=0$ by subtracting $u_i p_1/u_1$ from each $p_i$. On two horizontal covectors the only symplectic invariant generator is their pairing $[\ ,\ ]$ under the inverse symplectic form. Before the shift this pairing is $C/u_1$, where
$$
 C=u_1[p_2,p_3]+u_2[p_3,p_1]+u_3[p_1,p_2].
$$
Horizontal degree twelve forces a rational function of the $u_i$ times $C^6$. The coefficients of $C$ in the horizontal variables have greatest common divisor one over $\mathbb C[u_1,u_2,u_3]$. The same holds for $C^6$, so polynomiality makes the rational factor polynomial. Its vertical degree is zero and it is constant. But $C^6$ is symmetric in the three scalar labels. Alternation in the two $e_2$ labels forces this constant to vanish. Polynomiality in the original jets extends the vanishing off the rank-four open. This proves the assertion in the integrated quotient, since the first scalar entered linearly.

## The only possible failure of the stable colour projection

Restrict the gauge arguments to $\mathfrak{so}_{16}$ and average with one orthogonal reflection. Through sixteen letters this has a unique expression in formal products of vector traces of skew matrices, with cyclic permutation and signed reversal imposed. Existence follows by orthogonal invariant theory, contracting the two indices at each letter in pairs. Independence follows by [disjoint rotations](../../../type-i/exceptional/three.md#injectivity). Each colour comparison is on ordinary polarized labels before imposing the jet signs, invariant symmetries and total translations. In particular its splitting and its kernel description persist after taking the integrated quotient.

Both the vector action and the gauge bracket substitution act on these formal expressions. The original consistency equation lifts to the formal trace algebra in every component of gauge length at most sixteen. At length seventeen the only possible failure is
$$
 K=d_g\widehat H_0 ,
$$
where the hat means the unique formal lift. This expression vanishes on $\mathfrak{so}_{16}$ because $d_g H_0=0$. We show that it is identically zero.

### Detecting the first orthogonal relation

For seventeen skew matrix labels, the kernel of evaluation in sixteen dimensions is detected by the following family of evaluations in seventeen dimensions. Put three of the labels on the three successive rotations around a triangle of coordinate axes and the other fourteen on seven disjoint doubled rotations, disjoint also from the triangle. Allow all assignments of the labels.

Here is a proof. Before antisymmetrizing the two indices per matrix, let the perfect matchings on 34 labels be an orthonormal basis of the space of formal metric contractions. Its permutation representation is the sum of the Specht modules of shapes with even rows, each once. Indeed it is the multilinear part of the symmetric algebra on a symmetric square. Equivalently the highest weight polynomials on a symmetric matrix are the products of leading principal minors, as seen by triangular reduction on the open where these minors are nonzero. On Gram matrices in dimension sixteen exactly the shape $(2^{17})$ is lost. Every even-row shape of height at most sixteen has a highest polynomial nonzero on a diagonal Gram matrix of rank sixteen. The excluded shape is a determinant of size seventeen. Antisymmetrization in each of the seventeen pairs is a self-adjoint projection and preserves this decomposition.

To compute the projections of matching vectors on the lost summand, twist by the sign of the permutation of the 34 labels. Send a matching with ordered pairs $(i_1,j_1),\ldots,(i_{17},j_{17})$ to
$$
 \operatorname{sgn}(i_1,j_1,\ldots,i_{17},j_{17})
 \prod_{k=1}^{17}\det(v_{i_k},v_{j_k})
$$
on 34 spinors in $\mathbb C^2$. The pair order and orientations do not affect this rule. The image is the full space of multilinear $SL_2$ invariants by the two-dimensional determinant theorem, and this space has shape $(17,17)$ by Schur–Weyl duality. Thus the map identifies the sign twist of the lost summand and kills its complement. The antisymmetrization in each matrix pair becomes symmetrization. Set its two spinors equal and recover their symmetric tensor by polarization. The resulting invariant space is that of seventeen copies of $\operatorname{Sym}^2\mathbb C^2$, the three-dimensional orthogonal representation of $SL_2$ with image $SO_3$.

On these three-dimensional labels the orthogonal invariant theorem with orientation gives products of metrics and alternating determinants. Two determinants reduce to metrics by the Gram identity. At odd length seventeen one determinant and seven metrics therefore span. On squared spinors the metric is a nonzero multiple of $\det(v_i,v_j)^2$ and the alternating determinant a nonzero multiple of $\det(v_i,v_j)\det(v_j,v_k)\det(v_k,v_i)$. These are exactly the projections of matchings with one three-cycle and seven two-cycles. The projections of those matching vectors consequently span the projected lost summand.

In the original matching basis different cycle assignments have disjoint supports after antisymmetrizing each matrix pair. Each nonzero orbit is a trace product up to a nonzero scalar. Evaluation on the indicated disjoint rotations extracts its coefficient, since every closed walk must use one full connected component and there are no unused matrix labels. The reverse triangle carries the sign of reversal of three skew matrices, so it does not cancel the signed trace. Hence vanishing on the stated tests means orthogonality to every one of the spanning projections, proving the detection assertion. This proof also works with vector-space-valued coefficients by testing each linear functional.

### The triangle coefficient

Fix the three labels of the triangle and their scalar jet arguments. Only brackets internal to the triangle are nonzero. Write $M_{ij}=E_{ij}-E_{ji}$ in the matrix units. For $(M_{12},M_{23},M_{31})$ the bracket of consecutive rotations is minus the remaining one in cyclic order. Each term of $K$ therefore evaluates $\widehat H_0$ on two coincident rotation directions up to that common sign. There are also the other fourteen, commuting, gauge labels. In each term there are at most eight orthogonal planes in use. Denote the resulting sum of the three evaluations by
$$
 Q(e_1,e_1;v_1,\ldots,v_{14}),
$$
where $e_1$ is the rotation in the first plane, and the $v_i$ are in the span of $e_2,\ldots,e_8$. The two slots written first retain the scalar bracket and the unbracketed scalar in their respective terms. The signs and the product rule are those of $d_g$ throughout. The notation does not symmetrize the fourteen slots. Each term uses the actual $H_0$ restricted to the eight-plane Cartan in dimension sixteen. In fact the reflection average can be taken by reversing the first plane, which affects exactly two labels. The value is unchanged.

Expand the $v_i$ in the seven coordinate directions. Sign changes of each separate axis in this Cartan are available by the orthogonal averaging. Hence every used direction has even multiplicity. If at most six directions occur, the whole test fits in dimension sixteen, since $3+2\cdot6=15$. It is zero by the gauge equation there. The only remaining coefficients have exactly two occurrences of each of the seven directions. Permutation of the seven axes preserves the coefficient. Thus the remaining data, for fixed scalar labels, are a function of the pairing of fourteen slots, without ordering its seven pairs.

Choose any one pair and put it in direction $e_2$. On the other six pairs use the root directions $e_3\pm e_4,e_5\pm e_6,e_7\pm e_8$ and average over the assignments. The result is zero by the six-current calculation applied to each of the three terms of $Q$. This is valid also on the slot containing a product of two scalar inputs. The integrated identity for arbitrary scalar tests remains zero on that product by the ordinary product rule.

Group the six pairs according to the three two-planes of this change of Cartan basis. On four slots $i,j,k,l$ in one such group place $e_a+e_b$ on the first pair and $e_a-e_b$ on the second. Only terms with two copies of each coordinate axis survive. The result on the pairing function is twice
$$
 (ij\mid kl)-(ik\mid jl)-(il\mid jk).
$$
Indeed both copies of $e_b$ land on the same pair in the first term, and one lands on each pair in each of the two others. Swapping the two directions has no effect. Each grouping of the six pairs into three pairs of pairs occurs with equal multiplicity. The same equation holds for every choice of the distinguished seventh pair. Summing over those choices gives exactly the [invertible seven-pair operator](radial.md), up to a common nonzero factor. Thus every triangle coefficient vanishes. The detection assertion proves $K=0$ in the formal trace algebra.

## Returning to the bulk

Split each formal cyclic trace by Poincaré–Birkhoff–Witt symmetrization in the free Lie algebra of its positive jet letters, as in [the cyclic comparison](current.md#relative-colour-calculation). Project to products in which every trace has cyclic degree two. The projection commutes with substitution of Lie words, hence with $d_g$. It commutes with scalar transport, which acts on the jet labels by a linear substitution with vector-jet coefficients, and with total derivatives. The restriction of $B$ to the rotation algebra is a nonzero multiple of the vector trace, with the coefficient fixed by $B=\operatorname{Tr}_{\rm ad}/30$. Therefore the entire image of $\Phi$ survives this projection, including every gravitational shift.

The projected consistency equation is now exact as a cochain identity at all gauge lengths required here. The full cyclic degree-two sector computes the free closed currents after integration by [the hook and translation arguments](current.md). This calculation uses the formal cyclic sector at all lengths and needs no further evaluation in dimension sixteen. In particular there is both injectivity of the free currents and surjectivity onto the cohomology in this projected equation.

Run the [increasing vector-count induction](heat.md#solving-the-equations-in-the-order-detected-at-the-wall) with this projection of the wall defect. To make explicit why the projected equation suffices, one may perform the needed wall changes inside the formal cyclic algebra. At this order they contribute only the tree gauge differential and the vector variation, which are the formal lifts of the same operations. Alternatively their primitives have at most fifteen gauge slots and can be inserted as metric products of Lie words on $E_8$. In that realization the projection of their variation is exactly the prescribed formal variation. The projected effect of a new bulk vertex is its usual substitution. None of these changes introduces a new seventeen-letter failure: the only zero-vector additions are a gauge boundary or a free-current term, both closed in the formal gauge complex. After the zero-vector projected defect is removed, the one-vector equation again forces the one-vector bulk defect to vanish, including any change due to the new bulk vertex.

At each following vector count the full bulk component is detected in this projected equation. The induction solves the unrestricted bulk equation through determinant order six, with polynomial jets and positive vector orders as before. There is no conclusion here about the unprojected sixth-order wall equation or its effect at higher orders.

## Checks

The [spin calculation](projection.py) gives $625\,992$ invariant tensors on seventeen spin-one labels by two character calculations. The triangle and seven pairs give $91\,891\,800$ spanning tests. The spanning proof above avoids assuming their independence. The same script checks the orientation of the triangle and the shear, content and alternating sign of the cubic used in the Darboux test. The [radial calculation](radial.py) performs the inversion over the rationals. Run `bash replay.sh` here.
