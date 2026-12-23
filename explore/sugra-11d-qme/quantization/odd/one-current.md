# The angular current at length seven

At principal weight twenty in degree fifteen, the projection through signed length **seven** is zero on the $s-d=-6$ tangent-conic support. By [the sextic calculation](one-sextic.md) the last profile here is $11123$. It has three quartic slots, a quintic, a sextic, and two quadratic excesses. The incoming map needed on the transverse line comes from $1223$ at length six. It acts on the two quartic directions by the infinitesimal rotation. In this argument these profiles always refer to the [three-normal calculation](one-depth.md), with all mixed coefficients regular.

## Four fields and the cusp

There are no two fields in the smooth and generic nodal fibres. Four fields can occur only at the tangent centre. They occupy both cost-one columns and leave one ordinary quartic. As in the [quartic table](one-marker.md#the-extra-transverse-test), the $E_1=Z_{0,2}$ entries contain all nine parameters. Since $T_1=Y_{0,1}$ is already present, the repeated $E_1$ relations kill every product of two parameters at first order. The remaining maximum $W$ is $4+4-1=7$ before the low excesses, less than ten. There are no five fields.

On the cusp a triple uses one field at each cost, leaving two quartics. Write $E_i=Z_{0,i+1}$ and $T_i=Y_{0,i}$ at the tangent centre, and use [the normalized cusp generators](one-quintic.md#cusp-values) on the cusp. If both higher costs use positive powers, the bare $z$ weight is at most six. The repeated cost-one test allows at most two parameter factors by the [raising-operator bound](one-fourth.md#fibre-tests-for-longer-complexes). The cost-two vertical field $R_*\partial_z$ can impose further equations. We show below how to lift all possible degree-two terms without needing any of those equations. If either higher cost uses a zero-power field, that nonrepeated field kills all parameters. Indeed the possible derivative on a remaining quartic repeats the only cost-one field at the cusp. Thus a single positive power is excluded by the bare bound nine.

For the triple of zero-power fields the two ordinary tests of horizontal degrees $j,k$ require $h=14-j-k$, with $h=10,11,12$ according to the low excesses. Thus $j,k\le3$. Use the nine quartic tests $F_i$ of the table and let $g_i=E_1(F_i)$. The eighth and ninth tests in one-based ordering are the $vw^2,uw^2$ positions times $z$. Drop the latter test on the cusp since $g_9=2c_0$ is invertible there. For any two remaining tests choose a monomial $\alpha$ in $a_0,b_0,c_0$ giving the required $W$ on $\alpha F_i F_j$. It has positive degree since $10\le W\le14$. Use the cochain
$$
                  E_1^*\alpha F_i F_j+T_1^*\Gamma,\qquad
           E_1(\Gamma)=\alpha T_1(F_i F_j).
 \tag{1}
$$
The right side has at least two parameter factors per term. For any chosen pair of them, after scalar rescaling, the primitive is
$$
                g_lg_m F_r
                   \ \longleftarrow\
        (g_l F_m F_r+g_m F_l F_r-g_r F_l F_m)/2 .
 \tag{2}
$$
Wedge (1) with the two higher $E_i^*$ letters. Evaluate at the cusp using $E_1-T_1/(3s)$ and project off $F_9$. By homogeneity it suffices to take $s=1$. The [rational replay](one-current.py) varies the monomial and pair choices and gives the following exact ranks for **each** $W=10,\ldots,14$.
$$
 \begin{array}{c|rr}
            h&\text{dimension}&\text{rank}\\\hline
            10&12&12\\
            11&9&9\\
            12&6&6
 \end{array}
$$
These are genuine regular lifts in the three-field complex.

For the remaining possible cusp triple, the two higher fields are $Z_{1,0},Z_{1,1}$ in cusp coordinates, with only the cost-one field of zero power. The weight bound requires two mixed parameters of weight two, both tests on horizontal linear terms, and $h=10$. On the linear calculation the six mixed parameters and two cusp normal parameters are all active for the cost-one column. At parameter and test degrees $(2,2)$ the quotient is spanned by products of minors as [in the double-active calculation](one-repeat.md#smooth-marked-terms). We lift these terms modulo the repeated-test relations.

Here one can prescribe a product of two mixed coefficients of weight two times two linear-position tests on the cusp. Choose their representatives in $L,P,J$ and the first three quartic tests, which are bases there. Before any factor of $s$ the maximum $W$ of such a monomial with the three field duals is $4+4+4+4-8=8$. In (1) use two mixed factors as part of $\alpha$, the two positive-power duals in the higher slots instead of $E_2^*,E_3^*$, and a normal monomial of the remaining weight. The required exponent of $s$ is at least two, so such a monomial always exists. Select the two specified mixed factors in (2).

The direct rank check is small. At $s=1$ the linear rows of $E_1,T_1$ on $L,P,J$ in order are
$$
 \operatorname{diag}(14/3,11/3,8/3),\qquad
                    \begin{pmatrix}
                          0&-6&-8\\-2&0&0\\0&1&0
                    \end{pmatrix} .
$$
The normalized cusp column is their difference with the second multiplied by $1/3$. Use a basis of two mixed factors and two ordinary tests, symmetric separately, of dimension $6^2=36$. Applying this column to one mixed factor and three ordinary tests gives boundary rank $30$. Applying (1) with the indicated primitive to the $36$ monomials and adjoining the boundary columns gives rank $36$, as checked by [the same replay](one-current.py). Evaluation at $s=1$ is sufficient by homogeneity. Thus the cusp components have regular lifts. The zero-power lifts may be used first and then the degree-two ones. The latter have zero leading value on the zero-power triple because of the two mixed factors. Each kind of lift has zero transverse projection on all-current triples, since its cost-three dual is on a $z$ component and the currents are horizontal on the neutral locus.

## Transverse terms

At the transverse centre the available fields are $T_1,T_2,T_3,T'_3=Y_{1,0}$ and $Z_{1,0}$. After the unit splits there are three occupied fields in degree three. A triple containing the vertical field and $T_3$ has all parameters killed by their first variations. Its bare weight is at most nine. With $T'_3$ in place of $T_3$ the bare maximum is six. The vertical field kills both neutral variables. Again at most two nonneutral factors can remain and they must both be of $z$ weight two, with both ordinary quartics linear horizontally. For these terms take the product of two factors from $L,P$ times tests in the first two positions, with the $T_1^*$ dual. If $F$ denotes this entire scalar expression, use $T_1^*F+E_1^*G$ with $T_1(G)=E_1(F)$. Both $L,P$ are entries of $T_1$. Thus (2) with $T_1$ in place of $E_1$ gives a primitive using the two factors. Wedge with the vertical dual and $(T'_3)^*$. These cycles realize the spanning terms since the corrected transverse current has no $z$ component. The maximum bare $W$ is $16-10=6$, so all requisite powers of $c_0$ are nonnegative. In these lifts replace each $c_0^l$ by $c_0^{l-2}(c_0^2-3a_0)$, possible since $l\ge2$. This leaves the transverse leading term unchanged and gives zero on the cusp, where $c_0^2=3a_0$ and the two mixed factors already use the full possible degree. These lifts have zero projection on the all-current triples.

Project now to the two triples $(T_1,T_2,T_3)$ and $(T_1,T_2,T'_3)$ modulo $I=(a_0,b_0,A,B,L,P)$, as in [the current projection](one-sextic.md#projections-and-ranks). The two remaining quartic tests are taken on the $E_1$ kernel, since the projected fourth-field equation with $E_1$ imposes precisely this condition. At the lowest filtration the $T_2$ column removes every factor in $I$. Its active rows are independent of the vertical rows, and the other two ordinary quartic tests cannot create another cost-one current. Therefore the kernel of this projection after inverting $c_0$ has only the preceding vertical terms, by successive removal of lowest grades.

For the projected calculation use the filtration by $C,J$ over the transverse field. The translation relation is $C r_{uw}+2Jt_u=0$ there. At total degree zero or one in $C,J$ the maximum bare $W$ is $8+2-3=7$. Hence the required homogeneous coefficients contain at least $c_0^2$. The two quartic tests have regular representatives after this scaling. For either test $F$ use $2c_0 F-E_1(F)F_9$ and take their product times $T_1^*$. This is a cycle after wedging with the other two current duals, and has the prescribed value at lowest grade. It remains to remove projected terms with at least two neutral factors.

## An incoming current

Work first on the transverse component after inverting $c_0$, and make the unit splittings. Extend the coefficient field to diagonalize $S_{c_0}=(u+2c_0w)\partial_v-2v\partial_w$ if necessary. Normalize its two nonzero weights on linear terms to $1,-1$. The first-order angular action on the remaining ordinary quartic tests has one pair of weights $j,-j$ in each horizontal degree $j=1,2,3,4$, and one neutral test for $j=1,2,4$. This follows by restriction to the singular axes and the paired cubic position, as in [the quartic test](one-marker.md#the-extra-transverse-test). The two low quadratic groups each have a neutral term, and have nonzero pairs of magnitudes two and one respectively. The frame action is semisimple at this step. We take the invariant projection on the **whole** tensor product, including both low factors.

In that projection the two ordinary tests cannot have rotation weight sum zero. Indeed in the symmetric square of their test space each rotation-invariant term is fixed by the reflection $v\mapsto-v$. There is only one opposite pair of each nonzero magnitude, and all neutral positions are reflection even. The same holds in the symmetric square of the low space. Consequently if the ordinary tests alone are invariant, the simultaneous invariant part of their product with the low tests is reflection even. Its additive number is even, as are those of $c_0,C,J$. But the three currents have odd additive number $3$ or $7$ and the required sum before the frame is $-6$. This excludes that case. Taking the translation quotient preserves this test by semisimplicity at the stated grade.

We give actual source cycles in the length-six profile $1223$, with an ordinary slot in place of the missing cost-one current. The source has two positive letters on this local calculation and the target three. The last cost-three current is unchanged and wedged throughout. Write $\theta_1,\theta_2,\eta$ for the duals of $T_1,T_2,Z_{1,0}$. The three operators on the ordinary slots are denoted by $A_1,A_2,B$ respectively. They act on quartics, quintics, quintics in that order. All base coefficients are fixed on this step. Choose six active quartic tests $u_i$ whose entries $x_i=A_1(u_i)$ generate $I$, and corresponding quintic tests $v_i$ with $A_2(v_i)=x_i$. On the central fibre these are the matching tests with one extra $z$ in the quintic. The two linear variations are identical on these positions. The six angular tests in degrees one through three supply the choices. Their nonzero weights make the linear maps invertible on the six directions. After splitting the reparametrizations the entries vanish modulo $I$ and the same choices extend by an invertible matrix over the completed local ring.

One can arrange
$$
                            y_i=B(v_i)\in I^2.
$$
Indeed the tests can first be chosen in the first two positions corrected by the paired third cubic row, with no constant correction. The [quintic column](one-block.md#top-maps) then gives $y_i\in I(I,C,J)$. The two third positions of horizontal degree four and five are killed by $A_2$ and their $B$ entries generate $(C,J)$ modulo $I$ after inversion of $c_0$. Subtract multiples of them with coefficients in $I$ to obtain the assertion. Quartic tests passive for $A_1$ also extend by using the six active entries. The two nonneutral degree-four tests have matching quintic tests killed by $A_2$ with $B$ entries in $I$.

If at least one test is passive for $A_1$, call it $u$ and mark the other, of nonzero rotation weight, by the corresponding quintic test $v$. Write $B(v)=A_2(v')$ using the six active entries. Then
$$
                        \theta_2 uv+\eta uv'
$$
is a preserving cycle. When both tests are active use instead the following cycle:
$$
 \begin{aligned}
       &\theta_2 (u_i v_j+u_j v_i)+\theta_1 v_i v_j+\eta\, G,\\
       & A_1G=y_i v_j+y_j v_i,\qquad
         A_2G=y_i u_j+y_j u_i .
 \end{aligned}
 \tag{3}
$$
Such a $G$ is obtained by polarizing a symmetric quadratic whose derivative in the direction $x$ is $y_i u_j+y_j u_i$. Equivalently take $G$ bilinear with symmetric coefficient matrix sending $x$ to that coefficient vector. Formula (2) supplies the matrix because $y_i,y_j\in I^2$. Applying the three pairs of operators to (3) gives zero by the two displayed identities and $A_1(u_i v_j+u_j v_i)=A_2(v_iv_j)$. These are cycles before imposing the translation relation.

For the differential increasing length by one retain the component from $1223$ to $11123$. In the list of slots it replaces one cost-two slot by two cost-one slots. On the desired angular triple a cost-two letter cannot be split, since both resulting current letters would be $T_1$. Only a marked ordinary quintic can give the required replacement. In particular a derivative of a base coefficient retaining the marked slot does not contribute. At lowest neutral degree this substitution evaluates the action of $z S_{c_0}$ on a quartic potential. It is multiplication by the nonzero weight of the marked test, up to a common sign and the rotation normalization. In (3) only the $\theta_2$ term contributes and the coefficient is the **sum** of the two rotation weights. This is nonzero by the reflection test. Corrections of the moving field contribute ordinary adjoint boundaries at the centre, as for [the smooth replacement](one-cubic.md#removing-the-last-profile). One may descend these preimages by linear algebra and select the homogeneous torus component.

## From localized cycles to the three normal poles

For this step let $M^j_{\rm src}$ denote the positive cohomology for $1223$ with the two low excesses fixed. It has $\dim \operatorname{supp}M^2_{\rm src}\le1$ even at smaller mixed weights, since the smooth and generic node fibres have only the cost-two vertical field. On the [local cohomology sequence](one-fourth.md#fibre-tests-for-longer-complexes) the localized cycles just constructed give classes in $H^1_{\mathfrak m}(M^2_{\rm src})$ by taking their transverse component and zero cusp component. The only possible outgoing differential is
$$
                 H^1_{\mathfrak m}(M^2_{\rm src})
                            \longrightarrow H^3_{\mathfrak m}(M^1_{\rm src}).
$$
It is linear in the mixed variables when their homogeneous components are taken together. Every product of two mixed variables kills the target. Indeed in a smooth generic fibre only $Y_1$ occurs, with at most one remaining active cost-two slot. Its symmetric relations kill all quadratic products of the mixed coordinates. Their images in the regular $M^1_{\rm src}$ are thus torsion over the three-normal domain, with zero top local cohomology. Consequently multiplying the constructed cycles by any monomial of degree at least two in $C,J$ makes them survive to the positive-degree-zero source on the Laurent row. There is no incoming higher differential to Čech degree one.

Here the comparison respects the incoming current calculation. Before the translation quotient take the complexes with their last translation and append the frame letter. At length increase one a bracket replacing the frame letter by a translation and a positive field would increase length by two. A bracket of two positives cannot give a translation at this increase by cost. The full translation representatives multiplied by the frame letter can therefore be used for the computation. The first increasing operator is a map of the preserving complexes up to the cochain sign, by the square-zero identity. It extends to the Čech complexes by the product rule on every localization. Thus it respects the filtration by Čech degree and acts on the indicated degree-one quotient by the localized calculation on these representatives. The same comparison holds upon taking the frame cokernel. Higher Čech filtration in a lift can change the target only by higher filtration. The surviving terms there come from $H^3_{\mathfrak m}(M^1)$ and are handled separately. In particular one does not need an arbitrary localized cycle in $M^2_{\rm src}$ to survive, only the products just established.

At each successive neutral degree remove the noninvariant part by the frame differential and use the angular substitution on the remaining part. For this purpose the ordinary projected tests themselves are available on the localized cohomology: after inversion the scaled $E_1$-kernel tests above realize every symmetric pair. Thus the frame preimages at lowest degree have lifts. All coefficients in the frame action on this component preserve the neutral filtration. The marked substitution also preserves it on the indicated projection since it does not differentiate the base coefficients there. The fixed $z$ weight bounds this induction. These operations allow the independent cusp and vertical regular lifts to be used whenever needed.

## Smooth contribution

The generic one-field term has $Y_1$ with remaining costs $1113$ and no further active test. The maximum ordinary weight is fourteen, so one quartic has weight at least two. Mark a weight-two quartic if available, otherwise a weight-three quartic. Its corresponding sextic has weight one or two. A retained mark of weight one is below the minimum of every target. A retained mark of weight two in this profile requires three weight-three quartics. If the other sextic in the source also has weight two, use the [equal-source polarization](one-more.md#smooth-terms). In the image of the marked directions the raising operator from bidegree $(2,2)$ to $(3,1)$ is onto by positive weight. Complementary spectator directions are unaltered. All other marked terms use the usual nonzero [quartic coefficient](one-three.md#marked-sources). The earlier excluded generic targets at this length have no cost-three slot of weight at most two. These removals may be made last, since the regular marked sources act from the top Čech filtration and cannot reintroduce the current quotient of Čech degree one. The top local cohomology and frame argument of the preceding lengths then gives the assertion.

Run `python3 -IB one-current.py | cmp - one-current.log` for the two cusp ranks. The incoming current and Čech comparison above are analytical steps.
