# Removal of the transverse-rank-three cubic open at order seven

Use the [same physical solution through six](../mixed-physical.md#restriction-at-seventh-order). Its degree-$23$, weight-$55$ obstruction has a lift, with support in $f=0$ and common-factor first jets of map rank at most three, whose restriction to the [cubic open](three-chart.md) is zero. This includes both the selected-root test and the gluing class on its overlap. In particular all transverse-rank-three first jets of map rank three meeting a regular pencil of quadrics as in [the incidence calculation](nearby.md) can be excluded from the lifted support. The remaining transverse-rank-three test over this orbit is on the discriminant-zero complement.

## Supports and lower fields

Write $E$ for the full jet space with its absolute differential, $f$ for the constant form and $A$ for its first jet. Denote by $O$ the open obtained by deleting all common-factor pencils of transverse rank at most two and the three-space component. In this open let $X$ be the common-factor orbit of map rank three and transverse rank three, and let $Y$ be the locus of common-factor type of transverse rank exactly three. It is closed in $O$, contains $X$ as a closed subset and $Y-X$ is the mixed map-rank-four orbit. On these supports always include $f=0$. Away from $X$ in $O$ only the map-rank-four pencils contribute. Indeed off the integrable first jets the [quadratic equations contract the Laurent row](../mixed-gluing.md#the-two-restrictions-at-the-mixed-orbit). This also permits imposing the closed common-factor support throughout $O$.

Let $y$ denote the restriction to $O$ of a global lift to common-factor map rank at most three. Such a lift exists by [the two open restrictions](../mixed-physical.md#restriction-at-seventh-order) and the exact sequence of supports. Write $\delta$ for the connecting map from cohomology on $O-X$ in one degree lower to $X$ support. If a class on $O-X$ comes from support in $Y-X$, then $\delta$ can be taken in the nested supports $X\subset Y$. This is naturality of the two support triangles.

Use the [frame coefficients](../frame-insertion.md#projection-to-a-group-degree) $\Delta_i$ for $SL_5$. All frame operations below use group forms on the right. For the odd operations on cohomology we use the graded sign convention so that products obey the left graded Leibniz rule. Concretely on a coefficient of parity $p$ move its odd group generator past its jet factor, multiplying by $(-1)^{p-1}$. The fixed-projection equations below use only equality of a cohomology class up to an overall sign, absorbed in the choice of its lower lift. The operation has square zero for each of the primitive degrees used here, by group multiplication and primitivity. It preserves supports and commutes with restriction. Connecting maps have the common graded sign with odd operations.

From [the projected lower equations](../frame-insertion.md#four-and-six-inputs) one has
$$
       \Delta_7 [R_7]=V_J[B],\qquad \Delta_9[R_7]=0              \tag{1}
$$
in $f$ support, with a closed lower class $[B]$ of degree thirteen at weight $45$. The sign of $B$ incorporates the convention just described. We need the **whole** restriction of $B$ to map rank four to vanish. Its frame-degree-zero term is zero by [the complete lower scalar test](../mixed-physical.md#the-three-tests). The other frame degrees on this open are at least five. Their ambient lower supported degrees are therefore at most eight by [the global frame map](../mixed-frame-image.md#the-order-of-restriction). The puncture at weight $45$ has no group by [the planar comparison](../origin/frame.md) at relative planar weight eighteen. In the ordinary complex through degree eight, the [translation and momentum argument](../origin/toric.md#lower-global-groups-at-weight-fifty-five) applies at $T=9$. With at most four nontranslation inputs the determinant exponent $(9+w)/2$ exceeds the number $w$ of form slots. With at least five such inputs only the five translations survive the transport, giving total degree at least ten. Thus every required lower group vanishes, and the intrinsic frame projection proves the full assertion.

Choose a lift $B_X$ of $[B]|_O$ to $X$ support by exactness. The Hamiltonian variation $V_J$ extends to all the support resolutions and is closed as an odd operation. Therefore
$$
                 \Delta_7 y=V_J B_X+\delta\alpha,\qquad
                       \deg\alpha=15,\quad P=55.                \tag{2}
$$
Here and below a supported lift denotes the cohomology class of a cocycle. At these degrees $\alpha$ can be lifted to $Y-X$ support. Indeed the nondegenerate orbit at weight $55$ has [least degree $T+11=22$](../mixed-gluing.md#fixed-frame-at-a-nondegenerate-pencil). The same lifting assertion will be used at degree thirteen.

## Two closed frame forms

The absolute frame on the entire $Y$ uses the three-square coordinates with arbitrary mixed parameter $l$ and support at $t=0$ in
$$
             A=dz\wedge d(q+lzy+t y^2/2)
$$
before adding the twenty-two normal coordinates. Use the [joint frame comparison](../odd/rank-three.md#taking-the-relative-frame-before-separating-the-translations), retaining the left frame forms for absolute cohomology, as in [the mixed-support construction](../mixed-support.md#a-moving-frame-for-absolute-cochains). The reductive group in this comparison is $K=SO_3\times\mathbb G_m$. Its torus weights are $(1,-1,-2)$ on $x_i,y,z$. The affine-four frame fibres and normal changes in that construction are valid also with $l$ supported or inverted, hence give a common model of the support triangle for $X\subset Y$. In particular closed scalar forms on $G/K$, $G=SL_5$, act by multiplication throughout the triangle with the usual degree signs. These are ordinary de Rham forms on the auxiliary frame. No multiplication of two Laurent distributions is used.

Let $p_i$ denote the degree-$i$ trace power in the defining representation. On the reductive algebra use torus argument $t'$ and rotation eigenvalues $x',0,-x'$. The five eigenvalues are
$$
               t'+x',\ t',\ t'-x',\ -t',\ -2t'.
$$
The restrictions of the first powers needed are
$$
 \begin{aligned}
 p_2&=8(t')^2+2(x')^2,\\
 p_3&=-6(t')^3+6t'(x')^2,\\
 p_4&=20(t')^4+12(t')^2(x')^2+2(x')^4 .
 \end{aligned}
$$
Modulo $p_2$ one has $p_3=-30(t')^3$, so both $p_4,p_5$ lie in the ideal $(p_2,p_3)$ in the invariant polynomial ring $\mathbb C[t',(x')^2]$.

For the connection on $G\to G/K$ let $\Omega$ be its curvature and let $T_i$ be the horizontal trace transgression from the flat Maurer connection to this connection in the defining representation. It satisfies $dT_i=p_i(\Omega)$, up to the common orientation of the transgression chosen here. Indeed one integrates $i$ times the polarized trace of the connection difference and $i-1$ interpolated curvatures over the affine segment, then uses the Bianchi identity. These forms are basic for $K$. Writing $p_i=A_i p_2+B_i p_3$ on its algebra for $i=4,5$ gives closed forms
$$
                       T_i-A_i(\Omega)T_2-B_i(\Omega)T_3 .
$$
The pullbacks to $G$ represent nonzero multiples of the primitive degrees $7,9$. To check this, on $G$ transgress each connection also from the zero connection. The triangle identity, obtained by integrating over the affine two-simplex of connections, changes the displayed expression modulo exact forms to the flat pure-gauge transgression plus the expression using the $K$ connection alone. The latter is exact because the identity $p_i=A_i p_2+B_i p_3$ holds for every $K$ connection, so the corresponding closed transgression combination is closed also for a varying connection on $G\times[0,1]$. Homotopy to the zero $K$ connection gives zero class. In this calculation changes in a coefficient multiplying a pure-gauge transgression are curvature polynomials of positive degree on $G$, hence exact there by transgression. The pure-gauge trace transgression is a nonzero multiple of the usual primitive by the exterior cohomology of $SL_5$. Normalize the closed classes $m_i$ by $\Delta_i m_i=1$ for $i=7,9$ now indexed by their form degree.

We may and do arrange $\Delta_7 m_9=0$. In fact $c=\Delta_7m_9$ has degree two, so replacing $m_9$ by $m_9-m_7 c$ preserves its degree-nine normalization and has the required property. The operation and its correction use classes of the homogeneous space itself, by the left group action on the frame. These multiplications have principal weight zero. The compensated scalings on the frame are right actions through the connected normalizer torus and act trivially on its cohomology. Write $M_i$ for multiplication by $m_i$ on the supported complexes in cohomology. With the signs above,
$$
       \Delta_i M_i+M_i\Delta_i=1\quad(i=7,9),\qquad
                        \Delta_7 M_9+M_9\Delta_7=0 .             \tag{3}
$$
To see the derivation rule directly, the exterior algebra of the acting group has no product of lower positive degrees in any of $5,7,9$, so the coefficient of each of these generators is a graded derivation.

On the [chosen-root frame and its overlap](three-chart.md#the-root-cover), these forms act as pure multiplication by the corresponding group primitive in the intrinsic projection. Indeed the chosen frames refine the previous adapted frames by fixing the torus and shear parameters. The pullback of an ordinary frame form along $G/K_0\to G/K$ is still an ordinary frame form. The two comparisons agree by using their product resolution, or just by the map forgetting the extra choice of normalized frame. The relative-frame comparison on its affine fibres contracts the redundant coordinates. Under forgetting joint basicness the pullback gives precisely the above class on $G$. This argument applies also to the corrected $m_9$ because its degree-two correction factor pulls back trivially to group cohomology. In particular either multiplication has zero fixed-frame projection.

## Changing the supported lift

In (2) take $\alpha$ with the indicated further support. The first change is
$$
              y_1=y-M_7\delta\alpha .
$$
This is the restriction of a permissible change in the **global** lift. Indeed multiplication commutes up to sign with $\delta$ on the joint support triangle, so the change is the boundary of a class on the mixed rank-four orbit. Forget the extra support there and extend it by zero on the invertible three-space part of the complement of the global support. These two parts are disjoint closed components on the integrable locus of that complement. Equivalently take the two complementary opens deleting each such component in turn. Their intersection is acyclic by the off-integrable contraction, as in [the physical placement](../mixed-physical.md#restriction-at-seventh-order). The global boundary gives exactly the indicated change upon restricting to $O$.

By (2) and (3) the new lift obeys
$$
              \Delta_7 y_1=(1-M_7\Delta_7)V_J B_X .
$$
Next (1) gives $\Delta_9 y_1=\delta\alpha'$ with $\deg\alpha'=13$, $P=55$. Lift it to the mixed rank-four support as above. Set
$$
                  y_2=y_1-M_9\delta\alpha' .
$$
This change is global by the same argument. Using $\Delta_9^2=0$ and (3) gives
$$
 \Delta_9y_2=0,\qquad
 \Delta_7y_2=(1-M_9\Delta_9)(1-M_7\Delta_7)V_JB_X.              \tag{4}
$$
No physical vertex has been changed.

Restrict to the chosen-root chart. The fixed-frame term of the right side of (4) is just the fixed-frame term of $V_J B_X$. To compute it one may complete at a fixed adapted frame, with the affine parameter $a$ and all positive-weight jet coefficients retained as in [the polynomial computation](three-chart.md#a-polynomial-fixed-frame-computation). The group projection and restriction commute with $V_J$ by the [varied-vertex identity](../frame-insertion.md#projection-to-a-group-degree). For a direct model of the zero group term, use the ordinary support complex completed in the frame-tangent deviations, before discarding the ordinary de Rham pairs. Its cohomology is the fixed-frame calculation by that contraction. Substitution of the group identity with zero group forms gives exactly this restriction. The variation is continuous for this completion, acts on the support coordinates by the quotient rule and differentiates a formal coordinate at most once. No invariance of the gauge slice under $V_J$ is needed. The degree-thirteen lower class restricts to zero there by (5) of [the chart calculation](three-chart.md#frame-degrees-and-the-overlap). Its image under the variation is therefore zero as well.

The only possible single-chart component of $y_2$ has degree seven in the frame and is detected by this test on $\Delta_7 y_2$. Hence the restriction of $y_2$ to the chosen-root chart is zero. The overlap quotient is detected by $\Delta_9$ by [the same calculation](three-chart.md#frame-degrees-and-the-overlap). Its value is zero by (4). This proves zero on the whole open (1) of that calculation, with all the gluing terms accounted for.

Finally one can pass to a global lift excluding this open by exactness of supports. The open is a relatively open part of the remaining common-factor support since transverse rank three is maximal there, and the condition on the restriction of $H$ to $K$ is open along that orbit. This does not eliminate the discriminant-zero part, or the smaller transverse ranks.
