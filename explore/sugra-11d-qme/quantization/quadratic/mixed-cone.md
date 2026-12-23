# Removing the ninth frame coefficient before taking the two cubic charts

For the [seventh-order equations](cone.md#the-complex-of-equations) one can choose the common supported lift on the mixed orbit so that its absolute obstruction has zero degree-nine frame coefficient **on the whole orbit**, with all jets. On the union of the two cubic charts the only remaining obstruction is a Čech class in the degree-five summand. In particular this removes the product of all three generators as well as the individual degree-nine and degree-seven terms on the overlap.

## A square-zero insertion

Use the [operation](../frame-insertion.md#projection-to-a-group-degree) $\Delta_9$ with the group differentials on the right. Realize the functional by an invariant degree-nine Lie algebra cycle. One obtains such a cycle by averaging any cycle dual to the primitive. Inserting this exterior nine-vector twice gives zero on cochains since its exterior square is zero. Thus
$$
                         \Delta_9^2=0 .
$$
Use the total insertion if an auxiliary frame resolution is present. In fact the invariant chain operation is contraction by this same cycle for the diagonal action. Cartan's identity gives the chain identity since the Lie chain boundary is zero and the argument is invariant. In right order the chain operation commutes with the differential. In an augmented localization the same insertion acts on all the charts, or equivalently on the [equivariant affine resolutions](../hessian-transgression.md#an-equivariant-model-on-the-open) with the vertical de Rham complex included. Products of resolutions compare restrictions by pullback. The operation kills basic cochains and has values in absolute cochains. The varied linear insertion identity gives the same properties for $D=Q+\epsilon V_J+\epsilon^2 V_K$.

Keep the first two quotient inputs $A+\epsilon B$ modulo $\epsilon^2$. Applying $\Delta_9$ gives a map to the absolute pair with differential $Q+\epsilon V_J$. Its two output degrees on a degree-zero cocycle are $9,11$ at $T=7,9$, respectively. Before restricting the first jet this pair is exact with constant-form support. Indeed both absolute groups vanish by [the low-degree argument](regular/bianchi.md#transfer-and-the-fifth-input) and [the degree-eleven calculation](cone.md#removing-the-first-two-columns-together). Use any absolute pair primitive. Its own $\Delta_9$ is closed, in degrees $-1,1$, and exact with the same support. Ordinary cochains vanish at negative degree and in degree one at weight $45$ by the linear action. The preceding puncture degrees $-2,0$ are absent at these respective weights by [the planar formula](../origin/frame.md). These two arguments use the filtration by $\epsilon$, so the second component includes the change induced by the first.

## Adjusting the boundary in the support sequence

Let $O$ retain the two higher transverse ranks as in [the regular frame](regular/puncture.md). Enlarge it by adjoining the mixed map-rank-three orbit, still deleting the three-space component and lower map ranks. Use the same three-weight cone as in [the common lift](cone.md). Represent a class supported on the added orbit by a cocycle on the larger open together with a primitive of its restriction to $O$. Such a primitive exists for the common choice through six.

On $O$ subtract the restriction of the absolute pair primitive just constructed from $\Delta_9$ of the first two entries of this cone primitive. The difference is a closed absolute pair in degrees $8,10$. Its own $\Delta_9$ is exact by the preceding calculation. We show that the difference can be removed by changing the primitive on $O$ by a **closed cone element of degree minus one**.

The absolute comparison on $O$ with the regular frame is an isomorphism in degrees at most $T+10$. Both punctured terms in [the two triangles](regular/puncture.md#the-punctured-term-at-its-least-degree) start at $T+11$ by the [nondegenerate calculation](../mixed-gluing.md#fixed-frame-at-a-nondegenerate-pencil). The same comparison in the degrees used here holds for absolute pairs by filtering in the two weights. In detail, for a pair at degrees $d,d+2$ one uses the isomorphisms at $d-1,d,d+1$ in the first column and at $d+2$ in the second, or the equivalent sequence with the connecting map from $d$ into $d+3$ in the second. At the endpoint $d=T+10$ one needs only injectivity at the next degree in the second column. This follows from the same two triangles since the lower puncture vanishes one degree earlier and the upper punctured restriction at the least degree is injective.

On this frame the [corrected ninth generator](cone.md#removing-the-first-two-columns-together) is closed also for the absolute pair. Its insertion gives the nonzero pure group primitive coefficient, and insertion on the remaining coefficient complex is zero on cohomology. This is the [triangle formula](regular/cube.md#detection-by-group-insertions) for the varied connection. Consequently every pair in the kernel of insertion is the insertion of a closed absolute pair nine degrees higher, by multiplication with the corrected ninth generator and division by its primitive coefficient. The required higher degrees here are $17,19$, both $T+10$. Transfer back to $O$.

Finally every such closed absolute pair gives a cone cocycle on $O$. Lift the pair as an absolute series $Y$ with third entry zero and take $P$ to be the coefficient of $\epsilon^2$ in $DY$. Then $QP=0$ by $D^2=0$, and $(\pi Y,P)$ is the required cocycle by [the cone differential](cone.md#the-complex-of-equations). Subtract it with the sign of the difference above. This leaves the original class on the larger open unchanged. For the new supported lift, insertion on the first two entries is exact as an absolute pair **with mixed support**. Indeed the absolute primitive on the larger open now agrees with the operated primitive on $O$ modulo an absolute pair boundary. This is precisely the relative cocycle criterion in the support triangle.

Apply $\Delta_9$ to all three quotient entries of the new supported lift. Subtract $D$ of the absolute pair primitive, extended with last entry zero. Only the third entry remains and its $Q$ image is $\Delta_9P$. Hence
$$
                 [\Delta_9P]=0
$$
with the mixed support, prior to choosing a cubic chart. No seventh interaction has been used.

## Closed generators common to both restrictions

In the [mixed frame](../../curvature-coupling/fourth-order/pencils/TWO-MIXED.md#the-orbit) keep the reductive group before either cubic normalization. Its connected part consists of the rotations and the determinant-one torus. Use the [moving-frame comparison](../mixed-support.md#a-moving-frame-for-absolute-cochains) with the seven unipotent directions. The fibre of adapted frames modulo the reductive part is affine seven-space by the displayed stabilizer. The formal normal contraction and the invariant Cartan comparison work before restricting to either cubic chart, with finite invariants for the simultaneous reflection. For the restriction in higher jets one may pull back the augmented resolutions to this same adapted frame. The support is on the first-jet orbit, so formal substitutions normal to the orbit truncate individually on the Laurent classes.

Write $s$ for the torus curvature in the character of weight one and $w,-w$ for the two rotation eigenvalues. The ambient curvature has eigenvalues
$$
                      s+w,\ s-w,\ 4s,\ -4s,\ -2s .
$$
Let $p_j$ be the trace of its $j$th power and $Qe_{2j-1}=p_j$ as in [the Cartan presentation](regular/frame.md#a-cartan-presentation). Expansion gives
$$
\begin{aligned}
 p_2&=38s^2+2w^2,& p_3&=3s p_2-120s^3,\\
 p_4&=(p_2/2-32s^2/5)p_2-(128/15)s p_3,\\
 p_5&=(5s p_2/2-100s^3)p_2-(80/3)s^2p_3 .
\end{aligned}
$$
Subtract the corresponding combinations of $e_3,e_5$ from $e_7,e_9$. This gives two closed exterior generators on the entire mixed frame. The changes are triangular and the other differential has neither generator. Thus the splitting commutes with restriction and the connecting map. In the Cartan model these operations are on the ambient algebra acting on supported coefficients. No product of two Laurent classes is needed. By the same primitive insertion formula, $\Delta_9$ detects exactly the summands containing the corrected ninth generator. The equation proved above removes them.

On each affine chart one can use the torus gauge of [the binary derivative calculation](mixed-simple.md#affine-comparison-on-1), leaving only finite torus isotropy. In the Cartan presentation its curvature can be set to zero using the normalized nonzero semi-invariant and its logarithmic differential. This is a contractible pair also on the intersection. More explicitly, for a semi-invariant $L$ of weight $-36$, $QL/L$ has contraction $-36$ and ordinary differential zero. The Cartan differential therefore gives a nonzero constant times $s$. Eliminating this connection and $s$ identifies the corrected generators with the trace generators corrected just by the rotation as in [the affine result](mixed-two.md#the-absolute-obstruction).

The mixed obstruction is zero separately on the two charts $I\ne0$ and $J\ne0$. On their union it therefore comes from ordinary degree $22=T+11$ on the intersection, modulo restrictions from the two charts. In that degree only odd subsets of $5,7,9$ occur by [the scalar parity](mixed-two.md#the-absolute-obstruction). After the ninth generator has been removed, the single degree-seven term is zero by [the fourth-root character](mixed-sign.md). This leaves the coefficient of $e_5$ in ordinary degree $17$. Equivalently, project the complex with just $e_3,e_5$ to its $e_5$ coefficient. The kernel on the intersection in degree $22$ has zero cohomology by the same parity. On each chart projection in that degree is onto on cohomology since $p_3=0$ in the torus gauge. Thus the remaining test is exactly the cokernel of the two restrictions on that coefficient. The common supported lift off the union still requires this last test.
