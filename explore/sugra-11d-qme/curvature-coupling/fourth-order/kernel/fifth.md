# Fifth order and the shear term in the next length

Use the [kernel complex and its notation](README.md). Here $T=7$, $m=14$, $5T=35$. We prove $H^{14}(K)=H^{15}(K)=0$. The result concerns the relative tenfold comparison. The additional punctured difference in the [absolute support sequence](../support/README.md#supported-lifts) is a separate issue.

## Normal sections

Only lengths 15 and 16 require discussion beyond the uniform proof. At length 14 the shift $-1$ sections give the planar length five and normal degree nine. At length 13 they give length four with the same normal degree. At length 15 the degree-zero sections still all survive at shift $-1$, since the outgoing shift zero has only degree-zero sections. At length 16 the same absence of positive sheaf degrees in shift zero holds by [direct branching](branches.log).

By the [planar calculation at weight fourteen](../../../further-twist/coherence/planar.md#exterior-chains), relative cohomology in that weight occurs only at degree nine. With the two translations, the positive balanced complex at weight sixteen is thus exact at lengths five, six and eight. The dimensions at lengths six through nine are $24,27,9,0$. The rank out of length five is seven, that out of length six is $24-7=17$ and that out of length seven is nine. Consequently $H^{14}(K)=0$ by evaluation at degree zero. For any cycle at length 15 one can subtract a length-14 boundary to make its degree-zero evaluation vanish. It remains to show that the resulting possible higher-sheaf component cannot be closed.

## The two extra positions

In the notation $(n,r,u,c,a')$ of [the fixed-length calculation](README.md#fixed-length-calculation-at-shift-minus-one), the only extra entry at shifted degree $-1$ in length 15 and its insertion target at length 16 are
$$
 (3,13,6,6,3)\longrightarrow (3,13,7,6,2).
$$
Both have dimension two. The additional length-16 term $(4,13,6,6,3)$ has higher sheaf degree than the indicated target and does not enter this test. Use the [affine incidence model](../support/refinement.md#the-term-lowering-sheaf-degree) with the fiber form filtration. The first length differential lowers this filtration by at most one. Its part lowering degree is insertion of the shear block $Y$ into the exterior shear coordinate $\epsilon$, with the common curvature convention of that proof.

The identical [trace calculation](../support/refinement.md#trace-extension-detects-the-insertion) now uses planar highest weight nine. In the full normal matrix module its multiplicities at
$$
 (u,c,a')=(6,6,3),(6,5,3),(5,6,4),(7,6,2),(7,5,2)
$$
are $1,0,0,0,0$ by [branches.py](branches.py). The planar multiplicity at three slots is two. The trace connecting map composed with insertion is multiplication by $(6+3)/3=3$ on the traceful source, up to sign. Thus the insertion is an isomorphism between these two entries on the sheaf page.

## Passing through the incoming arrows

Write $d_0$ here for the fixed-length differential on the incidence model and $d_1$ for the component increasing length by one. Their anticommutator is zero. Write $d_r^{\rm sh}$ for a higher differential of the fiber form filtration at **fixed length**.

There is no outgoing higher arrow from the indicated entries. By [the shift minus two lists](branches.log), the only possible incoming differentials to the two entries are
$$
\begin{aligned}
 d_3^{\rm sh}&:\ (7,16,0,8,0)\longrightarrow(3,13,6,6,3)
 &&\text{at length 15},\\
 d_2^{\rm sh}&:\ (8,16,0,8,0)\longrightarrow(3,13,7,6,2)
 &&\text{at length 16}.
\end{aligned}
$$
The full domain at length 15 survives to the third page because there is no sheaf degree two in shift $-1$ there.

In fact the second incoming image is contained in the insertion of the first incoming image. Represent a class of the first domain by $x$ such that $d_0 x$ starts in fiber degree three. Then
$$
 d_0(d_1x)=-d_1(d_0x)
$$
starts in fiber degree two. On the right its degree-two class is minus insertion of $d_3^{\rm sh}[x]$. On the left it computes $d_2^{\rm sh}$ on the degree-zero section of $d_1x$.

These degree-zero sections exhaust the second domain. To check the assertion even for $x$ that do not survive the third page, evaluate on the fixed planar point and the normal block with shear zero, $\lambda=\lambda_0$ and vertical forms zero in the incidence model. This is a restriction of complexes. The planar translations and positive Hamiltonians preserve the constant plane and the purely normal linear forms. The latter have derivative only in normal directions, their mutual wedge vanishes and their wedge with the constant plane gives a discarded linear field. The curvature is then in the Levi algebra and fixes $\lambda_0$. Thus even the fiber-degree-one coefficient of $x$ makes zero contribution to the degree-zero evaluation of $d_1x$. The evaluation is precisely the planar fusion on the leading section, modulo planar transport. In both domains the normal degree is eight and the planar map from length seven to eight is onto. This proves the required containment without assuming that every possible $d_3^{\rm sh}$ vanishes.

Conversely the same identity sends each first incoming image by insertion into the second incoming image. The isomorphism on the sheaf page therefore stays injective after the incoming quotients. A cycle at length 15 with zero degree-zero section must have zero sheaf-degree-three component as well. This proves the asserted vanishing.
