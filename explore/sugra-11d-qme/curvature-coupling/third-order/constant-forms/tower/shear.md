# The unrestricted two-sided groups at seven starting inputs

In the notation of [uniform descent](../uniform.md) we have
$$
 H^{-2}(\mathcal T(A_9))_{\Delta^{-3/2}}^{\mathfrak S_9}
 =
 H^{-7}(\mathcal T(A_{14}))_{\Delta^{-4}}^{\mathfrak S_{14}}=0 .
$$
This completes the vanishing theorem there for **every** starting arity $N\ge7$, integral $D\ge2$ and step $s\ge0$. These two positions behave differently for [symbols vanishing on insertion of constant vectors](translation_seven.md#both-exceptional-horizontal-groups-have-dimension-one), where each group has dimension one.

The point is that an invariant representative specializes at a decomposable auxiliary form to a chain fixed by the whole stabilizer. We show that such a chain, if closed for the specialized constant-form action and of positive length, always has zero class.

## A shear obstruction at a decomposable form

Use the [ordinary polynomial tests](README.md#1-the-finite-chain-replacement), including translations. Choose linear coordinates $p,q,r_1,r_2,r_3$ with volume in this order and set $x=dp\wedge dq$. On a divergence-free vector $X$ and a closed two-form $F$ write the two parts of $L_x$ as
$$
 L_x X=\beta\,d\iota_X x,\qquad L_x F=\alpha\,(x\wedge F)^\sharp .
$$
The constants $\alpha,\beta$ allow either sign convention and the nonzero coupling. The sharp means contraction with the volume to recover the given four-form. Use the graded-symmetric test algebra with vectors odd and forms even. The homology for $L_x$ is the exterior algebra on planar Hamiltonian fields
$$
 X_f=f_q\partial_p-f_p\partial_q,\qquad f\in \mathbb C[p,q]/\mathbb C ,
$$
by the [single-letter calculation](README.md#the-chain-differential-at-fixed-decomposable-form). These displayed vector fields give actual representatives.

Three commuting linear vector fields $p\partial_{r_i}$ fix $x$ and preserve the volume. Let $S_i$ be their Lie derivatives on all tests. Extend the algebra by three exterior variables $\theta_i$ placed on the left. Then
$$
 \mathcal L=L_x+\sum_i\theta_i S_i
$$
is an odd differential because $L_x$ commutes with each shear and the shears commute. For $i,j,k$ cyclic in $1,2,3$ put
$$
 a_i=\frac12(r_j\,dr_k-r_k\,dr_j),\qquad
 F_i=-d(f_q a_i),
$$
$$
 V_k=r_k p f_{qq}\,\partial_p
       -r_k(2f_q+p f_{pq})\,\partial_q
       +\tfrac12 r_k^2 f_{qq}\,\partial_{r_k}.
$$
The vector has zero divergence. Extend the following linear rule multiplicatively from Hamiltonian fields:
$$
 B(X_f)=X_f+\frac1\alpha\sum_i\theta_i F_i+
                 \frac1{\alpha\beta}\sum_{(i,j,k)\ {\rm cyclic}}\theta_i\theta_j V_k .
$$
It respects exterior relations because the images have odd total parity. Directly,
$$
 \mathcal L B(X_f)=\frac{3}{\alpha\beta}\theta_1\theta_2\theta_3 X_{p^2 f_q}.
 \tag{1}
$$

Indeed, $S_i X_f=-f_q\partial_{r_i}=(x\wedge F_i)^\sharp$. The minus from passing $L_x$ through one exterior variable cancels this term. For a cyclic triple,
$$
 S_i a_j-S_j a_i=r_k\,dp-p\,dr_k,\qquad
 S_i F_j-S_j F_i=d(f_q(p\,dr_k-r_k\,dp)).
$$
The one-form inside this last derivative differs from $-\iota_{V_k}x$ by $d(p r_k f_q)$. This cancels degree two. Finally $S_k V_k$ has zero transverse part and equals $X_{p^2 f_q}$ for each $k$. These three terms all have the same exterior sign. In a product the signs of differentiating past preceding odd factors cancel those of moving the three exterior variables to the left. Thus (1) acts on exterior words by summing the replacement $X_f\mapsto X_{p^2 f_q}$ over their letters with ordinary derivation signs.

## Independence of the lifts

Suppose $c$ is a positive-length $L_x$-cycle fixed by the three shears. Then $\mathcal L c=0$. Let $u$ be its planar homology representative. Subtract $B(u)$ and a total boundary so the difference has exterior degree at least one. Its differential is concentrated in degree three by (1). Hence each degree-one coefficient is $L_x$-closed. Subtract its planar representative lifted by $B$ with the exterior factor attached, and a total boundary, to remove degree one. The lifted correction is a total cycle since the right side of (1) already has exterior degree three. Repeat at degree two. The resulting difference has degree three, so its differential can only be $L_x$-exact there. Consequently the ordinary derivation induced by $p^2\partial_q$ kills $u$, as its result is already planar and represents itself in homology.

If $c$ is fixed by the entire stabilizer, interchange $(p,q)$ with $(q,-p)$ to deduce that the derivation induced by $q^2\partial_p$ kills $u$ too. No nonzero finite positive-length exterior word sum has both properties. Indeed take the greatest homogeneous polynomial degree $m$ occurring in a nonzero sum. The part of the first derivation with an output of degree $m+1$ replaces each degree-$m$ monomial containing $q$ by a nonzero multiple of a **distinct** degree-$(m+1)$ monomial. The new letter and the remaining wedge recover the original word uniquely. Thus every degree-$m$ letter must be $p^m$. The other derivation excludes this letter as well. This proves the claimed vanishing at the decomposable form.

## Detection of the two candidate classes

For completeness take the dual negative calculation at fixed length $\ell=9$ or $14$. In the notation of [the chain theorem](README.md#1-the-finite-chain-replacement), the auxiliary power is $\ell-8$ and the total degree is eight. A horizontal class has a polynomial representative $\lambda(x)$ in the joint translation kernel with $L_x\lambda=0$. Choose it special-linear invariant by reductivity. Evaluation at the displayed $x$ is fixed by its stabilizer. The preceding calculation makes its class in ordinary $L_x$ homology zero.

This evaluation detects either candidate. As in the [fixed-length argument](seven.md#an-injection-in-degree-seven), first restrict to the puncture **before** restoring translations. Origin support would have degree $\ell+c$ with $c\ge0$, impossible at eight. Restoring translations there is the same bounded exterior Koszul comparison as over the affine space. The leading local differential contracts the five exterior generators by the quadrics $v=*(x\wedge x)/2$, and the next is $L_x$ on the rank-two orbit. The [borderline calculation](eight.md#3-the-second-exception-cannot-lead-a-cycle) applies to both lengths following the support argument just given. The only possible term at degree eight has base degree zero and exterior degree zero, by the [planar degree bound](README.md#degree-bound). Its coefficient map is restriction to $v=0$ and ordinary $L_x$ homology. All later local differentials increase exterior degree, and an invariant section on this orbit is detected at one point. Thus the vanishing just proved rules out both candidates.

The [symbolic check](shear.py) verifies (1) on an arbitrary function of $p,q$ and checks the induced derivation on both top words. The [receipt](shear.json) records every nonzero replacement in those words.

~~~sh
python3 -B shear.py | cmp - shear.json
~~~
