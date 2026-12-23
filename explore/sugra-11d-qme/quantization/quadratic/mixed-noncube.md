# Frame terms on the full noncube locus

Keep the [mixed support](cone.md) in all columns. Let $U$ be the locus of noncube binary cubics, and put
$$
 V=\{I\ne0\}\cup\{J\ne0\},\qquad Z=U-V=\{c=d=0,\ b\ne0\}.
$$
These are the [binary invariants](mixed-simple.md) of $P_3=ay^3+by^2t+cyt^2+dt^3$. In fact for $d\ne0$ the common vanishing of $I,J$ is equivalent to being a cube. We may work on the two integrable normal equations as in the [affine comparison](mixed-two.md#intrinsic-cubic-and-choice-of-frame).

Use the [single supported lift](mixed-pair.md) of the [cone equations](cone.md#the-complex-of-equations) with the following two properties on the mixed orbit.

* $\Delta_9(A+\epsilon B)$ is exact as an absolute pair.
* $\Delta_5(A+\epsilon B)$ has a relative representative as a pair.

Here the differential on pairs is $Q+\epsilon V_J$ modulo $\epsilon^2$. The [puncture correction](mixed-pair.md#two-primitives-before-restricting-the-first-jet) makes the two insertions compatible with the extra support.

For such a lift the weight-$55$ absolute obstruction $[P]$ on $U$ is in the scalar summand in the sense below. The complete remaining test is one image in
$$
 \frac{H^{23}_Z(U,\mathcal S)_{55}}
      {\delta H^{22}(V,\mathcal S)_{55}} .                          \tag{1}
$$
Here $\mathcal S$ is the relative complex with just $e_3$ adjoined, $Qe_3=p_2$, and $\delta$ is the boundary for $Z$ in $U$. In particular no product of the higher frame generators remains, even with the extra support at $Z$.

## The torus curvature on the three pieces

Use the [common Cartan presentation](mixed-cone.md#closed-generators-common-to-both-restrictions) with torus curvature $s$ and traces $p_i$. Before adjoining the two closed generators of degrees seven and nine, the absolute complex is $\mathcal S[e_5]$ with $Qe_5=p_3$. We claim that the inclusion of $\mathcal S$ is injective on cohomology of $U$ in every degree.

In the Cartan model multiplication by $s$ is null-homotopic on the two affine charts and their intersection. Indeed for $L=I,J$ respectively the Cartan differential of $QL/L$ is $-w_L s$, where the torus weight $w_L$ is $-12,-18$ respectively. Use the ordinary differential in this logarithmic form. Both functions are rotation invariant and the ratios are invariant also under the reflection. The same assertion holds with support on $Z$ using $L=b$ of weight two. Here use the [formal slice at $Z$](mixed-simple.md#two-additional-supported-coefficients) before fixing the torus. The coefficient $b$ is a rotation-invariant unit there. Its infinitesimal shear change is allowed in $Qb$. The insertion in the Cartan differential uses just the reductive group. A semi-invariant lift to the formal normal coordinates can be chosen by the weight decomposition. All these identities act on Laurent classes by multiplication with regular forms.

For any class on $V$ its multiple by $s$ comes from the intersection by the exact sequence of the cover. Hence $s^2$ acts by zero on $V$. For a class on $U$ its multiple by $s^2$ therefore comes from support on $Z$, so $s^3$ acts by zero on $U$. The connecting maps commute with this even multiplier. On $\mathcal S$ multiplication by $p_2$ is already null-homotopic by multiplication with $e_3$. Thus
$$
              p_3=3s p_2-120s^3
$$
acts by zero on $H^\bullet(U,\mathcal S)$. This is exactly the possible kernel of inclusion, by the sequence projecting $\mathcal S[e_5]$ to the coefficient of $e_5$. The same argument gives injectivity over $V$ and with support on $Z$.

## Two frame insertions

With group forms ordered on the right the primitive operations anticommute on invariant cochains, by exterior contraction with the two invariant cycles. They commute with each differential in the cone and kill basic cochains. The first hypothesis gives $[\Delta_9P]=0$ as in the [support calculation](mixed-cone.md#adjusting-the-boundary-in-the-support-sequence). The second gives $[\Delta_7\Delta_5P]=0$. Indeed applying $\Delta_7$ to the relative pair representative gives zero. Subtract the full differential of the resulting pair primitive in the operated cone equation, keeping the induced third coefficient. Its $Q$ image is $\Delta_7\Delta_5P$.

First omit the closed ninth generator using $[\Delta_9 P]=0$. Then $\Delta_7$ reads the coefficient of the corrected seventh generator in $H^{16}(U,\mathcal S[e_5])$, up to its nonzero pure group coefficient. On this coefficient $\Delta_5$ reads its $e_5$ term followed by scalar inclusion, by the [transgression identity](regular/cube.md#detection-by-group-insertions). The preceding injectivity in degree eleven and the double insertion now remove the product of degrees five and seven.

The remaining coefficient of the seventh generator lies in $H^{16}(U,\mathcal S)_{55}=0$. In fact on the two affine charts the scalar cohomology has [even parity](mixed-two.md#the-absolute-obstruction), whereas $16-11$ is odd. On their intersection the possible degree-fifteen term fails the [fourth-root condition](mixed-sign.md), since $7\cdot11-5(15-16)=82$. Thus it vanishes on $V$. With support on $Z$ the [five passive poles](mixed-simple.md#two-additional-supported-coefficients) again give odd relative parity and surjectivity of the rotation curvature square. The scalar parity is again even, so degree sixteen with this support is also zero.

## The fifth generator and the scalar test

Restrict the relative pair of the second hypothesis to $V$. Its degrees are $T+6$ at $T=7,9$. Both relative groups on each affine chart vanish by odd relative parity, so the pair comes from degrees $T+5$ on the intersection. The inclusion in the absolute pair there factors through the scalar pair with only $e_3$ adjoined, using its varied transgression. The scalar groups in degrees $T+5$ vanish by even parity. These statements for pairs follow by filtering by $\epsilon$. Therefore the absolute pair class is zero on $V$, and the operated third equation gives $[\Delta_5 P]=0$ there.

After the preceding removals the $e_5$ coefficient is in $H^{18}(U,\mathcal S)_{55}$. It restricts to zero on $V$ by scalar injectivity there. Its possible source with support on $Z$ has odd parity $18-11$ and hence vanishes. The obstruction on $U$ therefore comes from a unique scalar class in degree 23.

The scalar class vanishes locally on both charts of $V$ by the [affine result](mixed-simple.md#affine-comparison-on-1) and scalar injectivity. The intersection has zero scalar group in degree 22 by parity. Thus this class vanishes on $V$ and the support sequence gives exactly (1). The denominator uses the full intersection group in degree 21 modulo restrictions from the two charts, since both chart groups in degree 22 vanish. This last scalar image is not determined by the frame insertions.
