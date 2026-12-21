# Simultaneous removal of the four-plane and puncture components

Use the [scalar lift](lift.md) and the [puncture quotient](../endpoint.md#the-induced-differential-on-the-quotient). At arities eleven and twelve take the intersection of the positive tenfold product image with the subspace of symbols zero on conserving momenta of rank at most four. The strict fourth-order problem reduces to a single arrow on these intersections. Its source dimension is $1\,071\,199$ and its target dimension is at most $4\,174\,824$.

First, at arity eleven the scalar detects the full four-plane restriction. In fact the fifth-direction count forces counts below seven to vanish and at seven leaves only tangent vectors and ordinary forms. For the two higher counts the forward tests use $m=3,1$. Each embeds into the [injective four-position test](ward_twelve.log) by appending independent coordinate momenta, multiplying each original tensor by a fixed nonzero linear form on each extra vector argument and putting the extra response tensors equal to zero. Thus the scalar restriction has rank $223$ on $S^{11}_{35}$ and rank $222$ on the product image. Moreover the restricted differential is injective on these scalars by the [eleven-input minor](eleventh.md). The differential preserves vanishing on the four-plane, since every fused momentum still lies there.

Apply the lift and subtract its differential from the displayed scaling of $R_4$. The new residual vanishes on every four-plane and is closed. Its puncture coefficient on $(\operatorname{tr}M^2)^4$ vanishes as well. To see this, take four nonzero planar hard momenta of zero sum and the same eight normal first form jets as in [the three-normal descent](lift.md#a-nonzero-puncture-contribution). Keep the first three Hamiltonian tests fixed and unbalance only the last by $z$. The same three linear maps replace the fourth Hamiltonian test by the planar form. The five-translation coefficient on this last list is zero. Indeed it is the coefficient of $t^{16}$ on the conserving four-plane list with eight soft momenta, shifted at the last hard slot by $-4t(e^2+e^3)$. Since the planar momenta were arbitrary, the planar response vanishes identically. The polarized normal values $9216$ and zero distinguish the first trace invariant from the second.

By [exactness of the quotient](../endpoint.md#the-induced-differential-on-the-quotient), the remaining puncture coefficient comes from the eleven-input planar line times $(\operatorname{tr}M^2)(\operatorname{tr}M^3)^2$. Take a preimage in the Ward space. Its scalar has zero soft value by the same descent at eleven inputs. Subtract a product with that scalar, using the $222$ columns of [lift.json](lift.json). This keeps the puncture coefficient and makes the entire four-plane restriction zero. Subtract its differential as well. The resulting residual is both a product and zero on all four-planes.

Conversely any Ward primitive of this last residual lies in that same intersection. Its puncture coefficient is zero by injectivity at eleven inputs in the quotient, and its four-plane scalar is zero by injectivity of the restricted differential. Consequently the remaining source has dimension
$$
 1\,071\,421-222=1\,071\,199 .
$$
In the target the differentials of the $222$ product columns have independent four-plane restrictions, giving the upper bound
$$
 4\,175\,046-222=4\,174\,824 .
$$
These are bounds on the spaces of the reduced arrow. Its rank and the exactness of the remaining residual are open.
