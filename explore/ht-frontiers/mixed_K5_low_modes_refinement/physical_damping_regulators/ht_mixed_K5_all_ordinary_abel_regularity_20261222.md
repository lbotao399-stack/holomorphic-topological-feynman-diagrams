# Abel regularity and exact collision-log coefficients for actual ordinary traces

For either actual all-ordinary chart let a_j be its normalized J/4
physical mode with k=j−1, and set
 F(t)=Σ_(j≥1) a_j exp(−jt), t≥0.
This is the Abel damping of the angular trace, equivalently replace
−log(1−n) by −log(1−e^(−t)n) in the shape integral with its fixed
site measure. It is not a displacement of the external physical
anchors. At t=0 it equals the fixed normalized real period.

Let C=3π^(5/2)/224 and m=−14/11 for 3333333333, or m=−28/33
for 3243333342. The verified all-order direct mode expansion gives
 a_j = 4C j^-5 + 4C m j^-7 + O(j^-9).
Consequently the exact decomposition is
 F(t)=4C Li_5(e^-t)+4C m Li_7(e^-t)+G(t),
where G and its first seven derivatives converge absolutely and
uniformly on the entire real closed t≥0. This follows by the
Weierstrass criterion on Σ j^r O(j^-9), r≤7. The decomposition is
also analytic for Re t>0. The finite low indices merely alter G.

For a positive integer p≥2, the (p−1)th derivative of Li_p(e^-t)
is (−1)^(p−1) Li_1(e^-t); here both p are odd, so the sign is +.
Li_1(e^-t)=−log(1−e^-t)=log(1/t)−log[(1−e^-t)/t].
The second logarithm is analytic at zero. Integrating p−1 times
shows that the entire nonanalytic term of this polylog germ is
t^(p−1) log(1/t)/(p−1)!, with analytic residual near zero.
Thus the first two nonanalytic terms of F are exactly
 (C/6) t⁴ log(1/t) + (C m/180) t⁶ log(1/t),
modulo a C^7 germ on the closed positive side. In particular F
is C³ at zero but is not C⁴; F''''(t)=4C log(1/t)+O(1).
There is no t⁵ log term. For the actual difference between the
neighbor and center, the common Li_5 term cancels exactly:
it is C⁵ but not C⁶, with leading nonanalytic term
 (7C/2970) t⁶ log(1/t),
since m_neighbor−m_center=14/33. This sign is positive and agrees
with the modewise positive difference. These claims concern the
actual normalized fixed-site angular carriers, not arithmetic
evaluation of their finite t=0 constants.
