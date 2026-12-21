# At mean two the wheel is negative at all outer shapes through imbalance 2/5

For the actual H2 projection S_+⊗A_−, split total 2, short rim pinned 1, set p=2+h,q=2−h. The fully middle- and split-integrated stripped kernel is **strictly negative at every positive outer-rate pair t,c whenever |h|<=2/5**. This widens the direct raw sign certificate |h|<=1/8 by using exact split integration by parts, not by extending signs of unchecked raw coefficient rows.

## Reflection-compatible exact null correction

It suffices to prove h∈[0,2/5], since the actual physical reflection takes (h,t,c) to (−h,c,t), with both source/channel signs accounted for. Use the full exact integer-cleared even split numerator J from the mean-two proof and P=T(y)T(−y), u=y², with denominator U^6 P^7>0. For any polynomial S in u and the rates use the exact null numerator
    L(S)=P[(1−4u)S+2u(1−u)S_u]−12u(1−u)P_u S.
With split weight w(u)=u^(-1/2)(1−u)^(1/2), the exact identity is w(u)L(S)/P^7 = 2 d/du [u^(1/2)(1−u)^(3/2) S/P^6]. Both endpoints of the primitive vanish.

Use 24 candidate corrections based on
    S_(m,e,k)=[t^k c^17+(-1)^e t^17 c^k] h^e u^m.
For k=0 take m=0,1,2,3; for k=1 take m=0,1; for each take e=0,1,2,3. This combines the fused swap with outer swap, not separate h-evenness, and the k=1 terms give room for mixed outer monomial compensation. The exact integer coefficient vector is embedded in the standalone replay, in increasing k,m,e order. It was proposed computationally and rounded, then rechecked exactly; numerical optimization is not part of the proof or replay.

## Exact sign verification

Form J+L(S) with the stated linear combination. Keep positive ordinary outer monomials t,c (using t,c/t rate coordinates when evaluating as a polynomial), convert split u to degree-13 Bernstein, and convert the remaining imbalance coefficients to exact Bernstein over [0,2/5]. All mixed coefficients are nonpositive, and each of the 14 split Bernstein indices has its untouched t^0 c^0 strict witness over the full closed interval. Consequently the corrected numerator is strictly negative pointwise for all positive outer rates and u∈[0,1]. Undoing the exact zero-integral correction proves the stated integrated sign, and reflection covers negative h.

This is restricted to the fixed mean, split total and projected source/channel, not the total graph integral.

Exact replay: ht-contact-H2-wheel-mean-two-all-outer-negative-through-two-fifths-imbalance-replay-2026-12-21.py.

The exact standalone replay completed successfully: 5544 outer/split rows, 199584 mixed rational Bernstein coefficient checks, and all 14 strict untouched split-basis witnesses.
