# Exactly two positive scaled roots for every λ>1/3

This completes the positive-phase Bessel **layer** census for all finite λ≥0: one simple positive scaled root for 0≤λ≤1/3 and two for λ>1/3. The established local uniform C¹ limit transfers each simple scaled root to a distinct simple positive actual root for every fixed λ>0 and sufficiently small h. It does not exclude additional actual zeros outside the compact X scale or assert a total finite-h count.

Divide the Bessel expression by K_0(Y/2)>0 and use T+Sr from the subcritical proof, with 0<r<1 and 0<dr/dY≤r/(2Y). Rescale p=λ/(1+λ), y=Y/(1+λ), and divide by (1+λ)^2. Thus p∈[1/4,1),
`T_hat=(1−4p)/2+(7p−1)y+2p y²−4p y³`,
`S_hat=(1−p)(6p−1)/2+p² y−2p(1−p)y²`.
The same derivative bound becomes 0<dr/dy≤r/(2y).

**Early interval 0<y≤1/4.** Concavity of S_hat and its nonnegative endpoint values give S_hat≥0: its value at 1/4 is `[(1−p)(23p−4)+2p²]/8>0`. Also T_hat′≥7p−1≥3/4, while S_hat′≥p(2p−1)≥−1/8. The quotient strictly increases, since S_hat r′≥0 and S_hat′r≥−1/8. Its limit at y=0 is (1−4p)/2, negative for p>1/4 (r→0), and at 1/4 it is strictly positive because T_hat(1/4)=(4−3p)/16>0. There is exactly one simple early zero for λ>1/3 and none there at equality.

**Middle interval 1/4≤y≤1.** Both T_hat and T_hat+S_hat are concave in y. They are positive at both endpoints: at 1/4 this follows from the early signs, while at 1 their values are 3p−1/2 and (9/2)p−1 respectively. The quotient is a convex combination of these positive functions throughout.

**Late interval y≥1.** T_hat′≤−1−p; its derivative is decreasing there. If S_hat≤0, the derivative contribution of S_hat r is ≤max(S_hat′,0)≤p², still giving strictly negative total derivative. If S_hat>0 it is at most r[S_hat′+S_hat/(2y)], whose bracket equals
`(1−p)(6p−1)/(4y)+(3/2)p²−5p(1−p)y`
and is bounded above by `(1−p)(6p−1)/4+(3/2)p²`; the difference from 1+p is (5−3p)/4>0. Thus the total derivative is strictly negative even if the bound on the bracket is positive. The quotient tends to −∞ by the cubic leading term in T_hat; the S term grows at most quadratically. Consequently exactly one simple late zero exists for all λ≥1/3.

The standalone symbolic replay checks the rescalings and algebraic endpoint and derivative identities. Antecedents: the exact Bessel layer proof and tilted Gamma derivative bounds in the all-subcritical proof.
