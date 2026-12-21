# Exact double-tip-bridge four-loop witness

Use the four-loop graph, forms and edge order of the double-tip-bridge audit. For A=z_a−(z_x+z_w)/2, B=z_b−(z_x+z_w)/2 the previously proved positive master for the witness AB z_y² is evaluated here:
     
    Λ(AB z_y²) = −4i π^(19/2) (3π²−20) / 315 .
     
No change of phase convention is made: the reference audit fixed Λ=−i(4π^(17/2)/15)J, J positive.

Starting exact master:
     
    J=2π∫₀¹ dr/(1+r)² ∫₀¹ dz (1−z)^(3/2)
        [ (4/3)/(1+Br)² + (16/21) Br/(1+Br)³ ],
    Br = z r²/(1−r²).
     
Set z=1−s². Since 1+Br=(1−r²s²)/(1−r²), the common (1−r²)² cancels the old angular denominator (1+r)² to (1−r)². Thus the compact rational two-dimensional master is
     
    J=4π∫₀¹∫₀¹ (1−r)²s⁴
           [ (4/3)/(1−r²s²)² + (16/21) r²(1−s²)/(1−r²s²)³ ] ds dr.
     
Both terms have nonnegative series, so Tonelli supplies the termwise integration and no cancellation at the corner is required. The first term, after removing 4π, contributes
     
    (4/3) Σ_(n≥0) [(2n+1)(2n+3)(2n+5)]^(−1)=1/9,
     
using the r beta moment 2/[(2n+1)(2n+2)(2n+3)] and telescoping the remaining three factors. The second contributes
     
    (16/21) Σ_(n≥0) (n+1)/[(2n+3)(2n+5)²(2n+7)] .
     
For x=2n+5 its summand is (8/21)(x−3)/[(x−2)x²(x+2)]. The exact partial fractions inside the factor 8/21 are
     
    −1/[16(x−2)] −1/(4x) +3/(4x²) +5/[16(x+2)].
     
The linear poles telescope after summing to −1/12. The double pole contributes (3/4)(π²/8−1−1/9)=3π²/32−5/6. Therefore the second term is π²/28−22/63, and altogether
     
    J=4π(π²/28−5/21)=π(3π²−20)/21 .
     
This evaluates the specific nonzero witness, not yet the other allowed quartic sectors. The arithmetic is a distinct positive rational square integral with an explicit double pole, rather than an invocation of the earlier same-edge cross-arm master. No externally weighted graph sums are inferred.