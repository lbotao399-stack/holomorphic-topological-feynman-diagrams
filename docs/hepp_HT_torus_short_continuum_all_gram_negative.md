# All positive-definite Grams: strict negative finite short-circle continuum term

Keep the finite ρ⁴ coefficient normalization. For every SPD Q, a=(1,1), b=(0,1), let A_Q=q(a)+2q(b), B_Q=q(a−b), both strictly positive. With J=s+m², J_±=s+(m±1)² and R=s²/(J⁴J_-J_+), the continuum part of the finite coefficient is exactly
−π Σ_{m≥1}m² ∫₀∞ R [ B_Q/J + (A_Q/2)(1/J_-+1/J_+) ] ds.
It is strictly negative for every shape, not only for equal axes. In particular, the *full* finite coefficient is uniformly negative on an open SPD neighborhood of the square: the independent lattice functional L[h_Q] is continuous by its absolutely convergent stencil and at Q=I equals 1/2. Choose a neighborhood where L[h_Q]≥1/4 and det Q≥1/4; the negative continuum then gives a uniform full coefficient ≤−1/16. The explicit radius of that neighborhood is not claimed.

Derivation. Change variables x=Q^{1/2}w, with Jacobian canceled by √det Q in the physical normalization. The angular first moment (d·w)⟨w,a⟩ is zero and (d·w)⟨w,b⟩ is −s/2 with s=|x|², since d·a=0 and d·b=−1. With A=⟨w,a⟩_Q, B=⟨w,b⟩_Q, the normalized angular average of (d·w)(A+B)(A²+B²) is −[q(a)+3q(b)+2⟨a,b⟩_Q]s²/8 by the three fourth-moment pairings. Using these in f_{m,2}, the raw radial numerator is
−A_Q s + [q(a)+3q(b)+2⟨a,b⟩_Q] s²/J.
Divided by J⁴J_-J_+, it equals −(A_Q/2)R′ − R[B_Q/J + (A_Q/2)(1/J_-+1/J_+)], because q(a)+3q(b)+2⟨a,b⟩_Q−2A_Q=−q(a−b). The total derivative has zero endpoints including m=1; the remaining integrals are absolutely summable as in the square proof. Thus the continuum coefficient is in fact a linear function of Q with exactly two positive universal scalar weights. The separate lattice correction can vary in shape, so no global sign for the full finite coefficient without its control is inferred.
