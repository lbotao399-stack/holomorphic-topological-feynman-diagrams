# The full finite short-circle square coefficient is strictly negative

At Q=I, put J=s+m², J_±=s+(m±1)². The complete coefficient of ρ⁴ in D_I(ρ) is the absolutely convergent single-radial-link sum
−1/4 − π Σ_{m≥1} m² ∫₀∞ [s²/(J⁴J_-J_+)] [1/J + 2/J_- + 2/J_+] ds.
In particular it is strictly smaller than −1/4. No numerical estimates or torus aspect assumptions enter this square result.

Proof. In the finite coefficient note the numerators are expressed using d=(1,−1), a=(1,1), b=(0,1), and A=w·a, B=w·b. At q=I and s=|w|², angular averaging gives
⟨(d·w)(2B+A)⟩=−s,
⟨(d·w)(A+B)⟩=−s/2,
⟨(d·w)(A+B)(A²+B²)⟩=−7s²/8.
The last follows by the two-dimensional fourth angular moment s²/8 times the sum of all three pairings: total −3+0−4. Therefore the continuum coefficient is π times the sum over m of m²∫ [−4s+7s²/J]/(J⁴J_-J_+) ds. Put R=s²/(J⁴J_-J_+). Its derivative gives the exact identity
[−4s+7s²/J]/(J⁴J_-J_+) = −2 R′ − R[1/J+2/J_-+2/J_+].
R vanishes at both endpoints even for m=1 (there J_-=s, so R is O(s) at zero), and the remaining integral is strictly negative term by term. All summands are absolutely summable: at m≥2 rescale s by m² and use J_±≍J for O(m⁻⁶) per circle mode, and m=1 is locally integrable after cancellation and decays at infinity. Add the independent square-cell lattice contribution −1/4 established by rhombic reflection symmetry. This is the finite order-ρ⁴ normalized directed bulk coefficient, not a gauge anomaly statement.
