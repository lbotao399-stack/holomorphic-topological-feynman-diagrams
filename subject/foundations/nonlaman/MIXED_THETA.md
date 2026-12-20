# A coupled theta amplitude with mixed fixed terminals

The heat, position and source conventions are those of [NONLAMAN.md](NONLAMAN.md) and [COUPLED_K23.md](COUPLED_K23.md).

## Mixed terminals of theta: first nonzero term

Orient (x,V),(V,r),(U,V),(U,r),(x,w),(w,U), with x=(z,u) and r=0 fixed, U,V,w integrated in that order in holomorphic and real fibre lists. This is census fifth-row pair 24. The amplitude is divisible by λ_w since the scalar held-time x–w–U path coefficient is proportional to λ_w. For R>0,

    [λ_w] A = −π^(3/2) u\bar z²/(64R⁵).

Collapse x→w→U at held scale. Write x_i=(w_i,v_i) for U,V, A_2=u\bar w_2−\bar z v_2 and A_12=v_1\bar w_2−v_2\bar w_1. The held ratio integral at this source order is 1 and path coefficient is −λ_w(u−v_1)/2. In the four direct angular rows the first two depend only on differentials at V. Their V minor is A_2/2; the other U minor is −A_12/2. Changing columns from V_h,V_r,U_h,U_r to U_h,V_h,U_r,V_r supplies a minus, leaving +A_2 A_12/4. Moving the four times to the front has six transpositions; holomorphic w crosses two old real coordinates. Therefore the scalar before Gaussian integration is −λ_w (u−v_1)A_2 A_12/8.

Use the L,B,p,S of the coupled K2,3 note with inverse scale a_1 from the collapsed path, a_2,b_1,b_2,c from the direct edges. The initial scale weight is a_1^(−1/2)(a_2 b_1 b_2 c)^(1/2). With centered coordinates (W_i,V_i), A_12=p_1 A_2−p_2 A_1+V_1\bar W_2−V_2\bar W_1. The terms with lone antiholomorphic factors or odd real Gaussian moments vanish. The expectation of (u−v_1)A_2 A_12 is
    u\bar z²(1−p_1)(p_1 B_22−p_2 B_12)/2 = u\bar z²(1−p_1)a_1 det(B)/2.
After including a_1, reflection a_i↔b_i fixes the positive measure and maps p_1→1−p_1, so 1−p_1 is replaced by 1/2. The coefficient is −u\bar z² I/32, where
    I=∫(a_1a_2b_1b_2 c)^(1/2)(det L)^(−5/2)e^(−SR²) da_1da_2db_1db_2dc.

The earlier projective substitution gives I=Γ(5/2)R^(−5)∫ W√h ω(1−ω) Q_0^(−5/2). Integrate ω by differentiating the elementary M_0 in its quadratic coefficient, and use h=y² and the angle half-sum a and half-difference b. The a integration is
    ∫_b^(π−b) (sin² a−sin² b)/sin³(a) da
      =(2−sin² b)log cot(b/2)−cos b.
Hence I=(8/3)Γ(5/2)R^(−5) times the double integral
    ∫_0¹ dxdy y² [(2−x²)arctanh√(1−x²)−√(1−x²)]/[1−(1−y²)x²]².
The bracket is nonnegative by the preceding a integral. Its x^(2k) moments are 2π binom(2k,k)/[4^k(2k+1)(2k+3)] by integration by parts. With the inverse-square geometric series and ∫ y²(1−y²)^k dy=Y_(k+1)/[2(k+1)], this gives
    Σ 2π(k+1)/[(2k+1)²(2k+3)²] = π/4.
The identity follows by telescoping odd inverse squares. Consequently I=π^(3/2)/(2R⁵) and the displayed coefficient follows. This proves convergence after the joint Gaussian step, not absolute integrability in any arbitrarily reordered position integral. The prefactor and beta-series sum are exact.

## Replay

Run `node subject/foundations/nonlaman/check_mixed_theta.js`. The replay checks the four-row orientation determinant and telescoping coefficient; the joint Gaussian derivation above is the proof of the integral identity.
