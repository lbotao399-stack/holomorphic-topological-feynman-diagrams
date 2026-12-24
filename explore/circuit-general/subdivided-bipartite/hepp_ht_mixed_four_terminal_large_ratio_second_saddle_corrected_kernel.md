# Correction: distant physical maximum fold survives the kernel audit

Replace the common inverse-square-root kernel in the original distant-saddle note with the following correct expression:
F=E_arc ∫_0^1 exp(xi*x*w) Σ_j W_j(z,t,x) (xi*w)^j (1-qx)^(1/2-p_j) dw,
where z=1/b, q=(1+z)t/(1+t), p=(2,2,1,0), and the displayed W_j already contain (1-qx)^p_j. At t=0 all four factors are exactly 1; therefore every degree-40 t=0 Bernstein inequality and phase bracket in the original note remains valid without alteration. These assertions reran successfully.

Uniform perturbation to 0≤t≤10^(-14) is still valid. On that box q<2×10^(-14), |q_t|≤2, |q_z|≤1, |q_zt|≤1, |q_tt|≤4. For all four physical powers, kernel modulus is <2, the first derivatives are <4, and zt and tt derivatives are <32. The original summed bounds on W_j and their derivatives (15000; 16×15000; 300×15000 by the exact normalized rational numerator form) apply unchanged. The product rule then bounds the first t derivative of each tested linear combination in F,D,J, and F_tt, by 5×10^8 uniformly; phase magnitudes are at most 2. Finite-t errors are <5×10^(-6), below the t=0 Bernstein slack >1/2000. The one-inflection proof of exact root counts, uniqueness/transversality and the (280,300), (−.217,−.214) fold brackets thus survives.

The orientation replay uses the corrected tilt derivative at zero, (p_j−1/2)(1+z)x, rather than (1+z)x/2 for every term. It gives the exact strict margin −F_t>1/2 at t=0 on the tightened phase and ratio box, not the previously displayed 10. The corrected replay passes (illustrative minimum .65372897). The t-tail bound preserves the negative sign, hence db_*/dt<0 as previously stated. These corrections apply only to the distant narrow strip; they do not restore any separate broad phase/saddle certificates.


[Corrected exact replay](hepp_ht_mixed_four_terminal_large_ratio_second_saddle_corrected_kernel_replay.py).
