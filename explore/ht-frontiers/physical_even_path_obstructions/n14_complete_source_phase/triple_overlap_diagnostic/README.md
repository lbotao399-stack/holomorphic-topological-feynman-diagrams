# Triple-crossing diagnostic for the current directed boxes

Use the three frozen pure-source coefficient boxes and the independent directed Newton0,1,2 fixed-(ξ,g)=(1000,1) scalar anchors. The common normalization is 10^28 r^(−7)Q(r,rz,0). For r=1 multiply the stripped raw-source box by 10^28(5/2)_7. The anchor interval at r is the directed interval of −10^28 r^(−7) Σ_(k=0)^(r−1) binom(r−1,k)N_k, with N_k the certified Newton coefficient of F=−Q. The local vector at candidate raw (x,g) is V_j=E(x/r+X_r/g)^j with X_r=Σ_(2r)U_i/r; let A be the corresponding fixed scalar anchor vector.

At x=133/10, g=279/1000 the current boxes, even conditioned on each independent scalar anchor, allow a common zero. To check this, take the exact anchor midpoint a independently for each r and eliminate c_7 by writing the root evaluation as
  (V_7/A_7)a + Σ_(j=0)^6 (V_j−V_7 A_j/A_7)c_j.
The minimum and maximum over the remaining independent boxes strictly straddle zero; move by exact convex interpolation from the minimizing to the maximizing vertex and reconstruct c_7 from the anchor equation. The resulting three rational vectors lie strictly inside every original coefficient interval, satisfy each corresponding exact scalar anchor, and vanish at the same nominated raw (x,g). These are admissible box fixtures, not actual graph coefficients. In particular their c7 values need not agree across loop counts.

At this common point the residual interval widths after scalar-anchor elimination are dominated by c5 and c6. Their separate width contributions are approximately (5.209e6,3.892e6) for r=1, (1.168e5,2.747e5) for r=2, and (1.784e4,6.986e4) for r=3 in the common normalized coefficient units. Those account for about 97.0%, 99.994%, and 99.36% of the residual interval widths, respectively. This is a deterministic coefficient-interval budget, not a covariance or uncertainty model.

The actual shared relations c7(r)=c7 and c6(r)=L6+S6/r were not imposed on this witness. The three resulting example vectors need not satisfy them. The exact 83,521-entry anchor closures verify original numerator algebra; independent directed scalar contraction radii are not a joint cancellation bound on the five/six-channel combinations. This diagnostic therefore identifies the information still missing for exclusion, not evidence that the actual physical branches coincide.

Replay using existing three-loop-comparison inputs and the bundled exact directed scalar receipts:
```
python ../three_loop_order/coefficients10.py ../../n12_complete_source_phase/pure_lambda_small_certificate.json > n10_box.json
python check_anchored_witness.py n10_box.json ../../n12_complete_source_phase/receipts/coefficient_box.json ../coefficient_box.json N0.json N1.json N2.json
```
The generated rational fixture was independently reconstructed byte for byte. Printed decimal coefficient budgets are informational, not inputs to the exact zero tests.
