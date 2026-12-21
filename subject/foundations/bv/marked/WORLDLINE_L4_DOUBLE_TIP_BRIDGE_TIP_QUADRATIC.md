# Double-tip bridge: exact tip quadratic and reduced full tensor problem

Use the same H=T=1 four-loop graph and orientations as the double-tip-bridge audit. Write q=x−w, p=(x+w−y)/2 and A=z_a−(z_x+z_w)/2, B=z_b−(z_x+z_w)/2. Two exact independent core-quadratic entries are now
     
    Λ(AB z_y²) = −4i π^(19/2)(3π²−20)/315,
    Λ(AB z_q²) = −4i π^(19/2)/21.
     
The first follows from the positive master evaluation, and the second is derived below. Combined with the separately proved cubic-arm relation Λ[AB(A²+B²)]=(1/2)Λ(AB z_q²), the tensor has only one unresolved component, Λ(AB z_p²). The reflection constraints continue to kill all other quartic monomials outside these sectors.

## Tip witness: Wick with an inserted z_q²

The same bivalent reduction gives (iπ²)² times the angular-decorated diamond core with factor u_q²/|q|². Use Gaussian mixture notation from the y-quadratic audit: at unit y, mean q=κy, real scalar q variance σ=(α+β)/D, D=1+2t(α+β), κ=δ/D, A_q=α/D, B_q=−β/D, c=2tαβ/D. The linear form is ℓ(v)=(u_y bar z_v−bar z_y u_v)/2, with ℓ·u=−bar z_y/2 and ℓ·z=u_y. For f(q)=u_q² z_q², exact joint Gaussian integration by parts gives
     
    E[ℓ(x)ℓ(w)f] = c (bar z_y²/4) E f + A_q B_q E[(ℓ·∇)^2 f] .
     
Here E f=κ² z_y²(κ²u_y²+σ), and the directional second derivative is 2(ℓ·u)² z_q²+8(ℓ·u)(ℓ·z)u_q z_q+2(ℓ·z)²u_q². After averaging over unit hub directions and extracting the same base angular factor 2/15 and αβ/D² as for the y² test, the scalar bracket is
     
    κ²(D−2) +(2/7)t D κ⁴ −5σ .
     
For example the three κ² terms in the directional second derivative average to 4/15−8/15+6/15=2/15, and its σ term averages to 2σ/3. This tracks both the sign and the factor five. The additional core polynomial z_q² grows quadratically rather than remaining bounded in the individual tips. The compact Ward cutoff estimates still suffice: with one differentiated tip cut the raw two-edge shell is O(R^−1) before the quadratic weight, O(R) after it, and the derivative alone would give O(1). The apparent boundary term cancels by phase: at large x with y,w fixed the test z_q² has leading z_x², the angular factor u_q²/|q|² has phase zero, and the raw short-pair coefficient with cutoff derivative, when extracting its internal anti/top top, has at least charge +1 after multiplying z_x² (one internal bar slot must be supplied, as in the cubic-arm estimate). Thus its endpoint degree-zero Taylor term integrates to zero. Subtracting that leading term gains O(R^−1). For the hub-differentiated term with both extracted arms, after Gaussian covariance projection the representations below are absolutely summable; ordinary raw absolute bounds with the quadratic test give a logarithm for one large tip, so the same leading common-phase subtraction on each large-tip chart is used before interchanging. In the fixed-y region the opposite tip may also be large: split dyadically by the larger tip. When comparable, the two extracted determinants give product gains and the raw weighted tail scales O(R^−2) jointly; when disparate, the expansion of the larger-tip angular factor is uniform in the ratio, and the gained powers are summable with the opposite determinant estimate. This defines exactly the same compact-exhaustion coefficient. The Gaussian integral of the subtracted low Taylor term is zero by the same phase symmetry.

## Compact sum and exact answer

Use X=s₀v, Y=s₀(1−v), t=s₀τ as in the y² case and put K=λ(1−λ)/v+μ(1−μ)/(1−v), z=τK/(1+τK), Br=zδ²/K. Then κ²=K Br(1−z)²/z and σ=K(1−z)/(2s₀). After s₀ integration the common K cancels the K^−1 Jacobian from dτ and the bracket becomes
     
    (Br/z)(1−z)(2z−1)/(1+Br)²
    +(4/7)(Br²/z)(1−z)²/(1+Br)³
    −(5/2)(1−z)/(1+Br).
     
The residual v density is now [v(1−v)]^−1/2, rather than the y² master's √[v(1−v)]/M. Set ν=(1−v)λ+vμ and r=|λ−μ|√[v(1−v)/(ν(1−ν))]. The dλdμ Jacobian then gives √[ν(1−ν)]/[v(1−v)] and factor two by exchange. At fixed r,ν the allowed v interval in logit coordinates has length −4 log r (ratio of endpoint odds r^−4). Integrating ν gives π/8, leaving −π log r. Set z=1−s² so Br=(1−s²)r²/(1−r²) and W=r²s². The signed master is
     
    J_q = 2π∫₀¹∫₀¹ (−log r)(1−r²)
        [ r²s⁶(1−2s²)/(1−W)²
         +(4/7)r⁴s⁸(1−s²)/(1−W)³
         −(5/2)s⁶/(1−W)] ds dr .
     
The compact series for each of the three displayed terms is absolutely summable after integrating the r,s weights. Let M_k=(2k+1)^−2−(2k+3)^−2 be the r integral of (−log r)(1−r²)r^(2k). After expanding and shifting indices, the coefficient of M_k in J_q/(2π) is
     
    k[1/(2k+5)−2/(2k+7)]
      +(2/7)k(k−1)[1/(2k+5)−1/(2k+7)]
      −(5/2)/(2k+7) = −5/14 .
     
(The expressions with k=0 and k=1 correctly incorporate the truncated starts.) Thus the sum telescopes immediately: Σ M_k=1 and J_q=−5π/7. The common prefactor before the signed master is +i 4π^(17/2)/15 in the declared orientation, so the stated Λ(AB z_q²) follows. No weighted mark sums or unrelated graph families are implied.
### Gaussian-mixture interchange detail for the nonabsolute single-tip tail

Use the larger-tip split with a radial cutoff in `|x|` on the region |x|>C(1+|w|+|y|), and symmetrically for w; the transition and comparable region have ordinary absolute convergence. At fixed Schwinger times, subtract the angular integral of the degree-zero endpoint term in this x-tail. Hold the determinant ℓ(x) itself fixed in this subtraction. In the remaining x-dependent Gaussian factors set y,w=0 and replace u_q² z_q² by u_x² z_x²; the resulting product is radial in x except for ℓ(x)u_x²z_x², whose common holomorphic phase is nonzero termwise, so its angular integral vanishes for every fixed time tuple. Subtraction leaves one power (|y|+|w|)/|x|: differentiate the two separated x radials and the bounded q-angular factor in their endpoint shifts. The same bound holds after integrating the absolute time-dependent derivatives, since derivatives of a positive Gaussian times its Schwinger density obey the conormal bounds upon absolute time integration, and the Laplace derivative of u_q² exp(−t|q|²) has integral O(1/|q|). Differentiating the polynomial z_q² has the expected degree loss as well. The remaining w determinant-arm absolute majorants with zero or one power of |w| are finite. Thus Fubini applies to the subtracted tails. At each fixed positive time tuple the removed angular integral is zero, and the full Gaussian moment is valid; taking the time integrals gives exactly the signed Schwinger master above. Cutoff derivative versions use the same phase counting before the one-order endpoint subtraction. This details why the calculation is not an exchange of two divergent unprojected integrals.
