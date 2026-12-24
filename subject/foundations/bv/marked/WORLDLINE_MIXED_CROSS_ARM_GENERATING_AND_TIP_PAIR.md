# Cross-arm generating function and a changed six-loop angular master

## Exact generating function for hub-pair family

Use the oriented witness periods P_m for the cross-arm graph extended by m pairs of short hub arms, with L=4+2m. Write
     
    P_m = (−1)^(m+1) i π^(19/2+4m) a_m.
     
The evaluated family gives
     
    a_m=A/(2m+3)+B/(2m+5)+C/(2m+7),
    A=3/2−π²/16,  B=1/3−π²/8,  C=−11/6+3π²/16,  A+B+C=0.
     
Indeed putting x=2m+3, the numerator over x(x+2)(x+4) is (20/3−π²/2)x+12−π²/2. Equivalently, a_m is the strict positive Hausdorff moment
     
    a_m=∫₀¹ r^(2m+2)(1−r²)(A−Cr²)dr.
     
The affine factor A−Cr² is positive on [0,1] because A>0 and A−C=10/3−π²/4>0. As a consequence all finite differences have strictly alternating signs, and the normalized coefficients decrease with exact asymptotic a_m∼(5/3−π²/8)m^−2.

For G(t)=Σ a_m t^m one has both the Stieltjes-type representation
     
    G(t)=∫₀¹ r²(1−r²)(A−Cr²)/(1−tr²)dr
     
and the elementary function formula, with h(t)=atanh(√t)/√t,
     
    G(t)= A[h(t)−1]/t + B[h(t)−1−t/3]/t² + C[h(t)−1−t/3−t²/5]/t³.
     
The apparent singularities at 0 are removable. The integral gives continuation on C minus [1,∞); the Taylor radius is precisely 1. At t=1 the finite value is A/3−C/5=13/15−7π²/120, and the leading nonanalytic term is +(5/3−π²/8)(1−t)log(1−t), since the log coefficient vanishes simply at 1. For the raw oriented periods, ΣP_m s^m=−iπ^(19/2)G(−π⁴s), radius π^−4 with nearest singularity at −π^−4. No symmetry factors are inserted; this is a generating function for this labeled family, not a full perturbation series.

After the common π normalization the periods are precisely of rational plus ζ(2) type: a_m has a strictly positive rational part and a strictly negative rational coefficient of π²=6ζ(2), for every m. Thus neither coordinate vanishes, and no odd zeta is needed. More structurally, the rational coefficient ratio varies with m, so the span of all a_m over Q is exactly Q+Qζ(2), using irrationality of π². This does not address transcendence or irrationality of any odd zeta.

## Six-loop edge extension at the tips rather than the hubs

Retain the original four-loop cross-arm graph, but add two two-edge paths between x and w, in addition to the original b path. The graph has V=8,E=13,L=6, with one extra cross-tip internal coordinate per added path. Put the two extra arm blocks and their directed edge pairs after the already ordered blocks and edges; use the centered z of each internal x-to-w path in the witness. Their pair contribution is (2π)²(u_q/|q|)², where q=x−w. Thus the earlier u_q z_q/|q| changes to u_q³ z_q/|q|³, not to a hub angular factor. The same uniform arm and core estimates apply, since the extra angular factor is bounded. The phase changes by − from the two additional real blocks, with the two added arm determinant signs canceling and four extra primitive signs multiplying to plus; thus the six-loop phase is +i. The matched short-arm swaps and hub/tip symmetries can still be used (there are now three x-to-w arms, so the tip swap still has odd edge character). The claim here concerns the displayed centered witness.

For completeness the changed master is exact. In the preceding Schwinger tilt write σ=(α+β)/D for the scalar q variance, κy its mean, A_q=α/D, B_q=−β/D, c=2tαβ/D, and ℓ(p)=(u_y bar z_p−bar z_y u_p)/2. For f(q)=u_q³ z_q, joint Gaussian integration by parts gives
     
    E[ℓ(x)ℓ(w) f(q)]
       = c(ell·ell) E f(q) + A_q B_q E[(ell·∇)^2 f(q)].
     
This identity follows by twice integrating by parts in the centered Gaussian variables; the means in ℓ(x),ℓ(w) vanish. With ell·u=−bar z_y/2 and ell·z=u_y, the second derivative is (3/2)bar z_y² u_q z_q−3bar z_y u_y u_q². Taking the q moments, multiplying external u_y z_y, and averaging hub direction while extracting the original base angular 2/15 gives the bracket
     
    3σ + 3κ²/7 + 6tDκ²σ/7 + 2tDκ⁴/21
     
after αβ/D² is factored. For example the hub ratios E[u_y⁴|z_y|²]/E[u_y²|z_y|²]=3/7 and E[u_y⁴|z_y|⁴]/E[u_y²|z_y|²]=4/21 at |y|=1. Replacing 1/|q| by 1/|q|³ adds factor 2t in the Laplace density (the gamma ratio is two). In the previous inverse-time scale coordinates this gives scale bracket 3z+(6/7)s_0 B+(4/21)s_0² B²(1−z), with common inverse scale s_0, z=τK/(1+τK), and B=τδ²/D. Its gamma integral is 3z/(1+B)^(3/2)+(9/7)B/(1+B)^(5/2)+(5/7)B²(1−z)/(1+B)^(7/2).

The same rationalizing changes then give, with W=r²s², the distinct positive compact master
     
    J_q=4π∫₀¹∫₀¹ [(1−r)/(1+r)](1−s²)^2
      [3(1−r²)s²+(9/7)W(1−W)+(5/7)W²(1−s²)]/(1−W)^3 ds dr.
     
It is not the unchanged hub-pair master. It also evaluates: put I_n=∫r^(2n)(1−r)/(1+r)dr, B_n=8/[(2n+1)(2n+3)(2n+5)], C_n=48/[(2n+1)(2n+3)(2n+5)(2n+7)]. Series expansion and s integration give the coefficient of I_n as
     
    3 binom(n+2,2)B_(n+1) − 3 binom(n+1,2)B_n +(9n/7)B_n +(5/7)binom(n,2)C_n
       = (12/7)[1/(2n+3)−1/(2n+5)].
     
The regroupings are absolutely convergent (each contributing series separately, by I_n=O(n^−2) and the explicit denominators). The previous elementary atanh sum for (A,B,C)=(0,1,−1) yields 1/18, so J_q=8π/21. Multiplying the common normalization +i(2π^(25/2)/15) gives the exact tip-pair coefficient +16iπ^(27/2)/315. In contrast, the hub-pair six-loop coefficient is +iπ^(27/2)(136−9π²)/945. Thus after the identical π/phase normalization the hub extension uses Q+Qζ(2) and the tip extension is purely rational. The separate positive-series checker cross_arm_qpair_six_loop_positive_series_check.js confirms J_q with a proven O(N^−3) tail and floating arithmetic as a sanity check only. No assertion of master irreducibility or general graph-weight universality is made.