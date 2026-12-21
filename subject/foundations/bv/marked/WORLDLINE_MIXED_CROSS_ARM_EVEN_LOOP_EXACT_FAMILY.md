# Short-arm contraction family: exact cross-arm contacts at all even loop ranks ≥4

For m≥0, define a simple H=T=1 graph with hubs 0 and y, a direct hub edge, two distinguished two-edge paths via x,w, and 2m+1 additional two-edge paths via a_j. Add one two-edge path via b between x and w. Fix block order (y,x,w,a₁,...,a_(2m+1),b) and directed edge order
     
    [y,x,y−x,w,y−w, (a_j,y−a_j)_j, b−x,w−b].
     
Then V=6+2m, E=9+4m, L=4+2m, and E+1=2(V−1), so the graph is critical. This is a short-arm integration identity (a period-preserving reduction to a core with inserted angular powers), not an assertion that a plain combinatorial graph minor has the same period.

Put A_j=z_(a_j)−z_y/2, B=z_b−(z_x+z_w)/2. On the centered holomorphic witness
     
    F_m = (Π_j A_j) B z_y (z_x−z_w)
     
the full exterior Ward contact is exactly
     
    (−1)^(m+1) i · [2 π^(17/2+4m) / ((2m+3)(2m+5))] · J_m,
     
    J_m = [4π/(2m+7)] [(5m+12)/3 − (m+2)π²/8].
     
All J_m are positive by the integral below. In particular at m=1 this gives the new six-loop example **+i π^(27/2)(136−9π²)/945**. At m=0 the coefficient is the established −2iπ^(19/2)(16−π²)/105. This concerns the exterior Leibniz sum before any external vertex/graph weights.

## Arm contraction and tensor restriction

At matched profiles each bivalent swap forces oddness in its centered coordinate A_j or B, as the primitive and holomorphic signs cancel and real orientation reverses. After applying those swaps the degree budget leaves two powers on top of the product (Π A_j) B. They may form a core quadratic or one centered coordinate squared. Tip exchange w↔x forces oddness in q=x−w and leaves all A_j,B fixed; its edge character is odd (two core edge swaps, one b-arm edge swap). Hub exchange forces oddness in y and fixes q and the centered coordinate p=(x+w−y)/2, while leaving A_j,B fixed; its edge character is odd (two core edge swaps and 2m+1 a-arm swaps). Thus extra centered squares die and the core quadratic is necessarily proportional to z_y z_q. Hence the full contact has one surviving invariant sector, normalized by the displayed test; in particular the new member is not just one unexplained positive term.

The covariance reduction of each a-type short arm gives exactly −(4π/r_y)u_y/2 with its matching centered linear insertion. In each added pair the sign squares and the sole multiplier becomes (2π)^2 (u_y/r_y)^2 on the remaining core. The b arm is unchanged from the cross-arm packet. Conditional moment removal and compact Ward are rigorous exactly as there: each internally differentiated bounded-radius-to-infinite short cutoff contributes O(R^−1) and each undifferentiated short arm is bounded O(1) after its determinant gain, jointly uniformly in primitive widths. For the initial arm removals the compact core integrability with |z_y z_q| is unchanged and supplies the same two triangle gains. For subsequent core cut removals the new angular factors are bounded by one and consume no extra powers of x,w,y. The universal mixed Ward theorem therefore equates this internal-first computation with the compact exterior contact for the enlarged graph.

The magnitude scaling relative to the m=0 Gaussian master is transparent: real block magnitude multiplies by 2^(2m); primitive constants by Γ(3/2)^(4m); arm reductions by (2π)^(2m). Their product is π^(4m). The phase multiplies by (−i)^(2m)=(−1)^m while all other orientation signs are unchanged (we inserted an even number of 2-edge arms and real blocks). This gives the displayed alternating phase from the audited orientation at m=0.

## Same Schwinger master with changed angular moment

The Gaussian Wick core for q=x−w is unchanged: with the same covariance definitions as the cross-arm packet its coefficient is u_y bar z_y αβ D^−2 [1+tδ²|z_y|²/(2D)]. The additional short-pair multiplier adds u_y^(2m) on the unit hub sphere. For uniform t=u_y on [−1,1] the base angular mean of t^(2m+2)(1−t²) is 2/[(2m+3)(2m+5)], and the ratio of the mean with one more (1−t²) to this mean is 4/(2m+7). Thus the former base normalization is now 2π^(17/2+4m)/[(2m+3)(2m+5)] and the common inverse-time gamma integral gives
     
    f_m(B) = [1+(1+3/(2m+7)) B]/(1+B)^(5/2).
     
All simplex and Schwinger changes from the exact cross-arm proof are otherwise identical. After the same compact rationalization the master is
     
    J_m = 4π∫₀¹∫₀¹ [(1−r)/(1+r)] (1−s²)^2
                      [1+(3/(2m+7))r²s²]/(1−r²s²)^2 ds dr.
     
It is positive. To evaluate, expand the last fraction in powers of r²s²: coefficients are 1+d_m n, d_m=1+3/(2m+7). After integrating s the summand's rational factor is
     
    8(1+d_m n)/[(2n+1)(2n+3)(2n+5)]
      = A/(2n+1) + B/(2n+3) + C/(2n+5),
     
    A=(m+2)/(2m+7), C=−3(m+6)/(2m+7), B=−A−C.
     
The generating functions are the same three shifted atanh series. Combining them before integrating, the coefficient of atanh(r) is −(1−r)²(A/r³−C/r⁵). An antiderivative vanishing at 1 is
     
    −A log r−2A/r+(A−C)/(2r²)+2C/(3r³)−C/(4r⁴)+3A/2+C/12.
     
Integration by parts against atanh on [ε,1] leaves −Aπ²/8 from the log term. The rational remainder is −3C/(4r⁴)+4C/(3r³)+(A/2−7C/12)/r²; its upper primitive value is −A/2+C/6. The finite part of the lower boundary from the antiderivative times atanh is +2A−2C/9, and all divergent powers cancel. The total integral is therefore A(3/2−π²/8)−C/18. Multiplication by 4π yields the stated J_m. This is a single rational/atanh master valid across the family, not a repetition of an independent six-loop integration.

The positive-series checker cross_arm_even_family_positive_series_check.js uses independent numerical summation with analytic tail O(N^−3) and checks m=0,1,2,5. Its agreement is a normalization sanity check, not the analytic proof. Nothing here identifies an entry-10 graph, arbitrary Weyl or color factors, or unequal weighted exterior marks.