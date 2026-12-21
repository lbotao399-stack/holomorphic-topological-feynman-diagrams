# Normalized rank-seven cyclic determinant, apparent set and physical connection at t=0

Use the algebraically normalized positive angular rank-seven observable of K5_MIXED_CYCLE_POSITIVE_FIBER_RATIONAL_T_ORDER.md. Write \(F_{\rm N}=(h-1)F/(4\sqrt h)\) and divide the output by π only for the rational system. In the previous ordered rank-seven basis
\[
 (\Delta\Pi_0/\pi,\Delta\Pi_1/\pi,\Pi_0/\pi,\Pi_1/\pi,\Delta W/\pi+1/2,a,b)
\]
the cyclic determinant is exactly
\[
 \det(r_0,\ldots,r_6)=
 \frac{675\,2^9 P_{18}(t^2)}{t^8(t^2+4)^8 A^{12}B^{12}},
 \qquad A=t^2+2t+5,\quad B=t^2-2t+5.
\]
Here are the coefficients of \(P_{18}\), in ascending degree:
["1674974560546875","2438148150390625","603610511718750","-1015107042976250","-1329765133842050","-961591220930030","-506782431267998","-204372774982306","-63813888648668","-15498794635660","-2934956818650","-434853440750","-50880182734","-4755822658","-351853962","-18870390","-504335","8795","420"]

## Exact certificate and singular census

The standalone companion is k5_mixed_cycle_rank7_cyclic_det_factor.cjs. With \(H=t(t^2+4)AB\), \(8HM\) is integral polynomial, and \(8t r_0\) is integral polynomial (the normalized scalar output has \(a,b\) coefficients involving \(1/t\)). Set \(\widetilde r_j=8\,8^j t H^j r_j\), and use the verified recurrence
\[
 \widetilde r_{j+1}
   =8H\widetilde r_j'
     -8(H/t+jH')\widetilde r_j
     +\widetilde r_j(8HM).
\]
Integer polynomial Bareiss gives a determinant of degree 118 with first extracted factors \(t^{20}(t^2+4)^{13}A^9B^9\), remaining content \(675\,2^{93}\), and primitive residual \(P_{18}(t^2)\). Dividing by the row normalization \(2^{84}t^7H^{21}\) gives the stated formula. At t=1 the result is exactly \(8126052335451/17179869184000000\), matching the independent previous Taylor-jet stress.

The residual P is irreducible over Q: degree is retained modulo 41, \(X^{41^{18}}=X\bmod P\), and the gcd tests at powers \(41^6,41^9\) both give one, the full Rabin test for degree 18. The norm of a root of P is \(P(0)/420\), with odd valuation \(v_7=1\); hence a root is nonsquare in its degree-eighteen number field, and \(P_{18}(t^2)\) is irreducible of degree 36. It is squarefree and does not meet the system singular set.

It follows that the normalized order-seven cyclic scalar equation has 36 simple finite apparent points, precisely the roots of \(P_{18}(t^2)\), with analytic exponent sequence \(0,1,2,3,4,5,7\). The proof is the ordinary analytic system plus one simple zero in the scalar Wronskian, as in the rank-eight case. In contrast, the unnormalized angular observable has 50 simple finite apparent points with exponents \(0,1,2,3,4,5,6,8\). Their apparent sets are disjoint because the two residual polynomials in t are irreducible of distinct degrees. Both have exactly the same seven genuine finite locations \(0,\pm2i\), and the four simple roots of AB; infinity is genuine in both. Their monodromy multiplicities differ as in K5_MIXED_CYCLE_RANK8_GENUINE_MONODROMY.md. The present cyclic determinant has \(t^{-36}\) behavior at infinity, versus \(t^{-43}\) for rank eight; this is not a full true-pole scalar exponent table.

## Physical branch connection constant near the nodal point

On the positive real t branch, put \(\delta=t^2\), \(\theta=\arctan 2,\ L=\log8\). Combine the previously exact even expansion with
\[
 O_{\rm sum}=2\pi\frac{\sqrt h-1}{\sqrt h+1},\qquad
 h=s^2,\quad s=\sqrt5(1+2\delta/25)+O(\delta^3).
\]
The local physical angular branch therefore has
\[
 \begin{aligned}
 F(t)={}&2\sqrt5(2-\theta)-\pi(3-\sqrt5)
       +\frac{\delta}{\sqrt5}\log\delta\\
 &+\delta\left[
   \frac{11/5+6\theta/5-2L}{\sqrt5}-\frac{\pi(3\sqrt5-5)}{25}\right]
       +O(\delta^2|\log\delta|).
 \end{aligned}
\]
In particular \(F(0)=2\sqrt5(2-\arctan 2)-\pi(3-\sqrt5)\) is an exact regular connection constant, about 1.5929891, and the physical branch indeed has a nontrivial logarithmic component in the two-\(J_2\) local solution space. The normalized constant is \(F(0)/\sqrt5\), and its leading log is \((\delta/5)\log\delta\). A t-loop winds δ twice and gives leading jumps \(4\pi i\delta/\sqrt5\) and \(4\pi i\delta/5\), respectively. These statements are about the selected angular branch, not every basis solution or an integrated shape period.
