# Exact Mellin subtraction of the entire principal shape carrier in Gaussian J

This replaces the entire leading-shape logarithmic cancellation by one closed constant plus a correlated signed expectation. It is not another enclosure based on separately large post-counterterm pieces, and it is not a sign claim.

Use the established fixed reflected a=−1 Gaussian and normalized equality finite part. Write the actual equality shape \(B=A-M\), where \(A=E_{\rm fair,A} e^{-rb}\) and \(M=E_{\rm fair,M}[(1-2ub)e^{-(r+u)b}]\). Here \(r\) is the physical fair rate (conditional on the old shape), \(u=1/z\) is the correlated pin parameter, and the fair average includes both rays. Define \(c=4/(5\sqrt\pi)\), \(K_0=5\pi/16\), \(H_1=(5/4)h(1)\). Then one exact subtracted global moment is
\[
\boxed{\quad
\int_0^\infty\left[\sqrt b\, B(b)-\frac{c}{b}\mathbf1_{b\ge1}\right]db
=c\bigl(\gamma_{\rm Euler}+6\log2-\tfrac{24}5\bigr)
-\Gamma(3/2) E_{\rm fair,M}\frac{r-2u}{(r+u)^{5/2}} .
\quad}
\]
Convergence and Fubini for the mixed term follow either from its earlier fair low-rate CDF \(O(r^2)\), which gives \(E r^{-3/2}<\infty\), or by using the mixed Laplace O(b^-2) and |Φ|≤1 before integrating b. No independent averaging of r and u is used.

To evaluate the first term, the exact active fair rates are \(4q,4(1-q)\) with \(q\sim\operatorname{Beta}(3/2,7/2)\). Their ordinary Mellin transform at exponent s∈(0,3/2) is
\[
\frac{\Gamma(s)4^{-s}}{2\,\mathrm{Beta}(3/2,7/2)}
[\mathrm{Beta}(3/2-s,7/2)+\mathrm{Beta}(3/2,7/2-s)] .
\]
Put s=3/2−ε. Subtracting the actual principal contribution on b≥1 removes c/ε exactly. The first Beta finite constant is −γ−ψ(7/2); differentiating the prefactor contributes log 4−ψ(3/2). The opposite fair endpoint contributes \(\mathrm{Beta}(3/2,2)=4/15\), and using the half-integer digamma recursion yields the claimed constant. Dominated convergence follows for the active remainder from its O(b^-5/2) envelope. For the mixed term integrate b exactly and use Γ(5/2)/Γ(3/2)=3/2, giving \((r+u)^{-3/2}-3u(r+u)^{-5/2}\).

## Application to the complete J, without any artificial native b splice

At w=1 keep D=Dflat, P=Pflat and the split S=−dot P+P/2=−I_+(b)+S_-(b), with S_- the true minus primitive, not the full S. Set \(G_+(b)=I_+(b)-H_1K_0\sqrt b\), with exact bounds \(G_h\le G_+(b)\le0\). The earlier reflected integration by parts gives \(S_-(b)<0\). At fixed native b use the actual shape derivative B′ and regroup:
\[
\begin{aligned}
J={}&-H_1K_0 c(\gamma_{\rm Euler}+6\log2-24/5)
+H_1K_0\Gamma(3/2)E_{\rm fair,M}\frac{r-2u}{(r+u)^{5/2}}\\
&+\int_0^\infty [(B'-B)D+B\dot D+(B/2-B')P+BS_--BG_+]\,db.
\end{aligned}
\]
Each displayed term in the remaining integral is absolutely integrable individually. Indeed B=O(b^-3/2), 0≤B′≤B/2, D bounded, |dot D|≤1.5D, P bounded, and G_+ bounded by |G_h|. The minus derivative is bounded by absolute angular/radial Gaussian caps with e^−4L and the rescaled dot as in the previous proofs; the (L/b) kernel is ≤1 there. All are also integrable at b=0 using B≤2b+4√b and the same uniform ear bounds. Thus the only logarithmic cancellation is now exhausted analytically in the first line, not left to a numerical quadrature between different b intervals.

For future directed evaluation, the exact correlated mixed scalar further loses one continuous native dimension using the tilted affine coordinates in MIXED_EAR_DN_OLD_SHAPE_UNITY_TILT_FACTORIZATION.md: under the product tilted law use U uniform on [U_L,U_H] conditionally, native weight 2U, u=YA, \(r_+=4YU,\ r_-=4(1-YU)\). For the plus fair ray the test is \(Y^{-3/2}(4U-2A)/(A+4U)^{5/2}\); its Y expectation is \(\mathrm{Beta}(2,3/2)/\mathrm{Beta}(7/2,3/2)\) exactly, and the extra U-weighted uniform U integral is elementary by \(v=A+4U\). For the minus fair ray use \(v=4+Y(A-4U)\) in the U integral: the weight U times the numerator is a polynomial of degree two in v times \(v^{-5/2}\), also elementary. The remaining minus Y average need not be replaced by an independent value because it stays correlated with the endpoint shape factors. This leaves at most 4 bounded continuous native variables for the remaining mixed scalar and no b integration, plus an absolutely convergent residual of lower radial difficulty. The scalar can have both conditional signs, so neither its expectation nor the total J is asserted to have a fixed sign.