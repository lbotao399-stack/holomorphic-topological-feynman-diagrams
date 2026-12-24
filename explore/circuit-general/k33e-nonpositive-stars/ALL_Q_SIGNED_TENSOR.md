# All-order convergent signed-tetrahedron reduction

**Theorem.** Let \(G\) be \(K_{3,3}\) on partitions \(\{0,1,2\}\) and \(\{3,4,5\}\), plus edge \(01\). Let \(q,\alpha_e\) be positive integers with \(\sum_e\alpha_e=5q\) and \(\sum_{e\in S}\alpha_e>q h(S)\) for every proper nonempty edge set, where \(h(S)\) is its cycle rank. Set \(b_e=q-\alpha_e\) and \(\delta_v=2q-\sum_{e\ni v}\alpha_e\) for \(v=0,1\). If both deficits are nonnegative, the finite Kelvin-inversion/angular-moment algorithm at **any** of the three right vertices gives a sum of absolutely convergent tetrahedron pairs. An inner signed tensor tetrahedron with a negative edge is rational; otherwise the two factors are ordinary integer-index tetrahedra or their zero-edge reductions. This is a constructive independent method on the stated slice only. The [earlier three-stars method](../three-stars/periods.md) already proves the full scalar period span on the unrestricted integer family.

## Normalization and the finite algorithm

For a graph \(H\) with \(n\) vertices, total position weight \(q(n-1)\), and two vertices fixed at distance 1, let \(J_H\) have integrand \(\prod_e|x_i-x_j|^{-2b_e}\) and integration measure \(d^{2q}x/\pi^q\) on each free vertex. For positive powers, \(I_q(H;q-b)=\prod_e\Gamma(b_e)J_H/\Gamma(q)\). Indeed, impose the distance 1 by an additional \(\delta(|x_j|^2-1)\) integral after fixing \(x_i=0\). Its angular factor is \(1/\Gamma(q)\). Schwinger conductance parameters produce the grounded-tree determinant; the common scale integral with the delta is \(\int_0^\infty d\rho\,\delta(|u_j|^2/\rho-1)/\rho=1\). Inverting the conductances gives the resistance cotree polynomial. All comparisons in the signed/zero branch below take place directly in \(J_H\), not by assigning gamma factors to nonpositive position powers.

Without loss of generality invert about 5, using \(y_i=(x_i-x_5)/|x_i-x_5|^2\). For \(v=0,1\) the integration measure and propagators leave the numerator \(\prod_v |y_v|^{2\delta_v}\); the anchor factors on 3,4 are \(|x_i-x_5|^{-2w_i}\), \(w_i=b_{0i}+b_{1i}\). Set \(d=|y_4-y_3|^2\), \(U=(y_4-y_3)/\sqrt d\), \(W=y_3/\sqrt d\), \(Z_v=(y_v-y_3)/\sqrt d\). Define \(r=|W|^2,t=|W+U|^2,p=(t-r-1)/2\), \(X_v=|Z_v|^2,Y_v=|Z_v-U|^2,C=|Z_0-Z_1|^2,L_v=(X_v+1-Y_v)/2\). For axial rotations the polynomial factors are
\[
 D_v=X_v+r+2pL_v,\quad
 G_{vv}=X_v-L_v^2,\quad
 G_{01}=(X_0+X_1-C)/2-L_0L_1.
\]
Expand \(\prod_v(D_v+2W^\perp\cdot RZ_v^\perp)^{\delta_v}\) and average over \(R\) fixing the axis \(U\). A transverse selection of \(2m\) slots contributes the sum of products of \(m\) Wick covariances divided by \(\prod_{a=0}^{m-1}(2q-1+2a)\), multiplied by \((r-p^2)^m\). Odd selections vanish. This is Gaussian Wick pairing divided by the exact radial moment in the transverse dimension. All coefficients are rational.

For a monomial \(c r^i t^j(C,X_0,Y_0,X_1,Y_1)^\nu\), put \(\delta=\delta_0+\delta_1\), \(t_k=2q-b_{01}-w_k\) for \(k=3,4,5\), and \(h=t_5+\delta\). The inner five old powers are their original values minus \(\nu\) in the given variable order, and the new 34 power is \(q-h+|\nu|\); the latter equals one as a propagator at the unit anchor distance. Its weight sum is \(3q\) because the old five unshifted powers sum to \(2q+h\). The position triangle powers of the outer tetrahedron on vertices \(2,3,4,5\) are respectively
\[
 b'_{34}=t_5+i+j,\qquad b'_{35}=t_4+\delta-j,\qquad b'_{45}=t_3+\delta-i.
\]
Keep the three old edges from 2. To verify the reduction, the original five unscaled inner propagators and its two measures give \(d^{-h}\), both numerators give \(d^\delta\), and if \(v_{ij}=|x_i-x_j|^2\), then \(d=v_{34}/(v_{35}v_{45})\), \(r=(v_{35}d)^{-1}\), \(t=(v_{45}d)^{-1}\). These identities give the outer weights above, using \(\sum_k w_k=4q+\delta-2b_{01}\). The exact monomial contribution is \(cJ_AJ_B\); multiply the sum by \(\prod_e\Gamma(b_e)/\Gamma(q)\) to obtain \(I_q(G;\alpha)\). The outer weights sum to \(3q\) because their right-triangle sum is \(2q-b_{01}+\delta\).

## Support bound without a numerical census

Give an inner distance \(C\) bidegree \((1,1)\), \(X_0,Y_0\) degree \((1,0)\), \(X_1,Y_1\) degree \((0,1)\), and \(r,t\) degree \((0,0)\). Give \(r,t\) external degree one and the inner distances degree zero in this external grading. \(D_v\) consumes one slot at \(v\): each monomial has endpoint bidegree at most that slot and has external degree at most one. \(G_{uv}\) consumes its two labelled slots: \(G_{vv}\) has up to two degrees at that endpoint and none at the other; \(G_{01}\) has at most one at each, notably the \(C\) term charges both endpoint budgets. Both have external degree zero. Each paired factor \((r-p^2)\) has external degree at most two. Addition cannot introduce unsupported exponents and multiplication just adds degrees. Hence, before cancellations, every monomial satisfies
\[
 i+j\le\delta,\quad \nu_C+\nu_{X_v}+\nu_{Y_v}\le\delta_v,\quad |\nu|\le\delta .
\]
The inserted inner 34 edge is not an angular variable and is not charged to either slot budget; its separate shift is \(+|\nu|\).

## Strict convergence of both factors

Original proper-edge complements show \(0<b_e<q\). In position weights the strict original test reads \(b(S)<q\,\operatorname{rank}(S)\). The subgraph \(01\) and all six arms from \(\{0,1\}\) has rank 4 and weight \(4q+\delta-b_{01}\), so \(\delta<b_{01}\). For any triangle \(01k\) the original matching triangle and the complementary five-edge graph \(01\) plus four arms to the other two right vertices give \(0<t_k\) and \(t_k+\delta<q\).

The outer three new weights lie in their respective intervals \([t_k,t_k+\delta]\), so they and all old weights lie in \((0,q)\). Its right triangle has weight \(2q-b_{01}+\delta<2q\). For any \(\{i,j,k\}=\{3,4,5\}\), the triangle \(2ij\) has weight at most \(b_{2i}+b_{2j}+t_k+\delta\). The original seven-edge subgraph consisting of \(01\) and all six edges from \(\{0,1,2\}\) to \(\{i,j\}\) has rank 4 and weight \(2q+t_k+\delta+b_{2i}+b_{2j}\). Thus the upper bound is strictly below \(2q\). Edge/triangle tests suffice for positive \(K_4\) with total \(3q\): a nonspanning connected edge set is contained in an edge or triangle, while every proper spanning edge set omits some positive weight. Disconnected components are controlled separately.

For inner \(A\), the five old weights decreased, and the new weight is \(<q\) since \(h-|\nu|\ge t_5>0\). The old triangles \(013,014\) only decrease and remain \(<2q\). The other two triangles are complementary to stars at 0 or 1; each such star has weight at least \(b_{01}+b_{v3}+b_{v4}-\delta_v=2q-b_{v5}>q\). Thus both new triangles have weight \(<2q\) as well. For nonnegative inner powers, omit zero edges before applying the positive Schwinger transform; the remaining connected graph is either \(K_4\) or has a bivalent node and reduces by series Beta integrals to a banana. Connectivity and minimum degree follow from the edge/triangle tests and the total \(3q\). For positive graphs and zero-edge reductions, normalize with \(\Gamma(q)/\prod_{\text{retained}}\Gamma(b_e)\) when converting \(I_q\) to \(J\).

## Signed tetrahedra are absolutely convergent and rational

Translation/unit rotation **alone** do not change which vertices are anchored. For any homogeneous signed tetrahedron of total weight \(3q\), choose an origin vertex and integrate all other vectors in the shell \(1<|x_i-x_j|<e\). In three relative vectors the full real dimension is \(6q\) and the integrand has degree \(-6q\), so at any direction the radial integral is \(\int d\rho/\rho=1\), independently of the chosen nonzero edge radial coordinate. The shell integral can thus be computed with any edge, and the corresponding \(J\)'s agree by polar integration of that edge, including a common angular factor. All integrands are nonnegative, so this holds even before establishing finiteness; changing the origin vertex has unit relative-coordinate Jacobian. This justifies choosing the anchors that suit the tensor-chain integration.

Let \(xy\) have negative weight \(-m\), and call the remaining vertices \(u,v\). Put \(a=b_{xu}, b=b_{xv}, b_2=b_{yv}, c_2=b_{uv}\), and \(B=c_2+a+b-q\). Fix \(y,u\) at unit distance. The two-chain screen is
\[
 0<a,b<q,\quad a+b>q+m,\quad m<b_2<q,\quad B<q,\quad b_2+B>q+m.
\]
It holds automatically for any choice of the negative edge and orientation: use star(x) \(>q\) to get \(a+b>q+m\), star(y) \(>q\) and \(b_{yu}<q\) to get \(b_2>m\), triangle(xuv) \(<2q\) to get \(B<q\), and the identity \(b_{yu}=2q+m-B-b_2\) to get the last strict condition. Two negative edges must be opposite, since a star with two negative lines cannot exceed \(q\). If a second negative edge is present it is \(uv\), and \(c_2\) merely shifts the final chain weight \(B\).

For clarity the scalar chain factor at powers \(s,t\) is
\[
 \mathcal C_q(s,t)=\frac{\Gamma(q-s)\Gamma(q-t)\Gamma(s+t-q)}
 {\Gamma(s)\Gamma(t)\Gamma(2q-s-t)};
\quad 0<s,t<q,\ s+t>q.
\]
Treat \(|x-y|^{2m}\) as a polynomial when integrating the two propagators at \(x\). Positive Schwinger parameters \(s_1,s_2\) complete the square, with center \(z=(s_1u+s_2v)/(s_1+s_2)\). The Gaussian moment is \(\sum_{j=0}^m\binom mj(q+m-j)_j(s_1+s_2)^{-j}|z-y|^{2(m-j)}\). Expanding \(|z-y|^2=\tau|u-y|^2+(1-\tau)|v-y|^2-\tau(1-\tau)|u-v|^2\), \(\tau=s_1/(s_1+s_2)\), gives a finite multinomial sum. Each term has a convergent scale Gamma at \(a+b-q-j>0\), a parameter Beta with shapes \(q-b+j+l_1+l_3, q-a+j+l_2+l_3>0\), and terminal chain \(\mathcal C_q(b_2-l_2,B-j-l_3)\), where \(l_1+l_2+l_3=m-j\). The closed inequalities are precisely the strict endpoint bounds for these last powers and their sum. Every individual term therefore converges absolutely. All Gamma/Beta arguments are positive integers, proving rationality. This route never uses \(\Gamma\) of a nonpositive original power.

The angular average of the positive original numerator may be integrated by Tonelli at fixed exterior anchors; the finite polynomial expansion is legal thereafter because the independent inner/outer factors just proved converge absolutely termwise. No term cancellation, regulator, or continuation is required. For plain positive full tetrahedra use the established rational-plus-\(\zeta(3)\) wheel formula; final scalar output lies in \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(3)^2\) on this independent slice.

## Exact checks (not proof dependencies)

For a signed double-negative control at \(q=6\), choose opposite weights \(-1\), the other four weights 5, and anchor one negative line at unit separation. The two remaining variables are independent identical two-chain measures before the remaining factor \(|u-v|^2\), each of mass \(\mathcal C_6(5,5)=1/96\). Their normalized second moment is \(\mathcal C_6(4,5)/(1/96)=2/3\) and their mean is half the fixed unit vector by reflection symmetry. Thus \(J=(1/96)^2(4/3-1/2)=5/55296\), as obtained by the signed two-chain formula.

The complete \(q=6\) graph witness in edge order \((01,03,13,23,04,05,14,15,24,25)\) and powers \((1,5,1,1,1,3,5,3,5,5)\) evaluates to \(-109\zeta(3)^2/210210+2400641\zeta(3)/1362160800-8813712709/9415255449600\). Its value agrees exactly with [the independent replay](TENSOR_CROSS_VALIDATION.md) of the earlier three-stars approach with 3256 scalar rows and no diagonal residuals. Exact rank-screen enumerations at \(q=7,8\) independently match all 186052 and 665554 valid labelled nonnegative-deficit inputs, including 150 and 849 exception orbits outside the older arm screen. Census coverage is corroboration, not an assumption of the arbitrary-\(q\) theorem.

## Executable local support check

Run `python3 explore/circuit-general/k33e-nonpositive-stars/check_all_q_tensor_support.py`. It checks formal endpoint and external degrees of every monomial of every primitive generator. The support of a product lies in the sum of the supports of its factors, so these six checks apply to all deficit powers, not just the finite benchmark census. The separate [q=7 and q=8 enumeration](TENSOR_CROSS_VALIDATION.md) stress-tests already certified finite cases.
