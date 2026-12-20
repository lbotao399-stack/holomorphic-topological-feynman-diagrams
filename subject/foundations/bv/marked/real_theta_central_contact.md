# Local central real-derivative mark on the mixed diamond

For the ordered \(H=T=1\) diamond, the central real-derivative heat mark has a finite third-order local distribution along any convergent relative-cutoff profile. Its value depends on that profile. This is a calculation for one ordered marked scalar kernel; it does not establish a counterterm or the behavior of the sum over all marks.

Write each vertex displacement as \((z,u)\in\mathbb C\times\mathbb R\), with \(x,y,z\) denoting the three vertex labels (the complex coordinate at \(y\) is \(z_y\), etc.). Set \(G_a(x)=(4\pi a)^{-3/2}\exp(-|x|^2/(4a))\) and
\[
R_b(r)=\frac{2}{\sqrt\pi}\int_0^{1/(4b)}q^{1/2}e^{-qr^2}\,dq,\qquad
P_b=\frac{\sqrt\pi}{4}R_b(|x|)(u_x\,d\bar z_x-2\bar z_x\,du_x).
\]
The ordered marked form is \(dz_x dz_y dz_z\,\partial_{u_x}d'P_a(x)P_{t_1}(y)P_{t_2}(x-y)P_{t_3}(z)P_{t_4}(x-z)\). With the standard real volume in vertex order \(x,y,z\), its scalar density is
\[
-\frac{i\pi^{7/2}}8\,\partial_{u_x}G_a(x)\, B_1(x;y)B_2(x;z),
\qquad
B_1= R_{t_1}(|y|) R_{t_2}(|x-y|) (u_y\bar z_x-u_x\bar z_y),
\]
with the analogous second branch. Indeed \(d'P_a=-\pi^{3/2}G_a d\bar z_x\,du_x\); each ordered branch wedge gives \(2(\sqrt\pi/4)^2\) times the displayed alternating factor on its vertex, and \((dz\wedge d\bar z\wedge du)^3\) gives \(8i\) in this orientation.

## Distribution and all coefficients

Take \(a,t_i>0\) to zero with \(t_i/a\to\rho_i\in[0,\infty]\). The limit acts only on homogeneous cubic Taylor terms \(u_j z_k z_l\), where vertex indices lie in \(\{x,y,z\}\) and \(k\le l\) in vertex order. Terms involving other variables or degrees at most two vanish by joint complex rotation and real reflection parity; total inversion annihilates quadratic terms, and complex weight requires holomorphic weight two. The pairing on the cubic coefficient, normalized by using the test \(u_j z_k z_l\exp(-|x|^2-|y|^2-|z|^2)\), is
\[
\frac{i\pi^{9/2}}4\!
\int_{\substack{p,q>0\\
\rho_2p<r<1-\rho_1p\\
\rho_4q<s<1-\rho_3q}}\!
\frac{W_{jkl}(1,1-r,1-s)\,dp\,dq\,dr\,ds}
{\sqrt{pq}(1+p+q)^{7/2}},
\]
with empty intervals omitted and
\[
W_{jkl}(\alpha)=12\alpha_j(\delta_{ky}\delta_{lz}+\delta_{kz}\delta_{ly})
-4\delta_{jy}(\delta_{kz}\alpha_l+\delta_{lz}\alpha_k)
-4\delta_{jz}(\delta_{ky}\alpha_l+\delta_{ly}\alpha_k).
\]
An infinite \(\rho_i\) gives zero by dominated convergence. Equivalently integrate over \(p<1/(\rho_1+\rho_2)\) and \(q<1/(\rho_3+\rho_4)\), multiply by both interval lengths, and evaluate \(W\) at the means \(1/2+(\rho_1-\rho_2)p/2,1/2+(\rho_3-\rho_4)q/2\).

For \(j=x,k=y,l=z\), all \(t_i=o(a)\) gives \(6i\pi^{11/2}/5\). Equal times give \(2i\pi^{11/2}(9\pi-36\arcsin(1/\sqrt3)+4\sqrt2)/(15\pi)\), using the equal-cut central conductance moment on the same diamond: the undressed central density is \(dp\,dq/[\sqrt{pq}(1+p+q)^{5/2}]\) times the two interval lengths, its full normalization is \(2\pi/3\), and the central moment adds \(1/(1+p+q)\). The replay evaluates the resulting square integral directly and obtains ratio 0.4164171884181423640038887018 to the first profile, so the profiles are genuinely different.

## Gaussian evaluation

Introduce the four Schwinger variables \(u_1,u_2,v_1,v_2\) from the two branches. Write \(A_y=1+u_1+u_2\), \(A_z=1+v_1+v_2\), \(\alpha=(1,u_2/A_y,v_2/A_z)\), and \(\mu=1+(4a)^{-1}+u_2+v_2-u_2^2/A_y-v_2^2/A_z\). Completing the square makes the side coordinates independent residuals conditional on \(x\), with scalar variances \(S_y=1/(2A_y)\), \(S_z=1/(2A_z)\), with \(V_x=1/(2\mu)\) for each real coordinate of \(x\). The alternating factor on each branch is then a real residual times \(\bar z_x\) minus \(u_x\) times a complex residual. The two complex residual choices give coefficient \(12\); either mixed choice gives \(-4\); two real residuals vanish because the test has only one further real coordinate. The Wick expectation including the \(u_x\) from the differentiated heat kernel is \(V_x^2 S_y S_z W\). The ordinary Gaussian volume is \(\pi^{9/2}(\mu A_y A_z)^{-3/2}\).

Rescale the four variables by \(A=4a\), writing \(U_i=A u_i,V_i=A v_i\). The resulting weight, apart from the stated prefactor and \(W\), is
\[
\frac{\sqrt{U_1U_2V_1V_2}}{
[1+A+U_2+V_2-U_2^2/(A+U_1+U_2)-V_2^2/(A+V_1+V_2)]^{7/2}
(A+U_1+U_2)^{5/2}(A+V_1+V_2)^{5/2}}.
\]
The box bounds are \(U_i\le a/t_i\) and \(V_i\le a/t_{i+2}\). The weight decreases in \(A\) and is bounded by its \(A=0\) value. Set \(p=U_1U_2/(U_1+U_2)\) and \(r=U_1/(U_1+U_2)\), with \(q,s\) for the second branch. Then \(U_1=p/(1-r),U_2=p/r\); the Jacobian is \(p/[r^2(1-r)^2]\), and the \(A=0\) density becomes the one displayed above on the full positive quadrant with \(r,s\in(0,1)\). Its full mass is \(2\pi/5\) by the beta integral, yielding the dominating function as well as the side-first value. The box bounds yield the displayed intervals.

## Distributional remainder (uniform in unmarked times)

For each branch write \(I_x(f)=\int B_1(x;y)f(y)dy\). Use a radial bump equal to one near zero to split off the degree-two Taylor polynomial of \(f\), with remainder \(O(|y|^3)\). The constant moment is exactly zero: the vector first moment of the radial side kernels times the bump is parallel to \(x\), while the alternating factor kills that vector. The degree-one moment is odd in \(x\), uniformly bounded. The degree-two moment is even in \(x\), of order \(O(|x|)\). To see the latter estimates split at \(|y|=2|x|\): the inner region uses \(|B_1|\le C |y|^{-2}|x-y|^{-2}\), and the outer uses \(|B_1|\le C|x||y|^{-5}\). On degree-two terms the outer leading replacement \(R_{t_2}(|x-y|)\to R_{t_2}(|y|)\) is odd in \(y\) and integrates to zero. The replacement error is bounded by \(C |x|^2 |y|^{-6}\) using the differentiated integral representation. On the cubic remainder the same replacement gives an odd linear functional of \(x\) of size \(O(|x|)\), and the error is \(O(|x|^2(1+|\log|x||))\); the inner region contributes \(O(|x|^2)\). These bounds hold in fixed test seminorms with Schwartz tails, uniformly in each \(t_i>0\).

Now subtract the full cubic jet of the test at total coincidence with an invariant Gaussian bump, adjusting the jet polynomial for the bump. Expand the remainder in \(x\) to degree one, with error \(O(|x|^2)\) in the branch test seminorms. Its \(x=0\) coefficient has vanishing jets in \((y,z)\) through degree three. Thus both first moments, or a first and second moment, cannot survive on that coefficient. A first moment times an odd linear replacement from the other branch is even in \(x\) and vanishes against the odd marked heat derivative. All surviving terms are \(O(|x|^2(1+|\log|x||))\). The \(x\)-linear coefficient has vanishing \((y,z)\)-jets through degree two, so the product of both first moments vanishes and all others gain at least one further factor of \(|x|\). The \(x\)-Taylor error uses the uniform boundedness of both branch functionals. The final Gaussian derivative integrates these estimates to \(O(\sqrt a(1+|\log a|))\); \(|x|\ge1\) gives a Gaussian tail with uniform polynomial bounds. Hence only the displayed cubic-jet pairings remain for arbitrary Schwartz tests, not solely Gaussian tests.

## Exact and numerical replay

Run `python subject/foundations/bv/marked/verify_real_theta_central_contact.py`. The 432 rational Gaussian pairings check every cubic jet in independent covariance samples; direct square integration checks the ratio in the equal-time example. The distributional proof uses the uniform estimates above, not these finite samples.
