# Actual fixed Gaussian a=−1: next symmetric equality coefficient

**Theorem.** Keep the original unsubtracted normalization \(\mathcal A=(96\sqrt\pi/5)xF_H\), compensated Gaussian, and fixed reflected signed source \(a=-1\). Let \(P_\infty=-U_0^-(1)\) be the actual reflected equality plateau. With \(s>0\),
\[
\begin{split}
 &\mathcal A(1+s)+\mathcal A(1-s)-2\mathcal A(1)\\
 &\qquad =\frac{16}{5}P_\infty\,s+
 \left[\frac{15\pi}{16}\operatorname{erf}(1)-\frac{263\sqrt\pi}{160e}\right]
       s^2\log(1/s)+O(s^2).
\end{split}
\]
The coefficient of \(s^2\log(1/s)\) is strictly positive. Neither this coefficient nor the leading symmetric cusp requires evaluating the finite part J. This is a statement about the actual symmetric difference; no second-derivative asymptotic or individual \(O(s^2)\) constants are asserted.

The exact prior plateau is
\(P_\infty=(605\pi/4096)\operatorname{erf}(1)+(1811\sqrt\pi)/(6144e)-(149\pi/768)\operatorname{erfc}(1)\), proved in [the exact equality-plateau calculation](DN_GAUSSIAN_MINUS_ONE_EQUALITY_PLATEAU.md).

## 1. Native normalization and decomposition

Use the original angular definitions and actual B shape of the published `MIXED_EAR_DN_GAUSSIAN_BOUNDED_OBSERVATION_DERIVATIVE_REDUCTION.md`, `MIXED_EAR_DN_GAUSSIAN_J_EXPLICIT_LOG_LIPSCHITZ_COLLAR.md` and `MIXED_EAR_DN_GAUSSIAN_J_FINITE_CONSTANTS_AND_CUBE_ROOT_RATE.md` (in `explore/ht-frontiers/mixed_two_odd_boundary/gaussian_radius_covariance/`). Put \(\delta=w-1,\ s=|\delta|,\ v=b/w,\ \alpha=s^2/w,\ c=4/(5\sqrt\pi)\), and \(a_w(b)=w^{-1}e^{-\alpha b}\). The fixed-b native density is \(a_w(b)\mathcal B_w(b)U_w(b/w)\), with D kernel \(K_D=v^4/(v+L)^5\), P kernel \(K_P=v^4/(v+L)^4\), and common active damping \(W=e^{-s^2L}\).

For \(b\ge1\), the actual shape is \(c b^{-3/2}+R_w(b)\) with \(|\partial_w^j R_w|\le C b^{-9/4}\) for \(j=0,1,2\), uniformly on \(.9\le w\le1.1\), from the published fixed-angle fair-rate mixed bound, not an independent-pin replacement. The same equality collar gives \(|U|=O(1),|U'|=O(\sqrt b),|U''|=O(b)\) for b≥1, with primes at fixed b. Bounds \(|a_w'|\le C(1+\sqrt b)e^{-c_0s^2b}\), \(|a_w''|\le C(1+b)e^{-c_0s^2b}\) use \(c_0>0\) slightly smaller than the original attenuation coefficient. Consequently the second derivative of \(a_wR_wU\) is dominated by \(C b^{-5/4}\). For b<1, the original unsubtracted density’s first two derivatives are dominated by \(C b^{-1/2}\) as in that same collar. Both sectors thus contribute \(O(s^2)\) to the symmetric difference.

For the remaining exact \(c b^{-3/2}\) tail, split three physical ears, and keep precisely these principal terms:
- the minus-ray plateau \(U_0^-(w)\), with neither active damping nor finite-v kernel in that plateau, retaining the exact passive factor;
- the plus primitive with its unsmoothed \(h(\mu_+)\) but its **original** \(W\) and \(K_P\), multiplied by \(-\delta\);
- the plus Gaussian with \(L^{-1/2}a_D(w)\), its \(W\) and \(K_D\), where \(a_D(w)=\tfrac12\int_0^1 F^4 e^{-\mu_+(w,\theta)^2}d\theta\), \(\mu_+=1-\theta+w\theta,\ F=1/2+\theta\).

In particular the D minus ray is not substituted into a nondecaying tail: it keeps its exponential and belongs to the D error.

## 2. Every omitted symmetric contribution is O(s²)

**D smoothing and D minus ray.** The bare angular difference from the chosen plus-Gaussian principal is bounded in absolute value through two w derivatives by \(C L^{-1/2}\min(1,L^{-1})\). This follows directly from \(D_s=(F^4/2)[G_++e^{-4wL}G_-]/\sqrt{L+d}\), \(G_\pm=\exp[-L\mu_\pm^2/(L+d)]\), \(0\le d\le1/4\): for L≥1, \(1-L/(L+d)=O(1/L)\), and the minus exponential remains exponentially decaying after two derivatives; L≤1 uses \(1/\sqrt{L+d}\le L^{-1/2}\). Relative derivatives of \(K_D\) at fixed b remain bounded. Using \(|W'|\le C\sqrt L,\ |W''|\le CL\) and splitting the L integral at 1 and b therefore bounds the ear remainder and its first two derivatives by
\[
 O(b^{-1}),\qquad O((1+\log b)b^{-1}),\qquad O(b^{-1/2})
\]
respectively. Multiplying by \(a_w c b^{-3/2}\) and differentiating twice gives an integrable bound in b using the preceding \(a_w\)-derivative estimates. It contributes \(O(s^2)\) symmetrically.

**Minus primitive remainder.** Set \(K_PW=1+(K_PW-1)\) on the exponentially minus-damped physical primitive. The error and first two derivatives at fixed b are \(O(1/b+s^2)\), \(O(1/b+s)\), \(O(1/b+1)\), respectively. Use \(|K_P-1|\le CL/b\), its analogous two derivative bounds, \(1-W\le s^2 L,\ |W'|\le2sL,\ |W''|\le C(L+s^2L^2)\); all moments are integrable with the true minus exponential. The passive second derivative on the \(s^2\) part is harmless because \(e^{-c_0s^2 b}s^2 b\) is bounded; similarly the passive first derivative on the \(s\) part. The remaining product is therefore uniformly twice integrable and contributes \(O(s^2)\) symmetrically.

**Plus primitive smoothing.** Keep the explicit \(-\delta\). Every difference between the true smoothed primitive and \(h(\mu_+)\), and its first w derivative before radial factors, has size \(C L^{-1/2}\min(1,L^{-1})\) in the angularly integrated ear, from the same \(d\le1/4\) argument. Its smoothed ear integral \(E_w(b)\) has \(|E_w|=O(1)\), \(|E'_w|=O(1+\log b)\). Define \(F_0(w)=\int_1^\infty a_w c b^{-3/2}E_w(b)db\), so the omitted term is \(-\delta F_0(w)\). Retain the sharper bound \(|a_w'|\le C(1+s b)e^{-c_0s^2b}\): the seemingly growing integral \(s\int_1^\infty b^{-1/2}e^{-c_0s^2b}db\) is uniformly bounded. Therefore \(F_0\) is uniformly Lipschitz across equality (it is continuous by dominated convergence, and derivatives are uniformly bounded on the two open sides). Its odd constant cancels in the symmetric difference, which is \(O(s^2)\). This step does not assume that its second derivative is integrable.

## 3. Evaluate the three principal symmetric terms

**Minus plateau.** Its exact native tail is
\[
 c\,U_0^-(w)w^{-1}\int_1^\infty e^{-\alpha b} b^{-3/2}db.
\]
The smooth prefactor retains the exact minus-ray plateau, and the scalar integral is \(2-2\sqrt\pi\sqrt\alpha+O(\alpha)\). The symmetric term is
\(-4\sqrt\pi\,c\,U_0^-(1)s+O(s^2)=(16/5)P_\infty s+O(s^2)\).
It supplies no \(s^2\log(1/s)\).

**Plus primitive.** Define \(H(w)=\int_0^1F^3 h(\mu_+(w,\theta))d\theta\), \(h(x)=\int_0^x e^{-r^2}dr\), and put \(r=L/v\). Its principal is
\[
 -\delta c H(w)w^{-3/2}
  \int_0^\infty \frac{r^{-1/2}}{(1+r)^4} E_1(\alpha(1+r))\,dr .
\]
Here \(E_1(x)=\int_1^\infty e^{-x b}db/b\). Since
\(0\le E_1(x)+\gamma+\log x\le x\) for all x>0, the remaining integral equals \(K_0[\log(1/\alpha)-\gamma-m]+O(\alpha)\), where \(K_0=B(1/2,7/2)=5\pi/16\) and \(m\) is its normalized log moment. The uniform O(α) follows from the finite r moment with extra factor \(1+r\). The constant-multiple terms and \(\log w\) from \(\log(1/\alpha)=2\log(1/s)+\log w\) contribute at most O(s²) after the symmetric sum. Thus the symmetric logarithmic contribution is
\[
 -4cK_0\,\big[H'(1)-(3/2)H(1)\big]\,s^2\log(1/s).
\]
Here \(H(1)=(5/4)h(1)\) and \(H'(1)=e^{-1}\int\theta F^3d\theta=71/(80e)\).

**Plus Gaussian.** After the same r substitution its principal is
\[
 c\,a_D(w)w^{-1/2}\int_0^\infty
  \frac{r^{-1/2}}{(1+r)^5}\int_1^\infty b^{-2} e^{-\alpha b(1+r)}db\,dr .
\]
Let \(F_D(x)=\int_1^\infty b^{-2}(e^{-xb}-1)db\). Integration by parts gives \(F_D=e^{-x}-1-xE_1(x)\), hence \(F_D=x\log x+O(x)\) as x tends to zero. The exact bound \(|F_D(x)-x\log x|\le Cx(1+\log_+x)\) holds globally; for x≥1 use \(|F_D|\le1\). Therefore integration against the r weight gives \(K_0\alpha\log\alpha+O(\alpha)\), since its mass after multiplication by \(1+r\) is again \(K_0\), and it has a finite weighted \(\log(1+r)\) moment. The smooth unattenuated part contributes \(O(s^2)\) to the symmetric difference. The log coefficient is \(-4cK_0 a_D(1)s^2\log(1/s)\), with \(a_D(1)=(e^{-1}/2)\int F^4=121/(160e)\).

Adding the two log contributions and using \(4cK_0=\sqrt\pi\) gives \(\sqrt\pi[(15/8)h(1)-263/(160e)]\), equivalent to the displayed coefficient. It is positive, for example \(h(1)\ge\int_0^1(1-r^2)dr=2/3\) and \(e^{-1}<1/2\).

No change of physical source or new sign grid is used.
