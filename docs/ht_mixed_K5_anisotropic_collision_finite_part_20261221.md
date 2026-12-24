# Uniform anisotropic collision tube, including the degenerate radius-ratio limit

For canonical mixed \(K_5\), use the true physical elliptic factor \(J(m,n)\), not a pair-only proxy. The finite-part function \(F\) is the elementary collision function already derived. This note is local in relative distance and changes no global period enclosure.

### Shape-uniform subtraction

Choose the center \(x\), and relative hyperbolic disks of radii \(\delta\) and \(\rho\delta\) for the other two sites, where \(0<\rho\le1\) is arbitrary and may tend to zero with \(\delta\). Either disk may be the smaller: the formula for the unweighted \(J\) defect is symmetric under exchange of \(y,u\) (their distances to the center are exchanged and their mutual half-power edge remains the same). Let \({\mathbb D}\) denote the Euclidean tangent unit disk. For \(A,B\in{\mathbb D}\), write
\[
 T_\rho=|A|+\rho|B|,\qquad
 w_\rho=|A-\rho B|,\qquad E_\rho=T_\rho+w_\rho.
\]
The corresponding hyperbolic positions are \(\exp_x(\delta A)\) and \(\exp_x(\rho\delta B)\). The area product is
\(\rho^2\delta^4(1+O(\delta^2))d^2A\,d^2B\), and the three distances are
\(\delta |A|,\ \rho\delta|B|,\ \delta w_\rho(1+O(\delta^2))\).
All errors on these disks are uniform in the radius ratio, including arbitrarily small positive \(\rho\).

The true physical cusp and finite part give
\[
 \int_{\rm tube}(1-J)\,dA_y\,dA_u
 =
 \rho^2\delta^5\left[
        \frac{\pi^2}{3}(1+\rho)\log(1/\delta)+C(\rho)
       \right]
 +O\!\left(\rho^2\delta^6(1+\log(1/\delta))\right),
\]
where the normalized finite coefficient is
\[
 C(\rho)=\int_{{\mathbb D}^2}
 \left[E_\rho F(2w_\rho/E_\rho)-(T_\rho/2)\log E_\rho\right]d^2A\,d^2B .
\]
Use the continuous value zero when \(E_\rho=0\). The uniform error follows from the prior finite-part expansion in the actual perimeter \(L\) with remainder \(O(L^2(1+|\log L|))\), the normal-coordinate metric inequalities, and the Lipschitz bound on \(F\). In more detail, \(b=1-e^{-L}=L+O(L^2)\), \((1-m)/b=2h_{yu}/L+O(L)\) uniformly, and replacing the true distances by the tangent distances gives relative error \(O(\delta^2)\) in both \(L\) and \(w_\rho\) whenever they are positive. Thus no estimate divides by the shrinking ratio \(\rho\); the \(\rho^2\) stays outside every error term. The logarithmic prefactor follows exactly from \(\int_{{\mathbb D}^2} T_\rho = (2\pi^2/3)(1+\rho)\).

The same normalized argument applies to arbitrary measurable tangent shapes \(A\in S,\ B\in T\) contained in the unit disk, with their actual planar measures. The coefficient of \(\log(1/\delta)\) is then \(\tfrac12\int_{S\times T}T_\rho\,d^2A\,d^2B\); the uniform absolute remainder after the factor \(\rho^2\delta^5\) is \(O(|S||T|\,\delta(1+\log(1/\delta)))\). No symmetry or positivity of each individual finite coefficient is needed for that assertion. For canonical physical site weights and global integration over the center, both coefficient terms above multiply by \(128\sqrt\pi\,I_0\) as before: the relative variation of the physical diagonal weight is still \(O(\delta)\) uniformly in \(\rho\) and in \(x\).

### Exact small-radius-ratio limit and first directional derivative

The normalized coefficient extends to \(\rho=0\), even though the physical tube volume then collapses. At \(\rho=0\) with \(A\ne0\), \(E_0=2|A|\), \(2w_0/E_0=1\). Using \(F(1)=\log2-3/4\) and the elementary radial integrals \(\int_0^1r^2\,dr=1/3\), \(\int_0^1r^2\log r\,dr=-1/9\), one obtains
\[
 C(0)=\pi^2(\log2-8/9) .
\]
For a more detailed exact limit put \(r=|A|>0,\ s=|B|\) and \(c=(A\cdot B)/(rs)\) if \(rs>0\). The derivatives at zero are \(T'_\rho=s\), \(w'_0=-sc\), \(E'_0=s(1-c)\), and \((2w_\rho/E_\rho)'_0=-s(1+c)/(2r)\). The expression for \(F\) gives \(F'(1)=1-\log2\) by expanding in \(\sqrt{1-\lambda}\) there. Thus after averaging the relative angle (\(c\) averages to zero), the derivative of the integrand is
\[
 s\left[F(1)-F'(1)-\tfrac12\log(2r)-\tfrac14\right].
\]
Differentiation under the integral is justified on \(r>0\) by an integrable bound \(C s(1+|\log r|)\): \(E_\rho\ge r\), \(T_\rho/E_\rho\le1\), the \(\rho\)-derivatives of \(T_\rho,w_\rho,E_\rho\) are bounded by \(s,s,2s\), and the factor \(E_\rho\) multiplying \(F'\) cancels the possible \(1/E_\rho\) in the derivative of \(2w_\rho/E_\rho\). Norms are Lipschitz so any isolated point of nondifferentiability does not impair the derivative bounds on the integral differences. The radial log average of \(r\) over the first unit disk is \(-1/2\); the radial first moment over the second is \(2\pi/3\). Consequently
\[
 C'(0^+)=\pi^2(\log2-7/6),\qquad
 C(\rho)=\pi^2(\log2-8/9)+\rho\pi^2(\log2-7/6)+o(\rho).
\]
This explicitly exhibits the normalized finite coefficient's dependence on tube anisotropy while preserving a uniform leading and finite subtraction for every unequal-radius scaling family.

