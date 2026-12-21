# Exact reciprocal-gauge response of the upper first correction

Use the same signed even-path family and shared source/exterior neighborhood of raw radius 10^(−1089), or the shared triangular coefficient perturbation radius 10^(−9). Let z be the upper simple limiting pure root, y=1/g, and u=y²∈[0,4]. The endpoint y=0 is the separately defined pure/infinite-gauge value. All conclusions are for the positive upper branch on the entire high-gauge half-ray g≥1/2, including when a lower positive branch is present.

## Limiting quadratic, with root-conditioned curvature certificate

The first correction is exactly
  A_hi(y)=A_hi(0)−κ y²,    κ=R″(z)/(12R′(z)) ∈ (.235,.275).
Thus A_hi is strictly decreasing on the entire ordered interval [0,2], its derivative is strictly negative for y>0 and zero at y=0, and it is strictly concave with A_hi″ in (−.550,−.470). The quantitative curvature interval uses the full shared perturbation box. It is not obtained by subtracting independent wide intervals for R″ and R′.

Indeed write R(h)=Σ_j A_j h^j. Substitute A_7 z^7=−Σ_(j≤6) A_j z^j at the exact limiting root. Then
  D0=Σ_(j≤6)(7−j) A_j z^j=−zR′(z)>0,
  W=Σ_(j≤6)[42−j(j−1)] A_j z^j=−z²R″(z),
  κ=W/(12 z D0).
On sixteen exact subdivisions of the independently isolated limiting-root bracket the affine Bernstein controls verify W−12(.235)zD0>0 and 12(.275)zD0−W>0. The same root equation remains valid after shared coefficient perturbations.

## Finite counts: response and saturation after the leading 1/g term

Define the finite-count raw correction
  C_r(u)=ξ_hi(r,g)−r(z−1/g)=r(h_r(u)−z).
At every positive integer r,
  .026 < −∂_u C_r < .975
uniformly over u∈[0,4], with the derivative at u=0 understood by analytic continuation. Thus the correction C_r rises strictly with g, as does the raw upper branch, and for every finite g≥1/2
  .026/g² < ξ_hi(r,∞)−ξ_hi(r,g)−r/g < .975/g².
These bounds isolate the **additional** saturation after the leading r/g part; they are not bounds for the full raw gauge difference without subtracting it.

For r≥1024 there is also the uniform joint gauge/count estimate
  |ξ_hi(r,∞)−ξ_hi(r,g)−r/g−κ/g²| ≤ 64/(r g²).
At y=0 the corresponding difference is exactly zero. No estimate at r<1024 is implied by this final tighter joint rate; the preceding two-sided finite-count inequality still applies.

## Exact proof of derivative bounds

Write F(t,h,y)=G_t(h−y,y), t=1/r, and regard F as a polynomial in u=y². Its coefficient of u^j for every j≥1 contains a factor t, by the exact centered moment polynomials. Therefore L=F_u/t is an actual polynomial, extending at t=0 without a singular division. On the upper root use E=hF_h−6F, D=−E>0, and
  −∂_u C_r = h(−L)/D.
This follows from h_u=−F_u/F_h, using E=hF_h at F=0. The exact verifier tests L<0 and directed quotient bounds over the already certified upper h-root boxes for r1–3 and all 15 glued reciprocal cells r≥4. Those boxes cover every u∈[0,4], checked via y∈[0,2]; no early interpolation between integers is required. In particular this avoids falsely reporting strict d/dy at y=0: C_r is even in y, but its derivative in u stays strictly negative there.

On the tail cell t∈[0,1/1024], let N=−hL and K=N/D. At fixed u differentiate along the analytic upper root, with h_t=hF_t/D. For example dN/dt=N_t+N_h h_t. Exact tube controls give sup|dK/dt|<64 from
  |dK/dt| ≤ [|dN/dt|+K |dD/dt|]/D.
At t=0, K(0,u)=κ independently of u. So |K(1/r,u)−κ|≤64/r uniformly; integrate in u from 0 to 1/g² to obtain the joint estimate above. Likewise integrating the all-count bounds in u proves the finite-count two-sided saturation. This uses only real analytic continuation of the exact polynomial root, not a noninteger graph or a new width integration.

Replay: python upper_reciprocal_gauge_response.py axis_exterior_portable.json, using the existing portable scalar coefficient projection and sibling finite-gauge, upper-earlier, and second-gauge algebra files. All control inequalities and reported bounds are exact rational and fail closed. No raw graph computation, quadrature, external action, or statement outside the already certified gauge half-ray.
