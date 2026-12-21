# Boundary-adapted Fermi site mesh for the contact-safe modezero solver

Uniform signed theta/psi rectangles waste resolution near simultaneous
ideal endpoints. This deterministic graded geometry retains the exact
O(delta) physical tail bound of the endpoint note and lowers the
worst-case site-cell count at fixed hyperbolic mesh η.

Fix delta=2^(-J) with J≥1, 0<η≤1. Retain
 |theta|≤π/2−delta and cover it via symmetric theta-defect shells
 d=π/2−|theta| in [r,2r] with r=2^k delta, k=0,..,J−1,
 plus [1,π/2] with r=1. Use half-open cells at seams, splitting
the central shell only at theta=0. Throughout a shell
 (2/π)r≤cos(theta)=sin d≤2r.
Merge both theta signs only for tail estimates, not for moments.

For this shell retain independently
 |s|≤S_r=asinh(2r cot delta).
This rectangular enlargement contains every point of the genuine
bounded signed angular window from the endpoint-tail theorem:
if |psi|≤π/2−delta, then |sinh s|=cos(theta)|tan psi|≤2r cot delta.
Therefore the omitted domain is a subset of the original angular
exterior. The already proved O(delta) bound applies with no extra
unbounded boundary collar. Do not charge the enlarged shell twice.
Since delta≤1/2, tan delta≥delta and
 S_r ≤ asinh(2r/delta) ≤ log(5r/delta)
(the last inequality uses r/delta≥1 and sqrt(1+4q²)≤3q).
All retained coordinates are strictly physical, contours are real,
and the step may be certified with directed elementary endpoints.

In each shell divide theta and s separately into cells of widths
≤η r/4. Along horizontal and vertical Fermi paths in the same
shell, dℓ²=sec²(theta)(ds²+dtheta²), so diameter is ≤
 (π/2r)(2η r/4)=πη/4<η.
Theta width is ≤r in each half-shell (also for central r=1);
hence at most ceil(4/η) theta intervals there. s needs at most
ceil(8 S_r/(η r)) intervals. The site count is consequently
 O(η^(-2) Σ_r [1+log(r/delta)]/r) = O(η^(-2) delta^(-1)).
The dyadic sum is geometric because
 Σ_(k≥0) (1+k)2^(-k)=4. Both signs and the central shell only
affect an absolute factor. This meshes contact points without any
puncture because the selected function estimates use true Lipschitz
log-ratios and positive moment enclosures, not Hessian regularity
at an exact collision.

For a complete modezero two-sided solver, take η=O(eps), delta=O(eps)
and separately shrink directed moment evaluation errors to O(eps)
in the weighted sum. Then outer retained Lipschitz error is O(eps),
spare secant/Hölder conditional geometric error O(eps²), and ideal
exterior mass O(eps). The three-site product cover has at most
 O(η^(-6) delta^(-3)) = O(eps^(-9))
geometry cells, an asymptotic COUNT only, not a measured runtime or
bound on arithmetic precision costs. This counting proof can also
handle adaptive cells by majorizing the full fallback geometry.
No overlap or old-upper subtraction is needed: apply the true
conditional sandwich on this actual enlarged cover and add the
omitted mass bound once to the upper. Archive coefficients and
fixed period endpoints remain unchanged.
