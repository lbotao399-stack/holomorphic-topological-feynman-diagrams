# Exact real bounded-right native curvature estimate

Scope: positive fixed-source even-Poisson DN profile only. No finite computation or public action. For Y≥1 and λ²≥32 a Y^(3/2), a=700000, the weighted native curvature is strictly below −1/2 throughout 0<y=λ²(1−X)≤Y. Combined with the independently derived moving-right bound for t=√y≥10^16, take Y=10^32 and λ≥10^28 to certify the whole right half X≥1/2. This is not a threshold for the full physical peak theorem.

## Real endpoint inequalities

Let κ=X/(2−X), W=(1+κ)^2/4 and A_j(X)=g_j(X)/g_j(1)=W F_j(κ)/(2 ℓ_(2,j)(1)). For X≥1/2, prior exact positive Laplace bounds give ℓ_(2,j)(1)≥1/32, |F_j|≤972, |∂κF_j|<20000, |∂κ²F_j|<400000. Since |W|,|W′|≤1, |W″|=1/2, κ'_X≤2, κ''_X≤4, direct product differentiation gives |A'_j|≤32(972+20000)<a=700000, |A''_j|≤64(486+40000+400000+972+20000)<b=30000000 for every j. With θ_j(y)=A_j(1−y/λ²), one has θ_j(0)=1, |θ_j−1|≤a y/λ², |θ'_j|≤a/λ², |θ''_j|≤b/λ⁴.

## Covariance audit

For y>0 use reference Bessel weights proportional to y^j/[4^j j!(j+2)!]. Their mean μ obeys μ≤min(y/12,√y/2), and Var(j)≤μ: this follows from the decreasing ratio (j+1)w_(j+1)/w_j=y/[4(j+3)], and the mean bound √y/2 also follows from the exact Laplace representation of its partition integral. Let R=Fλ/F∞=E_y[θ_j]. Parameterized expectations satisfy d_y E_y[f]=E_y[f′]+Cov(f,j)/y. In particular μ'=Var(j)/y. Separately differentiating E[j θ]−μ E[θ] yields d_y Cov(j,θ)=Cov(j,θ′)+Cov((j−μ)^2,θ)/y. Therefore,
R′=E[θ′]+Cov(j,θ)/y,
R″=E[θ″]+2 Cov(j,θ′)/y+Cov((j−μ)^2−j,θ)/y².
The minus j in the last covariance is the derivative of 1/y; it is not an assumption about sign. Both covariances are bounded in absolute value, using E|j−μ|≤2μ and the centered L1 norm of (j−μ)^2−j bounded by 2(Var(j)+μ)≤4μ. Centering θ by 1 in its covariance is legitimate. Hence
|R−1|≤a y/λ²,
|R′|≤(a/λ²)(1+√y),
|R″|≤b/λ⁴+8a μ/(λ² y).
The endpoint extends by the convergent positive series and μ≤y/12. The first term in the R″ estimate is the direct θ″ term; the two covariance contributions cost at most 4aμ/(λ² y) each. No covariance sign has been inferred for the true native tilt.

## Explicit curvature sign

The reference F∞ has (log F∞)'≥0 and (log F∞)''≤0, since y²(log F∞)''=Var(j)−μ. In exact curvature
u² D_X² log(Xρ) = −2X+y²[X²(log Fλ)″−X λ^−2(log Fλ)′],
u=1−X, use log Fλ=log F∞+log R. The reference terms have nonpositive signs. If λ²≥32a Y^(3/2), then X≥1/2 and R≥1/2 throughout 0≤y≤Y; hence (log R)″≤2|R″| and |(log R)′|≤2|R′|. The possible positive curvature error is at most 8aY^(3/2)/λ²+2bY²/λ⁴+4aY^(5/2)/λ⁴. The first term is at most 1/4, and the latter sum is at most b/(512a²Y)+1/(256a√Y)<1/4. Thus the weighted curvature is below −1/2. Taking Y=10^32 and λ≥10^28 splices to the existing t≥10^16 right-moving result without an uncovered right-half interval.

## Prioritization

The existing right-only numerical source threshold behaves like λ_right ~ sqrt(32a) T^(3/2), where T is the moving-right t cutoff. Sharpening only the bounded-right first derivative coefficient a saves a square root, and sharpening b contributes almost nothing at the current cutoff. A substantial reduction of the moving-right T is more valuable than improving the bounded-right endpoint numbers; in that moving estimate T came from applying a coarse uniform per-mode log derivative to all j. Exploit the explicit C² A_j=A∞+O(1/j) on the typical posterior range j≳t and suppress low j exponentially: the common A∞ logarithmic slope cancels in the variance, and the typical residual slope is O(1/t), instead of crude absolute uniform size. This is a structurally promising secondary refinement. The highest priority for a numerical full theorem remains the moving-left concentration/constants followed by the compact-left derivative convergence and quantitative interior overlap; reducing an already certified right threshold alone cannot close any full-source gap.