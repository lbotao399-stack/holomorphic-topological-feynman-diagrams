# Next bounded-phase term at the joint small-ratio logarithmic threshold

For the actual separated middle matched source use b=1+h, t=1−hy, h↓0, ℓ=log(1/h), with the same strictly positive normalization mathcalH as in the previous bridge. Suppose
y=1/3+1/(3ℓ)+ν/ℓ²+o(ℓ^−2)
for fixed real ν. Then locally uniformly on the bounded real phase line (also in one ξ derivative),
ℓ mathcalH(ξ)/√h → [√(3/2)/π] ∫₀¹ e^(ξu) D_ν(u) du,
D_ν(u)=17/72−ν/6−√u/9−(1/18)log[24(1−√u)/(1+√u)].
This resolves the previous leading cancellation at λ=1/3 without using a small-phase Taylor fit.

The limiting density is strictly increasing on (0,1); in z=√u its derivative is z²/[9(1−z²)]. Put ν_* =17/12−log(24)/3. If ν≤ν_* the limiting phase profile is positive on the entire finite real axis. If ν>ν_* the limiting profile has exactly one simple real root, changing sign from negative to positive, by variation diminishing at its sole density sign change. Thus finite h in such a joint sequence has one actual bounded simple root converging to that root, and no other roots on any fixed compact phase interval excluding its neighborhood. For ν≤ν_* there are no roots on a given fixed compact interval eventually. There is no statement here about unbounded phases of the actual H. Within the limiting profile, as ν↓ν_* from above its root escapes to negative infinite phase with (ν−ν_*)^(2/3)|ξ|→(√π/6)^(2/3).

## Exact next coefficient and rigorous expansion

Retain the earlier partial fraction split in δ=1−x, α=h(1+y)/[(b+1)t]. The simple-pole coefficient is p=−(y+1)(3y−1)/24+O(h), while q_double/α=−(y+1)/24+O(h). For a phase test f(x)=x^(-1/2) I(ξx), I(ξ)=∫₀¹ e^(ξr)dr, write the simple kernel as
∫₀¹ f(x) dx/√[δ(δ+α)] = I(ξ)[ℓ+log(8/(1+y))] + T(f) + o(1),
T(f)=∫₀¹ [f(x)−f(1)]/(1−x) dx.
Indeed the integrated simple kernel is 2 asinh(1/√α), and the subtracted integrand converges dominantly (difference O(δ) near x=1). The exact double kernel yields 2 q_double/α·I(ξ) with error O(h log(1/h)); the pole terms of other j vanish at that order by their O(h),O(h²) residues. The regular quotient converges to its frozen polynomial rows at y with O(√h) weighted integral error, because the weight factor differs from 1 by at most C√(h/δ) and the exact quotient coefficients are analytic at h=0. All errors are uniform for ξ in compact intervals and one ξ derivative. Thus they are small enough after multiplying by ℓ and retaining the p=O(1/ℓ) contribution.

For the general frozen regular bulk, its integrated-by-parts phase density is exactly
D_bulk(u;y)=−[−6√u y+3u y²+2u y−u−3y²−2y+1]/(12√u).
It is 1/6 at y=1/3 and its y derivative there is 1/2+(1−u)/(3√u). The T term is an ordinary Laplace density
2 log[2/(1+√u)]+2/√u−2+log(1−u),
obtained by interchanging the subtracted x integral with u=xr and integrating (x^-3/2−1)/(1−x) from u to 1, then adding log(1−u). Endpoint subtractions are integrable; the polynomial bulk boundary jets vanish as previously verified. At y=1/3+δ_y the simple residue expands as −δ_y/6−δ_y²/8. Under the displayed joint scaling, its product with ℓ cancels the leading (1/6−1/9)I from bulk and double pole. The second-order constants from the simple log, residue square, and double-pole variation are −log6/18, −1/72, and −1/36 respectively, in addition to −ν/6. Combining (1/3) times the bulk derivative with −T/18 gives the simplified D_ν stated above. The outer factor tends to √(3/2)/π; its variation multiplies only the already canceled leading bracket.

For ν>ν_*, normalize the limiting transform by the exponential at the unique density sign-change point; its derivative is then strictly positive at every real ξ. The two tail signs are opposite and the root is simple. At ν↓ν_* its location tends to negative infinity by compact continuity. In z=√u, D_ν(z)=−(ν−ν_*)/6+z³/27+O(z⁵) at zero. The negative phase Laplace balance is therefore −(ν−ν_*)/(6s)+√π/(36 s^(5/2))+O(s^(-7/2)), proving the stated escape coefficient for the limiting profile only.

## Independent alignment with the exact finite-part crossing

The previously globally unique lower constant-channel crossing y_l(h) has the same second logarithmic coefficient:
y_l(h)=1/3+1/(3ℓ)+ν_*/ℓ²+o(ℓ^-2).
To see this independently, use the exact elliptic ratio m=(K(q)−E(q))/(qK(q)). Here 1−q∼(2/3)h. The elementary endpoint asymptotic K(q)=½ log[16/(1−q)]+o(1) follows by x=cos θ and subtracting ∫₀¹ dx/√[(1−q)+x²]: the subtraction contributes ½log[1/(1−q)]+log2, and the residual tends to ∫₀¹[(1−x²)^(-1/2)−1]dx/x=log2 (the q-versus-1 denominator difference is o(1)). Also E=1+O((1−q)log[1/(1−q)]) by rationalizing its square-root difference. Therefore 1−m=2/ℓ−2log24/ℓ²+o(ℓ^-2) in the stated joint regime. The exact scaled finite-part numerator has
A/h²=4−20y+O(h), B/h²=12y²+28y−8+O(h),
so direct expansion gives ℓ²(A+B m)/h²→16(ν−ν_*). Since C has opposite sign, sequences with ν above/below ν_* bracket the unique lower C crossing and prove its stated asymptotic. The crossing alignment does not remove the need for a separate outer phase analysis.
