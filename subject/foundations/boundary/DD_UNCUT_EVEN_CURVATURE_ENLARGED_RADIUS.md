# Enlarged certified equal-ratio radius by logarithmically even curvature control

For the actual uncut named compensated DD label, let g_even(u) denote the even part of its signed density in u=log|x1/x0|. Then
  g_even(u)>1/5000 for |u|≤10^(-5).
This is a 500,000-fold enlargement over the prior explicit pointwise nonsymmetrized interval, appropriate when the effective exterior and old marker are both even in signed log-radius about the same central radius. It uses no old-time cutoff or signed exterior contrast and does not apply to broad or zero-centered Gaussian markers.

## Active quadratic error

In the active folded density formula of DD_UNCUT_GAUSSIAN_RATIO_CUSP_NONVANISHING.md, replace F(h,v) by F(h,0). With α=3/4, E p^α E Z^(-α)≤4^α Γ(1/4)<15, using concavity and Γ(1/4)<4+e^(-1). Differentiating with respect to h+v² therefore costs at most (15/2)(h+v²)^(α−1)/(1+h)^α. Against the remaining kernel the absolute error is at most (5/(6π))(15/2)·5 v², since ∫₀¹ h^(-3/4)dh=4 and the large-h tail is <1. In the remaining exact kernel difference with b(h)=(1−h²)(1+h)^(-4)F(h,0), use |b(h)−1|≤19h^(3/4) for h≤1 (including the elementary 4h bound on the rational factor) and ≤2 beyond one. Its absolute deviation from the exact linear cusp is ≤(5/(6π))v² [19·4+4]. Since π>3 their sum is <40 v². Thus |d_E(v)−d_E(0)+(5/6)v|≤40v².

## Mixed second derivative, with explicit constants

Use the signed direct and reciprocal Gaussian ratio charts and abbreviations from DD_UNCUT_NONNEGATIVE_EXPLICIT_LOCAL_RADIUS.md: k chart precision, B=1/(π√r k), j=1+l/k, L=|k'|/k, L2=|k''|/k, U=sqrt[(1+t²r)/(rk)]. For |z|≤1/4 each conditional signed density second derivative is bounded by
  100 B j [(1+L)²+L2+(1+L)U+U²].
For replay, |B'|≤BL, |B''|≤B(2L²+L2); with Wick P=1−2l(1−z)² Z/k, its first and second derivative bounds are (5+4L)lZ/k and (4+10L+7L²+4L2)lZ/k. Also |P|≤1+4l Z/k. If D²=8Z/k, the ear and its derivatives are bounded by 2, L+D/√λ, and 4L²+L2+6D²/λ+L D/√λ, respectively, using |q f'λ(q)|≤1, |q² f''λ(q)|≤3, |f'λ|≤1/√λ and |f''λ|≤3/λ. Product rule and E Z=1, E Z²=2, E Z^(3/2)<2, E p^(-1)=1/3 give the displayed 100 majorant.

For direct charts use B≤0.6r^(−1/2), j≤3, L≤3+2/√r, L2≤4(1+1/r), U≤2(1+1/√r). This bounds the derivative by 10800(r^(−1/2)+r^(−3/2)). For reciprocal t≤1/2 use B≤6r^(−1/2), j≤17, L≤8, L2≤32, U≤4(1+1/√r), giving 2040000(r^(−1/2)+r^(−3/2)). For reciprocal t≥1/2 use B≤0.34√r, j≤3, L≤√r, L2≤2r, U≤1+√r, giving 816(√r+r^(3/2)). On t≤1/2, the exact native K_t is bounded by 0.14 c_t r and r<2/t, c_t≤5t², giving ∫K_t (r^(−1/2)+r^(−3/2))drdt<1/2 by elementary integration. On t≥1/2 use K_t≤0.14·256 c_t r/(1+r)^4 and ∫c_t<6; each stated pair of r powers multiplied by r/(1+r)^4 integrates to <4. Thus the sum of the two signed chart second derivative bounds after native integration is <1.2·10^7. Folding doubles the second derivative factor but Taylor's 1/2 cancels the doubling; hence |d_J(v)−d_J(0)|≤1.2·10^7 v².

## Physical even localization

Combining the above with the certified D(0)>17/10000 gives
  D(v)≥D(0)−(5/6)v−2.5·10^7v².
For |u|≤10^(-5), v=tanh(|u|/2)≤5·10^(-6), so g_even(u)=sech²(u/2)D(v)/4>1/5000. When a nonnegative effective exterior annulus is even in z=log(|x0|/a) and the nonnegative old marker is even in log(|x1|/a), their induced test in u is even, so the unknown odd part of g does not enter. For example take both supported within log half-width 5·10^(-6), the exterior unit normalized and the old profile a smooth rescaled bump ψ. Then the actual uncut lower chain is positive with bound (5·10^(-6)/5000)∫ψ at that explicit scale. The same holds for a positive mixture of such localized even profiles. For an even log-Gaussian exp[−(log(|x1|/a)/L)²] take δ=5·10^(-6), exterior log half-width δ/16 and L=δ/64. The positive local gain is at least L/(5000e) (use |u+z|≤L/2), while the signed-TV tail outside |u|≤2δ is at most (5/6)e^(−4096). The same quantitative bound survives any normalized positive mixture of these log-Gaussians whose widths lie between δ/128 and δ/64, with the minimum width in the local gain. All old time integrations remain unrestricted. These are markers about equal ratio, not about x1=0, and no broader response sign is inferred.
