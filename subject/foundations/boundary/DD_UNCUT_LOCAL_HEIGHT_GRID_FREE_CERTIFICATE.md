# Grid-free elementary proof of the positive DD local height

Replace the 1024-box reciprocal majorant in DD_UNCUT_LOCAL_HEIGHT_POSITIVE_CERTIFICATE.md by the following one-dimensional elementary bound. It gives a slightly weaker but still strictly positive quantitative gap and does not use float or interval grids. Keep the previous active lower d_E(0)/2≥104/2079 and mixed direct upper 5 log2/96.

The prior analytic reduction leaves reciprocal upper (5/96) I with
  I=(32/π)∫₀¹∫₀¹ x^(3/2)√(1−x) p(2−3p)_+ dy dx,
  p=y²(1−x)/[y²(1−x)+(1−y)² x].
For x∈(0,1) set y/(1−y)=sqrt[x/(1−x)]·s. Then p=s²/(1+s²) and p(2−3p)_+ is s²(2−s²)/(1+s²)^2 on 0≤s≤√2 and zero beyond. The Jacobian cancels the remaining x square-root factors to give
  I=(32/π)∫₀^√2 [s²(2−s²)/(1+s²)^2] ∫₀¹ x²/[1+s sqrt(x/(1−x))]^2 dx ds.
Because sqrt(x/(1−x))≥2x pointwise, replace it by 2x for an upper. The inner integral is precisely
  [1+2s−1/(1+2s)−2 log(1+2s)]/(8s³).
By log(1+2s)≥2[s/(1+s)+(s/(1+s))³/3] from the positive atanh series, this is at most
  1/[2(1+2s)(1+s)]−1/[6(1+s)^3].
All comparisons include the continuous s=0 endpoint; the nonnegative multiplier vanishes at both s endpoints.

The resulting elementary rational integral L without the prefactor 32/π is exactly
  L=(7/50)log(1+2√2)−(1/24)log(1+√2)−(59/1200)log3
    −(151/1200) arctan√2+(11√2−4)/240.
For a direct check, the rational integrand decomposes into
  (7/25)/(1+2s) − (1/24)/(1+s) − (1/12)/(1+s)^2 − (1/24)/(1+s)^3
  +[−(59/600)s−83/600]/(1+s²) +[(13/40)s+1/40]/(1+s²)^2.
The following very coarse inequalities suffice: √2<1415/1000, log(1+2√2)<1343/1000, log(1+√2)>881/1000, log3>1098/1000, arctan√2>955/1000. They are rational-series certificates: use √2>1414/1000 as lower square bound; for the first log use z=283/483 and the first eight terms of 2Σ z^(2j+1)/(2j+1) plus remainder ≤2z^17/[17(1−z²)]; for the second use z=707/1707 and the first four terms; for log3 use z=1/2 and the first five terms. For arctan, use arctan√2=π/4+arctan((√2−1)/(√2+1)), lower bound the second using z=207/1207 and z−z³/3, and lower bound π/4 by 4(1/5−1/375+1/15625−1/546875)−1/239 from Machin. Each displayed rational comparison can be checked by multiplication.

These give L<38015/1500000 (equivalently 0.0253433333 in decimal), and π>25/8 yields I≤32L/π<13/50. Using log2<347/500 as in the earlier proof gives
  d_J(0) < (5/96)(347/500+13/50)=159/3200,
  d_E(0)−2d_J(0) > 2(104/2079−159/3200) > 67/100000.
(The sharper 1024-box replay gives >17/10000, but no box proof is needed for this local positivity or for its existence consequences.) In particular the full named uncut ratio density is positive in a neighborhood of equal absolute old-terminal ratio, and nonnegative old and exterior markers sufficiently localized there give a positive physical observable. This does not change the unknown signs of the natural tents or the constant-profile integral.
