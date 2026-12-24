# Second shell variation and removal of a possible logarithm

Use the localized separated-edge scaling with fixed detuning sign, tau=|u|, G(tau)=tau² times the local continued pairing, and compatible vertical slit charts. Let S(r,eta) denote the normalized pairing in a fixed unit annulus, at physical radial scale r and eta=u/r, with one fixed smooth radial shell profile. For a dyadic scaled shell of radius R, the contribution to G(tau) is
```
R^(-2) S(tau R, sign(u)/R).
```
This identity includes the fixed original cutoff evaluated in the rescaled chart and uses the absence of lambda=0 normal poles at nonzero detuning. The finitely bounded inner scaled region is treated by the separated exact normal charts.

Suppose the exact-normal scaled slit family admits uniform second r-variation bounds for these unit shell pairings. Then the second tau derivative of one scaled shell is O(1). Summing the O(log(1/tau)) shells contained in the fixed original cutoff gives G''(tau)=O(1+log(1/tau)); the fixed smooth cutoff and its derivatives have the same scale count. The leading and first variations vanish for the previously scoped vertical family, so integrating this bound twice yields O(1+log(1/tau)) for the original local pairing. This reasoning needs the corresponding differentiability or piecewise differentiated integrals with those uniform bounds.

For a constant test with cutoff one near the joint point, the limiting shell second derivative S_rr(0,0) vanishes. It is twice the radial quadratic angular coefficient, times the fixed radial shell integral of the profile with measure ds/s, and that angular coefficient is exactly the vertical-slit zero residue. Under joint continuity of S_rr(r,eta) at (0,0), this removes the leading logarithmic coefficient: discard finitely many shells with R bounded or r bounded away from zero, and the remaining second derivatives have arbitrarily small uniform bound. Hence G''(tau)=o(log(1/tau)), and the local pairing is o(log(1/tau)). This continuity alone does not give boundedness. If a quantitative bound
```
|S_rr(r,eta)-S_rr(0,0)| <= C (r+|eta|)^alpha, alpha>0
```
holds (or a summable dyadic modulus), then the shell sum of (tau R)^alpha+R^(-alpha) is bounded, and the local pairing is O(1).

## A quantitative route for the specified exact vertical slit

For fixed compact positive exterior data take the exact vertical V slit in normalized V and compatible smooth transport away from its one crossing at a U-axis angular corner. In the interior V-ray region the exact rank-two normal map is smooth and uniform on the unit shell; after pulling back to fixed normal coordinates the normal distribution is unchanged and acts on a uniformly smooth parameter-dependent test density. This gives Lipschitz control of S_rr there. Away from both the zeros and the angular slit, smooth parameter dependence suffices. Regular portions of the slit can be transported in a smooth local graph chart, with the same conclusion. The other U-axis pole does not meet the chosen half-slit.

At the U pole crossed by the vertical half-slit, use horizontal coordinates p=x+z and d=x-z in the unit shell, with p>=0 and -p<=d<=p. Write s for the third shell coordinate, bounded away from zero near this pole. The U star divided by p is uniformly nonvanishing and smooth in (p,d/p,s,r,eta); choose its continued branch there. Literal numerator order at least five in p implies that either smooth determination of the remaining split density and its first d derivative obey
```
|partial_d^j partial_r^ell f| <= C p^(-1/2-j), j=0,1, ell<=2,
```
with the ordinary dp dd ds coordinate density. Its variations in eta at fixed d/p obey the same bounds because the factored width polynomials and nonvanishing star factors are smooth. V is uniformly nonzero on this pole patch, and the two slit determinations differ only by sign. Its cut is a smooth graph d=d_*(p,s,r,eta), by the nonzero real normal slope. At eta=0 the exact identity for Re V gives d_*=0 at every r. Therefore d_* and its first two r derivatives are O(|eta|). At p=0 its leading eta slope is nonzero, from the exact positive detuning offset and small r. Thus the cut only meets the inward strip when p is bounded below by c|eta|, with a transverse endpoint at p comparable to |eta|. The imaginary sign of V on the half-slit stays fixed on this pole patch.

For the value of the twice differentiated smooth-density integral, moving the cut from zero to d_* changes the bulk by at most O(|eta| times the integral of p^(-1/2) dp), plus the smooth parameter change, hence O(|eta|). The one-boundary derivative terms, with d_*' or d_*'', have the same bound. The term differentiating the density in d has bound O(eta² times the integral from c|eta| of p^(-3/2) dp), which is O(|eta|^(3/2)). A moving endpoint where d_*=+p or -p contributes O(eta² |eta|^(-1/2)), the same bound: the endpoint's r derivative is O(|eta|) by uniform transversality. These computations also justify twice differentiating through the inward endpoint, by first working at eta nonzero on each side, then using the displayed bounds at eta zero. At eta=0 the cut is fixed and ordinary differentiated bounds apply. Smooth dependence in r alone at eta zero follows from the same fixed-cut density estimate. Consequently this pole patch has the required Lipschitz modulus at (0,0), not a claim of smoothness of every higher eta derivative at the corner.

These chart arguments give a sufficient route to the bounded conclusion for the specifically stipulated exact-normal vertical family, with smooth overlap transports and cutoffs as above. They are not claims for arbitrarily varying or merely convergent cuts, a globally chosen scalar branch, or a physical contour. No limiting value or lower asymptotic term is computed.
