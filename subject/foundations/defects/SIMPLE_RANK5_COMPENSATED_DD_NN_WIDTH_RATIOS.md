# Exact width ratios of the compensated DD and NN rank-five projections

Use the corrected active projection of SIMPLE_RANK5_PHYSICAL_LABEL_CENSUS_AND_COMPENSATED_EAR_ERRATUM.md, with the same even Gaussian at old terminal 1 and the two old core labels averaged at each choice of ear assignment. The compensated change switches both ear legs and the old tree label 01, **not** the exterior. Write N(R),D(R) for the NN and compensated DD active coefficients in the common E-positive orientation, with R=|x|/L when the fixed old terminal has position x. The strict scope is an averaged projection, not the full coefficient of an individual DD label.

The exact broad and narrow statements are

  D(R)/N(R)=1/2 − (16/33) R² log(1/R) + o(R² log(1/R))    as R→0+,
  D(R)/N(R) ~ (48/143) R^(−2)                            as R→infinity.

For every finite R>=0, 0<D(R)<N(R). No global monotonicity or global upper bound by 1/2 is claimed. The distinct exterior parity sign flip remains exactly −1 and is not this effect.

## Exact folded formula

Use the active Gaussian and h measure of SIMPLE_THETA_OLD_WEIGHT_UNIFORM_CALIBRATION.md: h=a/C_d, w(h)=3/(1+h)^4, independent p∼Gamma(4,1), lambda=p/(1+h), f(q)=q/sqrt(lambda+q²), and normalized endpoints u,v. Fold simultaneous reversal and pair v↔−v, then h↔1/h as in the corrected DD parity audit. In the integrals below h∈(0,1), u,v>0:
- common outside factor c0=10/(9 pi); common local weight w(h) sqrt(h) E_p, Gaussian exp[−(1+h)(u²+v²)−R²(v/u)²];
- NN multiplies by (1+h²) cosh(2(1−h)uv) [f(u+v)+f(u−v)];
- DD multiplies by (1−h²) sinh(2(1−h)uv) [f(u+v)−f(u−v)].

All folded factors are positive on interior points. For strict D<N, additionally pair v↔u, holding the symmetric Gaussian, cosh/sinh and h factors. For u>=v set A=f(u+v), B=f(u−v)>=0 and m+=exp[−R²(v/u)²]>=m−=exp[−R²(u/v)²]. The NN and DD brackets after this pairing are (A+B)m+ +(A−B)m− and (A−B)m+ +(A+B)m−, respectively. The former is no smaller since their difference is 2B(m+−m−). The DD h and sinh factors are strictly smaller than the NN h and cosh factors, proving the claimed strict global comparison.

## Narrow Gaussian: exact leading constants

In the wedge v<=u/2 set v=uz/R. The complementary wedge has marker <=exp(−R²/4), and can be bounded by each positive folded mass at R=0. In the first wedge the Gaussian times cosh or sinh has the uniform envelope exp(−u²/4), using (u−v)²>=u²/4. For DD, first-order difference and sinh supply an additional v²: |f(u+v)−f(u−v)|<=2v sqrt(2/p), and sinh(2(1−h)uv)<=2(1−h)uv exp(2(1−h)uv). The moment E[p^−1/2] is finite. This gives dominated limits with integrable factors in u and z, also uniform at the h endpoints. More precisely:

  C_N=lim R N(R)=c0 sqrt(pi) ∫ w(h) sqrt(h)(1+h²) E_p∫_0∞ u f(u) e^{−(1+h)u²}du dh,
  C_D=lim R³ D(R)=c0 sqrt(pi) ∫ w(h) sqrt(h)(1−h²)(1−h) E_p∫_0∞ u^4 f'(u) e^{−(1+h)u²}du dh.

The powers follow from dv=u dz/R and ∫e^−z² dz=sqrt(pi)/2, ∫z²e^−z² dz=sqrt(pi)/4, on z>0. Substitute s=sqrt(1+h)u. The remaining independent p/u factors in those orders are A_N=2 B(3/2,4) and A_D=10 B(5/2,5); to see this put X=s², then split the double integral at X+p and X/(X+p). The h factors are

  I_N = 3 B(3/2,7/2),
  I_D = 3[B(3/2,7/2)−B(5/2,5/2)] = (2/5) I_N.

For I_N unfold h→1/h on the h² term. For I_D use (1−h²)(1−h)/(1+h)^6=(1−h)^2/(1+h)^5, which is integrally symmetric under reciprocal change, then integrate the three powers. Consequently

  C_N=5 sqrt(pi)/189,    C_D=80 sqrt(pi)/9009,    C_D/C_N=48/143.

In particular the DD channel loses two powers under narrow Gaussian localization. This is not inferred just from the vanishing leading DD coarea; it is its own strictly positive inverse-cube coefficient.

## Broad Gaussian: exact logarithmic correction

With zero Gaussian width parameter, N(0)=5/63 and D(0)=5/126 by the corrected exact beta calculation. For R small, use t=u/v and du=v dt in the already-folded formula. Let F_N(t),F_D(t) denote the nonnegative t densities before the Gaussian factor e^(−R²/t²). Both have F(t)=L t+o(t) as t→0+. Indeed on t<=1/2 the Gaussian after multiplying by the positive hyperbolic factor is at most exp(−v²/4). In the NN bracket, expand f(v+u)−f(v−u) at u=0 to 2u f'(v), bounded by 2u sqrt(2/p); in DD the bracket tends to 2f(v), and the sinh is first order in u. These give a uniform integrable bound for F(t)/t with polynomial v factors and finite p negative half moment. The exact slopes are

  L_N = 2 c0 I_N [2 B(3/2,5)] = 80/2079,
  L_D = 4 c0 I_D [10 B(5/2,4)] = 40/693.

Here the u/v slope factors before integrating are respectively v² f'(v) and v³ f(v), and the same s=sqrt(1+h)v, X=s² beta split yields the bracketed factors. For any such integrable density F, its Gaussian defect integral is

  ∫_0∞ F(t)(1−e^(−R²/t²))dt = L R² log(1/R)+o(R² log(1/R)).

On t<R the error is O(R²); on R<t<t0 replace the parenthesis by R²/t² with integrated O(R²) Taylor error using F=O(t). The linear density coefficient gives L R² log(t0/R), and the o(t) remainder has arbitrarily small normalized coefficient by reducing t0; the part t>=t0 is O(R²) by finite mass. Subtract each defect and form D/N. The exact coefficient is (L_D−L_N/2)/N(0)=16/33. Thus the ratio initially falls strictly below one half. This proof does not imply that it cannot turn at intermediate finite R.

## Ratios of the complete averaged physical amplitudes

Assume the exterior marker gives W(x)=f0(x)[g(x)−g(A)]>=0 for 0<x<A, not identically zero, supported in x<=delta<A. The common exterior orientation and the factor from x<0 cancel in the ratio. Integrate W(x)D(x/L) and W(x)N(x/L). For a fixed annulus away from zero, the narrow limit L→0 has the explicit equivalent

  (DD average)/(NN average) ~ (48/143)L² [∫W(x)x^−3 dx]/[∫W(x)x^−1 dx].

The compact annulus makes the pointwise large-R expansions uniform. If instead W is continuous at zero with W(0)>0, as in the centered original tents, the numerator is asymptotic to L W(0)∫_0∞D(R)dR (finite and strictly positive), but the denominator is asymptotic to L W(0) C_N log(A/L). This follows by t=x/L, dominated convergence for the inverse-cube D, and the elementary logarithmic averaging of N(t)~C_N/t. Thus the whole centered ratio tends to zero on the slower inverse-log scale, with exact leading coefficient [∫_0∞D]/C_N expressed as a convergent positive original-response integral; no elementary value of that integral is asserted.

For L→infinity and either marker class the full ratio is

  1/2 − (16/33)L^−2 log(L/A) [∫W(x)x² dx]/[∫W(x) dx]
      + o(L^−2 log(L/A)).

This follows by integrating the same two Gaussian defect expansions; x² log(A/x) is integrable and contributes only O(L^−2). In particular for f0=tent_(A/2) and g=tent_A the displayed weighted second moment is 7 A²/200, so the broad physical correction is −(14/825)(A/L)² log(L/A). These are statements about integrations at finite width followed by limits, not a different order of Schwinger cutoff removal.

The checker's rational Beta evaluations are exact and its compact quadrature is a separate sanity check (not a numerical proof or an intermediate-width monotonicity claim).
