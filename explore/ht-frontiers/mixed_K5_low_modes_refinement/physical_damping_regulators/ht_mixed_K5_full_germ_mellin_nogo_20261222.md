# Unconditional all-log no-go for fixed compact BV radial profiles

No bounded compact BV radial profile ψ (including sign-changing ones)
can match all of the centered ordinary Abel logarithms and the
leading mixed Abel logarithm in the same retained normalization.
This uses a Mellin injectivity argument and does not require any
density or nonvanishing theorem for the ordinary Taylor orders.
It concerns only fixed profiles of original perimeter L/δ; other
regulators or δ-dependent profiles are not ruled out.

Use the actual centered ordinary carrier 3333333333. Let V(l) be
its physical perimeter volume stripped of the ordinary angular
kernel −log(1−e^(−L)), retaining the exact exterior constant.
As proved in the actual radial-normal volume discussion, V has
a convergent even expansion Σ v_r l^(4+2r) at zero, is real
analytic at every l>0, is nonzero and nonnegative, and is bounded
on the positive real line (the centered site star is integrable).
For clarity the analytic continuation here is only to complex
neighborhoods of each compact positive real segment: the exact
cosine-law chart gives a radial derivative at least 1/2 and has
an analytic inverse uniformly over the compact tangent directions.
The exact root-dependent site ratios are uniformly analytic there
via their null-vector form, and bounded by the same integrable
root star. Near zero antipodal averaging gives the even volume series. Only local analyticity at the origin and near each compact positive segment is used.

For the uniform geometry, parameterize a joint normal ray by (rY,rU) with P+Q+D=1, where P=|Y|, Q=|U| and D=|Y−U|. The hyperbolic cosine law writes cosh(h)−1 as
  [cosh(r(P−Q))−1]+(1−cos γ)sinh(rP)sinh(rQ),
where γ is the angle between the two tangent vectors. Since D²=(P−Q)²+2PQ(1−cos γ), this is (rD)²/2 times a convex combination of two analytic positive sinc-hyperbolic factors, with bounded weights even as D→0. Thus h=2 asinh(rD sqrt(F(r))/2) on the positive real radius and has a uniform local analytic extension there (with h=0 at D=0). The perimeter derivative is at least P+Q≥1/2, using convexity of hyperbolic distance along both rays from a common root. Its inverse is therefore analytic in uniform neighborhoods for compact perimeter ranges. Site ratios in exact hyperboloid coordinates depend on cosh(rP)−a sinh(rP), |a|≤1, which is uniformly bounded away from zero on compact real ranges and consequently on a small common complex neighborhood. This supplies the same integrable root-star domination after complexification. The positive full centered carrier is integrable by the ordinary full-site star identity. No global complex half-plane convergence is presumed.

The physical mode with j=k+1 is exactly j^-1∫e^(-jL)dV(L).
For each p=4+2r with v_r≠0 the retained Abel logarithm coefficient
at t^p log(1/t) is +v_r by the Laplace/polylog readout. The native
omitted hard-cut log has the same coefficient +v_r from integrating
−log(1−e^-L)dV. Stieltjes transfer to a retained radial profile
gives −p v_r μ_p, where μ_p=∫ψ(s)s^(p−1)ds.
Hence if ALL ordinary logarithms match, then μ_p=−1/p whenever
v_r≠0. This statement is vacuous at zero coefficients.

Set w(s)=ψ(s)+1_[0,1](s), a fixed compactly supported BV function,
and let dw denote its Stieltjes derivative on the positive half-line
with any convention at s=0. Define
  H(δ)=∫ V(sδ) dw(s).
For small δ the series of V converges uniformly on the support;
the coefficient of δ^p is v_r ∫s^p dw = −p v_r ∫w(s)s^(p−1)ds,
which vanishes for every p above, whether or not v_r is zero.
Thus H≡0 locally. In fact H is real analytic on the entire
positive real axis: for each fixed δ0>0 use the holomorphic
extensions of V on an open neighborhood of the compact segment
[0,Rδ0], where R bounds the support. A common neighborhood of δ0
then keeps sδ in that open set for every s; local boundedness and
finite total variation justify integration. Analytic uniqueness
therefore gives H(δ)=0 for every δ>0.

For real −4<z<0 the Mellin integral
  M_V(z)=∫_0^∞ δ^(z−1)V(δ)dδ
is finite and strictly positive, by the leading O(δ⁴) at zero
and boundedness at infinity. Integrating H against this same weight
and changing variables at each s>0 is legitimate by absolute Fubini:
the total variation costs at most M_V(z)∫s^(−z)|dw|(s)<∞.
Any atom at zero is irrelevant since V(0)=0. It follows that
  0=M_V(z)∫_(s>0) s^(−z) dw(s).
The function ∫_(s>0) s^p dw(s) is holomorphic on Re p>0 (powers
times any fixed number of log factors are bounded on compact
subsets of that half-plane). It vanishes on real p in (0,4),
hence everywhere there. Thus all positive integer moments of dw
vanish. Polynomials with zero constant term are uniformly dense
in continuous functions on [0,R] vanishing at zero, so dw is
supported at zero. Consequently w is constant almost everywhere
on the connected positive half-line, and compact support forces
w=0. The ONLY matching bounded BV profile for all ordinary logs
is therefore ψ=−1_[0,1] a.e.

But this profile has μ5=−1/5, different from the already exact
mixed leading-log requirement μ5=−21/160. This proves the stated
unconditional no-go without subtracting analytic counterterms
(they do not affect any logarithmic coefficient), and without
requiring infinitely many ordinary coefficients to be individually
located. The previously constructed profiles matching finitely
many specified logs are unaffected.
