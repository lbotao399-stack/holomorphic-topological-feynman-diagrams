# Exact NN pin reduction and logarithmic physical marker kernel

For the solved third actual marker-positive NN label (D,D,N,D,D,N; NN ears; N,N,D exterior), the old absolute-ratio density at zero is exactly C0=20/189. For its actual contrasting equal-chord NN label (D,N,D,N,N,N with same ears/exterior) it is zero by the directed-image coarea row cancellation, not by numerics.

This fixes the following native scalar integral exactly. With K_t(R), α=1+t²R from the canonical mixed chart,
  ∫ K_t(R) √R/α dR dt = 25π/3072.
Indeed at x1=0 the Wick factor is one, both real sign branch radial integrals have k=t²+1/R=α/R, and λ=8pR/α. The compensated difference is now NN sum 2fλ(y) after sign mark. Thus the canonical mixed pin equals (8/π) F_1(1) times the displayed native integral, where F_1(1)=128/315. The active pin is (10/3π)F_1(1) B(3/2,7/2)=10/189. Directed-image cancellation of the contrasting branch gives J_pin=E_pin/2. Their ratio yields 25π/3072. Equivalently eliminating R gives the elementary-value positive integral
  ∫₀¹ dt∫_{t(1−t)}^∞ t Φ(t+t(1−t)²/w) / [(w+(1−t)²)^(3/2)(w+t²)^(5/2)] dw = 5π/6,
because the R integral contributes B(5/2,5/2)=3π/128 to 5/(12π). This equality follows from the physical row identity, not a fit to quadrature.

For the solved NN label, physical marker density ρ(u) is strictly positive for u≠0 and has logarithmic pin
  ρ(u) ∼ [5/(189 A)] log(A/|u|)   as u→0.
To see this, the positive folded ratio f_NN(w) tends to C0 as w↓0, hence T(W)=∫_W^∞ f_NN(w)dw/w ∼ C0 log(1/W). Convergence at the pin follows from normalized Gaussian dominated integration: the direct ratio precision k≥(1−w)^2/R gives bare prefactor O(√R); the extra parameter w²/k remains uniformly bounded by splitting t≤w/2 from t>w/2 and using R<1/[t(1−t)], with t≥1/2 elementary. The native K has finite √R moment from the earlier bound. The physical marker density is ρ(u)=(4A)^−1∫₀^(1/2)(3−4v) T(|u|/(A v))dv. The v weight has unit mass, and positive finite-ratio tail bounds and ∫₀^(1/2)|log v|dv<∞ transfer the leading logarithm with coefficient C0/(4A).

In particular the original centered Gaussian response has
  K_NN(L,0) ~ [5√π/189](L/A) log(A/L)  as L/A→0.
This is the actual same-source coefficient and holds for the named NN branch, including original exterior tents. It contrasts both solved DD labels, whose physical old1 marker density stays bounded at zero and has a linear narrow-width law, and the contrasting NN branch, whose vanishing pin rules out the same nonzero log coefficient. No assertion is made about the first surviving width term of that contrasting NN branch.

For locally unbounded old1 profiles the additional log at zero is substantive: for this solved NN label an ordinary nonnegative integrable marker is finite near zero exactly when it is integrable against log(A/|u|) there. Bounded profiles remain finite. This is a statement about its resolved physical marker functional, not an unfurled real-integrand absolute convergence claim.
