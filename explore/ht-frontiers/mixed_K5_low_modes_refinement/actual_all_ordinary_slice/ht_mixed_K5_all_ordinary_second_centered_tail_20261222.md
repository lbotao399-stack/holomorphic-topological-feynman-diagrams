# Exact next centered tail terms for the two actual all-ordinary K5 labels

In J/4 set C=3π^(5/2)/224 and a=K+1/2. With modes k≥K,
for the centered label 3333333333 and actual neighbor 3243333342
respectively the complete finite-domain tails have asymptotics

 R_center = C/a⁴ − (37/22) C/a⁶ + o(a^-6),
 R_neighbor = C/a⁴ − (277/198) C/a⁶ + o(a^-6).

These are exact asymptotic coefficients; the formerly proved finite
upper and lower remain the separate explicit-error certificates.

Let j=k+1 and use Euclidean tangent Y,U at the hyperbolic root x,
with lengths P,Q,D=|Y−U| and cross=det(Y,U). The reference
tangent probability density is exp[-(P+Q+D)]/(4π²/7).
Write μ=E[P²]=E[Q²]=E[D²]; equality follows by unimodular
transformations exchanging the three sides. Thus E[Y·U]=μ/2.
The Fourier transform of exp(-|Y|) is 2π(1+|k|²)^(-3/2),
so insertion of |Y|² differentiates this factor by -Δ in the
convolution. In radial integrals the ratio for μ is
  [6/9−30/(9·11)]/(1/7)=28/11.

The root probability has density proportional to P0³P3³P5³.
For the centered W=P0P3P5, put g=grad log W. The Hessian identity
for each log-Poisson function gives Δ log W=−3. The null-anchor
inner products give |g|²=9−8(2P0P3+P0P5+P3P5), because the
directional correlation equals 1−4(1−e_i·e_j)P_iP_j.
Exact ratios of the same positive star identity give
 E[P0P3]=1/6, E[P0P5]=E[P3P5]=1/3; hence E|g|²=1.
Tangent angular averaging at second order in 1/j yields:
 - site Hessian average μ Δ log W/2;
 - squared linear site term 3μ |g|²/4 (from E|Y+U|²=3μ);
 - volume Jacobian average μ/3, from the two sinhc factors.
Thus their combined root-averaged second coefficient is −5μ/12.

The hyperbolic law of cosines gives
 j h_yu = D + cross²/(6D j²)+o(j^-2) at D>0.
Indeed its order j^-4 coefficient for h_yu² differs from the
Euclidean one by cross²/3. The set D=0 has zero measure.
The tangent expectation E[cross²/D] is 14/11. To evaluate, relabel
the distinguished side D as the fixed tangent baseline of length d,
with third point in elliptic coordinates (η,ν) about the two foci:
the perpendicular coordinate is (d/2)sinhη sinν, and the third
point area Jacobian is (d²/4)(sinh²η+sin²ν). Perimeter is
d(1+coshη). Integrating d and ν as positive integrals gives numerator
  90π² ∫_0^∞ sinh²η (sinh²η+3/4)/(1+coshη)^7 dη.
With t=tanh(η/2) the last integral is
  (1/64)∫_0^1 [16t⁴(1−t²)²+3t²(1−t²)^4]dt.
Divide by 4π²/7 to obtain 14/11. The center mode relative second
coefficient is therefore −5(28/11)/12−(14/11)/6 = −14/11.

For the neighbor, the exact tilt difference is cosh(s_u−s_x)−1,
so its extra mode relative second coefficient is
 E[(grad s·U)²]/2 = μ E|grad s|²/4 = 14/33.
Here |grad s|² = 4P0P3 follows from the axial Fermi metric
(equivalently the difference of the two unit Poisson gradients).
The two relative second mode coefficients are thus −14/11 and −28/33.

Dominated second-coefficient convergence: after simultaneous
antipodal averaging of the two tangent vectors, divide the shifted
integrand minus its leading term by j^-2. The exact positive majorants
from the finite centered lower/upper proofs bound the difference in
absolute value by the root density times e^-T times a polynomial
in T=P+Q+D multiplied by exp(4T/j), where j≥8. For the upper use
cosh(4T/j)−1≤(8T²/j²) exp(4T/j); for the lower use the previously
proved exponential comparison with loss (3/2)T²+T³ exp(T/j)/6.
These bounds apply to both true sets of site rows (total power 3),
retain every ideal root point, and integrate by homogeneity.
Consequently the local Taylor expansions give the stated integrated
mode coefficients, with o(j^-2) inside the leading relative mode.

The leading mode is 4C j^-5. With a=K+1/2, the Laplace sum and
t/[2sinh(t/2)]=1−t²/24+o(t²) give
 Σ_(j≥K+1) j^-5 = 1/(4a⁴)−5/(24a⁶)+o(a^-6).
Also Σ j^-7 =1/(6a⁶)+o(a^-6). Thus add −5/6 from the discrete
recenter to 2/3 of the relative second mode coefficient, as claimed.
