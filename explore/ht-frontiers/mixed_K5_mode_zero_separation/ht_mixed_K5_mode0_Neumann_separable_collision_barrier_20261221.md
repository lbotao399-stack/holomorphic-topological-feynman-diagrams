# Positive polynomial mode0 contraction and sharp collision degree barrier

Canonical fixed real mixed K5, mode0 on a compact subset of the
already verified projected chart. This is independent of the
signed S^5 harmonic separation and the B52 sparse spatial scout.
No finite period gain is asserted.

## Positive directed degree truncation with separable moments

For a projected site z=(p_x,p_y,R), z is a unit upper-hemisphere
vector. Pair A=(1+p dot p')/2 and B=RR'/2. Then
A±B in [0,1] by Cauchy on the two sphere vectors (flip either R
sign for the minus). Thus (S=A+B\cos\theta\) lies in [0,1].
For ordinary F and half G use the exact integral representations
of the spherical Riesz companion note. Their finite monotone
geometric truncations before integration are:
[
 F_K=\sum_{r+j<K,\; j\;\mathrm{even}}
        \binom{r+j}{j}\mu_j A^rB^j,\quad
 G_K=\sum_{r+j<K,\; j\;\mathrm{even}}
        c_{r+j}\binom{r+j}{j}\mu_j A^rB^j.
]
Here (mu_{2m}=\operatorname{Cat}(m)/(2\cdot4^m))
by integration of sin²*cos^(2m) against dtheta/(2pi), and
(c_n=\binom{2n}{n}/4^n) is the arcsine moment. They are
pointwise positive, no term of the unintegrated geometric
series was discarded with a negative sign, and each is a
lower of its full pair function. Thus their product is
a genuine increasing mode0 lower without a spectral sign assumption.

Expand A^r by the multinomial theorem over
(1,p_xp'_x,p_yp'_y); every pair term is a scalar rational
coefficient times identical site monomials
(p_x^a p_y^bR^j) at the two ends. The pair coefficients
are nonnegative, although individual site monomial integrals
may be signed. The whole polynomial product contracts three
finite arrays of regular one-site moments (for a site multiply
the two incident monomials), rather than a 3-site spatial grid.
Alternatively eliminate R^j by the polynomial relation
(R²=1-p_x²-p_y²) for even j, reducing the per-site polynomial
span to total degree K-1 dimension K(K+1)/2; signs then enter
pair matrices as well. Exact or outward signed arithmetic on
all terms is required, never discard a negative monomial integral.
The pair polynomial is positive without any claim that the
separable expansion is coefficientwise positive in all coordinates.

## Exact compact approximation order, including coincidences

Assume all site heights R>=h>0, and their compact sheet
densities are bounded relative to ordinary S² area.
Write (D=1-A-B=(1-z\cdot z')/2) and
(\kappa=h²/\pi²).
On theta in [-pi,pi],
(1-S=D+B(1-\cos\theta)\ge D+\kappa\theta²),
using (1-\cos\theta\ge2\theta²/\pi²).
Also (sin²\theta\le\theta²) and (S^K\le e^{-K(1-S)}).
For fixed z, the full S² relative area marginal is (4\pi,dD).
Thus the uniform integral of the ordinary defect over the
compact partner site, before bounding its density, is no greater than
[
 2\int_0^1 dD\int_{-\pi}^{\pi}
 \frac{\theta² e^{-K(D+\kappa\theta²)}}{D+\kappa\theta²}d\theta
 \le \frac{2\sqrt\pi}{3\kappa^{3/2}K^{3/2}}.
]
For the last step scale D=t/K and theta=v/sqrt(K kappa),
extend to t>=0,v real, and integrate
(v²e^{-(t+v²)}/(t+v²)); the Laplace integral of the denominator
gives exactly sqrt(pi)/3. The other two pair factors are uniformly
bounded on this compact height domain (F<=1/B<=2/h² and G<=F).
A three-edge telescoping product gives a uniform compact
mode0 deficit O(K^-3/2) with an explicit constant depending
on h, masses and density caps. For the half pair alone the
pointwise defect is at most c_K times the F defect (all higher
homogeneous moments are positive and c_n decreases). The
elementary factor bound (c_K\le(K+1)^{-1/2}) follows by
induction from its ratio (2n+1)/(2n+2). So its integrated
component has O(K^-2).

These exponents cannot be uniformly improved for these unaccelerated
truncations even on strictly interior charts. Suppose the paired
site densities are bounded below on a common nonempty interior
open set; this holds for the actual compact physical profiles.
Inside a smaller open set, keep D comparable to 1/K and
|theta| between fixed positive multiples of K^-1/2.
The geometric remainder S^K/(1-S) is at least c K,
sin²theta comparable to K^-1 and the angular length comparable
to K^-1/2. The actual site-pair area of that collision tube is
comparable to K^-1, hence full integrated defect >= c K^-3/2.
For the half edge restrict the sum of missing degrees to
K<=n<=2K and use (c_n\ge(4n+1)^{-1/2}), also by its exact
ratio. There are K positive terms at this same scale; their
geometric sum is at least cK. This gives integrated defect
>=cK^-2 for the half edge in isolation. For the complete
mode0 product multiply an ordinary defect by the other
two truncated factors, each at least its constant 1/2.
Thus the product compact deficiency is really Θ(K^-3/2)
under the positive interior overlap hypothesis.
This is a barrier to an exponential claim for the plain
geometric degree cutoff, not for accelerated Riesz bases.

## Sharp obstruction to one simple nonnegative separation

The basic A-kernel ((1+p\cdot p')/2) by itself has no
symmetric nonnegative Gram separation, even over countably
or continuously many latent features, on a planar disk of
radius r>1/sqrt(2). Indeed if
(A=\int f_\omega(p)f_\omega(p')d\omega) with f>=0 then
the map into the feature Hilbert space has exactly the
three-dimensional span of the Gram kernel, so
(f_\omega(p)=a_\omega+b_\omega\cdot p) almost everywhere.
To justify a common null set, first take a countable dense
set of p and three fixed spanning feature vectors; their
Hilbert equality yields those affine representations, with
pointwise positivity on the dense set for almost every omega.
Consequently (a_\omega\ge r|b_\omega|) almost everywhere.
Comparison of coefficients requires
(int a^2=1/2) but (int|b|²=1), so r²<=1/2.
The threshold is sharp: the four affine features
(1/(2\sqrt2)\pm p_x/2, 1/(2\sqrt2)\pm p_y/2)
work exactly for r<=1/sqrt(2). This obstruction does not exclude
nonnegative factorization of the full F,G kernels, nonsymmetric
latent models, or approximate schemes. It explains why extending
the obvious symmetric positive affine seed to all ideal directions
cannot by itself close mode0 with small positive rank.
