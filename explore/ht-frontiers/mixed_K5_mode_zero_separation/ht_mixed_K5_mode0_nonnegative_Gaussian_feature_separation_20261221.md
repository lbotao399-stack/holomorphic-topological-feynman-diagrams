# Exact nonnegative continuous separation for the projected mode0 kernels

Canonical fixed real mixed K5 at Schwinger 2244343341, genuine
projected mode0. Companion to the S^5 signed Riesz theorem.
No new finite endpoint or practical low-rank threshold is claimed.
The affine-positive obstruction for the raw A-kernel does not
apply to these full pair kernels.

## Same positive feature family for the two kernels

Lift p in the unit disk to xi=(p,R omega) on S^5 with omega
uniform on S³ and R=sqrt(1-|p|²). The two kernels in genuine
mode0 are averages of (1-xi dot eta)^-1 and
2^-1/2 (1-xi dot eta)^-1/2 respectively. Gamma-Laplace
integration and the Gaussian completion of square give
[
 e^{-t(1-\xi\cdot\eta)}
 =\mathbb E_{g\sim N(0,I_6)}
 e^{-t+\sqrt t\,g\cdot\xi}
 e^{-t+\sqrt t\,g\cdot\eta}.
]
Indeed the product has Gaussian mean
(e^{-2t+t|\xi+\eta|²/2}). Let g_parallel be the planar
Gaussian coordinates and rho the norm of the other four.
After averaging each site's S³ direction independently the
same exact feature for both pair kernels is
[
 \Phi_{t,g_\parallel,\rho}(p)=
  e^{-t+\sqrt t\,g_\parallel\cdot p}\,
  \Omega(\sqrt t R\rho),\qquad
 \Omega(a)=\frac2\pi\int_0^\pi e^{a\cos\theta}\sin²\theta\,d\theta
          =\sum_{j\ge0}\frac{(a²/4)^j}{j!(j+1)!}.
]
Thus (F=\int\Phi(p)\Phi(p')d\lambda_F) and likewise for G
with the same feature family. The positive product measures
are standard two-dimensional Gaussian in g_parallel, chi4
in rho (density rho³ e^-rho²/2 divided by 2), and respectively
dt or (dt/\sqrt{2\pi t}) in t. Exact Gaussian symmetry leaves
only four feature parameters. Tonelli justifies all integrations.
This is an actual symmetric nonnegative separability, not
merely a positive-semidefinite kernel with signed eigenvectors.

## Positive compact feature truncation with explicit loss

First truncate t<=T. On a physical projected compact body with
R>=h, the spatially integrated F defect has the exact same
bound as the positive Neumann remainder in the companion note,
with K replaced by 2T:
[
 \int_{	ext{partner}} (F-F^{T})d\Omega_{S^2}
 \le \frac{2\sqrt\pi}{3(h²/\pi²)^{3/2}(2T)^{3/2}} .
]
Here a fixed-site angular Den=1-(1+xi dot eta)/2, and the
time-tail exponential is e^-2T Den. For G the defect is further
bounded by 1/sqrt(2 pi T) times the F defect using the weight at
t>=T. Thus the same positive relative pair-collision analysis
gives O(T^-3/2) and O(T^-2) integrated compact errors. Site
density caps, compact masses and other pair caps convert this
to triple-product errors by positive telescoping. At T increasing,
these estimates do not add an unbounded survival factor outside
the physical compact region; that region is covered by the
separate previously verified terminal tails.

Next truncate the Gaussian to |g_parallel coordinates|<=M
and 0<=rho<=M, M>2 sqrt(T). Outside this rectangle implies
Euclidean |g|>M. For fixed t,xi,eta the Gaussian
conditional integrand is nonnegative and exactly a standard
normal translated by (sqrt t(\xi+\eta)), whose norm is at
most 2 sqrt(T). Hence the omitted part for both kernels is
at most their respective time-truncated kernel times
[
 e^{-u}(1+u+u²/2),\qquad u=(M-2\sqrt T)^2/2 .
]
This is the exact six-dimensional radial Gaussian tail at the
smaller safe radius M-2 sqrt(T), applies before averaging
the angular variables, and requires no uniform bound on
individual exponential features.

## Directed finite nonnegative rank on the retained feature box

Use s=sqrt(t), so the two time measures become respectively
2s ds and sqrt(2/pi) ds. The bounded box has
s in [0,sqrt(T)], each planar Gaussian coordinate in [-M,M],
and rho in [0,M]. The log feature is
(-s²+s g_\parallel\cdot p+\log\Omega(sR\rho)).
The absolute derivative of log Omega for a>=0 is at most 1:
it is the mean of cos(theta) under positive exponential tilt.
Thus on a feature cell of widths
Delta_s, Delta_g (both planar coordinates bounded by that width),
Delta_rho, the log feature differs across the cell by at most
[
 L_c=(2\sqrt T+(\sqrt2+1)M)\Delta_s+
       \sqrt T(\sqrt2\Delta_g+\Delta_\rho).
]
Use any one feature at a point in each cell, inflated/deflated by
e^(±L_c) as a uniform pair of positive single-site features.
Multiply the product by the exactly normalized positive cell
mass (or its directed bounds). This gives finite
entrywise lower and upper nonnegative-rank matrices for the
truncated pair kernels. Relative cell loss at most e^(2 L_c)
between representative and true feature products, or e^(4 L_c)
between its upper and lower products, holds pointwise in p,p'.
It preserves a monotone lower if disjoint feature refinements
reuse the max of parent lower and directed sum of its children.

Given finite positive features, the three-site product integral
contracts positive single-site matrices
(\int \Phi_\alpha\Phi_\beta\,d\mu_i\).
There are no signed monomial moments to discard or
catastrophic signed MPS cancellation. This genuinely avoids a
3-site spatial grid once the site feature moments are available.
However the uniform feature-box rank for each t/Gaussian cutoff
can be large: with M of order sqrt(T) and independent widths
chosen from a single required log error, a crude uniform rank
bound scales as T^4 times inverse log-error to the fourth.
No numerical competitiveness follows from existence;
use sparse/adaptive quadrature or structural factorization
to reduce it. The signed common disk Riesz basis remains a
different compact route at O(L²) rank.
