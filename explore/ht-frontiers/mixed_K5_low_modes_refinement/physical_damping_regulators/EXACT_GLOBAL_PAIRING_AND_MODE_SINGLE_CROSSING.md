# Actual global x/y exchange reduction and a one-crossing mode test

This is an exact mapped difference in the original normalized
physical mixed K5 shape chart for E=1344344331 and A=2244343341.
It is independent of any ideal-cap or large-radius approximation.
It works mode by mode and for finite positive mode weights.
It gives certifiable signed partitions, not a total sign.

## True mapped ratio

In chart anchor order (A0,A3,A5) the A site exponent rows are
x=(3/2,1/2,1), y=(3/2,1,1), u=(1/2,2,1).
For E relative to A the exact site tilt is
 r=exp(s_x−s_y)=sqrt[P3(x)P0(y)/(P0(x)P3(y))].
The x/y site exchange reverses this tilt. This exchange is
an exact area-preserving change on the full physical shape
domain; to use it locally, the cell must be paired with its
actual x/y image, not treated as pointwise invariant.

The A ratio under this exchange is the PRODUCT of its site
tilt sqrt[P3(x)/P3(y)] and the exact half-edge factor ratio.
Indeed the product n=z_xy z_xu z_yu is invariant, but which
edge is half changes from yu to xu. Given finite positive
mode weights b_k (the weighted Abel prefix uses b_k=(k+1)^5),
put

 f(z)=z^(-1/2) Σ_k b_k n^k J_k(z²).

Then the swapped A density divided by the original A density
is W=sqrt[P3(x)/P3(y)] f(z_xu)/f(z_yu).
Consequently the exact pair contribution E−A, divided by the
positive original A density, is

 (r−1)(1−W/r),
 W/r=sqrt[P0(x)/P0(y)] f(z_xu)/f(z_yu).

No invariance of the half edge under x/y is invoked; its full
change, including its β parameter, is precisely the f ratio.
This identity can be used on an ordered fundamental domain,
e.g. s_x>s_y, with the opposite chamber counted by the pair.

## Conditional mode and prefix tests

For a single mode let m_1=z_xu²,m_2=z_yu².
If m_1<m_2, the ratio J_k(m_1)/J_k(m_2) is nondecreasing in k:
it is the mean of
 sqrt[(1−m_1 T)/(1−m_2 T)]
in the probability law with density proportional to
 T^(k−1/2) sqrt[(1−T)(1−m_2 T)] on [0,1].
The tested function is increasing, and increasing k tilts
by an increasing positive function of T. The covariance
identity gives the stated monotonicity, also at m_2=1 by
finite positive integrals. For m_1>m_2 the ratio decreases.
Thus W_k/r is monotone in k at every fixed shape, with the
direction depending on which of the two physical distances
is larger. In particular the paired sign changes at MOST
once as k increases, apart from equality points. For a
finite prefix its W/r lies between the two endpoint values
of W_k/r, since the J ratios are averaged with the exact
positive denominator weights b_k n^k J_k(m_2).
This supplies rigorous pointwise certificates for the entire
prefix on shapes where both endpoint W/r values are on the
same side of one. It does not assign a sign to the remaining
transition band or rank the full integrals.

## Strict signs in the actual finite domain

Take x,y,u on the actual A0–A3 geodesic with s_x>s_y.
There P0(v)=exp(−s_v)/2. If u lies below both in axial s,
then h_xu−h_yu=s_x−s_y, so the bare z^(-1/2) ratio exactly
cancels the sqrt(P0(x)/P0(y)) ratio. But z_xu<z_yu makes
every actual J_k(z_xu²) strictly larger, hence W_k/r>1 and
the paired E−A sign is strictly negative for every mode.
If u lies above both, the bare factors instead give
exp[−(s_x−s_y)]<1 and the J ratio is smaller than one,
so the paired sign is strictly positive for every mode.
Both strict signs persist on open subsets for any fixed finite
prefix. Thus the true global mapped comparison is useful
for signed separation, but cannot prove a pointwise total
order by permutation pairing alone. No numerical prefix or
integrated sign is claimed.

The conditional mode test complements the [signed true-radial tail](ht_mixed_K5_abel_true_radial_tail_20261222.md). Neither proves the sign of the fully integrated physical comparison.
