# An independent six-loop terminal integration

For the [three-dimensional ladder](../../explore/circuit-general/source-support/ladder.md)
at six loops I obtain the signed bare value
$$
 \frac{1444461228639589}{2169274855587840000}
 -\frac{8716740003749}{1506440871936000}\zeta(3)
 +\frac{41}{9081072000}\zeta(3)^2
 -\frac{333043807}{64377815040}\zeta(5)
 +\frac{6092549}{527155200}\zeta(7).
$$
The calculation below uses inversion and a finite Gaussian moment
for the first integration, seven separate scalar inputs for the
middle reduction and real Euler equations for the last integration.

## Normalization

In [the signed density](2026-12-13-dipole-support.md#calculation-of-the-minor)
one may omit the fourth marked column instead. On the skew products
this multiplies the absolute determinant by $p_4/p_3$, by the radial
relation. For instance on the last two rows with $y=y_d$ use the
three complementary columns $(0,y),(0,z),(z,0)$ for any $z$ with
$\det(x,y,z)\ne0$. The absolute determinant on these and the three
symmetric columns is $\det(x,y,z)^2$, the same as for their exterior
images. Together with the tridiagonal pivots this gives magnitude
$(p_1p_2p_3 R)^{d-1}p_2(x+y_d)_3/U^{d+3}$ after dividing by
$p_4 U^3$. The orientation there is negative at $d=5$.

Use the totals $A_i,B_i,C$ with cycle columns
$h_0+h_i,-h_i,-h_0$. The determinant derivative in each direction
is the adjugate paired twice with the column. Hence twice the
numerator $N$ is $(\partial_{A_5}+\partial_{B_5}-\partial_C)U$.
The three merges on $A_1,A_5,B_5$ yield factors $1/5,1/6,1/6$
and their powers are $6,7,7$ respectively. The merged $C$ has
power two. All other arms have power one and the four rungs have
power five. Here a power $a$ means $t^{a-1}dt$.

Use integration by parts on $U^{-8}$ with a fixed section outside
these three derivatives. The boundary terms vanish since each
differentiated resistance has power between two and seven and
$U$ has positive intercept and slope. The result lowers one power
at a time, multiplying its Gamma factor by the corresponding
recurrence factor. Including the signs, the common factor before
the position integrals is
$$
 -\frac{\Gamma(6)\Gamma(7)^2\Gamma(5)^4}
 {16\cdot5\cdot6^2\Gamma(8)}
 =-\frac{\Gamma(5)^5\Gamma(6)^2}{16\Gamma(8)}.
$$
Changing the sign of the zeroth cycle identifies the metric with
the grounded Laplacian of the two hubs and a path of five points,
so the lowered powers are directly the position powers. Every
proper cluster has a strict margin by the checks below.

## The outer point by inversion

Put $q=8$, $d=5$ and fix the hubs at zero and a unit vector $e$.
Write $w$ for the fourth point, $a=|w|^2$, $b=|w-e|^2$. The fifth
point $y$ has propagator powers $(u,v,d)$ to $0,e,w$ respectively.
Use $(u,v)=(6,7),(7,6),(7,7)$ with signs $+,+,-$. Inverting $y$
at zero gives the integral
$$
 a^{-d}\int\frac{d^{2q}z}{\pi^q}
 \frac{|z|^{2L}}{|z-e|^{2v}|z-w/a|^{2d}},\qquad L=u+v+d-2q .
$$
Combine the two denominators with parameters $t\xi,t(1-\xi)$.
The Gaussian center is $\mu=\xi e+(1-\xi)w/a$ and its constant
mass is $\xi(1-\xi)b/a$. With the Gaussian divided by its mass
integral, the average of $|z|^{2L}$ is
$$
 \sum_{j=0}^L\binom Lj
 \frac{\Gamma(q+L)}{\Gamma(q+L-j)}t^{-j}|\mu|^{2(L-j)}.
$$
This follows by differentiating $(1-s/t)^{-q}
\exp(s|\mu|^2/(1-s/t))$ at $s=0$. Use multinomial exponents
$i,h,k$ of sum $L-j$ in
$|\mu|^2=\xi+(1-\xi)/a-\xi(1-\xi)b/a$.
Integrating first $t$ and then $\xi$ gives the additional factor
$$
 (-1)^k\binom{L-j}{i}\binom{L-j-i}{k}
 \frac{\Gamma(v+d-q-j)}{\Gamma(v)\Gamma(d)}
 \mathrm B(q-d+j+i+k,q-v+j+h+k).
$$
All these Gamma and beta arguments are positive. Including both
original unit powers at the fourth point the monomial is
$a^{-m}b^{-n}$ with
$$
      m=1+q-v+j+h+k,\qquad n=1+v+d-q-j-k .
$$
The signed sum has coefficient $1/86400$ on
$(2,5),(3,4),(4,3),(5,2)$ and $-1/172800$ on
$(4,5),(5,4),(5,5)$.

## Endpoint reduction and Euler equations

In [the graph 163 edge order](../../explore/circuit-general/bulk3-angular/path-end/README.md#dual-path-with-two-fixed-hubs)
the position powers are
$$
           (5,m,n,1,1,5,14-m-n,1,6,1,1,5).
$$
The hub power completes the degree to 40. Cancel the product of
the new Gamma factors when converting to the scalar input as the
endpoint code will reinsert them. The common denominator is 691200.
For all three original and seven final arrays the [replay](2026-12-13-source-support-six.py)
checks the inequality
$\sum_{ij\subset S}p_{ij}<8(|S|-1)$ on every proper vertex subset
with at least two members. These are the strict convergence tests
for the homogeneous position periods.

Use the reversed candidate order and solve separately on all
seven targets. The full rational comparison has 831 rows and
246 selected columns, giving 60 terms in 58 ladder groups after
permuting the hubs. The 11,178 plane rows enter the
[real Euler equations](../../explore/circuit-general/zigzag-angular/ladder_regulator.md).
Every pole coefficient vanishes. The [receipt](2026-12-13-source-support-six.json)
includes the identities on the original calibration rows and
the exact finite part. This calculation shares the endpoint
function library with the main evaluation.

~~~sh
python3 -B 2026-12-13-source-support-six.py | cmp - 2026-12-13-source-support-six.json
~~~
