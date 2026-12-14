# Two exact integrations at any vertex of degree four

Consider an elementary [one-corner disk](disk_map.md) of even
positive size and an interior vertex of degree four. At fixed
effective lengths on deleting the vertex, the two remaining
variables have a rectangular range. Their density is a common
positive kernel times a polynomial of degree at most one in
each variable. The polynomial is **constant** if the moving
corner is absent from the four neighbours. Both integrations
use iterated integrals of length at most two on a curve of
genus at most one.

At six interior vertices this applies in 165 ways to the 52
elementary disks. In all 67 choices on the 23 disks with
[both signs](signs.md), both signs survive these two integrations.
The other 98 choices retain their strict signs. This reduction
is different from integrating the [three spoke fractions](spoke.md).

## A rectangular range

Number the four neighbours cyclically starting with the moving
corner if present. These four sides are present and both diagonals
are absent by the absence of separating triangles. Call the four
spoke weights $t_i$, and use
$$
 S=\sqrt{\sum_i t_i},\quad r_i=t_i/S,\quad \sum_i r_i=S,\qquad
 a=r_1r_3,\quad b=r_2 r_4,\quad z=r_1r_2,\quad w=r_1r_4 .
$$
Eliminate the central vertex. The effective graph acquires the
diagonals of weights $a,b$ and each of the four sides receives
$r_i r_j$ in addition to its previous weight. Write $u_{ij}$
for these new side totals. If the side is exterior it carries
no variable, and we use $u_{ij}=+\infty$ only in the bounds
below. All remaining edges are unchanged.

Fix the effective weights. The range is exactly
$$
       \frac{ab}{u_{34}}<z<u_{12},\qquad
       \frac{ab}{u_{23}}<w<u_{14}.                              \tag{1}
$$
Indeed the complementary pair products are $ab/z,ab/w$.
The positive spokes are recovered uniquely, since
$$
 r_1=\sqrt{zw/b},\quad r_2=z/r_1,\quad r_3=a/r_1,\quad r_4=w/r_1,
 \qquad
 S=\frac{zw+bz+bw+ab}{\sqrt{bzw}}.
$$
The Jacobian of the spokes from $r$ is $2S^4$ by a rank-one
update. The absolute volume in $r$ is
$\tfrac12 da\,db\,d\log z\,d\log w$ by the log determinant.
The side translations have unit Jacobian. The common radial
field becomes ordinary dilation of all effective weights and
$z,w$. Thus the same factor $S^4$ applies when the effective
weights use their radial volume and the last two variables
use $d\log z\,d\log w$. One can first fix any effective edge
as section.

## The polynomial

Let $f$ denote the original oriented scalar against radial
volume, including the numerical constants. Then
$$
        S^4 f\, d\log z\,d\log w
          =\frac{C_0+C_1 z+C_2 w+C_3 zw}{S^3}\,
                                       d\log z\,d\log w,         \tag{2}
$$
where the four coefficients depend only on the effective graph
and the motion. If the moving corner is absent, only $C_0$
can occur.

To prove this, use the extended differential including the
motion parameter $\eta$ as in the
[restricted Pfaffian](../planar/triangle/support.md#an-internal-scale-direction).
Write $\lambda_i=r_i/S$ and let $M$ be the effective grounded
matrix away from the centre. At each point freeze the triangular
frame using at the centre the residual after subtracting the
$\lambda$-weighted neighbour values. The grounded matrix and
its differential in that frame are
$$
 \begin{pmatrix}S^2&0\\0&M\end{pmatrix},\qquad
 \begin{pmatrix}
   2S\,dS&-S^2\,d\lambda^t\\
   -S^2\,d\lambda&dM
 \end{pmatrix},
$$
using only the interior entries of $d\lambda$ in these blocks
and extending them by zero. The remaining harmonic positions
are the effective ones. After wedging their full differentials,
the centre contributes the two coordinates of
$$
                    \sum_i Y_i\,d\lambda_i+\lambda_1 V\,d\eta,
$$
where $Y_i$ are the four neighbour positions and $V$ the
velocity of the first neighbour if exterior, zero otherwise.

Up to a common constant the mixed curvature row, after removing
the additional determinant factor $1/S$, contributes
$$
          2\,dS\wedge d\lambda^t+
                           S\,d\lambda^t M^{-1}\wedge dM.
$$
The lower block differs from the effective curvature only by
terms with two $d\lambda$ factors. All such terms vanish here.
The mixed row already uses one, and the centre position uses
at least one more. The four differentials $d\lambda_i$ sum
to zero.

First take both centre position rows from $d\lambda$. The spoke
factors are $dS\wedge d\lambda^3$ or $S\,d\lambda^3$, where
the power indicates the wedge of any three entries. They are
up to sign
$$
                  S^{-3}d^4r,\qquad S^{-3}\iota_E d^4r,
           \qquad E=\sum_i r_i\partial_{r_i}.
$$
Indeed the first identity follows by differentiating
$r_i=S\lambda_i$, and the second by contracting the first with
$E$. With both log variables taken, these forms have coefficients
independent of $z,w$ apart from $S^{-3}$, since
$E(a)=2a,E(b)=2b$. All other differentials involve only the
effective variables and the motion.

The motion term at the centre gives instead
$\lambda_1 dS\wedge d\lambda_i\wedge d\lambda_j$ or
$S\lambda_1 d\lambda_i\wedge d\lambda_j$. These equal
$$
             S^{-3}r_1\, dS\wedge dr_i\wedge dr_j
$$
and its contraction with $E$. The three-form following $r_1$
is a constant combination of contractions of $d^4r$ with
coordinate vectors. After taking both log variables, only
derivatives of $a,b$ by those vectors enter, also in the term
contracted with $E$. Such derivatives are individual $r_k$
or zero. Thus only products $r_1 r_k$ enter after removing
$S^{-3}$. They are $zw/b,z,a,w$. This proves (2).

## Integrating the two variables

For a monomial $z^i w^j$, $i,j\in\{0,1\}$, the positive weight
in ordinary coordinates is
$$
       b^{3/2}\frac{z^{i+1/2}w^{j+1/2}\,dz\,dw}
                      {((w+b)z+b(w+a))^3}.                     \tag{3}
$$
All four moments converge even over the full positive quadrant
since the denominator dominates a positive multiple of
$(1+z)^3(1+w)^3$. Put $A=w+b,\ B=b(w+a)$. The $z$ integral
uses the primitive
$$
 A^{-i-3/2}B^{i-3/2}\int_0^{\sqrt{Az/B}}
                 \frac{2t^{2i+2}}{(1+t^2)^3}\,dt .
$$
The last integral is rational plus an arctangent by partial
fractions, with finite limits at zero and infinity. The
remaining algebraic one-forms, including the derivative of
each arctangent, belong to the function field obtained by
adjoining
$$
                         \sqrt w,\qquad\sqrt{(w+a)(w+b)}
$$
over the constants and $w$. Thus at most two successive
integrations of algebraic one-forms are needed. If $a\ne b$
the degree-four cover has four branch values $0,\infty,-a,-b$,
each of index two at two points, giving genus one by
Riemann–Hurwitz. At equality only the first radical remains.
There are no positive poles. The separated rational and
arctangent terms are bounded at both endpoints before the
outer prefactor, which is integrable there by (3).

For a physical control take unit original weights, then hold
the effective weights fixed. On disk 1620 choose centre 6,
and on disk 1069 centre 5. Both give $a=b=1/4$ with four
non-exterior sides. Use $x=4z,y=4w$ in $(1/5,5)$. Let $U_0$
be the original unit-weight grounded determinant and put
$$
 I=\int_{1/5}^5\frac{\sqrt x\,dx}{(1+x)^3}
       =\tfrac14\arctan(2/\sqrt5)+\sqrt5/18,\qquad
 H=2I-2\sqrt5/9 .
$$
Indeed $x=\tan^2\theta$ gives $I$, and differentiating
$2x^{3/2}/(1+x)^2$ shows that inserting $x-1$ gives $H$.
The two integrated densities in the remaining effective radial
volume, multiplied by $8\pi^3 U_0^{15/2}$, are exactly
$$
 \begin{aligned}
 1620:\quad &-1024\cdot374982483456\, I^2,\\
 1069:\quad &-1024\left(65568855100\, I^2+
              \tfrac{17323740285}2 IH+\tfrac{8051789535}8 H^2\right).
 \end{aligned}                                                    \tag{4}
$$
Here $U=S^2\det M$ gives $U_0=4\det M$, and (3) separates
with factor eight. The [replay](rectangle.py) checks the
coefficients of $1,x-1,y-1,(x-1)(y-1)$ in $8\pi^3 U^{15/2}f$
after multiplying by $(2/S)^8$.

## Signs after integration

A bilinear expression has the same weak sign throughout a
rectangle if it does at the four corners. At an infinite endpoint
use the leading linear coefficient there, equivalently compactify
by $z/(1+z)$ and divide by $1+z$, or similarly for $w$.
At least one strict corner gives a strict integral.

For a sharper criterion let $Z,W$ be the two variables under
the normalized kernel of (3) with $i=j=0$. With $L_z,L_w$ the
lower endpoints of (1), use
$$
   \mathbb E[Z\mid W]\le K_z=3(L_z+\max(a,b)),\qquad
   \mathbb E[W\mid Z]\le K_w=3(L_w+\max(a,b)).
$$
In fact the first conditional density is a truncation of
$\sqrt z/(z+d)^3$ with $d=b(w+a)/(w+b)\le\max(a,b)$.
Removing the upper cutoff increases the mean. With
$J=\int_{L_z}^\infty \sqrt z/(z+d)^3\,dz$, differentiating
$2z^{3/2}/(z+d)^2$ gives the resulting mean
$$
     3d+\frac{2L_z^{3/2}}{(L_z+d)^2 J}\le3d+3L_z,
$$
since $J\ge 2\sqrt{L_z}/(3(L_z+d)^2)$ by bounding
$\sqrt{z/(z+d)}$ from below. Symmetry gives the second bound.

Consequently for a sign test one may replace **one** upper
endpoint by its minimum with the corresponding $K$, by taking
the conditional expectation first. In addition
$\mathbb E[ZW]\le K_z K_w$ by conditioning. If the proposed
signed polynomial has three nonpositive nonconstant coefficients
in $z,w,zw$, evaluating it at $(K_z,K_w)$ therefore gives a
lower bound on its normalized integral.

The [inputs](rectangle_inputs.json) list negative and positive
sign tests for all 34 choices with the moving corner present.
The other 33 reuse the [original controls](../planar/triangle/moving_sign_inputs.json)
because the polynomial is constant. To obtain the coefficients
write $z_0,w_0,S_0$ for the original values at the test. Use
$x=z/z_0,y=w/w_0$ and interpolate
$(S_0/S)^8\,8\pi^3 U^{15/2} f$. This is bilinear by (2).
Square rational ratios make the transformed lengths rational,
and integer evaluation uses homogeneity of degree 27 after
clearing denominators. Evaluation outside (1) is allowed by
the polynomial identity since the effective matrix remains
positive definite. A fifth point checks each interpolation.

The [receipt](rectangle.json) records the disk, centre and
both sign tests. Code 0 uses the original rectangle, 1 or 2
uses the respective conditional bound and 3 the joint moment
bound. The counts in order are $128,3,2,1$. The digest also
includes the interpolation coefficients at increasing lengths
in the 98 fixed-sign cases. This proves both signs after either
one or both integrations in each of the 67 changing cases by
the same partial integration argument as for the spoke fractions.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B rectangle.py | cmp - rectangle.json
~~~
