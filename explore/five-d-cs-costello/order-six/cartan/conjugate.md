# Transport across two stars with conjugate poles

For the fifteen [inner marks on five-loop core 0](nine5.md#the-15-inner-roots)
there is a one-dimensional formula. As on [core 3](ten5.md), use
a tenth integration in a terminal ratio. The extra issue is a pair
of conjugate poles. Their normalized logarithms can be separated
without introducing a moving elliptic curve in the exterior
integration.

## Two-star transport

Take the two triples of lengths in [the exterior chart](nine5.md#core-0-two-stars).
Allow any integrable polynomial in these lengths times
$(\Delta_1\Delta_2)^{9/2}$ with the positive measure $dz\,dw\,dv$.
Then the answer varies with the three total conductances $H,G,K$
by a triangular system of algebraic one-forms of length at most
three. This applies to the exterior coefficients when the marked
root is on an inner edge. The common terminal tree factor stays
outside.

Write $v'=G-v,\ w'=K-w$, so
$$
 \Delta_1=(v+w)z+vw,\qquad
 \Delta_2=(v'+w')(H-z)+v'w'.
$$
Put $A=v+w,\ B=v'+w'$, and for $l=0,H$ put
$D_l=\Delta_1(l)\Delta_2(l)$. Set
$$
 T=H(G+K)+GK,\qquad
 Q=HAB+Bvw+Av'w'=
 -(G+H)w^2+(T-2Hv)w+Tv-(H+K)v^2.
$$
The [first reduction](nine5.md#the-15-inner-roots) in $z$ gives
rational multiples of $\sqrt{D_l}$ and
$\sqrt{AB}\,\theta_l$, with
$\tan^2\theta_l=B\Delta_1(l)/(A\Delta_2(l))$.
Only $A,B$ occur as finite poles of the rational angle coefficient
in $w$. This follows by extracting the residue at infinity in $z$.
For the algebraic terms the denominator can in addition involve
$D_l$ and the root separation $Q$. Indeed reduction in $z$ divides
only by leading coefficients, separations and endpoint factors.
One may evaluate the two endpoints separately.

Use [conic transport](three_stars.md#a-conic-transport-rule)
in $w$. The total differential of $\theta_l$ is rational times
$1/\sqrt{AB D_l}$, with possible poles only at the indicated
divisors since $A\Delta_2(l)+B\Delta_1(l)=Q$. Thus reducing
the angle terms by parts produces the algebraic type. The only
normalized angle integral needed has measure $dw/\sqrt{AB}$.
The endpoint multipliers use the square roots of
$v(G+K-v)$ and $(v+K)(G-v)$, the multiplier at infinity is constant
up to phase. Differentiation of this integral uses the same
endpoint angles and the algebraic type.

For $l=0$ the polynomial $D_0$ has roots $0$ and
$K+Hv'/(H+v')$ in $w$. Its nonzero evaluations needed for
endpoint values and simple poles outside $Q=0$ are
$$
 \begin{aligned}
 D_0(K)&=vK H v',\\
 D_0(-v)&=-v^2\bigl(H(G+K)+v'(K+v)\bigr),\\
 D_0(G+K-v)&=-v(G+K-v)(v')^2,\\
 [w^2]D_0&=-v(H+v').
 \end{aligned}
$$
All are quadratic or lower in $v$ up to squares. Terms at the
branch point zero are evaluated in the original coordinate $w$.
The other endpoint $l=H$ uses the same list with stars exchanged,
sending $(v,w)$ to $(G-v,K-w)$.

## The two extra residues

For either root $p$ of $Q$ put $r=v/p$ temporarily. Then
$$
 p=\frac{(1+r)T}{\Psi},\qquad
 A(p)=\frac{(1+r)^2T}{\Psi},\qquad
 B(p)=\frac{(G-rK)^2}{\Psi},\qquad
 \Psi=H(1+r)^2+r^2K+G.
$$
This follows by substituting $v=rw$ before canceling $w$ in $Q$.
Since $A\Delta_2(l)+B\Delta_1(l)=0$ there,
$$
 D_l(p)=-\frac{B(p)}{A(p)}\Delta_1(l,p)^2 .
$$
Thus $\sqrt{D_l(p)}$ can be chosen rational in $p$ over the
conductances with $\sqrt{-T}$ adjoined. Crucially this last root
is independent of $v$.

Write $\delta=T(T+4v(G-v))$ for the discriminant in $w$.
Before normalizing, split the simple fractions at the two poles
$p_\pm$ by ordinary partial fractions over $\sqrt\delta$.
Polynomial and repeated-pole reduction can be performed over the
base by pairing conjugate terms. Normalize the two simple
integrals by using the differentials
$$
 \frac{\sqrt{D_l(p_\pm)}\,dw}{(w-p_\pm)\sqrt{D_l(w)}}
$$
with conjugate choices of the numerators. A sign change here
changes both the coefficient and the corresponding integral.
In particular the signs need not equal the branch selected by
continuation of $\sqrt{D_l(w)}$ from the interval to a pole.

The unnormalized coefficients after this step are of the form
$h_0\pm h_1\sqrt\delta$ with $h_0,h_1$ rational in $v$ over the
algebraic constants. Use the sum and difference of the two normalized
integrals as separate states. Their coefficients have square classes
$1$ and $\delta$. Their total differentials involve only endpoint
terms by the conic rule. Before adding or subtracting, each endpoint
term is a conjugate rational function of the pole times the same
endpoint radical or its reciprocal. Hence the derivative of the sum
uses rational factors times endpoint radicals, and the derivative of
the difference has the additional factor $\sqrt\delta$. This is
exactly the triangular rule, with no product of independent moving
radicals assigned to a single state. Logarithmic branch constants
remain in the initial values. The two roots of $Q$ lie outside
$[0,K]$ since $Q$ is concave and positive at both endpoints.

All squared multipliers are now of degree at most two up to
rational squares. Apply conic transport in $v$ a second time.
The initial angle, the $w$ integral and the $v$ integral cost at
most three successive meromorphic differentials in any single
moving external parameter. At algebraic endpoints use common
one-sided cutoffs and the [endpoint rule](nine5.md#endpoint-and-transport-details-for-core-0).
Collisions of moving poles are treated by one-sided limits in
the original coordinate. In particular split at interior
collisions before reduction and retain the combined constant
term. The original integrals are absolutely convergent.

## The marked triangles

For an inner mark choose the last outgoing leg to carry it, or
choose the apex opposite it if it lies in the triangle. Thus the
five outgoing and ten opposite marks use the respective
[inner rules](ten5.md#inner-integrals-depend-on-the-second-arm-by-the-same-rule).
Keep terminal star arms $a,b,1$ with the third at the apex and
vary $b$. The exterior lemma applies to each separated coefficient
by [slice integrability](ten5.md#final-transport-and-convergence).
The same product rule gives at most eight successive differentials
including $db$. Only the ratio $a$ remains. This argument concerns
the fifteen terms whose square root stays inside the triangle and
its three incident edges.

## Two positive controls

Take $(H,G,K)=(1,a,b)/E_0$, where $E_0=ab+a+b$, placing the unit
arm first. Use the positive inner controls, Jacobian $E_0^{-3}$
and terminal factor $E_0^{15/2}$ as in the
[one-ratio calculation](ten5.md#positive-ten-dimensional-control).
For these tests include $E_0^{-4}$ and the exterior differential
whose density in $(z,w,v)$ is
$$
 \frac{vM}{2HK P^2}
 \left[-\partial_z\left((H-z)\sqrt{\Delta_2/\Delta_1}\right)\right],
 \qquad P=HB+v'w',\quad M=Hv'+K(H+v').
$$
This is a rational multiple of the same exterior radical. It is
positive since $\Delta_2$ decreases and $\Delta_1$ increases.
The first boundary contributes $H\sqrt{P/(vw)}$.
Since $P=M-(H+v')w$, the resulting $w$ integral uses the primitive
$\sqrt v\sqrt{w/P}/K$. Evaluation at $K$ and integration in $v$
give $\pi G/(2\sqrt{HK})$. The two inner factors are $8/45$
and $\pi^2/40$ times $1/((1+a)^2 E_0^{3/2})$. Thus after the
$b$ integral, using $\int_0^\infty db/(\sqrt b E_0)
=\pi/\sqrt{a(1+a)}$, they give the respective constants times
$$
                    \frac{\pi^2\sqrt a}{2(1+a)^{5/2}} .
$$
The integral in $a$ gives $8\pi^2/135$ and $\pi^4/120$.
These are tests of the integrations, not values assigned to the
three unknown rank coefficients.

~~~sh
python3 -B conjugate.py | cmp - conjugate.json
~~~
