# Eleven integrations with two fixed cubics

Core **61** is the case of two expanded vertices joined by one
edge in a bipartite graph. Its two [ordered sums](fold.md) have
**three-dimensional formulas**. Here two elliptic curves occur
in different terms. Their defining cubics can be kept fixed by
trading two conductance ratios at once. A separate pair of moving
poles needs only a conic.

## One box on the parallel network

Use the first triangle $2,5,7$ with exterior terminals $0,1,6$.
Exchange the triangle $4,3,6$ for a star with arms $\alpha,s,a$
in this order by the [expanded-star rule](doubled.md#the-second-triangle).
Let $c$ denote the new centre. Adding the two adjacent lengths
gives
$$
              P=\alpha+T_{48},\qquad U=s+T_{39}.
$$
After removing the pendant arm $a$ the resulting graph has
two stars centred at $8,9$, each joining $c,1,0$. Use the
[parallel network coordinates](nine5.md#core-0-two-stars) in
this terminal order. The two triples of conductances are
$(z,v,w)$ and $(H-z,G-v,K-w)$ on the open box between zero
and $(H,G,K)$. Put
$$
 \begin{aligned}
 D_1&=(v+w)z+vw,&
 D_2&=(G+K-v-w)(H-z)+(G-v)(K-w),\\
 T&=H(G+K)+GK,& P&=z/D_1,\qquad U=(H-z)/D_2 .
 \end{aligned}
$$
The arms of the first star are $(z,v,w)/D_1$ and those of
the second are $(H-z,G-v,K-w)/D_2$. On terminals $0,1,6$
the response arms are $(K,G,H)/T+(0,0,a)$. The exterior
cycle determinant is the sum of the three original sides
times $T/(D_1D_2)$. As in the [two-star proof](parallel.md#scale-at-fixed-terminal-response),
the corresponding factor from the measure and the denominator
at pole $15/2$, with the triangle exchange included, is
$$
     \frac{(D_1 D_2)^{9/2}}{T^{15/2}}
        \frac{(a\alpha s)^{11/2}}{(a\alpha+as+\alpha s)^{12}} .
$$
Use $K=1$ as scale with unit radial factor.

Integrate $0<\alpha<P,\ 0<s<U$ by the
[full primitive](paired_triangles.md#a-one-arm-integral-and-its-full-primitive).
Put
$$
       F=z+aD_1,\quad J=H-z+aD_2,\quad
       Y=z(H-z)+a(H-z)D_1+azD_2.
$$
After multiplying the four types there by $\sqrt{D_1D_2}$,
their forms up to rational factors over the exterior constants
are given by the table. An entry with polynomial $C$ and function
$f$ denotes $f/\sqrt C$, allowing arbitrary rational multipliers
with the stated poles.

| $C$ | $f$ | Possible finite poles of rational factors in $z$ |
|---|---|---|
| $C_0=z(H-z)$ | $1$ | $0,H$, roots of $D_1,D_2,F,J,Y$ |
| $C_1=D_1 D_2$ | $\pi$ | roots of $D_1,D_2$ |
| $C_2=D_1 J$ | $\arctan\sqrt{zJ/(aD_1(H-z))}$ | $0,H$, roots of $D_1,D_2,J$ |
| $C_3=D_2 F$ | $\arctan\sqrt{(H-z)F/(aD_2 z)}$ | $0,H$, roots of $D_1,D_2,F$ |

For the pole lists, the coefficient of the first angle comes
from evaluating a power primitive in $U+a$ at $s=U$. It has
no denominator $P+a$. Its evaluation at zero gives the $\pi$
type with denominators only in $a$ before insertion of the
star lengths. The second angle comes from the simple fraction
at $s=-Pa/(P+a)$. Its rational coefficient is independent of
$U$ except for polynomial powers from the expansion of $(U-s)^j$.
All divisions in the reduction in $s$ come from the leading
factors, $0,-a,-Pa/(P+a)$ and their separations. At $s=U$ the
extra possible denominators are $U,U+a$ and
$U(P+a)+Pa=Y/(D_1D_2)$. This gives the table including the
rational factors due to powers of the star lengths.

## The first conic and all its residues

Differentiate either angle, allowing all parameter variations.
By $d\arctan\sqrt f=\sqrt f\,d\log f/(2(1+f))$ its differential
is rational times $\sqrt{C_i}/\sqrt{C_0}$ for $i=2,3$.
The only additional divisor is already allowed, since
$$
         Y=zJ+aD_1(H-z)=(H-z)F+azD_2 .
$$
Apply the [conic rule](three_stars.md#a-conic-transport-rule)
in $z$. The branch points for each $C_i$ are rational in $w$.
Exact terms give endpoints or lower types. The angles at the
two endpoints are either zero or $\pi/2$, with corrections
in odd powers of the square root of distance. Thus endpoint
constants for $i>0$ are algebraic with at most the radical
of $C_i(0)$ or $C_i(H)$, treating $\pi$ as a constant. The
normalized kernels for $i>0$ have pole positions rational
in $w$. Their integral against the indicated function will
be called $I$. Write $D$ for the square of the normalizing
numerator of the kernel, up to rational squares.

For $C_0$ all that is needed is a scalar. In fact an exact
primitive $\sqrt{C_0}$ times a rational function has zero
constant term at both endpoints. The basic integral is $\pi$,
and for a simple pole $p$ outside $[0,H]$,
$$
  \int_0^H\frac{dz}{(z-p)\sqrt{z(H-z)}}
       =\frac{\pi\,\operatorname{sign}(H/2-p)}{\sqrt{p(p-H)}} .
$$
This follows by $z=Hs^2/(1+s^2)$. All nonbranch poles in
the table are real and outside this interval. For $Y$, the
coefficient of $z^2$ is $-1-a(G+K)$ and both endpoint
values are positive. This proves the claim also for its two
roots.

We give the complete list of square roots needed in $w$.
For $C_0$ at a root of a linear polynomial $L$ among
$D_1,D_2,F,J$, clear $(\partial_z L)^2$ to get degree at
most two since the coefficients of $L$ are affine in $w$.
The two roots of $Y$ are treated separately below. For $i>0$
each endpoint value of $C_i$ and the leading coefficient in
$z$ have degree at most two in $w$. This covers the endpoint
poles and the infinite pole. At finite nonbranch poles the
only additional evaluations are, with
$$
 Q=-(G+H)w^2+(T-2Hv)w+Tv-(H+K)v^2 ,
$$
the two cubics up to rational squares:
$$
 \boxed{\displaystyle
 C_2\big|_{D_2=0}
    =-\frac{(G-v)(K-w)Q}{(G+K-v-w)^2},\qquad
 C_3\big|_{D_1=0}=-\frac{vwQ}{(v+w)^2}.}
 \tag{1}
$$
Indeed $Q=(v+w)D_2+(G+K-v-w)D_1$.
These checks cover **all** possible normalized kernels, since
the conic reduction introduces no poles beyond the listed
ones and its own branch points.

By the transport formula in $z$, the total differential of $I$
has the form $\sqrt D$ times a sum of the scalar types just
listed. More explicitly, use the polynomial velocity matching
the two roots and the selected pole. Its coefficients are
rational in $w$ over the moving data. The endpoint terms use
$\sqrt D/\sqrt{C_i(e)}$ at $e=0,H$ up to rational factors.
For an angle the differentiated integrand uses $\sqrt D$
times a $C_0$ integral. Any simple fraction from the latter
at a root $p$ of $Y$ has coefficient rational in $w,p$:
reduce repeated poles over the base by pairing conjugate
terms before taking the final simple fractions. All derivatives
of exact primitives at branch endpoints are taken at common
cutoff before extracting constant terms.

## Keeping both cubics fixed

Use as two new parameters
$$
          m=\frac{T-2Hv}{G+H},\qquad
          n=\frac{Tv-(H+K)v^2}{G+H}.
$$
Trade $H,G$ for $m,n$ at fixed $v,K$. The signed determinant is
$$
 \frac{\partial(m,n)}{\partial(H,G)}
     =-\frac{v^2(GH-GK+HK+2Kv)}{(G+H)^3}.
$$
It is generically nonzero by the [controls](bridge61.json).
Include the reciprocal absolute determinant on every positive
inverse branch satisfying $0<v<G$. These branches are algebraic
in $v$ for fixed $m,n,K$. For instance solve the linear
equation in $H$ from $T-2Hv=m(G+H)$, then substitute into
the equation for $n$. Exceptional loci of positive codimension
may be excluded. We have
$$
        Q=(H+G)(-w^2+mw+n).
$$
Thus the two cubic radicals (1) live on the fixed curves
$$
 Y_0^2=w(w^2-mw-n),\qquad
 Y_1^2=(w-K)(w^2-mw-n).
$$
They have distinct roots since $Q$ is concave and positive
at $0,K$.

The scalar contributions with poles $p$ on $Y=0$ also permit
an explicit integration in $w$. Here $Y$ denotes the pencil
above, not either cubic radical. Its coefficient in $w$ is
$a(Hv-Gz)$, nonzero at $z=p$ because $Hv/G$ is strictly inside
$(0,H)$. Substitute
$$
        w=-Y(p,0)/(a(Hv-Gp)),
$$
where $Y(p,0)$ sets $z=p,w=0$. Each root is simple, so this
is a valid change of variable on each branch. Rational
multiples in $w,p$ of $dw/\sqrt{p(p-H)}$ now lie on a conic.
There is no need for a simultaneous cover of this radical
and either cubic. The remaining scalar contributions in $w$
use only conics by the list above. All these scalar integrals
therefore use at most one meromorphic differential as $v$ varies.

## Transport of the normalized integrals

For a term $R(w) I/\sqrt D$ with $D$ quadratic or lower
up to squares, apply the conic rule again. The derivative
of $I$ cancels $\sqrt D$ as shown above, leaving only scalar
integrals. For either fixed cubic write its radical as $Z$,
absorbing constant and rational factors into $R$. Reduce
$R(w)\,dw/Z$ by the [fixed cubic rule](tenth.md#last-transport-and-checks).
Integration by parts against $I$ for every exact term gives
endpoints and the same scalar types, because $Z$ times
$\sqrt D$ is rational in $w$ over the algebraic data.

For the two remaining fixed forms $dw/Z,w\,dw/Z$ integrated
against $I$, the derivative with respect to $v$ gives
endpoints and integrals with $\partial_v I$, again scalar.
At any remaining simple pole $p=p(v)$ off the branch points,
use
$$
 \partial_p\!\left(\frac{Z(p)\,dw}{(w-p)Z(w)}\right)
     =d_w\!\left(\frac{-Z(w)}{(w-p)Z(p)}\right)
                +\frac{(w-p)\,dw}{2Z(p)Z(w)} .
$$
The exact term integrates by parts as before and the second
uses just the two fixed forms. Thus initial data and at most
three successive meromorphic differentials in $v$ suffice:
one for the scalar integrals or endpoint $I$, two for the
fixed forms with $I$, and three for a moving simple pole
with $I$.

The [first triangle calculation](six_lengths.md) with
[residue cancellation](periods.md#which-logarithms-survive)
varies by at most two additional letters since $H,G$ are
algebraic in $v$, by the [moving-letter rule](triangle5.md#last-two-integrations-and-endpoint-constants).
Interleave these letters and integrate $v$ over all admissible
branches. This gives at most six successive meromorphic
differentials. The remaining variables are $m,n,a$ at $K=1$.

Split paths at critical values, poles and collisions. Take
constant terms at coincident endpoints in the same physical
coordinate as in the [common cutoff rule](ninth.md#paths-convergence-and-checks).
The derivative of an endpoint $I$ is obtained by transporting
the truncated integral, then taking constant terms. Terms from
its local expansion require only the scalar differential
above, so the same length bounds hold. In particular a change
of variable to $p$ at a singular $w$ endpoint uses the original
$w$ cutoff. For convergence use [dilation interpolation](direct.md#two-separate-ratio-integrations)
on the original monomials. The rectangle is integrable by
the two-arm bound. All further limits after recombination
exist almost everywhere by Fubini and absolute convergence.

The [replay](bridge61.py) tests the 13 conic evaluations,
the two cubic evaluations, the inverse pencil and both
fixed-curve derivatives. It verifies the response, determinant
and shape Jacobian on 27 settings of the nine-edge network.

~~~sh
python3 -B bridge61.py | cmp - bridge61.json
~~~
