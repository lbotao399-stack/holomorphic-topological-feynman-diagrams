# A tenth integration for parallel stars

On core **50** the two [ordered six-loop sums](fold.md) also
have **four-dimensional formulas**. This is a nonsplit case
in the [ninth integration](ninth.md). Instead of freezing one
second star we exchange **two** stars for triangles on the same
three vertices. The three conductances of the combined triangle
split between the two stars. A cut inside one split interval permits
a single fixed quartic for the other two integrations.

## Scale at fixed terminal response

Deleting the first triangle at vertices $2,5,6$ leaves the stars
with centres $0,1$, both with neighbours $8,7,9$ in this order.
The other edges join $3$ to $8$, $4$ to $7$, and $3$ to $4$.
Use the [response coordinates](fiber.md#the-second-star)
$h_1,h_2,h_3$ in order $3,4,9$, so that the response matrix has
diagonal $h_1+h_3,h_2+h_3$ and off-diagonal $h_3$.
Fix $h_3=1$ as projective section. This has unit radial factor,
since each response arm scales linearly with the lengths.

For a triple $u$ put $D(u)=u_1u_2+u_1u_3+u_2u_3$.
A star with arm lengths $u$ has equivalent triangle conductances
$u/D(u)$, indexed by the **opposite** vertex. Indeed eliminating
the centre gives the product of two arm conductances divided by
the sum of all three. The same map takes conductances back to
arm lengths and its absolute Jacobian is $D(u)^{-3}$.
Let the sums of the conductances have entries
$(x,1,z)/\lambda$ after sorting, with $0<x<1<z$ and $\lambda>0$.
Include all six orderings. Before dividing by $\lambda$ the
two triples are
$$
      j=(a,b,c),\qquad j'=(x-a,1-b,z-c),\qquad
      D=D(x,1,z),\quad D_1=D(j),\quad D_2=D(j'),
$$
on $0<a<x$, $0<b<1$, $0<c<z$. The two original stars have
lengths $\lambda j/D_1$ and $\lambda j'/D_2$ in that order.
The six conductances have volume Jacobian $\lambda^{-7}$
with respect to $x,z,\lambda,a,b,c$.

The combined triangle has equivalent star arms
$(A,B,C)$ given by $\lambda(x,1,z)/D$ **returned to the order**
$8,7,9$. Put $q=h_3-C$, $M=h_1h_2+q(h_1+h_2)$ and
$$
      U=A+T_{38}=M/h_2,\quad V=B+T_{47}=M/h_1,\quad W=T_{34}=M/q.
$$
To verify these expressions, remove the final arm $C$ and
apply the inverse triangle rule to the three remaining arms
$h_1,h_2,q$. Indeed
$$
             (h_1,h_2,q)=(UW,VW,UV)/(U+V+W).
$$
The absolute Jacobian from the three $h_i$ to the three
remaining lengths at fixed conductances is $M^3/(h_1h_2q)^2$.
The exact domain for $\lambda$ is the intersection of
$$
        \lambda>0,\qquad q>0,\qquad U>A,\qquad V>B.
$$
It is a single interval since each rightmost condition is affine
in $\lambda$. Importantly its endpoints are independent of $a,b,c$.

The cycle determinant $U_0$ of this nine-edge network is
$$
        U_0=\frac{\lambda^2D}{D_1D_2}(U+V+W),\qquad
        U+V+W=\frac{M^2}{h_1h_2q}.
$$
For a direct check, write the cycle determinant as the product
of lengths times the spanning-tree polynomial in conductances.
Eliminating each of the first two stars supplies a factor
$\lambda^2/D_i$ from the incident lengths and diagonal pivot.
The remaining triangle has tree polynomial $D/\lambda^2$.
Adjoining the two pendant edges then the last edge and
including their three lengths contributes $W+U+V$.
Equivalently, adding the last edge multiplies the old tree
polynomial by $1+(U+V)/W$ by the determinant lemma.

Thus the pullback of $U_0^{-15/2}$ times the nine-length
measure, with radial contraction understood, has coefficient
$$
 \boxed{\displaystyle
       \lambda^{-10}D^{-15/2}
       \frac{(h_1 h_2 q)^{11/2}}{M^{12}}
       (D_1D_2)^{9/2}.}
$$
Use the [six-length rule](six_lengths.md) at fixed response
with its [residue cancellation](periods.md#which-logarithms-survive).
As in the [fiber calculation](fiber.md#the-two-primitives),
the remaining factor to integrate is polynomial in lengths.
It is a finite sum of products of functions of $\lambda$
and functions of the splits, at fixed $x,z,h_1,h_2$.
The substitution $\sqrt q$ gives rational differentials for
the $\lambda$ integration. It therefore leaves algebraic
functions and logarithms of algebraic functions, depending only
on $x,z,h_1,h_2$, times split factors
$$
             P(a,b,c)(D_1D_2)^{-1/2}D_1^m D_2^n
 \tag{1}
$$
with $P$ polynomial and $m,n$ integers.

## One interior cut

Put
$$
  s=a+b,\qquad t=x+1-s,\qquad u=ab,\qquad w=(x-a)(1-b).
$$
Then $D_1=u+sc$, $D_2=w+t(z-c)$. Split the $c$ interval at
$$
                 c_*=\frac{z+w/t-u/s}{2}.
$$
This is interior since $0<u/s,w/t<1<z$. Exchange the two
stars on the upper interval, replacing $(a,b,c)$ by
$(x-a,1-b,z-c)$ and transforming the numerator as well.
The new upper endpoint for that piece is its own $c_*$.
This makes both pieces separately convergent on the full
remaining domain and keeps the same quartic in both.

For $0<c<c_*$ put
$$
 v^2=\frac{tD_1}{sD_2},\qquad
 c=\frac{s(w+tz)v^2-tu}{st(1+v^2)},\qquad
 \frac{dc}{\sqrt{D_1D_2}}
       =\frac{2\,dv}{\sqrt{st}(1+v^2)} .
$$
Here $v$ increases from $v_0=\sqrt{tu/(s(w+tz))}$ to $1$.
Thus (1) gives an even rational differential with poles only
at zero, infinity and $\pm i$, times $1/\sqrt{st}$.
Its primitive is an odd rational function plus a multiple of
$\arctan v$. For example at $x=1/2,z=2,a=1/4,b=1/2$ this gives
$$
  \int_0^{c_*}\frac{dc}{\sqrt{D_1D_2}}
        =\frac{2\pi}3-\frac83\arctan(1/\sqrt{13}).
$$
At fixed $s$ the only functions needed in $a$ besides rational
functions with algebraic coefficients are
$$
 Y^2=a(s-a)\big[(x-a)(1-s+a)+zt\big],\qquad
 \varphi=\arctan v_0 .
$$
Indeed the odd rational primitive at $v_0$ is a rational
multiple of $1/Y$. Each derivative of $\varphi$ along an
algebraic vector field rational in $a$ is also such a multiple.
The coefficient of $\varphi$ is rational in $a$ over the
algebraic data in $x,z,s$.

## Fixing the quartic and transporting the angle

The domain is $0<s<1+x$, $\max(0,s-1)<a<\min(x,s)$.
Write $R>L$ for the roots of the bracket in $Y^2$. Put
$B_0=x+s-1$, so $L=B_0-R$ and
$$
  z=\frac{(R-x)(1-s+R)}{t},\qquad
  k=\frac{R(s-L)}{s(R-L)},\qquad
  \xi=\frac{a(s-L)}{s(a-L)} .
$$
At fixed $x,s$ trade $z$ for $k$. Solving for $R$ is at most
quadratic. Include all admissible branches with the absolute
Jacobian $|(\partial_R z)/(\partial_R k)|$. The derivatives obey
$$
  t\,\partial_R z=2R-B_0,\qquad
  s(R-L)^2\partial_R k=2R^2-2RB_0+B_0^2-B_0s .
$$
Thus the trade is generically regular. The fractional linear
map sends $0,s,L,R$ to $0,1,\infty,k$ respectively and
$$
       \left(\frac{da}{Y}\right)^2
     =\frac{d\xi^2}{s(R-L)\,\xi(\xi-1)(\xi-k)} .
$$
Consequently at fixed $k$ all meromorphic integrals in $a$
use a fixed elliptic curve.

For the rational coefficient of $\varphi$ subtract rational
derivatives, leaving multiples of $1/(a-p)$ with algebraic
$p=p(s)$. Integrate the derivatives by parts. This leaves
endpoint products and meromorphic integrals on the same curve.
With $d,e$ the integration limits in $a$ and primes denoting
derivatives in $s$ along a branch of $z$, one has
$$
 \frac{d}{ds}\int_d^e\frac{\varphi\,da}{a-p}
  =(e'-p')\frac{\varphi(e)}{e-p}
    -(d'-p')\frac{\varphi(d)}{d-p}
    +\int_d^e\frac{(\partial_s+p'\partial_a)\varphi}{a-p}\,da .
$$
Again only meromorphic integrals on the fixed curve appear.
At one regular initial value this normalized angle integral uses
at most two successive meromorphic differentials since $d\varphi$
is meromorphic there. The [fixed cubic transport](tenth.md#last-transport-and-checks)
takes at most two differentials in $s$ for the meromorphic
integrals, hence the normalized angle integral takes at most
three. The scale logarithms add at most one by the product
rule for iterated integrals, obtained by ordering the integration
variables in all possible interleavings. Including the final
$s$ integration gives at most **five** successive meromorphic
differentials on an algebraic cover. The four remaining variables
are $h_1,h_2,x,k$.

For all reductions use the combined endpoint rules of the
[ninth integration](ninth.md#paths-convergence-and-checks).
Split at exceptional algebraic values and impose the original
inequalities on every branch. Take common cutoffs at coincident
or singular endpoints before extracting constant terms. In the
scale step use a common $\lambda$ cutoff across (1), prior to
any split integration. The exact domains, the finite-dimensional
interpolation at fixed response and absolute convergence give
the required cancellations by Fubini almost everywhere. The
interior cut avoids having to trade $z$ differently in two
possibly divergent endpoint contributions.

The [replay](parallel.py) checks the three Jacobians, the
reconstruction in all six orders on the original positive
control, the conic identities, scalar control and fixed quartic.

~~~sh
python3 -B parallel.py | cmp - parallel.json
~~~
