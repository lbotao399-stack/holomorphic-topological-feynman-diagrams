# The two-vertex interaction has angular rank four

Use the [two ordered chambers](pair.md) and independent derivative
orders $j_1,j_2,j_3,j_4$ on $AU,AV,BU,BV$. As there, $J$ is
their sum, $J_A=j_1+j_2$, $z$ is the spectral separation,
$c=\cos\theta$ and $0<\theta<\pi$. Divide the scalar by
$$
           \frac{(-1)^{J_A}(J+2)!}{16\pi^2 z^{3+J}}.
$$
The result in the same-order chamber is the moment of
$L^{j_1}(1-L)^{j_2}M^{j_3}(1-M)^{j_4}$ on the open unit square
in $L,M$, with the explicit signed density
$$
 \begin{aligned}
 R&=\min\left\{\frac{M(1-L)}{L(1-M)},\frac{L(1-M)}{M(1-L)}\right\},\\
 D(R,c)&=2\arccos(-c\sqrt R)^2-\frac{\pi^2}2-\operatorname{Li}_2(R).
 \end{aligned}                                                     \tag{1}
$$
Here $\operatorname{Li}_2(R)=\sum_{n\ge1}R^n/n^2$. Reverse the
order on B by replacing the density by $-D(R,-c)$.

Three consequences concern the actual integrated coefficients.

* The dimension over $\mathbb Q(c)$ of one ordered family through
  total derivative degree $d$ is exactly
  $\min(4,1+\lfloor d/2\rfloor)$. The powers $0,2,4,6$ at a
  **single** endpoint give an optimal basis for the whole family.
  The joint dimension of the two unrestricted chambers is seven.
* At any rational multiple of $\pi$ other than a right angle,
  the normalized entries of either chamber span precisely
  $1,\pi,\pi^2,\pi^3$ over the algebraic numbers. At the right
  angle they span $1,\pi^2$. These spans already hold using even
  derivatives only.
* Put $c_*=\sin(\pi(1/\sqrt3-1/2))$. The same-order moments
  are strictly negative for $c\le0$, strictly positive for
  $c\ge c_*$, and take **both signs at every** $0<c<c_*$,
  even for even derivatives. The set of zero cosines for
  individual even words has closure $[0,c_*]$.
  The opposite-order answer follows by reflection.

## The density

To derive (1) start with the exact [current formula](pair.md#1-the-four-currents-in-the-original-gaussian)
on $a,b>0,\ a+b<1$. Put $d=1-a-b$ just in this calculation.
The two currents are
$L=(1-a)\lambda+a\mu,\ M=b\lambda+(1-b)\mu$
for independent unit variables $\lambda,\mu$. Their Jacobian
is $d$. On the half $L>M$, set
$u=a/d,\ v=b/d$. The inverse gives
$\lambda=L+u(L-M)$ and $\mu=M-v(L-M)$. Thus the integration
rectangle in $u,v$ has upper ends
$(1-L)/(L-M),M/(L-M)$. With $x=u/(1+u),y=v/(1+v)$ the new
upper ends are $(1-L)/(1-M),M/L$, with product $R$. Also
$$
  r=\frac{ab}{(1-a)(1-b)}=xy,\qquad
  \frac{da\,db}{d}=\frac{dx\,dy}{(1-xy)^2}.
$$
The other half follows by simultaneously complementing both
currents. For $F(h)=\arccos(-h)^2/2$, the angular weight is
$(1-r)^2(F''(c\sqrt r)-1)/r+r-1$. The density becomes
$$
 \int_0^R\log(R/r)
  \left\{\frac{F''(c\sqrt r)-1}{r}-\frac1{1-r}\right\}\,dr .
$$
Absolute integrability follows from the original weight bound
on the triangle. At $R=1$ the logarithm also cancels the last
pole. The operator $(R\partial_R)^2$ applied to this expression
gives $F''(c\sqrt R)-1-R/(1-R)$ for $0<R<1$.
Since $hF'(h)+h^2F''(h)=F''(h)-1$, equation (1) has the same
second Euler derivative. Both functions tend to zero at zero,
excluding either homogeneous solution. Continuity extends the
identity to one.

## The sharp interval of zeros

The derivative of $D(R,c)$ in $c$ is strictly positive at
$0<R\le1$. Its unique zero in $c$ is
$$
 c(R)=\frac{\sin x}{\sqrt R},\qquad
 x=\sqrt{\frac{\pi^2}{4}+\frac{\operatorname{Li}_2(R)}2}
       -\frac{\pi}{2}.
$$
This function increases strictly. Indeed $0<x<\pi/4$ and
$$
 -\log(1-R)\ge\operatorname{Li}_2(R)
 =2x(\pi+x)>(\pi+2x)\tan x
$$
for $0<R<1$. For the last inequality use
$\tan x/x\le4/\pi$ by convexity and
$(\pi+2x)/(\pi+x)\le6/5$. Differentiating
$2x(\pi+x)=\operatorname{Li}_2(R)$ now gives $c'(R)>0$.
At zero the limit is zero since
$\operatorname{Li}_2(R)/R\to1$, and $c(1)=c_*$.
This proves the two strict exterior signs, even at the endpoints,
since $R=1$ is a null set.

For any specified interior point $(L_0,M_0)$, take even jet
orders on A equal to $2\lfloor nL_0\rfloor,2n-2\lfloor nL_0\rfloor$
and use $M_0$ on B in the same way. Divide the monomial by its
integral on the square. This gives independent beta densities
whose means converge to $L_0,M_0$ and variances tend to zero,
by the elementary beta integral. As $D$ is bounded and continuous
at that point the normalized averages converge to its value.
At every interior cosine in the claimed range choose one point
on either side of the density zero. For density of the individual
roots use any two cosines on opposite sides of $c(R)$ for one
fixed interior point and then narrow the interval. Monotonicity
gives uniqueness of each root and strict interior signs ensure
all such roots are obtained within the stated range. This
sharpens the [individual zero result](../../../../notes/reviews/2026-12-13-ordered-jets.md#a-single-zero-for-each-derivative-list).

## Reduction to one sequence

Write $I_{ij}=\int L^i M^j D(R,c)\,dL\,dM$ on the unit square.
The simultaneous translation of both log odds preserves $R$.
Its velocity field is $(L(1-L),M(1-M))$. Changing variables
and differentiating at zero gives
$$
 (i+2)I_{i+1,j}+(j+2)I_{i,j+1}=(i+j+2)I_{ij}.                    \tag{2}
$$
Only the Jacobian and polynomial differentiate, with bounded
derivatives. Thus every degree through $d$ reduces to $I_{i0}$
with $i\le d$. Simultaneous complementation eliminates every odd
$i$ since $I_{i0}=\sum_{r=0}^i(-1)^r\binom ir I_{r0}$.
These are rational relations independent of the angle.

For explicit evaluation write $H_i,K_i$ for the integrals on
$L>M$ of $L^i D,M^i D$ respectively, so $I_{i0}=H_i+K_i$.
Use the angle variables
$$
 t=\arccos(-c)=\pi-\theta,\quad s=\sqrt{1-c^2},\quad
 A=\pi^2-3t^2,\quad B=t/s,\quad C=(\pi^2 t-t^3)/s.
$$
Then
$$
 \begin{aligned}
 H_0=K_0&=-1+\frac{2/s^2-1}{3}A-2cB+\frac{2c}{3s^2}C,\\
 D(1,c)&=-2A/3 .
 \end{aligned}                                                     \tag{3}
$$
For the starting value the angular part of the integral is
$4I(c)-\pi^2/4$, using the [elementary triangle integral](pair.md#2-finite-elementary-evaluation-at-every-angle)
$I(c)$ there. Indeed $(1-L),M$ on $L>M$ are the triangle
variables giving ratio $R$. The constant dilogarithm part
integrates to $1-\pi^2/12$. To check this, the density of $R$
on this triangle is $-(R h')'$ for $h=R\log R/(1-R)$ by the
same triangle calculation. Twice integrating by parts gives
$$
 \int_0^1\operatorname{Li}_2(R)\,[-(R h')']\,dR
 =\frac{\pi^2}{12}-\int_0^1\frac{1-R+R\log R}{(1-R)^2}\,dR
 =1-\frac{\pi^2}{12}.
$$
The boundary terms use $h(1)=-1,\ h'(1)=-1/2$ and the second
primitive $1+h$. The subtracted integral is
$\sum_{n=1}^\infty 1/(n+1)^2$ by expanding the denominator
with the nonnegative numerator intact. Substituting the elementary
value of $I(c)$ gives (3).

Let $\mathcal E=(c/2)\partial_c$, $b_i=1/((i+2)(i+3))$
and $h_n=\sum_{k=1}^n1/k$. Then
$$
 \begin{aligned}
 (i+2)H_{i+1}&=(i+1-\mathcal E)H_i
        -\frac{1-h_{i+2}}{(i+1)(i+2)}+b_i D(1,c),\\
 (i+2)K_{i+1}&=(i+1+\mathcal E)K_i
        -\frac1{(i+2)^2}-b_i D(1,c).
 \end{aligned}                                                     \tag{4}
$$
Indeed $R\partial_R D=\mathcal E D+\log(1-R)$. On this half
square $L(1-L)\partial_L$ acts on the density by $-R\partial_R$,
while $M(1-M)\partial_M$ gives $R\partial_R$. Integrate by
parts with the factors $L^{i+1}(1-L)$ or $M^{i+1}(1-M)$.
The boundary on the diagonal contributes the displayed
$b_i$ terms. The integrals of $\log(1-R)$ weighted by $L^i,M^i$
are $(1-h_{i+2})/((i+1)(i+2))$ and $-1/(i+2)^2$, respectively,
by splitting $\log(1-M/L)-\log(1-M)$. The logarithm is integrable
even at the diagonal. Equations (3) and (4) close over
$1,A,B,C$, since
$$
 A'=-6B,\qquad B'=(1+cB)/s^2,\qquad C'=(A+cC)/s^2 .
$$


## Minimality and arithmetic specializations

Use the four columns of coefficients in $1,A,B,C$ of
$I_{00},I_{20},I_{40},I_{60}$. Recurrence (4) gives determinant
$$
 \frac{c^2 P(4c^2-2)}{3200601600000(c^2-1)^5},\qquad
 P(x)=800x^4+7103x^3+15550x^2+8964x-512 .                        \tag{5}
$$
Replacing power six by eight gives a second determinant whose
numerator has monic greatest common divisor $c^2$ with that
of (5). Thus at every $c\ne0$ the coefficient rows of orders
through eight span the whole four-dimensional coefficient space.
The receipt gives both determinants and the five column vectors.

For functional independence include also the three reflected
functions obtained by $t\mapsto\pi-t$ in $A,B,C$. Suppose
there is a relation over $\mathbb Q(c)$. Substitute
$c=-\cos t,\ s=\sin t$ and continue the meromorphic identity.
Translate $t$ by every integer multiple of $2\pi$. The coefficients
depending on $c,s$ stay fixed. The polynomial in the translated
argument, of degree at most three, therefore vanishes identically.
Each polynomial coefficient splits into its parts with and without
$1/s$ by evaluating that coefficient at $t$ and $-t$. Without
$1/s$, the three polynomials $1,\pi^2-3t^2,\pi^2-3(\pi-t)^2$
are independent by their constant, linear and quadratic terms.
With $1/s$ the four polynomials
$t,\pi-t,\pi^2t-t^3,\pi^2(\pi-t)-(\pi-t)^3$ are independent
by comparing the quadratic and cubic terms first. All coefficients
of the proposed relation must vanish. This proves joint rank seven
and rank four per chamber. Together with (2), reflection and (5)
it proves the stated dimension at every cutoff. Simultaneous
complementation and transposition of the two currents let the
single endpoint be chosen arbitrarily.

For $\theta/\pi$ rational, $4c^2-2=2\cos(2\theta)$ is an
algebraic integer, being a sum of roots of unity. The primitive
polynomial $P$ is irreducible modulo 31 and nonmonic over the
integers. Its roots cannot be algebraic integers. Thus the
orders in (5) suffice away from the right angle. As $t/\pi$
is rational and strictly between zero and one, $A,B,C$ are
nonzero algebraic multiples of $\pi^2,\pi,\pi^3$, respectively.
At the right angle the vectors in (4) have zero last two
entries on specialization, since the coefficients have no
pole at zero and the Euler derivative vanishes there. The
starting columns already have rank two in the first two entries.
The transcendence of $\pi$ gives the asserted dimensions.
For a general algebraic cosine we claim the coefficient span,
without needing arithmetic independence at the specialized angle.

## Exact replay

[Code](pair_density.py) and [receipt](pair_density.json).
The function **moments** returns the four coefficient entries
for a jet tuple. The script checks both Jacobians, the angular
Euler identity, reflection and exchange, and 75 Taylor coefficients
through order four in the cosine for the 15 two-current monomials
of degree at most four. The latter comparison uses the original
triangular Mellin moments in [pair.py](pair.py). Finally it computes
the two determinants, their common factor, irreducibility and the
specialization at zero.

~~~sh
python3 -B pair_density.py | cmp - pair_density.json
~~~
