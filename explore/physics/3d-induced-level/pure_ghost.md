# The incoming two-loop map to three ghosts vanishes at every spin

Use the relative jet complex in the [two-charge convention](fourth.md).
Both flavour charges are zero. The bare level and superpotential
are zero. Use commuting scalars $\phi_i$, anticommuting partners
$\psi_i$, a commuting $B$ and positive ghost jets
$c_j=\partial^jc$ with $j\ge1$. Let $a$ in the bidegree $(R,a)$
count $B,\psi$ and their derivatives, and $R$ count $\psi,c$ and
their derivatives in this flavour sector.

**Theorem.** For two nonzero charges $u,v$, including equal or opposite
charges, every classical cycle of bidegree $(2,2)$ has **zero**
$\widehat Q_2$ as a cochain. Thus no two-loop differential reaches the
pure three-ghost sector, at any spin. The vanishing holds for any
number of species if at least two charges are nonzero.

Consequently, for exactly two species, with $X,Y$ from the
[spin-six arrow](fourth.md), every integer $j\ge0$ satisfies
$$
 d_4[\partial^j X]
   =-\frac{(v^4-u^4)(v^3+u^3)}{6uv}\,[\partial^j Y]
 \quad\text{in units of }N_2^2.                           \tag{1}
$$
The target is always nonzero on $E_3$. In particular the relative
fourth differential has rank at least one at **every** integer spin
$J\ge6$ for nonzero real charges of unequal magnitudes. The absolute
differential has at least the two independent images $\partial^jY$
and $(\partial^jY)c_0$ at those spins. For arbitrary $j$ the second
source may be taken as $(\partial^jX)c_0$, with multiplication by the
undifferentiated ghost **after** differentiating. These lower bounds
make no assertion about other fourth arrows at higher spins.

## Classical reduction with a fixed total momentum

Write a polynomial in independent formal momenta for a word of
jets, so exponent $d$ means the ordinary derivative of order $d$ on
that slot. The sum of all momenta is the variable $T$, retained
throughout. No quotient by total derivatives is taken. Use $x,y$
for $B$ momenta, $r,s$ for a scalar and its partner, and $a,b,c$
for individual ghost momenta in computations below. Ghost
coefficients are divisible by their momenta. Put $U_i=\phi_i\psi_i$
in this proof, without a derivative.

The possible words in a cycle in degree $(2,2)$ are
$$
 \tfrac14 P(x,y;a,b)\,BBcc,\qquad
 G_i(x,r;a)\,B U_i c,\qquad
 H_{ij}\,U_i U_j .
$$
Here $P$ is symmetric in $x,y$ and alternating in $a,b$. The
divisor is $2!2!$. In $G_i$ take $s=T-x-r-a$. The last group
includes repeated species with their own slot symmetries. It
cannot contribute directly to a pure-ghost image. For a mixed
pair take the coefficient of the word $U_1U_2$ once, in that order.
All terms of the two-loop output are pure ghosts by bidegree and
flavour.

Let $\Delta_h^r f(r)=f(r+h)-f(r)$ with every other independent
variable fixed. Write $D=Q_0(0)$. In the $B U_i cc$ sector the
classical equation for a nonzero charge gives
$$
 P(x,T-x-a-b;a,b)
    =-\Delta_a^r G_i(x,r;b)+\Delta_b^r G_i(x,r;a).             \tag{2}
$$
Indeed $DB=-\sum_i q_i U_i$ can hit either $B$ in the first word.
On $U_i$, $D$ assigns the extra ghost momentum to the scalar
minus its assignment to the partner, with charge $q_i$. Moving
that ghost across the partner costs a minus sign. Alternating the
ghosts gives (2).

Make a classical boundary change in each charged species.
Choose a polynomial $L_i(x,r)$ with
$\partial_r L_i(x,r)=\partial_a G_i(x,r;0)$, where the derivative
in $a$ is taken at zero. Adding $D(BU_i L_i)/q_i$ subtracts
$\Delta_a^rL_i$ from $G_i$. Thus each resulting $G_i$ is divisible
by $a^2$. This leaves the actual two-loop output unchanged:
$\widehat Q_2D=-D\widehat Q_2$ and the latter $D$ acts on ghosts
alone. Differentiating (2) in $b$ at zero now gives
$$
 G_i(x,r;a)=r g(x;a)+b_i(x;a),                              \tag{3}
$$
with **the same** $g$ for all charged species. In particular both
$g$ and $b_i$ are divisible by $a^2$. The intercept $b_i$ need
not be gauged away.

Select two nonzero charges $u,v$ and write $r_1,r_2$ for the scalar
momenta. Let $x$ now be the total of the first pair, and write
$H(x,r_1,r_2)$ for the mixed coefficient at fixed $T$. In the
$U_1U_2 c$ equation the first scalar pair and then the second
give
$$
 \begin{aligned}
 u\Delta_a^{r_1} H(x+a,r_1,r_2)
  + v\Delta_a^{r_2} H(x,r_1,r_2)
   &=-v G_1(T-x-a,r_1;a)+u G_2(x,r_2;a).
 \end{aligned}                                               \tag{4}
$$
The positive contribution $vG_1$ on the left before rearrangement
comes from exchanging the two odd matter pairs in $DB$.
The coefficient of $a$ in (4) says
$(u\partial_{r_1}+v\partial_{r_2})H=0$.
Thus the left side of (4) depends on $r_1,r_2$ only through
$vr_1-ur_2$. Applying this same derivative to the full right
side and using (3) yields
$$
                          g(x;a)=g(T-a-x;a).                 \tag{5}
$$
This step only requires $uv\ne0$.

Set $h(x;a)=g(x;a)/a$. By (2) the first coefficient is
$P=ab(h(x;a)-h(x;b))$. Exchange $x,y=T-x-a-b$ and use
(5) to obtain
$$
             \Delta_b^x h(x;a)=\Delta_a^x h(x;b).
$$
Differentiate in $b$ at zero and take a polynomial primitive
$J'(x)=\partial_b h(x;0)$. This shows that
$h(x;a)-\Delta_a^xJ(x)$ is independent of $x$.
We take $J(T-x)=-J(x)$ by (5), since $J'(T-x)=J'(x)$.

## Removing the scalar ambiguity

Thus $h(x;a)=\Delta_a^x J(x)+P_0(a)$, with $P_0(0)=P_0'(0)=0$.
It is essential to check the last summand. Below we suppress the
fixed parameter $T$ from all one-variable polynomials.

Put $w=vr_1-ur_2$, $\sigma=(u+v)/2$, and write
$H=K(x,w)$. On this coefficient (4) becomes
$$
 \begin{aligned}
 \mathcal L K
 &:=u\Delta_{va}^w K(x+a,w)+v\Delta_{-ua}^w K(x,w)\\
 &=-w a(\Delta_a^x J(x)+P_0(a))-v b_1(T-x-a;a)+u b_2(x;a).
 \end{aligned}                                               \tag{6}
$$
Take the $w$ derivative of the coefficient of $a^2$.
It gives
$$
 uv(\partial_x+\sigma\partial_w)\partial_w^2K=-J'(x).
$$
Consequently
$$
 K=-w^2J(x)/(2uv)+\Psi(w-\sigma x)+w C(x)+D_0(x) .
$$
The contribution of the first term to (6) is
$-wa\Delta_a^x J(x)-a^2(vJ(x+a)+uJ(x))/2$.
The last two contribute $uv a\Delta_a^x C(x)$.
On $z=w-\sigma x$ the remaining action is
$$
 \mathcal L\Psi
   =u(\Psi(z+(v-u)a/2)-\Psi(z-\sigma a))
        +v(\Psi(z-ua)-\Psi(z)).
$$
When $v=\pm u$ this expression vanishes identically. Comparing
the coefficient of $w$ in (6) proves $P_0=0$ in these cases.
Otherwise it starts at degree three in $a$, with coefficient
$uv(v^2-u^2)\Psi'''(z)/24$. This coefficient must be affine in
$w$, hence $\Psi$ has degree at most four. Direct expansion gives
$$
 \mathcal L z^4=uv(v^2-u^2)a^3(z-ua/2).
$$
Lower powers produce terms independent of $x,w$. Thus
$P_0(a)=p a^2$ and
$\mathcal L\Psi=-p a^3(w-\sigma x-ua/2)$ up to a function
of $a$ alone.

We determine $p$ by the two repeated-species equations. For each
of these write the input as
$\frac14 H_i(r,s;r',s')\phi_i\psi_i\phi_i\psi_i$,
symmetric in the two scalar momenta and alternating in the two
partner momenta. The coefficient of the first ghost derivative
says the simultaneous shifts
$(r,r',s,s')\mapsto(r+t,r'+t,s-t,s'-t)$ preserve $H_i$,
since both terms in (3) start at order two. Thus $H_i$ depends
only on $x=r+s,\ y=r+s'$ and $T$. Define
$$
 B_i(x;a)=b_i(x;a)-b_i(T-a-x;a),\qquad
 \xi=x-T/2,\quad \eta=y-T/2 .
$$
In the equation with ghost momentum $a$ the total of the four
matter momenta is $T-a$. The four matter shifts give
$\Delta_a^x\Delta_a^yH_i$. With the sign of the ordered odd
partners the four other terms, divided by $q_i$, are
$$
 G_i(T-a-x,r;a)-G_i(x,r';a)
 -G_i(T-a-y,r;a)+G_i(y,r';a).
$$
Since $r-r'=x+y+a-T$, the resulting equation is
$$
 \Delta_a^x\Delta_a^y H_i
 = B_i(x;a)-B_i(y;a)
  -a(\xi+\eta+a)(\Delta_a^x J(x)-\Delta_a^y J(y)).            \tag{7}
$$
In particular the $p$ terms in (7) cancel. A particular pair is
$$
 H^J=(\xi^2 J(y)-\eta^2 J(x))/2,\qquad
 B^J(x;a)=a(\xi+a/2)\Delta_a^xJ(x).
$$
After subtracting these, the $a^2$ coefficient in (7) makes the
mixed derivative of $H_i-H^J$ a difference of two values of
the same polynomial. Integrating gives
$\eta R_i(x)-\xi R_i(y)$ up to single-variable terms. Substitute
back to get $B_i-B^J=a\Delta_a^xR_i(x)$ up to an $x$-independent
term. The left side is odd under $x\mapsto T-a-x$, so subtracting
the reflected identity and halving removes that term and replaces
$R_i$ by $(R_i(x)+R_i(T-x))/2$. We use this choice below.

Finally subtract the reflection in $x$ from (6), keeping $w$ fixed.
On the right the intercept gives $v B_1+u B_2$. On the left the
quartic gives $p(u+v)a^3(\xi+a/2)$ and the $J$ intercept gives
$-(u+v)a^2(J(x+a)+J(x))/2$. For the $C$ term this subtraction
gives $uv a\Delta_a^x(C(x)+C(T-x))$. Using
$$
 B^J+\tfrac12 a^2(J(x+a)+J(x))=a\Delta_a^x(\xi J(x))
$$
we obtain
$$
 p(u+v)a^3(\xi+a/2)=a\Delta_a^x R(x)                          \tag{8}
$$
for a polynomial $R$ independent of $a$. The $a^2$ coefficient
forces $R'=0$, and $u+v\ne0$ in the case under consideration.
Hence $p=0$. This proves that
$$
 P=ab(J(x+a)-J(x+b)),\qquad
 G_i=r a(J(x+a)-J(x))+b_i(x;a).                               \tag{9}
$$

## Cancellation of the ghost coefficient

We use the [independent two-loop rules](../../../notes/reviews/2026-12-13-d4lift.md#oriented-matter-line-and-exact-moments).
Terms with only matter cannot give a pure ghost. In the fan
image of $G_i$ the intercept has no derivative on either matter
slot and gives zero by endpoint reflection followed by
antisymmetry of the two emitted ghosts. Since every charged
species now uses the same $J$, it suffices to work per species.
Zero-charge species do not contribute.

In this section $T=a+b+c$ is the sum of the three outgoing
ghost momenta. Let $\operatorname{Alt}$ be antisymmetrization
by summing over all six permutations of $a,b,c$ with their
signs. A common nonzero normalization for converting to an
alternating coefficient will not affect vanishing. For the
tadpole, let $h$ be the fraction of the surviving momentum
entering one root spoke. For the fan put sources $b,c$ at the
left and right endpoints, with inward spoke currents $x_0,x_1,x_2$.
Use $\mathbb E$ for the respective normalized current integrals.
After removing $q_i^3abc/3$, the two contributions in (9) are
$$
 \tfrac12\operatorname{Alt}\mathbb E
     [c(J(a+hc)-J(b+hc))]
  \;-\;\operatorname{Alt}\mathbb E
     [x_0(J(a+x_1)-J(x_1))].                                 \tag{10}
$$
In the first term the factor is $2/4$ from the two $B$ assignments.
The second has one $B$ and two distinct end slots, with Wick sign
minus in the displayed $B\phi_i\psi_i c$ order. Rotating three
ghosts gives sign plus in both terms. The first term reduces to
$\operatorname{Alt}\mathbb E[cJ(a+hc)]$.

Here are the two current identities needed in (10).
The tadpole fraction $h$ has density
$$
              \tau(h)=3(\sqrt h+\sqrt{1-h}-1),\qquad 0<h<1 .
$$
Indeed it is $sU+(1-s)V$ with $U,V$ independent uniform on
$[0,1]$ and $s$ independent of density
$\tfrac34 s^{-1/2}(1-s)$ by the two-loop resistance change.
The conditional density is
$\min(h,1-h,s,1-s)/(s(1-s))$. For $h<1/2$ its average
has derivative
$\frac34\int_h^{1-h}s^{-3/2}\,ds
=\frac32(h^{-1/2}-(1-h)^{-1/2})$ and is zero at $h=0$.
Reflection gives the stated expression on the other half.

For any polynomial $L$, define $\rho(h)=3(1-\sqrt h)^2$. Then
$$
 \mathbb E[(x_0-x_2)L(x_1)]
       =\int_0^1\rho(h)\{bL(hb)-cL(hc)\}\,dh .                \tag{11}
$$
In fact, with independent uniform $U,V$ and independent $t$ of
density $\tfrac32\sqrt t$, one has $x_1=t(Ub+Vc)$ and the
conditional mean of $x_0-x_2$ is $(1-U)b-(1-V)c$. The two
other simplex coordinates have the same conditional mean, so
their difference drops out. For $L(x)=x^n$ expand the power.
Every mixed coefficient in the uniform average cancels by
$$
 \frac{\binom{n}{j-1}}{j(j+1)(n-j+2)}
 =
 \frac{\binom{n}{j}}{(j+1)(n-j+1)(n-j+2)}
 \qquad (1\le j\le n).
$$
The two pure coefficients are opposite, with magnitude
$1/((n+1)(n+2))$. Multiplying by $\mathbb E[t^n]=3/(2n+3)$
gives $\int_0^1 h^n\rho(h)\,dh$, proving (11).

In the second term of (10), alternating $b,c$ replaces $x_0$
by $(x_0-x_2)/2$. Use (11) with $L(x)=J(a+x)-J(x)$.
Terms independent of two ghost labels have zero alternation,
and exchanging $b,c$ in the first output of (11) reverses
the sign. Thus (10) equals
$$
          \operatorname{Alt}\int_0^1(\tau(h)+\rho(h))cJ(a+hc)\,dh .
$$
Because $J(T-x)=-J(x)$, the alternating factor is unchanged by
$h\mapsto1-h$ combined with exchanging $a,b$. The symmetrized
density is exactly
$$
         \tau(h)+\tfrac12(\rho(h)+\rho(1-h))=\tfrac32 .
$$
Finally $c\int_0^1 J(a+hc)\,dh$ is a primitive at $T-b$ minus
the same primitive at $a$, so its alternation vanishes. This
proves the theorem.

## Consequences for the fourth map

In the relative three-ghost sector the classical operator vanishes
identically, with no boundaries. The theorem removes all two-loop
boundaries there. Each $\partial^jY$ has coefficient one at
$c_1c_2c_{3+j}$, since the largest index requires every added
derivative on the last factor. Differentiation commutes with every
graph operator by [current conservation](derivatives.md#why-differentiation-propagates-the-actual-arrow),
so differentiating the actual lifted representative proves (1).
A nonzero right side proves survival of its source as well.
In the absolute sector right multiplication by the undifferentiated
ghost preserves the differential on the neutral block. The two
targets are in separate direct summands.

For real charges with $v=\pm u\ne0$, the displayed arrow vanishes.
The same formula has extra zeros $z^2+1=0$ and $z^2-z+1=0$ at
$z=v/u$ in the algebraic complex family. At a zero of the
coefficient this argument does not assert survival of all
differentiated sources. If just one species is charged the incoming
vanishing need not hold. The [single-flavour example](../../../papers/II_supercharges/sec3_three.tex)
has nonzero two-ghost image, and multiplying that cycle by $c_3$
on the right already gives a nonzero three-ghost image.
In detail at charge $q\ne0$ the cycle
$(-B^2 c_1/2+B(\partial\phi)\psi)c_3$ maps to
$q^3c_1c_2c_3/2$, so the lower bound on the number of charged
species is necessary for this vanishing statement.

## Checks

The [replay](pure_ghost.py) verifies the polynomial shift identities,
the two reduced moment laws through degree sixteen, and cancellation
directly on jets for $J(x)=x^n-(T-x)^n$ through $n=12$.
The [receipt](pure_ghost.json) keeps the nontrivial tadpole outputs
before cancellation by the fan. The [independent review](../../../notes/reviews/2026-12-13-pure-ghost.md)
uses a different integral calculation.

~~~sh
python3 -B pure_ghost.py | cmp - pure_ghost.json
~~~
