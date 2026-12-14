# The two charged species and the three-ghost target

I checked [the all-spin result](../../explore/physics/3d-induced-level/pure_ghost.md)
in the zero-level, zero-superpotential, flavour-neutral complex.
This review covers the two-loop map from $(R,a)=(2,2)$, the
differentiated fourth arrow and the corresponding lower bounds.
I use the classical operator, the graph differential identity and
the two-loop normalization in [Paper II](../../papers/II_supercharges/sec3_three.tex).
The intercept test below explains the role of repeated flavours.
The current calculation uses [the other fan coordinates](../../explore/physics/3d-induced-level/derivatives.md)
and gives a second proof of the required cancellation.

## The intercept

Work over polynomials in total momentum $T$. Eliminate the partner
momentum in $B\phi_i\psi_i c$ and choose the order indicated by that
word. In the $BBcc$ equation the $1/4$ convention cancels both
permutation multiplicities. The extra ghost in the action on the
scalar crosses one partner. Consequently the relation is precisely
(2) of the proof. A primitive in the scalar momentum of the first
ghost coefficient eliminates that coefficient. This is an allowed
classical boundary since $q_i\ne0$ on the species being changed.
Its two-loop image vanishes by anticommutation, as the two-loop
image of the primitive has only ghosts. Coefficient extraction in
the second ghost at zero then gives the common slope $g$ in (3).
All these operations keep $T$ as an independent variable.

In mixed order $\phi_1\psi_1\phi_2\psi_2 c$, the two $B$
contributions are $+vG_1,-uG_2$ before moving them across the
equality. The first ghost coefficient imposes invariance under
simultaneous translations of the two scalar momenta by $(ut,vt)$,
the partner momenta shifting oppositely. Applied to the full mixed
relation this gives the reflection of $g$. Symmetry of the two
$B$ slots now gives commuting finite differences for $g/a$ with
$a$ the ghost momentum. Differentiating at zero produces
$$
 g/a=J(x+a)-J(x)+P_0(a),\qquad P_0(0)=P_0'(0)=0.
$$
Here and below center the pair sum $x$ by subtracting $T/2$,
so $J(-x)=-J(x)$. This leaves $T$ free. Reflection and
commuting differences alone would allow $P_0$.

Write $\Delta$ for the shift by $a$ minus the identity on $x$.
With $w=vr_1-ur_2$, the mixed shift on $K(x,w)$ is
$$
 \mathcal L K=u(K(x+a,w+va)-K(x+a,w))
             +v(K(x,w-ua)-K(x,w)).
$$
At order $a^2$, taking one $w$ derivative gives
$(\partial_x+(u+v)\partial_w/2)K_{ww}=-J'(x)/(uv)$.
Thus after subtracting $-w^2J(x)/(2uv)$ the freedom is a
polynomial of $z=w-(u+v)x/2$ plus terms affine in $w$. On the
first polynomial the operator is identically zero at $u=\pm v$,
forcing $P_0=0$ there. Otherwise the cubic Taylor coefficient is
$uv(v^2-u^2)\partial_z^3/24$ and must be affine. Since
$$
 \mathcal L z^4=uv(v^2-u^2)a^3(z-ua/2),
$$
the only remaining possibility is $P_0=p a^2$.

For repeated species let $y$ be the centered total of the first
scalar and second partner. The four $B$ replacements in canonical
order, after division by the charge, are
$$
 G_i(-x-a,r;a)-G_i(x,r';a)
  -G_i(-y-a,r;a)+G_i(y,r';a).
$$
There are four terms because the other side has two symmetric
scalars and two antisymmetric partners with normalizing factor
$1/4$. At first order in $a$ the matter coefficient is invariant
under shifting the two scalars equally and the two partners
oppositely. Its only other variables besides $T$ are $x,y$.
The four matter shifts give the product of the $x,y$ differences.
Now $r-r'=x+y+a$, so $p$ drops out. Subtract the particular pair
$$
 H^J=(x^2 J(y)-y^2J(x))/2,\qquad B^J=a(x+a/2)\Delta J(x)
$$
from the matter coefficient and the reflected difference of the
intercept. The order-$a^2$ identity forces the remaining matter
coefficient to be $yR_i(x)-xR_i(y)$ modulo separate one-variable
terms, by integration of its mixed derivative. Substitution and
reflection $x\mapsto-x-a$ give the remaining intercept difference
$a\Delta R_i$, using the even part of $R_i$.

Finally the reflected difference of the mixed $J$ intercept less
$(u+v)B^J$ is $-(u+v)a\Delta(xJ(x))$. The terms affine in $w$
also give $a$ times a difference in $x$. The quartic therefore
forces $p(u+v)a^3(x+a/2)=a\Delta R$ with $R$ independent of $a$.
Order $a^2$ makes $R$ constant, so $p=0$. This step uses no
exceptional-ratio division beyond the two cases treated separately.

## Independent integration of the alternating coefficient

Remove the symmetric factor $q_i^3abc/3$ and write $\operatorname{Alt}$
for the signed sum over $a,b,c$. In odd slot order the fan
permutation $(2,0,4,3,8,1,5,9)$ has seven inversions, giving
the minus sign in (10). The cycle has two assignments on the
normalized $BBcc$ coefficient, giving $+2/4$. The intercept
depends only on the middle current and vanishes under endpoint
exchange. Use sources $b,c$ on the fan and write $V=1-S$,
$t=T_{\rm fan}/V$, $p=rV$ in the cited fan coordinates. Then
$s,t$ are independent uniforms, independent of $r,V$,
and $p$ has density $3\sqrt p/2$ because
$$
 \mathbb E p^n=\frac{(3/2)_n}{(2)_n}\frac{(2)_n}{(5/2)_n}
             =\frac3{2n+3}.
$$
Putting $d=sb+tc$ gives $x_1=pd$ and $x_0=b(1-s)+(V-p)d$.
The last term of $x_0$ is symmetric under swapping $(s,b),(t,c)$.
For the remaining term, choose $L''=J$ with $L(T-x)=-L(x)$,
now in the uncentered coordinate. Integrating in $s,t$ gives
$$
 \int_0^1\!\!\int_0^1 (b(1-s)-c(1-t))J(a+pd)\,ds\,dt
 =
 \frac{L(a+pb)-L(a)}{p^2 b}
 -\frac{L(a+pc)-L(a)}{p^2 c}.
$$
This follows by ordinary integration twice. The difference
quotients extend polynomially in $b,c$ and the combined expression
is regular at $p=0$. Terms from $J(pd)$ have zero alternation
since they depend only on one of $b,c$ and the fixed total.
Restoring the factor $1/2$ from antisymmetrizing the two endpoints
gives the fan expression without its Wick sign as
$$
 \operatorname{Alt}\frac32\int_0^1 p^{-3/2}
                  \frac{L(a+pb)-L(a)}b\,dp.
$$
At zero the integration-by-parts boundary vanishes by the first
difference. At one it vanishes under alternation by exchanging
$a,c$ and using the reflection of $L$. The expression becomes
$$
 3\operatorname{Alt}\int_0^1 p^{-1/2}L'(a+pb)\,dp
 =-3\operatorname{Alt}\int_0^1
      b(\sqrt p+\sqrt{1-p}-1)J(a+pb)\,dp .
$$
Indeed $L'$ is reflection-even, so one first replaces $p^{-1/2}$
by $(p^{-1/2}-(1-p)^{-1/2})/2$ and then uses the primitive
vanishing at both ends. Exchanging $b,c$ gives the cycle
contribution, since its fraction is $sS+t(1-S)$ with
$S$ of density $3S^{-1/2}(1-S)/4$. The two-uniform convolution
has density $3(\sqrt p+\sqrt{1-p}-1)$ after averaging $S$.
This proves cancellation for every polynomial degree.

The nonzero coefficient of $c_1c_2c_{3+j}$ in $\partial^jY$
is one, and the preceding calculation excludes every possible
incoming two-loop boundary there. Differentiation of the corrected
representative commutes with the graph operators by conservation.
When the displayed fourth coefficient is nonzero, the two absolute
targets therefore survive to that arrow and give independent
images, using right multiplication by $c_0$ after differentiation.
The argument does not classify other fourth arrows, or assert
survival of these sources at zeros of the coefficient.

The [exact tests](2026-12-13-pure-ghost.py) check the two intercept
identities with polynomially independent charges, all mixed
coefficients in the fan moment through power 128 and the cycle
moments directly by the simplex rule. The [receipt](2026-12-13-pure-ghost.json)
is reproduced with Python and SymPy.

~~~sh
python3 -B 2026-12-13-pure-ghost.py | cmp - 2026-12-13-pure-ghost.json
~~~
