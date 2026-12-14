# The opposite double charge on the two-loop page

The remaining upper tail of [the degree-three calculation](pure_three_rank.md)
can be removed entirely. For all real nonzero charges $u,v$ with
$u^2\ne v^2$, count $a\ge6$ and $n=J-a$ the exact answer is
$$
 \boxed{\displaystyle
 \sum_n t^n\dim(E_3^{3,a})_{a+n}
 =\frac{t^5+4t^6+(1-\epsilon)t^7}{1-t},
 \quad \epsilon=\mathbf1_{(2u+v)(u+2v)=0}.}
$$
It suffices to prove injectivity on the extra curl in the
resonant case, independently of the one-ghost image. Exchange
species and normalize charges to $(1,-2)$. We give a single
family of tests for $n=m+4$, $m\ge4$.

## A gauge relation

On the five curl variables of [the classical computation](pure_three.md)
put
$$
 x=X_1+X_2,\quad p=X_1X_2,\quad y=Y_1+Y_2,\quad q=Y_1Y_2,
 \quad w=y-z .
$$
Use the polynomials
$$
 h_j=X_1^j+X_2^j-2Y_1^j-2Y_2^j+z^j,
 \qquad M=(z^2-zx+p)(z^2-zy+q).
$$
Define
$$
 Q_3=-\frac{8w^2-2wz-4z^2-2q}{3},\qquad Q_4=w-z .
$$
Then $R=Q_3h_3+Q_4h_4+2zM$ belongs to $(h_1,h_2)$.
Indeed after putting $x=z+2w$, $p=w^2+2q$ one obtains
$$
 h_3=3w(wz-2q),\qquad h_4=4q^2+8(w+z)h_3/3,\qquad
 M=2q^2-w^3z/2+(4z-w)h_3/6
$$
and the claimed cancellation by substitution.
To specify $Q_1,Q_2$ exactly, use $A=h_1$, $B=h_2$ as
coordinates in place of $x,p$ and express $R$ as $r(A,B)$,
holding $y,q,z$ fixed. Take
$$
 Q_1=-\frac{r(A,B)-r(0,B)}{A},\qquad
 Q_2=-\frac{r(0,B)}B.
$$
Thus the four coefficients $T_j=w^{m-3}Q_j$ give a Koszul
cycle of total degree $m+2$ since
$\sum_j T_j h_j=-2w^{m-3}zM$.

At the point $L=(X_1,X_2,Y_1,Y_2,z)=(1,1,1,0,0)$,
$$
 (T_1,T_2,T_3,T_4)(L)=(0,2,-8/3,1),\qquad
 (\partial_{Y_2}+\partial_z)T_1(L)=-2 .
 \tag{1}
$$
For the derivative vary $Y_2=z$ together from zero. Along
this line $M=0$, $h_j=-z^j$, so $T_1+zT_2+z^2T_3+z^3T_4=0$.
The value of $T_2$ also follows by varying $X_1$ with the other
coordinates fixed, since $\sum j T_j(L)=0$.

Pair this cycle with the one-ghost test in
[the two-loop calculation](pure_three_d2.md#the-one-ghost-subspace).
Concretely pair $T_j$ by differentiation at zero against the
curl coefficient of $c_j$, multiplied by $j!$. The factorial
cancels the $1/j!$ in the positive gauge operator. The relation
above kills every gauge boundary, and the test uses only ghost
indices one through four. On a source one-ghost generator the
tested output carries its original ghost of order $m+1$ or
$m+2$, so the pairing vanishes.

## The one-ghost output

Use $B^{[r]}=B^r/r!$, $h=a-2$,
$F=\phi_1(s)^2\phi_2(s)$ with the full Taylor series including
constant terms, and $\lambda_i=\phi_{i,1}$. The extra
[resonant lift](pure_three.md#constructing-the-lifts-in-all-higher-degrees)
is the coefficient of $s^{m+3}$ in
$$
 \left(B^{[a-1]}\psi_{1,1}+B^{[a]}c_1/p_1\right)
       \frac{F}{p_1p_2}.
$$
Its curl is a nonzero multiple of the average of
$(X_1+X_2+Y_1)^m$, independent of $z$. This spans the
one-dimensional candidate in these weights.

To expose the one-ghost test, subtract the full differential
of the following primitive, using the full $F$ throughout:
$$
 \frac23\left[
  \left(B^{[h-2]} B_2-B^{[h-1]}\sum_i\frac{\phi_{i,2}}{p_i}\right)
     \psi_{1,1}
  + B^{[h-1]}c_1 B_2/p_1
 \right]\frac{F}{p_1p_2}.
 \tag{2}
$$
The first term removes the ghost-free output as in
[the primitive formula](pure_three_rank.md#removing-the-two-partner-output).
The second removes the $B_2\psi_{1,0}$ term created by the
first. All remaining partner zero jets have zero curl after
their extra poles are removed by a gradient. In detail the
one-ghost output is now $\delta$-closed. A term
$\psi_{i,0}/p_l$ with another pole beyond the common denominator
has its coefficient divided by $q_i$ symmetric in $i,l$,
by the two-partner equation. Hence these terms and the
simple-pole zero jets can be removed using only undifferentiated
$B$ slots.

Write $f(r;j,l)$ for the unsigned fan coefficient with left
jet order $r$, middle and right orders zero, and output orders
$j,l$ in that order. It includes the bare coefficient $1/3$.
With the ghost on the left, omitting the common factor
$B^{[h-1]}/(p_1p_2)$, the terms needed for the curl are
$$
 \sum_{i,r,j,l} q_i^3 f(r;j,l)
 c_j\phi_{i,l}\psi_{1,1}\partial_{\phi_{i,r}} F
 -
 \left(\frac7{10} c_1\psi_{1,2}
     +\frac{16}{5} c_2\psi_{1,1}\right)F .
 \tag{3}
$$
Here $r\ge0$, $j,l\ge1$, $j+l=r+2$. To verify all terms:

* The scalar endpoint of the path gives the displayed sum.
  Its derivative on the denominator gives
  $-\sum_i q_i^3\lambda_i\psi_{1,1}F/(3p_i)$ with $c_1$.
  The three-$B$ fan on the source ghost gives
  $\sum_i q_i^3\lambda_i\psi_{i,1}F/(3p_1)$ with $c_1$.
  Subtracting (2) adds
  $\frac43\sum_i q_i\lambda_i(\psi_{1,1}/p_i-\psi_{i,1}/p_1)F$.
  These three expressions sum to zero at charges $(1,-2)$.
* The partner endpoint gives
  $-c_1\psi_{1,2}F/30-c_2\psi_{1,1}F/5$, using the two
  first moments and moving the emitted ghost to the left.
  The cycle contributes $(1-8)c_2\psi_{1,1}F/3$.
* In (2) the gauge coefficient of $c_2$ on the scalar sum
  is $1-2=-1$. Also the partner replacement of $B_2$ in
  the last term contains $-p_1\psi_{1,2}$. After the ghost
  signs and subtraction, the two surviving simple-pole terms
  are $-2(c_2\psi_{1,1}+c_1\psi_{1,2})F/3$.
  The gauge variation of $F$ itself is zero.

## The fan cancels in the pairing

The [ordinary-jet moment formula](../../../notes/reviews/2026-12-13-d4lift.py)
for a single left jet gives, with $l=d+1$ and $r=j+d-1$,
$$
 \frac{j!(d+1)!}{r!} f(r;j,d+1)
  =\sum_{i=d}^{r}\frac{1}{(2i+1)(2i+3)}
  =\frac{j}{(2d+1)(2d+2j+1)}
  =\frac12\int_0^1(1-t^{2j})t^{2d}\,dt .
 \tag{4}
$$
Indeed the moment term with summation indices $i$ and $i-d$
has the ratio $(1/2)_i/(3(5/2)_i)$ of rising factorials,
and its binomials and integration factors give
$$
 \frac{\binom ri\binom i{i-d}}
 {(i-d+1)\binom j{i-d+1}(d+1)}
   =\frac{r!}{j!(d+1)!}.
$$

Use the curl sign sending $\psi_{1,1}$ to $-\lambda_2$.
Each of the three scalar slots of $F$ is distinguished in
turn by the first sum of (3). Before symmetrizing, place the
two original first-species slots at $X_1,X_2$, the other at
$Y_1$ and the new $\lambda_2$ at $Y_2$. Averaging does not
change a pairing with symmetric $T_j$. If the distinguished
slot is $V$, the two untouched original slots contribute
$s e^{sU}$ each at their respective variables $U$. The
distinguished slot contributes
$s^r(d+1)V^d/r!$ times $f(r;j,d+1)$. Thus after extracting
$s^{m+3}$ and applying the differential pairing, the coefficient
of $V^d$ in $T_j$ is weighted precisely by (4). The $d!$
comes from differentiation in $V$, and the untouched variables
are evaluated at one.

Consequently the sum over $j$ for this distinguished slot
vanishes. Indeed in the relation $\sum T_j h_j=0$ modulo $M$
replace the coordinate $V$ of $L$ by $t^2$ and keep the others
fixed. Then $M=0$ and $h_j=q_V(t^{2j}-1)$ where $q_V$ is
the nonzero charge of that slot. Formula (4) integrates this
zero relation, multiplied by a constant independent of $j$.

Finally the two remaining terms of (3) have curls given by the
coefficients of $s^{m+3}$ in
$$
 \left(\frac{7}{5}c_1(z+Y_2)+\frac{16}{5}c_2\right)
 s^3 e^{s(X_1+X_2+Y_1)}
$$
before averaging. Pairing by (1) with the ghost factorials gives
$$
 \frac75(-2)+2\frac{16}{5}\cdot2=10 .
$$
This is nonzero in every weight and independent of the
one-ghost image. The splitting by overall derivative order
in [the rank proof](pure_three_rank.md#a-sufficient-list-of-primitives)
applies. This removes the entire possible resonant tail and
proves the formula.

The [replay](pure_three_resonance.py) checks the polynomial
relation, both contact coefficients, the fan law against the
raw moments through order twenty, and the individual slot
pairings in six weights. The [receipt](pure_three_resonance.json)
records the intermediate values.

~~~sh
python3 -B pure_three_resonance.py | cmp - pure_three_resonance.json
~~~
