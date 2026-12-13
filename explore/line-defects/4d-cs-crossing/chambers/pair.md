# Both ordered two-vertex integrals at every jet degree

Take the [two-vertex bulk graph](../individual-bulk/two_vertex.md) with vertices $U,V$ appearing in this order on line A. Line B has order $U,V$ or $V,U$. At the four indicated endpoints $AU,AV,BU,BV$ take nonnegative holomorphic derivative orders $j_1,j_2,j_3,j_4$, respectively, on the individual incident propagators. These are vertex labels, so on the reversed B order the derivative orders encountered are $j_4,j_3$. Put $J_A=j_1+j_2$ and $J=\sum_i j_i$. The graph carries $\hbar^{3+J}$ for jets of their homogeneous orders. We omit powers of $\hbar$, color tensors and coupling coefficients. All physical coefficients are obtained by multiplying back the prescribed couplings at each slot, with no extra factorials.

For $z=z_A-z_B$, $c=\cos\theta$, $0<\theta<\pi$, both ordered answers are $z^{-3-J}$ times elementary functions of the angle. The following gives finite formulas at every degree. For example at $\theta=\pi/2$ the ten degree-two assignments reduce to the four entries in this table. Opposite order negates the displayed number.

| Derivative slots | Same order after extracting $z^{-5}$ |
|---|---|
| Twice on any one endpoint | $1/12-71/(72\pi^2)$ |
| Both vertices on the same line | $1/24-37/(72\pi^2)$ |
| Both lines at the same vertex | $37/(48\pi^2)-1/16$ |
| Different lines and vertices | $35/(48\pi^2)-1/16$ |

In particular a degree-two insertion at one endpoint differs from one quarter of the result of differentiating an entire line twice. These are individual connected order-five scalar coefficients.

## 1. The four currents in the original Gaussian

Retain the [Schwinger parameters of the ordinary calculation](../individual-bulk/two_vertex.md#1-keep-the-endpoint-inequalities-in-the-original-gaussian-integral). They are $A\lambda,A(1-\lambda)$ on line A, $B\mu,B(1-\mu)$ on line B and $k$ on the central propagator. Write
$$
 f=\lambda(1-\lambda),\quad g=\mu(1-\mu),\quad
 C=k+Af+Bg,\quad
 a=Af/C,\quad b=Bg/C,\quad
 Q=\frac{ABC}{(A+B)C+AB(\lambda-\mu)^2}.
$$
The spectral Gaussian has total conductance $Q$. There are only barred numerator factors. They evaluate at the harmonic means, including all powers arising from endpoint derivatives. At unit voltage on A and zero on B, with $d=A\lambda+B\mu$ and $d'=A+B-d$, the mean at $U$ equals
$$
 \frac{A(\lambda d'+k)}{d d'+k(A+B)} .
$$
The denominator is $(A+B)C+AB(\lambda-\mu)^2$. Multiplication of the drop from A to $U$ by $A\lambda/Q$ gives $\lambda(\mu d'+k)/C=\lambda+a(\mu-\lambda)$. Likewise the normalized current from $U$ to B is $\mu+b(\lambda-\mu)$. Write these two shares as $L,M$ respectively. The other two shares are $1-L,1-M$ by conservation. Thus differentiation of the heat factors adds precisely
$$
 (-1)^{J_A}(Q\bar z)^J L^{j_1}(1-L)^{j_2} M^{j_3}(1-M)^{j_4} .
$$
In particular these powers leave the horizontal integration unchanged. The two Wilson order indicators in it are those of the original graph.

The change from $A,B,k$ to $C,a,b$ has Jacobian $C^2/(fg)$, with $a,b>0$ and $a+b<1$. Then $dC/C=dQ/Q$ at fixed $a,b,\lambda,\mu$. The scale integral of $Q^{2+J}\exp(-Q|z|^2)$ contributes $(J+2)!/|z|^{6+2J}$. The $\lambda,\mu$ measure is uniform on the square after scale integration, as in the [undifferentiated change of variables](../individual-bulk/two_vertex.md#2-the-signed-difference-has-the-same-correlation-marginal). Form the polynomial
$$
 P(a,b)=\int_{[0,1]^2} L^{j_1}(1-L)^{j_2} M^{j_3}(1-M)^{j_4}\,d\lambda\,d\mu .
$$
Use the finite substitution $\lambda^i\mu^j\mapsto1/[(i+1)(j+1)]$ in the expansion. All four shares are between zero and one. Thus the same absolute bounds after scale integration hold for every derivative word, up to the stated factorial and spectral power.

With $r=ab/[(1-a)(1-b)]$, put $F(h)=\arccos(-h)^2/2$. Define
$$
 W(r,c)=(r^{-1}-2+r)\big(F''(c\sqrt r)-1\big)+r-1 .
$$
The complete same-order scalar is
$$
 \boxed{\frac{(-1)^{J_A}(J+2)!}{16\pi^2 z^{3+J}}
       \int_{a,b>0,\,a+b<1} P(a,b) W(r,c)\,da\,db .}
$$
The opposite order replaces $W(r,c)$ by $-W(r,-c)$. To verify the kernel explicitly, the variables $q,t$ in the earlier Gaussian calculation become $q=a/(a+b)$ and $t=(1-a-b)/(a+b)$ with absolute Jacobian $(a+b)^{-3}$. Writing $D=(1-a)(1-b)-c^2ab$, the sum of the unrestricted and sign-product horizontal terms gives
$$
 \frac{(1-a-b)^2 c\arccos(-c\sqrt r)}{\sqrt{ab}\,D^{3/2}}
 -\frac{(1-a-b)(1-c^2)}{D}.
$$
Using $F''(h)=1/(1-h^2)+h\arccos(-h)/(1-h^2)^{3/2}$ yields $W$. The unrestricted term is odd in $c$ and the sign-product term is even. Each single chamber has one quarter of their sum or difference, which is included in the prefactor.

## 2. Finite elementary evaluation at every angle

Write $\int$ in this section for integration with $da\,db$ on the open triangle above. For $p,q\ge0$ define
$$
 M_{p,q}(k)=\int a^p b^q r^k,\qquad
 J_{p,q}(k)=\int a^p b^q r^k (F''(c\sqrt r)-1).
$$
We need $k=0,1$ for $M$ and $k=-1,0,1$ for $J$. For the monomial $a^pb^q$ the required answer before the prefactor is
$$
 J_{p,q}(-1)-2J_{p,q}(0)+J_{p,q}(1)+M_{p,q}(1)-M_{p,q}(0).
$$

Set $B_{p,q}=(p+1)!(q+1)!/(p+q+3)!$. Use
$$
\begin{aligned}
 (p+2)M_{p+1,q}(k)
    &=(p+1+k)M_{p,q}(k)-B_{p,q},\\
 (p+2)J_{p+1,q}(k)
    &=\left(p+1+k+\frac c2\partial_c\right)J_{p,q}(k)
       - B_{p,q}\big(F''(c)-1\big).
\end{aligned}
$$
Both families are symmetric in $p,q$, so these rules terminate. The direct proof integrates the $a$ derivative of $a^{p+1}(1-a)b^q r^k$ times the indicated function. One uses $a(1-a)\partial_a r=r$. At $a=1-b$ the ratio is one, giving exactly the beta term. At zero the lower boundary vanishes even at $k=-1$ because $F''(h)-1$ vanishes linearly at zero. All fixed $c$ derivatives on compact subintervals of $(-1,1)$ have an integrable majorant proportional to $1+1/\sqrt{ab}$ for these integrands. This version of the recurrence follows the direct integration by parts in the independent check.

Here are all the initial values. Use the closed elementary expressions for [the no-inversion probability $p_0$](../angular-exchanges.md), [the unrestricted integral $H$](../cubic-trace.md) and [the signed integral $S$](../individual-bulk/two_vertex.md#3-complete-evaluation-by-the-original-moment-recurrence), at $\theta=\arccos c$. Put
$$
 I(c)=\frac14\left[(\pi-\theta)^2+\frac{\pi^2}{18}+\frac23
                    -\frac{2\pi^2}3 p_0(\theta)\right].
$$
Then
$$
\begin{aligned}
 M_{0,0}(0)&=1/2,\qquad M_{0,0}(1)=\pi^2/6-3/2,\\
 J_{0,0}(1)&=I''(c)-M_{0,0}(1),\\
 J_{0,0}(0)&=c I'(c)+c^2 I''(c),\\
 J_{0,0}(-1)&=2\pi^2(H(\theta)+S(\theta))+2J_{0,0}(0)-J_{0,0}(1)
              +M_{0,0}(0)-M_{0,0}(1).
\end{aligned}
$$
Indeed $I(c)=\int F(c\sqrt r)$. This follows from the [conditional angle integral](../angular-exchanges.md#1-the-original-ordered-measure-and-the-conditional-angle-integral), since $2\,da\,db$ induces the probability density there on $\sqrt r$. One can check directly by putting $x=a/(1-a)$ and $b=r/(x+r)$. The density of $r$ for $da\,db$ alone is
$$
 K(r)=\int_0^\infty \frac{x\,dx}{(1+x)^2(x+r)^2}
      =\frac{-(1+r)\log r-2(1-r)}{(1-r)^3}.
$$
The first two $J$ equations follow by differentiation and $F''(h)-1=hF'(h)+h^2F''(h)$. The last uses the known same-order integral $(H+S)/(4z^3)$ at zero jet degree.

For the $M$ constants and a second check use
$$
 K(r)=-\frac{d}{dr}\left[r\frac{d}{dr}\left(\frac{r\log r}{1-r}\right)\right],\qquad
 M_{0,0}(w)=\frac12-w+w^2\sum_{j=1}^\infty\frac{1}{(w+j)^2}
 \quad(w>-1).
$$
Twice integrating by parts proves this formula. At integer and half-integer $w$ the sum follows by finite shifts of $\pi^2/6$ and $\pi^2/2$, respectively. This verifies the Taylor coefficients of the elementary $J$ entries at $c=0$ directly.

## 3. Independent perpendicular reduction

At $c=0$ the kernel is $r-1$. Put $D_{p,q}=\int a^p b^q(1-r)$. Then
$$
 D_{0,0}=2-\frac{\pi^2}{6},\qquad
 D_{p,q}-D_{p+1,q}=\frac{p!q!}{(p+2)(p+q+2)!}.
$$
For the difference integrate $a^p b^q(1-a-b)/(1-b)$ at fixed $b$, then use the beta integral. This gives each perpendicular derivative coefficient in $\mathbb Q+\pi^{-2}\mathbb Q$ after extracting the spectral power. The same-order scalar has strict sign $(-1)^{J_A+1}$ there because the integrand before the explicit sign is positive on the open region. The opposite scalar has reverse sign. Thus every degree is nonzero for each chamber separately.

[Calculation](pair.py) · [Exact values and checks](pair.json)

~~~sh
python3 -B pair.py | cmp - pair.json
~~~

The function value takes the four jet orders as a tuple and the order choice. In its output $t=\theta$, $c=\cos\theta$, $y=\sin\theta$. It returns the scalar with $z^{-3-J}$ removed. The replay checks the Mellin calculation through degree ten, all triangle monomials of degree at most five at the right angle, and the full differentiated-line identity at degree two by summing the individual slots. It records all ten assignments on both chambers at the two indicated angles.
