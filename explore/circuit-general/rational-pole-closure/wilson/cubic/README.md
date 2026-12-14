# Three Wilson exchanges at every transverse angle and derivative order

For the [two straight lines](../../../../line-defects/4d-cs-crossing/README.md), place arbitrary nonnegative holomorphic derivative counts $a_i,b_i$ at the A and B endpoints of each of three direct exchanges. Keep the two Wilson orders separately. Put $m_i=1+a_i+b_i$, $J=\sum_i(m_i-1)$ and use $z=z_A-z_B\ne0$. With colour and local coupling coefficients suppressed, the complete scalar is
$$
 \frac{\hbar^3(-1)^{\sum_i a_i}\prod_i(m_i-1)!}{z^{3+J}}\,\mathcal P(\theta).
$$
For $0<\theta<\pi$, put $t=\cot\theta$, $\phi=\pi/2-\theta$. Each individual result is positive after removing this prefactor and satisfies
$$
 \boxed{\quad \pi^2\mathcal P(\theta)\in\mathbb Q[\pi,\phi,t],
 \qquad \deg_t=2J+3,\qquad \deg_{(\pi,\phi)}\le3 .\quad}
$$
The degree in $t$ is exact for **every** pair of orders and every jet word. This extends the [six bare exchanges](../../../../line-defects/4d-cs-crossing/angular-exchanges.md) to jets on any subset of slots. Exchanging unequal shapes changes a labelled probability, so division of an unlabelled order statistic by six would generally be wrong.

For instance, take order $123$ on line A with $m=(1,2,1)$, at $\theta=\pi/4$. The entries below are $\pi^2\mathcal P$.

| B order | Value |
|---|---|
| $123$ | $21\pi^3/32-463\pi^2/480-45\pi/16-1$ |
| $132,213$ | $3\pi^3/32-329\pi^2/960+3\pi/32+1/2$ |
| $231,312$ | $-3\pi^3/16+271\pi^2/960+27\pi/32+1/2$ |
| $321$ | $-15\pi^3/32+617\pi^2/480+15\pi/16-1$ |

They sum to $\pi^2/5$. At the same orders, jets on A contribute a minus sign for this example, while jets on B contribute a plus sign.

## 1. Overlap of two labelled order intervals

The displacement on each exchange is the difference of its two real line positions, divided by $|z|$. Its plane Jacobian supplies the factor $\sin\theta$ of the propagator. The [single-edge derivative calculation](../perpendicular/README.md#1-ordered-probabilities) gives independent draws of these displacements from
$$
 \frac{m_i\,d^2X}{\pi(1+|X|^2)^{m_i+1}} .
$$
The two line parameters are ordered by scalar products with unit vectors at angle $\theta$. Indeed for displacement $s(1,0)-r(\cos\theta,\sin\theta)$ one takes $(\sin\theta,-\cos\theta)$ and $(0,-1)$, giving $\sin\theta$ times $s,r$. In particular all chambers have positive mass.

Label the first order $a,b,c$, and let $\beta_i$ be the triangle angle at the point labelled $i$. Define
$$
 T_i(\theta)=\mathbb E[(\beta_i-\theta)_+],\qquad
 U_i(\theta)=T_i(\theta)+\theta-\mathbb E\beta_i
             =\mathbb E[(\theta-\beta_i)_+].
$$
Here $x_+=\max(x,0)$. The entire list of probabilities is obtained as follows.
$$
\begin{aligned}
 \mathcal P_{abc,abc}(\theta)&=\frac{T_b(\theta)}{2\pi},\\
 \mathcal P_{abc,bac}(\theta)&=
 \frac{\theta-U_a(\theta)-U_b(\theta)+T_c(\pi-\theta)}{4\pi},\\
 \mathcal P_{abc,acb}(\theta)&=
 \frac{\theta-U_b(\theta)-U_c(\theta)+T_a(\pi-\theta)}{4\pi}.
\end{aligned}\tag{1}
$$
For the other three orders reverse the second order and replace $\theta$ by $\pi-\theta$.

To see this, rotate a nondegenerate labelled triangle uniformly. Its order $abc$ occupies an arc of angular width $\beta_b$, by the two inequalities on the consecutive differences. A turn by $\theta$ stays in that arc on a length $(\beta_b-\theta)_+$. The two adjacent arcs have widths $\beta_a,\beta_c$ and correspond to the two end transpositions. Reflection of the triangle exchanges which arc follows $abc$ in positive angular direction, with equal probabilities for the two orientations. The preceding neighbour cannot be reached by going around the circle, since $2\pi-\beta_a-\beta_b>\pi$ and likewise for $c$. If the next arc is $bac$, the overlap length is
$$
 \int_0^{\beta_b}\mathbf1_{\{0<\theta-x<\beta_a\}}\,dx
 =\theta-(\theta-\beta_a)_+-(\theta-\beta_b)_+
       +(\theta-\beta_a-\beta_b)_+ .
$$
The identity $\sum_i\beta_i=\pi$ gives (1). Reversal negates the second ordering vector and reflection restores the positive angular convention.

## 2. The correlation moment at unequal shapes

At any label $i$ write the three shapes as $A=m_i$, $B,C$ at the other labels, and put $N=A+B+C$. As for the bare exchanges, mix centred Gaussian displacements with precisions $u_i$ of independent unit-rate gamma laws of shapes $m_i$. Conditional on these variables the two differences leaving $i$ have component correlation
$$
 \rho=\sqrt{uv},\qquad
 u=\frac{u_j}{u_i+u_j},\quad v=\frac{u_k}{u_i+u_k}.
$$
Changing to these variables and integrating out $u_i$ yields the density
$$
 \frac{\Gamma(N)}{\Gamma(A)\Gamma(B)\Gamma(C)}
 \frac{u^{B-1}v^{C-1}(1-u)^{A+C-1}(1-v)^{A+B-1}}{(1-uv)^N}.
$$
Let $M(s)=\mathbb E\rho^{2s}$ for $s\ge0$ and denote the moment with unit shapes by $M_0(s)$. We prove
$$
 M(s)=R(s)M_0(s)+L(s),\qquad
 \deg R=N-3,\quad \deg L\le N-2,\quad R,L\in\mathbb Q[s].
 \tag{2}
$$

Expand the positive denominator by the binomial series and perform both beta integrals. In rising factorial notation $(z)_d=z(z+1)\cdots(z+d-1)$ this gives
$$
 \begin{aligned}
 M(s)&=K\sum_{k\ge0}
 \frac{(k+1)_{N-1}}{(k+s+B)_{A+C}(k+s+C)_{A+B}},\\
 K&=\frac{(A+C-1)!(A+B-1)!}{(A-1)!(B-1)!(C-1)!}.
 \end{aligned}
$$
For $w=k+s$ expand the summand, including $K$, as
$$
 \frac{K(w-s+1)_{N-1}}{(w+B)_{A+C}(w+C)_{A+B}}
 =\sum_{v=\min(B,C)}^{N-1}
   \left(\frac{r_v(s)}{(w+v)^2}+\frac{h_v(s)}{w+v}\right).
$$
The coefficients are polynomials of degree at most $N-1$, and $\sum_v h_v=0$ by decay. Summing the shifts from index one gives
$$
 \begin{aligned}
 M(s)&=P(s)\sum_{\ell\ge1}(s+\ell)^{-2}+Q(s),\qquad P=\sum_v r_v,\\
 Q(s)&=-\sum_v\sum_{\ell=1}^{v-1}
       \frac{r_v(s)+(s+\ell)h_v(s)}{(s+\ell)^2}.
 \end{aligned}
 \tag{3}
$$
For $1\le\ell<v$ the numerator of the partial fraction input vanishes at $w=-v$, $s=-\ell$. At a simple pole this gives $h_v(-\ell)=0$ and $r_v=0$. At a double pole remove its denominator and take the constant and linear terms at $w=-v$ to get $r_v(-\ell)=0$, $h_v(-\ell)=-r'_v(-\ell)$. Indeed the numerator depends on $w-s$ and the derivative of the remaining reciprocal denominator multiplies a zero. Every division in $Q$ is therefore exact and $\deg Q\le N-2$.

The double poles have $v\ge\max(B,C)$ and
$$
 r_v(s)=\frac{(-1)^{B+C}K(1-v-s)_{N-1}}
   {(v-B)!(v-C)!(N-1-v)!^2}.
$$
They all vanish at zero and have leading coefficients of the same nonzero sign. Their derivatives at zero sum to
$$
 P'(0)=(-1)^{B+C}K\sum_{v=\max(B,C)}^{N-1}
 \frac{(-1)^v (v-1)!}{(v-B)!(v-C)!(N-1-v)!}=0 .
$$
Indeed the ratio $(v-1)!/(v-B)!$ is a polynomial of degree $B-1$ with zeros at $1,\ldots,B-1$. Extend the summation down to $C$ using that polynomial. The alternating sum is a multiple of its finite difference of order $N-1-C=A+B-1>B-1$. Thus $P$ has degree $N-1$ and is divisible by $s^2$. In the unit case (3) gives
$$
 M_0(s)=2s^2\sum_{\ell\ge1}(s+\ell)^{-2}-2s+1.
$$
Consequently (2) holds with $R=P/(2s^2)$, $L=Q+(2s-1)R$, even at zero.

## 3. Elementary angular evaluation

For $r=1,2$ let $F_r(\phi)=\mathbb E[\arcsin(\rho\sin\phi)^r]$ and denote the unit-shape versions by $F_r^0$. Define the operator
$$
 \mathcal D=\tfrac12t\left((1+t^2)\partial_t+\partial_\phi\right).
$$
On the curve $t=\tan\phi$ this is $\tfrac12\sin\phi\,d/d(\sin\phi)$. The [bare expectations](../../../../line-defects/4d-cs-crossing/angular-exchanges.md#2-exact-summation-of-both-correlation-expectations) are
$$
 \begin{aligned}
 F_1^0&=(\pi^2/4-\phi^2)t(1+t^2)-t-\phi(1+2t^2),\\
 F_2^0&=(\pi^2/6-2\phi^2)(1+t^2)
         +(\pi^2\phi/6-2\phi^3/3)t(1+t^2)
         -\pi^2/6-2\phi t+\phi^2 .
 \end{aligned}
$$
At any transverse angle,
$$
          F_r=R(\mathcal D) F_r^0 + L(\mathcal D)\phi^r .
 \tag{4}
$$
Indeed apply (2) with $s=k/2$ in each Taylor coefficient of degree $k$ in $\sin\phi$. The series and every finite differentiation converge uniformly on compact subintervals of $|\sin\phi|<1$ by $\rho\le1$. Thus $\mathcal D$ acts by $k/2$. The second term in (4) uses $\arcsin(\sin\phi)^r=\phi^r$.

Let $E_r=\lim_{\phi\uparrow\pi/2}F_r$, which exists by bounded convergence. Compute it from (4) by putting $t=1/y$ and $\phi=\pi/2-\arctan y$ and taking the constant coefficient in $y$. Only terms through the $t$-degree are needed. For example at $A=2$, $B=C=1$, one gets $R(s)=-3s$, $L(s)=1$ and $E_1=\pi/10$.

The [conditional angle integral](../../../../line-defects/4d-cs-crossing/angular-exchanges.md#1-the-original-ordered-measure-and-the-conditional-angle-integral) uses only the correlation and so holds for these gamma shapes. It gives
$$
 2\pi\,\mathbb E[(\beta_i-\theta)_+\mid\rho]
 =(\pi-\theta)^2+\arccos(\rho)^2-\arccos(-\rho\cos\theta)^2.
$$
Setting $\theta=0$ gives $\mathbb E[\beta_i\mid\rho]=\arccos\rho$. Expand the two squares to obtain
$$
 \mathbb E\beta_i=\pi/2-E_1,\qquad
 2\pi T_i(\theta)=(\pi/2+\phi)^2-\pi(E_1+F_1)+E_2-F_2 .
 \tag{5}
$$
For use in (1) the endpoint constants have degree at most $r+1$ in $\pi$. This follows from (4) by the constant-term rule. Thus the total degree in $\pi,\phi$ after multiplication of (1) by $\pi^2$ is at most three.

## 4. Sharp degree for each ordering

Every application of $\mathcal D$ increases the degree in $t$ by at most two. On $\phi^r$ the first application increases it only by one. Since $N=J+3$, (2) and (4) show that the largest possible degree in (5) is $2J+3$, from $R(\mathcal D)$ alone. Write $d_i$ for the leading coefficient of this $R$ times the nonzero factor
$$
          \prod_{\ell=0}^{J-1}\frac{3+2\ell}{2}.
$$
The top coefficient of $2\pi T_i$ is precisely
$$
 -d_i(\pi^2/4-\phi^2)(\pi+2\phi/3).
$$
The same-order coefficient in (1) therefore survives. For the $bac$ order multiply by $8\pi^2$ and use $t\mapsto-t$, $\phi\mapsto-\phi$ at $\pi-\theta$. The leading coefficient is
$$
 (\pi^2/4-\phi^2)
 \big[(d_a+d_b)(\pi+2\phi/3)+d_c(\pi-2\phi/3)\big].
$$
It cannot vanish identically because $d_c\ne0$. Exchanging $a,c$ gives the other adjacent case, and reflection preserves degree. These polynomial degrees also cannot be lowered using a polynomial relation on the angle curve. In any such relation, a nonzero highest coefficient in $\phi$ would have to vanish at every pole $\pi/2+k\pi$ of $\tan\phi$ by analytic continuation, impossible for a nonzero polynomial.

## Replay

[Finite algorithm](cubic.py) · [Tests](checks.py) · [Exact sample values](checks.json)

~~~sh
python3 -B checks.py | cmp - checks.json
~~~

The code uses python-flint. The routine `chamber(A,B,left,right)` returns the polynomial for $\pi^2$ times the scalar with powers of $z,\hbar$ removed, including factorials and signs. The labels in Python begin at zero. Both jet tuples are indexed by exchange label.

The replay checks 315 integer and half-integer moments by summing their rational functions after specializing the powers, independently of the polynomial operators. All six bare expressions agree symbolically. Through total jet degree seven all 720 chamber polynomials pass the sharp degree, reversal and line-exchange identities, whole-line differentiation, and [independent perpendicular integration](../perpendicular/README.md). The 120 one-line sums, 240 two-exchange marginals and 1,200 nonmatching endpoint limits are checked exactly. The receipt also evaluates a mixed jet word of total degree twenty.
