# Can the loop corrections be a positive average of Moyal brackets?

For the [rank-one cubic](triality.md) let $F=J/e$ be the normalized bulk multiplier. Take real M2 parameters $\epsilon_1+\epsilon_2+\epsilon_3=0$, $e>0$, $e^2=-\epsilon_2\epsilon_3$, so that $\sigma_2=e^2+\epsilon_1^2$, $\sigma_3=-e^2\epsilon_1$. There are two different answers.

* At finite area, a positive average of normalized associative plane-wave phases gives the full multiplier **if and only if $\sigma_3=0$**. This includes arbitrary continuous momentum-dependent rephasings of each product.
* In the [large-area limit](analytic-profile.md) with $\epsilon_1=t/R$, the first six powers of $t$ are reproduced by a positive average on just four real scales between $\epsilon_2$ and $-\epsilon_3$. The bare six-loop integral is essential for this statement. Deleting it gives a negative moment determinant even allowing arbitrary real scales.

These are tests of the binary operation. No positivity assumption on the state space of twisted supergravity is made.

## A finite-area inequality

Work on the oscillatory slice $F(ix)/i$, where $x=[p,q]$ is real. For a real Moyal scale $\theta$ the normalized commutator is $2\sin(\theta x/2)/\theta$, with value $x$ at $\theta=0$. For a probability average of these commutators, differentiation gives
$$
 F'(ix)=\mathbb E\cos(\theta x/2).
$$
The derivative here is with respect to the argument of $F$. Interchanging the derivative with the average uses the bound one. Consequently
$$
  1+F'(2ix)-2F'(ix)^2=2\operatorname{Var}\big(\cos(\theta x/2)\big)\ \ge 0.       \tag{1}
$$
The measured [two-loop coefficient](triality.md#the-two-parameters-from-diagrams) instead gives
$$
 \begin{aligned}
 F'(ix)&=\cos(\sqrt{\sigma_2}\,x/2)
      -\frac{7\cdot323}{1037836800}\sigma_3^2 x^6 \pmod{x^8},\\
 1+F'(2ix)-2F'(ix)^2
     &=-\frac{323}{2471040}\sigma_3^2 x^6 \pmod{x^8}.
 \end{aligned}                                                        \tag{2}
$$
The factor $2^6-4=60$ fixes the sign. By [convergence](convergence.md) this violates (1) on every sufficiently small nonzero real area if $\sigma_3\ne0$. It requires only the derivative at two areas. At $\sigma_3=0$ the exact multiplier has the single scale $\sqrt{\sigma_2}$.

There is a companion test on real normal matrices with $s=\lambda g>0$, $d=-\operatorname{tr}M^2/2>0$, $V=(\operatorname{tr}M^3)^2>0$. There $\sigma_2=24sd>0$ and the parameter denoted by $\sigma_3^2=-1536s^3V$ is negative. For a positive average, four times the Gram determinant of $\sin(\theta x/2)$ and $\sin(\theta x)$ must be nonnegative. Direct expansion gives
$$
 \begin{aligned}
 &(1-F'(2ix))(1-F'(4ix))-\big(F'(ix)-F'(3ix)\big)^2\\
 &\qquad=\frac{323}{205920}\sigma_2\sigma_3^2 x^8\pmod{x^{10}},
 \end{aligned}
$$
which is strictly negative for sufficiently small nonzero $x$. Both obstructions use the same two-loop term.

## Allowing arbitrary associative phases

Take a continuous translation-invariant product on plane waves $E_p$,
$$
 E_p E_q=c(p,q) E_{p+q},\qquad
 |c|=1,\qquad c(p,0)=c(0,p)=1,\qquad
 c(p,q)c(p+q,r)=c(q,r)c(p,q+r).
$$
The ratio $c(p,q)/c(q,p)$ is multiplicative separately in $p,q$ by the last identity. A continuous character of the real plane is an exponential of a real linear form times $i$. The ratio is alternating, hence equals $\exp(i\theta[p,q])$ for a real constant $\theta$ for each product. Thus $b(p,q)=c(p,q)\exp(-i\theta[p,q]/2)$ is a symmetric phase satisfying the same associative identity.

Consider a positive average with fixed, momentum-independent weights, normalizing each commutator by $i\theta$ before averaging. Include the continuous sine quotient at zero scale. After dividing by the area the proposed identity reads
$$
 \frac{F(ix)}{ix}=\mathbb E\left[b(p,q)\frac{\sin(\theta x/2)}{\theta x/2}\right].        \tag{3}
$$
By bounded convergence this holds also at parallel momenta. There the left side is one, so $b(p,q)=1$ almost surely for each such pair. Continuity and a countable dense set give the statement on all parallel pairs simultaneously. In the commutative associative product defined by $b$, take the $n$th power of the product at momenta $p/n,q/n$. The parallel factors disappear and
$$
                  b(p,q)=b(p/n,q/n)^n .
$$
For any unit phase $b$ and real $u$, write $a=\sin u/u$ with $a(0)=1$. Since $-1/\pi\le a\le1$,
$$
             |1-b|^2\le 8(1-a\operatorname{Re}b).
$$
Indeed for $\operatorname{Re}b\ge0$ the factor two suffices, and otherwise $1-a\operatorname{Re}b\ge1-1/\pi$. Apply this inequality at area $x/n^2$. Equation (3) gives
$$
 \begin{aligned}
 \mathbb E|1-b(p,q)|^2
 &\le 8n^2\left(1-\frac{F(ix/n^2)}{ix/n^2}\right),\\
 \lim_{n\to\infty} n^4\left(1-\frac{F(ix/n^2)}{ix/n^2}\right)
 &=\frac{\sigma_2 x^2}{24}.
 \end{aligned}
$$
The expected square is zero. Thus (3) reduces to the ordinary Moyal average, excluded by (2). The proof requires no finite moments of $\theta$ and no differentiability of the individual phases.

## What the large-area probe sees

Choose $\epsilon_2>0>\epsilon_3$. For $-1/2\le u\le1/2$ interpolate the two positive scales by
$$
 \theta=(1/2-u)\epsilon_2-(1/2+u)\epsilon_3
        =\sqrt{e^2+\epsilon_1^2/4}+u\epsilon_1.
$$
For $m_e(R)=2\sinh(eR/2)/e$ and $\epsilon_1=t/R$, the limits are
$$
 \begin{aligned}
 \lim_{R\to+\infty}\frac{m_\theta(R)}{m_e(R)}&=\exp(ut/2),\\
 \lim_{R\to+\infty}\frac{F(R)}{m_e(R)}
 &=A(it/2)
 =1+\frac{L_1}{16}t^2+\frac{L_2}{256}t^4+\frac{L_3}{4096}t^6
 \pmod{t^8}.
 \end{aligned}
$$
The first limit is uniform on the interpolation interval at fixed $t$. The second is the [planar matrix limit](analytic-profile.md). Here
$$
 L_1=\frac1{10},\qquad
 L_2=\frac{383723}{1701000}-\frac{130727}{5806080}\pi^2,
 \qquad
 4842746580521720<10^{20}L_3<8236587984197284 .
$$
A symmetric law on $u$ matches through sixth degree precisely for moments
$$
 \mu_2=\mathbb E u^2=\frac1{20},\qquad
 \mu_4=\mathbb E u^4=\frac32L_2,\qquad
 \mu_6=\mathbb E u^6=\frac{45}4L_3 .
$$

**Four loops.** The [bulk soft recursion](edge-four.md#two-and-four-loops) gives $2L_2=L_1 E_2(S_2)-4E_4(1)$, where $S_2$ is the sum of squared nonsoft areas. In the full and omitted cases respectively,
$$
 \begin{aligned}
   50929058&<10^{12}(\mu_4-2\mu_2^2)<50929059,\\
 (\mu_4-2\mu_2^2)\big|_{E_4(1)=0}&=-\frac{21}{11440}.
 \end{aligned}
$$
Thus any matching law must put some weight at $|u|>1/\sqrt{10}$. Indeed $\mu_4\le \mu_2\sup u^2$. Without the bare term a law with mass $\mu_2^2/\mu_4$ split equally at $\pm\sqrt{\mu_4/\mu_2}$ and the rest at zero fits through degree four entirely inside this interval.

**Six loops.** The Gram determinant of $u,u^3$ is
$$
 \boxed{\displaystyle
  \mu_2\mu_6-\mu_4^2=\frac9{16}(L_3-4L_2^2).}                      \tag{4}
$$
Use the [six-loop integral](edge-six.md#which-terms-enter) $L_3=K+16E_6(1)/3$, where $K$ includes every corrected two- and four-loop diagram. A positive average requires
$$
 E_6(1)\ge\frac3{16}(4L_2^2-K),\qquad
 24349911120094<10^{20}\frac3{16}(4L_2^2-K)<24349911120095 .
$$
The independent graph bound gives $10^{20}E_6(1)>81968749822331$. The determinant in (4) satisfies
$$
 \begin{aligned}
 1728565&<10^{12}(\mu_2\mu_6-\mu_4^2)<20818924,\\
 -730498&<10^{12}(\mu_2\mu_6-\mu_4^2)\big|_{E_6(1)=0}<-730497 .
 \end{aligned}
$$
In particular no positive real-scale law with the displayed moments survives the second test when only the bare six-loop contribution is removed.

## The four scales and the minimum spread

For $y=u^2$ form the quadratic
$$
 (\mu_4-\mu_2^2)y^2-(\mu_6-\mu_2\mu_4)y+\mu_2\mu_6-\mu_4^2 .
$$
The [exact bounds](positive_average.log) give opposite endpoint signs on each interval
$$
 \frac6{1000}<y_-<\frac{36}{1000},\qquad
 \frac{108}{1000}<y_+<\frac{229}{1000},
$$
where $y_-,y_+$ are its two roots. Since $y_-<\mu_2<y_+<1/4$, the four weights are strictly positive. They give the law
$$
 \begin{array}{c|c}
  \text{slope }u&\text{weight at each sign}\\\hline
 \pm\sqrt{y_-}&(y_+-\mu_2)/(2(y_+-y_-))\\
 \pm\sqrt{y_+}&(\mu_2-y_-)/(2(y_+-y_-)).
 \end{array}
$$
The quadratic has zero moment against $1,y$ by substitution. Dividing each polynomial of degree at most three by the quadratic reduces it to a linear remainder with the same moment. This verifies all required moments. The Gram matrix of $1,u,u^2,u^3$ is positive definite by the two positive determinants $\mu_4-\mu_2^2$ and (4), so at least four atoms are necessary.

For any matching law supported on $u^2\le r$, positivity of $(r-u^2)$ times a linear square in $u^2$ gives
$$
 r\begin{pmatrix}1&\mu_2\\\mu_2&\mu_4\end{pmatrix}
 -\begin{pmatrix}\mu_2&\mu_4\\\mu_4&\mu_6\end{pmatrix}\ \ge 0 .
$$
Its determinant is the displayed quadratic at $r$, and $r\ge\mu_2$. Hence necessarily $r\ge y_+$. The four-scale law attains the bound. This is a statement through $t^6$ in the limit. It supplies no positive average for the full finite-area interaction or for the higher coefficients of $A$.

## Replay

The [calculation](positive_average.py) checks both finite-area signs, the moment identities, the two omissions and the root brackets using exact rational intervals from the [graph calculation](edge-six.md).

~~~sh
python3 -IB edge_six.py | cmp - edge_six.log
python3 -IB positive_average.py | cmp - positive_average.log
~~~
