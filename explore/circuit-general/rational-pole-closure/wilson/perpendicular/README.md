# Perpendicular Wilson exchanges through order four at arbitrary endpoint orders

Consider one to four direct exchanges of the [two straight lines](../../../../line-defects/4d-cs-crossing/README.md) at right angles and nonzero spectral separation $z=z_A-z_B$. Specify both Wilson orderings on the labelled exchanges, and on **every** exchange $i$ choose arbitrary nonnegative holomorphic derivative counts $a_i,b_i$ at the A and B slots. These derivatives act on individual endpoint propagators. Suppress colour and the coupling multiplying each derivative. With $n$ exchanges, $j_i=a_i+b_i$ and $J=\sum_i j_i$, the full scalar is
$$
  \frac{\hbar^n (-1)^{\sum a_i}\prod_i j_i!}{z^{n+J}}\ \mathcal P.
$$
All homogeneous powers in the couplings multiply this expression separately. The normalized chamber probability satisfies $\mathcal P>0$, with individually signed coefficients in
$$
 \mathcal P\in
 \begin{cases}
 \mathbb Q&n\le2,\\
 \mathbb Q+\pi^{-2}\mathbb Q&n=3,\\
 \mathbb Q+\pi^{-2}\mathbb Q+\pi^{-2}\zeta(3)\mathbb Q&n=4 .
 \end{cases}
$$
The algorithm below uses finite rational arithmetic. No independence conjecture is needed. The reverse span inclusions hold already for the [bare chambers](../../../../line-defects/4d-cs-crossing/fourth/exchanges.md), by taking rational combinations of the listed rows and the [three-exchange values](../../../../line-defects/4d-cs-crossing/perpendicular-exchanges.md).

For example, fix the orders $1234$ on both lines. A single derivative on the second edge gives $\mathcal P=-1/7680+1/(32\pi^2)$. One derivative on each edge gives
$$
 \mathcal P=\frac{883}{9216}-\frac{15127}{3456\pi^2}
             +\frac{735\zeta(3)}{256\pi^2}.
$$
These are individual ordered integrals. This calculation extends the bare table to unbounded jets. The [finite angular systems](../README.md) at other angles have no such named-constant assertion.

## 1. Ordered probabilities

Each direct propagator contributes the density $\bar z/[\pi(X^2+Y^2+|z|^2)^2]$ in the two ordered line coordinates $X,Y$. As in the [original flag convention](../../../../line-defects/4d-cs-crossing/chambers/README.md#1-coordinates-and-signs), the permutation to line order for the edge forms cancels the same permutation of flags. The derivatives are $(-1)^{b_i}\partial_z^{j_i}$. Differentiating at fixed $X,Y$ and then dividing both coordinates by $|z|$ gives the factors above times the probability density
$$
 f_m(x,y)=\frac{m}{\pi(1+x^2+y^2)^{m+1}},\qquad m=1+j_i .
$$
The radial integral equals one, and all finite words converge absolutely. Independent draws have strictly positive probability in every pair of open order chambers. No ordering factorial remains. Equivalently draw independent positive variables $u_i$ with densities $u_i^{m_i-1}e^{-u_i}/\Gamma(m_i)$. Conditional on them all line coordinates are independent centred Gaussians with variances $1/(2u_i)$ for the two coordinates on edge $i$. The gamma integral gives exactly $f_{m_i}$.

For a triple $T=\{i,j,k\}$ put
$$
 A_i(T)=\arctan\sqrt{\frac{u_j u_k}{u_i(u_i+u_j+u_k)}} .
$$
For each of the two orders, list its consecutive triples with their middle labels. Conditional on the $u$'s the one-line ordering probability is
$$
 \frac{1}{2^{n-1}}\left(1-\frac2\pi\sum_{(T,i)} A_i(T)\right).
 \tag{1}
$$
Indeed expand the factors $(1+\operatorname{sgn}(\text{next}-\text{previous}))/2$. Odd sign moments vanish and there are at most three signs. Nonadjacent differences are independent. Adjacent differences at middle label $i$ have correlation
$-\sqrt{u_j u_k/[(u_i+u_j)(u_i+u_k)]}=-\sin A_i$. For a pair of centred Gaussian linear forms with correlation $\rho$, the angle between their unit coefficient vectors is $\arccos\rho$. Uniform direction in their plane gives the product of signs mean $1-2\arccos(\rho)/\pi$. This proves (1). Multiply the two copies of (1) and take their expectation to get $\mathcal P$.

## 2. Raising a single shape

Write $\mathbb E_m$ for the expectation at the tuple of shapes $m$. Integration by parts gives, with $D_a=u_a\partial_{u_a}$,
$$
 \mathbb E_{m+e_a}F=\mathbb E_m F+\frac{\mathbb E_m D_a F}{m_a}.
 \tag{2}
$$
Here $F$ is a single angle or a product of two angles. For $a$ in the triple,
$$
 D_aA_i(T)=\frac12\sum_{b\in T\setminus\{a\}}(\delta_{ib}-\delta_{ia})R_{ab}(T),
 \qquad
 R_{ab}(\{a,b,c\})=\frac{\sqrt{u_a u_b u_c/(u_a+u_b+u_c)}}{u_a+u_b}.
 \tag{3}
$$
This follows by differentiation, with zero derivative for outside labels. All angles and these derivatives are bounded, so the endpoint terms in (2) vanish. The $R$'s have rational means after division by $\pi$. In terms of the shapes $A,B,C$ on $a,b,c$ and the beta integral $\mathrm B(l,r)=\int_0^1s^{l-1}(1-s)^{r-1}ds$,
$$
 \mathbb E_m R_{ab}=
 \frac{\mathrm B(A+\tfrac12,B+\tfrac12)\mathrm B(C+\tfrac12,A+B)}
      {\mathrm B(A,B)\mathrm B(C,A+B)} .
 \tag{4}
$$
Indeed $x=u_a/(u_a+u_b)$ and $v=u_c/(u_a+u_b+u_c)$ have independent beta laws with the two denominator parameters, and $R_{ab}=\sqrt{x(1-x)v}$. Rationality follows by the half-integral gamma formula.

To start (2), every shape one gives $\mathbb E A_i/\pi=1/6$. At fixed $u$, $2A_i/\pi$ is the probability that $i$ has largest absolute coordinate in its triple. This follows by averaging the adjacent sign product over the fair signs at fixed absolute coordinates. Thus $\mathbb E[A_i(T)A_j(U)]/\pi^2$ starts at a quarter of the [bare joint maximum probability](../../../../line-defects/4d-cs-crossing/fourth/exchanges.md#perpendicular-signs-and-absolute-ranks). Explicitly, writing $g=1/\pi^2$ and $h=\zeta(3)/\pi^2$, for identical triples the joint probabilities are $B_0=-1/9+8g/3$ if $i=j$ and $(1/3-B_0)/2$ otherwise. For distinct triples the two common labels and two unique labels give

| Distinguished labels | Joint probability |
|---|---:|
| Identical | $A_0=7h-2g-1/2$ |
| Both unique | $D_0=7h+6g-4/3$ |
| Exactly one unique | $M_0=(1/3-D_0)/2$ |
| Distinct common labels | $1/3-A_0-M_0$ |

Only $\mathbb E[R_{ab}(T)A_i(U)]$ remains to implement (2) on a product. We compute these integrals before dividing by $\pi^2$.

## 3. Identical triples

Use $x,v$ from (4), write
$d_a(v)=x+(1-x)v$, $d_b(v)=1-x+xv$. Then
$$
 \partial_v A_i=\frac12\sqrt{\frac{x(1-x)}v}
 \sum_{e=a,b}\frac{\delta_{ie}-\delta_{ic}}{d_e(v)} .
 \tag{5}
$$
For instance $A_a=\arctan\sqrt{(1-x)v/x}$, with $x$ reflected for $A_b$ and $A_c=\pi/2-A_a-A_b$. Integrate the product of $R_{ab}$ and $A_i$ by parts in $v$ after inserting the beta densities. A primitive of $v^{C-1/2}(1-v)^{A+B-1}$ vanishing at zero is
$$
 \sum_{\ell=0}^{A+B-1} w_\ell v^{C+1/2+\ell},\qquad
 w_\ell=\frac{(-1)^\ell\binom{A+B-1}\ell}{C+1/2+\ell}.
$$
At $v=1$ the three angles are $\arccos\sqrt x,\arccos\sqrt{1-x},0$ in order. Therefore the answer times $\mathrm B(A,B)\mathrm B(C,A+B)$ is
$$
 \sum_\ell w_\ell\left[J_i-\frac12\sum_{e=a,b}
  (\delta_{ie}-\delta_{ic})K(p_e,q_e,C+\ell)\right],
$$
with $(p_a,q_a)=(A,B)$, $(p_b,q_b)=(B,A)$ and $(J_a,J_b,J_c)=(J(A,B),J(B,A),0)$. The endpoint integral is
$$
 J(A,B)=2\int_0^{\pi/2} t\cos^{2A}t\,\sin^{2B}t\,dt .
$$
Expand by the binomial theorem into real Fourier terms. At frequency $2k$ the value of $2\int_0^{\pi/2}t\cos(2kt)\,dt$ is $\pi^2/4$ for $k=0$, otherwise $((-1)^k-1)/(2k^2)$. For the remaining integral, writing $(s)_r=s(s+1)\cdots(s+r-1)$,
$$
 K(p,q,r)=\int_0^1\!\!\int_0^1
 \frac{x^p(1-x)^q v^r}{x+(1-x)v}\,dx\,dv
 =\sum_{k\ge0}\frac{p!r!}{(k+q+1)_{p+1}(k+1)_{r+1}} .
$$
The expansion in $(1-x)(1-v)$ is positive. Partial fractions have only simple and double integer poles. The simple residues sum to zero by the decay, leaving a rational value plus a rational multiple of $\pi^2$.

## 4. Overlap in two labels

Write $T=\{a,b,c\}$, $U=\{a,b,d\}$ with shapes $A,B,C,D$, total $N=A+B+C+D$, and $m=A+B$ in this section. Put
$$
 x=\frac{u_a}{u_a+u_b},\qquad
 u=\frac{u_c}{u_a+u_b+u_c},\qquad
 v=\frac{u_d}{u_a+u_b+u_d}.
$$
After integrating the scale $u_a+u_b$, the density is
$$
 \frac{\Gamma(N)}{\Gamma(A)\Gamma(B)\Gamma(C)\Gamma(D)}
 x^{A-1}(1-x)^{B-1}
 \frac{u^{C-1} v^{D-1}(1-u)^{m+D-1}(1-v)^{m+C-1}}{(1-uv)^N}.
$$
Indeed the exponential rate in that scale is $(1-uv)/[(1-u)(1-v)]$. At the first triple, $R_{ij}=\sqrt{x(1-x)u}\,f_{ij}$ where
$$
 f_{ab}=1,\qquad f_{ac}=(1-u)/d_a(u),\qquad f_{bc}=(1-u)/d_b(u).
$$
At the second triple use (5) with $c$ replaced by $d$. Its angles at $v=0$ are $\tfrac\pi2\delta_{id}$ for label $i$. Use the tail primitive
$$
 \int_v^1\frac{z^{D-1}(1-z)^{N-D-1}}{(1-uz)^N}\,dz
 =(1-u)^{-D}
 \sum_{r=0}^{D-1}\frac{(-1)^r\binom{D-1}r}{L}
              \left(\frac{1-v}{1-uv}\right)^L,
 \qquad L=N-D+r .
$$
This follows by substituting $(1-z)/(1-uz)$. Integration by parts gives, for a chosen pair $P$ in the first triple,
$$
 \mathbb E[R_P A_i(U)]=\frac\pi2\delta_{id}\mathbb E R_P+
 \frac{\Gamma(N)}{2\Gamma(A)\Gamma(B)\Gamma(C)\Gamma(D)}
 \sum_{r=0}^{D-1}\frac{(-1)^r\binom{D-1}r}L
 \sum_{e=a,b}(\delta_{ie}-\delta_{id}) I_e(L),
$$
where
$$
 I_e(L)=\int_{(0,1)^3}
 \frac{x^A(1-x)^B u^{C-1/2}(1-u)^{m-1}(1-v)^L}
      {\sqrt v(1-uv)^L}\ \frac{f_P}{d_e(v)}\,dx\,du\,dv .
 \tag{6}
$$
Every term is finite. Indeed $(1-v)/(1-uv)\le1$ and $f_P/d_e(v)$ is bounded by $[x(1-x)]^{-2}$, but one can bound each factor more sharply. If both denominators involve $x$, then for the second use $1/d_a(v)\le 2/(x+v)$ so that its $dv/\sqrt v$ integral is at most $2\pi/\sqrt x$. For the first use $1/d_a(u)\le1/x$. The resulting power $x^{A-3/2}$ is integrable. The reflected and opposite cases follow by the same single-denominator bounds.

### Eliminate the shared fraction

For $e=b$ set $y=x$, $(p,q)=(A,B)$, and for $e=a$ set $y=1-x$, $(p,q)=(B,A)$. In both cases $d_e(v)=1-y(1-v)$. Define
$$
 H_{pq}(z)=\int_0^1 \frac{y^p(1-y)^q(1-z)}{1-y(1-z)}dy
 =\sum_{k=0}^q\frac{(-1)^k\binom qk}{(1-z)^{p+k}}
   \left(-\log z-\sum_{\ell=1}^{p+k}\frac{(1-z)^\ell}{\ell}\right).
$$
Thus $R(z)=(1-z)^m H_{pq}(z)$ is a polynomial plus $(-1)^{q+1}z^q\log z$. The letter $R$ without pair indices denotes this expression only. Partial fractions in $y$ give the $x$-integral of $x^A(1-x)^B f_P/d_e(v)$ as
$$
 \begin{cases}
 H_{pq}(v)/(1-v),&P=ab,\\
 (1-u)[H_{qp}(u)+H_{pq}(v)]/(1-uv),&P\ni c,\ e\notin P,\\
 (1-u)[H_{pq}(u)-H_{pq}(v)]/(v-u),&P=\{e,c\}.
 \end{cases}
$$
In particular the last quotient is interpreted by continuity on the diagonal. Write $R^\ast$ for $R$ with $p,q$ interchanged. The remaining integrand in (6) is $u^{C-1/2}v^{-1/2}(1-uv)^{-h}$ times the corresponding expression

| Case | $h$ | Remaining factor |
|---|---:|---|
| Common pair | $L$ | $(1-u)^{m-1}(1-v)^{L-m-1}R(v)$ |
| Opposite labels | $L+1$ | $(1-v)^L R^\ast(u)+(1-u)^m(1-v)^{L-m}R(v)$ |
| Same label | $L$ | $\big[(1-v)^L R(u)-(1-u)^m(1-v)^{L-m}R(v)\big]/(v-u)$ |

All displayed powers are nonnegative since $L=m+C+r$. In the last case first replace $\log u$ by $\log v+(\log u-\log v)$. The polynomial and common $\log v$ coefficients divide exactly by $v-u$, leaving only
$$
 (-1)^{q+1}u^q(1-v)^L\frac{\log u-\log v}{v-u}.
 \tag{7}
$$

### Summation without a new constant

Expand $(1-uv)^{-h}$ using coefficients $\binom{k+h-1}{h-1}$. At each **fixed** $k$ combine all terms before summing in $k$. This procedure sums a positive integrable expression, because the entire remaining factor before polynomial expansion is positive by the $x$ integral. A monomial $u^iv^j$ integrates against the shifted weights to
$$
 \frac1{(k+C+i+1/2)(k+j+1/2)}.
$$
A single logarithm negates this value and adds one more copy of the corresponding denominator. All poles have order at most three.

For (7) put $d=C+q$ and expand $(1-v)^L$ in powers $v^n$. Splitting at $u=v$ and integrating the ratio of the two coordinates first gives
$$
 \begin{aligned}
 \int_{(0,1)^2} u^{M-1/2}v^{P-1/2}
  \frac{\log u-\log v}{v-u}\,du\,dv
 &= -\frac{T(M)+T(P)}{M+P},\\
 T(j)&=\sum_{\ell\ge j}(\ell+1/2)^{-2},\qquad M=k+d,\quad P=k+n .
 \end{aligned}
$$
For instance on $u>v$ put $v=tu$ and use $\int_0^1t^{P-1/2}\log t/(1-t)\,dt=-T(P)$. The scale integral gives $1/(M+P)$ since $d>0$. Replace $T(k+j)$ by $T(k)-\sum_{\ell<j}(k+\ell+1/2)^{-2}$, starting at $\ell=0$. The full coefficient of $T(k)$ becomes
$$
 -2(-1)^{q+1}\binom{k+L-1}{L-1}\frac{L!}{(2k+d)_{L+1}}.
 \tag{8}
$$
Indeed the alternating binomial sum of $(2k+d+n)^{-1}$ is the beta integral $\mathrm B(2k+d,L+1)$. Since $1\le d\le L-1$, any integer pole among $-(d+n)/2$ is cancelled by the numerator binomial, also for the finite subtraction terms. The latter have only half-integer poles of order at most three.

Expression (8) has degree $-2$ at infinity, so its simple half-integer residues sum to zero. For each shift $a\ge0$,
$$
 \sum_{k\ge0}\frac{T(k)}{k+a+1/2}
 = \sum_{k\ge0}\frac{T(k)}{k+1/2}
 - \sum_{j=0}^{a-1}\frac{T(j)}{j+1/2}
 + \sum_{i=0}^{a-1}\sum_{k\ge0}
 \frac1{(k+i+1/2)^2(k+a+1/2)} .
$$
The first convergent series cancels from the answer by that zero sum. The finite $T(j)$ use $T(0)=\pi^2/2$. After removing (8) the other terms make a summable rational function of $k$. Its polynomial part vanishes and its simple residues sum to zero by convergence. Simple poles then contribute finite rational shifts, double poles use $\pi^2/2$ and triple poles use $7\zeta(3)$, with the corresponding finite initial terms removed. This completes (6), (2) and the stated finite evaluation.

## 5. Exact checks

[Implementation](moments.py) · [Replay](checks.py) · [Receipt](checks.json)

~~~sh
python3 -B checks.py | cmp - checks.json
~~~

Use edge labels starting at zero in Python. Both derivative tuples are indexed by edge label regardless of Wilson ordering. For instance the coefficient with a derivative on the second A endpoint and B order $1324$ is

~~~python
from moments import chamber
print(chamber((0,1,0,0), (0,0,0,0), (0,1,2,3), (0,2,1,3)))
~~~

The three returned coefficients in the order $1,\pi^{-2},\zeta(3)/\pi^2$ are $-23/3840,15/64,-21/128$. This includes the factorial and sign. The receipt lists the normalized probabilities separately for all 24 orders on four jet words through total degree ten.

The checks include all 3,408 chambers through total degree five with the first order fixed. They verify the recorded bare table, independent reversals, exchange of axes, positivity by rational bounds, and 3,850 whole-line derivative identities from differentiating $z^{-n-J}$. Summing the placements of an extra exchange separately on both lines gives 889 further lower-order identities. A sum over every ordering of the second line is also checked against 209 independent polynomial integrations on the first. Indeed after integrating out $y$ and putting $s=x/\sqrt{1+x^2}$ the one-dimensional density becomes
$$
 \frac{(2m-1)!}{2\cdot 4^{m-1}((m-1)!)^2}(1-s^2)^{m-1}\,ds,\qquad -1<s<1 .
$$
At the overlap stage 378 angle sums are checked before chamber assembly. Every rational sequence in the proof is checked for the allowed pole locations, cancellation of simple residues and zero polynomial part. The last check uses more exact sample points than the degree bound of that polynomial.
