# Even angular Taylor coefficients of individual four-exchange chambers

Use the [ordered Wilson conventions](../perpendicular/README.md) with four direct exchanges, both orders fixed and arbitrary holomorphic derivatives on each endpoint. Remove the same factorials, sign, powers of $z$ and $\hbar$. Denote the resulting probability by $\mathcal P(c)$, with $c=\cos\theta$ for $0<\theta<\pi$. Then
$$
 \frac{\mathcal P(c)+\mathcal P(-c)}2
  = \mathcal P(0)+\sum_{r\ge1}a_r c^{2r},
 \qquad
 a_r\in \mathbb Q+\frac{\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\log 2}{\pi^2}.
$$
This gives a finite evaluation at **each** order in $c$ and each derivative word. It determines the mean of a chamber and the chamber with the second order reversed at the same angle. The tail after degree $2K$ has absolute value at most $|c|^{2K+2}$. The constant $\mathcal P(0)$ has the separate [perpendicular formula](../perpendicular/README.md). The odd part still requires a different calculation, such as the [all-order finite reduction](../hyperlogs/README.md) or the [individual chamber series](../../../../line-defects/4d-cs-crossing/chambers/README.md).

For example, at unit shapes with both orders $1234$,
$$
 \begin{aligned}
 a_1&=-\frac{17}{192}+
 \frac{13/6-21\zeta(3)/32-2\log(2)/3}{\pi^2},\\
 a_2&=-\frac{17}{144}+
 \frac{1069/288-77\zeta(3)/64-14\log(2)/9}{\pi^2}.
 \end{aligned}
$$
The upper bound is **sharp as an equality of rational spans**. Even at $r=1$ with all shapes one and first order $1234$, the four rows in second orders $1234,1243,1324,1342$ have coefficient determinant $91/442368$ in the order $1,\pi^{-2},\zeta(3)/\pi^2,\log(2)/\pi^2$. Thus their span contains every listed value, without assuming linear independence of those real constants.

## 1. Gaussian expansion

Write $m_i=1+$ the sum of the two endpoint derivative orders on edge $i$. As in the [cubic angle calculation](../cubic/README.md#1-overlap-of-two-labelled-order-intervals), use independent gamma precisions $u_i>0$ with unit rate and shapes $m_i$. At fixed precisions the two line coordinates at edge $i$ are centred normal with variance $1/(2u_i)$ and correlation $c$. The edges are independent.

For an indicator $F$ of an order on one axis let $F_k$ be
$$
 \left.\prod_i (2u_i)^{-k_i/2}\partial_{\mu_i}^{k_i}
              \mathbb E_\mu F\right|_{\mu=0},\qquad k_i\ge0 ,
$$
shifting the four means by $\mu$ at fixed precision. For indicators $F,G$ on the two axes, the conditional coefficient at degree $n$ is
$$
       \sum_{\sum k_i=n}\frac{F_kG_k}{\prod_i k_i!}.
 \tag{1}
$$
Indeed a standardized normal $X$ has the mean-shift likelihood ratio $\exp(tX-t^2/2)$. Its Taylor derivatives at zero are the monic Hermite polynomials. The expectation of the two likelihood ratios at correlation $c$ is $\exp(cst)$, giving their orthogonality and the factor $k!\,c^k$. Polynomials are dense for a Gaussian measure, since an orthogonal square-integrable function would have all moments zero against that measure and hence zero entire Fourier transform by Gaussian domination. Multiplication over labels and expansion in this basis prove (1). Cauchy–Schwarz bounds the sum of absolute contributions over all $k$ at $|c|\le1$ by one, giving the tail bound and justifying averaging over precisions.

Put $S_{ab}=\operatorname{sgn}(X_b-X_a)$ in the original coordinates and $Z_i(j,k)=S_{ij}S_{ik}$. For the order $abcd$ the globally even part of its indicator is
$$
 \frac18(1-Z_b(a,c)-Z_c(b,d)+S_{ab}S_{cd}).
$$
Only this part enters (1) with even $n$. For $n=2r>0$ omit the constant. In the next steps remove $2/\pi$ from each of the three remaining responses, restoring the common $1/(16\pi^2)$ in (1) after the two factors of $1/8$. Thus the intermediate integrations need only the span of $\pi^2,1,\zeta(3),\log2$.

### Two kinds of responses

For formulas on a labelled triple $a,b,c$ we also write $a,b,c$ for their positive precisions, with shapes $A,B,C$. The angle variable from the theorem is suppressed within these formulas. Put
$$
 H=a+b+c,\quad x=\frac a{a+b},\quad u=\frac cH,\quad
 R_{ab}=\frac{\sqrt{abc/H}}{a+b}=\sqrt{x(1-x)u},\qquad
 D_a=a\partial_a.
$$
An index outside the support of a sign product must be zero. The following formulas give its nonzero-order Hermite responses.

* For the sign $S_{ab}$ the total $h=k_a+k_b$ must be odd. After removing $\sqrt{2/\pi}$ its response is
$$
 (-1)^{k_a+(h-1)/2}(h-2)!!\, x^{k_b/2}(1-x)^{k_a/2},
$$
where $(-1)!!=1$. This is the Taylor derivative of the sign mean of the single Gaussian difference. Multiply the two responses for disjoint signs.
* For $Z_i$ with all indices even, begin with the angle $A_i$ of the [perpendicular gamma calculation](../perpendicular/README.md#2-raising-a-single-shape), since its sign mean is $2A_i/\pi$. Apply $\prod_j(-2)^{l_j}(D_j)_{l_j}$ where $l_j=k_j/2$ and $(D)_l=D(D+1)\cdots(D+l-1)$. This follows from $\partial_{\mu_j}^2=-4u_j D_j$ on a Gaussian average before evaluation at zero. In particular
$$
 D_a A_i=\tfrac12\big[(\delta_{ib}-\delta_{ia}) R_{ab}
                  +(\delta_{ic}-\delta_{ia}) R_{ac}\big].
$$
When $a,b$ are both active,
$$
 D_bD_a A_i=\frac{R_{ab}}4
  \big[(\delta_{ib}-\delta_{ia})(1-(1-x)(1-u)-2(1-x))
           +(\delta_{ic}-\delta_{ia})(1-u)\big].
$$
Consequently every further derivative leaves $R_{ab}$ times a polynomial in $x,u$. For instance $D_a x=x(1-x)$, $D_a u=-xu(1-u)$ and the logarithmic derivatives of $R_{ab}$ are polynomials.
* With two odd indices choose them as $a,b$. The response at indices $1,1,0$ is $\sqrt u$ times $-x,x-1,1$ for the distinguished labels $a,b,c$ respectively. At $i=c$ differentiating the two outer signs gives four times the joint density of the two zero differences. This density is $\sqrt{abc/H}/\pi$ before division by the two standardization factors. At $i=a$ differentiating first in $\mu_b$ enforces the tie $a=b$ with sign minus. The tied coordinate has mean $x\mu_a+(1-x)\mu_b$, so differentiation in $\mu_a$ gives the relative factor $-x$. Exchange $a,b$ for the third case. To increase any indices by even amounts $2l_j$, apply $\prod_j(-2)^{l_j}(D_j+\epsilon_j/2)_{l_j}$ with $\epsilon_j$ the starting index. The extra half comes from restoring the first standardization factor before using the Gaussian heat derivative. The resulting response is $\sqrt u$ times a polynomial.

## 2. Two triples

For identical triples with at least two active labels, use the same $a,b$ in both responses. Their product is a polynomial integrated by the independent beta densities of $x,u$ with parameters $(A,B),(C,A+B)$. For one active label $a$, expand $D_a A_i$ first. On equal pairs the same polynomial rule holds. On different pairs use
$$
 R_{ac}=R_{ab}\frac{1-u}{x+(1-x)u},\qquad
 \frac{a}{a+c}=\frac{x(1-u)}{x+(1-x)u},\qquad
 \frac bH=(1-x)(1-u).
$$
Consequently the required terms are positive integer monomials in $x,1-x,u,1-u$ (allowing exponent zero) divided by $(1-(1-x)(1-u))^l$. They are integrable separately since the original monomials are bounded after extracting $R_{ab}R_{ac}$. Expand that reciprocal by the binomial series. Both beta integrals have only integer simple poles in the summation variable, hence the product sums by partial fractions in $\mathbb Q+\pi^2\mathbb Q$.

For different triples use $a,b$ for the common labels and $c,d$ for the other two. Only $a,b$ can be active. With $v=d/(a+b+d)$ and $N=A+B+C+D$ the joint density is
$$
 \frac{\Gamma(N)}{\Gamma(A)\Gamma(B)\Gamma(C)\Gamma(D)}
 x^{A-1}(1-x)^{B-1}
 \frac{u^{C-1}v^{D-1}(1-u)^{A+B+D-1}(1-v)^{A+B+C-1}}
      {(1-uv)^N}.
 \tag{2}
$$
If both labels are active, the response product is $\sqrt{uv}$ times a polynomial. Integrating $x$ by beta and expanding $(1-uv)^{-N}$ gives rational functions of the summation index with poles at half-integers of order at most two. These again sum by partial fractions.

### One active common label

Here high derivatives could produce high powers of both pair denominators. The following reduction avoids this. Use $a$ for the active label. The first response after expansion is a combination of $D_a^j R_{ab}$ and $D_a^j R_{ac}$ and likewise in the second triple. Put $V=(1-u)R_{ab}$ on the first triple. By scale invariance,
$$
 D_aR_{ac}=-D_cR_{ac}-D_bR_{ac}=-D_cR_{ac}-V/2.
$$
In the product, $D_c$ on the first triple can be integrated by parts with no derivative on the second one. The term $-D_c$ gives $C$ times the difference of the current expectation and the one with shape $C$ raised by one. Thus a differentiated $R_{ac}$ is replaced by terms of lower total differential order. The same holds for $R_{ad}$. If $R_{ac}$ is undifferentiated but the other triple still carries $D_a$, transfer one $D_a$ to the first triple by parts. The additional terms are $A$ times the raised expectation minus $A$ times the old one, with one fewer derivative. The transferred derivative is then removed by the displayed identity. Every term is bounded in the original gamma integrals. This ends with polynomial responses as above, or with both factors undifferentiated.

After exchanging triples if needed, the nonpolynomial products left are $R_{ac}$ times $R_{ab}$, $(1-v)R_{ab}$ or $R_{ad}$ on the second triple. Define
$$
 H(z)=\int_0^1\frac{x^A(1-x)^B(1-z)}{x+(1-x)z}\,dx
     =\frac{L(z)}{(1-z)^{A+B}} .
$$
Here $L$ is a polynomial plus $(-1)^{A+1}z^A\log z$ by [direct expansion](../perpendicular/README.md#eliminate-the-shared-fraction). After removing $\sqrt{uv}$, the $x$ integral gives $H(u)$, $(1-v)H(u)$, or
$$
 (1-u)(1-v)\frac{H(u)-H(v)}{v-u}.
$$
The outside powers in (2) clear all $1-u,1-v$ denominators. In the last case write $\log u=\log v+(\log u-\log v)$. The polynomial and common $\log v$ parts divide exactly by $v-u$, leaving
$$
 (-1)^{A+1}u^A(1-u)^D(1-v)^{A+B+C}\frac{\log u-\log v}{v-u}.
$$
At index $k$ of $(1-uv)^{-N}$ expand the two polynomial factors with indices $i,j$. The [divided logarithm integral](../perpendicular/README.md#summation-without-a-new-constant) gives
$$
 -\frac{T(k+C+A+i)+T(k+D+j)}{2k+C+A+D+i+j},
 \qquad T(k)=\sum_{h\ge k}(h+1/2)^{-2}.
$$
After shifting back to $T(k)$ the coefficient is
$$
 -2(-1)^{A+1}\binom{k+N-1}{N-1}
 \frac{N!}{(2k+C+A+D)_{N+1}},
$$
by binomial convolution and the beta integral. As $1\le C+A+D<N$, integer poles cancel, and the simple residues of this degree $-2$ function sum to zero. The shifted tails reduce exactly as in the cited calculation, leaving only rational sums at half-integer poles of order at most three. This part lies in $\mathbb Q+\pi^2\mathbb Q+\zeta(3)\mathbb Q$.

## 3. One triple and two disjoint signs

Call the triple $a,b,c$ and the pair partition $ab,cd$. Necessarily $k_d=0$, $k_c=2s+1$, and after possibly interchanging $a,b$ write $k_a=2r+1$, $k_b=2l$. Now put
$$
 x=\frac{a}{a+b},\qquad u=\frac{a+b}{a+b+c},\qquad v=\frac d{c+d}.
$$
The density has the form
$$
 \frac{\Gamma(N)}{\Gamma(A)\Gamma(B)\Gamma(C)\Gamma(D)}
 x^{A-1}(1-x)^{B-1}
 \frac{u^{A+B-1}v^{D-1}(1-u)^{C+D-1}(1-v)^{A+B+C-1}}
      {(1-uv)^N}.
 \tag{3}
$$
This follows by integrating the scale $c$ with rate $(1-uv)/[(1-u)(1-v)]$. The two odd labels in the triple are $a,c$, so by Section 1 the product of the responses, apart from the signed double factorials of the pairs, is
$$
 \sqrt{uv}\,x^l(1-x)^{r+1}v^s
   P\left(\frac{xu}{1-u+xu},(1-x)u\right)
$$
for a rational polynomial $P$. Indeed $\sqrt{b/(a+b+c)}=\sqrt{(1-x)u}$ multiplies the two half-powers from the pairs. Every monomial is bounded, allowing the positive binomial expansion of $(1-uv)^{-N}$ separately on its absolute value.

The $x$ integral has factors
$$
 \int_0^1\frac{x^i(1-x)^j\,dx}{(1-u+xu)^h},
 \qquad i\ge h,\quad j\ge0.
$$
Use $z=1-u+xu$ to get
$$
 u^{-1-i-j}\int_{1-u}^1(z-(1-u))^i(1-z)^j z^{-h}dz.
$$
This is a Laurent polynomial in $u$ plus another times $\log(1-u)$. There is no negative power of $1-u$ since $i\ge h$. For each **fixed** summation index $k$ one may integrate the finite expansion by constant terms at $u=0$. Indeed the full expression there is integrable, and the shifted powers are half-integral, so none of the finitely many Laurent terms has exponent $-1$. Equivalently continue the elementary beta integral in the exponent, after subtracting its initial Taylor terms at zero.

Write $\psi=\Gamma'/\Gamma$ and let $\gamma$ denote Euler's constant. Besides ordinary powers, the terms require
$$
 \int_0^1 u^{k+i-1/2}\log(1-u)\,du
 =-\frac{H(k+i+1)}{k+i+1/2},\qquad
 H(k)=\psi(k+1/2)+\gamma
$$
in this constant-term convention. This is the beta derivative. Here $H$ denotes the half-integer sequence only, and $i$ may now be negative. Its complete recurrence is $H(0)=-2\log2$, $H(k+1)-H(k)=1/(k+1/2)$, from duplication and the gamma recurrence. Shift to $H(k)$, retaining all finite reciprocal terms. Each combined coefficient at summation index $k$ is then
$$
      R(k)+S(k) H(k)
$$
with rational functions having half-integer poles of order at most three in $R$ and at most two in $S$. Since the original sequence is absolutely summable and $H(k)-\log k$ is bounded for positive $k$, both rational functions have degree at most $-2$ at infinity. Indeed their leading powers cannot cancel a logarithm. In particular the simple residues of each sum to zero.

For $j$ any integer, shift the denominator $k+j+1/2$ back to $k+1/2$ by replacing $H(k)$ by $H(k+j)$ and the finite correction from the recurrence. This leaves rational functions of order at most three per pole, and finitely many initial terms in $\mathbb Q+\mathbb Q\log2$. For simple poles first take the same upper cutoff for all terms. The unshifted sum cancels by the residue identity and the finitely many upper-end differences tend to zero. For double poles use
$$
       \sum_{k\ge0}\frac{H(k)}{(k+1/2)^2}
             =-\frac72\zeta(3).
 \tag{4}
$$
To prove (4), integrate $\log(1-z)$ against the geometric expansion of
$z^{-1/2}w^{-1/2}/(1-zw)$ on the unit square. All terms have the same sign. The beta derivative gives $-\sum_{k\ge0} H(k+1)/(k+1/2)^2$. Integrating in $w$ first and putting $z=t^2$ gives
$$
 4\int_0^1\frac{\operatorname{arctanh}(t)\log(1-t^2)}{t}\,dt
    =2(I_+-I_-),\qquad I_\pm=\int_0^1\frac{\log^2(1\pm t)}t\,dt .
$$
By $y=1-t$ and a geometric sum, $I_-=2\zeta(3)$. The integral of $\log^2(1-t^2)/t$ is $\zeta(3)$ and that of $\log^2((1-t)/(1+t))/t$ is $7\zeta(3)/2$, using $y=(1-t)/(1+t)$ in the latter. Adding these two integrals gives $2(I_++I_-)$, so $I_+=\zeta(3)/4$. The recurrence and $\sum(k+1/2)^{-3}=7\zeta(3)$ prove (4).

## 4. Two pair partitions

If the partitions coincide, all exponents of the two independent pair fractions in the product of Section 1 are integers. Independent beta moments suffice.

Otherwise take the partitions $ab,cd$ and $ac,bd$ and absorb the ordered signs using Section 1. The parity constraints give $k_a\equiv k_d$ and $k_b\equiv k_c$ modulo two with opposite parities between the two groups. After dividing all four precisions by their sum, the normalized coordinates have the Dirichlet density with their original shapes. Set
$$
 X=a+b,\qquad Y=a+c,\qquad z=a,\qquad
 (a,b,c,d)=(z,X-z,Y-z,1-X-Y+z).
$$
The absolute Jacobian on three coordinates is one. Set $e=(k_b+k_c)/2$, $h=(k_a+k_d)/2$. The numerator including the density, apart from the constant gamma ratio, becomes
$$
     z^{A-1+e}(X-z)^{B-1+h}(Y-z)^{C-1+h}(1-X-Y+z)^{D-1+e}.
$$
The denominator is the product of $X,1-X,Y,1-Y$ raised to the half-sums of indices on the corresponding pairs $ab,cd,ac,bd$. Each such exponent is a strict half-integer.

Let $F(z)$ be the polynomial primitive of the numerator vanishing at zero, with $X,Y$ understood. The range of $z$ is from $\max(0,X+Y-1)$ through $\min(X,Y)$, so the integrated numerator is
$$
 F(Y)+\mathbf1_{\{X<Y\}}[F(X)-F(Y)]
   -\mathbf1_{\{X+Y>1\}}F(X+Y-1).
$$
In the last term reflect $X$ to $1-X$. We get a rectangle and two triangles $X<Y$. Use the same **iterated** constant-term convention throughout, first in $X$, then in $Y$. At each step the original integral is absolutely convergent, by boundedness of the Gaussian sign responses at each fixed index and the positive shape density. Thus linearity of finite parts recovers the required answer. Exchanging the two variables on just one triangle before regularization would not justify this step.

For each monomial put $t=\sqrt{X/(1-X)}$ and use the same substitution on $Y$ in the outside integral. Endpoint cutoffs in $t$ are $\epsilon,1/\epsilon$, invariant as a pair under the reflection. The single factors are
$$
 f_{ij}(t)=2t^{2i}(1+t^2)^{-i-j-1},\qquad i,j\in\mathbb Z.
$$
Each primitive vanishing in constant term at zero is $R(t)+a\arctan t$, with $R$ odd rational having poles only at zero and the roots of $1+t^2$, and $a\in\mathbb Q$. This follows by partial fractions in $t^2$ and the elementary derivative of $t/(1+t^2)^l$. Hence the rectangle gives a rational multiple of $\pi^2$.

For a triangle, write $f,g$ for the inner and outer factors, with primitives $R+a\arctan t$, $S+b\arctan t$. The integral, still in constant terms, is
$$
 \int_0^\infty gR\,dt + a[S\arctan t]_0^\infty
   -a\int_0^\infty \frac{S(t)}{1+t^2}\,dt+ab\,\frac{\pi^2}8 .
$$
Both odd rational integrals reduce by $y=t^2$ to powers of $y$ and $(1+y)^{-l}$ for positive integers $l$. The former have zero finite integral, including the logarithmic case. The latter give $1/(l-1)$ for $l>1$ and zero constant for $l=1$. Endpoint products have rational constants by the two arctangent series, since $S$ has no constant Laurent term. This finishes the calculation.

## 5. Replay

[Gaussian assembly](even.py) · [Rational sums](sums.py) · [Crossed pair integrals](pair.py) · [Checks](checks.py) · [Receipt](checks.json)

~~~sh
python3 -B checks.py | cmp - checks.json
~~~

The code uses python-flint. Call the function `probability(m,left,right,r)` with a tuple of the four shapes, orders on zero-based labels, and positive $r$. Its result lists the four coefficients in the order $1,\pi^{-2},\zeta(3)/\pi^2,\log(2)/\pi^2$.

The replay checks 36 deletions by summing all 16 positions of the fourth exchange and comparing with the elementary [cubic angle formula](../cubic/README.md). There are 192 chamber symmetry checks through angular degree eight, 120 whole-line derivative identities, 80 individual crossed-pair integrals compared under reordered integrations, and eight comparisons of the identical pair sum with $4\arcsin(c)^2/\pi^2$. All tests use exact arithmetic.
