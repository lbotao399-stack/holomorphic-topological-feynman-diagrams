# Fourth-order crossing review by Gaussian mixtures and ring currents

The [review calculation](2026-12-13-crossing-four.py) reads only the
[ordered census](../../explore/line-defects/4d-cs-crossing/fourth/census.md)
and scalar receipts. It reproduces the 24 perpendicular exchange chambers,
both colored sums, the common quantum-line correction, all 57 arbitrary-rank
colors, and the first six series coefficients of each ring. It also checks
the path determinant and multiplicities. The calculations below use the
same original propagators, local line prescription and orientation.
The [output](2026-12-13-crossing-four.json) uses
$g=1/\pi^2,\ h=\zeta(3)/\pi^2$ for exchanges. Throughout, extract
$\hbar^4/z^4$.

~~~sh
cd notes/reviews
python -B 2026-12-13-crossing-four.py | cmp - 2026-12-13-crossing-four.json
~~~

## Direct exchanges by exponential precisions

For a perpendicular crossing take independent exponential variables of
rate one, one per label. Given precision $x$ on an edge, take its two
line coordinates to be independent centered Gaussians of variance
$1/(2x)$. Integrating $x$ recovers the planar density
$1/[\pi(1+s^2+t^2)^2]$.
On a triple with precisions $x,y,z$ set
$$
\alpha_x(y,z)=\arctan\sqrt{\frac{yz}{x(x+y+z)}}.
$$
The correlation of consecutive coordinate differences with middle
label $x$ is $-\sin\alpha_x$. By measuring the two sectors in the
whitened Gaussian plane, the sign product has mean $-2\alpha_x/\pi$.
Odd sign products have zero mean and the first and third differences
are independent. Expanding the three positive-difference indicators,
the conditional probability for any one order is therefore
$$
 \frac18-\frac{\alpha_2(1,3)+\alpha_3(2,4)}{4\pi},
$$
with subscripts now denoting positions in that order. On any triple
the three positive angles sum to $\pi/2$, since the sum of the three
pairwise tangent products is one. Each angle has mean $\pi/6$.
Conditional independence of the two orders gives a chamber probability
$$
 -\frac1{192}+\frac1{16\pi^2}\sum_{\alpha,\beta}\mathbb E[\alpha\beta]
$$
with the sum over the four pairs of consecutive triples.

Take shared precisions $x,y$ and other precisions $z,w$. Put
$s=x+y,\ u=x/s,\ r=\sqrt{(1-u)/u},\
a=\sqrt{z/(s+z)},\ b=\sqrt{w/(s+w)}$.
Then $r$ has density $2r/(1+r^2)^2$ and is independent of $(a,b)$.
Changing $z,w$ to $a,b$ and integrating out $s$ gives
$$
 \frac{24ab(1-a^2)^2(1-b^2)^2}{(1-a^2b^2)^4}\,da\,db,\qquad
 0<a,b<1 .
$$
The single marginal is $4a(1-a^2)\,da$. The shared angles of the
first triple are $\arctan(ar),\arctan(a/r)$.

For $t>0$ let $I(t)=\int_0^\infty\arctan(tr)\,dr/(1+r^2)$.
Substitution $r\mapsto1/r$ and differentiation give
$$
 I(t)+I(1/t)=\pi^2/4,\qquad I'(t)=-\frac{\log t}{1-t^2}.
$$
For a common middle label the conditional moment follows by parts
in $r$ against $-d(1+r^2)^{-1}$, giving
$$
\begin{aligned}
 F(a,b)&=\mathbb E_r[\arctan(ar)\arctan(br)]\\
 &=\frac{a}{1-a^2}\big[I(b)-aI(b/a)\big]
   +\frac{b}{1-b^2}\big[I(a)-bI(a/b)\big].
\end{aligned}
$$
For distinct shared middle labels replace the second angle by
$\pi/2-\arctan(r/b)$. Since the mean first angle at fixed $a$ is
$\pi a/[2(1+a)]$ by the same integration,
$$
 K(a,b)=\frac{aI(b)}{1-a^2}+\frac{bI(a)}{1-b^2}
       -\frac{1-a^2b^2}{(1-a^2)(1-b^2)}I(ab).
$$
For identical triples with the same middle label this gives
$$
 \int_0^1 4a(1-a^2) F(a,a)\,da
 =\int_0^1 8a^2[I(a)-aI(1)]\,da
 =\frac23-\frac{\pi^2}{36}.
$$
Here $\int_0^1 a^3\log a/(1-a^2)\,da=1/4-\pi^2/24$.

For the different triples the first two terms of both formulas integrate
to $\int_0^1 W(t)I(t)\,dt$ with
$$
 W(t)=\int_0^1\frac{48t(1-t^2)^2 u^2(1-u^2)}{(1-t^2u^2)^4}\,du .
$$
For the subtracted terms of $F$ take $b<a$ and double by symmetry.
Put $t=b/a,\ u=a^2$ and replace $I(1/t)$ by $\pi^2/4-I(t)$.
The coefficient of $I(t)$ in this subtraction is
$$
 \int_0^1\frac{24t(1-t^2)u^2(1-u)(1-ut^2)}{(1-t^2u^2)^4}\,du=2t.
$$
The sum of the two positive weights before taking their difference
integrates to $2\mathbb E[a^2/(1-a^2)]=2$, and the difference
integrates to one. Thus the weight of the constant $\pi^2/4$ is
$1/2$. Also $\int_0^1 2tI(t)\,dt=1$. For $K$ put $t=ab$,
obtaining a signed additional weight
$$
 L(t)=-\frac{24t}{(1-t^2)^3}\int_t^1 (1-a^2)(1-t^2/a^2)\frac{da}a.
$$
All separated terms are integrable since $I$ is bounded and the
marginal has a factor $1-a^2$.

The script resolves the two rational integrals with fourth-order poles
into eight partial fractions. Primitives of $W,L$ respectively are
$$
 t^2-t^{-2}-(t-t^{-1})^3\operatorname{atanh}t,\qquad
 \frac{12t^2\log t}{(1-t^2)^2}+\frac6{1-t^2},
$$
with endpoint values $(-8/3,0)$ and $(6,3)$.
Integration by parts gives
$$
\begin{aligned}
 \int_0^1 WI
 &=\int_0^1[-1-t^{-2}+(t-2/t+t^{-3})\operatorname{atanh}t]\log t\,dt\\
 &=\frac83-\sum_{\substack{j\ge3\\j\ {\rm odd}}}
 \frac{8}{(j-2)j^3(j+2)}
 =\frac12+\frac74\zeta(3).
\end{aligned}
$$
The summand equals $-2/j^3-1/(2j)+1/[4(j-2)]+1/[4(j+2)]$.
The last three terms telescope to $1/6$. In the other integral the
primitive of $L$ multiplied by $\log t/(1-t^2)$ is
$$
 \frac{d}{dt}\frac{3t\log^2t}{(1-t^2)^2}
       -\frac{3\log^2t}{(1-t^2)^2}.
$$
Thus
$$
 \int_0^1 LI=\frac{3\pi^2}8+\frac34
 -6\sum_{j\ge0}\frac{j+1}{(2j+1)^3}
 =\frac34-\frac{21}8\zeta(3).
$$
These series are absolutely integrable termwise after grouping the
displayed coefficients. The two shared-label moments are therefore
$$
 \mathbb EF=\frac74\zeta(3)-\frac12-\frac{\pi^2}8,\qquad
 \mathbb EK=\frac54-\frac78\zeta(3).
$$
For any fixed first middle label, summing over the second gives
$\pi^2/12$. Symmetry then determines all remaining moments. Applying
the four-pair rule to all permutations gives exactly the six classes
in the [exchange table](../../explore/line-defects/4d-cs-crossing/fourth/exchanges.md).

For the angular series the absolute binomial sum on a reflected quadrant
is bounded by the positive kernel with $|\cos\theta|$. The omitted
one-label fraction is $(1+r(1-B^2))B^{2r}$ for $r=K+1$ in the
notation of that table. Using $1-B^2\ge\sin^2\theta\sin^2\phi$
and averaging $2\exp[-r\sin^2\theta(1-|\cos\phi|)/2]$ against the
marginal $\sin\phi/2$ gives the stated $4/(r\sin^2\theta)$ bound.
Independently, the review uses real sine and cosine products and the
primitive of each frequency times a power, vanishing at zero. It
checks all 256 general-angle words at $K=1$ and all 625 perpendicular
words at $K=4$ in the equal and reversed sums. Reflection
$\phi\mapsto\pi-\phi$ on one line reverses its order and replaces
$\cos\theta$ by $-\cos\theta$.

## Colors, local line and path orientation

Close the two ordered words either separately or together, giving
$S,J$ respectively. For every internal and external edge use the
traceless completeness relation. Within a trace it gives
$\operatorname{tr}(U)\operatorname{tr}(V)-\operatorname{tr}(UV)/N$,
between traces it gives
$\operatorname{tr}(UV)-\operatorname{tr}(U)\operatorname{tr}(V)/N$,
where $U,V$ are the remaining cyclic segments. After expanding every
commutator, the exchange and identity coefficients are respectively
$(NJ-S)/(N(N^2-1))$ and $(NS-J)/(N(N^2-1))$. This recursion agrees
on all 57 ordered rows for symbolic $N$.

Use the [local coefficient](../../explore/line-defects/4d-cs-crossing/quantum-line/README.md)
$\gamma=N^2/144+N^2/(48\pi^2)+1/24$.
Twice differentiating a single edge gives radial integral
$\int_0^\infty 6\bar z^3\,du/(u+z\bar z)^4=2/z^3$.
Either endpoint gives the same sign. The displacement of independent
radial samples is radial, so both order fractions are unchanged.
There are four endpoints, giving $8\gamma$ times the ordinary
two-exchange coefficient, as the color check verifies. Holomorphic
differentiation of a same-line attachment preserves the exterior zero
because only the denominator changes. The order-three derivative
terms on a single exchange cancel under the identical-line assumption.
This check takes the local prescription as input.

For a [path](../../explore/line-defects/4d-cs-crossing/fourth/path.md)
write $A_m,B_m$ for the two leaf attachment covectors and $r_m$ for
the weighted edge difference from leaf $m$ to the center. The central
column from this leaf is
$A_m(B_m\cdot r_m)-B_m(A_m\cdot r_m)$ by contraction of the two
alternating tensors. The script takes the determinant after the
central attachment and obtains the signed factor
$16C(p_0u_1-p_1u_0)(p_0u_2-p_2u_0)[q_1(u_2-C)-q_2(u_1-C)]$.
The two leaf relabelings negate both the center tensor and this
determinant. The 12 representatives exhaust 24 labeled choices and
have unit weights. Planar reflection exchanging the two lines gives
$(-1)^7(-1)^3=1$ from propagators and bulk volumes. This path check
covers orientation, color and counting.

## Signed rings and the heat measure

Use the notation of the [ring calculation](../../explore/line-defects/4d-cs-crossing/fourth/ring.md).
For a weighted cycle difference $r=(p,q,2b)$ the internal form
is the wedge of rows $(2b,0,-p),(0,2b,-q)$ divided by $2b$ on
the ordinary difference coordinates. The script takes a single
twelve-row determinant and checks the raw coefficient
$-16D_{ijkl}L_A L_B$ on two assignments and all 24 orders.
The identity extends polynomially across $b=0$. Analytically, use
the first three edge differences as independent coordinates. The
fourth is minus their sum. In the product of the four internal
forms the coefficient omitting a differential on the first edge
is its signed weighted coordinate times
$\det(r_3,r_1,r_2)=-\det(r_0,r_1,r_2)$. Cycling the first three
edges gives the other coefficients. The determinant of the first
three weighted differences is $-2D_{0123}$ and their volume has
sign $-1$ relative to the three points measured from point zero.
This gives $-2D_{0123}$ times the contraction of the relative
volume by the weighted dilation. The remaining four slots are
the three translations and that dilation. Their attachment
determinant in paired order is $8L_A L_B$.

As a separate sign computation let $w_i$ be attachment covectors
and $r_i$ weighted cycle differences. The number of differentials
retained at the source is constant around the ring by saturation
at each vertex. One per edge contracts the two alternating tensors
at each vertex to the matrix $r_iw_i^t-(w_i^tr_i)1$. Zero or two
per edge gives the two oriented ghost loops. In physical order the
answer is
$$
 \operatorname{tr}\prod_i[r_iw_i^t-(w_i^tr_i)1]
   -\prod_i w_i^t r_i-\prod_i w_i^t r_{i-1}.
$$
It equals minus the raw determinant on all 32 tested configurations,
including all unbalanced attachment counts. Indeed the mixed terms
give four minuses from the differences and the interleaving of the
four attachment, incoming, outgoing triples has odd parity. Both
ghost products have positive sign in the raw exterior determinant.
The physical coefficient is therefore $+16D_{ijkl}L_A L_B$.

After the barred spectral Gaussian put $h=H1_B$. Set
$P'=H^{-1}p,\ Q'=H^{-1}q$, let $L,m$ be the differences of unit
columns on the first and second pair respectively, and write
$L_A=\alpha^t P', L_B=\beta^t Q'$.
The marginal covariance is $\Sigma=D^{-1}MD^{-1}/2$, and cross
covariance $c\Sigma$. Multiplying $\Sigma$ into $\alpha,\beta$
cancels the inverse from $H^t$, giving
$$
 (L,m)^t\Sigma(\alpha,\beta)=\operatorname{diag}(A_0,B_0),\quad
 \alpha^t\Sigma\beta=2fA_0B_0,\quad
 \alpha_k=-\alpha_l=2fA_0,\qquad
 \beta_i=-\beta_j=2fB_0.
$$
Here the negative entry of $\alpha$ is at the second endpoint of
pair $B$. The last two identities follow by taking the corresponding
two-by-two minors of $H$. In the determinant divided by $\det H$ the
two products are $(m^tP')(L^tQ')-(L^tP')(m^tQ')$.
Their means before multiplication are $Y,X,0,0$. Wick contraction
against the two attachment statistics leaves
$A_0B_0(4f^2X^2Y^2+6cfXY+c^2-1)$, since the two opposite
difference covariances cancel. The review checks these six statistics
symbolically.

The parallel pair-difference quadratic form has off-diagonal entry
$-f$, since each common and difference change has determinant $-1$
and the common off-diagonal entry is $-g$. Opposite signs in
$X=-s\delta x,\ Y=s\delta y$ then give the positive cross term
$2cfXY/s^2$ in the action. To check the inverse, ground one terminal
of the full eight-node network. Applying the two pair currents to
the resulting seven-by-seven inverse gives the resistance matrix
of the two cycle arcs with diagonal terminal resistances. Its
determinant is $Tg\prod_i(t_i\ell_i)$ by eliminating the four
bulk coordinates and counting the four ways to cut the cycle into
a tree. The script checks the common and difference blocks,
covariances, all three arc identities and both determinants at 72
rational placements, including a zero cross term. The reciprocal
resistance change to one common conductance scale $\tau$ gives
$\tau^{15}\prod_i(t_i\ell_i)^{-3}$ in the heat measure and
$T^{-3}$ supplies $\tau^{-12}$. Thus the scale integration introduces
$6/g^4$ after extracting the spectral factor. With the chamber
quarter, the coefficient is $-16\cdot6/(4\cdot1024\pi^2)$ times
$s$. Finally
$$
 \frac{1-r^2}{\sqrt{ab}\,(Tg\prod_i(t_i\ell_i))^3}
 =\frac1{(R_A R_B)^{5/2}(1-r^2)}.
$$

## Angular signs and both moment sequences

For same orders take $X=-sU/\sqrt a,\ Y=sV/\sqrt b$ with
$U,V>0$. For reversed order negate $Y$ and replace $r$ by $-r$
below. Integrate against the unit quadrant density
$4\exp[-U^2-V^2]/\pi$. The mass with the factor $\exp(2crUV)$
has coefficients of $(cr)^m$ given directly by
$$
 f_m=\frac{2^m\Gamma((m+1)/2)^2}{\pi m!}.
$$
After dividing by $s^2$, the Wick bracket is
$1+6crUV-4(1-c^2)r^2 U^2V^2$. Its integrated coefficient is
$$
 f_m\left[1+3m-(m+1)^2r^2+m(m-1)\right]
 = f_m(m+1)^2(1-r^2).
$$
This uses the Gaussian moments including the shift from $c^2$.
Since $(m+1)^2 f_m=(m+1)(m+2)f_{m+2}$, the resulting sum after
removing $1-r^2$ is the second derivative of the mass in its
argument. The inserted factor $4U^2V^2$ proves strict positivity
also for negative arguments. The negative scalar sign holds at
every transverse angle.

The two terminal-resistance integrals give
$16/[(n+1)^2(n+3)^2]$ multiplying the signed cycle moment of order
$n$, with measure $dt/\sqrt{AB}$. For adjacent arcs put the odds
of their lengths equal to $u e^v,u e^{-v}$. The signed correlation
is $-u$, and $0<u<1$ with $v$ real. The measure becomes
$$
 \frac{2(1-u^2)\,du\,dv}{(1+2u\cosh v+u^2)^2}.
$$
It is twice the $u$ derivative of $u/(1+2u\cosh v+u^2)$ times
$du\,dv$. Integrating the latter function in $v$ via $q=e^v$
gives $-2u\log u/(1-u^2)$. Integrating by parts gives the
unsigned moment $A_n=2-4nU_{n+1}$, with $U_k$ the inverse-square
tail on $k,k+2,\ldots$.

For alternating arcs use the two lengths $x,y$ and their overlap
$w$. Passing from $w$ to signed correlation $u$ cancels the
$1/\sqrt{AB}$ density exactly. For $u>0$ and odds $q=x/(1-x)$
the allowed odds of $y$ run from $q u^2$ to $q/u^2$. Their area
as a function of $u$ is
$$
 \int_0^\infty\left(\frac q{q+u^2}
                   -\frac{qu^2}{1+qu^2}\right)\frac{dq}{(1+q)^2}
 =1+2u\frac{d}{du}\frac{u^2\log u}{1-u^2}.
$$
For the equality substitute $q\mapsto1/q$ in the second term
and use partial fractions. Reflection of one arc makes this density
even. The even moment is therefore
$$
 B_n=\frac2{n+1}-2+4(n+1)U_{n+3}
     =4(n+1)U_{n+1}-2-\frac2{n+1}.
$$
Both zeroth moments are bounded by two and all absolute higher
moments by the corresponding zeroth one. With $k=m+1$ the
remaining absolute tail is bounded by
$32\sum_{i\ge k}i^{-4}\le128/(3k^3)$.
This proves the reported angular error bound since $f_m\le1$,
and justifies the moment expansion. Constant sign after integration
at fixed heat parameters permits increasing compact heat exhaustions.

For an independent tail sum expand
$16 A_{i-1}/[i^2(i+2)^2]$ and $16 B_{i-1}/[i^2(i+2)^2]$ into
partial fractions, keeping $U_i$ formal. Write $U=U_k$ and $V$
for the inverse-fourth-power tail. Over $i=k,k+2,\ldots$ use
$$
\begin{aligned}
 \sum U_i/i^2 &= (U^2+V)/2,\\
 \sum U_i[(i+2)^{-1}-i^{-1}]&=-U/k+U/2-1/(4k),\\
 \sum U_i/(i+2)^2&=(U^2+V)/2-U/k^2+U/2-1/(4k)-1/(4k^2).
\end{aligned}
$$
The first equality counts the triangular double sum, and the
other two follow by shifting $U_i=U_{i+2}+i^{-2}$. The resulting
two sums at $k=1$ are
$5\pi^4/6-3\pi^2-48$ and $-5\pi^4/12-7\zeta(3)+5\pi^2/2+26$.
All 18 archived series coefficients and the two perpendicular
colored channels agree. These checks concern direct exchanges,
line corrections and rings, plus the stated path and color checks.
