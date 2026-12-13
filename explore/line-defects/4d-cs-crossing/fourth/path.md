# All ordered three-vertex paths at a transverse angle

The [ordered census](four_census.py) uses vertices
$(0,3,5),(1,5,6),(2,4,6)$. First take line A with three insertions
and line B with two. In the Gaussian calculation label the bulk points
**center first** as $0,1,2$. Thus first-line labels $0,1,2$ in the
census correspond to bulk indices $1,0,2$. Second-line labels $3,4$
correspond to $1,2$. The two internal propagators run from leaves $1,2$
to the center. For a given first-line order write $i,j$ for its first
and last **bulk** indices. Let $\tau=1$ for the second order $3,4$ and
$-1$ for $4,3$. In all formulas $\hbar^4/z^4$ and the color of this
ordered graph are extracted.

[Algebraic replay](path.py) · [Face and Gaussian checks](path.json)

## The original contraction

Use the [crossing gauge](../individual-bulk/two_vertex.md), $c=\cos\theta$,
$\sigma=\sin\theta>0$, and normal coordinates $p=n_A\cdot X,\ q=n_B\cdot X$.
Write $u$ for the barred spectral coordinate relative to line A and
$C=\bar z_B-\bar z_A=-\bar z$. The external numerators in $(p,q,u)$ are
$(2u,0,-p)$ and $(0,2(u-C),-q)$. Denote their cross product at a leaf
by $L_m$, $m=1,2$. The central vertex uses its external numerator
followed by the two covectors
$(p_m-p_0,q_m-q_0,2(u_m-u_0))\times L_m$.
The resulting determinant is
$$
 16C(p_0u_1-p_1u_0)(p_0u_2-p_2u_0)
      [q_1(u_2-C)-q_2(u_1-C)] .
$$
The two leaf attachments already contribute two partial differentials
there, forcing a mixed contraction on each internal edge. There are no
further ghost sectors on this tree. The orientation here uses the same
determinant as the [two-vertex calculation](../cubic-trace.md), where
the internal contraction between the two leaf columns is
$\det[(p_1-p_2,q_1-q_2,2(u_1-u_2)),L_1,L_2]$.
Changing the three normal volumes back to Cartesian contributes
$\sigma^3$, with $\sigma^{-2}$ from the two internal determinants.

## Gaussian precision and numerator

The seven positive Schwinger conductances in order are
$e=(a_0,a_1,a_2,b_1,b_2,k,l)$ for the three A legs, two B legs and
two internal edges. Write $a=(a_0,a_1,a_2)^t$, $b=(0,b_1,b_2)^t$,
$A=\operatorname{diag}(a)$, $B_0=\operatorname{diag}(b)$ and
$$
 M=A+B_0+\begin{pmatrix}k+l&-k&-l\\-k&k&0\\-l&0&l\end{pmatrix},
\quad D=\det M,\quad J=\operatorname{adj}M,\quad
 w=Jb,\quad v=Ja,\quad G=a^tw,\quad
 \Delta=\det(M-B_0).
$$
The scalar $B=b_1b_2\Delta$ below differs from the matrix $B_0$.
Set $\nu=b_1b_2kl$. Complete the spectral Gaussian. Products of centered
barred components have zero expectation. Thus replace the three $u_m$
by $Cw_m/D$ and $u_m-C$ by $-Cv_m/D$. The exponential factor is
$\exp[-G|z|^2/D]$.

Write the A endpoint coordinates as a common translation plus
$S=-s\,e_i+t\,e_j$, $s,t>0$, with $e_i$ now denoting a unit basis column.
The B endpoint difference is $T=\tau r$, $r>0$, so its positions are
a common translation plus $T e_2$. These changes have absolute
Jacobian one. Define
$$
 R=\frac{G(DA-AJA)-Aww^t A}{D},\qquad
 F=\frac{(Awv^t B_0-GAJB_0)e_2}{D},\qquad R_i=R_{ii}.
$$
The real quadratic form after the two common translations are integrated
is
$$
 \frac{S^t R S+2c(F^t S)T+B T^2}{G}.
$$
Indeed before the translations the Schur complement on the two sets
of endpoint coordinates has diagonal blocks $A-AJA/D$ and
$B_0-B_0JB_0/D$ and coupling block $-AJB_0/D$ multiplied by $c$.
The common displacement in the plane has quadratic coefficient $G/D$
and translation Jacobian $\sigma$. Completing that square gives the
two displayed matrices and the B coefficient $B/G$.

After extracting $16 C^4$, the three numerator factors are
$r_1^tp/D$, $r_2^tp/D$, $r_3^tq/D$, with
$$
 r_1=(w_1,-w_0,0)^t,\quad r_2=(w_2,0,-w_0)^t,\quad
 r_3=(0,-v_2,v_1)^t .
$$
Their means are independent of the common endpoint translations since
$r_1^tw=r_2^tw=r_3^tv=0$. The relevant mean vectors for $p,q$ are
$\sigma J B_0 e_2 T/D$ and $-\sigma J A S/D$.
The two diagonal covariance blocks for $p,q$ are $J/(2D)$, the
off-diagonal block is $cJ/(2D)$. In particular the three factor means
and the covariance of the first pair are
$$
 \frac{\sigma b_1b_2lT}{D},\quad
 -\frac{\sigma b_1b_2kT}{D},\quad
 \frac{\sigma F^tS}{b_1b_2D},\quad
 \frac{b_1b_2}{2D}.
$$
The remaining two Wick terms sum to $-\sigma c\nu GT/D^3$ by
$l r_2^tJr_3-k r_1^tJr_3=-2klGD$. Thus the full average is
$$
 \frac{\sigma}{D^3}
 \left[\left(\frac D2-\nu\sigma^2 T^2\right)F^tS-\nu G cT\right].
 \tag{1}
$$

Before (1), the numerical factor from propagators, vertices,
the two three-point bulk Gaussians and the endpoint translations is
$$
 \frac{16C^4\sigma}{(2\pi)^7\pi^3}
 \frac{\pi^6}{D^2}\frac{\pi D}{\sigma G}
 =\frac{C^4}{8\pi^3 DG}.
$$
The seven squared propagator denominators supply
$\prod_\alpha e_\alpha\,de_\alpha$. These calculations can first be
made on compact positive heat intervals. The estimates below justify
removing those cutoffs following the Gaussian integrations.

## Exact evaluation series

Write $\int_{\rm pr}$ for the projective integral on the seven
conductances, taking one of them to be one and using ordinary volume
in the other six. The product $\prod e_\alpha$ includes all seven.
Under a common scale $\lambda$, the three gap variables rescale by
$\lambda^{-1/2}$. The radial integral is
$\int_0^\infty\lambda^3e^{-\lambda G|z|^2/D}d\lambda
=6(D/G)^4|z|^{-8}$. Since $C^4/|z|^8=1/z^4$, normalize the remaining
gaps by
$$
 x=s\sqrt{R_i/G},\qquad y=t\sqrt{R_j/G},\qquad Z=r\sqrt{B/G}.
$$
Define
$$
 p_*=\frac{-R_{ij}}{\sqrt{R_iR_j}},\quad
 u=-\frac{F_i}{\sqrt{R_i B}},\quad v_*=\frac{F_j}{\sqrt{R_j B}},\quad
 W=ux+v_* y,\quad
 \omega=\frac{klG}{D\Delta}.
$$
Thus the scalar is
$$
 \frac{3\sigma}{8\pi^3}
 \int_{\rm pr}\frac{D\prod_\alpha e_\alpha}{G^3\sqrt{R_i R_j}}
 \int_{x,y,Z>0}
 e^{-x^2-y^2-2p_*xy-Z^2-2\tau c WZ}
 [(1-2\omega\sigma^2 Z^2)W-2\tau c\omega Z]\,dx\,dy\,dZ.
 \tag{2}
$$

For a formula without angular integrals expand
$\exp[2(1-p_*)xy-2\tau c WZ]$ against $\exp[-(x+y)^2-Z^2]$.
The functional evaluating a monomial $x^a y^b Z^d$ is
$$
 \mathcal M(x^a y^b Z^d)=
 \frac{a! b!}{4(a+b+1)!}\,
 \Gamma((a+b+2)/2)\Gamma((d+1)/2),
$$
by the change $x/(x+y),x+y$. Collecting powers of $c$, the inner
integral in (2) equals
$$
 \sum_{m,n\ge0}
 \frac{(-2\tau c)^m[2(1-p_*)]^n}{m!\,n!}
 \mathcal M\left((xy)^n Z^m
 \left[(1-(m+1)\omega)W^{m+1}
 +\frac{m(m+1)}2\,\omega W^{m-1}\right]\right).
 \tag{3}
$$
Omit the second summand when $m=0$. This uses
$\mathcal M(Z^{m+2})=(m+1)\mathcal M(Z^m)/2$ and includes the
$c^2$ in $\sigma^2=1-c^2$. The [code](path.py) implements the term
including $1/n!$ but with $(-2\tau c)^m/m!$ external.

At $c=0$ this sums geometrically to
$\pi(1-\omega)(u+v_*)/[8(1+p_*)]$. The answer is identical
for the two orders of line B. For first-line order $012$ in the
census, $i=1,j=2$, so $F_1>0$ and $F_2<0$ make the integral
**strictly negative**. Indeed
$$
 F_1=a_1 b_1b_2(a_0a_2+a_0l+a_2k+a_2l),\qquad
 F_2=-a_2 b_1b_2(a_0a_1+a_0k+a_1k+a_1l).
$$
All chambers with the center on line B follow by exchanging the lines.
The planar reflection changes the signs of the seven propagators and
of three oriented bulk integrations, with total sign positive. Spectral
exchange leaves the fourth power unchanged. Each ordered representative
has symmetry factor one as checked by the census.

## Absolute convergence and the last six variables

The normalized quadratic form has
$0<p_*<1$ and $W^2\le x^2+y^2+2p_*xy$. This follows by positivity
of the reduced scalar network with the two sets of endpoint data on
one common axis. Its only zero mode before removing translations is
the common constant. The off-diagonal entries of $R$ are negative
by their formula. Also $0<\omega<1$ since
$$
 D\Delta-klG=(D|_{b_1=0}-b_2kl)(D|_{b_2=0}-b_1kl)
$$
and both factors have positive coefficients. For fixed $|c|<1$ choose
$h=1+(1-|c|)/4$. Even multiplying every absolute Taylor term before
collection by $h^{m+n}$ leaves a bound by a Gaussian with exponent
at most $-[1-h|c|-(h-1)] (x^2+y^2+Z^2)$. The displayed bracket is
positive. With the cubic multiplier this costs at most a constant
depending only on $|c|$ times $|u|+|v_*|+\omega$. The Gaussian estimate
also bounds the original absolute integral after the stated Wick
contractions. It proves geometric decay of the omitted Taylor terms.

To justify the remaining integration and evaluate each term of (3),
the following are the required positive denominators. Number the
seven edges of the graph
$$
 03,\ 13,\ 23,\ 14,\ 24,\ 01,\ 02
$$
in conductance order. $G$ is the sum of products **on** spanning
trees, $D$ the same polynomial identifying terminals 3 and 4.
For $R_i$ detach the edge $i3$ from 3 and reattach it to a new
vertex 5. For $B$ do this with edge $24$ at 4. The replay verifies
these identities by enumerating every tree. Each monomial of $F_i$
in absolute value occurs in both $R_i$ and $B$. Each monomial of
$-R_{ij}$ occurs in both $R_i$ and $R_j$.

Write $d_S(P)$ for the minimum number of factors from a set of edges
$S$ in a monomial of $P$. In log volume the two required majorants,
with the first used for both ordered pairs of extremes, are
$$
 \frac{(\prod e_\alpha)^2 D\,|F_i|_{\rm coeff}}
      {G^3 R_i \sqrt{R_jB}},\qquad
 \frac{(\prod e_\alpha)^2\nu}{G^2 B\sqrt{R_iR_j}} .
$$
Here $|F_i|_{\rm coeff}$ replaces each coefficient by its absolute
value. For each nonempty proper $S$, the code computes twice the
numerator degree $d_S$ minus twice the denominator degree, allowing
the indicated half powers. The minima on all 126 subsets for each
ordered pair are positive. Extra factors from (3) cannot spoil
convergence, since each individual normalized monomial of $p_*,u,v_*$
is bounded by one using the support statements. The factor $\omega$
occurs at most once.

To obtain ordinary convergent sums, split into the $7!$ increasing
orders of the conductances. Fix the largest to one and use consecutive
ratios in $(0,1)$ with log volume. A maximum spanning tree selected
greedily minimizes the count on each small-edge prefix simultaneously.
Divide every denominator polynomial by its corresponding monomial.
The resulting polynomial $Q$ lies between one and its number $m$ of
tree terms. For every positive denominator exponent $b$ use
$$
 Q^{-b}=m^{-b}\sum_{d\ge0}
 \frac{b(b+1)\cdots(b+d-1)}{d!}(1-Q/m)^d .
$$
This is geometrically convergent since $1-Q/m\le1-1/m$.
For each fixed set of indices expand the finite powers in the term.
All ratio exponents in log volume are strictly positive by the
subset test. Replace each ratio power $t^a$ by $1/a$ and multiply
the six results. This evaluates every coefficient in (3) by
convergent series with no unevaluated integrals. The finite polynomial
expansions within a term are grouped before the next summation.
No closed form for the full angular series is assumed.

~~~sh
python -B path.py | cmp - path.json
~~~

The [perpendicular bounds](path_right.md) separate the two scalar coefficients and prove strict negativity for all twelve ordered paths.
