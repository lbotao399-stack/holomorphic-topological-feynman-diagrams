# One exchange interleaved with a two-vertex graph

The [18 ordered graphs](four_census.py) have bulk vertices
$(0,2,4),(1,3,4)$ and a direct exchange labelled 5. The order of 0 and 1
on the first line is fixed. Write $c_\theta=\cos\theta$,
$\sigma=\sin\theta$. We give a convergent series for each chamber after
extracting its color and $\hbar^4/z^4$. At $\theta=\pi/2$ every chamber
is **nonzero**. It is negative when label 2 precedes 3 and positive when
3 precedes 2, for every placement of label 5 on both lines.

[Exact algebra](paired.py) · [Checks and signs](paired.json)

## The two-point Gaussian with an extra pair of endpoints

In the following calculation use the local endpoint indices $0,1,2$ on
either line. They correspond to labels $(0,1,5)$ on the first line and
$(2,3,5)$ on the second. Take positive Schwinger conductances
$e=(a,b,c,d,k,h)$ on edges labelled $0,1,2,3,4,5$ in order. Use
$$
 M=\begin{pmatrix}a+c+k&-k\\-k&b+d+k\end{pmatrix},\quad
 P=\begin{pmatrix}a&0&0\\0&b&0\end{pmatrix},\quad
 Q=\begin{pmatrix}c&0&0\\0&d&0\end{pmatrix}.
$$
Here $P$ is a conductance matrix only within this calculation.
Write $D=\det M$, $J=\operatorname{adj}M$,
$w=J(c,d)^t$, $v=J(a,b)^t$, $G=(a,b)w$, $Z=G+hD$ and
$m=(a w_0,b w_1,hD)^t$, $n=(c v_0,d v_1,hD)^t$. The direct exchange
adds $h$ to the spectral conductance, giving the exponential
$\exp(-Z|z|^2/D)$. The common real translation has the same quadratic
coefficient $Z/D$.

Use unit columns $e_i$ in local endpoint space. Let $S,T$ be vectors
of real positions on the two lines, each modulo its own common translation.
Completing the common translation square as in the [path proof](path.md)
gives the matrices
$$
\begin{aligned}
 A&=[Z(D\operatorname{diag}(a,b,h)-P^t J P)-mm^t]/D,\\
 B&=[Z(D\operatorname{diag}(c,d,h)-Q^t J Q)-nn^t]/D,\\
 F&=[-Z(P^tJQ+hD e_2e_2^t)+mn^t]/D .
\end{aligned}
$$
The remaining real exponent is
$-(S^t A S+T^t B T+2c_\theta S^t F T)/Z$.

Use the same normal coordinates $p,q$ and barred spectral coordinates
$u$ relative to the first line as in the path calculation.
Put $C=-\bar z$. The internal gauge determinant is
$$
 8C(p_0 u_1-p_1u_0)[q_0(u_1-C)-q_1(u_0-C)].
$$
Each vertex has two gauge attachments, forcing the mixed component.
Insert the spectral mean $Cw/D$ and $u-C=-Cv/D$ in the sense of
barred Gaussian moments. After taking out $8C^3$, the factors are
$(w_1,-w_0)p/D$ and $(-v_1,v_0)q/D$. At fixed endpoints the relevant
mean vectors are $\sigma J Q T/D$ and $-\sigma J P S/D$. The two
factor means are therefore
$-\sigma cd(T_1-T_0)/D$ and $-\sigma ab(S_1-S_0)/D$.
The common translations cancel from these expressions. The centered
mixed covariance is $-c_\theta G/(2D^2)$ since
$(w_1,-w_0)J(-v_1,v_0)^t=-DG$.
The direct exchange contributes $-C\sigma/\pi$ times its scalar squared
denominator. Combining the other five propagators, the two vertices,
normal Jacobians and the Gaussian masses gives the coefficient
$$
 \frac{8 C^4\sigma^2}{(2\pi)^5\pi^3}\,
 \frac{\pi^4}{D^2}\frac{\pi D}{\sigma Z}\,
 \frac{c_\theta G/2-\sigma^2 abcd(S_1-S_0)(T_1-T_0)}{D^2}.
$$
The direct exchange has reversed the two signs inside the last
numerator. Each edge supplies $e_\alpha\,de_\alpha$.

## Every ordering

Denote the first and last indices on line one by $i,j$ and those on
line two by $r,t$. The middle coordinate can be set to zero in each
group since both forms are translation invariant. Use matrices
$$
 L=(-e_i/\sqrt{A_{ii}},e_j/\sqrt{A_{jj}}),\qquad
 H=(-e_r/\sqrt{B_{rr}},e_t/\sqrt{B_{tt}}).
$$
For two positive gap columns $x=(x_1,x_2)^t$ and $y=(y_1,y_2)^t$
set $S=\sqrt Z Lx,\ T=\sqrt Z Hy$. With $\delta=(-1,1,0)$ put
$$
 p=(L^t A L)_{12},\quad q=(H^t B H)_{12},\quad
 f=L^t F H,\quad X=\delta L,\quad Y=\delta H,\quad \eta=abcd\,Z/G .
$$
Here the subscripts 12 denote the off-diagonal entries of two-by-two
matrices. The gap Jacobian is $Z^2/\sqrt{A_{ii}A_{jj}B_{rr}B_{tt}}$.
Under common scaling of the conductances, gap coordinates in the initial
positions scale by the inverse square root of that scale. The radial
integral is $6(D/Z)^4|z|^{-8}$. Thus the scalar amplitude is
$$
 \frac{3\sigma}{2\pi^3}
 \int_{\rm pr}\frac{D G\,\prod_\alpha e_\alpha}
 {Z^3\sqrt{A_{ii}A_{jj}B_{rr}B_{tt}}}\,\mathcal A,
 \tag{1}
$$
where the projective volume fixes one conductance to one with ordinary
volume on the others. The angular factor is the integral over the positive
orthant of
$$
 e^{-x^tx-y^ty-2p x_1x_2-2q y_1y_2-2c_\theta x^t f y}
 \left[\frac{c_\theta}{2}-\sigma^2\eta(Xx)(Yy)\right].
$$

For an explicit evaluation define the monomial rule
$$
 \mathcal M(x_1^a x_2^b)=
 \frac{a!\,b!}{2(a+b+1)!}\Gamma((a+b+2)/2)
$$
and apply the identical rule independently on $y$. This integrates
against $\exp[-(x_1+x_2)^2-(y_1+y_2)^2]$ by taking the sums and
shares in each pair. The angular factor is exactly
$$
\begin{aligned}
 \mathcal A={}&
 \sum_{l,m,n\ge0}
 \frac{[2(1-p)]^l[2(1-q)]^m(-2c_\theta)^n}{l!m!n!}\\
 &\qquad\cdot\mathcal M\left((x_1x_2)^l(y_1y_2)^m (x^t f y)^n
 \left[\frac{c_\theta}{2}-(1-c_\theta^2)\eta(Xx)(Yy)\right]\right).
\end{aligned}
$$
At $\theta=\pi/2$, the two quadrant moments factorize. The first
moment of either component in the first pair is
$\sqrt{\pi}/[4(1+p)]$, from the geometric sum in $l$, and likewise
for the second. Hence
$$
 \mathcal A=-\frac{\pi\eta(X_1+X_2)(Y_1+Y_2)}
 {16(1+p)(1+q)} .
$$
Each component of $X$ is nonnegative, with at least one positive.
For $Y$ the corresponding sign follows the prescribed order of the
two bulk attachments. This proves the strict sign statement before
the projective integration. As a normalization check, summing all
nine interleavings at fixed relative leaf order restores an unrestricted
single exchange times the [two-vertex value](../individual-bulk/two_vertex.md)
by partition of the endpoint domains. The two perpendicular totals are
$1/48-1/(4\pi^2)$ and its negative.

## Convergence and projective sums

As a scalar conductance form with both endpoint groups on one axis,
the common-translation Schur complement is positive semidefinite.
Consequently $2|x^t f y|\le x^t L^t A Lx+y^t H^t B Hy$. This bound
allows a null direction when the direct component moves separately
at a parallel angle. The positive off-diagonal parameters $p,q$ are
strictly below one by the individual principal minors. Thus the same
absolute Taylor estimate as in the [path proof](path.md) works for
every transverse angle, even after multiplying terms by
$(1+(1-|c_\theta|)/4)^{l+m+n}$.

For the projective sums use the graph with ordered edges
$02,12,03,13,01,23$. Products on spanning trees sum to $Z$.
Deleting the last edge gives $G$. Also identifying vertices 2 and 3
gives $D$. For each $A_{ii}$ detach the corresponding endpoint from
terminal 2 of the full graph and give it a new terminal. For $B_{rr}$
do this at terminal 3. These polynomial identities and the following
support tests are verified by [enumeration](paired.py). Every monomial
of an off-diagonal entry or cross entry occurs in both associated
diagonal polynomials. After normalization its absolute value is
therefore at most one.

In log volume the majorants needed for the two terms in the bracket
of (1) are
$$
 \frac{D (\prod e_\alpha)^2}{\sqrt{A_{ii}A_{jj}B_{rr}B_{tt}}}
 \left[
 \frac{G}{Z^3}
 +\sum_{\substack{s\in\{i,j\}\setminus\{2\}\\
                  u\in\{r,t\}\setminus\{2\}}}
 \frac{abcd}{Z^2\sqrt{A_{ss}B_{uu}}}
 \right].
$$
The [receipt](paired.json) verifies all 1,550 strict degree
inequalities on nonempty proper subsets. As in the path proof, these
imply absolute convergence after the Gaussian contractions and validity
of exhausting positive heat cutoffs. To evaluate the projective part
of each coefficient, use the same tree-monomial binomial expansion over
the $6!$ increasing orders, replacing every positive power of a consecutive
ratio in log volume by its reciprocal exponent. This is a convergent
series for each ordered scalar, without a remaining integration.

~~~sh
python -B paired.py | cmp - paired.json
~~~
