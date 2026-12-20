# Four highest roots on two sheets

Take $N=2$ and $M\ge3$ odd. The [charges and fusion rule](fusion.md) give
$$
 \theta=\alpha_1,\qquad p=-c',\qquad \kappa=p(p+d),\qquad
 q=M+2,\qquad t=\frac{p^2}{\kappa}=\frac{2}{q},\qquad
 h=h_\theta=2t-1,\qquad h_{2\theta}=6t-2 .
$$
With four copies of $\theta$ and vacuum output, the intermediate channels are $0,\theta,2\theta$ in that order, once each. At $M=3$ omit $2\theta$. Indeed the two unit steps on $(1,-1)$ give these outputs after subtracting the extra diagonal copy. Every two-sheet label is self-dual.

Put the four insertions at $0,z,1,\infty$, with $0<z<1$. Write
$$
 Q=\exp(2\pi\mathrm i t),\qquad C=Q+Q^{-1},\qquad D=C+1,\qquad E=CD-1 .
$$
The connection matrix from the column of periods fusing $z,1$ to that fusing $0,z$ is
$$
 \boxed{F=\begin{pmatrix}
 D^{-1}&1&E/D\\
 D^{-1}&(C-1)/C&-E/(CD)\\
 D^{-1}&-1/C&1/(CD)
 \end{pmatrix}.}
$$
At $M=3$ restrict every matrix below to its first two rows and columns. Here $Q$ has order $q$, so $C,D$ never vanish and $E=0$ precisely at $q=5$. For blocks with leading coefficient one the matrix is $A^{-1}FA$, with the diagonal $A$ computed below.

## Two incoming screenings

Use three finite top charges $p\theta$ and two screenings $-p\theta$ at $u,v$. The transmitted top has charge $p\theta$, with reflected insertion $(d-p)\theta$ at infinity since $2d\rho=d\theta$. Use the four open intervals
$$
 I_0=(-\infty,0),\qquad I_1=(0,z),\qquad I_2=(z,1),\qquad I_3=(1,\infty).
$$
Write $J_{ij}$ for the ordered real period with positive loads,
$$
 J_{ij}(z)=[z(1-z)]^{2t}
 \int_{\substack{u<v\\u\in I_i,\ v\in I_j}}
 |u-v|^{2t}
 \prod_{\substack{w\in\{u,v\}\\\mathrm{screenings}}}
 |w(w-z)(w-1)|^{-2t}\,du\,dv,\qquad i\le j .
$$
Both powers follow from $\langle\theta,\theta\rangle=2$. The claimed connection is
$$
 (J_{11},J_{13},J_{33})^{\mathsf T}
   =F(J_{22},J_{02},J_{00})^{\mathsf T}.
$$
The second column of periods is obtained from the first by reflection $z\mapsto1-z$.

First take $1/4<t<1/2$. A single point at a finite insertion gives power $-2t$ and an ordinary diagonal gives $2t$. For two points approaching the same insertion, use their larger distance and the ratio of distances. The radial power including Jacobian is $1-2t$. Inverting the coordinates near infinity gives single power $4t-2$ and joint radial power $10t-3$, since the inverted diagonal contributes $2t$. These bounds give absolute convergence. The ratios on each such chart have the single-point or diagonal powers at their endpoints. Taylor expansion in the boundary coordinates with remainders of arbitrarily high order gives meromorphic continuation in $t$. For odd $q\ge7$, the numbers $2t,4t,10t$ are nonintegral. At $q=5$ the top integrals already converge.

Fix $v\in I_j$ and close the other point in the upper half plane. Take
$$
 u^{-2t}(u-z)^{-2t}(u-1)^{-2t}(u-v)^{2t}
$$
positive to the right of all branch points. The large arc vanishes by the power $-4t$. The upper phase on $I_i$ is $Q^{i-3+[u<v]}$, where brackets denote the indicator. The lower phase is its inverse. Multiply out the common phase, integrate the fixed point and order the variables. The eight rows, first $r=Q$ and then $r=Q^{-1}$, are
$$
 \sum_{\substack{0\le i<j\\\mathrm{intervals}}}r^i J_{ij}
 +(r^j+r^{j-1})J_{jj}
 +\sum_{\substack{j<i\le3\\\mathrm{intervals}}}r^{i-1}J_{ji}=0,
 \qquad 0\le j\le3 .
$$
On the columns $01,03,11,12,13,23,33$ the first seven rows have determinant
$$
 \frac{(Q-1)^3(Q+1)^4(Q^2+1)(Q^2+Q+1)}{Q^3}.
$$
Substitute the boxed rows together with
$$
 \begin{aligned}
 C J_{01}&=-J_{02}-E J_{00},&C J_{03}&=-J_{02}+J_{00},\\
 J_{12}&=-J_{22}-C J_{02},&J_{23}&=-J_{22}+J_{02}.
 \end{aligned}
$$
They solve all eight equations. This proves the connection at generic points of the convergence interval and then by continuation at all stated parameters.

## Channel powers and leading coefficients

Rescale each point in $I_1$ by $z$ and invert each point in $I_3$. The powers at zero in the three rows are respectively
$$
 2-4t=-2h,\qquad 1-2t=-h,\qquad 2t=h_{2\theta}-2h.
$$
After removing those powers the factors depending on $z$ are powers of $1-z$, $1-zx$ or $1-zxy$, with $x,y\in[0,1]$. Their Taylor series converge locally uniformly for $|z|<1$. Boundary subtraction in the continuation argument preserves holomorphy there. At $z=0$ the remaining beta and [Selberg integrals (1.1)](https://arxiv.org/abs/0710.3981v1) give
$$
 \begin{aligned}
 A&=\operatorname{diag}(A_0,A_1,A_2),\\
 A_0&=\tfrac12 S_2(1-2t,1-2t,t),\\
 A_1&=\mathrm B(1-2t,1-2t)\,\mathrm B(4t-1,1-2t),\\
 A_2&=\tfrac12 S_2(4t-1,1-2t,t),\\
 S_2(a,b,g)&=
 \frac{\Gamma(a)\Gamma(b)\Gamma(a+g)\Gamma(b+g)\Gamma(1+2g)}
      {\Gamma(a+b+g)\Gamma(a+b+2g)\Gamma(1+g)} .
 \end{aligned}
$$
Each half comes from an ordered triangle. The only potentially nonpositive gamma arguments $4t-1,5t-1$ are never nonpositive integers at the stated $q$. Reflection gives the same leading coefficients at one.

## Identification with the simple Virasoro blocks

For the current $H=J_1-J_2$ the [centre-free stress tensor](screening.md) and top state $v_\theta$ satisfy
$$
 T=\frac{:H^2:}{4\kappa}+\frac d{2\kappa}\partial H,\qquad
 H_0v_\theta=2p v_\theta,\qquad
 c=1-\frac{6(1-t)^2}{t}.
$$
Use $L_j,H_j$ for their modes multiplying $z^{-j-2},z^{-j-1}$. On this top, suppressing the final $v_\theta$,
$$
 \begin{aligned}
 L_{-1}^3&=\frac{p^3}{\kappa^3}H_{-1}^3+
 \frac{3p^2}{\kappa^2}H_{-1}H_{-2}+\frac{2p}{\kappa}H_{-3},\\
 L_{-2}L_{-1}&=\frac p\kappa\left(
 \frac{H_{-1}^3}{4\kappa}+\frac{2p+d}{2\kappa}H_{-1}H_{-2}+H_{-3}\right),\\
 L_{-3}&=\frac{H_{-1}H_{-2}}{2\kappa}+\frac{p+d}{\kappa}H_{-3}.
 \end{aligned}
$$
Thus the moving field satisfies the Fock relation
$$
 (L_{-1}^3-2(h+1)L_{-2}L_{-1}+h(h+1)L_{-3})v_\theta=0.
$$
It holds also in the simple quotient, since the Verma map to the Fock module is nonzero on the top.

For generic $t$ in the convergence interval, truncate the boundary charts above and apply the [loaded loop corrections](channels.md#the-integrals) on each face and their products at corners. For the two-point chambers one separates both simultaneous finite collisions and simultaneous infinity by the ratios above. Each boundary power $s$ is nonintegral. The loop coefficient $1/(\exp(2\pi\mathrm i s)-1)$ cancels the cut boundary, and shrinking the collars recovers the convergent top periods. Compact cycles transport locally as $z$ varies. Differentiation can use a fixed nearby representative by homotopy. The stress tensor Ward term for a weight-one screening at $u$ with test $g$ is $\partial_u(g(u)V_{-p}(u))$, which integrates to zero. Thus the top periods obey the differential equation of the displayed null. Its coefficients and the periods with their $z$ derivatives continue meromorphically in $t$. At $q=5$ this argument uses regularity of the top periods, without assuming a nonresonant descendant contour at infinity.

For an equal-weight top amplitude $G(z)$, write $G_x$ for the external position derivative at $x=0,1$ taken before fixing positions. Translation and dilation with the fourth top at infinity give
$$
 G_0=(z-1)G'+2hG,\qquad G_1=-zG'-2hG .
$$
The equation from the moving null by contour deformation is
$$
 \begin{aligned}
 0={}&G'''-2(h+1)
 \sum_{\substack{x\in\{0,1\}\\\mathrm{finite\ external\ points}}}
 \left(\frac{hG'}{(x-z)^2}-\frac{G_x'}{x-z}\right)\\
 &+h(h+1)
 \sum_{\substack{x\in\{0,1\}\\\mathrm{finite\ external\ points}}}
 \left(\frac{2hG}{(x-z)^3}-\frac{G_x}{(x-z)^2}\right).
 \end{aligned}
$$
Inserting $z^r$ gives at power $r-3$
$$
 r(r-1)(r-2)-2(h+1)r(h+1-r)+h(h+1)(r-2h)
 =(r-2+4t)(r-1+2t)(r-2t).
$$
The differences $1-2t,1-4t,2-6t$ are nonintegral since odd $q\ge5$ divides none of $4,8,12$. Each initial coefficient therefore fixes its full series.

In a Virasoro three-point functional all descendant values follow from the three tops. Contour deformation removes modes of index at most $-2$ by lowering total level, and the three global vector fields eliminate the remaining first derivatives. Thus every nonzero three-point simple intertwiner has nonzero primary coefficient. Sewing two for any allowed intermediate label gives the stated power with nonzero leading coefficient. Its series obeys the same null equation. Uniqueness identifies it with the calculated period up to that coefficient. The four-point Ward identities likewise recover descendants from the top function and its derivatives. At $q=5$ the third solution to the third-order equation is excluded by fusion, and $E=0$ makes the two permitted rows close.

## Braiding and the Yang–Lee check

A counterclockwise exchange of identical tops multiplies their leading power by its half-turn phase. The multiplicity-one property then gives, on the first pair,
$$
 R=\operatorname{diag}(Q^{-2},-Q^{-1},Q).
$$
On the second pair the matrix is $FRF$. Direct multiplication yields
$$
 F^2=\mathrm{Id},\qquad (RF)^3=Q^{-2}\mathrm{Id},\qquad
 R(FRF)R=(FRF)R(FRF)=Q^{-2}F.
$$
The three-strand full turn is $Q^{-4}\mathrm{Id}$, in agreement with $\exp(2\pi\mathrm i(h-3h))$. These identities restrict to the upper left block at $q=5$.

At $q=5$, $c=-22/5$, $h=-1/5$. The simple module also kills $(L_{-1}^2-\tfrac25 L_{-2})v_\theta$, since applying $L_1,L_2$ gives coefficients $2(2h+1)-6/5$ and $6h-\tfrac25(4h+c/2)$, both zero. Set $G=[z(1-z)]^{2/5}f$. The second null equation gives
$$
 z(1-z)f''+\frac{6-12z}{5}f'-\frac{12}{25}f=0.
$$
The [Gauss connection formula](https://dlmf.nist.gov/15.8.E4) with parameters $(3/5,4/5;6/5)$ and its second solution $z^{-1/5}{}_2F_1(2/5,3/5;4/5;z)$ gives the leading-coefficient-one matrix
$$
 \begin{pmatrix}
 \dfrac{\Gamma(6/5)\Gamma(-1/5)}{\Gamma(3/5)\Gamma(2/5)}
 &\dfrac{\Gamma(6/5)\Gamma(1/5)}{\Gamma(3/5)\Gamma(4/5)}\\
 \dfrac{\Gamma(4/5)\Gamma(-1/5)}{\Gamma(2/5)\Gamma(1/5)}
 &\dfrac{\Gamma(4/5)\Gamma(1/5)}{\Gamma(2/5)\Gamma(3/5)}
 \end{pmatrix}
 =
 A^{-1}
 \begin{pmatrix}-\varphi&1\\-\varphi&\varphi\end{pmatrix}A,
 \qquad \varphi=\frac{1+\sqrt5}{2}.
$$
Indeed $C=-\varphi$, $A_1/A_0=\Gamma(1/5)^2/(5\Gamma(3/5)\Gamma(4/5))$ and Euler reflection gives $\Gamma(1/5)\Gamma(4/5)/(\Gamma(2/5)\Gamma(3/5))=\varphi$.

Run `python3 -IB recouple.py | cmp - recouple.log`. The [exact replay](recouple.py) checks the Fock null, indicial polynomial, contour elimination, braid identities and all four Yang–Lee coefficients.

Independent calculation by Codex `bulk_four`.
