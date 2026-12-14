# All terminal variations of the five inner lengths

For the [two adjacent marked cores](diagonal5.md#coordinates-and-marks)
one can vary **every entry** of the four-terminal inverse response
using at most four successive integrations in the varying parameter.
The coefficients are algebraic functions and polynomial products
of complete elliptic periods. Regular initial data are specified
below. The one elliptic parameter needed for the inner equations is
$$
                     x=(w-f)/(g-f) .
$$
In particular these periods are constant on a path of fixed
[terminal shape](seven5.md#four-terminal-network). On such a path
the inner system needs only algebraic differential coefficients.
The exterior split and measure still enter the full integrals.

The essential calculation is the face where the central edge
contracts. Its four-arm integral reduces to a single scalar
inhomogeneous Gauss equation, with parameters
$$
                37/2,\qquad 13/2,\qquad 13 .
$$
The source uses strictly smaller faces. We give the source, prove
the reduction and check its Taylor coefficients in all six
parameters by a separate integration.

## Five translations

Use the [grounded terminal order](diagonal5.md#coordinates-and-marks)
and write
$$
 H=\begin{pmatrix}u&w&g\\w&\ell&f\\g&f&h\end{pmatrix},
 \quad p=w-f,\quad d=g-f,\qquad
 \beta=(u-f,\ell-f,h-f,f).
$$
Use $s_1,s_2$ for the lengths formerly called $x,y$.
The central edge has length $s_0$ and the other two pendants
have lengths $s_3,s_4$, formerly $t_1,t_2,t_3$ in this order.
After dividing the full determinant by the exterior factor
$V\tau$, the normalized determinant is
$$
 \det\begin{pmatrix}
 X+W+F&W+F&d+F\\
 W+F&Y+W+F&F\\
 d+F&F&Z+F
 \end{pmatrix},
 \quad
 \begin{array}{ll}
 X=s_1+u-w,&Y=s_2+\ell-w,\\
 Z=s_3+h-f,&F=s_4+f,\\
 W=s_0+p.&
 \end{array}                                                   \tag{1}
$$
Indeed the through currents on terminals 1 to 3 determine the
fourth by conservation. The lengths add the energies of the four
individual currents and the square of the sum of the first two.
Equivalently expand (1) and compare with the
[translated determinant](diagonal5.md#the-translated-inner-lengths).

Work first on $d\ne0$. By homogeneity scale lengths and response
to $|d|=1$. A monomial of degree $m$ in the five lengths contributes
the factor $|d|^{m+5-45/2}$ when restoring the original scale.
Expand its polynomial in the five translated variables of (1).
In a translated monomial integral only the five lower limits vary.
Each partial derivative therefore gives minus the corresponding
face, including the value of the monomial there. Expand the other
four shifted lengths back in physical lengths on that face.

All required integrals converge absolutely. Before translation
use the [separate monomial argument](direct.md#two-separate-ratio-integrations).
With fixed positive definite $H$ the five-edge determinant has
positive coefficients on all linearly independent subsets of
the five current forms. Indeed conjugate by $H^{-1/2}$ and use
the Gram minors. Thus its support is closed under taking subsets.
Varying any length between zero and one changes it by bounded
factors, uniformly in the others. This proves convergence for
all lowered powers and for a face where a length is set to zero
by comparison with the integral on $[1/2,1]$ in that length.
Positive definite matrices in any compact set give uniformly
comparable determinants. These facts justify the translations,
differentiations and continuation to every positive definite
setting reached here.

For any missing **pendant**, relabel the terminal pairs and the
two members of each pair so the missing edge is the first.
Use the same permutations on the response, changing the ground
by current conservation. This is the four-length face of the
[diagonal calculation](diagonal5.md#the-translated-inner-lengths).
Its dependence has depth at most two, counting an integral of an
algebraic differential as depth one. In fact its only depth-two
terms are the normalized moving angles. The
[derivative fixing both roots](adjacent.md#differentiating-while-fixing-the-two-roots)
uses arbitrary variations of the pencil coefficients and yields
only boundary angles and logarithms. Those have algebraic
differentials. Keep the full normalizing square roots, including
all factors constant under the two original diagonal variations.
The calculation applies on regular pieces and extends by the
combined integral across apparent degeneracies.

## The four-arm face

For $s_0=0$ introduce three independent vectors $k_1,k_2,k_3$
in $\mathbb R^{15}$ and set $k_4=-k_1-k_2-k_3$. Put
$$
 z_i=k_i\cdot k_i,\qquad s=k_1\cdot k_2,\quad t=k_1\cdot k_3,
 \qquad Q=\sum_i\beta_i z_i+2ps+2dt .
$$
This is the quadratic form of $H$ on the three vectors.
For an integer list $a=(a_1,\ldots,a_4)$ of nonnegative entries
write
$$
 \langle P\rangle_a=\pi^{-45/2}\int
       P e^{-Q}\prod_i z_i^{-a_i}\,d^{15}k_1\,d^{15}k_2\,d^{15}k_3,
       \qquad F_a=\langle1\rangle_a .
$$
Gaussian integration and the elementary gamma integrals give
the face integral of $\prod s_i^{a_i-1}$ over the determinant
to power $15/2$ as $\prod (a_i-1)!\,F_a$ when all entries are
positive. A zero exponent in $a$ denotes absence of that
integration. Here $a_i\le7$ and $\sum a_i<45/2$ by convergence.
One can also see the exact conditions near the origin from
radial integration, since on the unit sphere at most two of
these four vectors can vanish and each pair is independent.

Insertions of $z_i,s,t$ act by
$-\partial_{\beta_i},-\partial_p/2,-\partial_d/2$ respectively.
All polynomial insertions are integrable. In integration by
parts one may replace each factor by $(z_i+\varepsilon)^{-a_i}$
and then take $\varepsilon\downarrow0$. For a velocity tangent
to a factor, $z_i/(z_i+\varepsilon)$ is bounded by one. In the
power-lowering identities below the one nontangent derivative
restores at most the original integrable power. Polynomial times
Gaussian decay handles infinity.

### Independent directions

Suppose at most three entries are positive. Their momentum
directions are independent. Complete them to a basis by a subset
of the other directions, with absolute Jacobian one, and integrate
the variables with no denominator by completing the square.
This gives the power $-15/2$ of the omitted block determinant
and the positive definite Schur complement $M$ on the remaining
$r$ vectors. In this paragraph denote the resulting integral
without the block factor by $I_a$, normalized by $\pi^{-15r/2}$.

If $a_i>1$, use the velocity $\delta k_i=k_j$ for $j\ne i$ in
$I_{a-e_i}$, where $e_i$ subtracts one from that exponent.
Writing $V$ for the directional derivative and $Q$ for this
reduced quadratic form gives
$$
 2(a_i-1)\langle k_i\cdot k_j\rangle_a=-\langle VQ\rangle_{a-e_i}.
$$
The right side is a first derivative of lower integrals up to
rational coefficients. Dilating $k_i$ in $I_a$ now gives
$$
 (15-2a_i) I_a
    =2\sum_j M_{ij}\langle k_i\cdot k_j\rangle_a
$$
with $I_{a-e_i}$ on the diagonal. The prefactor never vanishes.
For $r=1$ direct integration gives
$M_{11}^{a_1-15/2}\Gamma(15/2-a_1)/\Gamma(15/2)$.

For simple powers in $r=2,3$, rescale $k_i=c_i k'_i$ so that
$c_ic_j|M_{ij}|=1$ for $i\ne j$. For three indices take
$c_i^2=|M_{jk}/(M_{ij}M_{ik})|$, and for two take
$c_1=c_2=|M_{12}|^{-1/2}$. Extract the factor
$\prod c_i^{15-2a_i}$. Only the diagonal entries of the
normalized form vary, and each derivative removes one
denominator. Thus these integrals have depth at most $r-1$.
Zeros of off-diagonals may be handled by limits or by separate
scalings for the nonzero pairs. Initial values can be taken by
a path from a positive diagonal matrix to the given matrix.
For instance one may vary all off-diagonals by a common factor
$\lambda$ from zero to one. The normalized differential formulas
hold for $\lambda>0$, and analyticity at the original diagonal
end follows by Gaussian domination. Equivalently determine
the constants there by its Taylor series of Gaussian moments
with independent radial powers. Only finitely many coefficients
are needed to take the constant term after algebraic scalings.

### Reducing all repeated powers in the four-arm integral

For $a_i>1$ choose any $j\ne i$. Dilate $k_j$ holding the
other two vectors besides $i,j$ fixed, so $\delta k_i=-k_j$.
Call this derivative $V_{ij}$. In the integral $F_{a-e_i}$
the divergence is 15. One gets
$$
 2(a_i-1)\langle k_i\cdot k_j\rangle_a
 =\langle V_{ij}Q\rangle_{a-e_i}-(15-2a_j)F_{a-e_i}.       \tag{2}
$$
The three mixed products for fixed $i$, modulo the four
squares, span $s,t$. This follows by using
$2k_2\cdot k_3=z_4-z_1-z_2-z_3-2s-2t$ and conservation.
All squares already remove a power. Hence by total dilation
$$
 (45-2\textstyle\sum a_i)F_a=2\langle Q\rangle_a
$$
expresses $F_a$ in lower integrals and their first derivatives.
All further derivatives follow by differentiating this finite
identity. No additional integration is needed for repeated powers.

## One elliptic equation

It remains to take $a=(1,1,1,1)$ and write $F=F_a$ for the
Gaussian integral. The letter $F$ from (1) is no longer needed.
With $\nu=4-45/2=-37/2$ set
$$
 L=\sum_i\beta_i F_{a-e_i}.
 \qquad (p\partial_p+d\partial_d)F=\nu F+L .                \tag{3}
$$
The identity follows by homogeneity. There is a second relation
that uses a cubic velocity. Put $h_i=k_i\cdot(k_1+k_2+k_3)$ and
$$
 (l_1,l_2,l_3)=(h_3-h_2,h_1-h_3,h_2-h_1),
 \qquad \delta k_i=l_i k_i\quad(1\le i\le3).
$$
Both $\sum l_i$ and $\sum h_i l_i$ vanish. The divergence is
zero since the extra terms $\sum k_i\cdot\partial_{k_i}l_i$
cancel cyclically. Also $\delta z_4=0$ and $\delta z_i=2l_i z_i$
for the first three squares. Thus the denominator is invariant.
Integration by parts gives $\langle\delta Q\rangle_a=0$, where
$$
 \delta Q/2=\sum_{i=1}^3\beta_i z_i l_i-p s l_3-d t l_2 .
$$
Use
$$
 \begin{aligned}
 l_1&=t-s-z_2+z_3,\\
 l_2&=2s+t+R_2,&R_2&=(3z_1+z_2-z_3-z_4)/2,\\
 l_3&=-s-2t+R_3,&R_3&=(-3z_1+z_2-z_3+z_4)/2 .
 \end{aligned}
$$
It follows that
$$
 \begin{aligned}
 p F_{pp}+2(p-d)F_{pd}-d F_{dd}&=R,\\
 R&=-4\Big\langle\sum_{i=1}^3\beta_i z_i l_i
                      -p s R_3-d t R_2\Big\rangle_a.       \tag{4}
 \end{aligned}
$$
Each monomial on the right contains a square, so the right side
uses only derivatives of integrals with at most three denominators.

Differentiate (3) in $p,d$ to eliminate the pure second derivatives
in (4). For $G=R-L_p+L_d$ this gives
$$
     3(p-d)F_{pd}+(\nu-1)(F_p-F_d)=G .
$$
Finally eliminate $F_d,F_{pd}$ by (3) and its $p$ derivative.
At fixed $\beta,d\ne0$, write $Y(x)=F(\beta,dx,d)$. Then
$$
 x(1-x)Y''+13(1-2x)Y'-\tfrac{481}{4}Y
       =dG/3-(p-d)L_p+(\nu-1)L/3 .                        \tag{5}
$$

The two homogeneous solutions on $0<x<1$ can be taken as
$J(x),J(1-x)$ where
$$
 J(x)=\int_0^1\frac{[z(1-z)]^{11/2}}{(1-xz)^{37/2}}\,dz .
$$
Indeed expansion and beta integration give successive coefficient
ratios $(n+37/2)(n+13/2)/[(n+1)(n+13)]$, as in (5).
The reflected function diverges at zero while $J$ remains finite.
Their Wronskian is a nonzero constant times $[x(1-x)]^{-13}$
by the first derivative coefficient. These functions and their
derivatives are complete elliptic periods since the integrand is
$$
   \frac{[z(1-z)]^6}{(1-xz)^{18}}\frac{dz}{\sqrt{z(1-z)(1-xz)}} ,
$$
half the integral on the closed lift of the interval.
Continuation gives a basis on other regular pieces. Equivalently
on the four-arm face alone permute the first three terminals to
make $f$ the least and $g$ the greatest of the three off-diagonals.
This permutes the three differences and changes $x$ by one of the
six fractional linear transformations permuting $0,1,\infty$.
For terminal graphs with positive conductances every diagonal is
larger than either off-diagonal of its row, by the strict maximum
principle for the grounded network with a unit source in that row.
Thus all $\beta_i$ are positive in this order.

### Transport and initial values

Let $\mathcal B$ have columns $(J(x),J'(x))^t$ and
$(J(1-x),-J'(1-x))^t$. Use the normalized vector
$$
              |d|^{-\nu}\mathcal B^{-1}(F,dF_p)^t .
$$
In its $x$ derivative only the source of (5) divided by $x(1-x)$
remains inside the second slot. The $\beta_i$ derivatives remove
the corresponding denominator. At fixed $x$ the logarithmic
$d$ derivative of $(F,dF_p)$ is
$\nu(F,dF_p)+(L,dL_p)$ by (3). This proves the depth-three
bound for the four-arm face along arbitrary regular paths.
All higher derivatives are obtained in this same system.

At fixed $\beta$ replace $(p,d)$ by $(\lambda p,\lambda d)$
for $0\le\lambda\le1$. This stays positive definite by convexity
since the diagonal part plus $\beta_4\mathbf1\mathbf1^t$ is
positive definite. Analyticity at zero and $\nu<0$ give from (3)
$$
 F=\int_0^1\lambda^{-1-\nu} L(\beta,\lambda p,\lambda d)\,d\lambda,
 \qquad
 F_p=\int_0^1\lambda^{-\nu} L_p(\beta,\lambda p,\lambda d)\,d\lambda .
$$
These give regular initial values without arbitrary constants.
At coincidences one takes the analytic limit in the original
integrals. In particular the singularities of the basis need
not be singularities of the physical integral.

For the five translated lengths a further integration gives
depth at most four. **On a path of fixed shape the bound improves
to three.** Indeed with $|d|=1$ the central lower limit $p$ is
constant, so no central face enters any translation derivative.
All the remaining faces have depth at most two.

One can even **initialize the five lengths from three pendant
faces alone**. For this purpose do not normalize $d$. Translate
only $s_1,s_2,s_3$ by $u,\ell,h$ respectively, leaving $s_0,s_4$
as they stand. For a translated monomial of degree $m$ let $M$
denote its integral and $M_i$ its face at $s_i=0$ with the
translated powers included. Then $\partial_u M=-M_1$ and
likewise for the other two. The degree $\mu=m+5-45/2$ is
strictly negative by convergence at uniform large scale.
Let $H_\lambda$ have diagonal unchanged and off-diagonals
multiplied by $\lambda$. Again the segment is positive definite.
Homogeneity now gives
$$
 \begin{aligned}
 \lambda\frac{d}{d\lambda}M(H_\lambda)
   &=\mu M(H_\lambda)+uM_1(H_\lambda)+\ell M_2(H_\lambda)+hM_3(H_\lambda),\\
 M(H)&=\int_0^1
 \lambda^{-1-\mu}(uM_1+\ell M_2+hM_3)(H_\lambda)\,d\lambda .
 \end{aligned}
$$
This works even when the original off-diagonals coincide.
The single fixed-shape path gives initial values of depth at
most three over algebraic functions. Equation (5) supplies the
additional information needed for subsequent shape variation.

## Exact six-parameter check

[The script](star_response.py) computes the 462 coefficients of
the Taylor expansion of $F$ at $H=I$ through total degree five
without the transport equations. It then checks (3), (4) and
(5), including the lower faces via the square insertions.
The [receipt](star_response.json) gives the coefficient hash,
constant and first derivatives. Each number uses three rational
coefficients on
$$
      1,\qquad \Theta=\sqrt2\arctan(1/\sqrt2),\qquad
      I_{00}^1=\int_{[0,1]^2}\frac{dx\,dy}{1+x^2+y^2}.
$$
No linear independence is required. In particular, integrating
$x$ then setting $y=\sinh v$ and $r=\sqrt2-1$ gives
$$
 I_{00}^1=\operatorname{Im}
   \sum_{\eta=1\pm\sqrt2}
    \big[\operatorname{Li}_2(-i\eta r)-\operatorname{Li}_2(-i\eta)\big]
$$
on principal branches. Indeed with $t=e^{-v}$ the angle is the
imaginary part of the logarithm of
$1+2it+t^2=\prod_\eta(1+i\eta t)$.

In the four Schwinger lengths use variables $u,v,w\ge1$ for
the first three lengths plus one and $j\ge0$ for the fourth.
Here the letters for the terminal entries are local integration
variables instead. Write $(1+a,1+b,1+c,f)$ for $\beta$ and
$E_{ij}$ for the symmetric matrix with ones at $(i,j),(j,i)$
and zero elsewhere. Put
$$
 D=\det\big(\operatorname{diag}(u+a,v+b,w+c)
             +(j+f)\mathbf1\mathbf1^t+pE_{12}+dE_{13}\big),
 \quad D_0=uvw+j(uv+uw+vw).
$$
Expand $D^{-q}$ at $D_0$ with $q=15/2$. In the term
$\binom{-q}{k}(D-D_0)^kD_0^{-q-k}$ every length monomial
$u^{r_1}v^{r_2}w^{r_3}j^b$ has exponents at most $k$.
The superscript $b$ here refers only to the power of $j$.
Integrate $j$ by the beta integral and set
$(u,v,w)=(y_1^{-2},y_2^{-2},y_3^{-2})$. The integral of this
monomial times $D_0^{-q-k}$ is
$$
 \frac{8b!}{\prod_{s=1}^{b+1}(q+k-s)}
 \int_{[0,1]^3}\frac{\prod y_i^{2m_i}}{(\sum y_i^2)^{b+1}}\,d^3y,
 \qquad m_i=6+k-r_i .
$$
Radial integration gives the sum over three faces of
$I_{m_i m_j}^{b+1}$ divided by $2\sum m_i+3-2(b+1)$, where
$$
 I_{mn}^c=\int_{[0,1]^2}\frac{x^{2m}y^{2n}\,dx\,dy}{(1+x^2+y^2)^c},
 \quad E_m^c=\int_0^1\frac{x^{2m}\,dx}{(2+x^2)^c}.
$$
Radial divergence on the square and polynomial division give
$$
 \begin{aligned}
 2c I_{mn}^{c+1}&=E_m^c+E_n^c+2(c-1-m-n)I_{mn}^c,\\
 I_{mn}^1&=\frac1{(2m-1)(2n+1)}-I_{m-1,n}^1-I_{m-1,n+1}^1
                         &&(m>0).
 \end{aligned}
$$
For $m=0,n>0$, integrate $x$ first, then integrate by parts
using the derivative of $y^{2n-1}\sqrt{1+y^2}$ against
$\arctan(1/\sqrt{1+y^2})$. This gives
$$
 2n I_{0n}^1=\Theta+E_n^1-(2n-1)I_{0,n-1}^1 .
$$
The edge integrals follow from division and differentiation
of $x/(2+x^2)^{c-1}$,
$$
 \begin{aligned}
 E_m^0&=1/(2m+1),& E_0^1&=\Theta/2,\\
 E_m^c&=E_{m-1}^{c-1}-2E_{m-1}^c &&(m,c>0),\\
 4(c-1)E_0^c&=3^{1-c}+(2c-3)E_0^{c-1} &&(c>1).
 \end{aligned}
$$
As controls, $F(I)=48I_{66}^1/(13\cdot37)$ and
$F_p(I)=F_d(I)=37 F(I)/6-(2/13)^3/3$.
For the latter use symmetry of the first three vectors,
$\langle z_1+z_2+z_3\rangle_a=37F/2$ by dilation, and
$\langle z_4\rangle_a=(2/13)^3$ by independence after
cancelling the fourth denominator.
The residuals of (3), (4), and (5) after clearing $d$ in (5)
vanish through total degrees four, three and four respectively,
the complete ranges determined by the input degree.

Replay from this directory with Python, python-flint and SymPy.

~~~sh
python3 -B star_response.py | cmp - star_response.json
~~~
