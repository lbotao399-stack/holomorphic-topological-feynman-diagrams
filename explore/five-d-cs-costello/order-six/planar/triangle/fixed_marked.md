# Exact marked integrals along a fixed exterior side

Choose the exterior edge $BC$ of the unit triangle $ABC$. Insert an
interior vertex into $ABC$, then insert the next vertex in the face
meeting $BC$, always continuing along that same side. Mark the final
vertex. For every $h\ge1$ the [static primitive](static.md) on this
one disk, with its orientation and disk sign, integrates to
$$
 \boxed{\displaystyle
     (-1)^{h(h+1)/2}\frac{2\cdot12^h}{(2h)!\,(2h+2)!}.}          \tag{1}
$$
Every joint polynomial moment of its $2h+1$ face areas with rational
coefficients is rational. We give a finite positive calculation for
the absolute monomial moments. After division by the bare mass the
last face area at $BC$ has the law of the product of four independent
beta variables with parameters
$$
                        ((h+j)/2,h/2),\qquad j=1,2,3,4.
$$

For even $h\ge2$ there are three such marked disks. At $h=6$ their
combined contribution to $D_6(1)$ of the [even recursion](marked.md)
is $-1/2330808480000$. Other marked disks are not included here.

## Ordered slopes in the triangle

Use the [one-vertex blocks](marked_blocks.md#a-signed-physical-contribution-in-every-even-size)
and discard their common sign until the last step. Number the inserted
vertices $0,\ldots,h-1$. At step $i$ let $(p_i,b_i,c_i)$ be the
positive barycentric coordinates of the inserted point relative to
the preceding point and $B,C$, using $A$ as predecessor at step zero.
The unit-scale conductances are exactly these shares. Put
$A_{-1}=1$, $A_i=\prod_{j\le i}p_j$. Write the global barycentric
coordinates of point $i$ as
$$
                     (A_i,A_i y_i,A_i z_i).
$$
Starting at $y_{-1}=z_{-1}=0$ we have
$$
  \Delta y_i=b_i/A_i,\quad \Delta z_i=c_i/A_i,\quad
  A_i=(1+y_i+z_i)^{-1},\qquad
  d^2Y_i=A_i^3\,dy_i\,dz_i,
$$
where $\Delta$ takes a successive difference. The two faces left
at step $i$ have areas
$A_{i-1}A_i\Delta y_i,A_{i-1}A_i\Delta z_i$ in the normalized
area convention. The remaining face at the end has area $A_{h-1}$.

Let the $r_i$ be independent gamma variables of shape $1/2$ and
rate one, namely half the squares of standard real normals. At piece
$i$ the transferred mark coefficient is $s_i=A_{h-1}/A_i$ and
the random scale is $\lambda_i=s_i^2/(2r_i)$. To keep the original
chords positive we need exactly
$$
   \lambda_i b_i>\lambda_{i+1}p_{i+1} b_{i+1},\qquad
   \lambda_i c_i>\lambda_{i+1}p_{i+1} c_{i+1}
                      \quad (0\le i<h-1).
$$
Indeed the base $BC$ is exterior and every other shared side occurs
at just one cut. Thus the two lists
$$
                D_i=\Delta y_i/r_i,\qquad E_i=\Delta z_i/r_i
$$
must be strictly decreasing and positive. Conversely, positive
$r_i$ and any two such decreasing lists yield positive differences,
hence valid interior points in the successive faces. Recovering
the barycentric shares gives exactly the required inequalities.

## Reducing a monomial

Take powers $l_i,m_i$ of the two faces at each step, and $d_h$ of
the terminal face. Put $d_i=l_i+m_i$ for $0\le i<h$. The absolute
integral is the integral over the preceding domain of
$$
 \prod_{i=0}^{h-1}
  \frac{r_i^{3/2+d_i}e^{-r_i}}{\sqrt\pi}
  D_i^{l_i}E_i^{m_i} A_i^{3+d_i+d_{i+1}}\,dr_i\,dD_i\,dE_i .
                                                               \tag{2}
$$
The Jacobian contributes $r_i^2$ in addition to the two position
factors already included in $A_i^3$.

Set $D_h=E_h=0$ here, with these letters referring only to slopes.
Expand each $D_i$ as the sum of differences $D_k-D_{k+1}$ for
$k\ge i$, and likewise for $E_i$. Use the ordinary multinomial
coefficients. In a term let $g_i$ be the sum of the exponents of the
two differences at $i$. Multiply the expansion coefficient also by
the factorials of the separate difference exponents. This is the
coefficient to use in the following sum.

For the proof, write the power of $A_i$ in (2) as a gamma integral
with variable $q_i>0$ and shape $k_i=3+d_i+d_{i+1}$, using
$A_i^{-1}=1+\sum_{j\le i}r_j(D_j+E_j)$. Define
$$
    T_i=\sum_{j\ge i}q_j,\qquad
    R_i=\sum_{j\le i} r_j T_j .
$$
The exponential in each of the two positive slope differences at
$i$ has rate $R_i$. Their integrations supply the two factorials
and the factor $R_i^{-2-g_i}$. All integrands before expansion
and all terms so far are nonnegative. Change from $r,q$ to $R,T$
by $r_i=(R_i-R_{i-1})/T_i$, $q_i=T_i-T_{i+1}$ with
$R_{-1}=T_h=0$. Use ratios
$$
    u_i=R_{i-1}/R_i,\quad v_i=T_i/T_{i-1}
                   \quad(1\le i<h),\qquad u_0=v_h=0.
$$
After the Jacobian $\prod_i T_i^{-1}$ and conversion to logarithmic
measures the integrand, apart from the constant
$\pi^{-h/2}/\prod_i\Gamma(k_i)$, becomes
$$
  e^{-T_0-R_{h-1}\Phi_h/T_{h-1}}
  \prod_{i=0}^{h-1}
     R_i^{1/2+d_i-g_i}T_i^{1/2+d_{i+1}}
     (1-u_i)^{3/2+d_i}(1-v_{i+1})^{2+d_i+d_{i+1}}.
$$
Indeed $\Phi_1=1$ and $\Phi_{i+1}=1-u_i+u_iv_i\Phi_i$ by summing
the $r_i$. Both triangular log-ratio changes have unit absolute
Jacobian.

The exponent sum on the $R_i$ is $h/2$, since every side power is
assigned to one difference. Integrating $R_{h-1}$ against its log
measure supplies $\Gamma(h/2)T_{h-1}^{h/2}\Phi_h^{-h/2}$.
Integrating $T_0$ next gives $\Gamma(h+\sum_{j=1}^h d_j)$.
For $1\le i<h$ define
$$
 \ell_i=\sum_{j<i}(d_j-g_j),\qquad
 a_i=i/2+\ell_i,\quad c_i=5/2+d_i,\qquad
 b_i=h-i/2+\sum_{j=i+1}^h d_j .
$$
The prefix difference $\ell_i$ is nonnegative because assignments
only go forward. Read the remaining factors as independent beta
variables $u_i,v_i$ with parameters $(a_i,c_i)$ and
$(b_i,k_{i-1})$ respectively.
Here a beta variable with parameters $a,b>0$ has density
$x^{a-1}(1-x)^{b-1}/\mathrm B(a,b)$ on the unit interval.
The term, before its expansion coefficient, is therefore
$$
  \frac{\Gamma(h/2)\Gamma(h+\sum_{j=1}^h d_j)}
       {\pi^{h/2}\prod_{i=0}^{h-1}\Gamma(k_i)}
  \prod_{i=1}^{h-1}\left[\mathrm B(a_i,c_i)
                        \mathrm B(b_i,k_{i-1})\right]
  \mathbb E\,\Phi_h^{-h/2}.                                    \tag{3}
$$

## A finite beta mixture

Put $W_0=0$ and $W_i=1-\Phi_{i+1}=u_i(1-v_i(1-W_{i-1}))$.
After step $i$ it suffices to retain mixture weights of beta laws
$$
               \operatorname{Beta}(a_i+j,b_i+c_i),
                     \qquad j\ge0 .
$$
Start with index zero at step zero. From an old index $j$ set
$m=j+g_{i-1}$, abbreviate $a_i,b_i,c_i$ by $a,b,c$, and distribute
to new indices $t=0,\ldots,m$ with weights
$$
  \binom mt\frac{(c)_{m-t}(b)_t}{(c+b)_m}
          \frac{(a)_t(a+b+c)_m}{(a+b+c)_t(a+c)_m}.             \tag{4}
$$
A rising product $(x)_n$ starts at $x$ and has $n$ factors.

To prove this, the product of independent beta variables with
parameters $(p,q)$ and $(p+q,r)$ has parameters $(p,q+r)$,
as follows by multiplying moments. Since $b_{i-1}+c_{i-1}=
b_i+k_{i-1}$, the variable $X=1-v_i(1-W_{i-1})$ has parameters
$(a+c+m,b)$, using the definition of $\ell_i$. At $i=1$ this
follows directly from $X=1-v_1$. Begin instead with parameters
$(a+c,b)$ and tilt by $X^m$ divided by its expectation. Before
tilting, $W_i=u_i X$ has parameters $(a,b+c)$, and
$X=W_i+(1-W_i)Z$ for $Z$ independent of $W_i$ with parameters
$(c,b)$. This follows by the change of variables to
$(u_iX,(1-u_i)X,1-X)$, whose simplex density is proportional
to the powers $a-1,c-1,b-1$ of its three entries, respectively.
Expand $(Z+(1-Z)W_i)^m$, then take the $Z$ moments and normalize
each $W_i$ power. This gives precisely (4).

For $h>1$ a final component indexed by $j$ contributes
$$
  \frac{\mathrm B(b_{h-1}+c_{h-1}-h/2,a_{h-1}+j)}
       {\mathrm B(b_{h-1}+c_{h-1},a_{h-1}+j)}
$$
to the expectation in (3), weighted by its mixture probability.
The first parameter in the numerator is $3+d_{h-1}+d_h$.
For $h=1$ the expectation is one. Relative to the bare term all
gamma arguments shift by integers, proving rationality once (1)
is evaluated.

## Bare and terminal values

For just terminal power $m$ there are no slope assignments.
All mixture indices stay zero. For $h>1$ the law of $\Phi_h$
has beta parameters $(h/2+3+m,(h-1)/2)$. Taking its negative
moment in (3), the positive integral for all $h\ge1$ is
$$
 J_h(m)=
 \frac{2\Gamma(h/2)\Gamma(h+m)\Gamma(h+m+5/2)}
      {(2\sqrt\pi)^h\Gamma(h/2+3+m)\Gamma(h/2+5/2+m)}
   \prod_{i=1}^{h-1}
     \mathrm B(i/2,5/2)\mathrm B(h+m-i/2,3).
$$
At $m=0$ the ratio of the beta products for $h+1$ and $h$ is
$$
  \mathrm B(h/2,5/2)
  \frac{\mathrm B(h,3)\mathrm B(h+1/2,3)}{\mathrm B((h+1)/2,3)} .
$$
Thus $J_1(0)=1/2$ and
$$
 \frac{J_{h+1}(0)}{J_h(0)}
   =\frac{12}{(2h+1)(2h+2)(2h+3)(2h+4)}
$$
by the gamma recurrence. This proves (1) after the common
orientation is restored. Dividing the terminal expression by
the bare one gives
$$
 \frac{J_h(m)}{J_h(0)}=
 \frac{(h)_m(h+5/2)_m}{(h/2+3)_m(h/2+5/2)_m}
 \prod_{i=1}^{h-1}\frac{(h-i/2)_m}{(h+3-i/2)_m}
 =\prod_{j=1}^4\frac{((h+j)/2)_m}{((2h+j)/2)_m}.
$$
The last equality cancels the common half-step ranges.
These are the moments of the four independent factors stated
at the start. Moments determine this law by polynomial
approximation on the closed unit interval.

## Physical insertion and checks

For the three choices of fixed exterior side, take their part
of the marked recursion through sixth order. At four and six
the sums over just these choices are
$$
 D_4^{\rm fixed}(S_2)=\frac{34946581}{188795486880000},
 \qquad
 D_6^{\rm fixed}(1)=-\frac{1}{2330808480000}.
$$
At two they exhaust the marked disks. Thus with the
[known coefficients](low.md) and
[known two-vertex moments](marked.md#every-symmetric-polynomial-moment-at-two-interiors)
the part of $6A_6$ represented by these marks, including insertions,
is
$$
 \begin{aligned}
 D_6^{\rm fixed}(1)+A_2D_4^{\rm fixed}(S_2)
           + A_4 D_2(S_4)+A_2^2 D_2(S_{22})
  &=-\frac{48759652769}{839091052800000}
      +\frac{95822891}{16738231910400}\pi^2 .
 \end{aligned}
$$
This leaves 52 other marks at four and 1,425 at six. The three
six-vertex values lie within the 243-chain contribution bounded
in [the block formula](marked_blocks.md), so they must not be
added to that contribution a second time.

The [replay](fixed_marked.py) takes the row
$(l_0,m_0,\ldots,l_{h-1},m_{h-1},d_h)$ in this order and returns
the **positive** single-disk integral from (2). It uses (3)
relative to the bare value, (4), and integer rising products.
The [receipt](fixed_marked.json) contains 462, 715 and 2,380
moment tests through total degrees six, four and four at sizes
two, four and six. The full multinomial expansion of every tested
power of the sum of face areas integrates to the bare value.
All 462 two-vertex results agree with the independent
[two-vertex substitution](marked.py) after permutation and
multiplication by $-3$. The closed terminal law is checked through
power twelve at sizes one through fourteen.
A [single change of side](turn_marked.md) evaluates six more
marked disks at six. The [terminal moment formula](turn_terminal.md)
gives the joint span of the two families at each prescribed power.

~~~sh
python3 -B fixed_marked.py | cmp - fixed_marked.json
~~~
