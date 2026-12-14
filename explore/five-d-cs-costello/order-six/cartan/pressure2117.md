# Two independent rank coefficients after all five pressure integrations

Use graph 2117 of the [shifted sixth-order column](shift.md),
core 64 with denominator 5760. Use two tests, indexed by $r=1,2$.
Fix both cycle-current rows at their values for $t_0=t_{17}=r$
and all other lengths one. Denote by $q_2,q_4$
the contributions per unit cycle-current volume to the $N^2,N^4$
coefficients. This means integrate the whole inner projective cone
in [pressure formula (4)](pressure.md) with its prefactor.

The following intervals hold for the positive quantity $-10^{20}q_2$.

| $r$ | $q_4/q_2$ | Strict lower bound | Strict upper bound |
|---:|---:|---:|---:|
| 1 | $19/144$ | 21782095942186 | 1582859723736917039235812832212 |
| 2 | $137/692$ | 21896982322365 | 79036699378702524894560641890608 |

Both densities change sign inside each cone. The resulting
functions of the currents are linearly independent, even modulo
sets of measure zero. The outer twelve-dimensional integral
remains open.

## Why the ratios differ

The triangle $0,7,8$ has oriented edge indices $0,17,-1$
where here $-1$ means edge of index 1 reversed. Whenever its
currents span two dimensions, its length ratios are fixed by the
two voltage equations on the triangle. The
[triangle reduction](star.md#proof-for-a-triangle-away-from-the-root)
shows that only the sum of the oriented velocities weighted by
these lengths can contribute.

There is also a direct check in [pressure coordinates](pressure.md).
Make the triangle the first cycle. Subtract its multiples from
the others so that the first metric row is orthogonal to the
remaining five. As the length ratios are fixed, this holds for
every length variation preserving currents. If the weighted
velocity sum vanishes then $Sv$ in the notation below also
satisfies the two triangle voltage equations. Thus its metric
is block diagonal in the very same basis. Every determinant
term in the Gaussian cofactor then uses the first Gaussian
variable exactly once, independently of the other five. Its
expectation vanishes.

For those currents giving $t_0=t_{17}=r t_1$, the two weighted
sums read directly from the velocity rows divided by $t_1$ are
$$
 768(260r+172)(2,1),\qquad 768(80r-23)(2,1).
$$
This proves $(260r+172)q_4=(80r-23)q_2$ for every such positive
ratio where the pressure integral exists. In the two tests we
also check the corresponding identity between the full
pressure polynomials.

## Linear pressure chart

Write $C$ for the six cycle rows of the graph, $F$ for the two
particular flows in [the frame construction](soft.py). The
diagonal test-length matrix is $T$. The
currents are $I=F(TC^{\mathsf T}(CTC^{\mathsf T})^{-1}C-1)$
where $1$ denotes the identity. Stack the two matrices
$C\operatorname{diag}(I^j)$ vertically to make $B$. Take the
lengths with zero-based indices $2,4,5,10,13,17$ as coordinates
$u=(a,b,c,d,e,f)$. The corresponding six selector rows make a
matrix $E$. Exact inversion gives
$$
 K=\binom EB,\qquad \det K=\left(\frac{224939}{7912273686016},\frac{38149891}{1218719480020992}\right)_{r},
 \qquad [L,S]=K^{-1}.
$$
Here the pair denotes the two values in test order.
Each row of $L$ is nonnegative with a positive sum. Thus $t=Lu>0$ if
$u>0$ and conversely by $EL=1$. This is the full chamber.

Let $G(t)=C\operatorname{diag}(t)C^{\mathsf T}$ and for the
chosen rank velocity $w$ stack $C\operatorname{diag}(t)w^j$
to make $v$. Use the following integer matrices for test one
$$
 M=8008 G(Lu),\quad T_0=1001 G(Sv),\quad
 T_i=\partial_{u_i} M\quad(1\le i\le5)
$$
where $u_0=a$. Put $D=\det M$. For a centred Gaussian $g$ of
covariance $\operatorname{adj}(M)$ form
$$
 P=\frac1a\,\mathbb E\det[T_0g,T_1g,\ldots,T_5g].
$$
The [Gaussian cofactor proof](pressure.md#a-gaussian-cofactor)
works in this frame with columns $G(\partial_{u_i}Lu)g$.
The argument omitting the radial coordinate uses only $BL=0$,
$BS=1$ and $t=Lu$. In particular no Hessian symmetry in these
new coordinates is required. The $a$-division is exact. In the
determinant expectation the three covariance factors scale by
$8008^{15}$ together and the six columns by $1001\cdot8008^5$.
Thus on the section $f=1$ the integral is
$$
 q=\frac{8}{48\cdot5760\pi^3}
         \int_{(0,\infty)^5}\frac{P}{D^{7/2}}\,da\,db\,dc\,dd\,de
$$
since $8008^{21}/(1001\cdot8008^{20})=8$.

## Polynomial certificate

Write $D=10467949144260608 f H$. All 171 coefficients of $H$ are
positive. It has degree five and degree four in $e$.
Set $s=17a+22e+13f$, $t'=17c+22e+13f$ and
$$
 \begin{aligned}
 A&=(3e+f)s(s+102d)t'(t'+102b)
   \big(2533(a+c)+2295(b+d)+484e+1850f\big),\\
 R&=447(a+c)+405(b+d)-132e+254f.
 \end{aligned}
$$
The exact expansion gives $144P_4=19P_2$ and
$$
 P_2=-m f^3 A R H,\qquad
 m=2171085561978219738756710871438662162281598084770248523815840116637696.
$$
In particular $R$ takes both signs as $e$ varies. For fixed positive
$a,b,c,d,f$, $e^2 A H^{-5/2}$ vanishes at zero and infinity,
with degree $2+6-4\cdot5/2=-2$ at infinity. Subtract
$100\partial_e(e^2 A H^{-5/2})$ from $A R H^{-5/2}$.
The numerator after clearing $H^{7/2}$ is
$$
 Z=A R H+50e(-4A H-2e H\partial_e A+5e A\partial_e H).
$$
All 4,043 nonzero coefficients are **positive**, the least
being $82736391956069800$. Hence the integral for $-q_2$ uses
the positive numerator $V=m f^3 Z$ in place of $P_2$.

For test two replace $8008,1001$ by $215384,26923$ so their ratio
is unchanged. Replace $10467949144260608$ in $D$ by
$327112651025160332214272$. The corresponding factors are
$$
\begin{aligned}
 s&=29a+38e+21f, &t'&=29c+38e+21f,\\
 A&=(5e+2f)s(s+203d)t'(t'+203b)
       \big(8381(a+c)+7772(b+d)+1444e+3930f\big),\\
 R&=1445(a+c)+1340(b+d)-380e+426f.
\end{aligned}
$$
The positive constant $m$ in the equality $P_2=-m f^3 A R H$ is
$$
270992439910372932407705969204411157162376087433056447778532175753971922172789953105493193916416.
$$
Here $692P_4=137P_2$. Use 300 times the derivative instead of
100, thus replacing 50 by 150 in $Z$. The same degrees hold and
the least of the 4,043 nonzero coefficients of $Z$ is now
$8792750141974144080$.

## Boundary and magnitude checks

For every proper nonempty set $J$ of the six coordinates write
$h_J$ for the smallest degree in $J$ in the denominator $D$.
Write $k_J$ for the smallest degree in $J$ over the two numerators
$P_2,V$ together. The least of $g_J=2(k_J+|J|)-7h_J$ is one.
The [ordered sectors](pressure.md) therefore give absolute
convergence before and after the integration by parts.

For clarity put $V=\sum_\nu v_\nu u^\nu$, $D_1=D(1,\ldots,1)$.
On $f=1$ and $a,b,c,d,e\in(0,1)$ the integral of $V/D^{7/2}$
exceeds
$$
 \frac{1}{D_1^3(1+\lfloor\sqrt{D_1}\rfloor)}
 \sum_\nu\frac{v_\nu}{\prod_{i=0}^4(\nu_i+1)} .
$$
For the upper bound let $J$ run over the five proper suffixes
of each ordering. Select the unique monomial in $D$ having
degrees $h_J$ for all these suffixes and call its coefficient
$d_*$. Each of the 720 sectors contributes at most
$$
   \frac{32\sum_\nu v_\nu}{d_*^3\lfloor\sqrt{d_*}\rfloor\prod_J g_J}.
$$
The script checks the monomial exists for each order and uses
alternating series for $4(\arctan(1/2)+\arctan(1/3))$ to bound
the normalization. Wick pairs are evaluated as alternating
two-row minors. At each test three comparisons use the Gaussian
cubature of [the general pressure implementation](pressure.py)
at $u=(1,1,1,1,1,1),(1,2,3,5,8,13),(2,3,1,4,99,1)$.

## Independence on open sets

For $K$ to stay invertible and the positive entries of $L$
to stay positive, it suffices that the cycle currents vary in a
small ball. All the zeros of $L$ are structural. The six
selector rows already give the identity. For any other entry
$L_{ij}$ use Cramer's rule on the twelve nonselected columns of
$B$, replacing column $i$ by the selected column for coordinate
$j$, up to sign. Split the determinant by its first six rows.
A summand requires two complementary six-column bases of $C$.
Among the 72 entries the [replay](pressure2117.py) finds
32 with no such splitting, and the other 40 have 64 splittings
each and are positive at both tests. Thus the same orthant
parametrizes the pressure cone on two open neighborhoods.

The determinant monomial support is locally constant by the
sum of squares of minors for $C\operatorname{diag}(Lu)C^{\mathsf T}$.
Indeed each length is a nonnegative linear form of fixed support.
The coefficients of each numerator vary analytically with the
currents by inversion of $K$ and the Gaussian polynomial formula.
Any monomial violating the strict suffix criterion of
[the sector estimate](pressure.md) has zero coefficient almost
everywhere in either neighborhood, by absolute convergence of
the full integral and the distinct exponent vectors in each
ordered sector. It has zero coefficient throughout by continuity.
Every remaining monomial has a locally uniform integrable bound
by the same sector estimate. This proves continuity of the
pressure integrals by dominated convergence.

In fact these functions are real analytic locally. Complexify
the independent cycle currents on a sufficiently small ball.
Each denominator coefficient remains within half its positive
real value at the center, in relative modulus. Thus the sum is
in the right half-plane and its inverse power has the same
integrable bound up to a constant. Integration of the finite
sum of holomorphic terms preserves holomorphy. Finally the
two pairs $(q_2,q_4)$ have nonzero determinant by the table,
and this persists on the product of two open sets.

~~~sh
python3 -B pressure2117.py /tmp/shifted.jsonl | cmp - pressure2117.json
~~~
