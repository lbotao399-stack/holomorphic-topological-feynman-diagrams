# A filtered period ring for all bulk current words

The ring can be specified by a finite set of values of
**univariate $G$-functions at 1**, strictly inside their disks of
convergence. The degree of the denominator filtration and the
weight of a period realization have bounds independent of the
word length and, at fixed loop order, of the spacetime dimension.
The finite generators can be chosen to give equality for the
kernel span, even when some scalar periods never enter any kernel.

## 1. Statement

Use the local reduced bulk kernels of
[htk §2](../../../code/htk/CONVENTIONS.md) with rational balanced
sources and arbitrary finite words of original holomorphic currents.
This includes the [local limit at fixed Fourier momenta](../../../explore/circuit-general/bulk-fourier/README.md).
Finite heat cutoffs, heat multipliers in the action and defects
are outside this period statement. Let $R_{H,T,n}$ be the
$\mathbb Q$-span of the source coefficients at loop number $n$
as in [the period table](RING.md). Rational interpolation gives the
same span from values at rational sources.

Use the filtration $\mathcal G_s$ of
[Fischler and Rivoal, §1, p. 3](https://arxiv.org/abs/1606.00706).
In its rational part a power series $g(z)$ satisfies a nonzero
linear differential equation over $\mathbb Q(z)$, has positive
radius and, with $D_j=\operatorname{lcm}(1,\ldots,j)$, $D_0=1$,
satisfies
$$
 C^{j+1}D_{b j}^{\,s}[z^j]g\in\mathbb Z
 \qquad(j\ge0)
$$
for some positive integers $b,C$. This gives exponential growth
bounds on coefficients and their common denominators, as required
for a $G$-function. The levels add under products, by convolution
and the divisibility of the least common multiples.
Use the geometric weight of a period in the sense of
[Brown §7.4(1)](https://arxiv.org/abs/1512.06409), giving
$\mathbb Q(-1)$ weight two. We specify a relative cohomology
realization, which suffices for an upper bound.

**Theorem.** For $T=0$ and for $T=1$ with $n$ even, put
$$
 d=0\quad(n=0,1),\qquad
 d=\min\big((H+T)n-1,\ 3n-5\big)\quad(n\ge2).
$$
There is a terminating construction of a finite list of rational
series $g_1,\ldots,g_r\in\mathcal G_d$ with radius greater than
one such that
$$
\boxed{\begin{aligned}
 R_{H,T,n}&=\operatorname{span}_{\mathbb Q}\{g_1(1),\ldots,g_r(1)\},\\
 \mathbb Q[R_{H,T,n}]&=\mathbb Q[g_1(1),\ldots,g_r(1)],\\
 \operatorname{wt} g_i(1)&\le 2d,\qquad b=2n+1 .
\end{aligned}}
$$
The $b$ in the bound is the slope in the denominator condition.
Each generator has an explicit coefficient formula with a
rational truncation error. For $T\ge2$ at positive loop order,
and for $T=1$ at odd loop order, the kernels vanish. Trees are
rational. The same finite construction applied to $0\le j\le n$
gives the ring through order $n$. For products use the **sum**
of the bounds for the factors.

This gives an all-order answer by filtered special-function values.
It does not imply a reduction to multiple zeta values. In particular
it leaves the stronger MZV conjecture A4 and numerical independence
open. The [MZV result](RING.md) on graphs with a Fubini certificate
and the [elementary and zeta evaluations](../../../papers/I_circuits/sections/periods.tex)
on special families remain sharper there. No identification of
the denominator filtration with geometric weight is assumed.

## 2. Remove one core integration exactly

The [displacement representation §1](../../../explore/circuit-general/rational-pole-closure/displacement.md)
expresses each word as a rational linear combination of absolutely
convergent scalar periods $I_q(\Gamma;\alpha)$ with integer edge
powers $\alpha_e>0$ and $q$ integral or strictly half-integral.
Here $U$ is the sum of cotree monomials, $n$ its degree,
$\alpha$ has total $nq$, and the integrand in the chart with one
time fixed to one is $t^\alpha U^{-q}$ in logarithmic measure.
For the half-integral case retain the integer powers on the
edges. In particular we perform **only series reductions** at
this step. Collapsing a series path replaces its time by the sum
of the path times, adds its powers, and multiplies by the rational
Dirichlet integral
$$
 \frac{\prod_{e\in\mathrm{path}}(\alpha_e-1)!}
 {(\alpha_{\mathrm{path}}-1)!}.
$$
For $n\ge2$ the resulting multigraph has minimum degree three.
Indeed admissibility excludes bridges and cut vertices by adding
the proper-subgraph inequalities. Thus the number $m$ of its
edges satisfies $m\le3n-3$ by the degree sum and $m\le(H+T)n+1$.
For a polygon the whole integral is already Dirichlet.

At any pivot $e$ write $U=t_e A+B$ and fix a different edge time
to one. Both polynomials are nonzero. For $a=\alpha_e$, $b'=q-a$,
positivity and convergence force $a,b'>0$. Direct integration gives
$$
 \int_0^\infty t_e^{a-1}(t_e A+B)^{-q}\,dt_e
 =\frac{(a-1)!}{(b')_a}\,A^{-a}B^{-b'},\qquad
 (b')_a=\prod_{j=0}^{a-1}(b'+j).
$$
The beta factor is rational even at $T=1$ because $a$ is an
integer. There are now $m-2\le d$ integrations.

Order the remaining times increasingly, set the largest to one and
use the ratios $x_j$ of successive times, earlier over later.
One may use this chart separately on each sector since changing
the fixed time is unimodular in logarithmic differences and the
integrand is homogeneous of degree zero in that measure. The
exponent of $x_j$ in a cotree monomial is the number of selected
edges among the first $j$. Denote the minima for $A,B$ by
$u_j,v_j$. Each set of minima is attained simultaneously.
Indeed cotrees containing and avoiding the pivot give bases of
the contracted and deleted cographic matroids, respectively,
after omitting that edge. Scanning from largest time downwards,
adjoin an edge whenever independent. Every suffix contains a
basis of its restriction, so every complementary prefix has
minimal count.
After removing the two minimal monomials let the polynomials be
$P,Q$. Each has nonnegative integer coefficients, constant term
one and individual degrees at most $n$. In $l=m-2$ variables the
sector, apart from its rational factor, is
$$
 \int_{[0,1]^l}
 \prod_{j=1}^l x_j^{s_j-1} P(x)^{-a} Q(x)^{-b'}\,d^l x,
 \qquad
 s_j=\sum_{\substack{e\ \mathrm{in\ first}\ j\\
                      \mathrm{ordered\ edges}}}\alpha_e-a u_j-b'v_j .
$$
The two polynomials are bounded above and below by positive
constants here. Hence convergence is precisely $s_j>0$ for all
$j$. Each $2s_j$ is integral.

## 3. A rational series and its denominator bound

Take $L=P(1,\ldots,1)$ and $M\ge Q(1,\ldots,1)$ rational. For
half-integral $b'$ take $M$ a rational square. Write
$$
 V=1-P/L,\quad W=1-Q/M,\qquad
 0\le V,W\le\rho=1-1/\max(L,M)<1 .
$$
Omit the rational constant $L^{-a}M^{-b'}$ for the moment.
The series to evaluate at one is
$$
 g(z)=\int_{[0,1]^l}
 \prod_{j=1}^l x_j^{s_j-1}(1-zV)^{-a}(1-zW)^{-b'}\,d^l x .
$$
It is analytic for $|z|\rho<1$. Let $H_j(x)$ be the coefficient
of $z^j$ in the two last factors. Starting at $H_{-1}=0,H_0=1$,
logarithmic differentiation gives
$$
 (j+1)H_{j+1}=\big((j+a)V+(j+b')W\big)H_j
             -(j+q-1)VW H_{j-1}.
$$
For $H_j=\sum_{\substack{\nu\\\mathrm{monomials}}}h_{j,\nu}x^\nu$,
the coefficients are explicitly
$$
 \boxed{\displaystyle
 [z^j]g=\sum_{\substack{\nu\\\mathrm{monomials\ of}\ H_j}}
 h_{j,\nu}\prod_{i=1}^l\frac{2}{2s_i+2\nu_i}.}
$$
Let $D$ here be the least common multiple of the reduced numerators
of $L,M$. Then $D V,D W$ are integral polynomials.
The binomial series at exponent $1/2$ has coefficients
$4^{-j}\binom{2j}{j}$. Convolving with an integral power therefore
shows that $(4D)^j H_j$ is integral. Since $\nu_i\le n j$, a
common denominator through $j$ is
$$
 (4D)^j D_{2nj+\max_i(2s_i)}^{\,l}.
$$
For $l=0$ simply use one. For $j\ge\max_i 2s_i$ this has the
required index at most $(2n+1)j$. Absorb the finitely many earlier
denominators and the outside rational constants into $C$.
For completeness $D_{2k}$ divides $D_k\binom{2k}{k}$, since each
prime power in $(k,2k]$ supplies an extra prime to the binomial
coefficient. Iteration up to a power of two gives $D_j\le16^j$.
This proves the exponential bound without a prime asymptotic.

### Differential equation

Make the substitution $x_i=t_i/(1+t_i)$. With $r_i,r'_i$ the
individual degrees of $P,Q$, clear the denominators in
$1-z+zP/L$ and $1-z+zQ/M$ by the corresponding products of
$(1+t_i)^{r_i}$ and $(1+t_i)^{r'_i}$. Call the resulting
polynomials $A_z,B_z$. For $0<z<1$ all present coefficients
are positive. The prior measure becomes
$t_i^{s_i}(1+t_i)^{-s_i-1}\,dt_i/t_i$. Choose nonnegative
integers $k_i$ large enough that
$$
 h_i=2(s_i+1-a r_i-b'r'_i+k_i)\ge0 .
$$
The integrand in logarithmic measure is
$$
 t^s\prod_i(1+t_i)^{k_i}
 \left(A_z^{2a}B_z^{2b'}\prod_i(1+t_i)^{h_i}\right)^{-1/2}.
$$
All $h_i$ are integers. Expand only the numerator. Every resulting
term converges by positivity and has the same fractional parts
in its powers. The [finite reduction on the orthant](../../../papers/I_circuits/sections/effective.tex)
applies to the polynomial in parentheses over $\mathbb Q(z)$.
Here are the details for the parameter.

* Use **all** supported exponent columns, including nonvertices.
  For $0<z<1$ their convex hull is fixed. Logarithmic convergence
  puts each numerator exponent strictly inside half that hull.
  A $z$ derivative inserts a linear combination of support
  monomials and raises the pole by one, preserving interiority.
  Near each such $z$, the finite positive coefficient list gives
  a uniform relative bound justifying the differentiation.
* Multiply the coefficient of each distinct monomial by its
  generic height deformation $y^{w_v}$ as in the linked proof.
  In the triangular lowering argument the diagonal is now the
  nonzero original coefficient in $\mathbb Q(z)$. The finite
  boxes still span. Differentiation in $z$ therefore gives a
  dependence over $\mathbb Q(y,z)$ among finitely many derivatives
  of the deformed integral.
* Clear denominators and remove the largest common power of
  $y-1$ from the polynomial relation. The differentiated integrals
  are analytic at $y=1$ by the same positive bound. Setting $y=1$
  gives a nonzero equation for $g$ on $0<z<1$, hence also as a
  Taylor identity at zero. No nonsingularity of the original
  lowering matrix at $y=1$ is needed.

Thus $g\in\mathcal G_l$. This uses the definition of the
Fischler–Rivoal filtration without any conjecture on general
$G$-operators.

### Geometric weight

In the original sector set $x_i=w_i^2$. The volume numerator is
now $2^l\prod_i w_i^{2s_i-1}$ with nonnegative integral exponents.
Over the complement in affine $l$-space of
$P(w^2)Q(w^2)=0$, take the double cover $y^2=Q(w^2)$ if $b'$ is
strictly half-integral. Otherwise keep the complement itself.
Call this smooth variety $X$ and the inverse image of the faces
$w_i=0,1$ the divisor $D_{\rm face}$. The cover is étale here.
The positive cube has a lift using $y>0$, and the integrand is
a regular algebraic top form, with $Q^{-b'}=y^{-2b'}$ in the
cover case. Its pullback to each face is zero.

This is a period of $H^l(X,D_{\rm face})$. By Deligne's mixed
Hodge structure on algebraic cohomology, $H^j$ of a smooth
variety has weights at most $2j$. For the union of faces the
alternating intersections resolve its constant sheaf. Each
intersection is smooth, so $H^{l-1}(D_{\rm face})$ has weights
at most $2l-2$ by the corresponding spectral sequence.
The exact sequence
$$
 H^{l-1}(D_{\rm face})\longrightarrow H^l(X,D_{\rm face})
                 \longrightarrow H^l(X)
$$
gives weights at most $2l$. Zero-dimensional sectors are
algebraic with weight zero. This argument bounds the weight of
a realization of the actual number, without needing that the
graph hypersurface be mixed Tate.

## 4. Finite generators for the exact ring

The scalar family could give an overestimate of the ring.
Use instead the [equation for displacements, §§1–2](../../../explore/circuit-general/rational-pole-closure/displacement.md)
on the **original** graph. For clarity, with formal displacement
direction $Z$ and balanced formal sources $\lambda$, the tree
formula makes the displacement exponent $sP/U$ with $P$ supported
on the cotrees of $U$. Choose a common base pole $q_0$ for the
bare numerator. The series
$$
 J(s)=\sum_{\substack{m\ge0\\\mathrm{Taylor\ orders}}}
 (q_0)_m [s^m]\mathcal K_\Gamma(\lambda;sZ)\ s^m
$$
has denominator $(U-sP)^{q_0}$ under the integral.
The height argument above, now applied before integrating the
pivot, gives the computable equation of the linked proof
$$
 \sum_{\substack{j=0\\\mathrm{differential\ operator}}}^B
 s^j Q_j(s\partial_s)J(s)=0,\qquad Q_0\ne0 .
$$
Its coefficients are polynomial in the formal sources and
directions after clearing denominators. There are at most
$(|E|-1)!\operatorname{vol}(\operatorname{Newt}(U))$ exceptional
Taylor orders per graph, with volume in the chart with one time
fixed. Indeed the normalized volume counts the finite boxes and
bounds the degree of $Q_0$. Find these orders by taking the
nonnegative integer roots of the common divisor of the
coefficients of $Q_0(m)$ as a polynomial in $\lambda,Z$.

For each exceptional order retain **all rational-coordinate
monomial coefficients** in $\lambda,Z$ of $[s^m]J$. Each is a
rational multiple of an actual source and current coefficient
by Taylor expansion. Convert it, with its sign and all scalar
factors, to a single rational $G$-series by §§2–3 and addition.
These are the $g_i$ of the theorem. There are finitely many
labelled graphs since $|E|=(H+T)n+1$.

For a nonexceptional order $m$, take coefficients of $s^m$ in
the equation. Multiplication by the nonzero polynomial $Q_0(m)$
on the unknown coefficient polynomial is an **injective rational
matrix** between finite monomial spaces. Its target vector is
a rational linear combination of earlier coefficients. A rational
left inverse exists and is obtained by elimination. Thus division
in the formal source field introduces no new numerical constants,
even at a source where the leading coefficient vanishes. Inducting
on $m$ proves equality of the spans and hence of the generated
rings. Nothing here asserts that this finite list is minimal.

### One finite ambient space for all dimensions at fixed loop number

For each $n\ge2$ a single effectively determined finite set of
rational $G$-values spans an ambient space for **all** $H,T$
and all words. Indeed enumerate all connected bridgeless
loopless multigraphs with at most $3n-3$ edges, loop number $n$
and minimum degree three. Apply
[the finite rational reduction, §§1–4](../../../explore/circuit-general/rational-pole-closure/README.md)
on each graph with integral powers and pole of residue zero
or $1/2$, retaining only residues with $nq$ integral. This gives
a terminating list at the original unit coefficients. Apply
§§2–3 to each positive period from that list, with filtration
at most $3n-5$ and weight at most $6n-10$. The ambient space can
include scalar integrals that no kernel detects. The preceding
construction by formal sources gives equality for each fixed
$(H,T,n)$.

## 5. Certified truncation and the cost of a fixed core

For $c_j=[z^j]g$ the positive series gives
$$
 0\le (j+1)c_{j+1}\le\rho(j+q)c_j .
$$
To see this, distinguish one of the $j+1$ inserted factors,
then bound its $V$ or $W$ by $\rho$. The sum of the two
multipliers for a term of bidegree $(i,j-i)$ is
$(a+i)+(b'+j-i)=q+j$. This gives a geometric remainder whenever
$\rho(j+q)<j+1$ since $q>1$.

There is a faster rational certificate. Choose rational
$0\le r<1$ with $\rho\le4r/(1+r)^2$. For instance round
$\sqrt{\max(L,M)}$ **up** to a multiple of $1/256$, call the
result $u$ and take $r=(u-1)/(u+1)$. Evaluate instead
$$
 \widetilde g(z)=\frac{(1+r)^{2q}}{(1+rz)^{2q}}\,
 g\left(\frac{(1+r)^2z}{(1+rz)^2}\right),
 \qquad \widetilde g(1)=g(1).
$$
Each linear factor under the integral changes to
$1+(2r-(1+r)^2V)z+r^2z^2$ or the same with $W$. The coefficient
of $z$ lies in $[-2r,2r]$. The quadratic thus factors into two
linear factors with reciprocal-root moduli $r$. Binomial expansion
and integration give, for $r>0$,
$$
 \left|g(1)-\sum_{\substack{j=0\\\mathrm{Taylor\ orders}}}^k
 [z^j]\widetilde g\right|
 \le g(0)(1+r)^{2q}\left((1-r)^{-2q}
  -\sum_{\substack{j=0\\\mathrm{binomial\ series}}}^k
          \binom{2q+j-1}{j}r^j\right).
$$
For $r=0$ only the constant is needed. This estimate uses
rational arithmetic. In the substituted term of degree $i$, the
argument contributes another $(1+r)^{2i}z^i/(1+rz)^{2i}$. Thus
$$
 [z^j]\widetilde g =
 \sum_{\substack{0\le i\le j\\\mathrm{original\ Taylor\ orders}}}
 c_i(1+r)^{2q+2i}(-r)^{j-i}\binom{2q+i+j-1}{j-i}.
$$
The same denominator filtration applies.

At fixed core, $r$ is bounded away from one independently of
the powers. Choose any fixed rational $R>1$ with $rR<1$. The
right side is at most
$$
 g(0) R^{-k-1}\left(\frac{1+r}{1-rR}\right)^{2q}.
$$
The omitted rational prefactors have polynomial bit size in
$q$ by the factorial formula. Thus to certify absolute error
$2^{-p}$ it suffices to use a number of orders bounded by a
core-dependent constant times $1+p+q\log(2+q)$. For a rational
linear combination also include the bit sizes of its coefficients
and the logarithm of the number of terms. The raw polynomial
$H_j$ has at most $(nj+1)^l$ terms. Multiplication in its
two-step recurrence is by fixed-support polynomials. Its
rescaled integral coefficients have polynomial bit size by
the binomial expansion with absolute coefficients and the
denominator bound. This proves polynomial **bit** cost for a
fixed core in $q$ and $p$, with the powers counted by their
values. In particular the order is computable before producing
a single polynomial moment. [Full graph cost](cost.md).

### Exact checks

Run from the repository root with python-flint.

```sh
python subject/foundations/periods/check_g.py
```

[Implementation](../../../code/htk/g_period.py) ·
[replay](check_g.py) · [output](check_g.log).
For the three-edge banana at $q=3/2$, the beta factor is two.
Together the two ordered sectors contribute
$$
 4\int_0^1\frac{x^{-1/2}}{1+x}\,dx
 =8\int_0^1\frac{du}{1+u^2}=2\pi .
$$
The replay checks all 121 initial coefficients against
$4\cdot2^j/((2j+1)\binom{2j}{j})$, and 30 half-integral
cases against gamma evaluation with rational bounds for $\pi$.
At $K_4$, $q=2$, the 120 orders reduce to 30 sector types.
Through degree 19 the two bounds enclose the known
$6\zeta(3)$ in
$$
 \frac{7207617}{10^6}<I_2(K_4;\mathbf1)<\frac{7217066}{10^6}.
$$
The comparison uses the integral test for the tail of the
defining series of $\zeta(3)$. The four-spoke wheel test uses
a half-integral pole on a non-series-parallel graph and checks
the first two coefficients over all 5,040 orders.
