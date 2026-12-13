# All 44 single-arm contacts at order six

The [independent replay](2026-12-13-single-arm.py) agrees with
[the single-arm calculation](../../explore/five-d-cs-costello/order-six/six-core/single.md)
on the 44 original graphs, all 1,056 ordered assignments and all
eight coefficients in the physical sum. Graph 54 integrates to the
zero polynomial. The [receipt](2026-12-13-single-arm.json) includes
the two orientation signs and an additional original density per graph.

| Ordinary tails | Graphs | Shared core expansions | Time monomials | Distinct labelled powers summed per expansion |
|---|---:|---:|---:|---:|
| Common chain | 6 | 3 | 9,285 | 4,341 |
| Distinct edges | 38 | 19 | 641,925 | 66,860 |
| Total | 44 | 22 | 651,210 | 71,201 |

The replay takes the two integer exterior polynomials from
[the common-chain routine](../../explore/five-d-cs-costello/order-six/six-core/single_base.py)
and [the separate-chain routine](../../explore/five-d-cs-costello/order-six/six-core/single_mixed_base.py).
Their derivation and rational point checks are distinct from the
checks of every moment and final coefficient. The exterior polynomials
themselves are shared inputs.

## Original signs and forms

I checked the two-layer contraction, including the term with $dz/z$
in the mixed Pfaffian entry. Its time complement has five elements.
The crossing of $dz$ through those five elements contributes a minus
sign and expansion on the remaining first chord gives the alternating
position sign. On the common chain the two tail differentials have
Jacobian $-c$, cancelling the first chord's Laplace sign.
On distinct chains the two shuffles grouping the remaining three
chords and their matching columns are both odd. The first chord's
minus sign therefore survives.

For a separate check, order the original 19 segments along the census
chains. Write $B$ for their incidence matrix with rows tail minus head
and vertex 13 deleted. Scan the segments in order, keeping rows that
increase rank, to obtain a tree. Set each chord in turn to unit flow
and solve for the tree entries of the six cycle rows of $C$. Reverse
one cycle if necessary so that $\det[B^{\mathsf T};C]>0$, where the
brackets stack the two matrices. Form
$$
 G=C\operatorname{diag}(t)C^{\mathsf T},\quad
 U=\det G,\quad W=C^{\mathsf T}G^{-1}C.
$$
The original currents are the grounded solution
$$
 y=\operatorname{diag}(1/t)B
 (B^{\mathsf T}\operatorname{diag}(1/t)B)^{-1}p ,
$$
where $p$ has ten zero rows followed by the three non-root sources.
The complementary holomorphic minor has entries
$\Psi_{(a,r),i}=C_{ri}y_i^a$, ordered by holomorphic index first.

Omit slot $j$ starting at zero. For every six-element subset $I$ of
the remaining slots let $J$ be the ordered complement among those
slots. Write $\epsilon(I,J)$ for the sign of the shuffle. The original
signed density coefficient, with only $1/\sqrt U$ still to multiply, is
$$
 \frac{(-1)^{j+1}}{8t_j U^2}
 \sum_{I}\epsilon(I,J)\det C_I\,\det\Psi_J
 \sum_{\text{pairings of }I}\prod_{\{a,b\}}W_{ab}.
$$
Indeed the cycle determinant alternates the six metric columns. For
each pairing, its alternating sign is cancelled by the permutation of
the six differentials. The three metric factors $-1/2$ give $-1/8$.
This evaluates all 15 pairings directly, without pivoting the
holomorphic forms. I checked the metric determinant separately using
the grounded Laplacian.

I differentiated all segment lengths in the 19 ordered parameters,
replacing the first column by the radial vector on $T_0=1$. The
determinant has absolute value equal to the positive chart Jacobian.
The cycle determinant uses the two first-path entries followed by the
four terminal chord entries. This gives both orientation signs.
I evaluated the direct minors on four points per graph with facets
$2,5,8,11$ omitted in succession. All 176 values agree, including
four zero evaluations. The fourth point is nonzero on every graph.
The signs are constant throughout each positive chart since both
changes of variables have nonvanishing determinant there.

## Local integration

With the notation of the single-arm calculation, the two clock
integrals, after removing $\pi$, give $(2/5)(3/8)$ or
$(2/5)(-1/8)$ for unsplit or split paths. The factor
$(m-n)^2/z$ leaves $(m-n)/(x_1x_2)$, so the lead densities retain
$1$ and $x_2^{1/2}$ respectively. I expand the local polynomial before
integrating. For a label $a,b,k$ on a common chain it is
$$
 (m-n)c z^a f^b(zg-yf)^k .
$$
On separate chains the additional tail powers $i,j$ give
$$
 (m-n)z^a c^b(zd-yc)^k r^i s^j .
$$
The two lead triangles have respective moments on powers $A,B$
$$
 \frac{A!B!}{(A+B+2)!},\qquad
 \frac{\Gamma(A+3/2)B!}{\Gamma(A+B+7/2)}.
$$
For the ordered pair of tails the moment is
$1/((B+1)(A+B+2))$, and for independent tails it is
$1/((B+1)(A+1))$. These finite expansions integrate every term
absolutely. I applied the extra resistance powers $(1,2)$ or $(1,1,1)$
and evaluated each distinct labelled tuple directly, before taking
any orbit sums.

## Independent odd-dimensional integral

I use the [position-space change of variables](../../explore/circuit-general/three-point-periods/README.md)
through the positive star integral. On $K_{3,3}$ the three stars
have exponents $\beta=q-\alpha$. In the dual prism the two stars and
three matched terminal edges have exponents $\beta=\alpha$. Each
position edge includes its gamma factor. In the projective measure
$q=13/2$ and $\sum\alpha=26$.

For a star let $a_i$ be the opposite distances,
$\nu_i=\sum\beta-\beta_i-q$, $b=2q-\sum\beta$ and
$L=\sum_i 1/s_i$. Its integral is
$$
 \int L^{-b}\prod_i s_i^{\nu_i-1}e^{-a_i^2s_i}\,ds_i .
$$
Put $r=\max(0,\lceil-b\rceil)$ and expand $L^r L^{-b-r}$ by the
multinomial formula. This lowers each $\nu_i$ by the corresponding
integer with positive coefficients. For $b+r=0$ the integrals are
ordinary gamma factors. Otherwise introduce a variable $v$ with
weight $2^{1-2(b+r)}v^{2(b+r)-1}/\Gamma(b+r)$ and exponential
$e^{-v^2 L/4}$. For each of the three factors one now needs
$$
 G_\nu=\int_0^\infty s^{\nu-1}e^{-a^2 s-v^2/(4s)}\,ds .
$$
The Gaussian integral, differentiation and reciprocal substitution give
$$
 G_{1/2}=\frac{\sqrt\pi}{a}e^{-av},\qquad
 G_{\nu+1}=-\frac{\partial_a G_\nu}{2a},\qquad
 G_{-\nu}=(2a/v)^{2\nu}G_\nu .
$$
All needed orders are half-odd integers. These rules give positive
Laurent polynomials times the common exponential. Integration in $v$
then gives ordinary gamma factors divided by powers of the perimeter.
The replay checks positive gamma arguments throughout. This treatment
of $b<0$ avoids a position Laplacian.

Normalize the perimeter to two with side lengths $X,Y,Z\in(0,1)$
and $X+Y+Z=2$. Take $h=q-3/2$. The position angular measure and
homogeneity leave moments of
$$
 X^aY^bZ^c(1-X)^h(1-Y)^h(1-Z)^h\,dX\,dY.
$$
Here $a,b,c$ are the Laurent powers of the three sides plus one,
after substituting two for the perimeter. The remaining common factor
is $2^{2+2h}\pi^2/((\Gamma(q)/\sqrt\pi)\Gamma(q-1/2))$, with each
star's powers of $\sqrt\pi$ already included. At $X=0$ the inner
interval has length $X$ and the two small complementary factors
supply $X^{2h}$. The three convergence conditions are therefore
$\min(a,b,c)\ge-2h-1$, verified before any cancellations.

If all powers are negative, multiply by $(X+Y+Z)/2$ recursively
until some power is nonnegative. Make it $c$ by relabelling and
expand $Z^c=((1-X)+(1-Y))^c$. With $x=X,\ v=1-Y$, each term now has
the form
$$
 \int_0^1 x^a(1-x)^p\int_0^x v^r(x-v)^h(1-v)^b\,dv\,dx,
 \qquad p,r\ge h.
$$
In the inner integral expand $v^r=(1-(1-v))^r$ and
$(x-v)^h=((1-v)-(1-x))^h$. After integration all powers of
$1-x$ are nonnegative. The smallest possible one coming from the
upper endpoint is $p+b+h+1\ge0$. Thus only a single lower cutoff
$x\ge\delta$ is needed during the final polynomial expansion.

Write $H_j=\sum_{i=1}^j1/i$, with $H_0=0$. The constant part as
$\delta$ tends to zero of $\int_\delta^1 x^n\,dx$ is $1/(n+1)$ for
$n\ne-1$ and zero otherwise. For the logarithmic integral the answer is
$$
 \operatorname{CT}\int_\delta^1 x^n\log(1-x)\,dx=
 \begin{cases}
 -H_{n+1}/(n+1)& n\ge0,\\
 -\pi^2/6 & n=-1,\\
 H_{k-1}/k-1/k^2 & n=-1-k,\quad k\ge1 .
 \end{cases}
$$
The last line follows by summing $-1/(j(j-k))$ over $j\ge1$ except
$j=k$, which supplies only a cutoff logarithm. The original moment
is convergent, so this common-cutoff constant is its integral.
The same evaluator reproduces all 5,723 archived primitive scalar
controls at $q=7/2,9/2,11/2$.

## Physical sum and assessment

The two scalar channels are $\pi^2,\pi^4$ and the clock contributes
another $\pi$. I recover all 324 nonzero rational source coefficients
and substitute the homogeneous determinants even for dependent input
pairs. Direct matrix multiplication of the original defining-trace
words, with alternating assignments and the original symmetry divisors,
gives the following [physical sum](../../explore/five-d-cs-costello/order-six/six-core/assembly.json)
before division by 64 and after removing the common heat factor and
$\pi^3$.

| Power of $N$ | Constant | Coefficient of $\pi^2$ |
|---:|---:|---:|
| 0 | $-3722822311/68762925000$ | $34446497/6286896000$ |
| 2 | $-2232509958859/4950930600000$ | $27574212427/603542016000$ |
| 4 | $5222069356583/178233501600000$ | $-64567046461/21727512576000$ |
| 6 | $-23130798209/59411167200000$ | $103700911/2633637888000$ |

I support a B2 increment of $1/32$ for the complete finite physical
single-arm class, covering the 164 post-exchange requests. This excludes
the earlier tetrahedral and ladder contacts, exchange identity, scalar
span theorem, inserted currents and [two-arm class](2026-12-13-two-arm.md).
The full sixth-order coefficient remains open.

Run from the repository root with the project dependencies and python-flint.

~~~sh
python -B notes/reviews/2026-12-13-single-arm.py > /tmp/single-arm-check.json
cmp /tmp/single-arm-check.json notes/reviews/2026-12-13-single-arm.json
~~~
