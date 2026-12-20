# Individual lower heat marks of the two-loop \(T=1\) theta kernels

Baseline: a2a2f09724735498075b8050a9ec0b02d33f87c7.
This refines the already known **summed** undecorated theta kernel.
An individual mark means the lower radial face with its prescribed
orientation sign, not a separately invariant physical operator.
The results below fix a positive ratio of independent lower heat
cutoffs and evaluate the local coefficient. They do not assert
a complete position-space extension or treat current decorations.

## All positive cutoff ratios

Let \(H\ge0\), let the theta path lengths be
\(\ell_1,\ell_2,\ell_3\le H+1\) with sum \(2H+3\), and let
\(e_{kj}>0\) be the lower cutoff ratio on its edge \(j\) of
path \(k\). Use lower times \(t_{kj}\ge\varepsilon e_{kj}\),
then \(\varepsilon\downarrow0\). The unmarked coefficient in the
notation of the [summed theta evaluation](../../anomaly2/ANOMALY2.md#h-kernels--thmthetat1-kappa0)
is an external-source polynomial times one universal signed scalar.
The contribution assigned to the lower heat mark \(kj\) is the
summed coefficient multiplied by
\[
 \mathbb P\left[
 \frac{s_{kj}}{\gamma_k e_{kj}}
 \le \frac{s_{ih}}{\gamma_i e_{ih}}\quad\hbox{for every }(i,h)
 \right].
 \tag{1}
\]
Here \(\gamma\) is a Dirichlet random variable with parameters
\(\alpha_i=H+\tfrac32-\ell_i\); independently, each path fraction
\(s_i=(s_{i1},\ldots,s_{i\ell_i})\) is uniform on its simplex.
For length one its unique fraction equals one.

Indeed the \(T=1\) theta density at zero topological momentum is
a source polynomial times
\(\prod_i\gamma_i^{\alpha_i-1}d\gamma_1d\gamma_2\prod_i ds_i\).
The signed source factor does not depend on the path fractions.
The \(\gamma_i\)'s are the normalized inverse path lengths:
\(t_{ij}=\mathcal R\,s_{ij}/\gamma_i\) for a common radial factor
\(\mathcal R\). The lower radial boundary is selected along each ray
by the edge with maximal \(e_{ij}/t_{ij}\), equivalently the edge
in (1). This is the same orientation as the [lower heat-box
identity](cutoffs.md); the signed pullback on each face keeps the
common projective orientation. Ties have zero measure, and at any
fixed positive upper cutoffs every interior ray eventually occurs.
The local-limit dominating bound in that reference applies to
every subdomain selected by a mark. Fixed topological Fourier
momenta leave the same local coefficient: no mean term survives
the radial limit, and restriction to a marked region is bounded
multiplication by its indicator. The marks partition all rays, so
their fractions sum to one, without changing any overall field
or orientation normalization.

For a scalar integral formula rather than a probability experiment,
fix \(\gamma\), put \(e=e_{kj}\),
\(E_i=\sum_h e_{ih}\), and denote by \(u=s_{kj}\) the selected
fraction. The conditional probability in (1) is
\[
 \begin{cases}
 \displaystyle\prod_{i\ne k}\left(1-\frac{\gamma_i E_i}{\gamma_k e}\right)_+^{\ell_i-1},
       &\ell_k=1,\\[6pt]
 \displaystyle(\ell_k-1)\int_0^1
 \left(1-\frac{E_k}{e}u\right)_+^{\ell_k-2}
 \prod_{i\ne k}\left(1-\frac{\gamma_i E_i}{\gamma_k e}u\right)_+^{\ell_i-1}\,du,
       &\ell_k\ge2 .
 \end{cases}
 \tag{2}
\]
For exponent zero this notation means the indicator of a nonnegative
argument. Nonzero powers are the usual truncated powers. To derive
(2), the marginal density of \(u\) on a simplex of length \(\ell_k\)
is \((\ell_k-1)(1-u)^{\ell_k-2}\). Each other path's fractions are
required to exceed the listed minima individually, which leaves
a translated simplex with volume ratio given by a power of its
remaining mass. On the selected path one first fixes \(u\), then
uses the same volume calculation on the remaining fractions; the
denominator \((1-u)^{\ell_k-2}\) cancels the marginal factor.
Thus the one-dimensional integral is an ordinary polynomial
integral with upper limit the smallest reciprocal rate. The final
Dirichlet integration is over a two-dimensional simplex.

## Equal cutoffs: two closed forms

For \(\Theta_{1,H+1,H+1}\) and equal lower cutoffs, let \(p_H\) be the
fraction on the single central edge. With
\(u=\sqrt{\gamma_2/\gamma_1},v=\sqrt{\gamma_3/\gamma_1}\), (2) gives
\[
 p_H=\frac{4H+2}{\pi}
 \int_{[0,1/\sqrt{H+1}]^2}
 \frac{(1-(H+1)u^2)^H(1-(H+1)v^2)^H}
      {(1+u^2+v^2)^{H+3/2}}\,du\,dv .
 \tag{3}
\]
The source-independent outer share is \((1-p_H)/(2H+2)\) per edge:
conditionally on conductances each path simplex is exchangeable
across its edges, and the two long paths are symmetric in the
normalized density. This does not require the external-source
polynomial itself to be permutation invariant.

The closed values in the first two mixed dimensions are
\[
 \boxed{\displaystyle
 p_1=\frac{4}{\pi}\!\left(7\arcsin\frac1{\sqrt3}+\sqrt2\right)-7
 =0.2862043607427\ldots,\qquad
 p_2=216-\frac{864\arcsin(\sqrt6/4)+28\sqrt{15}}{\pi}
 =0.2273803787879\ldots .}
 \tag{4}
\]
In particular the central heat mark of the \((2,1)\) topology
\(\Theta_{133}\) is its nonzero total local coefficient times
\(p_2\), not one seventh of that coefficient. This applies to the
undecorated topology used in the two-loop 5d Chern–Simons anomaly.
It should not be confused with the full gauge-theory sum over
different topologies, external slots, and Wick factors.

Here is an elementary reduction of (3) independent of the numerical
check. By symmetry take polar angle \(0\le\theta\le\pi/4\) and double.
Put \(D=H+1\), \(a=\sin^2\theta\cos^2\theta\) and \(s=\sqrt{1+r^2}\).
The radial primitive is a primitive of
\[
 s^{-2H-2}
 \big[1-D(s^2-1)+D^2a(s^2-1)^2\big]^H .
 \tag{5}
\]
Its endpoints are \(1\) and \(\sqrt{1+(D\cos^2\theta)^{-1}}\).
For the upper angular integral put
\(\sin\theta=\sqrt{(D+1)/D}\sin\phi\).
Then \(d\theta=s\,d\phi\), and the upper limit of \(\phi\) is
\(\arcsin\sqrt{D/(2(D+1))}\).
For \(H=1\) the upper angular integrand becomes
\((2/3)(2+30\sin^2\phi-36\sin^4\phi)\); its integral is
\((7\arcsin(1/\sqrt3)+\sqrt2)/3\).
At the lower radial endpoint the angular integral is \(7\pi/12\).
For \(H=2\), writing \(z=\sin^2\phi\), the upper angular integrand is
\(-8(4096z^4-6656z^3+2048z^2+528z+9)/15\); its integral is
\(-[216\arcsin(\sqrt6/4)+7\sqrt{15}]/5\).
At the lower endpoint the angular integrand in \(\theta\)
is \(-(3456a^2+912a+21)/5\), with integral \(-54\pi/5\).
Subtract, double, and multiply by \((4H+2)/\pi\).

## Closed form at all holomorphic dimensions

For every \(H\ge0\) the central percentage in (3) belongs to
\[
 p_H=A_H+\frac{B_H\phi_H+C_H\sqrt{D(D+2)}}{\pi},
 \qquad \phi_H=\arcsin\sqrt{\frac{D}{2(D+1)}},\quad D=H+1,
 \qquad A_H,B_H,C_H\in\mathbb Q .
 \tag{6}
\]
Here is a finite exact algorithm for the rationals. If \(c_r(a)\)
is the coefficient of \(w^r\) in
\([1-D(w-1)+D^2a(w-1)^2]^H\), use
\(\sum_r c_r(a)s^{2r-2H-1}/(2r-2H-1)\) for the radial primitive.
At \(s=1\) it is a polynomial in \(a\); each monomial integrates as
\[
 \int_0^{\pi/4}(\sin^2\theta\cos^2\theta)^j\,d\theta
 =\frac{\pi}{4\cdot16^j}\binom{2j}{j}.
\]
At the upper endpoint set \(X=\sin^2\theta=(D+1)\sin^2\phi/D\).
Then \(a=X(1-X)\),
\(s^2=((D+1)/D-X)/(1-X)\), and \(d\theta=s\,d\phi\).
The upper angular integrand is
\(\sum_r c_r(a)(s^2)^{r-H}/(2r-2H-1)\), a polynomial
in \(X\) of degree at most \(2H\).
In fact \(c_r(a)\) is divisible by \(a^{r-H}\) for \(r>H\),
because powers \(w^2\) can only come with \(a\).
For \(r<H\) it is divisible by
\((D+1+D^2a)^{H-r}\), since any term of degree \(r\) in \(w\)
uses at least \(H-r\) constant factors from the \(H\) quadratics.
Now \(D+1+D^2a=D^2((D+1)/D-X)(X+1/D)\); these two
divisibilities cancel all apparent poles in \(s^2\).
This proves the claimed polynomial bound term by term.
Expand the resulting polynomial in \(\sin^2\phi\) into cosines of
even multiples of \(\phi\). The integral has a rational multiple
of \(\phi_H\) and a rational multiple of
\(\sin(2\phi_H)=\sqrt{D(D+2)}/(D+1)\), since
\(\cos(2\phi_H)=1/(D+1)\).
Subtract the lower endpoint and multiply by twice the prefactor
in (3) to obtain the three rationals. This is a closed form at all
\(H\), not a bound asserting that \(C_H\) never vanishes.

### Arbitrary positive central ratios

The same polynomial calculation applies when the two long paths
have unequal sums of lower cutoff ratios. Set
\(B=\sum_j e_{2j}/e_{11}\), \(C=\sum_j e_{3j}/e_{11}\) for
\(\Theta_{1,H+1,H+1}\). In (3) replace the rectangle by
\(0\le u\le B^{-1/2},\,0\le v\le C^{-1/2}\) and the numerator
by \((1-Bu^2)^H(1-Cv^2)^H\). In polar variables the two radial
bounds meet at \(\theta_*=\arctan\sqrt{B/C}\).
Treat \(0\le\theta\le\theta_*\) first, then swap \(B,C\)
and reflect the other sector. In the first sector, with
\(X=\sin^2\theta\), grade the radial polynomial
\[
 [(1-B(1-X)(w-1))(1-CX(w-1))]^H
\]
by powers \(w^r\). In the upper angular integrand
\(s^2=(1+1/B-X)/(1-X)\) and
\(d\theta=s\,d\phi\), with \(X=(1+1/B)\sin^2\phi\).
For \(r>H\) the coefficient uses at least \(r-H\) powers
of the first linear term in \(w\), hence contains
\((1-X)^{r-H}\). For \(r<H\) it uses at least \(H-r\) constant
factors of that first term, hence contains
\((1+B(1-X))^{H-r}\). Thus the upper angular integrand is again
a polynomial of degree at most \(2H\), now evaluated up to
\(\phi=\arcsin[B/\sqrt{(B+C)(B+1)}]\).
For the other sector use the same endpoint with \(B,C\) exchanged.
The two lower angular integrals combine to a polynomial integral
over \(0\le\theta\le\pi/2\), hence a rational multiple of \(\pi\)
for rational ratios. This gives a closed form for every rational
positive central profile using two angles and algebraic endpoint
terms, without any further master periods. This does **not** give
an elementary formula for arbitrary noncentral marks of all theta
topologies; those have the Dirichlet formula (2).

## A period consequence

The three real numbers \(1,p_1,p_2\) are linearly independent over
\(\mathbb Q\). Suppose otherwise and clear denominators in a relation
among them, then multiply by \(\pi\).
Using (4), rearrange the identity so that the real algebraic
summand \(4r_1\sqrt2-28r_2\sqrt{15}\) is isolated, with \(r_1,r_2\)
integers. Exponentiating \(i\) times that identity would make
\(\exp(i(4r_1\sqrt2-28r_2\sqrt{15}))\) a product of integer powers
of \(-1\) and of the algebraic numbers
\(e^{i\arcsin(1/\sqrt3)}\), \(e^{i\arcsin(\sqrt6/4)}\).
The Hermite–Lindemann theorem forces the algebraic exponent to
vanish. The two radicals are rationally independent, so
\(r_1=r_2=0\); the remaining rational coefficient is zero.
More generally the exact replay gives nonzero (C_H) for
\(H=1,\ldots,8\), and the respective square-free radical parts
are \(2,15,6,35,3,7,5,11\). The same argument shows that
\(1,p_1,\ldots,p_8\) are rationally independent: the radicals with
distinct square-free parts are independent, as they are distinct
characters in a multiquadratic extension. We do not infer an
all-dimension nonvanishing statement from this finite check.
Consequently an individual mixed mark, even at equal profiles,
need not belong to the \(\pi\mathbb Q\) span of its summed scalar
kernel. This is a comparison of individual face assignments, not
a scheme-invariant enlargement of the period ring of summed kernels.

At \(H=0\) the theta has three length-one edges. Formula (2) then
recovers the [worldline calculation](worldline_walls.md), where
the fraction of the marked derivative is
\(2\arcsin(a/\sqrt{(a+b)(a+c)})/\pi\) for first-edge ratio \(a\)
and other ratios \(b,c\). The replay also compares the two integral
representations directly.

## Independent checks and scope

Run
`python subject/foundations/bv/marked/verify_theta_marked_faces.py`.
The code integrates the unreduced rectangle directly, without the
polar primitive, and compares to the separate exact polynomial
construction through \(H=8\). It also draws independent uniform simplex fractions
on each path and compares the winning heat face to the conditional
polynomial formula (2) over multiple equal and unequal profiles.
For each draw, the formula must partition one before any averaging.
The probabilistic check is a regression test rather than part of
the proof. This note adds a closed-form mixed positive-loop
**individual lower face**, not a new summed theta amplitude or a
complete solution of all topological contact distributions.
