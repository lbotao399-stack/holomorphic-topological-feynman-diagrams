# Holomorphic current words on marked theta faces

This accompanies the [individual marked theta faces](theta_marked_faces.md)
at baseline a2a2f09724735498075b8050a9ec0b02d33f87c7. Words here are finite
monomials of original holomorphic edge-current components. We do not make
this statement for words in the real means, fixed-position defects, or
nonlocal graph distributions.

## Reduction for every marked theta

Use the existing \(\gamma_k\) and path fractions \(s_{kj}\).
Orient each path from \(w\) to the root \(u\); let
\(\lambda_{k,j}\) be the source at its \(j\)-th internal vertex, and put
\[
 \sigma_k=\sum_{j=1}^{\ell_k-1}\lambda_{k,j}
                      \sum_{i=j+1}^{\ell_k}s_{ki}.
\]
The current on original edge \(kj\) is
\[
 y_{kj}=\gamma_k\left(\lambda_w+\sum_i\sigma_i\right)
               -\sigma_k+\sum_{i<j}\lambda_{k,i}.
 \tag{1}
\]
The last sum is current conservation at the intervening vertices;
the three full path voltage drops agree by the definition of
\(\gamma\). This also verifies current conservation at \(w\), and
therefore the unique Kirchhoff solution. A word in the \(y_{kj}\)
is a polynomial in \(\gamma\) and the original fractions. Although
the theta current-density source factor is independent of the fractions,
the inserted word is not; it must be integrated inside the marked
domain and cannot simply multiply the bare winning-face probability.

For a uniform simplex of length \(l\), impose fraction lower bounds
\(L_i\), put \(m=1-\sum_iL_i\), and consider a monomial
\(\prod s_i^{n_i}\). The unnormalized restricted expectation is zero
if \(m<0\); otherwise it is
\[
 (l-1)!\sum_{0\le b_i\le n_i}
  \left[\prod_i\binom{n_i}{b_i}L_i^{n_i-b_i}b_i!\right]
  \frac{m^{l-1+\sum_i b_i}}{(l-1+\sum_i b_i)!}.
 \tag{2}
\]
For the zero-dimensional simplex use the corresponding point mass
at its single fraction \(1\). This is the substitution \(s=L+m z\)
and the Dirichlet monomial formula. On the marked path condition
first on \(s_{kj}\) as in the unmarked probability; then apply
(2) to its remaining fractions and to all other paths. The
one-dimensional integral in the marked fraction again has a piecewise
polynomial integrand and a bound given by the minimum reciprocal rate.
This gives a finite exact reduction to at most the same two-dimensional
Dirichlet integral, with polynomial weights. The normalized
sum over marks reproduces the fully dressed bulk kernel by partition
of the projective region. No equality of individual dressed shares
is implied.

## All bare marks are elementary; dressed marks require at most dilogarithms

In fact the two-dimensional integration after (2) has a uniform
elementary/dilogarithmic reduction. Assume positive rational cutoff
ratios and fix one mark \(kj\) on a nonsingleton path. Write
\(X=\gamma_i/\gamma_k,\ Y=\gamma_l/\gamma_k\) for the ratios on
the other two paths. The upper limit for the selected fraction
\(u=s_{kj}\) has the form
\[
 u\le \min(c_0,c_i/X,c_l/Y),\qquad
 c_0=e_{kj}/E_k,\quad c_i=e_{kj}/E_i,\quad c_l=e_{kj}/E_l.
\]
Thus the ratio plane splits into a rectangle, the wedge
\(X\ge c_i/c_0,\ Y\le(c_l/c_i)X\), and its swapped wedge.
On each region integrate the shifted-simplex polynomial in \(u\)
term by term at the specified upper limit. With
\(x=\sqrt X,\ y=\sqrt Y\), the resulting individual scalar terms are
\[
 \int_{\rm region}
 \frac{x^{2p}y^{2q}}{(1+x^2+y^2)^{H+3/2+m}}\,dx\,dy,\qquad
 p,q\in\mathbb Z,\quad m\in\mathbb Z_{\ge0}.
 \tag{3}
\]
In the rectangle both exponents are nonnegative. On a wedge
only the exponent of the bounded-away-from-zero ratio may be
negative. These terms converge separately: beyond the bounded
rectangle the cutoff upper limit is inverse in the larger ratio
(up to constants), and every ratio power arising from the
translation of a simplex is accompanied by a power of \(u\).
All remaining conductance monomials are finite products of
\(\gamma_i\in[0,1]\). These bounds compare each term to the
integrable original Dirichlet density.

Use polar coordinates on a wedge whose bounded-away-from-zero
coordinate is \(x\): \(0\le\theta\le\theta_0<\pi/2\) and
\(r\ge\sqrt a\sec\theta\) for \(a=c_i/c_0>0\).
The radial integrand in \(s=\sqrt{1+r^2}\) is
\[
 (s^2-1)^{p+q}s^{-2H-2-2m}.
\]
It is an even rational function of \(s\), with poles only at
\(0,1,-1\). Its primitive is an odd rational function plus a
rational multiple of \(\log((s-1)/(s+1))\). At \(s=0\) the
residue is zero because the integrand is even; the residues at
\(1,-1\) are opposite. At the infinite radial endpoint the
primitive has a finite limit by termwise convergence. At the
finite radial endpoint put
\(\sin\theta=\sqrt{1+a}\sin\phi\), so \(d\theta=s\,d\phi\).
With \(t=\tan\phi\) one has \(s^2=(1+a)/(1-at^2)\).
The substitution \(t=2v/[\sqrt a(1+v^2)]\) makes every algebraic
factor, including \(s\), rational in \(v\), over the algebraic
numbers; its branch has \(0\le v<1\) over the finite angular
interval. Indeed the upper bound on \(\theta\) is strictly
less than \(\pi/2\), hence at that endpoint \(t<1/\sqrt a\).
The remaining integrals are rational functions or rational
functions times logarithms of rational functions, with algebraic
endpoints. Partial fractions and integration by parts reduce
them to algebraic expressions, logarithms, products of logarithms,
and ordinary dilogarithms at algebraic arguments. The rectangle
region has nonnegative exponents and takes the same elementary
route as the central calculation below. Branches of logarithms and
dilogarithms are taken along the transformed interval; the original
real integral fixes the result.

For a **bare** mark \(p+q\ge0\) in every wedge term: the sum of
base exponents on the two other paths is
\((H+1-\ell_i)+(H+1-\ell_l)=\ell_k-1\).
The largest power of \(u\) not accompanied by a compensating ratio
comes from the selected path's factor of degree \(\ell_k-2\),
plus one power from integrating \(u\). Thus these powers can reduce
the base exponent by at most \(\ell_k-1\). No radial logarithm
occurs in the bare case, so every bare mark is elementary. For
dressed marks the argument proves an upper bound of weight two,
not a claim that the dilogarithm part is necessarily nonzero.

## An elementary sector at arbitrary derivative order

For \(\Theta_{1,H+1,H+1}\) and a mark on the singleton central
edge, the selected fraction is one. Assume rational positive cutoffs.
In each long path the fraction lower bounds are multiples of
\(\gamma_i/\gamma_1\). Applying (2) and putting
\(u^2=\gamma_2/\gamma_1, v^2=\gamma_3/\gamma_1\) yields a finite
linear combination of rectangle integrals
\[
 \int_0^{1/\sqrt B}\!\!\int_0^{1/\sqrt C}
 \frac{u^{2p}v^{2q}}{(1+u^2+v^2)^{H+3/2+m}}\,du\,dv,\qquad
 p,q,m\in\mathbb Z_{\ge0},
 \tag{4}
\]
with polynomial external-source factors and rational coefficients.
Here \(B,C\) are the two ratios of total path cutoff to the observed
central cutoff. Nonnegative exponents in the numerator follow from
the shifted-simplex polynomial and (1). The only source of denominator
powers is replacing \(\gamma\) by
\((1,u^2,v^2)/(1+u^2+v^2)\).

Split the rectangle into two polar sectors at
\(\arctan\sqrt{B/C}\) as in the bare calculation. In the first
sector the radial primitive in \(s=\sqrt{1+r^2}\) is the integral
of \((s^2-1)^{p+q}s^{-2H-2-2m}\). It is a Laurent polynomial in
\(s\) with odd powers: the Laurent integrand has even powers, so no
term \(s^{-1}\) occurs. Keep the angular factors
\(\cos^{2p}\theta\,\sin^{2q}\theta\). At the upper radial endpoint
the substitution \(\sin\theta=\sqrt{1+1/B}\sin\phi\),
\(d\theta=s\,d\phi\), makes the angular expression rational in
\(\sin^2\phi\). Putting \(t=\tan\phi\) gives an ordinary rational
integral with algebraic endpoints. At the lower radial endpoint
the angular expression is polynomial in \(\sin^2\theta,\cos^2\theta\)
and is also elementary. Exchange \(B,C\) for the reflected sector.
This constructs a closed elementary expression for every central
word. For algebraic sources the answer uses algebraic numbers and
logarithms of algebraic numbers (including the angle terms), apart
from the fixed normalization of the summed kernel. No higher
polylogarithm evaluation is needed. This construction is not an
assertion of linear independence between the constants that occur.

## First displayed dressed value

For \(\Theta_{122}\) at equal cutoffs and one central-current
insertion, the two long path simplexes restrict to symmetric
intervals. Hence their fraction means remain \(1/2\) and the
conditional word is
\(\gamma_1[\lambda_w+(\lambda_{2,1}+\lambda_{3,1})/2]\).
Multiplying the bare rectangle integrand by \(\gamma_1\) gives
the first central conductance moment
\[
 M_1=\frac{9\pi-36\phi+4\sqrt2}{15\pi},
 \qquad\phi=\arcsin(1/\sqrt3).
\]
The current-mark amplitude is the usual **summed bare kernel**
times \(M_1[\lambda_w+(\lambda_{2,1}+\lambda_{3,1})/2]\), in the
existing edge orientation. To check the constant directly, in the
polar reduction the lower angular primitive integrates to
\(-\pi/20\) and the upper to \(-\phi/5+\sqrt2/45\);
the difference is multiplied by \(12/\pi\).
For reference, the next central **conductance** moments, not the
full corresponding current moments, are
\[
 M_2=\frac{63\pi-252\phi+124\sqrt2}{315\pi},\qquad
 M_3=\frac{1539\pi-6156\phi+2972\sqrt2}{8505\pi}.
\]
One must retain the nonzero fraction variance when computing higher
powers of the current in (1).

## Independent replay

Run `python subject/foundations/bv/marked/verify_theta_dressed_faces.py`.
Compare (1) to a grounded rational Laplacian solve, and (2) to
iterated antiderivatives in the original path fractions, not another
shifted-simplex implementation. The numerical conductance controls
integrate the original rectangle without the polar reduction. The
replay does not replace the elementary reduction proof.

A weighted outer-face control additionally tests all three cap sectors
and the exact logarithmic radial primitive before angular integration.
