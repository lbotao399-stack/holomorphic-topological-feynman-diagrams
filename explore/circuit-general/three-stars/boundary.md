# Circular finite parts of a plane derivative

Use the [graphical function convention](../graphical/REPORT.md) with
\(b=\bar z,\ w=z-b,\ F=P_{01}-P_{10}=4iD(z)\),
\(L_x=\log|z|^2,\ L_y=\log|1-z|^2\). The [boundary routine](boundary.py)
evaluates the normalized integral of \(\partial_z H\) for

\[
 H=z^i(z-1)^j b^k(b-1)^l w^{-r}F^n L_x^p L_y^q ,
 \quad i,j,k,l\in\mathbb Z,\qquad r,n,p,q\ge 0 .
\]

Remove disks of radius \(\epsilon\) at zero and one, the exterior of
the disk of radius \(\epsilon^{-1}\) at zero and the horizontal strip
\(|\operatorname{Im}z|<\delta\). Take the coefficient of the zeroth
power and zeroth logarithm first in \(\delta\) and then in \(\epsilon\).
With each circular contribution \(c_s\) computed counterclockwise,

\[
 \operatorname{FP}\int \partial_zH\,\frac{d^2z}{\pi}
 =\operatorname{FP}\frac{i}{2\pi}\oint H\,db
 =c_\infty-c_0-c_1.
\]

## Why averaging the two Laurent series works

On the remaining compact real intervals the numerator is real analytic.
This includes \(F\), whose real-axis values vanish away from the
punctures. The two horizontal integrals run in opposite directions and
have identical endpoints in the real coordinate, even functions of
\(\delta\). Their difference is an odd Laurent series in \(\delta\),
so it has no constant term.

On a circle about a real centre \(s\) write \(z=s+\rho t\) with
\(t=e^{i\theta}\). Then \(db=-\rho t^{-2}dt\). The deleted arcs have
half-angle \(\alpha=\arcsin(\delta/\rho)\) at both real intersections.
Locally continue the angular integrand as a meromorphic differential
in \(\theta\) and replace each missing interval by a semicircle of
radius \(\alpha\), either above or below. The two simple-pole integrals
are opposite. For a Laurent term of order \(m\ne-1\), the semicircle
integral vanishes when \(m\) is odd and is a multiple of
\(\alpha^{m+1}\) when \(m\) is even. Since \(\alpha\) is odd in
\(\delta\), none of these terms has a constant part. Averaging the two
deformations therefore gives the required constant. The resulting paths
can be moved to circles just inside and outside \(|t|=1\). For small
fixed \(\epsilon\) the local series below converge on an annulus
containing both circles, with poles allowed at \(t=\pm1\).

## Local calculation

At zero the radial constant term sets \(L_x=0\), so \(p>0\) gives
\(c_0=0\). Otherwise use

\[
 F=2(\operatorname{Li}_2(z)-\operatorname{Li}_2(b))
       +L_x(\log(1-z)-\log(1-b)),\qquad
 L_y=\log(1-z)+\log(1-b).
\]

Retain terms \(z^a b^c w^{-r}\) with \(a+c=r-1\) from this expansion,
including the rational factors. Every other power of \(\rho\) disappears.
The differential giving the angular residue is
\(t^{2a-1}(t^2-1)^{-r}dt\). For \(r=0\) its residue is \(1\) if \(a=0\)
and zero otherwise. For \(r\ge1\) the averaged residue is

\[
 \begin{cases}
 \dfrac{(-1)^r}{2}\binom{r-1-a}{r-1},&a\le 0,\\[4pt]
 0,&0<a<r,\\[4pt]
 \dfrac12\binom{a-1}{r-1},&a\ge r.
 \end{cases}
\]

These are the coefficients of \(t^{-1}\) from the inside and outside
binomial expansions with weight one half each. The two-variable Taylor
coefficients need only total degree \(r-1-i-k\). The code caches
one-variable coefficients of
\((1-z)^j\operatorname{Li}_2(z)^h\log(1-z)^a\) via
\((1-z)\partial_z\), then distributes the dilogarithm differences and
logarithm sums between the two variables.

Write \(c_0(i,j,k,l,r,n,p,q)\) for this rule with the original parameters.
The changes \(z\mapsto 1-z\) and \(z\mapsto 1/z\) give the other circles,

\[
 \begin{aligned}
 c_1&=(-1)^{1+i+j+k+l+r+n}c_0(j,i,l,k,r,n,q,p),\\
 c_\infty&=(-1)^{r+j+l+n}c_0(r-i-j,j,r-k-l-2,l,r,n,p,q).
 \end{aligned}
\]

Both changes negate \(F\). At infinity the reversed circle orientation
cancels the minus in \(db\), leaving an extra power \(-2\) of the new
conjugate variable. The logarithms become \(-L_x,L_y-L_x\), so only
the \(L_x\)-independent part remains. Each change maps the single circle
being evaluated to an exact circle. There is no change of cutoffs on
other components of the boundary.

## Direct checks

For \(n=p=q=0\) and nonnegative \(i,j,k,l\) the exterior and zero-circle constants
cancel by homogeneity. The remaining integral is minus the area integral
over the disk about one. Expand the polynomial at one, differentiate
and keep terms of degree \(-2\). For real coordinates \(x,y\) relative
to its centre, terms odd in either coordinate vanish. The even area
moments for integer \(u\ge0\), \(v\in\mathbb Z\) are

\[
 \operatorname{FP}\int_{x^2+y^2<1}x^{2u}y^{2v}\frac{dx\,dy}{\pi}
 =\frac{\Gamma(u+1/2)\Gamma(v+1/2)}{\pi\Gamma(u+v+2)} .
\]

Indeed integrating in \(x\) first gives
\(4\int_\delta^1 y^{2v}(1-y^2)^{u+1/2}dy/((2u+1)\pi)\).
Termwise subtraction of negative powers at zero gives the continued
beta value since no exponent equals \(-1\). The test uses \(u+v=-1\).
For example \(\partial_z(1/w)=1/(4y^2)\) gives \(-1/2\) per disk and
\(1/2\) after the two subtractions.

The [test](test_boundary.py) and [receipt](boundary.json) include 3,328
such direct area integrals for \(1\le r\le13\). They also compare 480
triples of circular terms with explicit residues at zero and the two
real-axis poles, using direct Taylor products in \(z,z-1,1/z\).
There are 1,920 mixed derivative commutations, 3,680 rational identities
and 28 checks at \(r=0\) against the [ordinary single-valued primitive](ordinary.py).

Run from this directory with Python 3.

~~~sh
python test_boundary.py --ordinary | diff - boundary.json
~~~
