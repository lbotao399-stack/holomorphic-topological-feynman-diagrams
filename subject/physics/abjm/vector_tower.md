# Which photons source massive spin two?

**[P+C]** Consider the coefficient of the four-dimensional
Maxwell stress in the transverse traceless Einstein equation.
At $0<s<1$ the massless vectors have three distinct behaviours.

* Two [R photons](uplift.md) source only the massless graviton.
  The mixed R stress with either other type vanishes pointwise.
* Two [relative-charge photons](vector.md) source **every even**
  neutral radial level and no other spin-two harmonic.
* Two identical [sphere Cartan photons](flavour.md) miss all
  nine modes of squared mass four but source heavier spin two.

These are projections of the quadratic source in the covariant
metric frame. A general nonlinear truncation could itself
contain induced massive profiles.

## Projection and the R photon

The linearized spin-two norm uses the weight $\mu_s$
of [the radial problem](graviton.md). Divide the local
Maxwell kinetic density by that weight. Pairing the quotient
with a normalized harmonic in the spin-two measure gives
the internal coupling, with the common angular volume and
ten-dimensional action prefactor removed. The factor of four
between $\mu_s$ and the Einstein density is kept outside all
these pairings. Indeed variation of the external metric
in a traceless direction extracts the Maxwell stress.
Background field strengths have zero or four external legs.
Interference with a second-order form of the same external
degree is pure trace. The two-leg terms enter through their
squares. For a gauged isometry the curvature square also
contributes, as in [the finite uplift](uplift.md).

For the R photon the unaveraged density is

$$
 -\frac{C\mu_s}{4}+\frac{P_s}{4b^2}
       +2V(|r|^2+|t|^2)=\mu_s .
$$

Here $r,t$ are the two [orthonormal RR coefficients](uplift.md).
The mixed contraction with another vector follows by polarization,
using complex conjugation on the second field. Its real and
imaginary parts test the two relative Maxwell polarizations.
For instance, for the first [flavour vector](flavour.md)
strip the harmonic $Y$ and denote its coefficients by
$u,r_1,r_2,r_3,\ell$. The mixed density is

$$
 -\frac{C\mu_s}{8}
 +V r\,\overline{(zu-r_3)}
 +\frac{t b}{4}(w_2\overline{r_1}-w_1\overline{r_2})
 +\frac{P_s}{4b^2}\overline\ell=0 .
$$

Each coefficient of $1,\overline X,\overline\ell$ vanishes
by the algebraic flux formulas. For the [singlet](vector.md)
replace $zu$ by $zU$, $\ell$ by $U'$, remove the metric term
and use its three $r_j$. The result is again zero up to
the common phase relating the two RR conventions.
[Both complex checks](uplift.py).

## A quadratic polynomial in the spin-two operator

For $R=1-sy^2$ write $L_s h=-(P_s h')'/\mu_s$ in the
neutral radial sector. In the [relative-charge normalization](contact.md)
the coefficient after division by $\mu_s$ is

$$
\begin{aligned}
 \frac{(1-s)^2}{4p^2\mu_s}
 \left[V\left(p^2|U|^2+|r_3|^2\right)+\frac{w_2}{w_1}|r_1|^2
      +\frac{w_1}{w_2}|r_2|^2+\frac{P_s}{4b^2}|U'|^2\right]
 &=\frac{(1-s)^2}{4(1+3s)}(L_s+4)\frac1R\\
 &=\frac{1+s}{1+3s}+\frac{3s}{8(1+3s)}
       (L_s+4)(L_s-28/3)y^2 .
\end{aligned}
$$

For the first equality either side reduces to
$(1-s)^2/(6R^2)+(1-s)^3/(6R^3)+2(1-s)^4/(3(1+3s)R^4)$.
For the second use

$$
 L_s y^2=\frac{28}{3}y^2-\frac{2(1+s)}{3s}
             +\frac{2(1-s)^2}{3s R}.
$$

Take a positive-mass unit eigenfunction $u_n$ with squared
mass $\lambda_n$. Moving $L_s$ onto $u_n$ gives the coupling

$$
 \boxed{\displaystyle
 \frac{3s(\lambda_n+4)(\lambda_n-28/3)}{8(1+3s)}
     \int_{-1}^1\mu_s u_n y^2\,dy .}
$$

Both integrations by parts have zero boundary terms since
$P_s$ vanishes quadratically. For even $n\ge2$ the
[radial theorem](radial.md) gives $\lambda_n>28/3$ and
a nonzero integral. Odd levels vanish by parity.
In particular at the ABJM end the coupling to level $n$
vanishes to order $n/2$ in $s$. The finite-field uplift
with just the background metric and a massless vector
cannot be extended to this photon by the same prescription.
[Algebra](vector.py).

## First massive level and the flavour source

The [three densities (1)](flavour_norm.md) sum to the
derivative of the bracket in (2) there. Call that bracket
$B(y)$. There is a **second** primitive,

$$
\begin{aligned}
 B(y)=\frac{d}{dy}\bigg[
 D_2(y)+\frac{\mu_s}{4}|X|^2+
 \frac{P_s w_1}{16}\operatorname{Re}\ell
 -\frac{ys(1-y^2)^2 w_1(2-s(1+y^2))}{24(1-sy^2)}
             \operatorname{Re}X\bigg].
\end{aligned}
$$

The rational term is determined by

$$
\begin{aligned}
 \frac{240(1+s(y+y^2+y^3))^2}{(1+y)^3}D_2(y)
 ={}&15(4+y-y^2)\\
 &-s(10y^5-15y^4-93y^3-86y^2-88y+20)\\
 &-s^2y(5y^6-11y^5-28y^4-104y^3-53y^2-36y+15)\\
 &+s^3y^3(y^2+y+1)(3y^4-6y^3+7y^2-11y+3).
\end{aligned}
$$

To check the quadratic part, differentiate $\mu_s|X|^2/4$
using $X'=\ell-(a_1'-a_3/2)/z$. Its quadratic coefficients
are $\mu_s/2$ on $\operatorname{Re}(\ell\overline X)$
and $\mu_s'/4=-y(1+s-2sy^2)/2$ on $|X|^2$. Substitution
of [the NS equation](flavour.md) gives the remaining linear
and constant coefficients. The [replay](flavour.py) tests all
nine entries. With $D_2(-1)=B(-1)=0$ and $D_2(1)=B(1)$,

$$
 \int_{-1}^1 y B'(y)\,dy
  =B(1)+B(-1)-D_2(1)+D_2(-1)=0 .
$$

Thus the neutral mode $y$ decouples. The other eight at
squared mass four have nonzero circle charge. A product
of two identical triplets has only the singlet and spin
two in its symmetric part, so it also misses both rising
spin-one flavour representations of [the first splitting](graviton.md).

At $y=1$, $Y=0$ on the surviving sphere, the only surviving
terms after division by $\mu_s$ are the metric and angular
NS terms. Indeed $c$ vanishes linearly and $j$ stays bounded.
Using $X(1)=(1-s)/(1+3s)$, the difference between this value
and the constant projection is

$$
 \frac{w_1(1)}{16}+\frac{|X(1)|^2}{w_1(1)}
 -\frac{15+18s-s^2}{6(1+3s)(5-s)}
 =-\frac{2s(9-s)}{3(1+3s)(5-s)}<0 .
$$

Smoothness and completeness therefore force a nonzero
higher projection.

[Flavour replay](flavour.log) · [Relative replay](vector.log) ·
[R replay](uplift.log)
