# Independent angular checks on paths and mixed fourth-order diagrams

This checks the recurrences and reductions of
[the angular calculation](../../explore/line-defects/4d-cs-crossing/chambers/path_taylor.md)
and [the two-angle calculation](../../explore/line-defects/4d-cs-crossing/chambers/double_angle.md).
The [single-angle proof](2026-12-13-odd-path.md) supplies the
intermediate mixed case. All assertions here concern individual
Taylor coefficients.

## Path moments and convergence

For a positive quadratic form with entries $p,h,q$ put
$g=\sqrt{pq-h^2}$. Absorb the common $1/\sqrt Y$ into the linear
form and call its entries $f,b$. Set
$$
 \frac{g u_1}{\sqrt q}=r\sin t,\qquad
 \sqrt q\,u_2+\frac{h u_1}{\sqrt q}=r\cos t .
$$
Then $0<t<\phi=\arctan(g/h)$, the measure is $r\,dr\,dt/g$,
and the linear form is $r(\mu\sin t+\nu\cos t)$ with
$\mu=(qf-hb)/(g\sqrt q)$ and $\nu=b/\sqrt q$.
Thus a direct moment of order $j$ is
$$
 \frac{\Gamma(1+j/2)}{2g}
 \sum_{a=0}^j\binom ja
 \left(\frac{\nu-\mathrm i\mu}2\right)^a
 \left(\frac{\nu+\mathrm i\mu}2\right)^{j-a}
 \begin{cases}
 \phi &2a=j,\\
 (e^{\mathrm i(2a-j)\phi}-1)/(\mathrm i(2a-j)) &2a\ne j .
 \end{cases}
$$
Here $e^{\mathrm i\phi}=(h+\mathrm ig)/\sqrt{pq}$.
The script compares both coefficients independently against
the boundary recurrence for orders zero through fourteen on
twelve rational wedge and form choices. The sine and
short-line moment in (1) retain the signed orientation.
At zero order the two factors are $\sqrt\pi/2$ and
$\sqrt\pi/(4Q\sqrt Y)$ times the displayed right-angle
combination, reproducing the prefactor $1/(128\pi^2)$.

There is a direct cut check for the absolute estimates.
For a set of small resistances count its edges minus four plus
the number of connected components on the four vertices,
including isolated ones. This is the least exponent of $G$ by
maximal forest extension. For a partial derivative first remove
the differentiated edge from that set, since the trees must avoid
that edge and the deleted graph is connected. Thus one obtains
every numerator and denominator order using integer comparisons.
The 62 subsets on each of the three rows give minimum doubled
depths $2,1$ for the two angle estimates and $2$ for both
additional boundary estimates.

## Mixed contractions

Write $U,V$ for the two oriented endpoint basis matrices in (4).
On the four-dimensional plane perturb the off-diagonal block by
$hU^t\delta^t\delta V$, with its transpose on the other side.
Let $D(h)$ be the determinant. The perturbation has rank at most
two, so $D'(0)=(D(1)-D(-1))/2$. Differentiating the Gaussian
normalization gives directly
$$
 \eta\,{\mathbb E}(LK)
 =\frac{\eta D'(0)}{4D(0)}
 =\frac{c\rho}{2(1-c^2\rho)},\qquad
 D(0)=G^2 WQ(1-c^2)(1-c^2\rho).
$$
The script checks both equalities at all $36$ ordered basis
pairs on six integer geometries and three rational angle values.
The bracket then contributes $c(1-\rho)/(2(1-c^2\rho))$.
Its sign follows from the positive perturbation in the quadratic
form, giving $-2 LK$ in the differentiated exponential.
Selecting the zero-boundary terms of the recurrence multiplies
the whole-plane value by $\phi_A\phi_B/(4\pi^2)$ coefficient
by coefficient, hence gives exactly (1) of the two-angle result.

The adjacent extension has Jacobian $4A^3B^3$, by taking the
two squared lengths first. The lower $A$ primitive runs from
$b_1$ to $b_3$ without the middle break, so the unwanted
difference from $b_2$ never occurs. The opposite extension
introduces $1+R^2 B^2$ before splitting the four charts.
On setting $P=u^2$, the only gap four in the powers contributing
to a letter difference pairs signs without $\mathrm i$.
The row with imaginary phase at exponent $-2$ has no $+2$.
These two restrictions are needed for the claimed levels.

## Crossed angular poles

In (4) of the two-angle calculation a direct useful identity is
$$
 R(U)-1=
 \frac{(Uw-L^2)Q_+(U)}
 {(L^2-1)(U^2+L^2)(w^2+1)} .
$$
This certifies the cancellation at both ends of the dangerous
letter pair. In particular $R(L^2/w)=1$ identically and at
each root $a$ of $Q_+$ one likewise has $R(a)=1$. The script
checks this identity, the two differential fields used to lower
the $N$ and $h$ pole orders, and the evaluations at every other
allowed $U$ slot. The actual differential fields have divergence
$-1/p$ apiece. Hence the volume correction in integration by
parts adds only the already included denominator $p$.
The flux on the shrinking interval at $L^2/w$ vanishes, while
at $1/w$ the separated poles stay distinct, allowing finite parts
after a common cutoff.

After the two reductions the only crossed denominator left is
$1/(hN)$. Its integral is $-\log R/Q_+$. The term
$h^{-1}\log N$ obeys the same restriction since
$$
 \partial_U(\log N/h)= Q_+'/(hN)-1/N.
$$
The boundary terms in this derivative use $N(h_i)$ only and
the definite integral starts at zero at the shrinking interval.
Orient from $L^2/w$ to $1/w$, writing the angle as its value
at $1/w$ minus the integral from the running position to $1/w$.
Thus the exceptional root follows the first letter $d\log R$.
In the moving-word rule, deleting that first letter has coefficient
$d\log(R(a)/R(L^2/w))=0$. Induction never exposes a difference
between the exceptional root and $L^2/w$. This is necessary since
substitution of that endpoint into $Q_+$ gives an additional
quartic. In the aligned case the simple-pole sum is the residue
coefficient at infinity in $h$, so the logarithm of $h$ has no
exceptional denominator. The remaining logarithm is that of
$N/h$, where the zero slot cancels. The dilogarithm has the same
separation by its displayed differential. In both cases, the
rescalings of the shrinking intervals preserve the initial
constants, leaving only fourth-root slots at the last base point.
Thus the two-angle terms need level eight through weight seven.

Run from this directory with

    python3 -B 2026-12-13-path-taylor.py | cmp - 2026-12-13-path-taylor.json
