# The quantum Wilson coupling from the original two-loop Ward integral

## Result and prescription

For the defining representation of $\mathfrak{sl}_N$, with the trace pairing,
the straight quantum line has the following connection through order $\hbar^2$:

$$
\boxed{A+\hbar^2\left(\frac{N^2}{144}
+\frac{N^2}{48\pi^2}+\frac1{24}\right)\partial_z^2 A.}
$$

The coefficient of $\hbar\partial_z A$ is set to zero. This fixes the
constant spectral translation. The displayed coefficient is obtained below
from the original gauge variation, retaining all six ordered color words.
Neither fusion nor the Yang--Baxter equation determines any integral or
counterterm in the calculation.

The bulk propagator and cubic vertex are those of
[Costello--Witten--Yamazaki I, (4.5), (8.26), (8.34)](https://arxiv.org/pdf/1709.09993).
In particular, the full differential-form propagator, including the gauge
and ghost contractions, has numerator

$$
x\,dy\wedge d\bar z+y\,d\bar z\wedge dx
+2\bar z\,dx\wedge dy
$$

and denominator $2\pi(x^2+y^2+|z|^2)^2$. Every cubic bulk vertex contributes
$i/(2\pi)$ with the orientation convention of CWY I, Section 8.5.1.
The Wilson points obey the span cutoff
$p_{\max}-p_{\min}\geq\epsilon>0$ used in Section 8.5.2.
Bulk kernels may first be cut off by restricting their positive Schwinger
parameters to compact intervals. Remove these bulk cutoffs at fixed
$\epsilon$, then take the local line limit. This choice also specifies the
values on the adjacent-point faces: the regulated convolutions below vanish
there before the cutoffs are removed.

CWY I, Section 8.4.1, replaces the six ordered products by their average
**modulo counterterms**. Its published $1/12$ anomaly is a cohomological
representative. Keeping the original words instead gives, for every
representation $\rho$ of a simple Lie algebra,

$$
\boxed{\hbar^2\left(\frac1{12}Q_{ab}
+\frac{(h^\vee)^2}{24\pi^2}\rho([t_a,t_b])\right).}
$$

Here $h^\vee$ uses the invariant pairing normalized by
$\sum_c\operatorname{ad}(t_c)\operatorname{ad}(t^c)
=2h^\vee\operatorname{id}_{\mathfrak g}$, and $Q_{ab}$ is exactly the
six-word average defined in CWY I, (8.24)--(8.25). The second term is a
finite change of the derivative coupling. The first term retains the
representation-dependent obstruction; the displayed universal identity
does not assert that every representation quantizes.

## 1. The original boundary integral and its normalization

At order $\hbar^2$ a local gauge variation has two holomorphic derivatives.
Real scaling and the holomorphic rotation forbid topological or
antiholomorphic derivatives at this order. Color equivariance and the Ward
cocycle identity force the terms with one constant holomorphic input to
vanish. Indeed the restriction with one degree-zero input is a Lie algebra
one-cocycle; equivariance makes its cocycle equation equal to its value on
a commutator, and $[\mathfrak g,\mathfrak g]=\mathfrak g$. Thus the
complete local bilinear has one $z$ derivative on each input. It can be
evaluated on $c=z t_a$ and $A=z\delta(x)\,dx\,t_b$, as in CWY I,
(8.13) and Section 8.5.4. This test retains its entire color operator.

The graph has three bulk vertices on a chain, one line attachment at each
vertex, and the two external fields at the two ends. Its graph
automorphism contributes $1/2$. Replacing either external gauge field by
the ghost cancels this $1/2$. There are six ordered line domains, grouped
into three reflected pairs. The factor $2$ in CWY I, (8.33)--(8.34), counts
the two domains in each pair. When their colors are kept distinct, each
of those two colors therefore receives **one half** of the scalar
integral printed in Appendix E.

After integrating the common line translation against $\delta(x)$, put
the extreme Wilson points at $0,\epsilon$ and the third point at
$p\in[0,\epsilon]$. The two outer bulk convolutions are

$$
\int P(0,v_1)\wedge z_1\,dz_1\wedge P(v_1,v)
=\frac1i\frac{x\,dy-y\,dx}{x^2+y^2+|z|^2},
$$

$$
\int P(v,v_3)\wedge z_3\,dz_3\wedge P(v_3,\epsilon)
=-\frac1i\frac{(x-\epsilon)\,dy-y\,dx}
{(x-\epsilon)^2+y^2+|z|^2}.
$$

These are CWY I, (E.11)--(E.12); the right denominator is the distance to
the right endpoint. The three positive real scalar integrals are exactly
(E.14)--(E.15), using $dz\wedge d\bar z=-2i\,d\Re z\,d\Im z$:

$$
\frac1{4\pi^4}\int_0^\epsilon dp\int_{\mathbb R^4}
\frac{\epsilon y^2\,dx\,dy\,d\Re z\,d\Im z}
{(x^2+y^2+|z|^2)
 ((x-p)^2+y^2+|z|^2)^2
 ((x-\epsilon)^2+y^2+|z|^2)},
$$

and the two expressions in which the squared denominator is instead at
$0$ or $\epsilon$. The scalar is independent of $\epsilon$: its numerator,
measure, and denominator have scaling degrees $3,5,8$ respectively.
In the next two calculations $\epsilon=1$.

## 2. Three separate scalar integrals

Use Feynman parameters $\alpha,\beta,\gamma>0$ with
$\alpha+\beta+\gamma=1$, corresponding to the points $0,p,1$.
Integrating the translated four-dimensional Gaussian gives the middle
integral

$$
\frac1{8\pi^2}\int_0^1dp
\int_{\alpha+\beta+\gamma=1}
\frac{\beta\,d\alpha\,d\beta}
{\alpha\beta p^2+\alpha\gamma+\beta\gamma(1-p)^2}.
$$

The other numerators are $\alpha$ and $\gamma$. The prefactor follows
directly from

$$
\frac{\Gamma(4)}{\Gamma(1)\Gamma(2)\Gamma(1)}=6,
\qquad
\int_{\mathbb R^4}\frac{y^2\,d^4x}{(x^2+\Delta)^4}
=\frac{\pi^2}{12\Delta}.
$$

Set $\alpha=t s$, $\gamma=t(1-s)$, $\beta=1-t$. The Jacobian is $t$,
and the denominator is

$$
t\{s(1-s)+(1-t)(p-1+s)^2\}.
$$

Integrating $p$, setting $s=\sin^2\phi$, and finally $1-t=a^2$ gives
the following exact positive integral for the middle attachment:

$$
\frac1{\pi^2}\int_0^1 a^2 da
\int_0^{\pi/2}\arctan(a\tan\phi)\,d\phi.
$$

Differentiation of the inner integral gives

$$
\int_0^{\pi/2}\frac{\tan\phi}{1+a^2\tan^2\phi}\,d\phi
=-\frac{\log a}{1-a^2},
\qquad
\int_0^{\pi/2}\arctan(\tan\phi)\,d\phi=\frac{\pi^2}{8}.
$$

Consequently integration by parts yields

$$
\frac1{3\pi^2}
\left\{\frac{\pi^2}{8}
+\int_0^1\frac{a^3\log a}{1-a^2}\,da\right\}
=\frac1{3\pi^2}
\left\{\frac{\pi^2}{8}+\frac14-\frac{\pi^2}{24}\right\}
=\boxed{\frac1{36}+\frac1{12\pi^2}}.
$$

Reflection exchanges the two outer attachments. Repeating the same
parameter change with the sum of the three numerators replaces $a^2$
by $1$ in the last positive integral. Integration by parts then gives

$$
\frac1{\pi^2}\int_0^1 da
\int_0^{\pi/2}\arctan(a\tan\phi)\,d\phi
=\frac1{\pi^2}
\left\{\frac{\pi^2}{8}
+\int_0^1\frac{a\log a}{1-a^2}\,da\right\}
=\frac1{12}.
$$

Thus **each** outer scalar is

$$
\boxed{\frac1{36}-\frac1{24\pi^2}}.
$$

All integrands before integration by parts are nonnegative and the
calculated integrals are finite. Tonelli's theorem therefore applies to
the Feynman changes. In particular, the portions with $p$ tending to
either endpoint have integral tending to zero. No extra corner measure
has been inserted into the six ordered domains.

### A separate radial evaluation of the middle integral

Integrate the angular variables in $(y,\Re z,\Im z)$ first. The radial
identity, for positive $a,b,c$, is

$$
\int_0^\infty
\frac{r^4\,dr}{(r^2+a^2)(r^2+b^2)^2(r^2+c^2)}
=\frac\pi4
\frac{b(a+c)+2ac}{(a+c)(a+b)^2(b+c)^2}.
$$

It follows by differentiating in $b$ the elementary three-denominator
integral $\pi(ab+ac+bc)/\{2(a+b)(a+c)(b+c)\}$.
Put $a=|x|$, $b=|x-p|$, $c=|x-1|$. Reflection pairs the four
regions cut out by $0,p,1$. The two required integrals, with the radial
factor removed, are

$$
\int_0^1dx\int_0^xdp\,
\frac{3x-p-2x^2}{(2x-p)^2(1-p)^2}
=\int_0^1\left(\frac12-
\frac{\log(2-2x)}{2x-1}\right)dx
=\frac12+\frac{\pi^2}{8},
$$

$$
\int_1^\infty dx\int_0^1dp\,
\frac{(x-p)(2x-1)+2x(x-1)}
{(2x-1)(2x-p)^2(2x-p-1)^2}
=\int_1^\infty\frac{
\log\{(2x-1)^2/[4x(x-1)]\}}{2x-1}\,dx
=\frac{\pi^2}{24}.
$$

Restoring the angular and propagator factors gives

$$
\frac{2}{12\pi^2}
\left(\frac12+\frac{\pi^2}{8}+\frac{\pi^2}{24}\right)
=\frac1{36}+\frac1{12\pi^2}.
$$

The replay also bounds the original positive series

$$
\frac1{3\pi^2}\sum_{k=0}^\infty
\left(\frac1{(2k+1)^2}-\frac1{(2k+4)^2}\right).
$$

After $n$ terms, its omitted sum is between
$3/[2(2n+1)(2n+4)]$ and that number plus
$(2n+1)^{-2}-(2n+4)^{-2}$. These are rational bounds before the
independently bounded factor $1/(3\pi^2)$.

## 3. Complete ordered colors

Let the external matrices be the traceless matrices $t_a,t_b$. The
original chain color is

$$
\sum_{c,d,e}
\operatorname{Tr}\bigl([[t_a,t_c],t_d][t_b,t_e]\bigr)
\,t^{\sigma(c)}t^{\sigma(d)}t^{\sigma(e)}.
$$

The trace-dual matrix units may be used because inserting the scalar
generator in any of the three internal slots gives zero. Expanding
the two commutators and applying matrix-unit multiplication gives all
six operators:

| Line word | Complete operator |
|---|---|
| $cde$ | $(N^2+1)t_at_b-t_bt_a$ |
| $edc$ | $t_at_b-(N^2+1)t_bt_a$ |
| $ced$ | $[t_a,t_b]-N\operatorname{Tr}(t_at_b)I$ |
| $dce$ | $[t_a,t_b]-N\operatorname{Tr}(t_at_b)I$ |
| $dec$ | $[t_a,t_b]+N\operatorname{Tr}(t_at_b)I$ |
| $ecd$ | $[t_a,t_b]+N\operatorname{Tr}(t_at_b)I$ |

The reversed middle pair sums to $(N^2+2)[t_a,t_b]$. Each outer
pair sums to $2[t_a,t_b]$. The scalar coefficient multiplying the
complete commutator is therefore

$$
\frac{N^2+2}{2}\left(\frac1{36}+\frac1{12\pi^2}\right)
+2\left(\frac1{36}-\frac1{24\pi^2}\right)
=\boxed{\frac{N^2}{72}+\frac{N^2}{24\pi^2}+\frac1{12}}.
$$

The full trace terms in the four outer words have canceled only after
the original reflected domains have been added. The verifier contracts
the eight trace words by symbolic matrix-unit index identifications at
arbitrary $N$, then separately checks every external matrix-unit pair
at $N=2,3,4$.

### Universal finite term

For a general representation retain the same six products with $t$
replaced by $\rho(t)$. Subtracting $1/12$ times their average from the
weighted sum gives $1/(16\pi^2)$ times the middle pair minus twice
the average. There is an exact identity in the associative algebra:

$$
2(cde+edc)-(ced+dce+dec+ecd)
=[c,[d,e]]+[e,[d,c]].
$$

After contraction with the original chain color, each of the two
nested commutators equals
$(h^\vee)^2\rho([t_a,t_b])$. To see the coefficient without a
representation assumption, the adjoint Casimir identity implies

$$
\sum_c\operatorname{ad}(t_c)\operatorname{ad}(x)
\operatorname{ad}(t^c)=h^\vee\operatorname{ad}(x).
$$

Indeed expansion of
$\sum_c[\operatorname{ad}(t_c),[\operatorname{ad}(t^c),
\operatorname{ad}(x)]]=2h^\vee\operatorname{ad}(x)$ gives this
formula. Applying it first to the $e$ contraction and then to the
$c$ contraction of

$$
\sum_{c,d,e}([[t_a,t_c],t_d],[t_b,t_e])
[t^c,[t^d,t^e]]
$$

gives $(h^\vee)^2[t_a,t_b]$. The other nested commutator gives
the same result. The factor $1/3$ in the pair-minus-two-averages
then proves the universal coefficient stated above. In the defining
representation the table also gives
$Q_{ab}=(N^2+6)[t_a,t_b]/6$ directly.

## 4. Contact faces and all remaining graph types

### Regulated outer convolution

The adjacent-point faces cannot be dropped just because their colors
are cohomologically exact. They vanish in the stated prescription by
an original-kernel calculation. Keep the two Schwinger parameters
$\alpha,\beta>0$ of an outer convolution. Its value before integrating
these parameters is

$$
-i\,\frac{\alpha\beta}{(\alpha+\beta)^3}
\exp\!\left(-\frac{\alpha\beta}{\alpha+\beta}
(x^2+y^2+|z|^2)\right)(x\,dy-y\,dx)\,d\alpha\,d\beta.
$$

The replay derives this from the complete exterior numerator and the
Gaussian moment $\mathbb E[z_1\bar z_1]
=|\mathbb E z_1|^2+1/(\alpha+\beta)$; its $d\bar z$ coefficient
is zero. Integrating the scale and share of $\alpha,\beta$ gives
exactly $-i(x\,dy-y\,dx)/(x^2+y^2+|z|^2)$.

If the middle line point meets either outer point, this one-form
wedges with the propagator from that same point. The complete numerator
satisfies

$$
(x\,dy-y\,dx)\wedge
\{x\,dy\wedge d\bar z+y\,d\bar z\wedge dx
+2\bar z\,dx\wedge dy\}=0.
$$

If the two outer points meet, their convolutions give the exterior
square of the same one-form. Both identities hold at every positive
Schwinger parameter, hence on every compact heat interval and for
each endpoint ordering. No interchange of a singular contact limit
with an unregulated integral is used.

The bulk delta contacts in the gauge variation also vanish: collapsing
an outer edge sets its external $z$ to zero; collapsing either internal
chain edge gives the same-line pair of line-contracted one-forms;
collapsing the central line edge gives the same-line two-propagator
subgraph of CWY I, Section 8.3.4. Thus the span face computed in
Sections 1--3 is the entire two-loop local variation of this graph.

### Remaining graphs, including those omitted cohomologically by CWY

With two external fields, a graph with $v$ bulk cubic vertices and $m$
Wilson attachments has $v+m=6$ at order $\hbar^2$. A propagator between
two points on the same straight line is zero. External fields attached
directly to the line vanish on the chosen holomorphic jets.

* For $v=2,m=4$, every surviving component has a vertex with two
  same-line propagators; their line-contracted one-forms have zero
  exterior square. This includes type B in CWY Figure 27.
* For $v=3,m=3$, the only nonzero candidate is the chain already
  integrated. The other tree, type A2, contains the same-line pair.
* For $v=4,m=2$, a parallel internal pair has zero exterior product,
  and a triangle has zero full gauge-plus-ghost numerator. The
  remaining internal graph is a four-cycle, treated below. These
  exhaust C1--C5, including all attachment orders.
* For $v=5,m=1$, there are six internal edges. Their product has
  degree $12$ in the $12$ relative partial differentials. It is
  annihilated by the common vector with coordinate weights $(1,1,2)$,
  so it is identically zero. CWY Section 8.3 omits these graphs on
  cohomological grounds; here the complete original numerator vanishes.
* Components without a Wilson attachment cancel in the normalized
  line expectation. Tadpoles vanish by the alternating color tensor.
  D1 and D2 are absent because the first-derivative coupling is zero.

For the triangle, the three edge forms have degree six in the six
relative partial differentials and have that same common nonzero
kernel. This identity requires the full propagator: the gauge-only
triangle is not zero. It remains valid when each radial scalar is
independently heat regulated.

### The two four-cycle types at every positive Schwinger parameter

The pullback to the span face includes its common Wilson translation.
Write the two line points as $p,p+\epsilon$ and translate **all** bulk
horizontal coordinates by $p$. Every propagator then depends on the
translated bulk coordinates and $\epsilon$, and contains no $dp$.
The external field at vertex $a$ pulls back to

$$
z_a\delta(x_a+p)(dx_a+dp).
$$

Only its $dp$ term supplies the common translation differential. Its
integral over $p$ is exactly $z_a$; the external ghost contributes
$z_b$. Thus the boundary integral below contains the six complete
fixed-endpoint two-forms and the two scalar factors $z_a z_b$.
This explains why taking a line-contracted one-form on each attachment
before restricting to the span face would give the wrong form degree.
Reverse the two endpoint orders by exchanging $0,\epsilon$; the same
argument applies. Rescaling sets $\epsilon=1$.

Number the four bulk vertices $0,1,2,3$ cyclically. Attach the line
points $0,1$ to vertices $0,j$, with $j=3$ or $j=2$; these are the
adjacent and opposite attachment types. The complete product of the
six propagator numerators, in the order
$(01),(12),(23),(30),(0\text{--line }0),(j\text{--line }1)$,
has top exterior coefficient

$$
4(y_0\bar z_j-y_j\bar z_0)
\det\begin{pmatrix}
1&x_0&y_0&\bar z_0\\
1&x_1&y_1&\bar z_1\\
1&x_2&y_2&\bar z_2\\
1&x_3&y_3&\bar z_3
\end{pmatrix},
$$

in the exterior order $dx_0\,dy_0\,d\bar z_0\cdots
dx_3\,dy_3\,d\bar z_3$. The verifier expands the full exterior
product to fix that sign; the vanishing does not depend on it.

For the positive Gaussian precision matrix $M$, let $\alpha,\beta$
be the two line-edge parameters. The internal cycle Laplacian
annihilates the constant vector, so

$$
M\mathbf1=\alpha e_0+\beta e_j,
\qquad
\mathbb E x=\beta M^{-1}e_j,
\qquad
\mathbb E(y y^{\mathsf T})=\frac12M^{-1},
\qquad
\mathbb E(z\bar z^{\mathsf T})=M^{-1}.
$$

The two external factors are $z_a z_b$, where $a,b$ are the external
vertices. The Wick contractions of the displayed numerator produce
determinants with first three columns respectively

$$
\bigl(\mathbf1,\ \beta M^{-1}e_j,\ M^{-1}e_0\bigr),
\qquad
\bigl(\mathbf1,\ \beta M^{-1}e_j,\ M^{-1}e_j\bigr).
$$

Every determinant is zero, since
$\mathbf1=\alpha M^{-1}e_0+\beta M^{-1}e_j$.
This proves both loop integrals zero for all positive parameters and
every choice of the two holomorphic external vertices. The replay
retains the full polynomial and every Wick pairing; separate exact
grounded matrices check the identities without a singular limit.
For the reversed endpoint order the mean is $\alpha M^{-1}e_0$;
the same two-column dependence proves the vanishing, and the replay
checks that order independently. Contracting an internal edge in these
graphs leaves a triangle, whose full numerator is zero. Contracting a
line edge leaves five two-forms in the nine remaining bulk partial
differentials and one relative line differential. The common weighted
Euler vector annihilates those forms, so their degree-ten product is
zero. These contractions therefore add no bulk-delta term to the
span-face calculation.

## 5. Ward cancellation and the complete cubic crossing

Use the convention $\delta A=dc+[A,c]$. A linear coupling
$A+\hbar^2\gamma\partial_z^2 A$ and the corresponding endpoint ghost
$c+\hbar^2\gamma\partial_z^2c$ have additional classical variation

$$
\hbar^2\gamma\{
\partial_z^2[A,c]-[\partial_z^2A,c]-[A,\partial_z^2c]\}
=-2\hbar^2\gamma[\partial_zc,\partial_zA].
$$

Combining this with the original loop coefficient in Section 3 fixes
twice the displayed connection coefficient. In CWY's convention in
which the second-derivative connection is $\rho_{a,2}/2$, this is

$$
\rho_{a,0}=t_a,\qquad \rho_{a,1}=0,\qquad
\rho_{a,2}=\hbar^2
\left(\frac{N^2}{72}+\frac{N^2}{24\pi^2}+\frac1{12}\right)t_a.
$$

A nonzero first-derivative coupling implements a constant spectral
translation and adds its ordinary second Taylor coefficient to the
connection. A different finite subtraction convention likewise changes
the raw derivative coefficient together with the definition of the
line. The result above fixes both choices by the stated span regulator,
full heat-kernel contractions, and zero first-derivative coupling.

Insert this coupling once into the single exchange on either line.
The original exchange integral is $c/(z_1-z_2)$, with
$c=P-I/N$. Thus the complete new cubic graph is

$$
\left(\frac{N^2}{144}+\frac{N^2}{48\pi^2}+\frac1{24}\right)
(\partial_{z_1}^2+\partial_{z_2}^2)\frac{c}{z_1-z_2}
=\frac1{z^3}\left(\frac{N^2}{36}
+\frac{N^2}{12\pi^2}+\frac16\right)c.
$$

Combining it with the already integrated ordinary graphs, for every
$0<\theta<\pi$ and $z=z_1-z_2\ne0$, gives

$$
\begin{aligned}
[\hbar^0]R={}&I,\\
[\hbar]R={}&\frac1z\left(P-\frac IN\right),\\
[\hbar^2]R={}&\frac1{z^2}
\left[\left(\frac{N\theta}{2\pi}-\frac1N\right)P
+\left(\frac12+\frac1{2N^2}-\frac\theta{2\pi}\right)I\right],\\
[\hbar^3]R={}&\frac1{z^3}
\left[\left(\frac{N^2\theta^2}{4\pi^2}-\frac\theta\pi
+\frac12+\frac1{2N^2}\right)P\right.\\
&\left.\quad+
\left(-\frac{N\theta^2}{4\pi^2}+\frac{N\theta}{2\pi}
+\frac\theta{2\pi N}-\frac N6-\frac2{3N}-\frac1{6N^3}\right)I
\right].
\end{aligned}
$$

This preserves the independently computed full trace because
$\operatorname{Tr}(P-I/N)=0$.
Only now compare with [determinant fusion](../fusion.md): the matrices
agree through cubic order. This is a consistency check on the original
Ward calculation, not its input.

In the previously fixed framed coordinate
$u=z-N\theta\hbar/(2\pi)$, write $R=A I+B P$.
The complete coefficients above give

$$
[\hbar]\frac BA=\frac1u,\qquad
[\hbar^2]\frac BA=0,\qquad
[\hbar^3]\frac BA=0.
$$

The full three-line Yang--Baxter difference therefore vanishes through
order $\hbar^4$. The replay multiplies all six permutation operators,
not a traced scalar. Its negative control omits the newly derived
coupling and recovers exactly

$$
-\left(\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right)
\frac{u^2+uv+v^2}{u^2v^2(u+v)^2}
(P_{12}P_{23}-P_{23}P_{12}).
$$

An unknown fourth-order two-line coefficient cancels linearly between
the two three-line products, so it cannot affect this check. Higher
quantum couplings, crossings from fourth order onward, other defect
families, and any general finite-closure claim remain outside this
calculation.

## Replay

Run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python3 explore/line-defects/4d-cs-crossing/quantum-line/verify.py
```

The proof uses the original integrals and complete differential forms.
The finite replay checks their algebraic reductions, independent scalar
integration, all six arbitrary-rank colors, every matrix entry at three
ranks, the regulated contact identities, both loop polynomials and
their full Gaussian moments, and the entire cubic/Yang--Baxter assembly.

### Primary references

1. K. Costello, E. Witten, M. Yamazaki, *Gauge Theory and Integrability, I*,
   [arXiv:1709.09993](https://arxiv.org/abs/1709.09993), Sections 8.2--8.6,
   especially (8.24)--(8.25), (8.31)--(8.35), (8.43), and Appendix E.
2. The earlier [ordinary full crossing](../individual-bulk/README.md)
   supplies the independently integrated ordinary coefficients used
   only after the Ward calculation is complete.
