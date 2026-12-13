# The tetrahedral determinant and its exact integration

We use the [original resistance coordinates and signs](original.md)
and the [three-cycle contraction](local.md). This step computes the
remaining nine-form and integrates the resulting scalar powers.

## Momentum normalization

Order the four momenta by original vertices 10 through 13. Write
$[p_i,p_j]$ for their two by two determinant. First suppose
$[p_0,p_1]\ne0$. In the basis $p_0,P=p_0+p_1$ the four momenta are
$$
 (1,0),\quad (-1,1),\quad (c,d),\quad (-c,-1-d),\qquad
 c=\frac{[p_2,P]}{[p_0,p_1]},\qquad d=\frac{[p_0,p_2]}{[p_0,p_1]}.
$$
There are six independent chord currents in the original graph.
Changing basis on their twelve holomorphic one-forms restores
$[p_0,p_1]^6$. Hence a record $[i,j,a,b]$ in [the table](kernels.json)
contributes exactly
$$
 [p_0,p_1]^{6-i-j}[p_3,p_2]^i[p_0,p_2]^j(a\pi^3+b\pi^5).
$$
Indeed $[p_2,P]=[p_3,p_2]$. The replay checks $i+j\le4$ on every
nonzero coefficient. This polynomial formula works also when the first
pair is dependent. The original numerator is polynomial in momenta.
One may extend the integral coefficientwise by interpolation at generic
momenta since it has fixed finite degree and the absolute convergence
checks below hold there.

## Voltage and holomorphic forms

Use tetrahedron edges $01,02,03,12,13,23$ in that order, with the
reversals in [the chart](original.md). Let $e_i$ be the row of
fundamental cycle coefficients on slot $i$ for the tree at vertex zero,
with the last three edges as positive chords. For resistances $T_i$ put
$$
 G=\sum_i T_i e_i^{\mathsf T}e_i,\qquad U=\det G .
$$
Cauchy–Binet gives the sixteen spanning-tree complements. In this note
$U$ refers to this determinant alone. The product of the arm metrics
is treated separately. At fixed external momenta, assign each source
to the downstream vertex of its effective edge. Let $f_i$ be the
resulting tree flow with all three chord currents zero. The actual
entering current is $Y_i=f_i+e_i I$, where $I$ collects the chord
currents in two holomorphic directions.

Let $o_i$ be the additive offset such that the drop along edge $i$
is $T_i W_i$ with $W_i=Y_i+o_i$. Each ordinary chain has offset
equal to the sum of the sources times their downstream resistance
fractions. For the first arm in slot 2 the offset is
$$
 (z,y)=\big(X_1(m-n),S_1+X_1 n\big).
$$
Here $x_i,s_i,u_i$ are the parallel fraction, outgoing lead fraction
and first-path share, $X_i=x_iX_{i+1}$, $S_i=s_i+x_iS_{i+1}$, with
$X_{k+1}=1,S_{k+1}=0$ after the last of the $k$ layers. For graphs
3–10 use $r,s$ for the last two ordinary tails in vertex order.
For graphs 55–58 use primes on the second arm variables and set
$$
 (r,s)=\big(cX'_1(m'-n'),-S'_1+X'_1(d(m'-n')-n')\big).
$$
This is the offset on edge 3, whose total injection is $-P$.
The four remaining core differentials are $dz,dy,dr,ds$. Tail
differentials already present in the local wedge can be discarded
in the differentials of the arm offsets.

Zero cycle voltage and its differential give
$$
 GI=-\sum_i T_i e_i^{\mathsf T}(f_i+o_i),\qquad
 G\,dI=-\sum_i e_i^{\mathsf T}\big(W_i\,dT_i+T_i\,do_i\big).
$$
Thus the wedge of the three right hand sides in the first holomorphic
direction followed by the three in the second gives the desired
six-form upon division by $U^2$. The six minus signs cancel.

## Residual exterior product

Write $e=e_2$, $f=e_3$, and use
$$
\begin{aligned}
 A&=e\,d\log(T_2 z)-eG^{-1}dG,&
 B&=f\,d\log(T_3 r)-fG^{-1}dG,\\
 \Omega&=dG\,G^{-1}\wedge dG,&
 J&=eG^{-1}f^{\mathsf T},&
 \Phi&=eG^{-1}e^{\mathsf T}+\frac{Y_{2,x}}{T_2 z}.
\end{aligned}
$$
Logarithmic differentials mean $dv/v$. Here $Y_{2,x}$ is the first
coordinate of the entering current, hence $W_{2,x}-z$. For a cyclic
triple $(a,b,h)$ of $(0,1,2)$ put $\Omega_a=\Omega_{bh}$. The
[local contraction](local.md) now gives the following three-forms,
in the order of the two families,
$$
\begin{aligned}
 &3\Phi\sum_a A_a\wedge\Omega_a+6 A_0\wedge A_1\wedge A_2,\\
 &\Phi\sum_a B_a\wedge\Omega_a+2J\sum_a A_a\wedge\Omega_a
       +2\sum_{\rm cyclic} A_a\wedge A_b\wedge B_h.
\end{aligned}
$$
Indeed $[M,P]=m-n$ on the first arm, so $[Y_2,P]/(T_2 X_1[M,P])$
is precisely the second term of $\Phi$. The overall factor is $1/8$.
The negative sign in the two-arm contraction cancels its orientation
sign. The omitted powers of $[M,P]$ together with the offset Jacobian
give $(m-n)^k$ on the first arm. On the second arm the terminal
determinant and offset Jacobian give $(-c)(-c(m'-n'))$. These identities
are identities of rational forms on the dense open chart. After restoring
the tail factors no nonintegrable diagonal poles remain.

In [base.py](base.py) multiply the three-form by $U^3D$, where
$D=(T_2z)^3$ or $(T_2z)^2T_3r$, respectively. Scale each of the five
time columns by $U$ throughout to clear the denominators of $W_i$.
Taking the coefficient in order $dT_0,\ldots,dT_4,dz,dy,dr,ds$
therefore costs $U^{3+5+2}D$, including the holomorphic determinant.
The omitted-time cofactor contains $T_5$ by projective horizontality.
Indeed common scaling leaves the currents unchanged and annihilates
both the connection rows and the metric two-form under contraction.
The six cofactors are proportional to the six signed times, so each
has its indicated factor after clearing common denominators.
The chart is already oriented in order $dT_0$ through $dT_4$.
The radial-first sign $(-1)^5$ is included in the original
nineteen-coordinate Jacobian. The replay divides out $T_5$ before setting it to one and cancels
every common $U$. Including the remaining square root gives

| Graphs | Monomials per graph | Different tetrahedron powers | Exponent of $U$ in denominator |
|---|---:|---:|---:|
| 3, 7 | 3,061 | 175 | $13/2$ |
| 4, 8 | 3,857 | 283 | $13/2$ |
| 5, 9 | 3,797 | 228 | $13/2$ |
| 6, 10 | 9 | 3 | $11/2$ |
| 55–58 | 3 | 3 | $11/2$ |

## Integrating the remaining arm variables

For an arm of resistance $R$ with $k$ layers, collect the metric
factors and the triangular Jacobian in [local.md](local.md). Dividing
by the square root of the arm metric gives
$$
 R^{k/2}\prod_{i=1}^{k}
 x_i^{(k+i-1)/2}\, u_i^{3/2}(1-u_i)^{(k-i-1)/2}.
$$
For a split with path lengths $(2,2)$ multiply by $-(1-u_k)/u_k$.
In order of increasing remaining depth $k-i+1$ the ordinary share
integrals are $3\pi/8,2/5,\pi/16$. The changed last share gives
$-\pi/8$, so the split replaces the last multiplier by $-1/3$ times
itself. Both families supply exactly two powers of $\pi$.

For a Laurent monomial $z^p y^h$, the first offset contributes
$(m-n)^p\prod_i x_i^p$. Expand one layer of the second coordinate
as $(s_i+x_i y_{\rm next})^a$. For the term with exponent $j$ on
$y_{\rm next}$ set $\rho=(k+i-1)/2+p+j$. Its triangular moment is
$$
 \binom aj\int_0^1 dx\int_0^{1-x} ds\,x^\rho s^{a-j}
 =\binom aj\frac{(a-j)!}{\prod_{\ell=1}^{a-j+2}(\rho+\ell)} .
$$
The final longitudinal coordinate is $n$. On the second arm replace
$s_i$ by $-s_i$, the last coordinate by $d(m'-n')-n'$, and include
$c^p$ for its transverse power. The remaining integral of $m^i n^j$
is $1/((j+1)(i+j+2))$ for $0<n<m<1$, and $1/((j+1)(i+1))$ on the
unit square. Ordinary tails share a triangle only on graphs 6 and 10.
The [integration replay](integrate.py) checks $\rho>-1$ and
nonnegative combined difference powers before using these identities.

Finally, add one to each time exponent after dividing by $D$, and add
$k/2$ on each corresponding arm. The six resulting Schwinger indices
sum to three times the pole order and exactly one is half-integral.
Every term passes the strict edge and triangle inequalities of the
[cut integral](period.md). That theorem produces a rational pair
multiplying $\pi,\pi^3$. Restoring the two share powers yields the
stated $\pi^3,\pi^5$ formula. All these integrations are absolutely
convergent term by term.
