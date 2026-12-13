# Fourth-order trees, assembly and the ordinary swap sign

I obtain the [path](../../explore/line-defects/4d-cs-crossing/fourth/path.md)
and [interleaved](../../explore/line-defects/4d-cs-crossing/fourth/paired.md)
contractions by imposing the cycle constraints of the full networks.
This also checks the normalizations, valuation counts, first full
angular and projective term, perpendicular assembly and comparison
with determinant fusion. An additional rational estimate on the
perpendicular paths gives a strict sign for the complete ordinary
swap coefficient.

The [replay](2026-12-13-crossing-assembly.py) uses SymPy and reads
the archived data, including the earlier
[exchange and ring checks](2026-12-13-crossing-four.md).
It imports no graph solver. Run from the repository root for the
[receipt](2026-12-13-crossing-assembly.json).

~~~sh
cd notes/reviews
python -B 2026-12-13-crossing-assembly.py | cmp - 2026-12-13-crossing-assembly.json
~~~

## Full networks

Use the indicated edge orders, directed as written. The last two
vertices in each graph are line terminals, in order.

| Graph | Edges | Independent cycles |
|---|---|---:|
| Path | $03,13,23,14,24,01,02$ | 3 |
| Interleaved | $02,12,03,13,01,23$ | 3 |

Let $E$ be the diagonal conductance matrix and $C$ an integral
matrix of cycle columns obtained by row reduction of the incidence
matrix. All three-row determinants are $0,1,-1$. Write
$$
 T=\det(E)\det(C^tE^{-1}C),\quad
 P=T C(C^tE^{-1}C)^{-1} C^t,\qquad
 H=T E^{-1}-E^{-1}P E^{-1}.
$$
Here the symbols are local to this network calculation. The tree
polynomial $T$ sums the conductance products complementary to
nonsingular triples, by Cauchy–Binet. Similarly for each two-row
choice $a,b$ take the cross product $z$ of these cycle rows. Add
$(Cz)(Cz)^t$ times the conductance product complementary to $a,b$
to obtain $P$. This is the cofactor expansion of the three-dimensional
Gram matrix. These two rules are how the review constructs the
polynomials.

Let $U,V$ put the endpoint gap vectors $S,Y$ on the corresponding
edge slots. They use positive signs on attachments. The edge joining
the terminals directly has first-line sign negative and second-line
sign positive. For unit line tangents $u_A,u_B$ the offset array is
$b=USu_A^t+VYu_B^t$. The free edge differences lie in
$\ker C^t$. Completing the Gaussian square on this subspace gives
residual energy $\operatorname{tr}(b^t P b)/T$, residual mean
$-E^{-1}P b/T$ for differences minus offsets, and covariance
$H/(2T)$ per Cartesian coordinate. Indeed the discarded component
is in the span of $E^{-1}C$, with coefficients determined by its
cycle sums. Grounding a common vertex has unit incidence Jacobian
on a tree. Integrating the other vertices includes the relative
line translation, whose conversion to planar volume contributes
$1/\sin\theta$.

For the spectral variables inject a unit current from the second
terminal to the first along the last leaf, represented by a signed
edge vector $\chi$. The resistance is $\chi^tH\chi/T$. Write
$D=\chi^tH\chi$. For unit terminal separation the spectral edge
means are $H\chi/D$, with zero centered barred pairings. The
component of this column on the attached edges gives exactly
$w/D,-v/D$ of the two calculations. The effective conductance is
$T/D$. The real quadratic blocks, before division by $T$, are
$U^tPU,\ V^tPV,\ U^tPV$ with the last multiplied by $\cos\theta$.
These are $R,B,F$ on the path after fixing the first short endpoint,
and $A,B,F$ on the interleaved graph. The tree $T$ is respectively
$G$ or $Z$ there.

For the first-line normal differences retain the corresponding
rows of $-\sin\theta\,E^{-1}PVY/T$, for the second those of
$\sin\theta\,E^{-1}PUS/T$. Cross covariances pick up $\cos\theta$.
With the exterior signs from the earlier review, contraction gives
the following checks.

* On the path the first two factors have covariance $b_1b_2/(2D)$,
  and the cross terms give $-\sin\theta\cos\theta\,\nu G T_B/D^3$
  for short gap $T_B$. The cubic mean supplies
  $-\nu\sin^3\theta\, T_B^2 F^t S/D^3$. The residual linear term
  is $\sin\theta\, F^t S/(2D^2)$. Combining the original measure
  $1/(8\pi^3DG)$ after removing the barred fourth power, the
  three gap Jacobians and the radial integral $6(D/G)^4$ gives
  the stated prefactor $3\sin\theta/(8\pi^3)$.
* On the interleaved graph the means are
  $-\sin\theta\,cd(Y_1-Y_0)/D$ and
  $-\sin\theta\,ab(S_1-S_0)/D$. Their covariance is
  $-\cos\theta\,G/(2D^2)$ with $G$ obtained by deleting the direct
  exchange. Its propagator has the opposite sign to the extracted
  barred separation. The factor multiplying
  $\cos\theta\,G/2-\sin^2\theta\,abcd(S_1-S_0)(Y_1-Y_0)$ is
  $\sin\theta/(4\pi^3D^3 Z)$. Multiplying by the gap Jacobian
  $Z^2/\sqrt{A_{ii}A_{jj}B_{rr}B_{tt}}$ and $6(D/Z)^4$ gives
  $3\sin\theta\,DG/(2\pi^3 Z^3)$ over that square root, after
  removing $G$ from the bracket.

The script compares these identities as polynomials for arbitrary
conductances. It checks all signed cross supports against both
associated diagonal supports and recovers the archived 1,512 path
and 1,550 interleaved positive degree differences. The signed polynomial
terms are bounded by the corresponding normalized diagonal monomials.
The [series](../../explore/line-defects/4d-cs-crossing/fourth/series.md)
keeps the mixed powers together for the angular estimates. This
grouping matters since the positivity estimate applies to the
whole quadratic form. The absolute weighted exponential is bounded
by the Gaussian with coefficient
$1-h|\cos\theta|-(h-1)>0$ at $h=1+(1-|\cos\theta|)/4$.
At each fixed angular degree the projective expansion uses positive
denominator factors. Substituting $1/r$ into the depth generating
function with $r=1-1/(2M)$ gives the claimed bound because
$1-Q/m\le1-1/m<r$ for $1\le m\le M$.

## Independent first terms and perpendicular orders

For the zero angular indices, the first path gap moment is $\pi/16$.
For two interleaved pairs the constant moment is $1/4$, and each
product of one gap from each pair gives $\pi/64$. For a numerator
monomial with exponent vector $\lambda$ and denominators
$P_j^{b_j/2}$, the zero-depth value is the product of
$(\#P_j)^{-b_j/2}$ and
$$
 \sum_{\text{all orders}}\prod_{\text{proper nonempty prefixes }S}
 \frac{2}{4|S|+2\sum_{i\in S}\lambda_i-\sum_j b_j d_S(P_j)}.
$$
Here $\#P_j$ counts its monomials and $d_S$ counts the fewest
factors from $S$. This is direct integration in the ordered ratios.
The review visits every order explicitly and collects integer
denominator products. Both tree sectors agree at the first shell
for $\cos\theta=3/5$ and at perpendicular incidence. The independent
zeroth exchange word and ring terms check the other two sectors
at that same angle.

At perpendicular incidence the interleaved sign follows also by
conditioning on the conductances. For the first group write
$U=S_1-S_0$ and $V=S_2-S_0$. On $U>0$ the Gaussian is weighted
by $U$. The probabilities of the extra edge lying after both or
before both are respectively
$$
 \frac{1-\operatorname{corr}(U,U-V)}2,\qquad
 \frac{1-\operatorname{corr}(U,V)}2 .
$$
For example, integration by parts against the indicators
$U>0,\ V-U>0$ gives
$(\sqrt{\operatorname{var}U}
+\operatorname{cov}(U,V-U)/\sqrt{\operatorname{var}(V-U)})/
(2\sqrt{2\pi})$. Normalize by
$\sqrt{\operatorname{var}U}/\sqrt{2\pi}$. The middle event has
the remaining probability. All three events have positive mass.
The second group is independent and reversing its order reflects
the extra position. The scalar sign changes since the weight is
minus the product of the two bulk gaps. Simultaneous reversal and
leaf exchange, and interchanging the lines, give the four positive
magnitudes $A,B,C,D$ in the order matrix
$$
 \begin{pmatrix}A&B&C\\ B&D&B\\ C&B&A\end{pmatrix}.
$$
The indices are the extra positions first, middle, last in each
group for the two ascending bulk orders.

## A sharper bound for adjacent paths

Use the notation and resistance slice of the
[perpendicular paths](../../explore/line-defects/4d-cs-crossing/fourth/path_right.md).
The replay transforms the independently built cycle matrices,
checks the six rationalizations and verifies both formulas for
$K$. The center order thus has value $-3J/(32\pi^2)$ and either
outer order has value $3(J-L)/(64\pi^2)$. For the across integral
$L$ one may retain just four terms of the positive geometric series
for $1/(1-\alpha+\alpha x)$ in the lower bound. Integrating the
powers of $\alpha$ and $x$ gives
$$
 L>\frac89\sum_{k=0}^3
 \frac{2}{(k+2)(k+3)}
 \left(1+\frac{2}{2k+7}\right)\prod_{j=1}^{k+2}\frac{2j}{2j+1}
 =\frac{2152064}{6081075}>\frac{757}{2160}.
$$

For the adjacent integral one can improve on the uniform upper
bound $Q\le1/6$ for the split. Write $a=X+Y+V$, $\alpha=V/a$,
$r=(Y+V)/a$, $b=T+ar(1-r)$. At fixed $\alpha,r,V,T$ integrate
$Z$ with weight $(Z+b)^{-5/2}$ normalized to unit mass. This gives
$$
 J=\frac23\int
 \frac{\mathbb E Q\,d\alpha\,dr\,dV\,dT}
      {\sqrt{1-\alpha V}\,[T+Vr(1-r)/\alpha]^{3/2}},
 \qquad 0<\alpha<r<1,\quad V,T>0,\quad V+T<1.
$$
With $Q$ replaced by $1/6$ the $T$ integral gives $\frac29(2-I)$,
where
$$
 I=\int_{0<\alpha<r<1}\int_0^1
 \frac{dV\,dr\,d\alpha}
 {\sqrt{(1-\alpha V)(1-V+Vr(1-r)/\alpha)}}.
$$
For the first term the integrations in $V,r$ give
$4\int_0^1\arcsin\sqrt\alpha\,\arccos\sqrt\alpha\,d\alpha=2$.
For $I$ put $\alpha=r b_0^2$, giving measure
$d\mu=2r b_0^2\,dr\,db_0\,dV$ on the unit cube and integrand
$D_0^{-1/2}$ with
$$
 D_0=(1-r b_0^2 V)[b_0^2(1-V)+V(1-r)].
$$
Split each axis at $1-(1-j/8)^2$, $j=0,\ldots,8$. For a cell
of mass $M$ and $D_0$ integral $R$ against this measure, Jensen's
inequality gives a lower bound $\sqrt{M^3/R}$. The script integrates
the eight polynomial terms on every cell and adds
$\lfloor\sqrt{10^{12} M^3/R}\rfloor$ by integer square roots.
The total is 644649, proving $I>161/250$.

It remains to account for the strict deficit in $Q$. For
$h=S/K$ the split formula gives
$$
 \frac16-Q\ge\frac{(1-h)^2(2+h)}{12}\ge \frac{(1-h)^2}{6}.
$$
The resistance identities imply $K\le1$,
$p_1\ge VY/a$ and $p_2\ge ZT/(Z+b)$, hence
$$
 1-h=\frac{p_1+p_2}K\ge (r-\alpha)V+\xi T,\qquad
 \xi=\frac{Z}{Z+b}.
$$
The density of $\xi$ is $\frac32\sqrt{1-\xi}$ on the unit interval,
with first two moments $2/5,8/35$.

Define $I_1$ by $J=\frac29(2-I-I_1)$. Put
$d=r-\alpha,\ \alpha=(1-d)u,\ V=xy,\ T=x(1-y)$.
The Jacobian is $(1-d)x$, on the unit four-cube. Dropping the
factor $(1-\alpha V)^{-1/2}\ge1$ and using
$r(1-r)/\alpha\le(1-u)/u$ yields
$$
 I_1\ge\int_0^1\int_0^1
 \frac{P(y)\,du\,dy}{[1-y+y(1-u)/u]^{3/2}},
 \qquad
 P(y)=\frac15\int_0^1(1-d)\mathbb E[(d\cdot y+\xi(1-y))^2]\,dd.
$$
The coefficient $1/5$ is $\frac12\int_0^1 x^{3/2}\,dx$. The
polynomial equals $32/2025+9(y-20/27)^2/700$. To integrate the
remaining kernel, put $z=\sqrt{(1-u)/u}$ and integrate $y$ first.
This gives
$$
 \int_0^\infty\frac{4\,dz}{(1+z)(1+z^2)^2}
 =\left[\frac{z+1}{1+z^2}+\log(1+z)-\frac{\log(1+z^2)}2
             +2\arctan z\right]_0^\infty=\pi-1 .
$$
Thus $I_1\ge32(\pi-1)/2025>64/2025$. Together these estimates give
$$
 \boxed{0<J<\frac29\left(2-\frac{161}{250}-\frac{64}{2025}\right)
             =\frac{26819}{91125}<\frac{59}{200}.}
$$

## Strict ordinary swap sign

Take $A$ to be the positive interleaved magnitude in the top-left
position above. Substituting the checked scalars against the 57 colors
gives the total coefficient of $P$ at perpendicular incidence before
quantum corrections, after extracting $\hbar^4/z^4$,
$$
 N(N^2-4)\left[
 \frac{23}{96\pi^2}-\frac{7\zeta(3)}{64\pi^2}-\frac5{576}
 +\frac9{128}+\frac9{8\pi^2}-\frac{5\pi^2}{256}
 +\frac{3J}{16\pi^2}-2A+\frac1{24N^4}
 \right].
$$
The factorized expression is valid at rank two and vanishes there.
For $N\ge3$ replace $A$ by zero, $J$ by $59/200$, $N$ inside the
bracket by three, $\zeta(3)$ by $6/5$ and then $\pi$ by $333/106$.
These are upper bounds on the expression in brackets. The zeta
bound uses sixteen positive terms and the circle bound uses four
terms in the alternating series for $16\arctan(1/5)$ and one for
$-4\arctan(1/239)$. The result is
$$
 \boxed{\displaystyle
 [\hbar^4/z^4]\,P_{\rm ordinary}
 <-\frac{279985781}{7974072345600}\,N(N^2-4)
 <-\frac{N(N^2-4)}{30000}\quad(N\ge3).}
$$

The script also compares both perpendicular channels after adding
the identical-line correction with the
[assembled expressions](../../explore/line-defects/4d-cs-crossing/fourth/assembly.json).
For the comparison series alone, write $t=\hbar/z$,
$\alpha=N\theta/(2\pi)$ and let $\ell_m$ be coefficients of the
angle-shifted scalar logarithm. Expanding the
[determinant product](../../explore/line-defects/4d-cs-crossing/fusion.md)
directly gives
$$
 \sum_{k=1}^m\binom{-k}{m-k}\ell_k
     \sum_{j=0}^{N-1}j^{m-k}
 =\frac{(-1)^{m-1}}m\left[(N-1-\alpha)^m-(N-\alpha)^m\right].
$$
Solve successively through degree four. Exponentiate by
$m a_m=\sum_{k=1}^m k\ell_k a_{m-k}$ with $a_0=1$ and use
$t/(1-\alpha t)$ times that scalar for the swap. This reproduces
the two comparison entries and the reported residual algebra. The
strict sign above concerns the ordinary graphs. The comparison does
not establish vanishing of the corrected residuals.

## Other coefficient signs

At the same perpendicular angle the identity coefficient before
correction satisfies $I_{\rm ordinary}<-N^2/32$ for every $N\ge2$.
For $N\ge3$ the corrected coefficients satisfy
$$
 \boxed{
 P_{\rm corrected}>\frac7{1000}N(N^2-4),\qquad
 I_{\rm corrected}<-\frac{N^2}{200}.
 }
$$
The corrected swap is zero at rank two. These statements use the
coefficients of the two basis tensors, with the common spectral
factor removed throughout.

To verify them let $g=1/\pi^2$, $h=\zeta(3)/\pi^2$ and set
$$
 K=-15\pi^2/128+157/576+91g/12+7h/16,\qquad
 C_0=15\pi^2/256-149/1152-335g/96-49h/64.
$$
The ordinary identity term from the same contraction is
$$
 N^2(K+9Jg/16)+C_0+\frac1{8N^2}+\frac1{24N^4}
 -6A+(N^2-1)(4B-2C-D-3Lg/8).
$$
Interleaving the direct edge in every position partitions the
product of an unrestricted exchange and the ascending two-vertex
chamber. Thus $2A+4B+2C+D=g/4-1/48$. Each magnitude is positive.

Use $p=333/106<\pi<q=22/7$ and $6/5<\zeta(3)<121/100$.
The upper checks use the alternating arctangent bounds and an
integral bound $1/512$ for the zeta tail. Write $K_1$ for $K$
at $(\pi,\zeta(3))=(p,121/100)$ and $C_1$ for $C_0$ at
$(q,6/5)$. Both are upper bounds and $C_1>0$. Set
$T=1/(4p^2)-1/48$. The ordinary identity coefficient divided by
$N^2$ is less than the decreasing expression
$$
 B(N)=K_1+\frac{9(59/200)}{16p^2}+T
      +\frac{C_1}{N^2}+\frac1{8N^4}+\frac1{24N^6}.
$$
The exact comparisons are
$$
 B(2)<-\frac1{32},\qquad
 B(3)+\left(2+\frac49\right)
 \left(\frac1{144}+\frac1{48p^2}+\frac1{216}\right)<-\frac1{200}.
$$
The added term bounds the normalized correction
$(2+4/N^2)\gamma/N^2$ for $N\ge3$. Finally the corrected swap
divided by $N(N^2-4)$ adds $2\gamma/N^2$ to the ordinary bracket.
Using $2A<T$, $J>0$ and dropping its positive inverse-rank terms
gives the strict lower bound
$$
 \frac{23/96-7(121/100)/64+9/8}{q^2}
 -\frac5{576}+\frac9{128}-\frac{5q^2}{256}-T
 +\frac1{72}+\frac1{24q^2}>\frac7{1000}.
$$
The [receipt](2026-12-13-crossing-assembly.json) retains the
three unsimplified comparison thresholds as rational numbers.
