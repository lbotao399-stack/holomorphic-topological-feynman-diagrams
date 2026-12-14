# Four constants for mixed rings in every odd dimension

Let $d=2q\ge3$ be odd. Use a cycle with vertices $0,\ldots,m$,
$m\ge2$, one extra point at zero and another at infinity. The
power $\beta_i$ on the edge from $i$ to $i+1$ gives the factor
$|v_i-v_{i+1}|^{-2\beta_i}$, with cyclic subscripts. The power
to zero is $\gamma_i$. Fix one cycle vertex at a unit vector and
integrate each of the other $m$ vertices with $d^dv/\pi^q$.
Assume convergence and invariance under common radial scaling before
fixing that unit vector. In formulas put
$$
 c_i=\sum_{j=0}^i(d-2\gamma_j-\beta_{j-1}-\beta_j),\qquad c_m=0 .
$$
Assume $0<\beta_m=f/2<q$ is an integer and all other $\beta_i$
are nonintegral half-integers less than $q$, with either sign.
Write $h=d-f$, and form the two lists
$$
 P_\pm=\{\beta_m-\beta_i\pm c_i-2j:
       i<m,\quad 0\le j\le q-1-\beta_i\}.
$$
Require integer entries, at most double multiplicities, and at most
one parity among the repeated entries of $P_+$. The parity condition
is automatic for three or four vertices, since two different
parities repeating would require at least four progressions in each
list. The theorem applies to longer rings under the same conditions.

**Theorem.** These values belong to
$$
 \pi^{-m/2}\operatorname{span}_{\mathbb Q}
 \left\{1,\ \pi^2,\ \zeta(3)-\frac2{21}\pi^2\log2,\
            K=4\beta(4)+\frac{\pi^2}6\beta(2)\right\},
 \qquad \beta(j)=\sum_{a=0}^\infty\frac{(-1)^a}{(2a+1)^j}.
$$
Here $\beta(j)$ denotes the Dirichlet beta value. In particular the
ratio $-2/21$ observed in dimension thirteen comes from a symmetry
of the angular integral. The [signed four-vertex family](signed_spoke.md)
attains the whole indicated rational span after accounting for the
rational multiples of $\pi^2$ from the preliminary star reflection.

## Angular integral and symmetry

Use the [signed continuation](signed_spoke.md#continue-at-fixed-angular-degree)
and the [inverse Mellin calculation](../unaligned/one.md#inverse-mellin-integral).
For clarity, the radial cuts give $|c_i-c_j|<\beta_i+\beta_j$ for
$i\ne j$. Simultaneous collision of the cycle vertices gives
$\sum\beta_i<mq$, or $2N>f$ for $N=|P_+|=|P_-|$. Both tests are
necessary by restricting to comparable nonzero relative gaps on
each test scale. The first test handles separated radii and the
second gives integrability at the grouped Mellin endpoint $t=1$,
where the exponent is $2N-f-1$ after summing the harmonics.
These same tests suffice for the ring integral. For bounded log radii,
each proper subset of coincident vertices is a forest with locally
integrable individual powers. At the full collision use the radial
scale of the $m$ differences and the same proper-subset test on its
unit sphere. For unbounded log radii, order them and split at gaps
greater than one. Crossing edges are bounded by constant multiples
of their radial exponentials. The integral over each bounded cluster
is uniformly finite by the forest test after a common radial shift.
Across each large gap, pair the directed crossing powers by arcs.
The strict radial cuts supply exponential decay for every such gap.

Write $S=\sin\theta,\ C=\cos\theta$. For each list take the partial
fraction coefficients $a^\pm_{r,j}$ of $\prod_{r\in P_\pm}(z-r/2)^{-1}$
at $(z-r/2)^{-j}$. Put
$$
 H_{r,1}=2\int_0^\theta S^{h-1}C^{r-1}\,d\theta,\qquad
 H_{r,2}=2\int_0^\theta H_{r,1}\tan\theta\,d\theta,\qquad
 A_\pm=\sum_{r,j}a^\pm_{r,j} C^{-r} H_{r,j}.
$$
The required integral is the constant term of
$$
 \int_0^{\pi/2} 2(1+C^2)S^{3-2d} C^{f-1} A_+A_-\,d\theta                 \tag{1}
$$
times $\Gamma(q)\prod_i(\Gamma(q-\beta_i)/\Gamma(\beta_i))/\Gamma(h/2)^2$,
a rational multiple of $\pi^{-m/2}$. Indeed the $m$ radial factors
$2/\Gamma(q)$, the $m+1$ harmonic transforms and the change of
bilateral variable give this same prefactor for every $m$, since
the two inverse beta normalizations are common to the lists.
Use constant terms in $S$ at zero and in $C$ at the upper endpoint.
At zero the grouped integral converges. At the upper endpoint a
singular term requires $r+u\ge f$, $r\in P_+$ and $u\in P_-$.
The radial cuts imply that $r,u$ are positive, simple, belong to
the same original edge and have opposite parities. Only their two
upper primitive constants can cause a divergence. The resulting
powers of $C$ in the differential are negative even integers.
Consequently the upper primitive has no logarithmic divergence,
also in the signed cases requiring subtraction of powers.

Use the letters $x,c,s,t,l$ for $d\theta$ times respectively
$1,1/C,1/S,S/C,C/S$. Let $J$ integrate a word from zero to the
current endpoint, outermost letter first, and put
$$
 X=J(x),\quad Y=J(c),\quad U=J(tx),\quad V=J(tc).
$$
Use a substitution $\mathcal R$ of germs at zero,
$\theta\mapsto \mathrm i\log(\sec\theta+\tan\theta)$, so
$$
 (S,C)\mapsto(\mathrm i S/C,1/C),\qquad
 (x,c,s,t,l)\mapsto(\mathrm i c,\mathrm i x,s,-t,l+t),\qquad
 (X,Y,U,V)\mapsto(\mathrm iY,\mathrm iX,-\mathrm iV,-\mathrm iU).
$$
Reversing each progression gives $P_-=(2-h)-P_+$ including
multiplicities. Thus $a^-_{2-h-r,j}=(-1)^{N-j}a^+_{r,j}$.
The substitution sends $H_{r,j}$ to
$\mathrm i^h(-1)^{j-1}H_{2-h-r,j}$ and
$A_\pm$ to $\mathrm i^h(-1)^{N-1}C^{2-h}A_\mp$.
The entire differential in (1) is invariant. Only local
substitution is needed, with no complex endpoint deformation.

## Integration by parts respecting the symmetry

A Laurent differential $S^a C^b\,d\theta$ is an exact Laurent
differential plus a rational linear combination of the five
letters. The [elementary reduction](../unaligned/one.md#finite-trigonometric-arithmetic)
by differentiating $S^a C^b$ gives the following table. Here
$0,1$ denote even and odd.

| Parities $(a,b)$ | Possible letters | Primitive parities |
|---|---|---|
| $(0,0)$ | $x$ | $(1,1)$ |
| $(0,1)$ | $c$ | $(1,0)$ |
| $(1,0)$ | $s$ | $(0,1)$ |
| $(1,1)$ | $l,t$ | $(0,0)$ |

Residues determine the letters uniquely. At $S=0$ use the two
values $C=\pm1$ to separate $s,l$, at $C=0$ use $S=\pm1$ to
separate $c,t$, then $x$ has nonzero residue at infinity on the
rational curve $S^2+C^2=1$. Exact rational differentials have
zero residues. Primitive constants in the last row can be chosen
equivariantly by requiring zero constant term at the germ $\theta=0$
in **the coordinate** $w=(\theta-\mathrm i\mathcal R\theta)/2$
when reducing even functions. Indeed $\mathcal R w=\mathrm i w$
and $w$ has rational Taylor coefficients and linear term one.
Equivalently average any primitive rule over the four powers of
$\mathcal R$. All other primitive parities fix the constant uniquely.

Each $H_{r,j}$ has rational Laurent part of parities $(1,r\bmod2)$.
Its other terms are multiples of $X$ and possibly $U$ at odd $r$,
or $Y$ and possibly $V$ at even $r$. This follows from the table,
first on $H_{r,1}$, then on its product with $t$. Only $j=2$
can supply $U,V$. All parts vanish at zero. The transformation of
the $H$ thus holds coefficientwise in these four formal variables,
by uniqueness of the letter reduction and of the initial constants.

Assign weights one to $X,Y$ and two to $U,V$. At each weight write
a coefficient differential as $dR$ plus letters. For its monomial
$W$ retain the endpoint $RW$ and pass $-R\,dW$ to the next weight.
This preserves the symmetry by the primitive choices just described.
The only needed coefficient parities, preserved by differentiation
in this rule, are
$$
\begin{array}{c|c}
 W & (a,b)\\ \hline
 1,\ X^2,\ Y^2,\ XU,\ YV &(1,1)\\
 X,\ U &(0,0)\\
 Y,\ V &(0,1)\\
 XY,\ XV,\ YU,\ UV &(1,0).
\end{array}
$$
The repeated poles on opposite lists have opposite parities,
excluding $U^2,V^2$. Initially all coefficients of positive weight
are regular at $C=0$ except possibly that of $X$. In fact
$C^{-r}H_{r,j}$ has coefficients with pole order at most
$\max(r,0)$ there by the primitive formula. In a dangerous pair
$r+u\ge f$ the even positive simple pole gives a polynomial by
substitution of $S$ and the odd positive simple pole gives a
polynomial plus a multiple of $X$. This proves the assertion.

### Weights four and three

For $UV$ the only possible residual letter is $s$, fixed under
$\mathcal R$ while $UV$ changes sign. Its primitive has odd cosine
parity and vanishes at the upper endpoint. Its contribution by
parts to $XV,YU$ is therefore regular there. Those two monomials
are interchanged and have equal $s$ coefficients. Their primitives
again vanish at the upper endpoint. The common integral is
$$
 \int s(XV+YU)=J(sxtc)+J(sctx)+2J(stcx)+2J(stxc)=K
$$
by the [weight-four identity](../unaligned/one.md#exact-evaluation-of-the-last-angular-constant).

For $XU$ a contributing pair has odd $r,u$, exactly one of its two
terms using a double denominator. Both indices are at least $2-h$.
Indeed $H_{r,1}$ has no $X$ term when $h+r\le0$, by the substitution
$\tan\theta$ giving a polynomial differential, and its $X$
coefficient also controls $U$ in $H_{r,2}$. The coefficient of
$XU$ is a sum of $S^a C^b\,d\theta$ with
$$
 a=3-2d,\qquad 1\le b\le f+1-2(2-h),\qquad b\ \text{odd},
 \qquad a+b\le-f .
$$
The lower bound uses the opposite parity of every dangerous pair.
Integrate in $S$, obtaining only negative even powers of $S$ in
the primitive. Here choose its constant zero at $S=\infty$ and
the $YV$ primitive by substitution, another equivariant choice.
There is no residual letter. If this $XU$ primitive takes value
$B$ at $C=0$, the $YV$ primitive vanishes there to order at least
two. This follows from $S\mapsto \mathrm i S/C$.

### Weight two

For $XY$, possible $s$ is excluded by its change of sign. Its
coefficient is regular at the upper end, because the previous
$XV,YU$ primitives vanish there and multiply $t$. Its primitive
also vanishes there. For $V$ the coefficient is regular there by
the same argument and the order-two zero of the $YV$ primitive.
Thus it has no $c$ residue. By symmetry $U$ has no $x$ residue.
The $U$ coefficient is regular there as well. Its primitive
vanishes, whereas the $V$ primitive can contribute a multiple of
$V$ at the endpoint.

For $X^2$ write the residual letters $a l+b t$. For $Y^2$ they
are $-a l+(b-a)t$ by the substitution. At $C=0$ only the earlier
$XU$ primitive can contribute a pole to these coefficients, giving
$b=-B$ while $b-a=0$. Both remaining primitives are regular there.
Combining the endpoint from $XU$ with these residual integrals gives
$$
 B XU+a\int\big((l+t)X^2-lY^2\big)
 =-2a\big(J(lcc)-J(lxx)+J(xtx)/2\big).
$$
This uses $XU=J(xtx)+2J(txx)$ at the common cutoff. The expression
in parentheses is $21\zeta(3)/16-\pi^2\log(2)/8$ by the
[angular evaluation](../unaligned/one.md#finite-trigonometric-arithmetic).

### Remaining endpoints

At weight one only $xX,cY$ remain as possible letter terms, giving
$X^2/2,Y^2/2$. The primitive multiplying $X$ is odd in $C$.
Even when it has a pole, the upper constant of its product with
$X=\pi/2-\arcsin C$ is rational. The coefficient of $Y$ has at
most a simple pole from differentiating the preceding primitives,
removed by $c$, so its primitive is regular. At weight zero
invariance allows only a multiple of $l+t/2$. Its logarithm at
zero cannot cancel with anything else. Indeed $X,Y,U,V$ are
analytic there and all retained letter integrals of positive
weight are convergent there. Grouped convergence forces that
multiple to vanish. All lower Laurent constants are rational.

The remaining upper constants come only from rational terms and
$X^2,Y^2,Y,V$. Since the original upper primitive has no logarithmic
divergence, the last three can enter only through $V-Y^2/2$.
Indeed this combination has finite limit $-\pi^2/24$ by substituting
$Y$ as the variable, and $Y$ diverges logarithmically. Also
$X^2\to\pi^2/4$. This proves the theorem.

## Replay

The [finite checks](mixed_rings.py) use the trigonometric recurrence
and shuffle products directly, without imposing the symmetry. The
[receipt](mixed_rings.json) lists counts by dimension and cycle size.
Each example gives dimension, doubled powers, doubled tilts and the
four coefficients of (1) before the gamma prefactor, in the order
of the theorem. The checks include the change of all tilt signs
and the relations on unreduced words. They supplement the argument
for all dimensions.

~~~sh
python3 -B mixed_rings.py | cmp - mixed_rings.json
~~~
