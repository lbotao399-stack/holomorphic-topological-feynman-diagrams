# Internal check of seven sections of Paper III

I compared the two level-36 files, the two quantum-brane files, the
physical-curvature statement, and the stationary and cycle supplements
to their mathematical sources and existing independent replays. This is
an internal review of the abbreviated arguments and conventions. I
contributed to several underlying calculations, including the lift,
the character counts and the spinor ideal. Those calculations are
also covered by separate reviews linked below. I did not repeat the
large archive builds for this check. The [marked bulk annulus](2026-12-13-annular-source.md)
is a separate problem.

## Ten columns

[Statement](../../papers/III_holography/sections/coherent_lift.tex) ·
[Supplement](../../papers/III_holography/sections/coherent_lift_supplement.tex) ·
[Full coefficient audit](2026-12-13-colour-gram.md)

The sign in $Q_x f$ agrees with the body of the paper since
$-\sum_i[\phi^i,\beta_i]$ has the $\beta_i$-first term positive.
After removing $h$ from the linear part of $B(f)$ the two remaining
cubic words sum to zero by cyclically rotating the *flavour* labels,
without rotating any open path. The $y$ variation instead gives
$\sum_i(\phi^i y B(\beta_i)-B(\beta_i)y\phi^i)$.
Ordering the odd links first gives exactly the additional column
sign $(-1)^j$. Centrality on the active set allows the inverse
Gram element to pass the positive one. This matters both for
deleting a row and for grouping the inverse entries into two
alternating minors before imposing physical meson relations.

For the telescoping correction the $r$th endpoint gives
$(-y)^r x^{9-r}-(-y)^{r+1}x^{8-r}$ in ordered connection slots.
Thus adding the boundary recovers the specified pure ordinary
seed. No sign is supplied by permuting the even $x,y$ themselves.
The row sums of Choices, Words and Classes are respectively
$20\,924\,487$, $15\,211\,619$ and $263\,433$. Multiplying the
first and third columns by the row number $j$ before summing gives
$127\,113\,300$ deletions and $2\,144\,151$ distinguished-row
choices. Recomputing the final count gives
$$
 633+13\,116\,(409\,113)+
 \sum_{j=1}^9 \mathrm{Words}_j(9+j)!
 =3\,524\,041\,247\,232\,241\,753\,941 .
$$
This counts summands before coincidences. The vacuum factor is
$\prod_{r=0}^{17}(r+2)!/r!=18!\,19!$.
The finite-flavour existence statement at three flavours does not
enter this expansion.

## Quantum branes

[Statement](../../papers/III_holography/sections/quantum_brane.tex) ·
[Supplement](../../papers/III_holography/sections/quantum_brane_supplement.tex) ·
[Contact](2026-12-13-quantum-brane.md) ·
[Negative modules](2026-12-13-negative-rows.md) ·
[One flavour](2026-12-13-one-flavour.md) ·
[Persistence](2026-12-13-persistence.md)

Consuming the undifferentiated ghost uses every odd direction.
Consequently the other derivatives in $F^A$ hit top fields, and
cannot hit outputs of another $F^B$. The constant-ghost-free
coefficient of the square on a polynomial $v$ gives
$q_{\rm ph}^2v=-F^AL_Av$. On $c_\circ^Av$ it gives
$q_{\rm ph}F^Av-F^Aq_{\rm ph}v=0$ with the left derivative convention.
On the endpoints, the cross terms in $[\Delta,J_A]$ give the negative
generator on each column and positive right action on each row.
This verifies the cancellation on joint invariants. The extra term in
stabilization is an empty action only modulo the empty antifield
relations. The multiplier $N!$ is for the unnormalized integral.

For $J(u)$ the generator degree is $u(N+u)$. The gap to the next
degree is $N+2u+1>N+1$. A product with one $(N+1)$-minor thus
detects every independent target copy through the diagonal scalar
block. No splitting assumption for arbitrary extensions of ideals is
needed. The surviving subsets have minimum total odd weight
$$
 (2u-1)+\sum_{i=2}^{k}(2i-1)=k^2+2u-2 .
$$
Their other weights differ by twice a partition size in the
$(k-1)$ by $(u-k-1)$ rectangle. This gives exactly the displayed
Gaussian polynomial, including $k=1$.

In the marked-product step the exclusion of a newly produced bare
ghost uses the bivalent resistance argument independently of the
odd-coordinate prohibition on consuming an incident bare ghost.
The grounded insertion leaves the extra gauge ghost untouched.
For the swaps the three signed primitives differentiate to
$W_0+W_1$, $W_1+W_2$, $2W_2$. Their coefficients $1,-1,1/2$
give $W_0$, so $+2m^2H$ cancels the negative residual.
The marked correction is essential for the exceptional class.
A graded dimension equality by itself would not show lifting of
prescribed cocycles.

Independently let $w,p$ be totals of three odd and two even counts
with $2w+3p\le24$. There are 61 total pairs. Each contributes
$\binom{w+2}{2}(p+1)$ ordinary weights or
$\binom{w+2}{2}(2-\mathbf1_{p=0})$ canonical ones, giving 2,978 and
1,995 respectively. Enumerating the criterion in the statement
gives 606 canonical isomorphisms. Of these, 20 are the two choices
of the nonzero jet axis times the ten weak compositions of three
into three parts. In those cases the displayed Young-symmetrizer
tests give nonzero minors $-3,-6,-54$. The other 586 have empty
auxiliary kernel rows. The 1,389 remaining charges have positive
survival bounds. Summing the degree table in the
[level calculation](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/one-flavour/levels.md)
recovers $35\,076$ and $1\,814\,578$ at level 24. These results use
the absolute boundary fan as input.

## Stationary superspace and the physical class

[Physical statement](../../papers/III_holography/sections/physical_curvature.tex) ·
[Stationary supplement](../../papers/III_holography/sections/stationary_supplement.tex) ·
[Spinor orbit](2026-12-13-spinor-orbit.md) ·
[Stationary body](2026-12-13-stationary-body.md) ·
[Antifield lift](2026-12-13-stationary-lift.md)

The matrix in the supplement includes $1/24$ on the six-index
Clifford term. Thus $\mathrm i M/48$ gives $\mathrm i/1152$ on
that term and 24 times this value on the two-index term.
The two absent creator indices on the generic spinor force a null
two-plane in the kernel and reduce both traces to the quotient of
dimension seven. For signed eigenvalue parameters $x,y,x+y$ put
$u=x^2+xy+y^2$. Then
$\tr M^2=4u$ and $\tr M^4=4u^2$. This remains true with nilpotent
part by triangularization. A pointwise identity suffices because
the rational Gröbner check has squarefree initial ideal. The open
chart dimension is $1+5+10+7=23$, so the codimension is nine.
After taking the Koszul cohomology of nine regular generators only
two exterior directions remain.

For the stationary forms the derivative-of-ghost argument uses the
independence of the parameter jets modulo the physical Euler ideal.
A lowest positive spinor degree $j$ in the five-form would require
a coefficient of exterior degree $5-j$ annihilated by every
$q^\mu$. The common kernel begins at degree eleven. This supplies
closure at all spinor degrees. For the descent the first component
has degrees $(3,8)$, each subsequent pair $(p+1,10-p)$ sums to
eleven, and the potential terminal residual at $p=11$ has zero
kernel because no exterior degree twelve exists.
For lifting off the stationary quotient the positive ghost Euler
identity is needed after the first antifield. If a term contains
$j$ differentiated or undifferentiated ghost factors, multiplying
their Euler derivatives by the ghosts recovers $j$ copies after
integration by parts. The spinor shift can insert at most four
vacuum ghosts per surviving letter, ensuring polynomial jet order
at each resulting arity. The coefficient $-\beta_{\rm ph}/192$
is consistent with the trace normalization of $X_8$.

I checked the use of the metric test in the main statement against
the source conventions. I drafted the separate metric-transfer
supplement, so this review is not independent verification of that
file. The unit symbol used for $J$ has no $(\mathrm i/2\pi)^4$
multiplier. The term $-(2\pi)^4\beta_{\rm ph} C X_8$ therefore
yields $a\beta_{\rm ph}/24$ on the tested minor.

## Cycle and phase

[Cycle supplement](../../papers/III_holography/sections/cycle_supplement.tex) ·
[Second order](2026-12-13-curvature-square.md) ·
[Insertion calculation](2026-12-13-curvature-cube.md)

The revised translation argument correctly distinguishes two steps.
In the integrated problem the five total momenta have their Koszul
resolution. For a tensor product of independent slots, embedding one
factor into a free module gives a short exact sequence. The middle
term is free in total momentum since the free factor's momentum may
be used to eliminate it. The long exact sequence improves the
vanishing range by one per such factor, capped at five. This applies
also when testing the inclusion into potential slots, since the
quotient by the field-strength symbols is the maximal momentum
ideal and embeds in the polynomial ring.

For the absolute summand $(8,15)$ no momentum constraint remains.
Transport at the independent marked slot forces all five translations
and zero momentum order there. The remaining counts give at most
$2-b$ momenta and require pole orders $3,4$ at potential counts
$1,3$ respectively. Neither is possible. For $(13,5)$ the argument
uses both the puncture and the row of Laurent monomials with ten
negative exponents. In the latter the three strings of dimensions
$(1,1),(1,2,1),(1,1)$ have ranks $(1),(1,1),(1)$, exhausting the row.
The proof of the puncture reduction, including moving frames and
the Čech filtration, is in the cited local primitive calculation.

For the current equation the rank $147$ is a joint rank. The two
individual ranks $140,71$ therefore remove seven additional directions
when imposing divergence on the differential kernel. It is the
separate test ranks $358,74$ on the output representations that
promote the exact equalities to polynomial identities.
If the Hamiltonian vector action is $\epsilon j$, $\epsilon=\pm1$,
the primitive current is $-\epsilon P$. The mixed bracket gives
$-(P\circ j+j\circ P)$ with no additional factor of two. Hence
$$
 (-60480)\left(128-\frac{928}{5}\right)
 =3\,483\,648=252\cdot24^3 .
$$
From $g=-a^3$, $\lambda=a\beta_{\rm ph}/24$,
$\beta_{\rm ph}^3=\kappa_{11}^4/(256\pi^{10})$ and
$\hbar=2\kappa_{11}^2/\sigma$, the combined coefficient in units
$g\hbar^2/\pi^{10}$ is
$$
 -\frac{63}{256}-\frac{252\sigma^2}{1024}
 =-\frac{63}{256}(1+\sigma^2).
$$
It vanishes at $\sigma=\mathrm i$. This is a pairing on the specified
cycle. The calculation does not show that the full two-loop class
is determined by this pairing.

The paper review identified two points now reflected in the sections.
The marked brane argument excludes producing as well as consuming a
bare ghost. The cycle argument uses independent marked momentum on
absolute cochains. The internal supplement reference to the density
calculation was also corrected. I checked that the section reference
labels are unique, the bibliography keys are present, and the repository
keys resolve to existing files in this checkout. I did not rebuild
both complete manuscripts for this section review.
