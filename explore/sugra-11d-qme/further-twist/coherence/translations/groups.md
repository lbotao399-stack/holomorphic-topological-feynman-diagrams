# Absolute and integrated classes with all vector jets

Fix the [ten field-strength opens](../README.md), $g\ne0$,
and put $D=d_\Delta+Q_g$ for the simplex plus tree differential.
Allow all jets of the vector $X=\mu/(1-\nu)$, the density
fluctuation $\nu$, the one-form potential $\gamma$ and the
scalar $\beta'=\beta+X^a\gamma_a$. The slot $a$ pairs the vector
and covector. Coefficients use the same localized field strengths
and density completion as in the [potential calculation](../scalar.md).
Write $d$ for signed field arity plus simplex degree and $W$ for
principal weight. Integration divides by all total derivatives.

## Exterior degree

For odd $W$, the [translation resolution](../potentials.md#passing-to-integrated-potentials)
gives the following cohomology of integrated potentials:
$$
 \mathbb H^d_W=
 \bigoplus_{\substack{0\le j\le5\\\mathrm{exterior\ degrees}}}
  \Lambda^j\langle\tau_1,\ldots,\tau_5\rangle
       \otimes(\mathbb H_{\rm abs,pot}^{d+j})_{W-2j}.              \tag{1}
$$
Here the $\tau_i$ represent the five coordinate derivatives and
the absolute group is computed before integration. For the
[Hamiltonian insertions](../quantum.md#closure-under-the-heat-contacts)
$\mathcal I_i$ let $L=\mathcal I_i\partial_{\tau_i}$, with the
five basis directions paired with the exterior differentials.
The map to integrated classes is
$\Phi=\operatorname{pr}_{\tau=0}e^L$ followed by integration.
On cochains
$$
 [L,\tau_i]=\mathcal I_i,\qquad [L,\mathcal I_i]=0,\qquad
 \Phi(\tau_i y)=\mathcal I_i\Phi(y).
$$
In particular every nonzero direction acts injectively on
the $j=0$ summand. It kills the $j=5$ summand, which is exactly
the cohomology of [differentiated vectors](../scalar.md#translation-comparison).
Exterior multiplication here refers to the resolution, with
no product of integrated functionals assumed.

Use $k=m+3n$ for the monomial $\lambda^m u^n$ with curvature
parameter $\lambda$ and $u=\hbar^2$. In this section $n$ in
a pair $(q,n)$ denotes planar cohomological degree.
The three spaces have
$$
 d=3+2k+e,\qquad W=10k-5,\qquad
 e=-1,0,1\quad\text{for generators, actions, defects respectively}.
$$
Only $j=0,5$ can contribute, since absolute weight must be
a multiple of five. The result is

| $k$ | Generator | Action | Defect |
|---:|---|---|---|
| 1, 2 | 0 | 0 | 0 |
| 3 | 0 | $j=5$, scalar Gelfand–Kalinin–Fuks | 0 |
| 4 | 0 | $j=0$, Metoki | 0 |
| 5 | 0 | $j=5$, Metoki with the linear factor | 0 |
| 6 | $j=0$, planar weight 22 with the linear factor | 0 | 0 |
| $\ge7$ | 0 | 0 | 0 |

Each nonzero entry has dimension one **per parameter monomial**.

## Computation of the extra summand

At $j=0$ write $A^N_{W'}$ for absolute field-strength cohomology.
Equation (3) of the [scalar calculation](../scalar.md#two-contributions-from-absolute-cochains)
takes the quotient of $A^d_W$ by $\kappa A^{d-3}_{W+5}$ and
adds the kernel on $A^{d-2}_{W+5}$ of multiplication by
$\kappa=Q_g\beta_0$. On the [decomposable orbit](../cohomology.md#the-orbit-and-the-planar-degrees)
the planar weight $r$ and total $n+q$ obey
$r=2W'/5$, $n+q=N+r/2$. The base degree $q$ is one of
$0,4,9,13$, each with multiplicity one. In particular
$$
 \begin{array}{c|cc}
        &r&n+q\\ \hline
 A^d_W&4k-2&4k+2+e\\
 A^{d-2}_{W+5}&4k&4k+1+e\\
 A^{d-3}_{W+5}&4k&4k+e .
 \end{array}                                                     \tag{2}
$$
The last row matters only if the first one survives. The
[filtration by jet count](../cohomology.md#the-orbit-and-the-planar-degrees)
has no further differential after the base calculation.

* At $k=1,2,3$ the first weights $2,6,10$ vanish. The scalar
  weights $4,8,12$ leave just eight, with planar degrees seven
  and ten. The only possible entry is $(0,10)$ at $k=2,e=1$.
  It is killed by the base differential of length four, as shown
  below.
* At $k=4$ weight fourteen has degrees $9,12$. Only $(9,9)$
  fits, for the action. An incoming differential would require
  $(5,12)$ and an outgoing differential a planar degree below
  nine. Both scalar neighbours have acyclic weight sixteen.
* At $k=5$ both eighteen and twenty are acyclic by the
  [relative ranks](area.md#other-weights-used-in-the-calculation).
* At $k=6$ weight twenty-two has degrees $9,12$. Here $(13,12)$
  gives precisely the generator. No incoming source has higher
  planar degree and no outgoing target has higher base degree.
  Weight twenty-four is acyclic, including the possible preimage
  under $\kappa$ at $n+q=23$.
* At $k=7$ the minimum relative planar degrees, subtracting at
  most three linear slots, are thirteen and twelve on the first
  two rows. At $k=8$ they are seventeen and sixteen. These are the
  [four high-degree tests](area.md#other-weights-used-in-the-calculation).
  Independently the order-eight scalar action would require at
  least twenty planar slots of weight 32. The
  [three possible profiles](../verify/translation_cutoff.py)
  have weight-zero and weight-two multiplicities
  [$(5,5),(35,35),(6,6)$](../verify/translation_cutoff.log),
  giving zero singlets.
* At $k\ge9$ the planar degrees are at least $4k-12,4k-13$.
  The capacities $2,3,4,5$ in Taylor orders zero through three
  imply $r\ge3n-30$. The second row would require $8k\le69$
  and the first $8k\le64$.

For the transgression let $A_7$ be the
[planar seven-cochain](../scalar.md#the-planar-gelfandkalininfuks-class).
It has both translations, no linear slots and is invariant
under the planar frame changes. Use the
[transgression form](../potentials.md#the-first-class-is-a-central-product)
$T$ with $dT=P-C$, where $P$ is the square trace of the
planar curvature and $C$ is the corresponding base form.
Here $d$ acts on the orbit page. Since $A_7P=0$,
$$
 d(A_7T)=A_7 C,\qquad
 (A_7 T)|_{\rm fibre}=\tfrac13 A_7\operatorname{tr}(M^3)
$$
for the linear planar jet $M$. Thus $(0,10)$ maps nontrivially
to $(4,7)$, since $[C]\ne0$. No earlier differential enters
either term or leaves the source. This completes (2). For $j=5$
the [earlier table](../scalar.md) applies without change.

## Multiplication before integration

Let $\alpha_9$ represent the base degree-nine line and let
$A_9$ be the [Metoki cochain](../planar.md#a-representative-with-one-list-of-polynomial-degrees).
The absolute order-four class has $(N,W')=(11,35)$ and
leading term $\alpha_9 A_9$ on the orbit page. Multiply by
the [degree-seven class](../potentials.md#the-first-class-is-a-central-product)
$H=T(P+C)+L$ in that calculation, where $L$ there is a base
primitive of $C^2$. The representative $A_9$ contains both
translations. This kills $P$ and the trace of $M$ times the
planar curvature. Consequently the first base term of
$\alpha_9 A_9 H$ in cohomology is
$$
 \frac13 [\alpha_9 C]\otimes[A_9\operatorname{tr}(M^3)]
 \quad\text{at }(q,n)=(13,12).
$$
The product on the base is nonzero by Poincaré duality on the
compact oriented circle bundle over $\operatorname{Gr}(2,5)$
to which the orbit retracts. The jet counts add as $18+7=25$.
There is no higher differential and the scalar preimage at
weight 16 vanishes. Applying the five insertions to this
**absolute** product at $(18,35)$ gives the integrated
order-five line at $(13,45)$.

The same computation with the [weight-22 area class](area.md)
in place of $A_9$ starts at $(N,W')=(7,55)$ and gives $(14,55)$.
Its image without any insertion is the sixth-order generator.

## Test at the origin

The order-four class vanishes on every chart, where only
$q=0,1$ are present. To test for a polynomial representative,
pull back to the [full frame](../cohomology.md#the-frame-test).
Pairing with a nine-cycle detecting $A_9$ leaves the base
degree-nine class. It survives on the planar frame bundle
since a source in base degree five is absent, and its pullback
to $SL_5$ is injective by the indicated Leray–Hirsch argument.
In the scalar extension a preimage would require planar degree
seven and weight sixteen, with relative degree four or seven.
Both vanish. A polynomial term with $w\ge0$ copies of the
constant field strength on the frame must satisfy $2r-w=W'$,
where the linear connection contributes zero. Neither
$2\cdot14-w=35$ nor $2\cdot16-w=40$ is possible. Thus no
polynomial representative exists. The same argument applies
to every nonzero first insertion by (1), since the resolution
preserves polynomial coefficients.

For the generator use the degree-nine weight-22 pairing in
the [same top frame test](../cohomology.md#the-frame-test).
The base and three vertical linear slots give the nonzero
degree-sixteen class on the planar frame bundle. Weight 24
has no degree-seven preimage. The equations $2\cdot22-w=55$
and $2\cdot24-w=60$ likewise exclude a polynomial lift.
For both classes the [two-row calculation](../../puncture.md#1-total-derivatives-on-the-puncture)
at odd weight shows that the last alternating Čech term in
degree nine is necessary. A class missing it would reduce to
the polynomial row.

~~~sh
python3 -B ../verify/translation_cutoff.py | cmp - ../verify/translation_cutoff.log
~~~
