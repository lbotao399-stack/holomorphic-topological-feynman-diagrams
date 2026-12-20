# Local rigidity on a nonzero field-strength chart

Keep the [flat eleven-dimensional differential](README.md#1-the-two-gradings-and-the-descent)
at fixed nonzero cubic coupling $g$. Use $X=\mu/(1-\nu)$,
$F=\partial\gamma$ and $\nu$, with $X$ unrestricted and
$\partial F=0$. Invert $t=F_{12}$ of the **total** field
strength. Allow formal series in $\nu$ and its jets, with
polynomial jet coefficients localized only at $t$. Work modulo
holomorphic total derivatives, without explicit spacetime coordinates.

Let $D$ be signed arity, counting $X,F$ once, $t^{-1}$ negatively
and $\nu$ zero times. Principal weight $W$ on order-$l$ jets is
$2l-2,2l-1,2l$ respectively. The differential $Q_g$ raises $D$
by one and preserves $W$. Denote the resulting integrated
cohomology by $H^D_{\rm loc}$.

**For every integer $k\ge1$,**
$$
 \boxed{\displaystyle
 (H^D_{\rm loc})_{10k-5}=0\qquad(D\ge3+2k).}
 \tag{1}
$$
The first two degrees control the choices and obstructions, respectively,
in the [local quantum master equation](orders.md). No linear
invariance hypothesis on the cocycle is needed. An invariant
primitive can be chosen for the subgroup $S(U(2)\times U(3))$
preserving the splitting into the first two and last three coordinates.

## From potentials to field strengths

Use auxiliary cost $C=D+W$, and give each exterior generator
resolving a total derivative cost one. The [horizontal bound](puncture.md#1-total-derivatives-on-the-puncture)
applies to the present complex. Indeed fix the total number of
density slots first. A density or unrestricted vector slot is
free over its own momentum variables. Polarizing the remaining
slots after filtering by nonconstant-form letters therefore
leaves positive Koszul homology only with no density or vector
slots. With $n$ differentiated two-forms and exterior degree
$i>0$ the cited dimension shifts give $n+i\le5$ and raw jet
cost $2n$. Thus the total cost is at most $10-i\le9$.
The filtration at fixed density count is finite. This works
also without localization.

We need an injection **modulo derivatives**. Suppose a homogeneous
density $L$ of $D\ne0$, $C>6$ is a total derivative in formal
potential fluctuations about
$f=t_*\,dz_1\wedge dz_2$, $t_*\ne0$, with $F=f+\partial\gamma$
and arbitrary fluctuations. Write its integrated first variation
at fixed $\nu$ as
$$
 \delta X^a E_a + \tfrac12\delta F_{ab} E^{ab},\qquad
 E^{ab}=-E^{ba}.
$$
Here $a,b$ are tensor slots. Use any extension off the closed-form
relations before differentiating, then impose them again.
The potential variation gives $D_aE^{ab}=0$ and the vector
variation gives $E_a=0$, where $D_a$ is the total derivative.
Both are identities in the Laurent ring. Indeed Taylor expansion
at $t_*$ is injective there, and the polynomial Poincaré primitive
realizes every closed Taylor coefficient of a two-form by a
potential. One must allow variations transverse to the rank-two
locus.

The Koszul cycle $E^{ab}$ has raw cost $C$ since undifferentiated
$F$ costs zero. At exterior degree two the preceding sharper bound
is $2(5-2)=6$. Consequently $E^{ab}=D_c H^{cab}$ for a totally
antisymmetric tensor $H^{cab}$ with Laurent coefficients. By
homogeneous scaling of $X,F$ together,
$$
 D L\equiv X^a E_a+\tfrac12 F_{ab}E^{ab}
      \equiv-\tfrac12(D_cF_{ab})H^{cab}=0 .
$$
Here and below $\equiv$ denotes equality modulo total derivatives.
Division by the signed arity proves the injection. It concerns
the integration quotient before taking $Q_g$ cohomology.

## Translation ascent and the linear action

In (1), $C\ge12k-2$.
Use the [translation ascent and conjugation](README.md#1-the-two-gradings-and-the-descent).
Explicitly solve $d_K\xi_{j+1}=-Q_g\xi_j$ from an integrated
cocycle represented by $\xi_0$. Every positive horizontal cycle
used in the ascent has cost $C+1>9$ including its exterior labels.
After conjugation the coefficient of each exterior word of length
$j$ is an absolute cocycle of degrees
$$
 (D+j,\ 10k-5-2j),\qquad 0\le j\le5 .
$$
It suffices to kill these cocycles in absolute cohomology.
The [density pairs](README.md#4-restore-the-density-and-bound-the-cost-in-jets)
reduce the absolute calculation to divergence-free $X$ and $\nu=0$.

For any traceless linear vector field, insertion in the odd
linear vector jet has anticommutator with $Q_g$ equal to its
infinitesimal action up to the common sign. This follows by
differentiating $-X\cdot D X$ and $-\mathcal L_X F$ in that
direction, including their jets. Insertion extends over $t^{-1}$.
In particular every absolute class has a representative invariant
under the circle assigning weight $3$ to planar covectors and
$-2$ to transverse covectors. Each nonzero character is contracted
by insertion divided by its infinitesimal eigenvalue. Apply this
to the coefficients separately, with no action on exterior labels.

Use the [absolute chart comparison](README.md#2-restriction-to-the-rank-two-background).
It retains all planar Hamiltonian vector fields, their translations
included, and the de Rham complex of the punctured $t$ line.
The latter contributes at most one additional linear vector
slot from $dt/t$. On the restriction let $w$ be the signed
number of constant forms and $r$ the sum of $l-1$ over vector
slots of Taylor order $l$, including this possible diagonal slot.
Count weights on the input tuples before the moving-frame substitution.
The diagonal slot has circle weight zero and the moving frame
preserves each planar Taylor order. Therefore
$$
 2r-w=10k-5-2j,\qquad 3r+6w=0 .
$$
So $j=0$ or $5$. The vector count $v$ and order sum obey
$$
\begin{array}{c|ccc}
 j & w & v & r\\ \hline
 0 & 1-2k & D+2k-1 & 4k-2\\
 5 & 3-2k & D+2k+2 & 4k-6
\end{array}
$$

## Exterior powers at arbitrary order

The planar Hamiltonian of an order-$l$ vector is a binary form
of degree $l+1$ modulo constants, of dimension $l+2$.
All vector coordinates anticommute. There are at most two
translations, three planar linear letters, the one extra diagonal
letter and four quadratic letters. Every higher letter costs at
least two in $r$. Hence
$$
 r\ge 2v-3\cdot2-2\cdot4-4=2v-18 .
$$
Already at the smaller degree $D=3+2k$, exterior degree five
would require $4k-6\ge8k-8$, impossible for $k\ge1$.
At exterior degree zero the larger degree would require
$4k-2\ge8k-12$, excluding $k\ge3$. The smaller degree requires
$4k-2\ge8k-14$, excluding $k>3$. Each increase in $D$ raises the lower bound by two.

In its equality case $k=3$, there must be $dt/t$ and thirteen
planar letters of total Hamiltonian weight ten. Every planar
letter of Hamiltonian degrees one through three occurs and
four of the five quartic letters occur. The full exterior
powers are trivial on $SL_2$. For the remaining factor
$$
 \Lambda^4\operatorname{Sym}^4\mathbb C^2
     \cong(\operatorname{Sym}^4\mathbb C^2)^*
$$
the diagonal weights are $-4,-2,0,2,4$. It has no scalar.
The planar linear action on its cohomology is zero by Cartan
insertion. Since the finite-dimensional cochain representations
in this weight are completely reducible, this term cannot
contribute to cohomology.

## The two low weights

It remains to compute the planar complexes at $r=2,6$.
Here is a direct calculation on the **absolute** complex,
independent of the relative calculations at
[weight two](../curvature-coupling/second-order/README.md#planar-calculation)
and [weight six](../curvature-coupling/third-order/uniqueness/README.md#the-puncture-with-translations).
For planar coordinates $p,q$, take the exterior words in
$p^i q^j$ of positive polynomial degree, with cost $i+j-2$
and diagonal weight $i-j$. The two translations bound every
polynomial degree by $r+4$. Keep diagonal weight zero since the
diagonal linear Hamiltonian contracts every other weight.
For each pair remove the two letters and put their bracket
at the front of the remaining word, using
$$
 \{p^i q^j,p^m q^n\}=(in-jm)p^{i+m-1}q^{j+n-1},
$$
discarding constants. Multiply by $(-1)^{u+v}$ for positions
$u<v$ starting at zero, then use the sorting sign. This computes
the chain boundary dual to the cochain differential up to its
overall sign. Below each chain dimension is the rank of the
boundary **out of** that degree.

| $r$ | Quantity | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | Dimension | 1 | 7 | 22 | 44 | 59 | 50 | 25 | 7 | 1 | 0 | 0 |
| 2 | Rank | 0 | 1 | 6 | 16 | 28 | 31 | 19 | 6 | 1 | 0 | 0 |
| 6 | Dimension | 1 | 17 | 100 | 326 | 671 | 916 | 842 | 510 | 188 | 35 | 2 |
| 6 | Rank | 0 | 1 | 16 | 84 | 242 | 429 | 487 | 355 | 155 | 33 | 2 |

Adjacent ranks exhaust every dimension. Tensoring with the
de Rham complex of the punctured line preserves this vanishing.
This proves (1) by undoing the translation conjugation.
All projections to the two gradings are coefficientwise.
Averaging the primitive over the stated compact group preserves
the Laurent denominators since $t$ transforms by a character.

[Integer elimination](orders.py) · [output](orders.log).
Run `python3 -B orders.py | diff - orders.log`. The replay
uses cross-multiplication and removal of common divisors,
checks the square of each boundary and enumerates the degree
conditions through $k=64$. The inequalities above apply to all $k$.
