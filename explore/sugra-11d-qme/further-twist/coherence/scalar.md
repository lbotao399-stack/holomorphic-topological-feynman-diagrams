# The scalar potential at orders three and five

Use the [ten opens and compatible simplex forms](README.md)
of the further twist at fixed cubic coupling $g\ne0$. In addition
to the vector $X=\mu/(1-\nu)$ and density fluctuation $\nu$,
keep the one-form potential $\gamma$ and the scalar
$\beta'=\beta+X^a\gamma_a$, where $a$ is a vector slot.
Use all their jets except the constant vector $X_0$. As before,
allow Laurent coefficients in the indicated entries of the
constant field strength $f=(\partial\gamma)_0$, and formal series
in the density. Integrate modulo total derivatives within these
jets. All coefficients are finite jet polynomials with those
denominators at each density count.

Write $\mathbb H^d_W$ for the linear cohomology with differential
$d_\Delta+Q_g$ on these integrated potentials. Here $d_\Delta$
differentiates simplex forms, $Q_g$ is the tree variation, $d$ is
signed field arity plus form degree, and $W$ is principal weight.
The letters $X,\nu,\gamma,\beta'$ have signed arities $1,0,1,2$
and weights $-2,0,-3,-5$. Each derivative adds two to the weight.
For order $k\ge1$ in the [quantum equation](quantum.md),
$$
 \boxed{\begin{aligned}
 \mathbb H^{2+2k}_{10k-5}&=\mathbb H^{4+2k}_{10k-5}=0,\\
 \dim\mathbb H^{3+2k}_{10k-5}
 &=\begin{cases}1& k=3,5,\\0&\text{otherwise}.\end{cases}
 \end{aligned}}                                                  \tag{1}
$$
Both nonzero classes restrict to zero on each open and require
the tenfold intersection in alternating Čech cochains.

## Translation comparison

Allow $X_0$ temporarily. The [odd insertions](potentials.md#passing-to-integrated-potentials)
$\mathcal I_i$ become differentiation in $X_0^i$ at fixed
$\beta',\gamma,\nu$. They satisfy
$\{Q_g,\mathcal I_i\}=-D_i$ for total derivatives $D_i$.
On coefficients independent of $X_0$ this gives
$Q_g=-X_0^aD_a+Q'$, with $Q'$ independent of $X_0$. Modulo
derivatives the differential is $Q'+D_aX^a$, the second term
acting by multiplication. Projection to the coefficient of
$X_0^1\cdots X_0^5$ modulo derivatives anticommutes with the
differential, using the [sign for simplex forms](cohomology.md#removing-translations).

For **odd $W$ or $W>10$**, positive Koszul homology of the five
total derivatives vanishes in the resolution of integrated
weight $W$. In exterior degree $i$ the jets have weight $W-2i$.
Without vector slots use the [vertical calculation](potentials.md#passing-to-integrated-potentials)
on the unrestricted $\beta',\gamma,\nu$ jets. At spatial degree
$j$ the Euler contraction divides by $W-10+2j$, nonzero also
for $W>10$.

To restore $v$ polarized differentiated vector slots, use the
exact sequence from the momentum ideal into the polynomial ring
in one slot, with constant quotient, tensored by the vector fibre.
The middle term has zero homology in positive Koszul degree by
shifting the free momentum by the derivatives on all other slots.
Passing to the constant quotient raises Koszul degree by one.
Equivalently the connecting map wedges with $d_HX$ for spatial
differential $d_H$. Its coefficient has weight zero. After all
$v$ shifts the vertical divisors are $W-10+2v+2j$, again nonzero.
This calculation is valid on polynomial, intersection and
all-negative Laurent coefficients, and passes to graded slot
symmetries.

Two consequences will be used.

1. The integrated inclusion into unrestricted potentials is
   injective. Its image is the common kernel of the five
   $\mathcal I_i$. In fact filter by the number $s$ of $X_0$
   letters. For a divergence witness whose highest term has
   more such letters than the divergence itself, the top
   coefficient is a Koszul cycle in degree one at shifted
   weight $W+2s$. Subtract a full Koszul boundary to lower
   $s$. This proves injectivity and strictness of the filtration
   on divergences. On the associated graded, the five insertions
   are ordinary exterior contractions. Thus a joint kernel
   element with $s>0$ has zero leading class. Reduce $s$ again.
   This characterization is natural for restrictions.
2. Filter the absolute jets by total arity minus $s$. The first
   differential is transport, the horizontal complex in degree
   $5-s$ of the Koszul resolution. The preceding vanishing leaves
   only the integrated top coefficient, giving
   $$
      \mathbb H^d_W
        \cong (\mathbb H_{\rm abs,pot}^{N})_{W'},
        \qquad N=d+5,\quad W'=W-10 .                         \tag{2}
   $$
   The filtration in each total degree has only six levels.
   This summand also injects into the cohomology of integrated
   unrestricted potentials by the [translation exponential](potentials.md#passing-to-integrated-potentials).
   For unrestricted jets the same horizontal calculation uses
   the free vector slots directly.

## Two contributions from absolute cochains

Write $A^N_{W'}$ for absolute field-strength cohomology on the
puncture, before integrating. The [potential splitting](potentials.md#the-scalar-differential)
leaves just the scalar $\beta_0$ with
$$
 Q_g\beta_0=\kappa=\tfrac12 X_0^a X_0^b f_{ab} .
$$
Take the coefficient of $\beta_0$ in this model. Its kernel
and image on cohomology give the exact sequence
$$
 0\longrightarrow
 \frac{A^N_{W'}}{\kappa A^{N-3}_{W'+5}}
 \longrightarrow(\mathbb H_{\rm abs,pot}^{N})_{W'}
 \longrightarrow
 \ker\!\left(\kappa:A^{N-2}_{W'+5}\longrightarrow A^{N+1}_{W'}\right)
 \longrightarrow0 .                                            \tag{3}
$$
For $d=3+2k+e$, with $e=-1,0,1$, use
[the decomposable orbit](cohomology.md#the-orbit-and-the-planar-degrees).
Let $r$ count Taylor order minus one on each planar vector,
$n$ be planar cohomology degree and $q$ de Rham degree on
the orbit. The latter can be $0,4,9,13$, once each.
$$
 \begin{array}{c|cc}
          & r & n+q\\ \hline
 A^N_{W'}       &4k-6&4k+5+e\\
 A^{N-2}_{W'+5} &4k-4&4k+4+e
 \end{array}
$$
The base differential of length $l\ge2$ has bidegree $(l,1-l)$
in $(q,n)$. The number of letters other than $f$, including
overlap degree, is absolute total arity plus $r/2$ on surviving
terms. As in the orbit calculation this excludes later
differentials in the original jet filtration.

* At $k=1$ the planar weights $-2,0$ have degrees
  [two and five](verify/check_ham.log), [zero and seven](verify/check_central.log).
  The first line gives $(4,5)$ at $e=0$. The scalar coefficient
  at $e=-1$ has $(0,7)$ and maps isomorphically onto that line
  by the [Chern–Simons product](potentials.md#the-first-class-is-a-central-product).
  At $e=1$ it has $(9,0)$. Multiplication by the translation
  area gives $(9,2)$, nonzero. The only possible incoming
  sources would have base degrees one and five respectively,
  both absent, and there are no outgoing targets.
* For $k=2,3,4$ the first line has [acyclic weights](planar.md)
  $2,6,10$. The second has $4,8,12$. Only eight contributes,
  in planar degrees seven and ten. The only match is $(9,7)$
  at $k=3,e=0$. An incoming arrow needs $(5,10)$ and there
  is no outgoing target. Multiplication by $\kappa$ lands at
  weight six. Thus the class maps isomorphically to its scalar
  coefficient in (3).
* At $k=5$ the first line gives just $(13,12)$ at $e=0$ by
  the [Metoki calculation](cohomology.md#the-surviving-entry).
  Weight sixteen is acyclic, so the class survives in (3).
* At $k=6$ the required planar degrees at weights eighteen
  and twenty are at least fifteen and fourteen. Removing the
  degree-zero or degree-three scalar factor of $\mathfrak{sl}_2$
  leaves relative degree at least twelve and eleven respectively.
  At $k=7$ the second line needs relative degree at least fifteen
  at weight twenty-four. The ranks below exclude all three.
* The exterior capacities $2,3,4,5$ in vector orders zero
  through three give $r\ge3n-30$. In the first line
  $n\ge4k-9$, excluding $k\ge7$. In the second line $n\ge4k-10$,
  excluding $k\ge8$.

This proves (1). On a single chart only $q=0,1$ can occur,
excluding both exceptional entries.

## The relative ranks

Use the [relative exterior chains](planar.md#exterior-chains).
The rows list consecutive dimensions and ranks of the maps
to the previous degree, starting at the indicated degree.
Zero chains at the ends are suppressed.

| $r$ | Start | Dimensions | Outgoing ranks |
|---:|---:|---|---|
| 4 | 3 | 2, 4, 2 | 0, 2, 2 |
| 8 | 3 | 5, 13, 17, 18, 14, 4 | 0, 5, 8, 9, 9, 4 |
| 12 | 3 | 9, 38, 80, 126, 134, 74, 16, 2, 1 | 0, 9, 29, 51, 75, 59, 15, 1, 1 |
| 16 | 3 | 13, 84, 274, 592, 835, 719, 363, 110, 21, 1 | 0, 13, 71, 203, 389, 446, 273, 90, 20, 1 |
| 18 | 12 | 9, 1 | 8, 1 |
| 20 | 11 | 540, 85, 3 | 458, 82, 3 |
| 24 | 15 | 1 | 1 |

The [raising calculation](verify/check_positive.py) uses primes
251 and 1009. At weight twenty the projection to 109 target
profiles suffices for rank at least 458, already $540-82$.
Each quotient basis is valid over the rationals by the full
raising pivots. Adjacent lower bounds exhaust every displayed
degree except $14-9-4=1$ at $(r,n)=(8,7)$. The Euler
characteristic at eight is $-1$, forcing equality.
The linear Lie algebra filtration adds the scalar factor at
degrees zero and three. With just one surviving relative degree
there is no further differential. [Rank log](verify/check_positive.log)

## The planar Gelfand–Kalinin–Fuks class

Here is a two-profile representative at weight eight.
Use the [transvectants](planar.md#a-representative-with-one-list-of-polynomial-degrees)
$T_j$ in plane coordinates $p,q$. On the first two linear
Hamiltonians $L_1,L_2$ take the Poisson bracket $\{L_1,L_2\}$.
Multiply it by the following expressions on the remaining inputs.

* On Hamiltonian degrees $(1,1,3,3,4,4,6)$ use cubics $C_1,C_2$,
  quartics $D_1,D_2$ and sextic $S$. The factor is
  $$
   \begin{aligned}
   &9T_3(C_1,C_2)T_6(T_1(D_1,D_2),S)\\
   &\quad -T_6\!\left(T_2(T_1(C_1,C_2),T_1(D_1,D_2)),S\right).
   \end{aligned}
  $$
* On $(1,1,4,4,4,4,4)$ take the five quartics as columns in
  $$
   20160\det\!\left(\partial_p^i\partial_q^{4-i}D_j\right)_{
                     0\le i\le4,\ 1\le j\le5}.
  $$

Extend by alternation and zero on other degree profiles.
On $(q,p,q^3,pq^2,q^4,p^3q,p^6)$ the value is $447897600$.
The [integer calculation](verify/check_gkf.py) finds 51 nonzero
values on 216 diagonal-weight-zero words, kills all 202 raising
images and all 48 incoming boundaries. Other diagonal weights
vanish by invariance. Appending this row raises the degree-seven
rank from 9 to 10 at both primes. Since 9 is already the exact
rational rank, this detects the nonzero class. [Output](verify/check_gkf.log)

For an absolute test retain the quadratic Hamiltonians as well.
The [integer chain](verify/area7.txt) uses one coefficient per
line followed by seven pairs of digits. A pair $ij$ denotes
$p^i q^j$. Order by polynomial degree and then by the power of $p$,
and wedge from left to right. The 1686 terms have coprime
coefficients. All 2796 occupied coordinates of the boundary vanish.
This gives the following [absolute pairing](verify/area7.log)
with the displayed representative,
$$
 -37\,248\,857\,468\,928\,000 .
$$
Both profiles are necessary for this representative to be closed.
On the boundary of
$(q,p,q^3,pq^2,pq^3,p^2q^2,p^3q,p^4)$
their contributions are
$5\,016\,453\,120-5\,016\,453\,120=0$.

## Necessity of the last overlap

The horizontal calculation in (2) works for both Čech rows.
As in the [two-row comparison](../puncture.md#1-total-derivatives-on-the-puncture),
a cocycle without the degree-nine Čech component could be
replaced by a polynomial one. This would give a polynomial
absolute potential representative by (2).

Use the [full-frame test](cohomology.md#the-frame-test) on
$SL_5$, taking the constant field strength to the transported
planar area. For $k=3$ project first to the $\beta_0$ coefficient
of weight twenty. The planar seven-class involves no linear jets.
Pairing it with a detecting cycle leaves the pullback of the
base degree-nine class. This survives on the planar frame bundle,
since an incoming arrow from the degree-three fibre would require
base degree five. It pulls back injectively to $SL_5$ by the
same Leray–Hirsch argument. On polynomial coefficients, a term
with $w\ge0$ background forms has weight $2r-w$, since the
frame connection is linear. The required $2\cdot8-w=20$
is impossible.

For $k=5$ restrict the entire scalar complex to the frame.
There $Q_g\beta_0$ is the planar translation area. The component
detected at base degree sixteen and planar degree nine, weight
fourteen, could be killed only from planar degree seven and
weight sixteen. This group is zero by relative degrees four
and seven in the table. Neither the ordinary term nor its
possible scalar partner can arise polynomially, since they
would require respectively $2\cdot14-w=35$ and $2\cdot16-w=40$.
This excludes a polynomial representative in potentials for
both orders.

~~~sh
python3 -B verify/check_positive.py | cmp - verify/check_positive.log
python3 -B verify/check_gkf.py | cmp - verify/check_gkf.log
python3 -B verify/area7.py | cmp - verify/area7.log
~~~
