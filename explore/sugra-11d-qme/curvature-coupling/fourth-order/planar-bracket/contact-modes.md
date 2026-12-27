# Polynomial probes of the four-, six- and eight-loop contacts

Use the Hamiltonian labels of the [planar symmetry calculation](symmetry.md).
Write $s=\lambda g$, $d=-\operatorname{tr}M^2/2$ and
$V=(\operatorname{tr}M^3)^2$ for the normal endomorphism $M$.
Keep the sign of the [master equation](all-orders.md#the-scalar-equation),
with the cyclic left-nested tree and all positive-loop terms on
the same side.

## A background isolating a bare four-loop response

Fix the two inputs $w^3,z^{12}$, let $H$ be any third Hamiltonian
and extract order $s^6$. Put $u_6=[V^2]c_6$ in the [integrated
bulk coefficient](soft_distinct.md). Two rational numbers from the
[theta integrals](reduced.log) and the [one-mark insertion](projections.log)
respectively are
$$
 \frac{c_1 c_5/26-c_6+u_6V^2}{d^3V}
 =\frac{75342974677}{158275188684112500},\qquad
 \frac{1875129833153}{156\cdot10551270898887468750}
 =\frac{1875129833153}{1645998260226445125000}.
$$
The first equality is a polynomial coefficient identity after
cancelling $d^3V$. The three contributions at that order are
the following entries times
$3\cdot12\cdot13!\,\partial_w^{11}\partial_z^2 H$.

| Contribution | Coefficient |
|---|---|
| Binary Jacobiator | $\dfrac{75342974677}{158275188684112500}d^3V-u_6V^2$ |
| All two-loop graphs with corrected vertices | $-\dfrac{75342974677}{158275188684112500}d^3V+\dfrac{1875129833153}{1645998260226445125000}V^2$ |
| Bare four-loop graphs | $\left(u_6-\dfrac{1875129833153}{1645998260226445125000}\right)V^2$ |

Indeed [equation (2)](symmetry.md#why-two-fixed-inputs-reach-the-entire-plane)
gives the first row. For a degree-fourteen alternating contact
with incoming areas $x=[01],y=[12],z=[20]$, the coefficient
of $\tau^3$ at $(\tau,1,2\tau)$ equals twice its coefficient
of $x y^{11}z^2$. The $w^3$ test kills every higher power
of the first momentum. At this order the other soft monomial
$x^2 y^{11} z$ takes thirteen derivatives of $z^{12}$ and vanishes.
The response on the Hamiltonian labels is therefore
$-3\cdot12!\,\partial_w^{11}\partial_z^2 H$ times the soft coefficient.
The [soft four-loop integral](soft_distinct.md) gives
$$
 [\tau^3]\,(384/\pi)^2\mathcal O_4(x)
 =\frac{1875129833153}{10551270898887468750}-156u_6 .
$$
It fixes the last row, and the [theta insertion](projections.md#eliminating-the-unknown-action-coefficients)
gives the middle one. This separates the loop counts before
combining them. Lower curvature orders in the unextracted bracket
are retained by (2) of the symmetry calculation.

On the [real family](line_six.md#real-normal-backgrounds)
$d=1,\ V=9t^2$, two different cancellations occur.

* At
  $V=253082325948270390/605666936108419\in(417,418)$
  the entire two-loop row vanishes. The positive-loop signal in
  this test is **purely the bare four-loop integral**.
* At
  $V=75342974677/(158275188684112500\,u_6)\in(177,178)$
  the binary row vanishes. The two-loop and four-loop rows are
  individually nonzero and opposite. This value is transcendental.

These are cancellations in the order-six Jacobi test. They differ
from the [zeros of the individual binary coefficient](line_six.md).
For every $V\ne0$ the four-loop row alone reaches all polynomial
Hamiltonians as $H$ varies, by integrating monomials eleven times
in $w$ and twice in $z$.

## Balanced waves and higher-loop measurements

Let $C(x,y,z)$ be a scalar four-wave contact in the planar
heat prescription. Take momenta $p,q,r,-p-q-r$ so
$x=[p,q],y=[q,r],z=[r,p]$ with $[p,q]=p_wq_z-p_zq_w$.
The fourth momentum changes with each differentiated input.
This extracts jets of the **balanced multiplier**, with no
derivatives of an outgoing exponential.

For nonnegative integers $i,j,k$ apply
$$
 \left.
 \big(\partial_{p_w}\partial_{q_z}-\partial_{p_z}\partial_{q_w}\big)^i
 \partial_{q_w}^{j}\partial_{p_w}^{k} C
 \right|_{p=q=0}.
$$
For all $r$ the result is
$$
 \boxed{\displaystyle
 (-1)^k i!j!k!
 \frac{(i+j+k+1)!}{(j+k+1)!}
 [x^iy^jz^k]C\ r_z^{\,j+k}.}                                    \tag{1}
$$
For the proof, let the paired differential operator in parentheses
act once on $x^a y^b z^c$. It gives
$a(a+b+c+1)x^{a-1}y^b z^c$. The contraction between $y$ and
$z$ alone vanishes since the two derivatives both see $r$.
Thus lower powers of $x$ die. Any leftover $x$ also vanishes
after setting $p_z=q_z=0$. The remaining powers are
$y=q_w r_z$ and $z=-p_w r_z$, proving (1).
In particular this probe does not require a fit of the unknown
cubic coupling at the measured order.

On $d=0$ take $C$ to be the whole positive-loop sum, including
corrected vertices. Write $b_3=-323/675675$. The
[contact identities](sixth_contact.md) give the following
values of (1) after extracting $(s^3V)^{L/2}$ at total loop order $L$.

| $L$ | $(i,j,k)$ | Balanced derivative |
|---:|---:|---:|
| 4 | $(7,5,2)$ | $-26921889792\,r_z^7/143$ |
| 6 | $(7,11,2)$ | $8792473830948864000\,u_6 r_z^{13}$ |
| 6 | $(13,5,2)$ | $19010735218324395786240000\,u_6 r_z^7$ |
| 8 | $(13,11,2)$ | $-4843229754017117686201948569600000000\,u_6^2 r_z^{13}$ |

For instance the first six-loop row follows from
$-78 b_3 u_6$ multiplied by $7!11!2!21!/14!$.
That row has eight input terms in the binomial expansion of (1).
The four raw coefficients before these factorials have determinant
zero in the two-by-two array indexed by $i,j$.
The six-loop measurement includes the marked four-loop and
two-loop contributions. It leaves the [bare six-loop period](sixth_contact.md#the-undetermined-direction)
undetermined.

## Verification

The [independent monomial calculation](symmetry.py) expands all
nested derivatives directly with the two odd bracket coefficients
kept as an unordered pair. It checks (2) of the symmetry calculation
on $w^3,z^m$ through $m=26$ with polynomial third inputs. It also
expands all 20,579 determinant tests through area degree 26, reads
the graph and line logs separately and verifies the two sign
intervals by [rational bounds on $\pi$](soft_distinct.md).
The [output](symmetry.log) uses only the Python standard library.

~~~sh
python3 -IB symmetry.py | cmp - symmetry.log
~~~
