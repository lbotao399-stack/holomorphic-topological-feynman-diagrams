# Restoring the old skew slot in thirteen metric factors

Use the [sixth consistency equation](dvol.md) with $B$ the
spinor hexagon. Denote the prescribed skew pairing here by
$B_{\rm skew}$ to distinguish it from that operation. In the
projection to thirteen metric factors **at six vectors**,
one can take
$$
 \pi_{13}P_2(0,V_{\rm ct})=0 .
$$
The two remaining extra-cut terms $B\Delta_{3,1}+B\Delta_{2,1}$
need only the following original products and cuts:
$$
  E_2D^5\text{ on }D,\qquad E_4D^4\text{ on }D,\qquad
  E_4D^4\text{ on }E_4 .                                         \tag{1}
$$
Here $F=\partial A$ is a skew first jet, $Q=[\Psi,\Psi]/2$ is
the spin bracket and $E_j=[Q,Q,F^j]_{j+2}$ uses the
[symmetrized vector trace](../four-spin/five-source.md).
Derivatives on the old products are unrestricted. The eight
trace substitutions below compute the entire metric projection
of the indicated cuts from the unreduced eighteen-label kernels.

## The pole correction on a common mark

For a common $E_2$ or $E_4$ first integrate derivatives off
the **whole** mark. Do the [six-vector comparison](../four-spin/contact-match.md#six-vectors)
on its two independent adjoint labels with no derivative on
either bilinear. The common coefficient can be tested by an
independent field and then restored, as in the [two-label
test](../four-spin/contact-defect.md#the-independent-six-vector-test).
At this step the physical old first jets and all scalar
coefficients are left out of the spatial degree of the probe.

The first hexagon on two different spin pairs carries a single
exterior column of five spatial derivatives, by the [simplex
formula](../oriented.md#the-simplex-identity). There are no
transport sites at this count, and no current polynomial on
the cut flags. The same is true of the hexagon Hessian against
the spinor Jacobi tensor, which has no derivatives either.
The other Hessian is absent on these two pairs. The
[rational lift](../four-spin/ten-principal.md#the-two-hessians)
acts on colour alone. The Laurent coefficients and the term
$d_g^S L$ used in moving the pole therefore stay in this
exterior column. Indeed the gauge differential is linear
equivariant and only distributes the given derivatives.

The regular addition to $L$ can be made in the same column.
At fixed total derivative degree the linear group acts on
the finite spaces of the [local primitive](../four-spin/contact-match.md#six-vectors)
and the relevant Taylor coefficients. Project the solution
to the isotypic component of $\Lambda^5$ on the derivative
indices. This commutes with the gauge differential, the
two local grades and the pole map. If a translation is
eliminated on an integrated expression its substitution
is linear in the momenta, so the same statement holds.
Use the calculation on the independent scalar tests before
restoring their physical tensor coefficients.

Consequently the difference $\Delta_6$ in [(3) of the contact
comparison](../four-spin/contact-match.md#moving-the-pole)
has relative order at most one on its remaining spin pair.
In fact the final hexagon contributes a determinant on five
new skew arguments. Its incoming currents use only these
arguments. The old exterior column, after any linear
substitution, is at most linear in the difference of the
surviving momenta by alternation. This applies separately
to the finite residue and the ordinary term. The correction
$W$ of that comparison is zero at this count.

On the independent inputs $\Delta_6$ has at most ten skew
labels and is in the [evaluation kernel](../four-spin/few-labels.md).
Thus an exterior degree $2m$ in it requires $m\ge7$.
At relative order $l\le1$, negative transpose forces
$m-l$ odd, hence $m-l\ge7$. It follows that $\Delta_6=0$
in the output quotient. Take $V_6=0$ on the common mark.
The seventh equation uses the induced transport of this
choice and the [separate seventh comparison](../four-spin/contact-match.md#the-contact-at-seven).
No value of $V_7$ enters $P_2(0,V_{\rm ct})$ at six.

## The cuts which do not contribute

There are exactly twenty-six skew slots at this output,
so each surviving cycle must have exactly two letters.
On $B_3B_3D^3$ one of the two symmetrized triples is
intact on every extra skew cut. Restoration of its skew
label inserts that whole triple on one index line. This
cannot make a length-two cycle. It applies also to the
pole primitive on independent labels: its order on a
bilinear differentiates the whole triple upon substitution.
Thus the remaining $V_6$ is invisible in this projection.

On $E_2 C_4D^3$ an uncut $C_4$ is excluded. Cutting it
leaves an intact triple. On $E_2D^5$ a cut inside $E_2$
retains all five metric spectators. After removing them
there are only sixteen active skew labels. The extra
cut terms of [the independent calculation](dvol.md#the-extra-cut)
are evaluation-kernel coefficients also after restoring the
two test labels and the extra skew slot within this mark.
At sixteen labels this means zero formally. This leaves
exactly (1).

## Coefficients for the three substitutions

Use the three old test slots of the eighteen-label kernel
as follows. Write them temporarily as $A,B,C$ in the table
only. A word denotes its ordinary **vector trace**. The
letters $x,y,z$ stand for other active skew matrices.
The left factor of the table is a factor of the incoming
kernel. Each unshown cycle must be a metric pair.
The second factor gives the normalized symmetric trace
from the old mark. Its three or four physical letters
$f,g,h,i$ (or just $f,g$) stand for the polarized old
first jets. The slots common to the first two factors
are contracted with the inverse of $B_{\rm skew}$.
On a $D$ cut the third old probe is simply replaced by
the remaining first jet from that metric, including the
left product derivative. In the last four lines it is
the third common slot $C$.

| Incoming trace factors | Symmetric trace | Retained pairings | Coefficient per pairing |
|---|---|---|---:|
| $AB$ | $ABfg$ | $fg$ | $31/6$ |
| $ABxy$ | $ABfg$ | $fg,\ xy$ | $1/6$ |
| $AxBy$ | $ABfg$ | $fx,\ gy$ and $fy,\ gx$ | $1/12$ |
| $AB$ | $ABfghi$ | all three pairings of $f,g,h,i$ | $1/30$ |
| $AB,\ Cx$ | $ABCfgh$ | all three pairings of $f,g,h,x$ | $1/30$ |
| $ABCx$ | $ABCfgh$ | all three pairings of $f,g,h,x$ | $31/240$ |
| $ABxCyz$ | $ABCfgh$ | $yz$ with any of the three pairings of $f,g,h,x$ | $1/240$ |
| $AxByCz$ | $ABCfgh$ | the six bijections of $f,g,h$ with $x,y,z$ | $1/480$ |

Use permutations of the old test names and retain the signed
cyclic reversal convention. These are colour coefficients
only. Apply them to each labelled cut with its own original
heat weight, power of $t$, sign and Taylor coefficient. The
$D$ cut differentiates $B_{\rm skew}(F,F)/2$, including both
placements. A cut on $E_4$ uses all four possible $F$ slots.
No heat or symmetry divisor is included in the table.

For completeness consider the incoming cycles containing
the test slots. With two slots on the marked trace, different
incoming cycles would concatenate their two nonempty remnants
and at least two old jets into a cycle longer than two. In a
common cycle let $r,s$ count the letters between the slots on
the two arcs. After contraction there are at most two cycles
on $r+s+j$ letters for $E_j$. Thus $r+s=0,2$ at $j=2$,
and $r+s=0$ at $j=4$. This gives the first four lines.
For a cut on the fourth mark there are three test slots and
three remaining old jets. If the tests lie on $c$ distinct
cycles then at most $4-c$ cycles can result. Indeed the first
attachment of each distinct incoming cycle joins it to the
old trace and each further attachment can split at most once.
If $c=2$ this allows only one surviving incoming letter.
If $c=1$ there are one or three surviving letters with at
most two in each uninterrupted arc. Up to permutations and
reversal these are the remaining lines.

In the [wall convention](../../heat.md) the skew restriction
of $\operatorname{Tr}_{\rm ad}/30$ is the vector trace.
The skew adjoint gives fourteen copies and the spinor gives
sixteen, as follows by squaring a rotation in a single plane.
The inverse pair on matrix endpoints is consequently the
projector
$$
       \tfrac12(\delta^i_l\delta^k_j-\delta^{ik}\delta_{jl})
$$
in an orthonormal frame, with $i,j$ and $k,l$ the two
row-column pairs. For example, tracing two adjacent test
slots gives $(16-1)/2$ on the connecting identity,
and putting one intervening skew letter gives $1/2$ on
that letter. Averaging the two adjacent placements and
the one opposite placement gives $(2\cdot15+1)/6=31/6$.
The [replay](channels.py) expands both joins on each common
slot, counts an empty vector loop as sixteen, and averages
the cyclic orders of the symmetric trace. It checks the
same contraction against independent coordinate-plane
evaluations in dimensions six and eight. The table specifies
the remaining tests and does not set their incoming
coefficients to zero.

~~~sh
python3 -IB channels.py | cmp - channels.log
~~~
