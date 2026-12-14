# Independent check of the two-flux residue and its noncentrality

Use the [regular symmetry extension](../../explore/twisted-holography-N4/symmetry/extension.md),
with $v_1,v_2$ the tangent odd vectors, $P=v_1v_2$ and
$F=PU$ the unit flux. The [replay](2026-12-13-flux-extension.py)
takes all five relevant exterior generators in the order
$v_1,v_2,d\bar w_1,d\bar w_2,d\bar w_3$. Coefficients on
the tangent plane are arbitrary functions, differentiated
symbolically. This test uses the unsuspended product followed
by $\Delta$ and differential $\bar\partial+N\Delta(F\,\cdot)$
on divergence-free fields. Changing both signs to the Schouten
convention of the [bulk calculation](../../explore/twisted-holography-N4/annular-ward/backreaction.md)
negates the binary result and leaves the triple result below
unchanged.

## Raw sign

Take $A=w_i f(x)$ and $B=w_j g(x)$ with no normal odd variables.
Write
$$
 X_f=(\partial_1 f)v_2-(\partial_2 f)v_1,\qquad
 H=\partial_1 f\,\partial_2 g-\partial_2 f\,\partial_1 g.
$$
Then $X_f X_g=PH$. With the angular primitives $a_i,b_{ij}$
of (3) in the calculation, the lifted fields are
$A+NX_f a_i,\ B+NX_g a_j$.
In fact $\bar\partial(X_fa_i)=-X_f w_i U$.
Taking $\Delta$ of their product gives the first-order term
$$
 NH(w_j a_i-w_i a_j)=-N H\bar\partial b_{ij}.
$$
For the second order one first gets
$-N^2 P H a_i a_j=N^2 P H b_{ij}U/2$ **before** divergence.
Adding the differential of $NH b_{ij}$ removes the first term
and adds $N^2\Delta(P H b_{ij}U)$.
Since $\partial_{w_k}U=-3\bar w_k U/s$, the final result is
$$
  -\frac{N^2}{2}\sum_k\epsilon_{ijk} X_H\,\partial_{w_k}U .
$$
The replay verifies all six distinct permutations and the
three zero products when the normal indices coincide.

For the general even inputs of the calculation the same factor
$3/2$ can be checked by tangent rank. The numerator product
$(\Delta L_A)(\Delta L_B)$ can only retain one tangent vector
from each factor, giving $1/2$ exactly as above with $\alpha_i$
and $\beta_j$ in place of $f,g$. In $F\Delta Z$ the two-vector
primitive is killed. Only the tangent divergence of $Z_1$
survives. This is
$\sum b_{ij}(\partial_1\alpha_i\partial_2\beta_j-
\partial_2\alpha_i\partial_1\beta_j)$ by commutation of mixed
derivatives, giving the additional one. The exterior degree
kept by the intervening $\bar\partial$ signs is essential.
Normal powers of degree two or more vanish in the angular
class. For a single normal power use
$w_i\partial_{w_k}U=-\delta_{ik} U+\bar\partial\partial_{w_k}a_i$.
The potential correction differentiates one of $\alpha_i,\beta_j$
in $w_k$ at zero and hence contracts a symmetric second
derivative with $\epsilon_{ijk}$. This proves that only the
linear regular symbols in the normal variables can contribute.
On the projective generators the $x$ derivatives of those
symbols are constant directions or normal Euler components.
The latter give $d\theta_i d\theta_k$ or $d\theta_j d\theta_k$
in the angular dictionary. These are symmetric and the same
alternation kills them, agreeing with projective splitting.

## An invariant triple bracket

Take the three pairwise commuting regular inputs
$$
      A=w_1 x_1^2/2,\qquad B=w_2 x_2,\qquad C=w_3 x_2 .
$$
In the preceding convention the first residue is
$-N^2v_2\partial_{w_3}U/2$. Multiplication by the regular
part of $C$ uses
$w_3\partial_{w_3}U=-U+\bar\partial\partial_{w_3}a_3$.
In the Laurent module the regular action is the ordinary
binary action, and $\Delta(x_2v_2)=1$. Hence with the
Schouten bracket as well,
$$
       [\widehat C,[\widehat A,\widehat B]]
                        =\frac{N^2}{2}\,U                    \tag{1}
$$
for the indicated lifts. Here $U$ has **no** tangent vector.
It corresponds to $-dx_1dx_2$ under the
[Laurent identification](../../explore/twisted-holography-N4/dictionary/REPORT.txt).
Its nonzero coefficient survives in the primary cokernel
when $N\ne0$, since only form degree one is removed.

Even the value at $x=0$ of the degree-two tangent volume
coefficient in (1) is independent of the chosen lifts.
The Laurent kernel is abelian and the three regular inputs
act on it by their usual first derivatives. At the origin
$A$ and all its first derivatives vanish. Each of $B,C$
acts there only by a multiple of $w_i\partial_{v_2}$.
The same statement holds on arbitrary Laurent polynomials
with normal odd generators. An inner change of lift of $A$
thus reaches the outer bracket with $\partial_{v_2}^2$,
which is zero. An inner change for $B$ has already vanished
there, and changing $C$ adds no term because the inner
bracket lies in the abelian kernel. This argument applies
to representatives since the regular actions preserve the
removed subspace. Equivalently in form language the inner
variation at the origin is divisible by $dx_2$ and the
outer variation supplies another $dx_2$.

Thus even on this three-generator subalgebra the bracket
of the lifts cannot be made central. This conclusion uses
the punctured classical primary complex and does not require
a claim about the full quantum bracket.

[Exact output](2026-12-13-flux-extension.json)

~~~sh
python3 -B 2026-12-13-flux-extension.py | cmp - 2026-12-13-flux-extension.json
~~~

## The physical commuting currents

I also checked the [quadratic current comparison](../../explore/twisted-holography-N4/symmetry/current-extension.md).
For cyclic $i,j,k$, write
$\partial_{\theta_i} C=\gamma^i-\theta_j\beta_k+
\theta_k\beta_j+\theta_j\theta_k b'$.
With $\theta$ on the left, taking the coefficient of
$\theta_j\theta_k$ in half its trace square gives
$\operatorname{Tr}(\gamma^i b'+\beta_k\beta_j)$.
The inverse pairing and the metric cancel its physical normalization
and give the odd derivation $h\partial_{\theta_i}$ on $C$.
On $\gamma^j b'+\beta_k\beta_i$ the two variations
$h\beta_k b'$ and $-h\beta_k b'$ cancel for $j\ne i$ in that
cyclic order. The other cyclic choice reverses both, and
the self-variation vanishes. Moving the odd derivation past $d$
gives the sign of $-d(h\partial_{y_i}G_p)$.

Here is a direct check that the symbol ambiguity cannot remove
the obstruction even if unrestricted Schouten cycles are allowed.
High closed polynomial forms are detected by replacing the
single trace by a central superfield and polarizing its factors.
An arbitrary coefficient times coordinate differentials has
exterior derivative equal to a product of exact one-forms.
The Euler contraction therefore gives the claimed span.
For a difference of symbols, test first one homogeneous degree
in $(w,v)$, since the output degrees on these forms are distinct.
Moving the inner $Y_i=dz_i$ through $I_A$ in $d I_A d$ leaves
the term with both $Y$ factors uncontracted equal to zero
by $d^2=0$, at order two in the base derivatives.
The other coefficients at this order are
$Y_j[I_A,Y_i]$ with the ordinary graded signs and the base
derivatives $\partial_j\partial_i$. Normal ordering separates
the left multiplier $Y_j$ from the term with $i,j$ exchanged.
One may choose $Y_j$ even and $j\ne i$ in every case.
The divergence term only differentiates the input once in
the base, so all these commutators must vanish.
Testing arbitrarily high degrees suffices, as repeated
commutators with a free commuting coordinate strip its
differential orders, then multiplication by large powers of
that coordinate is injective. Thus every positive-degree
symbol is fixed, and the degree-zero ambiguity is constant
by the flux differential. The earlier non-splitting calculation
applies unchanged, with the two signs of the physical regular
symbols canceling.

Finally, with the factorial pairing the two contributions to
the divergence of the displayed projective generator are
$-2\theta_i$ and $2\theta_i$. Its action on the chiral sector
gives the numerator of (7). The normal one-fermion pairing
at degree $p-1$ requires the extra divisor $p+1$.
On $y_2^p$ the requested coefficient $p/(p+1)$ cannot agree
with any polynomial in $p$ on the entire sequence of lengths.
This separate test concerns the extracted states. It requires
no change in the generating-form argument.
I replayed all 36 matrix tests and 846 chiral tests against
the [recorded result](../../explore/twisted-holography-N4/symmetry/current-extension.json).
