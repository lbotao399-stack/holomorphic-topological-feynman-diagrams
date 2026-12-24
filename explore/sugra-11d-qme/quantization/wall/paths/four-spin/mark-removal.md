# Removing all three lowest rows at determinant nine

Keep the [free four-vector equation](four-vectors.md) and the
[metric replacement convention](five-vectors.md). For the pure,
two-spinor and four-spinor coefficients $P,Z,C$ write
$$
              Z'=Z-P^{(1)},\qquad C'=C-P^{(2)}-(Z')^{(1)} .
$$
A superscript counts replacements of the old metric current $D$ by
its spinor partner. As in the [ninth pure lift](../../eleven.md#a-closed-pair-in-all-grades-at-nine),
each monomial of $P$ contains a fourth trace. After the [single-mark descent](one-mark-descent.md)
a further **single order-zero boundary** sets
$$
                         P_6=Z'_5=C'(4)=0 .                       \tag{1}
$$
This includes the products of two marked traces with every placement
of derivatives. The [five-vector choice](five-vectors.md) still gives
$C'(5)=0$. The corresponding six-spinor coefficient is closed for the
abelian-spinor differential through five vectors.

## Take the bracket variation first

Use $F=\partial A$, the spinor bracket $Q=[\Psi,\Psi]/2$ and the
symmetrized traces $C_4=[F,F,F,F]_4$, $B_j=[Q,F,\ldots,F]_{j+1}$
and $E_j=[Q,Q,F,\ldots,F]_{j+2}$ with $j$ explicit $F$ entries in
the last two expressions. The [free variation](five-source.md)
$\delta$ on these coefficients has
$$
 \delta C_4=4\partial B_3,\qquad
 \delta B_3=\tfrac32\partial E_2,\qquad
 \delta B_5=\tfrac52\partial E_4 .
$$
At four spinors truncate the variation. Transport $d_X$ preserves
the spinor number and anticommutes with this left derivation. In
the three rows the equations are
$$
           d_X Z'_5=-\delta P_6,\qquad
           d_X C'(4)=-\delta Z'_5 .                              \tag{2}
$$
These hold on free forms, hence also after polarization, by
[the simultaneous lift](four-vectors.md#lifting-the-inhomogeneous-equation).
In particular $C_4$ is a free closed four-form, while each $B_j,E_j$
is unrestricted. Keep the whole marked traces, including their
relative-order-zero components.

Let $L$ be the first derivative space, $P_{\rm mom}$ the momentum
ring of one slot, and $S_j$ the symbol module of closed $j$-forms,
with $S_0$ the constant module. Write a free $p$-form slot as
$P_{\rm mom}\otimes\Lambda^p L$. The
[translation sequences](../../current.md#integration-and-gradient-shifts)
are
$$
 0\longrightarrow S_j\longrightarrow
 P_{\rm mom}\otimes\Lambda^{j-1}L
 \longrightarrow S_{j-1}\longrightarrow0.                       \tag{3}
$$
The maps use the spatial exterior derivative on the test forms.
After tensoring all slots and positive vector jets and dividing by
total translations these sequences stay exact. Indeed the total
Koszul weight at vector degree $h$ is $45+5h>5+4h$, including the
four lower indices replacing each vector by a closed four-form.
The bound also applies to every tensor of successive subquotients
in (3). In particular all the filtrations below survive integration.
We work first with distinct slots, then project to the required
permutation signs.

### Two through four fourth traces

Start with $r$ slots $C_4$ and $s=8-2r$ old metric currents, where
$r=2,3,4$. The corresponding $Z'_5$ has one slot changed to $B_3$.
The four-spinor terms have one $E_2$ or two $B_3$'s. At each slot
the first two arrows of the variation, with the nonzero numerical
multipliers above, use
$$
 S_4\longrightarrow P_{\rm mom}\otimes\Lambda^3 L
       \longrightarrow P_{\rm mom}\otimes\Lambda^2 L .
$$
By (3) the first arrow is injective and its image is the kernel
of the second. The quotient of the middle slot by that image is
$S_3$.

The pure variation is injective. A two-spinor element in the
kernel has its $B_3$ slot in the copy of $S_4$, since the
$E_2$ projection vanishes. The two-$B_3$ projections are then
the differences of the $r$ copies of the same tensor on
$S_4^{\otimes r}$. Thus the kernel is precisely the image
from the pure row.

At four spinors divide by the image of the two-spinor variation.
The summands with $E_2$ inject into this quotient. Indeed for an
image with zero two-$B_3$ part, project the $i,j$ pair at $i$ to
$S_3$. Only the input with $B_3$ at $i$ can contribute. Its other
changed slot is in the injected $S_4$ at $j$. Taking any $j\ne i$
shows that the input at $i$ already lies in $S_4$, so its $E_2$
image is zero.

Divide further by those $E_2$ summands. Filter the remaining pairs
by the number of slots taken modulo the injected $S_4$. On two
such slots the incoming variation is zero. On exactly one, at $i$,
it has one diagonal copy among the $r-1$ choices of $j$, up to the
ordered signs. These $r$ images are independent. On zero it is the
difference map from $r$ copies to the $\binom r2$ pairs. No further
lower term arises from the previous level since that diagonal map
is injective. Hence the original four-spinor quotient has the
following graded pieces, each with the $s$ old $D$ slots.
$$
\begin{array}{c|c}
 \text{coefficient} &\text{multiplicity}\\\hline
 (P_{\rm mom}\otimes\Lambda^2L)\otimes S_4^{\otimes(r-1)}&r\\
 S_3^{\otimes2}\otimes S_4^{\otimes(r-2)}&\binom r2\\
 S_3\otimes S_4^{\otimes(r-1)}&r(r-2)\\
 S_4^{\otimes r}&(r-1)(r-2)/2
\end{array}                                                        \tag{4}
$$
All of these filtrations commute with transport.

### Quintuple and fourth trace

Here $s=3$. The two-spinor term is $B_5 C_4$ and the four-spinor
terms are $E_4 C_4$ and $B_5 B_3$. Projection of the variation to
the second product is injective by (3). Consequently the
four-spinor quotient has pieces
$$
 (P_{\rm mom}\otimes\Lambda^4L)\otimes S_4,\qquad
 (P_{\rm mom}\otimes\Lambda^5L)\otimes S_3 .                      \tag{5}
$$
The $B_5$ slot is a top form, so its symbol is unrestricted even
though its spatial exterior derivative vanishes.

## Vector cohomology at four

We prove $H^4(d_X)=0$ on each piece in (4) and (5).
On a free slot eliminate its momentum by parts. Its remaining
exterior indices transform by the Jacobian at the point since
the transport of the full integrand integrates to zero. On a
product with only $S_3,S_4$ besides $D$, apply (3) first to
the smallest form degree $j$ among these slots. The long exact
sequence reduces vanishing at degree $h$ to the point test at
degree $h$ with a free test of rank $j-1$ and the integrated test
at degree $h-1$ with $S_{j-1}$. Continue to rank zero, discard
$S_0$ and use the next slot. The initial $h$ is four. In every
row the sum of the nonmetric form degrees is greater than four,
so the integrated remainder has negative vector degree.

For completeness include the homogeneous
[first-jet complement](four-vectors.md#the-coefficient-complex) with
$r\ge1$ old fourth traces. On $2t$ open letters the test tensor
has width at most $t$ since each exterior word has length at
least two. Use all such partitions with $1\le t\le4$ and
$s=7-2r-t\ge0$ at degree four. The scalar is
[absent](lattice-sign.md). This includes the possible homogeneous
$E_4$ with two old fourth traces. The homogeneous terms with no old fourth trace
were treated in the single-mark descent.

Filter each point test by the orders of the remaining $S_3,S_4$
jets. Nonlinear transport lowers these orders. Keep the full action
on all $s$ old $D$ labels. For each passive spatial type $\mu$
of the remaining jets and the undifferentiated test take the
target $\tau=(9-\mu_5,\ldots,9-\mu_1)$ on the vector and $D$
complex. At vector degree $h$ take relative degree $i=h$ and,
when $h\ge3$, also $i=h-3$ for the degree-three linear generator.
The [passive calculation](passive.md#consequence-for-nonlinear-coefficients)
and generation by quadratic fields leave only the first
differential on the quadratic rows in these middle degrees.

For the [labelled test](labelled/#the-quadratic-complex) use the
quadratic quotient $K_i^*$ and the closed two-form symbol
$T_m=\ker(\operatorname{Sym}^m L\otimes L\to
\operatorname{Sym}^{m+1}L)$ at momentum degree $m\ge1$. Every
passive closed $j$-form lies in a potential column of height $j-1$
times a nonempty horizontal strip. Its type has first row at
most $9+i$ since only the $i$ vector polarizations can reduce
that row. Intersect the resulting passive types with the list
obtained from the complement of each type of $K_i^*$ by removing
one box and one nonempty horizontal strip per $D$. This is a
superset of the necessary targets. There is no target with
$s\le1$.

The [calculation](mark-removal.py) takes the $D$ actions successively
with [all labels distinguished](../../../odd/sextic/#taking-the-labels-successively).
For each momentum $m$ on the next label and current coefficient
$M$ starting at $K^*$ it tests
$$
 M^{i-1}\otimes T_{m+1}\longrightarrow M^i\otimes T_m
         \longrightarrow M^{i+1}\otimes T_{m-1},\qquad T_0=0 .
$$
At each step it checks all targets ending there before allowing
a nonzero remainder to continue. The [transcript](mark-removal.log)
counts intermediate highest multiplicities as well as final ones.
$$
\begin{array}{c|rrr|rrrr}
 i & s=2&s=3&s=4&\text{middle}&\text{incoming}&
                    \text{outgoing}&\text{carried}\\\hline
 0&0&0&25&6&0&6&0\\
 1&0&0&72&78&6&72&0\\
 2&18&0&21&642&60&580&2\\
 3&180&0&55&8208&765&7393&50\\
 4&514&161&107&72426&8319&63848&259
\end{array}
$$
The first three columns after $i$ count distinct targets.
At degree four the carried counts $254,2,3$ occur at momenta
$(1),(2),(1,1)$ respectively. The last three coordinates are
absent on every two-label target and eliminated on adding the
third label. No terminal remainder survives. The
[base products and reduction argument](labelled/#ranks) apply to
the original quadratic complex before the successive filtrations.
Both primes exceed the tensor degrees even after replacing dual
slots by exterior fourth powers. Exactness after reduction proves
the characteristic-zero vanishing. This applies through the
finite filtrations in the passive jets and in (4) and (5).

## A common primitive

By (2) the image of $C'(4)$ in the four-spinor quotient is
transport closed. Lift its transport primitive arbitrarily and
call it $U_4$, with four spinors and three vectors. Choosing a
preimage for the residual variation gives $U_2$ with two spinors
and four vectors, and
$$
              C'(4)=d_X U_4+\delta U_2 .
$$
Consequently $\delta(Z'_5-d_X U_2)=0$. Exactness in the
two-spinor row gives $Z'_5=d_X U_2+\delta U_0$ with $U_0$ pure
on five vectors. In (5) the residual is already zero. Finally
$\delta(P_6-d_X U_0)=0$, so $P_6=d_X U_0$ by injectivity.
Average the primitive over the labelled slots with the required
permutation signs.

Evaluate the marked forms and complete $D$ to its full metric
current in $U=U_0+U_2+U_4$. The common skew action on each
whole mark cancels, including on derivatives. The metric variation
is zero by the [metric identity](five-vectors.md#two-adjacent-equations).
Thus subtracting the full exceptional differential $dU$ proves
(1) and removes the corresponding metric replacements. In higher
spinor degree retain the **entire** differential. In particular if
$Y$ denotes the resulting six-spinor coefficient, then through
five vectors
$$
                     d_S Y=-\beta C=0
$$
because all four-spinor inputs there have disappeared. This does
not set the homogeneous $Y$ to zero.

Use the [simultaneous changes](../../twelve.md#the-actual-identity-and-simultaneous-changes)
$-dU,-TU,-T_2U,-T_3U$ at nine through twelve before
[recomputing the matched lifts](matching.md#recomputing-the-lower-solution).
The next rows of $P,Z',C'$ start at eight, seven and six vectors.
The earlier low-row contact tests now have zero inputs. No
two-mark tangent primitive at ten is needed for these rows.
The changes at higher orders remain part of the actual equations.
In particular (1) neither removes the homogeneous six-spinor
coefficient nor settles the full [eleventh spinor source](second-source.md).

~~~sh
python3 -IB mark-removal.py --prime 1009 | cmp - mark-removal.log
python3 -IB mark-removal.py --prime 1013 | cmp - mark-removal.log
~~~
