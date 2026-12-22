# A local gauge calculation at a zero of the creation coefficient

Use the two-species formal open-path module without empty pairs, with the lower Borel acting by the mixed trace. Let $p$ count its open paths. Keep all cycles, positive skew jets and three relative momenta. Near a zero of a binary quadratic in the [local insertion](local.md), the **full gauge cohomology** is a tensor product over the current jets. This controls the transport test on the stalk before taking global sections. A cohomology class from sheaf degree one requires a separate argument.

## Choosing a frame

The first rotation acts on a two-dimensional space. Identify its spin-one parameters with traceless endomorphisms, so the upper, diagonal and lower coefficients act by creation, one-end substitution and double contraction. This follows from $[C,X]=H$, $[C,H]=2U$ in the [singleton calculation](radical.md), where $C$ is mixed trace and $X$ appends the fresh symmetric singleton. In $H$ the two new ends cannot contract with one another because the fresh letter is skew. The remaining terms contracting two old ends cancel in the commutator. Thus $H$ extends one old path by the new letter. The diagonal simultaneous action is also a one-end substitution.

Use the three [orthogonal axes](tail.md#three-independent-momentum-directions), with the relative axes on the spinor slots given by the signs
$$
    (-,-,+,+),\qquad (-,+,-,+),\qquad (-,+,+,-).
$$
Each first-rotation axis is semisimple with distinct eigenvalues, since its trace square is nonzero. Write $i$ for the axis with vanishing creation coefficient at the chosen point. The lower Borel preserves the second line. In a local frame the vanishing of the upper entry of the matrix for $i$ means that the varying second line is an eigenline at this point. Take the **other eigenline** as the first line throughout a neighborhood, normalizing the frame to determinant one. This choice is regular off that other line. The matrix for $i$ now has zero lower entry **identically**, and its upper entry has a simple zero. Shrink the neighborhood to make the other two upper entries units. The three singleton directions on the second rotation remain independent.

Write $r_j$ for the four spinor momenta, $\varepsilon_j$ for the signs of axis $i$ and $P=\sum_{\substack{1\le j\le4\\\text{spinor slots}}}\varepsilon_j r_j$ for its relative momentum. The sum is over the ordered spinor slots. A common translation of the four momenta cancels in $P$. In the gauge differential a fresh skew momentum $k$ on slot $j$ substitutes $P+\varepsilon_j k$ and subtracts the original value. On polynomials in $P$ alone the degree-$d$ Taylor term therefore has the skew action
$$
      \sum_{\substack{1\le j\le4\\\text{spinor slots}}} \varepsilon_j^d\,\Gamma_j,
$$
where $\Gamma_j$ acts on slot $j$. Odd $d$ gives the chosen axis, even $d$ gives the diagonal simultaneous action. Neither has a double contraction in this frame. This parity calculation concerns every positive Taylor order, not only the first.

In the [fourth-momentum convention](bundle.md#the-bundle-of-formal-coefficients) one can instead use $P'=\sum_{\substack{1\le j\le3\\\text{retained slots}}} (\varepsilon_j-\varepsilon_4)r_j$. Every coefficient in this sum over the first three slots is either zero or $c=-2\varepsilon_4$. The degree-$d$ operator is then
$$
 \sum_{\substack{1\le j\le3\\\text{retained slots}}} (\varepsilon_j-\varepsilon_4)^d \Gamma_j
 = c^{d-1}\left(
     \sum_{\substack{1\le j\le4\\\text{spinor slots}}} \varepsilon_j \Gamma_j-\varepsilon_4
     \sum_{\substack{1\le j\le4\\\text{spinor slots}}}\Gamma_j\right).
$$
It uses the same axis and diagonal actions. Both conventions give the same single-axis space with its filtration by open derivative degree, since their difference on conservation is a multiple of the total spectator momentum.

## The local subcomplex

Keep just $P$ among the three relative momenta. Of the three one-letter open columns with a first spatial derivative keep only the direction for $i$. Keep **all** higher jets even on a single letter, and every longer path. This is a gauge subcomplex.

* Positive splitting turns a higher jet on a single letter into a two-letter word and vanishes on a first jet. On longer paths it stays on that path.
* Creation of a first-jet column is confined to direction $i$. A one-end substitution extends an existing word by one letter and cannot produce a singleton.
* Neither operation touches an already closed cycle or creates a new one. Positive splitting acts on each cycle by its own cyclic differential.

For the inclusion into the full complex filter first by the spatial derivative degree off the closed cycles, including all spin momenta. On the full complex this degree cannot increase. A new cycle moves at least one derivative out of the open part. At fixed degree filter by $p+l$, where $l$ is relative momentum order. The only terms preserving this second filtration are splitting and first-order creation. Take splitting first. The cyclic and open calculations leave the two closed currents with all their jets, and exterior first-jet words. Removing the two transverse first-jet singleton columns just deletes these two exterior columns on this page. Indeed splitting on a path of spatial weight at least two is unchanged, including on its one-letter term.

The inclusion on the resulting page adds the two transverse momentum and singleton pairs with invertible creation coefficients. For each pair the reverse Koszul operator divided by that coefficient and the positive total degree contracts the nonconstant part. Hence the inclusion induces a quasi-isomorphism in every open spatial degree on the associated complex and also on the full filtered complex. The same holds on each truncation by open spatial degree. All filtrations are finite at fixed total weight. On the subcomplex the open differential preserves its spatial degree and acts independently of the cycles. Thus on gauge cohomology the associated open-degree pieces are the actual open gauge groups tensored with the entire cyclic cohomology, with graded permutation symmetry. Their linear spatial types are bounded by the [single-axis Koszul calculation](local.md#local-calculation), including the image condition at a root.

## Translation and transport

For a positive vector field at the point, the order-$d$ Taylor variation on the spinor factors of a polynomial in $P$ differentiates $d$ times in $P$ and supplies the vector-slot momentum
$$
         \sum_{\substack{1\le j\le4\\\text{spinor slots}}}\varepsilon_j^d r_j
         =
         \begin{cases}
               P,&d\text{ odd},\\
               -P_{\rm old},&d\text{ even}.
         \end{cases}
$$
Here $P_{\rm old}$ is the total momentum on the old gauge slots, both open and closed. In Fourier variables the inserted field momentum also occurs in the second line. Its pairing with the field polarization vanishes by zero divergence. Equivalently the same term vanishes when integrating the derivative off the four spinor arguments. On an old path the momentum $P_{\rm old}$ appends a derivative to a jet by the product rule. In particular it preserves every old cycle and may **increase** its jet order by one. This latter term loses $d$ derivatives in open degree. All the other nonlinear spinor terms lose at least $d-1$ there.

In the anchored convention the corresponding vector-slot momentum is simply $c^{d-1}P'$, since all nonzero coefficients in $P'$ coincide. No derivative reaches an old cycle from this spinor variation.

Nonlinear transport on an old open jet also lowers open spatial degree. It may send a higher one-letter jet to a transverse first jet, so one should not require the local subcomplex itself to be invariant under this action. Work on the full gauge complex with the first filtration above. In the associated action only the linear tensor action remains off the cycles, together with the full Lie derivative on the cycles. Both preserve the reduced subcomplex. The filtered quasi-isomorphism therefore identifies this action on the gauge page. No nonlinear splitting of a current subquotient is used.

The [separated transport bounds](local.md#separated-transport) now apply to the true local gauge classes. Decreasing open degree removes every possible scalar invariant. Away from all six roots the same proof uses no relative momentum and omits all three first-jet singleton columns, since all three creation coefficients are units. This is a stalkwise assertion. In particular the part of sheaf cohomology supported on finitely many roots has no higher sheaf cohomology, while the locally free quotient can still contribute in sheaf degree one.
