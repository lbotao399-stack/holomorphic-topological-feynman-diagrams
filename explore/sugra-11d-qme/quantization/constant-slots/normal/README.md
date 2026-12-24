# Removing eleven constant slots from the thirteen-form defect

Use unit cubic coupling and the [same shift](../vertical/) $I_s$,
the coefficient of $t^s$ under $F\mapsto F+tf$. Let
$$
                   A=(R_7)_{13}+d_2Y_{11} .
$$
Here $R_7$ is the normalized physical residual with the earlier
Ward choices. Starting with the
[common solution through eleven](../../odd/through-eleven.md)
we can keep $Y_1,\ldots,Y_9$ fixed, change $Y_{11}$ by a $d_0$
boundary, and find a polynomial $B_{13}$ such that
$$
   I_{11}Y_{11}=0,\qquad I_{11}(A-d_0B_{13})=0,\qquad
   I_{12}(A-d_0B_{13})=0 .                                      \tag{1}
$$
The possible next coefficient is $I_{10}(A-d_0B_{13})$.
The [three-constant criterion](../ward-three.md) would finish
the equation if the remainder vanished already on four constants.

By the previous reduction assume $I_{11}Y_{11}=0$. In particular
$I_{12}A=0$. Put $C(f)=I_{11}A$, with five vector and two active
form slots. All seven slots can be taken positive. Indeed each
constant restriction is zero by polarization of the next shift and
the vector hypothesis, and the simultaneous kernel is the positive
module by the translation argument below. Write
$$
 D^-_f F=-\partial\iota_X f,\qquad
 D^+_f X=(f\wedge F)^\sharp
$$
with their other components zero. The sharp contracts against the
fixed volume $\Omega$. On one wave of momentum $p$, the
anticommutator is multiplication by $p(D)$ for
$\iota_D\Omega=f\wedge f/2$. In fact
$$
 p\wedge\iota_X f\wedge f
        =p(X)\iota_D\Omega-p(D)\iota_X\Omega .
$$
This proves the identity on vectors. At $p(D)\ne0$ the two slot
spaces have dimension four and the two maps are invertible, hence
the reverse composition has the same scalar. The identity extends
on forms by polynomiality. On the whole balanced symbol the sum
over slots is zero.

The shift identities for $d_0,d_2$ give
$$
 \begin{aligned}
 C(f)&=D^+_f I_{10}Y_{11},\\
 D^-_f C(f)&=0,\qquad D^+_f C(f)=0,\\
 d_0 C(f)+D^-_f I_{10}A&=0.                                    \tag{2}
 \end{aligned}
$$
Here $d_0 A=0$ by the lower equations, and the square of the
constant form cannot enter a differentiated vector slot. The
first equation uses the positive field-strength derivatives of
the physical residual.

## Ordinary waves and the two induced operations

Take $f$ to be the area of a plane complementary to its kernel
$K$, with complementary volume $\nu$ on $K$. Use the
[rank-two restrictions](detection.md). First take $k=0,1,2$
Hamiltonian plane waves in this order and no extra linear fields.
All other waves use normal labels $X_i,W_i\in K$ satisfying
$z_i(X_i)=z_i(W_i)=0$ where applicable, with $z_i=p_i|_K$.
Here the notation for the form label means
$F_i|_K=\iota_{W_i}\nu$. In the presence of Hamiltonian waves use
their plane momentum itself for $\iota_{X_i}f$.

The last equation of (2) gives ordinary transport on the normal
fields. All inserted vector waves preserve $f$. A bracket with
a plane Hamiltonian gives a vertical field, a normal form label
or a single Hamiltonian in place of two. Thus these terms use
restrictions already killed. For example the normal part of
$\mathcal L_XF$ for vertical $X$ is $\iota_{[X,W]}\nu$ because
the normal divergence is zero. The two-form test descends through
the stated $W$ by the degree-zero calculation in
[detection](detection.md#single-slots-on-the-rank-two-orbit).
Before setting any $z_i$ to zero one can use arbitrary lifts of
the form slots.

Two operations on this restriction are
$$
         \sigma X=W,\qquad \kappa_b W=[b,X],\quad b\in K
$$
with their other values zero. They anticommute individually with
normal transport, by the bracket formula and the derivation property
of $[b,-]$. Both kill the restricted $C$. The first is the second
equation on the right in (2). For the second, differentiate
$D^-_f C(f)=0$ in the normal direction $\iota_b\nu$. The term with
$D^-_f$ on the changed coefficient vanishes on stabilizers. On a
vertical wave the other term replaces $W_i$ by $z_i(b)X_i$,
by $z_i(X_i)=0$. It is zero on a plane Hamiltonian.

The normal test has determinant exponent eleven after removing
the two normal volumes on the $W$ slots from the total exponent
thirteen. The eleven explicit plane areas leave plane exponent
two. Each plane Hamiltonian converts its vector from the plane
dual to an ordinary plane momentum using an inverse area. Thus
the horizontal shape on the momenta is $(2+k,2+k)$.
The shear acts on the horizontal momenta by adding normal rows.
On a Hamiltonian it also adds a vertical wave, killed by the
previous restrictions. Hence the restricted coefficient is shear
invariant.

By [normal transport](point.md) and [the shear comparison](shear.md)
there is a six-slot restricted primitive $B$ with the same
Hamiltonian labels and two normal form arguments and with
$d_0B=-C$ on the current test. Both $\kappa_b B$ and $\sigma B$
are closed. Apply the same calculation to the other two rows
of the [enumeration](point.md#horizontal-degrees-used-in-the-eleven-constant-calculation).
Their primitives would have only five total labels and vanish
by the horizontal shape. Consequently
$$
                         \kappa_b B=0,\qquad \sigma B=0 .         \tag{3}
$$

## Polynomial lift of the restricted primitive

On six balanced momenta write $\Delta$ for the five-momentum
determinant with one label omitted and the balanced orientation.
The normal parts of the $n=6-k$ non-Hamiltonian momenta are
balanced. The primitive just found is
$\Delta^{2+k}$ times a normal polynomial of determinant exponent
$9-k$, with one normal vector polarization per remaining label.
Indeed first lift before imposing divergence by the
[shear calculation](shear.md#a-linear-calculation). At fixed
generic normal rows the two horizontal rows each have two
coordinates modulo shear. Their area to the indicated power
is the only semi-invariant. Its factor $\Delta$ is the same
area in a volume frame. The coefficients after division are regular
where three normal momenta are independent, by choosing complementary
horizontal rows. For $k=0,1$ the complement has codimension
$n-3\ge2$ and the coefficients are polynomial. At $k=2$ only
generic evaluation will be needed.

Identify the different placements of the $W$ labels using the same
divergence-free vectors in all normal slots. To specify the signs,
represent an exterior vector label in every position first, and
record replacement by a commuting $W$ with an exterior marker on
that position. Choose the orientation of multiple markers by applying
the replacements in their exterior order. Then $\sigma$ is exterior
multiplication by the sum of the markers and $\kappa_b$ is contraction
with the row $(z_i(b))_i$. This follows directly by commuting a slot
replacement past the preceding exterior slots. In particular the two
replacements in (3) give a skew array
$$
            P_{ij}=R_j-R_i,\qquad
            \sum_{\text{normal labels }i} z_i R_i=0 .            \tag{4}
$$
For the first equality contract the two-marker array with the constant
row of entries $1/n$. For the second use balance. At $k=2$ the
four normal columns have only the constant relation generically.
Hence $B=0$ there, and this restriction of $C$ vanishes once the
first two are removed.

For $k=0,1$ the second relation of (4) is generated, besides the
constant relation, by the ordinary four-column minor syzygies
$$
          \sum_{\substack{i\in J\\\text{four-column positions}}}
            (-1)^{\operatorname{pos}_J(i)}
                 z_i\, [z_{J\setminus i}]=0,\qquad |J|=4,         \tag{5}
$$
where the brackets denote the three-dimensional determinant.
This remains true with the multilinear polarizations and the
divergence equations. To check it, subtract the last component
of $R$ from all components, and eliminate the last momentum.
Use the Buchsbaum–Rim complex of the three-by-$(n-1)$ matrix
on the resulting incidence ring. Its maximal-minor ideal has
grade $n-3$. Indeed the ambient incidence is a complete
intersection by the [divergence count](shear.md#a-linear-calculation).
With no zero momentum the defect costs $n-3$ dimensions.
If $b$ momenta are zero, the base loses $3b$ and the fibre gains
$b$, with an additional loss of at least $\max(0,n-b-3)$ in
the base, provided at least two momenta remain. At all zero
momenta the loss is $3(n-1)-n$. The grade criterion gives
exactness at the column module, whose incoming map consists
of (5). Take the homogeneous multilinear part. By special-linear
projection the coefficients of the syzygies have normal determinant
exponent $8-k$. Thus by the first fundamental theorem they are
polynomials in normal minors and vector evaluations. This also
follows by expanding all contractions against volume tensors, since
opposite volumes cancel in pairs.

Lift every normal minor and every evaluation respectively by
$$
 [z_i z_j z_l]\ \longmapsto\
       [p_i\wedge p_j\wedge p_l\wedge f],\qquad
 z_i(X_j)\ \longmapsto\ p_i(X_j),
$$
where the five-dimensional bracket uses $\Omega$. In the single
marked slot of $R$ replace the vector by $(f\wedge F)^\sharp$.
For $k=0$ retain the outer $\Delta^2$. For $k=1$ replace the
outer $\Delta^3$ by $\Delta^2\beta_i$, where $i$ is the Hamiltonian
label and $\beta_i$ is $\Delta$ with $p_i$ replaced by $\iota_{X_i}f$,
using a different omitted label. In (5) and in all other normal
factors use only the normal labels.

Denote the one-mark lift by $Z(f)$. It has five vectors, one form,
ten explicit copies of $f$ and $43$ momentum derivatives. It is
positive in all slots by the balanced factor $\Delta^2$.
Most importantly it satisfies the polynomial identity
$$
                            D^-_f Z(f)=0                         \tag{6}
$$
for **arbitrary** two-forms $f$. The marked vector is replaced by
$p_i(D)X_i$. The lifted four-column relation is the contraction
by $D$ of the vanishing six-form $p_J\wedge f$, since
$\iota_D f=0$. A constant relation would be killed by balance
when there are no Hamiltonian labels. With a Hamiltonian we
already discarded it before (5), as allowed by the first equality
of (4). In both cases the unmarked factors are identical throughout
each four-column relation.

The restriction of $D^+_f Z(f)$ is exactly $B$, by (4). When
$k=1$ the factor $\beta_i$ makes the all-vertical test zero,
including if the chosen vector is replaced by $(f\wedge F)^\sharp$,
which is vertical on the decomposable cone. Use slot projection
throughout. For the one-Hamiltonian calculation sum the labelled
lifts over all possible Hamiltonian positions with their exterior
signs. At the prescribed position the other contributions vanish.
Thus projection and polarization give the prescribed coefficient
without a multiplicity ambiguity.

## Actual changes and the extra linear tests

Polarize the ten explicit copies in $Z(f)$ and replace them by
ordinary field strengths, obtaining $Z_{11}$. Its highest shifts
are $I_{10}Z_{11}=Z(f)$ and $I_{11}Z_{11}=0$. Use
$$
      Y_{11}\longmapsto Y_{11}-d_0 Z_{11},\qquad
      A\longmapsto A+d_0d_2 Z_{11}.
$$
The condition $I_{11}Y_{11}=0$ survives by (6), and the earlier
five coefficients stay fixed. At shift eleven the change of $A$
is
$$
                  d_0D^+_f Z(f)+D^-_f I_{10}d_2 Z_{11}.
$$
On the current stabilizer restriction the last summand vanishes
and the first is $d_0B$. In the one-Hamiltonian step the change
does not affect the vertical test. These two changes, followed by
the zero two-Hamiltonian test, therefore remove all restrictions
without extra linear fields.

For a traceless linear vector field $L$ write $J_L$ for insertion
in a vector slot. This is well defined on integrated positive
vector jets since a derivative of a positive jet has zero linear
insertion. Applying $J_L$ to the last equation of (2) gives
$$
                   d_0J_L C+D^-_f J_L I_{10} A=0 .
$$
In detail the commutator with $d_0$ is minus the linear action
on active slots and that with $D^-_f$ inserts $-\mathcal L_L f$
in an undifferentiated form slot. On $I_{10}A$ this insertion
is the derivative of $C$ in that direction by the shift
convention. The two terms cancel by simultaneous special-linear
invariance. The trace term from integration is zero.

After the previous restrictions this insertion depends only on
$\mathcal L_L f$. Indeed linear vertical jets are spanned by
derivatives of vertical waves and the same is true of the
Hamiltonian jets in the plane. With zero or one Hamiltonian use
the same normal equation as before, now on six total moving
labels. Under shear first test the scalar component of the
linear label on the one-dimensional invariant plane-area subspace,
then the mixed component of the quotient. On the latter projection
a change of frame producing a scalar term is already zero.
The two tests of [normal transport](point.md) have $e=1$ and
$g=0,1$. Their primitives would have only five labels and so both
restrictions vanish. With two extra linear labels only five moving
labels remain. The same triangular projection has a horizontal
polynomial with two plane rows required, since each mixed passive label
adds a dual plane index and can only add boxes to the positive
rectangle. Modulo shear the moving plane rows each have only
one coordinate. Thus this last restriction is zero as well.

By [polynomial detection](detection.md) we now have
$$
                 I_{11}A=D^-_f T(f)
$$
with a positive seven-slot coefficient on four vectors, three
forms and ten explicit copies of $f$. Replace these copies by
$F$ in a positive density and call the result $B_{13}$.
Then $I_{10}B_{13}=T(f)$ and $I_{11}B_{13}=0$.
The shift identity gives (1).

For the simultaneous positivity invoked at the outset, the
alternating restrictions on any specified zero slots resolve the
positive submodule off the joint origin, by eliminating a nonzero
slot. At the joint origin the full and positive modules have
linear resolutions with free shifts bounded by $7+i$ at
homological index $i$ before tensoring and balancing. The
[depth calculation](detection.md#the-open-set-for-the-calculation)
gives the required high-degree comparison for the seven-slot
module. With $l$ remaining slots after restrictions, linear
resolutions have shifts at most $l+i$ and length at most $4l$.
Thus the same origin calculation over the balanced base bounds
the support degrees by $l+4l-5(l-1)=5$, also covering the
small lengths by the resolution comparison in
[the point calculation](point.md#integrated-coefficients).
The actual degrees $43,44$ exceed this bound.

The calculation of the normal cohomology is in
[point.md](point.md#horizontal-degrees-used-in-the-eleven-constant-calculation),
with both prime replays in the same directory.

The [four-vector existence test](extension.md) and the
[eight-constant shear calculation](eight.md) also apply to later
steps of the lowering calculation. They do not require the
unknown later transport primitives.
