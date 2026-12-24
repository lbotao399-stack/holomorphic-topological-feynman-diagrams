# Removing a coefficient with two constant field strengths

Keep the [seventh-order normalizations](../filtered.md#the-seventh-order-class)
and the [lowering action](lowering.md) $D^-_f F=-\partial\iota_X f$.
For an integrated symbol $A$ let $I_s A$ be the coefficient of $t^s$
in $A(X,F+tf)$ for a constant two-form $f$. Thus $I_s$ includes
the binomial coefficient. Use all $f$, so polarization tests arbitrary
constant slots. The vector slots are differentiated.

In length eighteen with five vectors and thirteen field strengths,
$$
                 d_0 A=0,\quad I_3 A=0
       \quad\Longrightarrow\quad A=d_0 B .                    \tag{1}
$$
Here $B$ has length seventeen, four vectors and $I_2 B=0$.
In particular if $Y$ solves the first six seventh-order equations
at unit coupling with the earlier Ward choices, it suffices that
$I_2Y_{11}=0$. Indeed
$$
 A=(R_7)_{13}+d_2Y_{11},\qquad d_0A=0 .
$$
The first term has no constant slots and replacing a differentiated
vector by the square of $F$ adds at most one. Use $Y_{13}=-B$,
then the [fixed-count extension](../wall/extension.md) at fifteen
and seventeen forms. No change of the lower choices is used.
The assertion does not impose a condition on $Y_1,\ldots,Y_9$
beyond their equations.

## The second lifting calculation

For sixteen slots with five vector arguments, consider a differentiated
integrated symbol $R(f)$ quadratic in $f$ with $D^-_f R(f)=0$.
There exists a differentiated integrated symbol $Y(f)$ linear in
$f$, with four vector arguments, such that
$$
                       D^-_fY(f)=R(f).                          \tag{2}
$$
Start at generic balanced momenta. In the [projective complex](lowering.md#balanced-momenta-and-the-auxiliary-skew-matrix)
the test is $\mathbb H^5(C(-3))$. The ordinary sections at
three, four and five vector slots have respectively zero, one and
two powers of $f$. On the Grassmannian the three pieces to test are
$$
     H^2(M(2)),\qquad H^1(M\otimes U(4)),\qquad
                  H^0(M\otimes\Lambda^2 U(6)).
$$
The additional torsion pieces are $H^1(M_i(2))$ and
$H^0(M_i\otimes U_i(4))$ on the individual $Z_i$.
All notation and resolutions are as in the
[cohomology sheaf calculation](lowering.md#cohomology-sheaves).

For the two section tests use the [conic restriction](ward-tail.md#the-linear-lifting-statement).
On $G$ the maximum line degree is $-16+12+2=-2$.
On $Z_i$ use the full vector bundles on $\mathbf P^3$ containing
the section, since the product itself was restricted away from
the other incidences. More precisely, the section extends into
$K^{\otimes15}$ with the indicated twists, and its individual
contractions with all other covectors stay zero. Outside the
finitely many removed points this puts it in the product of
the kernels. Through a general point take a smooth plane conic
missing these points. Here $K|_{Z_i}$ is the kernel of
$V_i\to\mathcal O(1)$, so on the conic it splits as
$\mathcal O\oplus\mathcal O(-1)^2$. Indeed in coordinates
the map has entries $0,s^2,st,t^2$ on the parameter line,
and the last three have the two linear syzygies. Choose the
constant summand nonzero under every other covector.
Then each of the fifteen kernels is $\mathcal O(-1)^2$ and
the maximum degree is $-15+10=-5$.

For the first and second cohomology tests, all terms of positive
resolution degree on the relevant diagonal vanish by Bott. In
particular $H^0(K^{\otimes15}\otimes P^*(4))=0$ since the
first part of a partition of fifteen is at least five and the
second initial weight before adding the Bott shift is four.
The incidence term in resolution degree two needs only sections
of $K^{\otimes15}(2)|_{Z_i}$, also zero.

For $H^2(M(2))$ and $H^1(M_i(2))$ use the slot contractions
at twist two exactly as for [twist one](ward-tail.md#the-two-contractions-with-one-extra-twist).
The last of the initial Bott entries is now five. The tail
partition $\nu$ fits in two rows of width three, so $j=|\nu|\le6$.
The first-row branch is injective on coefficients before evaluation
since the first row after deletion has length at least eight.
The singleton count is at least $16-6-3=7$ on $G$ and
$15-6-3=6$ on $Z_i$. Both suffice to span the corresponding dual
space. This kills both kernels.

For $H^1(M\otimes U(4))$ only the $P^*$ component can have
first cohomology before imposing the slot contractions. Its Bott
sequence is
$$
                   (9,7,\lambda_1+2,\lambda_2+1,\lambda_3).
$$
One inversion requires $\lambda_1=6,\lambda_2\le5$, so the
only shape of size sixteen is $(6,5,5)$. The coefficient
representation has highest weight $(5,5,5,5,5)$ and is a line.
Use the branch deleting a box in the last row, to $\mu=(6,5,4)$.
Before evaluation the coefficient map is injective by
$$
         H^0(S_\mu K(4)\otimes P^*\otimes P^*)=0,
$$
since the smaller of the two initial weights before the Bott shift
is at most five. On a line, the nonzero equivariant map to
$V\otimes H^1(S_\mu K(4)\otimes P^*)$ is nonzero after evaluating
**any** nonzero covector: its kernel in $V^*$ is a proper invariant
subspace. The intersection of the kernels of all slot projections
to this branch is zero by irreducibility of the Specht module and
permutation equivariance. This removes the last group.

## Extension of the class of primitives

Let $C_{m,q}$ here denote the full balanced module in length $m$
with $q$ vectors, before the positive-jet condition, and let $L$
denote the space of linear polynomials on constant two-forms.
Consider the two arrows
$$
 C_{16,3}\longrightarrow C_{16,4}\otimes L
    \longrightarrow C_{16,5}\otimes\operatorname{Sym}^2 L
$$
given by $D^-_f$. The first is injective by the degree-zero result
at generic momenta and torsion-freeness. On the open where the
momenta are nonzero, every three independent and the family spans,
the complex is exact at the middle on every fibre. For this use
the [one-extra-twist test](ward-tail.md#the-linear-lifting-statement)
at $q=4$, now with sixteen slots. It needs only sections at twist
four and first cohomology at twist two. The bounds
$\lambda_1\ge6$ at size sixteen and $\lambda_1\ge5$ at size
fifteen suffice. No contraction kernel in positive cohomology or
additional generality of the momenta is used there. At the first
arrow the kernel test also holds on this entire open.

The quotient of the middle term by the first image is reflexive.
Here are details at the exceptional loci. When all slots are
nonzero this follows from the depth lemma, since the exceptional
locus has codimension at least three and both modules are locally
free. At a point with just one zero slot and all other momenta
generic, separate the terms by the type of the zero slot.
The map is triangular: the diagonal is the action on the other
slots and the extra entry converts a form in the selected slot
to a vector there. Both diagonal maps on the other factors are
split injections in a neighbourhood, by the fibre kernel calculation
in length fifteen at $q=2,3$. For three vectors this uses only
$H^0(M(2))=0$ by $\lambda_1\ge5$. Projecting onto these diagonal
images splits the full map by triangular inversion. Hence the
quotient is a direct summand of the middle module there.
At more special points of the same one-zero-slot locus both
modules have depth at least three by codimension at least six
and single-slot projective dimension at most three. At $k\ge2$
zero slots away from the total origin their depth is at least
$5k-3k=2k$. At the total origin it is at least $75-48=27$.
These are the [balanced resolutions](ward-tail.md#polynomial-extension-and-the-differentiated-condition).
Thus the quotient has depth at least two in codimension at least two
and is locally free in codimension one, proving reflexivity.

The class of a solution of (2) modulo the first arrow is unique
at generic momenta, regular off codimension at least three by the
fibre exactness, and hence global. Take a polynomial representative,
possible over affine momentum space. Equality with $R(f)$ follows
by torsion-freeness of the target.

## Restoring all positive slots

On inserting a constant into slot $i$ of the chosen representative
$Y(f)$ we get an element of the one-extra-twist kernel at fifteen
slots, with three or four vectors. It is $D^-_f Z_i$ for a unique
$Z_i$ independent of $f$, by the [one-extra-twist argument](ward-tail.md#polynomial-extension-and-the-differentiated-condition).
For these two counts at fifteen slots the same proof uses only
section tests at twists at most four with at most one $P^*$,
and first cohomology at twist two, where the partition of fifteen
has first row at least five. These bounds also prove uniqueness
on the entire open with nonzero slots, independent triples and
spanning momenta. Use labelled insertion with the order of the
slots retained, so the constant vector factors carry their original
parities as spectators in these formulas.

On two constant slots the restrictions of $Z_i$ and $Z_j$ agree
by uniqueness at fourteen slots with at most three vectors.
Again for three vectors the sole test is sections at twist two,
now with $\lambda_1\ge5$. They therefore lift simultaneously to a
single $Z\in C_{16,3}$. Indeed off the total origin eliminate a
nonzero slot. The other momentum blocks are independent, and
the restrictions to their degree-zero quotients have the exact
first matching sequence by tensoring the single-slot short exact
sequences. Equivalently split each as vector spaces into constant
and positive coefficients and group by the set of constant slots.
The kernel of all these restrictions is the tensor of positive
submodules. At the total origin that tensor has depth at least
$16-5=11$ and the full tensor has depth at least twenty-seven.
Hence their quotient has depth at least ten, so the class of the
simultaneous lift modulo positive tensors extends across the origin.
Choose a polynomial representative and use torsion-freeness at
length fifteen to recover each prescribed restriction.

Now $Y(f)-D^-_fZ$ is differentiated on all slots, by the same
positive submodule criterion. This proves (2). The argument
preserves the required grading by homogeneous projection. One can
average over slot permutations and take special-linear invariants
by complete reducibility in the finite weight spaces.

## Returning to the transport differential

The coefficient of $t^s$ in the shifted transport obeys
$$
                 I_s d_0=d_0 I_s+D^-_f I_{s-1} .
$$
In (1) the highest possible part $I_2 A$ is differentiated on
all remaining slots: its constant insertions vanish by polarization,
and the positive submodule criterion applies. The equation at
$s=3$ says $D^-_f I_2 A=0$. By (2) take the differentiated
$Y(f)$ with $D^-_fY(f)=I_2 A$. Choose a positive density
representative and replace the explicit $f$ by $F$ to form $B'$.
Then $I_1B'=Y(f)$ and $I_2 B'=0$. This replacement needs only
one choice of representative, since the highest shifted coefficient
recovers the prescribed integrated symbol for every such choice.

Subtract $d_0 B'$. The new $A'$ satisfies $I_2 A'=0$.
Its $I_1 A'$ is in the [linear lifting kernel](ward-tail.md)
with seventeen slots and five vectors. The same procedure now
uses a differentiated $B''$ with $D^-_fB''=I_1 A'$.
The final $A''=A'-d_0B''$ has $I_1 A''=0$ and
$D^-_f A''=0$ by its transport equation. The
[zero-twist test](lowering.md) gives $A''=0$.
Taking $B=B'+B''$ proves (1).

The [arithmetic replay](ward-twists.py) checks the Bott and depth
bounds here and in the [linear lifting calculation](ward-tail.md).
Run `python3 -IB ward-twists.py | cmp - ward-twists.log`.
