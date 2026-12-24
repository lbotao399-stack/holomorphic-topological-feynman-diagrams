# Extending a differentiated partial primitive at order seven

Use the [lowering operator and slot conventions](lowering.md).
Let $Y_1,\ldots,Y_{11}$ denote the odd components of a length-seventeen
primitive through eleven field strengths in the
[seventh equation](../filtered.md#the-seventh-order-class).
Suppose that all six components admit representatives differentiated
on **both** the vector and field-strength slots. Keep the first six
interaction coefficients in the [simultaneous Ward choice](../origin/positive.md).
Then there is a unique completion of $Y$ to a differentiated Ward
symbol, and it solves the entire seventh equation. There is no
assumption that the initial partial primitive already obeys the
higher Ward equations.

## The linear lifting statement

Let $n=17$. For any $1\le q\le5$, let $R(f)$ be linear in the
constant two-form $f$, with $q$ vector arguments and $n-q$ field
strengths. If $D^-_f R(f)=0$ for all $f$, there is a unique polynomial
integrated symbol $Y$ with $q-1$ vector arguments satisfying
$$
                        D^-_f Y=R(f).                           \tag{1}
$$
If $R$ is differentiated in every slot, so is $Y$.
One may also allow undifferentiated vector or form arguments on
both sides for the existence and uniqueness assertion.

For generic balanced momenta use the complex $C$ on projective
nine-space from [the lowering test](lowering.md#balanced-momenta-and-the-auxiliary-skew-matrix).
The obstruction to (1) is $\mathbb H^q(C(1-q))$ by the same
acyclicity of the individual twists. Uniqueness is the zero kernel
at $q-1$. Remove the finitely many double incidences as there.

Write $a=2$ on $G$, $a=1$ on $Z_i$, and $m=17,16$ respectively.
The universal kernel in each case is denoted by $K$.
We record the cohomology checks for the extra twist. For the
torsion-free pieces in degree $3+r$, the tests are
$$
\begin{array}{c|c|c|c}
 q&r&\text{sheaf twist on }M\otimes\Lambda^r U
       &\text{cohomology degree}\\\hline
3&0&3&0\\
4&0&2&1\\
4&1&4&0\\
5&0&1&2\\
5&1&3&1\\
5&2&5&0
\end{array}
$$
For torsion at $Z_i$ take one less exterior power and two less
twist. Use the resolutions of $M,M_i$ and the Bott sequences
as in [the degree-zero calculation](lowering.md#low-cohomology-on-the-grassmannian).
In rows of cohomology degree one or two, each positive resolution
degree requires sections, or first cohomology on $G$, of the
corresponding tensor power of $K$. They vanish since
the first row of a partition of $15,16,17$ into three parts
is at least five, and the exceptional term on $Z_i$ requires
sections of $K^{\otimes16}(1)$. At resolution degree zero,
the first-cohomology test on $G$ with twist three and one
$P^*$ has initial Bott entries $8,6$. Its next entry is at least
eight, giving a repeat or two inversions. Without $P^*$ the
same exclusion holds. The remaining positive-degree tests are the
two contraction kernels at twist one, treated below.

All section tests on $G$ except the last row already vanish
by Bott. In the last row restrict to a smooth conic of planes
on which
$$
             K=\mathcal O\oplus\mathcal O(-1)^2,
          \qquad P^*=\mathcal O(1)^2
$$
in the notation of $\mathbf P^1$. Through a general point take
a line in $K$ on which all $p_i$ are nonzero. Write $V$ as that
line plus two two-dimensional summands, each meeting $K$ in
one line, and vary these two lines simultaneously by the same
projective parameter. This gives the asserted splitting.
Each $K_i$ is then $\mathcal O(-1)^2$, since the constant
summand maps isomorphically to the target of $p_i$. The conic
misses all $Z_i$. The maximal line degree in the last row is
$-17+2+2\cdot5=-5$. All sections vanish. On $Z_i$ the largest
twist in the last row is four and the first row of a partition
of sixteen is at least six, which excludes sections. In the
remaining torsion section test the twist is two.

## The two contractions with one extra twist

Consider on $\operatorname{Gr}(a,W^*)$, $\dim W=a+3$, the maps
$$
 H^a(K^{\otimes m}(1))\longrightarrow
           \bigoplus_{i=1}^{m} H^a(K^{\otimes(m-1)}(1))
$$
given by the slot covectors. Use the generic balanced family on
$W$, including the generic restrictions to $V_i$ for the
projective-three-space tests. The Bott sequence begins with
$a+3,\ldots,4$. Its next entry already passes all of these.
The remaining two must be below four. Thus every shape is
$\lambda=(m-j,\nu)$ with $\nu$ a partition of $j$ in the
two-by-two square. In particular $j\le4$. As in
[the contraction argument](lowering.md#the-two-contraction-kernels)
the branch deleting one box from the first row induces an
injection on coefficients before evaluating a covector. Indeed
for $\mu=(m-j-1,\nu)$,
$H^{a-1}(S_\mu K(1)\otimes P^*)=0$ by the first two blocks
of the same sequence.

Order the shapes by decreasing $j$. The only other shapes
contributing to the target of shape $\mu$ have larger $j$.
For the multiplicity space take the usual tabloid model of the
Specht module, in which entries within a row are unordered and a
polytabloid alternates a tableau over its columns. For each label
$i$ the inclusion of the first-row branch is obtained by appending
$i$ to the first row in a new singleton column. This is an
injective map on the tabloid model carrying polytabloids to
polytabloids. By the multiplicity-one branching rule its adjoint
is the required projection up to a nonzero scalar. The tabloid
inner product restricts nondegenerately on these real modules.

A fixed polytabloid of shape $\lambda$ lies in this branch for
**every** $i$ in a singleton column of the first row: reorder
those columns with no effect on the polytabloid. There are at least
$m-j-\nu_1\ge10$ such labels, with $\nu_1=0$ if $j=0$.
Pairing a common kernel element against this polytabloid therefore
kills its injected coefficient under all the corresponding covectors.
They span $W^*$ at generic balanced momenta. Hence each pairing
is zero, and polytabloids span. This proves both injectivities,
and vanishing of the hypercohomology in (1).

## Polynomial extension and the differentiated condition

The preimage is unique as a rational section on balanced momentum
space. Where every momentum is nonzero, every three are independent
and the family spans, the degree-zero kernel test at $q-1\le4$
uses no contraction argument. In fact the degree-two sheaf
cohomology row is absent, and on the projective-three-space
torsion only sections are needed. Thus the matrix at the source
of (1) is injective on every such fibre. Its maximal minors give
regular local solutions by ordinary linear inversion since the
residual equality holds generically. The omitted sets all have
codimension at least two: three-column dependence has codimension
three, and the balanced family has sixteen independent columns.

Use the [full slot modules](../../curvature-coupling/third-order/constant-forms/tate.md#1-the-coefficient-complex)
first. They are reflexive after balancing. Indeed off the total
origin eliminate one nonzero slot, leaving independent blocks.
In a single block the odd module has projective dimension one
and the even module three at its origin by the five-variable
Koszul complex, hence depth at least two. At a locus where
several independent slots vanish the tensor of their resolutions
gives the same bound, using codimension five per vanishing slot.
At the total origin the tensor resolution is exact by the
balanced depth comparison, and the depth is at least
$5(n-1)-3n>1$. Torsion-freeness and this depth bound prove the
extension assertion. Therefore the unique rational solution is
a polynomial integrated symbol. Its symmetries and required
homogeneities follow by uniqueness.

If the right hand side is differentiated, insert a constant vector
or a constant field strength in one argument of (1). Insertion
commutes with $D^-_f$ up to parity, since the image of a constant
vector under $-\partial\iota_X f$ vanishes. Thus the corresponding
insertion of $Y$ lies in the lowering kernel in length sixteen,
vector count at most four, and is zero. Here the kernel proof also
applies to the full modules by their torsion-freeness. For clarity,
vanishing on these insertions is precisely membership in the
balanced tensor of both positive-jet submodules. Off the total
origin, take a nonzero slot as dependent and test the independent
slots. On each, removing its constant term gives the positive
submodule. At the total origin the positive tensor has depth at
least $n-5$ by the [positive-jet depth calculation](../origin/positive.md#the-two-diagonal-complexes),
so membership extends. This proves (1) with the stated restrictions.

## Completing the interaction

The variation by a constant two-form of $QY$ is $D_fY$ when
$Y$ is differentiated on every form. The lower source is
differentiated, so variation of the six equations through
eleven gives
$$
             D^-_fY_w=-D^+_fY_{w-2}\quad(w=1,3,5,7,9,11),
          \qquad Y_{-1}=0 .
$$
Here $D^+_f X=(f\wedge F)^\sharp$, $D^+_fF=0$.
Both actions square to zero separately. Their anticommutator on
integrated expressions is a total translation. Consequently
$D^-_f D^+_fY_{11}=0$ by the last equality. Apply (1) at
$q=5,3,1$ successively to
$$
 D^-_f Y_{13}=-D^+_f Y_{11},\qquad
 D^-_f Y_{15}=-D^+_f Y_{13},\qquad
 D^-_f Y_{17}=-D^+_f Y_{15}.
$$
No vector is left for $D^+_fY_{17}$. The completed $Y$ therefore
belongs to the differentiated Ward space. Its full residual is
also there by the [composition argument](../origin/positive.md#application-to-successive-bulk-equations).
The first possible form count is thirteen, so
[the degree-zero kernel result](lowering.md) in length eighteen
makes that residual zero.

The calculation reduces the issue for the existing partial solution
to simultaneous positivity of its form slots after allowed changes.
An unfiltered comparison of the full complexes does not by itself
supply this condition.
