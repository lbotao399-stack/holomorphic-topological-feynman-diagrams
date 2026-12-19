# Nine dimensions without a rotation assumption on counterterms

**[P+C]** This addresses OP-051 of the unified paper. In the
[nine-dimensional theory](../../../../papers/unified/sections/s17n_nine.tex)
on $\mathbb C^4\times\mathbb R$, let the gauge algebra be complex
semisimple with any nondegenerate invariant symmetric form.
Allow translation-invariant local counterterms of arbitrary finite
jet order. No adjoint, $U(4)$, dilation or odd-translation symmetry
is imposed on the counterterms. Work in the paper's perturbative
Batalin–Vilkovisky complex with its local heat-kernel obstruction.

**The master equation through order $\hbar^2$ is solvable if and only
if every simple summand is $\mathfrak{sl}_2$ or $\mathfrak{sl}_3$.**
In particular a general first-order cocycle cannot rescue the
traceless theory at higher rank. Retaining a propagating centre
changes the answer, as seen in the [unitary theory](../../../physics/d8/roots/README.md).

## The sector tested by the obstruction

Here are the reduction steps, to specify why the test applies to the
full local question. Use the [local complex of the paper](../../../../papers/unified/sections/a15_five.tex)
with the five directions $\mathcal X=\{\tau,\bar1,\bar2,\bar3,\bar4\}$
carrying odd differentials. For a subset $S$ of these directions,
$\psi_S$ integrates the holomorphic cochain evaluated on superfields
against $d^4z$ and the fixed differentials in $\mathcal X\setminus S$.
The local functionals are taken modulo total derivatives.

1. At positive arity the polynomial algebra of momenta is free over
   total momentum. Separate the average momentum and the differences
   from it, then project onto the required signed permutation type.
   The total momentum variables are in the trivial representation.
   Thus the Koszul resolution by total derivatives computes the
   translation quotient, both for jets and for holomorphic jets.
2. In the jet Lie algebra each formal direction in $\mathcal X$
   has the two-term complex $f\mapsto f'\,dx$ with cohomology just
   the constants, by termwise integration. Inclusion of the holomorphic
   current algebra therefore induces a quasi-isomorphism on the
   Chevalley–Eilenberg complex. Filter by arity. At a fixed tuple of
   derivative orders plus counts of form indices there are finitely
   many generators of positive cost, with bounded multiplicity.
   Cost-zero generators are undifferentiated odd ghosts, so the
   filtration on each such slice is finite. The induced map respects
   total derivatives, which act by zero in the five removed directions
   on holomorphic currents.
3. The five Koszul generators for these zero actions give one copy
   of the holomorphic translation quotient per subset $S$.
   Representatives are $\psi_S$ as above. Indeed if $D_v$ denotes
   total differentiation and $\eta_v$ contraction in direction $v$,
   the graded commutator of the classical differential with $\eta_v$
   is $D_v$ up to the convention for $\eta_v$. Conjugating the
   differential by the exponential of the contractions times the
   derivatives in the corresponding odd Koszul generators removes
   these five translation terms. Higher commutators vanish since
   contractions commute in the graded sense and commute with
   translations. Augmentation on the subset monomial gives the
   product of the indicated contractions on the zero-form expression,
   which is $\psi_S$ up to sign. In particular the full subset gives
   an injection in cohomology. These are steps P2–P6 in the cited
   proof with five odd directions.

The bare one-loop contact is zero by the odd-loop rule at $T=1$.
The first correction $\mathcal I_1$ is therefore closed for the
classical differential $Q_{\rm cl}$. It can be replaced by the
representatives above. The order-two obstruction class is unchanged.
Indeed the linearized master equation at the next order gives
$Q_{\rm cl}Q_1+Q_1Q_{\rm cl}=0$ since the bare first obstruction is
zero. The change of $Q_1\mathcal I_1$ by $Q_1Q_{\rm cl}$ of a generator
is exact. Both changes of the half-bracket are exact by the derivation
rule and $Q_{\rm cl}\mathcal I_1=0$.

For specificity, dilate every real coordinate by $r>0$ and rotate
$z^i$ by $u_i$ of unit modulus. A term transforming by
$r^b\prod_i u_i^{a_i}$ has dilation exponent minus the sum of its
four phase exponents equal to

$$
b-(a_1+a_2+a_3+a_4)
=-[\tau\notin S]-2\,|\{\bar1,\bar2,\bar3,\bar4\}\setminus S|
$$

on $\psi_S$. Square brackets denote the indicator. Each holomorphic
derivative contributes equally to both exponents, each missing
antiholomorphic form contributes $-1$ to dilation and $+1$ to a phase.
The classical vertex and each inverse pairing, including the
regulated propagator with times scaled by $r^2$, have difference zero.
This follows directly by pullback of the [closed heat form](README.md).
The difference therefore adds under graph contraction. The bare
obstruction has difference zero. Project onto this sector only.
Every inserted representative must have $S=\mathcal X$. In this
sector the one-loop graphs with one insertion also vanish, since
only holomorphic derivative words remain and the real Gaussian has
odd degree. The same argument applies to the local jet coefficient
of a logarithmic scale term, as the coordinate characters are
diagonal on finite jet slices.

We are left with the holomorphic local bracket of a closed cochain
$j$ against itself, tested at eight external fields and degree eight
in momenta. A classical variation of $\mathcal I_2$ cannot remove a
nonzero class there by the injection above.

## A zero momentum leg

Let $\delta_{\rm CE}$ denote the holomorphic current differential
with momentum conservation imposed. Insertion of a constant Lie
algebra element $X$ is $\iota_X$ and its adjoint action is $L_X$.
The Cartan identities on these alternating cochains are

$$
[\delta_{\rm CE},\iota_X]=L_X,\qquad
[L_X,\iota_Y]=\iota_{[X,Y]}.
$$

Here the first bracket is graded. Insertion sets momentum to zero
and preserves the total-momentum ideal. Constant adjoint transformations
act trivially on cohomology by the first identity. On each finite
multidegree and arity average over a connected compact form to take
$j$ invariant, changing it by an exact cochain only. The induced
bracket class is unchanged by the same derivation argument.

For closed invariant $j$, $\delta_{\rm CE}\iota_Yj=0$, hence

$$
\iota_{[X,Y]}j=L_X\iota_Yj=\delta_{\rm CE}\iota_X\iota_Yj.
$$

Every element of a semisimple algebra is a sum of commutators.
An exact cochain vanishes on commuting waves because every term
brackets two inputs. Thus $j$ on Cartan waves vanishes whenever
**any one** momentum is zero. At arity one, invariance already
forces the linear functional to vanish. This argument is the precise
place where a central field would invalidate the proof.

For arity $k$ eliminate the last momentum by conservation. At fixed
Cartan colours the polynomial belongs to each of the $k-1$ ideals
generated by the components of a single remaining momentum.
Their generators are disjoint, so every monomial has degree at least
$k-1$. At equality the polynomial is multilinear. Setting the last
momentum to zero makes the remaining $k-1$ sum to zero. For $k\ge3$
substitute the negative sum of the first $k-2$ into slot $k-1$.
The separate terms have distinct multidegrees, with degree two
in exactly one slot among the first $k-2$. Each vanishes. Polarization
gives antisymmetry between that slot and slot $k-1$. The minimum
degree term is therefore an alternating $(k-1)$-form in four
dimensions, zero for $k>5$.

## Why no other multidegree can help

On Cartan external legs the cochain with just one free colour slot
is fixed by the Cartan torus. After using the invariant form it lies
in the Cartan subalgebra. Hence the internal contraction in the tree
tests only the Cartan restrictions just analyzed.

If two arities $k,l$ contribute, $k+l-2=8$.
The internal momentum is a linear combination of external momenta,
so the degree of their bracket is at least $(k-1)+(l-1)=8$.
At degree eight both must attain the minimum. Then
$k-1,l-1\le4$ implies $k=l=5$. Their alternating momentum form is
a multiple of the four-dimensional determinant. Since this determinant
is alternating also under exchange with the eliminated leg, its colour
coefficient is symmetric in all five legs. It is Weyl invariant.
Thus **only a Weyl-invariant quintic on the Cartan** can contribute
to the obstruction test, even in the presence of all other arities
and derivative orders. This argument only constrains the restriction
of $j$ needed in the tree. It does not classify the full space of
first corrections.

## The simple factors

Use the [root formula](../../../physics/d8/roots/cartan.md) with
the common heat coefficient removed. It is strictly nonzero on
some real plane in every simple factor of rank at least two.
A scalar change of invariant form rescales both the two-junction
colour contraction and the tree by the inverse scalar.
With all external colours in one ideal, the free colour slot cannot
be in another one, by invariance in that other ideal. It suffices to
test simple factors.

* For $\mathfrak{sl}_N$ the polynomial on traceless diagonal entries
  is symmetric. Extend it to $\mathfrak{gl}_N$ by replacing $X$ with
  $Y=X-\operatorname{tr}(X)\mathbf1/N$. Both the bare tensor and the
  resulting gradient pairing ignore the central components of both
  inputs. Thus a solution of this plane test would solve the
  [unitary polynomial equations](../../../physics/d8/roots/quintics.md)
  with all central coefficients zero. Those equations exclude this
  for every $N\ge4$. At three they give
  $B^2=225/4$ and hence $a_{23}=\pm1/(512\pi^4)$.
  Sufficiency follows by restricting the decoupled solution there
  to the traceless sector. At two the bare tensor is exact by
  restriction of the [rank-two unitary result](../../../physics/d8/roots/stacks.md).
* In types $B,C,G_2,F_4,E_7,E_8$ the Weyl group contains $-1$.
  For $B,C,F_4$ use coordinate sign changes, for $G_2$ the half-turn.
  In the usual $E_8$ coordinates the pairs $e_{2j-1}\pm e_{2j}$
  for $1\le j\le4$ are eight orthogonal roots. Their reflections
  give $-1$. Omitting one gives the corresponding product on its
  perpendicular $E_7$ subsystem. No nonzero odd invariant survives.
* Type $D_n$ permits all permutations and even sign changes, so all
  exponents in an invariant monomial have the same parity. For a
  quintic with $n\ge4$ only $D_5$ remains. Its polynomial is a
  multiple of $x_1x_2x_3x_4x_5$. Its gradient vanishes on the first
  coordinate two-plane, where the bare value is $12$ for roots of
  squared length two. The low-rank identifications are
  $D_3=A_3$ and $D_2=A_1\oplus A_1$.

For $E_6$ use coordinates $(x_1,\ldots,x_5,z)$ with quadratic form
$x_1^2+\cdots+x_5^2+3z^2$. In addition to the $D_5$ roots take the
32 vectors
$(s_1,\ldots,s_5,s_1s_2s_3s_4s_5)/2$, with $s_i=\pm1$.
These roots have squared length two. The replay checks closure under
all reflections. The system is irreducible, simply laced of rank six
with 72 roots, hence $E_6$.

Write $p_j$ for the sum of $j$th powers of the first five coordinates.
The $D_5$ subgroup allows the basis
$x_1x_2x_3x_4x_5,zp_4,zp_2^2,z^3p_2,z^5$.
The reflection in $(1,1,1,1,1,1)/2$ subtracts $(p_1+3z)/4$ from
each coordinate. Equating coefficients before and after reflection
gives the reduced matrix

$$
\begin{pmatrix}
1&0&0&0&8/3\\0&1&0&0&2/3\\0&0&1&0&-1/3\\0&0&0&1&2/3
\end{pmatrix}.
$$

Use the null vector $(-8,-2,1,-2,3)$. On the plane
$(1,t,t,t,0,0)$ the only nonzero derivatives are

$$
\partial_{x_5}\mathscr P=-8t^3,\qquad
\partial_z\mathscr P=3t^4+6t^2-1 .
$$

The binary quartic pairing of the first derivative with itself is
zero. The second gives $2(-1)3+6^2/\binom42=0$, also zero after
multiplication by the inverse metric $1/3$. The ordered root sum
on the same plane is $144$ after division by twelve.
This excludes $E_6$. Direct sums of the unobstructed ideals are
quantized through the stated order by summing their independent
solutions.

[Replay](verify_semisimple.py) with SymPy from the repository root,

```sh
python subject/foundations/bv/heat/verify_semisimple.py
python subject/physics/d8/roots/replay.py
```

[The log](semisimple.log) records the minimum degree tensor checks and
the two exceptional tests. In the latter the root count is evaluated
both by ordered pairs and by opposite triples.
