# Constant field strengths in the seventh bulk equation

At unit coupling take $X$ divergence-free, $F$ a closed two-form,
and $f$ an arbitrary constant two-form. For each integrated polynomial
$A$, use $I_s A$ for the coefficient of $t^s$ in $A(X,F+tf)$.
This includes the binomial factor. The [six simultaneous equations](../odd/through-eleven.md)
have a choice of seventeen-input primitive components $Y_w$ such that
$$
 \begin{aligned}
 d_0Y_w+d_2Y_{w-2}+(R_7)_w&=0,\qquad w=1,3,5,7,9,11,\quad Y_{-1}=0,\\
 I_{11}Y_{11}&=0,\\
 I_{12} C_{13}&=0,\qquad C_{13}=(R_7)_{13}+d_2Y_{11}.
 \end{aligned}
$$
Here $d_0$ is transport, $d_2$ replaces a vector by
$(F\wedge F)^\sharp/2$ using the volume, and $R_7$ is the
[seventh residual](../filtered.md#the-seventh-order-class).
The last two equalities are conditions on a representative. An
[exact change](highest.md) can give the respective values $44,-44$
on the explicit waves there.

## The common lower representatives

Use the differentiated integrated complex $S$ with the ten constant-form
actions zero, as in the [positive-jet comparison](../origin/positive.md).
One derivative on each vector and on each field strength is sufficient.
The three starting corrections $J,K,B$ have zero constant-form insertion
by the [curvature calculation](../../curvature-coupling/fourth-order/#what-constant-insertion-actually-tests)
and the [simultaneous choice of the third primitive](../../curvature-coupling/fourth-order/STRONG.md#application-to-the-primitive).
For $J$ one can use the insertion on its Euler derivatives before
making any internal contraction.

Suppose the lower inputs have these properties. A tree contraction
of corrections commutes with constant insertion as a derivation.
At positive loop count an external classical field strength occurs
at a bivalent vertex. Its zero momentum gives zero there by the
[bivalent heat composition](../../curvature-coupling/fourth-order/#strict-reduction-and-translations).
In the marked case at two and four loops the remaining top degrees are
$$
             5(13-1)=6(12-2),\qquad 5(25-1)=6(22-2).
$$
All remaining differentials are horizontal for the common dilation.
At a higher vertex the constant shift commutes with every other
variation. Total derivatives there vanish by momentum conservation
including the internal flags. Divergence ambiguities vanish against
the exact potential shifts on edges. The same arguments on the vector
slots and the [two Wick orientations](../sixth.md#ten-constant-two-form-equations)
give positive vector orders and all ten Ward identities. Thus the
strict residual has zero constant insertion. At the arities in question
the individual conditions hold simultaneously by
[translation depth](../wall/current.md#integration-and-gradient-shifts).
Indeed for $h$ vectors and $w$ forms at determinant order $n$ the
jet weight with the four-form and two-form shifts is $5n+5h$.
The bound needed is $5+4h+2w$, and at curvature order $k$ on the
residual their difference is
$$
         5n+h-2w-5=7k-(w+7)/2>0
         \qquad (4\le k\le7,\ w\le2k+3).
$$

Starting with the simultaneous physical choice, move successively
orders four, five and six into $S$. For the ordinary weight $5T$,
$T=2k-3$, the two [inclusion isomorphisms](../origin/positive.md)
use the following lengths and ordinary degrees.
$$
\begin{array}{c|c|cc|cc}
 k&T&\text{input}&\text{residual}&\text{input degree}&\text{residual degree}\\\hline
 4&5&11&12&16&17\\
 5&7&13&14&18&19\\
 6&9&15&16&20&21
\end{array}
$$
Injectivity on the residual gives a primitive in $S$. Surjectivity
on the input gives a closed correction in $S$ matching the previous
primitive modulo $Q=d_0+d_2$. Implement the remaining boundary by
the [bulk flow](../wall/branch.md#changing-the-representative)
on the entire interaction through order seven. The defect changes
linearly in the previous defect. Its first possible order is seven,
so the flow with a positive-order generator preserves every solved
seventh equation. This includes a partial solution since the first
possible defect still has order seven. In particular the changed
$Y_1,\ldots,Y_{11}$ include the full induced terms. Reapply the
preceding heat argument at each order. This gives $I_1R_7=0$ and
hence $I_sR_7=0$ for every $s>0$ with these same choices.

## Removing the highest coefficient

Write $D_f^-F=-\partial\iota_X f$, $D_f^-X=0$. The shifted transport
equation follows by substituting $F+tf$ in the differential,
$$
              I_s d_0=d_0 I_s+D_f^- I_{s-1}\qquad (s\ge1).
$$
In $d_2$ at least one derivative hits the pair replacing a vector.
Thus $I_{11}d_2Y_9=0$. On vector tests preserving $f$, the term
$D_f^- I_{10}Y_{11}$ vanishes as well. The remaining six-vector
coefficient is closed on the stabilizer. The
[rank-two calculation](vertical/) gives a polynomial generator
$Z_{11}$ with $I_{11}Z_{11}=0$ and
$D_f^- I_{10} Z_{11}=I_{11}Y_{11}$. Make the change
$$
 \begin{aligned}
 Y_{11}&\longmapsto Y_{11}-d_0Z_{11},\\
 Y_{13}&\longmapsto Y_{13}-d_2Z_{11},\\
 C_{13}&\longmapsto C_{13}+d_0d_2 Z_{11}.
 \end{aligned}
$$
The second line records the induced component even before choosing
a solution at thirteen. The first five equations are unchanged and
$d_0^2=0$ preserves the sixth. The changed $Y_{11}$ has at most
ten constant slots. The changed $C_{13}$ has at most eleven.
These statements concern arbitrary polynomial jets, including $F=0$.

## Removing the next coefficient

Use the [normal transport primitive](normal/) at eleven constants.
On the rank-two locus the five-vector coefficient has two active
field strengths. Denote the vector on the normal three-space
corresponding to a restricted field strength by $W$.
For a constant normal vector $b$, the primitive is killed by both
replacements $X\mapsto W$ and $W\mapsto[b,X]$. These conditions
reduce the lift to relations on four normal momenta. They lift
polynomially by contraction of a six-form in five dimensions.
The [linear vector insertions](normal/#actual-changes-and-the-extra-linear-tests)
and [detection calculation](normal/detection.md) give a positive
coefficient $T(f)$ with $I_{11} C_{13}=D_f^-T(f)$ for this choice
of $Y_{11}$. Replacing the ten explicit copies of $f$ by $F$ gives
$B_{13}$ with
$$
  I_{10}B_{13}=T(f),\qquad I_{11}B_{13}=0,\qquad
  I_{12}(C_{13}-d_0B_{13})=I_{11}(C_{13}-d_0B_{13})=0.
$$
Take the partial thirteen-field input $-B_{13}$. The first six
equations still hold. The [four-vector extension](normal/extension.md)
concerns the next lowering test alone.

## Ten constant slots

For the [ten-constant calculation](ten/) take the partial input
$Y_{13}=-B_{13}$ from the preceding step. On the rank-two orbit
there are now three active normal fields. The
[two-wave calculation](ten/two-waves.md) on five strict vectors
leaves one possible class among seventy directions. The
incoming polynomial at Taylor orders $(14,14)$ removes it.
The [constant insertion argument](ten/positive.md) turns the
transport primitive into a positive one. The polynomial changes
to $Y_{13}$ give
$$
   A=C_{13}+d_0Y_{13},\qquad d_0 A=0,\qquad
   I_{10} A=I_{11} A=I_{12} A=0 .
$$
The first six equations are unchanged. Include the resulting
$d_2Y_{13}$ at fifteen field strengths.

## Nine constant slots

The [normal transport calculation](nine/) treats four active forms.
The last all-vertical restrictions have [three](nine/three/),
[four](nine/four/) and [five](nine/five/) strict arguments at the point.
Their vanishing, [positive insertion](nine/positive.md) and the
[eight-slot lift](nine/#eight-slot-lift) give a new $Y_{13}$ with
$$
 A=C_{13}+d_0Y_{13},\qquad d_0A=0,\qquad I_j A=0\quad (9\le j\le13).
$$
All changes are polynomial at unit coupling. Only $Y_{13}$ is
changed at this step. Its full $d_2Y_{13}$ remains in the next
equation.

## Remaining coefficients

The [three-constant calculation](ward-three.md) gives a sufficient
endpoint. Once $I_4 A=0$, the closed $A$ is $d_0$-exact.
The argument uses the [common lowering kernel](lowering.md),
[linear lift](ward-tail.md) and [quadratic lift](ward-two.md).
The coefficients with four through eight constants remain to be
removed on this representative. No Ward condition on $Y$ at
seventh order has been imposed.

The lowering, normal transport and normal-wave calculations are due to the independent
reviewer mt_five_review. Run the following command with Python 3.11
or later, NumPy, python-flint and a C++20 compiler.
~~~sh
sh replay.sh
sh ten/replay.sh
sh nine/replay.sh
~~~
