# Several marked edges at one root

For $D=H+T\ge2$ the [marked product](product.md) on
$H(\mathbf Q)$ is unital, associative and graded commutative.
There is a cochain identity with all six terms even when the
inputs are not closed. Higher marks give a single square-zero
operator on an auxiliary module. At $n$ loops at most $n+1$
edges can be marked at the root. The [rank-one ABJM
calculation](../../../physics/abjm/contacts.md) attains this
bound at every even order, with a nonzero higher differential.

Use the [ordered bracket and reduced equation](README.md), in
the local bulk limit. All external insertions are polynomial
in holomorphic jets, or series read coefficientwise. Use $|X|$
for the parity of an insertion $X$. Parallel edges vanish in
these dimensions. The [worldline](tqm.md) provides a
counterexample without the restriction.

## The auxiliary module

For each insertion $X_i$ use a separate decoupled pair
$a_i,b_{{\rm aux},i}$ with parities $0,D+1$ and contraction
$+1$ in that order. Take independent parameters $s_i$ of
parities $|X_i|+D$, each with square zero even when even.
Extend the interaction by
$$
 \mathcal I_s=\mathcal I+
 \sum_{\substack{i\\\mathrm{marked\ inputs}}}s_i X_i a_i .
$$
Apply the ordinary differential formula with this interaction,
then set all $a_i$ and their jets to zero. Keep the undifferentiated
$b_{{\rm aux},i}$ at the root and take degree at most one in each.
Call the resulting operator $\mathbf Q_s$.

This projection commutes with composition. A surviving $a_i$ or
one of its derivatives at the root cannot contract in an outer
step, since there is no $b_{{\rm aux},i}$ in the interaction.
No surviving root letter is differentiated. In each step every
inserted $a_i$ must therefore contract with its own root partner.
These are exactly the prescribed marks.

Apply the signed formula for $\mathbf Q^2$ to $\mathcal I_s$.
The term of degree zero in the parameters vanishes by the reduced
equation. Terms of degree at least two **in the curvature slot**
carry at least two $a$'s, possibly differentiated. In the outer
bracket both must go to the same root. This gives two parallel
edges. Their one-cycle subgraph has two edges and would require
$D\le 2-1$ by the [local count](../../../../papers/unified/sections/s03_counting.tex).
Current words do not change that count. The linear curvature slot
is given by the [first variation](product.md#two-marked-inputs).
In the integrated quotient it is
$$
 \sum_{\substack{i\\\mathrm{marked\ inputs}}}
 (-1)^{|s_i|}s_i(\mathbf QX_i)a_i .
$$
Indeed root the linear variation at the varied entry. All its
surviving derivatives then fall on the other factors. Hence
$$
 \boxed{\mathbf Q_s^2=0\quad\text{if all }\mathbf QX_i=0 .}
$$
This need not be a solution of the master equation for the enlarged
field theory. The assertion is about its action after projection.

For a term using $r$ distinct parameters at $n$ loops the respective
numbers of original interactions and physical contractions are
$$
 k_n-r=(D-1)n+1-r,\qquad Dn+1-r .
$$
The factorial left after extraction is $1/(k_n-r)!$. Permutations
of the inserted densities have even total sign after including
their coefficients and the vertex character. Here $k_n$ is the
number of integrated entries of the loop bracket. At positive
loop order deleting the root leaves a connected graph. Otherwise
apply the local count to each of the $l$ components together
with the root and add. The bound becomes
$(D-1)|I|\le D(|V|-1)-l$, while the total count is equality
at $l=1$. Here $I,V$ are the edges and vertices. Thus at least
$|V|-2$ edges miss the root and
$$
 r\le\deg_\Gamma(\mathrm{root})\le n+1 .
$$
At $r=n+1$ deleting the root leaves a tree and the root only
carries auxiliary edges. The same bounds hold at tree level.
If every interaction has at most one dual letter and every
physical contraction consumes one, the input operators must
supply at least $n$ dual letters. Each interaction with no dual
letter raises this minimum by one. These counts refer to graph
loops, before any extra powers carried by the vertices themselves.

## Two marks with arbitrary parities

Write $X,Y$ for the two left inputs, $B$ for the output slot.
Use $x=|X|$, $y=|Y|$, $p=D+1$, $u=x+D$, $v=y+D$ in sign
exponents modulo two, and write $b_i=b_{{\rm aux},i}$ here.
For the two marks $\gamma=(X,B)$ and $\gamma'=(Y,B)$ use the
ordered operation with no additional input sign. Explicitly
$$
 \{X,Y,B\}_{\mathcal I}^{\gamma,\gamma'}=
 \sum_{\substack{n\ge0,\ k_n\ge2\\\mathrm{loop\ orders}}}
 \frac{\hbar^n}{(k_n-2)!}
 \left.\{\mathcal I^{k_n-2},Xa_1,Ya_2,b_1b_2 B\}^{(n)}
 \right|_{\rm aux=0}.
$$
The following identity holds before taking cohomology.
$$
\begin{aligned}
 &X\star(Y\star B)-(-1)^{xy}Y\star(X\star B)\\
 &\quad=(-1)^D\Big(
 \mathbf Q\{X,Y,B\}_{\mathcal I}^{\gamma,\gamma'}
 +\{\mathbf QX,Y,B\}_{\mathcal I}^{\gamma,\gamma'}\\
 &\qquad+(-1)^x\{X,\mathbf QY,B\}_{\mathcal I}^{\gamma,\gamma'}\\
 &\qquad+(-1)^{x+y}\{X,Y,\mathbf QB\}_{\mathcal I}^{\gamma,\gamma'}\Big).
 \tag{1}
\end{aligned}
$$

For the signs, a single mark gives
$\mathbf Q_s(b_1B)=(-1)^p b_1\mathbf QB+s_1(X\star B)$
when only the first pair is present. With both pairs the expansion is
$$
\begin{aligned}
 \mathbf Q_s(b_1 b_2 B)={}& b_1 b_2\mathbf Q B
 +(-1)^{px}s_1 b_2(X\star B)
 +(-1)^{p(y+1)}s_2 b_1(Y\star B)\\
 &+(-1)^{x+y+xv}s_1s_2\{X,Y,B\}_{\mathcal I}^{\gamma,\gamma'}.
\end{aligned}
$$
In the second term moving the spectator $b_2$ to the front
crosses $X$, $b_1$ and the Wick operator. The last two crossings
cancel. In the third term $b_1$ crosses $Y$ and the Wick operator.
In the fourth, moving the two parameters left costs
$(p+D(k_n-2))(u+v)+xv=x+y+xv$.

Extract $s_1s_2$ in the signed square identity. The exponent
for $X\star(Y\star B)$ on the left is
$p(y+1)+v+uv$. Divide all terms by this sign. The remaining
left exponents, in order $Y\star(X\star B)$, $\mathbf Q$ acting after the
two marks, and $\mathbf Q$ acting on $B$ before the two marks, are $1+xy$, $p$, $p+x+y$.
On the right, place the linear curvature last among the integrated
inputs. If $X$ is in the curvature the exponent before division
is
$$
 p+u+(u+v)+uy+uv+D+(x+1)y .
$$
The last two terms exchange $Y$ with $\mathbf QX$.
For $Y$ in the curvature it is $p+v+(u+v)+xv$.
After division they are $D$ and $D+x$. Moving the two homotopy
terms on the left gives (1).

For $D=2$ the bracket of [LLC](../../../../sources/LLC_main.tex),
§6, includes the input sign $(-1)^x$ for the binary operation
and $(-1)^y$ for this ternary operation. Its first and second
root contractions with the spectator kept on the left have
signs $(-1)^x$ and $(-1)^{y+1}$. For closed inputs its homotopy
has the coefficient $(-1)^y$. With $n$ interactions it uses
$n+1$ loops and $2n+1$ physical contractions. A merger of
$X,Y$ away from the root is the vanishing parallel-edge channel.

## Product prefactor in two complex dimensions

For $(H,T)=(2,0)$ put the auxiliary edge last as in LLC,
equations `eq-productedges` and `eq-normal-ordering-J`.
It acts first. Its odd derivative passes the $n$ even interactions
and $X$, cancelling the input sign $(-1)^x$. There are $2n$
remaining edge operators, with their original order. The
normalization of `eq-1-7` multiplies the heat sum by $(-8\pi^2)^n$
to give $\mathcal I_\Gamma$. Solving both current constraints
on a tree containing the mark has determinant
$(\det B_T)^2=1$ for its grounded incidence matrix $B_T$.
This leaves $2n+1-(n+1)=n$ complementary two-component
currents, each integrated with $-d^2y$ in LLC's orientation.
Hence the factor in front of the resulting labelled current
integrals is
$$
 \frac{(-8\pi^2)^{-n}}{(k_n-1)!}
 =\frac{(-1)^n}{n!(8\pi^2)^n}.
$$
No extra marking multiplicity occurs. Summing the heat edge
was already part of the kernel. The [one-edge pairing
check](../../../literature/repro_llc_arithmetic.log) and
[ordered product tests](marked.log) use this separation.

## Consequences

A positive-loop graph with a unit left or right has a leaf.
Deleting that leaf gives $Dn$ edges with $n$ loops, violating
the local count. At $D=2$ this would require
$2n\le2(n+1)-3$. At zero loops the single mark returns
the ordinary product. Set $B=1$ in (1) for closed inputs.
This proves graded commutativity on cohomology. On classes,
moving $Y$ through the outer product, using (1), and moving it
through the inner product gives
$$
 (X\star B)\star Y
 =(-1)^{(x+|B|)y}Y\star(X\star B)
 =(-1)^{|B|y}X\star(Y\star B)
 =X\star(B\star Y).
$$

The [replay](verify_common.py) uses ordered derivatives in both
stages with independent parities on the three inputs. It
contracts the two actual marked edges and compares the six
signed channels to the quadratic graph relation, retaining
pure-interaction terms on the other side before imposing the
equation. It includes derivative words and both parities of $D$.
The [record](verify_common.log) has 1,656 signed contributions.
From this directory run

~~~sh
python3 -B verify_common.py | cmp - verify_common.log
~~~
