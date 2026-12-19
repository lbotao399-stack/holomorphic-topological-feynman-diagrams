# The marked product in arbitrary dimension

Use the [ordered operations](README.md) of the paper. In particular
$D=H+T$, $k_n=(D-1)n+1$, $\mathcal I$ is the interaction and
$\mathcal O_{\rm anom}$ its curvature. All sign exponents use fermion
parity, with $|X|$ the parity of $X$. The auxiliary pair is the
one of [LLC](../../../../sources/LLC_main.tex) at $D=2$, with the
parity of the second member determined by the pairing at general $D$.

## Two marked inputs

First linearize the signed curvature identity. Insert
$\mathcal I+sX$, $s^2=0$, $|s|=|X|+D$ in a supercommutative extension
of the coefficient ring. Write the coefficient of $s$ on the left.
The variation in any interaction slot gives the same expression,
because the kernel transposition contributes $(-1)^D$ and the
transposed densities both have parity $D$. In $\mathbf Q$ choose
the last integrated slot. Moving $s$ through the preceding slots
costs $(-1)^{D(k_n-1)|s|}=1$, then through the derivatives costs
$(-1)^{(D+1)|s|}$. With every slot integrated one can also put
$sX$ at the root, since total momentum is zero and the kernel
changes by the same vertex character upon re-rooting. This gives

$$
\begin{aligned}
\mathbf Q_{\mathcal I+sX}Y
 &=\mathbf QY+(-1)^{(D+1)|s|}s\{X,Y\}_{\mathcal I},\\
\mathcal O_{\rm anom}(\mathcal I+sX)
 &=\mathcal O_{\rm anom}+(-1)^{|s|}s\,\mathbf Q X
 \qquad\text{in the integrated quotient}.
\end{aligned}
$$

In the ordinary interaction slots of
$\{\mathcal O_{\rm anom},Y\}_{\mathcal I}$, put $sX$ just before
$\mathcal O_{\rm anom}$. Move $s$ to the left and transpose the two
densities. The sign exponent is

$$
\big(D(k_n-2)+D+1\big)|s|+D+(D+1)|X|\equiv D|X|\pmod 2 .
$$

In the square of the operator use
$\mathbf Q(sZ)=(-1)^{|s|}s\,\mathbf Q Z$.
Equating coefficients of $s$ in
$\mathbf Q^2Y=(-1)^{D+1}\{\mathcal O_{\rm anom},Y\}_{\mathcal I}$
and multiplying by $(-1)^{D|s|}$ gives the raw ordered identity

$$
\begin{aligned}
\mathbf Q\{X,Y\}_{\mathcal I}
={}&(-1)^{D+1}\{\mathbf QX,Y\}_{\mathcal I}
    +(-1)^{D+1+|X|}\{X,\mathbf QY\}_{\mathcal I}\\
&-\sum_{\substack{n\ge0,\ k_n\ge2\\\mathrm{loop\ orders}}}
\frac{\hbar^n}{(k_n-2)!}
\{\mathcal I^{k_n-2},\mathcal O_{\rm anom},X,Y\}^{(n)} .
\end{aligned}
$$

In the $D=2$ Leibniz identity of LLC the input sign $(-1)^{|X|}$
is already included in the binary bracket. Multiplying the raw
identity by that sign gives the same convention on a solution.

## Marking the edge

Adjoin a decoupled free pair $a,b_{\rm aux}$ of parities $0,D+1$.
The contraction from $a$ to $b_{\rm aux}$ is $1$. The projection
$\mathrm{aux}=0$ puts all auxiliary letters and jets to zero.
Then

$$
\begin{aligned}
A\star B
&=(-1)^{(D+1)|A|}
  \left.\{Aa,b_{\rm aux}B\}_{\mathcal I}\right|_{\rm aux=0}\\
&=\sum_{\substack{n\ge0\\\mathrm{loop\ orders}}}
\frac{(-1)^{(D+1)|A|}\hbar^n}{((D-1)n)!}
\left.\{\mathcal I^{(D-1)n},Aa,b_{\rm aux}B\}^{(n)}
\right|_{\rm aux=0}.
\end{aligned}
$$

Every surviving graph has exactly one auxiliary edge. The tree term is

$$
(-1)^{(D+1)|A|}
\frac{\partial_L}{\partial a}
\frac{\partial_L}{\partial b_{\rm aux}}(Aa\,b_{\rm aux}B)=AB .
$$

No auxiliary letter contracts in $\mathbf Q$. At the root the
uncontracted letters receive no source derivative. Thus
$\mathbf Q(Aa)=(\mathbf QA)a$ and
$\mathbf Q(b_{\rm aux} B)=(-1)^{D+1} b_{\rm aux}\mathbf QB$.
The projection commutes with $\mathbf Q$. Substitution gives the
exact departure from the Leibniz rule,

$$
\begin{aligned}
&\mathbf Q(A\star B)-(\mathbf QA)\star B-(-1)^{|A|}A\star\mathbf QB\\
&\qquad=-(-1)^{(D+1)|A|}
\sum_{\substack{n\ge0,\ k_n\ge2\\\mathrm{loop\ orders}}}
\frac{\hbar^n}{(k_n-2)!}
\left.\{\mathcal I^{k_n-2},\mathcal O_{\rm anom},Aa,b_{\rm aux}B\}^{(n)}
\right|_{\rm aux=0}.
\end{aligned}
$$

The right side vanishes on every reduced solution. Hence the product
descends to cohomology, since the product of a closed representative
with a boundary is a boundary on either side. The constant $1$ is a
unit. A positive-loop graph with a unit argument would have a leaf
on the marked edge. Deleting it leaves $Dn$ edges with $n$ loops,
contrary to local admissibility. At $D=1$ every additional edge
would require another letter on the unit.

For a fixed classical interaction the number of inserted densities
is $(D-1)n$, so it is $n$ only at $D=2$ for $n>0$.
At $T\ge2$ the product is ordinary multiplication, and at $T=1$
its odd-loop graphs vanish. At $H=0,T=1$ the distinction between
the marked and ordered products is [explicit](tqm.md).
The calculation establishes the chain map property. Associativity
requires a separate argument and fails in general for one mark.

## A nonzero interacting example

On $\mathbb C^H$, $H\ge2$, take even letters $c_i$ and their
partners $b_i$ of parity $H+1$ for $0\le i\le H$.
Normalize the oriented contraction from $b_i$ to its own $c_i$ to
one. Let $g$ be odd with its conjugate absent from the vertices.
Consider

$$
\mathcal I=\sum_{\substack{1\le i\le H\\\mathrm{paired\ species}}}
 b_{i-1}g c_i,\qquad A=c_0,\qquad B=b_H .
$$

The tree equation holds since two joined vertices leave $g^2=0$.
A loop in the interaction alone would require a cycle in the
strictly increasing list of species. More explicitly, each vertex
has at most one incoming and one outgoing contraction and every
line advances the index. Thus the full equation holds.

Write $\mathsf P_1$ for the one-loop term of the marked product.
Extract the coefficient of $(\partial_1 g)\cdots(\partial_H g)$
with the derivatives ordered as written and remove the common
$c_{H,0}$ of the bracket. All $H$ vertices must occur once in
$Q_1(AB)$. In $\mathsf P_1(Q_0A,B)$ the first vertex is absorbed in
$Q_0 A$ and the auxiliary edge closes the polygon. In
$\mathsf P_1(A,Q_0B)$ the last $g$ stays undifferentiated at the
root. No chain with $H-1$ vertices joins $A,B$ in $\mathsf P_1(A,B)$,
and a single external letter cannot close the one-loop polygon in
$Q_1 A$ or $Q_1 B$.

The polygon determinant has absolute coefficient $1/H!$ on distinct
directions. The $H!$ assignments of these directions to the $g$'s
have the same sign, since the letters are odd. The two remaining
terms must agree by the identity. [Direct contraction](verify_chain.py)
gives $(-1)^H$ for each at $H=2,\ldots,7$ and its negative for
$A$ prefixed by an undifferentiated odd spectator, kept first in
the extracted monomial.

## Replay

From the repository root with the dependencies of `htk`,

```sh
python subject/foundations/bv/marked/verify_marked.py
python subject/foundations/bv/marked/verify_chain.py
```

[Marked graphs](verify_marked.py) use independent names for every
incident letter, one surviving letter per vertex and explicit left
derivatives in the indicated edge order. For each composite the
code compares the two-step Wick signs to the two shuffles face
by face and sums the four channels with exact cycle integrals.
It varies both parities, incidence orientations, labels, edge
orders, sources and current insertions. The [log](marked.log)
contains 160 identities with 1,032 nonzero face contributions.
Every channel is detected by a single-channel sign change in every
stratum. The [chain log](chain.log) uses repeated odd fields in an
actual interaction.
