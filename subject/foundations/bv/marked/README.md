# Curvature, nilpotency and the marked product

**[P+C]** B1, B7 and B8. Use the
[bracket definition](../../../../papers/unified/sections/s02_kernel.tex)
of the paper, with a nondegenerate constant Batalin–Vilkovisky pairing.
Take the full algebra of polynomial local operators on holomorphic
jets on $\mathbb C^H\times\mathbb R^T$, $D=H+T\ge1$. Densities
in integrated slots are taken modulo holomorphic total derivatives.
Work coefficientwise in the loop parameter $\hbar$. The interaction
$\mathcal I$ may itself be a series of polynomial densities.

For a **fixed** interaction the exact equivalence is

$$
\boxed{\displaystyle
\mathbf Q^2=0\quad\Longleftrightarrow\quad
\mathcal O_{\rm anom}=0
\quad\text{modulo total derivatives and field-independent terms}.}
$$

Here $\mathcal O_{\rm anom}$ is the full quantum master equation
left hand side. Replacing it in this assertion by its cohomology
class gives a false statement. For example the parity-graded
worldline model in [the explicit counterexamples](tqm.md) has
$\mathcal O_{\rm anom}=-\hbar^2q^4/8$ exact for the classical
differential, yet $\mathbf Q^2 p=-\hbar^2q^3/2$. A local correction
kills the curvature exactly. A second example separates the scalar
anomaly from the action on observables.

For a solution of the reduced equation, the
[marked product](product.md) satisfies

$$
\mathbf Q(A\star B)=(\mathbf QA)\star B+(-1)^{|A|}A\star\mathbf QB
$$

at every order. For $D\ge2$ the [several-mark calculation](common.md)
proves associativity and graded commutativity on cohomology.
At $n$ loops at most $n+1$ edges are marked at one root.
Here $|A|$ is the fermion parity. The theorem is
about the local graph operations, with the zero topological momentum
limit in the paper. The [cutoff calculation](cutoffs.md) treats
external topological momenta, the finite upper faces and changes
of the heat cutoffs.

## The signed identity before imposing the equation

Write $k_n=(D-1)n+1$ as in the paper. There are $Dn+1$ edges and
$k_n+1$ vertices in a connected tight graph. Let
$\{\cdots\}^{(n)}$ be the ordered Wick bracket with the last entry
rooted. It contains the paper's factor $c_{H,T}^n$,
$1/(Dn+1)!$ for the edge order and the normalized cycle kernel
$\hat{\mathcal K}_\Gamma$ of [the graph identity](../BV.md).
All derivative operators use left derivatives. A free coefficient
passes a contraction of two letters with parity $D+1$. For clarity
in comparing signs, in this section the bracket is the raw ordered
operation, before moving any signs onto its inputs.

With $\mathcal I^k$ denoting $k$ entries, the interaction-dressed
binary bracket has the same definition as the one in
[LLC, Eq. (2-51)](../../../../sources/LLC_main.tex) with the number
of inserted vertices fixed by $D$. Thus

$$
\begin{aligned}
\mathbf QY&=
\sum_{\substack{n\ge0\\\mathrm{loop\ orders}}}
\frac{\hbar^n}{k_n!}\{\mathcal I^{k_n},Y\}^{(n)},\\
\mathcal O_{\rm anom}&=
\sum_{\substack{n\ge0\\\mathrm{loop\ orders}}}
\frac{\hbar^n}{(k_n+1)!}\{\mathcal I^{k_n+1}\}^{(n)},\\
\{X,Y\}_{\mathcal I}&=
\sum_{\substack{n\ge0\\\mathrm{loop\ orders}}}
\frac{\hbar^n}{(k_n-1)!}\{\mathcal I^{k_n-1},X,Y\}^{(n)} .
\end{aligned}
$$

An integrated slot is insensitive to a total derivative. For a
chosen vertex $v$ its multiplier in direction $i$ is the surviving
momentum $\lambda_v^i$ minus $(B^{\mathsf T}y)^i_v$ by the two endpoint
signs of a derivative on a contracted letter. This is zero by the
Kirchhoff equation. Here $B$ is the incidence matrix and $y$ the
holomorphic current. At a rooted vertex no source acts on its
surviving letters. The distinction is necessary for the converse.

The signed two-stage identity is

$$
\boxed{\displaystyle
\mathbf Q^2Y=(-1)^{D+1}\{\mathcal O_{\rm anom},Y\}_{\mathcal I}.}
$$

To prove it, first take $T\le1$ and use the [normalized quadratic
identity](../BV.md), Theorem A, with its [vanishing lemma](../V_T1.md). For an inner edge set $S$ its two
signs are the edge shuffle to put $S$ first, raised to $D+1$, and
the non-root vertex shuffle putting the inner non-root vertices
first, raised to $D$. The proof there includes all current words.
Collapsing $S$ replaces the inner source by the surviving momentum
minus the incident exterior currents. This is exactly the product
rule when derivatives of the inner output act on letters later
contracted in the outer graph.

Let the outer and inner loop numbers be $r,s$. The interaction
density has parity $D$ by evenness of the action. Each contracted
pair has parity $D+1$ by oddness of the integrated pairing.
Thus the entire Wick operator of a bracket has parity
$(Dn+1)(D+1)=D+1$ modulo two. Put outer edges first, so that the
inner derivatives act first. Moving the inner edge block to the
front in the quadratic identity contributes
$(-1)^{(Dr+1)(Ds+1)(D+1)}=(-1)^{D+1}$.

* When the root belongs to the inner set, take the $k_r$ outer
  interactions first, then $k_s$ inner ones and $Y$. The vertex
  sign is $(-1)^{D k_r k_s}=(-1)^D$. No extra sign is incurred by
  the inner derivatives crossing the first interactions since
  $D(D+1)$ is even. This gives $-Q_r Q_sY$
  with the respective loop contributions.
* Otherwise take the $k_s+1$ inner interactions first and the
  $k_r-1$ other interactions next, then $Y$. The vertex shuffle
  is trivial. The collapsed density has parity $D+1$. Moving it
  to the last integrated position contributes
  $(-1)^{D(k_r-1)}=1$ from the kernel and no field sign.
  This gives the curvature term with sign $(-1)^{D+1}$.

Relabeling changes neither weighted contribution. The shuffle
counts divided by $(k_r+k_s)!$ give $1/(k_r!k_s!)$ and
$1/((k_r-1)!(k_s+1)!)$, respectively. The edge count cancels the
edge-order factorial in exactly the same way. Summing with
$\hbar^{r+s}$ proves the identity, including $D=1$ where many loop
orders share one arity. For a series $\mathcal I$ this is applied
to each coefficient after expanding the inserted entries.

For $T\ge2$ a positive total loop order places a positive loop in
at least one of the two pieces. That piece is zero at every source
and with every holomorphic current word by the square of the real
Pfaffian form. At zero loops an individual composite is a three-vertex
tree. In a one-edge collapse, putting the inner edge and inner
non-root vertex first makes the incidence determinant the product
of the two tree determinants after adding the inner columns at the
collapsed vertex. Undoing the permutations multiplies by the edge
and vertex shuffle signs. With the powers $D+1,D$ in the identity
and the tree characters to power $D$, only the first power of the
edge shuffle remains, times a common sign. The two choices cancel,
since the unique tree current is unchanged. This proves the local
graph identity also for $T\ge2$. Equivalently the curvature equality
then reduces to Jacobi for the classical bracket.

## The converse and its exact scope

If the reduced equation holds, every bracket on the right vanishes.
In addition to total derivatives, a constant in an integrated slot
has no letter to contract in a connected graph.

Conversely let $\hbar^j F$ be the first nonzero reduced coefficient.
All lower coefficients give zero in the dressed bracket. At this
order only its tree part survives. Applied to a single undifferentiated
letter it is the Euler derivative of $F$ multiplied by the inverse
pairing, up to the sign of the letter. Indeed, for a jet $\partial^J X$
of a letter $X$ with multi-index $J$, the contracted derivative
multiplies by $(-y)^J$ and the only edge carries all the uncontracted
momentum at the integrated vertex. The coefficient is therefore

$$
\sum_{\substack{J\\\mathrm{jet\ multi\text{-}indices}}}
(-\partial)^J\frac{\partial_L F}{\partial(\partial^J X)} .
$$

If $\mathbf Q^2=0$ these expressions vanish for every letter,
by nondegeneracy. Separate the field degrees of $F$.
For each positive homogeneous degree $k$ write $F_k$ for the
corresponding density. Euler's identity and integration by parts give

$$
k F_k =
\sum_{\substack{X,J\\\mathrm{letters\ and\ jets}}}
(\partial^J X)\frac{\partial_L F_k}{\partial(\partial^J X)}
\equiv
\sum_{\substack{X\\\mathrm{letters}}}X
\sum_{\substack{J\\\mathrm{jet\ multi\text{-}indices}}}
(-\partial)^J\frac{\partial_L F_k}{\partial(\partial^J X)}
=0
\quad\pmod{\text{total derivatives}} .
$$

The displayed products put the differentiated letter to the left,
which accounts for odd variables. In characteristic zero each
$F_k$ is therefore zero in the quotient, a contradiction.
This test needs the elementary fields, ghosts and antifields on
the operator side. Nilpotency on a smaller observable subalgebra
alone need not detect these derivatives.

## Order-by-order anomaly classes

In the same reduced quotient $\mathbf Q\mathcal O_{\rm anom}=0$.
For fixed total loop number $n$, denote by $U_{r,s}$
the integrated expression with outer $r$, inner $s$,

$$
U_{r,s}=\frac{\{\mathcal I^{k_r},
                 \{\mathcal I^{k_s+1}\}^{(s)}\}^{(r)}}
               {k_r!(k_s+1)!},\qquad r+s=n .
$$

Apply the curvature identity to $Y=\mathcal I$.
The left side contributes $(k_s+1)U_{r,s}$. On the right,
moving the integrated obstruction from the penultimate to the last
slot gives $(-1)^D$ from the kernel and no field sign since
$D(D+1)$ is even. This gives $-k_r U_{r,s}$ including the
curvature sign. Thus $(k_s+1)+k_r=(D-1)n+3$ times the sum of
$U_{r,s}$ is zero. This works for a formal series by first keeping
loop number separate from the order of the inserted coefficients.

Suppose corrections through order $j-1$ already cancel the reduced
curvature. Its order-$j$ coefficient is closed for the classical
differential $Q_0$. Adding $\hbar^j\mathcal I_j$ changes it by
$Q_0\mathcal I_j$ in the integrated quotient. Its cohomology class
vanishes exactly when a correction at this step exists. A compatible
sequence of such corrections is equivalent to a nilpotent corrected
operator by the fixed-action theorem. This is the distinction in B1.

## Checks and sources

* [Origin of the sign and comparison to the source graph weights](origin.md)
* [Anomaly tests and the correction matrix](anomalies.md)
* [Product, signed defect and replay](product.md)
* [Moyal comparison and counterexamples](tqm.md)
* [Cutoffs and regulator dependence](cutoffs.md)
* [Original graph theorem and its independent sign controls](../BV.md)
* [Gaiotto, Kulp and Wu](https://arxiv.org/abs/2403.13049), composite
  brackets, quadratic relations and topological quantum mechanics
* [LLC](../../../../sources/LLC_main.tex), heat-edge origin, Eqs. (2-46),
  (2-48), (2-51), (2-52) and the marked product. The auxiliary
  construction and the worldline commutator are used here as prior
  results.
