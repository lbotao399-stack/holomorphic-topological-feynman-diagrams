# Rank after all three incident lengths on core 64

Use the seven placements of core 64 with the specific shifts in
[the triangle formula](star.md). After the three position integrations
and the [three incident length integrations](tripod.md) at vertex zero,
the three remaining functions of eleven projective variables are
**linearly independent over the reals**. This is a statement before
the eleven integrations. No symmetrization of length labels is made.

## Terminal functions in the residual variables

The four functions $L,\alpha_1,\alpha_2,\alpha_3$ of
[the moment basis](tripod.md#four-functions-for-all-moments)
remain independent over rational functions of the twelve other
lengths, with real coefficients. In fact this property holds for
the vertex-zero deletion on all fourteen cores.

Here is the specialization proof. Remove zero, keeping its three
neighbours as terminals. After deleting these terminals too,
choose one connected component of the six interior vertices.
Each terminal has an edge to it. Otherwise deleting the
other two terminals from the original core would separate that
component from vertex zero, contradicting the [two-vertex deletion
test](tripod.md#determinant-degree-and-convergence). Cores 49 and 50 allow a singleton
component, while the other twelve have all six vertices connected.

Give each edge inside this chosen component length $\epsilon s_e$.
Give all edges outside the component with neither endpoint in it
length $s_e/\epsilon$. On edges from terminal $i$ to
vertices of the chosen component use length $r_i s_e$. Take all parameters positive.
As $\epsilon\to0$ the effective star resistances tend to
$$
       a_i\longrightarrow r_i\left(\sum_{e:i\ \mathrm{to\ component}}
                                    1/s_e\right)^{-1}.
$$
Indeed for prescribed terminal injections the parallel minimum on
each group of leads gives a trial flow by routing the imbalances on
an interior spanning tree with additional energy tending to zero.
Conversely any minimizing flow has bounded energy, so flows on
edges of length $s_e/\epsilon$ go to zero and the parallel minima give
the matching lower bound. Evaluating the energies for the three
unit pairs determines the three star resistances.

Clear denominators in a putative relation and make this substitution.
The coefficients are Laurent polynomials in $\epsilon$, at least one
nonzero since for fixed $\epsilon,r_i$ the independent $s_e$ allow
arbitrary lengths. Divide by the lowest occurring power and pass to
the limit. Fix generic positive $s_e$ so some limiting coefficient
remains a nonzero polynomial in the $r_i$. This contradicts
[function independence](tripod.md#sharpness-for-the-moment-family)
at independent positive terminal resistances. A constant linear
relation in a projective section extends to all twelve lengths by
the common homogeneity, so one can use the full length field.

## A rational minor

Remove the common factor $U_0^{-27/2}$ after tripod integration,
also leaving out the outer $1/(6\pi^3)$. In rows
$L,\alpha_1,\alpha_2,\alpha_3$ and columns $2,4,6$, the matrix of
rational coefficients at $T_e=e+1$ for zero-based $e=3,\ldots,14$
reduces modulo $1000000007$ to
$$
 \begin{pmatrix}
 805039490 &196403923 &388258128\\
 121668579 &905262542 &439970120\\
 542685905 &133960874 &104870170\\
 111104648 &251742285 &330956363
 \end{pmatrix}.
$$
The determinant on the first three rows is $180533626$ in the field, so the rational coefficient matrix has full
column rank. Together with independence of the four functions,
this proves the assertion. An evaluation of the real-valued
integrand at just one setting would not give such a rank test.

The [replay](post.py) uses the [independent fifteen-length calculation](../../../../notes/reviews/2026-12-13-cartan-core.md)
and the same four-node moment test in each position. It computes
all three columns on $7\cdot1742$ combinations of placement and
incident lengths. Multiply the output by $U^{13}$ to obtain the
tripod polynomial, then contract with the rational
[forward difference rule](tripod.md#finite-rule-and-tests).
All denominators in the modular computation are units. The
[receipt](post.json) lists each placement separately.

~~~sh
python3 -B post.py /tmp/star.jsonl | cmp - post.json
~~~
