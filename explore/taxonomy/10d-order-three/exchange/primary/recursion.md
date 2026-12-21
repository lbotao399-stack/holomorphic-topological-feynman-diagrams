# Local Ward recursion for the balanced primary theory

Take the flat full-wedge holomorphic jet theory on $\mathbb C^5$, with the [constant open pairing](../../ce/README.md), the closed holomorphic divergence kernel, divergence-free primary polyvectors and the [calibrated first disks](sphere.md). Use the heat contacts of the repository. At superdimension zero there is a sequence of local corrections at **every string order** satisfying the integrated master equation. They may be chosen with all open slots differentiated from order two on, with the [specified gauge primitive](README.md) at order two and its specified one-closed-field **sewn image**. The sphere cubic is forced. Higher disks and higher closed vertices are solved for together.

The general quantization theorem in the BCOV scale formalism is due to [Costello–Li, Theorems A and B](https://arxiv.org/pdf/1505.06703#page=47). The calculation here gives a direct contraction for the primary local graph equation, including its compatibility with a prescribed gauge solution. It does not require all tree disks of a particular cyclic formality morphism to stay fixed. There is a [nonzero obstruction space](fixed.md) if one imposes that extra condition.

## Order of a contact

For genus $g$, $h$ occupied traces and $m$ closed fields use string order $n=2g+h+m-1$. Rank $5-r$ polyvectors are represented by closed $r$-forms. Count each open field with length one and each such form with length $r-1$. Count each holomorphic derivative with weight one and the undifferentiated form with weight $r$. The interaction and the integrated obstruction have respectively
$$
 \begin{array}{c|cc}
 &\text{length}&\text{weight}\\ \hline
 \text{interaction}&2n+3&5n\\
 \text{obstruction}&2n+4&5n .
 \end{array}
$$
The gauge cubic has $n=0$. The first disks have $n=1$, with $6-r$ open fields and $5-r$ derivatives. A closed edge pairs complementary degrees with $r+s=6$, removing length four and weight six, then supplies one holomorphic derivative. An open edge removes length two. Derivatives on contracted flags act on currents of the same degree.

A connected tight graph with $L$ cycles has $V=4L+2$ vertices and $E=5L+1$ edges. Let $c$ now count its closed edges and let $n_i$ be the order of vertex $i$. Subtracting the paired lengths and adding the current determinant's weight $5L$ gives
$$
 n=\sum_{\substack{i\ \mathrm{vertices}}}n_i+L-c .
$$
In fact, with $j$ open joins of distinct trace words and $E-c-j$ open splits, the output has
$$
 \begin{aligned}
 h&=\sum_{\substack{i\ \mathrm{vertices}}}h_i+E-c-2j,\\
 m&=\sum_{\substack{i\ \mathrm{vertices}}}m_i-2c,\qquad
 g=\sum_{\substack{i\ \mathrm{vertices}}}g_i+j+c-(V-1).
 \end{aligned}
$$
Empty words vanish. Connectivity requires at least $V-1$ joins or closed gluings, so $g\ge0$. In particular the construction respects the trace bound at every order.

A genus-zero vertex with no trace has $n_i=m_i-1$ and $m_i\ge3$. The unstable linear and quadratic cases are absent from interactions. All other vertices have $n_i\ge m_i$. Hence $2n_i\ge m_i$ and $L\le n$. For $L>0$ fix any vertex $i$ and let $s$ be the number of trace-free genus-zero vertices among the others. The subgraph on these $s$ vertices and $i$ has at most $L+s$ edges. All other closed edges use a closed slot of a remaining vertex. Consequently
$$
 n-n_i\ \ge\ L+2s-(L+s)=s .
$$
For $s=0$ the stronger bound is $L$ because there are no self-edges. Thus every positive-loop term uses strictly lower orders. In the tree bracket there is just one edge. At order $n\ge2$ its terms linear in the unknown are the gauge cubic through an open edge and the first disk through a closed edge. They give $Q_0+\delta$. The other tree terms use known vertices. This reasoning applies also to a single marked obstruction vertex in the integrated identity below.

## Closedness and positivity

The gauge cubic obeys Jacobi. Each linear primary disk is an integrated $Q_0$-cocycle by the cyclic multiderivation identity, or by the [linear disk calculation](onedisk.md). The remaining order-one condition is the hexagon plus half the closed bracket of two first disks, which is zero by the [annulus equation](../README.md#the-two-disk-vertex).

Use the [integrated quadratic identity](../../../../../subject/foundations/bv/marked/README.md#order-by-order-anomaly-classes) before collecting string orders. For the closed kernel one can check its applicability on each fully decorated graph. Expand the constant-coefficient divergence kernel into a sum of constant tensor entries times one endpoint derivative. Each derivative is a current word allowed by the [kernel identity](../../../../../subject/foundations/bv/BV.md). Moving it to the other endpoint changes its sign, as required by integration by parts. Under a face collapse a derivative on an inner output acts by the product rule on all surviving letters and outer spokes. This is exactly the corrected source in the quadratic identity. The divergence has square zero, so a divergence constraint on a contracted leg gives zero. Closed coefficients on surviving legs obey the same constraint. The contraction parity is even for both kinds of edges and the vertex densities are odd. The signed shuffles and stabilizer counts are therefore unchanged. Nondegeneracy of a pairing is needed for a converse from nilpotence, not for this identity.

Suppose the integrated contacts through order $n-1$ vanish. Denote by $A_n$ the remaining order-$n$ contact with the new vertex set to zero. The order count applied to the outer contact shows
$$
                          (Q_0+\delta)A_n=0 .
$$
All sums at fixed order are finite. The order bounds the number of vertices and the number of traces and closed inputs. The length then bounds the number of open inputs.

The following checks place this identity in the **positive** complex.

* By induction all open legs on higher vertices are differentiated. If a first disk has an internal open leg, choose it as the undifferentiated spectator. Cyclicity and integration by parts allow this because the primary has zero divergence. This works also when its closed leg is contracted. If only the closed leg is internal, the closed divergence supplies the missing derivative, giving the current $\operatorname{tr}((dc)^r)$.
* In a positive-loop contact a univalent internal site gives a bridge and hence zero. A cubic carrying an external undifferentiated wave therefore has two internal legs. At zero wave momentum, orient them consecutively. They have identical cycle columns and identical currents. The difference of their coordinate vectors and the positive resistance vector are independent null vectors of the current matrix, so all projective cofactors vanish. Extra current words preserve the vanishing. At tree level an open edge against the gauge cubic is already accounted for by $Q_0$.
* To impose the open positive ideals after balancing, count one per open field and $r$ per closed $r$-form. Their sum is length plus $m$. In a tensor of such modules a free factor gives a free total-momentum module. Otherwise the [Koszul shifts](modules.md#freeness-of-the-quotient) add, so the homology at index $i>0$ is zero if $i$ plus the sum exceeds five. For length at least seven, replacing one positive ideal by all jets is injective after balancing. Indeed the obstruction is first homology with that ideal replaced by the residue field. After setting one other open momentum to zero the same injection still holds. Impose the zero-slot conditions successively by right exactness. Thus simultaneous positivity follows from the individual zeros and the positive quotient injects into the unrestricted one, including at the degree of the closedness test.

## Solving

Use the [translation-linear contraction](modules.md#the-primary-fields). At $n\ge2$ the weight $5n$ is positive. Apply the contraction to $-A_n$. The result is local, has length $2n+3$ and the same weight, and preserves $h+m$ and $g$. It therefore cancels $A_n$ with the required grading. Equivariance preserves the determinant weight. Induction constructs the sequence in formal traces, which evaluates at any balanced rank. The forward [curvature identity](../../../../../subject/foundations/bv/marked/README.md#the-signed-identity-before-imposing-the-equation) with the same endpoint derivatives gives a square-zero corrected local operator. This direction uses no inverse to the divergence. The [descendant lift](descendants.md) preserves the primary restriction.

At order two first subtract $(Q_0+\delta)(P+H)$ from $A_2$ using the [thirteen rows](README.md#local-primitives). The residual has at least one closed field. The contraction never decreases this number, so the additional primitive has no pure-gauge part. Its one-closed component has zero sewn image by the equation on the residual. This proves the prescribed projection. Testing the two-primary one-trace equation on a diagonal projector then forces the [five cubic coefficients](sphere.md#projecting-the-two-primary-equation).

In particular the rational and irrational pieces of the bare three-loop answer enter a solvable **coupled** equation. The bare $O_3$ still has [nonzero classical variation](../../ce/README.md). The calculation makes no identification with an untwisted scattering amplitude or a globally defined background.
