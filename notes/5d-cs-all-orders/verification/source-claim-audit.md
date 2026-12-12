# Primary-source and proof-scope audit — December 9, 2026

This audit accompanies the bounded revision of the original all-orders
manuscript. The author field is preserved as supplied. The revision does not
change a kernel, anomaly coefficient, counterterm, invariant tensor or
cohomology result. It supplies a missing exterior-algebra step and separates
the analytic hypotheses, obstruction-theory input and physical interpretation.

## Sources read and the claims they support

Page numbers below are the printed page numbers of the linked versions.

| Primary source | Pinpoint | Application and limit |
|---|---|---|
| [M. Wang and B. R. Williams, *On the renormalization and quantization of topological–holomorphic field theories*, arXiv:2407.08667v3](https://arxiv.org/pdf/2407.08667v3) | Proposition 3.18, pp. 27–29, and Corollary 3.19, p. 29 | Continuity of decorated graph distributions on compactly supported external tests and the finite positive upper-heat-scale limit. The manuscript fixes a graph, finite decorations and finite upper scale before invoking these statements. |
| Same source | Proposition 3.21, pp. 32–37 | The total-collision integral vanishes for non-Laman graphs; in the Laman case it is a constant-coefficient holomorphic differential operator on diagonal test jets. The stated derivative bound is the total edge-decoration order plus the number of edges minus one. This does not by itself establish the manuscript's invariant cohomology calculation. |
| Same source | Proposition 3.22, pp. 37–38 | Proper collision faces factor through a contracted graph with local holomorphic derivative decorations. A lower-order solved equation cancels the corresponding lower-order face contribution. |
| Same source | Proposition 3.23, p. 39 | For at least one topological direction, a real reflection makes odd-loop anomaly contacts vanish. The use here is for one real direction, not a claim that all loop contacts vanish. |
| [K. Costello, *Renormalisation and the Batalin–Vilkovisky formalism*, arXiv:0706.1533v3](https://arxiv.org/pdf/0706.1533v3) | Proposition 12.0.3(3), p. 50; Lemma 12.0.4, p. 52; Lemma 14.4.2, p. 60 | The obstruction germ depends on local germs; the first unsolved obstruction is local and closed; the construction applies on an arbitrary open set. These are the local statements used after the heat-kernel contact has been placed in the manuscript's full-exterior local complex. The manuscript does not transfer a global compact-manifold theorem to the noncompact spacetime without its hypotheses. |
| [K. Costello, *M-theory in the Omega-background and 5-dimensional non-commutative gauge theory*, arXiv:1610.04144v1](https://arxiv.org/pdf/1610.04144v1) | Section 8.4, pp. 38–39; Theorem 8.4.1, p. 39 | The single-superfield action is obtained by an Omega deformation of the holomorphic–topological twist of seven-dimensional maximally supersymmetric gauge theory. The Taub–NUT construction identifies separate loop and noncommutativity parameters. This identifies an origin of the field theory, not the manuscript's anomaly coefficients. |
| Same source | Section 9, p. 39 | The quantization is over the subring of the Laurent/formal series ring whose coefficient at loop order zero is a power series in the noncommutativity parameter. Negative powers are allowed at positive loop order. Evaluation of the noncommutativity parameter at zero is not a ring map. The manuscript instead constructs the commutative formal series directly. |
| [C. Elliott, P. Safronov and B. R. Williams, *A Taxonomy of Twists of Supersymmetric Yang–Mills Theory*, arXiv:2002.10517](https://arxiv.org/pdf/2002.10517) | Theorem 9.4, p. 67 | The minimal twist of five-dimensional supersymmetric Yang–Mills is the specified generalized cotangent BF theory. Its field content differs from the single-superfield action. The dual-field graph count in Section 2.1 is written out in the manuscript rather than attributed to this theorem. |

The LLC source author line was checked in `sources/LLC_main.tex`: Botao Li,
Kangning Liu and Chi-Ming Chang. Its bibliography entry now gives those full
names. Existing computational-source links remain fixed to their supplied
commit. No new theorem attribution to an uninspected Loday–Quillen source has
been introduced.

## The added proof step

The affected proof is `sections/all_orders.tex`, Lemma
`lem:full-wedge-contacts`. For a connected total-collision graph the tight
equalities give

\[
2|E|=3|V|-4,\qquad
3|E|-(|E|-1)=3(|V|-1).
\]

Each spatial edge form lies in the span of the real and antiholomorphic
relative one-forms. Extracting the Schwinger differentials therefore leaves
their full exterior product. An external one-form is the sum of its relative
part and its diagonal part. Its relative part wedges to zero, and its
diagonal part survives. Applying this to every external factor proves the
full exterior-product statement, including all form degrees, before any
cohomology calculation. Finite holomorphic derivatives act on coefficients
and commute with this constant exterior identity.

The covariance argument then excludes real and antiholomorphic field jets.
At fixed formal order the bounds

\[
0\le n\le w,\qquad |V|\le2w+2,\qquad |E|\le3w+1
\]

make the graph and decoration sums finite. The open-set local obstruction
result applies after these cochain-level statements, followed by the
manuscript's existing invariant cohomology calculation. No inference from a
finite set of component tests to all graph orders is made.

## Physical and formal-domain checks

The new Section 2.1 retains the actual single-superfield action. It does not
identify it with the cotangent BF twist. With one dual field per vertex and
per propagator, a connected BF graph has exactly

\[
|V|-|E|=1-n
\]

external dual fields. Nonnegativity permits only tree and one-loop graphs;
the local one-loop contact vanishes by the cited reflection theorem. Thus
the two-loop restriction proved for the single-superfield theory is not a
restriction on that BF twist.

The noncommutative coefficient ring is the subring of
\(\mathbb C((e))[[\delta]]\) whose \(\delta^0\) coefficient belongs to
\(\mathbb C[[e]]\), with the parameter meanings stated locally. For example,
\(\delta/e\) is allowed. Setting \(e=0\) therefore does not define a specialization
on the ring. The commutative construction in the manuscript is a separate
formal construction over \(\mathbb C[[\hbar]]\).

## Remaining status

The new title identifies the commutative theory. The closing discussion now
separates analytic contact locality, the full exterior proof, invariant
cohomology and finite exact certificates. The author assignment, external
referee review and Reader publication remain open. Neither this source audit
nor the portable PDF build claims to complete them.
