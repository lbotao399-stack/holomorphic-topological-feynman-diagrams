# The remaining bulk graphs and the ordinary cubic crossing

The six [exchange graphs](../angular-exchanges.md) and the two
[ordered two-vertex chambers](two_vertex.md) determine the complete cubic
correlator of the **ordinary** path-ordered Wilson exponentials in the
specified heat gauge. The bulk triangle and the four-vertex graph vanish
as complete Batalin--Vilkovisky propagator products. Their gauge-field
terms alone do not vanish: the ghost terms are essential.

This correlator is not yet the crossing of quantum-corrected Wilson
lines. It differs from the [determinant-fusion crossing](../fusion.md) by
the following nonzero full color tensor:

$$
\boxed{
z^3[\hbar^3]\bigl(R-R_{\rm bare}\bigr)
=\left(\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right)c.}
$$

Here $R_{\rm bare}$ denotes the normalized correlator with the ordinary
coupling to $A$, with no higher holomorphic-derivative coupling on either
line. The symbol $R$ in this comparison retains the determinant-fusion
definition. The difference is a diagnostic after all ordinary graphs
have been evaluated; it is not used to determine their integrals.

## 1. Complete bulk propagator products

For an edge displacement $(x,y,z,\bar z)$ the original CWY propagator is

$$
\frac{x\,dy\wedge d\bar z+y\,d\bar z\wedge dx
                  +2\bar z\,dx\wedge dy}
     {2\pi(x^2+y^2+|z|^2)^2}.
$$

The differentials are differences of the endpoint differentials.
This is CWY I (4.5), with its inverse trace-pairing color restored on
each edge. The complete propagator joins all field degrees in
$\Omega^*(\mathbb R^2)\otimes\Omega^{0,*}(\mathbb C)\otimes\mathfrak g[1]$.
Its endpoint degrees $(1,1)$ give the gauge-field propagator; its
degrees $(0,2)$ and $(2,0)$ give the two oriented ghost contractions
after gauge fixing. Expanding the same cubic bracket vertex in these
field degrees fixes their relative signs and multiplicities. Thus the
product of the full propagator forms, with the single graph symmetry
factor, retains these contributions together.

The numerator is annihilated by contraction with

$$
x\partial_x+y\partial_y+2\bar z\partial_{\bar z}.
$$

On the relative configuration of any set of bulk vertices, the sum of
these weighted vector fields at the vertices has this property for
**every** internal edge. Translation invariance leaves exactly
$3(v-1)$ independent partial differentials for $v$ bulk vertices.

For a triangle there are six such differentials and three propagator
two-forms. Their product is a top form. It is annihilated by the common
weighted vector field, which is nonzero away from total coincidence.
A top form with a nonzero vector in its kernel is zero. Since its
numerator is polynomial, the identity extends over the coincidence
locus as a polynomial identity. Therefore

$$
P_{12}\wedge P_{23}\wedge P_{31}=0.
$$

This use of $P_{ij}$ denotes the propagator two-form on configuration
space, not the exchange operator $P$ on $V\otimes V$.

With one external gauge one-form at each vertex, the internal degrees
must be two at each vertex. There are exactly three possibilities:
all three edges have degrees $(1,1)$, or all three edges carry one of
the two consistent ghost orientations. The replay expands all three
full forms symbolically. Each is nonzero; their sum is zero in every
exterior coefficient. Consequently no gauge-only triangle can be added
to the answer without its ghost partners.

The four-vertex graph is $K_4$ with one edge deleted. Its five internal
propagators have total degree ten, while only nine relative partial
differentials exist. Their product is identically zero. This statement
again precedes the external Wilson insertions and their orderings.
The replay supplies five exact configurations with nonzero gauge-only
contributions and zero full products, so dropping ghosts is rejected
independently of the scalar assembly.

At fixed positive Schwinger times, or with finite heat cutoffs on each
edge, every propagator retains the same numerator and has a scalar
radial coefficient. All these zero identities therefore hold with the
regulator present. No singular product or interchange of a zero and a
divergent integral is used.

## 2. Exhaustion of the ordinary cubic topologies

If there are $v$ cubic bulk vertices and $m$ Wilson endpoints, counting
propagators and powers of $\hbar$ gives

$$m+v=6.$$

Each contributing crossing has at least one endpoint on each line.
A propagator joining two endpoints of the same straight line has zero
pullback. A tadpole vanishes by the alternating bracket and symmetric
inverse pairing. Two parallel bulk propagators wedge to zero because
their four form degrees use only three relative partial differentials.
Vacuum components cancel in the normalized correlator.

A vertex carrying two attachments to the same straight line also
vanishes before integration. Contracting either external propagator
with the line tangent gives a scalar multiple of

$$
2(\bar u-\bar z_i)\,dp_i-p_i\,d\bar u,
$$

independent of that endpoint's tangent parameter. The two one-forms
are identical up to scalars and wedge to zero, including on every
ordered endpoint chamber.

After these identities the list is exhaustive:

| Bulk vertices | Wilson endpoints | Remaining contribution |
|---:|---:|---|
| 0 | 6 | All six ordered three-exchange graphs. |
| 1 | 5 | A cubic vertex has three line attachments, hence a same-line pair; zero. |
| 2 | 4 | One central bulk propagator, each vertex attached once to each line; the two chambers in `two_vertex.md`. |
| 3 | 3 | The bulk triangle; its complete propagator product is zero. |
| 4 | 2 | $K_4$ with one edge deleted; its complete propagator product is zero. |

Allowing an additional direct exchange removes two bulk attachments
and adds one internal bulk edge. The resulting possibilities contain
a parallel edge, a tadpole, or a vacuum component. The replay enumerates
all simple labeled internal graphs: one two-vertex tree, one triangle,
six labeled copies of the four-vertex graph, one same-line cubic star,
and one vacuum $K_4$ times a direct exchange. Thus no further ordinary
cubic topology can supply the residual displayed above.

Every zero is a full color-valued statement: the exterior product is
zero before any color trace or any representation is chosen. Graph
automorphism factors multiply zero and cannot change these conclusions.

## 3. Full untraced coefficient from the original integrals

Adding the six exact exchange integrals to the two exact interacting
chambers and simplifying their elementary angle functions gives

$$
\boxed{\begin{aligned}
z^3[\hbar^3]R_{\rm bare}(z,\theta)
={}&\left[
\frac{N^2\theta^2}{4\pi^2}-\frac\theta\pi+\frac13
+\frac1{2N^2}-\frac{N^2}{36}-\frac{N^2}{12\pi^2}
\right]P\\
&+\left[
-\frac{N\theta^2}{4\pi^2}+\frac{N\theta}{2\pi}
+\frac\theta{2\pi N}-\frac1{2N}-\frac1{6N^3}
-\frac{5N}{36}+\frac{N}{12\pi^2}
\right]I.
\end{aligned}}
$$

Equivalently, using the existing inverse trace-pairing operator
$c=P-I/N$ without resolving it into eigenspaces,

$$
\begin{aligned}
z^3[\hbar^3]R_{\rm bare}
={}&\frac{N^2\theta^2}{4\pi^2}c
+\frac{N\theta}{2\pi}c^2+\frac{c^3}{6}\\
&+\left(\frac16-\frac{N^2}{36}-\frac{N^2}{12\pi^2}\right)P
+\left(-\frac{5N}{36}+\frac{N}{12\pi^2}\right)I.
\end{aligned}
$$

The direct simplification in the replay uses only $p_0(\theta)$,
$p_0(\pi-\theta)$, $H(\theta)$ and the new signed two-vertex integral.
The determinant-fusion coefficient is not an input. Taking the full
trace reproduces the independently evaluated result

$$
z^3[\hbar^3]\operatorname{Tr}R_{\rm bare}
=-\frac{N^2-1}{3N}
+N(N^2-1)\left(\frac\theta{2\pi}-\frac16\right).
$$

The difference from determinant fusion is proportional to $c$, whose
full trace is zero. The existing trace check consequently cannot detect
this difference or establish the equality of the two full crossings.

## 4. Quantum-line interpretation and an independent defect

CWY I, Sections 8.1 and 8.2.1, distinguish a classical representation
line from a quantum line. The latter can require new couplings to
holomorphic derivatives of the gauge field beginning at order
$\hbar^2$. Those couplings are absent from the ordinary exponentials
whose graphs were evaluated here. This is an applicable distinction,
not a determination of a counterterm coefficient from an unevaluated
graph. [CWY I](https://arxiv.org/abs/1709.09993)

There is an independent test of the difference. Write the bare matrix
as $A I+B P$ and use the already integrated orders one and two. Its
ratio is, through cubic order,

$$
\begin{aligned}
\frac BA={}&\frac\hbar z
+\frac{N\theta}{2\pi}\frac{\hbar^2}{z^2}\\
&+\left[
\frac{N^2\theta^2}{4\pi^2}
-\frac{N^2}{36}-\frac{N^2}{12\pi^2}-\frac16
\right]\frac{\hbar^3}{z^3}.
\end{aligned}
$$

In the framed spectral coordinate $u=z-N\theta\hbar/(2\pi)$ this
becomes $\hbar/u-(N^2/36+N^2/(12\pi^2)+1/6)\hbar^3/u^3$ through
the same order. For spectral differences $u,v,u+v$, the coefficient
of $\hbar^4$ in
$R_{12}(u)R_{13}(u+v)R_{23}(v)
-R_{23}(v)R_{13}(u+v)R_{12}(u)$ is

$$
\boxed{
-\left(\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right)
\frac{u^2+uv+v^2}{u^2v^2(u+v)^2}
\left(P_{12}P_{23}-P_{23}P_{12}\right).}
$$

It is nonzero for $N\ge2$ and generic noncoincident spectral
differences. Unknown fourth-order coefficients in the two-line matrix
cannot change this test: the scalar Yang--Baxter relation is quadratic
in $B/A$, whose first term has order one.

For orientation, adding the same linear order-$\hbar^2$ coupling to
$\partial_z^2A$ on each line changes the one-exchange graph by

$$
\partial_{z_1}^2\frac1{z_1-z_2}
+\partial_{z_2}^2\frac1{z_1-z_2}
=\frac4{(z_1-z_2)^3}.
$$

If this is the chosen quantum-line correction, matching determinant
fusion would require its coefficient to be
$N^2/144+N^2/(48\pi^2)+1/24$ times $\hbar^2$ on each identical line.
This is a necessary matching value, **not** an independent computation
of that quantum coupling. Its derivation from the original gauge
variation and the prescribed quantum-line renormalization remains a
separate gate. No claim of a complete quantum-corrected cubic crossing
is made here.

## Replay

```sh
python3 explore/line-defects/4d-cs-crossing/individual-bulk/verify_two_vertex.py
python3 explore/line-defects/4d-cs-crossing/individual-bulk/verify_remaining_topologies.py
```

The first replay establishes the two scalar chamber integrals and full
colors. The second establishes the remaining complete propagator zeros,
the exhaustive cubic topology list, the full bare matrix, its unchanged
trace, and its nonzero Yang--Baxter defect.
