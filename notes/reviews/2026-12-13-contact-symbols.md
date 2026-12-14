# Independent adjoint calculation of the extra one-loop terms

The [contact symbol proof](../../explore/twisted-holography-N4/annular-handle/unmarked/contact-symbols.md)
restores the contribution of the two-partner derivatives to the one-loop
variation of the four-letter word. I checked its tangent weight
argument and the new count. At total input order $M$, the weight
$M+2L$ of a single outgoing symmetric power exceeds every input
weight at $L>0$. With two outgoing momenta of degrees $A,B$,
$A+B=M+2L$, the diagonal restriction to $(1,0),(0,\delta)$ needs
exactly $A-L$ first and $B-L$ second displacement coordinates.
Thus exactly $\delta^L$ remains after repackaging the pairings.
Translation removes one common displacement after factoring its
output exponential. Of the additional words, selecting a partner
with the differentiated scalar always matches the three normal
labels, while selecting it with the other scalar works only for
equal flavors. These give $9+3$ selections on top of $51$.

## Which color components do these derivatives measure?

Use the fundamental traceless Hermitian basis $t_i$ with
$\operatorname{Tr}(t_i t_j)=\delta_{ij}/2$ and let $d=N^2-1$.
For $N\ge2$ define the symmetric and antisymmetric coefficients by
$$
 \{t_i,t_j\}=\delta_{ij}I/N+d_{ija}t_a,\qquad
 [t_i,t_j]=\mathrm i f_{ija}t_a .
$$
View the three tensors $T^{(k)}$ of (3) in the linked calculation
as maps from the symmetric input pairs $DE$ to output pairs $CF$.
Write $S=(T^{(3)}+T^{(1)})/2$ and
$A=(T^{(3)}-T^{(1)})/2$. Then
$$
 \begin{aligned}
 S_{CF;DE}&=\tfrac12\delta_{CF}\delta_{DE}
                  +\tfrac N8 d_{CFa}d_{DEa},\\
 A_{CF;DE}&=\tfrac{\mathrm iN}8 f_{CFa}d_{DEa},
    &T^{(2)}&=-\tfrac12 I_{\mathrm{sym}} .
 \end{aligned}
$$
In fact the [component rule](../../sources/LLC_main.tex#L4072)
inserts two commutators with a common generator and sums the two
assignments. The sign from the two structure constants is negative,
since each contracted generator is $\mathrm i$ times a commutator.
Cyclically permuting the three odd component coefficients has even
sign. Thus with $D,E$ also denoting their matrices, adjacent hits
produce $-\sum_i [D,t_i][E,t_i]$ and its exchange. Without the
exchange this is $(NDE+\operatorname{Tr}(DE)I)/2$ by completeness.
For the two placements the remaining trace contains respectively
$CF$ and $FC$. Opposite hits give
$-\sum_i\operatorname{Tr}([D,t_i]C[E,t_i]F)$ and the exchange,
which leaves only the crossed trace pairings. These evaluations
give exactly the formulas above.

Extend the basis temporarily by $I/\sqrt{2N}$. In the extended
basis $\sum_i t_i X t_i=\operatorname{Tr}(X)I/2$. For traceless
$t_a,t_b$, summing the two symmetric coefficients over both
extended indices gives
$$
 2\sum_i \operatorname{Tr}\big(\{t_a,t_i\}\{t_b,t_i\}\big)
      =N\delta_{ab}.
$$
The corresponding negative commutator expression has the same
value. Returning to traceless indices removes $2\delta_{ab}/N$
twice from the symmetric sum and nothing from the commutator sum.
Also $\sum_i d_{iia}=0$ by the scalar quadratic Casimir.
Consequently the eigenvalues of $S$ are
$$
 \begin{array}{c|c|c}
 \text{space} &\text{multiplicity}&\text{eigenvalue}\\ \hline
 \mathbb C\delta&1&d/2\\
 \operatorname{span}\{d_{ija}\}_{a}&d\quad(N\ge3)&(N^2-4)/8\\
 \text{orthogonal complement}&\text{remaining}&0 .
 \end{array}
$$
At $N=2$ the middle space is absent. On this middle space
$A^\dagger A$ is $N^2(N^2-4)/64$ times the identity and $A$
vanishes on the other two. In particular both adjacent contractions
have rank $N^2$ for $N\ge3$ and rank one at $N=2$. The opposite
contraction always has rank $d(d+1)/2$.

## Independent replay

The [calculation](2026-12-13-contact-symbols.py) uses off-diagonal
matrix units and consecutive diagonal differences. It contracts
$[D,E_{ij}]$ against $[E,E_{ji}]$ in this integral basis at all
three hit placements. It then checks the maps with the inverse
trace metric, including the sign change from $\mathrm i^2$ in
the bilinear square of the alternating part. The [result](2026-12-13-contact-symbols.json)
covers $243+12288+151875=164406$ ordered coefficients.
All matrices use signed 64-bit integers. Here $d^2\le225$, the
scaled inverse two-index metric has entries at most 16 and both
transformed tensors have entries below 1,000, so even an absolute
bound $2\cdot225^2\cdot16\cdot1000^2$ suffices for their products.
Unit commutators have coefficients bounded by four in the integral
basis and each four-letter basis trace has magnitude at most four.

~~~sh
python3 -B 2026-12-13-contact-symbols.py | cmp - 2026-12-13-contact-symbols.json
~~~
