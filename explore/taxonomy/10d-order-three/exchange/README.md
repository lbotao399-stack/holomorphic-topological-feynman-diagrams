# Three-loop open curvature and closed exchange on the fivefold

Use the [bare integrated ten-cochain](../ce/README.md) of holomorphic Chern–Simons theory and the primary disk map of [Costello–Li](https://arxiv.org/abs/1505.06703) in the flat open–closed model for [twisted type IIB](https://arxiv.org/abs/1606.00365). Keep the stripped conventions of the bare calculation. The [irrational part](zeta.md) of the 83-graph sum is a classical variation in formal matrix traces. The [explicit three-term counterterm](primitive.md) reproduces it for the cyclic three-dimensional colour algebra. On the rational part, insertion of the annulus exchange cancels one of the two lower Ward terms on a balanced stack. The other term is nonzero on the two-dimensional block below. A different [four-trace calculation](lift.md) gives a closed-field preimage on a whole family of momenta.

The [coupled eight-open equation](primary/README.md) now fixes both mixed wheel coefficients and cancels the remaining $-82489/360$ on this test. Its [primary recursion](primary/recursion.md) and [descendant lift](primary/descendants.md) concern the local heat equation. The bare coefficients below retain their original meaning.

## The two-disk vertex

Use ordinary matrices first. Write $\operatorname{tr}$ for the defining trace and $N=\operatorname{tr}(1)$. For a supermatrix replace these with the defining supertrace and superdimension. Even external matrices in a fixed even block may be held fixed as $N$ varies. Every empty matrix strand then has weight $N$. In particular $N=0$ computes $\mathfrak{gl}_{M|M}$ with the full inverse supertrace pairing, for $M$ large enough to hold that block.

The [hexagon](../ce/README.md#the-inhomogeneous-ward-identity) has colour polynomial one half the adjoint sixth-power trace. Left and right multiplication commute. Thus, suppressing the common determinant of five momenta, the two terms in the annulus equation are
$$
\begin{aligned}
 O_1(X)&=N\operatorname{tr}(X^6)-6\operatorname{tr}(X)\operatorname{tr}(X^5)
   +15\operatorname{tr}(X^2)\operatorname{tr}(X^4)-10\operatorname{tr}(X^3)^2,\\
 C_1(X)&=6\operatorname{tr}(X)\operatorname{tr}(X^5)
   -15\operatorname{tr}(X^2)\operatorname{tr}(X^4)+10\operatorname{tr}(X^3)^2.
\end{aligned}
$$
Here $C_1$ is the half closed bracket of two one-closed-input disks, in the scale fixed by the annulus cancellation theorem of [Costello–Li, section on the annulus anomaly](https://arxiv.org/pdf/1505.06703). Their bracket differentiates one primary end by the holomorphic divergence. On the ordered open inputs it gives the product of a cyclic trace with one undifferentiated field and a fully differentiated cyclic trace. The common scale cancels the two-trace part modulo the trace of the identity. There is no empty disk trace in this bracket. No adjustable relative normalization enters at three loops. Use symmetric polarization in the six colours, equivalently extraction of the coefficient of six distinct letters divided by $6!$, and restore the determinant on the first five incoming momenta.

For each fixed division into two and four inputs the coefficient of the product of symmetrized traces in $C_1$ is $-15/\binom62=-1$. For a single and five it is $+1$, and for two unordered triples it is $+10/(\binom63/2)=1$. In particular $O_1+C_1=N\operatorname{tr}(X^6)$.

## A nonzero balanced Ward response

Use the [eleven waves](../sl2/insertion.json) in [the defining trace convention](../small-matrices/README.md). The first three colours are $E_{12}+E_{21}$, the next three $E_{12}-E_{21}$ and the last five $E_{11}-E_{22}$, where $E_{ij}$ is a matrix unit. Inserting the disk bracket in **all seventeen** rooted theta graphs, with the differentiated spokes evaluated before integration, gives

| Disk sizes | Constant in $N$ | Linear coefficient | Quadratic coefficient |
|---|---:|---:|---:|
| $1+5$ | $0$ | $0$ | $0$ |
| $2+4$ | $-39324881818/70875$ | $-6292584551/70875$ | $3458053/10125$ |
| $3+3$ | $-11961919/3375$ | $11961919/6750$ | $0$ |

For the bare terms and the projected exchange the result is
$$
\begin{aligned}
 Q_1O_2&=-\frac{82489(N-2)(16N^2+360N-225)}{162000},\\
 Q_2O_1&=-\frac{132146175N^3-11802654306N^2-447664026530N-2374564927020}{4252500},\\
 Q_2C_1&=\frac{48412742N^2-12333968803N-79152164234}{141750}.
\end{aligned}
$$
In particular at $N=0$,
$$
\begin{aligned}
 Q_0O_3&=-\frac{316478736761}{567000},\\
 Q_2O_1+Q_2C_1&=\frac{39576082117}{70875}-\frac{39576082117}{70875}=0,\\
 Q_1O_2&=-\frac{82489}{360}.
\end{aligned}
$$
The first line uses $Q_0O_3=-Q_1O_2-Q_2O_1$ in the **bare** theory. The cancellation in the second line holds root by root. The last line is the insertion of the bare order-two term. The [resolved response](primary/README.md#the-missing-eleven-wave-response) separates the two mixed terms and the gauge variations on this probe.

### Why the rank reconstruction terminates

Opening a rooted graph and inserting a connected open graph at the root gives a connected ribbon graph with three loops, at most four faces and at least one nonempty face. The degree in $N$ of either bare insertion is at most three. For two traces at the root, split it into two distinct trace vertices. There are then eleven vertices and eleven edges. The theta graph with its root removed is connected. When both trace vertices receive spokes there are at most two faces. When **one whole trace is a spectator**, it is isolated. The other component has at most three faces, at least one occupied. Thus the total degree is at most two. This second case contributes to the quadratic term in the table. For $3+3$ an isolated symmetrized triple vanishes on the traceless two-dimensional block by the quadratic matrix identity. For $1+5$ the singleton is traceless, or it is joined to a commutator.

[annulus.py](annulus.py) contracts the three separate disk channels at ranks $2,3,4$. It checks the full six-index coupling identity and at rank two the ratio $-15/16$ to the bare insertion at every root. In fact for traceless two by two matrices, $\operatorname{tr}(X^4)=\operatorname{tr}(X^2)^2/2$ and $\operatorname{tr}(X^6)=\operatorname{tr}(X^2)^3/4$. [balanced.py](balanced.py) uses the [bare rank data](../small-matrices/results.json) and separately computes **both** bare insertions at rank five. No balanced value is imposed in this interpolation. The extra values are
$$
 Q_2O_1(5)=139755232727/121500,\qquad
 Q_1O_2(5)=-6516631/2160.
$$
The [integer bounds](../small-matrices/README.md#replay-and-integer-bounds) on the ungrouped colour arrays still fit at rank five. For example $5^4\,2^9\,6!\,2^6\,5^2<2^{63}$. Each individual disk channel is also covered by the absolute bound on the expansion of the adjoint power. The original checks on the subsequent grouped sums run before the arbitrary-precision contractions.

## Which geometric loops could cancel the two parts

Consider a connected contact with only external open fields and classical oriented single-trace disks and spheres. Write $L$ for the geometric loop number, $c$ for the number of internal closed edges and $v$ for the number of spheres. Gluing a disk along an open edge subtracts one from the Euler characteristic and gluing along a closed circle preserves it. Thus the string order is $n=L+c-v$. Equivalently each sphere has weight $-2$, each disk $-1$, each open edge $1$ and each closed edge $2$ in the power $n-1$, with no external closed fields. Every connected cluster of spheres has at least three incident half-edges per sphere and attaches to a disk. Thus $c-v\ge1$ whenever closed edges occur. At $n=3$ all such graphs have $L\le2$. The primary closed kernel adds a holomorphic derivative. With rational relative local vertex weights in annulus units, every such scalar integral and current moment is rational by the [series-parallel period theorem](../../../../subject/foundations/periods/RING.md). This argument concerns the propagator integrals. It places no rationality restriction on independent string vertices supplied as input.

There is also a trace bound. Write $p$ for the number of components of the open graph on the disks, counting isolated disks. Contract them to points and keep the closed edges. The loop number of the resulting graph is $b=c-v-p+1$. If $L>0$, a contributing projective kernel has no bridge. Otherwise deleting it leaves the same number of cycles on too few edges, or equivalently its zero cycle column and the voltage law give two null vectors. Hence $b\ge1$ if any closed edge occurs. Writing $E_o,V_d$ for open edges and disks, the number of ribbon faces is at most
$$
                2p+E_o-V_d=n+1-2b\le n-1 .
$$
At $L=0$ the local bracket has just one edge and two vertices, so classical disks cannot give string order three. Thus a primitive exchange of classical vertices cannot supply **four occupied traces** at this order. A tree with a quantum vertex can, as the [four-trace lift](lift.md) shows. The proof allows higher-valence disks. It does not assume that the first disk map alone solves the full open–closed equation.

## Reproduction

Use Python with NumPy, SymPy, NetworkX and python-flint, and a C++17 compiler.

~~~sh
python annulus.py | diff - annulus.log
python balanced.py | diff - balanced.log
python spectator.py | diff - spectator.log
python lift.py | diff - lift.log
python residue.py
python primitive.py | diff - primitive.log
~~~

[Disk channels by root](annulus.log) · [All rank polynomials](balanced.log) · [Four-trace Ward terms](spectator.log) · [Tree sign tests](lift.log) · [Irrational coefficients](residue.json).
