# Simultaneous original-edge cuts on 424 historical tensors

The [replay](2026-12-13-twistor-uniform.py) uses the original
numbering and charges in [the table](../../explore/circuit-general/twistor-completion/kernels.json).
It considers all 121 nonzero R1 tetrahedra and all 303 nonzero
four- and five-spoke wheels of classes R1 through R3. Choose a
**single** set of original edge labels for the entire family.
On each graph demand these two properties.

* Three independent constant current combinations arise from
  conservation on the selected edges. Thus at every subsequent
  nonzero source direction one can pad an insertion by a constant.
* For a class R$d$ graph the first currents span the full $d+1$
  formal channels in every nonzero direction.

The [counts and complete lists](2026-12-13-twistor-uniform.json)
below are **necessary tests**. They separate the part of the
problem depending only on graph topology and original sources
from actual channel tests. All statements refer to formal coefficients
without assuming any transcendence.

| Family | Field | Selected labels | Surviving sets |
| --- | --- | ---: | ---: |
| 121 tetrahedra | rational | 8 | 3 |
| 303 larger wheels | rational | 8 | 0 |
| 303 larger wheels | rational | 9 | 115 |
| All 424 | rational | 9 | 27 |
| All 424 | algebraically closed of characteristic zero | 9 | 2 |

The three tetrahedron candidates are $(4,7,10,12,13,14)$ with
any two of $0,1,2$.
No seven labels can work, since adding one of the nine others
would give nine surviving sets of eight. On the full family,
eight or fewer labels cannot work even over the rationals.
Over the algebraic closure the only two candidates with nine
labels are
$$
 (2,4,7,10,11,12,14,15)\quad\text{with either 3 or 5}.
$$

## Why deleting the labels suffices for the two tests

Remove the $k$ selected edges, leaving $c$ connected components,
including isolated vertices. Sum the original sources separately
in each component. The resulting matrix with three columns must
have rank three. Indeed a combination of vertex conservation
laws vanishes on the surviving edges exactly when the vertex
multipliers are constant on each component. This checks precisely
the constant-combination requirement above.

The restriction of the cycle space to the removed edges has
dimension $r=k+1-c$. The kernel of restriction consists of cycles
in the remaining subgraph, whose dimension is
$16-k-12+c$. Subtract this from five.
Any functional on the channels killing the bare vector produces,
on the first moments, three divergence-free columns. They lie
in this restricted cycle space on the selected labels. For a
fixed nonzero rational functional killing the bare vector,
a kernel in the source direction would contradict full span.
Thus $r\ge3$ is necessary even over the rationals.

Over the algebraic closure one needs $r\ge d+2$.
The functionals killing the bare vector have dimension $d$.
Pair such a functional with a direction in dimension three.
Their products generate a rank-one matrix, and vanishing of
the resulting measured vector imposes at most $r$ linear
conditions on its entries. If the origin is their only common
zero in the rank-at-most-one cone, the homogeneous coordinate
ring modulo these forms is finite-dimensional by the
Nullstellensatz. Consequently the ring is generated as a module
over the forms by finitely many homogeneous elements. Indeed
all sufficiently high degrees lie in their ideal, so induction
on degree suffices. In degree $m$ its dimension is bounded by
a fixed multiple of $\binom{m+r-1}{r-1}$. On the other hand,
substituting the products of the two vectors identifies that
degree with the whole space of polynomials homogeneous of degree
$m$ in each vector, of dimension
$\binom{m+2}{2}\binom{m+d-1}{d-1}$. Comparing degrees gives
$r\ge d+2$. This argument allows rational solutions to have
strictly weaker necessary bounds.

Both tests are monotone under adding labels. Enumerate all
subsets of the stated sizes and keep a subset only if it passes
on every graph. The replay records every decrease in the count.
Run from this directory with

~~~sh
python3 -B 2026-12-13-twistor-uniform.py | cmp - 2026-12-13-twistor-uniform.json
~~~
