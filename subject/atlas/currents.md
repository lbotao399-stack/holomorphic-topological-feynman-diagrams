# Current conservation in the atlas

At fixed sources the marked two-point integrals need a symmetric
matrix of size $1+nH$, where $n$ is the number of independent
cycles and $H$ the number of holomorphic directions. This works
on each graph before any Schwinger integral is performed.

## Reconstruction

Use the [incidence convention](../../code/htk/CONVENTIONS.md)
$B^{\mathsf T}y=\lambda$, with the root column omitted. In
canonical edge order retain each edge joining two previously
disconnected components. The retained edges form a spanning
tree. Write $B_{\rm tr},B_{\rm ch}$ for the incidence rows on
this tree and its complementary edges, called chords. The tree
matrix has determinant $1$ or $-1$ by leaf elimination. For
each component $i$,

$$
 y^i_{\rm tr}=(B_{\rm tr}^{\mathsf T})^{-1}
   (\lambda^i-B_{\rm ch}^{\mathsf T}y^i_{\rm ch}).
$$

Prepend $1$ to the vector of chord currents ordered by edge and
then by component. Denote the result by $u$. The displayed
formula defines the rectangular matrix $A$ taking $u$ to $1$
followed by all original currents in the same order. With the
oriented kernel form $\Omega_\Gamma$, set

$$
 M=\int u u^{\mathsf T}\Omega_\Gamma,\qquad
 \int (Au)(Au)^{\mathsf T}\Omega_\Gamma=AMA^{\mathsf T}.
$$

The constant row contains the bare integral and the first
moments. The current block contains the actual products,
including $\int(y_e^i)^2\Omega_\Gamma$ on the diagonal. The
Taylor coefficient of $(z_e^i)^2$ is half this value. Every
entry has a common choice of sources and orientation. Minimizing
each current separately before forming the matrix would in general
put different entries in different edge orders.

In the [atlas](db.json), `moments.blocks` is an array. The `bare`
field points to a `values` record whose graph ID and canonical
sources apply to the full matrix. Its `provenance` in the block
is the list of contributing source IDs. The `chords` are canonical
edge indices. The `upper` array stores the upper triangle of $M$
in row order, one dictionary of rational coefficients per entry.
Missing channels are zero. The repeated bare and linear entries
are checks and do not increase the count of individual records.

Run from `subject/atlas` for a non-series-parallel example.

```python
import json
from moments import Matrix

with open("db.json") as stream:
    db = json.load(stream)
block = next(b for b in db["moments"]["blocks"] if b["bare"] == "X00461")
entry = next(v for v in db["values"] if v["uid"] == block["bare"])
graph = next(g for g in db["graphs"] if g["id"] == entry["id"])
matrix = Matrix(graph, entry, block)
print(matrix.get((0, 0), (1, 1)))
```

Of 371 assembly lines, 211 have order two. The four sets
`bulk3`, `cone5`, `twistor3` and `twistor4` supply respectively
50, 28, 23 and 110 matrices. The [decoder](moments.py)
uses 19,633 upper-triangular entries to recover 226,215 unordered pairs.
Exactly 220,406 pairs appear explicitly in the sparse inputs
and 5,809 are zero. [The source loop](../../explore/circuit-general/assembly/assembly.py)
ranges over all unordered pairs and omits vanishing coefficients.
Every compatible transport back to source coordinates is checked,
giving 228,555 comparisons of pairs. This tests storage and
current conservation. A separate evaluation checks one square
and one mixed component per set against the actual integral.

## Six-loop checks

The entry `X32831` has both currents on edge 12 fixed to zero
after integration by a three-cycle. To see this, the three
nonzero source rows are $(-1,-1),(0,1),(1,0)$. A graph
automorphism permutes them as the action on column vectors of

$$
 \begin{pmatrix}0&-1\\1&-1\end{pmatrix}.
$$

It fixes the marked edge with net sign $+1$. The bare determinant
transforms by the sixth power of the determinant of this matrix,
which is one. The vector of the two first moments must be a
fixed vector. Subtracting the identity gives determinant three,
so both components vanish.

For a nonzero check, [six.py](six.py) recomputes the bare
polynomial at a dipole on each of the three subdivisions of
$K_5$. The [sampling weights](../../explore/circuit-general/six-loop-source-polynomials/README.md)
depend only on the graph. The reconstruction modulus exceeds
twice the certified integer bound in each channel. If source
component $i$ is the incidence row on edge $e$ times $L$,
[rescaling its conductance](../../explore/circuit-general/six-loop-source-polynomials/dipole.md)
then gives

$$
 \mathcal K_\Gamma[(y^i_e)^m]
 =L^m\prod_{j=0}^{m-1}\frac{2+j}{8+j}\ \mathcal K_\Gamma[1].
$$

The sign of $L$ is determined after canonical transport. The
[replay](six.log) includes $m=1,2,3,12,100$ on all three shapes.
It uses no precomputed kernel value for the comparison.

## Full sample

Run `python certify.py` here with python-flint, SymPy, NumPy,
SciPy, NetworkX and a C++ compiler. The [fixed sample](certify.py)
retains the 49 successful cases of the original seeded run.
It adds two cases at $(H,T,n)=(3,0,5)$, the six-loop tests
above, and eight entries of the new matrices. It requires exact
agreement and coverage of all 50 populated combinations of
$(H,T,n)$, status and bare or marked type. A timeout, missing
stratum, or numerical enclosure fails this check.
[Full log](certify.log).

For a fresh build, `python build_db.py` reconstructs all records.
[Source dates](source_dates.json) retain the historical harvest
dates only for matching file hashes. This avoids replacing them
with the time of a fresh clone. Entries in the inventory of
skipped folders depend on the report folders present in the
checkout.
