# Complete sixth-order four-loop series-parallel contribution

All **165** original sixth-order placements on the three series-parallel
four-loop contact graphs are integrated exactly. This retains all ten
order-two vertices and all forty-five pairs of distinct order-one vertices
on each graph, the full physical inverse trace pairing, the original
orientation and automorphism factor, and all twenty-four external
permutations.

Using the existing notation and Wick dictionary of
[the original fifth-order assembly](../../order-five/README.md), the complete
contribution of these three graphs on the original determining input, divided
by \((\epsilon\pi\nu)^3\), is

\[
\boxed{
\frac{16}{40425}
+\frac{1381N^2}{21829500}
+\frac{31751N^4}{327442500}
-\frac{159689N^6}{10478160000}.
}
\]

This is the complete series-parallel part of the missing fourth-loop sector.
The other forty-seven original four-loop graphs and all bare six-loop scalar
periods remain outside this calculation. The displayed result is not the
full sixth-order primitive. In the complete coefficient equation its value
is added to the other graph sectors before division by the established
sixth-order determining value \(64\).

## Original currents and exact integration

The network coordinates, incoming currents and signed geometric form are
those of the [original three-graph calculation](../../../../deepen/o3/higher_orders/four_loop_sp/README.md).
In particular, the two path offsets on either compound arm add before solving
for its outer current. The current on every original segment is then obtained
by adding the original external source when crossing its bivalent vertex.
The original local half-edge order determines each inserted holomorphic
momentum determinant.

[`calculate.py`](calculate.py) obtains all thirteen original segment currents
as explicit polynomials in that chart. It checks their conservation at every
original vertex, retaining both holomorphic coordinates. A separate grounded
Laplacian calculation at two rational points for each graph checks all
**156** current coordinates, including the reversed orientation of the second
compound arm. Every squared determinant or pair of determinants is multiplied
into the original density before any integration.

The original positive domains are the triangle in \(a,b\), the two triangles
in \(x,s\) and \(y,t\), the intervals in \(u,v\), and the original triangular
or square path-tail domains. The density retains
\((1-a-b)^{3/2}\), \(x^{1/2}y^{1/2}\), and the two inverse square-root endpoint
weights in \(u,v\). All the additional current factors are polynomials on
these bounded domains. Every monomial is therefore absolutely integrable.

Every moment is calculated first by the direct Dirichlet or beta integral,
and again by resolving each triangle into two ordinary one-dimensional beta
integrals. The two formulas agree on all **41,831** distinct moments used in
the complete calculation. The two half-integer interval integrations supply
exactly \(\pi^2\); all their remaining coefficients are rational. There is no
fitted numerical integration or omitted tail.

The archive retains all **3,960** geometric placement integrals, including
zero entries, before the physical colors and input permutations are summed.
It also retains each of the **165** complete color-weighted placement values.
The original three bare kernels are independently reproduced by the same
moments with no inserted current factor; their final color values divided by
\(\pi^2\) are \(N^4/10500,0,0\).

## Separate decoration channels

Each table entry includes the full physical color, all input permutations and
the original graph automorphism factor. It divides out \(\pi^2\) and the
indicated vertex coupling. Graph numbers are those of the original
[fifty-graph census](../../../../deepen/o3/higher_orders/four-loop-graphs.json).

| Graph | One order-two vertex, coupling removed | Two order-one vertices, coupling removed |
|---:|---|---|
| 0 | \(-\dfrac{26}{55125}-\dfrac{13N^2}{330750}+\dfrac{34949N^4}{261954000}\) | \(\dfrac{52}{165375}-\dfrac{82069N^2}{130977000}-\dfrac{10001N^4}{523908000}\) |
| 1 | \(-\dfrac{508}{1819125}\) | \(\dfrac{86}{5457375}-\dfrac{N^2}{259875}\) |
| 2 | \(-\dfrac{74}{1819125}-\dfrac{37N^2}{5457375}\) | \(-\dfrac{8}{496125}+\dfrac{37N^2}{10914750}\) |

For the pair channel, all edges between the two odd vertices retain the
scalar part of the inverse defining-trace pairing. The complete original
color tensors are independently archived and checked in the
[sixth-order census](../census/README.md). In particular, deleting those scalar
pairings is not a valid interpretation of the displayed rank polynomials.

The established vertex couplings satisfy

\[
\frac{a^2}{\epsilon\pi\nu}=-\frac{N^2}{4},
\qquad
\frac{i_2}{\epsilon\pi\nu}
=-\frac{3N^2+10}{20}[p_0p_1]^2 f.
\]

The four-loop heat factor is
\((\epsilon\pi\nu)^2/\pi^2\). Therefore multiplying the second table column by
\(-(3N^2+10)/20\) and the third by \(-N^2/4\) gives the following complete
sixth-order graph contributions divided by \((\epsilon\pi\nu)^3\):

| Graph | Complete decorated contribution |
|---:|---|
| 0 | \(\dfrac{13}{55125}+\dfrac{13N^2}{1102500}+\dfrac{62761N^4}{654885000}-\dfrac{159689N^6}{10478160000}\) |
| 1 | \(\dfrac{254}{1819125}+\dfrac{2071N^2}{54573750}+\dfrac{N^4}{1039500}\) |
| 2 | \(\dfrac{37}{1819125}+\dfrac{41N^2}{3031875}+\dfrac{37N^4}{218295000}\) |

Adding these three rows gives the boxed polynomial. The two graphs whose
bare kernels vanish thus have nonzero complete sixth-order decorated
contributions. Their earlier vanishing cannot be used to remove them from
the sixth-order calculation.

## Reproduction and scope

From the repository root:

```sh
python explore/five-d-cs-costello/order-six/series-parallel/calculate.py
```

This recalculates every current, moment, geometric integral, physical-color
sum and assembled coefficient, compares
[`values.json`](values.json), and leaves the mathematical files unchanged.
The successful full generation is recorded in
[`calculate.log`](calculate.log). All source and mathematical input hashes
are included in the coefficient archive.

The physical determining input is the unchanged cyclic four-matrix input
of the existing manuscript. These archives do not claim a complete
arbitrary-momentum sixth-order four-cochain. They provide a complete original
sector of the numerical calculation needed to determine the sixth-order
cubic after all remaining sectors have been integrated.
