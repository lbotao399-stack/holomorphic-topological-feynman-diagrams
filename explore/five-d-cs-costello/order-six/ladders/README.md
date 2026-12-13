# The three bare six-loop series-parallel contacts

## Exact kernels

For the [six-loop graph numbering](../census/graphs_10.json), graphs
0, 1 and 2 are the complete series-parallel family. The 4,420 graphs
with the bivalent vertices suppressed reduce to graphs with respectively
2, 4, 6, 8 and 10 vertices in 3, 12, 53, 358 and 3,994 cases.
Here parallel edges are merged and series pairs are replaced by one
edge until neither move is possible. The original cores are
biconnected. Merge parallel edges first. In a simple biconnected
graph, suppressing a vertex of degree two preserves biconnectivity
until only two vertices remain. Two nonadjacent suppressions commute
after merging any new parallel edges. Two adjacent degree-two vertices
belong to a single series chain and can be suppressed in either order.
Their outer neighbors coincide only on a triangle, where every choice
leads to the same final edge. Thus induction on the number of vertices
shows that every maximal reduction gives the same terminal graph up to
isomorphism. Reversing a reduction to an edge gives an explicit
series-parallel construction.

Write \([pq]\) for the determinant of two holomorphic momenta.
For arbitrary balanced momenta \(p_0,p_1,p_2,p_3\) in the order of
vertices 10 through 13, the signed geometric kernels are the following
multiples of \(\pi^3[p_0p_1]^3[p_2p_3]^3\).

| Graph | Path lengths on each arm | Multiplier | Automorphism order |
|---:|---|---:|---:|
| 0 | \((1,3),(1,3)\) | \(-1/1481760000\) | 4 |
| 1 | \((1,3),(2,2)\) | \(1/2222640000\) | 4 |
| 2 | \((2,2),(2,2)\) | \(-1/3333960000\) | 16 |

On the [original determining input](../README.md), including all
24 permutations and all physical colors, the sum of the three detector
values divided by \((\epsilon\pi\nu)^3\) is

\[
\boxed{
-\frac{32}{17364375}-\frac{11N^2}{104186250}
-\frac{N^4}{46305000}-\frac{N^6}{185220000}.
}
\]

The graph sums still require the common determining divisor 64 when
assembling the cubic.

## Coordinates and currents

Orient both compound arms from 2 to 7. The first traverses
\((2,8,0,9,1,7)\) with a direct edge from 8 to 1.
The second traverses \((2,6,4,5,3,7)\) with a direct edge from 6 to 3.
In each case the central pair of vertices supports two parallel paths.
Use conductances \(a,b,c=1-a-b\) for the two compound arms and the
edge joining 2 to 7 directly. On the first arm the outer series
resistance fractions are \((1-y-t,y,t)\). The parallel part splits
with direct-path conductance share \(v\) and compound-path share \(1-v\).
The latter has inner series fractions \((1-x-s,x,s)\) and its own
parallel conductance shares \(u,1-u\). The second arm has the same
coordinates, distinguished below by subscripts. The splitting map is
invertible on the positive domain by successive series and parallel
reductions. Its full resistance formula is in
[calculate.py](calculate.py).

On each arm write \(p,q\) for its two sources, \(P_i=p+q\) for their
sum, and \(M_i=mp+nq\) for the weighted path offsets. For path lengths
\((1,3)\), the fractions on the second path are \((1-m,m-n,n)\), so
\(0<n<m<1\). For \((2,2)\) they are \((1-m,m)\) and \((1-n,n)\)
on the respective paths, with both tails independent in \((0,1)\).
Write \(a_1=a,a_2=b\) and
\[
O_i=x_iM_i+s_iP_i,\qquad R_i=y_i O_i+t_iP_i.
\]
Kirchhoff's equations give the outer current \(Y_i\), intermediate
direct current \(W_i\) and first innermost path current \(Z_i\) as
\[
Y_i=a_i(R_1+R_2)-R_i,\quad
W_i=v_i(Y_i+O_i),\quad
Z_i=u_i(Y_i-W_i+M_i)-m_{i,1},
\]
where \(m_{i,1}=0\) for \((1,3)\) and \(m_{i,1}=m p\) for \((2,2)\).

## Exterior calculation

In the current frame ordered by the two innermost, two intermediate
and two outer loops, shear the linear current coordinates to
\(Z_i-u_i(Y_i-W_i), W_i-v_iY_i, Y_i\). The Gram matrix becomes block
diagonal. Its entries in the first two blocks and the last block are
\[
 m_i^*=\frac{x_i y_i}{a_i(1-v_i)u_i(1-u_i)},\qquad
 n_i^*=\frac{y_i}{a_i v_i(1-v_i)},\qquad
 G=\operatorname{diag}(1/a,1/b)+\frac{\mathbf 1\mathbf 1^{\mathsf T}}c.
\]
Indeed each completed square is the resistance sum of a parallel
pair times the square of its deviation from the share-weighted
through current. The original metric differential, transformed as
a tensor, has these diagonal differentials and the additional symmetric
entries
\[
 (Z_i,W_i):m_i^*du_i,\qquad
 (Z_i,Y_i):-(1-v_i)m_i^*du_i,\qquad
 (W_i,Y_i):-n_i^*dv_i .
\]
They follow by differentiating the two shears in the completed squares.

Every term of the Pfaffian of the metric differential times the
inverse metric times the metric differential contains both \(du_i\).
Indeed each innermost row pairs with a different row only by an
off-diagonal form containing its \(du_i\). The two holomorphic forms
on that loop thus reduce to the components of
\(u_i\,dM_i-dm_{i,1}\). They use both tail differentials and contribute
\([pq]u_i^2\) for \((1,3)\) or \(-[pq]u_i(1-u_i)\) for \((2,2)\).

Put \(P=P_1=-P_2\). In a determinant-one basis with first vector
\(P\), the two outer longitudinal differentials use both \(dt_i\)
with absolute determinant \(c\). The remaining intermediate
longitudinal differentials use \(ds_i\) with absolute coefficients
\(v_i\). To see this, first subtract \(v_i dY_i\) from \(dW_i\).
After the tail differentials are used, only the outer currents depend
on \(dt_i\) through their differentials. The metric is independent
of all the lead coordinates \(s_i,t_i\). Write
\(K_i=[P,M_i]\) and \(L=\sum_i x_i y_iK_i\).
The four remaining transverse forms in intermediate, outer order
on each arm are
\[
 v_iK_i\,dx_i+((1-y_i)x_iK_i+a_iL)\,dv_i,\qquad
 L\,da_i+a_i\,dL-K_i\,d(x_i y_i).
\]
The computation initially assumes \(P\ne0\) and extends by polynomiality.

[euler.py](euler.py) multiplies these four forms by the Pfaffian just
described, before the customary factor \((-1/2)^3\). In coordinate
order \((a,b,x_1,y_1,v_1,x_2,y_2,v_2,u_1,u_2)\), dividing by
\(m_1^*m_2^*\) gives exactly
\[
 -15x_1 y_1 x_2 y_2 K_1^2K_2^2 .
\]
This identity is a polynomial calculation with all ten indeterminates
retained, including both \(K_i\). The script clears denominators by
row scaling, expands the exterior products and cancels the polynomial
greatest common divisor. Division by the square root of the original
Gram determinant then leaves the factor
\[
\sqrt{abc\prod_{i=1}^2\frac{x_i v_i}{u_i(1-u_i)}} .
\]
Only an overall sign depends on the original order of the graph.
The sign is constant because the chart Jacobian has no zeros on its
connected interior and all exterior reorderings have fixed parity.
For each graph [calculate.py](calculate.py) fixes it at one rational
sample and checks it at another using the original nineteen resistances.
The script solves the grounded Laplacian, triangularizes the twelve
original holomorphic rows on the time facet, and evaluates the six
remaining Pfaffian directions with the signed pivot determinant.
It includes the absolute projective Jacobian. Both samples give the
overall sign minus with the signed endpoint factors above.

## Integration and physical signs

Since \(K_i^2=(m-n)^2[pq]^2\), the remaining integrals separate.
The common conductance integral and each arm's three radial moments are
\[
\int_{a,b>0,\ a+b<1}\sqrt{ab}\,c^{3/2}\,da\,db
=\frac{\Gamma(3/2)^2\Gamma(5/2)}{\Gamma(11/2)}
=\frac{2\pi}{315},
\]
\[
\int_0^1 x^{3/2}(1-x)\,dx=\frac4{35},\quad
\int_0^1 y(1-y)\,dy=\frac16,\quad
\int_0^1 v^{3/2}\,dv=\frac25 .
\]
The \((m-n)^2\) integrals are \(1/12\) on the triangle and \(1/6\)
on the square. The signed \(u\) integrals with measure
\(du/\sqrt{u(1-u)}\) are \(3\pi/8\) and \(-\pi/8\), respectively.
Every factor is absolutely integrable. Thus the two possible arm
integrals are \(\pi/4200\) and \(-\pi/6300\).
Multiplying the two arm factors by \(-(15/8)(2\pi/315)=-\pi/84\)
gives the first table.

The [raw heat sign](../../../../notes/flagship/flagship.tex) at six loops is
\((-1)^{\binom62}=-1\). In the incidence-minor calculation this comes
from interchanging edge-major and coordinate-major order with
\(3\binom{19}{2}\) inversions. Each coordinate block contributes the
complement sign converting its thirteen-edge incidence minor to its
six-edge cycle minor. The three selected six-edge blocks cross the
unselected thirteen-edge blocks with even total parity. The real
off-diagonal Gaussian contraction supplies the same \(-1/2\) as the
metric Pfaffian. The Wick exponent
\(\binom{14}2+\binom{13}2+5\cdot13=234\)
is even just as in the lower-order calculation. Consequently the common
heat factor is \(-(8\pi^{5/2})^{-6}=(\epsilon\pi\nu)^3/\pi^3\).
The [original color tensors](../census/README.md) contracted with the
alternated determinant cubes yield
\[
6144+512N^2+128N^4+32N^6,\quad -6144,\quad 6144+1024N^2 .
\]
Division by the three automorphism orders gives the boxed sum.

From the repository root run

```sh
python explore/five-d-cs-costello/order-six/ladders/calculate.py
```

The default replay compares [values.json](values.json) byte for byte.
The [generation log](calculate.log) contains the same exact values.

## Arbitrary finite original current words

The exact value space over all finite words and balanced rational
momenta on **each** of these three graphs is \(\mathbb Q\pi^3\).
Indeed all nineteen currents are polynomials in the eighteen coordinates
by the displayed Kirchhoff solution. On each oriented segment the
current acquires the cumulative external injections. Reversing a
segment reverses its sign. Multiplication of any finite list of
holomorphic current coordinates therefore introduces only a polynomial
against a constant-sign integrable weight.

For the explicit factorial formula divide out the bare geometric kernel
when it is nonzero. The resulting moments are products of normalized
Dirichlet moments. For parameters \(b_i\) and exponents \(k_i\), each
such moment is
\[
 \frac{\prod_i\prod_{r=0}^{k_i-1}(b_i+r)}
 {\prod_{r=0}^{\sum_i k_i-1}(\sum_i b_i+r)} .
\]

| Simplex coordinates | Parameters |
|---|---|
| \(a,b,c\) | \(3/2,3/2,5/2\) |
| \(x,s,1-x-s\) | \(5/2,1,1\) |
| \(y,t,1-y-t\) | \(2,1,1\) |
| \(v,1-v\) | \(5/2,1\) |
| \(u,1-u\) for lengths \((1,3)\) | \(5/2,1/2\) |
| \(u,1-u\) for lengths \((2,2)\) | \(3/2,3/2\) |

On the path tails the unnormalized triangular moment is
\[
 \int_0^1 dm\int_0^m dn\,m^i n^j(m-n)^2
 =\frac{2}{(j+1)(j+2)(j+3)(i+j+4)} .
\]
Multiply this by twelve for the normalized triangle. For the normalized
square add the same expression with \(i,j\) exchanged and multiply the
sum by six. Every resulting coefficient is rational. The bare
determinant factor remains present for every word, so the formula
extends also to its zero locus.

In fact the span is sharp **at each prescribed word length and each
fixed ordered list of coordinate indices**, varying only the original
edges, for every fixed balanced rational assignment with nonzero bare
kernel. Indeed each coordinate occurs nontrivially in at least one
source, since a pair of the sources has nonzero determinant. For each
coordinate choose a vertex with nonzero injection in that coordinate.
Divide the outgoing minus incoming current by that injection.
The result is one by conservation. Multiply these identities for the prescribed
list, allowing repeated edges. Expansion expresses the nonzero bare
kernel as a rational combination of words with precisely those indices
and that length. If the bare kernel vanishes, every word vanishes by
the same density formula. The [independent moment calculation](../../../../notes/reviews/2026-12-13-six-loop-orbits.md)
uses sequential beta integrals to check the retained examples.

[insertions.py](insertions.py) implements the formula. The argument
\(\mathtt{word}\) of \(\mathtt{integrate(index,sources,word)}\)
is a finite list of zero-based original edge and coordinate pairs.
The result has the common \(\pi^3\) removed. The
[exact archive](insertions.json) checks 228 original current coordinates
against separate grounded solves on two rational examples per graph,
records all 228 integrated first-current values, and checks their
168 integrated vertex equations. It also records six nonzero cubic
words with a repeated edge. This extra insertion result concerns the
geometric kernels only. The physical sixth-order bare contact uses
the empty word.

```sh
python explore/five-d-cs-costello/order-six/ladders/insertions.py
```
