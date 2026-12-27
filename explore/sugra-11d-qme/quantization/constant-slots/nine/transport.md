# Ordinary transport at nine constant strengths

The argument here removes every shear degree above zero, all
iterated gradient rows, all nontrivial linear cohomology shifts,
and all strict degree-zero tests. In particular it settles every
stabilizer test with two nonvertical arguments.

## Ranges

Use [transport.md](../ten/transport.md) with four labelled $W$, $e$ extra linear
vectors, $k$ plane Hamiltonians, $g$ mixed linear arguments and
shear degree $j$. At the preserving page let $t$ count vector
arguments carrying positive plane momentum order. Plane and normal
determinant exponents are $4+k,9$. Hence
$$
 \begin{aligned}
 \text{horizontal momentum degree}&=8+2k+g-j,\\
 h&=5-e-k-j-t,\qquad r=4+t,\qquad 3d=27+j-g.
 \end{aligned}
$$
Insertion of traceless linear normal vector fields restricts
$j-g$ to $0,3$. The possibilities obey
$$
 \begin{array}{c|cc}
 d&r&h+r\\ \hline
 9&\ge4&\le9\\
 10&\ge4&\le6 .
 \end{array}
$$
Descent through positive shear degree works by the same
Kostant bound as in [positive.md](positive.md), with unrestricted $W$.
In particular $\mu_3\ge9-g$ and $\lambda_1\le4+k+g$.

After $m$ iterations of the gradient reduction in
[point.md](../normal/point.md), take $h'=h-2m$, $r'=r-m$ and $d'=d+m$.
Point degree is $h'$ with $\Lambda^2 E^*$, or $h'-1$ with
$\Lambda^3 E^*$. Strict degree $i$ equals this point degree
minus $0,3,5$ whenever nonnegative. Freezing
$b=\min(2,r'-1)$ ordered adjoint arguments leaves
$a=r'-1-b$ active. The possible highest first parts are
$[d',d'+b+1]$ in the first case and $[d'+1,d'+b+1]$ in the
second. For $d=10$ or $m\ge1$ all terms have $i+a\le3$ and
first parts in $[10,14]$. They are zero by [point.md](../normal/point.md)
and [five.md](../normal/five.md).

For $d=9,m=0$, all $i+a\le4$ have $i\le3$ since $r\ge4$.
The upper lists at $i+a=4$ in [five.py](../normal/five.py) (the verified
list PREVIOUS) have maximal first parts $1,3,6,8$ respectively
at $i=0,1,2,3$.
For $i+a\le3$ the upper lists in [normal.log](../normal/normal.log) give
maximal first parts at most $3$ for $i=1$ and $5$ for $i=2$.
The case $i=3,a=0$ has maximum $7$ in that range.
The degree-zero cases are handled next.

## Strict degree zero from two commuting families

Take $a\le6$ unrestricted labelled divergence-free vector fields.
For each position use momentum $(t_i,k_{i2},k_{i3})$ and
polarization $u_i$ with $t_i u_i^1+k_{i2}u_i^2+k_{i3}u_i^3=0$.
Work over the rational field of the transverse momenta and use
this relation to eliminate $u_i^2$ at each position. Only
polynomial dependence on $t_i,u_i^1,u_i^3$ is needed.

Let $F$ be a strict invariant of weight with first coordinate
$\lambda_1\ge9$. For $m\ge2$, $l=2,3$ use the divergence-free
strict fields $(x^1)^m\partial_l$. By the exponential wave
bracket in [two-waves.md](../ten/two-waves.md) the resulting equations are
$$
 \sum_{\substack{i\in\{1,\ldots,a\}\\\text{labelled fields}}}
 \left(k_{il}\partial_{t_i}^{m}
     -m u_i^1\partial_{t_i}^{m-1}\partial_{u_i^l}\right) F=0 .
$$
The second term for $l=2$ is zero in the chosen extension. The
equation is independent of extension since the bracket preserves
divergence. Take the nonzero piece with the fewest occurrences
of $u_i^1$, say $v$. The second term raises this number.
Every coefficient of that piece is homogeneous of degree
$\lambda_1+v$ in $t$, and is killed by the constant-coefficient
operators with symbols
$$
 \sum_{\substack{i\in\{1,\ldots,a\}\\\text{labelled fields}}}
                         k_{il}\xi_i^m .
$$
For $a=6$ these generate the whole degree-nine piece. Indeed,
set $k_{i2}=1$, $k_{i3}=i$ and multiply each symbol by all
monomials of degree $9-m$. The resulting integer matrix has
$3432$ rows and $2002$ columns. Its rank is $2002$ at each of
the primes $1009$ and $1013$ by [abelian.py](abelian.py) and [abelian.log](abelian.log).
The resulting maximal minor is nonzero over the generic
characteristic-zero field. Setting some $\xi_i=0$ gives the
same degree-nine assertion for fewer variables. Multiplication
gives all higher degrees. Every derivative of order
$\lambda_1+v$ must vanish, which contradicts nonzero homogeneity.
This excludes all the strict degree-zero tests in the table,
including the new six-active-field case.

## The last scalar point tensor

The only $\Lambda^3 E^*$ possibility with $i+a>4$ has
$i+a=5$ and first part at least ten. By [five.md](../normal/five.md)
only $h=5,r=4,i=4,a=1$ can occur. Since the tensor is now a
determinant dual, the frame determinant exponent is ten and
the extra test row has degree zero. Take $P,Q$ to be the frozen
rows and complete them to a frame using an arbitrary extra row.
Write $p,q$ for their Taylor orders and $s$ here for the
sum of Taylor orders minus one per unfrozen label. Then
$$
      p+q=32-s,\qquad
      w=(10,10,10)-(0,p,q)+e_i+e_j ,
$$
where $e_i,e_j$ here are the unit triples of the two polarization
choices in the frame. A genuine polynomial is independent of
the arbitrary first row. Allow all values on invertible frames
for the outgoing bound, exactly as in [two-waves.md](../ten/two-waves.md).
The frozen-wave operators preserve this localization, with
longitudinal degree computed at determinant ten. The preserving
cohomology frame weights are identical to those of the
ten-constant marked test after reducing each Taylor order by one.
The longitudinal coefficients must nevertheless be recalculated.

The script [scalar.py](scalar.py) applies these changes to the existing
frame check. With either prime the two classes at $s=5$ admit
the first corrections. The two-step projection together with
the eight classes at $s=6$ gives
$$
\begin{array}{c|rrrr}
\text{output }q&11&12&13&14\\
\text{rows}&30&37&37&30\\
\text{cumulative rank on corrections}&2&6&8&8\\
\text{cumulative joint rank}&3&8&10&10 .
\end{array}
$$
At $s=7$ the column counts at $q=11,12,13,14$ are $2,6,6,2$.
Project the first action to output $q=10,11$ and first weight
at least eleven. Only columns at $q=11,12$ contribute. The two
row counts are $31,49$, with cumulative ranks $2,8$. Exchanging
the labelled waves interchanges input $q$ with $25-q$ and
output $q$ with $24-q$. This proves rank eight on the other
eight columns as well. The two outputs are disjoint.
The ranks of the preserving maps and characteristic-zero
comparison are the ones of [two-waves.md](../ten/two-waves.md) at the coincident
frame weights. The surviving class count on this scalar row
is therefore zero. Replay from this directory.

~~~sh
python3 -Bu abelian.py
python3 -Bu scalar.py --prime 1009
python3 -Bu scalar.py --prime 1013
~~~

## Ordinary rows with the exterior-square tensor

All remaining point tensors are $\Lambda^2 E^*$ with
$d=9,m=0,i=h$.
$$
 \begin{array}{c|c|c|c}
 h+r & h & a &\text{highest first part still requiring a test}\\ \hline
 8&1,2,3&5-h&9\\
 8&4&1&9,10,11,12\\
 9&1,2,3,4,5&6-h&9,10,11,12 .
 \end{array}
$$
At $h+r=8$ the nonvertical label is one Hamiltonian or the
scalar linear argument. At $h+r=9$ the test is all vertical.
In particular every $e+k=2$ group has $h+r\le7$, as does the
mixed linear case with $j=g\ge1$. At those tests the initial
unrestricted primitive exists. The positive primitive construction
in [positive.md](positive.md) makes it zero for $e+k=2$.

The subsequent [one-nonvertical calculation](one.md) excludes
both rows at $h+r=8$. At $h+r=9$ the [single-wave calculation](single.md) removes strict
degrees one and two. The [three-strict calculation](three/),
[highest-weight bounds](strict/), [four-strict frame](four/) and
[five-strict frame](five/) remove the other three. Thus every
normal transport restriction required by the [ninth coefficient](README.md)
has a polynomial primitive.
