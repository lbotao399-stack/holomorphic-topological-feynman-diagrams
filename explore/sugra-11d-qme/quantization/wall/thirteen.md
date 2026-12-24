# The actual wall equation at determinant thirteen

Use the two auxiliary corrections in the
[eleven-field solution](../odd/through-eleven.md#solving-both-equations)
before changing representatives by the bulk flows. Denote the interior
and wall defects at determinant order $n$ by $R_n,H_n$. A second
subscript $h$ counts vectors. With $w$ field strengths and power
$m$ of $t$, the [grading](heat.md#solving-the-equations-in-the-order-detected-at-the-wall)
at $n=13$ gives
$$
 h+2w=31,\qquad h+w=m+4,\qquad m+w=27 .
$$
In the retained range $m\le14$ the triples $(h,w,m)$ are
$(1,15,12),(3,14,13),(5,13,14)$. The
[interior calculation](../odd/through-thirteen.md#from-the-auxiliary-equations)
gives transport closure at all three counts, solves
$R_{13,1}=R_{13,3}=0$ and matches the fifteen-field input at
power twelve. The obstruction still to test has five vectors.

## Earlier interior defects

Through nine the interior equations are solved. At $n=10,11,12$
the first possible outstanding vector counts $x$ are $17,11,9$.
A wall tree on an interior defect has only wall leaves, so cannot
consume any of its vectors. At $l>0$ loops let $b$ count bulk
vertices including that defect, and $p$ count the other bulk vertices
of positive determinant order. By the [heat degree](heat.md)
the number of open edges is $5l+1-b$. Among the closed edges
only bulk-to-bulk edges can remove a bulk vector. The induced
subgraph on the bulk vertices has at most $l$ cycles and hence at
most $b-1+l$ edges. The order-zero bulk cubic supplies two vectors.
Since $b\ge1+p$ and $p+l\le13-n$, the output count satisfies
$$
 h\ge x+2(b-1-p)-(b-1+l)
    =x+b-1-2p-l\ge x-p-l\ge x-(13-n).
$$
The last bounds are respectively $14,9,8$. In particular the
sixth equation contains no omitted lower bulk defect.

## Wall identity and changes

Write $d,T,T_2,T_3,T_4$ for the successive orders of the derivative
with respect to the wall input in the [heat identity](heat.md#the-two-identities).
Use the full exceptional algebra including the spinor bracket.
The first possible wall defect is $H_9$. The only operation on
$R_{13}$ is the original star $\Phi$. Thus
$$
 \boxed{dH_{13}+TH_{12}+T_2H_{11}+T_3H_{10}+T_4H_9+
                       \Phi(R_{13})=0}\qquad(h\le6).
$$
Here $H_{13}$ has total degree thirty in vectors and gauge
arguments. Every summand in the equation has degree thirty-one,
power $t^{27}$ and holomorphic derivative count $65+h$ on gauge
fields and vectors. Differentiating the same identity on a wall
input, the Hessian on the actual defects vanishes through relative
order four. Together with the
[first three identities](twelve.md#the-actual-identity-and-simultaneous-changes)
one obtains
$$
                dT_4+TT_3+T_2^2+T_3T+T_4d=0 .
$$

For a wall subtraction $U$ at nine, the changes of $H_9$ through
$H_{13}$ are
$$
             -dU,\quad -TU,\quad -T_2U,\quad -T_3U,\quad -T_4U .
$$
At ten, eleven and twelve use the respective initial segments of
length four, three and two, starting at the changed order. Two such
subtractions cannot meet below eighteen. Compute the derivatives
on the changed background for every earlier change. In particular
the bulk changes at ten and eleven include the
[inverse gravitational substitutions](../odd/through-eleven.md#simultaneous-lower-changes).
In the bulk, changes at ten through twelve have tree partners of
order three through one. At two loops a change at ten has at most
one other positive-order vertex and a change at eleven has none.
Thus at least $20-13=7$ vectors survive these loops even before
counting vectors on the changed input. Odd loops vanish in the
interior. At twelve the two tree contributions to $R_{13,h}$ are
$$
 d_2\Delta I_{12,h+1}+
              \{(\lambda J)_1,\Delta I_{12,h-3}\} .
$$
Here $\Delta I_{12,i}$ denotes the change on $i$ vectors,
$d_2$ the three-potential cubic substitution, and the braces sew
the one-form part of the curvature interaction. The input counts
are $2,4,6$ for the first term and absent, $0,2$ for the second.
In particular both new inputs at four and six belong to this
calculation. All wall defects use the resulting interaction.

## The thirteen-current coefficient

With $X$ the vector, $JX$ its Jacobian and $A$ the full wall
gauge field, use the original wall pairing $B$ and the star
$$
 F\longmapsto t(D-G/2),\quad
 D=\tfrac12 B(\partial A\wedge\partial A),\quad
 G=\operatorname{tr}(\partial JX\wedge\partial JX).
$$
Before finite-colour evaluation let $\pi_{13}$ retain thirteen
cyclic factors of Lie degree two and no others. In symmetric
polarization the coefficient of the star on the interior defect is
$$
 t^{-27}\pi_{13}\Phi(R_{13})
  =R_{13,5}(D^{13})-7R_{13,3}(D^{13},G)
                      +\tfrac{105}{4} R_{13,1}(D^{13},G,G)
$$
in the retained range, with the powers of $t$ stripped off the
coefficients on the right. Indeed each multiplier is
$\binom{w}{13}(-1/2)^{w-13}$. Only the first term remains after the
two bulk solves. The star on the **interaction** contributes with
positive sign to $H_{13}$. In particular all fourteen single
replacements of the two-vector input contribute at four vectors
with total coefficient $-7$. The zero-vector input has the double
replacement $105/4$. Keep the gravitational terms in the wall
action itself as well.

## Internal spinors through the outgoing equation

On the pure skew output write $x$ for the old vector count and
$2s$ for the spinor count at the wall mark. At loop number $l$
deleting it leaves a connected graph by the
[independent time dilations](paths/four-spin/vector-flags.md#the-flag-bound).
Hence its internal valence $k$ obeys $k\le l+1$. If $u$ old vectors
are consumed, $u+2s\le k$. With $b$ bulk vertices, $p$ of positive
order, the [closed-edge estimate](twelve.md#vector-counts-and-internal-spinors)
on those vertices and the mark gives
$$
 x-h\le\min\{k-2s,\ 2p-b+l\,\mathbf 1_{b\ge5}\}.
$$
Indeed the closed-edge subgraph here has $b+1$ vertices and no
cycle shorter than six. With $p=0$ its edges are also bounded by
the $b$ available potentials. At positive loop number and with
all backgrounds of order zero there are only open edges.
The spinor graph has even internal degree. Its marked component
uses at least $s$ loops. If it uses every loop a mixed graph
vanishes by separate time dilations. A tree can remove only one
vector and cannot consume a spinor pair.

For $T_4$ at $l=1,2,3$ use $p\le4-l$. For $b<5$ the second bound
is at most $p$. For $b\ge5$ it is at most $3-l$.
With the flag bound the pure losses are at most $2,2,1$.
At four loops $k\le5$ and no old vector is lost. On two spinors
the losses are at most $0,1,1,0$ at positive loop numbers.
Four spinors require at least three loops and have no vector
loss. Six cannot enter. Including the lower derivatives gives
the following sufficient upper limits on the input vector count
for output through six.

| Insertion | Pure | Two spinors | Four spinors | Six or more |
|---|---:|---:|---:|---:|
| $TH_{12}$ | 7 | 6 | — | — |
| $T_2H_{11}$ | 7 | 6 | — | — |
| $T_3H_{10}$ | 8 | 7 | 6 | — |
| $T_4H_9$ | 8 | 7 | 6 | — |

On the [common ninth representative](paths/four-spin/six-reduced.md)
the pure, two- and four-spinor coefficients $P,Z,C$ start at
eight, seven and six. Thus the pure output of $T_4H_9$ vanishes
through five. At six only $P_8,Z_7,C_6$ need be kept, respectively
at loop numbers in $\{1,2\},\{2,3\},\{3,4\}$. These are upper
bounds. In particular one must still retain the sixth equation
and the tree on the seventh-vector term of $H_{12}$.
The identity on actual colours does not assume that the formal
evaluation errors vanish.

~~~sh
python3 -IB thirteen.py | cmp - thirteen.log
~~~
