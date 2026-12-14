# Independent degree-one check on the four-slot equations

I used the [pure construction](../../explore/twistor-type-i/twistor/heat/third_sphere.md)
and the [mixed reduction](../../explore/twistor-type-i/twistor/heat/mixed_next.md)
to check the hypotheses for the
[degree-one calculation](../../explore/twistor-type-i/twistor/heat/degree_one.md).
Here is a separate computation of the primary spaces,
the five-label test and the scalar differential on all
nonzero rows. This is an internal calculation.

## Reduction and weights checked

Use $a$ gauge and $b$ vector labels with $a+b=4$. At
the holomorphic reference connection every coefficient
has one common factor $e^T$ times $a$ copies of the
weighted gauge $A$ and $b$ of the weighted vector $U$,
with $6+b$ holomorphic derivatives. The three four-site
graph types with open slots have the following counts.

* A theta has six ordinary contractions and one extra
  derivative on every disk. It has two branching gauge
  factors of weight $e^{T/2}$.
* A four-cycle with two switches, $l$ interior spheres and
  $b-l$ interior disks has $3+(l+1)+(b-l)+2$ derivatives.
  Each switch contributes $e^{T/2}$ times the differential
  of the full gauge label.
* At a corrected disk the derivative count is $3+4+b-1$.
  Its coefficient contains $e^T$. The vector-free corrected
  site would use five vertices and has zero limit.

The two local cross pair types produce the same weight.
The closed edge differentiates once, removes two vectors
and takes out two $e^T$ factors. A leading disk or first
corrected sphere on one end has weight $e^{-T}$. The
open edge removes two gauge arguments and takes out one
$e^T$ factor in total. The corresponding pure calculation
has ten derivatives in all four contributions, counting
the twice-corrected sphere by its explicit six-derivative
order. At positive length the only cross terms in transport
of the first remaining defect are the two leading tree
operations. Each adds a moving label. At infinity the
defect at its first open arity is consequently a free
differential, as both heat pairs vanish. The finite-degree
bounds permit taking the five-slot local limit in its
consistency identity. This uses the actual lower-degree
identities before taking limits. Keeping just the box
and omitting the corrected tree would not give that
consistency argument.

## Colour and three-dimensional linear algebra

Take $\lambda=1$ after factoring its fixed powers. Put $v=e^{-T}U$, $x=e^{-T/2}A$ and $\varphi=1-e^{-T}$.
Take the scalar-free coefficient and use four conserved
covectors. After all vector pairings, six covariant entries
remain, in two determinants. Use the first three covectors
as a basis, so every nonzero product of two determinants
is plus or minus one. The common square carries no permutation
sign. Label equivariance is therefore ordinary alternation
with the colour symmetry taken into account.

Use the elementary skew matrices in eight axes. A matrix
index is an unordered pair of axes written in increasing
order. Invariance under changing signs of any two axes
requires the eight axis multiplicities to be all even or
all odd. After this test the [code](2026-12-14-degree-one.py)
acts by the seven adjacent axis swaps, each with the sign
of one source axis reversed to retain determinant one.
It records the signs on ordered pairs, and on permuting
the slots in the alternating fourth power. An orbit with a
negative stabilizer has zero coefficient. This gives

| Tensor | Eligible coordinate words | Permitted orbits | Killed orbits |
|---|---:|---:|---:|
| Bilinear | 28 | 1 | 0 |
| Trilinear | 336 | 1 | 0 |
| Alternating quadrilinear | 315 | 0 | 2 |

These are upper bounds using a subgroup. The defining trace
and its pairing with a Lie bracket attain the first two.
Thus two gauges carry a symmetric trace, three gauges a
fully alternating trace of a commutator, and four gauges
give zero. There is no gauge linear invariant by the sign
test.

Independently of any character formula, sum the required
label permutations on every product of $b$ pairings with
the three basis covectors. For $b=2$ alternate the gauge
positions, and for $b=1$ symmetrize them because of the
alternating colour. Alternate all vector positions. Evaluate
each polynomial on the $3^b$ coordinate choices and on
the $2^b$ choices in the corresponding annihilator planes.
For the negative sum of the basis covectors the last
plane uses $(1,0,-1),(0,1,-1)$. The two integer ranks give

| Vector slots | Full rank | Transverse rank |
|---:|---:|---:|
| 1 | 1 | 0 |
| 2 | 2 | 1 |
| 4 | 3 | 0 |

The tests determine the restrictions by multilinearity,
with all independent momentum triples obtained by changing
basis. For the unrestricted polynomial identities extension
by density includes dependent triples. In the pure case
the three independent ordered pairings on rows
$0001,0010,0012$ of the scalar differential on the
alternating seeds $001,100,120$ give precisely
$$
                   \begin{pmatrix}
                   0&1&0\\2&0&0\\2&-1&3
                   \end{pmatrix}.
$$
The determinant is $-6$. The inverse on the negative of
the three coordinates $(a',b',c')$ is
$(-b'/2,-a',(-a'+b'-c')/3)$.

## Two-vector consistency test

For vectors $v,w$ at $k,l$ and gauges at $p,q$ put $t=p-q$.
Suppress the common determinant square temporarily.
The two permitted polynomials are
$$
 \begin{aligned}
 P&=v(k)w(t)-w(l)v(t),\\
 R&=v(l)w(t)-w(k)v(t).
 \end{aligned}
$$
Indeed $k,l,t$ give a basis generically, the gauge exchange
requires exactly one $t$, and the vector exchange takes the
indicated differences. Only $R$ can survive transversality.

Take two transverse labels $k=e^1,l=e^2,v=e_2,w=e_3$.
Use three gauge momenta $(1,0,1),(0,1,1),(-2,-2,-2)$ and
skew matrices on the ordered axis pairs $01,12,20$.
In the five-label consistency identity the scalar
substitution vanishes by transversality. The three-gauge
source has the single pairing $v(k)$, since a symmetric
linear polynomial on the three gauge momenta pairs against
their sum. Transporting a gauge argument retains this zero.
The bracket of the two transverse waves is transverse to
their summed momentum by the divergence identity. Thus only
the gauge merger on the two-vector coefficient remains.

Merge two gauges into their bracket and retain the third.
The three cyclic orders have equal permutation sign, and
the actual trace of the bracket against the remaining
matrix is $2$ in all three. After restoring the determinant
square, $P$ gives $0,0,0$ and $R$ gives $16,-2,-2$.
The latter sum including colour is $24$. This ordering puts the bracket first. Putting the single gauge first instead reverses the momentum factor and gives $-12$ before the colour multiplier. Hence consistency
forces the coefficient of $R$ to vanish. For the remaining
term, assigning the extra scalar to each vector slot in turn
on the seed $v(t)$ with its determinant square gives $P$
including that same square. The one-vector polynomial
likewise comes from a scalar times the three-gauge trace
with the square. These placements are checked on every
coordinate entry.

## Scalar lifting and return to the charts

The scalar rule in these variables is
$d\varphi=\operatorname{div}v$ for the linear part, with
$dv=dx=0$. Under a constant shift of $\varphi$ the four-slot
density has exponent $1+b+a/2$. The three-slot lift with
one vector replaced by a scalar has exponent $b+a/2$.
The nonlinear substitutions on $v,x$ with one extra vector
restore exactly one power. The gauge product on $x$ has the
half-power restoring one extra gauge. In each fixed scalar
degree the difference from the preceding constant insertion
rule is therefore closed under $d$. The positive-scalar
[polynomial homotopy](../../explore/physics/anomalies/ks-exchange/koszul.md)
applies before lifting a free constant slot. With no vector
to replace, a positive-scalar cycle is zero itself. For a
lift hitting $j$ distinct scalar slots out of $s+2$ after
adjoining one undifferentiated scalar, the fraction giving
the original tensor upon zero insertion is $(s+2-j)/(s+2)$
in anchored momenta. Its reciprocal restores the required
normalization. The zero-momentum condition at the first step
holds by the determinant on three balanced labels.

These rules suffice for the constant-shift reduction at fixed
jets. In $A,U,T$ only positive derivatives of $T$ are needed
after taking out $e^T$. With three vector slots and nine
derivatives, seven differentiated scalars would force five
identical gradients, two in the determinants and three
paired with undifferentiated odd vectors. This vanishes by
alternation. The mixed cases of zero or one vector have
six or seven derivatives respectively, with the same
two-determinant count. The pole budget on either divisor is
at most $b+2$ normal positions for $b$ vectors. For any
action with $a$ gauge and $b$ vector slots the available
zeros are $2+a+2b$, leaving at least $a+b$ at each divisor.
These estimates refer to the integrated jet operators before
taking their smooth Euler derivatives.

The [exact receipt](2026-12-14-degree-one.json) is reproduced by

~~~sh
python3 -B 2026-12-14-degree-one.py | cmp - 2026-12-14-degree-one.json
~~~
