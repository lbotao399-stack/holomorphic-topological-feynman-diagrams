# A sign change at the fifth extra dipole on graph 190

Use the [original bulk3 orientation and frame](README.md#current-and-orientation-conventions).
Slot $3e+i$ means direction $i$ on original edge $e$, starting both
indices at zero. Take $\rho=y_{15}^1-y_{15}^2$ for the unit dipole
$9\to10$ and write $T_m$ for the 48 first-current integrals with
the extra factor $\rho^m$.

**Theorem.** The [coefficient tables](current_190.json) determine
$T_m$ for every nonnegative integer $m$. The signs are

| Additional dipole power | Positive | Negative | Zero |
|---|---:|---:|---:|
| $0\le m\le4$ | 11 | 34 | 3 |
| $m\ge5$ | 13 | 32 | 3 |

Exactly slots 5 and 13 change, both from negative to positive.
These are the currents $0\to3$ at source 10 and $1\to4$ at source 9,
both with sink 11. The two endpoint tensors below also give the
first-current integrals with any bounded measurable weight of
$\rho$. The [independent verification](../../../notes/reviews/2026-12-13-current190.md)
extends the answer to joint weights of all four chain alternatives.

## The four period rows

Let $K$ be the [bare integral](path_bare.json) and $A,B$ be slots
38 and 44 at $m=0$. In slot 38 retain just the tree terms containing
all three segments of $3,9,10,4$, including their original probability,
and call the resulting integral $C$. Here and below the tree rule
applies to the inserted current. The underlying bare measure remains
unchanged. In the column order $1,\zeta(3),\zeta(5),\zeta(7)$ the
four rows are

| Row | 1 | $\zeta(3)$ | $\zeta(5)$ | $\zeta(7)$ |
|---|---:|---:|---:|---:|
| $K$ | $-43886372147/3910952263680000$ | $-9152389/301771008000$ | $355841/7072758000$ | $-1/224532$ |
| $A$ | $-937713916769153/256245592316313600000$ | $-166087990039/16947459809280000$ | $4960433507/329533940736000$ | $-313/1868106240$ |
| $B$ | $-614626438227481/102498236926525440000$ | $-12445941341/770339082240000$ | $722380403/27461161728000$ | $-53/28740096$ |
| $C$ | $-139107080860829/366065131880448000000$ | $-14893385447/14122883174400000$ | $48857629/23538138624000$ | $-17/33965568$ |

The four rows are independent in formal coefficient space. The
unweighted first currents span three rows and the two endpoint
tensors span all four. This says nothing about independence of the
real periods over the rationals.

## Solving all powers

The four automorphisms preserve the pair $\{9,10\}$, and preserve
$\rho$ even if they reverse the edge. Thus the same
[165 conservation and symmetry equations](../five-loop-completion/current_relations.py)
hold at every power. Their rank is 45. With $K$ supplied the free
slots are 38, 44, 47. The first two measure $5\to7$ and $7\to11$
for injection at 10 and withdrawal at 11. The last measures
$9\to10$ with this same source.

Use $(a)_m=a(a+1)\cdots(a+m-1)$. Put
$$
 h_m=\frac{(3)_m}{(9)_m},\qquad
 S=A-B+\frac{21}{32}K,\qquad L=\frac{2S+5C}{21}.
$$
Use the following bare and free entries in the exact system.
$$
 \boxed{\begin{aligned}
 K_m&=h_m\frac{8+m}{8}K,\\
 T_m[38]&=h_m(A+mL),\\
 T_m[44]&=h_m(B+mK/16),\\
 T_m[47]&=-h_m(3+m)K/16 .
 \end{aligned}}                                                   \tag{1}
$$

**Proof.** The [chain law](chain_omissions.md) has parameters
$(1,1,5,1)$ in order of no omission, then omission of the first,
middle or last segment. The marginal $\rho$ has parameters $(3,5)$.
The middle omission is exactly the event forcing the dipole to
use the alternate path. Consequently an exterior current in the
dipole direction scales by $h_m$ on integration. The reflection
exchanging $3,4$ and $6,7$ also exchanges $9,10$. It fixes 11.
It gives opposite integrals for directions 1 and 2 on slot edge 15.
Their difference integrates to $K_{m+1}$, giving slot 47.
On $7\to11$ their sum integrates to $K_m$ by reflection and
conservation at 11, giving slot 44.

For $5\to7$ denote the corresponding unweighted answer with source 9
by $A'$. Ordinary elimination at $m=0$ gives
$A'=A-2B+21K/16$, so $(A+A')/2=S$. To compute $A$ by tree
conditioning, the omitted first and omitted middle alternatives
attach source 10 to 4. The omitted last attaches it to 3.
Let $F_4,F_3$ be the exterior integrals of the respective conditional
responses, without the simplex factors. For $A'$ the first alternative
attaches 9 to 4 and the other two attach it to 3. The no-omission
term is $C$ in either case, since it shorts 3 and 4 together. Thus
$$
 A=C+(6F_4+F_3)/8,\qquad A'=C+(F_4+6F_3)/8 .
$$
By (1) of the chain law, weighting by $\rho^m$ multiplies a middle
omission term by $h_m$, any other term by $h_m(1+m/3)$.
Hence the coefficient of $m$ in $T_m[38]/h_m$ is
$$
 \tfrac13\left(C+(F_4+F_3)/8\right)
 =\tfrac13\left(C+2(S-C)/7\right)=L ,
$$
proving (1).

## Continuous weights and the crossing

Divide the density of each entry by $105t^2(1-t)^4$ where $t=\rho$.
The resulting tensor $P(t)$ is affine in $t$. Indeed the middle
weight equals $1-t$, and the other three have conditional mean $t/3$.
Equivalently the beta moments give
$$
 T_m=\frac{h_m}{8}\left(5P(0)+(3+m)P(1)\right).
$$
For $P(t)$ use bare value $K$ and free entries
$$
 \tfrac85\big((1-t)A+(8t-3)L\big),\qquad
 K/2+\tfrac85(1-t)(B-K/2),\qquad -tK/2 .
$$
The receipt lists both endpoints in full. The
[Euler bounds](direct.py) give opposite nonzero endpoint signs
in just six slots. Write $p_0,p_1$ for their endpoint values.
In slots 2, 10, 34 and 38, $p_0>0>p_1$ and
$$
 356/1000<p_0/(p_0-p_1)<357/1000 .
$$
In slots 5 and 13, $p_0<0<p_1$ and
$$
 607/1000<p_0/(p_0-p_1)<608/1000 .
$$
The sign at power $m$ is the sign at $t=(3+m)/(8+m)$.
This increases from $3/8$ through $7/12$ at $m=4$ and $8/13$ at
$m=5$. Thus the first four zeros precede the sampled interval,
while the latter two fall strictly between successive powers.
The common zeros are slots 24, 30 and 45. Restoring arbitrary
balanced sources for the free direction uses the usual fifth
determinant power and linear contraction, keeping the added dipole
fixed. A displacement derivative supplies a minus sign on its edge.

## Exact integration

The [replay](current_190.py) begins with the signed numerator
of 113,021 monomials at level eight. Original edge indices on the
three-segment chain are $8,15,10$. Write
$$
 R=t_8+t_{15}+t_{10},\qquad v=(t_8+t_{15})/R,\qquad
 w=t_{13}/(t_{13}+t_{14}).
$$
Compressing the chains, source 10 and sink 11 put the loads
$$
 (3-6)+v(4-3)+w(6-7)
$$
on their endpoints, where a vertex stands for its unit source.
If $J_{ij}$ is the reduced flow from $i$ to $j$, the two
insertions are $J_{57}$ and $w-J_{67}$. The latter follows from
the jump of $-1$ at 11 on the oriented path $6,11,7$.
The star at 2 preserves the endpoint potentials and both measured
edges, so these forms apply also after the star.

For powers $p_i$ in the original numerator the series simplex
on each chain contributes
$\prod_i p_i!/(\sum_i(p_i+1)-1)!$.
In the $v,w$ tables additionally use respectively
$(2+p_8+p_{15})/(3+p_8+p_{15}+p_{10})$ and
$(1+p_{13})/(2+p_{13}+p_{14})$. These identities follow by
raising the numerator powers in the simplex integrals. Every
monomial has $p_8=p_{10}=0$ and $p_{15}=4$, in agreement with the
chain law, so the $v$ table equals $6/7$ times the unmarked one.
After elimination of the star the three tables have
25,514, 25,514 and 26,515 terms, all with $R^6$ in the numerator.

Multiply by the respective tree polynomials on the seven-vertex
graph with 224 trees. The level increases to nine. For $C$ keep
only numerator power six on edge $34$, as power seven counts trees
omitting this edge. Indeed the probability of including $34$ is the
value of the Kirchhoff polynomial at $R=0$ divided by its original
value. The star transformation is independent of $R$ and preserves
this ratio as well as the shorted current. The resulting scalar
powers all pass the strict cuts in the
[paired path evaluation](path_bare.md).

| Calculation | Scalar terms | Path groups | Plane rows |
|---|---:|---:|---:|
| $A$ | 341,290 | 96,867 | 8,203 |
| $B$ | 494,811 | 127,490 | 8,753 |
| $C$, subset of $A$ | 164,875 | 44,870 | 8,091 |

Two real Euler integrations cancel every pole, diagonal term and
$\zeta(3)^2$ contribution in each case. Reproduce from here with

~~~sh
archive=$(mktemp -d)
python3 -B current_190.py --export "$archive" | cmp - current_190.json
python3 -B ../../../notes/reviews/2026-12-13-current190.py "$archive" | cmp - ../../../notes/reviews/2026-12-13-current190.json
~~~

For an interruption after the share tables, pass the same export
directory with `--resume`. The program reuses the completed weights
and integrated rows individually. Use `--stop shares` or
`--stop weights` to build only the named stage and its inputs.
