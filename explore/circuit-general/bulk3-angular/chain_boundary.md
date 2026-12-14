# Exterior dipole products and a deleted-chain term

[Exact replay](chain_boundary.py) · [Graph 112 calculation](chain_boundary.json)

On [graph 112](current_112.json), inject one unit at 10 and
withdraw it at 11. For edge 8, oriented $3\to6$, the exact square is
$$
 \left\langle Y_{36}(10,11)^2\right\rangle
 =
 -\frac{21382154941033}{29285210550435840000}
 -\frac{232557108163}{118632218664960000}\zeta(3)
 +\frac{19617989}{6590678814720}\zeta(5).
$$
Here brackets mean integration against the signed density in the
original source basis. This differs from the [square on the marked
edge itself](z5_112.md). It gives only low channels and does not
resolve the exceptional plane in the first tensor.

## Product identity

Consider any three-segment chain with two interior sites, the
source and sink of the unit dipole. Suppose its three resistances
enter the density only through their sum $R$ and the fourth
power of the middle resistance, aside from the ordinary Lebesgue
measure. Work in an exterior scale chart. Combine the segments
into one oriented edge $b$. In a cycle basis let $c_e$ denote
the oriented cycle column of edge $e$, let
$M=\sum_e t_e c_ec_e^{\mathsf T}$ be the cycle metric with
$t_b=R$, and let $U=\det M=A+RB$. Assume $A,B>0$ at positive
exterior resistances. In the tree-complement formula $B$ is the
polynomial of the graph with $b$ deleted. Include all numerical
factors in $P$, a density on the other resistances, so that the
chain integration uses
$$
         P\,R^6\,dR/U^8
$$
with normalized segment fractions of Dirichlet parameters $1,5,1$.
Graph 112 satisfies these assumptions with original chain labels
$13,15,14$ in order. The proof below uses the same hypotheses
on the chain for each fixed exterior configuration.

Set $G_{ef}=c_e^{\mathsf T}M^{-1}c_f$,
$m_e=UG_{eb}$ and $UG_{ef}=p_{ef}+Rq_{ef}$.
All these numerators are affine in $R$ by the rank-one
update of $M$. Differentiating $G_{ef}$ in $R$ gives
$-G_{eb}G_{fb}$. In particular $m_e$ is constant in $R$
since $G_{bb}=B/U$, and
$$
                  m_e m_f=Bp_{ef}-Aq_{ef}.                  \tag{1}
$$

Let $z$ be the fraction of $R$ on the middle segment and let
$\rho$ be its directed current. Correct the routing of one
unit on that segment by the cycle metric. The exterior readings
and the middle one satisfy
$$
       Y_e=-zR G_{eb}=-(1-\rho)m_e/B,\qquad
       1-\rho=zRB/U .
$$
The two outer segments carry $\rho-1$ in the chain orientation.
At fixed exterior, integrating $R^6\,dR/U^8$ gives
$1/(7AB^7)$, and $RB/U$ has beta parameters $(7,1)$.
The independent $z$ has beta parameters $(5,2)$. Their product
has beta parameters $(5,3)$, as follows either by change of
variables or by multiplying all moments
$(7)_j/(8)_j$ and $(5)_j/(7)_j$, where
$(a)_j=\prod_{h=0}^{j-1}(a+h)$. The distribution is determined
on the compact unit interval.

Thus for an ordered list of $k$ exterior edges with repetitions,
the result of integrating just this chain against
$\rho^i(1-\rho)^j\prod_{\nu=1}^kY_{e_\nu}$, for $i,j\ge0$,
is
$$
 \frac{(-1)^k (3)_i(5)_{j+k}}{7(8)_{i+j+k}}\,
       \frac{P\prod_\nu m_{e_\nu}}{A B^{7+k}} .              \tag{2}
$$
Pair consecutive edges and write $k=2s+\epsilon$ with
$\epsilon\in\{0,1\}$. Retain the final unpaired $m$ if present.
For the $s$ pairs let $Q_l$ be the sum of products obtained by
choosing $q$ on $l$ pairs and $p$ on the rest. By (1), their
factor in (2) splits as
$$
 \frac{Q_0}{A B^{7+k-s}}
 +\sum_{l=1}^{s}
      \frac{(-1)^l A^{l-1}Q_l}{B^{7+k-s+l}}.                 \tag{3}
$$
The first term can be evaluated on the original compressed graph
at level $8+k-s$ by replacing $1/(A B^n)$ with
$n\int_0^\infty R^{n-1}\,dR/U^{n+1}$, $n=7+k-s$.
The others use the deleted graph at levels at most $7+k$.
For $k\ge2$ every level is lower than $8+k$.
This is a conditional integration identity. The grouping in (3)
must be kept until separate convergence is established.

## The second moment on 112

For the singleton edge 8 differentiate $A,B$ in its resistance
to obtain $p,q$ in (1) with $e=f=8$. From (2) and (3) the answer is
$$
 \frac{10}{21}\int \frac{P R^7 p\,dR}{U^9}
       -\frac5{84}\int\frac{Pq}{B^9}.                       \tag{4}
$$
In particular dropping the second term changes the answer. Both
integrals include the exterior projective integration.

For each of the two numerators the script checks strict cuts
before any star operation. For powers $\alpha_e$ including the
differential, every nonempty proper edge set $S$ must satisfy
$\sum_{e\in S}\alpha_e>9 h(S)$, with $h(S)$ its cycle rank.
One need only check bridgeless subsets since removing a bridge
preserves the cycle rank and subtracts a positive power.
Forests pass by positivity. This justifies separate integration
in (4) by the [sector criterion](README.md#the-smaller-level-and-exact-perimeter-division).

The interior uses 236,832 terms before the [two stars](z5_first.md)
at 0 and 4. Its 57,031 reduced terms give 14,212 angular rows.
The deleted-chain term uses 183,668 terms before eliminating
vertex 0. The remaining 81,622 terms reduce by two series
combinations to a four-spoke wheel. With exterior integration
included, the second integral before its factor in (4) equals
$$
 -\frac{31880483188867}{2815885629849600000}
 -\frac{657391747}{21727512576000}\zeta(3)
 +\frac{1387931}{30177100800}\zeta(5).
$$
Replay in a fresh directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B chain_boundary.py "$archive" \
  | cmp - chain_boundary.json
~~~
