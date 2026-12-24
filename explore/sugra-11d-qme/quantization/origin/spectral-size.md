# Uniform upper bounds on the normal index and the distinct spectra

At order $k\ge7$ consider a global [supported obstruction](README.md) of degree $T+12$ and weight $5T$, with $T=2k-3$. Use the [invertible three-space pencils](generic.md). Let $F(m)$ be the minimum total weight of $m$ distinct positive planar Hamiltonian monomials, with $F(m)=0$ for $m\le0$. Thus $F$ sums the first $m$ entries of the list in which weight $d\ge1$ occurs $d+3$ times.

At a distinct primitive spectrum $(N-l,-N,l)$, $N\ge3$, consider the part of the image that vanishes on the nonresonant open. A nonzero test of normal index $R$ with $h$ nonlinear vector inputs before applying $H$ requires
$$
 \begin{gathered}
 e=R-(2N-2)\ge0,\qquad e\le k-2N,\qquad h\le e+2,\\
                 F(4N+e-25)+2e\le4(k-N)+1 .                    \tag{1}
 \end{gathered}
$$
In particular, if the nonresonant restriction vanishes, so does the restriction on the open enlarged by **all** distinct spectra for which $F(4N-25)>4(k-N)+1$ or $2N>k$. These bounds keep the spectral parameter and include gluing. There is also a bound on $R$ itself on every chart, including collisions, without assuming generic vanishing.

| $k$ | Upper bound on $R$, all charts | Upper bound on $R$, diagonal test | Upper bound on $N$ in (1) | [Earlier bound](cyclic-cutoff.md) |
|---:|---:|---:|---:|---:|
| 22 | 20 | 20 | 10 | 11 |
| 30 | 27 | 25 | 12 | 15 |
| 40 | 31 | 29 | 13 | 20 |
| 100 | 49 | 44 | 21 | 50 |
| 1000 | 179 | 158 | 76 | 500 |
| 10000 | 751 | 658 | 321 | 5000 |

These are necessary conditions. At orders 13, 14 and 16 the known plane ranks also remove respectively **every distinct spectrum with $N\ge6,7,8$** on the respective enlarged opens. The spectra below these cutoffs and the double roots require other tests.

## Exterior degree at a distinct resonance

The [normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight) gives $R\le k-2$. The [charge filtration](cyclic-cutoff.md) excludes $R<2N-2$. At equality the [first torsion line](cyclic-unique.md) requires $h=2$. Assume $e\ge1$ and put $d=N-2$, so $R=2d+2+e$. We prove that the ordinary normal complex has no excess homology at the special point in exterior degrees
$$
                                  j\ge e+4.                     \tag{2}
$$
Take the full charge-zero complex first, with odd vector and even form slots. Use chains at the special point, filtered by total positive charge $q$. A slot $P^iQ^b$ of nonzero charge $c=(i-b)/N$ costs
$$
              \frac{i+b-2}{2}=\frac{d|c|}{2}+|c|-1+\min(i,b)
$$
in index units. After subtracting $qd$ from $R$ only $P^N,Q^N$ have zero remaining cost. Each can occur at most once as an odd slot. Every toric slot $(PQ)^{s+1}$ costs $s\ge1$.

For $q\ge2$ the exterior degree is at most $2+R-qd\le4+e$. Equality requires $q=2$, odd $P^N,Q^N$ and all other odd slots of remaining cost one. With one charge of each sign left, the only possibilities for these further slots are $P^{N+1}Q$, $PQ^{N+1}$ and $(PQ)^2$. Thus equality in (2) requires $e=1$ and all five labels, each odd. There is no room for an additional even slot. The bracket of $P^N$ and $P^{N+1}Q$ is $NP^{2N}$ and gives a unique nonzero term in the internal boundary. Consequently after internal homology no $q\ge2$ term survives in (2).

At $q=1$ use [the two parts of the internal homology](cyclic-cutoff.md#one-pair). They are
$$
 \mathbb C[z_1] L,\qquad f\,\mathbb C[x] L,\qquad
 L=\mathbb C[Z_s:s\ge2]\otimes\Lambda(U_s:s\ge2)\otimes\Lambda(a+b).
$$
Here $f=a$ and $a,b$ are the odd flags of the two charged slots. The variables $z_1,x$ have residual index one, $Z_s,U_s$ have index $s$, and the flags have index zero. The internal calculation and the map to $q=0$ there use no bound on the residual index. The first part maps to zero. The map on the second part is injective in every degree (2).

Indeed, in a word $f x^t$ times a basis monomial of $L$, at least $j-2$ toric slots are odd. If any toric index were at least $d$, the residual index would be at least
$$
                   d+2(j-3)>d+2+e=R-d .
$$
Thus all toric indices are below $d$. For $d\le2$ there is no such word. For $d\ge3$ project the output away from toric index one. The surviving term has exactly one slot of index $d+t$, with nonzero factor $N+t$. It is even for $f$ alone and odd for $f(a+b)$. The other factors are the unshifted toric slots. This recovers the input.

Let $A_j$ count the first part in degree $j$ at this residual index. The second part in that degree has dimension $A_{j-1}$ by replacing $z_1$ by $x$ and inserting $f$. Let $D_j$ count the degree-$j$ toric words at index $R$. In (2) the total dimension after internal homology is $D_j+A_j+A_{j-1}$. The next outgoing and incoming ranks are at least $A_{j-1}$ and $A_j$ by injectivity in degrees $j,j+1$. This leaves at most $D_j$, exactly the generic dimension. Specialization of a finite free complex can only increase homology dimensions, so equality holds. Both adjacent ranks retain their generic values, also on the direct summand $\ker H$ by the [two projectors](resonances.md#positive-weights-and-the-plane-constant). This excludes torsion of every length in (2). The detecting degree $j=h+1$ therefore satisfies $h\le e+2$.

## A planar boundary near the minimum weight

For the positive Hamiltonian algebra take $m\ge1$ exterior slots of total weight $W$. A nonzero chain cycle requires
$$
                              W+1\ge F(m+1).                     \tag{3}
$$
To prove this, suppose $W+1<F(m+1)$ and take an exterior monomial in the cycle with a slot $B$ of largest weight $b$ anywhere in its support. For two distinct unoccupied monomials of weights $t_1,t_2$, replacing $B$ by both gives $m+1$ distinct monomials. Hence
$$
                  W-b+t_1+t_2\ge F(m+1),\qquad t_1+t_2\ge b+2.
$$
At most one of the four cubics is missing. At most one cubic has zero bracket with $B$, by the determinant of the pair of exponent vectors. Choose an occupied cubic with nonzero bracket and fuse it with $B$. The output monomial in this slot has weight $b+1$. Any other input in the cycle contributing to this row must create that slot by fusion, since no input has that weight. The spectators are therefore fixed. If the fusing pair contains either of the two removed labels, equality of the output exponents forces the other label as well. Otherwise both are unoccupied, impossible since their weights must sum to $b+1$. The row has exactly one nonzero contribution, contradicting the cycle condition.

By the [two-translation calculation](../planar-chains.md#keeping-both-translations) a nonzero relative plane class in degree $n$ at positive weight $w$ needs a positive cycle at $m=n-2$, $W=w+2$. Indeed on chains the two-translation kernel is a subcomplex with the positive boundary. The linear invariants may be taken as a direct summand by reductivity. Thus
$$
                            F(n-1)\le w+3 .                      \tag{4}
$$
For $n\le2$ the inequality is automatic.

## Application to the chart and the global image

Use the [planar basic complex](twelve-pencil.md#degree-and-frame-choices) at plane constant zero before forgetting basicity. After filtration by frame degree a nonzero class requires a relative plane component. The frame degree $a$ is a subset sum of $3,5,7,9$, so $a\le24$. The necessary degrees on the global image are
$$
          n=6+2R-a-h,\qquad w=2(T-R)>0 .
$$
The normal factor is independent of the frame and plane differential. A class vanishing generically on this chart needs spectral torsion in a normal detecting component. By (2) and the first-line result at $e=0$,
$$
               n\ge4N+e-24,\qquad w=4(k-N)-2-2e .
$$
Substitution in (4) proves (1).

For the unconditional bound on the normal index, merge the planar list defining $F$ with the list of positive normal weights $i+b-2$ for the allowed monomials $P^iQ^b$ at the given spectrum. Let $G_N(m)$ sum the first $m$ entries of this merged list, again zero for nonpositive $m$. Use $G_0$ for the diagonal list, which adds one slot at each positive even weight. At $N=2$ use the full even-degree list, as in the [block chart](doubles.md). At general $N\ge2$ one adds the multiplicity
$$
     \#\{i:0\le i\le d+2,\ 2i\equiv d+2\pmod N\}
$$
at weight $d$. For even $N$ this is at most the multiplicity for $N=2$. For odd $N$ the charge has the parity of $d$ and magnitude at most $(d+2)/N$, so the multiplicity is bounded by that for $N=3$.

The normal test in degree $h+1$ requires that many distinct odd slots of total weight at most $2R$. Together with (4) this gives
$$
 G_N(2R-18)\le G_N(n+h)\le w+3+2R=4k-3 .                       \tag{5}
$$
For all charts one can take the minimum of $G_2,G_3$ on the left. The table uses (5) together with $R\le k-2$. In particular the bound grows at most as a constant times $k^{2/3}$. Indeed in any merged list there are at most $D(D+7)$ slots of weights at most $D$. If $m>0$ and $D$ is the smallest nonnegative integer with $D(D+7)\ge m/2$, then at least half the first $m$ slots have weight at least $D$, giving $G_N(m)\ge mD/2$.

## Three finite extensions

At the following orders the [generic calculation](generic-fourteen.md) and its [extension through seventeen](generic-seventeen.md) already remove the nonresonant open. The earlier cutoff leaves $N\le\lfloor k/2\rfloor$. At the largest allowed $N$ the full list is

| $k$ | $N$ | $R$ | $w$ | Exclusion |
|---:|---:|---:|---:|---|
| 13 | 6 | 10 | 26 | [Zero in all plane degrees](../planar-chains.md) |
| 13 | 6 | 11 | 24 | [Zero in all plane degrees](../../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation) |
| 14 | 7 | 12 | 26 | Zero in all plane degrees |
| 16 | 8 | 14 | 30 | Only relative degree twelve, requiring $a=20$ |

In the last row $e=0$, hence $h=2$. The degree $20$ is absent from the frame subset sums. These exclusions hold for every allowed numerator $l$. For all the open extensions above, the [ordered interpolation](cyclic-cutoff.md#the-ranks-and-the-supported-image) in the preceding degree $T+11$ applies unchanged. The added points are a subset of the same finite spectral cover, the index-zero plane degree is at most five, and the leading changes at positive index are units. The surjective differences and finite trace descent give vanishing on the union.

Run `python3 -IB spectral-size.py | cmp - spectral-size.log` here. The [checks](spectral-size.log) include the analytic bounds on small exterior spaces, direct normal ranks at selected indices, and the entries in both tables.
