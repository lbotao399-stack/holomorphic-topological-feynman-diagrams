# Order twelve on the invertible three-space pencils

At $T=21$ the global supported group has degree $33$ and principal weight $105$. Write $b_{n,w}$ for the relative plane cohomology dimension in degree $n$ and weight $w$, relative to the quadratic Hamiltonians. The image on the invertible pencils has dimension at most
$$
 22 + 2(b_{9,34}+b_{12,34})+b_{9,32}+b_{11,32}+b_{14,32}.       \tag{1}
$$
Here the 22 bounds all terms using the known weight-22 and weight-28 plane classes. Every possible normal coefficient is torsion over the spectral curve. The table gives upper bounds on its **total length** at the respective spectra before multiplying by the relative plane or frame factors. The ordering of the last three columns is by $N$ in the [spectral chart](resonances.md), with $N=2$ the full [collision chart](doubles.md).

| Index $R$ | Vector count $h$ | Plane weight | Pairs (frame degree, plane degree) | $N=2$ | $N=3$ | $N=4$ |
|---:|---:|---:|---|---:|---:|---:|
| 4 | 2 | 34 | $(0,12),(3,9)$ | 1 | 1 | 0 |
| 5 | 2 | 32 | $(0,14),(3,11),(5,9)$ | 1 | 0 | 0 |
| 7 | 2 | 28 | $(7,11)$ | 4 | 4 | 1 |
| 10 | 3 | 22 | $(14,9)$ | 6 | 6 | 1 |

For example, the [explicit line at $N=6$](cyclic-line.md) gives a nonzero open class at this order. The weight-30 normal calculation below excludes it from the image of every global class. No existence of a physical prefix or nonzero residual is asserted.

## Degree and frame choices

Apply [the normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight). The [generic vanishing](generic-fourteen.md) and [one-vector theorem](cyclic-leading.md#a-transverse-section-for-the-incoming-rank) leave only spectral torsion at
$$
           1\le R\le10,\qquad h\ge2,\qquad
           n=6+2R-a-h,\qquad w=2(21-R).
$$
Here $a$ is the frame degree, $h$ is taken before $H$ and the torsion is in degree $h+1$ of $\ker H$. At a distinct resonance the [uniform bound](cyclic-cutoff.md) requires $2N-2\le R$. In particular $N\le6$.

Keep the planar basic model at $b=0$ in the [ordinary comparison](generic.md#forgetting-the-plane-support-in-positive-index). The kernel test by $H$ applies there as well. Indeed the maps to the model forgetting basicity commute with the normal operators and induce injections, so $\delta[P]=0$ already before forgetting. In the basic model the basis of frame monomials on degrees $3,5,7,9$ has a single nonzero differential $d\eta_3=p_2$, the planar curvature polynomial. Filtering by frame degree thus bounds each cohomology dimension by the sum of the corresponding relative plane dimensions, with frame multiplicities. This includes possible absolute partners three degrees higher and counts each such pair only once. Tensoring with the normal cohomology is over the ground field and the frame and plane complex is independent of the spectral parameter.

At weights $40,36,34,32$ use the [vanishing through degree eight](../planar-chains.md). Allow all degrees at weight 38. At $30,28,26$ the same calculation leaves degrees $12,11$ and none respectively. At $24,22$ the [preceding plane ranks](../../further-twist/coherence/translations/area.md) leave only degree nine at 22. The only possible frame monomial in degree 14 has factors $5,9$. All other frame degrees in the table also have multiplicity one.

At $(R,h)=(10,2)$ the signed normal form count after $H_0$ is $21-20-1=0$ and the normal Taylor weight is $3R=30$. The [puncture](scalar-normal.md#the-puncture) is absent there and the ordinary degree is $33-a-n=9$. The [weight-30 vanishing](scalar-thirty.md) excludes this row for every linear matrix at once. For all remaining rows use the generic ranks of the map $h\to h+1$ on $\ker H$. A zero generic rank gives a zero matrix, hence no torsion. The [enumeration](twelve-pencil.log) lists the 28 remaining maps, allowing all still unknown relative degrees in the above ranges.

## Homogeneous maximal minors

Let $v$ be the local spectral parameter. At a distinct root take the linear term $\xi_{ij}\mapsto v(i-j)c_{ij}$, after the varying unit has been absorbed. At the repeated root take $v=u$ and the section $E_++vE_-$ of the invariant chart. For a word of nonlinear length $\ell$ in exterior degree $j$ use the grading
$$
  g=\ell-j\quad (N\ge3),\qquad
  g=\ell+q-j\quad (N=2),
$$
where $q$ at the repeated root is the highest charge, with a letter of label $(i,k)$ carrying charge $(k-i)/2$. Give $v$ weight $s=1$ at a distinct point and $s=2$ at the repeated root. In homogeneous bases the differential preserves degree. Thus an entry in column grade $g$ and row grade $g'$ is a constant times $v^{(g-g')/s}$, and is zero unless this exponent is a nonnegative integer.

The generic rank $b$ follows by the [toric recurrence](resonances.md#torsion-and-the-special-ranks). At $v=1$ select a nonzero $b$ by $b$ minor over the field of $251$ elements. Its determinant before specialization is a single monomial with valuation
$$
                 \frac{\sum_{\text{columns}}g-\sum_{\text{rows}}g'}s .      \tag{2}
$$
The unit pivot checks below give a lift of this minor in characteristic zero with exactly the same valuation. The total length of the torsion in the cokernel is the minimum valuation of all maximal minors, by diagonalization over the local parameter ring. It also equals the torsion length of cohomology in degree $h+1$, since the following image embeds in a free module. Hence (2) is an upper bound. Sorting by increasing source grade and decreasing target grade gives the small bounds used here. No optimality of a modular minor is required.

One can bound the individual grades with this same minor. At grade $G$, projection to the selected rows is injective on the saturated image, since the minor has full generic rank. Here the saturated image means the intersection of the target with the image after inverting $v$. Thus its dimension at $G$ is at most the number of selected rows with $g'\le G$ and $G-g'$ divisible by $s$. The actual image at $G$ has dimension at least the corresponding number of selected columns, by multiplying those columns by powers of $v$. The difference is an upper bound on torsion at $G$. Pairing columns with the rows where they pivot, a pair can contribute only at
$$
                 G=g',g'+s,\ldots,g-s .
$$
These are precisely the possible target grades in the log, listed with multiplicity. In particular, for $(R,h)=(7,2)$ they are $(1,3,3,3)$, $(0,1,1,2)$ and $(0)$ at $N=2,3,4$ respectively.

## Homogeneous sections at the repeated root

Write $E,F$ for the raising and lowering operators on cochains, with $[E,F]$ acting by twice the charge. For a highest vector $x$ of charge $q$ in $\ker H$ use the invariant section with leading term $x$,
$$
 x(v)=\sum_{i=0}^{q}\frac{(-v)^i F^{2i}x}
                   {\prod_{j=1}^{i}2j(2q-2j+1)} .
$$
This is killed by $E+vF$ by the elementary raising identity. These are free basis elements over the parameter ring by [the equivariant description](doubles.md#equivariant-coefficients-at-the-collision). The coordinate $v$ is the quadratic invariant even at a nonzero nilpotent.

Let $A$ be the bracket differential. Use $B_+,B_-,B_0$ for its additional linear operations, sending the even letter $\xi_{ij}$ to $(j+1)c_{i-1,j+1},(i+1)c_{i+1,j-1},(i-j)c_{ij}$ respectively and killing odd letters. Omit labels with negative exponents. Thus the total differential on the section is $A+B_++vB_-$. The bracket part commutes with $E,F$ and gives $(Ax)(v)$. The linear part couples a copy of $\operatorname{Sym}^{2q}$ to the adjoint representation. Its targets have highest charges $q+1,q,q-1$ by the binary tensor decomposition. The middle charge is absent because changing the charge by one changes its parity and the sections use only even lowering powers. This gives exactly
$$
 (B_++vB_-)x(v)=(B_+x)(v)+v\,y(v).
$$
For $q=0$ the second term is absent. For $q>0$ the charge-$q-1$ part of the coefficient of $v$ gives
$$
\begin{aligned}
 y&=B_-x-\frac{B_+F^2x}{2(2q-1)}
                       +\frac{F^2B_+x}{2(2q+1)}\\
  &=\frac{2q}{2q+1}B_-x+\frac{B_0Fx}{2q+1}
                       -\frac{B_+F^2x}{(2q-1)(2q+1)} .
\end{aligned}
$$
Here $[F,B_+]=B_0$ and $[F,B_0]=-2B_-$. The higher coefficients are forced by the equation with $E+vF$, since there are no other highest charges in the indicated tensor product and every later coefficient has lower charge. These formulas prove homogeneity and evaluate the **full** section, including the terms needed for exponents greater than one.

## Ranks and descent

The [Python generator](twelve-pencil.py) uses the [bracket](resonances.py) and [linear](doubles.py) matrices in coordinates on $\ker H$ obtained by keeping the first occupied exterior label. Each input is divided by the weight times the occupation of that label so the kept coordinate is one. The [elimination](twelve-pencil.cpp) checks full row rank of each raising map at nonnegative charge on the source and target separately, grouped by multiset of binary degrees. The free column positions on each kernel are therefore valid coordinates over the rationals localized at $251$. In these coordinates the evaluator checks the raising equation on every output and the degree of every nonzero entry. All denominators in the displayed formulas are units at this prime. The unsigned accumulators are checked either against their running bound or against the number of possible pivot additions, each at most $250^2$.

For the last two rows of the table the [maximal minors](twelve-pencil.log) give
$$
\begin{array}{c|r|rr|rr}
 (R,h)&N&\dim C_h&\dim C_{h+1}& b &\text{valuation}\\\hline
 (7,2)&2&1317&1165&792&4\\
      &3&1320&1232&815&4\\
      &4&206&130&102&1\\
 (10,3)&2&30059&19425&14023&6\\
      &3&21084&13396&9768&6\\
      &4&1796&746&629&1
\end{array}
$$
The $R=4,5$ terms use precisely the [known](doubles.md#the-remaining-ranks) [simple divisors](eleven-pencil.md#local-elementary-divisors). The other 19 maximal minors are units. The two rank-one planar classes therefore contribute at most $4+4+1+6+6+1=22$ dimensions altogether.

For gluing apply [ordered interpolation](resonances.md#gluing-on-the-ordered-curve) and [descent at the collision](doubles.md#descent-across-the-double-root) in the preceding total degree 32. Index zero has plane degree at most five. At positive indices the two translations bound $R\le22$ in that degree, the nonlinear length is bounded by $2R$, and changes of diagonal representative act by units on the successive quotients. The finite chart modules thus admit the same interpolation of pole parts and sufficiently many higher jets. The surjective difference maps give injection in degree 33. At each of $N=2,3,4$ there is a single spectrum up to scale and permutation. Finite trace descent gives (1).

Run `python3 -IB twelve-pencil.py | cmp - twelve-pencil.log` here for the normal minors, in addition to the weight-30 calculation.
