# Uniqueness at the first distinct resonance

At each primitive distinct spectrum $(N-l,-N,l)$ with $N\ge3$, the entire torsion of the ordinary normal complex $\ker H$ at $R=2N-2$ is the [length-one line](cyclic-line.md) in exterior degree three. In particular only $h=2$ before $H$ can contribute at this index. The other indices $R<2N-2$ have [no spectral torsion](cyclic-cutoff.md).

Use the [charge filtration and notation](cyclic-cutoff.md#the-charge-filtration), with $d=N-2$. For $d=1,2$ the [finite ranks](cyclic-unique.log) on $\ker H$ give a loss of at most one, and only in the outgoing differential from degree two. The known line attains the loss. For $d\ge3$ we have $R=2d+2<3d$, so again only charges $q=0,1,2$ occur. Work on the special fibre of the full chain complex, with its boundary divided by $N$.

## The map from charge one

On the internal homology at charge one let $L$ be the dimension of the second half of [the two spaces](cyclic-cutoff.md#one-pair), consisting of the words with $f$. The first half maps to zero. For the second half the map to toric words has rank at least $L-2$.

Indeed the residual index is $d+2$. Project away words containing an index-one toric slot. As before, a leading output with a unique slot of index at least $d$ recovers its input. Otherwise there is a second such slot. Its index plus the exponent $n$ of $x$ in the input is at most $d+2$. There can be no third such slot. In addition to single factors $Z_j,U_j$ with $n+j=d+2$, the only possibilities are products of one factor of index $d$ and one of index two, with $n=0$. Their images retain the factor of index two in precisely those terms where it is unchanged, since $d\ge3$. In the projection keeping this index-two slot, use the four images at $(n,j)=(0,d)$ from the previous calculation, times $z_2$ or $u_2$. They are independent for each choice of the last factor, and their outputs are disjoint from the single-factor cases. This argument includes the terms of the intertwiner. When it differentiates the index-two factor the correction only retains an index-one slot there.

For the single factors take $n=0,1,2$ and $j=d+2-n$ in order. Use the four image formulas of [the one-pair calculation](cyclic-cutoff.md#one-pair). The following minors have the input order as printed, with $x^n$ understood.

* For $f Z_j$ take $z_d z_{d+2},z_{d+1}^2,z_{2d+1}z_1$. The determinant is $(d+3)(2d+3)(2d+5)$.
* For $fe U_j$ take the first two inputs and $u_d u_{d+2},u_{2d+1}u_1$. The determinant is $-(d+1)(d+2)^2(2d+3)/2$.
* For $f U_j$ followed by $fe Z_j$ take the first five inputs and $z_d u_{d+2},z_{d+1}u_{d+1},z_{d+2}u_d,z_{2d+1}u_1,u_{2d+1}z_1$. The determinant is $d(d+2)^2(d+3)(2d+3)^2(2d+5)/2$.

These give at least ten independent rows on the twelve inputs. We will also use that **no nonzero all-even image with three slots can be supported entirely on words containing $z_1$**. In this sector the projection discarding $z_1$ is injective on images. The inputs are $f x^n Z_j Z_s$ with $j,s\ge2$, and the only leading word with two high slots is $z_d^2z_2$, with just one possible input.

## The map from charge two

Use $A,B,E,F,G,H$ as code labels for $A_0,B_0,A_1,B_1,A_2,B_2$, and $C,D,I,J$ for $P^{2N},Q^{2N},P^{2N+1}Q,PQ^{2N+1}$, respectively. Code letters $R,S$ denote $H_1,H_2$. There are two residual index units to spend on shifts, toric slots and replacing a pair of like charges by a double charge. The complete lists are
$$
\begin{array}{l}
 AGBB,\ EEBB,\ AABH,\ AAFF,\ AEBF,\ AEBBR,\ AABFR,\ AABBS,\ AABBRR,\\
 CBF,\ DAE,\ IBB,\ JAA,\ CBBR,\ DAAR,\ CD .
\end{array}
$$
Include every exterior assignment and keep symmetric multiplicity. Let $I$ now denote the internal boundary matrix and $J$ the projection of the charge-one output onto the first half of its internal homology, at $x=y=a=u_1=0$. The projected fusions are $[A_i,B_j]$ with $i+j\le2$. The rows with fusion index $d+i+j$ absorb the respective nonzero factors $N+i+j$, since these indices are all greater than two. The [rational calculation](cyclic-unique.py) gives
$$
     \dim C_{q=2}=132,\qquad \operatorname{rank}I=62,\qquad
     \operatorname{rank}\binom I J=64,\qquad JI=0 .
$$
Thus the charge-two internal homology has dimension eight and the next differential on it has rank at least two. This lower bound does not require injectivity on the second half at charge one.

## Two further boundaries

Write $c_n=N+n$ as in the one-pair calculation. Start with an odd $A_0$ and three even inputs $A_0,B_1,B_1$. The internal boundary vanishes and the charge-one boundary is $2c_1 y z_{d+1}$. Add the charge-one chain
$$
        c_1 b z_1 z_{d+1}-\frac{c_1(d+2)}4 y^d b z_1^2 ,
$$
where $b$ is the odd flag of the $B$ slot. Its internal boundary is
$$
 -2c_1y z_{d+1}-c_1(d+2)y^{d+1}z_1+c_1(d+2)y^{d+1}z_1 .
$$
The total boundary therefore has only a charge-zero term
$$
       -c_1c_0 z_d z_1 z_{d+1}
                      +\frac{c_1(d+2)c_d}4 z_{2d}z_1^2 .          \tag{1}
$$
It is nonzero modulo the preceding image by the all-even three-slot test above. This proves that the differential lowering charge by two has positive rank.

The transposes of $H,\delta$ preserve the filtration and anticommute with the boundary. Their anticommutator is $2R$ on every page. The transpose of $H$ kills the all-even output (1), so applying the transpose of $\delta$ to the same calculation gives a second nonzero image of different exterior degree. The rank is at least two.

## Counting torsion

Let $D_0$ count the toric words. After the internal boundary the dimension is $D_0+2L+8$. The maps lowering charge by one have images in distinct charges. Subtracting twice their ranks and twice the last rank leaves at most
$$
                  D_0+2L+8-2\big((L-2)+2+2\big)=D_0+4 .
$$
Here $D_0$ is the generic total cohomology dimension. The [two projectors](resonances.md#positive-weights-and-the-plane-constant) give two isomorphic summands up to exterior shift on both fibres. Hence the excess dimension on $\ker H$ is at most two, allowing at most one nonunit nonzero elementary divisor across all differentials. The [explicit cocycle and primitive](cyclic-line.md) supply exactly one and its exponent is one.

Run `python3 -IB cyclic-unique.py | cmp - cyclic-unique.log` here. The three minor identities are polynomial identities of degree at most fifteen, verified at sixteen distinct integers. The same replay checks (1) there and the two small spectra modulo $1009$.
