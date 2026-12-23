# The rank-one calculation at a triangle of lines

Use the [rank-one frame](one-cubic.md) with $A=dz\wedge x\,dx$. Work in the formal neighbourhood of the cubic orbit
$$
     R_*=x^2/2+y_1y_2y_3,\qquad H=dz\wedge dR_* .
$$
The support is still $f=0$ and map rank one. The cubic directions are completed, without imposing support on them. Use signed count in all deviations from this orbit, followed by the pole filtration described below on the first nonlinear differential.

At relative ordinary degree fifteen and principal weight twenty, only **two** residual vector letters can survive these steps. The other possible count, six, is exhausted by an incoming rank of $1226$. For two vector letters there are at most $15710$ generators over the polynomial algebra in the product of the three smoothing coordinates on the indicated graded calculation. This bound counts generators before the remaining pole and nonlinear equations. It is neither a dimension bound on the full group nor an extension from the completion.

## Slice and linear homology

The rank-one frame and the reductions of the weight-zero second-jet directions use only the ranks $14,26$ of the low wedge maps. For the $dx$ potentials of degrees one and two, $d_yP\wedge d_y(y_1y_2y_3)=0$ forces $P$ independent of $y$ by comparing the three Euler derivatives $y_i\partial_iP$. The first derivatives of $y_1y_2y_3$ are independent. Thus the same low pairs and the three $z\partial_{y_i}$ shifts can be removed as in [the weighted calculation](one-cubic.md#coordinates-and-the-weighted-filtration).

The Levi group acts on the transverse cubic by change of $y$ and multiplication by $(\det B)^{-2}$ for the change $B$ of $y$. Its tangent at $y_1y_2y_3$ spans the product itself and the six monomials $y_i^2y_j$ with $i\ne j$. Its stabilizer is the determinant-one diagonal torus on $y$, extended by permutations acting also by their sign on $x$. Indeed a linear map preserving the three factors must permute their lines, and the equation on its determinant fixes the product of the three scales to one. Use the three smoothing coordinates $\lambda_i$ on the complementary pure cubes. The cubic after the shifts is
$$
 y_1y_2y_3+
 \sum_{i=1}^3(\lambda_i y_i^3+N_i z y_i^2+M_i z^2y_i).
$$
The sum runs over the three axes. These coordinates give a formal slice. In fact the seven complementary infinitesimal group directions and the three cubes give an invertible derivative on the ten cubic coefficients. Formal inversion and equivariance of the complement identify invariant coefficients along the orbit with stabilizer invariants on the slice. The tangential linear fields are omitted on relative cochains. Expressing remaining coordinates in the moving slice applies the compensating infinitesimal action when the cubic changes.

Here is the horizontal calculation at $R_*$. Write $s=y_1y_2y_3$. The horizontal derivatives of $R_*$ generate $(x,y_1y_2,y_1y_3,y_2y_3)$ of height three. Koszul division therefore applies through exterior degree two. This suffices for the [odd division argument](../quadratic/common.md#division), and gives the same reduction to pure potentials $dz\wedge dW$. In the quotient by derivatives along divergence-free horizontal fields eliminate positive powers of $x$ by the [horizontal Euler compensation](one-cubic.md#linear-calculation-at-the-weighted-form). In the three $y$ variables the curls act on $R_*$ by
$$
             y_k(y_j\partial_j-y_i\partial_i)g,
                  \qquad \{i,j,k\}=\{1,2,3\}.
$$
They remove every mixed monomial except powers of $s$. Powers of $s$ are nonzero multiples of powers of $R_*$ in the horizontal quotient. Indeed on a polynomial $g(x,s)$ the invariant part of a curl between $x$ and $y_i$ acts by
$$
                   x\partial_s(sg)-s\partial_xg .
$$
Here its potential is $y_i g$ and the overall sign is immaterial. These and the zero contributions from the $y$ curls exhaust the invariant relations, by averaging the curl potentials under the diagonal torus. At fixed $R_*$ the displayed expression is $-\partial_x((R_*-x^2/2)g)$. Its quotient in $\mathbb C[R_*,x]$ is free on $1$ over $\mathbb C[R_*]$, by reducing the highest $x$ power. In this quotient $x^2 s^{a-1}=s^a/a$ for $a\ge1$, so replacing one $s$ by $R_*$ gives a nonzero multiple.

The pure radial terms in the higher potentials are removed by the Hamiltonians $z^{k+1}R_*^m$. Their coefficient in (2) of [the weighted calculation](one-cubic.md#linear-calculation-at-the-weighted-form) is $3(k+1)/(6m+3)$ on $z^k R_*^m$. Terms independent of $y,x$ give zero forms. In contrast, the pure $y_i^b$ survive by evaluation on their axes at $x=0$, where all horizontal derivatives of $R_*$ vanish. The scalar coordinates therefore test
$$
                   z^{n-b}y_i^b,\qquad 1\le b\le n .
 \tag{1}
$$
For $n=1,2$ use the Laurent row on all nine coordinates. At $n=3$ take the cubic parameters above. Use ordinary higher polynomials at $n\ge4$.

For preserving vectors the $z,R_*$ part has polynomial Hamiltonian by the degree-one division. The radial calculation leaves just the vertical fields $Y_p=R_*^p\partial_z$, $p\ge0$. It remains to consider horizontal divergence-free vectors killing $R_*$. Their contractions $\beta$ with the horizontal volume are closed three-forms killed by $d_hR_*\wedge$, where $d_h$ is horizontal differentiation. For a nonzero diagonal torus weight choose a diagonal generator $L$ on which the weight is nonzero. Then $\beta$ is a nonzero constant multiple of $d_h\iota_L\beta$ by Cartan's identity. Since $d_hR_*\wedge\iota_L\beta=0$, degree-two division gives $\iota_L\beta=d_hR_*\wedge\alpha$. Thus $\beta$ is a wedge boundary.

At weight zero write the vector as $a\partial_x+\sum_i b_i y_i\partial_{y_i}$ with coefficients in $x,s,z$. The condition on $R_*$ implies $a=sg$, $\sum_i b_i=-xg$. Divergence gives
$$
                     s g_x-xg-xs g_s=0 .
$$
The lowest $s$ power gives $g=0$. The remaining diagonal coefficients have zero sum. In the exact three-forms $d_hR_*\wedge d_h\alpha$ the invariant one-forms have terms in $dx$ and $s\,d\log y_i$ with coefficients in $x,s,z$. The $dx$ terms make no contribution. The others give the two independent differences of diagonal fields with coefficients $(x\partial_s-\partial_x)(s g)$. This follows by expanding in $dx,ds,d\log y_i$, with $\sum_i s\,d\log y_i=ds$. These expressions are polynomial. The same highest-power reduction leaves one copy of each $R_*^m$ in either difference. The residual fields besides $Y_p$ are therefore
$$
   L_{m,k}(\ell)= R_*^m z^k
         \sum_{i=1}^3\ell_i y_i\partial_{y_i},\qquad
       \sum_{i=1}^3\ell_i=0,\quad m,k\ge0,\quad m+k>0 .
 \tag{2}
$$
The constant diagonal fields are precisely the omitted stabilizer algebra.

## First nonlinear action

Use the [signed filtration](one-cubic.md#coordinates-and-the-weighted-filtration) with the nine cubic parameters also counted as deviations. It is bounded below and complete at fixed weights. Only the cubic parameters have unbounded powers, since all other remaining scalar letters have positive effective cost after inversion of the low supports. On the linear homology just computed the next differential is the projected Lie action and bracket. The vertical fields commute, the fields (2) commute, and
$$
                [Y_p,L_{m,k}(\ell)]=kL_{m+p,k-1}(\ell)
 \tag{3}
$$
with a zero or omitted output discarded. On (1), $Y_0$ acts by $\partial_z$ and $L_{0,k}(\ell)$ by multiplying by $b\ell_i z^k$. The other actions vanish. For $L_{m,k}$ with $m>0$ the result contains $R_*^m y_i^b$, zero modulo the horizontal curls. The same holds for $Y_p$ with $p>0$ after the divergence correction in [the incoming calculation](one-cubic.md#removing-the-last-profile). More explicitly the induced potential for $W=z^a y_i^b$ is
$$
              \frac{2b+3}{6p+2b+3}R_*^p\partial_z W .
$$
All form inputs have the same $dz$ factor so their mutual bracket is zero.

These projections use the full low residues. At the base the displayed vectors preserve the normalized cubic and the form representatives have zero wedge with $H$. Their bracket action on the pure axes for $Y_0,L_{0,k}$ remains on the chosen scalar slice. The corrections for the other actions are ordinary adjoint boundaries. In particular the compensating $z$ component for $Y_p$ on a degree-one input can be linear when $p=1$. It then gives the omitted first-jet tangent variation and no scalar direction. In the reduced differential a linear frame compensation depending on two deviations acts on a further deviation only at the next order. The trace on the eliminated residues is zero since each retained vector has nonzero spatial weight and cannot act diagonally on any fixed homogeneous block. The remaining linear bracket into the stabilizer is removed by horizontality. These arguments concern the first nonlinear step and impose no truncation on the subsequent differential.

## The translation and the preserving pole equation

Let $f_i,r_i,t_i$ be the Laurent duals for the respective potential coordinates $y_i,y_i^2,zy_i$. They are differentiation variables on the simple Laurent line. Filter the first nonlinear action by Laurent excess minus exterior count, with smaller values first. The preserving term is exterior multiplication by the dual of $Y_0$ times
$$
                     \sum_{i=1}^3 (N_i r_i+2 M_i t_i).
 \tag{4}
$$
Indeed only the translation of the cubic can raise the total pole order. The multiplier is regular, so the translation dual remains and one divides by (4).

For the next equation keep exactly the terms preserving the excess itself. The action of $Y_0$ on the remaining letters does not enter here since the translation dual is full. In (3) take $p\ge1$. On ordinary terms of (1) keep $L_{0,k}$ only between degrees at least three. The only action on the low duals sends $f_i$ to $-\ell_i t_i$ with the $L_{0,1}$ ghost. In fact the potential $y_i$ changes $zy_i$ by $\ell_i y_i$, and multiplication by the low coordinate is minus differentiation in its dual in the Laurent pairing. The trace is zero. This action preserves (4). The full first nonlinear calculation can still have terms decreasing the pole excess. We use only the stated equation on this page.

## The weights

The shifts, $E,L$ and the simple pole contributions are as in the [exceptional cubic calculation](one-cubic.md#degrees-of-the-exceptional-complex). After the simple poles and the translation dual, the contributions already present are
$$
                        E=48-9,\qquad L=69+3/2 .
$$
For each remaining letter use the following two integers, denoted by $c,h$ in the table. Here $g$ counts exterior factors beyond the translation.
$$
 \begin{array}{c|rrr}
  & c&h&g\\\hline
  z^{n-b} y_i^b,\quad n\ge3 & n-3 & n-b &0\\
  \text{its Laurent dual},\quad n=1,2 &3-n&b-n&0\\
  Y_p,\quad p\ge1&3p-1&-1&1\\
  L_{m,k}&3m+k&k&1
 \end{array}
$$
Direct substitution gives $E=4c-5g$, $L-E=7g/2-7h$ on these letters. Write $C,K'$ for the two totals. The required $E=54,L=33$ imply
$$
                     4C-5g=15,\qquad 2K'=15+g .
$$
The only possibilities are $(C,K',g)=(5,8,1),(10,10,5)$. Nine exterior factors would already cost at least twenty, exceeding the available fifteen. Each further four would cost more than five. The preserving pole equation raises $g$ by one and preserves both other totals.

Use stabilizer invariants. The determinant of the nine low form directions gives a permutation sign since the three triples transform by the same permutation. Each of the three diagonal coordinate functionals on (2) transforms by permuting its axis, with the third equal to minus the first two added together. Vertical fields are fixed. For torus invariance count $b$ on the indicated axis of an ordinary slot and $-b$ on the Laurent dual. The three totals must agree. Before inserting the $\lambda_i$, call them $v_i$. The powers of $\lambda_i$ are therefore uniquely
$$
                    (\max_j v_j-v_i)/3
$$
when these are integers, up to a common nonnegative increment. Write $\Lambda=\lambda_1\lambda_2\lambda_3$. The preserving pole equation is linear over $\mathbb C[\Lambda]$. In the two pairs of weights every space is finite free over this algebra. Indeed $C$ bounds every letter except the cubic parameters, $K'$ then bounds $N_i,M_i$, and the torus rule fixes the remaining powers up to $\Lambda$. Relation (4) has no $\lambda_i$ and can be divided using its leading term $N_1r_1$. Taking the permutation summand preserves freeness.

## Ranks

Compute modulo $\Lambda$ first. In the [integer replay](triangle.cpp) a block records pole excess and, separately for each axis and each $b$, the number of ordinary inputs minus the number of Laurent duals at that $b$. These data are preserved by the equation and by (4). Retain one ordered triple of axis profiles and impose the sign-corrected transpositions in its stabilizer. This computes the permutation summand by coinvariants. The counts before permutation reduction are also recorded, with each block multiplied by its orbit size.

| Exterior factors including translation | Torus middle | After (4) | With permutations | Incoming rank | Outgoing rank | Deficit |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 8240 | 7852 | 1226 | 1226 | 0 | 0 |
| 2 | 674072 | 598489 | 98956 | 72581 | 10665 | 15710 |

The ranks are lower bounds by reduction modulo $1009$. The dimensions are unchanged in this characteristic. Relation (4) has unit leading coefficient, and the permutation projector is defined over the integers with six inverted. In each target, first pivot on the translation multiples and the transposition relations. The additional pivots of the differential give its rank on the quotient. The two products are checked before reduction. In the enumeration a ghost of cost above six or an ordinary potential of degree above eight cannot occur. For the first sector the incoming four ghosts already cost at least six, and three of them cost at least four. In the second sector the total budget is five. The generator expansions use integer arithmetic. Modular elimination reduces after each pivot product, bounded by $1009^2$.

For six exterior factors the outgoing space is zero, since six further ghosts after the translation cost at least eleven. Surjectivity modulo $\Lambda$ implies surjectivity before the quotient by induction on signed scalar length. Indeed the equation preserves this length, $\Lambda$ raises it by three, and the length is bounded below. For two exterior factors the quotient of the cohomology by $\Lambda$ injects into the cohomology computed modulo $\Lambda$ by the exact sequence of complexes. The same length argument gives the stated generator bound. These statements on homogeneous coefficients also apply grade by grade in the completion. Only the two-letter possibility remains on this filtered calculation.

Run the following commands in this directory.

```sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
c++ -std=c++20 -O3 triangle.cpp -o "$out/triangle"
"$out/triangle" | cmp - triangle.log
```
