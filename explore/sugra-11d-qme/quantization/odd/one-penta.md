# Excluding the fourth-degree row by exact evaluation

In the [three-length projection](one-image.md), the fourth-degree row is zero after imposing the positive vector equation. Consequently
$$
 \begin{aligned}
  \dim\operatorname{im}\big(H^{15}(X)\to H_{\rm low}^{15}(S)\big)
             &\le 21+21+4=46,\\
                       1516-46&=1470 .
 \end{aligned}
$$
The second number bounds from below the directions in the [overlap test](one-overlap.md) inaccessible by restriction from the essential-cubic open. The three no-fourth-test rows can still have higher equations.

## The two required ranks

Use the [fourth-degree equation](one-traces.md#the-fourth-degree-equation). A surviving class is determined by $h=\partial_{Q_0}F$ and $p=F(z^4)$, with
$$
             \Phi_Q(h)(g)+5u p=b u\,\partial_{Q_0}p_{\rm rad},
             \qquad \partial_{Q_0}p=h(z^4).
 \tag{1}
$$
In particular $h(ZQ)=0$ whenever the homogeneous quadratic vector $Z$ satisfies $Zz=0$ and $\operatorname{div}Z=0$. The candidate space for $h$ is the shear-invariant, $SL(Y)$-invariant summand of $B'_{10,4}\otimes\operatorname{Sym}^4W$ at weight five. Its dimension is [the full fourth-power count](one-image.md#one-fourth-degree-test) $194-9=185$, before the pure projection. Here we test it directly instead of bounding it by two traces.

The [replay](one-penta.cpp) gives rank $185$ for the evaluations of $h(ZQ)$ modulo the traces of $Z$. Thus $h=0$. Now $5p=b\partial_{Q_0}p_{\rm rad}$ and $\partial_{Q_0}p=0$. A separate evaluation gives $\partial_{Q_0}^2p_{\rm rad}\ne0$, so $p=0$ too. The determination by $(h,p)$ then proves the claim.

## Test columns

The four-dimensional space of linear polynomials is $W^*$. Use the full cubic $Q$ and a quadratic dual $R$ obeying the four apolarity equations and $R(z,z)=0$. For the columns take ten copies of $Q$, four copies of $R$, one quartic input $P$ and two copies of the marked linear form $z$. The following prescription gives a functional on $P$.

1. Place four of the thirty cubic slots in one determinant. Place eighteen more in six ordered triples, each completed to a determinant by an external slot. The first four external slots belong to $P$, and the last two are the two copies of $z$. Place the last eight cubic slots in four pairs evaluated by $R$.
2. Contract each determinant with a fixed volume tensor. All inputs are symmetric in their own slots. The result is a relative invariant of determinant weight seven on the four-variable coefficient tests. At fixed $z$ the two marked slots reduce the $z$ weight to five and leave the shears and $SL(Y)$ acting trivially. Thus each column belongs to the candidate space, after passing to the incidence quotient.
3. The replay selects $220$ such assignments by the recorded integer generator. Repeated cubic indices in one determinant are discarded. Repeated indices within one pair are also discarded, since apolarity kills them. There is no spanning assumption on the selected assignments.

We are free to vary $z$ in evaluating these columns. A change of basis taking the fixed marked form to the varying one is invertible, changes each functional by the same determinant character, and transports the two conditions on $Z$ together. Consequently a linear combination satisfying the required identity at fixed $z$ satisfies it at all the test points.

## Pentahedral evaluation

Write $l_0,\ldots,l_3$ for four coordinate forms and $l_4=-l_0-l_1-l_2-l_3$. Use
$$
         Q=\sum_{\substack{i=0,\ldots,4\\\text{pentahedral forms}}} q_i l_i^3,\qquad
         z=z_0l_0+z_1l_1+z_2l_2+z_3l_3,\qquad z_4=0,\qquad
         R_{ij}=R(l_i,l_j) .
$$
The five labels index the summands, with the last form dependent. Choose $q_i\ne0$ and impose
$$
    q_i R_{ii}=1,\qquad \sum_{\substack{j=0,\ldots,4\\\text{pentahedral forms}}} R_{ij}=0,\qquad R(z,z)=0 .
$$
The first equation gives the contraction $\sum_{\substack{i=0,\ldots,4\\\text{pentahedral forms}}} q_i R_{ii}l_i=\sum_{\substack{i=0,\ldots,4\\\text{pentahedral forms}}} l_i=0$. On the first four forms fix the diagonal and four of the six off-diagonal entries. The equations for $R_{44}$ and $R(z,z)$ determine $R_{01},R_{02}$ because $z_0(z_1-z_2)\ne0$. All the conditions are checked at each point. The integer choices lift to rational parameters by these formulas, with the same unit denominators at the chosen prime.

Expand each cubic slot group by choosing one of its five summands. Four distinct summands in the first determinant leave $5!$ choices, equivalently fixing them to $0,1,2,3$ and permuting all five colours. For each of the remaining six cubic copies sum over all five colours. The determinant with a final linear form $w$ is
$$
        \det(l_r,l_s,l_t,w)
          =\operatorname{sgn}(r,s,t,i,j)(w_i-w_j)
$$
for distinct $r,s,t$ and complementary $i<j$, with $w_4=0$. The replay compares this rule with direct determinants on all five forms and on $z$. The four factors involving $P=w^4$ can be grouped into $\binom{13}{4}=715$ unordered products of four such differences.

For a product $d_1(w)\cdots d_4(w)$ the value on $l_i l_j l_m^2$ is
$$
        \frac1{12}\sum_{\substack{r,s\in\{1,2,3,4\},\ r\ne s\\\text{ordered factor positions}}}
                d_r(l_i)d_s(l_j)\prod_{t\notin\{r,s\}}d_t(l_m),
$$
where $r,s,t$ label the four factors. With $\partial_k$ the derivative in the coordinate $l_k$ for $0\le k<4$, the coefficient $\partial_k l_m$ is one for $m=k$, minus one for $m=4$, and zero otherwise. Hence
$$
          (l_i l_j\partial_k)Q
            =3\sum_{\substack{m=0,\ldots,4\\\text{pentahedral forms}}} q_m(\partial_k l_m)l_i l_j l_m^2.
$$
Thus the integer polarization in the replay evaluates four times the desired value on each of the forty vectors $l_i l_j\partial_k$.

At each of twelve points first enter the fourteen independent columns testing the ten coefficients of $Zz$ and the four of $\operatorname{div}Z$. The resulting quotient imposes precisely the condition from (1) at $u=0$. The rank rises from $168$ to $353$ after the determinant columns. All reductions are modulo the stated primes, hence the gain $185$ is a characteristic-zero lower bound. The trace dimension is exactly $168$ also in characteristic zero by surjectivity of the [two-trace map](one-traces.md#two-traces). The [two-prime output](one-penta.log) reproduces the gain in each characteristic.

## The last scalar

For the radial invariant contract twelve copies of the full cubic with seven determinants and four quadratic duals. The slot groups, now indexed by the twelve cubic copies starting from zero, are
$$
 \begin{aligned}
 &(0,1,2,3),\ (4,5,1,6),\ (4,7,8,1),\ (9,8,10,5),\\
 &(3,4,2,8),\ (6,7,11,5),\ (2,10,11,7),\\
 &(9,3),\ (0,11),\ (10,6),\ (9,0).
 \end{aligned}
$$
Each label occurs three times. This is a determinant-weight-seven scalar, so by the [one-dimensional multiplicity](one-image.md#one-quadratic-vector) it is a multiple of $p_{\rm rad}$ in the full quotient. At the first test point replace $Q$ by $Q+t z^3$. Apolarity is preserved because $R(z,z)=0$. Twice the coefficient of $t^2$ is computed by selecting exactly two of the twelve cubic copies for the sixth colour $z$, with the other copies expanded as before. It is $643$ modulo $1009$ and $633$ modulo $1013$ at the respective points. Thus this contraction and its required second derivative survive.

All determinant and pair factors in the summands are reduced as they are multiplied. The main coefficient sums have at most $5^6\,5!$ summands. The dot products are bounded by $715\cdot 5^6\,5!\cdot1013^2$ and the radial sum by $2\binom{12}2 5^{10}\cdot1013$, both within signed 64-bit range. The replay also runs with signed overflow trapping.

```sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for p in 1009 1013; do
    c++ -std=c++20 -O3 -ftrapv -DPENTA_PRIME=$p one-penta.cpp -o "$out/penta"
    "$out/penta"
done | cmp - one-penta.log
```
