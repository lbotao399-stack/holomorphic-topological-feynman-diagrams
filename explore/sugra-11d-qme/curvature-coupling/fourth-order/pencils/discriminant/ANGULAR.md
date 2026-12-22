# The angular support test at the discriminant weight

Use the [unmixed rank-two frame](../CROSSING.md) with all $l$ allowed, support in the three entries of $Q$ and the angular parameter $u=K_{1,0}$. Fix $h=2$, $M=9$ at principal weight $25$. The following two comparisons hold **before** computing the action differential on Koszul homology.

1. In degree seventeen every class after forgetting support in $u$ lifts to a supported class. In degree eighteen forgetting support in $u$ is injective.
2. In degree eighteen, on the complex with support in $Q$ alone, evaluation at zero angular coefficients is injective on Koszul homology.

In particular, for a zero-angular cochain in degree seventeen annihilated by all the angular insertions, one can test action closure of a supported lift at zero angular coefficients. The test still requires the full coefficient action, including translation transport. It does not remove the higher differentials.

## Coefficient weights

After the regular pairs are removed, use the Laurent row in $Q$ with its shift by three. First take no support condition in $u$, or localize by $u$. For the adapted coordinate weights $X=(1,1,0)$ and $Z=(0,1,2)$ on $(x,w,z)$, denote the total coefficient contribution by $(X_c,Z_c)$. Use $j$ translations and $2-j$ constant forms in the convention of [TRANSPORT](../TRANSPORT.md#the-relative-ideal). A translation contributes the weight of its coordinate, and a form contributes two minus the sum of its covector weights in each grading. The resulting entries are

| Letter | $X_c$ | $Z_c$ | $(3X_c+Z_c)/2$ minus translation count |
|---|---:|---:|---:|
| $dx\wedge dx$ | 0 | 2 | 1 |
| $dx\wedge dw$ | 0 | 1 | $1/2$ |
| $dw\wedge dw$ | 0 | 0 | 0 |
| $dz\wedge dx$ | 1 | 0 | $3/2$ |
| $dz\wedge dw$ | 1 | $-1$ | 1 |
| $\partial_x$ | 1 | 0 | $1/2$ |
| $\partial_w$ | 1 | 1 | 1 |
| $\partial_z$ | 0 | 2 | 0 |

Let $i$ count the four doublet ghosts and $r$ the total pole order in $Q$. Use the counts of [CROSSING](../CROSSING.md#weights-and-the-angular-variables), including the signed power of $u$ in $n_K$. Subtracting the coefficient weights from the targets $10,10$ gives

$$
 \sum p=M-10+n_H+n_K+X_c,\qquad
 r=n_B-\sum_{H,K}q+M-10-i/2+(X_c+Z_c)/2\ge3 .
$$

The vector count is

$$
 J=n_H+n_T+i=2M+d-33+2h+j.
$$

Indeed positive excess is $2M$ minus the positive vector count, while the required excess is $30-d-2h-j+3$ plus the frame count. The $u$ exponent cancels out of the first equation, so the other powers, including the two $l$ powers, are bounded. At fixed $n_K+n_T$ even the exponent of $u$ is determined once the remaining letters are chosen. The Koszul operator preserves this total. The comparisons below are degreewise in that count and preserve the common lower bound on powers required by localization, up to one division by $u$ for each homotopy step. The number of such steps is bounded independently of the count.

## A bound on affected exterior letters

Filter by ordinary potential count $n_B$ so the first differential uses just

$$
 \sum_{p+2q\ge1}K_{p,q}\,\iota_{z^p Q^{q+1}} .
$$

Let $c$ count the exterior Hamiltonians with $z$ exponent $p$, $w$ degree $2q+2$, $p+2q\ge1$. Let $b'$ count angular letters other than $u$. Sum the cost in $M$ plus $p$, adding $q-1$ for horizontal and angular letters. A potential contributes at least one even for the $l$ terms. A vertical letter contributes at least one and an affected vertical letter at least two. A horizontal or angular letter other than $u$ contributes $2p+3q-2\ge1$, and $u$ contributes zero. Hence

$$
 n_B+n_T+c+n_H+b'
 \le 2M-10+X_c+\sum_{H,K}q .
$$

Using $r\ge3$ gives

$$
 n_T+n_H+c+b'\le3M-23-i/2+(3X_c+Z_c)/2,\qquad
 c+b'\le15-d+i/2+(3X_c+Z_c)/2-j .
$$

The final two terms $(3X_c+Z_c)/2-j$ contribute at most three by the table. At $d=18$ we obtain $c\le2$. At $d=17$ the only way to have $c\ge3$ would require $i=4$ and both forms of type $dz\wedge dx$, hence $j=0$. But then $n_T\le J-i=6-4=2$. Thus $c\le2$ in both degrees.

## Consequences for support and evaluation

On inverting $u$, next filter by $b'$ so the first differential is $u\,\iota_{z Q}$. Its three exterior coordinates contract against the coefficients of $Q$. On the all-negative Laurent row the Koszul complex on these three coordinates has homology only with all three exterior factors. Indeed multiplication by each single variable on its negative powers is surjective with kernel the simple pole. Tensoring the three one-variable complexes proves the assertion. Since $c\le2$, degree seventeen vanishes on the localized complex. All auxiliary filtrations are bounded by the character estimates. The exact sequence of support in $u$ therefore gives surjectivity in degree seventeen and injectivity in degree eighteen in the first comparison.

Without inverting $u$, the kernel of evaluation on cycles has positive angular degree. At fixed multiplicity of each angular block including its affected exterior letters, the dual of the first differential wedges by the coefficient column of $Q^{q+1}$ while removing an angular factor. Away from the origin of the three normal variables every such column has a unit entry locally. Its exterior complex with the given multiplicity is exact except possibly in angular degree zero. Tensoring gives the same assertion for all blocks together. At the origin use the polynomial ring in the three normal variables. In exterior degrees $c=0,1,2$ at positive angular degree, the kernel modulo the preceding image is supported at the origin. Inductively the cokernel of the preceding map has a free resolution of length at most $c$, so has depth at least $3-c>0$. Its finite-length submodule must vanish. This is the [angular block argument](../CROSSING.md#weights-and-the-angular-variables), applied here with the two coefficient slots. Dualize in each homogeneous degree. Successively eliminating the lowest potential counts proves injectivity on homology in degree eighteen.

Finally, a cochain killed by all the insertions represents a Koszul cycle independent of the angular variables. Lift its class in degree seventeen by the first comparison. The action of the lift maps to its ordinary action after forgetting support. Evaluation of that action agrees with the zero-angular formula because the chosen lifts are tangent to zero angular coefficients. If this latter action vanishes, the two injections in degree eighteen show that the supported action vanishes on Koszul homology. No converse about lifting a solution from a further coefficient quotient is used.
