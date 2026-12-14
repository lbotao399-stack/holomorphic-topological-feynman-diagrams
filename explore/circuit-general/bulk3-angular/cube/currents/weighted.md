# The mixed dipole correction on cube 298

Use $K,F,D$ and the orientation of the [original first readings](../../cube_first.md).
Write $\rho=Y_{10,11}(10,11)$, where the edge precedes the injection
pair. For integers $i,j\ge0$ define a normalized bracket by
$$
 [W]_{ij}=\frac{(8)_{i+j}}{(3)_i(5)_j}\,
 \langle \rho^i(1-\rho)^j W\rangle,\qquad
 (a)_i=\prod_{k=0}^{i-1}(a+k).
$$
This normalization preserves $K$. The last scalar needed by the
[weighted first tensor](README.md) is
$$
 [Y_{57}(9,11)]_{ij}
 =F+\frac{3j-5i}{630(8+i+j)}(15K-2F-4T).                 \tag{1}
$$
Below we reduce $T$ to 600,089 absolutely convergent level-eight
scalar integrals. Its evaluation into period coefficients remains open.
At $i=3r,j=5r$ it drops out, as also follows from the
[dipole moment identity](../../dipole_words.md).

## Conditional powers

Use compressed resistances $t_e$ in the [cube order](../../cube_lift.py).
Let $U$ be the determinant of the grounded dual Laplacian $L$
with conductances $t_e$. For an oriented difference $X=x_a-x_b$
write $\epsilon_X=e_a-e_b$ in the grounded basis, taking the ground
vector to be zero. Set $S_{XY}=\epsilon_X^t L^{-1}\epsilon_Y$,
and $R_e=\partial_{t_e}\log U$.
For this calculation put
$$
 A=x_4-x_5,\qquad C=x_5-x_3,\qquad B=x_5-x_2,\qquad
 \delta=t_{11} R_{11}.
$$
Use $s_l$ for the fraction of the total resistance of its own chain
carried by original label $l$. The chain at compressed 11 has
ordered labels $(13,15,14)$. The [chain law](../../chain_omissions.md)
gives $1-\rho=s_{15}\delta$. Each original numerator monomial has
powers $\beta_l-1$ with $(\beta_{13},\beta_{15},\beta_{14})=(1,5,1)$,
by the dipole factor in that law. The chain fractions have these
Dirichlet parameters independently of the compressed resistances.
In each such monomial $\delta$ has beta parameters $(7,1)$ at fixed
exterior, by changing variable in $t_{11}^6\,dt_{11}/U^8$.

Put $V=t_{10} S_{CC}+s_{12}t_8 S_{BC}$. By the three tree identities
in the [first calculation](../../cube_first.md#local-transfer-for-the-other-column),
$$
 Y_{57}(9,11)
 =1-V+\tfrac12 s_{14} t_{11}(R_9-R_{10}-R_{11}).
$$
Indeed $2S_{BC}=R_8+R_{10}-R_4$.
The $R_9-R_{10}$ contribution cancels by reflection also after
multiplication by $1-\rho$, since $\delta$ is reflection invariant
and the extra conditional factor from $s_{15}$ is constant.
Keep the difference together. It is bounded after multiplication by
$t_{11}$ by the tree formula. Using
$\mathbb E s_{14}=1/7$, $\mathbb E s_{15}=5/7$,
$\mathbb E s_{14}s_{15}=5/56$, $\mathbb E\delta=7/8$,
$\mathbb E\delta^2=7/9$, we obtain
$$
 \langle V\rangle=\tfrac{15}{16}K-F,\qquad
 M:=\langle(1-\rho)Y_{57}(9,11)\rangle
 =\tfrac{85}{144}K-\tfrac57\langle\delta V\rangle.           \tag{2}
$$

## Removing the extra inverse

At fixed resistances use the normalized Gaussian on the grounded
16-dimensional positions with exponent
$-\sum_e t_e d_e$, where $d_{ab}=|x_a-x_b|^2$ and $d_e$ denotes
this distance squared on the dual pair for edge $e$.
The covariance per coordinate of $X,Y$ is $S_{XY}/2$.
For $j=2,3$ put $B_j=x_5-x_j$. Gaussian pairings give
$$
\begin{aligned}
 \mathbb E[d_{45}(B_j\cdot C)]
 &=64R_{11}S_{B_jC}+8S_{AB_j}S_{AC},\\
 \mathbb E[(A\cdot B_j)(A\cdot C)]
 &=4R_{11}S_{B_jC}+68S_{AB_j}S_{AC}.
\end{aligned}
$$
Seventeen times the first minus twice the second gives
$1080R_{11}S_{B_jC}$. Multiply by $t_{11}$ and by
$s_{12}t_8$ for $j=2$, $t_{10}$ for $j=3$. Use a common Schwinger
scale at edge 0. In the first expectation the $t_{11}$ integration
turns $t_{11}d_{45}$ into 7. For the second, differentiating the
Gaussian times $A\cdot C$ at $x_4$ along $B_j$ gives
$$
 2t_{11}\mathbb E[(A\cdot B_j)(A\cdot C)]
 =\mathbb E[B_j\cdot C]
 -2\sum_{l=0,1,3} t_{4l}
    \mathbb E[(A\cdot C)((x_4-x_l)\cdot B_j)],
$$
where $t_{4l}$ uses the dual pair as subscript.
Since $\mathbb E[B_j\cdot C]=8S_{B_jC}$, the surviving coefficient
is $8(17\cdot7-1)=944$.

Write $a$ for the twelve chain sums of the $\beta_l$,
$b$ for the sum at $a$ of the original coefficients times
$\prod_l\Gamma(\beta_l)$, and $c$ for the same sum with multiplier
$\beta_{12}$. Retain $c$ even if $b=0$.
Let $I(p;N)$ be the [dual integral](../../cube_lift.md#elimination-in-the-dual-octahedron)
with numerator $N$ and powers $p$ on squared distances.
Use $I(p)$ for $N=1$, and let $e_{ab}$ increase the exponent on
dual pair $ab$ by one. The six-coordinate array of pairs for $a$
has zeros off the twelve dual edges. The calculation gives
$$
\begin{aligned}
 1080\langle\delta V\rangle &=944\langle V\rangle+2T,\\
 T&=\frac{1}{4\Gamma(8)}\sum_a\sum_{l=0,1,3}\sum_{j=2,3}
 a_{4l} w_j\,I(a+e_{4l}+e_{5j};N_{lj}),\\
 w_2&=c,\qquad w_3=b a_{53},\\
 N_{lj}&=(d_{43}-d_{45}-d_{53})
          (d_{4j}+d_{l5}-d_{45}-d_{lj}).
\end{aligned}                                                     \tag{3}
$$
Here $a_{4l},a_{53}$ use dual pairs too. The factor four is from
the two polarizations, and $w_2$ uses the mean $\beta_{12}/a_{52}$.
For example $l=1,j=3$ requires the numerator distance $d_{13}$,
even though 13 is absent from the dual graph.

Before expanding, bound the two inner products by products of
lengths. After radial and resistance integrations the two-factor
bound has shifts $(e_{5j}-e_{53})/2$. The insertion
$t_{11}d_{45}$ only multiplies this bound by 7. The four-factor
bound in (3) adds $(e_{4l}-e_{45})/2$.
The [replay](weighted.py) checks strict convergence for all
106,251 and 318,753 respective bounds. It completes the powers
by an infinity vertex 6 with each vertex sum 16. Every pair has
power below 8 and every triple has internal sum below 16.
Complementation gives all other strict cuts. This also justifies
the Gaussian exchanges before expanding the numerators.

Substituting (3) into (2) gives $M=5K/1008+118F/189-T/756$.
The first reading at fixed $1-\rho$ averages to an affine function
under the [chain law](../../chain_omissions.md).
The variance of $1-\rho$ is $5/192$, and its change of mean under
the normalized weight is $(3j-5i)/(8(8+i+j))$. Thus (1) follows
by multiplying this change by $(M-5F/8)/(5/192)$.

## Resolving the critical differences

Set $x_0=0$, $x_2$ a unit vector and vertex 6 at infinity.
Use the common cutoff of all finite positions in a ball about
$x_2/2$ of radius $R$ with mutual distances at least $1/R$.
The substitutions $(1\,3)$ and $(0\,2)(4\,5)$ preserve it, using
the reflection $x\mapsto x_2-x$ in the second substitution.
Collect all 3,665,634 shifts in (3) before removing the cutoff.
Of 607,865 classes, 521,011 are nonzero and strict, and 73,323
are nonzero with one critical exponent $p_{16}=8$ or $p_{36}=8$.
Move that exponent to 36. Group by the unchanged powers between
vertices $0,1,2,4,5$, again allowing $(0\,2)(4\,5)$.
In all 1,588 groups the coefficient sum vanishes.

The five powers incident to 3 at finite points sum to eight.
Within each group join adjacent power lists $p-e_{3h},p-e_{3k}$.
The replay checks connectivity and writes the sum as differences
on a spanning tree by adding child coefficients into parents.
For each of the 59,026 nonzero differences,
$$
\begin{aligned}
 7\big(I(p-e_{3h})-I(p-e_{3k})\big)
 =\sum_j p_{3j}\big(&I(p+e_{3j}-e_{3k}-e_{hj})\\
                   &-I(p+e_{3j}-e_{3h}-e_{kj})\big),
\end{aligned}                                                     \tag{4}
$$
where $j$ runs over the five neighbours and terms containing
$d_{jj}$ vanish. The left side always denotes a joint difference.
Its numerator has absolute value bounded by
$\sqrt{d_{hk}}(\sqrt{d_{3h}}+\sqrt{d_{3k}})$.
Both resulting half-power bounds and all nonzero collected terms
on the right have strict cuts.

To prove (4), translate $x_h$ to zero and write $x=x_3-x_h$,
$y=x_k-x_h$, $W=2x\cdot y-|y|^2$. Use the vector field
$Z=|x|^2y-Wx$ in the $x$ integral with finite powers $p$.
Then $\operatorname{div}Z=-16W$, and
$$
 2Z\cdot(x_3-x_j)=d_{3h}d_{kj}-d_{3k}d_{hj}-W d_{3j}.
$$
The sum of the five powers is nine, giving $16-9=7$.
At each finite collision $p_{3j}\le7$, so the flux is bounded
by a constant times the radius to at least the first power.
At infinity the bound is a constant times $R^{15+2-18}=R^{-1}$.
This proves (4) at fixed distinct neighbours. The strict bounds
then permit integration over all remaining vertices.

Finally multiply the strict terms by seven, add (4) with signs
and collect again. In [the receipt](weighted.json), the common
denominator is $28\Gamma(8)=141120$. Each optional archive line
lists 21 completed integer powers in lexicographic order of pairs
on $0,\ldots,6$, then the signed numerator. Sum these numerators
times $I$ and divide by that denominator to obtain $T$.
The 178,027 rows with a positive power on 46 or 56 prevent direct
use of the same two-heavy-face reduction on the whole sum.

Run from this directory with

    python3 -B weighted.py --archive /tmp/mixed.gz | cmp - weighted.json
