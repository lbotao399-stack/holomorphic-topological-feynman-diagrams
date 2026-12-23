# The nonzero cube on the mixed orbit

Use the [mixed first jet](mixed-two.md) at $d\ne0$ with additional support
$I=J=0$. In the torus and shear slice $d=1,c=0$ this is support at $a=b=0$.
Include the same integrable normal equations as in that calculation. Write
$\mathcal R$ for relative cochains here and $\mathcal S$ for the scalar absolute
complex with just the degree-three transgression adjoined.

At degree $23$ and weight $55$ the following statements hold.

* The image of $H(\mathcal R)\to H(\mathcal S)$ is zero.
* The scalar projection of the [cone of equations](cone.md#the-complex-of-equations)
  is zero **if every column has the stated support**.
* For an absolute lift alone, only exterior count one needs to be tested.
  The absolute scalar count-five test is exact. The relative count-four
  test has upper bound $21$.

The [common lift at the mixed first jet](mixed-pair.md) does not itself supply the
additional support in the lower columns. The count-one test for an absolute
lift is kept separate.

## Coordinates and adjoint calculation

Write $q=((x^1)^2+(x^2)^2)/2$, $Z=zy+t^3$, $R=q+Z$ and
$F_*=dz\wedge dR$. Use spatial weights
$$
     (3,3,s,2,6-s)\quad\text{on }(x^1,x^2,y,t,z)
$$
with $s$ slightly below $2$. Subtract seven on form slots and $5-s$ per
ordinary degree. Record the value $e$ at $s=2$ and derivative $\delta$ at $2$.

Use the [moving frame and supported pairs](mixed-two.md#keeping-all-jets-and-the-three-passive-poles).
Here the two frame normalizations have invertible tangent block since
$Sd=0$, $Sc=3d$ and the torus weight of $d$ is $-14$. Instead of the two
remaining translations only the $t$ translation pairs, with the $t^2$ coefficient
of the potential by differentiation of $t^3$. Thus there are four translation
residues in all. The twenty-two quadratic-vector and five horizontal linear
pairs are unchanged. The remaining support has six coordinates
$$
 f,\ \alpha,\ \beta,\ a,\ b,\ \gamma,
$$
the potential coefficients of $t,y^2,yt,y^3,y^2t$ and the rotation curvature.
At the linear stage the last coordinate uses $dy\wedge dt$, whose wedge
with $F_*$ gives just the omitted rotation. The second and third jet normal
blocks and the horizontal gauge removal are the same as in the cited calculation.
All remaining regular forms have positive effective weight at $s=2$, hence
also just below $2$. For uniformity, from jet order four on the raw weight
is at least $(j+2)s$ in order $j$, and below that order only finitely many
slots occur. The six supported coordinates have strictly negative weights
for $s<2$ near $2$. Thus signed degree in deviations, counting poles negatively,
is bounded in each weight since only finitely many exterior slots have
nonpositive weight.

Use the adjoint complex at $F_*$. The four horizontal derivatives
$x^1,x^2,z,3t^2$ form a regular sequence. By the
[binary reduction](singular-transition.md#the-binary-gauge-action) and
[horizontal division](mixed-simple.md#exactness-on-vectors), a preserving
vector $X$ modulo the wedge image is determined by a Hamiltonian $G(z,R)$
modulo constants, with
$$
 Xz=G_R,\qquad XR=-G_z .
$$
It exists precisely if there is a polynomial $W(z,y,t)$ with
$$
 0=\partial_z G(z,Z)+\{Z,W\},\qquad
 \{Z,W\}=zW_t-3t^2W_y ,
$$
where the first derivative holds $y,t$ fixed. Invert $z$ and use $Z$ instead
of $y$. The last bracket is $z\partial_t|_{z,Z}W$. Therefore
$$
 W=-\frac{t}{z}G_z(z,Z)-\frac{t Z-t^4/4}{z^2}G_R(z,Z)+C(z,Z).
$$
At $y=0$ the powers of $t$ from $C$ are multiples of three. Writing
$G=\sum_{p\ge0}z^p G_p(R)$, the other terms at powers $-2,-1$ of $z$ are
$$
 -\tfrac34 t^4G'_0(t^3),\qquad
 -tG_1(t^3)-\tfrac34t^4G'_1(t^3).
$$
Hence $G_0$ is constant and $G_1=0$. Conversely all $G=z^pR^r$ with
$p\ge2,r\ge0$ give polynomial $W$. Their exterior letters are denoted by
$c_{j,k}$ with $j=p-2$ and $k=j+r$. In particular $c_{0,0}$ corresponds
to $-2\partial_y$.

The commuting tangent classes other than $\gamma$ are potentials modulo
$\partial_z G(z,Z)+\{Z,W\}$ for arbitrary polynomial $G,W$. They have basis
$$
 A_{i,m}=y^it^{3m}\ (i\ge2),\qquad B_{i,m}=y^it^{3m+1}\ (i\ge0),\qquad m\ge0.
$$
Indeed the bracket gives the reduction
$z y^it^l=3i y^{i-1}t^{l+3}/(l+1)$ and kills exactly the remaining
$t$ powers congruent to two modulo three. For the latter statement take
$W$ monomial and remove its positive $t$ powers by the reduction, whose
leading terms have distinct indices. The $t$-independent $W$ give the
remaining relations. The $p=0,1$ Hamiltonians remove $y t^{3m}$ and
$t^{3m}$ with nonzero coefficients, whereas all higher $p$ have zero
image modulo the bracket as proved above. In particular the five supported
potential coordinates are independent in linear homology. The regular
letters have $i+3m+\eta\ge4$, with $\eta=0$ for $A$ and $1$ for $B$.

The weights are
$$
\begin{array}{c|rr}
 & e&\delta\\\hline
 A_{i,m},B_{i,m}&2(i+3m+\eta-3)&i\\
 \gamma&-6&2\\
 c_{j,k}&4j+6(k-j)-5&-j
\end{array}
$$
Use these scalar variables after eliminating the remaining ordinary linear
pairs by their actual differentials. One can choose the first members in
a homogeneous splitting of the linear complex, fixing the six supported
coordinates as independent homology coordinates. The formal inverse exists
by its invertible linear part. At fixed pole order all substitutions on the
remaining regular coordinates terminate by the preceding weight bound.
The ordinary comparison follows by the signed degree filtration. For
supported pairs the product of residues is an inclusion by
[the pair contraction](../odd/rank-three.md#the-supported-pairs-and-the-curvature-term).
Consequently the differential on the six-pole row is induced by a derivation
extended by the quotient rule. Stability of $(a,b)$ under differentiation
is not needed.

Use the same deformed pair coordinates and curvature through $\epsilon^2$
as in [the two variations](../mixed-physical.md#eliminating-pairs-with-both-variations).
With rotation the only connected frame group, $Qe_3=-2\gamma^2$ and the
three [higher closed generators](mixed-two.md#the-absolute-obstruction)
split. Rotation curvature is closed. On the Laurent row multiplication by
$\gamma^2$ is onto as a cochain operator. Thus $\mathcal S$ is computed by
the inclusion $e_3\ker(\gamma^2)$, with exactly $\gamma^{-1},\gamma^{-2}$
allowed. The quotient complex by the relative terms in this summand is
$e_3\mathcal R$. These assertions hold also with the varied curvature,
by filtering in $\epsilon$.

## The exterior count

Let $D$ be ordinary degree, $5T$ principal weight and $H=0,3$ the extracted
frame degree. Four translation residues contribute twice their support
shift to the effective weight and the six unpaired supports give six further
shifts. Put $d'=D-H-14$. The remaining variables must have totals
$$
                   (e,\delta)=(7T-3d',d').
$$
For the [fourth-root character](mixed-sign.md), take $s=0$ modulo four.
The element $(-\mathrm i x^1,\mathrm i x^2,y,-t,-z)$ preserves the slice.
On $G=z^pR^r$ its phase is $(-1)^{p+r}$, which is $\mathrm i^{e-2\delta+1}$.
On commuting letters it is $\mathrm i^{e-2\delta}$. Paired residues and the
frame generators are invariant. Therefore exterior count $h$ among the
$c_{j,k}$ obeys
$$
                 7T-5d'+h=0\pmod4.                            \tag{1}
$$
Make the linear choices equivariantly for the finite actions. The resulting
derivations of insertion order $l=0,1,2$ change $(T,D)$ by $(2l,2l+1)$.
By (1) they increase count by one modulo four, and hence by at least one
since a derivation can lower it by at most one.

## The first scalar differential

At signed degree increment one use the induced quadratic bracket. Filter
first by decreasing pole order in $\gamma$, so that at a fixed pole its
other occurrences drop out. The vector bracket is the Hamiltonian bracket
from $G_R\partial_z-G_z\partial_R$, since projection to $z,R$ is injective
on vector homology. To give the scalar matrices, take a binary variation
$K$ and in its period
$$
      \int_0^{R^{1/3}} K\big((R-t^3)/z,t\big)\,\frac{dt}{z}
$$
discard nonnegative $z$ powers and integral $R$ powers. Also discard
$z^{-1},z^{-2}$ in the residue $1/3$ of the $R$ exponent. The retained
coefficient of $z^{-i-1}R^{i+m+\mu}$, $\mu=(1+\eta)/3$, is the ordinary
coefficient of $A_{i,m}$ or $B_{i,m}$ multiplied by
$$
                   \frac{i!}{3\prod_{l=0}^{i}(m+\mu+l)} .
$$
Thus this is just a diagonal change of basis for the rank calculation.
The bracket with $Z$ gives only endpoints, discarded by this prescription.
The remaining omissions implement the two Hamiltonian relations above.

For a preserving $G,W$ the variation of
$\partial_zG(z,Z)+\{Z,W\}$ in the direction $K$ is
$$
               L=\partial_z(G_R(z,Z)K)+\{K,W\}.
$$
This computes the induced action modulo the original gauge directions by
varying the binary equation with $G,W$ fixed. In coordinates $z,R,t$ with
$y=(R-t^3)/z$, one has $z W_t=-G_z-yG_R$ and $K_z=-y K_R$. These identities give
$$
   \frac{L}{z}=(G_R\partial_z-G_z\partial_R)\frac{K}{z}
                         -\partial_t(K W_R).
$$
At $t=0$ the displayed $W$ with $C=0$ vanishes with its $R$ derivative.
At $t=R^{1/3}$ the boundary terms have nonnegative $z$ powers by $p\ge2$.
The planar action preserves the discarded subspace. With $x_{i,m}$ the
retained period coordinate, the cochain minus sign gives
$$
 Qx_{i,m}=\sum_{0\le j\le k\le m}
   \big((j+2)(i+m+\mu+1)+(k-j)i\big)c_{j,k}\, x_{i+j+1,m-k} .
                                                               \tag{2}
$$
The family $A$ or $B$ stays fixed. For ghosts $c_{j,k},c_{a,l}$ in that
order the term of $Q c_{j+a+1,k+l}$ is the negative of
$(a+2)(k-j)-(j+2)(l-a)$ times their product. An invalid index has zero
coefficient. These formulas include the translation, with no linear-pair
correction to the induced bracket.

## Removing the translation

Write $u,v$ for the extra poles of $a,b$ beyond their simple poles.
Use the filtration by $u+v$ minus the occurrence of $c_{0,0}$, keeping
the largest value first. At equality, also keep the largest extra pole
of $\beta$ first. For clarity, (2) on a positive ghost $k>0$ has only
three possible passive outputs, $a,b,\beta$. These decrease one pole.
The terms involving $c_{0,0}$ preserve the first filtration only on
differentiating $a,b$ themselves. The ghost bracket with $c_{0,0}$ lowers
it. Thus the diagonal differential consists of the positive-ghost
differential on regular letters, omitting passive outputs, together with
$$
     c_{0,0}(C_A x_{4,0}\partial_a+C_B x_{3,0}\partial_b)
$$
in the $A,B$ families, for nonzero constants $C_A,C_B$ from (2).
Use the same diagonal coordinate change on the poles. The positive part
fixes the two displayed regular letters and commutes with this translation
differential in the graded sense.

The translation operator on the column without $c_{0,0}$ is injective
by taking the largest $a$ pole. Its quotient on the column containing
$c_{0,0}$ with $n=u+v$ identifies with the ideal
$(x_{4,0},x_{3,0})^n$ in the regular polynomial ring. Indeed send the
pole monomial to a nonzero multiple of $x_{3,0}^u x_{4,0}^v$ with the
constants chosen to kill the neighboring relations. For instance after
absorbing $C_A,C_B$ in the two variables use $(-1)^u\binom nu$.
These relations generate the kernel, since successively eliminating a
factor $x_{4,0}$ at $u>0$ leaves one preimage for every monomial of
the ideal. The positive differential acts by the same formulas on the
ideal. In particular there is no count-zero kernel, at any degrees.

## Finite rank test

Extract the four simple poles of $f,\alpha,\beta,\gamma$, the two simple
poles of $a,b$ and $c_{0,0}$. Denote extra poles of $f,\alpha,\beta,\gamma$
by $F,U,V,g$ respectively. After the ideal replacement the required
weights of the regular letters and the $h-1$ positive ghosts are
$$
 \begin{aligned}
 W&=7T-3d'-9, & B&=d'+10,\\
 w&=W+2n-4F-2U-2V-6g, &
 d&=B+6n+2U+V+2g .
 \end{aligned}                                                   \tag{3}
$$
Here $w,d$ denote the totals of $e,\delta$. Let $L_A,L_B$ count the
two regular families in the ideal, and $M$ be the sum of $m$ over them
plus $k$ over the positive ghosts. The matrix blocks preserve
$$
 (M,d-(h-1),L_A,L_B,n),\qquad
 6M=w-2d+6L_A+4L_B+5(h-1).
$$
For a finite bound remove any $n$ of the two required degree-four
letters. Each removed letter has $e=2$ and $2e-\delta\ge0$. Thus the
remaining $e$ is at most $W$ and $2e-\delta$ at most $2W-B$. Only
$c_{1,1}$ has negative cost for either bound, equal to $-1$ in both.
In particular $6g\le W+1$. At count nine the eight cheapest positive
ghosts already cost $94$ in $2e-\delta$, exceeding the absolute bound
$84$. At count eight the seven cheapest cost $71$, exceeding the
relative bound $63$. Larger counts are excluded as well.

The [replay](cube-support.cpp) counts the blocks by partitions and
independently enumerates their words. It multiplies the two differentials
by three and computes consecutive modular ranks using the
[sparse elimination](regular/ranks.md#rank-computation-and-checks) modulo
$251$. The incoming matrix is generated by reversing (2) and the bracket
on middle monomials, including source multiplicities. The outgoing
transpose is generated directly. The program checks zero composition in
each block. A nonzero minor gives the corresponding rational lower bound.

| Frame degree | Count | Blocks | Middle | Incoming | Outgoing | Upper bound |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 4 | 18324 | 8276982 | 8045397 | 231564 | 21 |
| 3 | 5 | 37970 | 62183739 | 60965633 | 1218106 | 0 |

Use descending pole and the other finite filtrations inside each signed
degree. For a count-five cycle the lowest signed-degree term can therefore
be removed with a count-four primitive. Subtract its full differential.
This preserves the lower count cutoff and raises the lowest signed degree
there, or raises the count. This proves exactness above count one.
The relative bound follows by the same finite filtrations, including
injectivity at count zero. No rational nonzero class follows from its
positive upper bound.

## The leading coefficient

An absolute scalar class can be represented by $e_3 v$ with
$\gamma^2v=0$. If it is in the relative image then $v=Q\psi$ in
$\mathcal R$ by projection to the quotient, up to the suspension sign.
Let $Q_1$ denote the entire count-one increment. The count-one term of
$v$ is $Q_1\psi_0$. Since $Q_1(\gamma^2\psi_0)=0$, count-zero
injectivity gives $\gamma^2\psi_0=0$. Hence the same term can be
removed already in $e_3\ker(\gamma^2)$. The count-five result kills
the remainder.

Finally, if the whole cone has this support, work in the scalar
summand of the deformed comparison and project its quotient coefficients
onto $e_3\mathcal R$. By (1) the three inputs have count zero modulo four.
The first count-zero term vanishes by injectivity and the second then
vanishes because every variation raises count. Thus the count-one
projection of the last equation is again $v_1=Q_1\psi_0$, with
$\psi_0$ now from the third input. The same argument proves the second
assertion. In the absence of the extra cone support this last deduction
is unavailable.

Run `bash cube-support.sh | cmp - cube-support.log` for the [rank check](cube-support.log).
