# All five-loop position integrals in elementary form

For the [triangle formula](star.md), integrate the positions of the
three external slots along their respective paths. All 694 terms on
62 five-loop graphs reduce to **ten scalar integrals on four cubic
cores**. Each has eleven dimensions. In particular, the same four
graphs suffice for the arctangent and inverse square root terms.
The rank is exact for the combined densities on each domain.

| Core | Five-loop graphs | Rank | Powers of the matrix size |
|---:|---:|---:|---|
| 0 | 13 | 2 | 2, 4 |
| 1 | 8 | 3 | 2, 4, 6 |
| 2 | 19 | 2 | 2, 4 |
| 3 | 22 | 3 | 2, 4, 6 |

Taken together with the [six-loop position integrals](core.md),
this gives 43 scalar integrals on 18 common domains. Seven of these
integrals suffice for the sixth power of the matrix size. Neither
rank statement implies independence of the integrated periods.

## Chart and polynomial part

Use the [signed five-loop data](star.md#reading-the-result) and keep
the overall $1/(6\pi^3)$ and the finite part from that calculation.
Suppress the three bivalent marked vertices. In every record they lie
on distinct paths and the resulting graph is simple. The [receipt](fractions5.json)
lists its representative with 12 directed edges and eight vertices.
Use the core lengths $T_1,\ldots,T_{12}$. Keep $T_{12}=1$, and
integrate with **ordinary positive measure** $dT_1\cdots dT_{11}$.
Use graph isomorphisms in order of the lexicographically least images
of the sorted remaining vertices. On an edge with mark $i$ the
successive lengths are $T_e(1-x_i), T_e x_i$. The three $x_i$
vary independently over the unit interval. Directions of paths match
the representative. Reversing a segment negates both its cycle column
and its incoming tail momentum. Use the same original cycle rows in
this process, so there is one common column $C_e$ along each path.

Write $G=\sum_e T_e C_e C_e^{\mathsf T}$ and
$H_{ef}=C_e^{\mathsf T}G^{-1}C_f$. Use a fixed conserved routing
whose currents before the marks are $F_e$. The voltage equations
give the following formulas for the average path momentum $I_e$
and the individual segment momenta in path direction:
$$
 A_e=F_e-x_i p_i,\qquad I_e=A_e-\sum_f H_{ef}T_f A_f,\qquad
 I_e+x_i p_i,\quad I_e+(x_i-1)p_i .
$$
Here $p_i$ is the incoming external momentum and the terms involving
$x_i$ are absent on an unmarked edge. The actual segment momenta
are used in the two brackets of [formula (3)](star.md#terms-with-three-flags)
after any required direction reversals.

The following polynomial row of length five implements the Pfaffian
minors and holomorphic volume of [formula (1)](star.md#reading-the-result).
Let $\sigma$ be the permutation sign putting the first segment on
each path first, in core order, then the remaining three segments
in slot order. For each four-element subset $S$ of the first eleven
edges, write $i,j,k,l$ for its four indices in increasing order, and
$F$ for the increasing list of its complement among the first eleven.
Let $\epsilon(S,F)$ be the permutation sign of the concatenation.
For $e_i$ the edge with mark $i$, set
$$
 \begin{aligned}
 B_S&=H_{ij}H_{kl}+H_{ik}H_{jl}+H_{il}H_{jk},\\
 D_F&=\det\left((I_e\otimes C_e)_{e\in F},
                (p_i\otimes C_{e_i})_{i=1,2,3}\right),\\
 \Phi_r&=\frac{\sigma\prod_i T_{e_i}}{4(\det G)^{5/2}}
  \sum_{S}\epsilon(S,F)(-1)^{r+1}
       \det C_{\widehat r,S}\ B_S D_F .
 \end{aligned}                                                    \tag{1}
$$
Here $D_F$ uses ten columns, with the first momentum coordinate
block above the second. Inserting any column $V$ in the triangle
formula now means taking $\sum_r\Phi_r V_r$. Divide each contribution
by its signed denominator. All formulas below give the definite
integrals in $x$ of this scalar. The remaining operation is to sum
on the common core before integrating its eleven lengths.

To prove (1), multiply the two holomorphic blocks by $-G$. Their
ordinary columns are $I_e\otimes C_e$, and the mark columns are
$-T_{e_i}p_i\otimes C_{e_i}$. The Pfaffian uses no mark differential.
The three minus signs from the mark columns cancel the radial
section sign $(-1)^{11}$. The sign $\sigma$ follows because
reordering the original segment lengths as specified gives a positive
Jacobian, by adding each second length to its first. The determinant
already includes the fraction differentials, so no further Jacobian
appears. On the four indicated ordinary directions the curvature
matrix is the congruence by $C_{\widehat r,S}$ of the matrix with
entries $-H_{ab}\,dT_a\wedge dT_b/2$. In its Pfaffian every pairing
sign occurs twice, giving $B_S/4$. This proves the formula.

Each $\Phi_r$ has degree at most seven in total and four in each
$x_i$ since the five-dimensional space with momentum proportional
to $p_i$ already contains its mark column. The bracket or the
single segment length in $V$ adds at most one degree. Thus only
polynomials of total degree at most eight and individual degree
at most five occur outside the elementary weights. All moment rules
below work at arbitrary nonnegative integral degrees.

## The 149 marked triangles

The unavailable third flag means the first two flags are the
two segments of the same marked edge. By the [transverse identity](star.md#the-three-moments)
one may replace $R$ in (3) there by
$$
 \pi\sqrt T\left(\sqrt{x}+\sqrt{1-x}-1\right)(3w_a+w_c)
$$
on that path. For the monomial $x^k$ the multiplier in parentheses
integrates to
$$
 \frac{2}{2k+3}+\frac23\prod_{i=1}^k\frac{2i}{2i+3}
           -\frac1{k+1}.
$$
The two other fractions use ordinary unit moments $1/(k+1)$.

## The 389 unmarked triangles

Exactly 143, 202, 44 of these triangles touch zero, one and two
marked paths, respectively. Only the affected fractions enter the
nonpolynomial weight. Use the fraction $r_i$ of the path belonging
to flag $i$, expanding the other segment fraction $1-r_i$ by the
binomial theorem if necessary. On unaffected flags put $r_i=1$.
Write $T_i$ for the length of the corresponding path. Denote the
set of affected flags by $J$ and the monomial to integrate by
$\prod_{i\in J}r_i^{b_i-1}$ with $b_i\ge1$.

Use the [Gaussian lift](star.md#the-three-moments) with positive
coordinates $y_i$, weight $\prod_i e^{-y_i}y_i^{-1/2}dy_i$, and put
$a_i=T_i y_i$, $c=\min_i a_i$. At fixed $y$ the weighted integral in
the fractions of $\min_i\sqrt{r_i a_i}$ is
$$
 \begin{aligned}
 \int_0^{\sqrt c}\prod_{i\in J}\frac{1-(v^2/a_i)^{b_i}}{b_i}\,dv
 &=\frac{\sqrt c}{\prod_{i\in J}b_i}
      \sum_{S\subseteq J}\frac{(-1)^{|S|}}{w}
           \prod_{i\in S}(c/a_i)^{b_i},
 \qquad w=1+2\sum_{i\in S} b_i .
 \end{aligned}                                                    \tag{2}
$$
Indeed the integrand on the left is the mass where every square
root is at least $v$. To obtain the coefficient $M+M_d$ of velocity
$w_d$ in the triangle weight, apply $1+2T_d\partial_{T_d}$.
Differentiating the original minimum gives the desired sector
indicator almost everywhere. Locally the difference quotients are
dominated by a constant times the original minimum. On the sector
$c=a_l$, the effect on each summand of (2) is multiplication by
$$
           1+w\,{\bf1}_{d=l}-2 b_d{\bf1}_{d\in S},               \tag{3}
$$
with the last term zero for $d\notin S$. There is no interface term
since the integrated minimum is continuous.

For the two other indices $j,k$, put $A=\sqrt{T_l/T_j}$,
$B=\sqrt{T_l/T_k}$. Let $m=b_j$ for $j\in S$, zero otherwise,
and use $n$ in the same way for $k$. The Gaussian integral of
$\sqrt c\prod_{i\in S}(c/a_i)^{b_i}$ on this sector is
$$
 4\sqrt{T_l} A^{2m}B^{2n}I_{m,n,2},\qquad
 I_{m,n,p}=\int_A^\infty\int_B^\infty
 \frac{s^{-2m}t^{-2n}\,dt\,ds}{(1+s^2+t^2)^p}.
$$
Indeed take $y_j=s^2 y_l,y_k=t^2 y_l$ and integrate $y_l$ first.

These quadrant moments require only square roots and arctangents.
Write $E_{m,p}(C,L)$ for the integral of
$t^{-2m}(C+t^2)^{-p}$ from $L$ to infinity. Successive integrations
of elementary derivatives give
$$
 \begin{aligned}
 E_{0,1}(C,L)&=\arctan(\sqrt C/L)/\sqrt C,\\
 (2p-2)C E_{0,p}&=(2p-3)E_{0,p-1}-L(C+L^2)^{1-p}\qquad(p>1),\\
 (2m-1)E_{m,p}&=L^{1-2m}(C+L^2)^{-p}-2p E_{m-1,p+1}\qquad(m>0),\\
 (2m-1)I_{m,n,p}
   &= A^{1-2m} E_{n,p}(1+A^2,B)-2p I_{m-1,n,p+1}\qquad(m>0).
 \end{aligned}
$$
Exchange the two axes for $n>0$. These equalities follow by
differentiating $t(C+t^2)^{1-p}$ and $t^{1-2m}(C+t^2)^{-p}$.
For $m=n=0$ the divergence of
$(s,t)(1+s^2+t^2)^{1-p}$ gives
$$
 \begin{aligned}
 (2p-2)I_{0,0,p}
 &=\begin{cases}
       \pi/2,&p=2,\\
       (2p-4)I_{0,0,p-1},&p>2
   \end{cases}\\
 &\quad -A E_{0,p-1}(1+A^2,B)-B E_{0,p-1}(1+B^2,A).
 \end{aligned}
$$
The flux through a large circular arc tends to its limiting angle
at $p=2$ and to zero otherwise. This completes the elementary
evaluation of (2) with (3).

## The 156 inverse square roots

Two external slots in the five-loop graph carry the terminals for
the effective resistance in [formula (4)](star.md#terms-with-a-pair).
The third mark has no effect on the resistance. Use unit injections
$+1,-1$ at the chosen slots and zero at the third in the same
flow equations as before. The energy is the sum of squared scalar
segment currents times their lengths. For a split edge carrying
injection $p$, the energy is $T_e(I_e^2+x_i(1-x_i)p^2)$. As a
function of the two affected fractions $x,y$ the resistance is
therefore quadratic. Its Hessian is $-2A$ where
$$
 A_{ij}=p_i T_{e_i} H_{e_i e_j} T_{e_j}p_j
$$
on these two indices. In fact the second-degree terms of
$\sum_e T_e I_e^2$ are the quadratic form of the changing
particular currents minus their cycle correction. The diagonal
first part cancels the two $-x_i^2 T_{e_i}p_i^2$ from the splits.
The two cycle columns have rank two on every pair, so $A$ is
positive definite. At the corners the resistance can vanish only
when both slots coincide. This occurs at one corner for 44 terms
and at none for 112.

Complete the square over the rationals for rational lengths.
In translated coordinates $z$ on the rectangle write the resistance
as $R=c-z^{\mathsf T}Az$. For an exponent pair $\alpha$ let
$I_\alpha,J_\alpha$ be the area integrals of $z^\alpha/\sqrt R$
and $z^\alpha\sqrt R$ respectively. Write $n$ for the outward unit
normal and $ds$ for arclength. The relations
$$
 \begin{aligned}
 (|\alpha|+3)J_\alpha
  &=c I_\alpha+\int_{\partial} (n\cdot z) z^\alpha\sqrt R\,ds,\\
 I_{\beta+e_j}
  &=\sum_i (A^{-1})_{ji}
        \left(\beta_i J_{\beta-e_i}
               -\int_{\partial} n_i z^\beta\sqrt R\,ds\right)
 \end{aligned}                                                     \tag{4}
$$
use the two coordinate unit vectors $e_j$ and omit terms with
$\beta_i=0$ in the first part of the second line. They follow by
integrating the divergence of $z z^\alpha\sqrt R$ and the partial
derivatives of $z^\beta\sqrt R$. They reduce every monomial to
$I_{(0,0)}$ and straight edge moments.

For the area base change variables to $w=A^{1/2}z/\sqrt c$.
Multiply the following boundary integral on the transformed
counterclockwise polygon by $\sqrt{c/\det A}$:
$$
     \int_\partial
       \frac{w_1\,dw_2-w_2\,dw_1}{1+\sqrt{1-|w|^2}} .
$$
The differential of this form equals $dw_1\wedge dw_2/\sqrt{1-|w|^2}$
by radial differentiation. Both this identity and (4) extend to
the singular corners by cutting at radius $1-\delta$ in the disk
and taking the limit. The omitted arc lengths tend to zero, the
boundary primitives are bounded and the full disk weight is integrable.

On each transformed edge let $t$ denote the directed unit tangent,
$h=[w,t]$, $a=\sqrt{1-h^2}$ and $\theta=\arcsin((w\cdot t)/a)$.
A primitive of the displayed boundary integrand along the edge is
$$
 h\theta-2\arctan\left(\frac{h\tan(\theta/2)}{1+a}\right).
$$
Indeed $d(w\cdot t)=a\cos\theta\,d\theta$ and the denominator becomes
$1+a\cos\theta$. The same formula gives zero for $h=0$.

The edge integrals in (4) require only powers in a translated
edge parameter $s$ times $\sqrt{b-ds^2}$ with $b,d>0$. For a
primitive $L_k$ of $s^k\sqrt{b-ds^2}$ use
$$
 \begin{aligned}
 L_0&=\tfrac12\left(s\sqrt{b-ds^2}
                  +b\arcsin(s\sqrt{d/b})/\sqrt d\right),\\
 (k+2)dL_k&=(k-1)bL_{k-2}-s^{k-1}(b-ds^2)^{3/2}\qquad(k\ge1),
 \end{aligned}
$$
omitting the first term for $k=1$. The recurrence follows by
differentiating the final product. Translate the monomials back by
the binomial theorem. This proves elementary evaluation for the
last family as well.

## Full signed replay

The [script](fractions5.py) implements (1) by expanding its ten-row
determinant along the first five rows. For each common length setting
it solves for the complete currents, applies all signed denominators
and evaluates the three combined densities. It uses rational
polynomials for the mark factors and 384-bit Arb enclosures for
the elementary functions. The formulas above are exact for all
positive lengths. The checks at specific lengths serve only to
prove the stated rank lower bounds.

For each core $k=0,1,2,3$ and test $i=0,1,2$, use the lengths in
zero-based edge order $j=0,\ldots,11$ given by
$$
 T_{j+1}=2+\left((37j^2+19ij+31k+11j+71i+23)^3\bmod 17\right).
$$
For each test use its own constant section $T_{12}$, extracting the
ordinary density on that section as in (1). The receipt gives each
scalar floor after multiplication by $10^{35}$. For ranks two and
three respectively take the first two or all three tests and powers.
The determinant intervals exclude zero and have the recorded floors
after multiplication by $10^{90}$. The third weight vanishes
identically on cores zero and two by the original integer rows.
This supplies the matching upper bounds.

~~~sh
python3 -B star.py --rows /tmp/star.jsonl | cmp - star.json
python3 -B fractions5.py /tmp/star.jsonl | cmp - fractions5.json
~~~
