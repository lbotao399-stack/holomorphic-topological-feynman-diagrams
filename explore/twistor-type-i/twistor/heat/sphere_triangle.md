# Exact three-sphere open and closed heat coefficients

This evaluates the [marked sphere triangle](closed_uv.md#triangle-coefficient-and-exterior-structure)
in the same normalization as the [three-disk rule](all_disks.md#the-three-disk-open-triangle).
Use three independent weighted total odd vectors $U_i=G V_i$
and holomorphic derivative covectors $k_i$ with
$k_1+k_2+k_3=0$ by covariant integration by parts.
Retain the exterior product in reference order even when
cyclically reordering the trace. Set
$$
 T_0=\prod_i U_i(k_i),\qquad
 T_1=\prod_i U_i(k_{i+1})+\prod_i U_i(k_{i-1})
$$
with cyclic indices. Use the following convention on the answer.
For an antiholomorphic two-form $\beta$, the pairing with
$k_2\wedge k_3$ in a unitary frame is
$\sum_{a<b}\beta_{\bar a\bar b}(k_{2a}k_{3b}-k_{2b}k_{3a})$.
Each $k_i$ differentiates the indicated complete slot
covariantly. Products of pure holomorphic derivatives commute.

Sum all six assignments on the marked unshifted supertrace
before coupling and symmetry factors. Use positive $j_{U_i}$
on the open loop and positive $\iota_{U_i}\partial$ on the
closed loop. Suppress the open colour factor 28. Both answers
are the integral in $d\mu$ of the pairing just defined, times
$1/(2\pi^3)$, with respective two-forms
$$
 \boxed{\displaystyle
       O_3=-\frac{T_0}{72}-\frac{T_1}{45},\qquad
       C_3=\frac{2T_0}{9}-\frac{2T_1}{45}.}                            \tag{1}
$$
Thus $28 O_3+C_3=-T_0/6-2T_1/3$.
The pure three-vector mark in the total-field convention uses
$(-\lambda)^3$ times the odd marked factor $-1/2$, and divides
the sum of the six assignments by $3!$ on equal inputs.
For the sphere sign, the alternating Hessian in incoming,
outgoing order gives $\iota_U$ as in
[the closed pair](closed_pair.md#the-unmarked-and-marked-traces).
Moving the odd external input to the linearized variation
gives the negative, just as for the open disk.
These are the marked terms only, before the derivative of
the [local quadratic action](cubic_primitive.md#the-source-to-be-integrated).

## The nonscalar part of a closed edge

We compute in the scaling of the [one-disk triangle](marked_disk.md#the-transverse-factor-of-the-triangle).
Put $y_1=0$, $\delta_i=y_{i+1}-y_i$,
$b_i=\bar\delta_i$, $m_i=(y_i+y_{i+1})/2$. For this calculation
$t_i$ are scaled times, with $t_3=1$. At fixed positive times
remove the scalar Gaussian and the leading dimensional powers.
Denote exterior multiplication and contraction on the
antiholomorphic factors by $\varepsilon_a,\iota_b$, and let
$E_{ab}$ be the $3$-by-$3$ matrix unit on holomorphic one-forms.

Only one additional exterior generator pair can enter the
surviving trace by the [triangle proof](closed_uv.md#triangle-coefficient-and-exterior-structure).
At relative order two the needed correction on the $i$th
heat factor is
$$
   \sum_{a,b}\varepsilon_a\iota_b
     \Big((m_i\cdot b_i-2t_i)\delta_{ab} I
                  +(m_i)_a (b_i)_b I+2t_i E_{ab}\Big).                 \tag{2}
$$
Here the subscript on $b_i$ is a line label, and $(b_i)_b$
means its indicated component. Indeed the first and third
coordinate factors from the connection are the scalar and
rank-one parts of parallel transport on a covector,
as computed by [integrating the Christoffel symbol](marked_disk.md#checks-by-the-connection-matrix).
The two time terms in (2) are minus the nonscalar exterior
part of the vertical Casimir $4+2q-2J$. Every omitted smooth
volume term, parallel transport on the holomorphic bundle
alone, or common scalar term has vanishing supertrace.

For an ordinary line the leading antiholomorphic homotopy
multiplies this on the left by $-\iota_{b_i}/t_i$.
When the derivative of $h$ hits (2) itself it leaves no
additional exterior pair. Indeed on the $i$th output the
derivative of the parallel transport terms gives
$$
 -\iota_{b_i}\sum_a\varepsilon_a\iota_a
       -\sum_a\iota_a\varepsilon_a\iota_{b_i}
                       =-4\iota_{b_i}.
$$
The connection on antiholomorphic covectors in the holomorphic
direction vanishes in the affine basis. All other corrections
in $h$ leave just a single contraction on this line.

Now apply the holomorphic derivative from the vertex at each
output. On the Gaussian it inserts $b_i/(2t_i)$ and on a
coefficient it differentiates only the factors for that line.
The rank-one term $(m_i)_a (b_i)_b$ in (2) and its derivative
give zero. They introduce a third contraction by $b_i$,
linearly dependent on $b_1,b_2$ since $b_1+b_2+b_3=0$.
Pairing away a contraction would leave too few exterior
generators for a trace. The sign of a surviving extra pair
is minus relative to the two-direction trace. For example
commuting the extra pair to the far right without pairings
costs no sign. Moving the two original contractions past the
inserts and the extra exterior generator gives $(-1)^{3+2}=-1$.
The three contractions in top degree and the degree-three
trace sign give a product of plus one.

## Gaussian reduction

Put $S=t_1+t_2+t_3$, $x_i=t_i/S$, and
$$
 w_i=x_{i+1}k_{i+1}-x_{i-1}k_i,\qquad
 d_i=x_i x_{i-1}k_i-x_i x_{i+1}k_{i+1}
                      -x_{i-1}x_{i+1}k_{i-1}.
$$
For a covector $v$ write
$$
       L_i(v)=U_i(v)I-v U_i^{\mathsf T},\qquad L_i=L_i(w_i).
$$
These matrices use ordinary component contractions. Place
the exterior factors in reference order after taking the
matrix coefficients. The covariance of the two independent
increments is $D_{ij}=2(t_i\delta_{ij}-t_it_j/S)$.
The mean of $b_i$ against the holomorphic Taylor exponential
is $p_i=2t_i w_i$. Consequently the two original contractions
supply
$$
      p_1\wedge p_2=\frac{4t_1t_2t_3}{S}\,k_2\wedge k_3 .
$$
The vertex derivative on the Gaussian gives $L_i$,
without the half divergence present on an open disk.

First take the $m_i\cdot b_i$ terms in (2).
Their negative sum is
$\Phi=(b_1\cdot\delta_2-b_2\cdot\delta_1)/2$.
Multiplication by this expression before Gaussian averaging
acts by the first-order derivation of
[the one-disk calculation](marked_disk.md#the-gaussian-moments),
annihilating $p_1\wedge p_2$. On each $w_i$ the result is
$(p_1D_{2i}-p_2D_{1i})/(4t_i)$. There is one further
contribution from the vertex derivative of $m_i\cdot b_i$
itself, namely $-p_i/2$ after the trace sign. Together these
replace $w_i$ by $S d_i$, one slot at a time.

For the remaining part of (2) put $n_j=\sum_{a,b}
\epsilon_{abj} k_{2a} k_{3b}$ in a unitary basis, with
$\epsilon_{123}=1$ fully alternating. In the exterior trace
the inserted contraction with index $j$ is paired with this
normal. Since $w_i$ lies in the span of $k_2,k_3$,
$n^{\mathsf T} L_i=U_i(w_i)n^{\mathsf T}$.
For each line, replacing the inserted identity by $E_{ab}$
therefore replaces the matrix trace by $\prod_i U_i(w_i)$.
Indeed $\operatorname{Tr}(M E_{ab})=M_{ba}$ for the cyclic
product $M$ and summing its row with $n_b$ gives precisely
$n_a$ times that product of scalars. The common wedge pairing
is unchanged. The two time contributions in (2) consequently
give
$$
            2 S\left(\operatorname{Tr}(L_1L_2L_3)
                                -\prod_i U_i(w_i)\right).
$$

Combining, and removing the common factor $S$, the polynomial
to average is
$$
  \sum_i\operatorname{Tr}\big(
        L_i(d_i)L_{i+1}L_{i+2}\big)
       +2\left(\operatorname{Tr}(L_1L_2L_3)
                                -\prod_i U_i(w_i)\right).               \tag{3}
$$
The two ordinary denominators and normalized Gaussian mass
combined with $p_1\wedge p_2$ give $1/(2\pi^3 S^4)$ times
the stated wedge. With the removed $S$ the Jacobian $S^3$
cancels the time denominator. Summing all three marks and the
two cyclic orders gives $1/(2\pi^3)$ times the mean over both
orders and uniform simplex times. The interchange of two
labels reverses the derivative wedge as well as the odd
exterior order. The time integrations can first be done with
a positive lower cutoff. All displayed polynomials are
bounded on the closed simplex, and the transfer proof for
sphere loops gives the required unique limit.

## Finite evaluation

For covectors $v_1,v_2,v_3$ in a common two-plane one has
$$
 \operatorname{Tr}\big(L_1(v_1)L_2(v_2)L_3(v_3)\big)
      =\prod_i U_i(v_i)+\prod_i U_i(v_{i-1}).
$$
The induced action on the quotient line gives the first
term. On the plane each factor is the adjugate of
$v_i U_i^{\mathsf T}$ in dimension two. Reverse the product,
take its adjugate and use preservation of trace by a two-by-two
adjugate. This gives the second term. In particular no division
by a momentum determinant is involved.

Use $k_1,k_2$ as independent momenta and set $k_3=-k_1-k_2$.
In the next table a word selects the momentum at each of
$U_1,U_2,U_3$ in order. Average over the two cyclic orders,
using $2a!b!c!/(a+b+c+2)!$ for the moment of $x_1^a x_2^b x_3^c$.

| Words | Open mean | First sum in (3) | Second term in (3) | Closed mean |
|---|---:|---:|---:|---:|
| $111,222$ | $0$ | $0$ | $0$ | $0$ |
| $121,122$ | $1/72$ | $-1/18$ | $-1/6$ | $-2/9$ |
| $112,211,212,221$ | $1/45$ | $-7/180$ | $1/12$ | $2/45$ |

The first column of values is the [open mean](all_disks.json)
with indices shifted by one. The other entries follow from (3).
This gives (1) since $T_0$ has coefficients $-1$ on the
second row only and $T_1$ has coefficients $-1$ on the third
row only.

The [exact test](sphere_triangle.py) evaluates the full three-by-three
matrix products without reducing them to the plane. It determines
the fifteen weights on the fourth-degree simplex lattice by
matching the fifteen monomials through degree four. This suffices
because (3) has degree at most four. Taking $k_1,k_2$ as the
first two coordinate covectors and the input exterior wedge in
those two directions extracts every scalar coefficient in
the table by varying the three vector directions independently.
The code uses the covariance formula for $d_i$ and the matrix
$I-E_{33}$ for the last term, and tests the differentiated
connection identity by the three exterior matrices. The
[record](sphere_triangle.json) gives all eight words.

~~~sh
python3 -B sphere_triangle.py | cmp - sphere_triangle.json
~~~
