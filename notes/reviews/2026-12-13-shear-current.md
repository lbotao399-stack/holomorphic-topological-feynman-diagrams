# A normal current with arbitrary degree and every surviving order

This independently checks the [current discrepancy](../../explore/twisted-holography-N4/annular-handle/unmarked/current-descent.md)
and computes an infinite extension at auxiliary size one.
Let $h,g$ be ordinary polynomials in one variable with $\deg g=q\ge1$,
and let $d\ge2$. Use the displaced scalar tag and the normal current
$$
       f=h(z_2)+z_1 g(z_2),\qquad
       Y=z_3^d\partial_1,\qquad
       J_Y=\tau^{-1}\operatorname{Tr}(\beta_1 C^d),\quad \tau=1/2.
$$
Here $A,B,C$ are the three normal scalar matrices and $\beta_1$ the
complementary partner of $A$. With $Z$ the prescribed source compute
the difference
$$
 \{J_Y,Z(f)\}_{\mathcal I}
             -\left.\partial_t Z(f+tYf)\right|_{t=0}.           \tag{1}
$$
**Exactly the even orders $2\le m\le\min(d,N-1)$ survive** at color
rank $N$. This concerns physical secondary operations and integrated
source classes, with no extra dynamical brane couplings.

Choose a nonnegative degree bound $p$ for $h$. The weights
$(dq+p,1,q)$ meet the [strict local test](../../explore/twisted-holography-N4/annular-handle/perpendicular/all_tags.md#local-loop-terms-and-convex-separation)
on the whole family $f+tYf$, since the greatest possible weight
is at most $dq+p+q$. Thus the ordered determinant is the prescribed
answer. In the bracket only the substitution $A\mapsto C^d$ in a
single slot contributes, summed over slots. Indeed in positive
order $n$ there are $2n+1$ edges. The ordinary internal edges form
a forest by the odd deltas. With $s$ components, $n+s+1$ edges
remain. Each component has one odd triple after collapsing internal
edges, enough for only one ordinary scalar or ghost spoke, except
that the single $\beta_1$ permits one additional spoke somewhere.
A direct edge between inputs would itself use $\beta_1$. Thus the
capacity is $s+1$, too small. The tree contraction has positive sign
and unit normalization by the [physical pairing](../../explore/twisted-holography-N4/annular-handle/unmarked/fourier.md#exact-physical-action).

## Formula

Use the [Wick evaluation](../../explore/twisted-holography-N4/annular-handle/perpendicular/ghost_period.md).
At label $i$ write $(\lambda_i,b_i,c_i)$ for the scalar triple and
$x_i,y_i$ for the two odd entries. For a set $S$ write $M_S$ for
the product of $(x_i-x_j)(y_i-y_j)$ over a spanning tree on $S$.
The tree choice does not matter by unimodular change of both
difference bases.

Let $G$ be an antiderivative of $g$ and put
$$
      H_{ij}=\frac{G(b_i)-G(b_j)}{b_i-b_j},\qquad H_{ii}=g(b_i).
$$
On $s=m+1$ labels form the following two symmetric polynomials.
The sum in the first is over all orderings of $S$, and $g_j$ in
the second denotes the coefficient of $z^j$ in $g$.
$$
\begin{aligned}
 T_S &= \sum_{i_0,\ldots,i_m}
      \prod_{\ell=1}^m
        \frac{2 H_{i_{\ell-1} i_\ell}}
                    {b_{i_{\ell-1}}-b_{i_\ell}},\\
 R_S &=\sum_{j=0}^q
  \frac{g_j}{\binom{d+j}j}
   [u^{d-m}v^j]\prod_{i\in S}\frac1{1-c_i u-b_i v}.
\end{aligned}                                                   \tag{2}
$$
Here $[u^a v^j]$ takes the indicated coefficient in the power
series. In $T_S$ the possible poles are simple. For a collision
$b_i=b_j$ only paths with $i,j$ adjacent can have a pole.
Transposing those adjacent labels cancels the residues. Hence
the formula has polynomial continuation at every collision.

In these coordinates the complete value of (1) is
$$
  -\sum_{\substack{2\le m\le\min(d,N-1)\\m\ {\rm even}}}
       \hbar^m \sum_{|S|=m+1}
       M_S T_S R_S
       \prod_{i\notin S}\big(h(b_i)+\lambda_i g(b_i)\big).       \tag{3}
$$

## Proof by reversing a path

Make $B$ diagonal by cyclic permutation. The mass entry is
$h(b_i)\delta_{ij}+H_{ij}A_{ij}$ since the symmetrization
of $A B^j$ averages every position of $A$. The only pairing is
$$
           \langle C_{ij} A_{ji}\rangle
                      =\frac{2\hbar M_{\{i,j\}}}{b_i-b_j}.
$$
In each determinant derivative there is a single distinguished
entry. The current uses $H_{ij}(C^d)_{ij}$ there, whereas the tag
derivative uses $\operatorname{Sym}(C^d g(B))_{ij}$.
These agree on all diagonal data.

Every off-diagonal step of the $C$ word must pair with one $A$
step in reverse. Repeated undirected edges and cycles are killed
by exterior differences. Thus the off-diagonal $C$ steps form a
simple path $i_0,\ldots,i_m$ and the reversed $A$ steps complete
one permutation cycle of sign $(-1)^m$. The remaining determinant
factors are precisely the singletons of (3). Odd $m$ vanish by
reversing the path, since the distinguished entry has equal scalar
weight in both orders and each Wick denominator changes sign.

On the current side the path weight, apart from the covariance
numerators, contains the endpoint factor $H_{i_m i_0}$. The sum
of these terms vanishes already over cyclic rotations of a path.
In fact close the path to a cycle. Its fixed cyclic product
$\prod_{(i,j)} H_{ij}/(b_i-b_j)$ is multiplied by the difference
$b_{i_m}-b_{i_0}$ of the closing edge to give the desired weight.
Those differences sum to zero. The $d-m$ diagonal $C$ steps supply
the same complete homogeneous polynomial in $c_i$ for each rotation.

On the tag side the segment at label $i$ has diagonal letters
$B,C$ in arbitrary order before taking the next step, including
the segment at the endpoint. This gives
$1/(1-c_i u-b_i v)$ there. The common symmetrization divisor for
$C^d B^j$ is $\binom{d+j}{j}$. This proves the second expression
of (2), independent of path order. Pairing the return path proves
the first, and the subtraction gives (3).

## Nonvanishing and a closed specialization

For $g(z)=z$ the path sum is a polynomial of degree zero.
At strictly separated scales $b_i=t^{s-i}$ on labels $1,\ldots,s$,
take the leading powers in $t$. Each factor is $+1$ in the leading
coefficient for an ascent, $-1$ for a descent. Thus $T_S$ equals
the Eulerian polynomial at $-1$,
$$
             E_s=\sum_{\pi\in\mathfrak S_s}
                       (-1)^{\#\{j:\pi(j)>\pi(j+1)\}} .
$$
For $s>1$ split a permutation about its least entry.
When that entry is first or last the two sums cancel. Otherwise
there is one extra descent. Hence
$$
    E_1=1,\qquad E_s=-\sum_{j=1}^{s-2}\binom{s-1}j E_j E_{s-1-j}.
$$
It follows inductively that $E_{2l}=0$ and $(-1)^l E_{2l+1}>0$.
The same path sum for $g(z)=g_0+g_1z$ is $g_1^m E_{m+1}$, by
translating all $b_i$ by $g_0/g_1$.
For $g(z)=z$ the second factor in (2) reduces to
$$
        R_S=\frac1{d+1}\sum_{\sum p_i=d-m}
                 \left(\prod_{i\in S} c_i^{p_i}\right)
                 \sum_{i\in S}(p_i+1)b_i,
 \qquad p_i\ge0 .
$$
In particular $m=d=2$ gives precisely
$\tfrac23\sum_{i\in S} b_i$ for $-T_S R_S$.

For degree $q>1$ set $m=2l$. Scale exactly $l$ of the $b_i$ by
the same parameter $t$ with pairwise distinct nonzero generic
values. Each edge touching these labels contributes degree at
most $q-1$ in $t$. Degree $2l(q-1)$ therefore requires that all
$l$ selected labels be internal and pairwise nonadjacent in the
path, forcing strict alternation with the other $l+1$. Each
selected vertex then contributes one incoming and one outgoing
factor with opposite leading signs. The coefficient of this highest
power is
$$
     (-1)^l l!(l+1)!\left(\frac{2g_q}{q+1}\right)^{2l}
             \prod_{\text{selected }i} b_i^{2(q-1)},
$$
which is nonzero. The top $b$ degree in $R_S$ is nonzero too
by the single $j=q$ term. Finally extracting the product of the
$\lambda_i$ outside $S$ isolates just that set in (3), with
additional nonzero factors $g(b_i)$. This proves the stated
sharpness independently at every rank and every even order.
By linearity $z_3^d$ can also be replaced by any degree-$d$
polynomial with zero constant term, since the top $c$ degree
$d-m$ cannot cancel.

## Direct calculation in a different Wick chart

The [program](2026-12-13-shear-current.py) makes $C$ diagonal and
computes the determinant derivative by replacing one raw matrix
row at a time, summing all replacements. It uses $h=3$ and
$g(z)=z^q+\text{constant}$, generating symmetrized words by their
first letter. Over all spanning trees on $m+1$ labels it extracts
the signed pair coefficient by the
[orientation interpolation](../../explore/twisted-holography-N4/annular-handle/perpendicular/unit_log.md#exact-signed-checks)
with off-diagonal entries $B_{ij}=A_{ji}=t$. Here the degree in
$t$ is at most $(q+1)(m+1)-1$. All 59,042 samples are integral
after clearing the symmetrization divisors. The [record](2026-12-13-shear-current.json)
gives the full derivative coefficient for each tree sum,
including both odd orders and cases $m>d$.

~~~sh
python3 -B 2026-12-13-shear-current.py | cmp - 2026-12-13-shear-current.json
~~~

## A smaller fixed-size selection test

In the [fixed-size selection theorem](../../explore/twisted-holography-N4/annular-handle/unmarked/current-descent.md#selection-at-fixed-size)
one can replace the seven current tests by **two** and the complete
frame hypothesis by just **two fixed matrices**. Retain the original
calibration, polynomiality and minimum-row hypotheses. The two
currents use
$$
 H=z_1\partial_1+2z_2\partial_2-3z_3\partial_3,\qquad
 V=z_2\partial_1+z_3\partial_2+z_1\partial_3+z_3^2\partial_1.
$$
The prescription is linear in the fields. The diagonal current for
$H$ is closed since the three images of the partner traces agree
and the weights sum to zero. Its secondary operation is substitution
by the same spoke count. On Wick coordinates this acts by the
diagonal traceless linear action, since the linear substitution
law in the [trace calculation](../../explore/twisted-holography-N4/annular-handle/perpendicular/unit_log.md#substitutions-on-words)
has determinant factor one.

For a vector field $Y$ let $D_Y$ differentiate assignments in
tag direction $YP$, and let $L_Y$ be the scalar derivation
simultaneously on the diagonal triples. Then
$[D_X,D_Y]=-D_{[X,Y]}$, by differentiating the two input directions,
and $[L_X,L_Y]=L_{[X,Y]}$. Input and output actions commute.
Consequently if the covariance equations $D_X Z=L_X Z$ and
$D_Y Z=L_Y Z$ hold, then $D_{[X,Y]} Z=L_{[X,Y]} Z$ holds too.
Here $Z$ denotes the assignment in Wick coordinates. The four
summands of $V$ have distinct eigenvalues $1,-5,4,-7$ under the
bracket with $H$. Vandermonde inversion through the third iterate
therefore supplies each individual equation. The three cyclic
linear fields generate the remaining three by bracket. This
recovers exactly the required current equations.

At auxiliary size $k\ge2$ take the signed cyclic matrix in the
[two-frame test](2026-12-13-frame-descent.md) and $I+(1+z_1)E_{12}$.
The linear flows of the current tests conjugate this invariance to
$I+(1+\lambda z_1)E_{12}$ for each nonzero constant $\lambda$.
Taking products with inverses gives arbitrary multiples of $z_1$
as entries, and then the constant unit transvection as well.
Cyclic conjugation gives all directed steps of length one and
successive commutators along simple paths give all positions.
Integer powers and polynomial interpolation allow every constant
multiple. Thus constant special linear invariance and the required
variable transvection follow also at $k=2$. At $k=1$ no frame test
is needed. The fixed-size conclusion follows, including singular
matrix inputs.
