# The ninth defect through four vectors

For the [closed formal pair](../../eleven.md#a-closed-pair-in-all-grades-at-nine) in total degree twenty-two choose representatives by subtracting simultaneous boundaries. At every vector count $h\le4$ both the pure coefficient $P$ and the two-spinor coefficient $Z$ can be taken zero. At $h=5$ only undifferentiated spinors on exterior paths remain. This is an assertion on unrestricted jets. All coefficients in more spinors change by the actual differential of the same primitives.

## Reduction to point transport

Use $D,C_4$ for the free closed two- and four-form currents. Complete $D$ to the full metric current and subtract its quadratic spinor term from $Z$ as in the [metric completion](../spin-reduction.md#the-pure-terms). The remaining source is a single exterior triple from variation of $C_4$. The [singleton contraction](../spin-reduction.md#removing-the-spinor-derivatives) now applies in all grades without either cutoff. Indeed the filtration by spinor order is finite. On its first gauge differential the increasing Clifford operation interchanges a spinor momentum with a singleton. The contraction preserving their sum gives only order-zero representatives without singletons. These form an actual subcomplex with point transport, containing the source. Applying the comparison to the quotient by this subcomplex proves the reduction by boundaries also for the inhomogeneous coefficient.

The pure scalar $h=0$ vanishes by the [Darboux calculation](../spin-nine/contact.md#pure-currents). At $h=2,4$ every monomial of $P$ contains a fourth trace. For $r$ such traces write its variation as $\int\alpha\wedge\delta C_4$, so that $P=\int\alpha\wedge C_4/r$ on this summand. Let $\partial$ be the spatial exterior derivative and $\nabla$ the point transport differential. The [single triple](../oriented.md#the-two-tangent-operators) has two-form coefficient $\omega$ obeying
$$
                  \nabla\omega=\partial\alpha .
$$
The [coupled calculation](../coupled-nine/) applies for every $1\le r\le(22-h)/4$, including all variations of the intact currents. Subtract its primitive with the full metric completion, then the remaining closed single-triple primitive. Thus $P$ and its completion vanish through four vectors, and all single triples through three.

For the other terms let $b,c$ count odd exterior triples and quintuples, and $s,r$ the numbers of $D,C_4$. With $E$ the space of first-jet symbols, the undifferentiated marks are in
$$
 \Lambda^b(\Lambda^3 E)\otimes\Lambda^c(\Lambda^5 E),\qquad
 h+2+3b+5c+2s+4r=22,\qquad b+c\ \text{odd},\qquad c\le1 .
$$
Each coefficient is separately closed under point transport. The [enumeration](marks.log) leaves only $h=1,3$ through four vectors. A single quintuple at three vectors is covered by the [volume calculation](../coupled-nine/quintuple.md).

## Width and one vector

Inserting a linear or quadratic vector leaves $h-1+s+r$ momentum strips. Each current adds one exterior potential column. The other vector slots can be written as closed four-forms using the volume, adding one column each and increasing the determinant exponent by the same number. Thus for
$$
        h+s+r\le5,\qquad b+c+s+r+2<9
$$
the fifth row is too short. A closed cochain with zero insertion on the generators vanishes by the [contraction identity](../README.md#the-three-terms-in-total-degree-twenty-one).

At $h=1,r=0,s>0$ the [point scaling](../marked-scaling.md#point-assertion) gives base weight at least $90-10(b+c)>0$. The two remaining one-spectator cases at $(b,c,s)=(0,1,5),(3,0,3)$ follow by the [stabilizer calculation](../marked-four-form.md#one-spectator). With the vector tested on generators there are at least
$$
                   46-2s-4-3b-5c-2-10=15
$$
horizontal derivatives on the fourth trace. At degree zero there are at least $45-2s-4-3b-5c-9=17$. The derivatives are symmetric, so symplectic contractions can use at most $b+c+1$ partners from the exterior factors and three more from the vector. This excludes both stabilizer terms. Codimension three gives the assertion on polynomial jets.

At $(b,c,s,r)=(0,1,3,2)$ remove the volume of the quintuple and write the fourth traces as two unrestricted divergence-free vector jets. This leaves determinant exponent six, three one-form potentials and two vector rows. Use the [ordered single restriction](../coupled-nine/#one-vector-and-three-or-four-spectator-fourth-traces), with one unrestricted vector as row five. The ordinary fifth weight $d$ satisfies $6-3\le d\le6+1$. The [ranks](../coupled-nine/replay.log) give four incoming and joint rank $920$ for each weight. The primitive has no distinguished quadratic and the three potential covectors cost at most three inverse determinants. It is polynomial and respects the gradient equations by extension from independent momenta. Symmetrize separately on the two kinds of rows. This removes the restriction on quadratics. Linear degree one has no cohomology, so generation gives the result.

## Three triples and a fourth trace

Take $(h,b,c,s,r)=(3,3,0,2,1)$. Filter the three currents by derivative degree to leave only their linear action on each graded summand. The [triple types](../spin-three.md#spatial-types) are $(3,2,2,2)$ and $(3,3,1,1,1)$. Before adjoining the three momentum strips the potential columns have heights $1,1,3$. Thus the sum of the first two row lengths is at most $6+1+1+2=10$. For the final five-row type $\mu$ interlacing gives
$$
               \mu_4+\mu_5\le10 .
$$
This excludes the linear degree-three class, which would require $\mu=(9^5)$. For three nonlinear arguments the complementary weight $\lambda=(9-\mu_5,\ldots,9-\mu_1)$ satisfies
$$
      \lambda_1\le9,\qquad \lambda_1+\lambda_2\ge8,\qquad
      \lambda_4\le0,\qquad
      \sum_{\substack{i\in\{1,\ldots,5\}\\\text{rows}}}
                             \max(-\lambda_i,0)\le3 .
$$
The last two bounds use three momentum strips and three vector polarizations. In particular the total weight is at least five.

The [relative calculation](relative.py) tests the larger range with total weight at least four, dropping the first-two-row lower bound. Use the [character and alternating bracket computation](../spin-three.md#relative-differential). The empty complete-symmetric series in the character can be omitted since its remaining terms have total weight at most zero. The [ranks modulo 1009](relative.log) give, separately on all 1263 weights,
$$
         \dim C^3=\operatorname{rank}d_2+\operatorname{rank}d_3,
             \qquad 39\,213=430+38\,783
$$
in total. The dimensions are in characteristic zero. Both ranks are lower bounds there and consecutive differentials compose to zero. This proves vanishing on each graded summand and hence on the original coefficient.

## Three marks on the rank-two stratum

It remains to handle
$$
                (h,b,c,s,r)=(3,3,0,4,0),\quad(3,2,1,3,0).
$$
On the open set of rank four the base weight is at least $90-30=60$. The [support argument](../marked-three/#the-invariant-on-the-rank-two-stratum) reduces the problem to an invariant normal Laurent section on rank two. Take its highest pole order $k$ and the [first nonzero Taylor coefficient](../marked-three/#first-variation-order) of that symbol in the normalized variations at the linear vertical background. Write $m$ for its number of variation slots and $R$ for the total of their mode indices. The orbit reduction applies in each tensor slot, since terms differentiating the marks multiply lower Taylor coefficients.

Use the [companion frame](../marked-three/#a-regular-companion-probe) in each mark. Choose $b$ distinct basis triples in the five coordinates and, when $c=1$, append the volume. Write $f_1,f_2$ for the occurrence counts in the two horizontal positions and $g_1,g_2,g_3$ for the vertical counts. Test in increasing vertical degree $a=g_1+g_2+g_3$. Replacing a vertical frame form by its horizontal part produces only earlier tests. A determinant-one interchange of the two horizontal directions, with a sign on one axis, allows $f_1\ge f_2$ since all horizontal derivatives of the variations are free. The weight of this tensor of tests is
$$
                          w_U=5 f_2-g_1+g_2+3g_3 .
$$

In the eigenframe the Laurent exponents are $-1-j_i$. Invariance under vertical diagonal fields gives $j_i=n-g_i$, so $k=3n-a$. In particular for fixed component and pole order there is just one possible monomial. Testing the first normal covector in the companion frame detects the coefficient since it is nonzero on all three eigenvectors. The change of basis on the full tensor of marks is invertible at distinct nonzero eigenvalues.

Let $M$ be $m$ plus the degree in background eigenvalues. Let $A_1,A_2$ count horizontal derivatives in the two directions and $A=A_1+A_2$. The [dilation equations](../marked-nine/#normal-weights) become
$$
 \begin{aligned}
  3(M+R)-2(k+3)+a&=27,\\
  A-2M+2(k+3)+f_1+f_2&=18-2s,\\
  M&=11+2n-a-R,\qquad A_i=17-s-n-R-f_i .
 \end{aligned}
$$
The last equality uses $A_1+f_1=A_2+f_2$. Each zero mode requires a horizontal derivative, so $m\le A+R$. For $\ell$ variations in the first of the two companion directions $b_r,g_r$, regularity before diagonalization gives a polynomial of degree
$$
                L=9+k+w_U+3R-4\ell-A_2-(72-5s)
$$
in parameters of degrees four and six. The [finite weight calculation](marks.py) leaves only $L=0,4,6$. Each permits a single monomial, nonzero at the resonant eigenvalues $(2,1,-3)$ where the parameters are $(7,6)$.

At that background the [resonant bracket](../marked-three/#the-resonance-on-leading-variations) removes $R>\ell$ by decreasing $\ell$ at fixed mode tuple. Its first jet is zero, so the number of marks does not affect this equation. For the remaining tests the bounds are
$$
\begin{array}{c|c|c|c}
(b,c,s)& n & (R,A)& n-b-c-2(A+2R+1)\\\hline
(3,0,4)&10&(0,1),(0,2),(1,0)&3,1,1\\
       &11,12&(0,0)&6,7\\
(2,1,3)&11,12&(0,0)&6,7
\end{array}
$$
Apply the [moving-point shear](../marked-three/#the-same-shear-on-the-entire-laurent-section) to the whole distribution. At power $d=R+m+1$ it gives zero by polynomial degree in the shear parameter. On the other hand the diagonal $\xi_1^d\partial_{\xi_2}^{2d}$ on the leading part is injective since
$$
                   j_2\ge n-b-c\ge2(A+2R+1)\ge2d .
$$
The off-diagonal operator replaces a vertical basis vector of label two by one on any mark. It is strictly triangular by total occurrence count and preserves the horizontal positions. Lower poles do not enter the tested order. This forces the leading coefficient to vanish. The single-monomial test extends this vanishing off resonance, a contradiction. This finishes the last two rows.

Every formal primitive used above evaluates to an actual cochain, extended by its spinor count. For a primitive $U$ at nine subtract $dU,TU,T_2U$ in the [three consecutive equations](../../eleven.md#a-closed-pair-in-all-grades-at-nine). This includes the four-spinor substitution on each quadratic primitive. After all removals the four-spinor coefficient $C$ of the ninth defect satisfies, with $d_S$ now acting on four abelian spinor arguments,
$$
              d_S C=-\beta Z,\qquad (d_SC)_h=0\quad(0\le h\le4).
$$
No primitive for $C$ was used.

~~~sh
python3 -IB marks.py | cmp - marks.log
python3 -IB relative.py | cmp - relative.log
~~~
