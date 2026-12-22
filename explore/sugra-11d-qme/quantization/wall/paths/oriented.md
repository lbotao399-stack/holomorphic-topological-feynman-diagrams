# An oriented hexagon with a differential-operator insertion

Use the [ordered open wheel](../../../../type-i/gravity/#ordered-wheel), with the same heat factor, orientation and colour pairing. We first allow an arbitrary odd matrix holomorphic differential operator $R$ on the gauge test fields. Coefficients are local jet polynomials with the ghost product. Use the same oriented cyclic trace and the same common one-loop coefficient as on the skew-adjoint operators in that wheel. Denote this integrated degree-six polynomial in $R$ by $\mathcal W(R)$. The extension is only used to construct a primitive. In particular we do not assert that an arbitrary operator is itself the Hessian of an action.

## The simplex identity

On six Fourier coefficients let $p_i$ be their momenta in cyclic order $0,\ldots,5$, of total sum zero. Put $c_i=p_0+\cdots+p_i$, so $c_5=0$, and set $c_{-1}=0$. With derivatives to the right write $R_i(y)$ for the polynomial symbol evaluated on an incoming exponential of momentum $y$, using the momentum convention of the ordered wheel. The outgoing momentum is $y+p_i$. The ordered expression, up to its common constant, is the integral of
$$
      \operatorname{tr}\!\left(
      R_5(y+c_4)R_4(y+c_3)\cdots R_0(y)\right)\,d^5y
$$
over the oriented affine simplex with vertices $-c_i$ in the given order. The integral is the pullback to the ordinary simplex, also for complex momenta. Indeed for the six heat fractions $u_i$ the zero-mean solution has incoming currents $y+c_{i-1}$ with $y=-\sum_{i=0}^5 u_i c_i$ over the six edges. The five differential rows give the oriented determinant of this substitution. Holomorphic derivatives use the same currents, since the [complex heat integral](../heat.md#bounds-for-ordered-heat-times-on-the-half-space) has no centered antiholomorphic moments. Thus the formula continues to all polynomial symbols. On skew-adjoint operators reversal is the transpose of the same cyclic trace. The unrooted divisor and the common factor are the same on both representation blocks below. Marking one vertex is differentiation of the wheel polynomial, including all positions of the mark.

For any odd $R$ one has
$$
                         \mathcal W'_R(R^2)=0 ,                  \tag{1}
$$
where $R^2$ denotes differential-operator composition. To prove it use seven coefficients, with the same partial sums and seven vertices $-c_i$. The trace of the ordered seven symbols against $d^5y$ is closed as a holomorphic polynomial five-form in five variables. Its integral over the oriented boundary of the six-simplex is zero. Deleting vertex $i$ composes the operators at $i,i+1$ in their original order. In fact the second symbol sees the shift by the momentum of the first coefficient, which is exactly differentiation of that coefficient in the composition. The last face is the same statement across the cyclic cut, by translation of $y$ and graded cyclicity. Sum over all assignments of the seven coefficients. On a seven-cycle cyclic rotation of the vertices is even and moving one odd operator past six others has positive sign. All seven signed faces therefore have equal sums. Each is zero. For six positions with a single even $R^2$ the sign from moving the odd marking parameter is the alternating face sign up to a common sign. This proves (1) by polarization.

Consequently for an odd derivation $d$ commuting with spatial derivatives and total integration by parts,
$$
                 d\mathcal W(R)=\mathcal W'_R(dR-R^2).           \tag{2}
$$
All odd derivatives here are left derivatives on density coefficients, equivalently coefficients of a left odd parameter. On the left we can work with densities modulo total derivatives. No commutation of a spatially varying symbol with a derivative is assumed. The extension preserves the relative tests used here. In an unmarked initial slot an inserted constant gives $p_i=0$, a repeated simplex vertex and zero top form. At a marked slot the background test polynomials below are already positive in every gauge and vector argument.

## The two tangent operators

Work with the skew gauge ghost $A$, spinor ghost $\Psi$, and odd divergence-free vector field $X$. Put $\langle\, ,\,\rangle=tB$ for the given kinetic pairing, identifying coefficients with their gradients. Use $c=1$ for the coefficient of the gauge bracket in the [existing left convention](../heat.md#solving-the-equations-in-the-order-detected-at-the-wall), $d_g A=A^2$. Thus on the skew field alone
$$
       d A=\tfrac c2[A,A]-X^a\partial_a A,\qquad
       d X^a=-X^b\partial_b X^a.
$$
On including spinors the first expression acquires $c[\Psi,\Psi]/2$. Write $\rho$ for the spinor action of the skew algebra. At zero external spinors the two operators along the open loop are
$$
     R=c\,\operatorname{ad}(A)-X^a\partial_a,\qquad
     R_S=c\,\rho(A)-X^a\partial_a .
$$
They are the derivatives on skew and spinor variations of the initial gauge equation. The same $c$ is used on both by the metric bracket. The transport acts diagonally. The derivative on an odd variation $u$ is read with the variation on the right, so $d u=R u$ and $d R=R^2$ by $d^2=0$.

For the [four-vector pure term](spin-eight.md#what-remains-of-the-spinor-input) write
$$
               P=\int\alpha\wedge\operatorname{tr}((\partial A)^4),
                          \qquad b=\partial\alpha .
$$
Treat the six metric currents inside $\alpha$ as independent closed two-forms under transport until the end. Only variations on the displayed four letters can contribute to the specified cut. For any two-form $\omega$ define the skew-valued scalar $F_\omega$ by its gradient pairing in the volume $\Omega$,
$$
       \langle u,F_\omega\rangle\,\Omega
           =4\,\omega\wedge\operatorname{tr}\big(u(\partial A)^3\big)
$$
for a commuting skew test matrix $u$, with the two-form coefficient ordered first. Any original coefficient in the fourth trace is absorbed into $\alpha$. For $\omega=b$ this is precisely the left gradient on the four displayed slots. Indeed their variation is $4\partial\operatorname{tr}(\delta A(\partial A)^3)$ and moving $\partial$ off that trace gives $+\partial\alpha$. Let $M_\omega$ be the derivative of $F_\omega$ in those three skew letters, acting on an odd variation on the right. In this notation the marked pure Hessian is $M_b$.

For two-form coefficients evaluated at a point let $\nabla\omega=d\omega+\mathcal L_X\omega$, where $d$ acts on the coefficient fields and their jets, and $\mathcal L_X$ is spatial Lie differentiation of the resulting form. This is the point differential on the tensor coefficient dual to the exterior triple. The value of $X$ cancels, leaving only positive jets. In particular the [three-vector triple](spin-eight.md#what-remains-of-the-spinor-input) can be written uniquely as
$$
                    Z_\omega=\frac c2\int
                        \langle\Psi,\rho(F_\omega)\Psi\rangle\Omega
$$
for an odd two-form coefficient $\omega$. Indeed the single open path in three odd first jets has completely symmetrized skew matrix product. It pairs with a skew matrix by the fourth vector trace, and the wedge pairing of two- and three-forms is perfect. The spinor bilinear with two Clifford ends is the given skew action. These identifications have nonzero fixed factors, absorbed by the displayed choice of coefficient for $\omega$.

The two-spinor substitution on the fourth trace is
$$
       \beta_4 P=\frac c2\int\langle[\Psi,\Psi],F_b\rangle\Omega
                =\frac c2\int\langle\Psi,\rho(F_b)\Psi\rangle\Omega .
$$
The second equality uses that $F_b$ is odd. Acting on $Z_\omega$ gives the negative of the last expression with $b$ replaced by $\nabla\omega$. Gauge terms cancel by covariance. The minus sign comes from passing the odd differential through the first spinor, and the remaining spatial transport is an integrated divergence. Thus the coefficient equation in the reduced formal space is
$$
                                \nabla\omega=b .                   \tag{3}
$$
This follows on the free triple and current coefficients before any specialization of the skew colour dimension. It imposes no spatial closedness on $\omega$.

## The primitive

Let $J_\omega$ be the odd evolutionary derivation sending $A$ to $F_\omega$, zero on $X$ and the independent metric currents, commuting with spatial derivatives. Then
$$
                       [d,J_\omega] A=F_b .
$$
Indeed $dF_\omega=c[A,F_\omega]-X^a\partial_a F_\omega+F_b$ by (3), covariance and the invariance of the volume. Acting by $J_\omega$ on $dA$ supplies $c[F_\omega,A]+X^a\partial_a F_\omega$. Here $F_\omega$ is even. This calculation uses no spatial derivative constraint on $\omega$.

For an even parameter $\epsilon$ take $d+\epsilon J_\omega$ on the base fields and its tangent $R+\epsilon M_\omega$ on the skew variation. The base square on $A$ is $\epsilon F_b$ to first order. Its tangent gives, modulo $\epsilon^2$,
$$
  (d+\epsilon J_\omega)(R+\epsilon M_\omega)
            -(R+\epsilon M_\omega)^2=\epsilon M_b .
$$
Equation (2) at this order yields
$$
              d\mathcal W'_R(M_\omega)
                       =\mathcal W'_R(M_b)-J_\omega\mathcal W(R).    \tag{4}
$$
This step uses the oriented extension. For an arbitrary $\omega$ the operator $M_\omega$ need not be skew-adjoint.

On the spinor block $J_\omega R_S=c\rho(F_\omega)$. The marked Hessian of $Z_\omega$ is this same operator, since $F_\omega$ is even and the matrix is skew. The two marks have the same relative sign. Explicitly with a left odd parameter $\eta$ the left gradients of $\eta P,\eta Z_\omega$ both pull out $-\eta$, giving the marked blocks $-\eta M_b$ and $-\eta c\rho(F_\omega)$. Therefore, after the common insertion sign, the sum of the two loop terms is
$$
  \mathcal W'_R(M_b)+J_\omega\mathcal W(R_S)
    =d\mathcal W'_R(M_\omega)
                       +J_\omega\big(\mathcal W(R)+\mathcal W(R_S)\big).
                                                                    \tag{5}
$$

The second term on the right vanishes under $\pi_8$. The [initial total gauge wheel](../initial.md#order-one), restricted to external skew matrices, depends on colour only by products of the metric pairing. The bulk wheel has no gauge argument and contributes zero to its variation. The gauge identity is formal since it has at most six skew letters. One may put the undifferentiated slot of the common momentum determinant on the varied entry by conservation. Its metric partner then pairs $\partial A$ with $F_\omega$. This trace is completely symmetric in the four skew letters, by symmetry of the triple and cyclicity, and therefore has cyclic Lie degree four. All other metric factors and derivatives retain this factor. Substituting the actual metric currents for their independent copies intertwines both differentials, since these currents are gauge closed and transform by transport. It does not split the single fourth trace.

Project the first term of (5) to eight degree-two factors. This projection commutes with $d$, so the result is a boundary with a polynomial primitive. The construction uses neither an inverse spatial derivative nor a lift of $\omega$ to a one-form potential.

## Several marked vertices

There is a direct extension to every number of ordered differential-operator insertions in the same open hexagon. Let $D$ in this paragraph denote an odd derivation on the coefficients commuting with spatial derivatives, and let $R$ be any odd endomorphism-valued differential operator. Set
$$
        \mathcal K=DR-R^2,\qquad
        \nabla_{\rm End} H=DH-[R,H]
$$
with the graded commutator. Then
$$
 \begin{aligned}
       \nabla_{\rm End}^2 H &=D^2H-[\mathcal K,H],\\
       \nabla_{\rm End}\mathcal K &=D^2R,\\
                    D\mathcal W(R)&=\mathcal W'_R(\mathcal K).
 \end{aligned}
$$
The first two identities are the product rule and (graded) associativity. The last is (2).

For example let $dR=R^2$ initially. Perturb $d$ and $R$ by terms $t_i J_i,t_i M_i$, for even formal parameters and odd derivations and operators. Use indices $i=1,\ldots,n$ for the distinct marks. The linear and mixed quadratic curvature coefficients are
$$
 \begin{aligned}
  \mathcal K_i&=dM_i-[R,M_i]+J_iR,\\
  \mathcal K_{ij}&=J_iM_j+J_jM_i-M_iM_j-M_jM_i .
 \end{aligned}
$$
Write $\mathcal W_I$ for the derivative of the initial wheel in the directions $M_i$ with labels in $I$, and $\mathcal W'_I(H)$ for its further derivative in direction $H$. Extracting the square-free monomial on a set $I$ gives
$$
 d\mathcal W_I+
 \sum_{i\in I\,\mathrm{(marks)}}J_i\mathcal W_{I\setminus\{i\}}
 =
 \sum_{i\in I\,\mathrm{(marks)}}\mathcal W'_{I\setminus\{i\}}(\mathcal K_i)
 +
 \sum_{\substack{i<j,\ i,j\in I\\\mathrm{pairs\ of\ marks}}}
       \mathcal W'_{I\setminus\{i,j\}}(\mathcal K_{ij}).
$$
Higher prescribed coefficients in $D$ or $R$ can be included directly by expanding (2). For odd parameters take their left coefficients in a fixed order. In particular when $R$ is the tangent operator of the deformed differential on the gauge field with background fields independent, the curvature is the tangent of its square. This accounts for all multiple insertions on an open cycle with six vertices. It gives no identity discarding contacts with two independent loops or the real time rows of a mixed bulk and wall graph.

## Oriented signs and polynomial moments

There is an algebraic check of the face identity for symbols of any degree. Let $v_i$ be the seven simplex vertices in order, and let $a_i$ be the determinant of the six rows $(1,v_j)$ other than row $i$, multiplied by $(-1)^i$, starting at $i=0$. For an affine linear test $z$ and a formal variable $x$, integrate $z^r$ on each face and multiply the coefficient by $(5+r)!/r!$. By the monomial formula for simplex fractions the generating function of their oriented sum is
$$
 \frac{\displaystyle\sum_{i=0}^{6} a_i(1-x z(v_i))}
      {\displaystyle\prod_{j=0}^{6}(1-x z(v_j))}=0
       \qquad (i,j\ \text{label vertices}).
$$
The numerator is zero by expansion against a repeated column. Polarization in $z$ includes the ordered product of the seven shifted symbols entry by entry. In particular coincident scalar test values pose no problem. The [replay](oriented.py) checks the signs with nonzero face determinants, the first 24 normalized moments on three families, the rotations of the cyclic cut and the two left-gradient permutations.
