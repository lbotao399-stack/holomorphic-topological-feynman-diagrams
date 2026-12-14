# Evaluation of the positive projective integrals

The [Fourier transform](README.md#the-ordered-height-transform) produces a sum of reciprocal products in positive projective coordinates. For a square matrix \(A\) of size \(d\), let \(\Delta\) be the simplex \(x_i>0,\ \sum x_i=1\), with coordinates \(x_2,\ldots,x_d\). For positive entries define
\[
 J(A)=\int_\Delta \frac{\det A}{\prod_i (Ax)_i}\,dx_2\cdots dx_d.
\]
The determinant is signed, and \(J=1\) in size one. The integrand is the pullback of the wedge of \(d\log(y_i/y_1)\) for \(i=2,\ldots,d\) at \(y=Ax\). In the even calculation one can equally work on the section with last coordinate fixed at one, by the homogeneous Jacobian. [prepare.py](prepare.py) divides each term coefficient by this determinant, retaining the sign even when sorting the rows.

Some matrices have zero entries. The **same** inward displacement \(x\mapsto x+\delta\mathbf 1\) on \(\Delta\) is used for every term of a sum. It corresponds to \(A(\delta)=A+\delta(A\mathbf 1)\mathbf 1^{\mathsf T}\). The extra factor \(1+d\delta\) in its determinant is exactly the Jacobian factor from the displaced section. Indeed the displaced projective simplex consists of the points \(x_i>\delta/(1+d\delta)\). Thus as \(\delta\downarrow0\) the sum of the \(J\)'s, with their coefficients, tends to the absolutely convergent integral. Individual divergent logarithms are allowed.

## The differential identity

For a differentiable path of positive matrices let \(A_{ij}\) mean deletion of row \(i\) and column \(j\). Then
\[
 \frac{dJ(A)}{d\delta}
 =\sum_{i,j}(-1)^{i+j}
 J(A_{ij})\frac{(\det A_{ij})'}{\det A_{ij}}.
 \tag{1}
\]
A fraction at a zero of the minor is interpreted after cancellation with the determinant in \(J\).

For the proof use the closed form \(\det[y,dy,\ldots,dy]/\prod_i y_i\), where evaluation on ordered tangent vectors uses those vectors as successive columns once. Its derivative under motion of the simplex integrates by Stokes to the boundary integral with velocity in the first tangent slot. On \(x_j=0\) the relation \(\sum_i C_{ij} y_i=0\) holds for the cofactors \(C_{ij}=(-1)^{i+j}\det A_{ij}\). Moving the velocity before \(y\) contributes a minus. Expansion in this column gives \((-1)^{j-1}\sum_i C_{ij}y_i'\) times the standard remaining simplex density. The boundary orientation gives another \((-1)^{j-1}\). Substitution of \(\sum_i C_{ij}y_i'=-\sum_i C'_{ij} y_i\) proves (1).

Normalize rows by their **original** sums. Every descendant is then \(R+\delta\mathbf1\mathbf1^{\mathsf T}\) where \(R\ge0\) has row sums at most one. Its determinant is a constant times \(a+b\delta\), since the shift has rank one. [simplex.cpp](simplex.cpp) stores integers for the rows and the inherited row sums, reduces \(a,b\) to coprime integers, and checks \(|b|\le32|a|\) whenever \(a\ne0\). Constant minors give zero contribution in (1). Top matrices have \(b=d a\) and nonzero \(a\). Repeated matrices up to row or column permutation are combined with the two permutation signs. An odd automorphism kills the entire path. This recursion uses only integer arithmetic and division toward zero. The compile flag -ftrapv checks signed overflow in the fixed-point arithmetic.

## Regular steps

Each stored number represents an integer times \(\varepsilon=2^{-84}\). An integer division introduces absolute error at most \(\varepsilon\). Retain degrees 0 through \(N=126\). Each new interval uses \(0\le t\le1\). For a minor write \(V\) for its own \(J\) times the indicated factor. Sums over minors below include their cofactor signs.

1. Start at \(\delta=\infty\) with \(1/\delta=t/2\). The initial values are zero in size above one by the rank-one limit, and one in size one. Here \(V=2bJ/(2b+a t)\) and \(t\,dJ/dt=-\sum V_{\rm minor}\).
2. For \(c=2,1,\ldots,1/128\) in successive halves, use \(\delta=c(1-t/2)\). Here \(V=cbJ/(a+cb-cb t/2)\) and \(dJ/dt=-\sum V_{\rm minor}/2\). This ends at \(h=1/256\).

These relations determine the \(J\) coefficients by dividing the indicated sums by \(k\) or \(2k\) in degree \(k>0\). For \(V=CJ/(A+B t)\) multiply through. If \(|A|\ge|B|\) solve \(A V_k=CJ_k-B V_{k-1}\) forward. Otherwise put \(V_N=0\) and solve toward lower degrees. This avoids numerical division at a removable pole, even when \(A=0\). In either direction the propagated coefficient is multiplied by a factor of absolute value at most one, and the \(J\) error by at most two.

Here are uniform absolute bounds, implemented as fractions in [certify.py](certify.py). For \(d\le5\) use
\[
 T_{d,k}=d^2 6^{d-1}\binom{k+d-1}{d-1}\,2^{-k},
 \qquad T_{0,k}=0.
\]
Then \(|V_k|\le T_{d,k}\). To see this write
\(b_*= \partial_\delta\det(R+\delta\mathbf1\mathbf1^{\mathsf T})\)
for the actual determinant slope. On a halving step,
\[
 V(t)=c b_* \int_\Delta\prod_i\big((Rx)_i+c-ct/2\big)^{-1}dx .
\]
Each reciprocal has coefficient ratio at most \(1/2\). The constant term in absolute value is bounded by \(d\log^{d-1}(1+1/c)\). Indeed expand the slope by replacing one row at a time by ones. Bound \(c/((Rx)_i+c)\) by one in the replaced row. The corresponding determinant is exactly the absolute affine Jacobian, up to sign, to the other \(d-1\) coordinates \((Rx)_j\in[0,1]\). A singular Jacobian contributes zero. This proves the bound since \(\log129<6\). On the initial step the formula is instead
\[
 V(t)=(t/2)^{d-1} b_*
 \int_\Delta \prod_i(1+(Rx)_i t/2)^{-1}dx .
\]
The same bound follows by \(|b_*|\le d^2\), using expansion into minors with row sums at most one.

Let \(e_d\) bound the input value error in size \(d\) and \(v_d\) bound the uniform \(V\)-coefficient error on the new step. Start with all \(e_d=0\). On each step put \(v_0=0\), then for increasing \(d\) perform
\[
 \begin{split}
 e_d&\leftarrow e_d+d^2\left(\Big(\sum_{k=1}^N1/k\Big)v_{d-1}
       +3 T_{d-1,N}/(N+1)\right)+N\varepsilon,\\
 v_d&=2e_d+(N+1)\varepsilon+T_{d,N}.
 \end{split}
\]
The first line bounds the sum of all coefficient errors in \(J\), including the tail at \(t=1\). The tail uses the coefficient bound above, whose successive ratios for \(k\ge N\) are below \(2/3\). The second line sums the forward or backward recurrence errors and includes the possible discarded final \(V_N\).

## The logarithmic endpoint

Write \(y=\delta/h\), \(L=\log y\) and
\[
 J=\sum_{k\ge0}y^k P_k(L),\qquad
 V=\frac{by}{256a+by}J=\sum_{k\ge0}y^k Q_k(L).
\]
The degrees in \(L\) are at most \(d-1\). Solve
\[
 (k+\partial_L)P_k=\sum Q_{{\rm minor},k}
\]
from highest degree downward. At zero integrate the polynomial, and fix \(P_0(0)=J(h)-\sum_{k\ge1}P_k(0)\). For \(a=0\), take \(Q=P\). Otherwise \(Q_0=0\) and \(Q_k=b(P_{k-1}-Q_{k-1})/(256a)\). Thus the expressions solve (1) by induction in the matrix size, matching the regular values at \(y=1\).

Use the polynomial norm \(\sum_j j!|[L^j]P|\) and the series norm \(\sum_k4^k\|P_k\|\). Differentiation and zero-constant integration have norm at most one on polynomials. The inverse for \(k\ge1\) is a finite geometric sum in \(-\partial_L/k\) divided by \(k\), of norm at most \(d/k\). In the series norm the multiplier taking \(J\) to \(V\) costs at most one, since \(4|b/(256a)|\le1/2\) when \(a\ne0\). Also \(|J(h)|\le12^{d-1}\). Indeed the log-ratio image lies in \([-\log257,\log257]^{d-1}\) and the projective linear map is injective for invertible matrices. Singular matrices give zero. The series norms are therefore bounded recursively by
\[
 M_0=0,\qquad M_d=12^{d-1}+(1+2d)d^2 M_{d-1}.
\]
This proves convergence and bounds the tail in the constant reconstruction. The factor two covers the use of positive powers to fix the degree-zero integration constant.

For \(K=48\) retained positive powers, start \(v_0=0\) and perform, in increasing size,
\[
 \begin{split}
 e_d&\leftarrow e_d+(1+2d)\left(d^2 v_{d-1}
                  +(K+1)d!\varepsilon\right)+M_d\,4^{-K-1},\\
 v_d&= e_d+2(K+1)d!\varepsilon .
 \end{split}
\]
These now bound the sums of coefficient errors in the polynomial norm, without \(4^k\) weights, through the stored order. In the first line the rounding residual in the normalized equation \( (1+\partial_L/k)P_k=\sum Q_{{\rm minor},k}/k \) for \(k>0\) costs at most \(d!\varepsilon\) before its inverse of norm at most \(d\). At zero, the rounded polynomial antiderivative costs at most \(d!\varepsilon\). In the second line the recurrence ratio for \(a\ne0\) is at most \(1/8\), including when propagating the rounding errors. For \(a=0\) no division is needed. The propagated \(e_d\) are all less than \(10^{-11}\).

Finally, for each graph the sum is convergent, so its degree-zero polynomial in \(\log y\) is constant. Summing the reconstructed constants with their integer multiplicities suffices. The four columns of [volumes.txt](volumes.txt) give order, graph code, sum of absolute multiplicities after symmetry reduction and this signed sum in units of \(2^{-84}\). Multiply the third column by \(e_d\) to bound its unscaled real error before the explicit Fourier normalization and lattice test.
