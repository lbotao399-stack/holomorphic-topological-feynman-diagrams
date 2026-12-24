# Scalar coefficients at every resonance

Let $T=2k-3$ with $k\ge7$. Take any ambient frame coefficient and restrict a global supported class first to the terms with **no nonlinear normal vector ghosts**, $h=0$. The remaining plane degree is $n=6+2R-a$ for frame degree $a$, and its weight is $2(T-R)$ by [the normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight). If this restriction is nonzero, its first nonzero normal index satisfies
$$
 \begin{array}{ll}
 T\ge19 & (R=1),\\
 T\ge12R+9+(R\bmod 2) & (R\ge2).
 \end{array}                                                     \tag{1}
$$
In particular the entire scalar restriction at orders eleven through seventeen is detected at index one. This assertion uses the first nonzero index only. It does not give vanishing of later coefficients in a class with nonzero index one.

## Elimination of index one

At index one the weight is $2(T-1)\ge20$ and the plane degree is $8-a$. At frame degree $a=0$ the [degree-eight theorem](plane-eight.md) removes both absolute rows. Every positive frame degree is at least three. The relative plane groups then vanish by the [low-degree calculation](../planar-six.md), including any row shifted by three. Thus index one vanishes for every global input. The calculation uses the [frame projection](toric.md#two-consequences-of-the-moving-frame) before specializing the spectrum. The remaining scalar image on the nonresonant open can only start at index at least two.

## Eigenvalue divisors

Take a first nonzero pair $(R,m)$ ordered by index and then by nonlinear length. Project the vector-valued coefficient onto any scalar component. In the notation of [the two limits](vertical.md#the-leading-scalar) write its value on traceless diagonal directions $B_i$ of positive indices $j_i$ as
$$
       \Phi(M)\prod_{i=1}^m\omega(M,B_i),\qquad
       \sum_{i=1}^m j_i=R .
$$
Here $M$ has eigenvalues $\lambda_1,\lambda_2,\lambda_3$ of sum zero, and $\omega(M,B)=\lambda_1 B_2-\lambda_2 B_1$ in diagonal coordinates. The leading tensor kills every noncommuting direction and every radial direction by [the normal Euler variation](companion.md#the-normal-euler-variation-and-the-translation-area). Its scalar $\Phi$ has degree $T-2R-2m$ with possible poles only at $\det M=0$.

Put $\Delta=(\lambda_2-\lambda_1)(\lambda_3-\lambda_1)(\lambda_3-\lambda_2)$. In the [companion test](companion.md#a-single-determinant-pole) the unscaled eigenvectors $(-1/\lambda_i,1,\lambda_i)$ have determinant $-\Delta/\det M$. Thus the product of their second entries after determinant-one normalization is $-\det M/\Delta$. The diagonal projection of the linear perturbation at fixed $c=-\det M$ is $\partial_b\lambda_i=\lambda_i/(3\lambda_i^2-b)$ for $b=\operatorname{tr}(M^2)/2$. Its area with $M$ is $-3\det M/\Delta$. Projecting each perturbation $(y^2)^{3j+1}e_3$ multiplies this linear projection by
$$
             \frac{(3j+1)!}{(j+1)!j!^2}
                        \left(-\frac{\det M}{\Delta}\right)^j .
$$
The tested coefficient is therefore a nonzero constant times
$$
                    \left(\frac{\det M}{\Delta}\right)^{R+m}\Phi(M).
$$
It is regular on all invertible companion matrices, including the nondiagonal ones. Hence $\Phi$ vanishes to order at least $R+m$ on each of the three repeated-root lines.

At a distinct [cyclic resonance](resonances.md#a-normal-lie-algebra-on-a-spectral-chart) of primitive spectrum $(N-l,-N,l)$, take the lifted Hamiltonians
$$
 A=P^N,\qquad B_s=P^sQ^{s+N},\qquad H_j=P^{j+1}Q^{j+1}.
$$
Here $N\ge3$, $s\ge0$ and $j\ge1$. In the diagonal family
$$
 \begin{aligned}
 [M,A]&=\epsilon A,&[M,B_s]&=-\epsilon B_s,&
 \epsilon&=N\lambda_1+(N-l)\lambda_2,\\
 [A,B_s]&=N(s+N)H_{s+N-2}.
 \end{aligned}
$$
Every $H_j$ is independent of the radial direction since its second component is zero. Use $B=\sum_s z_s B_s$ and $L=\sum_{1\le j<N-2} w_j H_j$, with a finite cutoff containing all the required indices. Give the formal coefficients $\zeta,z_s$ degree one and the $w_j$ degree two. For $\epsilon\ne0$, conjugate $Y=M+\zeta A+B+L$ by the exponential of $(\zeta A-B)/\epsilon$. The degree-one part cancels and the degree-two term is
$$
                          L+\frac{\zeta}{\epsilon}[A,B].
$$
The scalar restriction is invariant under this conjugation. Its part of degree $2m$ is given by the leading tensor on these degree-two inputs, since all shorter tensors vanish on arbitrary nonlinear fields. The latter fact follows inductively by volume-preserving invariance and diagonal projection at the generic matrix. The total Taylor index is preserved, as the bracket adds Taylor order minus one. In each monomial the $w_j$ select the low slots and the $z_s$ the remaining slots without mixing. The original coefficient is regular at $\epsilon=0$. Consequently $\Phi$ vanishes on this line to order at least
$$
                   \#\{i:j_i\ge N-2\}.                            \tag{2}
$$
For fixed $N$ there are $3\varphi(N)$ such lines, all distinct and disjoint from the repeated-root lines away from zero, by [the primitive spectrum count](companion.md#resonant-spectra).

## The rank-two limit at index one

In [the vertical tests](vertical.md#the-axis-and-two-horizontal-variables) a term of order $\lambda^{-q}$ at the vanishing eigenvalue requires symmetric counts $\sigma_D=m-q$ and $\sigma_C=2m-q$. For $R\ge2$ the [vertical puncture argument](vertical.md#the-vertical-puncture) excludes $\sigma_D<0$ unchanged, since the nonzero exponent there is $T-R$ by [the uniform bound](eight-pencil.md).

At $R=1$ one has $m=1$. Negative $\sigma_D$ requires $q=3$, $\sigma_C=-1$. In the second algebra the puncture class at extra count zero is a multiple of
$$
                  \mu^{T-1}a^{-1} c_{01}.
$$
Here $a$ is the constant vertical field coefficient and $c_{ij}$ the odd coefficient of $C_{ij}$. Include all $C_{i0}$ and allow $\mu$ to vary, keeping the filtration through one extra letter of the vertical calculation. The derivative of the displayed coefficient on the puncture is detected by
$$
                     (T-1)\mu^{T-2}c_{10}c_{01}
$$
up to sign. It survives there by the same restricted substitution, where every boundary for the count-preserving differential contains $da/a$. The next symmetric count is now zero. Its ordinary degree-two cohomology with one extra letter vanishes. Indeed the two exterior slots must be one $C_{i0}$ and one $C_{j1}$. Closure makes their pairing invariant under $D_{00}$, which lowers the first label with that label as multiplier. It annihilates $C_{00}$ and acts onto the second module, forcing the pairing at $i=0$ to vanish. Induction on $i$ proves zero. Thus the puncture class in this degree maps injectively to supported cohomology by the connecting map. Compatibility of that map with the first filtration differential follows from the ordinary-to-puncture cone. The obstruction to lifting is nonzero also with support. This excludes negative $\sigma_D$ at $R=1$.

## Three low symmetric counts at arbitrary index

In the first vertical algebra write $D_j(A)$ for the field with coefficient $A(t)$ in place of $t^i$ in $D_{ij}$. Thus
$$
       [D_j(A),D_l(B)]=D_{j+l}\big((j+1)AB'-(l+1)A'B\big).
$$
For $R>0$ and symmetric count $s\ge0$ the ordinary cohomology computes the supported one by the puncture calculation. We prove that at exterior degree two and total second label $R$ it vanishes for
$$
                  s=0,1\quad(R\ge1),\qquad s=2\quad(R\ge2).        \tag{3}
$$

Insert $e=D_{00}$ into a two-cocycle. The remaining expression $I(X;Y,\ldots,Y)$ is a constant-coefficient differential expression in one vector and $s$ symmetric fields at $t=0$. Its derivative degree is $R+s+2$. Use square brackets around such expressions for the quotient by total $t$ derivatives. The vector at label zero must be differentiated since the expression vanishes on a second $e$.

Here is the reduction to this quotient. Write the cocycle as $e^*\wedge I+J$ where $e^*$ reads the undifferentiated vector of label zero and $J$ vanishes on $e$. Inserting $e$ into the differential of $J$ gives $-\partial_tJ$. In the first term the bracket with $e$ contributes the total derivatives $-\partial_t(X_0 I(Z))+\partial_t(Z_0 I(X))$, with the symmetric fields suppressed. The equation in the quotient is therefore
$$
 \left[I([X,Z];Y)+
          \sum_{\mathrm{symmetric\ slots}} I(Z;\ldots,[X,Y],\ldots)
          -\sum_{\mathrm{symmetric\ slots}} I(X;\ldots,[Z,Y],\ldots)\right]=0.
                                                                    \tag{4}
$$
Adding the coboundary of $e^*\wedge C(Y)$ changes this expression for $[I]$ by the action on the symmetric arguments of $[C]$, up to the overall differential sign. If $[I]=0$, remove $I$ itself by a coboundary of a cochain vanishing on $e$: a total derivative is multiplication by the sum of momenta and division preserves the mandatory vector momentum factor when $s>0$. For $s=0$ the degree $R+2$ leaves a derivative after division. Then $\partial_t J=0$ gives $J=0$ by injectivity of multiplication by total momentum. This proves sufficiency of the quotient test and already gives (3) for $s=0$.

For $s=1$ let $n=R+3$. Integration by parts gives
$$
              [I(D_j(B);D_{R-j}(F))]=b_j[B^{(n)}F].
$$
Take the first vector in (4) of label zero, the second of label $j$, with momenta $p,q$ and symmetric momentum $r=-p-q$. The equation is
$$
 b_j\big((q-(j+1)p)(p+q)^n+(r-(R-j+1)p)q^n\big)
       -b_0\big((j+1)r-(R-j+1)q\big)p^n=0.
$$
The value at $q=0$ gives $b_j=b_0$. At $j=0$ the coefficient of $p^2q^{n-1}$ gives $n(n-3)b_0/2=0$. Since $n\ge4$ all coefficients vanish.

### Two symmetric arguments

For $s=2$ first use label zero on the vector, labels $l,m$ on the symmetric fields, $l+m=R$. A vector $D_0(A)$ acts on a coefficient of label $l$ by $L_A^\lambda F=AF'+\lambda A'F$ with $\lambda=-l-1$. Move all derivatives off the second symmetric argument $G$. The expression is $[G\,c(A)F]$ for an operator with target weight $\mu=m+2$, since pairing against $G$ gives total weight one. Set $k=\mu-\lambda=R+3\ge5$ locally in this calculation. Then
$$
                     c(A)=\sum_{i=1}^{k+1}a_i A^{(i)}\partial_t^{k+1-i}.
$$
By (4), $c([A,B])=A\cdot c(B)-B\cdot c(A)$ for $A\cdot D=L_A^\mu D-DL_A^\lambda$. The integration-by-parts representative is unique since the expression has no derivatives on $G$. Taking $A=t$ and using homogeneity gives $B\cdot(a_1\partial_t^k)=0$. The coefficients of $B''$ and $B'''$ in $B\cdot\partial_t^k$ cannot both vanish, hence $a_1=0$.

For $i,j\ge2$ with $i+j-1\le k+1$ the coefficients of $A^{(i)}B^{(j)}$ give
$$
 \begin{aligned}
 g(i,j)a_{i+j-1}&=f(j,i)a_i-f(i,j)a_j,\\
 g(i,j)&=\binom{i+j-1}i-\binom{i+j-1}j,\\
 f(i,j)&=\binom{k+1-j}i+\lambda\binom{k+1-j}{i-1}.
 \end{aligned}                                                     \tag{5}
$$
The equations $i=2$, $j\ge3$ determine all higher coefficients from $a_2,a_3$. Put
$$
 d=2\lambda+k-1,\qquad
 W=(k-1)(3\lambda+k-2)a_2-3d a_3.
$$
After substitution the left minus right sides of (5) at $(3,4)$ and, for $k\ge7$, at $(4,5)$ are respectively
$$
 \begin{aligned}
 &\frac{(k-4)(k-3)(k-2)}{432}(d^2-3k-1)W,\\
 &\frac{(k-6)(k-5)(k-4)(k-3)(k-2)}{172800}(d-2)
     \big((d-1)(d+1)(d+2)-20(d^2-3k-1)\big) W .
 \end{aligned}
$$
These identities follow also by [rational interpolation](scalar-multiplicity.py): the recurrence through $a_8$ has degree at most eleven in each variable separately and the two coordinate choices of $(a_2,a_3)$ suffice. At $k=5$ one has $|d|\le2$, and at $k=6$ the integer $d$ cannot have square nineteen. At $k\ge7$ the second expression forces $W=0$ whenever $d^2=3k+1$. Thus $W=0$ always. Its kernel is one-dimensional and contains the nonzero coefficient pair of $A\cdot\partial_t^k$. This proves exactness on the label-zero vector. Subtract the corresponding integrated coboundary, symmetrizing the primitive in $F,G$.

For a positive vector label $j$, with $j+l+m=R$, equation (4) now says that the remaining expression is invariant under every $D_0(A)$. Moving derivatives off $G$ gives a bilinear operator of order $n=R+4$ on two inputs of weights $\lambda=-j-1$, $\mu=-l-1$. Denote its coefficients by $\binom ni b_i$ when the first input is differentiated $i$ times. For $0\le i<t\le n$, put $r=t-i+1$. The coefficient of $A^{(r)}$ in equivariance gives
$$
                   (i+\lambda r)b_t+(n-t+\mu r)b_i=0.
$$
Taking $i=0$ determines all $b_t$ from $b_0$ and gives $b_n=-\mu b_0/\lambda$. Taking $t=n$ next, a nonzero $b_0$ would require
$$
               \frac{n-i}{i+1}+\frac{i}{n-i+1}=-\lambda-\mu
                         \qquad (1\le i<n).
$$
The values at one and two differ by $(n-3)(n+1)(n+2)/(6n(n-1))$, which is nonzero. This proves (3).

## Degree bound

Take $S=2$ for $R=1$ and $S=3$ otherwise. The vertical calculation now requires $q\le m-S$ at every eigenvalue. Consequently $(\det M)^{m-S}\Phi$ is polynomial, also when $m-S<0$. Neither the three repeated-root lines nor the other resonant lines are eigenvalue-zero lines. Counting their multiplicities yields
$$
     T-2R+m-3S
      \ \ge\ 3(R+m)+3\sum_{i=1}^m\sum_{N=3}^{j_i+2}\varphi(N).
$$
For $R=1$ this gives $T\ge19$. At $T=19$ the polynomial $(\det M)^{-1}\Phi$ must be a scalar multiple of $\Delta^2$ times the product of the six distinct cubic line equations. For each $j\ge1$,
$$
               2+3\sum_{N=3}^{j+2}\varphi(N)\ge 7j+(j\bmod2).
$$
This holds at $j=1,2,3,4$ directly and thereafter follows from $\varphi(N)\ge4$ for $N\ge7$, by the prime-power formula. Summing gives (1). No existence of a global class at the lower bound is asserted.

Run `python3 -IB scalar-multiplicity.py | cmp - scalar-multiplicity.log` for the [coefficient, eigenframe and degree checks](scalar-multiplicity.log).

## Scalar vanishing through order twenty

On the [nonresonant invertible open](generic.md) the scalar restriction vanishes for every $7\le k\le20$. In particular the two new orders have the following parameters. The Taylor cutoff is $5T+50$.

| $k$ | $T$ | Cutoff | Plane weight at $R=1$ |
|---:|---:|---:|---:|
| 19 | 35 | 225 | 68 |
| 20 | 37 | 235 | 72 |

In every frame, index zero vanishes by the [linear test](planar-low.md) and index one by [degree eight](plane-eight.md) and the lower plane degrees. If the first nonzero index were two, the [coupled axis equations](scalar-axis.md) would give $T\ge39$. For $R\ge3$ the minimum of $12R+9+(R\bmod 2)$ is $46$. Both contradict $T\le37$.

This computation tests the global supported class. On the ordered determinant-normalized affine cover the [positive-index comparison](generic.md#forgetting-the-plane-support-in-positive-index) identifies the detecting groups at zero plane constant with constant diagonal complexes tensored with regular functions of the spectrum. There is no torsion on this open. Vanishing over the fraction field therefore eliminates the entire scalar image there, including all jets in the cutoff. The normalized trace over the finite cover descends this vanishing. The argument leaves the special spectra at positive exterior count open.

## Scalar vanishing through order twenty-five

On the same open, index two cannot be the first nonzero scalar index at **any** order. Indeed the [two-axis calculation](scalar-axis.md) first requires $T\ge39$. The plane weight is then $2(T-2)\ge74$ and its degree is $10-a$, where $a$ is the ambient frame degree. At $a=0$ apply the [degree-ten theorem](plane-ten/) of the independent reviewer. At $a>0$ the degree is at most seven, so the [degree-seven calculation](plane-seven.md) and [lower degrees](../planar-six.md) apply, including the absolute rows.

At $R\ge3$ let $s=m-q$ for the pole of order $q$ on the vertical axis, with $m$ the length of the first coefficient. Under the determinant-one interchange of the horizontal directions the sign is $(-1)^{R+T-2R-s}$ by the [axis action](scalar-axis.md#keep-the-horizontal-difference-field). For odd $R$, $s$ must be even. Thus the bound $s\ge3$ improves to $s\ge4$ there. Substitution in the [degree inequality](#degree-bound) yields
$$
 T\ge 12R+9+4(R\bmod 2)\ge 49,\qquad R\ge3.
$$
In particular, at $R=3$ the partitions $3$, $2+1$, $1+1+1$ require $T\ge53,49,51$ respectively. The even indices start at $R=4$, requiring $T\ge57$.

| Order $k$ | $T=2k-3$ | Cutoff $5T+50$ | Plane weight at index two |
|---:|---:|---:|---:|
| 21 | 39 | 245 | 74 |
| 22 | 41 | 255 | 78 |
| 23 | 43 | 265 | 82 |
| 24 | 45 | 275 | 86 |
| 25 | 47 | 285 | 90 |

No scalar coefficient remains in any frame. As [above](#scalar-vanishing-through-order-twenty) the ordered comparison is torsion-free on the nonresonant open. The normalized trace removes the ordering and determinant normalization. This conclusion leaves the resonant fibres and positive ghost counts to their own tests.
