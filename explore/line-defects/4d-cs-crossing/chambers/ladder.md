# Wilson ladders at arbitrary angle, length and derivative orders

Use the [ordered chamber convention](README.md). There
are $n-1$ rungs for any $n\ge2$ and $n-2$ consecutive
squares. At the left end the two slots of line A attach
to the upper and lower vertices. At the right end the
two slots of B attach to the upper and lower vertices.
Every rail edge points from left to right including
the four spokes, each rung from upper to lower. Use
bulk triples in the order incoming rail, rung, outgoing
rail. Number rail pairs from 1 to $n$, and put rung
$i$ between pairs $i$ and $i+1$. Thus the graph has
$2n-2$ bulk vertices, $3n-1$ edges and ordinary order
$n+1$.

We compute **every individual chamber of this family**
by a finite formula at all transverse angles. Its weight
in iterated integrals is at most $2n-1$, with a fixed
alphabet at each angle independent of $n$ and of all
four derivative orders. The formula includes an
ordinary differentiation of order $n-1$, arising from
an exact rotation of the internal Gaussian chain.
In particular the [fifth-order calculation](fifth.md)
is the $n=4$ case, including all its jets and both
signs of the angle parameter.

## 1. Formula

Write $Z=z_A-z_B$, $\theta\in(0,\pi)$, $c=\cos\theta$,
$s=\sin\theta$. Assign slot derivatives
$(j_1,j_2,j_3,j_4)$ in the fixed upper and lower
attachment order on A then B, even if the path ordering
is reversed. Write $J=\sum j_i$, $J_A=j_1+j_2$.
Set $\eta=1$ when the two orders agree on upper versus
lower, and $-1$ when they disagree. Use
$$
 F(z)=\int_{x,y>0}e^{-x^2-y^2+2zxy}\,dx\,dy
     =\frac{\pi+2\arcsin z}{4\sqrt{1-z^2}}\qquad (|z|<1).
$$
This equality follows by $y=xu$ and an elementary
quadratic integral.

Use resistances, the reciprocals of the original heat
parameters. Let $a_i$ be the sum of the two resistances
on rail pair $i$, $b_i$ the resistance of rung $i$,
and $b_0=b_n=0$. Write $t$ for the diagonal matrix
of all individual resistances. Form the symmetric
tridiagonal matrix and its inverse
$$
 Q_{ii}=a_i+b_{i-1}+b_i,\qquad Q_{i,i+1}=-b_i,\qquad
                      H=Q^{-1}.
$$
Write $T=\det Q$ and $U_A,U_B$ for the principal
minors omitting the first or last index respectively.
Define
$$
         \rho=\frac{H_{1n}}{\sqrt{H_{11}H_{nn}}}
              =\frac{\prod_{i=1}^{n-1} b_i}{\sqrt{U_A U_B}} .
$$
Let $l_i$ denote the positive shares of the unit
current at the four specified slots. They are given
explicitly in Section 4. The answer is
$$
 \boxed{\displaystyle
 \frac{(-1)^{J_A}(n+J)!}{8^{n-1}\pi^n Z^{n+1+J}}
 \int_{\sum t_e=1}
   \frac{\prod_{i=1}^4 l_i^{j_i}}{T^2\sqrt{U_A U_B}}\,
   \partial_\theta^{\,n-1}
        \big[s F(\eta \rho c)\big]\,dt .}                      \tag{1}
$$
The elementary simplex measure omits one coordinate.
Here the indicated derivative is inside the formula
at fixed resistances. Section 4 removes the determinants
and all variable square roots from the measure.
Section 5 integrates every remaining variable.

For $n=4$ take the positive weight of
[the two-square formula](fifth.md#1-resistance-density).
At general angle multiply it by
$$
       \frac12\left[\eta s^2 F'''(\eta\rho c)
                                -c F''(\eta\rho c)/\rho\right].
                                                               \tag{2}
$$
Indeed $(1-z^2)F'=zF+1/2$ gives
$\partial_\theta^3[sF(\eta\rho c)]$ equal to
$2\rho(1-\rho^2)$ times (2).
The minor identity $U_A U_B-(\prod b_i)^2
=T\det Q_{2:n-1,2:n-1}$ follows by eliminating the
interior block. At the right angle (2) reduces to
$\eta$. The triple order here differs from the one
in the cited calculation by four transpositions, so
the signs agree.

## 2. Conditioning on the two ordered gaps

Let $K$ have $n$ rows. A combination with coefficients
$\lambda_i$ represents the flows
$(\lambda_i,-\lambda_i)$ on rail pair $i$ and
$\lambda_i-\lambda_{i+1}$ on rung $i$. Append the
path $P$ along all upper rails to get the matrix $C$.
With both pairs of slots tied for the spectral network
these are the closed flows, then the closed flows
and a unit transfer. They give integral bases by
reading the total flux and the lower rail currents.
Thus
$$
       Q=KtK^t,\qquad G=CtC^t,\qquad U=\det G .
$$
With $Z$ factored out, the spectral means divided by
their edge resistances are $C^tG^{-1}_{:n+1}$, the
unit-voltage current. Its total flow is $T/U$.
These follow by imposing zero cycle drops and unit
path drop. As in [the two-square proof](fifth.md#1-resistance-density)
the complementary incidence determinants have unit
absolute value on the supporting trees. Thus the
spectral Gaussian gives
$\prod t_e\,e^{-|Z|^2T/U}/U$ in the prescribed
normalized measure. Purely barred centered moments
vanish. All means and currents used below are real
when the external spectral factor is removed.

Use the oblique coordinates of the chamber proof.
Write $L$ for the A parameter of the upper slot minus
the lower one and $M$ for the B parameter of the
**lower** slot minus the upper. Thus
$\operatorname{sign}(LM)=-\eta$. Use one parameter
per line besides its gap, with unit absolute
Jacobian. For the real edge displacements divided
by the respective resistances denote the two lists
by $X,Y$. At fixed $L,M$ they satisfy
$$
                    Kt X=L e_1,\qquad Kt Y=M e_n,
$$
where $e_i$ is the corresponding unit column.
These are exactly the constraints on edge differences.
Indeed the shifts at fixed gaps have dimension
$2n-1$ per axis with one grounded line and the other
tied. Their incidence image has that rank, the
dimension remaining after the $n$ independent
constraints.

The conditional means are $K^t H e_1 L,K^t H e_n M$,
and the covariance in the two axes is
$$
       \frac{1}{2s^2}
       \begin{pmatrix}1&-c\\-c&1\end{pmatrix}
                         \otimes(t^{-1}-K^t H K).
$$
Indeed the displayed means solve the constraints and
are orthogonal to all variations for the resistance
form. The inverse on variations gives the second
factor, as is checked on the cycle and incidence
bases. The scalar Gaussian weight including the
two gap densities is
$$
  \frac{\pi^{2n-1}\prod t_e}{s^{2n-1} T}
          e^{-H_{11}L^2-H_{nn}M^2-2c H_{1n} LM}\,dL\,dM.
                                                               \tag{3}
$$
Both axes have the same variation space, so the
two-by-two metric contributes $s^{-(2n-1)}$.
The remaining determinant is the ordinary grounded
one with both pairs tied and a single ground, giving
$T/\prod t_e$.

### Reducing the exterior coefficient

Order edges by rail pair (upper first), following each
pair immediately by its next rung when present.
Introduce odd variables $\psi_e$ for the auxiliary edge
columns and let
$$
     W=C\operatorname{diag}(\psi)C^t
      =\begin{pmatrix} W_0&w\\w^t&w_*\end{pmatrix}.
$$
The $2n-1$ tridiagonal entries of $W_0$ in alternating
diagonal, off-diagonal order form a list $\omega$.
Its entries are those of $Q$ with resistances replaced
by the odd variables. The $n$ entries of $w$ are the
upper rail generators, and $w_*=\mathbf1^tw$. The
change from the edge list to $(\omega,w)$ has determinant
$-1$. Indeed after using the off-diagonals for the
negative rung generators and the last block for the
upper rails, the remaining diagonals select the lower
rails. Moving the upper rails to the end costs parity
$n$, and the negative rungs cost parity $n-1$.

For the exterior calculation remove the internal and
Wilson incidence columns. These columns still include
the gap differentials, since conditioning fixed only
the Gaussian values. The residual rows on the two
horizontal axes are the last $n-1$ and first $n-1$
rows of $K$ respectively. On the spectral axis use
$C$. This follows from complementary incidence minors
as in [the two-square determinant](fifth.md#an-exterior-identity).
Strip off $2^{n+1}\bar Z^{n+1}$.
Thus the spectral product uses all $n+1$ entries of
$W G^{-1}_{:n+1}$. For the horizontal product use the
following formal Gaussian on a chain of $n$ two-vectors
$V_i=(A_i,B_i)^t$:
$$
 \mathbb E A=H e_1 L,\qquad \mathbb E B=H e_n M,\qquad
 \operatorname{cov}(V_i,V_j)=H_{ij}\Sigma,\qquad
 \Sigma=-\frac{1}{2s^2}\begin{pmatrix}1&-c\\-c&1\end{pmatrix}.
                                                               \tag{4}
$$
This is a rule for finite polynomial moments by
pairings, not an integral over a negative real
quadratic form. In fact the diagonal $t^{-1}$ part
of each genuine conditional covariance above is killed
by $\psi_e^2=0$, even for a cross pairing. This leaves
exactly the moments (4) after applying $K^t$ on the
edge rows. The horizontal form is therefore
$$
                  \mathbb E\left[
                  \prod_{i=2}^{n}(W_0 A)_i
                  \prod_{i=1}^{n-1}(W_0 B)_i\right] .           \tag{5}
$$
All products have increasing indices.

Contract (5) by the even tridiagonal entries of $Q$
in the order of $\omega$. A mean row gives zero under
this contraction since $QH=1$ and the corresponding
end index is absent. Every contracted pair uses an
entry of $W_0 H W_0$, whose contraction is
$QH W_0-W_0H Q=0$. Thus (5) is a scalar times
$\iota_Q(\omega_1\cdots\omega_{2n-1})$. To recover
that scalar omit the first off-diagonal. The omitted
coefficient of the latter form is $b_1$. In (5) use
the first diagonal on the $B_1$ row, then interleave
the other rows in pairs starting at index two.
The remaining coefficient matrix is block lower
triangular, giving the scalar
$$
           \frac{(-1)^{\binom n2}}{b_1}
            \mathbb E\left[B_1 A_n
                 \prod_{i=2}^{n-1}\det(V_i,V_{i+1})\right].
                                                               \tag{6}
$$
The sign counts $n-1$ crossings for row $B_1$ and
$\binom{n-1}{2}$ for the interleaving.

It remains to multiply the contracted volume by the
spectral product. Write $G$ in blocks $Q,g,g^t,r$,
where $r=\mathbf1^tg$. Call its last inverse column
$(u,v)^t$ in block notation. The spectral factor must
use exactly one further $\omega$ entry evaluated at
$Q$, and all $w$ entries. Its determinant with the
$w$ entries first is
$$
 \det\begin{pmatrix}
        v\,1_n& Q u\\ (u+v\mathbf1)^t&0
     \end{pmatrix}
     =-v^{n-1}(u+v\mathbf1)^tQ u=v^n=(T/U)^n .
$$
Moving that last column ahead of the $w$ entries
gives $(-1)^n$.


## 3. The rotation and normalization

Set $f=H_{1n}$. For (4) we claim
$$
 \mathbb E\left[B_1 A_n
      \prod_{i=2}^{n-1}\det(V_i,V_{i+1})\right]
 =
 \frac{f\,e^{2cfLM}}{(2s)^{n-2} 2s^2\prod_{i=2}^{n-1} b_i}
           \partial_\theta^{\,n-1}
                      \left[s e^{-2cfLM}\right].              \tag{7}
$$

Take commuting square-zero variables $z_2,\ldots,z_{n-1}$.
Insert the exponential of $\sum z_i V_i^t J_0 V_{i+1}$
where $J_0=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$.
The top coefficient is the desired product. The
Gaussian precision is $Q\otimes\Sigma^{-1}$, so the
perturbed off-diagonal in the exponent is
$$
         b_i \Sigma^{-1}(1+z_i\Sigma J_0/b_i) .
$$
A successive change of variables removes these factors.
Starting with $R_1=R_2=1_2$, put
$R_{i+1}=(1-z_i\Sigma J_0/b_i)R_i$ and substitute
$V_i=R_i V'_i$. All $R_i$ preserve $\Sigma^{-1}$
and have determinant one by skew symmetry and
$z_i^2=0$. They commute. This calculation is valid
for the formal Gaussian by first performing it with
an arbitrary real positive definite $\Sigma$ and
comparing polynomial moments, then substituting (4).
Equivalently all matrix completion identities used
here are rational in the entries of $\Sigma$.

The left source is unchanged and the right source
direction becomes $R_n^{-1}e_y$, where $e_x,e_y$ are
the two unit vectors. Put
$$
 \varphi=-\sum_{i=2}^{n-1}\frac{z_i}{2s b_i},\qquad
 R_n=\cos\varphi\,1_2+2s\sin\varphi\,\Sigma J_0 ,
                     \qquad \theta'=\theta-\varphi .
$$
Indeed $(2s\Sigma J_0)^2=-1_2$. Completing the
square multiplies the partition function by
$$
 \exp\{ fLM\,e_x^t\Sigma^{-1}(R_n^{-1}-1_2)e_y\}
                =\exp\{-2 fLM(\cos\theta'-c)\}.
$$
The remaining expectation of $B_1 A_n$ is the sum
of its covariance $f(R_n\Sigma)_{12}$ and its two
means multiplied, $f^2 LM(R_n^{-1})_{22}(R_n)_{11}$.
These entries are $\cos\theta'/(2s^2)$ and
$\sin\theta'/s$ for each of the two diagonal entries.
Thus the inserted expectation equals
$$
      \frac{f e^{2cfLM}}{2s^2}
          \frac{d}{d\theta'}\left[\sin\theta'\,
                        e^{-2 fLM\cos\theta'}\right].
$$
Taking its top square-free coefficient proves (7).

### Signs

Here is the remaining orientation bookkeeping. List
bulk vertices by station, upper before lower. Grouping
all edge rows by coordinate costs parity
$\binom{3n-1}2$. Grouping the non-auxiliary columns
by coordinate costs $n-1$ modulo two, from the
bulk triples. Each axis has even incidence-column
count, so moving its incidence block past auxiliary
columns adds no further parity.

For the passage to the three cycle row sets use
the upper rails $2,\ldots,n$ on the first axis,
the upper rails $1,\ldots,n-1$ on the second, and
all upper rails plus the first lower rail on the
spectral axis as selected auxiliary positions.
The complementary incidence determinants are all
$+1$. On the first axis the two initial slot columns
give unit pivots followed by the triangular pairs
rung and next lower rail. On the second axis move
the two slot columns to the end, giving two negative
pivots and the preceding pairs lower rail then rung,
each with determinant one. On the spectral axis use
the same pairs as after the first two pivots of the
first axis. The selected cycle determinants in
position order are $1,1,(-1)^{n-1}$. Indeed on
the spectral axis the lower rail in second position
moves to the end and adding the first rail gives
the unit path row entry. The Laplace signs are
$(-1)^{n-1},1,(-1)^{n-1}$ respectively, by summing
the selected zero-based row indices and adding the
binomial coefficient of their count over two.
Consequently the incidence conversion cancels the
bulk-column sign.

The flag sign is $-1$. Moving the four Wilson
flags to the front has even parity. Clearing the
interleaving of consecutive bulk stations costs
$n-2$ crossings, then each station contributes three
crossings to make the two triples. Reversing either
Wilson order changes this sign and the differential
order sign together. The propagator and bulk sign
at zero derivatives is $(-1)^{3n-1}$.
Including the change of odd generators, (6) and the
spectral order, the full sign at zero derivatives is
$$
 (-1)^{\binom{3n-1}2}\,(-1)\,(-1)^{\binom n2}
      \,(-1)^n\,(-1)\,(-1)^{3n-1}=1 .
$$
The slot derivatives contribute $(-1)^{J_A}$,
the shares and $(\bar Z T/U)^J$.

### Scales

Inserting (7) in (6) uses
$f/\prod b_i=1/T$. Its exponential cancels the
mixed Gaussian exponent of (3) outside the derivative.
The gap integral inside the derivative is
$$
             \frac{T}{\sqrt{U_A U_B}}\,s F(\eta \rho c).
$$
Differentiation at fixed heat is justified by
ordinary Gaussian bounds at every interior angle.
The factors $s^{3n-1}$ from the edge forms,
$s^{-(2n-1)}$ from (3) and $s^{-n}$ from (7) cancel.

Restore the spectral determinant and the edge
measures $\prod dt_e/t_e^3$. The two Gaussian
determinants together supply $\prod t_e^2$, and the
remaining factor of each resistance is accounted for
by the scaled edge numerators. The numerical constant
is
$$
    \frac{2^{n+1}\pi^{2n-1}}{(2\pi)^{3n-1}2^{n-1}}
                      =\frac{1}{8^{n-1}\pi^n}.
$$
The remaining determinant density besides the gap
derivative is
$$
   \frac{T^{n-1}}{U^{n+1}\sqrt{U_A U_B}}\,
       (T/U)^J\bar Z^{n+1+J}\exp(-|Z|^2 T/U).
$$
Integrating the common resistance scale contributes
$(n+J)!(U/(|Z|^2 T))^{n+1+J}$ at unit simplex ratios,
proving (1). All Gaussian steps may start on compact
positive heat intervals. The [absolute bounds for
individual chambers](README.md#3-uniform-decay-of-every-monomial)
justify their independent exhaustion.


## 4. A rational integral without determinants

Put $N=2n-2$. Use variables $x_1,\ldots,x_N>0$ with
$x_i x_{i+1}<1$ for every adjacent pair. Then (1)
uses
$$
 \rho=\prod_{i=1}^N x_i,\qquad
 \boxed{\displaystyle
 \frac{dt}{T^2\sqrt{U_AU_B}}
   \ \longmapsto\
  4^{n-1}
   \frac{\prod_{i=1}^{N-1}
     (1-x_i^2 x_{i+1}^2)}
         {\prod_{i=1}^N (1+x_i^2)^2}
            \prod_i dx_i .}                                    \tag{8}
$$
For the shares let $D_i$ be the fraction of $a_i$
on the upper rail, independent uniform variables on
$[0,1]$ retained in (8). Set, for $i<n$,
$$
 p_i=\frac{x_{2i-1}^2}{1+x_{2i-1}^2},\quad
 q_i=\frac{x_{2i}^2}{1+x_{2i}^2},\quad
 X_i=\frac{p_i}{1-q_i},\quad Y_i=\frac{q_i}{1-p_i}.
$$
Put $q_0=p_n=0$ and $d_i=1-p_i-q_{i-1}$. Then
$$
 \begin{aligned}
 l_2&=\sum_{i=1}^n D_i d_i\prod_{k<i} X_k,\qquad
 l_4=\sum_{i=1}^n D_i d_i\prod_{k=i}^{n-1}Y_k,\\
 l_1&=1-l_2,\qquad l_3=1-l_4.
 \end{aligned}                                                  \tag{9}
$$
In the second product the index range is $i$ through
$n-1$. Take the independent polynomial moments of the
$D_i$ by replacing each $D_i^k$ by $1/(k+1)$ after
expansion.

### Inverting the tridiagonal matrix

Write $g_i=H_{ii}$, and $z_i=H_{i,i+1}$ when $i<n$.
For $i<j<k$,
$H_{ik}=H_{ij}H_{jk}/g_j$ by eliminating the two
disjoint blocks on either side of $j$. Equivalently
the tridiagonal quadratic form has independent left
and right parts after fixing coordinate $j$.
Put $r_i=z_i/\sqrt{g_i g_{i+1}}$, $y_i=1/\sqrt{g_i}$
and let $M$ have diagonal one and off-diagonals
$M_{ij}=\prod_{k=i}^{j-1}r_k$ for $i<j$, symmetric
below. Thus
$$
       Q=\operatorname{diag}(y)M^{-1}\operatorname{diag}(y),
        \quad \det M=\prod_i(1-r_i^2),
        \quad \rho=\prod_i r_i .
$$
Positive definiteness gives $r_i<1$ and all the
entries of $H$ are strictly positive by the
one-dimensional maximum principle. In fact a column
$H_{:j}$ has strictly decreasing values moving
outward from $j$ on either side. Away from $j$
the equation at each site is a weighted mean of
neighbours and zero, with strictly positive weight
on zero. Starting at either outer site therefore
gives strict growth toward $j$. This proves
$$
   X_i=z_i/g_{i+1}=r_i y_{i+1}/y_i<1,\qquad
   Y_i=z_i/g_i=r_i y_i/y_{i+1}<1 .                         \tag{10}
$$
To match the formulas at the start of the section,
invert them by
$$
      p_i=\frac{X_i(1-Y_i)}{1-X_iY_i},\qquad
      q_i=\frac{Y_i(1-X_i)}{1-X_iY_i}.
$$
The inverse correlation matrix has quadratic form
$u_1^2+\sum_i(u_{i+1}-r_i u_i)^2/(1-r_i^2)$,
verified by multiplication, which also proves the
determinant identity. Therefore
$$
       \frac{a_i}{y_i^2}=\frac{(M^{-1}y)_i}{y_i}
                              =1-p_i-q_{i-1}=d_i.
$$
Conversely $p_i,q_i>0$ with $p_i+q_i<1$ give
$0<X_i,Y_i<1$, determine $r_i$ and the positive
$y_i$ up to one common factor by (10), and yield
positive $a_i$ precisely for $d_i>0$. The inequalities
are exactly the adjacent-product constraints of (8),
and $r_i=x_{2i-1}x_{2i}$. This proves bijectivity
modulo the single removed scale.

The path row minus its cycle correction gives the unit
flow $P^t-K^tH g$, where $(g)_i=a_i D_i$ in this
expression for the cross column of $G$. Thus the
lower-rail shares at the ends are the first and
last entries of $H g$. Substitution gives (9).
Their coefficients of $D_i$ are positive and sum
to one by $Q\mathbf1=(a_i)_i$. This also shows all
powers in (9) are bounded before expansion.

### Jacobian

Splitting the individual rail resistances leaves
$\prod_i a_i$ besides the uniform variables. The map
from $a_i,b_i$ to the independent entries of $Q$
has unit absolute determinant. From $g_i,z_i$ to
those entries its absolute Jacobian is
$$
       \frac{\prod_{i=2}^{n-1}g_i^2}
            {\prod_{i=1}^{n-1}(g_i g_{i+1}-z_i^2)^3}.
$$
Indeed removing the first variable by Schur complement
leaves the inverse of the lower principal submatrix
of $H$. The two entries $Q_{11},Q_{12}$ are
$1/\delta,-z_1/(g_2\delta)$ with
$\delta=g_1-z_1^2/g_2$. Their Jacobian at fixed
remaining entries is $1/(g_2\delta^3)$. Iterate and
use $1/g_n^2$ at the last site.

Substitute $g_i=y_i^{-2},z_i=r_i/(y_i y_{i+1})$.
Using $U_A=Tg_1,U_B=Tg_n$ and the determinant of $M$,
the full unrestricted resistance measure with its
denominator becomes
$$
       2^n \prod_{i=1}^n d_i\,
             \prod_{i=1}^n\frac{dy_i}{y_i}\,
             \prod_{i=1}^{n-1} dr_i .
$$
Quotient by the logarithmic common resistance scale.
As the $y_i$ have half that weight, this removes
$d\log y_1$ with a factor $1/2$ and leaves the
successive logarithmic ratios. By (10)
$$
    dr_i\,|d\log(y_i/y_{i+1})|
            =\frac{dX_i\,dY_i}{2\sqrt{X_iY_i}}.
$$
The inverse change to $p_i,q_i$ has determinant
$(1-p_i-q_i)/((1-p_i)^2(1-q_i)^2)$.
Thus the resulting measure is
$$
 \prod_i d_i
 \prod_{i<n}\frac{1-p_i-q_i}
   {\sqrt{p_i q_i}(1-p_i)^{3/2}(1-q_i)^{3/2}}\,dp_i\,dq_i .
$$
Substitute the $x_i$ of (8). This gives its
constant and factors directly.


## 5. Finite integration at every angle

Here weight means length of iterated logarithmic integrals,
with products assigned the sum of weights and $\pi$ of
weight one. Rational functions of the angle data carry
weight zero. At $c=0$ all coefficients of (1), after
removing the displayed prefactor, lie in the level-four
alphabet $0,\pm1,\pm\mathrm i$ through weight $2n-1$.
The same statement holds for every individual Taylor
coefficient there. At $0<|c|<1$ put
$$
                    \lambda=\frac{|c|}{1+s}.
$$
The only additional letters required for finite evaluation
are $\pm\lambda,\pm1/\lambda$, with last endpoint
$\lambda$. Thus the number of letters is bounded even
as both the order and jet counts increase.

For proof, the rational factors of (8) and (9) have
only powers of $1+x_i^2$ as denominators. One may
expand the jointly dependent numerators into separate
monomials. This expansion is absolutely integrable
termwise. Indeed replacing the minus by plus in
$1-x_i^2 x_{i+1}^2$ bounds each such factor by two,
and the expansions for $X_i,Y_i$ are positive, with
$X_i,Y_i<1$. The $d_i$ and complements in (9) are
bounded even with absolute signs at fixed orders.
This gives an integrable multiple of
$\prod_i (1+x_i^2)^{-2}$. The angular derivatives
at fixed angle are bounded for $0\le\rho\le1$ and
locally uniformly on the open angle interval.

For cumulative products set $u_0=1$,
$u_i=\prod_{j\le i}x_j$. Then the domain is the
product of the two chains
$$
     1>u_2>u_4>\cdots>u_N=\rho>0,\qquad
     \infty>u_1>u_3>\cdots>u_{N-1}>0 .
$$
The Jacobian is $\prod_{i=1}^N u_{i-1}^{-1}$.
The only nonmonomial denominators are powers of
$u_i^2+u_{i-1}^2$. Integrate the odd chain first.
For fixed even entries this is ordered integration
of rational one-variable factors with letters
$0,\pm\mathrm i u_j$ for even $j$ including zero
as the fixed index $u_0=1$. Partial fractions and
integration by parts lower repeated poles, while
a simple pole adds one letter. Polynomial factors
are handled by the same integration by parts. The
result uses length at most $n-1$.

Here is a detailed justification of the remaining
letter sets, including constants. A word on the odd
chain has endpoint $+\infty$ on the positive real
ray and moving letters among those just listed.
Differentiate with respect to any even parameter.
On a kernel $dz/(z-a)$ the parameter derivative
is a total derivative in $z$, multiplied by the
negative derivative of $a$. The two adjacent
boundaries and partial fractions give shorter words
times differentials of logarithms of endpoint or
letter differences. Thus the parameter dependence
at each weight is obtained from lower weights with
poles only at
$$
                 u_i=0,\quad u_i=\pm u_j
                        \qquad(i,j\text{ even}).
$$
For repeated letters take the combined boundary
expression by continuity. At coincident positive
even entries all imaginary letters stay off the ray.
The odd words themselves have regular values there.
For their constants at all even entries equal to one
split the ray at one and invert the upper interval.
This gives exactly $0,\pm\mathrm i$ on $[0,1]$.

More explicitly, with all other even entries fixed,
reconstruct a moving word by the differential just
described, with its value at the previous even
endpoint. There, replacing that parameter by its
neighbour merely identifies two sets of imaginary
letters. The construction terminates by length
and the number of remaining even entries. In the
ordered even integrals the rational prefactors may
also have the displayed poles. Integrate successively
from $u_2$ to $u_{N-2}$, with endpoints consisting of
the adjacent remaining entries, including $1$. All
new letter differences and boundary substitutions
give again zero or signed remaining entries and
their differences. This adds at most $n-2$ to
the weight. Only $0,1,-1$ as letters in $\rho$
remain. At artificial singular ends take the
constant terms of powers and logs **after** adding
the terms coming from a convergent integral. This
is justified by cutting off both ends first. The
word expansions there follow by integrating rational
Taylor or Laurent terms times log polynomials.
Their constant terms implement ordinary integration
for every convergent group. At colliding moving
entries explicit rational poles can be kept outside
the regular odd words and their required derivatives
computed by the same differentiation identities.
There is no integral through an interior pole.

Each Taylor coefficient of the angular factor in (1)
is a polynomial in $\rho$ with coefficients in
$\mathbb Q+\pi\mathbb Q$. Hence only one more
integration and at most one further unit of weight
from $\pi$ are required. For a fixed nonzero cosine
make the last substitution
$$
              |c|\rho=\frac{2v}{1+v^2},
                  \qquad 0<v<\lambda .
$$
The square root becomes $(1-v^2)/(1+v^2)$ and
the inverse sine becomes $2\arctan v$ up to sign.
All derivatives of $F$ use only rational operations
on these and the original argument. The old letters
in $\rho$ pull back to the stated alphabet using
$\lambda+1/\lambda=2/|c|$. The inverse tangent
or $\pi$ costs at most one in weight. Thus the
last integral finishes the calculation at weight
at most $(n-1)+(n-2)+1+1=2n-1$.

The reduction pertains to individual labelled graphs.
It includes neither summation over other topologies
nor a choice of quantum Wilson connection.


## 6. Reproduction

The [exact calculation](ladder.py) checks 36 resistance
assignments through $n=13$. The Jacobian of inversion
is taken independently by restricting $dH=-H(dQ)H$
to the diagonal and first off-diagonal entries. All
flow shares are compared with the original augmented
Gram inverse. At 108 combinations of lengths, angles
and gap signs, a direct pairing of the two-vectors
in (6) reproduces the rotation derivative (7).
For $n=2,3,4,5$ the [record](ladder.json) additionally
checks the full exterior polynomial after cycle reduction
by choosing every possible tridiagonal entry before
pairing. The original $3(3n-1)$-row determinants and
cycle-row determinants are also compared at integer
substitutions with nonzero values.

~~~sh
python3 -B ladder.py | cmp - ladder.json
~~~
