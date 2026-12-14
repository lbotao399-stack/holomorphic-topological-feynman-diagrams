# A single quartic contraction for classes 794 and 802

In the [one-corner disk formula](disk_map.md) the following
inequalities hold pointwise.
$$
               \boxed{T[1015],T[1603]>0,\qquad
                         T[2159],T[2064]<0.}
$$
On 1069 and 1593 [both signs occur](../planar/triangle/moving_sign.md).
The two graphs have the same reduced Laplacian support. Each graph
provides one of the two linear relations used to evaluate the other.

## The common matrix

Write the exterior triangle as $A,C,B$. The interior has a chain
$P,P_1,P_2,Q$ and two more vertices $J,L$. In both graphs each
chain vertex meets $J$ and a second pole $V$. The choices are
$V=B$ on 802 and $V=L$ on 794. Add edges $AP,AL,CQ,CL$ and
three more edges from $P,Q,J$ to the other vertex of $\{B,L\}$.
This gives all eighteen edges, checked in [the replay](quartic.py).
Take $x_0,x_1,x_2$ along the chain, $X_*=x_0 x_1 x_2$ and $U$
the six-vertex grounded determinant.

Let $M$ be the Schur complement of the minor $N$ on $P_1,P_2$,
in order $P,Q,J,L$. Put $\Delta=\det M$, $D=M^{-1}$. Write
$m=X_*/\det N$ for the effective $PQ$ weight. The other effective
interior weights are
$$
        PJ=u,\quad QJ=s,\quad PL=v,\quad QL=t,\quad JL=k.
$$
Use $X,Y,Z$ for the harmonic columns towards $A,C,B$. With
positive weights $i,j,g_P,g_Q,g$ and ratios $a,b>0$ we have
$$
    MX=(i,0,0,ai)^t,\quad MY=(0,j,0,bj)^t,\quad
    MZ=(g_P,g_Q,g,0)^t .
$$
All six interior and seven boundary weights of $M$ are positive.

Define two possible columns
$$
 w(\theta)=(-a,-b,\theta,1)^t,\qquad
 \theta_E=(M_{LL}+av+bt)/k,\qquad
 \theta_B=(a g_P+b g_Q)/g .
$$
Use $w=w(\theta_E)$ for 802 and $w=w(\theta_B)$ for 794, with
$w'$ denoting the other choice. Put $n=Mw,\ n'=Mw'$.
Both are orthogonal to $X,Y$. The $E$ choice has last component
zero and the $B$ choice is orthogonal to $Z$. The corresponding
three-column matrices $(X,Y,e_L)$ and $(X,Y,\mathbf1)$ have
signed maximal minors equal, up to a common sign, to the entries
of the two null columns multiplied by
$$
            \rho_E=ijk/\Delta,\qquad \rho_B=ijg/\Delta
$$
respectively. This follows by applying $M$ to all three columns,
computing the minor omitting $L$, then transforming the cofactor
column back. Write $\rho,\rho'$ in the same order as $w,w'$.

## Two positive scalars

Define
$$
       \Phi=w^t M w+n_P n_Q/m,\qquad E=w^t M w'.
$$
Both are positive. Indeed for the chosen $\theta$ put
$$
 A_1=a(M_{PP}-m)+u\theta+v,\qquad
 A_2=b(M_{QQ}-m)+s\theta+t .
$$
Then $n_P=-A_1+m(b-a)$ and $n_Q=-A_2+m(a-b)$. Hence
$$
 \Phi=b A_1+a A_2+A_1A_2/m+
        M_{JJ}\theta^2+(au+bs-2k)\theta+M_{LL}+av+bt>0,
$$
using the positive definite $J,L$ minor. For $E$ take the
$E$ choice on the left. Its $J$ entry after applying $M$ is
$M_{JJ}\theta_E+au+bs-k>0$ since $\theta_E>1$.
Thus replacing $\theta_B$ by zero decreases $E$. The new value is
$$
 a^2(M_{PP}-m)+b^2(M_{QQ}-m)+m(a-b)^2+av+bt+
                                      (au+bs)\theta_E,
$$
again positive.

For the two motions put
$$
      \lambda=1+aY_L/Y_P,\qquad
      \mu=1+bX_L/X_Q,\qquad \eta=a+Z_P/Z_L .
$$
The following three linear functionals are written as columns,
each pairing to one with **both** $w,w'$.

| Motion | First | Second | Third |
|---|---|---|---|
| $A$ away from $B$ | $(e_L-(Y_L/Y_P)e_P)/\lambda$ | $(e_L-(X_L/X_Q)e_Q)/\mu$ | $e_L$ |
| $A$ away from $C$ | $((Z_P/Z_L)e_L-e_P)/\eta$ | $(e_L-(X_L/X_Q)e_Q)/\mu$ | $-e_P/a$ |

Let $\Sigma$ be the sum of the three pairwise products in the
metric $D$. Each product is strictly positive. In fact for the
common second column $v_2$, $v_2^t D e_P=-a v_2^t D e_L$ because
$v_2^t X=0$. Thus its product with either other column is
$v_2^t D e_L$. In the first row the other product is the same
by the analogous relation from $Y$. To see strict positivity,
$$
 X_Q D_{LL}-X_L D_{QL}=i(D_{PQ}D_{LL}-D_{PL}D_{QL})
                         =i(m M_{JJ}+us)/\Delta.
$$
For the second row the remaining numerator is
$$
 D_{PP}Z_L-D_{PL}Z_P=
 \big[g_Q(t M_{JJ}+ks)+g(k M_{QQ}+st)\big]/\Delta
$$
by complementary minors. This proves the claim.

The signed densities in units of the common positive factor
$$
     \frac{Y_P X_Q Z_L\,\rho^2\rho' m^2}
                 {8\pi^3 U^{5/2} X_*}
               \big(6+(\Phi+2E)\Sigma\big)                        \tag{1}
$$
are
$$
       \frac{ai}{Z_L}\lambda\mu \quad(1015,1603),\qquad
       -\frac{i}{Y_P}\,a\eta\mu\quad(2159,2064).
$$
Here $\Sigma$ uses the corresponding row in each case.

## Why the two null columns enter

As in [the two-pole stress decomposition](internal_pair.md#three-remaining-coordinates)
use the affine chart $V=(0,0)$, $P=(1,0)$, $J=(0,1)$, writing
$P_i=(r_i,s_i)$ with $P_0=P,P_3=Q$. Its area unit is
$\rho|n_Q|$ by the minors above. Use
$$
 R_i=\frac{r_{i+1}e_{P_i}-r_i e_{P_{i+1}}+
      E_i e_J+(r_i-r_{i+1}-E_i)e_V}{r_i r_{i+1}},
 \qquad E_i=[P_i,P_{i+1}],\qquad X_i=x_i r_i r_{i+1}.
$$
Put $e_V=0$ if grounded. Their sum is $n/n_P$, with
$r_3=-n_P/n_Q$. The grounded Laplacian minus
$\sum X_i R_i R_i^t$ is supported on $P,Q,J,L$ and its
remaining matrix is
$$
                 K=M-nn^t/\Xi,\qquad \Xi=-n_P n_Q/m.
$$
Indeed eliminating the two internal chain vertices leaves a
rank-one stress on $P,Q,J,V$ annihilating affine coordinates
with $PQ$ entry $-m$. Before this elimination $K_{PQ}=0$.

At fixed positions the three $x_i$ and the entries $K_{PL},K_{QL},K_{JP}$
are independent coordinates, up to unit triangular changes from
the edge weights. Indeed the remaining equations solve for
the four spokes at $P_1,P_2$, then at $J$ for the two weights
towards $Q$ and the other vertex in $\{B,L\}$, then at $P,Q,L$
for the pairs towards $A,B$ and $C,B$ and $A,C$, respectively.
The six pairs of directions thus use the two chain areas,
the area $\rho' |n'_P|$ from the other null relation, and
$Y_P,X_Q,Z_L$. In particular the Jacobian to positions is
$$
       (\rho n_Q)^2 |r_1r_2|\,\rho' |n'_P|\, Y_P X_Q Z_L/U^2.      \tag{2}
$$

The row at $J$ in a variation with fixed $x_i$ must annihilate
$X,Y$. For 802 it must also annihilate $Z$ because $JB$ is
missing. For 794 it must have zero $L$ entry because $JL$ is
missing. It is therefore a multiple of $n'$.
Take fibre derivatives with respect to $-K_{PL},-K_{QL}$ and
then vary the $J$ row by $n'$. This costs a divisor $|n'_P|$.
On a terminal Gaussian argument $\xi$ the first two columns
in terminal coordinates are
$$
 \begin{pmatrix} (Y_L/Y_P)\xi_P-\xi_L\\0\\0\\
                    (Z_P/Z_L)\xi_L-\xi_P \end{pmatrix},
 \qquad
 \begin{pmatrix}0\\(X_L/X_Q)\xi_Q-\xi_L\\0\\
                    (Z_Q/Z_L)\xi_L-\xi_Q\end{pmatrix},
$$
since $PC,QA,LB$ are missing. The third has $J$ entry
$(n')^t\xi$. For $A$ away from $B$ the transverse derivative
can be taken as $-ai/Z_L$ in the $L$ diagonal alone.
For $A$ away from $C$ it is $-i/Y_P$ in the $P$ diagonal.
Indeed the motion changes only the corresponding missing-edge
condition when the terminal off-diagonal entries are held fixed,
since $X$ scales while $Z$ or $Y$ gains $X$. The ordinary
stresses are fixed, and the $J$ row still has zero $A$ entry.
Consequently the terminal determinant factors, up to the stated
weight and normalization factors, as
$$
              P(\xi)=((n')^t\xi)\prod_{i=1}^3 v_i^t\xi,            \tag{3}
$$
where $v_i$ are precisely the columns of the table.

## Six Gaussian arguments

Fix $x_0$ as radial section. Use the ordinary evaluations $f_i$
and the terminal column $\xi$ under the Gaussian with covariance
the inverse of the full grounded matrix. Its quadratic form is
$\sum X_i f_i^2+\xi^t K\xi$ with constraint
$\sum f_i=n^t\xi/n_P$. The marginal covariance of $\xi$ is $D$.
Write $b_i=1/X_i$ and $B_*=\sum b_i=1/(m r_3)$ by the chain
Wronskian. Completing the square at fixed $\xi$ gives
$$
 \mathbb E[f_1 f_2\mid\xi]=
        \frac{b_1 b_2}{n_P^2 B_*^2}
            \big((n^t\xi)^2-\Xi\big)
$$
because $n_P^2 B_*=\Xi$. The two remaining chain coordinates
have positive definite quadratic form at fixed terminals,
even when the separate $X_i$ have mixed signs.

Now $\mathbb E P=\Sigma$ by pairing the $n'$ argument first.
Pair the two $n$ arguments either together or with two of
the four factors in (3). Since $v_i^t D n=v_i^t D n'=1$ and
$n^t D n'=E$, the result is
$$
       \mathbb E\left[((n^t\xi)^2-\Xi)P(\xi)\right]
                          =\Phi\Sigma+6+2 E\Sigma .
$$
In the six-column determinant both ordinary derivatives can
drop their terminal parts. The two remaining ordinary columns
$R_1,R_2$ have minor of magnitude $1/|r_1 r_2|$ on $P_1,P_2$.
Include $X_i/x_i$ for $i=1,2$, radial division by $x_0$,
(2), $1/|n'_P|$ and the Gaussian Pfaffian factor
$1/(8\pi^3\sqrt U)$. Using $1/(n_P^2B_*^2)=m^2/n_Q^2$ gives (1).

The final expressions extend across all genericity exclusions by
positivity and continuity. At unit weights the [original Pfaffian](fan.py)
gives the signed densities times $8\pi^3 U^{15/2}$ in order
1015, 1603, 2159, 2064 as
$$
               8657171250,\quad3766590240,\quad
                        -25408743300,\quad-10239266880 .
$$
The [exact controls](quartic.json) check the formulas at three
settings per disk.

~~~sh
python3 -B quartic.py | cmp - quartic.json
~~~
