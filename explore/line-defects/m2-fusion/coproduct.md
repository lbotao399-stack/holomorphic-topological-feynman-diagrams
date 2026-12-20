# The second transverse mode from the deformed double current algebra

Use [Gaiotto–Rapčák–Zhou, (A0)–(A4) and (5.4)](https://arxiv.org/abs/2309.16929v3).
The rank is $K$, the defining trace is $\operatorname{tr}$ and
$\epsilon_3=-K\epsilon_1-\epsilon_2$. The line modes $T_{m,n}(X)$
take matrix inputs $X$. The scalar modes satisfy
$T_{m,n}(1)=\epsilon_2 t_{m,n}$. The two powers are those of
$z,w$. We use **symmetrized** products of the modes on each line
when comparing to the time-ordered graphs. This section derives the
coproduct directly from the commutator of two first transverse modes.

## Which scalar mode couples to the identity?

Write $\pi X=X-\operatorname{tr}(X)1/K$ for traceless projection.
For a polynomial $w^n$ of degree $n\ge1$, separate the terms of
length one in $[T_{1,0}(X),T_{0,n}(Y)]$.
In addition to $T_{1,n}([X,Y])$, (A3) gives
$$
 n T_{0,n-1}\left(
 -\frac{\epsilon_3}2\{X,Y\}-\epsilon_1\operatorname{tr}(Y)X
 \right)
$$
before symmetrizing, where the braces denote the matrix
anticommutator. For the ordering correction use the inverse trace
tensor $\Omega$ of (A3). Multiplying $(X\otimes Y)\Omega$ by
the Lie bracket gives $\operatorname{tr}(Y)X-\operatorname{tr}(X)Y$,
by matrix-unit completeness. The sum of the weights $(r+1)/(n+1)$
from $r=0$ to $n-1$ is $n/2$. Thus the ordering correction in
the same slot, divided by $n\epsilon_1$, is
$$
 \tfrac12\big(\operatorname{tr}(Y)X-\operatorname{tr}(X)Y\big)
 -\tfrac14\big(K\{X,Y\}-2\operatorname{tr}(XY)1\big).
$$
The complete matrix multiplying $n$ in this convention is
$$
 \left(\frac{\epsilon_2}2+\frac{K\epsilon_1}4\right)\{X,Y\}
 -\frac{\epsilon_1}2
  \big(\operatorname{tr}(Y)X+\operatorname{tr}(X)Y
                          -\operatorname{tr}(XY)1\big).              \tag{1}
$$

Use the bulk [first derivative cubic](../../five-d-cs-costello/costello_branch.tex)
with parameters $e,\alpha$. An identity input with a traceless
input has coefficient $e$ in that cubic. By (A2), $t_{1,0}$
acts as $\partial_w$ on the modes coupled to $w^n$. Thus
**the identity input couples to $e\,t_{m,n}$** in this dictionary.
The same pairing is used in both directions. For two traceless
inputs the traceless and scalar projections of (1) are
$$
 \left(\frac{\epsilon_2}2+\frac{K\epsilon_1}4\right)\pi\{X,Y\},\qquad
 \frac{\epsilon_2+K\epsilon_1}{K}\operatorname{tr}(XY)1 .
$$
The second projection uses $T_{0,n-1}(1)=\epsilon_2 t_{0,n-1}$.
The bulk scalar output is $e\operatorname{tr}(XY)/K$ times the
identity mode. Equating both projections for $K\ge3$ forces
$$
 \boxed{\displaystyle
 \alpha=\frac{\epsilon_2-\epsilon_3}4,\qquad
 e^2=-\epsilon_2\epsilon_3 .}                                      \tag{2}
$$
At $K=2$ the traceless symmetric projection is zero and cannot
measure $\alpha$. The same parameters specialize there.
At $K=1$ only the scalar mode is tested.

For clarity, use the physical matrix input
$T_{m,n}(\pi X)+e\,\operatorname{tr}(X)t_{m,n}/K$
in all symbols below. The symmetric trilinear form $J_1$ is
the colour part of the bidegree-one cubic evaluated on $X,x,y$,
$$
 \begin{aligned}
 J_1(X,x,y)={}&\alpha\operatorname{tr}(\pi X\{\pi x,\pi y\})\\
 &+\frac eK\big(
 \operatorname{tr}(X)\operatorname{tr}((\pi x)(\pi y))
 +\operatorname{tr}(x)\operatorname{tr}((\pi X)(\pi y))
 +\operatorname{tr}(y)\operatorname{tr}((\pi X)(\pi x))\big)\\
 &+\frac e{K^2}\operatorname{tr}(X)\operatorname{tr}(x)\operatorname{tr}(y).
 \end{aligned}                                                     \tag{3}
$$
The case of two identity inputs follows directly from (A2).
The [first line integral](kernels.md#normalization-and-a-single-vertex)
gives $\epsilon_1=\hbar/(4\pi^2)$. Hence (2) implies
$$
 \alpha^2-\frac{e^2}{4}=\frac{K^2\hbar^2}{256\pi^4},
$$
exactly the [bulk two-loop condition](../../five-d-cs-costello/REPORT.md).
In particular $\epsilon_2=0$ and $\epsilon_3=0$ give the two
opposite commutative roots. Duality (2.30) exchanges the roots
and acts by negative transpose on traceless inputs. The regular
meaning at either root is given by the [ordered basis](regular.md).

## The two inputs for the commutator

For a symmetrized word use one dual matrix $x_{m,n}$ per mode
on the first line and $y_{m,n}$ on the second. Evaluation on $X$
means $\operatorname{tr}(X x_{m,n})$, respectively
$\operatorname{tr}(X y_{m,n})$. To make the displayed products
legible write $x_i=x_{0,i},y_j=y_{0,j}$ when there is only one
jet label. These are matrix symbols with commuting entries.
Reconstruction replaces each monomial on a line by the average
over all orders of its factors.

Write $d_{ij}$ for the coefficient of $u^i v^j$ in
$(\tilde w+v-u)^{-1}$, and $b_{ij}$ for that in
$(\tilde w+v-u)^{-2}$. Thus
$$
 d_{ij}=\frac{(-1)^j}{\tilde w^{i+j+1}}\binom{i+j}{i},
 \qquad b_{ij}=(i+1)d_{i+1,j}=-(j+1)d_{i,j+1}.
$$
Let $\square$ be the sum of the two individual embeddings.
For traceless $U$ the mixed part of $\Delta T_{1,0}(U)$ is
$$
 \epsilon_1\sum_{\substack{i,j\ge0\\\mathrm{line\ jets}}}
      d_{ij}\operatorname{tr}(U[x_i,y_j]).                         \tag{4}
$$
The sign in (5.4) can also be fixed without matrix indices.
Apply $[\Delta t_{2,0},\Delta T_{0,1}(U)]/2$.
At the first pole $-[\Omega,1\otimes U]$ pairs to
$\operatorname{tr}(U[x_0,y_0])$. The scalar part vanishes.
For $\Delta t_{2,0}$ the quadratic symbol accompanying
$-2\epsilon_1 b_{ij}$ is
$$
 \operatorname{tr}\big((\pi x_i)(\pi y_j)\big)
 +\left(\frac{\epsilon_2^2}{K}+\epsilon_1\epsilon_2\right)
                   t_{0,i}\otimes t_{0,j}
 =\operatorname{tr}(x_i y_j).                                      \tag{5}
$$
Here $\pi x_i$ means traceless projection, and the scalar
generators in the intermediate expression are evaluated on the
two lines. The last equality uses (2) and the identity input.
Thus $\Delta(e\,t_{2,0})$ already agrees with (4) of
[the graph calculation](kernels.md), since $J_1(1,x,y)=e\operatorname{tr}(xy)$.
Both trace contributions in (5) matter.

The remaining part of (A3), quadratic in the currents, gives
the following variation of $x_n$ under $T_{1,0}(U)$, divided
by $\epsilon_1$:
$$
 \sum_{\substack{i+j=n-1\\\mathrm{ordered\ jets}}}
 \left(x_i U x_j-\frac{i+1}{i+j+2}x_i x_j U
                  -\frac{j+1}{i+j+2}U x_i x_j\right).              \tag{6}
$$
Indeed $(U\otimes Y)\Omega$ pairs to
$\operatorname{tr}(Y x_i U x_j)$, and the second and third
terms follow from the two occurrences of the product $UY$
and the commutator in (A3) after exchanging $i,j$.
The sum is traceless. It vanishes for $U=1$, and all terms
containing an identity current cancel in pairs. Thus the
changes of scalar input used in (3) leave (6) untouched.

## Commuting the two first modes

Take $X=[U,V]$. These matrices span the traceless algebra.
By applying the adjoint action of $t_{2,0}$ to (A3) at $n=1$,
$$
 [T_{1,0}(U),T_{1,0}(V)]=T_{2,0}(X).
$$
The adjoint action kills every term involving only zero modes.
Use (4) twice and subtract the two individual embeddings.
The current-algebra term in (A3) and then the length-one term
(1) give exactly
$$
 \begin{aligned}
 \epsilon_1\sum_{\substack{i,j\ge0\\\mathrm{line\ jets}}}
 \big(&d_{ij}\operatorname{tr}
 X([x_{1,i},y_j]+[x_i,y_{1,j}])\\
 &-2 b_{ij} J_1(X,x_i,y_j)\big).                                  \tag{7}
 \end{aligned}
$$
For the first line apply Jacobi. For the second the terms
before antisymmetrizing in $U,V$ are
$J_1(U,x_i,[y_j,V])-J_1(U,[V,x_i],y_j)$.
Invariance gives $-J_1([U,V],x_i,y_j)$. This proves the two
bilinear terms directly, including the determinant sign.

For two currents on the first line with jet labels $i,j$ and
one on the second with label $k$, the quadratic action (6)
contributes $d_{i+j+1,k}$. The commutator of the two mixed
parts has exactly the same factor, because
$$
 \sum_{\substack{r+s=k\\\mathrm{second\ line\ jets}}}
 d_{ir}d_{js}=d_{i+j+1,k}.
$$
This is the coefficient of $v^k$ in
$(\tilde w+v)^{-i-1}(\tilde w+v)^{-j-1}$.
For a product in each of two commuting tensor factors,
$$
 [A\otimes B,C\otimes D]
 =\tfrac12\{A,C\}\otimes[B,D]+\tfrac12[A,C]\otimes\{B,D\}.
$$
There is no additional length-two term. The $w$-only modes
obey the exact polynomial current bracket, by
[GRZ, Lemma 2.2.1 and Corollary 1](https://arxiv.org/abs/2309.16929v3)
in the faithful family of polynomial multiplication representations.

To expand the colour identity, put $x=x_i$, $x'=x_j$, $y=y_k$,
$r=(i+1)/(i+j+2)$, and denote the $(i,j)$ summand of (6)
by $Q_{ij}(U)$. Add to each side the same expression with
$i,j$ exchanged, including $r\mapsto1-r$. Then
$$
 \begin{aligned}
 &\operatorname{tr}\left(
 V[Q_{ij}(U),y]-U[Q_{ij}(V),y]+y[[U,x],[V,x']]\right)
 +(i\leftrightarrow j)\\
 &\quad=-r\operatorname{tr}\left([U,V][[x,y],x']\right)
 +(i\leftrightarrow j).
 \end{aligned}
$$
This follows by multiplying out (6) and cycling each word to
start at $y$. Both sides are affine in $r$. The
[formal word replay](coproduct.py) performs this expansion at
both endpoints without finite-rank trace identities.
Summing over ordered indices therefore gives the rest of the
mixed symbol
$$
 -\epsilon_1^2\!
 \sum_{\substack{i,j,k\ge0\\\mathrm{line\ jets}}}
 d_{i+j+1,k}\frac{i+1}{i+j+2}
     \operatorname{tr}\left(X[[x_i,y_k],x_j]\right)
 +\big(x\leftrightarrow y,\ \tilde w\mapsto-\tilde w\big).            \tag{8}
$$
For equal indices both sides of the colour identity were doubled.
No factor of two remains in (8).
The coefficient is precisely [(7) of the ordered tree](kernels.md).
Equations (7) and (8) hold also for arbitrary $X$ by linearity
and the scalar calculation (5).

[Exact checks](coproduct.log) · [regularity of all modes](regular.md).
