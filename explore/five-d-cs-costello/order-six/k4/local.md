# Local Pfaffian on the three extra cycles

In the [original chart](original.md), graphs 3–10 have three layers on
one tetrahedral edge. Graphs 55–58 have two layers on one edge and one
on another. In either case the local integration leaves a three-form
on the tetrahedral variables. The [exterior replay](local.py) computes
it before the [core contraction](base.py).

## Currents and shifted cycle coordinates

Consider one edge of total resistance $R$, directed as in the chart,
with $k$ layers numbered from outside to inside. At layer $i$ the
parallel fraction is $x_i$, the outgoing lead fraction is $s_i$, and
the first path has conductance share $u_i$. For the two sources $p,q$
on the last pair of paths, use the tail fractions $m,n$ and put
$$
 P=p+q,\quad M=mp+nq,\quad
 X_{k+1}=1,\quad S_{k+1}=0,\quad
 X_i=x_iX_{i+1},\quad S_i=s_i+x_iS_{i+1},\quad O_i=X_iM+S_iP .
$$
The symbol $[p,q]$ denotes the determinant in the two holomorphic
directions. With $Y_i$ the current entering the layer and $Z_i$ the
current entering its first path, the equations are
$$
 Y_1=Y,\qquad
 Z_i=u_i(Y_i+O_{i+1})-\delta_i mp,\qquad
 Y_{i+1}=Y_i-Z_i\quad (i<k).
$$
Here $\delta_i=1$ only for the last layer with one source on each
path. Indeed the summed voltage drops on the two paths agree.
At the last pair, a source on either path adds its own tail fraction
times its momentum to the weighted current on that path. At an
intermediate layer only the second path has an offset $O_{i+1}$.
Combining the parallel voltage with the lead drops yields
$R_i(Y_i+O_i)$ at layer resistance $R_i$.

Write $b_i=\prod_{j<i}(1-u_j)$. Since $R_1=R$ and
$R_{i+1}=x_iR_i/(1-u_i)$, the sum of the parallel resistances is
$$
 h_i=\frac{x_iR_i}{u_i(1-u_i)}
     =\frac{R X_1}{X_{i+1} b_i u_i(1-u_i)} .
$$
For homogeneous cycle variations, completing the square on the two
paths gives
$$
 \frac{x_iR_i}{u_i}(\delta Z_i)^2+
 \frac{x_iR_i}{1-u_i}(\delta Y_i-\delta Z_i)^2
 =h_i(\delta Z_i-u_i\delta Y_i)^2+x_iR_i(\delta Y_i)^2 .
$$
Here $\delta Z_i,\delta Y_i$ denote variations, independently of the
indicator $\delta_i$ above. Use the three sheared variations
$\eta_i=\delta Z_i-u_i\delta Y_i$ followed by the tetrahedron chord
variations $\delta I$. With $G$ the tetrahedron cycle Gram matrix, the
full metric in this frame is $\mathcal M=\operatorname{diag}(h_1,h_2,h_3,G)$,
where the three layers are now counted consecutively across both edges.
The local index and $b_i$ restart on the second edge.

## Differential of the metric

Let $e$ be the row of cycle coefficients on the first oriented edge, so
$\delta Y=e\,\delta I$. On the second edge write $f$ in place of $e$.
The recurrence $\delta Y_{i+1}=(1-u_i)\delta Y_i-\eta_i$ gives
$$
 \delta Y_i=b_i\left(e\,\delta I-\sum_{j<i}\frac{\eta_j}{b_{j+1}}\right).
$$
All earlier layers in this formula are on the same edge. Let $D$ denote
the differential of the original metric expressed in the sheared frame.
It is essential to differentiate the completed squares at fixed
$\delta Z_i,\delta Y_i$ before switching coordinates. The diagonal
blocks of $D$ are $dh_i,dG$, and the other entries are
$$
 D_{ij}=D_{ji}=\frac{h_i b_i}{b_{j+1}}\,du_i\quad(j<i),\qquad
 D_{i,\mathrm{core}}=-h_i b_i\,du_i\,e.
$$
Entries between different arms are zero.

Form the antisymmetric matrix $D\mathcal M^{-1}\wedge D$ with the
usual matrix summation and wedge multiplication. Divide each arm row
and the corresponding column by $h_i b_i$, once per index. Denote the
result by $F$. These divisions extract $\prod_i h_i b_i$ from the
Pfaffian. On the first edge define
$$
 L=\frac{1}{R X_1},\quad H=eG^{-1}e^{\mathsf T},\quad
 J=eG^{-1}f^{\mathsf T},\quad
 A=e\,d\log(R X_1)-eG^{-1}dG .
$$
The row $B$ has the same definition as $A$ on the second edge.
Use core slots $a=0,1,2$ in chord order. The core block and the mixed
entries are
$$
 \Omega=dG\,G^{-1}\wedge dG,\qquad
 F_{i,a}=du_i\wedge(A_a-e_a\,d\log X_{i+1}) .
$$
For the one-layer second edge this is $du_i\wedge B_a$. In the core
block all arm contractions contain $du_i\wedge du_i=0$. In a mixed
entry the earlier arm columns supply
$-\sum_{j<i}du_j/(1-u_j)$ inside the bracket multiplying $e_a$.
This cancels $-d\log b_i$ in $d\log h_i$.

For $i<j$ on the first edge one obtains
$$
\begin{aligned}
 F_{ij}
 &=\left[
 \left(H+L\sum_{r<i}\frac{u_rX_{r+1}}{b_{r+1}}
              -L\frac{X_{i+1}}{b_i}\right)du_i
 +\frac{L u_i X_{i+1}}{b_i}\,d\log\frac{X_{j+1}}{X_{i+1}}
 \right]\wedge du_j .
\end{aligned}
$$
Indeed the two diagonal columns contribute
$d\log(h_i/h_j)\wedge du_j/(h_i b_i b_{i+1})$.
Each intermediate column $i<r<j$ adds
$du_r/(1-u_r)$ inside this logarithmic differential. These cancel the
corresponding terms from $\log(b_j/b_i)$, leaving the stated ratio
and $-du_i/u_i$ modulo $du_j$. The columns $r<i$ give the displayed
sum, and the later ones give zero. For an index $i$ on the first edge
and $j$ on the second, $F_{ij}=J\,du_i\wedge du_j$.

## The two holomorphic directions

Each last-layer Pfaffian index forces its $du_k$. Its holomorphic
pair therefore reduces to the two components of
$u_k\,dM-\delta_k\,d(mp)$, with wedge
$$
 [p,q]u_k^2\,dm\wedge dn
 \begin{cases}
 1 &\text{for path lengths }(1,3),\\
 -(1-u_k)/u_k &\text{for path lengths }(2,2).
 \end{cases}
$$
The two tail differentials now occur, so the other rows may be
evaluated with $m,n$ fixed. Use
$K=[M,P]$ and $S=[Y,P]$ on the first edge. At an intermediate layer
the remaining sheared holomorphic pair comes from
$$
 dZ_i-u_i\,dY_i=(Y_i+O_{i+1})du_i+
                   u_i M\,dX_{i+1}+u_iP\,dS_{i+1}.
$$
In the independent coordinates $(X_i,S_i)$ no other pair or metric
entry contains $dS_{i+1}$. The core depends only on $X_1,S_1$ and the
other edge offsets. Thus this pair must contribute
$u_i\,w_i\wedge dS_{i+1}$, where
$$
\begin{aligned}
 w_i&=u_iK\,dX_{i+1}+[Y_i+O_{i+1},P]\,du_i,\\
 [Y_i+O_{i+1},P]
 &= b_i S+K\left(X_{i+1}
             -b_i\sum_{j<i}\frac{u_jX_{j+1}}{b_{j+1}}\right).
\end{aligned}
$$
The second equality follows by iterating $Y_{i+1}=Y_i-Z_i$ in the
determinant with $P$. No division by a momentum determinant has been
used.

## The residual three-forms

Order the arm indices first, then the three core slots. Let $k$ be
the number of layers on the first edge and write $du_1,du_2,du_3$
in global layer order. For each cyclic triple $(a,b,c)$ of $(0,1,2)$
write $\Omega_a=\Omega_{bc}$. With both intermediate products taken
in increasing order, the contraction is
$$
 \left(\bigwedge_{i<k}w_i\right)\wedge\operatorname{Pf}(F)
 =
 \left(\prod_{i<k}u_i\right)
 du_1\wedge du_2\wedge du_3\wedge
 \left(\bigwedge_{i<k}dX_{i+1}\right)\wedge\mathcal C_k .
$$
The exact coefficients are
$$
\begin{aligned}
 \mathcal C_3
 &=3K(HK+LS)\sum_a A_a\wedge\Omega_a
       +6K^2 A_0\wedge A_1\wedge A_2,\\
 \mathcal C_2
 &= -\sum_a\big((HK+LS)B_a+2JK A_a\big)\wedge\Omega_a
    -2K\sum_{\mathrm{cyclic}} A_b\wedge A_c\wedge B_a .
\end{aligned}
$$
For a direct expansion, the terms containing $\Omega_a$ have
coefficient $F_{12}\wedge F_{3,a}-F_{13}\wedge F_{2,a}
+F_{1,a}\wedge F_{23}$ with arm slots $1,2,3$ and the
letter $a$ denoting a core slot.
The other six terms pair each arm with a distinct core slot, with
minus the permutation sign. The replay expands these fifteen matchings
using the unsimplified differential blocks, verifies the block
identities above, and compares every coefficient after rational
cancellation. Each core two-form occurs at most linearly and receives
its own pair of formal one-forms. The check therefore retains all
relative signs among the three-form coefficients.

## Factors and ordering for the core calculation

For each arm separately restore the tail determinant $[p,q]$, the
split multiplier above when needed, and the factor
$$
 \prod_{i=1}^k h_i b_i u_i^2 X_{i+1}.
$$
Indeed the intermediate holomorphic pair and the Pfaffian contraction
each contribute one $u_i$, and the terminal pair supplies $u_k^2$.
The change from $(x_i,s_i)$ to $(X_i,S_i)$ has block triangular
Jacobian $\prod_i X_{i+1}=\prod_i x_i^{i-1}$. This includes the
differentials $dX_1,dS_1$ from the core. The full square-root metric
denominator is still $\sqrt{\det G\,\prod_i h_i}$.

For orientation, reordering the two blocks of six holomorphic forms
into three arm pairs followed by the two blocks of three chord forms
takes twelve inversions. Moving $dS_2$ past $w_2$ adds one inversion
only at $k=3$. The chord six-form commutes with all the other factors.
Read the remaining differentials in order of the local volume in the
contraction, the nine core coordinates, the intermediate $dS$ forms,
and the terminal tail pairs. Number the [chart coordinates](original.md)
from zero, replacing $x,s$ by $X,S$ in each layer. The permutation
lists are

| First arm | Local volume | Core | Intermediate | Terminal | Inversions |
|---|---|---|---|---|---:|
| 3 layers | 7,10,13,8,11 | 0,1,2,3,4,5,6,16,17 | 9,12 | 14,15 | 50 |
| 2 layers | 7,10,13,8 | 0,1,2,3,4,5,6,11,12 | 9 | 14,15,16,17 | 36 |

The original chart and cycle signs multiply to one. Including the
three Gaussian pairings $(-1/2)^3$ gives $+1/8$ on $\mathcal C_3$
and $-1/8$ on $\mathcal C_2$ in these core coordinates.
If the core uses the two components of $O_1$ as coordinates, their
Jacobian from $(X_1,S_1)$ at fixed tails is $[M,P]$ on each arm.
In particular with the normalized first pair $(1,0),(-1,1)$ and
third source $(c,d)$ these two Jacobians are $m-n$ on the first
edge and $-c(m'-n')$ on the second, where $m',n'$ are the second
tail pair. The second tail determinant is $-c$ as well. These signs
account for the simultaneous use of positive displayed coefficients
in [base.py](base.py) and a separate second-arm sign in
[integrate.py](integrate.py).

Run the symbolic check from this directory with SymPy.

~~~sh
python -B local.py
~~~

The two series Jacobians are $x_2$ and $x_2x_3^2$. Nine signed
coefficients survive on the two-edge geometry and four on the
one-edge geometry. The computation is over rational functions and
uses no sampled metric or source values.
