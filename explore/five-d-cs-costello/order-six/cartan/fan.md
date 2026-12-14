# The three irreducible fan disks

In the original [one-corner disk integral](../planar/triangle/README.md#disk-formula),
$$
                 \boxed{T[611]<0,\qquad T[2033]>0,\qquad T[539]>0.}
$$
All three signs hold **pointwise on all eighteen positive lengths**.
These disks form the entire irreducible class 1099. Their sum is a
different question. Moving all three corners about their centroid
gives a class representative after changes of variables in the
integral. Its density takes both signs. The static chamber calculation
also uses a different integrand.

## A common network

Let $B=(0,0), A=(1,0), C=(0,1)$ be the three boundary vertices and
$H=(h,k)$ the interior hub. Write $l=1-h-k$. The rim is the path
$P_0=A,P_1,\ldots,P_5,P_6=C$ with weights $x_i$ from $P_i$ to
$P_{i+1}$. Every interior rim vertex $P_i$ is joined to $B$ with
weight $u_i$ and to $H$ with weight $v_i$. The remaining weights
are $v_0,v_6$ from $H$ to the two endpoints. These are all the
internal chords. Write $P_i=(r_i,s_i)$ and $z_i=1-r_i-s_i$.

For the three original labels the roles of the boundary vertices
are as follows. The moving vertex is always the one labelled 1,
moving away from 0. We use the common affine coordinates above in
computing magnitudes. The linear coordinate change has absolute
determinant one and acts on each of six positions.

| Disk | $(A,B,C)$ in original labels | Velocity |
|---:|---|---|
|611|$(1,0,2)$|$A$ away from $B$|
|2033|$(1,2,0)$|$A$ away from $C$|
|539|$(0,1,2)$|$B$ away from $A$|

Let $M$ be the weighted Laplacian grounded at the three boundary
vertices, $U=\det M$ and $X=\prod_{i=0}^5 x_i$. A **transfer**
between two specified vertices through an interior subset $S$ means
$$
        t_{aS}M_{SS}^{-1} t_{Sb},
$$
where the two vectors are edge weights into $S$ and from $S$.
Use zero for an empty subset. Direct edges, if needed, will be
added separately. These quantities are nonnegative, by the maximum
principle on the grounded network. Write $r,q$ for the transfers
from $A$ to $C,B$ respectively through all six interior vertices.
In particular $r>0$. Define the common positive multiplier
$$
             L=\frac{15 X^2 r^2}{8\pi^3 U^{11/2}}.                  \tag{1}
$$
We give the signed coefficient of the original radial volume as
$L$ times an explicit scalar.

For 611 the scalar is simply $-v_0$. For 2033 let $N$ be the
grounded minor of the five rim vertices and let $N'$ delete its
first row and column. Write $f'$ for the transfer between $B,H$
through vertices 2 to 5 of the rim. The scalar is
$$
                 \frac{4 v_0 q}{5r}
                  +\frac{x_0^2\det(N')f'}{5X}.                      \tag{2}
$$
For 539 a positive sum of ten elementary terms (two vanish)
is given below. We first explain the common reduction.

## The fixed-position metric

For linearly independent planar rows use the ordinary determinant
bracket, extended bilinearly to all pairs. Put
$$
 d_i=[P_i,H],\qquad E_i=[P_i,P_{i+1}],\qquad
 F_i=d_i-d_{i+1}-E_i .
$$
Thus $d_0=k$, $d_6=-h$, and $E_i,F_i$ are the two triangle areas
on opposite sides of a rim edge. We work first with all $d_i\ne0$.
These are generic conditions. For example the [replay](fan.py)
tests them at increasing lengths. In particular the $6\times6$
matrix $M$ and the five-vertex minor $N$ are positive definite.

At fixed positions regard the six $x_i$ as independent coordinates.
The equations at each $P_i$ solve for $u_i,v_i$ with absolute
determinant $|d_i|$, then the equations at $H$ solve for $v_0,v_6$
with determinant of magnitude $l$. Consequently the absolute
Jacobian for passing from the twelve spoke weights to the two
blocks of positions is
$$
                      l\,|\prod_{i=1}^5 d_i|/U^2 .                \tag{3}
$$
Indeed differentiation of equilibrium with respect to positions
uses two copies of $M$.

In the interior coordinate space let $e_i$ be the unit column for
$P_i$, taking $e_0=e_6=0$, and $e_H$ the column for $H$. Write
$$
 c_i=d_{i+1}e_i-d_i e_{i+1}+E_i e_H,\quad
 \omega_i=\frac{x_i}{d_i d_{i+1}},\quad
 X_* =\frac1l\sum_i\omega_i E_i F_i.
$$
The metric decomposes as
$$
              M=\sum_i\omega_i c_i c_i^{\mathsf T}
                         +X_*e_H e_H^{\mathsf T}.                  \tag{4}
$$
To see this, before grounding add $F_i e_B$ to $c_i$ and include
the boundary columns. These four coefficients sum to zero and
annihilate the position rows. Thus each outer product gives an
equilibrium matrix, with the prescribed negative off-diagonal
weight on its rim edge. Complete $e_H$ to
$e_H-h e_A-k e_C-l e_B$. Its outer product cancels the spurious
$H,B$ entry. All remaining interior entries agree by the unique
spoke solution. In particular
$$
             v_0=h X_* - x_0 E_0/k,\qquad
             r=k v_0 +x_0 s_1=hk X_* .                             \tag{5}
$$

Take $R$ with columns $-hk c_i/(d_i d_{i+1})$, and let $\mathbf 1$
be the column of six ones. Then $R\mathbf1=e_H$ by telescoping
$E_i/(d_i d_{i+1})=(s_{i+1}/d_{i+1}-s_i/d_i)/k$.
Expanding the minor with first column and hub row removed gives
$|\det R|=(hk)^5/|\prod_{i=1}^5d_i|$. In this **frozen** basis the
metric is
$$
 \begin{split}
 G&=R^{-1}MR^{-\mathsf T}=\operatorname{diag}(X_i)
                             +X_*\mathbf1\mathbf1^{\mathsf T},\qquad
 X_i=\frac{x_i d_i d_{i+1}}{(hk)^2},\\
 Y_i&=\omega_i E_i F_i/l=\gamma_i X_i,\qquad X_*=\sum_i Y_i .
 \end{split}                                                       \tag{6}
$$
The $\gamma_i$ stay constant along the fixed-position fibre.
Put $b_i=1/X_i$, $\lambda^{-1}=1/X_*+\sum b_i$. Then
$G^{-1}=\operatorname{diag}(b)-\lambda b b^{\mathsf T}$ and
$\lambda=X_*\prod X_i/\det G$.

## Contraction in one transverse direction

Hold the positions fixed and vary the chosen exterior vertex. Let
$D=R^{-1}\dot M R^{-\mathsf T}$ in the frozen basis. The desired
one-corner insertion is accounted for by this transverse derivative.
Indeed the combined variation of exterior positions and edge
weights has zero position derivative. In the original length
coordinates its edge part therefore gives the negative of the
desired position derivative. Its component tangent to the fibre
is immaterial because only five fibre directions remain modulo
scale. In coordinates consisting of those five directions followed
by the twelve positions, the contraction of the position volume
selects exactly the missing transverse direction in the Pfaffian,
with the common orientation sign fixed below.

In units of (1) the signed answer, up to a common orientation sign
for the given disk, is
$$
 \mathcal D(D)=\frac{l}{5\lambda}
   \sum_i Y_i\left( (D\mathbf1)_i-D_{ii}-5\lambda(Db)_i\right).     \tag{7}
$$
Here are the contraction and normalization details. For a centered
Gaussian column $g$ of covariance $G^{-1}$ the Pfaffian on six
directions is $(-1/2)^3$ times the mean determinant of the six
columns $dG\,g$, by the Gaussian pairing rule. Use five fibre
directions fixing $X_*$, which is positive by (5). Their transformed
columns are $\operatorname{diag}(g)\,\delta X$ with
$\gamma^{\mathsf T}\delta X=0$. Expansion against $Dg$ therefore
uses the sum over $i$ of
$\gamma_i\mathbb E((Dg)_i\prod_{j\ne i}g_j)$ times a common
factor. The off-diagonal covariances are $-\lambda b_i b_j$.
For $g_i\prod_{j\ne i}g_j$ the moment is $-15\lambda^3\prod b_j$.
Replacing the first $g_i$ by $g_k$ for $k\ne i$ gives
$3\lambda^2 (\prod b_j)/b_i$ times $1-5\lambda b_k$, by separating
the three pairings in which the two $k$ entries pair together.
This gives the sum in (7). At $D=\mathbf1\mathbf1^{\mathsf T}$
that sum is $5\lambda$, by (6).

For this last normalization take $x_0$ fixed instead. The five
columns from $dx_1,\ldots,dx_5$ lose their rank-one terms against
the last column $\mathbf1(\mathbf1^{\mathsf T}g)$. The remaining
Gaussian moment is $15\lambda^3\prod_{i=1}^5 b_i/X_*$, since
$G^{-1}\mathbf1=\lambda b/X_*$. Include (3), the Pfaffian
congruence factor $|\det R|$, the change $dX_i/dx_i=X_i/x_i$,
and the radial division by $x_0$. The magnitude becomes
$$
 \frac{15l |\prod_{i=1}^5d_i|\,|\det R|}{8\pi^3 U^{5/2}}
             \left|\frac{\lambda^3}{X_* X}\right| = lL .
$$
The last equality follows by substituting (5), (6) and
$\prod X_i=-X(\prod_{i=1}^5d_i)^2/(hk)^{11}$.
This proves the normalization in (7).

## The two endpoint motions

In a variation of $A$ take the rim weights fixed. Motion away
from $B$ changes only the scale of $c_0$ in the grounded space,
with derivative $c_0$. The relative derivatives of $d_0,E_0$ are
one, $\dot F_0=F_0+d_1$ and $\dot l=h$ (the barycentric coefficient
of $B$ for the fixed hub). Thus
$$
 D=X_0 e e^{\mathsf T}+
        \left(Y_0+Y_0d_1/F_0-hX_*/l\right)\mathbf1\mathbf1^{\mathsf T},
$$
where $e$ is the first coordinate column in the transformed
basis. By (7) the scalar is $lY_0d_1/F_0-hX_*=-v_0$.

For motion away from $C$ put $s=(h+k)/k$.
Now $\dot d_0=s d_0$, $\dot l=0$,
$\dot E_0=s E_0+d_1/k$, $\dot F_0=s F_0-l d_1/k$ and
$\dot c_0=s c_0+(d_1/k)e_H$. Substitution in (4) gives
$$
 D=s X_0 e e^{\mathsf T}+\left(s Y_0+
          \frac{x_0(F_0-l E_0)}{k^2 l}\right)\mathbf1\mathbf1^{\mathsf T}
       -\frac{h X_0}{k}(e\mathbf1^{\mathsf T}+\mathbf1 e^{\mathsf T}).
$$
Let $m=X/\det N$, the transfer from $A$ to $C$ through the
five-vertex rim, by the tridiagonal cofactor. Put $S=U/\det N$.
Then $1/\lambda=-(hk)^2 S/(mr)$ by (5) and (6). Using
$q=l v_0+x_0z_1$, $E_0=s_1$ and $F_0=k z_1-l s_1$ in (7) yields
$$
 \begin{aligned}
 \mathcal D(D)
 &=\frac{x_0(F_0-l E_0)}{k^2}
   -\frac{lh X_0}{k}
    \left(\frac{X_*-Y_0}{5\lambda}
                     +\frac{Y_0}{X_*}-\frac{X_*}{X_0}\right)\\
 &=\frac{v_0 q}{r}+\frac{x_0 S}{5 m r}
                                (l r_1 r-h s_1 q).                 \tag{8}
 \end{aligned}
$$
To simplify this expression let $a=x_0^2(N^{-1})_{11}$, let $p,f$
be the rim transfers from $A$ to $B$ and $H$ to $B$, respectively,
and $w$ the rim transfer from $A$ to $H$. Eliminating the rim gives
$$
 hS=v_0+w,\quad lS=f,\quad q=p+hf,\quad r=m+k(v_0+w),\quad
 x_0r_1=a+h w,\quad x_0s_1=m+k w .
$$
Hence (8) equals $4v_0 q/(5r)+(af-pw)/(5m)$. Taking the Schur
complement at the first rim coordinate in $N^{-1}$ gives
$af-pw=af'$, proving (2).

## Motion of the apex

For 539 move $B$ away from $A$. Write the rim harmonic extension
when $H$ is also grounded as
$$
             P_i=a_i A+c_i' C+g_i H+b_i' B .
$$
All four coefficients are positive and sum to one. They are the
four columns of $N^{-1}$ times the rim-to-terminal weights. Write
$f_L,f_R$ for the transfers from $B$ to $H$ through the rim nodes
strictly before and strictly after $i$, respectively. Let $w_R$ be
$v_6$ plus the transfer from $C$ to $H$ through the nodes strictly
after $i$. These three quantities depend on $i$. The scalar for
539 is
$$
 \boxed{\displaystyle
    \sum_{i=1}^5 u_i\left(
         \frac{6-i}{5}\,\frac{c_i' f_L}{m}
         +\frac{i-1}{5r}\left(
            \frac{k a_i}{m} w_R f_L+
               s_i\left(\frac{w_R b_i'}{c_i'}-f_R\right)
                         \right)\right).}                           \tag{9}
$$

First we derive it. Move the apex with velocity $-A$. Hold the
rim weights fixed, and superpose the five spoke variations. On
spoke $i$ the linearized equation is
$\dot u_i P_i+\dot v_i(P_i-H)=-u_i A$. Thus
$\dot v_i=-u_i s_i/d_i$ and
$\dot u_i+\dot v_i=-u_i k/d_i$. The hub equation fixes the
derivatives of $v_0,v_6$, with total diagonal change
$-u_i s_i z_i/(d_i l)$ at the hub, obtained by applying the affine
barycentric function for $B$ to that equation.

Let $\chi$ be the indicator column of indices $0,\ldots,i-1$
in the transformed coordinates. Direct substitution in $R$ gives
$$
 R^{-1}e_i=\frac{s_i}{k}\mathbf1+\frac{d_i}{hk}\chi .
$$
Completing the square therefore gives the contribution to $D$ as
$$
 -\frac{u_i k}{d_i}\left(
  \frac{d_i^2}{h^2 k^2}\chi\chi^{\mathsf T}
 +\frac{s_i}{k}\left(\frac{z_i}{l}-\frac{s_i}{k}\right)
        \mathbf1\mathbf1^{\mathsf T}\right).
$$
Writing $Y=\sum_{j<i} Y_j$ and $b=\sum_{j<i}1/X_j$ temporarily,
formula (7) gives the following scalar per unit $u_i$,
$$
 -\frac{s_i(k z_i-l s_i)}{k d_i}
  -\frac{l d_i Y}{h^2 k}
           \left(\frac{i-1}{5\lambda}-b\right).                  \tag{10}
$$
Two partial-chain identities remove the possible signed denominators.
$$
 b=\frac{h^2 k c_i'}{m d_i},\qquad
 lY=f_L+\frac{m s_i(k z_i-l s_i)}{k d_i c_i'} .                    \tag{11}
$$
For the first, extend $a_j,c_j'$ by the endpoint values $(1,0)$
and $(0,1)$. The rim equations imply
$x_j(a_j c_{j+1}'-c_j'a_{j+1})=m$, since consecutive expressions
are equal and $x_0 c_1'=m$. Thus
$1/(x_j d_j d_{j+1})=(c_{j+1}'/d_{j+1}-c_j'/d_j)/(k m)$.
For the second, take only the first $i$ four-point stresses of
(4) before grounding and eliminate the strictly intervening rim
nodes. This is the ordinary Schur complement with their principal
minor of $N$. These nodes have exactly their original rows because
both adjacent stresses were retained. On $A,P_i,H,B$ the resulting
matrix kills the constant and both position rows. It must be the
rank-one affine stress, with off-diagonal $A,P_i$ entry
$-m/c_i'$ by the chain cofactor
$c_i'=\det N_{<i}\prod_{j=i}^{5}x_j/\det N$.
Its $H,B$ entry is the second term on the right of (11). On the
other hand this entry was $lY$ before elimination and loses $f_L$
under the Schur complement. This proves (11).

The expression (10) is affine in $(i-1)/5$. At parameter zero
(11) gives $c_i' f_L/m$. At parameter one, using
$1/\lambda=-(hk)^2 S/(mr)$ and $d_i=k a_i-h c_i'$, it becomes
$$
 \frac{(c_i'm+k^2 S a_i) f_L/m
                 +(k S b_i'/c_i'-l S)s_i}{r}.
$$
To check this substitution use $k z_i-l s_i=k b_i'-l c_i'$.
Eliminating all rim nodes except $i$ gives diagonal
$\nu=m/(a_i c_i')$ at $i$ since eliminating it recovers $m$.
Hence
$$
 k S=w_R+\nu c_i' g_i,\qquad l S=f_L+f_R+\nu b_i' g_i .
$$
Substitute $s_i=c_i'+k g_i$ to obtain (9).

Finally $w_R b_i'/c_i'>f_R$. For $i=5$ this is immediate.
Otherwise let $K$ be the inverse right-hand rim minor, with
indices starting at 1 and ending at $n=5-i$. For $p\le q$,
$K_{pq}=L_p R_q$ with positive factors by the tridiagonal
cofactor formula (the numerator is the product of the two
outside principal minors and the intervening path weights).
Positive principal two-by-two minors imply that $L_p/R_p$
increases. Therefore for all $p,q$
$$
                    K_{pn}K_{1q}/K_{1n}\ge K_{pq}.
$$
With $v,u$ restricted to these $n$ nodes, we have
$w_R=v_6+x_5 v^{\mathsf T}K_{:,n}$ and
$b_i'/c_i'\ge K_{1,:}u/(x_5 K_{1n})$, by eliminating those nodes
first and comparing the weights at $i$ towards $B,C$. The product
strictly exceeds $v^{\mathsf T}K u=f_R$, as desired. Thus (9) is
strictly positive.

## Signs and exact controls

All expressions (1), (2), (9) use only strictly positive grounded
determinants and strictly positive transfers in denominators. The
generic calculation of magnitudes extends by continuity, including
at a vanishing $d_i$. Since none of these magnitudes vanishes,
the connected positive orthant requires just one orientation
test per disk. At all weights one, $U=3795$ and $Ur=1459$. The
signed scalars in units of (1) are
$$
          -1,\qquad \frac{513618}{7295},\qquad
                       \frac{934764}{7295}
$$
in the order 611, 2033, 539. The [exact direct check](fan.py)
uses the original six-cycle Pfaffian and both position blocks in
the sorted chord order with the first differential omitted. It
checks all three formulas at unit, increasing and uneven integer
weights, and checks the apex formula also at the
[centroid sign test](../../../../notes/reviews/2026-12-13-height.md).
No unproved sign inference from sampling is needed.

~~~sh
python3 -B fan.py | cmp - fan.json
~~~
