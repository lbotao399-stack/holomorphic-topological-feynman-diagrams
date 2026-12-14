# Two interacting squares at order five

Use the [individual chamber normalization](README.md#1-coordinates-and-signs).
Take four Wilson slots listed in order, the first two on A,
the others on B. Each spoke is oriented from its slot to the
bulk vertex with the same index, starting at zero. After these
four edges take the seven bulk edges
$$
  4\longrightarrow0\longrightarrow1\longrightarrow5
   \longrightarrow3\longrightarrow2\longrightarrow4,
                   \qquad 4\longrightarrow5.                   \tag{1}
$$
At each bulk vertex order the triple by increasing edge label.
Take perpendicular tangents, spectral separation $Z=z_A-z_B$
and holomorphic derivative counts $j_0,\ldots,j_3$ in the
listed order. Put $J=\sum j_i$ and $J_A=j_0+j_1$.

**Result.** The original scalar of this connected chamber,
before color, couplings and any symmetry factor, is
$$
                  \frac{(-1)^{J_A}(4+J)!}
                       {256\pi^4 Z^{5+J}}\,\mathcal I_j .       \tag{2}
$$
Every $\mathcal I_j$ is strictly positive and has a finite
evaluation in multiple zeta values through weight six.
The ordinary coefficient at zero derivatives uses just
$$
         \boxed{\mathcal I_0 =
          \frac{31\pi^6}{2520}+\frac{259\pi^4}{360}
                           +\frac{28\pi^2}{3}-174 .}           \tag{3}
$$
The sign in (2) includes the flags and both line orders.
In particular (3) determines a single fifth-order interaction
with six bulk vertices, without using the crossing assembled
from Ward identities.

## 1. Resistance density

Here $t_0,\ldots,t_{10}$ are **resistances**, the reciprocals
of the positive parameters in the original chamber formula.
Write
$$
\begin{gathered}
 a=t_0+t_1,\quad b=t_5,\quad c=t_{10},\quad d=t_8,\quad
 e=t_2+t_3,\qquad x=t_4+t_6,\qquad y=t_7+t_9,\\
 Q=\begin{pmatrix}
 a+b& b&0&0\\
 b&b+x+c&c&0\\
 0&c&d+y+c&d\\
 0&0&d&d+e
 \end{pmatrix}.
\end{gathered}
$$
In this note $c$ is the resistance of the common edge.
Let $T=\det Q$, $U_A,U_B$ the principal minors omitting
the first or last index respectively and $D$ the middle
two-by-two principal minor. Let $l_i$ be the positive
terminal shares of a unit current from A to B in the
[spectral network](joint.md#two-lines), with
$l_0+l_1=l_2+l_3=1$. With elementary measure on the
unit simplex $\sum t_i=1$ in ten independent entries,
the normalized integral is
$$
       \mathcal I_j=\int
         \frac{b c d D}{T U_A^2 U_B^2}\prod_i l_i^{j_i}\,dt .
                                                               \tag{4}
$$

### Cycle rows and horizontal integrals

Ground the two slots on each line to their common
spectral point. Use a four-row matrix $K$ of solutions
of homogeneous flow conservation on the resulting graph.
To specify its rows, the linear combination with coefficients
$(A,S,V,B)$ has edge values
$$
   (A,-A,B,-B,S,S+A,S,-V,-V-B,-V,-S-V) .
$$
Append the path row
$P=(1,0,-1,0,-1,0,0,0,0,-1,0)$ to form $C$.
These are integral bases with no index factor. Indeed the
free coordinates are recovered as the net flow and the
entries on edges $0,4,7,2$ after removing the path.
For the diagonal resistance matrix $t$ put
$$
 G=Ct C^t,\qquad Q=KtK^t,\qquad U=\det G .
$$
By complementary incidence minors $U$ is the grounded
spectral determinant multiplied by $\prod t_e$. The
last column of $C^tG^{-1}$ is the current at unit
voltage and its total flow is $T/U$. To verify this,
all four original cycles have zero voltage drop on that
column and the path drop is one.

In the first real coordinate, the slots on A are free
and those on B are fixed at zero. Its cycle rows $K_A$
are the last three of $K$, since both A-spoke currents
vanish in the homogeneous flows at free leaves.
In the second coordinate the roles interchange and
$K_B$ uses the first three. Write $Q_A=K_A t K_A^t$
and likewise for B. The corresponding horizontal
Laplacian determinants multiplied by $\prod t_e$ are
$U_A,U_B$. All determinant identities also follow by
expanding the cycle Gram determinants in minors. A
nonzero maximal minor corresponds to a complementary
tree under the specified ground identifications and
has absolute value one, by recovering integral flows
on the tree from their complementary entries.

Temporarily integrate over unrestricted horizontal
positions with their centered Gaussian law. In the
first coordinate let $Y_e$ be the initial minus final
position divided by $t_e$ on edge $e$. Put $L$ equal
to slot zero minus slot one and write
$$
 \begin{split}
  2\mathbb E YY^t &= t^{-1}-K_A^t Q_A^{-1}K_A = M ,\\
  2\mathbb E YL &= K^t\operatorname{adj}(Q)_{:1}/U_A = v,\qquad
  2\mathbb E L^2 = T/U_A=\sigma_A .
 \end{split}                                                    \tag{5}
$$
The column index 1 denotes the first row coordinate of
$Q$. The covariance identity follows by splitting edge
space into incidence and cycle directions orthogonal for
the resistance form. Equivalently multiply the first
identity by the cycle rows and resistance-weighted
incidence columns to check it on a basis. The middle
vector is the unit flow from slot zero to slot one with
all other original cycle drops zero, by the inverse
grounded Laplacian. Its energy is the last quantity.
The other axis uses slots two and three and the last
column of the adjugate.

Exactly three numerator positions occur in each real
coordinate, since eight of the eleven differentials on
that axis fill the six bulk and two Wilson entries.
Condition on $L$ and take the half-line $L<0$. Then
$$
 \mathbb E\big[\mathbf1_{L<0}Y_iY_jY_k\big]
 =
 -\frac{\sigma_A(M_{ij}v_k+M_{jk}v_i+M_{ki}v_j)-v_iv_jv_k}
         {4\sqrt{\pi}\,\sigma_A^{3/2}} .                       \tag{6}
$$
Indeed the conditional mean is $vL/\sigma_A$, the
conditional covariance $(M-vv^t/\sigma_A)/2$ and the
first and third negative half-moments are
$-\sqrt{\sigma_A}/(2\sqrt\pi)$ and
$-\sigma_A^{3/2}/(2\sqrt\pi)$. The two real coordinates
are independent. Spectral numerators divided by their
resistances use the unit-voltage column above times
$\bar Z$, since all purely centered barred moments vanish.

### An exterior identity

We prove a cancellation before performing any heat integrals.
Remove the two prefactors $-1/(4\sqrt\pi\,\sigma^{3/2})$
of (6), all powers of $\bar Z$, and the factor $2^5$
from the five barred numerator positions. With the signed
complementary incidence minors in the original Wilson
column order, the remaining sum is
$$
                 -\frac{4b c d D\,T^7}{(U_A U_B)^3 U^4}.       \tag{7}
$$

Here are the details of the compact determinant check.
Introduce eleven odd variables $\psi_e$ for the edge
columns and set $W=C\operatorname{diag}(\psi)C^t$.
For the three axes remove the full-rank incidence
columns first. The residual rows are obtained by applying
$K_A,K_B,C$ to the corresponding edge numerators.
Indeed taking incidence columns first is the complementary
minor expansion, with the cycle bases above contributing
at most one global sign. In particular the five spectral
rows are $W G^{-1}_{:5}$, with 5 denoting the last index.

Write $W_4$ for the upper four-by-four block. It is
tridiagonal with seven independent odd entries
$$
       \omega=(W_{11},W_{12},W_{22},W_{23},W_{33},W_{34},W_{44}).
$$
Use increasing indices in the submatrix omitting the first
row and column to define $W_A$, and similarly $W_B$
omitting the last. Define
$$
 f=(W_4\operatorname{adj}(Q)_{:1})_{\{2,3,4\}},\qquad
 F=W_A\operatorname{adj}(Q_A)W_A .
$$
The three-form representing the first numerator in (6)
is, up to the overall minus,
$$
 S_A/U_A^3,\qquad
 S_A=f_1f_2f_3+T(f_1F_{23}+f_2F_{31}+f_3F_{12}).
$$
Indeed the diagonal part of $M$ gives a repeated odd
variable and the other part supplies $-F/U_A$. The
cyclic signs come from moving the odd variables to
row order. Define $S_B$ by the other row set and
last column. Their product is
$$
 S_A S_B = 4 b c d D\, T^3\,\iota_Q
              (\omega_1\cdots\omega_7),                         \tag{8}
$$
where contraction uses the seven entries of $Q$ in the
same order. For a direct polynomial proof expand the
two three-forms on the seven generators. The coefficients
of the six-forms missing successive entries, after
dividing by $4bcdDT^3$, are
$$
       a+b,\quad -b,\quad b+x+c,\quad -c,\quad
                   c+y+d,\quad -d,\quad d+e .
$$
The [replay](fifth.py) expands both sides with integer
polynomial coefficients, using a minus for every
inversion of two generators.

The four other independent odd variables are
$w=W_{1:4,5}$. The change from the edge generators
to $(\omega,w)$ is unimodular. The three single-edge
entries are the off-diagonals of $W_4$ and each
remaining diagonal, after their subtraction, is the
sum on a pair of edges. The $w_i$ select one member of
each pair up to sign. Moreover
$W_{55}=\lambda^t w$ with $\lambda=(1,-1,1,-1)^t$.
Write $G=\left(\begin{smallmatrix}Q&g\\g^t&r\end{smallmatrix}\right)$.
Then $r=\lambda^t g$. Write $(u,v)^t$ in block form
for $G^{-1}_{:5}$, with $v=T/U$. To multiply the
spectral rows against (8), take one occurrence of
$W_4$ evaluated at $Q$ and all four entries of $w$.
This amounts to the determinant
$$
       \det\begin{pmatrix}
        v\,1_4 & Q u\\
        (u+v\lambda)^t &0
       \end{pmatrix}
      =-v^3(u+v\lambda)^tQ u
      =v^4 ,
$$
since $Q u=-v g$ and $g^tu+rv=1$. This proves (7)
up to the one constant orientation sign.

For that sign one may evaluate at unit resistances.
For each partition into $3,3,5$ edge labels use the
first, second and third auxiliary row respectively
on the indicated edges. Delete those rows of the
block incidence in the Wilson coordinate order, then
the bulk triples. The complementary determinant has
sign $(-1)^{55+\sum i}$ times the determinant in the
remaining row order, with $i$ the deleted zero-based
indices. This is the Laplace sign for moving the
eleven auxiliary columns to the front. Of 9,240
partitions, 408 have nonzero determinant. Their sum
weighted by the two numerators of (6) and the five
spectral means is $-5268480/4750104241$ at
$(U_A,U_B,T,U)=(41,41,112,224)$. This fixes the
negative sign in (7).


### Remaining factors and scale

The flag permutation has 42 inversions, so its sign is
positive. The propagator sign is $(-1)^{11+6+J_A}$.
The two real Gaussian integrals give
$\pi^8\prod t_e/\sqrt{U_AU_B}$. The complex integral
gives $\prod t_e/U$ times
$\exp(-|Z|^2 T/U)$ after the bulk measure constants.
The heat measures are $\prod dt_e/t_e^3$.
One factor of $t_e$ per edge is already assigned by
dividing its chosen numerator by $t_e$. Thus no
individual edge powers remain. Besides $(-1)^{J_A}$
each endpoint derivative supplies
$\bar Z (T/U)l_i$. Multiplying (7), the two prefactors
of (6), $2^5/(2\pi)^{11}$ and these Gaussian factors
now gives the density
$$
 \frac{(-1)^{J_A}\bar Z^{5+J}}{256\pi^4}
 \frac{b c d D\,T^4}{(U_A U_B)^2 U^5}
       (T/U)^J \prod l_i^{j_i} \exp(-|Z|^2 T/U)
                                     \prod dt_e .
$$
The radial resistance integral contributes
$(4+J)!(U/(|Z|^2 T))^{5+J}$ at fixed simplex ratios.
This proves (2) and (4). The [absolute moment bounds](README.md#3-uniform-decay-of-every-monomial)
apply before horizontal integration, justifying the
exhaustion from compact positive heat ranges.

## 2. Six elementary variables

The following variables are independent of all derivative
orders. Use $p,q>0$ with $p+q<1$ and $r,s,R,S$ in the
unit interval. Set
$$
              P=p+(1-p)r,\qquad Q'=q+(1-q)s .
$$
For bare spokes the integral (4) is
$$
 \boxed{\displaystyle
 \int\frac{pq(1-p-q)(1-r)(1-s)(1-R)(1-S)}
             {P^2 (Q')^2(1-rsRS)}
             \,dp\,dq\,dr\,ds\,dR\,dS.}                         \tag{9}
$$
To include the shares use four additional independent
uniform variables $A,B,X,Y$ in $[0,1]$. Take
$l_1,l_3$ from the unique solution of
$$
\begin{aligned}
 l_1={}&(1-R)A+R(1-p)(1-r)X
          +R\,\frac{P}{Q'}\,[q(1-s)Y+s l_3],\\
 l_3={}&(1-S)B+S(1-q)(1-s)Y
          +S\,\frac{Q'}P\,[p(1-r)X+r l_1].
\end{aligned}                                                   \tag{10}
$$
Multiply (9) by $\prod l_i^{j_i}$ averaged over these
four variables. This average is a polynomial moment,
computed by replacing each independent power of degree
$k$ by $1/(k+1)$. The determinant of (10) is $1-rsRS$.
All four shares are strictly positive on the interior.

For the derivation, split the paired resistances by
$$
         A=t_0/a,\quad B=t_2/e,\quad X=t_4/x,\quad Y=t_9/y .
$$
This gives the extra factor $a e x y$.
Use the projective gauge $c=1$, permitted by
homogeneity of (4) including its measure. Put
$u=b+x,\ v=d+y$ so $D=uv+u+v$, and define
$$
 \alpha=\frac{b(x(1+v)+v)}{D},\qquad
 \beta=\frac{d(y(1+u)+u)}{D},\qquad z=\frac{bd}D .
$$
Eliminating the middle two rows gives
$$
       U_B=D(a+\alpha),\quad U_A=D(e+\beta),\quad
       T=D((a+\alpha)(e+\beta)-z^2).
$$
Take $R=\alpha/(a+\alpha), S=\beta/(e+\beta)$.
The remaining measure on $u,v,b,d,R,S$ is
$$
 \frac{xy(1-R)(1-S)}
 {D^2(x(1+v)+v)(y(1+u)+u)(1-RS z^2/(\alpha\beta))}.
$$
Here the displayed density uses ordinary differentials.
At fixed $u,v$ set
$$
 L=u+u/v,\quad M=v+v/u,\qquad
 r=\frac{b v}{u(x(1+v)+v)},\qquad
 s=\frac{d u}{v(y(1+u)+u)} .
$$
Then $z^2/(\alpha\beta)=rs$,
$x=u(1-r)/(1+Lr)$ and $y=v(1-s)/(1+Ms)$.
The two Jacobians cancel $x(1+v)+v$ and
$y(1+u)+u$ up to the factors $u/v$ and $v/u$
and one inverse power of each new denominator.
Finally $LM=1+D$ and
$du\,dv=D\,dL\,dM/((1+L)(1+M))$. Putting
$p=1/(1+L),q=1/(1+M)$ gives (9).

The unit flow is the path row transposed minus
$K^tQ^{-1}g$. In particular $l_1$ and $-l_3$ are
the first and last entries of $Q^{-1}g$. Here
$g=(t_0,-t_4,t_9,-t_2)^t$. Elimination has off-diagonal
entry $z$ and right hand sides
$$
      aA+b((1+v)xX+yY)/D,\qquad
     -eB-d(xX+(1+u)yY)/D .
$$
Substitution gives precisely (10).

### A finite alphabet at arbitrary jets

After computing the four elementary moments in (10)
the only possible denominator factors in (9) are
$P,Q',1-rsRS$. Integrate in the order $R,S,p,q,r,s$
by partial fractions and integration by parts. The
first two integrations leave only the factors
$r,s,1-rs$ and iterated logarithms in $rs$ on
$0,1$. The $p$ letter besides the endpoints is
$-r/(1-r)$ and the upper limit is $1-q$. Hence the
$q$ letters including endpoints are
$$
          0,\quad 1,\quad -s/(1-s),\quad 1/(1-r).
$$
The last two differ by $(1-rs)/((1-r)(1-s))$.
All endpoint and letter differences factor using
$r,s,1-r,1-s,1-rs$. Thus the last two steps have
letters $0,1,1/s$ in $r$, then $0,1$ in $s$.

For detail on this reduction, a repeated pole times a
word of logarithmic integrals can be integrated by
parts, differentiating the word and lowering its length.
For a simple pole, append the corresponding differential.
To change variable order, differentiate a word in the
moving letters. For a moving pole the differentiated
kernel is a total derivative in its integration variable.
Taking the adjacent boundaries and using partial fractions
leaves shorter words times logarithmic differentials of
endpoint and letter differences. This proves the indicated
alphabet by induction and raises length by at most one
per integration. The constants use the same reduction
on boundary intervals. In the $p,q$ step, for example,
at $r=1$ the extra $p$ letter goes to infinity and at
$s=1$ the extra $q$ letter does likewise. In the remaining
two-variable alphabet one can fix $r=0$ first, when
$1-rs=1$. Equivalently take a limit from the interior,
with coincident endpoints regularized. Any resulting
logarithmic scale uses the same factors.

All endpoints can be taken as constant terms of
power-log expansions, by temporarily cutting off the
ends of an interval. The grouped integral converges
by (4) and positivity of the current shares, with
absolute integrability of the original grouped
integrand. The truncated signed expressions must be
recombined before taking their finite parts. All
singular powers and logarithms then cancel at each
convergent inner integral. The letters above lie outside
the open integration intervals, and all the final
constants are regularized words in $0,1$, hence
multiple zeta values of weight at most six by the
endpoint argument in Section 4.


## 3. Integrating the ordinary chamber

Set $t=rs$ and use $u=1-t$ in the rest of the proof.
The $R,S$ integration in (9) is
$$
 H(t)=\sum_{m=1}^\infty \frac{t^{m-1}}{m^2(m+1)^2}
     =\frac{(1+t)\operatorname{Li}_2(t)-2u\log u-3t}{t^2}
$$
by the geometric series and ordinary partial fractions.
Here $\operatorname{Li}_j(t)=\sum_{n\ge1}t^n/n^j$.
The result of the other integrations at fixed $t$ is
$$
\begin{aligned}
 L(t)&=\operatorname{Li}_2(u)+\tfrac12\log^2 t,\qquad
 Y(t)=\int_t^1 L(x)\,dx/x,\\
 J(t)&=\frac{(1+3t)Y(t)-(9+5t)\log t}{u^2}
                  -\frac{14+4L(t)}{u},\\
                       \mathcal I_0&=\int_0^1 H(t)J(t)\,dt .
\end{aligned}                                                    \tag{11}
$$
The simplicity of the last integrand relies on retaining
both ends of the ordered triangle.

To prove (11), write $A=1/(1-r),B=1/(1-s)$,
$\alpha=A-1,\beta=B-1$ and $W=A+B-1=uAB$. First
$$
\begin{aligned}
 K &=\int_{p+q<1}\frac{dp\,dq}{(p+\alpha)(q+\beta)}\\
   &=\log r\log s+\operatorname{Li}_2(1-t)
           -\operatorname{Li}_2(1-r)-\operatorname{Li}_2(1-s),\\
 F &=\int_{p+q<1}\frac{(1-p-q)\,dp\,dq}{(p+\alpha)(q+\beta)}
      = WK+A\log r+B\log s+2 .
\end{aligned}
$$
In each integral $p,q$ are positive. For the first
formula integrate $q$, then differentiate in $\alpha$.
The result is $\log s/\alpha-\log t/W$ after integration
by parts and agrees with the displayed functions.
Both values vanish at $\alpha=\infty$. For $F$ subtract
the two linear denominators from $W$ in the numerator.
Applying $AB(1+\alpha\partial_\alpha)(1+\beta\partial_\beta)$
to $F$ gives precisely the $p,q$ integral of (9) with
the $R,S$ part removed. Its value is
$$
 G(r,s)= AB\left[(2W-1)K+(3A-1)\log r+(3B-1)\log s
                             +5-\tfrac tu\log t\right] .
$$
For instance $F_\alpha=K+(B\log s+1)/\alpha$.

Now $J(t)=\int_t^1 G(r,t/r)\,dr/r$. At fixed $t$ use
$\partial=r\,d/dr$ and note
$$
 \partial K=B\log s-A\log r,\qquad
 u AB(2W-1)=2\partial(A-B)+(1+3t)AB.
$$
Integrate by parts on the derivative of $A-B$.
Expanding all terms except $(1+3t)ABK$ gives the identity
$$
 uG=(1+3t)ABK
  +\partial\{2(A-B)K+5(A\log r-B\log s)\}
                 +2(A\log r+B\log s)-5 .
$$
The braces at $r=1$ give $-7(1+\log t/u)$ and at
$r=t$ their negative. The last two terms integrate to
$-4L(t)+5\log t$. Finally put
$V(t)=u\int_t^1 AB K\,dr/r$. By symmetry
$$
 V(t)=\int_t^1 \left(\frac{2}{1-r}+\frac1r\right)
                              K(r,t/r)\,dr .
$$
Differentiation under this last integral gives
$$
 V'(t)=\frac{1}{ut}\int_t^1
         \left(\frac{2\log r}{1-r}+
               \frac{\log t}{r}
               -\frac{(1+t)\log(t/r)}{r-t}\right)dr
             =-\frac{L(t)}t .
$$
Here $K(t,1)=0$, and the apparent endpoint poles in
the differentiated integrand have finite limits for
$t$ in compact interior intervals. At $t=1$ the
triangle representation bounds $K$ by
$1/(2\alpha\beta)$, so $V(1)=0$. Thus $V=Y$,
which proves (11).

## 4. Exact endpoint reduction

For reproducibility the following direct calculation
reduces (11) using two differential forms and finite
rational arithmetic. Write $H_w$ for the word $w$ in
the two forms $dt/t,dt/(1-t)$ labelled $0,1$.
The first letter is outermost, the empty word is one,
and nonempty words have zero constant term at zero.
Thus $H_0=\log t,\ H_1=-\log(1-t)$ and
$H_{01}=\operatorname{Li}_2(t)$. Write $Z(w)$ for
the constant term at one. Only in this section $Z(w)$
denotes an endpoint value, independently of the external
spectral separation. Differentiating and taking the
constant at one gives
$$
 L=Z(01)+H_{10}+H_{00},\qquad
 Y=-Z(01) H_0-H_{010}-H_{000}-2Z(001).
$$
In particular $Z(010)=-2Z(001)$ by shuffling $01$ with
$0$. Shuffle products follow by partitioning the product
of integration simplices into their orders. The same
identity holds at regularized endpoints by taking the
constant coefficient of polynomials in the endpoint log.

Expand $HJ$ and shuffle products of words on $t$.
The rational factors have poles only at $0,1$ of order
at most two and vanish at infinity. Integrating a
simple pole prepends its letter. For a repeated pole
and word $F$ use
$$
 \int_0^1 F\,dt/t^2=[-F/t]_0^1+\int_0^1 F'\,dt/t,\qquad
 \int_0^1 F\,dt/u^2=[F/u]_0^1-\int_0^1 F'\,dt/u .
$$
All brackets and integrals use constant terms at
each end. This operation is linear and sums to the
ordinary integral because (9) converges. The only
boundary jets needed are the constant and linear
powers of $t$ or $u$, keeping their log polynomials.
If $x$ is the local logarithm, differentiation of
the linear power replaces its polynomial $P$ by
$P+P'$, up to the orientation sign. Its inverse is
the terminating sum $P-P'+P''-\cdots$.

Here are full reduction rules for the constants used
in the [endpoint replay](fifth_endpoint.py). Remove
leading ones and trailing zeros using the shuffle
with $Z(1)=Z(0)=0$. For a convergent word
$0^{n_1-1}1\cdots0^{n_d-1}1$, $n_1\ge2$,
geometric expansion gives the sum of
$\prod_j k_j^{-n_j}$ over $k_1>\cdots>k_d\ge1$.
Reflection $t\mapsto1-t$ reverses the word and swaps
zero and one. Products of convergent sums are the
sum over interleaved decreasing lists, adding the
two exponents at each equality.

Use also the equality of this merged-list rule with
the shuffle when multiplying one convergent word
by the single letter $1$. To justify the endpoint,
compare the series at $0<t<1$. The product carries
$t^{m+k_1}$ for the additional summation index $m$.
The list rule instead assigns $t^{\max(m,k_1)}$.
For $m\le k_1$ the difference tends to zero under
a summable bound, since a further harmonic sum costs
at most $1+\log k_1$. For $m>k_1$ the difference
summed in $m$ is bounded by
$(1-t^{k_1})t^{k_1+1}/((k_1+1)(1-t))\le1$ and
converges to zero for each fixed $k_1$. Thus the
constant terms agree.

At each weight two through six, use all reflections,
both product rules on all pairs of convergent words
of that total weight and the preceding single-letter
identity. The equation counts are $1,3,8,20,48$,
including trivial equations. Keeping the single
zeta values of weights two, three and five free,
the respective numbers of solved words are
$0,1,4,7,16$. Exact substitution gives
$$
       \mathcal I_0=\frac{93}{35}\zeta(2)^3+
           \frac{259}{10}\zeta(2)^2+56\zeta(2)-174.
$$
The Fourier sine coefficients $2(-1)^{n+1}/n$ of
$t$ on $(-\pi,\pi)$ give $\zeta(2)=\pi^2/6$
by Parseval, yielding (3). No independence of zeta
values is required.

~~~sh
python3 -B fifth.py | cmp - fifth.json
python3 -B fifth_endpoint.py | cmp - fifth_endpoint.json
~~~
