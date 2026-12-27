# Three M2 orientations ending on two fused M5 branes

[Gaiotto and Rapčák, after (2.34)](https://arxiv.org/pdf/2012.04118v1#page=24)
point out that an M2 of type 3 cannot end directly on the third M5.
Take the fused surface $S_{0,1,1}$. End types 1 and 2 on $S_{0,0,1}$.
Pass type 3 through that sheet and end it on $S_{0,1,0}$.
In the two free bosons the resulting state obeys the junction identities
for **every** line generator. Its first nonzero oscillator level is
computable for all three stack sizes.

For one M2 of each type at $z_1,z_2,z_3$, the coefficient at level zero is
$$
 \boxed{\displaystyle
 \Psi=\frac{\epsilon_1z_1+\epsilon_2z_2+\epsilon_3z_3}
 {(z_1-z_2)(z_1-z_3)(z_2-z_3)},\qquad
 \Psi\circ t_{p,q}=0\quad(p>q).}                                      \tag{1}
$$
Here $\epsilon_1+\epsilon_2+\epsilon_3=0$ and
$\sigma_3=\epsilon_1\epsilon_2\epsilon_3\ne0$. The right action has
$\Psi\circ\partial_i=-\partial_i\Psi$. In particular all commuting
$t_{p,0}$ with $p>0$ annihilate this state. For $p=2$,
$$
 \left(\epsilon_1\partial_1^2+\epsilon_2\partial_2^2+
 \epsilon_3\partial_3^2+
 \frac{2\epsilon_3}{(z_1-z_2)^2}+
 \frac{2\epsilon_2}{(z_1-z_3)^2}+
 \frac{2\epsilon_1}{(z_2-z_3)^2}\right)\Psi=0.
$$
The product of the three inverse differences alone fails this equation
at generic parameters. The linear factor comes from the current at the
crossing. In particular the separated three-point coefficient vanishes
at $z_3=-(\epsilon_1z_1+\epsilon_2z_2)/\epsilon_3$.

The line Hamiltonian is the [one fixed by the triangle and cubic](m2-rigidity.md).
Its integrability is known, see [Berest and Chalykh, §6.4](https://arxiv.org/abs/2002.08691).
For Miura intertwiners on the vacuum see
[Gaiotto, Rapčák and Zhou, Theorem 16 and Corollary 8](https://arxiv.org/abs/2309.16929).
Here we evaluate the **charged** three-species endpoint, including its
vanishing and its nonzero higher components, and check the two generators
directly. This calculation uses the rank-one line and the two Fock spaces.
It does not assume a projection to an irreducible surface module or a
normalizable real ground state.

## The coefficient for arbitrary stack sizes

For the calculation write $a,b,c$ for the scalar values
$\epsilon_1,\epsilon_2,\epsilon_3$ in that order. Take $n_1+n_2$ positions
$x_i$ of weights $h_i=a,b$ respectively and $n_3$ positions $z_r$ of
weight $c$. Choose branches of the pair powers in the displayed order.
The product of the two exponential correlators is
$$
 \Phi=\prod_{i<j}(x_i-x_j)^{-ab/(h_i h_j)}
       \prod_{r<s}(z_r-z_s)^{-a/c}.
$$
The first factor is precisely (2.34). With $f$ assigning each type 3
position to a type 1 or 2 position, the level-zero coefficient is
$$
 \boxed{\displaystyle
 \Psi=\Phi
 \sum_{\substack{f:\{1,\ldots,n_3\}\to\{1,\ldots,n_1+n_2\}\\
                 \mathrm{assignments}}}
 \prod_{r=1}^{n_3}\frac{1}{z_r-x_{f(r)}}
 \prod_i\prod_{k=0}^{|f^{-1}(i)|-1}
              \left(-\frac{ab}{h_i}+ka\right).}                         \tag{2}
$$
The empty assignment has weight one. For $n_3=1$ the extra factor is
$-ab\sum_{\mathrm{positions}\ i}1/[h_i(z_1-x_i)]$. In particular
$( -b/(z_3-z_1)-a/(z_3-z_2))/(z_1-z_2)$ gives (1) when the first two
positions are called $z_1,z_2$.

A type 2 position can receive at most one assignment. For $b/a=d$
a positive integer, each type 1 position can receive at most $d$.
For $n_1>0$ the exact first oscillator level of the full junction is
$$
 \boxed{\displaystyle
 \begin{cases}
 \max(0,n_3-dn_1-n_2),& b/a=d\in\mathbb Z_{>0},\\
 0,& b/a\notin\mathbb Z_{>0}.
 \end{cases}}                                                         \tag{3}
$$
For $n_1=0$ it is $\max(0,n_3-n_2)$ for all parameters. Here level
counts a current creation mode of index $-j$ with weight $j$.
Every coefficient at this first level obeys the annihilations in (1).

For example $b=2a$, $c=-3a$ and $(n_1,n_2,n_3)=(1,1,4)$ give a
zero charge-vacuum coefficient and a nonzero level-one coefficient.
Changing $b/a$ away from 2 restores the level-zero term locally.
Under the [5D parameter dictionary](triality.md) the general resonance
condition with $b/a=d$ becomes
$$
    e^2=d(d+1)\epsilon_1^2,\qquad \epsilon_1=\frac{\delta}{4\pi^2},
$$
up to the exchange of $\epsilon_2,\epsilon_3$ which also exchanges
the assignment of the two sheets. Here $e$ is the Moyal parameter
and $\delta$ the original loop parameter. This is a selection rule
for a specified endpoint component. The full junction exists off and on
this locus.

## The right endpoint fields

Write $A=J^{(3)}, B=J^{(2)}$ for independent currents with levels
$\kappa_3=-1/(ab),\ \kappa_2=-1/(ac)$. Thus the double poles of
$A(w)A(z)$ and $B(w)B(z)$ have coefficients $\kappa_3,\kappa_2$.
The mixed product is regular. Write $\partial\phi_3=A$,
$\partial\phi_2=B$. Colons denote Wick ordering. From
[(2.28)–(2.30), (3.3), (3.35)–(3.38)](https://arxiv.org/pdf/2012.04118v1),
use the right endpoint fields
$$
 X_h(x)={:}e^{-ab\phi_3(x)/h}{:},\qquad
 U(z)={:}e^{-a\phi_2(z)}{:},\qquad
 Z(z)=U(z)\circ(c\partial_z-abA(z))={:}(acB-abA)U{:}(z).
$$
The sign here follows from transposing the derivative in the right action
on the negative exponential in (2.28). Equation (3.38) exhibits the
current dressing with a positive exponential in its displayed composition.

Take the radially ordered product of all $X_h$ and $Z$ acting on the
neutral vacuum. Denote the state by $\mathcal O$. Work coefficientwise
in the oscillator levels, with zero-mode charges
$n_1/a+n_2/b$ and $n_3/c$ on the two sheets.
Let $A_-(z),B_-(z)$ denote the creation parts, for example
$A_-(z)=\sum_{\substack{j\ge1\\\mathrm{creation\ modes}}}
z^{j-1}A_{-j}$. Strip $\Phi$ and the common creation exponential
$$
 \exp\left(
 -\sum_{\substack{i\\\mathrm{positions}}}\frac{ab}{h_i}
        \int_0^{x_i} A_-(u)\,du
 -a\sum_{\substack{r\\\mathrm{type\ 3}}}\int_0^{z_r} B_-(u)\,du
 \right).
$$
By Wick contraction the remaining polynomial is a sum over disjoint
pairs and singletons of the type 3 labels. Multiply one entry for
each block,
$$
 \begin{array}{c|l}
 \{r\} &
 acB_-(z_r)-abA_-(z_r)
 -\displaystyle\sum_{\substack{i\\\mathrm{positions}}}\frac{ab/h_i}{z_r-x_i}
 +\displaystyle\sum_{\substack{s\ne r\\\mathrm{type\ 3}}}\frac{a}{z_r-z_s}\\[4pt]
 \{r,s\}&
 \displaystyle\frac{(ac)^2\kappa_2+(ab)^2\kappa_3}{(z_r-z_s)^2}
 =\frac{a^2}{(z_r-z_s)^2}.
 \end{array}                                                         \tag{4}
$$
There is no restriction on a singleton contracting with an exponential
at a paired site. That exponential is still present.

At $z_r=z_s$ the two singleton poles have product
$-a^2/(z_r-z_s)^2$, cancelling the pair. The simple pole cancels by
symmetry. At $z_r=x_i$ the residue is $-ab/h_i$ times the same
polynomial with $r$ removed and $-ab/h_i$ replaced by $-ab/h_i+a$
in all remaining singleton factors. These identities hold with
arbitrary starting coefficients in place of $-ab/h_i$.

### Determinant and first surviving state

Put $D=acB-abA$, and let $\Delta(z)=\det(z_r^j)_{1\le r\le n_3,\,0\le j<n_3}$.
At every level the stripped polynomial (4) is
$$
 \frac{1}{\Delta(z)}
 \prod_{r=1}^{n_3}\left(a\partial_{z_r}+D_-(z_r)
 -\sum_{\substack{i\\\mathrm{positions}}}\frac{ab/h_i}{z_r-x_i}\right)
 \Delta(z).                                                           \tag{4a}
$$
This is a determinant with the displayed first-order operator acting
on each row. The first derivative of $\log\Delta$ gives the last
term of the singleton. Two distinct derivatives give the pair divided
by $a^2$. Three distinct derivatives vanish. This proves (4a).

Allow $f$ in (2) to be defined on a subset. Multiply each term by
(4a) **on the unassigned positions alone, with the $x$ sum omitted**.
Summing gives (4a) on all positions. Indeed the two expressions have
the same simple residues at $z_r=x_i$ by induction in $n_3$ and the
weight shift above. Their difference is polynomial in the $x_i$
and vanishes on sending all $x_i$ to infinity independently.
The unassigned determinant is essential. For two free positions
$z_1,z_2$ it gives
$$
 D_-(z_1)D_-(z_2)-a\frac{D_-(z_1)-D_-(z_2)}{z_1-z_2}.
$$

For $l$ unassigned positions the coefficient of oscillator level $k$
is a polynomial of coordinate degree $k-l$. Indeed the numerator
is alternating, hence divisible by the Vandermonde, and a mode of
level $j$ in $D_-$ has coordinate degree $j-1$. Thus $k\ge l$.
At equality the answer is independent of the positions. Taking
the lowest degrees $0,\ldots,l-1$ of the monomials in the rows gives
$$
 \begin{aligned}
 P_l&=\det\begin{pmatrix}
 D_{-1}&a&0&\cdots\\
 D_{-2}&D_{-1}&2a&\cdots\\
 D_{-3}&D_{-2}&D_{-1}&\cdots\\
 \vdots&\vdots&\vdots&\ddots
 \end{pmatrix}_{l\times l}\\
 &=(-a)^l l!\,[t^l]\exp\left(
 -\sum_{\substack{j>0\\\mathrm{creation\ modes}}}
 \frac{D_{-j}}{aj}t^j\right),\qquad P_0=1.
 \end{aligned}                                                        \tag{4b}
$$
Expansion on the last row gives
$P_l=\sum_{\substack{1\le j\le l\\\mathrm{last\ row}}}
(-a)^{j-1}(l-1)!\,D_{-j}P_{l-j}/(l-j)!$, which is the derivative
recursion of the exponential. In particular $P_2=D_{-1}^2-aD_{-2}$.

Only full assignments contribute to level zero, proving (2).
At the lowest allowed level in (3) only maximal assignments contribute,
each with the same factor $P_l$. The common creation exponential has
constant term one. Taking iterated residues in the assigned positions
isolates a single product of nonzero weights, and $[D_{-1}^l]P_l=1$.
This proves sharpness. The [surface screening](m2-screening.md)
independently fixes the same level and the vector $P_l$.
If $n_1>0$ and $n_3>dn_1+n_2$, the zero of (2)
in $b/a$ is simple. All full assignments vanish, while sending all
positions to a single type 1 site gives a residue with exactly one
vanishing factor.

A useful fusion check follows on taking $x_i=y$ to be the last
type 2 site. For $z_{n_3}$ approaching it the residue of (2) equals
$$
 -a\,\Psi_{n_1,n_2-1,n_3-1}
 \prod_{j\ne i}(x_j-y)^{-a/h_j}
 \prod_{s<n_3}(z_s-y)^{-a/c}.
$$
The other type 3 labels can no longer use that site. Two such fusions
give pair exponent $-a/b-a/c=a^2/(bc)$ between the fused positions.

## Junction identities before taking a matrix element

In this section $u_i$ ranges over both lists of positions, and $h_i$
over their three weights. Iterate [(2.35)](https://arxiv.org/pdf/2012.04118v1#page=25)
with $B$ in the first algebra slot and $A$ the new sheet. For total
current $J=A+B$ the surface images are
$$
 \begin{aligned}
 t_{0,n}&\longmapsto J_n \quad(n\ge0),\\
 t_{2,0}&\longmapsto V_{-2}+
  \sigma_3\sum_{\substack{n>0\\\mathrm{current\ modes}}} n J_{-n-1}J_{n-1},\\
 V_{-2}&=\operatorname{Res}_{w=0}
   \left(\frac{{:}A^3{:}}{3\kappa_3^2}
         +\frac{{:}B^3{:}}{3\kappa_2^2}+\sigma_3{:}A'B{:}\right)(w)\,dw .
 \end{aligned}                                                       \tag{5}
$$
The mixed terms combine to
$2\sigma_3\sum_{\substack{n>0\\\mathrm{current\ modes}}}
n A_{-n-1}B_{n-1}$. Interchanging the two sheets reverses the local
derivative term modulo a total derivative.

For $E=X_h$ or $Z$ of weight $h$ the only singular current term is
$J(w)E(z)|_{\rm sing}=E(z)/(h(w-z))$. Indeed the double pole on
$acB-abA$ has coefficient $ac\kappa_2-ab\kappa_3=0$. Thus
$$
 J_n\mathcal O=\mathcal O\circ t_{0,n}
 =\left(\sum_{\substack{i\\\mathrm{positions}}}\frac{u_i^n}{h_i}\right)
   \mathcal O.
$$

The local identity for the cubic residue is
$$
 [V_{-2},E(z)]=h E''(z)-\frac{\sigma_3}{h}{:}J'(z)E(z){:}.             \tag{6}
$$
Here the product on the right subtracts the entire singular
current product with $E$. For $X_h$ the coefficients of
$A^2,A',B'$ multiplying $X_h$ are
$a^2 b^2/h,\ a^2 b^2/h^2,\ -abc/h$ respectively. Use
$h^2+ch+ab=0$ to obtain (6).

For $Z$ in the cubic contract $B(w)$ with $U(z)$
by $1/(c(w-z))$, and contract $A(w)$ and $B(w)$ with $D(z)$ by
$1/(w-z)^2$ and $-1/(w-z)^2$ respectively. Inside Wick ordering and
with $U$ suppressed, the residue is
$$
 \begin{aligned}
 &\big(a^2c B^2+a^2 B'+ab A'\big)D
   +2a^2b^2 AA'-2a^2c^2 BB'-a^2c B''-abc(A''+B'')\\
 &\qquad=c\big(D''-2aBD'+(a^2 B^2-a B')D\big)-ab(A'+B')D .
 \end{aligned}
$$
The $-a^2c B''$ term comes from contracting the cubic with both
$D$ and $U$. There is no contraction of $J'$ with $D$, so the
last expression gives exactly the current product in (6).

The residue in (5) kills the neutral vacuum. Replacing $E_i$ by
$\,{:}J'E_i{:}$ in the product gives
$$
 J_-'(u_i)\mathcal O-
 \sum_{\substack{j\ne i\\\mathrm{other\ positions}}}
        \frac{\mathcal O}{h_j(u_i-u_j)^2}.
$$
For later fields this is the positive-mode contraction. Moving the
creation part past earlier fields gives the same negative derivative
in their radial expansion. The bilinear in (5) contributes exactly
$\sigma_3\sum_{\mathrm{positions}\ i}J_-'(u_i)\mathcal O/h_i$.
The operator parts cancel, leaving
$$
 \boxed{\displaystyle
 \left(V_{-2}+\sigma_3\sum_{\substack{n>0\\\mathrm{current\ modes}}}
             n J_{-n-1}J_{n-1}\right)\mathcal O
 =\left(\sum_{\substack{i\\\mathrm{positions}}}h_i\partial_{u_i}^2
       +\sum_{\substack{i<j\\\mathrm{pairs}}}
        \frac{2\sigma_3}{h_i h_j(u_i-u_j)^2}\right)\mathcal O
 =\mathcal O\circ t_{2,0}.}                                         \tag{7}
$$
This recovers the [separated two-line coefficient](../../../../line-defects/m2-fusion/separated.md#raising-the-transverse-degree)
without an adjustable contact.

The raising relation $[t_{2,0},t_{p,q}]=2q\,t_{p+1,q-1}$ now proves
every junction identity. On the Fock side (5) changes oscillator level
by $-n$ and $2$ respectively. Consequently $t_{p,q}$ changes it by
$p-q$. Projection onto the first occupied level gives (1) for any
stack sizes. The right eigenvalue of $t_{1,1}$ at first occupied level
$l$ is
$$
 \frac ba\binom{n_1}{2}+\frac ab\binom{n_2}{2}
 +n_1n_2+\frac ac\binom{n_3}{2}+n_3-\frac{n_1+n_2+n_3}{2}-l.
$$
Indeed the coordinate homogeneity increases by $l$ and the right
Euler action is $-\sum_{\mathrm{positions}\ i}u_i\partial_{u_i}
-(n_1+n_2+n_3)/2$.

## Checks

The [replay](m2_tripled.py) compares the Wick and assignment formulas,
evaluates the actual current modes against the differential Hamiltonian,
and checks the first occupied levels including integer resonances.
The [minimal-degree argument](m2-minimum.md) gives an independent
derivation of the scalar null conditions at generic parameters.

~~~sh
python3 -IB m2_tripled.py | cmp - m2_tripled.log
~~~
