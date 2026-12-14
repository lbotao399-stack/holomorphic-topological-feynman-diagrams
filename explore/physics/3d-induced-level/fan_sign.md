# Normalization at every even order in three dimensions

Use the [ordered heat integral and two-loop conventions](../../taxonomy/higher-order-completion/README.md#exact-two-loop-orientation).
For a graph $\Gamma$ of loop number $n=2r$, let $K_\Gamma$ be
the [cycle kernel](../../../code/htk/CONVENTIONS.md#2-reduced-kernel).
The supercharge operator $\widehat Q_n$ uses $K_\Gamma/\pi^r$
with the ordered Wick contractions and the usual divisor for rooted graphs.

**Theorem.** For every graph in the three-dimensional supercharge,
with arbitrary holomorphic jets, the oriented propagator integral and the
multiplier in the convention $\exp(S_{\mathrm{CDG}}/\hbar)$ are
$$
 I_\Gamma^{\mathrm{GKW}}=(-1)^r(4\pi)^{-r}K_\Gamma,\qquad
 Q_{2r}=N_{2r}\widehat Q_{2r},\qquad
 N_{2r}=\left(\frac{\hbar^2}{16\pi^2}\right)^r .
$$
The integral comparison holds at the level of projective densities.
Independently, nilpotency in a single abelian chiral theory forces the
entire sequence of multipliers from $N_2$. The proof below computes
a nonzero test coefficient at each order, including its two constituent
path contributions. This uniqueness test assumes nilpotency and an
order-dependent scalar relating the two graph conventions.

## 1. Orientation before Gaussian integration

Write $E=2n+1$ for the edge count, $m=n+1$ for the number of
integrated vertices, $B$ for the grounded incidence matrix with
positive tail and negative head, and $C$ for an integral cycle basis.
Use the positive powers of $t_e$ to denote resistances, let
$t=\mathrm{diag}(t_e)$, and set
$$
 L=B^{\mathsf T}t^{-1} B,\qquad M=CtC^{\mathsf T},\qquad
 U=\det M=\det L\prod_e t_e .
$$
The determinant equality follows by expansion on complementary
spanning-tree minors. For vertex positions $\bar z_v,u_v$ in
the antiholomorphic and real directions, write
$\bar z_e=(B\bar z)_e$, $u_e=(Bu)_e$. After extracting $t_e^{-3/2}$
from the ordered differentials of $\bar z_e/t_e,u_e/\sqrt{t_e}$,
the edge forms are
$$
 F_e=d\bar z_e-(\bar z_e/t_e)\,dt_e,\qquad
 G_e=du_e-(u_e/(2t_e))\,dt_e .
$$
The leading holomorphic volumes move into individual vertex blocks
across $2\binom m2$ differentials. Thus it suffices to extract
$d\bar z_1\,du_1\cdots d\bar z_m\,du_m$ from
$F_1G_1\cdots F_EG_E$, retaining the order of the remaining time forms.

For each direction separately consider
$\bigwedge_e((B\,dX)_e-c J_e\,dt_e)$. The coefficient after putting
$dX_1\cdots dX_m$ first is
$$
  \sigma(-c)^n\bigwedge_{j=1}^n\sum_e C_{je}J_e\,dt_e .
$$
Indeed apply the row matrix formed from a tree-supported left inverse
of $B$ followed by $C$. The first $m$ rows have identity vertex block,
the remaining rows have zero vertex block, and the determinant
$\sigma$ is a sign by the tree and cotree minors. This is the
[exterior extraction rule](../../../code/htk/CONVENTIONS.md#4-position-space-identity-s3-eq-extraction-general-d).
Both directions use the same $C$, so their signs $\sigma$ cancel.

Use $J_e=(BX)_e/t_e$ with $c=1$ or $1/2$. Moving the edge pairs into
two groups costs $\binom E2$ crossings. Moving $du_1\cdots du_m$
past the first $n$ time forms costs $mn$. Interleaving the vertex
blocks costs $\binom m2$ and putting the real time block first costs
$n^2$. The two extraction factors supply $(-1)^{2n}2^{-n}$.
The net exponent is
$$
 \binom E2+mn+\binom m2+n^2+2n
      \equiv \binom{n+1}{2}\pmod2 .
$$

The holomorphic Gaussian gives $(\det L)^{-1}$, with current
$y=t^{-1}BL^{-1}\lambda$ for the source $\lambda$.
There are no antiholomorphic pair covariances. A displacement $z_e$
in the holomorphic edge separation adds $-\sum_e z_e(B\bar z)_e/t_e$
to the exponent, so it gives exactly $\exp(-\sum_e z_e y_e)$.
In particular all finite holomorphic current insertions have the
same comparison. The real Gaussian supplies
$\pi^{m/2}(\det L)^{-1/2}$ and real current covariance
$$
 \tfrac12 t^{-1}BL^{-1}B^{\mathsf T}t^{-1}
  =\tfrac12(t^{-1}-C^{\mathsf T}M^{-1}C).
$$
To see the equality, both sides agree on the column spaces of $B$
and $t C^{\mathsf T}$, which together span the edge space.
The diagonal term drops from the wedge by $dt_e\wedge dt_e=0$.
The alternating Gaussian average is therefore
$\mathrm{Pf}(-\tfrac12\,dM\,M^{-1}dM)$, zero at odd $n$.
The remaining positive multiplier is
$$
 2^{-n}\pi^{(m-E)/2}(\det L)^{-3/2}\prod_e t_e^{-3/2}
       =(4\pi)^{-n/2}U^{-3/2}.
$$
The radial-first orientation of projective time is common to both
sides. At $n=2r$ the sign is $(-1)^r$. Replacing $K_\Gamma$ by
$\pi^r(K_\Gamma/\pi^r)$ and multiplying by the
[loop parameter](../3dN2-supercharge/REPORT.md#1-normalization-n_n)
$(\pm\hbar/(2\pi i))^{2r}$ proves the stated $N_{2r}$.

## 2. An independent Ward coefficient

Set the Chern–Simons level and superpotential to zero. Use one
abelian chiral of charge one. Primes indicate ordinary derivatives,
and $c_j=\partial^jc$. At even $n=2h\ge4$ take the coefficient of
$$
              c_1c_h c_{h+1}\qquad
       \text{on input}\qquad B^{n-1}\phi''\psi .
$$
The input has $n$ dual letters $B,\psi$. Write
$$
 K_k=\frac{2^k}{(k+1)(k!)^2}
$$
for the bare endpoint coefficient at order $k$ after removal of
$\pi^{k/2}$. The [abelian graph classification and first spoke
moments](../../../notes/reviews/2026-12-13-d4fan.md) give
$$
 [c_1c_hc_{h+1}] (\widehat Q_n Q_0+Q_0\widehat Q_n)(B^{n-1}\phi''\psi)
     =-\frac{6\cdot2^n}{n!(n+1)^2(n+2)}.                         \tag{1}
$$
In fact
$Q_0(B^{n-1}\phi''\psi)=B^{n-1}(2c_1\phi'+c_2\phi)\psi$.
The $c_1$ term has the sign from moving $c_1$ past $\psi$ and
the $c_2$ term repeats an emitted ghost. The opposite order has
classical differential acting on a pure ghost.

Every abelian cycle term is a ghost times constant derivatives in
$B$ jets. It anticommutes separately with the classical operator and
with every fan or cycle term. Indeed no coefficient uses $B$ and no
operator differentiates the ghost. Thus each summed positive-order
contribution to nilpotency can be computed using only the two fans.

Let $k,l$ be their orders, first $k$, then $l$, with $k+l=n$.
Only a fan with one end consuming $\phi''$ or $\psi$ and the other
end consuming a $B$ can contribute at the first step. If both ends
consume matter, a second fan cannot give a pure ghost from the
remaining $B$ letters. If neither consumes matter, two pairs remain,
exceeding the two end slots. Hence the first fan emits one ghost
and the second emits two. Every emitted ghost on the order-$k$ fan
has at least $k/2$ derivatives. Either the first emission contains
$c_1$ and $k=2$, or the second does and $l=2$. These alternatives
remain disjoint at $n=4$.

## 3. The two-step matching

For a fan of even order $k$, write the two end currents for left
and right sources $a,b$ as
$$
            A a+D b,\qquad D' a+A' b .
$$
Here a prime on a current coefficient refers to the opposite end.
The expectations below use the normalized
[beta density](../../../notes/reviews/2026-12-13-d4fan.md#direct-endpoint-integral).
Writing $r=k/2$, the first-step possibilities, after removing
$(n-1)!K_k/(l-1)!$, are
$$
 \sum_{j=0}^2\binom2j\mathbb E_k[A^j D^{2-j}]
        c_{r+j}\,\partial^{r+2-j}\phi\,\psi
       -c_r\,\phi''\partial^r\psi ,                               \tag{2}
$$
with $B^{l-1}$ understood. For input
$B^{l-1}c_g(\partial^p\phi)(\partial^q\psi)$ the second fan produces,
after removing $(l-1)!K_l$,
$$
 \sum_s [a^s b^{p+q-s}]
       \mathbb E_l[(Aa+Db)^p(D'a+A'b)^q]\,
       c_g c_{l/2+s}c_{l/2+p+q-s}.                                \tag{3}
$$
The displayed signs follow by taking $\phi_i$ to $\psi_{i+1}$ along
the path. Reflection accounts for the other orientation and cancels
the divisor two. Number the odd interaction letters $\psi_i,c^{(i)}$
by $2i,2i+1$ and the root $\psi$ by $2k+2$. In (2) start with
$(2,0)$ or $(2,1)$, followed by the pairs $(2i,2i-1)$ for
$i=2,\ldots,k$. The two possible endings, including survivors, are
$(2k+1,1,2k+2)$ or $(2k+2,0,2k+1)$.
They have $3k$ or $3k+2$ inversions in the full list. In the
second case commute the surviving $\psi$ through $c$, giving the
minus sign. In (3) first move the spectator past the root $\psi$.
The two-matter matching with the spectator last contributes
$(-1)^{3l+1}=-1$. The two minus signs cancel and the spectator
passes two emitted ghosts with positive sign.

Put $m=n-2$ for the larger fan order. The common factor of the
positive-order terms is $(n-1)!K_2 K_m$. For the moment write
$\mathbb E=\mathbb E_m$. At order two,
$$
 \mathbb E_2[D^2]=\frac1{35},\qquad
 f(j)=\mathbb E_2[A^j-D^j]=\frac{3j}{(j+1)(2j+1)}.
$$
With $c_1$ emitted first, (2) leaves derivative orders $(3,0)$ or
$(2,1)$ on the two matter fields. In (3) collect $s=1$ minus $s=2$.
With $c_1$ emitted last, (2) must give $c_h$ or $c_{h+1}$ and
(3) uses the two extreme coefficients. Ordering the final ghosts
gives the respective values
$$
 \begin{aligned}
 P&=\tfrac3{35}\mathbb E[AD^2-A^2D]
          -\mathbb E[D^2D'+2ADA'-A^2A'-2ADD'],\\
 S&=2\mathbb E[AD]f(h)-\mathbb E[A^2]f(h-1).
 \end{aligned}                                                  \tag{4}
$$

## 4. Closed mixed-end moments

Use the fan variables $u_i,v_i$ of the endpoint integral up to
$i=m-1$, and denote its last triangle by $(U,V,1-U-V)$ of
Dirichlet parameters $(1/2,m/2,1)$. Then
$$
 D=V\prod_{i<m}(1-v_i),\qquad
 D'=U\prod_{i<m}u_i,\qquad A'=1-V .
$$
These follow from the voltage dividers on the path. For the
remaining coefficient set $Z_m=U$,
$Z_i=u_i(v_i+(1-v_i)Z_{i+1})$ for $i=m-1,\ldots,1$. Then
$A=1-Z_1$. Write $(s)_j=s(s+1)\cdots(s+j-1)$. Beta integration
and cancellation of the three shifted factors give
$$
 \mathbb E[D^b]=\prod_{d=1}^3\frac{(d/2)_b}{((m+d)/2)_b},\qquad
 \mathbb E[A^a D^b]=
 \mathbb E[D^b]\frac{(3/2+b)_a}{((m+3)/2+b)_a}.
$$
For the second equality reflect the path and use $A',D'$.
At $m=2$ these formulas give the two moments used in (4).
The triangle and the means of the independent $u_i$ also give
$$
 \mathbb E[D^bD']=\frac{6\mathbb E[D^b]}
                  {(m+1)(m+2)(m+3+2b)},\qquad
 \mathbb E[ADD']=\frac5{m+7}\mathbb E[DD'] .
$$
For the last identity reflect the first factor to $A'=1-V$
while $DD'$ is unchanged.

To evaluate the remaining two mixed moments one can integrate by
parts on the last triangle. For any polynomial $F(A,D)$ the
Dirichlet density gives
$$
 \mathbb E\left[\left(\tfrac{m+3}2 A'-\tfrac32\right)F\right]
      =\mathbb E[UV\,\partial_U F - V(1-V)\,\partial_V F]
      =-\mathbb E[DD'\,\partial_A F+A'D\,\partial_D F].
$$
Indeed the flux uses the vector $(-UV,V(1-V))$ multiplied by
the density. Its boundary terms vanish by the positive Dirichlet
parameters. Also $UV\partial_U A=-DD'$ by the recurrence for $Z_i$.
Consequently
$$
 \mathbb E[A^aD^b A']=
 \frac{3\mathbb E[A^aD^b]-2a\mathbb E[A^{a-1}D^{b+1}D']}
 {m+3+2b}.
$$
Insert $(a,b)=(1,1),(2,0)$ in (4). In the common denominator
$n(n-1)(n+1)^2(n+2)(n+3)$ the numerators of $P,S$ are
$$
 9(n-2)(5n^2+15n-2),\qquad -45(n^3+n^2-8n-4).
$$
Thus the full normalized positive-order sum is
$$
 (n-1)! K_2 K_{n-2}(P+S)
   =(n-1)!K_2 K_{n-2}\frac{72}{n(n-1)(n+1)^2(n+2)}
   =\frac{6\cdot 2^n}{n!(n+1)^2(n+2)} .
$$
It multiplies $N_2N_{n-2}$, while (1) multiplies $N_n$. Since
the displayed coefficient is nonzero, nilpotency forces
$N_n=N_2N_{n-2}$ for each even $n\ge4$. In particular the
[spin-eight cancellation](special_fourth.md) has value $1/735$
at $n=6$ in these units.

## Exact replay

The [script](fan_sign.py) checks the orientation before Gaussian
averaging on every root choice of every simple unrooted Laman
representative through seven vertices from the NetworkX graph atlas.
It also tests the two abelian shapes at each even order from six
through sixteen. It compares the directly interleaved determinant
with the smaller cycle determinant on *every* omitted time at
integer positions, with shuffled edges and independent reversals.
The [receipt](fan_sign.json) lists the order, number of graphs
with roots counted separately, number of determinants and sign.
Odd-order entries test the alternating calculation before taking
the centered real average.

The two rational functions and their sum are checked symbolically.
A second check uses the $Z_i$ recursion to integrate powers of all
four endpoint fractions without the integration-by-parts formula.
It extracts the ordered ghost coefficient directly from the two
fans, including the odd-letter permutations, through order forty.
The final rows give the order, $\epsilon_n=I_\Gamma^{\mathrm{GKW}}/
((4\pi)^{-n/2}K_\Gamma)$ as a scalar multiplier, and the positive
contribution at unit charge.

~~~sh
python3 -B fan_sign.py | cmp - fan_sign.json
~~~
