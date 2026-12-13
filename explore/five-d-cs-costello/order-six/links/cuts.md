# Finite evaluations for 69 two-link cuts

The [original table](cuts.json) gives a balanced-source polynomial for
each of 69 six-loop graphs and the coloured sum on all original
assignments. The two components of each cut have two and three
internal cycles. Closing each component by a new edge produces a
tetrahedron on the left and either a triangular prism (51 graphs)
or a complete bipartite graph on two triples (18 graphs) on the right.
The earlier [central-edge sector](parallel.md) is disjoint.

Every coefficient of the geometric integral, including the metric
square root, lies in
$\pi^3\mathbb Q+\pi^5\mathbb Q+\pi^7\mathbb Q$. The same upper
bound holds with any finite word of original currents. The table
evaluates the bare case. Its contribution to the coefficient of
$N^6\pi^4$ after extracting $\pi^3$ and dividing by 64 is
$$
 -\frac{122688790969}{139296097330790400}.
$$

## Chart and sources

Use the [three-cycle template](local.md) on the right. Call its two
sockets 0 and 1 in local labels. On the left, in local labels
$a,b,c_*,d_*$, use the five ordered paths
$ab,ac_*,ad_*,bc_*,bd_*$. The two links have lengths $e,f$ and
join $d_*$ to 0 and $c_*$ to 1 respectively. Given the right
template, choose the order of $a,b$ minimizing first the pair of
marked indices and then the directed left path list in original labels.
On each side order the marks along the path list. Every marked path
has one mark. For path length $t$ use total and downstream fraction
$r$, so the lengths are $(1-r)t,rt$ with absolute Jacobian $t$.

Let $p_0,p_1,p_2,p_3$ be the four balanced source momenta in this
order, left first. Brackets denote two-column determinants.
After an invertible change of frame normalize the four vectors to
$$
 (1,0),\quad(-1,1),\quad(c,d),\quad(-c,-1-d),
 \qquad c=\frac{[p_3,p_2]}{[p_0,p_1]},\quad
 d=\frac{[p_0,p_2]}{[p_0,p_1]}.
$$
Restoration multiplies the answer by $[p_0,p_1]^6$, one determinant
for each pair of holomorphic cycle equations. In each side's local
calculation the two sources are $(1,0),(-1,-1)$. Thus the maps
from local coordinates to this normalized frame are
$$
 T_A=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\qquad
 T_B=\begin{pmatrix}c&0\\d&1\end{pmatrix}.
$$
Use the [diamond forms](parallel.md#edge-order-and-local-data) on
the left and [three-cycle forms](local.md#exterior-coefficient)
on the right. Denote their internal metric determinants by $A,B$,
their two-forest polynomials by $F_A,F_B$, and their two local source
voltage numerators by $(V_A,W_A),(V_B,W_B)$. Write
$$
 u=V_A/A,\quad z=W_A/A,\quad t=V_B/B,\quad w=W_B/B,\qquad
 h=F_A/A,\quad g=e+f+h,\quad H=g+F_B/B,\quad U=ABH .
$$
Here $U$ is the full cycle determinant by the Schur complement.
If the current entering the left side at $d_*$ is $Y$, the other
left input is $(0,-1)-Y$, and both right inputs are opposite.
The remaining voltage equation is
$$
 H Y=f(0,-1)-T_A(u,z)^{\mathsf T}+T_B(t,w)^{\mathsf T}.
$$
Consequently the crossing vectors to use in the local polynomials are
$$
 Y_A=T_A^{-1}Y=\frac{(ct-u,f-z-dt-w)}H,\qquad
 Y_B=-T_B^{-1}Y=\frac{(u/c-t,f-z-w-du/c)}H .
$$
For the exponent $\lambda$ of the right local form given in
[the template](local.md), set
$$
 \mathcal L_A=\frac{L_A(Y_A)}A,\quad \mathcal Q_A=\frac{Q_A}{A^2},
 \qquad
 \mathcal L_B=\frac{L_B(Y_B)}{B^\lambda},\quad
 \mathcal Q_B=\frac{Q_B}{B^3}.
$$

## Global Pfaffian

The signed original density in segment measure is
$$
 \boxed{\displaystyle
 -\frac{\sigma c^3}{8 U^{5/2}}\left(
 \frac{u\mathcal L_A\mathcal L_B}{H}
 +\frac{(u+2ct)\mathcal Q_A\mathcal L_B+
 3u\mathcal L_A\mathcal Q_B}{H^2}
 +\frac{(9u+6ct)\mathcal Q_A\mathcal Q_B}{H^3}\right).}
$$
The table records the orientation $\sigma$ for each original labeling.

For the derivation work on the kernel of the holomorphic equations
at fixed currents. The left and right internal equations leave
$7-4=3$ and $10-6=4$ directions respectively. The last two
equations eliminate the link differentials with determinant
$\beta=[Y,(0,-1)]=(u-ct)/H$ up to orientation.
On this kernel put
$$
 r_A=u/\beta,\qquad r_B=-ct/\beta,\qquad H=r_A+r_B .
$$
These equations determine the derivative of $H$ along the kernel
with $\beta$ fixed. In particular under radial variation of the left
side, $u$ varies with degree one, $t$ is fixed and the derivative
of $H$ is $r_A$. Indeed scaling all the segments on that side
preserves its internal equations for fixed boundary currents.
The links vary as determined by the two eliminated equations.

Let $C_A,C_B$ be the internal metric blocks, $k_A,k_B$ their
couplings to each local crossing coordinate, and write
$b_i=dk_i-dC_i C_i^{-1}k_i$,
$\Omega_i=dC_i C_i^{-1}\wedge dC_i$ for $i=A,B$.
Use the global crossing coordinate directed into the left side.
The shear subtracting the internal components of this cycle is
frozen at the evaluation point. It brings the metric to
$\operatorname{diag}(C_A,C_B,H)$ and the differential to
$$
 \begin{pmatrix}
 dC_A&0&b_A\\
 0&dC_B&-b_B\\
 b_A^{\mathsf T}&-b_B^{\mathsf T}&dH
 \end{pmatrix}.
$$
Write $C=C_A\oplus C_B$, $b=(b_A,-b_B)^{\mathsf T}$ in block
notation. The internal block of the skew matrix $dM M^{-1}\wedge dM$
is $\Omega_A\oplus\Omega_B+b\wedge b^{\mathsf T}/H$. Its last
column above the diagonal is $dC\,C^{-1}\wedge b+b\wedge dH/H$.
Each $b_i$ and $\Omega_i$ annihilates its radial vector. Thus
contracting by the left radial vector leaves only that last column,
multiplying its left $b$ entries by $r_B/H$ and its right $b$
entries by $-r_A/H$. This contraction computes the coefficient
relative to the left radial volume. Taking the global omitted segment
on the right computes the right radial coefficient as well.

The pairing counts for the last column are

| Chosen internal row | $\mathcal L_A\mathcal L_B$ | $\mathcal Q_A\mathcal L_B$ | $\mathcal L_A\mathcal Q_B$ | $\mathcal Q_A\mathcal Q_B$ |
|---|---:|---:|---:|---:|
| Left | 0 | 2 | 0 | 6 |
| Right | 1 | 1 | 3 | 9 |

Each additional pair of $b$ entries contributes $1/H$.
For example with all five $b$ entries there are two or three choices
for the last column's partner, then three matchings of four rows.
With one $\Omega_B$ the alternating three choices already form
$L_B$. On the other rows, permuting the one-forms cancels the
matching sign. Every right factor contains an odd number of $b_B$
entries, giving the same orientation change throughout.
Multiplying the two rows by $r_B/H,-r_A/H$ respectively and
then by $\beta$ gives the boxed coefficients. The internal
frame factor is $\det(T_A)^2\det(T_B)^3=c^3$. The original
Pfaffian normalization contributes the magnitude $2^{-3}$.

Only the overall sign depends on the cycle and segment conventions.
For each graph the [evaluator](cuts.py) compares three rational
points to the [original signed incidence formula](../k4/original.md),
taking omitted segments 0, 9 and 18 in turn. All three nonzero
comparisons agree on one sign, and they check the determinant $U$
as well. A nonzero comparison gives full holomorphic rank. The
numerator $u-ct$ is generically nonzero since the two independent
local voltage polynomials are nonzero. Thus the derivation applies
on a dense open set. After clearing $\sqrt U$ it is a rational
identity. It extends through degenerate frames and crossing currents
since the original expression is polynomial in the sources and
$U>0$ on positive lengths.

## Reduction to two scalar periods

Put $D=BH$, $m=u/c$, $n=f-z-du/c$. Use the homogeneous
quadratic $l$ and polynomials $R_0,R_1,R_2,K$ from the
[right completion identity](local.md#two-powers-of-the-determinant-cancel-after-closing-the-side).
That identity gives
$$
 \begin{aligned}
 J&=l(g,m,n)+gR_0+mR_1+nR_2+3g Q_B+K,\\
 \mathcal L_B+3\mathcal Q_B/H&=\frac{J}{B D^2}.
 \end{aligned}
$$
Hence with $\bar J=c^2J$ the density equals
$$
 -\frac{\sigma c}{8U^{5/2}A}
 \left[\frac{uL_A(Y_A)\bar J}{D^3}
 +\frac{Q_A}A\left(
 \frac{(Bu+2cV_B)\bar J}{D^4}
 +\frac{6c^2uQ_B}{D^3}\right)\right].
$$
This is the expression expanded by the function called cleared,
which also checks it on the original 207 rational points.
There are eleven right polynomial slots $\Phi$. The six
coefficients of $l$ in the order $g^2,gm,gn,m^2,mn,n^2$
have time degree seven. The next four slots $R_0,R_1,R_2,Q_B$
have degree eight and the last slot $K$ has degree nine.
Write the time degree as $7+r$.

Apart from numerical and source factors, take one expanded term
$$
 \frac{Q_A^a u^i z^j h^\ell e^E f^F}{A^{1+a}}\,
 \frac{B^b V_B^v W_B^w \Phi}{D^p U^{5/2}} .
$$
The evaluator checks $a=0,1$, $p-b=3+v+w$, $v+w\le2$.
Substitute $D=BH$, $U=ABH$. The power of $H$ in the denominator
is $q=5/2+p$. Including the seven and ten segment measures gives
the side scale indices
$$
 n_A=i+j+\ell+a,\qquad n_B=1/2+r+v+w.
$$
Indeed the left time degree including measure is
$7+3a+i+j+\ell-2(7/2+a)$ and the right time degree is
$10+7+r+4(v+w)+3(b-p-5/2)$.
For every term $q=n_A+n_B+E+F+2$ and $n_A>\ell$.

Choose side scales $F_A/A,F_B/B$ and the two link lengths.
Their sum is $H$. Removing one common scale gives the simplex
integral with value
$$
 \frac{\Gamma(n_A)\Gamma(n_B)\Gamma(E+1)\Gamma(F+1)}{\Gamma(q)}.
$$
The side shapes are multiplied by $(F_A/A)^{-n_A}$ and
$(F_B/B)^{-n_B}$ in arbitrary projective gauges. After cancellation
they have integrands
$$
 \frac{Q_A^a V_A^i W_A^j}{A^{7/2}F_A^{n_A-\ell}},
 \qquad
 \frac{V_B^v W_B^w\Phi}{B^{5-r}F_B^{n_B}}.
$$
For a new closing edge of length $x$ use
$$
 \int_0^\infty x^{s-1}(F+xB)^{-s-t}\,dx
 =\mathrm B(s,t)B^{-s}F^{-t},
 \qquad s,t>0 .
$$
Complete the left side with $(s,t)=(7/2,n_A-\ell)$ and the right
with $(s,t)=(5-r,n_B)$. Divide the simplex result by both beta
values. The remaining multiplier is rational by the half-integer
gamma formula. Both marked path totals receive one additional
power from subdivision. A downstream fraction with power $j$
gives $1/(1+j)$ independently on each marked path.

The [tetrahedron calculation](../k4/period.md) has pole
$7/2+n_A-\ell$ and one half-integer edge, giving $\pi,\pi^3$.
There are 92 left moments and 1,305 distinct completed settings.
The [prism and bipartite calculation](../../../circuit-general/three-point-periods/README.md)
has pole $11/2+v+w$ and integer edge indices, giving
$\pi^2,\pi^4$. The [right evaluator](sides.py) computes
$19\cdot11\cdot6=1254$ moments using 49,357 completed settings.
In its [table](sides.json) each row gives the zero-based slot,
$v,w$ and the coefficients of $\pi^2,\pi^4$.

## Convergence and current words

One may first perform these reductions separately on positive
monomials. On the left all settings pass the strict tetrahedron
tests before summing tail integrals or combining link powers.
On the right set $v=w=0$ and keep all tail coefficients separate.
For each of 7,218 distinct settings including the chosen template,
every proper nonempty set of edges with cycle rank $d$ and sum of
indices $a_*$ satisfies $2a_*-11d\ge1$. The minimum is one.
The right evaluator also checks that every time monomial of
$V_B,W_B$ occurs in $F_B$ and hence is a spanning-tree complement
on the completed graph. Its degree on any such edge set is at
least $d$, so each extra factor preserves the strict inequalities
when raising the pole by one. This supplies an absolutely integrable
majorant before any signed summation.

For a word of length $k$, expand each current by the
[spanning-tree formula](../diamonds/chain/transfer.md#integer-shifts-from-currents).
Products of the tree probabilities are bounded by one.
For one product let $k_A,k_B$ count its complementary edges in
the two sides, with multiplicities. Restricting a tree to either
side gives a forest with at most two components since every
component needs a socket. Thus
$2k\le k_A\le3k$ and $3k\le k_B\le4k$.
The link exponents increase by their respective complementary
counts, the power of $U$ increases by $k$, and the scale indices
increase by $k_A-2k,k_B-3k$. The closing indices therefore increase
by $3k-k_A,4k-k_B$. In the side beta factors the second arguments
increase by $k_A-2k,k_B-3k$. All arguments stay positive and keep
their integer or half-integer types. The two poles increase by
$k$. The new fraction integrals are ordinary beta integrals of
nonnegative integer powers of each fraction and its complement.
The termwise majorants and these positive changes of variables
justify both completed integrations. This proves the same three
geometric channels for every word.

## Original colour and replay

In the source order stored for each graph a polynomial row
$[i,j,x,y,z]$ denotes
$$
 [p_0,p_1]^{6-i-j}[p_3,p_2]^i[p_0,p_2]^j
 (x\pi^3+y\pi^5+z\pi^7).
$$
The program checks nonnegative exponents before integration.
All 1,656 original assignments pass 2,328 signed automorphism
comparisons. Their original colour contraction agrees in all
four rank powers and three channels with the 472 representatives
and 1,126 coefficients removed from the preceding
[central-edge stream](parallel.json). Including mixed targets,
4,054 graphs with 37,252 representatives still require evaluation.

Run the [local checks](local.md#reproduction), then from this
directory, using the stream emitted by the [central-edge evaluator](parallel.md),

~~~sh
python3 -B sides.py
python3 -B cuts.py /tmp/htf-links-pass.jsonl --emit /tmp/htf-two-link-pass.jsonl
~~~

Both scripts compare the complete receipts. The optional flag
called --write regenerates them. All data in the final colour
channels use the [order-six normalization](../README.md).
