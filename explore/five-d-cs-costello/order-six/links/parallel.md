# Two diamonds and a central edge

[Graphs 4313–4323](../census/graphs_10.json) are exactly cubic core 63.
Of these, seven use four different marked paths. In the other four
at least one side has both marks on the central path. All eleven have
finite evaluations for **every balanced source**. The [polynomial table](parallel.json)
also gives all 264 original determining assignments, their physical
colour sum, and the updated sixth-order channels. The [evaluator](parallel.py)
uses 110 local moments and 1,331 distinct completed tetrahedron settings.

The geometry including the metric square root is in
$\pi^3\mathbb Q+\pi^5\mathbb Q+\pi^7\mathbb Q$ coefficientwise in
the sources, also for any finite word of original currents.
The calculation below retains the central edge until both exterior
forms have been reduced to local determinants.

## Edge order and local data

Use the following directed path lists. The first five form the
diamond. The final two are its leads of lengths $e_i,f_i$.

| Side $i$ | Diamond | Leads |
|---|---|---|
| 1 | $34,32,38,42,48$ | $08,92$ |
| 2 | $56,51,57,61,67$ | $07,91$ |

The remaining edge $09$ has length $\tau$. All original subdivisions
are retained. Order the two sources on each side by their positions
in these directed lists, including path direction. Their negative
sum is $P_i$, so $P_1+P_2=0$. The lead currents are $Y_i,P_i-Y_i$
and the current on $09$ is $-Y_1-Y_2$.

Use the [five-path computation](../diamonds/right.md#five-paths-and-through-flow)
on each diamond, with two internal cycle rows and one crossing row for
$Y_i$. In this convention the crossing enters at terminal 8 or 7
respectively. Let $C_i$ be the internal metric, $B_i=\det C_i$,
$k_i$ the coupling to the crossing row and $F_i$ the two-forest
numerator. Thus the crossing resistance inside the diamond is
$F_i/B_i$. Denote its voltage for the actual sources by
$(F_iY_i+V_i)/B_i$. Define
$$
 H_i=F_i+B_i(e_i+f_i),\qquad X_i=f_i B_i P_i-V_i,\qquad
 N_i=[X_i,P_i].
$$
Brackets denote the two-dimensional determinant.
The two remaining voltage equations and the metric determinant are
$$
 \frac{H_i}{B_i}Y_i+\tau(Y_1+Y_2)=\frac{X_i}{B_i},\qquad
 U=H_1H_2+\tau(B_1H_2+B_2H_1).
$$
The latter follows by taking the Schur complement of $C_1,C_2$.
For $j\ne i$ it gives
$$
 Y_i=\frac{(H_j+\tau B_j)X_i-\tau B_i X_j}{U}.
$$

Set $b_i=dk_i-dC_i C_i^{-1}k_i$ and
$\Omega_i=dC_i C_i^{-1}\wedge dC_i$. Wedge the four internal
holomorphic voltage forms, in component then cycle order, with
$(\Omega_i)_{12}$ or with $b_{i1}\wedge b_{i2}$.
Denote their radial coefficients on the seven diamond segments
by $L_i/B_i$ and $Q_i/B_i^2$ respectively, with five totals then
two downstream fractions and with the subdivision Jacobian removed.
The [local minors](../diamonds/right.md#the-two-exterior-coefficients)
are unchanged for two marks on the same path. Each fraction column
contributes its own path length. On a repeated path the two fractions
range over $0<s<r<1$, rather than the square used on different paths.
The function forms computes these two coefficients in the frame
with sources $(1,0),(-1,-1)$. It verifies exact division, independence
of $Q_i$ from $Y_i$ and degree at most two in $Y_i$ for $L_i$,
with the latter independent of every length and fraction.
For sources $p,p'$ apply the matrix with columns $p,P_i$ to the
frame. Its determinant squared multiplies both numerators since
there are two copies of the holomorphic source transformation.
In evaluating the frame polynomial $L_i$, use the inverse matrix
on the crossing current. The final expressions extend polynomially.

## The exterior coefficient

Define
$$
 D_i=N_i L_i(Y_i)+
 \frac{(H_j+\tau B_j)N_i-2\tau B_i N_j}{U}\,Q_i .
$$
In the [original incidence convention](../../../../code/htk/CONVENTIONS.md)
the full signed density is
$$
 \boxed{\displaystyle
 \frac{\sigma}{8 B_1 B_2 U^{7/2}}
 \left(D_1D_2+
 \frac{6\tau^2 B_1 B_2 N_1N_2 Q_1 Q_2}{U^2}\right).}
$$
The sign $\sigma$ is negative on 4314, 4317 and 4320 and positive
on all other members.

To prove this, work on the kernel of the twelve holomorphic forms
at fixed currents. Write $\beta_i=[Y_i,P_i]$ and
$r_i=N_i/(B_i\beta_i)$. The transverse part of each crossing
equation fixes the sum of its two leads. Its longitudinal part
fixes their division. Eliminating the four lead differentials
contributes $\beta_1\beta_2$ up to orientation. On each side the
four internal holomorphic equations leave three directions in the
seven lengths. The last free length is $\tau$.

Complete the internal metric squares by a shear frozen at the
evaluation point. After the transverse equations the remaining
two by two metric is
$$
 \operatorname{diag}(r_1,r_2)+\tau vv^{\mathsf T},\qquad
 v_i^2=\beta_j/\beta_i,\quad v_1v_2=1 .
$$
Indeed $H_i/B_i=r_i-\tau(1-\beta_j/\beta_i)$.
The determinant of this matrix is $R=U/(B_1 B_2)$.
Set $d\tau=0$ to take the time facet, dividing the resulting
coefficient by $\tau$. In side order the full metric is now a
rank-one update of the two blocks
$M_i^0=\operatorname{diag}(C_i,r_i)$ with $v$ supported on the
two crossing coordinates. Its differential in the fixed frame
is block diagonal with blocks
$$
 T_i=\begin{pmatrix}dC_i& b_i\\ b_i^{\mathsf T}&dr_i\end{pmatrix}.
$$
The rank-one inverse gives
$$
 dM\,M^{-1}\wedge dM
 =\bigoplus_i T_i(M_i^0)^{-1}\wedge T_i-\lambda w\wedge w^{\mathsf T},
 \qquad
 \lambda=\frac{\tau r_1r_2}{R},\quad
 w_i=\frac{v_i}{r_i}(b_{i1},b_{i2},dr_i)^{\mathsf T}.
$$
Write $A_i$ for the local three-row block in the direct sum.
The Euler vector on side $i$ contracts $T_i$ to $M_i^0$
because $b_i$ is horizontal and $r_i$ homogeneous of degree one.
Thus $A_i$ is horizontal, and $w_i$ contracts to $(0,0,v_i)$.
On three side rows the Pfaffian uses either one $w_i$ together
with one $A_i$ pair, or three $w_i$. After the Euler contraction
and restoring the internal holomorphic forms the corresponding
coefficients are
$$
 v_i\left(\frac{L_i}{B_i}+\frac{Q_i}{r_i B_i^2}\right),
 \qquad
 v_i\frac{v_i^2}{r_i^2}\frac{Q_i}{B_i^2}.
$$
For $2,4,6$ selected $w$ rows the numbers of pairings are $1,3,15$.
Each matching sign cancels the permutation of its identical list
of one-forms. Use $-\lambda$ per pair and $(-1/2)^3$ for the full
Pfaffian. In factoring the two one-or-three sums, $15-3^2=6$
gives the extra product in the boxed expression. The simplifications are
$$
 \frac{\beta_1\beta_2\lambda}{\tau}=\frac{N_1N_2}{U},
 \quad
 \frac{\lambda v_i^2}{r_i^2}
 =\frac{\tau B_i^2 N_j}{U N_i},
 \quad
 \beta_i=\frac{(H_j+\tau B_j)N_i+\tau B_i N_j}{U}.
$$
These identities give the stated density after restoring $U^{-5/2}$.

All sign choices here are global. The rank-one square root is absent
from the products. For each graph the [calibration](parallel.json)
checks the boxed expression at three rational source and time tuples
against the [original signed Pfaffian](../k4/original.md), omitting
slots 0, 9 and 18 successively. It checks the cleared polynomial
independently at those same tuples. The equations used on the generic
locus are rational after multiplication by $\sqrt U$.
For genericity, a nonzero original facet forces full holomorphic rank.
The auxiliary determinants $N_i$ are nonzero polynomials by the local
voltage computation. The two $\beta_i$ are nonzero generically by
varying the other side's leads in their displayed numerators.
The single calibrated sign therefore extends to every positive length
and every balanced source by polynomial identity.

## Separating both integrations

Normalize the ordered sources to
$(1,0),(-1,1),(c,d),(-c,-1-d)$. The function formula clears
$U^2$ in each $D_i$ and uses the five local symbols
$$
 \tau B_i,\quad H_i,\quad -V_{i1},\quad f_i B_i-V_{i2},\quad Q_i
$$
where $V_i,Q_i$ in this list are in the local source frame.
The two local frame changes have columns $(p,P_i)$ as above.
For example, the second frame viewed in the first is
$\left(\begin{smallmatrix}c&0\\-d&-1\end{smallmatrix}\right)$.
Homogenizing $L_i$ to degree two incorporates the inverse frame
without a source denominator. The resulting integer polynomial
has degree five on **each** local symbol list. Its denominator is
$8 B_1B_2 U^{15/2}$ before orientation.

Consider a term with powers $b_i,a_i$ of the first two symbols
and $x_i,y_i,z_i$ of the last three. Write
$n_i=x_i+y_i+z_i=5-a_i-b_i$ and $p=b_1+b_2$.
The evaluator verifies $n_i>y_i$. First integrate $\tau^p$
over $\tau>0$. This contributes
$$
 \mathrm B(p+1,13/2-p)(H_1H_2)^{p+1-15/2}
 (B_1H_2+B_2H_1)^{-p-1},
$$
with Euler beta function $\mathrm B$. Next separate one projective
shape on each side, using $H_i/B_i$ as the scale. The nine side
lengths are the seven diamond segments and the two leads.
Before the central integration their total index including
$B_i^{-1}$ and the numerator but excluding $\tau$ is $22-b_i$.
After integration, extracting the two scales from
$(B_1H_2+B_2H_1)^{-p-1}$ leaves the two indices
$22-b_i+p+1-3(15/2)=b_j+1/2$. Thus the relative scale contributes
$\mathrm B(b_1+1/2,b_2+1/2)$. In total the scale factor is
$$
 \frac{\Gamma(13/2-p)\Gamma(b_1+1/2)\Gamma(b_2+1/2)}
      {\Gamma(15/2)} ,
$$
a rational multiple of $\pi$. On each side it leaves precisely
$B_i^{-3/2}H_i^{-2-n_i}$ times the final three local powers.
This reduction also follows by multiplying the side terms by
$(H_i/B_i)^{-b_j-1/2}$ in the projective shapes.

For each term taking $j$ factors of $f_i B_i$ from
$(f_iB_i-V_{i2})^{y_i}$ integrate the two leads by the positive
substitution $e_i,f_i\mapsto (B_i/F_i)(e_i,f_i)$. Including
the binomial coefficient the result is
$$
 \binom{y_i}j\,
 \frac{j!\,(n_i-j-1)!}{(n_i+1)!}\,
 B_i^{-7/2}F_i^{-(n_i-j)} .
$$
Hence one extra edge of index $7/2$ closes the diamond to a
tetrahedron at pole $7/2+n_i-j$. The extra edge integral gives
$\mathrm B(7/2,n_i-j)$, which must be divided out.
The remaining monomials are those of
$(-V_{i1})^{x_i}(-V_{i2})^{y_i-j}Q_i^{z_i}$.
The two tail powers $r^u s^v$ contribute
$1/((v+1)(u+1))$ for distinct paths and
$1/((v+1)(u+v+2))$ for a repeated path. Add one index per
subdivision on each of the five paths. Every resulting tuple passes
the [strict tetrahedral tests](../k4/period.md), including tuples
whose combined scalar coefficient vanishes. This proves absolute
convergence by a finite sum of positive majorants. The two
tetrahedra each supply $\pi,\pi^3$, giving the three channels stated.

For arbitrary products expand each current by the [tree formula](../diamonds/chain/transfer.md#integer-shifts-from-currents).
This multiplies each majorant by a product of tree probabilities
bounded by one. The same positive reductions thus converge
termwise. Subdivision fractions have only nonnegative integer shifts.
Both side scales still have half-integer indices, the central beta
arguments shift by integers, and each completed tetrahedron still
has exactly one half-integer edge. Indeed the relative scale indices
are integer side totals plus integer shifts minus three times a
half-integer pole. After the leads the exponent of $B_i^{-1}$ is
half-integral and that of $F_i^{-1}$ integral. The latter gives the
integer difference between the completed pole and the new closing
edge. This proves the same span for every word.

## Original assignments and residual stream

A polynomial row $[u,v,A,B,C]$ in the receipt contributes
$$
 [p_0,p_1]^{6-u-v}[p_3,p_2]^u[p_0,p_2]^v
 (A\pi^3+B\pi^5+C\pi^7)
$$
with the four momenta in the stored source order. The original
orientation is included. The program checks every exponent
$6-u-v$ before using this formula. Its polynomial extension
covers the zero-bracket cases.

All 264 original assignments satisfy 1,008 signed automorphism tests.
Contracting directly with the original colour weights agrees in
all four rank powers with the 39 retained representatives in
[the preceding computation](../diamonds/assembly.json).
The table stores both sides of division by 64 in the normalization
of the [sixth-order calculation](../README.md), with powers
$1,\pi^2,\pi^4$ after removing $\pi^3$.
The new coefficient of $N^6\pi^4$ after that division is
$265193/6268324379885568$. It is only this sector's contribution.
Including the three previously reduced mixed targets, 37,724
representatives on 4,123 targets remain pending finite evaluation.

From this directory, using the stream emitted by the diamond assembly,

~~~sh
python3 -B parallel.py /tmp/htf-diamonds-pass.jsonl --emit /tmp/htf-links-pass.jsonl
~~~
