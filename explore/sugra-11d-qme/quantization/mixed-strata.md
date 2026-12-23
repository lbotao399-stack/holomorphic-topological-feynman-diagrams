# The scalar complex by successive singularities

In the [regular scalar complex](mixed-moment.md) $C$, write $a_i=h_{0,i}$ for the coefficient of $y^i$ in $P(0,y)$. Grade by scalar exterior count $n$, and fix the total scaling $S$ and $W=e+n$, where $e$ is the [total excess](mixed-support.md). The scalar differential $D$ preserves $S,W$. In supported calculations add the augmented localization degree to the cohomological degree, keeping $W$ unchanged.

For $r\ge3$ let $M_r$ denote the supported cohomology on
$$
             a_2=\cdots=a_{r-1}=0,\qquad a_r\ne0.
$$
**It is concentrated in degree $r-1$.** Consequently the kernel of restriction from $C$ to the punctured complex $C[a_2^{-1}]$ in degree $n\ge2$ is computed by the three consecutive terms
$$
           M_n\longrightarrow M_{n+1}\longrightarrow M_{n+2}
$$
with $M_2=0$, followed by quotienting the middle cohomology by the connecting image from punctured degree $n-1$. The arrows are the localization boundaries. In particular count two uses a single map $M_3\to M_4$. The [cubic residue](mixed-cubic.md) implements its kernel without constructing all of $M_4$.

## A transverse derivative

At the indicated stratum, put $x=c_{2,0}$. Then
$$
               D a_i=0\quad(2\le i<r-1),\qquad
               D a_{r-1}=2r a_r x .
$$
Indeed write $P_0=P(0,y)$. At $q=0$ the rotational spatial vector in the [scalar lift](mixed-moment.md#a-scalar-lift) has $Vq=0$. Evaluate its equation for $V R_P$ on the curve
$$
 z=-P_0'(y),\qquad R=P_0(y)-yP_0'(y).
$$
The coefficient of $Vy$ drops out and the variation is $\delta_U P_0=H_z+yH_R$ there. Here $H$ is the corrected planar Hamiltonian for a bare field $U=z^pR^s$. The derivative at $R=0$ of its $z^0$ part is $4a_2$ for $U=z^2$ and zero for all other bare fields by the [compensation formula](mixed-moment.md#a-single-laurent-expression-for-every-variation). Its $z^1$ coefficient vanishes at $R=0$. Since $z$ is divisible by $y^{r-1}$ and $R$ by $y^r$, the only term through order $r-1$ is $2z$ for $U=z^2$. The sign in $D$ is $-\delta_U$.

Take support in the $r-2$ polynomial variables $a_2,\ldots,a_{r-1}$ on the open $a_r\ne0$. Tensoring the one-variable localization complexes leaves exactly the row of all-negative powers, shifted by $r-2$. Taking this row first is valid since the localization degree is bounded and scalar exterior degree is nonnegative. We may complete in the supported variables before taking the row. Each element of the row uses finite poles, so only finitely many coefficients of any regular formal series act on it.

Replace $x$ by $\theta=Da_{r-1}$. The linear coefficient of $x$ is a unit on the formal chart by the transverse derivative. The pair $a_{r-1},\theta$ contributes just
$$
                  \frac{\theta}{a_{r-1}} .
$$
Multiplication by this residue includes the complex with both variables set to zero, since both annihilate the residue. To see the comparison, filter by the signed exponent of $a_{r-1}$ plus the count of $\theta$. This degree is bounded above by zero and every cochain has a finite lower bound. On the preserving part the one-variable Laurent derivative splits off. It contracts in negative degree and leaves the displayed residue at zero. Successive elimination thus takes finitely many steps for each cochain. This adds one exterior degree and contributes zero to $W$ and $S$.

## The tangent action

The following weight combines the two fixed gradings,
$$
    w=\frac{3r-4}{4}W-\frac{r-2}{2}S.
$$
On $h_{j,i}$ it is $rj+i-r$, and on $c_{p,s}$ it is $(r-1)p+rs-(2r-1)$. Set the remaining normal coordinates $a_2,\ldots,a_{r-2}$ to zero temporarily. The only weight-zero coordinate is $a_r$, which is invertible. All other coordinates are positive, with smallest remaining exterior weight $r-2$. In particular $Da_r=0$ on this tangent complex.

At each positive weight the part of the differential from the commuting coordinates to the exterior coordinates, evaluated at $P=a_r y^r$, is onto. To prove this, suppose a combination of the bare fields fixes this potential. The combined planar Hamiltonian is $H$. Write
$$
 Q=R-zy-a_r y^r,\qquad Z=Vy
$$
in the independent variables $z,R,y$, so that $q=Q$. The rotation-invariant lift in the [moment calculation](mixed-moment.md) has planar components $(H_R,-H_z)$ and preserves the volume with radial density $Q^{1/2}$. Its planar divergence is zero. Hence
$$
                    2Q Z_y+Q_y Z=H_z+yH_R .
$$
These are polynomials at each weight. Indeed give $y,z,R,q$ spatial weights $1,r-1,r,r$, respectively. The homogeneous lift follows either by taking the indicated component of the formal solution or by uniqueness. All spatial weights are strictly positive. For $Z$ of $y$ degree $l$ the coefficient of $y^{l+r-1}$ on the left is $-a_r(2l+r)[y^l]Z$. Since $r\ge3$, the right side has smaller degree. Therefore $Z=0$ and $H$ is constant. Its bare part must vanish, proving surjectivity by duality. This proof uses only the scalar lift at fixed potential.

At each weight choose rows giving an invertible minor at $a_r=1$. At variable $a_r$ the determinant is a unit of $\mathbb C[a_r,a_r^{-1}]$, since homogeneity in $S$ makes every nonzero determinant term a power of $a_r$ of the same exponent. Replace the corresponding exterior generators by the differentials of these commuting coordinates. The change is triangular by positive weight, since all other monomials at that weight involve smaller positive weights. The chosen coordinates are now ordinary de Rham pairs.

For each unmatched commuting coordinate, its differential involves only $a_r^{\pm1}$ and the coordinates already paired or handled through its weight. After previous unmatched coordinates have been made closed, this differential is a closed one-form in the pairs. It has a polynomial primitive by the Euler contraction in their total positive letter count. Subtract the primitive, chosen to vanish at zero pair coordinates. This produces another independent closed coordinate. Thus the tangent cohomology is a Laurent polynomial algebra over the independent unmatched coordinates, in exterior degree zero only. The substitutions and contractions are finite weight by weight.

## Remaining normal powers

In the pair quotient let $J$ be the ideal generated by $a_2,\ldots,a_{r-2}$. It is preserved by $D$ by the transverse calculation. In fact $D a_i\in J^2$ for these indices. A term linear in $a_j$ would require a tangential exterior coefficient of weight $i-j\le r-4$, strictly below the minimum $r-2$. This also proves that the remaining normal Laurent powers have trivial linear transport.

Filter the all-negative row for $J$ by total signed exponent. Its preserving operator is precisely the tangent differential, tensored with each Laurent monomial. The cohomology at this stage has exterior degree zero only, so every higher differential vanishes. The degree is again bounded above and each input has finite pole order. At fixed $w$ the number of possible poles here is even uniformly bounded, since $a_i^{-1}$ has positive weight $r-i$ and the tangential weights are nonnegative. Including all shifts gives exactly degree $r-1$.

## Characters and gluing

For integer $m>0$ the number of unmatched coordinates of weight $m$ is
$$
 d_{r,m}=1+\left\lfloor\frac{m+r-2}{r}\right\rfloor
   -\#\{(l,s)\in\mathbb Z_{\ge0}^2:(r-1)l+rs=m+1\}.
$$
The first term and floor count commuting letters, and $l=p-2$ in the exterior count. The remaining normal poles contribute strictly positive multiplicities at each weight $2,\ldots,r-2$. In the scalar grading $W=2S\bmod 4$, the character of $M_r$ is
$$
 \boxed{
 \dim M_r(S,W)
   =[t^w]\prod_{j=2}^{r-2}\frac{t^j}{1-t^j}
                  \prod_{m\ge1}(1-t^m)^{-d_{r,m}} .}
$$
Indeed for a commuting letter $h_{j,i}$ the difference $S-3w$ is $(3r-4)(1-j)$. The closed replacements retain this congruence. For the requested grading $S-3w=(3r-4)(2S-3W)/4$, so the remaining power of $a_r$ is fixed and integral. Outside $W=2S\bmod4$ the complex is empty.

To assemble the strata, take the successive closed supports given by vanishing of $a_2$ through $a_{r-1}$. Their differences are exactly the opens used above. For cohomology through degree $n+1$, one can stop at any remaining support on at least $n+3$ variables, since the localization shift alone excludes it in these degrees. In the resulting finite filtration of the complex supported at $a_2=0$, the successive pieces have cohomology only in degrees $r-1$. A differential of total degree one can therefore only pass from $M_r$ to $M_{r+1}$. This gives the stated sequence, with one term per total degree and no further extension problem. The long exact sequence for $a_2=0$ gives the quotient by the punctured connecting image. In particular the restriction from $C$ to the union of the opens $a_2\ne0,\ldots,a_{n+1}\ne0$ is injective in degree $n$. The cohomology of that union includes the gluing maps.

[Replay](mixed-strata.py) checks the character by direct enumeration of scalar letters and computes the first two terms of the singular sequence.
