# Only four exterior letters can reach the noncube scalar test

Take the [common supported lift](mixed-pair.md) on the mixed first-jet orbit. Use the [noncube locus and scalar summand](mixed-noncube.md). We can test its remaining image using just one exterior count. This count is on the whole mixed orbit, **before** normalizing the cubic. It is different from the count on transverse rank three.

Write $Q+\epsilon V_J+\epsilon^2 V_K$ for the transferred differential, $\epsilon^3=0$. Use $\partial_i$ for the part of its coefficient of $\epsilon^i$ increasing the count by one. Keep the relative Laurent module below and let $\mathcal K$ be the kernel of multiplication by $\gamma^2$ there, where $\gamma$ is the rotation curvature. Its two powers are $\gamma^{-1},\gamma^{-2}$. Put the group forms on the right.

There are **three relative inputs of count three**, denoted $u_7,u_9,u_{11}$, in degrees $T+8$ at principal weights $5T$ for the indicated $T$. The remaining obstruction on the noncubes vanishes if and only if the following count-four coefficient restricts to zero in the cohomology of $(\mathcal K,\partial_0)$ there:
$$
 \begin{aligned}
   0&=\partial_0 u_7,\\
   0&=\partial_0 u_9+\partial_1 u_7,\\
   v&=\partial_0 u_{11}+\partial_1 u_9+\partial_2 u_7,
       &\gamma^2v&=0,\qquad \partial_0 v=0 .
 \end{aligned}                                                     \tag{1}
$$
The degree of $v$ is twenty and its principal weight is fifty-five. On restrictions include Čech degree in the count and in $\partial_0$ use the total differential with Čech coboundary. The inputs are the coefficients of $e_3$ from the quotient equations after the changes below. In particular one cannot discard $u_{11}$ merely because $\partial_0 u_{11}$ is exact in the larger relative complex.

## The letters before fixing a cubic

Use $F_1=dz\wedge d(q+zy)$ as in the [mixed adjoint calculation](../../curvature-coupling/fourth-order/pencils/TWO-MIXED.md#linear-homology). Retain the rotation and the determinant-one torus as the connected frame group. Write $s$ for the torus curvature as in the [common Cartan presentation](mixed-cone.md#closed-generators-common-to-both-restrictions). Use the [supported horizontal pairs](../odd/rank-three.md#the-supported-pairs-and-the-curvature-term). Here the three translations in $x^1,x^2,z$, the five nonrotation horizontal linear fields in the wedge image and the twenty-two normal equations supply the thirty pairs of the [orbit calculation](mixed-two.md#keeping-all-jets-and-the-three-passive-poles), prior to the two extra translation pairs there. Five supported form coordinates remain. They are the coefficient $f$ of $dz\wedge dt$, the three quadratic potential coefficients, and $\gamma$. The three translation residues contribute six to degree minus principal weight and the five supports contribute five. Thus the shift excluding the signed letters is eleven.

Use the effective weight $E$ from spatial weights $(3,3,2,2,4)$, subtracting seven on forms and three per ordinary degree, and let $e$ be principal weight minus ordinary degree. Write $m$ for **half** the torus weight and $(-1)^b$ for simultaneous reflection of $x^1,t$. Here $b$ in the table is just the reflection exponent. Write $k$ for exterior count.
$$
\begin{array}{c|rrrr|r}
  & E&e&m&b&k\\ \hline
 y^i t^{n-i}\ \text{in the potential} &2n-6&2n-4&4i-2n-1&n-i&0\\
 \gamma &-6&-2&0&1&0\\
 \partial_y &-5&-3&-2&0&1\\
 z^pR^r\ \text{Hamiltonian} &4p+6r-13&2p+4r-7&r-p&0&1\\
 T_{j,l} &6j+2l-5&4j+2l-3&j+2l+2&1&1
\end{array}                                                        \tag{2}
$$
Here $R=q+zy$. Use $n\ge3$, together with all three coefficients at $n=2$ and only $i=0$ at $n=1$. For the Hamiltonians use $r=0,p\ge3$ or $r\ge1,p+2r\ge4$. They give $V_{p-2}$ and $H_{p,r-1}$ in the cited adjoint calculation. In $T_{j,l}=q^j y^l\partial_t$ use $j,l\ge0$, including $\partial_t$ and $y\partial_t$. In particular $V_1=z\partial_y$ and the shear $y\partial_t$ have not been paired. The exterior coordinates are dual to the displayed vector tests in the same weight convention as the adjoint calculation. Keep negative powers in each of the five supported coordinates, and nonnegative powers elsewhere on the full mixed frame.

Here are some details of the reductions behind this table. The three independent entries $x^1,x^2,z$ give exactly the horizontal division and image calculation in the cited adjoint complex. The low orders add the two kernel translations, the two unpaired shears and the five supported coordinates just described. The rotation-direction form gives a curvature coordinate in place of a linear pair. The torus direction is omitted in the horizontal complex. Split the remaining ordinary linear pairs equivariantly, replacing the second member of each pair by the horizontal differential of the first. As in the [rotation comparison](../mixed-tower.md#rotation-curvature-and-ordinary-pairs), the ideal of each entire pair representation is stable since the square acts by curvature. On the associated linear complex the projection is a comparison by pair contraction. The filtration by signed letter length is finite at fixed weights: positive jets have positive excess, the two constant-form poles cost positive excess, and the three quadratic poles cost two each in effective weight. Only finitely many exterior letters have nonpositive excess or effective weight. In these statements the cubic coefficients have zero effective weight but strictly positive excess. The same comparisons with both variations follow by [replacing the mates](../mixed-physical.md#eliminating-pairs-with-both-variations) and filtering by $\epsilon$. In particular we use the actual varied curvature as coordinate throughout. Its differential is zero since the two connected factors are abelian.

These coordinates also compute the restriction to the noncubes. One may take the ordinary even scalar coordinates on the family
$$
 dz\wedge d\left(q+zy+ft+\sum_{n\ge2} H_n(y,t)\right)
       +\gamma\,dy\wedge dt ,
$$
with $H_n$ homogeneous of degree $n$. Its square yields just the rotation vector. On setting supported and exterior variables to zero the cubic coordinate is the intrinsic $P_3$: the remaining quadratic-vector changes have zero binary projection. In the ordinary pair comparison choose the lift of this coordinate by binary projection. It is unchanged by the linear pair contraction. For localizations one can first use the [second-jet horizontal gauge and the two normal blocks](mixed-two.md#keeping-all-jets-and-the-three-passive-poles), with the same supported pairs as above. This leaves only positive effective weights on the remaining nonparameter form directions besides the five supported coordinates. Splittings over the cubic parameters can also be obtained in Taylor order: the adjoint block at $F_1$ is the diagonal block, and wedging or acting with the cubic increases Taylor order compared with this block at fixed spatial weight. Inverting the ordinary pair blocks therefore needs only a finite triangular substitution at each spatial weight. Corrections containing supported coordinates truncate on each Laurent coefficient. Exterior and $\epsilon$ corrections are nilpotent at finite order. This identifies the restriction with the corresponding localizations of the scalar calculation. It avoids a completion in the cubic parameters on an open where some have been inverted.

## Which increments are possible

Each row of (2) satisfies
$$
                    4k=3(E+e)+2m+8b\pmod {16}.
$$
An invariant cochain of ordinary degree $D$ and weight $5T$ has totals
$$
          E=7T-3(D-11),\qquad e=5T-(D-11),\qquad
          m=0,\qquad b=0\pmod 2.
$$
Consequently $k=T+D+1\pmod4$. For the coefficient of $\epsilon^i$ the increments of $(E,e)$ are $(8i-3,8i-1)$, with both frame characters preserved. The count therefore increases by one modulo four on every letter, also before taking invariants. A derivation can lower the count by at most one. Hence the increases are $1,5,9,\ldots$. The same congruence on words gives count two modulo four for the torus curvature $s$ and each of its variations, because its degree is two without support shifts. This also follows from the curvature equation for the linear ghost. In particular $s^3$ starts at six, including the two varied orders.

Use the [corrected seventh and ninth generators](mixed-cone.md#closed-generators-common-to-both-restrictions) and discard their direct summands, keeping the same corrections through the two variations. On the remaining summands use $e'_5=e_5-3s e_3$. Then
$$
               D e_3=p_2=38s^2-2\gamma^2,\qquad
               D e'_5=-120s^3 ,
$$
where $D$ in these two equations denotes the differential. The projection to the summand without the two higher generators preserves relative cochains. It leaves the obstruction on the noncubes unchanged by [the two insertions](mixed-noncube.md#two-frame-insertions).

On the **absolute** side we can reduce the complex with $e_3$ to the subcomplex $(\ker p_2)e_3$. Indeed $p_2$ acts surjectively on cochains. For $-2\gamma^2$ lift by increasing the pole by two and multiplying by $-1/2$. The error from $38s^2$ starts four counts higher. Iteration terminates since the counts are bounded at fixed effective weight. The same substitution identifies $\ker p_2$ with the two powers in $\mathcal K$ plus their determined terms at counts at least four higher. The quotient by $(\ker p_2)e_3$ is acyclic by the isomorphism induced by $p_2$ from coefficients modulo its kernel onto all coefficients. This comparison works also after adjoining $e'_5$ by filtering by its presence. Its differential preserves the smaller module.

Replace the absolute coefficient $P$ by this representative, changing the third quotient input by the primitive as in the [cone equation](cone.md#the-complex-of-equations). Keep the quotient inputs themselves in the full quotient complex. The coefficient of $e_3$ alone in each input now has count three modulo four. In its equation the only possible extra term is from $e_3e'_5$ and starts at count six or later. The absolute coefficient of $e_3$ alone has count zero modulo four. Its count-zero term vanishes by the input equation. At count four the three equations are exactly (1), and the kernel condition becomes $\gamma^2v=0$. The leading scalar differential on $\mathcal K$ is $\partial_0$ because the corrections in the kernel substitution raise count by at least four. In particular $\partial_0^2=0$ and $\partial_0v=0$ on invariants.

## The range after restriction

For the homogeneous count-one differential $\partial_0$, on either [affine chart](mixed-simple.md#affine-comparison-on-1) and their intersection the cohomology of $\mathcal K$ is concentrated at **count two**. With the two extra supports at $Z=\{c=d=0,b\ne0\}$ it is concentrated at **count four**, including the two support degrees.

To check the statement, use the weighted calculation on each chart before removing its two translation residues. The shear parameter and its differential give an ordinary affine de Rham pair. The former can be taken as the ratio in the affine chart calculation, or the formal shear parameter normalizing $a=0$ at $Z$. Its differential for $\partial_0$ is linear in the exterior coordinates with a unit shear coefficient. Torus normalization is passage to invariants on a root cover. One can check the count directly by filtering first by signed order of deviations from the homogeneous family, including the vector coordinates among the deviations and leaving the cubic parameters free. At the linear step on the remaining directions the even-to-exterior maps are the binary infinitesimal gauge columns. Indeed the differentiated action is the [adjoint action on the homogeneous pencil](mixed-simple.md#exactness-on-vectors) after the triangular pair elimination above. The zero-vector family satisfies the wedge equation up to rotation. Thus at zero deviations the surviving linear maps are the actions on the even parameters, with no linear term from an exterior coordinate to an even one. The maps have full column rank by exactness on vectors there. Equivalently, at positive weights use [the binary formulas](singular-transition.md#the-binary-gauge-action) for an arbitrary noncube in place of the normalized cubic. A relation would give a preserving vector, and after its Hamiltonian vanishes the remaining columns are independent since $(P_3)_t\ne0$. These full-rank blocks split over the affine chart rings.

The two translation columns use the three quadratic coefficients. For their supported pairs each exterior-over-even residue has count one. All other linear pairs are ordinary, so they leave count zero. The unpaired even parameters, $f$, the remaining quadratic pole and the two powers of $\gamma$ have count zero. At $Z$ add the two passive poles and their support degrees. The filtration is finite by the [positive weights at the two extra supports](mixed-simple.md#two-additional-supported-coefficients) and by the original effective weights on the other charts. Since $\partial_0$ raises count by exactly one, no further differentials on these single-count pages survive. One may perform the shear contraction first by moving along the actual linear shear of the homogeneous family, keeping the induced action on deviations. Its transport is a polynomial unipotent action on each fixed spatial block. This is the de Rham comparison on the affine shear fibre with that transported block.

Now cover $V$ by $I\ne0,J\ne0$. The Čech differential raises total count by one. Hence cohomology on $V$ has counts two and three only. The sequence of support at $Z$ in $U$ gives the full range
$$
                     2\le k\le4
$$
on the noncubes $U$. For the supported term use the degree-two Laurent row of $c,d$ on $b\ne0$. This row computes the augmented localization since these two even coordinates are independent. Differentiating a pole is included in its induced differential. All comparisons here concern the homogeneous count-one differential, so the support sequence itself is graded by count. For example one can compute the original Čech complex on the three opens of nonvanishing translation minors. Each minor has effective weight zero. The effective-weight bound on the number of exterior letters still holds there, even with arbitrary powers of cubics in denominators. The same bound works for each adjacent ordinary degree. Thus one can subsequently lift in increasing count for the full differential.

By the [noncube calculation](mixed-noncube.md#the-fifth-generator-and-the-scalar-test) the $e'_5$ coefficient of the absolute class is exact on $U$. In the reduced model subtract a boundary using such a primitive. Its change to the scalar coefficient is a multiple of $s^3$, hence has total count at least six. This leaves $v$ unchanged. The resulting scalar cocycle starts at four. If $v$ is exact for the count-one differential, subtract its lifted primitive in count three. All remaining terms start above four and can be removed successively by the proved range. Conversely a scalar boundary at count four must use the count-one differential from count three, since all other increments are at least five. Inclusion of the scalar complex is [injective on cohomology](mixed-noncube.md#the-torus-curvature-on-the-three-pieces) on $U$. This proves the stated equivalence.

In particular in (1) one can also test the following sufficient condition. First subtract a full truncated $\partial_0+\epsilon\partial_1+\epsilon^2\partial_2$ boundary from $u_7+\epsilon u_9+\epsilon^2u_{11}$. If the first two inputs then vanish and the last lies in $\mathcal K$, the output vanishes. In general multiplication by $\gamma^2$ takes the three inputs together to a closed truncated triple in degrees $T+12$. Divisibility on cochains alone does not supply a closed lift of this triple.

## Two translations on all cubics

There is a polynomial elimination of both remaining translations in (1), including at the zero cubic. Write
$$
 H_2=\alpha y^2+\beta yt+\rho t^2,\qquad
 H_3=a y^3+b y^2t+c yt^2+d t^3 .
$$
On the Laurent row use three commuting variables $D_\alpha,D_\beta,D_\rho$ acting by differentiation of $(\alpha\beta\rho)^{-1}$. For instance $D_\alpha^i$ produces the factor $(-1)^i i!\,\alpha^{-i-1}$ in that slot. The row is free on this generator over the three derivatives.

First use $\partial_0$ on the full mixed orbit. Filter by total pole order in the five remaining supported variables minus exterior count, with smaller values first. Its preserving term raises pole order by one. At zero supported coordinates the $f$ variation vanishes since both surviving translations annihilate $F_1$. The $\gamma$ variation vanishes identically. In $F_1$ the linear vector action is tangent to the orbit, and the constant vector variation is the derivative of $F_2$ along $y,t$. Its binary restriction at zero vector is the derivative of $H_3$. This uses the family above, on which the surviving translation coordinates can be chosen as the two actual components of the vector at the origin. Hence the preserving differential is exterior multiplication by the translation duals with multipliers
$$
 L_y=3aD_\alpha+2bD_\beta+cD_\rho,\qquad
 L_t=bD_\alpha+2cD_\beta+3dD_\rho                              \tag{3}
$$
up to a common sign. Terms in the differential of an exterior coordinate cannot raise pole order. A term with a supported factor multiplying a pole derivative cannot raise total pole order either.

Use a monomial order with $a,d$ preceding the other variables. The leading products $aD_\alpha,dD_\rho$ are relatively prime. This gives a regular sequence and the quotient basis omitting multiples of these two products, since their only leading overlap reduces to zero. Thus only the row with both translation duals survives. The new coefficient module, aside from the other variables and the common residue, is
$$
    \mathbb C[a,b,c,d,D_\alpha,D_\beta,D_\rho]/(L_y,L_t).
$$
Equivalently this is the Rees algebra of the three signed minors of the translation matrix in the [double-root calculation](mixed-simple.md#exactness-on-vectors): send the three $D$ variables to the entries of the cross product of the two columns times a free common variable. Indeed the complete intersection in (3) has dimension five. Over noncubes it is a line bundle over an irreducible smooth base. Over nonzero cubes the base has dimension two and the fibre dimension two. At zero the fibre has dimension three. The complete intersection is thus generically reduced with a single component, and has no embedded primes. This proves injectivity into the stated polynomial ring and the image is the Rees algebra.

For the full transferred test use a contraction of this Koszul complex onto its top row. Choose it on the polynomial variables in (3) and the two translation duals, homogeneous in the two weights and the frame characters. Extend by the identity on the spectator factors. In particular the contraction commutes with $\gamma^2$ and restricts to $\mathcal K$. With $i,p,h$ the inclusion, projection and homotopy, use the sign $dh+hd=1-ip$ for the preserving differential $d$. If $N$ denotes the remaining differential, the new differential and the map back are
$$
       pN(1+hN)^{-1}i,\qquad (1+hN)^{-1}i .
$$
At order zero every $hN$ strictly lowers the filtration. The weights give both upper and lower bounds. At positive orders filter first by $\epsilon$, so the series again terminates. These formulas follow by solving for the correction in the image of $h$ and substituting in the projected equation. They retain the terms where a differentiated coefficient or a bracket removes a translation dual. Use the map back before restricting the result to the noncubes. The count-three and count-four tests now use one and two exterior letters beyond the common translation pair.

For example the [exact counts](mixed-translations.log) at the largest possible rotation pole $\gamma^{-u}$ in each count-three input are
$$
  \begin{array}{c|rrr}
     T&7&9&11\\ \hline
     u&6&8&9\\
     \text{number of coefficients}&817&32&354 .
  \end{array}
$$
The counts use the two forbidden products and independently the numerator of the Koszul resolution. For the enumeration at $k=2,3,4$ take $D=T+5+k$. After extracting the translations the largest effective weight and excess are $66,54$. The five poles cost at least $16,4$ respectively and the remaining exterior letters together cost at least $-4,-2$. Thus positive form excess is below $64$, the quadratic pole cost is below $64$ after allowing $4+6$ for the two other poles, and no single extra exterior weight above $61$ is needed. The reflection follows from the congruence after imposing the other weights. Run `python3 -IB mixed-translations.py | cmp - mixed-translations.log`. These count tests do not establish vanishing of (1).
