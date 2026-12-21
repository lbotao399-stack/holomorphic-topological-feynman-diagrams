# All powers of the quadratic invariant from the M2 interval

For the [two explicit endpoint integrals](endpoint.md) and the [symmetric Yangian coefficient](comparison.md#linear-coefficients),
$$
 \boxed{\displaystyle
 b_{n+3}=-1536\cdot24^n\big(B_n+R_{2,n}-R_{3,n}\big)
 \quad(n\ge0).}                                                   \tag{1}
$$
Here $b_{n+3}$ multiplies $d^nV$ in the supergravity cubic. In fact the entire ordered relation on two ghost tests holds through $\sigma_3^2$, including its symmetric words of length three at all powers of $\sigma_2$. The proof is an identity of the specified graph integrals and the Yangian. It does not assume the endpoint Ward identity or a construction of a supported factorization algebra.

## The three operations needed

Work through second order in $\eta=\sigma_3$, keeping $\sigma_2$ formal. Use the exterior algebra of ghost jets. A linear letter $f$ pairs with a wave of momentum $p$ by $f(p)$. Products of letters are evaluated by the alternating determinant. Let $d_0$ be the odd derivation given on letters by
$$
 (d_0 f)(p,q)=-m([p,q])f(p+q).
$$
Use $d_2$ for the same construction with $m$ replaced by $[\eta^2]J/e$ from [the reduced bulk theory](triality.md). Denote the degree-one operation used below by
$$
 D=d_0+\eta^2(d_2+M).
$$
The extra term $M$ is needed only on two letters and is zero on one letter.

For inputs in later-left order write
$$
 \mu(f,g)=fg+\eta P(f,g)+\eta^2 R(f,g).
$$
On letters, $P$ is minus the transpose of [the ordered triangle](comparison.md#exact-first-nonlinear-term), meaning that in its integral the symmetric product is evaluated on $f,g$ by the half sum of the two assignments. It is symmetric on odd letters. $R$ is the two-probe square before taking the length-one part. Extend these two terms to products by selecting one letter in each input, moving the selected letters to the front with the exterior sign, and leaving spectators in order. There is one further connected term of $R$ on three letters, given below. The third operation $H$ has degree $-1$ and starts at order $\eta^2$. On letters it is the ordered tree with the Wilson minus sign. Extend it by the same selection rule with one letter per input.

Only three identities are required. For letters $f,g,h$, modulo $\eta^3$, they are
$$
 \begin{aligned}
 D^2f&=0,\\
 D\mu(f,g)&=\mu(Df,g)-\mu(f,Dg),\\
 \mu(\mu(f,g),h)-\mu(f,\mu(g,h))
 &= D H(f,g,h)+H(Df,g,h)-H(f,Dg,h)+H(f,g,Dh).
 \end{aligned}                                                     \tag{2}
$$
The order-zero statements follow from Moyal Jacobi. At first order the last identity follows by the selection rule. The second is the transpose of the [first nonlinear Jacobi calculation](comparison.md#exact-first-nonlinear-term). We give explicit primitives and check every face for order two.

## A common five-dimensional graph integral

Orient three paths $A,B,C$ away from the left junction. Use $a,b,c$ for their positive conductance fractions with sum one. Use a decreasing list of resistance tails on each path. Each tail carries a hard wave. The initial currents $J_A,J_B,J_C$ are the [theta currents](theta.md#finite-moment-formula). At a tail with momentum $p$ add $p$ to the current. Take
$$
 \Psi=dJ_A^1\wedge dJ_A^2\wedge dJ_B^1\wedge dJ_B^2 ,
$$
where the two superscripts label planar components. In this section the exterior derivative on integration variables is $d$. Every vertex multiplier is closed after multiplication by $\Psi$, since its dependence on integration variables is through the two currents and $J_C=-J_A-J_B$. The same holds for every probe evaluation below.

At the left junction include $m([J_A,J_B])$, and at a right junction include the same expression on final currents. At every ordinary tail with incoming current $I$ and momentum $p$ include $m([I,p])$. Sum over the permutations of the external waves, with sign in path order. Orient by $da\,db$ followed by the tail lists in path order, and use a common factor $1/(2\pi)$. All sums below include **every** list length with the stated total, so zero determinants can be retained.

The angular forms are
$$
 \omega=\frac{da\wedge db}{4\sqrt{abc}},\qquad
 \alpha_C=\sqrt c\,d\arctan\sqrt{b/a},
 \qquad \Phi_B=\frac\pi2-\arctan\sqrt{ca/b}.
$$
Use cyclic permutations for the other labels. Direct differentiation gives
$$
 d\alpha_C=-\omega,\qquad d\Phi_B=\alpha_C-\alpha_A.                \tag{3}
$$
These are the area form and changes of tangent frame on the positive octant of the sphere with coordinates $(\sqrt a,\sqrt b,\sqrt c)$.

**Two probes.** Join the paths at the right junction. Include an extra root tail on path $C$ with momentum minus the sum of the external waves. Count this root as the last label in the permutation sign, even when it occurs earlier in path order. It has no vertex multiplier. If its incoming and outgoing currents are $I,I'$ include $f(-I')g(I)$. Divide by two for exchange of paths $A,B$. On two external waves integrate $\alpha_C\wedge\Psi$ to obtain $R(f,g)$. On three external waves integrate $\omega\wedge\Psi$ to obtain $M(fg)$. Path reversal changes the sign of both operations under exchange of the two letters. In fact reversal negates every ordinary tail area and every tail coordinate differential. The two permutations of the tail lists cancel and the one extra root leaves a minus.

For $[p,q]=1$, the coefficient of $(a\,db-b\,da)\wedge\Psi$ in the ordered coordinates on the $(1,3,2)$ and $(2,2,2)$ cells is respectively $a^2(u-v)$ and $-ab(u-v)$ in $p,q$ order. Swapping the two paths accounts for the other shape. Cells with an internal root path of length at least three vanish. Indeed varying $a,b$ in the radial direction at fixed $a/b$ gives a current variation in the same two-dimensional subspace as the root tail and its neighbour, or a smaller span if those two tail momenta are dependent. Thus the two-wave integral is exactly the square in [the endpoint calculation](endpoint.md#the-square).

**Three probes.** There is no right junction or root tail. The final currents pair with $f,g,h$ on paths $A,B,C$ respectively. On three external waves use $\alpha_C\wedge\Psi$ for the connected part of $R(fg,h)$, and $\alpha_A\wedge\Psi$ for that of $R(f,gh)$. The interchange of the two coincident inputs changes the sign, since the left area and the angular one-form both change sign while the angular coordinates reverse orientation. On two external waves integrate $\eta^2\Phi_B\Psi$ to obtain $H(f,g,h)$. On the cell with the two waves on $A,B$ in order $p,q$, $\Psi=cuv\, da\wedge db\wedge du\wedge dv$ at unit area. The remaining nonzero cells are its relabellings. In fact a single occupied path gives a determinant with two dependent directions after the tail columns are removed. Both the relabelling sign and the signed vertex product change together. This gives exactly minus [the ordered tree](endpoint.md#the-tree), before the projection on symmetric words.

## The bulk contact

In $M(d_0 f)$ the joining factor is $-m([-I',I])/2$ in the sum over ordered ghost letters. Since $I'-I$ is the root momentum, this restores the missing root area with the minus sign. The two directions of the root path cancel the factor $1/2$ in the differential. Equivalently a graph with a distinguished labelled root has two choices of its direction and two orders of the other paths. Accounting for both factors of two gives the labelled graph sum.

For path lengths $n_A,n_B,n_C$, the four tail columns of the current derivative are given by the corresponding columns of
$$
 \begin{pmatrix}a-1&a&a\\ b&b-1&b\end{pmatrix}
$$
tensored with the hard momenta. The minors in path pairs $AB,AC,BC$ are $c,-b,a$. The columns of the [bulk determinant](theta.md#finite-moment-formula) use the matrix with rows $(1,1,0),(0,1,1)$, whose three minors are one. Each product of two minors in the four-column determinant uses exactly $3-n_i$ minors missing path $i$. Thus the tail determinant equals
$$
 (-1)^{3-n_B}a^{3-n_A}b^{3-n_B}c^{3-n_C}D_\theta .
$$
Three columns on one path give zero in both determinants. Multiplication by $\omega/(2\pi)$ gives the bulk shape sign and density in $\mathcal O_2(m)/(4\pi)$. Consequently $M d_0f$ is minus that contact paired with $f$ at the output. The term $(d_0d_2+d_2d_0)f$ is the linearized tree Jacobiator. The [scalar master equation](all-orders.md#the-scalar-equation) at $\eta^2$ sets this Jacobiator equal to $\mathcal O_2(m)/(4\pi)$. This proves the first identity of (2).

## Stokes on the tails

Apply Stokes to $\alpha_C\wedge\Psi$ on the two-probe cells with three ordinary tails and one root. By (3) the interior is $-M(fg)$. Apply it also to $\Phi_B\Psi$ on three-probe cells with three ordinary tails. Its interior is
$$
 R_{\rm conn}(fg,h)-R_{\rm conn}(f,gh).
$$
All integrands here include the junction and ordinary tail multipliers. In each case the two angular coordinates precede the tails.

Number tails from one, including the root when present. If tail $j$ reaches the left endpoint the face sign is $(-1)^{j-1}$. At the right endpoint or on merging $j,j+1$ the sign is $(-1)^j$, using the remaining ordered coordinates. On a common face all surviving currents agree with the currents of the shortened lists. For instance two coincident contributions to a path mean have the same tail parameter and therefore add. At a junction an incoming insertion can be moved to any path by subtracting its momentum from the corresponding initial current. The currents on the surviving segments are unchanged.

* For two ordinary neighbours, subtract the exchanged assignment. The two adjacent multipliers reduce by
$$
 m([I,p])m([I+p,q])-m([I,q])m([I+q,p])
 =m([p,q])m([I,p+q]).
$$
  The face sign together with the signed positions of the labels gives the minus on the corresponding split by $d_0$. These faces give $d_0 R(f,g)$ or $d_0 H(f,g,h)/\eta^2$ respectively.
* At a trivalent junction the three choices of path for the colliding ordinary tail have the same combined face and permutation sign. Moving the tail to the front at the left or to the end at the right cancels the position dependence. The three products of its multiplier with the junction multiplier sum to zero by Moyal Jacobi. The two current differentials of a shifted momentum are unchanged.
* On the two-probe cells an ordinary tail meeting the root on the incoming side varies $g$, and on the outgoing side varies $f$. Relative to the two shortened lists with the spectator moved to the end, the face and permutation factors are $-1,+1$ respectively. The outgoing area is $[p,-I']$ with $-I'$ the shortened outgoing probe, giving the extra minus from reversing the arguments. These give the spectator terms of $R(f,d_0g)-R(d_0f,g)$, since for the split of $f$ the spectator crosses $g$.
* The root itself reaching the left or right junction has combined face and root signs $-1,+1$. The lost junction multiplier supplies precisely the two-letter split on $g,f$ respectively. At the right the two late inputs are on $A,B$. At the left reverse the surviving paths and cycle their order to put the one late input first. Reversal of each of the three remaining tail differentials cancels the reversal of its vertex area, and the label and coordinate permutations cancel. The factor $1/2$ for the two paths gives the $1/2$ in $d_0$ on ordered letters. This gives the connected terms of $R(f,d_0g)-R(d_0f,g)$.
* On the three-probe cells a last tail meeting its probe carries sign $-1$ after moving its hard label to the end. Its multiplier is $m([I,p])$ with $I$ the shortened probe momentum. Moving the spectator across the other inputs gives the three terms $H(d_0f,g,h)-H(f,d_0g,h)+H(f,g,d_0h)$ divided by $\eta^2$.

## Angular boundaries

On the octant the tangential restriction of $\alpha_C$ on each open side is zero. At $c=1$ use polar coordinates in $(\sqrt a,\sqrt b)$, keeping the limiting angle. Although $\alpha_C$ has a tangential component there, both $J_A,J_B$ become independent of the root tail, so $\Psi$ cannot fill the four remaining tail directions. The other two corners give no extra boundary.

For the three-probe cells $\Phi_B$ tends to zero on $b=0$ and to $\pi/2$ on $a=0,c=0$. It is bounded. The integral on each small corner arc goes to zero since $\Psi$ is smooth. For $a=0$ we have $J_A$ equal to minus the path mean. Its two differentials require at least two tails there. With all three there the other currents are multiples of $J_A$ and the determinant vanishes. Thus two waves $p,q$ lie on $A$ at tails $u>v$, and one wave $r$ lies on $B$ or $C$ at tail $w$. Put $Y=up+vq$, $z=[p,q]$, $Z=[Y,r]$.

For the last wave on $B$, the oriented face has
$$
 \Psi\big|_{a=0}=c z Z\,db\,du\,dv\,dw
$$
in the boundary integral, including the outward minus. Its four vertex factors are
$$
 m(vz)m((1-u)z)m(bZ)m(cw Z).
$$
The probes on $A,B,C$ evaluate at $p+q-Y,bY+(1-cw)r,cY+cw r$. The change $(b,w)\mapsto (b,1-cw)$ covers the ordered triangle with absolute Jacobian $c$. For the last wave on $C$ the signed determinant is $-b z Z$, the last two factors are $m(-bw Z)m(cZ)$, and the last two probes evaluate at $bY+bw r,cY+(1-bw)r$. This covers the opposite assignment with absolute Jacobian $b$. The factor $\Phi_B/(2\pi)$ is $1/4$, exactly the two half sums in the triangle. The complete face is $P(f,P(g,h))$. Swapping $A,C$ gives $P(h,P(g,f))=-P(P(f,g),h)$ since $P$ is graded skew and symmetric on letters.

There are no remaining contributions. The two Stokes formulas therefore read
$$
 \begin{aligned}
 -M(fg)&=d_0R(f,g)-R(d_0f,g)+R(f,d_0g),\\
 R_{\rm conn}(fg,h)-R_{\rm conn}(f,gh)
 &=\eta^{-2}\big(d_0H(f,g,h)+H(d_0f,g,h)-H(f,d_0g,h)+H(f,g,d_0h)\big)\\
 &\quad +P(f,P(g,h))-P(P(f,g),h).
 \end{aligned}
$$
Division by $\eta^2$ extracts the coefficient. The spectator terms in the associator cancel by the selection rule. This proves (2).

## Projection in the actual line algebra

Let $C$ be the universal ghost paired with $T$ in the normalized coupling. Extend all operations in (2) by multiplying their line coefficients in the displayed order. In the Yangian set
$$
 E=DC+\mu(C,C)+H(C,C,C).
$$
The Moyal bracket and the first nonlinear bracket give $E=0$ modulo $\eta^2$. Apply (2), replacing $DC$ by $E-\mu(C,C)-H(C,C,C)$. The terms involving the associator cancel. For the remaining four-letter terms the selection rule gives
$$
 H(CC,C,C)-H(C,CC,C)+H(C,C,CC)-H(C,C,C)C+C H(C,C,C)=0 .
$$
Indeed each choice of one spectator occurs twice with opposite signs, in the same order of the line coefficients. Hence
$$
 DE=\mu(E,C)-\mu(C,E)\pmod{\eta^3}.
$$
At order two this is the Chevalley–Eilenberg cocycle equation for the Moyal Lie algebra acting on its enveloping algebra by commutators. Indeed $E$ starts at order two, so $D$ here reduces to $d_0$ and $\mu$ to exterior multiplication. Use the symmetric word basis to read this coefficient at $\eta=0$.

### All symmetric lengths

The coefficient $[\eta^2]E$ vanishes when one input has polynomial degree at most three. For the Yangian term this follows from the [defining relations](comparison.md#which-algebra) in degrees at most two and for $[t_{3,0},t_{0,j}]$. The two $w$-only outputs in the nonlinear term commute. Repeated adjoint action of $t_{2,0}$ leaves $t_{3,0}$ fixed under the corresponding unipotent action and generates all degree-$j$ second arguments. It acts by derivations on the symmetric words. Rotations then give all cubic first arguments. The order-one triangle itself is already symmetric in the full algebra. For the other terms the bulk correction starts at area power seven and both endpoint graphs start at area power five before evaluating the word. Each area power uses one derivative on each of the two inputs.

For any two-cocycle $Z$ the set of elements $x$ such that $Z(x,y)=0$ for all $y$ is a Lie subalgebra. Indeed on two such elements and an arbitrary third element, the only surviving term of the cocycle equation is the value with their bracket. The polynomial Moyal algebra is generated by the degrees through three. With $t_{i,j}$ denoting the monomial modes, at $\eta=0$ one has
$$
 t_{k,0}=\tfrac13[t_{3,0},t_{k-2,1}]\quad(k\ge4)
$$
because the second entry is linear in its second variable. The other monomials follow by rotation. Consequently $[\eta^2]E=0$ identically.

In symmetric length one, the terms in $E$ at $\sigma_2^n\eta^2 z^{2n+7}$ are the negative of the bulk coefficient, $B_n$, $R_{2,n}$ and $-R_{3,n}$ respectively. This proves (1). In symmetric length three only the Yangian term and the integrated tree remain, proving the full [three-output formula](endpoint.md#the-tree). The result concerns two ghost tests and the stated heat prescription. It does not require higher orders of an interval model.

### Replay

The [independent Stokes test](stokes.py) uses $p=(1,0)$, $q=(0,1)$, $r=(2,3)$ and the nonsymmetric labels $f(k)=1$, $g(k)=k^2$, $h(k)=k^1$, where superscripts are the two components. It integrates the determinant of the current derivatives directly. The second row of each test is multiplied by $24$ to remove the first Moyal denominator. The derivation rows list $M$, the output differential, the two spectator contributions combined and the junction terms combined. Their sum is zero. The associator rows list the connected difference followed by the three contributions adding to that difference. Each contribution is nonzero on these labels. Joining the root recovers the two independently weighted bulk values. A second test takes $p=(-2,1)$, $q=(1,2)$, $r=(2,-3)$ and
$$
 f(k)=2k^1-3k^2+1,\qquad
 g(k)=k^1k^2-k^2,\qquad h(k)=(k^2)^2+k^1 .
$$
Its [two derivation sums and two associator residuals](stokes.log) vanish separately.

~~~sh
python3 -IB stokes.py | cmp - stokes.log
~~~
