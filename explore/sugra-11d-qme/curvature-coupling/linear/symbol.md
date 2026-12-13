# Cyclic linear comparison over the full momentum ring

Use the physical differential of [the algebraic calculation](zero.md) and the same gradings. At the flat pure-spinor background there is an $SU(5)$-equivariant, translation-invariant linear quasi-isomorphism **preserving the classical pairing**, from the twisted free theory to the linearized physical Batalin–Vilkovisky theory. The maps, inverse up to contractible pairs, and homotopies use polynomial momenta. They require no inverse derivatives.

This is a statement about the quadratic action. It gives the linear input for a possible transfer of interactions. It does not, by itself, fix the higher-derivative physical action or its normalization.

## Algebraic reduction

Use doubled mass $m$ and residual charge $q$. Let $p$ denote the holomorphic momentum, $u_1,\ldots,u_5$ its five independent antiholomorphic counterparts and $u_t$ the real momentum. These are formal symbols, with no conjugacy condition. The corresponding coordinate covectors are $dz^i,dy_i,dt$. Every order-$s$ term of the linear differential on field **inputs** has output doubled mass $m+2s-1$. Its output charge is the input charge plus the charges of the derivatives, minus five. The derivatives have charges $-2,2,0$, respectively. At zero momentum let $D_0$ be the differential and $H$ its 768-dimensional cohomology. The algebraic symplectic form descends nondegenerately to $H$ because the annihilator of the kernel is the image.

Split the finite-dimensional algebraic complex equivariantly into representatives, boundaries and their preimages. The homotopy from boundaries to preimages raises doubled mass by one. The perturbation by positive orders composed with this homotopy raises doubled mass by at least two. Thus elimination stays polynomial. In detail, with section $i$, retraction $r$ and homotopy $h$ satisfying $D_0h+hD_0=1-ir$, $hi=rh=h^2=0$, write $T=D-D_0$. The inclusion and reduced differential are
$$
 I=(1+hT)^{-1}i,\qquad d=rTI.
$$
The inverse is a finite geometric sum. The other maps are $r(1+Th)^{-1}$ and $h(1+Th)^{-1}$. Multiplication using $D^2=0$ gives the chain identities. This also works before removal of the Lorentz pairs. The reduced order-one symbol is simply the original first-order symbol on $H$. Its coefficients anticommute and square to zero, by the quadratic part of $d^2=0$. Products of these symbols can be computed on algebraic representatives at every step because $D_0D_1+D_1D_0=0$.

Write $E_i,E_t$ for the coefficients of $u_i,u_t$ on $H$. For the odd pairing $\omega$ at zero momentum an odd first-order coefficient $P$ obeys
$$
 \omega(Pv,w)=(-1)^{|v|}\omega(v,Pw).
$$
Indeed the infinitesimal invariance of the pairing has a plus between its two terms before integration by parts. Moving one derivative gives the displayed sign. Here $|v|$ is parity, given by $m$ modulo two. Thus exterior products of the six $E$'s can be tested by distributing factors between the two inputs of $\omega$.

## Two sixfold products

Use the following algebraic representatives as generators. They are cycles by [the zero-order formulas](zero.md), including the spinor-ghost equation. Write $V$ for the holomorphic tangent and $\epsilon$ for the vacuum spinor.

| Label | Physical representative | Type | $m$ | $q$ |
|---|---|---|---:|---:|
| $\beta$ | scalar last gauge ghost | scalar | −3 | 15 |
| $\gamma(c)$ | one-form gauge ghost with holomorphic covector $c$ | $V^\vee$ | −2 | 8 |
| $X(v)$ | holomorphic diffeomorphism ghost with vector $v$ | $V$ | −1 | 7 |
| $\nu$ | variation of the supersymmetry ghost along $\epsilon$ | scalar | 0 | 0 |

The names in this table refer to generators before a triangular choice of basis below. Set $\Theta=E_1\cdots E_5 E_t$. It suffices to test the pairings of $\Theta\beta$ with $\nu$ and $\Theta\gamma(dz^1)$ with $X(\partial_{z^1})$. Their reversed tests are equivalent by invariance. By charge, mass and $SU(5)$, these two nonzero scalars give a nondegenerate pairing of the twelve generators with their top products.

Here are the first-order symbols used in the tests. We list the coefficients relevant for the relative sums, with an individual nonzero scalar on each path suppressed **only for the rank calculation**.

* On the gauge tower each arrow is exterior multiplication by the momentum by [Michishita (2.9) and (3.7)–(3.9)](https://arxiv.org/pdf/1606.08171#page=7). For a spinor ghost the gravitino variation is its derivative. For a three-form with linearized field strength $F$, use [(2.4)–(2.6)](https://arxiv.org/pdf/1606.08171#page=3). If $\Gamma(F)=F_{abcd}\Gamma^{abcd}/4!$, and the analogous contraction for three indices uses $3!$, the flux part is
  $$
    \frac1{12}L_\mu(F),\qquad
    L_\mu(F)=\Gamma_\mu\Gamma(F)\epsilon
                   -3\Gamma(\iota_\mu F)\epsilon.
  $$
  The antisymmetric five-index product supplies the first contraction and subtracts one copy of the second. The $-8$ term supplies another $-8\cdot 3!/4!=-2$ copies.
* In [the frame transformation (2.7)](https://arxiv.org/pdf/1606.08171#page=4), the derivative of $\partial_{z^1}$ along $dy_1$ gives only the symmetric metric direction $g_{\bar1\bar1}$ with coefficient $-2$. There is no compensating Lorentz rotation on this input. Now take a derivative along $dt$. For a symmetric metric change $h$ the linearized spin connection is $\omega_{\mu ab}=(\partial_b h_{\mu a}-\partial_a h_{\mu b})/2$ in the symmetric frame. Thus $\omega_{\mu ab}\Gamma^{ab}\epsilon/4$ gives a nonzero multiple of $\Gamma^{\bar1 t}\epsilon$ in the $\bar1$ gravitino slot, with magnitude $1/2$ for $h_{\bar1\bar1}=-2$. No other slot appears.
* At the middle step from the gravitino to its dual use [(2.12)](https://arxiv.org/pdf/1606.08171#page=4). With a single derivative in direction $b$ the kinetic pairing after removing its factor $-\mathrm i$ is
  $$
   \sum_{\mu,\rho}\langle v_\mu,\Gamma^{\mu b\rho}w_\rho\rangle.
  $$
  The gamma product is fully antisymmetrized, including when a holomorphic and antiholomorphic index pair. The combined masses allow only the gravitino dual at this step in the Lorentz-reduced complex. In reducing the frame one sets the Lorentz antifield to zero and eliminates the Lorentz ghost by the antisymmetric frame equation. Its action on the spinor ghost includes the antisymmetric derivative of the diffeomorphism ghost, which was zero in the preceding test. No term in the gravitino kinetic form changes, since the background gravitino is zero. These facts also follow directly from the terms [(3.16)–(3.22)](https://arxiv.org/pdf/1606.08171#page=8) and the vanishing higher bilinears used in the algebraic calculation.

For $\beta$, take three antiholomorphic derivatives in distinct directions $1,2,3$ along the gauge tower, reaching a three-form. The fourth gives $w=L(dy_1\,dy_2\,dy_3\,dy_4)$ up to the stated path factors and exterior order. Pair through the kinetic symbol in direction $\bar5$ with the derivative of $\nu$ along the real axis, represented by $v_t=\epsilon$. For the second test take directions $\bar2,\bar3$ on $\gamma(dz^1)$ and $\bar4$ on the resulting three-form. Use $w=L(dz^1\,dy_2\,dy_3\,dy_4)$, and the same kinetic symbol. On $X(\partial_{z^1})$ take $\bar1,t$ as above, using $v_{\bar1}=\Gamma_1\epsilon$. Only the specified slots in $v$ are nonzero.

In these conventions the kinetic sums are respectively $3$ and $-3$. For the first, the $w_5$ term has coefficient one on the top spinor. Each $w_{\bar i}$ for $i=1,\ldots,4$ has coefficient $(-1)^i$ on the ordered triple omitting $i$ from $1234$. The real component drops out against the repeated real index. The four triple contributions give $4$ and the top gives $-1$. In the second test the only nonzero $w$ is $w_1=-3e_2\wedge e_3\wedge e_4$. The [replay](symbol.py) computes these integers directly, checks all 120 permutations for each test, and checks closure under the algebraic differential on both sides of the kinetic step.

The tests use $\Gamma_t$ equal to exterior parity. Changing its sign leaves both nonvanishings unchanged. In the first test each relevant kinetic product contains $\Gamma_t$ once, in the second the spin connection contributes it once. For the algebraic calculation the same change merely multiplies the real row and column of the open block by signs and preserves the rectangular image counts. Thus the choice of Clifford orientation in [(2.1)](https://arxiv.org/pdf/1606.08171#page=3) is free for the linear comparison.

The six operators therefore generate a free exterior module on the twelve displayed generators. Indeed in any purported relation take a nonzero coefficient of least exterior degree and multiply by its complementary monomial. Only the chosen coefficient survives at top degree, contradicting the nondegenerate pairing. The resulting $12\cdot 64$ independent vectors exhaust $H$.

## Holomorphic part and the constant symplectic form

Write $\theta_i,\theta_t$ for the exterior generators acting by $E_i,E_t$. The holomorphic symbol $P(p)$ supercommutes with their action, hence is determined by its values on the twelve generators. The order-one possibilities by the gradings and $SU(5)$ are
$$
\begin{aligned}
 P\beta &= a\gamma(p),\qquad P\gamma=0,\qquad P\nu=0,\\
 PX(v)&=b\,p(v)\nu+
    c\,p(v)\sum_i\theta_i\theta_t\gamma(dz^i)
    +d_0\,\theta(v)\theta_t\gamma(p).
\end{aligned}
$$
Here $\theta(v)=\sum_i v^i\theta_i$. The index $d_0$ on the scalar coefficient distinguishes it from the differential. The gauge derivative of the scalar into a holomorphic one-form gives $a\ne0$. Pairing $P\beta$ against $\Theta X(v)$ gives $b\ne0$ since the two terms with $\theta$ vanish on multiplication by $\Theta$. Changing $\nu$ by a multiple of $\sum_i\theta_i\theta_t\gamma(dz^i)$ removes the $c$ term. Adding $-(d_0/a)\theta(v)\theta_t\beta$ to $X(v)$ removes the last term. Rescale to write $P\beta=\gamma(p)$ and $PX(v)=p(v)\nu$, with the two positive signs of the [scalar differential](../../collaboration/cohomology_11d.md#1-strict-model-of-the-tree-differential-drv-chk-pending-t1-of-cohomologyreporttxt). This identifies the first-order differential with
$$
 d_1=\sum_i u_i\theta_i+u_t\theta_t+P(p).
$$

To compare the constant pairings, move all exterior generators to the right argument using the first-order pairing identity. The allowed pairings must have total doubled mass three and charge $-5$. Besides the two top ones only $X$ with $\theta_{i_1}\cdots\theta_{i_4}\nu$ is possible. This last term vanishes by the pairing identity applied to $P$ on $X(v),\theta_{i_1}\cdots\theta_{i_4} X(w)$ with $p(v)=1$, $p(w)=0$. Such tests span the potential lower pairing. On the top terms the same identity gives
$$
 \omega(\gamma(p),\Theta X(v))=-p(v)\,\omega(\beta,\Theta\nu).
$$
This fixes the relative sign. It applies equally to the twisted pairing in the same exterior convention. Both are nondegenerate, so rescaling the pair of generators $\beta,\gamma$ together or the pair $X,\nu$ together matches the desired common normalization. One nonzero reciprocal scale remains free.

## Removing higher symbols

Once orders below $s\ge2$ are normalized, the order-$s$ remainder is closed under graded commutator with $d_1$. An even change of basis of order $s-1$ changes it by precisely such a commutator. To reduce the test, normal order every endomorphism of the exterior factor as multiplications by $\theta$ followed by contractions. These monomials form a basis since the exterior algebra on one generator gives all four matrix units by linear combinations, and the full space is their graded tensor product. Commutation with $\sum u_i\theta_i+u_t\theta_t$ is the Koszul differential replacing contractions by the corresponding $u$'s. The opposite operator replacing one $u$ by a contraction has anticommutator equal to their combined count. It supercommutes with the graded commutator by $P$. Dividing by the positive count removes all terms with a contraction or a nonholomorphic momentum. The remaining symbol uses only $p$, exterior multiplications and maps of the bottom generators.

For each source generator $(m,q)$ at order $s$ the output has doubled mass and charge
$$
 (m+2s-1,\ q-2s-5).
$$
In a target exterior degree $(k,t)$ add $(k+t,-3k-5t)$ to the target generator. The [character check](symbol.py) tests every compatible pair. It takes the multiplicity of the trivial $SU(5)$ representation in the product of the dual source type, target type, $\Lambda^k V$ and $\operatorname{Sym}^s V$. The last factor dualizes the holomorphic momenta. It enumerates the weights by subsets and multisets, then uses Weyl alternation at the sole balanced weight. The same check covers the order-one and pairing lists above.

For $s=3,4,5$ no type remains. Larger $s$ exceed the doubled mass range $-3,\ldots,6$. For $s=2$ let $R(p,c)$ be the exterior three-vector obtained by contracting $p\wedge c$ with the inverse volume, $T(p)$ the exterior four-vector obtained by contracting $p$ with that volume and appending $\theta_t$, and $U(p)=\sum_i R(p,dz^i)X(\partial_{z^i})$. These use the exterior generators just introduced. Thus $T(p)$ has total exterior degree five and $PU(p)=-R(p,p)\nu=0$. The complete list of possible quadratic remainders is
$$
  \gamma(c)\longmapsto A R(p,c)\gamma(p),\qquad
  X(v)\longmapsto B p(v)U(p)+C p(v)T(p)\beta,\qquad
  \nu\longmapsto D T(p)\gamma(p).
$$
There is no term on $\beta$. Closure on $X$ gives $D=C$, since $P$ crosses five exterior letters in the $C$ term. These maps are commutators. Indeed for an even order-one operator $K$ with
$$
 K\gamma(c)=-A R(p,c)\beta,\qquad
 K\nu=-B U(p)-C T(p)\beta
$$
and zero on $\beta,X$, extend by exterior linearity. Then $[d_1,K]$ has exactly the displayed values. The signs use the odd exterior degrees three and five. This finishes the induction. All changes can be taken equivariant and preserve both gradings. Each positive-order change increases the doubled mass strictly, so its inverse is polynomial.

## Restoring the exact cyclic pairing

Let $I'$ be the resulting linear chain inclusion. At zero momentum its pulled-back pairing agrees with the chosen twisted pairing $\omega_{\mathrm{tw}}$. Over the full momentum ring write the pulled-back pairing as
$$
 (I')^*\omega_{\mathrm{ph}}(x,y)=\omega_{\mathrm{tw}}(Sx,y),
 \qquad S=1+N.
$$
Adjoints here include integration by parts, hence momentum reversal. The even operator $S$ is self-adjoint by the graded symmetry of the two pairings and commutes with $d_1$ by their differential invariance. It preserves both gradings. A derivative term of order $j>0$ in $N$ sends an input of doubled mass $m$ to one of doubled mass $m+2j$. Therefore $N^5=0$. Replace $I'$ by
$$
 I'\left(1-\tfrac12N+\tfrac38N^2-\tfrac5{16}N^3+\tfrac{35}{128}N^4\right).
$$
The factor squares to $S^{-1}$ and commutes with $d_1$. This gives a symplectic polynomial chain inclusion without changing any constant slot. Its symplectic complement is a contractible complex with a polynomial contraction. Indeed the adjoint of the inclusion is a chain retraction. Restrict the original contracting homotopy to the complement and subtract its component along the image using this retraction. The identity minus the original inclusion times its old retraction becomes the identity there. If a cyclic contraction is desired one can average it with its graded adjoint, since $d_1$ and the physical differential are skew adjoint. To impose square zero as well, call this self-adjoint homotopy $k$ and the differential on the complement $D_\perp$. Set $k'=kD_\perp k$. Then
$$
 D_\perp k'+k'D_\perp=1,\qquad
 (k')^2=k (D_\perp k^2 D_\perp) k=0,\qquad
 (k')^\dagger=k'.
$$
Indeed $D_\perp k+kD_\perp=1$ and $D_\perp^2=0$ give the first two identities. The three odd factors reverse with a minus sign, cancelling the minus on $D_\perp^\dagger$. This supplies the cyclic linear comparison without an assumption about the interacting theory.

~~~sh
python -B zero.py | cmp - zero.json
python -B symbol.py | cmp - symbol.json
~~~

[Zero-order proof](zero.md) · [Symbol computation](symbol.py) · [Receipt](symbol.json)
