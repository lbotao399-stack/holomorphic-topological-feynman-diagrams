# Four signed lengths determine the mixed scalar output

Use [the three relative inputs](mixed-four.md) on the full mixed orbit, prior to the binary noncube restriction. Let $L$ count the commuting letters in [the table](mixed-four.md#the-letters-before-fixing-a-cubic), using **signed exponents**, including the rotation pole. In ordinary degree $T+8$ and exterior count three the minimum is $-5$.

**The cohomology class of the scalar output $v$ in the kernel of $\gamma^2$ is determined by the three inputs through $L=-2$.** This is already true on the full mixed orbit. In particular only rotation poles of order at most four can be needed for this determination. All three inputs must obey the joint equations. Determination means that any two actual triples agreeing through this length give the same class. It does not mean that setting all higher coefficients to zero gives a cocycle.

The result will follow from the following relative vanishing, with all Laurent orders retained. At principal weight $5T$, ordinary degree $D$ and exterior count three, the cohomology for $\partial_0$ of the subcomplex of lengths
$$
                            L>D-T-12                                 \tag{1}
$$
is zero. In this assertion propagate $D$ together with exterior count, using $D-1,D+1$ on the adjacent terms and the **same** cutoff on all three.

## A second grading on the letters

Give the Hamiltonian $z^pR^r$ degree $h=p+r-2$, the field $T_{j,l}$ degree $h=j$, and the translation $\partial_y$ degree zero. These degrees are nonnegative. Use $h$ also for their sum in an exterior word. Denote the rotation pole by $\gamma^{-u}$, $u\ge1$. The difference of excess and effective weight in the table gives
$$
                L=D-T-11-k+u+h,                                   \tag{2}
$$
where $k$ is the exterior count. Indeed a potential coefficient contributes two to $e-E$, a signed power of $\gamma$ contributes four times its exponent, and each exterior coordinate contributes $2-2h$ in its own degree. In particular $L=-6+u+h$ on the three inputs.

Each of $\partial_0,\partial_1,\partial_2$ preserves or increases $L$. The transferred coordinate derivations act on regular coordinates before applying them to the Laurent module. A vector coordinate varies by terms with two exterior coordinates, and the rotation curvature is closed. A potential coefficient varies by a single exterior coordinate times regular commuting factors. A term with no commuting factor would need a vector of $h=-1$, since $e-E$ increases by two. Thus at least one commuting factor is required. The derivative rule on negative powers gives the same assertion on the supported row. These derivations are linear in the number of terms differentiated, even when their coordinate formulas are nonlinear.

Write $d$ for the length-preserving part of $\partial_0$. In its bracket of vector tests the degrees $h$ add. For a potential coefficient the linear variation uses either a vector of degree zero and another potential coefficient, or a vector of degree one and $\gamma$. These facts follow from $e-E$ again. The proof of (1) first uses $d$ at one fixed $L$.

## The two leading pole maps

Let $P$ be the sum of the pole orders in $f,\alpha,\beta,\rho$, now **excluding** $\gamma$. The names of the quadratic coefficients are those of the [two translation equations](mixed-four.md#two-translations-on-all-cubics). Use the dual derivative $D_f$ on $f^{-1}$ as well as the three dual Hessian derivatives. The part $d_+$ of $d$ raising $P$ by one is exterior multiplication by
$$
         (\partial_y)^* L_y+(\partial_t)^* L_t+\gamma\,\ell .       \tag{3}
$$
The cochain sign may be put in front of the whole expression. Here $L_y,L_t$ are the two polynomial multipliers of the translation equations. The linear form $\ell$ on the degree-one vector tests has coefficients in the four dual derivatives. In the conventions for vector tests it satisfies
$$
              \ell(V_1)=D_f,\qquad
              \ell(T_{1,0})=-D_\alpha/2,\qquad
              \ell(T_{1,l})=0\quad(l>0).                         \tag{4}
$$
No value on the other Hamiltonians is needed.

Indeed a pole increase requires differentiating one of the four supported coordinates with a coefficient independent of all four. The terms with a potential coefficient in $d$ were computed in the translation equations. For $V_1=z\partial_y$ the Lie derivative of $dy\wedge dt$ is $dz\wedge dt$. For $T_{1,0}=q\partial_t$ the derivative is $dy\wedge dq$. The Lie derivative of $dz\wedge d(q+zy)$ by the trace-free field $y\partial_z$ is $dy\wedge dq+y\,dz\wedge dy$. Subtracting this tangent term leaves $-dz\wedge d(y^2/2)$. For $l>0$ the effective weight of $\gamma T_{1,l}^*$ is $2l-5$, above the required $-7,-5$. This proves (4). The computation uses linear adjoint representatives, so any second-order correction to the pair coordinates contributes an adjoint boundary. In particular the derivative in (4) pairs $T_{1,0}$ with a Hessian coefficient, even though its original Lie derivative has a horizontal two-form component.

Put
$$
 B=\big(\mathbb C[a,b,c,d,D_\alpha,D_\beta,D_\rho]/(L_y,L_t)\big)
             [D_f,\text{ higher potential coefficients}] .
$$
Here the $d$ inside the polynomial ring is the cubic coefficient. The ring $B$ is a domain by the [Rees calculation](mixed-four.md#two-translations-on-all-cubics). In particular $D_\alpha$ is nonzero in it, and $D_f$ is a free polynomial variable.

Take a $d$-closed cochain at exterior count three and its largest $P$. Its top term is closed for $d_+$. At its largest $u$ use the two translation multipliers first. After subtracting a boundary it is represented by the product of the two translation duals times a single exterior letter with coefficients $x$ in $B$. Subtract the **whole** $d$ of the chosen primitive: the other terms at this $P$ have smaller $u$. Indeed (3) lowers $u$ only through its last term.

If $u>1$, the equation at $u-1$, projected to the two translation duals modulo $L_y,L_t$, gives $\ell\wedge x=0$. It follows that $x=\ell z$ over $B$. To see polynomial divisibility use the $V_1,T_{1,0}$ equation: $D_f$ divides $D_\alpha x(V_1)$, so divides $x(V_1)$. The other equations then give the asserted expression, since $D_f$ is a nonzero divisor. Lift $z$ polynomially and subtract a boundary on the two translation duals with pole $\gamma^{-u-1}$. At this $P$ it produces no term at $u+1$ because both translation duals are already present. Any difference modulo the two translation equations is again a translation boundary at $u$. All these primitives have one lower $P$ and can be taken in the required characters by homogeneity. If $P$ is the minimum four, divisibility by a derivative or a translation equation already forces the corresponding term to vanish.

Continuing downwards in $u$ leaves, at the largest $P$, just
$$
           (\partial_y)^*(\partial_t)^*\,\gamma^{-1}x.             \tag{5}
$$
The common simple poles in the four dual variables are implicit. The residual vector degree in (5) is $h=L-D+T+13$ by (2). Under (1) this is at least two.

## The next pole equation

Write $\mathfrak a_j$ for the degree-$j$ vector tests at $j\ge1$. They consist of the plane Hamiltonians homogeneous of degree $j+2$ in $z,R$ and the $T_{j,l}$ for $l\ge0$. Positive degrees form an ideal under the [vector brackets](../../curvature-coupling/fourth-order/pencils/BRACKETS.md#bracket-computation), with the two translations included in degree zero. The formulas with $V_1$ follow by the same radial projection; in particular $[V_1,T_{j,l}]$ uses the projection of $l z q^j y^{l-1}$. The constant plane translation $\partial_y$ is $V_0$ and $\partial_t=T_{0,0}$. Brackets with the removed torus connection use the horizontal convention.

In the next equation read the product of the two translation duals with any two positive-degree arguments $A,C$ of combined degree $h$, still at $P$ and $u=1$, modulo the two translation multipliers. The part of $d$ preserving $P$ on (5) contributes just $x([A,C])$, up to sign. Indeed a positive-degree vector can act on a commuting letter at this length only with $\gamma$, which kills the simple pole. Its bracket with a translation cannot produce a translation. In the term from $P-1$ only $\gamma\ell$ in (3) can remain. Thus for some $y$ on $\mathfrak a_{h-1}$ with coefficients in $B$,
$$
              x([A,C])=\ell(A)y(C)-\ell(C)y(A).                   \tag{6}
$$
Extend each form by zero on the other grades. This use of the next equation keeps the correction on the lower pole. Dropping that correction would impose the stronger condition $x([A,C])=0$ without justification.

We show (6) forces $x=0$. Work in the fraction field of $B$. If $h=2$ subtract a multiple of $\ell$ from $y$ to set $y(T_{1,0})=0$. If $h>2$ this already holds by degree. Take $A=T_{1,0}$.

* For $C=T_{h-1,l}$ the bracket is zero. Hence $y(C)=0$ by (4).
* For a Hamiltonian $C=z^pR^r$, $p+r=h+1$, $p\ge2$, the bracket is zero too. Indeed the projected exponent on the second index of $T$ would be $1-p<0$. Hence $y(C)=0$ also on these Hamiltonians.
* Take $C=H_{2,h-2}$ from the same list of zero values and use $A=T_{1,l+1}$. Their bracket is a nonzero multiple of $T_{h,l}$ for every $l\ge0$. For $h=2$ this follows from the $q=0$ formula for $H_{p,q}$ and the projection of $z q y^{l+1}$, where $q$ in the latter monomial is the radial polynomial. For $h>2$ expand the nonnegative powers of $R$ in the $H_{p,q}$ formula. All surviving radial projections have the same sign and the term with just one $z$ from the first summand is nonzero. Consequently $x$ vanishes on all $T_{h,l}$.
* Return to $A=T_{1,0}$ and the two remaining Hamiltonians with $p=0,1$. Their brackets land in the just eliminated $T$ space. Thus $y$ vanishes identically.

Finally the planar brackets in $[\mathfrak a_1,\mathfrak a_{h-1}]$ span all plane Hamiltonians in $\mathfrak a_h$. Indeed the bracket with $z^3$ gives all monomials of degree $h+2$ having $z$ exponent at least two, and the bracket with $R^3$ gives the others. This proves $x=0$ over the field and hence over the original domain.

The top term (5) therefore vanishes modulo translation boundaries. Since $\gamma$ kills its simple pole these boundaries remove it without introducing another term at this $P$. Descend in $P$ to prove vanishing for $d$. At fixed weights there are only finitely many lengths by the [letter bounds](mixed-four.md#the-letters-before-fixing-a-cubic). Subtracting full $\partial_0$ boundaries in increasing $L$ proves (1).

## Consequence for the three inputs

Consider the difference of two triples giving outputs in $\mathcal K=\ker\gamma^2$. Suppose this difference starts at $L>-2$. Write $\partial=\partial_0+\epsilon\partial_1+\epsilon^2\partial_2$. At $D=T+8$ apply (1) first at $T=7$, and then at $T=9$, subtracting full $\partial$ boundaries. The difference now has only a last coefficient $w$ at $T=11$ and still starts above $-2$. The output difference is unchanged since $\partial^2=0$ through the required orders. In fact the first two applications alone would work at lengths above $-4$.

Now $\gamma^2 w$ is $\partial_0$-closed in degree $T+12$ since the output belongs to $\mathcal K$. It starts at $L>0$. By (1) it equals $\partial_0 z$. Choose a cochain $z'$ with $\gamma^2 z'=z$ by increasing each inverse power by two. Then
$$
            w-\partial_0 z'\in\mathcal K,\qquad
            \partial_0(w-\partial_0z')=\partial_0 w .
$$
Thus the output difference is exact in $\mathcal K$ itself. This proves the determination through $L=-2$, before any cubic restriction. By (2) the retained lengths are exactly $1\le u+h\le4$. In particular no Hamiltonian above total degree five or $T_{j,l}$ above $j=3$ can enter the retained inputs. The projection of the actual remaining low-length data to [the noncube scalar group](mixed-noncube.md) still has to be evaluated.

The [replay](mixed-length.log) checks the rational bracket identities and the lengths of the count-three spaces after the two translations. For these checks $T\le11$ and $D\ge T+8$ give $E\le53$. The two translations and five minimal poles cost $-10+16=6$. A remaining Hamiltonian costs at least $4h-5$, and $T_{h,l}$ costs $6h+2l-5$. Hence $h\le13$ and at positive $h$ one has $l\le23$. The proof by (6) applies without these numerical cutoffs. Run `python3 -IB mixed-length.py | cmp - mixed-length.log`.
