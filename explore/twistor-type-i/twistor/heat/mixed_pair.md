# A cycle with one closed path and one open path

Use the regular open and closed fields of the [heat construction](README.md)
and the [leading gauge, disk and sphere vertices](../auxiliary/generating.md#inventory-and-intrinsic-leading-vertices).
A cycle using both species first occurs at topology degree one.
We give its independent-interval limit, the local limit of its
signed heat marks and a regular local primitive for the two-site
part. The latter is already nonzero on gauge inputs with zero
scalar field. The calculations refer to ordered unshifted
traces with coupling, colour and graph divisors stripped.
They isolate one contribution to the next local equation.

## The switches

In the degree count of the [degree-zero solution](closed_ward.md#regularity-and-transport)
a mixed cycle needs a loop after shrinking open components.
At degree one this forces a single open component, an open tree,
and exactly one cycle. Inside the cycle the closed part is one
path between two disks. The other path is open. Indeed the closed
edges after shrinking the open component form a single cycle
through the contracted point with trees attached. A closed loop
away from this point has no mixed cycle. Each interior closed
vertex of the path is a sphere, each interior open vertex a
gauge cubic or a disk. At either switch a disk has one remaining
open flag. A branch there can be evaluated as a tree.

Let $X$ be the regular open input at a switch, and set
$$
 G=(1-\lambda F^2\phi)^{-1},\qquad P=F\sqrt G,\qquad X_*=PX.
$$
The holomorphic part of the switch multiplier is
$$
                            P\,\partial X_* .                         \tag{1}
$$
It takes values in $\Omega^1\otimes\mathcal O(2)$. Indeed the
closed flag $\eta$ on that cycle is $\partial$-closed, on an
ordinary line as well as on the heat mark. In physical open
variables $A=FX$, $B=FY$ the disk is the pairing with
$G(A\partial B-B\partial A)/2$ in polarized holomorphic
coefficient notation. Move the derivative off $B$ by parts.
This gives $-B\sqrt G\,\partial(\sqrt G A)$, hence minus (1)
for the ordered switch with $X$ first. The two minus signs
cancel in the pair. This computation holds on smooth cutoffs
before taking any limits. The coefficient version extends to
all exterior degrees by keeping the graded label order.

For arbitrary such multipliers $X',Y'$ write $M_{X'}$ for
multiplication from the regular open bundle to one-forms and
$N_{Y'}$ for the map from two-forms to the regular open bundle
by wedging $Y'$ on the left. Indeed $K\otimes\mathcal O(2)=
\mathcal O(-2)$. Both maps multiply on the left in the
antiholomorphic factors, kept separate from the holomorphic
ones. Suppress a fixed colour pairing. For the rest of this
calculation write $X,Y$ for the **multipliers**, and $P_o,P_c$
for the open and closed homotopy kernels, including the
holomorphic derivative in $P_c$. Define
$$
       W(X,Y)=\operatorname{Str}(M_X P_o N_Y P_c).                    \tag{2}
$$
The supertrace uses even minus odd antiholomorphic degree on
one-forms. Take both external antiholomorphic degrees one.
The splits $(0,2)$ and $(2,0)$ vanish by the radial contractions
below.

## Two independent heat intervals

Take the moving frames $g,gR$ with overlap $c=\sqrt x$ and
$s=\sqrt{1-x}$ as in the [open radial kernel](radial.md).
Write $y=s^2$. Use the two open channels $Q_0,Q_1$ of the
[open edge](edges_uv.md) and the three closed channels
$B_A,B_B,B_C$ of the [closed pair](closed_pair.md#the-three-closed-radial-channels).
Each uses its own species' prescribed interval. Denote the
holomorphic covector selected by the first antiholomorphic
direction at either point by a subscript $\bar1$. Use the
holomorphic unit covector $e_1$ of the moving frame. In these
notations the ordered trace density prior to integration over
the two points is
$$
 s^3\det(e_1,X_{\bar1}(g),Y_{\bar1}(gR))
 \left[-2 B_A Q_1+\tfrac12(B_B+3 B_C)Q_0\right].                       \tag{3}
$$

To prove this, the closed line from $g$ to $gR$ has factor
$-s^2(e_1\wedge)\iota_1$ and the open line back has factor
$-s\iota_1$. The first exterior direction must be supplied
at both insertions. With $q=0,2$ transverse exterior factors
the sign is $(-1)^{q+1}$ and each holomorphic wedge gives
$\det(Y_{\bar1},e_1,X_{\bar1})$. With one transverse exterior
factor, take the trace on the two-dimensional transverse
exterior space. The trace-channel map on the tensor product
has partial trace $I/2$ since its rank is one and it is
unitarily equivariant. The other map has partial trace $3I/2$.
The sign is now positive. This proves (3).

The bracket in (3) is bounded by $C y^{-5}$ uniformly for
independent intervals. Indeed it is
$$
 (B_B+3 B_C-4B_A)Q_0/2 +2 B_A(Q_0-Q_1),
$$
and the two estimates follow separately from the edge and
closed pair bounds. At fixed first point the spherical mean
of the determinant gains $s^3$ near zero. In affine coordinates
$[1:u]$ centred at that point put $r=|u|$, so $s=cr$.
The transverse tangent at the moving point scales by $1/c$,
its radial tangent by $1/c^2$, and the $\mathcal O(2)$ factor
by $c^2$. Thus the determinant equals
$$
 c^{-1}\epsilon^{iab}
 \frac{\bar u_i\bar u_j\bar u_k}{r^3}
 X_{a\bar j}(0)Y_{b\bar k}(u),                                      \tag{4}
$$
where $\epsilon^{123}=1$ and repeated indices are summed from
one to three. The possible transverse additions in the radial
covector do not enter the determinant. The central rotation
of $u$ kills all Taylor orders below three. Including the
overlap density $3y^2\,dx$ gives a bounded integrand in $x$
after this angular integration. Away from coincidence use the
smooth kernel bounds. Dominated convergence therefore applies
on smoothly converging inputs as the two intervals vary,
and a collapsing interval gives zero.

## Exact Ward value

On full intervals use $Q_0=(1+x)/(6y^3)$,
$Q_1=c/(3y^3)$, $B_A=c/y^4$, $B_B=1/y^4$ and
$B_C=(1-2y/3)/y^4$. The bracket in (3) becomes
$$
     \frac{(1+x)^2-4x}{6y^7}=\frac{1}{6y^5}.
$$
In particular the full trace $W_*$ is symmetric on degree-one
inputs by reversing the frame direction and exchanging the
two covectors. With $d\nu=\omega^3/\pi^3$ the probability
measure, the inner integral for $W_*(X,\bar D f)$ at the
first point is
$$
 \frac1{\pi^3}\int_{\mathbb C^3}
       \epsilon^{iab}\frac{\bar u_i\bar u_j\bar u_k}{r^{10}}\,
       X_{a\bar j}(0)\,\partial_{\bar k} f_b(u)\,d^6u .                 \tag{5}
$$
Here $\bar D$ is the Dolbeault differential of the multiplier
bundle. The integral uses radial exclusion at zero. The powers
in (5) follow from $d\nu=6c^8d^6u/\pi^3$ and (4).

The summed divergence in $\bar u_k$ away from zero vanishes
by $3+2-5=0$. A smooth covector with twist $\mathcal O(2)$
has affine components bounded by $C(1+r^2)$ by the metric
norm, so the boundary at infinity gives zero. At a small
sphere the inner normal contributes $-u_k/(2r)$. Only the
pure holomorphic term of order two survives by angular
integration. The sphere area is $\pi^3$ at radius one and
the fourth angular moment has the two pairings divided by
$3\cdot4$. Including the Taylor factorial yields
$-\epsilon^{iab} X_{a\bar j}\partial_j\partial_i f_b/24$
at the centre.

For the invariant version let $\nabla$ be the metric connection,
including the line bundle twist. Put
$$
 H^a_l(f)=\nabla_l(\epsilon^{iab}\nabla_i f_b),
$$
where contraction with the alternating tensor sends a two-form
with twist $\mathcal O(2)$ to a vector with twist
$\mathcal O(-2)$. Equivalently this is the determinant
identification $K\otimes\mathcal O(2)=\mathcal O(-2)$.
All the pure holomorphic connection jets vanish at the
unitary centre. Consequently
$$
 \boxed{\displaystyle W_*(X,\bar D f)=
 -\frac1{24}\int g^{l\bar j} X_{a\bar j}\,H_l^a(f)\,d\nu .}             \tag{6}
$$

## The signed heat marks

For clarity take $X$ of antiholomorphic degree one and $f$
of degree zero. Use the open heat operator $H_t^o$ and the
closed heat pair $K_t^c=\partial H_t^c$. On the common
interval $[a,b]$ define
$$
 M(t;a,b)=\operatorname{Str}
  (M_X P_o N_f K_t^c-M_X H_t^o N_f P_c).
$$
For $0<a<b$ the supertrace of the commutator of $\bar D$
with $M_X P_o N_f P_c$ vanishes. The term differentiating
$X$ has the zero exterior split. The signs on the terms
differentiating the open line, $f$ and the closed line are
respectively $-,+,+$. Thus
$$
 W_{a,b}(X,\bar D f)= M(b;a,b)-M(a;a,b).
$$
Take $b=\infty$ first and then subtract the smooth tail
$[L,\infty]$ on the ordinary edge in the lower mark.
Its contribution tends to zero with $a$. For an open mark
the closed ordinary edge vanishes at coincidence. For a
closed mark $\partial$ acts on the smooth test including
the open tail. That tail and its **holomorphic** derivatives
vanish at coincidence by the affine factor
$\iota_{\bar w-\bar z}$. A fixed smooth upper mark admits
the distributional limit on the other edge. It follows that
$$
 M(L;0,L)=W_{0,L}(X,\bar D f)-W_*(X,\bar D f)
                 \longrightarrow -W_*(X,\bar D f).
$$
The other ordering follows by the same commutator with
the two slot degrees interchanged, using symmetry of (3)
under frame reversal. This is a signed sum with a prescribed
order. No equality of the two individual marks is required.

## A regular primitive

Here and below use exterior order for the factors $dz_l$
and the fixed forms. In an affine chart put
$p=\partial\log(1+|z|^2)$, $p_0=\partial\log Z_0$ with
$Z_0$ in the affine homogeneous frame, and
$\Theta_0=i(p_0-p)\wedge\omega/2$. These are the same
connections as in the [sphere primitive](closed_pair.md#a-joint-local-primitive).
The two derivatives in (6) have the expansion
$$
 H_l^a(f)=\epsilon^{iab}
  (\partial_l\partial_i f_b+p_l\partial_i f_b-2p_i\partial_l f_b)
        -\delta_l^a p_d\epsilon^{idb}\partial_i f_b.                  \tag{7}
$$
In fact the first contracted derivative is
$\epsilon^{iab}(\partial_i f_b-2p_i f_b)$. Its vector derivative
adds $p_l$ times that vector and subtracts the identity
tensor times the contraction with $p$. Using
$\partial_l p_i=-p_l p_i$ cancels all quadratic terms.
In particular $\sum_l\partial H_l^a/\partial p_l=0$
since the three contributions give $3-2-1=0$.
Set $H^\circ=(2H+H|_{p=p_0})/3$ after this expansion.

Put $\kappa=i/(16\pi^3)$ and define for exterior degrees
summing to one
$$
 T(X,Y)=\kappa\int X_a\wedge dz_l\wedge\omega^2\wedge H_l^a(Y).
$$
This is symmetric by two holomorphic integrations by parts,
since the alternating tensor changes sign with the holomorphic
slots, and the exterior one-form changes sign on moving
through $dz_l$. The connections preserve the determinant
identification and the metric, and their holomorphic derivatives
commute in antisymmetric order. By the
[unitary volume conversion](ward_pair.md#the-exact-local-ward-value)
$T(X,f)$ equals (6) for $X$ of degree one.

For degrees $r,2-r$ take
$$
 \begin{aligned}
 S(X,Y)&=\kappa\int X_a\wedge dz_l\wedge\Theta_0\wedge H_l^{a,\circ}(Y),\\
 J(X,Y)&=\frac{(-1)^r}{2}
   \left(S(X,Y)+(-1)^{(r-1)(1-r)} S(Y,X)\right).
 \end{aligned}
$$
The tensor formula (7) remains valid at $p_0$ by the affine
connection law and polynomial dependence, exactly as in
the sphere primitive. The contraction identity just proved,
together with $\bar\partial\Theta_0=\omega^2$, gives
$$
 \sum_l\bar\partial(\Theta_0 H_l^{a,\circ}(v))\wedge dz_l
       =\sum_l\omega^2 H_l^a(v)\wedge dz_l
$$
for a holomorphic germ $v$. Indeed contract
$\sum_l\omega^2\wedge\bar\partial H_l^a(v)\wedge dz_l=0$
by the odd derivation replacing $\bar\partial p_i$ by
$p_i-(p_0)_i$. This gives the factor two from $\omega^2$
and the linear part of $H$ from (7). The resulting identity
is $2\Theta_0\wedge\bar\partial H+\omega^2(H-H|_{p=p_0})=0$
with the final $dz_l$ and summation understood.
Now integrate the exterior product rule to get
$$
 S(\bar D f,Y)+S(f,\bar D Y)=T(f,Y),\qquad
 S(Y,\bar D f)-S(\bar D Y,f)=T(Y,f).
$$
Thus $J(\bar D f,Y)-J(f,\bar D Y)=-T(f,Y)$.
In particular $W_*+J$ is free Dolbeault closed with the
shifted signs.

Regularity deserves a separate check here since each input
in (1) carries only **one** guaranteed zero on $Z_0=0$.
Write the two multipliers as $Z_0 X_1,Z_0 Y_1$ with smooth
coefficients. One pole is always absorbed. A second pole can
only arise from the product of the singular parts of
$\Theta_0$ and $H|_{p=p_0}$. In the numerator modulo $Z_0$
replace the derivative on $Y$ by the normal $dZ_0$ times
$Y_1$. The first two terms linear in $p_0$ in (7) then have
$dZ_0$ in position $l$, hence wedge to zero against
$dZ_0$ in $\Theta_0$. The last has two identical normal
arguments in the alternating tensor. All remaining terms
are divisible by $Z_0$ by the product rule, also where
$Z_1$ vanishes. This argument applies to the forms being
differentiated in the integration by parts as well.
All equalities thus extend smoothly over both divisors.
The formula treats the Dolbeault part at arbitrary scalar
multiplicity. Scalar substitution into (1) and mixed terms
with more insertions belong to the other arities of the
degree-one equation.

## A nonzero test on the physical inputs

Take scalar field zero, work near a unitary centre and write
$F=(1+z^1)(1-z^1+2z^2)/\sqrt{12}$. The two homogeneous
linear factors normalized by $\sqrt2,\sqrt6$ are orthonormal
and can be completed to a unitary frame. The point avoids
both divisors. Take $f=F\partial A$ with $A=z^3$ (the third
coordinate) near the centre and $X=F\partial B$ with $B$
an arbitrary antiholomorphic one-form supported there. These
are genuine switches since $A/F,B/F$ can be extended smoothly
after a cutoff. In (6) move the derivative off $B$. At the
centre the inverse metric and measure have zero first derivatives
and $\partial_a H_l^a=0$ there by (7). The coefficient of
$B_{\bar1}$ relative to $d\nu$ is therefore
$$
 \frac1{24}\epsilon^{ia3}(\partial_a F)
                    (\partial_1\partial_i F)
      =\frac1{24}\frac{2(-2)}{12}=-\frac1{72}.
$$
The coefficient in the marked sum has the opposite sign.
This test proves nonvanishing without assigning any
counterterm to the total degree-one equation.

## Longer cycles

For completeness take $m\ge3$ sites on the same cycle, always
with precisely two switches. Their unmarked contributions
extend continuously to independently varying heat intervals
in $[0,\infty]$ and vanish when any interval collapses. The
marks on $[0,L]$ have local limits as $L$ decreases to zero,
zero above four sites. The estimates include nonempty smooth
trees as at [degree zero](closed_uv.md).

Here are details addressing the change of bundles. Put the
holomorphic derivative at the output of each closed edge,
as in [the sphere calculation](closed_uv.md#moving-the-holomorphic-derivative).
At a sphere this gives $\iota_U\partial$ on a holomorphic
one-form. At a switch with incoming closed edge the operation is
$N_Y\partial$ on the same bundle. At the other switch it is
$M_X$ on the open line. All of these act by exterior multiplication
in the antiholomorphic factor, with holomorphic derivatives on
coefficients only. Interior open vertices have the same
property by the [open calculation](polygons_uv.md#reduction-to-ordered-loops).
All line kernels now have the same bundle type at both
ends of each individual edge before those derivatives. Thus
in fixed affine components the rotation phase before taking
$d$ holomorphic derivatives on kernels is $-m$ for ordinary
lines and $1-m$ with a heat mark. Each derivative lowers it
by one. Smooth input coefficients, including the switch
multipliers, are Taylor expanded only after this separation.

On a shell of radius $r$ with one base point fixed, average
over this rotation. The test gains $m+d$ powers for the
unmarked graph. Transfer derivatives towards a longest
edge by the [two-arm integration by parts](polygons_uv.md#proper-subclusters-and-the-summable-estimate).
The remaining edges form a path, with integrable factors
of inverse fifth power of distance. For a triangle the
product of the three flat line terms vanishes before transfer,
as their antiholomorphic contractions have dependent directions,
even after pure holomorphic differentiation. The remainders
gain two powers uniformly under the required derivatives on
both kinds of edges. The bound on each shell is therefore
$C r^{2m-6+2\mathbf1_{m=3}}$ and summing gives continuity,
also for a collapsing interval.

For a mark at time $L$ scale by $\epsilon=\sqrt L$, and
transfer towards the mark. The ordinary path has $m-1$
edges. The gain on the test is $m-1+d$, giving the bound
$C\epsilon^{2m-8}$. The flat triangle vanishes by supertrace
with only two contractions. The first correction is quadratic
in $\epsilon$ in centred unitary frames. The dominated
Taylor expansion in the [closed estimate](closed_uv.md#extension-across-coincidences)
applies unchanged, since each edge has one of its two stated
parametrices and all inserts are smooth in those frames.
Thus the triangle uses relative order two in the lines
and holomorphic Taylor order $2+d$ on the coefficient.
At four sites use the flat lines and order $3+d$.
This is a finite prescription including derivatives on the
switch coupled to the closed edge. It does not identify the
result with the entire degree-one obstruction. The other
topologies and their relative signs must also be included.

The [script](mixed_pair.py) verifies (3) on all exterior degree
splits and holomorphic basis pairs, the symmetrized angular
moment, (7), the double-pole cancellation and the physical
test. The [receipt](mixed_pair.json) can be checked by

~~~sh
python3 -B mixed_pair.py | cmp - mixed_pair.json
~~~
