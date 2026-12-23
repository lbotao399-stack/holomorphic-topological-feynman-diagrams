# The degree-five transgression on the regular frame

On the [absolute regular frame](frame.md) the remaining degree-five transgression splits. More precisely, after the two even substitutions the differential on the scalar coefficients is $D_\sigma$. The complex is isomorphic to the tensor product of this scalar complex with an exterior algebra on **three closed generators**, of degrees $5,7,9$. The simultaneous kernel of the [ordinary frame coefficients](../../frame-insertion.md#projection-to-a-group-degree) $\Delta_5,\Delta_7,\Delta_9$ on its cohomology is precisely the scalar summand.

## A polynomial primitive

Use the [scalar coordinates](pairs.md) $x=A_{0,0}$, $y=D_{0,0}$, $c=D_{1,0}$, $v=D_{0,1}$, $f=Y_{0,1}$ and $l=Y_{1,1}$. Work **before** the Laurent quotient, retaining regular powers of $f$. The connection $\theta=-A_{1,0}/2$ has horizontal curvature
$$
 -2\Omega_0=-2xA_{2,0}+f A_{1,1}y+l A_{0,1}y+f A_{0,1}c .
$$
This follows by projecting the [bracket](../../odd/regular.md#the-scalar-differential) onto $A_{1,0}$. Exterior multiplication gives
$$
 (-2\Omega_0)^3=-12 f^2 x A_{0,1}A_{1,1}A_{2,0} y c,\qquad
 \Omega_0^4=0 .
$$
The following identity uses the cochain minus sign of that bracket:
$$
\begin{aligned}
 D_0\big(&-4 f l\,x A_{0,1} A_{1,1}y c
       +12 f^2 x A_{0,1} A_{3,0} y v
       +6 f^3 A_{0,1} A_{1,1} y v c\big)
       =(-2\Omega_0)^3 .                                      \tag{1}
\end{aligned}
$$
For the commuting coefficients use $D_0f=-xl-2yY_{0,2}-3vf^2/2$ and
$$
 D_0 l=-2xY_{2,1}-2yY_{1,2}-2cY_{0,2}-3fA_{2,0}
            -\tfrac32 f^2D_{1,1}-3fl v .
$$
The [rational expansion](cube.py) generates all exterior brackets in (1), including the terms involving $Y_{i,1}$, and checks the identity by ordered exterior products. Run `python3 -IB cube.py | cmp - cube.log` for the [coefficients](cube.log).

## Exactness after the curvature substitution

The [substituted parameter](frame.md#the-two-even-substitutions) $\sigma$ is divisible by $\Omega_0^2$. Thus $\sigma^2=0$ and $\Omega_\sigma^3=\Omega_0^3$. Equation (1) also holds with $D_\sigma$ on the left.

Indeed the change of differential raises exterior count by at least three. Acting on the primitive in (1) it produces only regular words at weights $S=P=0$, excess $-6$ and exterior count $n\ge8$. Use the index sums $V,W_0,m$, number of commuting letters $L$ and number of $D$ letters $b$ of [the weight calculation](pairs.md#weight-bounds-and-filtrations). With no support shift on these multipliers,
$$
 2V=3n-2b-6,\qquad V+W_0=n,\qquad 4(m-L)=n-6 .
$$
In particular $n\ge10$. Since $L\le W_0$ and first indices are nonnegative,
$$
 \sum_{\text{exterior letters }(i,j)}
       (i+2j-\mathbf 1_D)
 \ \le\ V+2m-b
 \ \le\ V+(n-6)/2+2W_0-b=n .
$$
Here $\mathbf 1_D$ is one for a $D$ letter and zero for an $A$ letter. Omitting $A_{1,0}$, the ten smallest distinct-letter costs are
$$
           -1,0,0,1,1,2,2,2,2,3 .
$$
Their sum $12$ exceeds $10$, and each later cost is at least three. No such word occurs.

Consequently the corrected generator
$$
 e'_5+\frac18\big(-4 f l\,x A_{0,1} A_{1,1}y c
       +12 f^2 x A_{0,1} A_{3,0} y v
       +6 f^3 A_{0,1} A_{1,1} y v c\big)                          \tag{2}
$$
is closed, since $D e'_5=\Omega_\sigma^3$. The change of variable is triangular with inverse given by subtraction. All three correction terms are regular and divisible by $f$. They preserve the Laurent quotient and decrease the scalar pole when nonzero there. This construction also applies to the [rotation-pole presentation](radial.md#eliminating-the-first-transgression) **after** restriction to the $e_3\kappa$ subcomplex, where multiplication by $s$ acts as $\sigma$. It makes no substitution on the unreduced relative quotient.

## Detection by group insertions

Use the transgressions from the flat frame connection to the jet connection in [the joint comparison](radial.md#comparing-the-two-frame-complexes). Under left multiplication of a frame $g$ by a new frame $g'$, the jet connection stays fixed, whereas the flat connection changes by
$$
           g^{-1}dg\ \longmapsto\
           g^{-1}dg+g^{-1}\big((g')^{-1}dg'\big)g .
$$
The triangle identity for two flat connections and the jet connection therefore changes each uncorrected trace transgression, modulo an exact form, by the ordinary pure-gauge transgression on the new group alone. Indeed the segment between the flat endpoints is the gauge transform by $g$ of the segment from zero to $(g')^{-1}dg'$. The integral over the two-simplex giving the exact difference is basic for the joint right action because all three connections transform as connections for this action. These are identities of multipliers and hold on the supported module. For cochains with several transgression factors one can use the same identities simultaneously: for a difference $D b$ between two choices replace the first by its sum with $D(t b)$ on the de Rham interval. This preserves each prescribed differential and gives a chain homotopy on evaluation at the two ends. The pure-gauge terms represent nonzero multiples of the primitive group classes in degrees $3,5,7,9$.

For group degrees $5,7,9$ the factor $e_3$ is unchanged. These projections thus commute with passage to $e_3\kappa$ and give zero on the scalar coefficients. Equivalently apply the transgression comparison before the two substitutions on the absolute model. The correction in (2) has no group variables. Since $e'_5=(3u e_3-e_5)/30$, the degree-five projection of (2) is $-1/30$ times the nonzero primitive coefficient of $e_5$. The changes defining $e'_7,e'_9$ only use generators of smaller degree with curvature polynomials. Hence $\Delta_9$ first detects exactly the terms containing $e'_9$, then $\Delta_7$ detects terms containing $e'_7$ in its kernel, then $\Delta_5$ detects the terms containing (2) in the joint kernel. In these degrees no product of distinct smaller primitive group classes has the indicated degree. The projection on products is therefore the graded derivation, with the sign from moving the group form to the chosen side. This proves the scalar detection statement.

The splitting concerns the absolute frame of the undeformed differential. To test the actual obstruction by a lower insertion one still has to use the [coupled equations](../../frame-insertion.md) or the [relative quotient](physical.md).
