# Nonlinear scalar action on the mixed rank-three slice

Use $A=dz\wedge dR$ and the [adjoint coordinates](mixed-three.md). There is an explicit nonlinear extension of their Laurent action. Put
$$
 F=dz\wedge dR_P,\qquad R_P=q+zy+P(q,y),\qquad
 P=\sum_{\substack{j\ge0,\ r\ge2\\\mathrm{potential\ coefficients}}}
    h_{j,r}q^j y^r .
$$
The coefficient $h_{0,2}$ is half the transverse parameter $t$ of the rank-three frame. All formulas are formal in $P$. A bare even parameter is a polynomial $U$ divisible by $z^2$ in $(z,R)$. The exterior coordinate dual to $z^pR^s$ is $c_{p,s}$.

## A scalar lift

For each $U$ there is a unique rotation invariant divergence-free lift $V$ and a unique potential variation $\delta_U P$ of the displayed type such that
$$
 \mathcal L_V F=dz\wedge d(\delta_U P),\qquad
 Vz=H_R(z,R_P),\qquad
 VR_P=-H_z(z,R_P)+\delta_U P ,
$$
where
$$
 H=U+H_0(R)+zH_1(R),\qquad H_0(0)=0 .
$$
The Hamiltonian derivatives use independent variables $z,R$ before substitution. Indeed at $P=0$ the even lift is the one in the adjoint calculation. Solve successively in the coefficient degree of $P$. At each step the defect of the first equation is a rotation invariant closed two-form. Such a form involves just the differentials of $z,y,q$. The possible extra invariant component on the three $x$ variables is the contraction of their volume by $gE_x$. Closedness would force $3g+2qg_q=0$, so it is absent. Thus the defect wedges to zero with $A$. The odd adjoint calculation gives a unique variation and a correction to the vector, determined up to an even cycle. Averaging gives a rotation invariant correction.

For a solution of the first equation the functions $a=Vz$ and $b=VR_P-\delta_U P$ satisfy $da\wedge dR_P+dz\wedge db=0$. In coordinates $(z,R_P,y)$, with $q$ eliminated formally since $\partial_q R_P$ is a unit, this gives planar functions $a,b$ with $a_z+b_R=0$. Thus $a=H_R,b=-H_z$. The free even cycle at the given step changes precisely the terms of $H$ divisible by $z^2$. Prescribing these terms to be $U$ gives existence and uniqueness, since the rotationally invariant lift of each even cycle is unique. All steps can be performed at finite potential and Taylor degree.

Subtract the parameter vector field $\delta_U$ from the spatial lift $V$. The resulting combined field acts on $(z,R_P)$ by $(H_R,-H_z)$. The bracket of two such combined fields has divergence-free spatial part and again acts on $(z,R_P)$ by a planar Hamiltonian. The changes of the two Hamiltonians from differentiating their coefficients affect only powers $z^0,z^1$. Therefore the bare parameter of this bracket is
$$
 \left[(H_U)_R(H_{U'})_z-(H_U)_z(H_{U'})_R\right]_{z^{\ge2}},
$$
where the subscript retains just the indicated powers. This verifies closure by uniqueness of the lift. The differential on $h_{j,r}$ uses $-\delta_U$, and the differential on an exterior coordinate uses minus its bracket coefficient in each ordered exterior pair. All odd representatives wedge to zero.

## A single Laurent expression for every variation

Use the moment $L$ of the adjoint calculation,
$$
 L(z^i q^j y^r)
 =\frac{(3/2)_j\,r!}{(5/2)_{j+r}}
     z^{i-r-1}R^{j+r+3/2},
$$
and define
$$
 M(P)=\sum_{\substack{n\ge0\\\mathrm{potential\ degree}}}
      \frac{(-1)^n}{n!}\partial_R^n L(P^n).
$$
Its leading term is $M(0)=z^{-1}R^{3/2}$. Every other term has a power of $z$ at most $-3$ and a power of $R$ at least $5/2$. Terms with $n\ge2$ are essential. The coefficient at $z^{-r-1}R^{j+r+1/2}$ equals
$$
 -\frac32\frac{(3/2)_j\,r!}{(3/2)_{j+r}} h_{j,r}
$$
plus products involving only strictly smaller $y$ exponents. This gives an invertible triangular extraction of the $h_{j,r}$. In forming the action one must also keep the terms of $M$ whose powers do not correspond to any $j\ge0$.

For any planar polynomial $H$ write $V_H=H_R\partial_z-H_z\partial_R$. The lift is determined by
$$
 \boxed{\displaystyle
   \delta_U M=[V_H M]_{z^{<0}},\qquad
   [z^{-2}]V_H M=[z^{-1}]V_H M=0 .}
$$
Here $[z^i]$ denotes coefficient extraction. In particular the two compensating terms of $H$ are obtained directly by
$$
 H'_0=R^{-3/2}[z^{-2}]V_U M,\qquad
 (R\partial_R+3/2)H_1=R^{-1/2}[z^{-1}]V_U M .
$$
Indeed the compensators acting on $M-M(0)$ yield only powers at most $-3$. The operators determining $H_0,H_1$ are invertible with the specified condition on $H_0$. At fixed negative power of $z$ every expression uses only finitely many potential degrees.

To prove the formula, first work with a finite polynomial $P$ and small real coefficients at $z,R>0$. Let $Q$ be the solution $q$ of $R=q+zy+P(q,y)$ near $R-zy$ and let $Y$ be the nearby upper endpoint where $Q=0$. For a polynomial $W$ in the original coordinates put
$$
 L_P(W)=\frac32\int_0^Y Q^{1/2} Q_R W(z,Q,y)\,dy .
$$
The value at $P=0$ is $L(W)$. Differentiating the change of radial variable yields the variation
$$
 \delta L_P(W)=-\partial_R L_P(W\,\delta P)
$$
with $W$ held fixed in spatial coordinates. Indeed $\delta Q=-Q_R\delta P(Q,y)$, and the upper endpoint term vanishes. Differentiation once gives only an integrable inverse square root there. Repeating the identity gives the formal expansion $L_P(1)=M(P)$. Equivalently one can first rescale the interval by $Y$ to expose a fixed integrable square-root factor.

Integrate the divergence of $V$ in the coordinates $(z,R_P,y)$ with density $Q^{1/2}Q_R$. The upper flux vanishes. At $y=0$ one has $Q=R$, so the lower flux is $(3/2)R^{1/2}Vy(z,R,0)$, a polynomial in nonnegative powers of $z$ at each coefficient degree. Consequently
$$
 V_H M+\partial_R L_P(\delta_U P)
       =\tfrac32 R^{1/2}Vy(z,R,0).
$$
The variation identity and the negative powers of $M$ prove the boxed formula. This derivation uses real integrals only to verify the coefficients of the formal series.

## The transverse coordinate

For example set $a=h_{0,2}$. The terms in $M$ at powers $z^{-3},z^{-4},z^{-5}$ and their lowest $R$ powers include
$$
 -\tfrac45 a z^{-3}R^{5/2}
 -\tfrac{24}{35} h_{0,3} z^{-4}R^{7/2}
 +\tfrac{48}{35}a^2 z^{-5}R^{7/2}.
$$
For $U=z^3$ one obtains $H_1=(12/5)a R$ to first order in $R$. The resulting variation of $a$ is $24a^2/5$. For $U=z^2$ it is $-6h_{0,3}$. No other bare generator changes $a$. Indeed the $z^{-p-2}$ input for $U=z^p R^s$ has $R$ power at least $3/2+\lceil(p+1)/2\rceil$ and the action shifts that power by $s-1$. The compensating $H_0$ cannot contribute to $z^{-3}$, and the linear term of $H_1$ requires $p=3,s=0$. Therefore
$$
 D a=6 c_{2,0}h_{0,3}-\frac{24}{5}c_{3,0}a^2 .
$$
With $a$ the supported Laurent coordinate this simultaneously records the pole-raising and pole-lowering terms.

[Replay](mixed-moment.py) tests the moment variations against a separate spatial lift. For each generator write $V=a\partial_z+uE_x+c\partial_y$. At each degree in $P$ the equation for $VR_P$ fixes $2qu+zc$ using earlier orders. Substituting for $c$ in the divergence equation and solving downwards in the power of $y$ fixes $u$ over the localization at $z$. The replay checks cancellation of every negative power of $z$ in both components, zero spatial divergence and the potential equation. It uses rational arithmetic through potential degree four on two mixed polynomials.
