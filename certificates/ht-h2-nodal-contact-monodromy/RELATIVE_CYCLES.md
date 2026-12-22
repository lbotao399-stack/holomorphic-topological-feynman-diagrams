# Relative-cycle monodromy fingerprint near the H2 node

Fix E=1/2, and work only with the auxiliary elliptic curves carrying the two signed local vertical-contact differentials. This is not an identification of physical Gaussian cycles. Near A=1 the endpoint lifts on the two positive real t intervals remain analytic and distinct; none is in a small nodal disk about t=i.

The branch-compatible side isomorphism (t,y)_e -> (-1/t,-y/t²)_(-e) exists in this family. Transfer the negative-side marked arc to the plus-side curve and use the sign reversal of its differential. With L=sqrt(2)-1 and R=1/L, let gamma_+ be the lifted arc L -> 1 on the plus-side curve, and gamma_- the lifted arc 1 -> R on the minus-side curve. The signed relative class on one curve is
```
Gamma = gamma_+ - iota^(-1) gamma_-.
```
It has the explicit endpoint divisor
```
P_+(1)-P_+(L)-iota^(-1)P_-(R)+iota^(-1)P_-(1),
```
at four distinct base points 1,L,-L,-1. Here each P is the marked transported lift, not another branch chosen by the base coordinate alone. Its two arcs lie over [L,1] and [-1,-L] and therefore avoid the small nodal disk. The auxiliary vanishing cycle delta is closed and supported over a small disk about t=i containing the two colliding roots. The auxiliary dual cycle beta is likewise closed, but crosses the neck and can be oriented to have unit intersection with delta. Thus neither is the specified relative integration chain, even though one could add a closed cycle without changing the endpoint divisor of a relative chain.

A positive circuit in A around one acts on the compact surface by one Dehn twist supported in the nodal annulus, and the endpoint labels outside it return to themselves. For any relative path class gamma with fixed endpoint labels outside that annulus, the usual crossing-arc argument for a Dehn twist gives
```
T(gamma)-gamma = I(gamma,delta) delta
```
in relative homology, with orientation chosen so I(beta,delta)=1. Namely each oriented crossing arc of the annulus is carried once around its core, with sign given by its crossing, while arcs outside the annulus are unchanged. If one works on the punctured curve avoiding all moving poles, the projected identity can differ by pole meridians; those evaluate to zero for the actual second-kind differential at the separated nonzero deformation. Thus the period change is exactly I(gamma,delta) times the vanishing-cycle period. This latter period is nonzero for sufficiently small nonzero deformation by the exact nodal residue limit.

In this sense there are auxiliary contour classes that necessarily mix under continuation: a class with nonzero intersection gains a nonzero closed-cycle period. For the actual marked Gamma the intersection is zero and no such monodromy occurs, consistently with its independently established holomorphy through A=1. Endpoint data alone do not select Gamma: Gamma+n beta has the same endpoint divisor but different monodromy, while addition of multiples of delta is invisible to this monodromy test even though it changes its period. Thus absence of additive monodromy is a constraint on contour identification, not a uniqueness theorem.

In particular the nonzero nodal fingerprint rules out replacing Gamma by a same-differential class of nonzero nodal intersection plus single-valued correction on the punctured parameter disc. It does not show that any physical contour has nonzero intersection, that actual physical contours mix, or that unrelated branch and regulator prescriptions could not contribute their own jumps. This is a relative-homology statement only.
