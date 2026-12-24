# Collision-tube integral and finite local subtraction for the true mixed K5 elliptic factor

The canonical physical mixed \(K_5\) positive variable kernel uses
\[
 L=h_{xy}+h_{xu}+h_{yu},\qquad
 J=J(e^{-2h_{yu}},e^{-L}).
\]
Keep the center \(x\) fixed and integrate the two spare positions \(y,u\) in their hyperbolic disks of radius \(\delta\) around \(x\), \(0<\delta\le1/8\). This includes the full four real relative dimensions: no angular or shape slice is selected. Let \(r=h_{xy},s=h_{xu}\) and \(t=r+s\). By the triangle inequality \(t\le L\le 2t\le4\delta\).

The independently proved angular collision inequality is
\[
 \left|1-J-\tfrac12(b-a/2)\log(1/b)\right|\le\tfrac52 b,\qquad
 a=1-e^{-2h_{yu}},\quad b=1-e^{-L}.
\]
On \(L\le1/2\), one has \(3L/4\le b\le L\) and
\(|b-a/2-t|\le L^2/2+h_{yu}^2\le(3/4)L^2\).
Since \(L\log(1/L)\le1/2\) and \(\log(4/3)\le1/3\), this gives
\[
 |1-J-\tfrac12 t\log(1/L)|\le 3L .
\]
Replace \(\log(1/L)\) by \(\log(1/\delta)\) in that subtraction. If \(w=t/\delta\), then \(L/\delta\in[w,2w]\) with \(0\le w\le2\); the elementary inequalities \(w\log(1/w)\le1/e\) for \(w\le1\) and \(w\log4\le2\log4\) when \(L/\delta\ge1\) give
\[
 |1-J-\tfrac12(r+s)\log(1/\delta)|
 \le (12+\log4)\delta .
\]
This is a uniform local finite subtraction across the entire relative tube, including its angular degenerations. The sign \(1-J\ge0\) is exact from the geometric condition \(a\le2b\).

For hyperbolic area put
\[
 A_\delta=2\pi(\cosh\delta-1),\qquad
 B_\delta=2\pi(\delta\cosh\delta-\sinh\delta).
\]
These are the disk area and its exact first radial moment. The entire relative integral therefore satisfies
\[
 \left|\int_{r,s\le\delta}(1-J)\,dA_y dA_u
          -A_\delta B_\delta\log(1/\delta)\right|
 \le(12+\log4)\delta A_\delta^2 .
\]
In particular, its sharp leading term is
\((2\pi^2/3)\delta^5\log(1/\delta)\), with remainder \(O(\delta^5)\).
The four-dimensional volume itself scales as \(\pi^2\delta^4\), while the angular cusp defect contributes its extra distance and logarithm. Neither the original \(J\) nor this defect requires a UV-divergent counterterm in these relative coordinates. The displayed subtract-and-add term is finite and may be useful solely to improve a local quadrature or make a leading asymptotic explicit.

### Including the globally integrated center of the canonical positive physical weight

Write the variable physical integrand as \(128\sqrt\pi\,W(x,y,u)J\), where the original positive site profiles have exponents \((3/2,1/2,1)\), \((3/2,1,1)\), \((1/2,2,1)\) for \(x,y,u\) over the fixed three ideal anchors, and \(W\) also includes \(e^{-h_{xy}-h_{xu}-h_{yu}/2}\). Let \(W_0(x)=W(x,x,x)\). Each anchor Busemann logarithm is 1-Lipschitz. The sums of exponents at \(y,u\) are both \(7/2\), while the exact distance exponents contribute total logarithmic variation at most \(r+s+h_{yu}/2\le 3\delta\). Consequently
\[
 e^{-10\delta}W_0(x)\le W(x,y,u)\le e^{10\delta}W_0(x)
\]
uniformly in the center, without excluding anchor neighborhoods.

The center integral \(I_0=\int W_0(x)dA_x\) is positive and finite. To see the global tail directly, the product profile has opposite/third anchor exponents \((7/2,7/2,3)\), sum \(10\). In standard hyperbolic polar coordinates about any fixed interior point, an individual Poisson factor is at most a constant times \(e^\rho\) and at most a constant times \(e^{-\rho}\) for angular directions bounded away from its own ideal anchor. Choose three disjoint fixed angular neighborhoods of the distinct anchors. At most one factor can use the first upper there, giving decay at least \(e^{-(10-2(7/2))\rho}=e^{-3\rho}\); the area grows as \(e^\rho\). Directions outside all three sectors decay faster. This proves integrability, while compact center subsets are smooth.

Because \(1-J\ge0\), the full centered weighted tube moment \(\int_{r,s\le\delta} W(1-J)dA_xdA_ydA_u\) is enclosed between \(e^{\pm10\delta}\) times \(I_0\) times its unweighted relative moment at any center. Thus the difference between the unit-angular replacement and the true elliptic factor on this genuine full positive physical tube is
\[
 128\sqrt\pi\,I_0(2\pi^2/3)\delta^5\log(1/\delta)+O(\delta^5)
\]
with explicit error obtainable from the displayed inequalities. This integrates the exact leading local cusp over the full center as well as the four relative directions. The result does not change the independently certified complete period enclosure; it does not control the physical complement of the tube.

