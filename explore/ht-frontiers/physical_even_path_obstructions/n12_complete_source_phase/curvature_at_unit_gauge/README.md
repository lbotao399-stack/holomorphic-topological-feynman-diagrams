# Strict concavity of the physical twelve-loop source branch at unit gauge

For the unique actual positive root at \(g_0=1\), the exact coefficient box gives
\[
  -5.349 < \frac{d^2\xi_*}{dg_0^2}(1) < -4.254.
\]
No new raw sample is used. Center the source with \(z=w+y\), \(w=\xi/2\), \(y=1/g_0\), and use the symmetric cube fluctuation \(X-1\) of variance \(1/12\). The directed Bernstein box for the unique root keeps the centered \(z\)-derivative strictly negative. Write \(\widetilde A(z,y)=\mathbb E P(z+y(X-1))\). Then
\[
z_y=-\widetilde A_y/\widetilde A_z,\qquad
z_{yy}=-(\widetilde A_{yy}+2\widetilde A_{zy}z_y+\widetilde A_{zz}z_y^2)/\widetilde A_z.
\]
Since \(\xi_*=2(z-y)\), at \(g_0=1\) its second gauge derivative is \(2[z_{yy}+2(z_y-1)]\). The centered calculation resolves the sign that an uncentered product of coarse intervals leaves ambiguous. This is a curvature result at the single physical gauge, not a concavity claim over the whole branch.

Run the exact `replay.py` from a fresh working directory with the released `../receipts/coefficient_box.json` as its coefficient input (give its actual path). The SHA-pinned replay reproduces the included rational receipt byte for byte.
