# Exact reduction at an untested trivalent site

Write (P(y-a_i)=c[d\bar z_{y-a_i}\partial_{u_i}-4du_{y-a_i}\partial_{z_i}]|y-a_i|^{-1}), with the fixed (c=\sqrt\pi/4). For three distinct exterior endpoints \(a_i\), projection of the product of three incident propagators onto both anti-topological legs at \(y\) and integration over \(y\) is therefore a finite differential operator on
\[
\operatorname{FP}\int_{\mathbb R^3}\prod_i |y-a_i|^{-1}dy
=-4\pi\log(|a_1-a_2|+|a_2-a_3|+|a_3-a_1|)+\text{constant}.
\]
The finite part subtracts (4\pi\log R) from integration over a real radius-(R) ball. It exists by the (r^{-3}+O(r^{-4})) tail. Applying the Laplacian in any \(a_i\) gives (-4\pi/(r_{ij}r_{ik})), by the Coulomb identity in three dimensions. For (L=r_{ij}+r_{ik}+r_{jk}), (Delta_{a_i}\log L=1/(r_{ij}r_{ik})) since (\Delta L=2(r_{ij}+r_{ik})/(r_{ij}r_{ik})) and \(|\nabla L|^2=L(r_{ij}+r_{ik}-r_{jk})/(r_{ij}r_{ik})\). The bounded first derivatives of \(\log L\) near an isolated coincidence mean there is no extra delta. The difference is harmonic in each endpoint and bounded globally with that endpoint variable: dilating to keep an endpoint at unit radius shifts the finite part by (-4\pi\log R), while the two remaining centers can coalesce but the product of their two Coulomb singularities stays uniformly locally integrable (Cauchy–Schwarz). The perimeter has the same logarithmic growth. Hence the difference is constant in each argument. The additive normalization, in particular, is killed by the three external derivatives. The differentiated integrals converge absolutely for distinct endpoints: at each Coulomb center only one (r^{-2}) factor is singular; at infinity the product decays (r^{-6}).

For direct implementation let (A_i=\partial_{u_i}), (B_i=-4\partial_{z_i}), and (Phi_i=A_i d\bar z_i+B_i du_i). After extracting (d\bar z_y du_y), the resulting exterior one-form is (c^3(-4\pi)\) times
\[
\sum_{i=1}^3(-1)^i (A_j B_k-B_j A_k)\Phi_i\log L,
\]
where (j,k) are the two other indices in their inherited order. The sign comes from moving the negative exterior leg past the remaining site legs. The perpendicular-third derivative of (L) is zero for three distinct endpoints (each distance involves only two), so one can evaluate the star by the formula
\[
 D_iD_jD_k\log L
=2(D_iL)(D_jL)(D_kL)/L^3-[(D_iD_jL)(D_kL)+\text{two cyclic terms}]/L^2.
\]
The independent replay integrates the Schwinger simplex of three real derivative components and compares with the perimeter derivative.
