# Upper crossing at fixed counts seven and eight

For the same shared direct36 triangular monomial error box of radius 10^-9 (hence the established common physical exterior/source radius 10^-1089), both fixed counts r in {7,8} have a unique transverse physical upper-positive-source crossing against any integer s>=400 in the common gauge domain g in (.2,.5). The gauge and common raw source strictly decrease in s; adjacent gauge gaps exceed 3/[14000 s(s+1)].

The new endpoint replay verifies P_r(.01)>0, G_r(.01,y)>0 for y in [2,3.9], G_r(512/r,2)<0, and Xi(r,z)<15. Here y=1/g and z is the shared perturbed limiting upper entry. These are the same physical endpoint tests as in the first-six certificate, now evaluated at r=7,8. They imply positive and simple early upper root on the interval with raw slope in (-2r,0). The high chart has high entry below 3.9, raw source at y=2 above 512, and raw y slope at most -s. Thus the signed difference high minus early is strictly decreasing, crossing once before high entry. This also holds for auxiliary real s>=400, but only integer s denotes graphs.

The side replay verifies the root-conditioned correlated divided residual at raw A+2/25 at y=z, where A=h_t(0,z) is the shared limiting raw source. Consequently Xi(r,z)>A+2/25. The existing derivative supplement proof for the first six uses only this gap, the endpoints just proved, negative early slope, and the same signed high chart. Thus exactly the same strict y, gauge, and common raw source drift estimates apply for r=7,8. In particular at y*=z-1/(25s), Xi(s,y*)<A+1/25+(29/2+11/50)/s<A+2/25, so the crossing is below y* and its count derivative comparison is strictly positive. The comparison uses the same perturbation and raw source coordinates throughout.

Separately at the fixed limiting gauge y=z, the limiting_order replay proves Xi(6,z)>Xi(7,z)>Xi(8,z). In four exact z cells, choose v=xi-4(z-z_lo); at each target count's opposite bracket faces the root-conditioned signed polynomial has strict opposite signs. On each entire target box the shared contrasts F_6-(157/100)F_7 and F_7-(145/100)F_8 are strictly positive, with exact minima above 8201774 and 4394902. Evaluation at the target upper root gives strict source order. This calculation sets the reciprocal detuning to exactly zero and does not establish the finite-s comparison, notwithstanding existence and strict drift for each row.

Replay (standard Python, no graph integration):
  python3 -B endpoints.py 1/1000000000 | cmp endpoints.log -
  python3 -B side.py 1/1000000000 | cmp side.log -
  python3 -B limiting_order.py 1/1000000000 | cmp limiting_order.log -

Depends on the signed high chart and physical transfer pinned in the first-six crossing order (15919167442e6ebe074949e9b1aca49c270deb8a), and on the fixed-row derivative supplement for the elementary differential argument. The affine JSON is identical to the first-six package (its SHA is checked at startup).

See the [fixed-row derivative proof](../ht-even-return-fixed-row-derivatives/PROOF.md) and the [explicit finite ordering tail](../ht-even-return-first-eight-tail/PROOF.md).
